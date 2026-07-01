#include <stdlib.h>
#include <string.h>

#include "extracted_detector.h"

#define EX_PULSE_CAP 256U
#define EX_PULSE_MASK (EX_PULSE_CAP - 1U)

struct ex_detector {
	const struct radar_detector_specs *rs;
	uint64_t last_ts;
	uint32_t count;
	uint32_t pulse_start;
	uint32_t max_count;
	uint32_t window_size;
	uint32_t seq_count;
	uint64_t pulses[EX_PULSE_CAP];
	struct pri_sequence_view seqs[8192];
	struct detector_perf_stats stats;
};

static uint32_t ex_pulse_pos(const struct ex_detector *de, uint32_t newest_idx)
{
	return (de->pulse_start + de->count - 1U - newest_idx) &
	       EX_PULSE_MASK;
}

static uint64_t ex_pulse_at(const struct ex_detector *de, uint32_t newest_idx)
{
	return de->pulses[ex_pulse_pos(de, newest_idx)];
}

static uint64_t ex_oldest_pulse(const struct ex_detector *de)
{
	return de->pulses[de->pulse_start];
}

static void ex_pop_oldest_pulse(struct ex_detector *de)
{
	if (!de->count)
		return;

	de->pulse_start = (de->pulse_start + 1U) & EX_PULSE_MASK;
	de->count--;
	de->stats.pulse_pops++;
	if (!de->count)
		de->pulse_start = 0;
}

static void ex_prune_pulse_window(struct ex_detector *de)
{
	uint64_t min_valid_ts;

	de->stats.prune_calls++;

	if (de->count < 2)
		return;

	if (de->last_ts <= de->window_size)
		return;

	min_valid_ts = de->last_ts - de->window_size;
	while (de->count) {
		de->stats.prune_checks++;
		if (ex_oldest_pulse(de) >= min_valid_ts)
			return;
		ex_pop_oldest_pulse(de);
	}
}

static bool ex_push_pulse(struct ex_detector *de, uint64_t ts)
{
	if (de->count >= ARRAY_SIZE(de->pulses))
		return false;

	de->pulses[(de->pulse_start + de->count) & EX_PULSE_MASK] = ts;
	de->count++;
	de->stats.pulse_pushes++;
	de->last_ts = ts;
	ex_prune_pulse_window(de);
	if (de->count >= de->max_count)
		ex_pop_oldest_pulse(de);

	return true;
}

static bool ex_add_sequence_head(struct ex_detector *de,
				 const struct pri_sequence_view *seq)
{
	if (de->seq_count >= ARRAY_SIZE(de->seqs))
		return false;

	memmove(&de->seqs[1], &de->seqs[0],
		de->seq_count * sizeof(de->seqs[0]));
	de->seqs[0] = *seq;
	de->seq_count++;
	de->stats.seq_created++;

	return true;
}

static void ex_delete_sequence(struct ex_detector *de, uint32_t idx)
{
	if (idx + 1 < de->seq_count)
		memmove(&de->seqs[idx], &de->seqs[idx + 1],
			(de->seq_count - idx - 1) * sizeof(de->seqs[0]));
	de->seq_count--;
	de->stats.seq_deleted++;
}

static bool ex_create_sequences(struct ex_detector *de, uint64_t ts,
				uint32_t min_count)
{
	uint32_t i;

	for (i = 0; i < de->count; i++) {
		struct pri_sequence_view ps;
		uint32_t p2;
		uint32_t tmp_false_count;
		uint64_t min_valid_ts;
		uint64_t pulse_ts = ex_pulse_at(de, i);
		uint32_t delta_ts = (uint32_t)(ts - pulse_ts);

		de->stats.create_outer_iters++;

		if (delta_ts < de->rs->pri_min)
			continue;

		if (delta_ts > de->rs->pri_max)
			break;

		memset(&ps, 0, sizeof(ps));
		ps.count = 2;
		ps.first_ts = pulse_ts;
		ps.last_ts = ts;
		ps.pri = dfs_get_pri_to_use(de->rs->pri_min, de->rs->pri_max,
					    (uint32_t)(ts - pulse_ts));
		ps.dur = ps.pri * (de->rs->ppb - 1U) +
			 2U * de->rs->max_pri_tolerance;

		tmp_false_count = 0;
		min_valid_ts = ts - ps.dur;
		for (p2 = i + 1; p2 < de->count; p2++) {
			uint32_t factor;
			uint64_t p2_ts = ex_pulse_at(de, p2);

			de->stats.create_inner_iters++;

			if (p2_ts < min_valid_ts)
				break;

			factor = dfs_get_multiple_profiled(
				(uint32_t)(ps.last_ts - p2_ts), ps.pri,
				de->rs->max_pri_tolerance, &de->stats);
			if (factor > 0) {
				ps.count++;
				ps.first_ts = p2_ts;
				ps.count_falses += tmp_false_count;
				tmp_false_count = 0;
			} else {
				tmp_false_count++;
			}
		}

		if (ps.count <= min_count)
			continue;

		ps.deadline_ts = ps.first_ts + ps.dur;
		if (!ex_add_sequence_head(de, &ps))
			return false;
	}

	return true;
}

static uint32_t ex_add_to_existing_sequences(struct ex_detector *de, uint64_t ts)
{
	uint32_t max_count = 0;
	uint32_t i = 0;

	while (i < de->seq_count) {
		uint32_t delta_ts;
		uint32_t factor;

		de->stats.existing_seq_iters++;

		if (ts > de->seqs[i].deadline_ts) {
			ex_delete_sequence(de, i);
			continue;
		}

		delta_ts = (uint32_t)(ts - de->seqs[i].last_ts);
		factor = dfs_get_multiple_profiled(delta_ts, de->seqs[i].pri,
						   de->rs->max_pri_tolerance,
						   &de->stats);
		if (factor > 0) {
			de->seqs[i].last_ts = ts;
			de->seqs[i].count++;
			if (max_count < de->seqs[i].count)
				max_count = de->seqs[i].count;
		} else {
			de->seqs[i].count_falses++;
		}

		i++;
	}

	return max_count;
}

static bool ex_check_detection(struct ex_detector *de,
			       struct pri_sequence_view *detected)
{
	uint32_t i;

	for (i = 0; i < de->seq_count; i++) {
		de->stats.detection_seq_iters++;
		if (de->seqs[i].count >= de->rs->ppb_thresh &&
		    de->seqs[i].count * de->rs->num_pri >=
		    de->seqs[i].count_falses) {
			if (detected)
				*detected = de->seqs[i];
			return true;
		}
	}

	return false;
}

struct ex_detector *ex_detector_create(const struct radar_detector_specs *rs)
{
	struct ex_detector *de = calloc(1, sizeof(*de));

	if (!de)
		return NULL;

	de->rs = rs;
	de->window_size = rs->pri_max * rs->ppb * rs->num_pri;
	de->max_count = rs->ppb * 2U;

	return de;
}

void ex_detector_reset(struct ex_detector *de, uint64_t ts)
{
	de->count = 0;
	de->pulse_start = 0;
	de->seq_count = 0;
	de->last_ts = ts;
	de->stats.resets++;
}

void ex_detector_destroy(struct ex_detector *de)
{
	free(de);
}

bool ex_detector_add_pulse(struct ex_detector *de, const struct pulse_event *event,
			   struct pri_sequence_view *detected)
{
	uint32_t max_updated_seq;
	uint64_t ts = event->ts;

	de->stats.add_pulse_calls++;

	if (detected)
		memset(detected, 0, sizeof(*detected));

	if (de->rs->width_min > event->width || de->rs->width_max < event->width) {
		de->stats.filtered_width++;
		return false;
	}

	if ((ts - de->last_ts) < de->rs->max_pri_tolerance) {
		de->stats.filtered_too_soon++;
		return false;
	}

	if (de->rs->chirp && de->rs->chirp != event->chirp) {
		de->stats.filtered_chirp++;
		return false;
	}

	de->stats.accepted_pulses++;
	de->last_ts = ts;

	max_updated_seq = ex_add_to_existing_sequences(de, ts);

	if (!ex_create_sequences(de, ts, max_updated_seq)) {
		ex_detector_reset(de, ts);
		return false;
	}

	if (ex_check_detection(de, detected)) {
		de->stats.detections++;
		return true;
	}

	(void)ex_push_pulse(de, ts);
	return false;
}

bool ex_detector_snapshot(const struct ex_detector *de,
			  struct detector_snapshot *snapshot)
{
	memset(snapshot, 0, sizeof(*snapshot));
	snapshot->last_ts = de->last_ts;
	snapshot->pulse_count = de->count;
	snapshot->seq_count = de->seq_count;

	if (de->count > ARRAY_SIZE(snapshot->pulses) ||
	    de->seq_count > ARRAY_SIZE(snapshot->seqs))
		return false;

	for (uint32_t i = 0; i < de->count; i++)
		snapshot->pulses[i] = ex_pulse_at(de, i);
	memcpy(snapshot->seqs, de->seqs, de->seq_count * sizeof(de->seqs[0]));

	return true;
}

void ex_detector_get_stats(const struct ex_detector *de,
			   struct detector_perf_stats *stats)
{
	*stats = de->stats;
}
