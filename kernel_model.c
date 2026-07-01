#include <stdlib.h>
#include <string.h>

#include "kernel_model.h"

struct km_reciprocal_value {
	uint32_t m;
	uint8_t sh1;
	uint8_t sh2;
};

struct km_pulse {
	struct km_pulse *prev;
	struct km_pulse *next;
	uint64_t ts;
};

struct km_sequence {
	struct km_sequence *prev;
	struct km_sequence *next;
	struct pri_sequence_view s;
	struct km_reciprocal_value pri_recip;
};

struct km_detector {
	const struct radar_detector_specs *rs;
	uint64_t last_ts;
	uint32_t count;
	uint32_t max_count;
	uint32_t window_size;
	struct km_pulse *pulses_head;
	struct km_pulse *pulses_tail;
	struct km_sequence *seqs_head;
	struct km_sequence *seqs_tail;
	struct detector_perf_stats stats;
	enum km_detector_variant variant;
};

enum km_candidate_result {
	KM_CANDIDATE_SKIP,
	KM_CANDIDATE_OK,
	KM_CANDIDATE_STOP,
};

static unsigned int km_fls_u32(uint32_t value)
{
	return value ? 32U - (unsigned int)__builtin_clz(value) : 0U;
}

static struct km_reciprocal_value km_reciprocal_value(uint32_t d)
{
	struct km_reciprocal_value r = {};
	uint64_t m;
	unsigned int l;

	if (d == 0)
		return r;

	l = km_fls_u32(d - 1U);
	m = (1ULL << 32) * ((1ULL << l) - d);
	m /= d;
	m++;

	r.m = (uint32_t)m;
	r.sh1 = (uint8_t)(l < 1U ? l : 1U);
	r.sh2 = (uint8_t)(l > 0U ? l - 1U : 0U);

	return r;
}

static uint32_t km_reciprocal_divide(uint32_t a,
				     struct km_reciprocal_value r)
{
	uint32_t t = (uint32_t)(((uint64_t)a * r.m) >> 32);

	return (t + ((a - t) >> r.sh1)) >> r.sh2;
}

static uint32_t km_get_multiple_reciprocal_profiled(uint32_t val,
						    uint32_t fraction,
						    struct km_reciprocal_value recip,
						    uint32_t tolerance,
						    struct detector_perf_stats *stats)
{
	uint32_t remainder;
	uint32_t factor;
	uint32_t delta;

	stats->multiple_calls++;

	if (fraction == 0)
		return 0;

	delta = (val < fraction) ? (fraction - val) : (val - fraction);

	if (delta <= tolerance)
		return 1;

	stats->reciprocal_divides++;
	factor = km_reciprocal_divide(val, recip);
	remainder = val - factor * fraction;
	if (remainder > tolerance) {
		if ((fraction - remainder) <= tolerance)
			factor++;
		else
			factor = 0;
	}
	return factor;
}

static void km_pulse_add_head(struct km_detector *de, struct km_pulse *p)
{
	p->prev = NULL;
	p->next = de->pulses_head;
	if (de->pulses_head)
		de->pulses_head->prev = p;
	else
		de->pulses_tail = p;
	de->pulses_head = p;
}

static void km_pulse_del(struct km_detector *de, struct km_pulse *p)
{
	if (p->prev)
		p->prev->next = p->next;
	else
		de->pulses_head = p->next;

	if (p->next)
		p->next->prev = p->prev;
	else
		de->pulses_tail = p->prev;
}

static void km_sequence_add_head(struct km_detector *de, struct km_sequence *seq)
{
	seq->prev = NULL;
	seq->next = de->seqs_head;
	if (de->seqs_head)
		de->seqs_head->prev = seq;
	else
		de->seqs_tail = seq;
	de->seqs_head = seq;
}

static void km_sequence_del(struct km_detector *de, struct km_sequence *seq)
{
	if (seq->prev)
		seq->prev->next = seq->next;
	else
		de->seqs_head = seq->next;

	if (seq->next)
		seq->next->prev = seq->prev;
	else
		de->seqs_tail = seq->prev;
}

static bool km_pulse_queue_dequeue(struct km_detector *de)
{
	struct km_pulse *p = de->pulses_tail;

	if (p) {
		km_pulse_del(de, p);
		de->count--;
		de->stats.pulse_pops++;
		de->stats.frees++;
		free(p);
	}

	return de->count > 0;
}

static void km_pulse_queue_check_window(struct km_detector *de)
{
	uint64_t min_valid_ts;
	struct km_pulse *p;

	de->stats.prune_calls++;

	if (de->count < 2)
		return;

	if (de->last_ts <= de->window_size)
		return;

	min_valid_ts = de->last_ts - de->window_size;
	while ((p = de->pulses_tail) != NULL) {
		de->stats.prune_checks++;
		if (p->ts >= min_valid_ts)
			return;
		km_pulse_queue_dequeue(de);
	}
}

static bool km_pulse_queue_enqueue(struct km_detector *de, uint64_t ts)
{
	struct km_pulse *p = calloc(1, sizeof(*p));

	if (!p)
		return false;
	de->stats.allocations++;

	p->ts = ts;
	km_pulse_add_head(de, p);
	de->count++;
	de->stats.pulse_pushes++;
	de->last_ts = ts;
	km_pulse_queue_check_window(de);
	if (de->count >= de->max_count)
		km_pulse_queue_dequeue(de);

	return true;
}

static bool km_add_sequence(struct km_detector *de,
			    const struct pri_sequence_view *ps,
			    const struct km_reciprocal_value *pri_recip)
{
	struct km_sequence *new_ps = calloc(1, sizeof(*new_ps));

	if (!new_ps)
		return false;

	de->stats.allocations++;
	de->stats.seq_created++;
	new_ps->s = *ps;
	if (pri_recip)
		new_ps->pri_recip = *pri_recip;
	km_sequence_add_head(de, new_ps);

	return true;
}

static enum km_candidate_result
km_init_candidate_sequence(struct km_detector *de, uint64_t ts,
			   const struct km_pulse *p,
			   struct pri_sequence_view *ps,
			   uint64_t *min_valid_ts)
{
	uint32_t delta_ts = (uint32_t)(ts - p->ts);

	de->stats.create_outer_iters++;

	if (delta_ts < de->rs->pri_min)
		return KM_CANDIDATE_SKIP;

	if (delta_ts > de->rs->pri_max)
		return KM_CANDIDATE_STOP;

	memset(ps, 0, sizeof(*ps));
	ps->count = 2;
	ps->first_ts = p->ts;
	ps->last_ts = ts;
	ps->pri = dfs_get_pri_to_use(de->rs->pri_min, de->rs->pri_max,
				     delta_ts);
	ps->dur = ps->pri * (de->rs->ppb - 1U) +
		  2U * de->rs->max_pri_tolerance;
	*min_valid_ts = ts - ps->dur;

	return KM_CANDIDATE_OK;
}

static bool km_target_multiple_match_while(struct km_detector *de,
					   uint64_t delta_ts,
					   uint32_t pri,
					   uint32_t tolerance,
					   uint64_t *target_delta)
{
	uint64_t lower;

	de->stats.target_match_checks++;

	if (pri == 0)
		return false;

	while (*target_delta + tolerance < delta_ts) {
		*target_delta += pri;
		de->stats.target_match_advances++;
	}

	lower = *target_delta > tolerance ? *target_delta - tolerance : 0;
	return delta_ts >= lower && delta_ts <= *target_delta + tolerance;
}

static bool km_target_multiple_match_skip(struct km_detector *de,
					  uint64_t delta_ts,
					  uint32_t pri,
					  uint32_t tolerance,
					  uint64_t *target_delta)
{
	uint64_t lower;
	uint64_t upper;

	de->stats.target_match_checks++;

	if (pri == 0)
		return false;

	upper = *target_delta + tolerance;
	if (upper < delta_ts) {
		uint64_t steps = ((delta_ts - upper - 1U) / pri) + 1U;

		*target_delta += steps * pri;
		de->stats.target_match_advances += steps;
		de->stats.target_skip_divisions++;
		upper = *target_delta + tolerance;
	}

	lower = *target_delta > tolerance ? *target_delta - tolerance : 0;
	return delta_ts >= lower && delta_ts <= upper;
}

static bool km_create_sequences_baseline(struct km_detector *de, uint64_t ts,
					 uint32_t min_count)
{
	struct km_pulse *p;

	for (p = de->pulses_head; p; p = p->next) {
		enum km_candidate_result result;
		struct pri_sequence_view ps;
		struct km_pulse *p2;
		uint32_t tmp_false_count = 0;
		uint64_t min_valid_ts;

		result = km_init_candidate_sequence(de, ts, p, &ps,
						    &min_valid_ts);
		if (result == KM_CANDIDATE_SKIP)
			continue;
		if (result == KM_CANDIDATE_STOP)
			break;

		for (p2 = p->next; p2; p2 = p2->next) {
			uint32_t factor;

			de->stats.create_inner_iters++;

			if (p2->ts < min_valid_ts)
				break;

			factor = dfs_get_multiple_profiled((uint32_t)(ps.last_ts - p2->ts),
							   ps.pri,
							   de->rs->max_pri_tolerance,
							   &de->stats);
			if (factor > 0) {
				ps.count++;
				ps.first_ts = p2->ts;
				ps.count_falses += tmp_false_count;
				tmp_false_count = 0;
			} else {
				tmp_false_count++;
			}
		}

		if (ps.count <= min_count)
			continue;

		ps.deadline_ts = ps.first_ts + ps.dur;
		if (!km_add_sequence(de, &ps, NULL))
			return false;
	}

	return true;
}

static bool km_create_sequences_target_while(struct km_detector *de,
					     uint64_t ts, uint32_t min_count)
{
	struct km_pulse *p;

	for (p = de->pulses_head; p; p = p->next) {
		enum km_candidate_result result;
		struct pri_sequence_view ps;
		struct km_pulse *p2;
		uint32_t tmp_false_count = 0;
		uint64_t min_valid_ts;
		uint64_t target_delta;

		result = km_init_candidate_sequence(de, ts, p, &ps,
						    &min_valid_ts);
		if (result == KM_CANDIDATE_SKIP)
			continue;
		if (result == KM_CANDIDATE_STOP)
			break;

		target_delta = ps.pri;
		for (p2 = p->next; p2; p2 = p2->next) {
			bool matches;

			de->stats.create_inner_iters++;

			if (p2->ts < min_valid_ts)
				break;

			matches = km_target_multiple_match_while(de,
				ps.last_ts - p2->ts, ps.pri,
				de->rs->max_pri_tolerance, &target_delta);
			if (matches) {
				ps.count++;
				ps.first_ts = p2->ts;
				ps.count_falses += tmp_false_count;
				tmp_false_count = 0;
			} else {
				tmp_false_count++;
			}
		}

		if (ps.count <= min_count)
			continue;

		ps.deadline_ts = ps.first_ts + ps.dur;
		if (!km_add_sequence(de, &ps, NULL))
			return false;
	}

	return true;
}

static bool km_create_sequences_target_skip(struct km_detector *de,
					    uint64_t ts, uint32_t min_count)
{
	struct km_pulse *p;

	for (p = de->pulses_head; p; p = p->next) {
		enum km_candidate_result result;
		struct pri_sequence_view ps;
		struct km_pulse *p2;
		uint32_t tmp_false_count = 0;
		uint64_t min_valid_ts;
		uint64_t target_delta;

		result = km_init_candidate_sequence(de, ts, p, &ps,
						    &min_valid_ts);
		if (result == KM_CANDIDATE_SKIP)
			continue;
		if (result == KM_CANDIDATE_STOP)
			break;

		target_delta = ps.pri;
		for (p2 = p->next; p2; p2 = p2->next) {
			bool matches;

			de->stats.create_inner_iters++;

			if (p2->ts < min_valid_ts)
				break;

			matches = km_target_multiple_match_skip(de,
				ps.last_ts - p2->ts, ps.pri,
				de->rs->max_pri_tolerance, &target_delta);
			if (matches) {
				ps.count++;
				ps.first_ts = p2->ts;
				ps.count_falses += tmp_false_count;
				tmp_false_count = 0;
			} else {
				tmp_false_count++;
			}
		}

		if (ps.count <= min_count)
			continue;

		ps.deadline_ts = ps.first_ts + ps.dur;
		if (!km_add_sequence(de, &ps, NULL))
			return false;
	}

	return true;
}

static bool km_create_sequences_reciprocal(struct km_detector *de,
					   uint64_t ts, uint32_t min_count)
{
	struct km_pulse *p;

	for (p = de->pulses_head; p; p = p->next) {
		enum km_candidate_result result;
		struct pri_sequence_view ps;
		struct km_reciprocal_value pri_recip;
		struct km_pulse *p2;
		uint32_t tmp_false_count = 0;
		uint64_t min_valid_ts;

		result = km_init_candidate_sequence(de, ts, p, &ps,
						    &min_valid_ts);
		if (result == KM_CANDIDATE_SKIP)
			continue;
		if (result == KM_CANDIDATE_STOP)
			break;

		pri_recip = km_reciprocal_value(ps.pri);
		for (p2 = p->next; p2; p2 = p2->next) {
			uint32_t factor;

			de->stats.create_inner_iters++;

			if (p2->ts < min_valid_ts)
				break;

			factor = km_get_multiple_reciprocal_profiled(
				(uint32_t)(ps.last_ts - p2->ts), ps.pri,
				pri_recip, de->rs->max_pri_tolerance,
				&de->stats);
			if (factor > 0) {
				ps.count++;
				ps.first_ts = p2->ts;
				ps.count_falses += tmp_false_count;
				tmp_false_count = 0;
			} else {
				tmp_false_count++;
			}
		}

		if (ps.count <= min_count)
			continue;

		ps.deadline_ts = ps.first_ts + ps.dur;
		if (!km_add_sequence(de, &ps, &pri_recip))
			return false;
	}

	return true;
}

static bool km_create_sequences(struct km_detector *de, uint64_t ts,
				uint32_t min_count)
{
	switch (de->variant) {
	case KM_DETECTOR_TARGET_WHILE:
		return km_create_sequences_target_while(de, ts, min_count);
	case KM_DETECTOR_TARGET_SKIP:
		return km_create_sequences_target_skip(de, ts, min_count);
	case KM_DETECTOR_RECIPROCAL:
		return km_create_sequences_reciprocal(de, ts, min_count);
	case KM_DETECTOR_BASELINE:
	default:
		return km_create_sequences_baseline(de, ts, min_count);
	}
}

static uint32_t
km_add_to_existing_sequences_baseline(struct km_detector *de, uint64_t ts)
{
	uint32_t max_count = 0;
	struct km_sequence *seq = de->seqs_head;

	while (seq) {
		struct km_sequence *next = seq->next;
		uint32_t delta_ts;
		uint32_t factor;

		de->stats.existing_seq_iters++;

		if (ts > seq->s.deadline_ts) {
			km_sequence_del(de, seq);
			de->stats.seq_deleted++;
			de->stats.frees++;
			free(seq);
			seq = next;
			continue;
		}

		delta_ts = (uint32_t)(ts - seq->s.last_ts);
		factor = dfs_get_multiple_profiled(delta_ts, seq->s.pri,
						   de->rs->max_pri_tolerance,
						   &de->stats);
		if (factor > 0) {
			seq->s.last_ts = ts;
			seq->s.count++;
			if (max_count < seq->s.count)
				max_count = seq->s.count;
		} else {
			seq->s.count_falses++;
		}

		seq = next;
	}

	return max_count;
}

static uint32_t
km_add_to_existing_sequences_reciprocal(struct km_detector *de, uint64_t ts)
{
	uint32_t max_count = 0;
	struct km_sequence *seq = de->seqs_head;

	while (seq) {
		struct km_sequence *next = seq->next;
		uint32_t delta_ts;
		uint32_t factor;

		de->stats.existing_seq_iters++;

		if (ts > seq->s.deadline_ts) {
			km_sequence_del(de, seq);
			de->stats.seq_deleted++;
			de->stats.frees++;
			free(seq);
			seq = next;
			continue;
		}

		delta_ts = (uint32_t)(ts - seq->s.last_ts);
		factor = km_get_multiple_reciprocal_profiled(
			delta_ts, seq->s.pri, seq->pri_recip,
			de->rs->max_pri_tolerance, &de->stats);
		if (factor > 0) {
			seq->s.last_ts = ts;
			seq->s.count++;
			if (max_count < seq->s.count)
				max_count = seq->s.count;
		} else {
			seq->s.count_falses++;
		}

		seq = next;
	}

	return max_count;
}

static uint32_t km_add_to_existing_sequences(struct km_detector *de, uint64_t ts)
{
	if (de->variant == KM_DETECTOR_RECIPROCAL)
		return km_add_to_existing_sequences_reciprocal(de, ts);

	return km_add_to_existing_sequences_baseline(de, ts);
}

static bool km_check_detection(struct km_detector *de,
			       struct pri_sequence_view *detected)
{
	struct km_sequence *seq;

	for (seq = de->seqs_head; seq; seq = seq->next) {
		de->stats.detection_seq_iters++;
		if (seq->s.count >= de->rs->ppb_thresh &&
		    seq->s.count * de->rs->num_pri >= seq->s.count_falses) {
			if (detected)
				*detected = seq->s;
			return true;
		}
	}

	return false;
}

struct km_detector *km_detector_create_variant(const struct radar_detector_specs *rs,
					       enum km_detector_variant variant)
{
	struct km_detector *de = calloc(1, sizeof(*de));

	if (!de)
		return NULL;

	de->rs = rs;
	de->window_size = rs->pri_max * rs->ppb * rs->num_pri;
	de->max_count = rs->ppb * 2U;
	de->variant = variant;

	return de;
}

struct km_detector *km_detector_create(const struct radar_detector_specs *rs)
{
	return km_detector_create_variant(rs, KM_DETECTOR_BASELINE);
}

struct km_detector *km_opt_detector_create(const struct radar_detector_specs *rs)
{
	return km_detector_create_variant(rs, KM_DETECTOR_TARGET_WHILE);
}

struct km_detector *km_target_skip_detector_create(const struct radar_detector_specs *rs)
{
	return km_detector_create_variant(rs, KM_DETECTOR_TARGET_SKIP);
}

struct km_detector *km_reciprocal_detector_create(const struct radar_detector_specs *rs)
{
	return km_detector_create_variant(rs, KM_DETECTOR_RECIPROCAL);
}

void km_detector_reset(struct km_detector *de, uint64_t ts)
{
	while (de->seqs_head) {
		struct km_sequence *seq = de->seqs_head;

		km_sequence_del(de, seq);
		de->stats.seq_deleted++;
		de->stats.frees++;
		free(seq);
	}

	while (de->pulses_head) {
		struct km_pulse *p = de->pulses_head;

		km_pulse_del(de, p);
		de->stats.pulse_pops++;
		de->stats.frees++;
		free(p);
	}

	de->count = 0;
	de->last_ts = ts;
	de->stats.resets++;
}

void km_detector_destroy(struct km_detector *de)
{
	if (!de)
		return;

	km_detector_reset(de, 0);
	free(de);
}

bool km_detector_add_pulse(struct km_detector *de, const struct pulse_event *event,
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

	max_updated_seq = km_add_to_existing_sequences(de, ts);

	if (!km_create_sequences(de, ts, max_updated_seq)) {
		km_detector_reset(de, ts);
		return false;
	}

	if (km_check_detection(de, detected)) {
		de->stats.detections++;
		return true;
	}

	(void)km_pulse_queue_enqueue(de, ts);
	return false;
}

bool km_detector_snapshot(const struct km_detector *de,
			  struct detector_snapshot *snapshot)
{
	const struct km_pulse *p;
	const struct km_sequence *seq;
	uint32_t i = 0;

	memset(snapshot, 0, sizeof(*snapshot));
	snapshot->last_ts = de->last_ts;
	snapshot->pulse_count = de->count;

	for (p = de->pulses_head; p; p = p->next) {
		if (i >= ARRAY_SIZE(snapshot->pulses))
			return false;
		snapshot->pulses[i++] = p->ts;
	}

	i = 0;
	for (seq = de->seqs_head; seq; seq = seq->next) {
		if (i >= ARRAY_SIZE(snapshot->seqs))
			return false;
		snapshot->seqs[i++] = seq->s;
	}
	snapshot->seq_count = i;

	return true;
}

void km_detector_get_stats(const struct km_detector *de,
			   struct detector_perf_stats *stats)
{
	*stats = de->stats;
}
