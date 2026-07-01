#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define DFS_SPECS_EXTERN_ONLY 1
#include "dfs_defs.h"
#include "extracted_detector.h"
#include "kernel_model.h"

struct test_stats {
	unsigned int traces;
	unsigned int pulses;
	unsigned int detections;
};

static const struct radar_detector_specs *all_spec_sets[] = {
	dfs_etsi_specs,
	dfs_fcc_specs,
	dfs_jp_specs,
};

static const size_t all_spec_counts[] = {
	ARRAY_SIZE(dfs_etsi_specs),
	ARRAY_SIZE(dfs_fcc_specs),
	ARRAY_SIZE(dfs_jp_specs),
};

static const char *all_spec_names[] = {
	"ETSI",
	"FCC",
	"JP",
};

enum {
	KM_BASELINE_INDEX,
	KM_TARGET_WHILE_INDEX,
	KM_TARGET_SKIP_INDEX,
	KM_RECIPROCAL_INDEX,
	KM_VARIANT_COUNT,
};

static const char *km_variant_names[] = {
	"kernel-list-model",
	"kernel-list-target-match",
	"kernel-list-target-skip",
	"kernel-list-reciprocal",
};

static uint8_t valid_width(const struct radar_detector_specs *rs)
{
	return rs->width_min;
}

static uint32_t representative_pri(const struct radar_detector_specs *rs)
{
	if (rs->pri_min + PRI_TOLERANCE == rs->pri_max - PRI_TOLERANCE)
		return rs->pri_min + PRI_TOLERANCE;

	return rs->pri_min + (rs->pri_max - rs->pri_min) / 2U;
}

static int cmp_sequence(const struct pri_sequence_view *a,
			const struct pri_sequence_view *b)
{
	return memcmp(a, b, sizeof(*a));
}

static int cmp_snapshot(const struct detector_snapshot *a,
			const struct detector_snapshot *b)
{
	if (a->last_ts != b->last_ts ||
	    a->pulse_count != b->pulse_count ||
	    a->seq_count != b->seq_count)
		return -1;

	if (memcmp(a->pulses, b->pulses,
		   a->pulse_count * sizeof(a->pulses[0])) != 0)
		return -1;

	if (memcmp(a->seqs, b->seqs,
		   a->seq_count * sizeof(a->seqs[0])) != 0)
		return -1;

	return 0;
}

static void dump_mismatch(const char *trace_name, size_t step,
			  const char *ref_name, const char *other_name,
			  const struct detector_snapshot *ref,
			  const struct detector_snapshot *other)
{
	fprintf(stderr, "mismatch in %s at step %zu\n", trace_name, step);
	fprintf(stderr, "  %s: last=%llu pulses=%u seqs=%u\n",
		ref_name, (unsigned long long)ref->last_ts,
		ref->pulse_count, ref->seq_count);
	fprintf(stderr, "  %s: last=%llu pulses=%u seqs=%u\n",
		other_name, (unsigned long long)other->last_ts,
		other->pulse_count, other->seq_count);
}

static int run_trace(const char *trace_name,
		     const struct radar_detector_specs *rs,
		     const struct pulse_event *events, size_t event_count,
		     struct test_stats *stats)
{
	struct km_detector *km[KM_VARIANT_COUNT];
	struct ex_detector *ex = ex_detector_create(rs);
	size_t i;
	size_t v;
	int ret = 1;

	km[KM_BASELINE_INDEX] = km_detector_create(rs);
	km[KM_TARGET_WHILE_INDEX] = km_opt_detector_create(rs);
	km[KM_TARGET_SKIP_INDEX] = km_target_skip_detector_create(rs);
	km[KM_RECIPROCAL_INDEX] = km_reciprocal_detector_create(rs);

	if (!ex) {
		fprintf(stderr, "failed to allocate detectors for %s\n", trace_name);
		goto out;
	}
	for (v = 0; v < KM_VARIANT_COUNT; v++) {
		if (!km[v]) {
			fprintf(stderr, "failed to allocate %s for %s\n",
				km_variant_names[v], trace_name);
			goto out;
		}
	}

	stats->traces++;

	for (i = 0; i < event_count; i++) {
		struct pri_sequence_view km_detected[KM_VARIANT_COUNT];
		struct pri_sequence_view ex_detected;
		struct detector_snapshot km_snapshot[KM_VARIANT_COUNT];
		struct detector_snapshot ex_snapshot;
		bool km_hit[KM_VARIANT_COUNT];
		bool ex_hit;

		for (v = 0; v < KM_VARIANT_COUNT; v++)
			km_hit[v] = km_detector_add_pulse(km[v], &events[i],
							  &km_detected[v]);
		ex_hit = ex_detector_add_pulse(ex, &events[i], &ex_detected);
		stats->pulses++;

		if (km_hit[KM_BASELINE_INDEX] != ex_hit) {
			fprintf(stderr,
				"%s step %zu: detection differs %s=%d extracted-ring=%d\n",
				trace_name, i, km_variant_names[KM_BASELINE_INDEX],
				km_hit[KM_BASELINE_INDEX], ex_hit);
			goto out;
		}
		for (v = 1; v < KM_VARIANT_COUNT; v++) {
			if (km_hit[KM_BASELINE_INDEX] != km_hit[v]) {
				fprintf(stderr,
					"%s step %zu: detection differs %s=%d %s=%d\n",
					trace_name, i,
					km_variant_names[KM_BASELINE_INDEX],
					km_hit[KM_BASELINE_INDEX],
					km_variant_names[v], km_hit[v]);
				goto out;
			}
		}

		if (km_hit[KM_BASELINE_INDEX]) {
			stats->detections++;
			if (cmp_sequence(&km_detected[KM_BASELINE_INDEX],
					 &ex_detected) != 0) {
				fprintf(stderr,
					"%s step %zu: detection sequence differs extracted-ring\n",
					trace_name, i);
				goto out;
			}
			for (v = 1; v < KM_VARIANT_COUNT; v++) {
				if (cmp_sequence(&km_detected[KM_BASELINE_INDEX],
						 &km_detected[v]) != 0) {
					fprintf(stderr,
						"%s step %zu: detection sequence differs %s\n",
						trace_name, i, km_variant_names[v]);
					goto out;
				}
			}
		}

		for (v = 0; v < KM_VARIANT_COUNT; v++) {
			if (!km_detector_snapshot(km[v], &km_snapshot[v])) {
				fprintf(stderr, "%s step %zu: snapshot overflow %s\n",
					trace_name, i, km_variant_names[v]);
				goto out;
			}
		}
		if (!ex_detector_snapshot(ex, &ex_snapshot)) {
			fprintf(stderr, "%s step %zu: snapshot overflow\n",
				trace_name, i);
			goto out;
		}

		if (cmp_snapshot(&km_snapshot[KM_BASELINE_INDEX],
				 &ex_snapshot) != 0) {
			dump_mismatch(trace_name, i,
				      km_variant_names[KM_BASELINE_INDEX],
				      "extracted-ring",
				      &km_snapshot[KM_BASELINE_INDEX],
				      &ex_snapshot);
			goto out;
		}
		for (v = 1; v < KM_VARIANT_COUNT; v++) {
			if (cmp_snapshot(&km_snapshot[KM_BASELINE_INDEX],
					 &km_snapshot[v]) != 0) {
				dump_mismatch(trace_name, i,
					      km_variant_names[KM_BASELINE_INDEX],
					      km_variant_names[v],
					      &km_snapshot[KM_BASELINE_INDEX],
					      &km_snapshot[v]);
				goto out;
			}
		}
	}

	ret = 0;

out:
	for (v = 0; v < KM_VARIANT_COUNT; v++)
		km_detector_destroy(km[v]);
	ex_detector_destroy(ex);
	return ret;
}

static int run_regular_trace(const char *domain_name,
			     const struct radar_detector_specs *rs,
			     size_t spec_idx, struct test_stats *stats)
{
	struct pulse_event events[96];
	char name[128];
	uint32_t pri = representative_pri(rs);
	size_t count = rs->ppb_thresh + 6U;
	size_t i;

	if (count > ARRAY_SIZE(events))
		count = ARRAY_SIZE(events);

	for (i = 0; i < count; i++) {
		events[i].ts = 1000000ULL + i * pri;
		events[i].freq = 5500;
		events[i].width = valid_width(rs);
		events[i].rssi = 30;
		events[i].chirp = rs->chirp;
	}

	snprintf(name, sizeof(name), "%s[%zu]-regular", domain_name, spec_idx);
	return run_trace(name, rs, events, count, stats);
}

static int run_invalid_filter_trace(const char *domain_name,
				    const struct radar_detector_specs *rs,
				    size_t spec_idx, struct test_stats *stats)
{
	struct pulse_event events[32];
	char name[128];
	uint32_t pri = representative_pri(rs);
	size_t i;

	for (i = 0; i < ARRAY_SIZE(events); i++) {
		events[i].ts = 2000000ULL + i * pri;
		events[i].freq = 5500;
		events[i].width = rs->width_max == UINT8_MAX ?
				  (uint8_t)(rs->width_min - 1U) :
				  (uint8_t)(rs->width_max + 1U);
		events[i].rssi = 30;
		events[i].chirp = !rs->chirp;
	}

	snprintf(name, sizeof(name), "%s[%zu]-invalid-filter",
		 domain_name, spec_idx);
	return run_trace(name, rs, events, ARRAY_SIZE(events), stats);
}

static uint32_t lcg_next(uint32_t *state)
{
	*state = *state * 1664525U + 1013904223U;
	return *state;
}

static int run_noise_trace(const char *domain_name,
			   const struct radar_detector_specs *rs,
			   size_t spec_idx, struct test_stats *stats)
{
	struct pulse_event events[128];
	char name[128];
	uint64_t ts = 3000000;
	uint32_t state = 0x12340000U ^ (uint32_t)(spec_idx * 97U) ^
			 ((uint32_t)rs->type_id << 8);
	size_t i;

	for (i = 0; i < ARRAY_SIZE(events); i++) {
		uint32_t r = lcg_next(&state);
		uint32_t gap = 20U + (r % 7000U);

		ts += gap;
		events[i].ts = ts;
		events[i].freq = 5500;
		events[i].width = (r & 1U) ? valid_width(rs) :
				  (uint8_t)(rs->width_max + 1U);
		events[i].rssi = (uint8_t)(20U + (r % 40U));
		events[i].chirp = (r & 2U) ? rs->chirp : !rs->chirp;
	}

	snprintf(name, sizeof(name), "%s[%zu]-noise", domain_name, spec_idx);
	return run_trace(name, rs, events, ARRAY_SIZE(events), stats);
}

static int run_wrap_trace(const char *domain_name,
			  const struct radar_detector_specs *rs,
			  size_t spec_idx, struct test_stats *stats)
{
	struct pulse_event events[800];
	char name[128];
	uint64_t ts = 4000000;
	size_t i;

	for (i = 0; i < ARRAY_SIZE(events); i++) {
		ts += rs->pri_max + 1000U;
		events[i].ts = ts;
		events[i].freq = 5500;
		events[i].width = valid_width(rs);
		events[i].rssi = 30;
		events[i].chirp = rs->chirp;
	}

	snprintf(name, sizeof(name), "%s[%zu]-wrap", domain_name, spec_idx);
	return run_trace(name, rs, events, ARRAY_SIZE(events), stats);
}

static int run_all_specs(struct test_stats *stats)
{
	size_t set;

	for (set = 0; set < ARRAY_SIZE(all_spec_sets); set++) {
		const struct radar_detector_specs *specs = all_spec_sets[set];
		size_t i;

		for (i = 0; i < all_spec_counts[set]; i++) {
			if (run_regular_trace(all_spec_names[set], &specs[i], i,
					      stats) ||
			    run_invalid_filter_trace(all_spec_names[set], &specs[i],
						     i, stats) ||
			    run_noise_trace(all_spec_names[set], &specs[i], i,
					    stats) ||
			    run_wrap_trace(all_spec_names[set], &specs[i], i,
					    stats))
				return 1;
		}
	}

	return 0;
}

int main(void)
{
	struct test_stats stats = {};

	if (run_all_specs(&stats))
		return EXIT_FAILURE;

	printf("equivalence ok: traces=%u pulses=%u detections=%u\n",
	       stats.traces, stats.pulses, stats.detections);

	return EXIT_SUCCESS;
}
