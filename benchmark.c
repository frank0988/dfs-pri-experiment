#define _POSIX_C_SOURCE 200809L

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "dfs_defs.h"
#include "extracted_detector.h"
#include "kernel_model.h"

struct bench_result {
	struct detector_perf_stats stats;
	uint64_t ns;
	uint64_t pulses;
	uint64_t detections;
};

struct bench_case {
	const char *name;
	bool extracted;
	enum km_detector_variant km_variant;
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

static const struct bench_case bench_cases[] = {
	{ "kernel-list-model", false, KM_DETECTOR_BASELINE },
	{ "kernel-list-target-match", false, KM_DETECTOR_TARGET_WHILE },
	{ "kernel-list-target-skip", false, KM_DETECTOR_TARGET_SKIP },
	{ "kernel-list-reciprocal", false, KM_DETECTOR_RECIPROCAL },
	{ "extracted-ring", true, KM_DETECTOR_BASELINE },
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

static uint32_t lcg_next(uint32_t *state)
{
	*state = *state * 1664525U + 1013904223U;
	return *state;
}

static uint64_t nsec_now(void)
{
	struct timespec ts;

	if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0)
		return 0;

	return (uint64_t)ts.tv_sec * 1000000000ULL + (uint64_t)ts.tv_nsec;
}

static void add_stats(struct detector_perf_stats *dst,
		      const struct detector_perf_stats *src)
{
	dst->add_pulse_calls += src->add_pulse_calls;
	dst->accepted_pulses += src->accepted_pulses;
	dst->filtered_width += src->filtered_width;
	dst->filtered_too_soon += src->filtered_too_soon;
	dst->filtered_chirp += src->filtered_chirp;
	dst->detections += src->detections;
	dst->resets += src->resets;
	dst->pulse_pushes += src->pulse_pushes;
	dst->pulse_pops += src->pulse_pops;
	dst->prune_calls += src->prune_calls;
	dst->prune_checks += src->prune_checks;
	dst->create_outer_iters += src->create_outer_iters;
	dst->create_inner_iters += src->create_inner_iters;
	dst->existing_seq_iters += src->existing_seq_iters;
	dst->detection_seq_iters += src->detection_seq_iters;
	dst->multiple_calls += src->multiple_calls;
	dst->multiple_divisions += src->multiple_divisions;
	dst->reciprocal_divides += src->reciprocal_divides;
	dst->target_match_checks += src->target_match_checks;
	dst->target_match_advances += src->target_match_advances;
	dst->target_skip_divisions += src->target_skip_divisions;
	dst->seq_created += src->seq_created;
	dst->seq_deleted += src->seq_deleted;
	dst->allocations += src->allocations;
	dst->frees += src->frees;
}

static size_t make_regular_trace(const struct radar_detector_specs *rs,
				 struct pulse_event *events, size_t cap)
{
	uint32_t pri = representative_pri(rs);
	size_t count = rs->ppb_thresh + 6U;
	size_t i;

	if (count > cap)
		count = cap;

	for (i = 0; i < count; i++) {
		events[i].ts = 1000000ULL + i * pri;
		events[i].freq = 5500;
		events[i].width = valid_width(rs);
		events[i].rssi = 30;
		events[i].chirp = rs->chirp;
	}

	return count;
}

static size_t make_invalid_filter_trace(const struct radar_detector_specs *rs,
					struct pulse_event *events, size_t cap)
{
	uint32_t pri = representative_pri(rs);
	size_t count = cap < 32 ? cap : 32;
	size_t i;

	for (i = 0; i < count; i++) {
		events[i].ts = 2000000ULL + i * pri;
		events[i].freq = 5500;
		events[i].width = rs->width_max == UINT8_MAX ?
				  (uint8_t)(rs->width_min - 1U) :
				  (uint8_t)(rs->width_max + 1U);
		events[i].rssi = 30;
		events[i].chirp = !rs->chirp;
	}

	return count;
}

static size_t make_noise_trace(const struct radar_detector_specs *rs,
			       size_t spec_idx, struct pulse_event *events,
			       size_t cap)
{
	uint64_t ts = 3000000;
	uint32_t state = 0x12340000U ^ (uint32_t)(spec_idx * 97U) ^
			 ((uint32_t)rs->type_id << 8);
	size_t count = cap < 128 ? cap : 128;
	size_t i;

	for (i = 0; i < count; i++) {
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

	return count;
}

static size_t make_wrap_trace(const struct radar_detector_specs *rs,
			      struct pulse_event *events, size_t cap)
{
	uint64_t ts = 4000000;
	size_t count = cap < 800 ? cap : 800;
	size_t i;

	for (i = 0; i < count; i++) {
		ts += rs->pri_max + 1000U;
		events[i].ts = ts;
		events[i].freq = 5500;
		events[i].width = valid_width(rs);
		events[i].rssi = 30;
		events[i].chirp = rs->chirp;
	}

	return count;
}

static void run_km_trace(const struct radar_detector_specs *rs,
			 const struct pulse_event *events, size_t count,
			 struct bench_result *result,
			 enum km_detector_variant variant)
{
	struct km_detector *de = km_detector_create_variant(rs, variant);
	struct detector_perf_stats stats;
	size_t i;

	if (!de) {
		fprintf(stderr, "failed to allocate kernel model detector\n");
		exit(EXIT_FAILURE);
	}

	for (i = 0; i < count; i++) {
		if (km_detector_add_pulse(de, &events[i], NULL))
			result->detections++;
	}

	km_detector_get_stats(de, &stats);
	add_stats(&result->stats, &stats);
	result->pulses += count;
	km_detector_destroy(de);
}

static void run_ex_trace(const struct radar_detector_specs *rs,
			 const struct pulse_event *events, size_t count,
			 struct bench_result *result)
{
	struct ex_detector *de = ex_detector_create(rs);
	struct detector_perf_stats stats;
	size_t i;

	if (!de) {
		fprintf(stderr, "failed to allocate extracted detector\n");
		exit(EXIT_FAILURE);
	}

	for (i = 0; i < count; i++) {
		if (ex_detector_add_pulse(de, &events[i], NULL))
			result->detections++;
	}

	ex_detector_get_stats(de, &stats);
	add_stats(&result->stats, &stats);
	result->pulses += count;
	ex_detector_destroy(de);
}

static void run_all_traces(const struct bench_case *bench_case,
			   unsigned int repeats,
			   struct bench_result *result)
{
	struct pulse_event events[800];
	uint64_t start;
	unsigned int rep;

	start = nsec_now();

	for (rep = 0; rep < repeats; rep++) {
		size_t set;

		for (set = 0; set < ARRAY_SIZE(all_spec_sets); set++) {
			const struct radar_detector_specs *specs = all_spec_sets[set];
			size_t i;

			for (i = 0; i < all_spec_counts[set]; i++) {
				size_t count;

				count = make_regular_trace(&specs[i], events,
							   ARRAY_SIZE(events));
				if (bench_case->extracted)
					run_ex_trace(&specs[i], events, count, result);
				else
					run_km_trace(&specs[i], events, count,
						     result, bench_case->km_variant);

				count = make_invalid_filter_trace(&specs[i], events,
								  ARRAY_SIZE(events));
				if (bench_case->extracted)
					run_ex_trace(&specs[i], events, count, result);
				else
					run_km_trace(&specs[i], events, count,
						     result, bench_case->km_variant);

				count = make_noise_trace(&specs[i], i, events,
							 ARRAY_SIZE(events));
				if (bench_case->extracted)
					run_ex_trace(&specs[i], events, count, result);
				else
					run_km_trace(&specs[i], events, count,
						     result, bench_case->km_variant);

				count = make_wrap_trace(&specs[i], events,
							ARRAY_SIZE(events));
				if (bench_case->extracted)
					run_ex_trace(&specs[i], events, count, result);
				else
					run_km_trace(&specs[i], events, count,
						     result, bench_case->km_variant);
			}
		}
	}

	result->ns = nsec_now() - start;
}

static double ns_per_pulse(const struct bench_result *result)
{
	return result->pulses ? (double)result->ns / (double)result->pulses : 0.0;
}

static double pct_delta(double base, double value)
{
	if (base == 0.0)
		return 0.0;

	return ((value - base) * 100.0) / base;
}

static void print_stats(const char *name, const struct bench_result *result)
{
	const struct detector_perf_stats *s = &result->stats;

	printf("%s\n", name);
	printf("  time_ns=%" PRIu64 " pulses=%" PRIu64 " ns_per_pulse=%.2f detections=%" PRIu64 "\n",
	       result->ns, result->pulses, ns_per_pulse(result),
	       result->detections);
	printf("  filters: width=%" PRIu64 " too_soon=%" PRIu64 " chirp=%" PRIu64 " accepted=%" PRIu64 "\n",
	       s->filtered_width, s->filtered_too_soon, s->filtered_chirp,
	       s->accepted_pulses);
	printf("  pulse_queue: pushes=%" PRIu64 " pops=%" PRIu64 " prune_calls=%" PRIu64 " prune_checks=%" PRIu64 "\n",
	       s->pulse_pushes, s->pulse_pops, s->prune_calls,
	       s->prune_checks);
	printf("  scans: create_outer=%" PRIu64 " create_inner=%" PRIu64 " existing_seq=%" PRIu64 " detection_seq=%" PRIu64 "\n",
	       s->create_outer_iters, s->create_inner_iters,
	       s->existing_seq_iters, s->detection_seq_iters);
	printf("  multiple: calls=%" PRIu64 " divisions=%" PRIu64 " reciprocal=%" PRIu64 " target_checks=%" PRIu64 " target_advances=%" PRIu64 " target_skip_divisions=%" PRIu64 "\n",
	       s->multiple_calls, s->multiple_divisions,
	       s->reciprocal_divides, s->target_match_checks,
	       s->target_match_advances, s->target_skip_divisions);
	printf("  sequences: created=%" PRIu64 " deleted=%" PRIu64 " resets=%" PRIu64 "\n",
	       s->seq_created, s->seq_deleted, s->resets);
	printf("  userspace_alloc_model: allocations=%" PRIu64 " frees=%" PRIu64 "\n",
	       s->allocations, s->frees);
}

static const struct bench_case *find_bench_case(const char *name)
{
	size_t i;

	for (i = 0; i < ARRAY_SIZE(bench_cases); i++) {
		if (strcmp(name, bench_cases[i].name) == 0)
			return &bench_cases[i];
	}

	return NULL;
}

int main(int argc, char **argv)
{
	struct bench_result results[ARRAY_SIZE(bench_cases)] = {};
	const struct bench_case *single = NULL;
	unsigned int repeats = 200;
	double km_ns;
	size_t i;

	if (argc > 1) {
		repeats = (unsigned int)strtoul(argv[1], NULL, 0);
		if (repeats == 0)
			repeats = 1;
	}

	if (argc > 2) {
		single = find_bench_case(argv[2]);
		if (!single) {
			fprintf(stderr, "unknown benchmark case: %s\n", argv[2]);
			fprintf(stderr, "available cases:\n");
			for (i = 0; i < ARRAY_SIZE(bench_cases); i++)
				fprintf(stderr, "  %s\n", bench_cases[i].name);
			return EXIT_FAILURE;
		}
	}

	printf("benchmark repeats=%u\n", repeats);
	if (single) {
		struct bench_result result = {};

		run_all_traces(single, repeats, &result);
		print_stats(single->name, &result);
		return EXIT_SUCCESS;
	}

	for (i = 0; i < ARRAY_SIZE(bench_cases); i++)
		run_all_traces(&bench_cases[i], repeats, &results[i]);

	for (i = 0; i < ARRAY_SIZE(bench_cases); i++)
		print_stats(bench_cases[i].name, &results[i]);

	km_ns = ns_per_pulse(&results[0]);
	printf("comparison\n");
	for (i = 1; i < ARRAY_SIZE(bench_cases); i++) {
		double ns = ns_per_pulse(&results[i]);

		printf("  %s_delta=%.2f%% speedup=%.2fx\n",
		       bench_cases[i].name, pct_delta(km_ns, ns),
		       ns ? km_ns / ns : 0.0);
	}
	printf("  scan counters should match; queue/storage counters explain container cost.\n");
	printf("  userspace allocation delta is a proxy only; the kernel source uses a pool.\n");

	return EXIT_SUCCESS;
}
