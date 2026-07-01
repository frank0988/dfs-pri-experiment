#ifndef DFS_DEFS_H
#define DFS_DEFS_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#define PRI_TOLERANCE 16U

#define MIN_PPB_THRESH 50U
#define PPB_THRESH_RATE(ppb, rate) (((ppb) * (rate) + 100U - (rate)) / 100U)
#define PPB_THRESH(ppb) PPB_THRESH_RATE((ppb), MIN_PPB_THRESH)
#define PRF2PRI(prf) ((1000000U + (prf) / 2U) / (prf))
#define WIDTH_TOLERANCE 5U
#define WIDTH_LOWER(x) (((x) * (100U - WIDTH_TOLERANCE) + 50U) / 100U)
#define WIDTH_UPPER(x) (((x) * (100U + WIDTH_TOLERANCE) + 50U) / 100U)

#define ARRAY_SIZE(a) (sizeof(a) / sizeof((a)[0]))

struct pulse_event {
	uint64_t ts;
	uint16_t freq;
	uint8_t width;
	uint8_t rssi;
	bool chirp;
};

struct radar_detector_specs {
	uint8_t type_id;
	uint8_t width_min;
	uint8_t width_max;
	uint16_t pri_min;
	uint16_t pri_max;
	uint8_t num_pri;
	uint8_t ppb;
	uint8_t ppb_thresh;
	uint8_t max_pri_tolerance;
	bool chirp;
};

struct pri_sequence_view {
	uint32_t pri;
	uint32_t dur;
	uint32_t count;
	uint32_t count_falses;
	uint64_t first_ts;
	uint64_t last_ts;
	uint64_t deadline_ts;
};

struct detector_snapshot {
	uint64_t last_ts;
	uint32_t pulse_count;
	uint32_t seq_count;
	uint64_t pulses[256];
	struct pri_sequence_view seqs[8192];
};

struct detector_perf_stats {
	uint64_t add_pulse_calls;
	uint64_t accepted_pulses;
	uint64_t filtered_width;
	uint64_t filtered_too_soon;
	uint64_t filtered_chirp;
	uint64_t detections;
	uint64_t resets;
	uint64_t pulse_pushes;
	uint64_t pulse_pops;
	uint64_t prune_calls;
	uint64_t prune_checks;
	uint64_t create_outer_iters;
	uint64_t create_inner_iters;
	uint64_t existing_seq_iters;
	uint64_t detection_seq_iters;
	uint64_t multiple_calls;
	uint64_t multiple_divisions;
	uint64_t reciprocal_divides;
	uint64_t target_match_checks;
	uint64_t target_match_advances;
	uint64_t target_skip_divisions;
	uint64_t seq_created;
	uint64_t seq_deleted;
	uint64_t allocations;
	uint64_t frees;
};

static inline uint32_t dfs_get_multiple(uint32_t val, uint32_t fraction,
					uint32_t tolerance)
{
	uint32_t remainder;
	uint32_t factor;
	uint32_t delta;

	if (fraction == 0)
		return 0;

	delta = (val < fraction) ? (fraction - val) : (val - fraction);

	if (delta <= tolerance)
		return 1;

	factor = val / fraction;
	remainder = val % fraction;
	if (remainder > tolerance) {
		if ((fraction - remainder) <= tolerance)
			factor++;
		else
			factor = 0;
	}
	return factor;
}

static inline uint32_t
dfs_get_multiple_profiled(uint32_t val, uint32_t fraction, uint32_t tolerance,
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

	stats->multiple_divisions++;
	factor = val / fraction;
	remainder = val % fraction;
	if (remainder > tolerance) {
		if ((fraction - remainder) <= tolerance)
			factor++;
		else
			factor = 0;
	}
	return factor;
}

static inline uint32_t dfs_get_pri_to_use(uint32_t min, uint32_t max,
					  uint32_t runtime)
{
	return min + PRI_TOLERANCE == max - PRI_TOLERANCE ?
	       min + PRI_TOLERANCE : runtime;
}

#define ETSI_PATTERN(id, wmin, wmax, pmin, pmax, prf, ppb, chirp) \
	{ \
		(id), WIDTH_LOWER(wmin), WIDTH_UPPER(wmax), \
		(PRF2PRI(pmax) - PRI_TOLERANCE), \
		(PRF2PRI(pmin) * (prf) + PRI_TOLERANCE), \
		(prf), (ppb) * (prf), PPB_THRESH(ppb), \
		PRI_TOLERANCE, (chirp) \
	}

#define FCC_PATTERN(id, wmin, wmax, pmin, pmax, prf, ppb, chirp) \
	{ \
		(id), WIDTH_LOWER(wmin), WIDTH_UPPER(wmax), \
		(pmin) - PRI_TOLERANCE, \
		(pmax) * (prf) + PRI_TOLERANCE, \
		(prf), (ppb) * (prf), PPB_THRESH(ppb), \
		PRI_TOLERANCE, (chirp) \
	}

#define JP_PATTERN(id, wmin, wmax, pmin, pmax, prf, ppb, rate, chirp) \
	{ \
		(id), WIDTH_LOWER(wmin), WIDTH_UPPER(wmax), \
		(pmin) - PRI_TOLERANCE, \
		(pmax) * (prf) + PRI_TOLERANCE, \
		(prf), (ppb) * (prf), PPB_THRESH_RATE(ppb, rate), \
		PRI_TOLERANCE, (chirp) \
	}

static const struct radar_detector_specs dfs_etsi_specs[] = {
	ETSI_PATTERN(0,  0,  1,  700,  700, 1, 18, false),
	ETSI_PATTERN(1,  0,  5,  200, 1000, 1, 10, false),
	ETSI_PATTERN(2,  0, 15,  200, 1600, 1, 15, false),
	ETSI_PATTERN(3,  0, 15, 2300, 4000, 1, 25, false),
	ETSI_PATTERN(4, 20, 30, 2000, 4000, 1, 20, false),
	ETSI_PATTERN(5,  0,  2,  300,  400, 3, 10, false),
	ETSI_PATTERN(6,  0,  2,  400, 1200, 3, 15, false),
};

static const struct radar_detector_specs dfs_fcc_specs[] = {
	FCC_PATTERN(0, 0, 1, 1428, 1428, 1, 18, false),
	FCC_PATTERN(101, 0, 1, 518, 938, 1, 57, false),
	FCC_PATTERN(102, 0, 1, 938, 2000, 1, 27, false),
	FCC_PATTERN(103, 0, 1, 2000, 3066, 1, 18, false),
	FCC_PATTERN(2, 0, 5, 150, 230, 1, 23, false),
	FCC_PATTERN(3, 6, 10, 200, 500, 1, 16, false),
	FCC_PATTERN(4, 11, 20, 200, 500, 1, 12, false),
	FCC_PATTERN(5, 50, 100, 1000, 2000, 1, 1, true),
	FCC_PATTERN(6, 0, 1, 333, 333, 1, 9, false),
};

static const struct radar_detector_specs dfs_jp_specs[] = {
	JP_PATTERN(0, 0, 1, 1428, 1428, 1, 18, 29, false),
	JP_PATTERN(1, 2, 3, 3846, 3846, 1, 18, 29, false),
	JP_PATTERN(2, 0, 1, 1388, 1388, 1, 18, 50, false),
	JP_PATTERN(3, 0, 4, 4000, 4000, 1, 18, 50, false),
	JP_PATTERN(4, 0, 5, 150, 230, 1, 23, 50, false),
	JP_PATTERN(5, 6, 10, 200, 500, 1, 16, 50, false),
	JP_PATTERN(6, 11, 20, 200, 500, 1, 12, 50, false),
	JP_PATTERN(7, 50, 100, 1000, 2000, 1, 3, 50, true),
	JP_PATTERN(5, 0, 1, 333, 333, 1, 9, 50, false),
};

#endif
