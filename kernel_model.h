#ifndef KERNEL_MODEL_H
#define KERNEL_MODEL_H

#include "dfs_defs.h"

struct km_detector;

enum km_detector_variant {
	KM_DETECTOR_BASELINE,
	KM_DETECTOR_TARGET_WHILE,
	KM_DETECTOR_TARGET_SKIP,
	KM_DETECTOR_RECIPROCAL,
};

struct km_detector *km_detector_create(const struct radar_detector_specs *rs);
struct km_detector *km_detector_create_variant(const struct radar_detector_specs *rs,
					       enum km_detector_variant variant);
struct km_detector *km_opt_detector_create(const struct radar_detector_specs *rs);
struct km_detector *km_target_skip_detector_create(const struct radar_detector_specs *rs);
struct km_detector *km_reciprocal_detector_create(const struct radar_detector_specs *rs);
void km_detector_destroy(struct km_detector *de);
void km_detector_reset(struct km_detector *de, uint64_t ts);
bool km_detector_add_pulse(struct km_detector *de, const struct pulse_event *event,
			   struct pri_sequence_view *detected);
bool km_detector_snapshot(const struct km_detector *de,
			  struct detector_snapshot *snapshot);
void km_detector_get_stats(const struct km_detector *de,
			   struct detector_perf_stats *stats);

#endif
