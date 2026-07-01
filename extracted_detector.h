#ifndef EXTRACTED_DETECTOR_H
#define EXTRACTED_DETECTOR_H

#include "dfs_defs.h"

struct ex_detector;

struct ex_detector *ex_detector_create(const struct radar_detector_specs *rs);
void ex_detector_destroy(struct ex_detector *de);
void ex_detector_reset(struct ex_detector *de, uint64_t ts);
bool ex_detector_add_pulse(struct ex_detector *de, const struct pulse_event *event,
			   struct pri_sequence_view *detected);
bool ex_detector_snapshot(const struct ex_detector *de,
			  struct detector_snapshot *snapshot);
void ex_detector_get_stats(const struct ex_detector *de,
			   struct detector_perf_stats *stats);

#endif
