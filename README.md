# DFS PRI detector experiment

This is a userspace harness for experimenting with the ath DFS PRI detector
logic without touching the kernel driver.

The current stage goal is equivalence, not optimization:

- `kernel_model.c` is a close userspace model of the current
  `dfs_pri_detector.c` control flow. It keeps linked-list style pulse and
  sequence storage, but omits the kernel singleton pools and spinlock because
  those only manage allocation/reuse.
- `km_opt_detector_create()` in `kernel_model.c` enables a linked-list variant
  that replaces the `pde_get_multiple()` call in the sequence-creation inner
  loop with incremental target-delta matching. It preserves the list backend
  and leaves the baseline entry point unchanged.
- `km_target_skip_detector_create()` keeps the target-delta idea but replaces
  the unpredictable `while` advance with one jump-ahead division. This isolates
  branch-prediction cost from division cost.
- `km_reciprocal_detector_create()` preserves the original
  `pde_get_multiple()` control flow but replaces the hot quotient calculation
  with a Linux-style reciprocal multiply. This tests whether division removal
  helps without changing the matcher's branch shape.
- `extracted_detector.c` keeps the same detector semantics with a ring-buffer
  pulse history and plain sequence storage. This is the version intended to
  evolve into algorithm experiments.
- `test_equivalence.c` feeds both implementations the same pulse streams and
  compares detection output plus internal pulse/sequence state after every
  pulse.

Build and run:

```sh
make test
make bench
```

`benchmark` also accepts one case name for segmented `perf` runs:

```sh
./benchmark 2000 kernel-list-model
./benchmark 2000 kernel-list-target-match
./benchmark 2000 kernel-list-target-skip
./benchmark 2000 kernel-list-reciprocal
./benchmark 2000 extracted-ring
```

Useful files:

- `dfs_defs.h`: shared kernel-derived types, constants, and radar specs.
- `kernel_model.[ch]`: faithful baseline model.
- `extracted_detector.[ch]`: dependency-light extracted model.
- `test_equivalence.c`: golden-master differential tests.
- `benchmark.c`: userspace timing and instrumentation counters.

What this proves:

- The extracted detector can be driven without kernel locks, kernel lists,
  GFP flags, ath debug plumbing, or the singleton allocation pool.
- For the covered traces, the extracted detector preserves the observable
  behavior and internal detector state of the kernel model.
- The extracted detector's ring-buffer pulse history preserves the kernel
  model's newest-to-oldest iteration order and oldest-pulse pruning behavior,
  including wraparound stress traces.
- The linked-list target-match variant preserves the same covered behavior
  while reducing `pde_get_multiple()` division-path executions in the
  sequence-creation inner loop.
- The target-skip and reciprocal variants preserve the same covered behavior
  for the included traces, giving separate experiments for branch-heavy
  target matching and division-free multiple matching.

What it does not prove yet:

- Full regulatory correctness.
- Equivalence against every possible pulse stream.
- Kernel-space performance improvement. `make bench` is a userspace proxy:
  useful for comparing operation counts and rough constant factors, but not a
  replacement for kernel tracing/perf on a real workload.

Those are later stages. This harness is meant to make those stages measurable.
