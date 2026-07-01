CC ?= cc
CFLAGS ?= -std=c11 -Wall -Wextra -Werror -O2 -g

OBJS := \
	extracted_detector.o \
	kernel_model.o \
	test_equivalence.o

BENCH_OBJS := \
	extracted_detector.o \
	kernel_model.o \
	benchmark.o

.PHONY: all clean test

all: test_equivalence benchmark

test_equivalence: $(OBJS)
	$(CC) $(CFLAGS) -o $@ $(OBJS)

benchmark: $(BENCH_OBJS)
	$(CC) $(CFLAGS) -o $@ $(BENCH_OBJS)

test: test_equivalence
	./test_equivalence

bench: benchmark
	./benchmark

clean:
	rm -f $(OBJS) benchmark.o test_equivalence benchmark
