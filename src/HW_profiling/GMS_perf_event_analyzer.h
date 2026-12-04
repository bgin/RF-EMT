#define _GNU_SOURCE
#include <errno.h>
#include <inttypes.h>
#include <linux/perf_event.h>
#include <sched.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/ioctl.h>
#include <sys/mman.h>
#include <sys/syscall.h>
#include <unistd.h>

/* ---------------- Hardware Serialization & Readout ---------------- */

static inline uint64_t rdpmc_read(uint32_t counter_idx) {
  uint32_t lo, hi;
  __asm__ __volatile__("rdpmc" : "=a"(lo), "=d"(hi) : "c"(counter_idx));
  return ((uint64_t)hi << 32) | lo;
}

static inline uint64_t rdtscp_read(uint32_t *aux) {
  uint32_t lo, hi, c;
  __asm__ __volatile__("rdtscp" : "=a"(lo), "=d"(hi), "=c"(c));
  if (aux)
    *aux = c;
  return ((uint64_t)hi << 32) | lo;
}

static inline void lfence(void) { __asm__ __volatile__("lfence" ::: "memory"); }

/* ---------------- Multi-Counter Perf Group Setup ---------------- */

enum metric_id {
  M_CYCLES = 0, /* Fixed Counter 1: CPU_CLK_UNHALTED.THREAD */
  M_INST,       /* Fixed Counter 0: INST_RETIRED.ANY */
  M_L1D_MISS,   /* GP PMC: L1D data read misses */
  M_L2_MISS, /* GP PMC: L2 demand data read misses (Intel raw 0x24 / 0x21 or LLC
                refs) */
  M_LLC_MISS,     /* GP PMC: L3 / Last-Level Cache misses */
  M_BR_MISS,      /* GP PMC: Branch mispredictions retired */
  M_STALL_CYCLES, /* GP PMC: Resource / Backend execution stalls */
  M_COUNT
};

struct event_spec {
  const char *name;
  uint32_t type;
  uint64_t config;
  uint32_t fallback_type;
  uint64_t fallback_config;
};

/*
 * Event configurations:
 * - M_CYCLES & M_INST use Intel Fixed Counters (do not consume GP PMCs).
 * - M_L1D_MISS, M_LLC_MISS, M_BR_MISS use standard Linux HW/Cache IDs.
 * - M_L2_MISS uses Intel raw event 0x24 (L2_RQSTS), UMask 0x21
 * (DEMAND_DATA_RD_MISS), falling back to LLC cache references if unavailable.
 * - M_STALL_CYCLES uses Intel raw event 0xA2 (RESOURCE_STALLS.ANY, UMask 0x01)
 * or 0xA3 (CYCLE_ACTIVITY.STALLS_TOTAL, UMask 0x04, CMask 0x04), falling back
 * to PERF_COUNT_HW_STALLED_CYCLES_BACKEND.
 */
static const struct event_spec EVENT_SPECS[M_COUNT] = {
    [M_CYCLES] = {"CPU_CLK_UNHALTED", PERF_TYPE_HARDWARE,
                  PERF_COUNT_HW_CPU_CYCLES, 0, 0},
    [M_INST] = {"INST_RETIRED", PERF_TYPE_HARDWARE, PERF_COUNT_HW_INSTRUCTIONS,
                0, 0},
    [M_L1D_MISS] = {"L1D_READ_MISS", PERF_TYPE_HW_CACHE,
                    (PERF_COUNT_HW_CACHE_L1D) |
                        (PERF_COUNT_HW_CACHE_OP_READ << 8) |
                        (PERF_COUNT_HW_CACHE_RESULT_MISS << 16),
                    0, 0},
    [M_L2_MISS] = {"L2_DEMAND_RD_MISS", PERF_TYPE_RAW,
                   0x00002124ULL, /* Intel L2_RQSTS.DEMAND_DATA_RD_MISS */
                   PERF_TYPE_HARDWARE, PERF_COUNT_HW_CACHE_REFERENCES},
    [M_LLC_MISS] = {"L3_LLC_MISS", PERF_TYPE_HARDWARE,
                    PERF_COUNT_HW_CACHE_MISSES, 0, 0},
    [M_BR_MISS] = {"BRANCH_MISPRED", PERF_TYPE_HARDWARE,
                   PERF_COUNT_HW_BRANCH_MISSES, 0, 0},
    [M_STALL_CYCLES] = {
        "BACKEND_STALL_CYC", PERF_TYPE_RAW,
        0x040004A3ULL, /* Intel CYCLE_ACTIVITY.STALLS_TOTAL (Event 0xA3, UMask
                          0x04, CMask 0x04) */
        PERF_TYPE_RAW, 0x000001A2ULL /* Fallback: Intel RESOURCE_STALLS.ANY
                                        (Event 0xA2, UMask 0x01) */
    }};

struct pmu_group {
  int fds[M_COUNT];
  struct perf_event_mmap_page *metas[M_COUNT];
  uint32_t rdpmc_idx[M_COUNT];
  uint64_t mask[M_COUNT];
  int active[M_COUNT];
};

static long sys_perf_event_open(struct perf_event_attr *hw_event, pid_t pid,
                                int cpu, int group_fd, unsigned long flags) {
  return syscall(__NR_perf_event_open, hw_event, pid, cpu, group_fd, flags);
}

static int open_single_event(uint32_t type, uint64_t config, int group_fd,
                             int is_leader) {
  struct perf_event_attr pe;
  memset(&pe, 0, sizeof(pe));
  pe.type = type;
  pe.size = sizeof(pe);
  pe.config = config;
  pe.disabled = is_leader ? 1 : 0;
  pe.pinned =
      is_leader ? 1 : 0; /* Force entire group onto hardware simultaneously */
  pe.exclude_kernel = 1;
  pe.exclude_hv = 1;
  return (int)sys_perf_event_open(&pe, 0, -1, group_fd, 0);
}

static int pmu_group_init(struct pmu_group *g) {
  memset(g, 0, sizeof(*g));
  const size_t page_sz = (size_t)sysconf(_SC_PAGESIZE);
  int leader_fd = -1;

  for (int i = 0; i < M_COUNT; i++) {
    int is_leader = (i == 0);
    int fd = open_single_event(EVENT_SPECS[i].type, EVENT_SPECS[i].config,
                               leader_fd, is_leader);
    if (fd < 0 && EVENT_SPECS[i].fallback_config != 0) {
      fd = open_single_event(EVENT_SPECS[i].fallback_type,
                             EVENT_SPECS[i].fallback_config, leader_fd,
                             is_leader);
    }

    if (fd < 0) {
      if (is_leader)
        return -1;
      fprintf(
          stderr,
          "[Warn] Event %s unavailable on this CPU/SMT config (skipping).\n",
          EVENT_SPECS[i].name);
      g->fds[i] = -1;
      g->active[i] = 0;
      continue;
    }

    if (is_leader)
      leader_fd = fd;

    struct perf_event_mmap_page *meta =
        mmap(NULL, page_sz, PROT_READ, MAP_SHARED, fd, 0);
    if (meta == MAP_FAILED) {
      close(fd);
      if (is_leader)
        return -1;
      g->fds[i] = -1;
      continue;
    }

    g->fds[i] = fd;
    g->metas[i] = meta;
    g->active[i] = 1;
  }


  ioctl(leader_fd, PERF_EVENT_IOC_RESET, PERF_IOC_FLAG_GROUP);
  ioctl(leader_fd, PERF_EVENT_IOC_ENABLE, PERF_IOC_FLAG_GROUP);

  for (int i = 0; i < M_COUNT; i++) {
    if (!g->active[i])
      continue;
    if (g->metas[i]->cap_user_rdpmc == 0 || g->metas[i]->index == 0) {
      fprintf(stderr,
              "[Warn] Event %s was not assigned a hardware PMC slot (check SMT "
              "/ NMI watchdog).\n",
              EVENT_SPECS[i].name);
      g->active[i] = 0;
      continue;
    }
    g->rdpmc_idx[i] = g->metas[i]->index - 1;
    g->mask[i] = (g->metas[i]->pmc_width < 64)
                     ? ((1ULL << g->metas[i]->pmc_width) - 1)
                     : ~0ULL;
  }

  return g->active[M_CYCLES] ? 0 : -1;
}

static void pmu_group_close(struct pmu_group *g) {
  const size_t page_sz = (size_t)sysconf(_SC_PAGESIZE);
  if (g->fds[0] >= 0) {
    ioctl(g->fds[0], PERF_EVENT_IOC_DISABLE, PERF_IOC_FLAG_GROUP);
  }
  for (int i = 0; i < M_COUNT; i++) {
    if (g->metas[i])
      munmap(g->metas[i], page_sz);
    if (g->fds[i] >= 0)
      close(g->fds[i]);
  }
}

/* ---------------- Inline Burst Readout of All Active Counters ----------------
 */

struct sample_snapshot {
  uint64_t val[M_COUNT];
};

static inline void read_all_pmcs(const struct pmu_group *g,
                                 struct sample_snapshot *out) {
  /* Unrolled reads minimize inter-counter skew inside the fence window */
  out->val[M_CYCLES] =
      g->active[M_CYCLES] ? rdpmc_read(g->rdpmc_idx[M_CYCLES]) : 0;
  out->val[M_INST] = g->active[M_INST] ? rdpmc_read(g->rdpmc_idx[M_INST]) : 0;
  out->val[M_L1D_MISS] =
      g->active[M_L1D_MISS] ? rdpmc_read(g->rdpmc_idx[M_L1D_MISS]) : 0;
  out->val[M_L2_MISS] =
      g->active[M_L2_MISS] ? rdpmc_read(g->rdpmc_idx[M_L2_MISS]) : 0;
  out->val[M_LLC_MISS] =
      g->active[M_LLC_MISS] ? rdpmc_read(g->rdpmc_idx[M_LLC_MISS]) : 0;
  out->val[M_BR_MISS] =
      g->active[M_BR_MISS] ? rdpmc_read(g->rdpmc_idx[M_BR_MISS]) : 0;
  out->val[M_STALL_CYCLES] =
      g->active[M_STALL_CYCLES] ? rdpmc_read(g->rdpmc_idx[M_STALL_CYCLES]) : 0;
}

/* ---------------- Core Pinning & Sorting ---------------- */

static void pin_to_core(int core_id) {
  cpu_set_t set;
  CPU_ZERO(&set);
  CPU_SET(core_id, &set);
  if (sched_setaffinity(0, sizeof(set), &set) != 0) {
    perror("sched_setaffinity");
    exit(EXIT_FAILURE);
  }
}

struct run_record {
  uint64_t delta[M_COUNT];
};

static int cmp_record_by_cycles(const void *a, const void *b) {
  uint64_t ca = ((const struct run_record *)a)->delta[M_CYCLES];
  uint64_t cb = ((const struct run_record *)b)->delta[M_CYCLES];
  return (ca > cb) - (ca < cb);
}

/* ---------------- Target Workload (Demo Loop With Cache & Branch Activity)
 * ---------------- */

__attribute__((noinline)) static uint64_t
target_loop_body(uint32_t *buf, size_t mask, uint64_t iterations) {
  uint64_t acc = 0x123456789ULL;
  size_t idx = 0;
  for (uint64_t i = 0; i < iterations; i++) {
    /* Strided memory access + data-dependent branch */
    idx = (idx + 17) & mask;
    uint32_t v = buf[idx];
    if ((v ^ (uint32_t)acc) & 1) {
      acc = acc * 3 + v;
    } else {
      acc = (acc >> 1) ^ v;
    }
    buf[idx] = (uint32_t)acc;
  }
  return acc;
}



int main(int argc, char **argv) {
  int target_core = (argc > 1) ? atoi(argv[1]) : 2;
  const size_t warmup_runs = 20;
  const size_t sample_runs = 200;
  const uint64_t loop_iters = 2000;

  /* 256 KB working set: fits in L2/L3 while stressing L1D (32-48 KB) */
  const size_t buf_elems = 65536;
  const size_t buf_mask = buf_elems - 1;
  uint32_t *buf = aligned_alloc(64, buf_elems * sizeof(uint32_t));
  for (size_t i = 0; i < buf_elems; i++)
    buf[i] = (uint32_t)(i * 2654435761U);

  pin_to_core(target_core);

  struct pmu_group pmu;
  if (pmu_group_init(&pmu) != 0) {
    perror("pmu_group_init (check perf_event_paranoid <= 2 or disable "
           "nmi_watchdog)");
    free(buf);
    return EXIT_FAILURE;
  }

  /* 1. Measure empty serialization + 7-counter RDPMC burst overhead */
  struct run_record ovh_runs[64];
  for (size_t i = 0; i < 64; i++) {
    struct sample_snapshot s0, s1;
    uint32_t aux;
    lfence();
    read_all_pmcs(&pmu, &s0);
    lfence();
    /* Empty body */
    rdtscp_read(&aux);
    read_all_pmcs(&pmu, &s1);
    lfence();
    for (int m = 0; m < M_COUNT; m++) {
      ovh_runs[i].delta[m] = (s1.val[m] - s0.val[m]) & pmu.mask[m];
    }
  }
  qsort(ovh_runs, 64, sizeof(struct run_record), cmp_record_by_cycles);
  struct run_record base_ovh =
      ovh_runs[16]; /* P25 baseline overhead per counter */
                    /* 2. Warmup */
  volatile uint64_t sink = 0;
  for (size_t i = 0; i < warmup_runs; i++) {
    sink ^= target_loop_body(buf, buf_mask, loop_iters);
  }
  
  struct run_record records[sample_runs];
  size_t valid_count = 0;
  size_t rejected_outliers = 0;
  for (size_t i = 0; i < sample_runs; i++) {
    uint32_t core_start = 0, core_end = 0;
    struct sample_snapshot s0, s1;
    lfence();
    uint64_t tsc0 = rdtscp_read(&core_start);
    read_all_pmcs(&pmu, &s0);
    lfence();
    uint64_t res = target_loop_body(buf, buf_mask, loop_iters);
    uint64_t tsc1 = rdtscp_read(&core_end);
    read_all_pmcs(&pmu, &s1);
    lfence();
    sink ^= res;
    uint64_t d_cyc = (s1.val[M_CYCLES] - s0.val[M_CYCLES]) & pmu.mask[M_CYCLES];
    uint64_t d_tsc = tsc1 - tsc0;
    /* Filter A: Core migration check */
    if (core_start != core_end) {
      rejected_outliers++;
      continue;
    }
    /* Filter B: OS IRQ / SMI / C-state divergence check */
    if (d_tsc > (d_cyc * 2) + 600) {
      rejected_outliers++;
      continue;
    }
    for (int m = 0; m < M_COUNT; m++) {
      if (!pmu.active[m]) {
        records[valid_count].delta[m] = 0;
        continue;
      }
      uint64_t raw = (s1.val[m] - s0.val[m]) & pmu.mask[m];
      records[valid_count].delta[m] =
          (raw > base_ovh.delta[m]) ? (raw - base_ovh.delta[m]) : 0;
    }
    valid_count++;
  }
  pmu_group_close(&pmu);
  free(buf);
  if (valid_count == 0) {
    fprintf(stderr, "All samples rejected due to system noise!\n");
    return EXIT_FAILURE;
  }
  
  qsort(records, valid_count, sizeof(struct run_record), cmp_record_by_cycles);
  uint64_t p10_cyc = records[valid_count / 10].delta[M_CYCLES];
  uint64_t cycle_ceiling = p10_cyc + (p10_cyc / 20) + 20;
  double sums[M_COUNT] = {0};
  size_t clean_n = 0;
  for (size_t i = 0; i < valid_count; i++) {
    if (records[i].delta[M_CYCLES] <= cycle_ceiling) {
      for (int m = 0; m < M_COUNT; m++) {
        sums[m] += (double)records[i].delta[m];
      }
      clean_n++;
    } else {
      rejected_outliers++;
    }
  }
  
  double mean_cyc = sums[M_CYCLES] / clean_n;
  double mean_inst = sums[M_INST] / clean_n;
  double mean_l1m = sums[M_L1D_MISS] / clean_n;
  double mean_l2m = sums[M_L2_MISS] / clean_n;
  double mean_l3m = sums[M_LLC_MISS] / clean_n;
  double mean_brm = sums[M_BR_MISS] / clean_n;
  double mean_stall = sums[M_STALL_CYCLES] / clean_n;
  printf(
      "====================================================================\n");
  printf("Core %d | Iterations: %" PRIu64
         " | Clean Samples: %zu (Rejected: %zu)\n",
         target_core, loop_iters, clean_n, rejected_outliers);
  printf(
      "====================================================================\n");
  printf("%-20s | %12s | %14s | %10s\n", "Counter / Metric", "Mean / Run",
         "Per Loop Iter", "PMC Slot");
  printf(
      "--------------------------------------------------------------------\n");
  for (int m = 0; m < M_COUNT; m++) {
    if (!pmu.active[m]) {
      printf("%-20s | %12s | %14s | %10s\n", EVENT_SPECS[m].name, "N/A", "N/A",
             "UNAVAIL");
      continue;
    }
    double val = sums[m] / clean_n;
    printf("%-20s | %12.2f | %14.4f | 0x%08x\n", EVENT_SPECS[m].name, val,
           val / loop_iters, pmu.rdpmc_idx[m]);
  }
  printf(
      "--------------------------------------------------------------------\n");
  printf("Derived Ratios:\n");
  printf("  IPC (Instructions / Cycle)     : %.3f\n",
         mean_cyc > 0 ? mean_inst / mean_cyc : 0.0);
  printf("  Backend / Execution Stall %%    : %.1f%% of cycles\n",
         mean_cyc > 0 ? (100.0 * mean_stall / mean_cyc) : 0.0);
  printf("  L1D MPKI (Misses / 1k Inst)    : %.2f\n",
         mean_inst > 0 ? (1000.0 * mean_l1m / mean_inst) : 0.0);
  printf("  L2  MPKI (Misses / 1k Inst)    : %.2f\n",
         mean_inst > 0 ? (1000.0 * mean_l2m / mean_inst) : 0.0);
  printf("  L3  MPKI (Misses / 1k Inst)    : %.2f\n",
         mean_inst > 0 ? (1000.0 * mean_l3m / mean_inst) : 0.0);
  printf("  Branch MPKI (Mispreds / 1k Inst): %.2f\n",
         mean_inst > 0 ? (1000.0 * mean_brm / mean_inst) : 0.0);
  printf(
      "====================================================================\n");
  return 0;
}
