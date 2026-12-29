// One-process, one-engine observer-only measurement benchmark.
// Edmonds, Gabow, and Scaling consume the same normalized stored-weight graph.
// No weight offset, padding, vertex deletion, or two-copy reduction is applied.
#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#else
#include <sys/resource.h>
#endif

#include "Types.h"
#include "Graph.h"
#include "MatchingEngine.h"
#include "ScalingMatching.h"
#include "suite_b_matrix_market.h"
#include "suite_a_matrix_market.h"
#include "scaling_metrics.h"

#if !defined(MBX_SHARED_D3_TIE_ORDER) || !defined(MBX_GMG_D3_OWNERSHIP_EXPERIMENT) || !defined(SCALING_S5_FULL_KEY_DRIVER_DISABLE) || !defined(SCALING_EVENT_INITIAL_DISSOLUTION_FRONTIER) || !defined(SCALING_ZERO_ROOT_CLEANUP_FRONTIER)
#error "Final campaign requires the complete recorded candidate configuration"
#endif
#ifdef MBX_CLASSIC_EVENT_TRACE
#error "Logical tracing belongs in a separate untimed diagnostic binary"
#endif
#ifndef MBX_NO_HOTPROF
#error "Fresh phase rerun requires legacy hot clocks disabled"
#endif

using namespace Matchbox;
using SuiteBMatrixMarket::InputEdge;
typedef std::chrono::steady_clock BenchClock;

#ifndef HPC_SOURCE_COMMIT
#define HPC_SOURCE_COMMIT "unknown"
#endif
#ifndef HPC_BUILD_CONFIG
#define HPC_BUILD_CONFIG "unknown"
#endif
#ifndef HPC_SOURCE_STATE
#define HPC_SOURCE_STATE "unknown"
#endif
#ifndef MEASUREMENT_PROFILE
#define MEASUREMENT_PROFILE 0
#endif
#ifndef MEASUREMENT_MODE
#define MEASUREMENT_MODE "anchor"
#endif
#ifdef MEASUREMENT_COUNTING
static const int existingClassicAuditSummaryInSolver=1;
#else
static const int existingClassicAuditSummaryInSolver=0;
#endif

static bool printPeakMemory() {
#ifdef _WIN32
  PROCESS_MEMORY_COUNTERS memory = {};
  memory.cb = sizeof(memory);
  if (!GetProcessMemoryInfo(GetCurrentProcess(), &memory, sizeof(memory))) {
    std::fprintf(stderr, "MEMORY_ERROR GetProcessMemoryInfo failed\n");
    return false;
  }
  std::printf("MEMORY scope=whole-process units=KiB peak_rss=%llu measurement=GetProcessMemoryInfo-PeakWorkingSetSize\n",
              (unsigned long long)((memory.PeakWorkingSetSize + 1023) / 1024));
#else
  struct rusage memory;
  if (getrusage(RUSAGE_SELF, &memory) != 0) {
    std::perror("getrusage"); return false;
  }
  std::printf("MEMORY scope=whole-process units=KiB peak_rss=%lld measurement=getrusage-RUSAGE_SELF\n",
              (long long)memory.ru_maxrss);
#endif
  return true;
}

static bool writeOptionalMates(const std::vector<Size>& mate) {
  const char* path = std::getenv("MEASUREMENT_MATES");
  if (!path || !*path) return true;
  // Never overwrite an existing artifact; wrapper must allocate fresh paths.
  FILE* output = std::fopen(path, "wbx");
  if (!output) { std::perror("MEASUREMENT_MATES exclusive create"); return false; }
  bool good = true;
  for (Size value : mate)
    if (std::fprintf(output, "%llu\n", (unsigned long long)value) < 0) {
      good = false; break;
    }
  if (std::fclose(output) != 0) good = false;
  if (!good) std::fprintf(stderr, "MEASUREMENT_MATES write failed\n");
  return good;
}

static void hashWord(std::uint64_t* hash, std::uint64_t word) {
  for (int i = 0; i < 8; ++i) {
    *hash ^= (word >> (8 * i)) & 0xffU;
    *hash *= 1099511628211ULL;
  }
}

// Check every suite's archived normalized identity before Graph construction or
// solver entry. These are required, not best-effort assertions or postchecks.
static bool expectedInput(Size n, size_t m, std::uint64_t digest) {
  const char* expectedN = std::getenv("FINAL_INPUT_N");
  const char* expectedM = std::getenv("FINAL_INPUT_M");
  const char* expectedDigest = std::getenv("FINAL_INPUT_DIGEST");
  char encoded[17];
  std::snprintf(encoded, sizeof(encoded), "%016llx", (unsigned long long)digest);
  if (!expectedN || !*expectedN || !expectedM || !*expectedM ||
      !expectedDigest || !*expectedDigest ||
      std::to_string((unsigned long long)n) != expectedN ||
      std::to_string((unsigned long long)m) != expectedM ||
      std::strcmp(encoded, expectedDigest) != 0) {
    std::fprintf(stderr, "INPUT_ERROR required normalized n/m/digest differs before solver; no weights were changed\n");
    return false;
  }
  return true;
}

static void usage(const char* argv0) {
  std::fprintf(stderr,
    "usage: %s <edmonds|gabow|scaling> <graph.mtx> <general|bipartite> "
    "<file> <W-label> <seed-label> <require-perfect:0|1> <trial>\n", argv0);
}

int main(int argc, char** argv) {
  if (argc != 9) { usage(argv[0]); return 2; }
  const std::string engine = argv[1];
  const std::string graphPath = argv[2];
  const std::string graphKind = argv[3];
  const std::string weightMode = argv[4];
  const char* suiteEnv=std::getenv("MEASUREMENT_SUITE");
  const bool suiteA=suiteEnv && std::strcmp(suiteEnv,"A")==0;
  const bool suiteN=suiteEnv && std::strcmp(suiteEnv,"N")==0;
  if(!suiteEnv || (std::strcmp(suiteEnv,"A") && std::strcmp(suiteEnv,"B") && std::strcmp(suiteEnv,"N"))) {
    std::fprintf(stderr,"INPUT_ERROR explicit MEASUREMENT_SUITE=A, B, or N required\n"); return 2;
  }
  const long long W = std::strtoll(argv[5], 0, 10);
  const std::uint64_t seed = std::strtoull(argv[6], 0, 10);
  const bool requirePerfect = std::atoi(argv[7]) != 0;
  const unsigned long long trial = std::strtoull(argv[8], 0, 10);
  if ((engine != "edmonds" && engine != "gabow" && engine != "scaling") ||
      (graphKind != "general" && graphKind != "bipartite") ||
      weightMode != "file" ||
      (std::strcmp(argv[7], "0") && std::strcmp(argv[7], "1")) || trial == 0) {
    usage(argv[0]); return 2;
  }
  if (engine == "scaling" && (graphKind != "general" || suiteA || suiteN)) {
    std::fprintf(stderr, "INPUT_ERROR Scaling accepts Suite B general-graph inputs only\n");
    return 2;
  }
  if (engine == "scaling" && !requirePerfect) {
    std::fprintf(stderr, "INPUT_ERROR Scaling requires the recorded perfect-matching objective\n");
    return 2;
  }

  const BenchClock::time_point parseBegin = BenchClock::now();
  Size n = 0; std::vector<InputEdge> edges; std::string error;
  if (!(suiteA ? SuiteAMatrixMarket::readMatrixMarket(graphPath.c_str(),graphKind,&n,&edges,&error)
              : SuiteBMatrixMarket::readMatrixMarket(graphPath.c_str(),graphKind,&n,&edges,&error))) {
    std::fprintf(stderr, "INPUT_ERROR %s\n", error.c_str()); return 2;
  }
  const BenchClock::time_point parseEnd = BenchClock::now();
  const BenchClock::time_point normalizeBegin = parseEnd;
  std::vector<Size> source(edges.size()), target(edges.size());
  std::vector<long long> exactWeights(edges.size());
  std::vector<Val> weights(edges.size());
  std::uint64_t digest = 1469598103934665603ULL;
  hashWord(&digest, n); hashWord(&digest, edges.size());
  for (size_t i = 0; i < edges.size(); ++i) {
    source[i] = edges[i].u; target[i] = edges[i].v;
    exactWeights[i] = edges[i].weight;
    weights[i] = (Val)exactWeights[i];
    hashWord(&digest, source[i]); hashWord(&digest, target[i]);
    hashWord(&digest, (std::uint64_t)exactWeights[i]);
  }

  if (!expectedInput(n, edges.size(), digest)) return 2;

  const BenchClock::time_point normalizeEnd = BenchClock::now();
  const BenchClock::time_point graphBegin = normalizeEnd;
  Graph graph(n, (Size)edges.size(), source, target, weights);
  const BenchClock::time_point graphEnd = BenchClock::now();
  const double parseSeconds = std::chrono::duration<double>(parseEnd - parseBegin).count();
  const double normalizeSeconds = std::chrono::duration<double>(normalizeEnd - normalizeBegin).count();
  const double graphSeconds = std::chrono::duration<double>(graphEnd - graphBegin).count();
  const char* requestedAlgorithm = engine == "edmonds" ? "edmonds" :
    (engine == "gabow" ? "gabow" : "hybrid-figure6");
  const char* requestedBackend = engine == "edmonds" ? "gmg1986" :
    (engine == "gabow" ? "gabow2018" : "integrated-event-materialized-shell");
#ifdef SCALING_S5_FULL_KEY_DRIVER_DISABLE
  const char* requestedFullKeyDriver = engine == "scaling" ? "disabled" : "n/a";
#else
  const char* requestedFullKeyDriver = engine == "scaling" ? "enabled" : "n/a";
#endif
  const char* requestedConfiguration = engine == "scaling" ? "practical" : "production";
  // Emit and flush immutable input/build identity before entering the solver.
  // A timeout, SIGKILL, or crash must still leave enough evidence to identify
  // the exact graph and implementation that was attempted.
  std::printf("RUN_START schema=suite-b-hpc-v2 commit=%s source-state=%s build=%s "
              "engine=%s algorithm=%s backend=%s full-key-driver=%s configuration=%s "
              "graph=%s graph-kind=%s n=%lu m=%lu digest=%016llx "
              "weight-mode=%s W=%lld seed=%llu trial=%llu require-perfect=%d\n",
              HPC_SOURCE_COMMIT, HPC_SOURCE_STATE, HPC_BUILD_CONFIG,
              engine.c_str(), requestedAlgorithm, requestedBackend,
              requestedFullKeyDriver, requestedConfiguration,
              graphPath.c_str(), graphKind.c_str(),
              (unsigned long)n, (unsigned long)edges.size(),
              (unsigned long long)digest, weightMode.c_str(), W,
              (unsigned long long)seed, trial, requirePerfect ? 1 : 0);
  std::fflush(stdout);

  std::printf("FEATURES shared-d3-order=1 edmonds-publication-ownership=1 initial-dissolution-frontier=1 zero-root-cleanup-frontier=1\n");
  std::printf("MEASUREMENT schema=mwm-measurement-v1 profile=%d instrumentation=%s solver-clock=legacy-call-and-lifetime-scope counter-snapshot-in-clock=%d added-export-outside-clock=1 existing-classic-summary-in-solver=%d\n",
              MEASUREMENT_PROFILE ? 1 : 0, MEASUREMENT_MODE,
              engine == "scaling" ? 1 : 0,
              existingClassicAuditSummaryInSolver && engine != "scaling" ? 1 : 0);
  // readMatrixMarket includes its own normalization of the stored MTX rows.
  // normalize_s is the subsequent exact-weight conversion/digest/vector stage.
  // One clock pair per broad stage, never one per edge.
  const char* readerScope=suiteA?"stored-integer-compat-reader":"normalized-mtx-reader";
  std::printf("FRONTEND_TIMING schema=mwm-frontend-timing-v1 stage=pre-solve parse_s=%.9f normalize_s=%.9f graph_construct_s=%.9f scope=outside-solver parse-scope=%s normalize-scope=weight-vectors-and-digest\n",
              parseSeconds, normalizeSeconds, graphSeconds,readerScope);
  std::fflush(stdout);

  MatchingEngine matching;
  std::vector<Size> mate; Size engineCard = 0; Val engineWeight = 0;
  bool solverOk = true;
  const char* solverStatus = "success";
  const char* scalingAlgorithm = requestedAlgorithm;
  const char* scalingBackend = requestedBackend;
  const char* scalingFullKeyDriver = requestedFullKeyDriver;
  const char* scalingLeafRepresentation = "n/a";
  Size scalingSqrtN = 0, scalingTau = 0;
  int scalingFvrStage1Criterion = 0, scalingFvrStage2Criterion = 0;
  int scalingDismantleStage2Criterion = 0, scalingFinalizationCriterion = 0;
  bool scalingIncrementalShrink = false, scalingIncrementalDissolve = false;
  bool scalingPersistentSearch = false, scalingEventSearch = false;
  bool scalingLazyDualClock = false, scalingEventBatchSameTime = false;
  bool scalingEventCompactInitialization = false, scalingEventBoundaryReuse = false;
  bool scalingCriterion2FreeFrontier = false;
  bool scalingSplitFindminBoundary = false, scalingSplitFindminScanOracle = false;
  bool scalingSplitFindminGrow = false, scalingSplitFindminGrowScanOracle = false;
  bool scalingSharedSplitFindminTopology = false, scalingSplitFindminListFrontier = false;
  bool scalingDetailedScheduleTiming = false, scalingDynamicShell = false;
  bool scalingSensitivityParameters = false;
  // The frozen clock includes the local Scaling object's construction,
  // configuration readback and destruction. Preserve that scope. The single
  // POD counter snapshot below is inside it; all metric output remains outside.
  ScalingMatching::OperationCounters scalingMetrics;
#ifdef SCALING_RESTART_AUDIT
  RestartAudit::reset();
#endif
#ifdef MEASUREMENT_COUNTING
  ClassicMeasurement::reset();
  NcaMeasurement::begin(engine=="gabow");
  ScalingPhaseAudit::reset();
#endif
  const BenchClock::time_point begin = BenchClock::now();
  if (engine == "edmonds")
    matching.ComputeMaxEdgWghtMatchingEdmondsFastV2(
      graph, &mate, &engineCard, &engineWeight);
  else if (engine == "gabow")
    matching.ComputeMaxEdgWghtMatchingGabow(
      graph, &mate, &engineCard, &engineWeight);
  else {
    ScalingMatching scaling;
    solverOk = scaling.computeHybrid(graph, &mate, &engineCard, &engineWeight);
    solverStatus = ScalingMatching::statusName(scaling.lastStatus());
    const ScalingMatching::RunConfiguration cfg = scaling.runConfiguration();
    scalingAlgorithm = ScalingMatching::algorithmName(cfg.algorithm);
    scalingBackend = cfg.backend;
    scalingLeafRepresentation = ScalingMatching::leafRepresentationName();
#ifdef SCALING_S5_FULL_KEY_DRIVER_DISABLE
    scalingFullKeyDriver = "disabled";
#else
    scalingFullKeyDriver = "enabled";
#endif
    scalingSqrtN = cfg.sqrtN;
    scalingTau = cfg.tau;
    scalingFvrStage1Criterion = cfg.fvrStage1Criterion;
    scalingFvrStage2Criterion = cfg.fvrStage2Criterion;
    scalingDismantleStage2Criterion = cfg.dismantleStage2Criterion;
    scalingFinalizationCriterion = cfg.finalizationCriterion;
    scalingIncrementalShrink = cfg.incrementalShrink;
    scalingIncrementalDissolve = cfg.incrementalDissolve;
    scalingPersistentSearch = cfg.persistentSearch;
    scalingEventSearch = cfg.eventSearch;
    scalingLazyDualClock = cfg.lazyDualClock;
    scalingEventBatchSameTime = cfg.eventBatchSameTime;
    scalingEventCompactInitialization = cfg.eventCompactInitialization;
    scalingEventBoundaryReuse = cfg.eventBoundaryReuse;
    scalingCriterion2FreeFrontier = cfg.eventCriterion2FreeFrontier;
    scalingSplitFindminBoundary = cfg.eventSplitFindminBoundary;
    scalingSplitFindminScanOracle = cfg.eventSplitFindminScanOracle;
    scalingSplitFindminGrow = cfg.eventSplitFindminGrow;
    scalingSplitFindminGrowScanOracle = cfg.eventSplitFindminGrowScanOracle;
    scalingSharedSplitFindminTopology = cfg.eventSharedSplitFindminTopology;
    scalingSplitFindminListFrontier = cfg.eventSplitFindminListFrontier;
    scalingDetailedScheduleTiming = cfg.detailedScheduleTiming;
    scalingDynamicShell = cfg.dynamicShell;
    scalingSensitivityParameters = cfg.sensitivityParameters;
    scalingMetrics = scaling.operationCounters();
  }
  const double seconds = std::chrono::duration<double>(
    BenchClock::now() - begin).count();

  const BenchClock::time_point validationBegin = BenchClock::now();
  Size mutual = 0, asymmetric = 0;
  for (Size v = 0; v < n; ++v) {
    const Size m = v < mate.size() ? mate[v] : cNullItm;
    if (m == cNullItm) continue;
    if (m >= n || m == v) { ++asymmetric; continue; }
    if (m < mate.size() && mate[m] == v) {
      if (v < m) ++mutual;
    } else {
      ++asymmetric;
    }
  }
  long long exactWeight = 0;
  Size matchedInputEdges = 0;
  for (size_t i = 0; i < edges.size(); ++i)
    if (source[i] < mate.size() && target[i] < mate.size() &&
        mate[source[i]] == target[i] && mate[target[i]] == source[i]) {
      exactWeight += exactWeights[i];
      ++matchedInputEdges;
    }
  const long double engineRounded = std::llround((long double)engineWeight);
  const bool integralEngineWeight =
    std::fabs((long double)engineWeight - engineRounded) <= 1e-7L;
  const bool weightAgrees = integralEngineWeight &&
    engineRounded == (long double)exactWeight;
  const bool valid = solverOk && mate.size() == n && asymmetric == 0 && mutual == engineCard &&
    matchedInputEdges == mutual && weightAgrees;
  const bool perfect = valid && mutual * 2 == n;
  const bool accepted = valid && (!requirePerfect || perfect);
  const double validationSeconds = std::chrono::duration<double>(
    BenchClock::now() - validationBegin).count();

  std::printf("FRONTEND_TIMING schema=mwm-frontend-timing-v1 stage=post-validation parse_s=%.9f normalize_s=%.9f graph_construct_s=%.9f validation_s=%.9f scope=outside-solver parse-scope=%s normalize-scope=weight-vectors-and-digest validation-scope=mate-reciprocity-edge-weight-and-perfectness\n",
              parseSeconds, normalizeSeconds, graphSeconds, validationSeconds,readerScope);

  std::printf("RUN schema=suite-b-hpc-v2 commit=%s source-state=%s build=%s engine=%s graph=%s "
              "graph-kind=%s n=%lu m=%lu digest=%016llx weight-mode=%s "
              "W=%lld seed=%llu trial=%llu require-perfect=%d "
              "algorithm=%s backend=%s full-key-driver=%s configuration=%s "
              "sqrtN=%lu tau=%lu leaf-representation=%s "
              "fvr-stage1-criterion=%d fvr-stage2-criterion=%d "
              "dismantle-stage2-criterion=%d finalization-criterion=%d "
              "incremental-shrink=%d incremental-dissolve=%d "
              "persistent-search=%d event-search=%d lazy-dual-clock=%d "
              "event-batch-same-time=%d event-compact-initialization=%d "
              "event-boundary-reuse=%d criterion2-free-frontier=%d "
              "split-findmin-boundary=%d split-findmin-scan-oracle=%d "
              "split-findmin-grow=%d split-findmin-grow-scan-oracle=%d "
              "shared-split-findmin-topology=%d split-findmin-list-frontier=%d "
              "detailed-schedule-timing=%d dynamic-shell=%d "
              "sensitivity-parameters=%d\n",
              HPC_SOURCE_COMMIT, HPC_SOURCE_STATE, HPC_BUILD_CONFIG,
              engine.c_str(), graphPath.c_str(),
              graphKind.c_str(),
              (unsigned long)n, (unsigned long)edges.size(),
              (unsigned long long)digest, weightMode.c_str(), W,
              (unsigned long long)seed, trial, requirePerfect ? 1 : 0,
              scalingAlgorithm, scalingBackend, scalingFullKeyDriver,
              requestedConfiguration,
              (unsigned long)scalingSqrtN, (unsigned long)scalingTau,
              scalingLeafRepresentation,
              scalingFvrStage1Criterion, scalingFvrStage2Criterion,
              scalingDismantleStage2Criterion, scalingFinalizationCriterion,
              scalingIncrementalShrink ? 1 : 0,
              scalingIncrementalDissolve ? 1 : 0,
              scalingPersistentSearch ? 1 : 0, scalingEventSearch ? 1 : 0,
              scalingLazyDualClock ? 1 : 0,
              scalingEventBatchSameTime ? 1 : 0,
              scalingEventCompactInitialization ? 1 : 0,
              scalingEventBoundaryReuse ? 1 : 0,
              scalingCriterion2FreeFrontier ? 1 : 0,
              scalingSplitFindminBoundary ? 1 : 0,
              scalingSplitFindminScanOracle ? 1 : 0,
              scalingSplitFindminGrow ? 1 : 0,
              scalingSplitFindminGrowScanOracle ? 1 : 0,
              scalingSharedSplitFindminTopology ? 1 : 0,
              scalingSplitFindminListFrontier ? 1 : 0,
              scalingDetailedScheduleTiming ? 1 : 0,
              scalingDynamicShell ? 1 : 0,
              scalingSensitivityParameters ? 1 : 0);
  const char* resultStatus = accepted ? "success" :
    (!solverOk ? solverStatus : (valid ? "nonperfect" : "invalid-result"));
  std::printf("RESULT status=%s solver-status=%s wall=%.6f card=%lu mutual=%lu "
              "matched-input-edges=%lu asymmetric=%lu perfect=%d "
              "exact-weight=%lld engine-weight=%.17g weight-agrees=%d\n",
              resultStatus, solverStatus,
              seconds, (unsigned long)engineCard, (unsigned long)mutual,
              (unsigned long)matchedInputEdges, (unsigned long)asymmetric,
              perfect ? 1 : 0, exactWeight, (double)engineWeight,
              weightAgrees ? 1 : 0);
  std::fflush(stdout);
  if (!printPeakMemory()) return 4;
  std::uint64_t mateHash=1469598103934665603ULL;
  hashWord(&mateHash,n);
  for(Size value:mate) hashWord(&mateHash,(std::uint64_t)value);
  std::printf("MATCHING_SIGNATURE schema=full-mate-hash-v1 algorithm=fnv1a64 hash=%016llx n=%llu card=%llu\n",
    (unsigned long long)mateHash,(unsigned long long)n,(unsigned long long)engineCard);
  if (engine == "scaling") {
    MeasurementMetrics::print(scalingMetrics);
#ifdef SCALING_RESTART_AUDIT
    RestartAudit::print();
#endif
#ifdef MEASUREMENT_COUNTING
    ScalingPhaseAudit::print();
#endif
  }
#ifdef MEASUREMENT_COUNTING
  else { ClassicMeasurement::print(); NcaMeasurement::print(); }
#endif
  if (!writeOptionalMates(mate)) return 4;
  std::fflush(stdout);
  return accepted ? 0 : 3;
}
