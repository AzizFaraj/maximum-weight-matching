// Exhaustive exported inventory of ScalingMatching::OperationCounters.
// Output only after the solver clock has stopped; no per-edge I/O is added.
#ifndef MEASUREMENT_SCALING_METRICS_H
#define MEASUREMENT_SCALING_METRICS_H
#include <cstdio>
#include <cstring>
#include "ScalingMatching.h"

namespace Matchbox {
namespace MeasurementMetrics {
typedef unsigned long long ScalingMatching::OperationCounters::*CounterMember;
struct Descriptor { const char* name; CounterMember member; };

inline const char* availability(const char* name) {
#if defined(MEASUREMENT_COUNTING) && !defined(MEASUREMENT_COARSE_TIMING)
  if(std::strstr(name,"Nanoseconds")) return "disabled";
#endif
#ifndef EVENT_OFFER_AUDIT
  if (std::strncmp(name, "eventEdge", 9) == 0) return "disabled";
#endif
#ifndef EVENT_OWNER_MIN_AUDIT
  if (std::strncmp(name, "eventOwner", 10) == 0) return "disabled";
#endif
#ifndef SCALING_DETAILED_SCHEDULE_TIMING
  if (std::strcmp(name, "eventSchedulingNanoseconds") == 0) return "disabled";
#endif
#ifndef EVENT_S5_TARGET_KEY_SHADOW
  if (std::strncmp(name, "s5Target", 8) == 0) return "disabled";
#endif
#ifndef EVENT_FRESH_ROW_FRONTIER_AUDIT
  if (std::strncmp(name, "freshRowAudit", 13) == 0) return "disabled";
#endif
#ifndef S5_TARGET_INIT_PROFILE
  if (std::strncmp(name, "s5TargetInit", 12) == 0 &&
      std::strstr(name, "Nanoseconds")) return "disabled";
#endif
#ifndef SCALING_EVENT_INVARIANTS_EVERY_EVENT
  if (std::strncmp(name, "eventInvariant", 14) == 0) return "disabled";
#endif
  return "measured";
}

inline void print(const ScalingMatching::OperationCounters& c) {
  static const Descriptor metrics[] = {
    {"edgeScans", &ScalingMatching::OperationCounters::edgeScans},
    {"queueInsertions", &ScalingMatching::OperationCounters::queueInsertions},
    {"queuePops", &ScalingMatching::OperationCounters::queuePops},
    {"bucketQueueInsertions", &ScalingMatching::OperationCounters::bucketQueueInsertions},
    {"heapQueueInsertions", &ScalingMatching::OperationCounters::heapQueueInsertions},
    {"bucketQueuePops", &ScalingMatching::OperationCounters::bucketQueuePops},
    {"heapQueuePops", &ScalingMatching::OperationCounters::heapQueuePops},
    {"splitFindminWork", &ScalingMatching::OperationCounters::splitFindminWork},
    {"augmentations", &ScalingMatching::OperationCounters::augmentations},
    {"dualUnits", &ScalingMatching::OperationCounters::dualUnits},
    {"blossomFormations", &ScalingMatching::OperationCounters::blossomFormations},
    {"blossomDissolutions", &ScalingMatching::OperationCounters::blossomDissolutions},
    {"boundaryChanges", &ScalingMatching::OperationCounters::boundaryChanges},
    {"absorptionHalts", &ScalingMatching::OperationCounters::absorptionHalts},
    {"shellAugmentationHalts", &ScalingMatching::OperationCounters::shellAugmentationHalts},
    {"shellOutermostDissolutionHalts", &ScalingMatching::OperationCounters::shellOutermostDissolutionHalts},
    {"dismantleStage1AllDissolvedExits", &ScalingMatching::OperationCounters::dismantleStage1AllDissolvedExits},
    {"dismantleStage1SingletonExits", &ScalingMatching::OperationCounters::dismantleStage1SingletonExits},
    {"dismantleStage2Calls", &ScalingMatching::OperationCounters::dismantleStage2Calls},
    {"shellMcmNanoseconds", &ScalingMatching::OperationCounters::shellMcmNanoseconds},
    {"shellSearchNanoseconds", &ScalingMatching::OperationCounters::shellSearchNanoseconds},
    {"searchInitializations", &ScalingMatching::OperationCounters::searchInitializations},
    {"shellSearchCalls", &ScalingMatching::OperationCounters::shellSearchCalls},
    {"shellBoundaryConfigurations", &ScalingMatching::OperationCounters::shellBoundaryConfigurations},
    {"shellMaskVertices", &ScalingMatching::OperationCounters::shellMaskVertices},
    {"shellMaskNanoseconds", &ScalingMatching::OperationCounters::shellMaskNanoseconds},
    {"shellMcmPhaseNanoseconds", &ScalingMatching::OperationCounters::shellMcmPhaseNanoseconds},
    {"shellMcmCalls", &ScalingMatching::OperationCounters::shellMcmCalls},
    {"shellMcmPasses", &ScalingMatching::OperationCounters::shellMcmPasses},
    {"shellMcmAugmentingPhases", &ScalingMatching::OperationCounters::shellMcmAugmentingPhases},
    {"shellMcmCertificationPhases", &ScalingMatching::OperationCounters::shellMcmCertificationPhases},
    {"shellMcmPhaseAugmentations", &ScalingMatching::OperationCounters::shellMcmPhaseAugmentations},
    {"shellMcmMaxPhaseAugmentations", &ScalingMatching::OperationCounters::shellMcmMaxPhaseAugmentations},
    {"shellMcmInitialScanNanoseconds", &ScalingMatching::OperationCounters::shellMcmInitialScanNanoseconds},
    {"shellMcmGreedyNanoseconds", &ScalingMatching::OperationCounters::shellMcmGreedyNanoseconds},
    {"shellMcmAugmentSearchNanoseconds", &ScalingMatching::OperationCounters::shellMcmAugmentSearchNanoseconds},
    {"shellMcmCertificationNanoseconds", &ScalingMatching::OperationCounters::shellMcmCertificationNanoseconds},
    {"shellMcmRootFilterNanoseconds", &ScalingMatching::OperationCounters::shellMcmRootFilterNanoseconds},
    {"shellMcmAuditNanoseconds", &ScalingMatching::OperationCounters::shellMcmAuditNanoseconds},
    {"shellDualAdjustmentNanoseconds", &ScalingMatching::OperationCounters::shellDualAdjustmentNanoseconds},
    {"shellDualVertexVisits", &ScalingMatching::OperationCounters::shellDualVertexVisits},
    {"zeroRootCleanupNanoseconds", &ScalingMatching::OperationCounters::zeroRootCleanupNanoseconds},
    {"zeroRootCleanupCalls", &ScalingMatching::OperationCounters::zeroRootCleanupCalls},
    {"zeroRootCleanupNodeVisits", &ScalingMatching::OperationCounters::zeroRootCleanupNodeVisits},
    {"zeroRootCleanupFrontierCalls", &ScalingMatching::OperationCounters::zeroRootCleanupFrontierCalls},
    {"zeroRootCleanupPasses", &ScalingMatching::OperationCounters::zeroRootCleanupPasses},
    {"zeroRootCleanupOracleChecks", &ScalingMatching::OperationCounters::zeroRootCleanupOracleChecks},
    {"zeroRootCleanupOracleNodeVisits", &ScalingMatching::OperationCounters::zeroRootCleanupOracleNodeVisits},
    {"zeroRootCleanupDissolutions", &ScalingMatching::OperationCounters::zeroRootCleanupDissolutions},
    {"zeroRootCleanupOrderDigest", &ScalingMatching::OperationCounters::zeroRootCleanupOrderDigest},
    {"dismantleNanoseconds", &ScalingMatching::OperationCounters::dismantleNanoseconds},
    {"dismantleChainNanoseconds", &ScalingMatching::OperationCounters::dismantleChainNanoseconds},
    {"dismantleFreeCountNanoseconds", &ScalingMatching::OperationCounters::dismantleFreeCountNanoseconds},
    {"dismantleShellNanoseconds", &ScalingMatching::OperationCounters::dismantleShellNanoseconds},
    {"dismantleProgressNanoseconds", &ScalingMatching::OperationCounters::dismantleProgressNanoseconds},
    {"dismantleCalls", &ScalingMatching::OperationCounters::dismantleCalls},
    {"dismantleIterations", &ScalingMatching::OperationCounters::dismantleIterations},
    {"eventCriterion1Searches", &ScalingMatching::OperationCounters::eventCriterion1Searches},
    {"eventCriterion2Searches", &ScalingMatching::OperationCounters::eventCriterion2Searches},
    {"eventCriterion3Searches", &ScalingMatching::OperationCounters::eventCriterion3Searches},
    {"eventSearchNanoseconds", &ScalingMatching::OperationCounters::eventSearchNanoseconds},
    {"eventSchedulingNanoseconds", &ScalingMatching::OperationCounters::eventSchedulingNanoseconds},
    {"eventForestInitializationNanoseconds", &ScalingMatching::OperationCounters::eventForestInitializationNanoseconds},
    {"eventFreeDiscoveryNanoseconds", &ScalingMatching::OperationCounters::eventFreeDiscoveryNanoseconds},
    {"eventLabelResetNanoseconds", &ScalingMatching::OperationCounters::eventLabelResetNanoseconds},
    {"eventRootInitializationNanoseconds", &ScalingMatching::OperationCounters::eventRootInitializationNanoseconds},
    {"eventSfmInitializationNanoseconds", &ScalingMatching::OperationCounters::eventSfmInitializationNanoseconds},
    {"eventTargetKeyInitializationNanoseconds", &ScalingMatching::OperationCounters::eventTargetKeyInitializationNanoseconds},
    {"eventLazyInitializationNanoseconds", &ScalingMatching::OperationCounters::eventLazyInitializationNanoseconds},
    {"s5TargetInitFrontierNanoseconds", &ScalingMatching::OperationCounters::s5TargetInitFrontierNanoseconds},
    {"s5TargetInitTargetsNanoseconds", &ScalingMatching::OperationCounters::s5TargetInitTargetsNanoseconds},
    {"s5TargetInitOwnersNanoseconds", &ScalingMatching::OperationCounters::s5TargetInitOwnersNanoseconds},
    {"s5TargetInitTokensNanoseconds", &ScalingMatching::OperationCounters::s5TargetInitTokensNanoseconds},
    {"s5TargetInitResizeNanoseconds", &ScalingMatching::OperationCounters::s5TargetInitResizeNanoseconds},
    {"s5TargetInitFreshNanoseconds", &ScalingMatching::OperationCounters::s5TargetInitFreshNanoseconds},
    {"s5TargetInitRootsNanoseconds", &ScalingMatching::OperationCounters::s5TargetInitRootsNanoseconds},
    {"s5TargetInitTargetVisits", &ScalingMatching::OperationCounters::s5TargetInitTargetVisits},
    {"s5TargetInitOwnerVisits", &ScalingMatching::OperationCounters::s5TargetInitOwnerVisits},
    {"s5TargetInitTokenVisits", &ScalingMatching::OperationCounters::s5TargetInitTokenVisits},
    {"s5TargetInitRootVisits", &ScalingMatching::OperationCounters::s5TargetInitRootVisits},
    {"eventInitializationNodeVisits", &ScalingMatching::OperationCounters::eventInitializationNodeVisits},
    {"eventInitializationNodesReset", &ScalingMatching::OperationCounters::eventInitializationNodesReset},
    {"eventInitializationDormantDeferrals", &ScalingMatching::OperationCounters::eventInitializationDormantDeferrals},
    {"eventDissolutionResetCandidates", &ScalingMatching::OperationCounters::eventDissolutionResetCandidates},
    {"eventScaleResetCandidates", &ScalingMatching::OperationCounters::eventScaleResetCandidates},
    {"eventInitializationFreeCandidates", &ScalingMatching::OperationCounters::eventInitializationFreeCandidates},
    {"eventInitializationRoots", &ScalingMatching::OperationCounters::eventInitializationRoots},
    {"eventInitialDissolutionSearches", &ScalingMatching::OperationCounters::eventInitialDissolutionSearches},
    {"eventInitialDissolutionNodeVisits", &ScalingMatching::OperationCounters::eventInitialDissolutionNodeVisits},
    {"eventInitialDissolutionCandidates", &ScalingMatching::OperationCounters::eventInitialDissolutionCandidates},
    {"eventInitialDissolutionFrontierSearches", &ScalingMatching::OperationCounters::eventInitialDissolutionFrontierSearches},
    {"eventInitialDissolutionFullScans", &ScalingMatching::OperationCounters::eventInitialDissolutionFullScans},
    {"eventInitialDissolutionOracleChecks", &ScalingMatching::OperationCounters::eventInitialDissolutionOracleChecks},
    {"eventInitialDissolutionOracleNodeVisits", &ScalingMatching::OperationCounters::eventInitialDissolutionOracleNodeVisits},
    {"eventFreeCandidateFullScans", &ScalingMatching::OperationCounters::eventFreeCandidateFullScans},
    {"eventFreeCandidateCacheHits", &ScalingMatching::OperationCounters::eventFreeCandidateCacheHits},
    {"eventFreeCandidateVerticesExamined", &ScalingMatching::OperationCounters::eventFreeCandidateVerticesExamined},
    {"eventCriterion2AdjustmentOnlyReturns", &ScalingMatching::OperationCounters::eventCriterion2AdjustmentOnlyReturns},
    {"eventCriterion2ZeroDualAugmentReturns", &ScalingMatching::OperationCounters::eventCriterion2ZeroDualAugmentReturns},
    {"eventCriterion2AdjustmentToZeroAugmentPairs", &ScalingMatching::OperationCounters::eventCriterion2AdjustmentToZeroAugmentPairs},
    {"eventBoundaryReuseHits", &ScalingMatching::OperationCounters::eventBoundaryReuseHits},
    {"eventBoundaryReuseMisses", &ScalingMatching::OperationCounters::eventBoundaryReuseMisses},
    {"eventBoundaryEventsSaved", &ScalingMatching::OperationCounters::eventBoundaryEventsSaved},
    {"eventBoundaryMaxEventsSaved", &ScalingMatching::OperationCounters::eventBoundaryMaxEventsSaved},
    {"dissolutionNanoseconds", &ScalingMatching::OperationCounters::dissolutionNanoseconds},
    {"dissolutionRelinkNanoseconds", &ScalingMatching::OperationCounters::dissolutionRelinkNanoseconds},
    {"blossomRotationNanoseconds", &ScalingMatching::OperationCounters::blossomRotationNanoseconds},
    {"blossomRotationCalls", &ScalingMatching::OperationCounters::blossomRotationCalls},
    {"blossomRotationParentSteps", &ScalingMatching::OperationCounters::blossomRotationParentSteps},
    {"blossomRotationFrames", &ScalingMatching::OperationCounters::blossomRotationFrames},
    {"blossomRotationMaxDepth", &ScalingMatching::OperationCounters::blossomRotationMaxDepth},
    {"blossomRotationNoopCalls", &ScalingMatching::OperationCounters::blossomRotationNoopCalls},
    {"eventUsefulPops", &ScalingMatching::OperationCounters::eventUsefulPops},
    {"eventStaleOwnerPops", &ScalingMatching::OperationCounters::eventStaleOwnerPops},
    {"eventStaleRolePops", &ScalingMatching::OperationCounters::eventStaleRolePops},
    {"eventInternalPops", &ScalingMatching::OperationCounters::eventInternalPops},
    {"eventIneligiblePops", &ScalingMatching::OperationCounters::eventIneligiblePops},
    {"eventControlPops", &ScalingMatching::OperationCounters::eventControlPops},
    {"eventEdgeOffers", &ScalingMatching::OperationCounters::eventEdgeOffers},
    {"eventEdgeFreshOffers", &ScalingMatching::OperationCounters::eventEdgeFreshOffers},
    {"eventEdgeTransitionOffers", &ScalingMatching::OperationCounters::eventEdgeTransitionOffers},
    {"eventEdgeShellRejects", &ScalingMatching::OperationCounters::eventEdgeShellRejects},
    {"eventEdgeInternalRejects", &ScalingMatching::OperationCounters::eventEdgeInternalRejects},
    {"eventEdgeOddRejects", &ScalingMatching::OperationCounters::eventEdgeOddRejects},
    {"eventEdgeFreshDedupRejects", &ScalingMatching::OperationCounters::eventEdgeFreshDedupRejects},
    {"eventEdgeNoEventRejects", &ScalingMatching::OperationCounters::eventEdgeNoEventRejects},
    {"eventEdgeCandidates", &ScalingMatching::OperationCounters::eventEdgeCandidates},
    {"eventEdgeImmediateCandidates", &ScalingMatching::OperationCounters::eventEdgeImmediateCandidates},
    {"eventEdgeBudgetDrops", &ScalingMatching::OperationCounters::eventEdgeBudgetDrops},
    {"eventEdgeBoundaryCoalesced", &ScalingMatching::OperationCounters::eventEdgeBoundaryCoalesced},
    {"eventEdgeSeedMarkersAvoided", &ScalingMatching::OperationCounters::eventEdgeSeedMarkersAvoided},
    {"eventOwnerMinOwners", &ScalingMatching::OperationCounters::eventOwnerMinOwners},
    {"eventOwnerMinPayloads", &ScalingMatching::OperationCounters::eventOwnerMinPayloads},
    {"eventOwnerMinReplacements", &ScalingMatching::OperationCounters::eventOwnerMinReplacements},
    {"eventOwnerMinLaterRejected", &ScalingMatching::OperationCounters::eventOwnerMinLaterRejected},
    {"eventOwnerMinMaxPayloadsPerSearch", &ScalingMatching::OperationCounters::eventOwnerMinMaxPayloadsPerSearch},
    {"eventOwnerFutureMatchedGrow", &ScalingMatching::OperationCounters::eventOwnerFutureMatchedGrow},
    {"eventOwnerFutureMatchedBlossom", &ScalingMatching::OperationCounters::eventOwnerFutureMatchedBlossom},
    {"eventOwnerFutureDissolve", &ScalingMatching::OperationCounters::eventOwnerFutureDissolve},
    {"eventOwnerFutureOtherControl", &ScalingMatching::OperationCounters::eventOwnerFutureOtherControl},
    {"eventOwnerPayloadChecks", &ScalingMatching::OperationCounters::eventOwnerPayloadChecks},
    {"eventOwnerPayloadFailures", &ScalingMatching::OperationCounters::eventOwnerPayloadFailures},
    {"eventOwnerBoundaryPayloads", &ScalingMatching::OperationCounters::eventOwnerBoundaryPayloads},
    {"eventOwnerBoundaryExpired", &ScalingMatching::OperationCounters::eventOwnerBoundaryExpired},
    {"eventOwnerBoundaryStaleOwner", &ScalingMatching::OperationCounters::eventOwnerBoundaryStaleOwner},
    {"eventOwnerBoundaryStaleRole", &ScalingMatching::OperationCounters::eventOwnerBoundaryStaleRole},
    {"eventOwnerFutureMaxMatched", &ScalingMatching::OperationCounters::eventOwnerFutureMaxMatched},
    {"eventOwnerFutureMaxControl", &ScalingMatching::OperationCounters::eventOwnerFutureMaxControl},
    {"eventOwnerBoundaryMatched", &ScalingMatching::OperationCounters::eventOwnerBoundaryMatched},
    {"eventOwnerBoundaryMatchedExpired", &ScalingMatching::OperationCounters::eventOwnerBoundaryMatchedExpired},
    {"eventOwnerBoundaryControl", &ScalingMatching::OperationCounters::eventOwnerBoundaryControl},
    {"eventOwnerBoundaryControlExpired", &ScalingMatching::OperationCounters::eventOwnerBoundaryControlExpired},
    {"matchedGrowTransitions", &ScalingMatching::OperationCounters::matchedGrowTransitions},
    {"matchedGrowIneligible", &ScalingMatching::OperationCounters::matchedGrowIneligible},
    {"matchedGrowDelayOne", &ScalingMatching::OperationCounters::matchedGrowDelayOne},
    {"matchedGrowDelayTwo", &ScalingMatching::OperationCounters::matchedGrowDelayTwo},
    {"matchedGrowDelayOther", &ScalingMatching::OperationCounters::matchedGrowDelayOther},
    {"algorithmFallbackAttempts", &ScalingMatching::OperationCounters::algorithmFallbackAttempts},
    {"dissolutionRelinkFailures", &ScalingMatching::OperationCounters::dissolutionRelinkFailures},
    {"malformedFreeRootAttempts", &ScalingMatching::OperationCounters::malformedFreeRootAttempts},
    {"postInitializationFullReseeds", &ScalingMatching::OperationCounters::postInitializationFullReseeds},
    {"dissolutionBoundaryScans", &ScalingMatching::OperationCounters::dissolutionBoundaryScans},
    {"dynamicDissolutionReconstructions", &ScalingMatching::OperationCounters::dynamicDissolutionReconstructions},
    {"dynamicDissolutionReconstructionChildren", &ScalingMatching::OperationCounters::dynamicDissolutionReconstructionChildren},
    {"dynamicDissolutionReconstructionVertices", &ScalingMatching::OperationCounters::dynamicDissolutionReconstructionVertices},
    {"dynamicDissolutionReconstructionScans", &ScalingMatching::OperationCounters::dynamicDissolutionReconstructionScans},
    {"dynamicDissolutionReconstructionNanoseconds", &ScalingMatching::OperationCounters::dynamicDissolutionReconstructionNanoseconds},
    {"dissolutionTimestampTransfers", &ScalingMatching::OperationCounters::dissolutionTimestampTransfers},
    {"dissolutionRetainedBaseLeaves", &ScalingMatching::OperationCounters::dissolutionRetainedBaseLeaves},
    {"dissolutionContainmentSteps", &ScalingMatching::OperationCounters::dissolutionContainmentSteps},
    {"dualMaterializations", &ScalingMatching::OperationCounters::dualMaterializations},
    {"lazyDualVertexActivations", &ScalingMatching::OperationCounters::lazyDualVertexActivations},
    {"lazyDualNodeActivations", &ScalingMatching::OperationCounters::lazyDualNodeActivations},
    {"lazyDualVerticesMaterialized", &ScalingMatching::OperationCounters::lazyDualVerticesMaterialized},
    {"lazyDualNodesMaterialized", &ScalingMatching::OperationCounters::lazyDualNodesMaterialized},
    {"eventBatchedAugmentations", &ScalingMatching::OperationCounters::eventBatchedAugmentations},
    {"eventInvariantChecks", &ScalingMatching::OperationCounters::eventInvariantChecks},
    {"eventInvariantFailures", &ScalingMatching::OperationCounters::eventInvariantFailures},
    {"sfmBoundaryQueries", &ScalingMatching::OperationCounters::sfmBoundaryQueries},
    {"sfmBoundaryExact", &ScalingMatching::OperationCounters::sfmBoundaryExact},
    {"sfmBoundaryStale", &ScalingMatching::OperationCounters::sfmBoundaryStale},
    {"sfmBoundaryTooLow", &ScalingMatching::OperationCounters::sfmBoundaryTooLow},
    {"sfmBoundaryTooHigh", &ScalingMatching::OperationCounters::sfmBoundaryTooHigh},
    {"sfmBoundaryInvalidOwner", &ScalingMatching::OperationCounters::sfmBoundaryInvalidOwner},
    {"sfmBoundaryKeyDrift", &ScalingMatching::OperationCounters::sfmBoundaryKeyDrift},
    {"sfmBoundaryInternalKey", &ScalingMatching::OperationCounters::sfmBoundaryInternalKey},
    {"sfmBoundaryUnexplainedLow", &ScalingMatching::OperationCounters::sfmBoundaryUnexplainedLow},
    {"sfmBoundaryTopologyLeak", &ScalingMatching::OperationCounters::sfmBoundaryTopologyLeak},
    {"sfmBoundaryMissingSource", &ScalingMatching::OperationCounters::sfmBoundaryMissingSource},
    {"sfmBoundaryRepairs", &ScalingMatching::OperationCounters::sfmBoundaryRepairs},
    {"sfmBoundaryRepairScans", &ScalingMatching::OperationCounters::sfmBoundaryRepairScans},
    {"sfmBoundaryRepairFailures", &ScalingMatching::OperationCounters::sfmBoundaryRepairFailures},
    {"sfmInitializations", &ScalingMatching::OperationCounters::sfmInitializations},
    {"sfmMergeTopologyFailures", &ScalingMatching::OperationCounters::sfmMergeTopologyFailures},
    {"sfmSplitTopologyFailures", &ScalingMatching::OperationCounters::sfmSplitTopologyFailures},
    {"sfmInitialLists", &ScalingMatching::OperationCounters::sfmInitialLists},
    {"sfmInitialPivots", &ScalingMatching::OperationCounters::sfmInitialPivots},
    {"sfmFormationTopologyNoops", &ScalingMatching::OperationCounters::sfmFormationTopologyNoops},
    {"sfmActualSplits", &ScalingMatching::OperationCounters::sfmActualSplits},
    {"sfmGrowSetCalls", &ScalingMatching::OperationCounters::sfmGrowSetCalls},
    {"sfmGrowSetNoops", &ScalingMatching::OperationCounters::sfmGrowSetNoops},
    {"sfmGrowSetAncestorVisits", &ScalingMatching::OperationCounters::sfmGrowSetAncestorVisits},
    {"sfmGrowDecreaseCalls", &ScalingMatching::OperationCounters::sfmGrowDecreaseCalls},
    {"sfmGrowDecreaseAncestorVisits", &ScalingMatching::OperationCounters::sfmGrowDecreaseAncestorVisits},
    {"sfmGrowDecreaseImmediateStops", &ScalingMatching::OperationCounters::sfmGrowDecreaseImmediateStops},
    {"sfmGrowResetNodeVisits", &ScalingMatching::OperationCounters::sfmGrowResetNodeVisits},
    {"s5TargetKeyInitializations", &ScalingMatching::OperationCounters::s5TargetKeyInitializations},
    {"s5TargetKeyOffers", &ScalingMatching::OperationCounters::s5TargetKeyOffers},
    {"s5TargetKeyDecreases", &ScalingMatching::OperationCounters::s5TargetKeyDecreases},
    {"s5TargetKeySeedOffers", &ScalingMatching::OperationCounters::s5TargetKeySeedOffers},
    {"s5TargetKeySeedDecreases", &ScalingMatching::OperationCounters::s5TargetKeySeedDecreases},
    {"s5TargetKeyVertexChecks", &ScalingMatching::OperationCounters::s5TargetKeyVertexChecks},
    {"s5TargetKeyVertexExact", &ScalingMatching::OperationCounters::s5TargetKeyVertexExact},
    {"s5TargetKeyVertexTooLow", &ScalingMatching::OperationCounters::s5TargetKeyVertexTooLow},
    {"s5TargetKeyVertexTooHigh", &ScalingMatching::OperationCounters::s5TargetKeyVertexTooHigh},
    {"s5TargetKeyListChecks", &ScalingMatching::OperationCounters::s5TargetKeyListChecks},
    {"s5TargetKeyListExact", &ScalingMatching::OperationCounters::s5TargetKeyListExact},
    {"s5TargetKeyListTooLow", &ScalingMatching::OperationCounters::s5TargetKeyListTooLow},
    {"s5TargetKeyListTooHigh", &ScalingMatching::OperationCounters::s5TargetKeyListTooHigh},
    {"s5TargetKeyInvalidSource", &ScalingMatching::OperationCounters::s5TargetKeyInvalidSource},
    {"s5TargetKeyRepairs", &ScalingMatching::OperationCounters::s5TargetKeyRepairs},
    {"s5TargetKeyRepairIncidences", &ScalingMatching::OperationCounters::s5TargetKeyRepairIncidences},
    {"s5TargetKeyMissingRepairs", &ScalingMatching::OperationCounters::s5TargetKeyMissingRepairs},
    {"s5TargetKeyOwnerTransfers", &ScalingMatching::OperationCounters::s5TargetKeyOwnerTransfers},
    {"s5TargetKeyDissolveResets", &ScalingMatching::OperationCounters::s5TargetKeyDissolveResets},
    {"s5TargetKeyRetiredTrees", &ScalingMatching::OperationCounters::s5TargetKeyRetiredTrees},
    {"s5TargetKeyRetiredVertices", &ScalingMatching::OperationCounters::s5TargetKeyRetiredVertices},
    {"s5TargetKeyTransitionReveals", &ScalingMatching::OperationCounters::s5TargetKeyTransitionReveals},
    {"s5TargetKeyTransitionRevealIncidences", &ScalingMatching::OperationCounters::s5TargetKeyTransitionRevealIncidences},
    {"s5TargetKeyInvalidRange", &ScalingMatching::OperationCounters::s5TargetKeyInvalidRange},
    {"s5TargetKeyInvalidOwnerChange", &ScalingMatching::OperationCounters::s5TargetKeyInvalidOwnerChange},
    {"s5TargetKeyInvalidInternal", &ScalingMatching::OperationCounters::s5TargetKeyInvalidInternal},
    {"s5TargetKeyInvalidTargetInterval", &ScalingMatching::OperationCounters::s5TargetKeyInvalidTargetInterval},
    {"s5TargetKeyInvalidMatchingRole", &ScalingMatching::OperationCounters::s5TargetKeyInvalidMatchingRole},
    {"s5TargetKeyInvalidSourceRole", &ScalingMatching::OperationCounters::s5TargetKeyInvalidSourceRole},
    {"s5TargetMinEventsScheduled", &ScalingMatching::OperationCounters::s5TargetMinEventsScheduled},
    {"s5TargetMinEventsPopped", &ScalingMatching::OperationCounters::s5TargetMinEventsPopped},
    {"s5TargetMinEventsExact", &ScalingMatching::OperationCounters::s5TargetMinEventsExact},
    {"s5TargetMinEventsStale", &ScalingMatching::OperationCounters::s5TargetMinEventsStale},
    {"s5TargetMinEventsDriven", &ScalingMatching::OperationCounters::s5TargetMinEventsDriven},
    {"s5TargetFrontierCoalesced", &ScalingMatching::OperationCounters::s5TargetFrontierCoalesced},
    {"s5TargetFrontierSuperseded", &ScalingMatching::OperationCounters::s5TargetFrontierSuperseded},
    {"s5TargetFrontierInvalidated", &ScalingMatching::OperationCounters::s5TargetFrontierInvalidated},
    {"freshRowAuditRows", &ScalingMatching::OperationCounters::freshRowAuditRows},
    {"freshRowAuditReusable", &ScalingMatching::OperationCounters::freshRowAuditReusable},
    {"freshRowAuditReusableIncidences", &ScalingMatching::OperationCounters::freshRowAuditReusableIncidences},
    {"freshRowAuditScaleMisses", &ScalingMatching::OperationCounters::freshRowAuditScaleMisses},
    {"freshRowAuditContextMisses", &ScalingMatching::OperationCounters::freshRowAuditContextMisses},
    {"freshRowAuditSourceDualMisses", &ScalingMatching::OperationCounters::freshRowAuditSourceDualMisses},
    {"freshRowAuditSemanticMisses", &ScalingMatching::OperationCounters::freshRowAuditSemanticMisses},
    {"perfectionParkedVertices", &ScalingMatching::OperationCounters::perfectionParkedVertices},
    {"perfectionNonTauCorrections", &ScalingMatching::OperationCounters::perfectionNonTauCorrections},
    {"perfectionTightnessFailures", &ScalingMatching::OperationCounters::perfectionTightnessFailures},
    {"liquidationistStep6Regions", &ScalingMatching::OperationCounters::liquidationistStep6Regions},
    {"liquidationistStep6Searches", &ScalingMatching::OperationCounters::liquidationistStep6Searches},
    {"liquidationistStep6Augmentations", &ScalingMatching::OperationCounters::liquidationistStep6Augmentations},
    {"liquidationistStep6DualUnits", &ScalingMatching::OperationCounters::liquidationistStep6DualUnits},
  };
  std::printf("SCALING_COUNTS schema=scaling-measurement-v1 metrics=%llu scope=whole-solve\n",
              (unsigned long long)(sizeof(metrics) / sizeof(metrics[0])));
  for (const Descriptor& item : metrics) {
    const char* unit = std::strstr(item.name, "Nanoseconds") ? "ns" :
      (std::strstr(item.name, "Digest") ? "hash64" : "count");
    const char* semantics = std::strcmp(item.name, "shellMcmNanoseconds") == 0 ?
      "alias-of-shellSearchNanoseconds" : "see-source-scope";
    std::printf("SCALING_METRIC schema=scaling-measurement-v1 name=%s value=%llu availability=%s unit=%s semantics=%s\n",
                item.name, c.*(item.member), availability(item.name), unit, semantics);
  }
  // Physical/accepted work counts used to verify observer-only instrumentation.
  // Discovery counters and timer values deliberately are not part of STABLE.
  std::printf("STABLE edgeScans=%llu queueInsertions=%llu queuePops=%llu "
      "augmentations=%llu dualUnits=%llu blossomFormations=%llu "
      "blossomDissolutions=%llu boundaryChanges=%llu absorptionHalts=%llu "
      "shellAugmentationHalts=%llu shellOutermostDissolutionHalts=%llu "
      "stage1AllDissolvedExits=%llu stage1SingletonExits=%llu stage2Calls=%llu "
      "searchInitializations=%llu shellSearchCalls=%llu shellMcmCalls=%llu "
      "shellMcmPasses=%llu shellMcmPhaseAugmentations=%llu criterion1Searches=%llu "
      "criterion2Searches=%llu criterion3Searches=%llu algorithmFallbackAttempts=%llu "
      "zeroRootCleanupCalls=%llu zeroRootCleanupPasses=%llu "
      "zeroRootCleanupDissolutions=%llu zeroRootCleanupOrderDigest=%llu "
      "initialDissolutionSearches=%llu initialDissolutionCandidates=%llu "
      "shellMaskVertices=%llu shellDualVertexVisits=%llu\n",
      c.edgeScans, c.queueInsertions, c.queuePops, c.augmentations, c.dualUnits,
      c.blossomFormations, c.blossomDissolutions, c.boundaryChanges,
      c.absorptionHalts, c.shellAugmentationHalts, c.shellOutermostDissolutionHalts,
      c.dismantleStage1AllDissolvedExits, c.dismantleStage1SingletonExits,
      c.dismantleStage2Calls, c.searchInitializations, c.shellSearchCalls,
      c.shellMcmCalls, c.shellMcmPasses, c.shellMcmPhaseAugmentations,
      c.eventCriterion1Searches, c.eventCriterion2Searches, c.eventCriterion3Searches,
      c.algorithmFallbackAttempts, c.zeroRootCleanupCalls, c.zeroRootCleanupPasses,
      c.zeroRootCleanupDissolutions, c.zeroRootCleanupOrderDigest,
      c.eventInitialDissolutionSearches, c.eventInitialDissolutionCandidates,
      c.shellMaskVertices, c.shellDualVertexVisits);
}
} // namespace MeasurementMetrics
} // namespace Matchbox
#endif

