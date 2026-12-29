#ifndef MATCHBOX_MEASUREMENT_SCALING_PHASE_AUDIT_H
#define MATCHBOX_MEASUREMENT_SCALING_PHASE_AUDIT_H
// Fixed-storage, observation-only instrumentation for the isolated measurement
// build. No graph, matching, dual, queue or RNG state is modified. Added clocks
// occur only at coarse stage boundaries (never in an adjacency/leaf loop).
#include <chrono>
#include <cstdio>
#include <cstring>

namespace Matchbox { namespace ScalingPhaseAudit {
typedef unsigned long long Count;
enum Stage { INIT=0, SETUP=1, RESCALE=2, INHERITED_PREP=3, DISMANTLE=4,
  FVR_PREP=5, FVR1=6, FVR2=7, TAU_CLOSURE=8, PERFECTION=9, CARRY=10,
  FINALIZATION=11, RUN_CLEANUP=12, OUTPUT=13, UNCLASSIFIED=14, OBSERVER=15,
  STAGES=16, SCALE_SLOTS=65, FINAL_RECORD=65, RECORDS=66, METRICS=257 };
inline const char* stageName(int p) {
  static const char* names[STAGES]={"init","run_setup","rescale","inherited_prep",
    "dismantle","fvr_prep","fvr1","fvr2","tau_closure","perfection","carry",
    "finalization","run_cleanup","output","unclassified","observer"};
  return p>=0 && p<STAGES ? names[p] : "invalid";
}
inline Count now() {
#ifdef MEASUREMENT_COARSE_TIMING
  return (Count)std::chrono::duration_cast<std::chrono::nanoseconds>(
    std::chrono::steady_clock::now().time_since_epoch()).count();
#else
  return 0;
#endif
}
struct Inherited {
  Inherited() : queries(0),suffixTerms(0),suffixComparisons(0),zeroQueries(0),
    nonzeroQueries(0),builds(0),buildNs(0),membershipSum(0),peakMemberships(0),
    peakCapacityBytes(0),maxDepth(0),nonemptyVertices(0) {}
  Count queries,suffixTerms,suffixComparisons,zeroQueries,nonzeroQueries;
  Count builds,buildNs,membershipSum,peakMemberships,peakCapacityBytes;
  Count maxDepth,nonemptyVertices;
};
struct Record {
  Record() : valid(false),completed(false),scale(0) {
    for(int i=0;i<METRICS;++i) value[i]=0;
  }
  bool valid,completed; int scale; Count value[METRICS];
};
struct State {
  State() : active(false),stage(UNCLASSIFIED),scale(0),start(0),tick(0),
    computeNs(0),transitions(0),lastCompleteScale(0) {
    std::memset(ns,0,sizeof(ns)); std::memset(entries,0,sizeof(entries));
  }
  bool active; int stage,scale;
  Count start,tick,computeNs,transitions,lastCompleteScale;
  Count ns[SCALE_SLOTS][STAGES],entries[SCALE_SLOTS][STAGES];
  Inherited inherited[SCALE_SLOTS]; Record records[RECORDS];
};
inline State& state() { static State s; return s; }
inline void reset() {
  State& s=state(); s.active=false; s.stage=UNCLASSIFIED; s.scale=0;
  s.start=s.tick=s.computeNs=s.transitions=s.lastCompleteScale=0;
  std::memset(s.ns,0,sizeof(s.ns)); std::memset(s.entries,0,sizeof(s.entries));
  for(int i=0;i<SCALE_SLOTS;++i) s.inherited[i]=Inherited();
  for(int i=0;i<RECORDS;++i) s.records[i]=Record();
}
inline int currentStage() { return state().stage; }
inline int currentScale() { return state().scale; }
inline int slot(int scale) { return scale>=0 && scale<SCALE_SLOTS ? scale : 64; }
inline void set(int stage,int scale=-1) {
  State& s=state(); if(!s.active) return;
  const Count t=now();
  s.ns[slot(s.scale)][s.stage]+=t-s.tick;
  s.tick=t; s.stage=stage; if(scale>=0) s.scale=slot(scale);
  ++s.entries[slot(s.scale)][s.stage]; ++s.transitions;
}
inline void begin() {
  reset(); State& s=state(); s.active=true; s.stage=INIT;
  ++s.entries[0][INIT]; s.start=s.tick=now();
}
inline void finish() {
  State& s=state(); if(!s.active) return;
  const Count t=now(); s.ns[slot(s.scale)][s.stage]+=t-s.tick;
  s.computeNs=t-s.start; s.tick=t; s.active=false;
}
struct ScopedStage {
  ScopedStage(int next) : previous(currentStage()),scale(currentScale()) { set(next); }
  ~ScopedStage() { set(previous,scale); }
  int previous,scale;
};
struct RunCleanupScope {
  ~RunCleanupScope() { set(RUN_CLEANUP); }
};
inline Inherited& inherited() { return state().inherited[slot(currentScale())]; }
inline void inheritedQuery(Count terms,Count comparisons,bool zero) {
  Inherited& i=inherited(); ++i.queries; i.suffixTerms+=terms;
  i.suffixComparisons+=comparisons; if(zero) ++i.zeroQueries; else ++i.nonzeroQueries;
}
inline void inheritedBuild(Count elapsed,Count memberships,Count capacity,
                           Count depth,Count nonempty) {
  Inherited& i=inherited(); ++i.builds; i.buildNs+=elapsed;
  i.membershipSum+=memberships; if(memberships>i.peakMemberships) i.peakMemberships=memberships;
  if(capacity>i.peakCapacityBytes) i.peakCapacityBytes=capacity;
  if(depth>i.maxDepth) i.maxDepth=depth; i.nonemptyVertices+=nonempty;
}
template<class Counters>
inline void snapshot(int record,int scale,bool completed,const Counters& c) {
  if(record<0 || record>=RECORDS) return;
  Record& r=state().records[record]; r.valid=true; r.scale=scale; r.completed=completed;
  r.value[0]=c.edgeScans;
  r.value[1]=c.queueInsertions;
  r.value[2]=c.queuePops;
  r.value[3]=c.bucketQueueInsertions;
  r.value[4]=c.heapQueueInsertions;
  r.value[5]=c.bucketQueuePops;
  r.value[6]=c.heapQueuePops;
  r.value[7]=c.splitFindminWork;
  r.value[8]=c.augmentations;
  r.value[9]=c.dualUnits;
  r.value[10]=c.blossomFormations;
  r.value[11]=c.blossomDissolutions;
  r.value[12]=c.boundaryChanges;
  r.value[13]=c.absorptionHalts;
  r.value[14]=c.shellAugmentationHalts;
  r.value[15]=c.shellOutermostDissolutionHalts;
  r.value[16]=c.dismantleStage1AllDissolvedExits;
  r.value[17]=c.dismantleStage1SingletonExits;
  r.value[18]=c.dismantleStage2Calls;
  r.value[19]=c.shellMcmNanoseconds;
  r.value[20]=c.shellSearchNanoseconds;
  r.value[21]=c.searchInitializations;
  r.value[22]=c.shellSearchCalls;
  r.value[23]=c.shellBoundaryConfigurations;
  r.value[24]=c.shellMaskVertices;
  r.value[25]=c.shellMaskNanoseconds;
  r.value[26]=c.shellMcmPhaseNanoseconds;
  r.value[27]=c.shellMcmCalls;
  r.value[28]=c.shellMcmPasses;
  r.value[29]=c.shellMcmAugmentingPhases;
  r.value[30]=c.shellMcmCertificationPhases;
  r.value[31]=c.shellMcmPhaseAugmentations;
  r.value[32]=c.shellMcmMaxPhaseAugmentations;
  r.value[33]=c.shellMcmInitialScanNanoseconds;
  r.value[34]=c.shellMcmGreedyNanoseconds;
  r.value[35]=c.shellMcmAugmentSearchNanoseconds;
  r.value[36]=c.shellMcmCertificationNanoseconds;
  r.value[37]=c.shellMcmRootFilterNanoseconds;
  r.value[38]=c.shellMcmAuditNanoseconds;
  r.value[39]=c.shellDualAdjustmentNanoseconds;
  r.value[40]=c.shellDualVertexVisits;
  r.value[41]=c.zeroRootCleanupNanoseconds;
  r.value[42]=c.zeroRootCleanupCalls;
  r.value[43]=c.zeroRootCleanupNodeVisits;
  r.value[44]=c.zeroRootCleanupFrontierCalls;
  r.value[45]=c.zeroRootCleanupPasses;
  r.value[46]=c.zeroRootCleanupOracleChecks;
  r.value[47]=c.zeroRootCleanupOracleNodeVisits;
  r.value[48]=c.zeroRootCleanupDissolutions;
  r.value[49]=c.zeroRootCleanupOrderDigest;
  r.value[50]=c.dismantleNanoseconds;
  r.value[51]=c.dismantleChainNanoseconds;
  r.value[52]=c.dismantleFreeCountNanoseconds;
  r.value[53]=c.dismantleShellNanoseconds;
  r.value[54]=c.dismantleProgressNanoseconds;
  r.value[55]=c.dismantleCalls;
  r.value[56]=c.dismantleIterations;
  r.value[57]=c.eventCriterion1Searches;
  r.value[58]=c.eventCriterion2Searches;
  r.value[59]=c.eventCriterion3Searches;
  r.value[60]=c.eventSearchNanoseconds;
  r.value[61]=c.eventSchedulingNanoseconds;
  r.value[62]=c.eventForestInitializationNanoseconds;
  r.value[63]=c.eventFreeDiscoveryNanoseconds;
  r.value[64]=c.eventLabelResetNanoseconds;
  r.value[65]=c.eventRootInitializationNanoseconds;
  r.value[66]=c.eventSfmInitializationNanoseconds;
  r.value[67]=c.eventTargetKeyInitializationNanoseconds;
  r.value[68]=c.eventLazyInitializationNanoseconds;
  r.value[69]=c.s5TargetInitFrontierNanoseconds;
  r.value[70]=c.s5TargetInitTargetsNanoseconds;
  r.value[71]=c.s5TargetInitOwnersNanoseconds;
  r.value[72]=c.s5TargetInitTokensNanoseconds;
  r.value[73]=c.s5TargetInitResizeNanoseconds;
  r.value[74]=c.s5TargetInitFreshNanoseconds;
  r.value[75]=c.s5TargetInitRootsNanoseconds;
  r.value[76]=c.s5TargetInitTargetVisits;
  r.value[77]=c.s5TargetInitOwnerVisits;
  r.value[78]=c.s5TargetInitTokenVisits;
  r.value[79]=c.s5TargetInitRootVisits;
  r.value[80]=c.eventInitializationNodeVisits;
  r.value[81]=c.eventInitializationNodesReset;
  r.value[82]=c.eventInitializationDormantDeferrals;
  r.value[83]=c.eventDissolutionResetCandidates;
  r.value[84]=c.eventScaleResetCandidates;
  r.value[85]=c.eventInitializationFreeCandidates;
  r.value[86]=c.eventInitializationRoots;
  r.value[87]=c.eventInitialDissolutionSearches;
  r.value[88]=c.eventInitialDissolutionNodeVisits;
  r.value[89]=c.eventInitialDissolutionCandidates;
  r.value[90]=c.eventInitialDissolutionFrontierSearches;
  r.value[91]=c.eventInitialDissolutionFullScans;
  r.value[92]=c.eventInitialDissolutionOracleChecks;
  r.value[93]=c.eventInitialDissolutionOracleNodeVisits;
  r.value[94]=c.eventFreeCandidateFullScans;
  r.value[95]=c.eventFreeCandidateCacheHits;
  r.value[96]=c.eventFreeCandidateVerticesExamined;
  r.value[97]=c.eventCriterion2AdjustmentOnlyReturns;
  r.value[98]=c.eventCriterion2ZeroDualAugmentReturns;
  r.value[99]=c.eventCriterion2AdjustmentToZeroAugmentPairs;
  r.value[100]=c.eventBoundaryReuseHits;
  r.value[101]=c.eventBoundaryReuseMisses;
  r.value[102]=c.eventBoundaryEventsSaved;
  r.value[103]=c.eventBoundaryMaxEventsSaved;
  r.value[104]=c.dissolutionNanoseconds;
  r.value[105]=c.dissolutionRelinkNanoseconds;
  r.value[106]=c.blossomRotationNanoseconds;
  r.value[107]=c.blossomRotationCalls;
  r.value[108]=c.blossomRotationParentSteps;
  r.value[109]=c.blossomRotationFrames;
  r.value[110]=c.blossomRotationMaxDepth;
  r.value[111]=c.blossomRotationNoopCalls;
  r.value[112]=c.eventUsefulPops;
  r.value[113]=c.eventStaleOwnerPops;
  r.value[114]=c.eventStaleRolePops;
  r.value[115]=c.eventInternalPops;
  r.value[116]=c.eventIneligiblePops;
  r.value[117]=c.eventControlPops;
  r.value[118]=c.eventEdgeOffers;
  r.value[119]=c.eventEdgeFreshOffers;
  r.value[120]=c.eventEdgeTransitionOffers;
  r.value[121]=c.eventEdgeShellRejects;
  r.value[122]=c.eventEdgeInternalRejects;
  r.value[123]=c.eventEdgeOddRejects;
  r.value[124]=c.eventEdgeFreshDedupRejects;
  r.value[125]=c.eventEdgeNoEventRejects;
  r.value[126]=c.eventEdgeCandidates;
  r.value[127]=c.eventEdgeImmediateCandidates;
  r.value[128]=c.eventEdgeBudgetDrops;
  r.value[129]=c.eventEdgeBoundaryCoalesced;
  r.value[130]=c.eventEdgeSeedMarkersAvoided;
  r.value[131]=c.eventOwnerMinOwners;
  r.value[132]=c.eventOwnerMinPayloads;
  r.value[133]=c.eventOwnerMinReplacements;
  r.value[134]=c.eventOwnerMinLaterRejected;
  r.value[135]=c.eventOwnerMinMaxPayloadsPerSearch;
  r.value[136]=c.eventOwnerFutureMatchedGrow;
  r.value[137]=c.eventOwnerFutureMatchedBlossom;
  r.value[138]=c.eventOwnerFutureDissolve;
  r.value[139]=c.eventOwnerFutureOtherControl;
  r.value[140]=c.eventOwnerPayloadChecks;
  r.value[141]=c.eventOwnerPayloadFailures;
  r.value[142]=c.eventOwnerBoundaryPayloads;
  r.value[143]=c.eventOwnerBoundaryExpired;
  r.value[144]=c.eventOwnerBoundaryStaleOwner;
  r.value[145]=c.eventOwnerBoundaryStaleRole;
  r.value[146]=c.eventOwnerFutureMaxMatched;
  r.value[147]=c.eventOwnerFutureMaxControl;
  r.value[148]=c.eventOwnerBoundaryMatched;
  r.value[149]=c.eventOwnerBoundaryMatchedExpired;
  r.value[150]=c.eventOwnerBoundaryControl;
  r.value[151]=c.eventOwnerBoundaryControlExpired;
  r.value[152]=c.matchedGrowTransitions;
  r.value[153]=c.matchedGrowIneligible;
  r.value[154]=c.matchedGrowDelayOne;
  r.value[155]=c.matchedGrowDelayTwo;
  r.value[156]=c.matchedGrowDelayOther;
  r.value[157]=c.algorithmFallbackAttempts;
  r.value[158]=c.dissolutionRelinkFailures;
  r.value[159]=c.malformedFreeRootAttempts;
  r.value[160]=c.postInitializationFullReseeds;
  r.value[161]=c.dissolutionBoundaryScans;
  r.value[162]=c.dynamicDissolutionReconstructions;
  r.value[163]=c.dynamicDissolutionReconstructionChildren;
  r.value[164]=c.dynamicDissolutionReconstructionVertices;
  r.value[165]=c.dynamicDissolutionReconstructionScans;
  r.value[166]=c.dynamicDissolutionReconstructionNanoseconds;
  r.value[167]=c.dissolutionTimestampTransfers;
  r.value[168]=c.dissolutionRetainedBaseLeaves;
  r.value[169]=c.dissolutionContainmentSteps;
  r.value[170]=c.dualMaterializations;
  r.value[171]=c.lazyDualVertexActivations;
  r.value[172]=c.lazyDualNodeActivations;
  r.value[173]=c.lazyDualVerticesMaterialized;
  r.value[174]=c.lazyDualNodesMaterialized;
  r.value[175]=c.eventBatchedAugmentations;
  r.value[176]=c.eventInvariantChecks;
  r.value[177]=c.eventInvariantFailures;
  r.value[178]=c.sfmBoundaryQueries;
  r.value[179]=c.sfmBoundaryExact;
  r.value[180]=c.sfmBoundaryStale;
  r.value[181]=c.sfmBoundaryTooLow;
  r.value[182]=c.sfmBoundaryTooHigh;
  r.value[183]=c.sfmBoundaryInvalidOwner;
  r.value[184]=c.sfmBoundaryKeyDrift;
  r.value[185]=c.sfmBoundaryInternalKey;
  r.value[186]=c.sfmBoundaryUnexplainedLow;
  r.value[187]=c.sfmBoundaryTopologyLeak;
  r.value[188]=c.sfmBoundaryMissingSource;
  r.value[189]=c.sfmBoundaryRepairs;
  r.value[190]=c.sfmBoundaryRepairScans;
  r.value[191]=c.sfmBoundaryRepairFailures;
  r.value[192]=c.sfmInitializations;
  r.value[193]=c.sfmMergeTopologyFailures;
  r.value[194]=c.sfmSplitTopologyFailures;
  r.value[195]=c.sfmInitialLists;
  r.value[196]=c.sfmInitialPivots;
  r.value[197]=c.sfmFormationTopologyNoops;
  r.value[198]=c.sfmActualSplits;
  r.value[199]=c.sfmGrowSetCalls;
  r.value[200]=c.sfmGrowSetNoops;
  r.value[201]=c.sfmGrowSetAncestorVisits;
  r.value[202]=c.sfmGrowDecreaseCalls;
  r.value[203]=c.sfmGrowDecreaseAncestorVisits;
  r.value[204]=c.sfmGrowDecreaseImmediateStops;
  r.value[205]=c.sfmGrowResetNodeVisits;
  r.value[206]=c.s5TargetKeyInitializations;
  r.value[207]=c.s5TargetKeyOffers;
  r.value[208]=c.s5TargetKeyDecreases;
  r.value[209]=c.s5TargetKeySeedOffers;
  r.value[210]=c.s5TargetKeySeedDecreases;
  r.value[211]=c.s5TargetKeyVertexChecks;
  r.value[212]=c.s5TargetKeyVertexExact;
  r.value[213]=c.s5TargetKeyVertexTooLow;
  r.value[214]=c.s5TargetKeyVertexTooHigh;
  r.value[215]=c.s5TargetKeyListChecks;
  r.value[216]=c.s5TargetKeyListExact;
  r.value[217]=c.s5TargetKeyListTooLow;
  r.value[218]=c.s5TargetKeyListTooHigh;
  r.value[219]=c.s5TargetKeyInvalidSource;
  r.value[220]=c.s5TargetKeyRepairs;
  r.value[221]=c.s5TargetKeyRepairIncidences;
  r.value[222]=c.s5TargetKeyMissingRepairs;
  r.value[223]=c.s5TargetKeyOwnerTransfers;
  r.value[224]=c.s5TargetKeyDissolveResets;
  r.value[225]=c.s5TargetKeyRetiredTrees;
  r.value[226]=c.s5TargetKeyRetiredVertices;
  r.value[227]=c.s5TargetKeyTransitionReveals;
  r.value[228]=c.s5TargetKeyTransitionRevealIncidences;
  r.value[229]=c.s5TargetKeyInvalidRange;
  r.value[230]=c.s5TargetKeyInvalidOwnerChange;
  r.value[231]=c.s5TargetKeyInvalidInternal;
  r.value[232]=c.s5TargetKeyInvalidTargetInterval;
  r.value[233]=c.s5TargetKeyInvalidMatchingRole;
  r.value[234]=c.s5TargetKeyInvalidSourceRole;
  r.value[235]=c.s5TargetMinEventsScheduled;
  r.value[236]=c.s5TargetMinEventsPopped;
  r.value[237]=c.s5TargetMinEventsExact;
  r.value[238]=c.s5TargetMinEventsStale;
  r.value[239]=c.s5TargetMinEventsDriven;
  r.value[240]=c.s5TargetFrontierCoalesced;
  r.value[241]=c.s5TargetFrontierSuperseded;
  r.value[242]=c.s5TargetFrontierInvalidated;
  r.value[243]=c.freshRowAuditRows;
  r.value[244]=c.freshRowAuditReusable;
  r.value[245]=c.freshRowAuditReusableIncidences;
  r.value[246]=c.freshRowAuditScaleMisses;
  r.value[247]=c.freshRowAuditContextMisses;
  r.value[248]=c.freshRowAuditSourceDualMisses;
  r.value[249]=c.freshRowAuditSemanticMisses;
  r.value[250]=c.perfectionParkedVertices;
  r.value[251]=c.perfectionNonTauCorrections;
  r.value[252]=c.perfectionTightnessFailures;
  r.value[253]=c.liquidationistStep6Regions;
  r.value[254]=c.liquidationistStep6Searches;
  r.value[255]=c.liquidationistStep6Augmentations;
  r.value[256]=c.liquidationistStep6DualUnits;
}
template<class Counters> inline void checkpoint(int scale,const Counters& c) {
  ScopedStage observation(OBSERVER);
  snapshot(scale,scale,true,c); state().lastCompleteScale=scale;
  // A bounded checkpoint retains partial progress on scheduler termination.
  // Full per-scale tables are emitted only after the solver clock stops.
  std::printf("SCALING_CHECKPOINT schema=scaling-checkpoint-v2 scale=%d completed=1 "
    "edgeScans=%llu augmentations=%llu formations=%llu dissolutions=%llu\n",
    scale,(Count)c.edgeScans,(Count)c.augmentations,
    (Count)c.blossomFormations,(Count)c.blossomDissolutions);
  std::fflush(stdout);
}
template<class Counters,class Status> struct ComputeScope {
  ComputeScope(const Counters& c,const Status& status) : c(c),status(status) { begin(); }
  ~ComputeScope() {
    { ScopedStage observation(OBSERVER);
      snapshot(FINAL_RECORD,currentScale(),(int)status==0,c); }
    finish();
  }
  const Counters& c; const Status& status;
};
inline void print() {
  const State& s=state();
#ifdef MEASUREMENT_COARSE_TIMING
  const char* timing="measured";
#else
  const char* timing="disabled";
#endif
  Count sum=0;
  for(int sc=0;sc<SCALE_SLOTS;++sc) for(int p=0;p<STAGES;++p) sum+=s.ns[sc][p];
  std::printf("SCALING_PHASE_CAPABILITY schema=scaling-phase-v2 timing=%s "
    "scope=computeScaling exclusive=1 stages=16 scaleSlots=65 "
    "constructorConfigDestructor=outside-compute\n",timing);
  std::printf("SCALING_PHASE_SUMMARY computeNs=%llu partitionNs=%llu active=%d "
    "transitions=%llu lastCompleteScale=%llu\n",
    s.computeNs,sum,s.active?1:0,s.transitions,s.lastCompleteScale);
  for(int sc=0;sc<SCALE_SLOTS;++sc) for(int p=0;p<STAGES;++p)
    if(s.entries[sc][p] || s.ns[sc][p])
      std::printf("SCALING_PHASE scale=%d stage=%d name=%s ns=%llu entries=%llu\n",
        sc,p,stageName(p),s.ns[sc][p],s.entries[sc][p]);
  for(int sc=0;sc<SCALE_SLOTS;++sc) {
    const Inherited& i=s.inherited[sc];
    if(i.builds || i.queries) std::printf("SCALING_INHERITED_SCALE scale=%d queries=%llu "
      "suffixTerms=%llu suffixComparisons=%llu zeroQueries=%llu nonzeroQueries=%llu "
      "builds=%llu buildNs=%llu membershipSum=%llu peakMemberships=%llu "
      "peakCapacityBytes=%llu maxDepth=%llu nonemptyVertices=%llu\n",
      sc,i.queries,i.suffixTerms,i.suffixComparisons,i.zeroQueries,i.nonzeroQueries,
      i.builds,i.buildNs,i.membershipSum,i.peakMemberships,i.peakCapacityBytes,
      i.maxDepth,i.nonemptyVertices);
  }
  static const char* names[METRICS]={
    "edgeScans",
    "queueInsertions",
    "queuePops",
    "bucketQueueInsertions",
    "heapQueueInsertions",
    "bucketQueuePops",
    "heapQueuePops",
    "splitFindminWork",
    "augmentations",
    "dualUnits",
    "blossomFormations",
    "blossomDissolutions",
    "boundaryChanges",
    "absorptionHalts",
    "shellAugmentationHalts",
    "shellOutermostDissolutionHalts",
    "dismantleStage1AllDissolvedExits",
    "dismantleStage1SingletonExits",
    "dismantleStage2Calls",
    "shellMcmNanoseconds",
    "shellSearchNanoseconds",
    "searchInitializations",
    "shellSearchCalls",
    "shellBoundaryConfigurations",
    "shellMaskVertices",
    "shellMaskNanoseconds",
    "shellMcmPhaseNanoseconds",
    "shellMcmCalls",
    "shellMcmPasses",
    "shellMcmAugmentingPhases",
    "shellMcmCertificationPhases",
    "shellMcmPhaseAugmentations",
    "shellMcmMaxPhaseAugmentations",
    "shellMcmInitialScanNanoseconds",
    "shellMcmGreedyNanoseconds",
    "shellMcmAugmentSearchNanoseconds",
    "shellMcmCertificationNanoseconds",
    "shellMcmRootFilterNanoseconds",
    "shellMcmAuditNanoseconds",
    "shellDualAdjustmentNanoseconds",
    "shellDualVertexVisits",
    "zeroRootCleanupNanoseconds",
    "zeroRootCleanupCalls",
    "zeroRootCleanupNodeVisits",
    "zeroRootCleanupFrontierCalls",
    "zeroRootCleanupPasses",
    "zeroRootCleanupOracleChecks",
    "zeroRootCleanupOracleNodeVisits",
    "zeroRootCleanupDissolutions",
    "zeroRootCleanupOrderDigest",
    "dismantleNanoseconds",
    "dismantleChainNanoseconds",
    "dismantleFreeCountNanoseconds",
    "dismantleShellNanoseconds",
    "dismantleProgressNanoseconds",
    "dismantleCalls",
    "dismantleIterations",
    "eventCriterion1Searches",
    "eventCriterion2Searches",
    "eventCriterion3Searches",
    "eventSearchNanoseconds",
    "eventSchedulingNanoseconds",
    "eventForestInitializationNanoseconds",
    "eventFreeDiscoveryNanoseconds",
    "eventLabelResetNanoseconds",
    "eventRootInitializationNanoseconds",
    "eventSfmInitializationNanoseconds",
    "eventTargetKeyInitializationNanoseconds",
    "eventLazyInitializationNanoseconds",
    "s5TargetInitFrontierNanoseconds",
    "s5TargetInitTargetsNanoseconds",
    "s5TargetInitOwnersNanoseconds",
    "s5TargetInitTokensNanoseconds",
    "s5TargetInitResizeNanoseconds",
    "s5TargetInitFreshNanoseconds",
    "s5TargetInitRootsNanoseconds",
    "s5TargetInitTargetVisits",
    "s5TargetInitOwnerVisits",
    "s5TargetInitTokenVisits",
    "s5TargetInitRootVisits",
    "eventInitializationNodeVisits",
    "eventInitializationNodesReset",
    "eventInitializationDormantDeferrals",
    "eventDissolutionResetCandidates",
    "eventScaleResetCandidates",
    "eventInitializationFreeCandidates",
    "eventInitializationRoots",
    "eventInitialDissolutionSearches",
    "eventInitialDissolutionNodeVisits",
    "eventInitialDissolutionCandidates",
    "eventInitialDissolutionFrontierSearches",
    "eventInitialDissolutionFullScans",
    "eventInitialDissolutionOracleChecks",
    "eventInitialDissolutionOracleNodeVisits",
    "eventFreeCandidateFullScans",
    "eventFreeCandidateCacheHits",
    "eventFreeCandidateVerticesExamined",
    "eventCriterion2AdjustmentOnlyReturns",
    "eventCriterion2ZeroDualAugmentReturns",
    "eventCriterion2AdjustmentToZeroAugmentPairs",
    "eventBoundaryReuseHits",
    "eventBoundaryReuseMisses",
    "eventBoundaryEventsSaved",
    "eventBoundaryMaxEventsSaved",
    "dissolutionNanoseconds",
    "dissolutionRelinkNanoseconds",
    "blossomRotationNanoseconds",
    "blossomRotationCalls",
    "blossomRotationParentSteps",
    "blossomRotationFrames",
    "blossomRotationMaxDepth",
    "blossomRotationNoopCalls",
    "eventUsefulPops",
    "eventStaleOwnerPops",
    "eventStaleRolePops",
    "eventInternalPops",
    "eventIneligiblePops",
    "eventControlPops",
    "eventEdgeOffers",
    "eventEdgeFreshOffers",
    "eventEdgeTransitionOffers",
    "eventEdgeShellRejects",
    "eventEdgeInternalRejects",
    "eventEdgeOddRejects",
    "eventEdgeFreshDedupRejects",
    "eventEdgeNoEventRejects",
    "eventEdgeCandidates",
    "eventEdgeImmediateCandidates",
    "eventEdgeBudgetDrops",
    "eventEdgeBoundaryCoalesced",
    "eventEdgeSeedMarkersAvoided",
    "eventOwnerMinOwners",
    "eventOwnerMinPayloads",
    "eventOwnerMinReplacements",
    "eventOwnerMinLaterRejected",
    "eventOwnerMinMaxPayloadsPerSearch",
    "eventOwnerFutureMatchedGrow",
    "eventOwnerFutureMatchedBlossom",
    "eventOwnerFutureDissolve",
    "eventOwnerFutureOtherControl",
    "eventOwnerPayloadChecks",
    "eventOwnerPayloadFailures",
    "eventOwnerBoundaryPayloads",
    "eventOwnerBoundaryExpired",
    "eventOwnerBoundaryStaleOwner",
    "eventOwnerBoundaryStaleRole",
    "eventOwnerFutureMaxMatched",
    "eventOwnerFutureMaxControl",
    "eventOwnerBoundaryMatched",
    "eventOwnerBoundaryMatchedExpired",
    "eventOwnerBoundaryControl",
    "eventOwnerBoundaryControlExpired",
    "matchedGrowTransitions",
    "matchedGrowIneligible",
    "matchedGrowDelayOne",
    "matchedGrowDelayTwo",
    "matchedGrowDelayOther",
    "algorithmFallbackAttempts",
    "dissolutionRelinkFailures",
    "malformedFreeRootAttempts",
    "postInitializationFullReseeds",
    "dissolutionBoundaryScans",
    "dynamicDissolutionReconstructions",
    "dynamicDissolutionReconstructionChildren",
    "dynamicDissolutionReconstructionVertices",
    "dynamicDissolutionReconstructionScans",
    "dynamicDissolutionReconstructionNanoseconds",
    "dissolutionTimestampTransfers",
    "dissolutionRetainedBaseLeaves",
    "dissolutionContainmentSteps",
    "dualMaterializations",
    "lazyDualVertexActivations",
    "lazyDualNodeActivations",
    "lazyDualVerticesMaterialized",
    "lazyDualNodesMaterialized",
    "eventBatchedAugmentations",
    "eventInvariantChecks",
    "eventInvariantFailures",
    "sfmBoundaryQueries",
    "sfmBoundaryExact",
    "sfmBoundaryStale",
    "sfmBoundaryTooLow",
    "sfmBoundaryTooHigh",
    "sfmBoundaryInvalidOwner",
    "sfmBoundaryKeyDrift",
    "sfmBoundaryInternalKey",
    "sfmBoundaryUnexplainedLow",
    "sfmBoundaryTopologyLeak",
    "sfmBoundaryMissingSource",
    "sfmBoundaryRepairs",
    "sfmBoundaryRepairScans",
    "sfmBoundaryRepairFailures",
    "sfmInitializations",
    "sfmMergeTopologyFailures",
    "sfmSplitTopologyFailures",
    "sfmInitialLists",
    "sfmInitialPivots",
    "sfmFormationTopologyNoops",
    "sfmActualSplits",
    "sfmGrowSetCalls",
    "sfmGrowSetNoops",
    "sfmGrowSetAncestorVisits",
    "sfmGrowDecreaseCalls",
    "sfmGrowDecreaseAncestorVisits",
    "sfmGrowDecreaseImmediateStops",
    "sfmGrowResetNodeVisits",
    "s5TargetKeyInitializations",
    "s5TargetKeyOffers",
    "s5TargetKeyDecreases",
    "s5TargetKeySeedOffers",
    "s5TargetKeySeedDecreases",
    "s5TargetKeyVertexChecks",
    "s5TargetKeyVertexExact",
    "s5TargetKeyVertexTooLow",
    "s5TargetKeyVertexTooHigh",
    "s5TargetKeyListChecks",
    "s5TargetKeyListExact",
    "s5TargetKeyListTooLow",
    "s5TargetKeyListTooHigh",
    "s5TargetKeyInvalidSource",
    "s5TargetKeyRepairs",
    "s5TargetKeyRepairIncidences",
    "s5TargetKeyMissingRepairs",
    "s5TargetKeyOwnerTransfers",
    "s5TargetKeyDissolveResets",
    "s5TargetKeyRetiredTrees",
    "s5TargetKeyRetiredVertices",
    "s5TargetKeyTransitionReveals",
    "s5TargetKeyTransitionRevealIncidences",
    "s5TargetKeyInvalidRange",
    "s5TargetKeyInvalidOwnerChange",
    "s5TargetKeyInvalidInternal",
    "s5TargetKeyInvalidTargetInterval",
    "s5TargetKeyInvalidMatchingRole",
    "s5TargetKeyInvalidSourceRole",
    "s5TargetMinEventsScheduled",
    "s5TargetMinEventsPopped",
    "s5TargetMinEventsExact",
    "s5TargetMinEventsStale",
    "s5TargetMinEventsDriven",
    "s5TargetFrontierCoalesced",
    "s5TargetFrontierSuperseded",
    "s5TargetFrontierInvalidated",
    "freshRowAuditRows",
    "freshRowAuditReusable",
    "freshRowAuditReusableIncidences",
    "freshRowAuditScaleMisses",
    "freshRowAuditContextMisses",
    "freshRowAuditSourceDualMisses",
    "freshRowAuditSemanticMisses",
    "perfectionParkedVertices",
    "perfectionNonTauCorrections",
    "perfectionTightnessFailures",
    "liquidationistStep6Regions",
    "liquidationistStep6Searches",
    "liquidationistStep6Augmentations",
    "liquidationistStep6DualUnits"
  };
  for(int k=0;k<RECORDS;++k) if(s.records[k].valid) {
    const Record& r=s.records[k];
    std::printf("SCALING_SCALE_SNAPSHOT record=%d scale=%d completed=%d metrics=257 "
      "semantics=cumulative operationDeltas=additive-only maxAndHash=not-additive\n",
      k,r.scale,r.completed?1:0);
    for(int j=0;j<METRICS;++j) std::printf(
      "SCALING_SCALE_COUNTER record=%d name=%s value=%llu\n",k,names[j],r.value[j]);
  }
}
} }
#endif

