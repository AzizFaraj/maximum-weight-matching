#ifndef MATCHBOX_ISOLATED_RESTART_AUDIT_H
#define MATCHBOX_ISOLATED_RESTART_AUDIT_H

// Observation only. Fixed storage; no solver RNG, queue mutation, UF writes,
// cached decisions or clocks within an adjacency/leaf loop.
#include <chrono>
#include <cstdio>
#include <limits>

namespace Matchbox { namespace RestartAudit {
typedef unsigned long long Count;
typedef long long LL;
enum { MISC=0, ROOTS=1, LABELS=2, SETUP=3, SEED=4, CONTROL=5,
       REPLAY=6, PROCESS=7, FINALIZE=8, OBSERVE=9, PHASES=10,
       CONTEXTS=16, CAUSES=4, SAMPLES=128, SCALE_SLOTS=64 };
enum { BAD_SLOT=1, INTERNAL=2, NOT_EVEN=3, DEAD_SOURCE=4, ODD_TARGET=5,
       KIND_CHANGED=6, NO_EVENT=7, VALID=8, EVAL_CODES=9 };

inline Count now() {
#ifdef MEASUREMENT_COARSE_TIMING
  return (Count)std::chrono::duration_cast<std::chrono::nanoseconds>(
    std::chrono::steady_clock::now().time_since_epoch()).count();
#else
  return 0;
#endif
}
inline void mix(Count& hash, Count value) {
  hash ^= value + 0x9e3779b97f4a7c15ULL + (hash << 6) + (hash >> 2);
}
struct Signature {
  Signature() : a(0x91e10da5c79e7b1dULL), b(0xd192e819d6ef5218ULL) {}
  Count a,b;
  void add(Count value) { mix(a,value); mix(b,value ^ 0x5bf03635f9a541adULL); }
  bool operator==(const Signature& other) const { return a==other.a && b==other.b; }
};
struct Evaluation {
  Evaluation() : code(BAD_SLOT), delay(-1) {}
  int code; LL delay; Signature token;
};
struct Sample {
  Sample() : budgetDrop(false), boundaryDelay(-1) {}
  BucketPQ::Event event;
  bool budgetDrop;
  LL boundaryDelay;
  Evaluation boundary;
};
struct Cell {
  Cell() : attempts(0),fresh(0),reuse(0),normal(0),early(0),fallback(0),
    errors(0),augmented(0),dualOnly(0),noProgress(0),units(0),scans(0),
    positiveOffers(0),budgetDrops(0),inBudget(0),earlier(0),ties(0),later(0),
    afterPureDual(0),afterDissolution(0),afterZeroAugment(0),afterOther(0),
    dualNoBoundaryStructure(0),dualWithBoundaryStructure(0),transitions(0),
    logicalAugmentations(0),logicalFormations(0),logicalDissolutions(0) {
    for(int i=0;i<PHASES;++i) ns[i]=phaseScans[i]=0;
  }
  Count attempts,fresh,reuse,normal,early,fallback,errors,augmented,dualOnly;
  Count noProgress,units,scans,positiveOffers,budgetDrops,inBudget,earlier,ties,later;
  Count afterPureDual,afterDissolution,afterZeroAugment,afterOther;
  Count dualNoBoundaryStructure,dualWithBoundaryStructure,transitions;
  Count logicalAugmentations,logicalFormations,logicalDissolutions;
  Count ns[PHASES],phaseScans[PHASES];
};
struct Role {
  Role() : calls(0),zeroCalls(0),zeroLeaves(0),nonzeroCalls(0),nonzeroLeaves(0),
    activationCalls(0),activationLeaves(0) {}
  Count calls,zeroCalls,zeroLeaves,nonzeroCalls,nonzeroLeaves;
  Count activationCalls,activationLeaves;
};
struct Meta {
  Meta() : valid(false),scale(0),n(0),oldBegin(0),oldEnd(0),outcome(0) {}
  bool valid; Count scale,n,oldBegin,oldEnd; int outcome;
};
struct CommonFrame;
struct State {
  State() : active(NULL),sampleCount(0),sampleOffers(0),selectedTotal(0),
    pending(false),pendingWeightMode(false),pendingCount(0),pendingScale(0),pendingN(0),pendingBegin(0),
    pendingEnd(0),pendingForms(0),pendingDissolves(0),pendingAugments(0),
    checkedBoundaries(0),contextChanges(0),sameForest(0),changedForest(0),
    matchingChanged(0),formationChanged(0),dissolutionChanged(0),
    sampledBoundaries(0),sampledEvents(0),boundaryExact(0),boundaryMismatch(0),
    boundaryExpired(0),nextExact(0),nextChangedKey(0),nextSameToken(0),
    nextChangedToken(0),nextSamples(0),pendingConsumed(0),
    inspectedNodes(0),inspectedVertices(0) {
    inheritedQueries=inheritedSuffixTerms=inheritedSuffixComparisons=0;
    inheritedBuildNs=inheritedBuilds=inheritedMemberships=0;
    inheritedPeakMemberships=inheritedPeakCapacityBytes=0;
    for(int i=0;i<SCALE_SLOTS;++i) scaleAttempts[i]=0;
    for(int i=0;i<EVAL_CODES;++i) boundaryCodes[i]=nextCodes[i]=0;
  }
  CommonFrame* active;
  Cell cells[CONTEXTS],causes[CAUSES]; Role roles[CONTEXTS+1]; Meta previous;
  Cell stages[ScalingPhaseAudit::SCALE_SLOTS][ScalingPhaseAudit::STAGES];
  Sample samples[SAMPLES],pendingSamples[SAMPLES];
  int sampleCount; Count sampleOffers,scaleAttempts[SCALE_SLOTS],selectedTotal;
  bool pending,pendingWeightMode; int pendingCount;
  Count pendingScale,pendingN,pendingBegin,pendingEnd;
  Count pendingForms,pendingDissolves,pendingAugments;
  Signature pendingForest,pendingMatching;
  Count checkedBoundaries,contextChanges,sameForest,changedForest;
  Count matchingChanged,formationChanged,dissolutionChanged;
  Count sampledBoundaries,sampledEvents,boundaryExact,boundaryMismatch,boundaryExpired;
  Count nextExact,nextChangedKey,nextSameToken,nextChangedToken,nextSamples;
  Count pendingConsumed,inspectedNodes,inspectedVertices;
  Count inheritedQueries,inheritedSuffixTerms,inheritedSuffixComparisons;
  Count inheritedBuildNs,inheritedBuilds,inheritedMemberships;
  Count inheritedPeakMemberships,inheritedPeakCapacityBytes;
  Count boundaryCodes[EVAL_CODES],nextCodes[EVAL_CODES];
};
inline State& state() { static State value; return value; }
inline void reset() {
  State& s=state();
  // Reset fixed fields in place, without a large automatic State temporary.
  for(int i=0;i<CONTEXTS;++i) s.cells[i]=Cell();
  for(int i=0;i<CAUSES;++i) s.causes[i]=Cell();
  for(int i=0;i<ScalingPhaseAudit::SCALE_SLOTS;++i)
    for(int j=0;j<ScalingPhaseAudit::STAGES;++j) s.stages[i][j]=Cell();
  for(int i=0;i<=CONTEXTS;++i) s.roles[i]=Role();
  s.active=NULL; s.previous=Meta(); s.sampleCount=0; s.sampleOffers=0;
  s.selectedTotal=0; s.pending=false; s.pendingCount=0;
  for(int i=0;i<SCALE_SLOTS;++i) s.scaleAttempts[i]=0;
  s.checkedBoundaries=s.contextChanges=s.sameForest=s.changedForest=0;
  s.matchingChanged=s.formationChanged=s.dissolutionChanged=0;
  s.sampledBoundaries=s.sampledEvents=s.boundaryExact=s.boundaryMismatch=0;
  s.boundaryExpired=s.nextExact=s.nextChangedKey=s.nextSameToken=0;
  s.nextChangedToken=s.nextSamples=s.pendingConsumed=0;
  s.inspectedNodes=s.inspectedVertices=0;
  s.inheritedQueries=s.inheritedSuffixTerms=s.inheritedSuffixComparisons=0;
  s.inheritedBuildNs=s.inheritedBuilds=s.inheritedMemberships=0;
  s.inheritedPeakMemberships=s.inheritedPeakCapacityBytes=0;
  for(int i=0;i<EVAL_CODES;++i) s.boundaryCodes[i]=s.nextCodes[i]=0;
}

struct CommonFrame {
  CommonFrame(int criterion,bool shell,bool old,bool reuse,LL adjustments,
    Count scale,Count n,Count begin,Count end,Count& scans,Count& augments,
    Count& forms,Count& dissolves,LL& units)
    : parent(state().active),ctx((criterion*2+(shell?1:0))*2+(old?1:0)),
      focus(criterion==2 && !shell && !old && adjustments==1),
      isReuse(reuse),selected(false),closed(false),phase(MISC),cause(-1),
      scale(scale),n(n),begin(begin),end(end),scans(scans),augments(augments),
      forms(forms),dissolves(dissolves),units(units),beforeScans(scans),
      beforeAug(augments),beforeForms(forms),beforeDissolves(dissolves),
      dualForms(forms),dualDissolves(dissolves),hasDual(false),tick(now()),
      phaseBeforeScans(scans),stage(ScalingPhaseAudit::currentStage()),
      stageScale(ScalingPhaseAudit::currentScale()) {
    State& s=state(); s.active=this;
    Cell& c=s.cells[ctx]; ++c.attempts;
    if(reuse) ++c.reuse; else ++c.fresh;
    Cell& st=s.stages[stageScale][stage]; ++st.attempts;
    if(reuse) ++st.reuse; else ++st.fresh;
    if(focus && !reuse) {
      cause=3;
      if(s.previous.valid && s.previous.scale==scale && s.previous.n==n &&
         s.previous.oldBegin==begin && s.previous.oldEnd==end)
        cause=s.previous.outcome;
      if(cause==0) ++c.afterPureDual;
      else if(cause==1) ++c.afterDissolution;
      else if(cause==2) ++c.afterZeroAugment;
      else ++c.afterOther;
      Cell& a=s.causes[cause]; ++a.attempts; ++a.fresh;
      if(scale<SCALE_SLOTS) {
        const Count ordinal=++s.scaleAttempts[scale];
#ifndef SCALING_RESTART_TIMING_ONLY
        selected=(ordinal==1 || ordinal==128) && s.selectedTotal<64;
#else
        (void)ordinal;
#endif
      }
      if(selected) { ++s.selectedTotal; s.sampleCount=0; s.sampleOffers=0; }
    }
  }
  CommonFrame* parent; int ctx; bool focus,isReuse,selected,closed;
  int phase,cause; Count scale,n,begin,end;
  Count& scans; Count& augments; Count& forms; Count& dissolves; LL& units;
  Count beforeScans,beforeAug,beforeForms,beforeDissolves,dualForms,dualDissolves;
  bool hasDual; Count tick,phaseBeforeScans;
  int stage,stageScale;
  void flush() {
    const Count t=now(),elapsed=t-tick,edges=scans-phaseBeforeScans;
    Cell& c=state().cells[ctx]; c.ns[phase]+=elapsed; c.phaseScans[phase]+=edges;
    Cell& st=state().stages[stageScale][stage];
    st.ns[phase]+=elapsed; st.phaseScans[phase]+=edges;
    if(cause>=0) { state().causes[cause].ns[phase]+=elapsed;
                  state().causes[cause].phaseScans[phase]+=edges; }
    tick=t; phaseBeforeScans=scans;
  }
  void set(int next) {
    if(closed) return;
    flush(); phase=next; ++state().cells[ctx].transitions;
    ++state().stages[stageScale][stage].transitions;
  }
  void beforeDual() { hasDual=true; dualForms=forms; dualDissolves=dissolves; }
  void finish(int status,bool normal,bool fallback) {
    if(closed) return; flush(); closed=true;
    State& s=state(); Cell& c=s.cells[ctx];
    c.scans+=scans-beforeScans;
    if(!fallback && units>0) c.units+=(Count)units;
    if(normal) ++c.normal; else ++c.early;
    if(status!=0) ++c.errors;
    else if(fallback) ++c.fallback;
    else if(augments>beforeAug) ++c.augmented;
    else if(units>0) { ++c.dualOnly;
      if(focus && hasDual) {
        if(forms==dualForms && dissolves==dualDissolves) ++c.dualNoBoundaryStructure;
        else ++c.dualWithBoundaryStructure;
      }
    } else ++c.noProgress;
    c.logicalAugmentations+=augments-beforeAug;
    c.logicalFormations+=forms-beforeForms;
    c.logicalDissolutions+=dissolves-beforeDissolves;
    Cell& st=s.stages[stageScale][stage];
    st.scans+=scans-beforeScans;
    st.logicalAugmentations+=augments-beforeAug;
    st.logicalFormations+=forms-beforeForms;
    st.logicalDissolutions+=dissolves-beforeDissolves;
    if(!fallback && units>0) st.units+=(Count)units;
    if(normal) ++st.normal; else ++st.early;
    if(status!=0) ++st.errors;
    else if(fallback) ++st.fallback;
    else if(augments>beforeAug) ++st.augmented;
    else if(units>0) ++st.dualOnly;
    else ++st.noProgress;
    if(cause>=0) {
      Cell& a=s.causes[cause]; a.scans+=scans-beforeScans;
      if(normal) ++a.normal; else ++a.early;
      if(!fallback && units>0) a.units+=(Count)units;
      if(status!=0) ++a.errors;
      else if(fallback) ++a.fallback;
      else if(augments>beforeAug) ++a.augmented;
      else if(units>0) { ++a.dualOnly; }
      else ++a.noProgress;
    }
    if(focus && !fallback && status==0) {
      s.previous.valid=true; s.previous.scale=scale; s.previous.n=n;
      s.previous.oldBegin=begin; s.previous.oldEnd=end; s.previous.outcome=3;
      if(augments==beforeAug && units>0 && hasDual)
        s.previous.outcome=(forms==dualForms && dissolves==dualDissolves)?0:1;
      else if(augments>beforeAug && units==0) s.previous.outcome=2;
    } else if(!focus) s.previous.valid=false;
    s.active=parent;
  }
};
template<class Status> struct Frame : CommonFrame {
  Frame(int crit,bool shell,bool old,bool reuse,LL adjustments,Count scale,
    Count n,Count begin,Count end,Count& scans,Count& augments,Count& forms,
    Count& dissolves,LL& units,const Status& status)
    : CommonFrame(crit,shell,old,reuse,adjustments,scale,n,begin,end,
        scans,augments,forms,dissolves,units),status(status) {}
  ~Frame() { finish((int)status,false,false); }
  const Status& status;
  void done(bool normal=true,bool fallback=false) { finish((int)status,normal,fallback); }
};
inline void future(LL time,LL a,LL b,int kind,LL owner,bool drop,LL nowTime,
                   LL earliest) {
#ifdef SCALING_RESTART_TIMING_ONLY
  (void)time; (void)a; (void)b; (void)kind; (void)owner;
  (void)drop; (void)nowTime; (void)earliest;
  return;
#else
  CommonFrame* f=state().active;
  if(!f || !f->focus || time<=nowTime || (kind!=5 && kind!=6)) return;
  Cell& c=state().cells[f->ctx]; ++c.positiveOffers;
  if(drop) ++c.budgetDrops;
  else { ++c.inBudget;
    if(time<earliest) ++c.earlier; else if(time==earliest) ++c.ties; else ++c.later;
  }
  // Budget rejection is deliberate request semantics. Count those offers,
  // but sample only in-budget events to study subsequent frontier discard.
  if(drop || !f->selected || a<0 || b<0 || owner<0) return;
  State& s=state(); const Count ordinal=++s.sampleOffers;
  int slot=-1;
  if(s.sampleCount<SAMPLES) slot=s.sampleCount++;
  else if((ordinal & 4095ULL)==0) slot=(int)((ordinal>>12)&(SAMPLES-1));
  if(slot<0) return;
  Sample& x=s.samples[slot]; x.event.time=time; x.event.a=a; x.event.b=b;
  x.event.kind=kind; x.event.owner=owner; x.budgetDrop=drop;
#endif
}
inline void role(LL span,Count leaves) {
  CommonFrame* f=state().active; Role& r=state().roles[f?f->ctx:CONTEXTS];
  ++r.calls;
  if(span==0) { ++r.zeroCalls; r.zeroLeaves+=leaves; }
  else { ++r.nonzeroCalls; r.nonzeroLeaves+=leaves; }
}
inline void activation(Count leaves) {
  CommonFrame* f=state().active; Role& r=state().roles[f?f->ctx:CONTEXTS];
  ++r.activationCalls; r.activationLeaves+=leaves;
}
inline void printCell(const char* tag,int key,const Cell& c) {
  Count ns=0,edges=0; for(int p=0;p<PHASES;++p) { ns+=c.ns[p]; edges+=c.phaseScans[p]; }
  std::printf("%s key=%d attempts=%llu fresh=%llu reuse=%llu normal=%llu early=%llu "
    "fallback=%llu errors=%llu augmented=%llu dualOnly=%llu noProgress=%llu units=%llu "
    "scans=%llu coveredNs=%llu phaseScans=%llu transitions=%llu "
    "positiveOffers=%llu budgetDrops=%llu inBudget=%llu earlier=%llu ties=%llu later=%llu "
    "afterPureDual=%llu afterDissolution=%llu afterZeroAugment=%llu afterOther=%llu "
    "dualNoBoundaryStructure=%llu dualWithBoundaryStructure=%llu "
    "logicalAugmentations=%llu logicalFormations=%llu logicalDissolutions=%llu\n",tag,key,c.attempts,
    c.fresh,c.reuse,c.normal,c.early,c.fallback,c.errors,c.augmented,c.dualOnly,c.noProgress,
    c.units,c.scans,ns,edges,c.transitions,c.positiveOffers,c.budgetDrops,c.inBudget,
    c.earlier,c.ties,c.later,c.afterPureDual,c.afterDissolution,c.afterZeroAugment,c.afterOther,
    c.dualNoBoundaryStructure,c.dualWithBoundaryStructure,
    c.logicalAugmentations,c.logicalFormations,c.logicalDissolutions);
  for(int p=0;p<PHASES;++p) std::printf("%s_PHASE key=%d phase=%d ns=%llu scans=%llu\n",
    tag,key,p,c.ns[p],c.phaseScans[p]);
}
inline void print() {
  const State& s=state();
  std::printf("RESTART_CAPABILITY phaseTiming=%s inheritedWork=measured "
    "shadowSampling=disabled restartFutureOfferCounters=disabled "
    "scope=event-search-frames contextKey=criterion-shell-old exclusive=1 "
    "stageAttribution=measured stageKey=scale-times-16-plus-stage\n",
#ifdef MEASUREMENT_COARSE_TIMING
    "measured"
#else
    "disabled"
#endif
  );
  std::printf("INHERITED_WORK schema=inherited-measurement-v1 queries=%llu "
    "suffixTerms=%llu suffixComparisons=%llu builds=%llu buildNs=%llu "
    "membershipSum=%llu peakMemberships=%llu peakCapacityBytes=%llu "
    "queryTiming=not-measured capacityScope=old-containing-vectors\n",
    s.inheritedQueries,s.inheritedSuffixTerms,s.inheritedSuffixComparisons,
    s.inheritedBuilds,s.inheritedBuildNs,s.inheritedMemberships,
    s.inheritedPeakMemberships,s.inheritedPeakCapacityBytes);
  for(int i=0;i<CONTEXTS;++i) printCell("RESTART_CONTEXT",i,s.cells[i]);
  for(int i=0;i<CAUSES;++i) printCell("RESTART_CAUSE",i,s.causes[i]);
  for(int i=0;i<ScalingPhaseAudit::SCALE_SLOTS;++i)
    for(int j=0;j<ScalingPhaseAudit::STAGES;++j)
      if(s.stages[i][j].attempts)
        printCell("RESTART_STAGE",i*ScalingPhaseAudit::STAGES+j,s.stages[i][j]);
  for(int i=0;i<=CONTEXTS;++i) { const Role& r=s.roles[i];
    if(r.calls || r.activationCalls) std::printf("RESTART_ROLE key=%d calls=%llu "
      "zeroCalls=%llu zeroLeaves=%llu nonzeroCalls=%llu nonzeroLeaves=%llu "
      "activationCalls=%llu activationLeaves=%llu\n",i,r.calls,r.zeroCalls,
      r.zeroLeaves,r.nonzeroCalls,r.nonzeroLeaves,r.activationCalls,r.activationLeaves);
  }
#ifndef SCALING_RESTART_TIMING_ONLY
  std::printf("RESTART_SHADOW selected=%llu sampledBoundaries=%llu sampledEvents=%llu "
    "boundaryExact=%llu boundaryMismatch=%llu boundaryExpired=%llu checkedBoundaries=%llu "
    "contextChanges=%llu sameForest=%llu changedForest=%llu matchingChanged=%llu "
    "formationChanged=%llu dissolutionChanged=%llu nextSamples=%llu nextExact=%llu "
    "nextChangedKey=%llu nextSameToken=%llu nextChangedToken=%llu pendingConsumed=%llu "
    "pendingAtExit=%d inspectedNodes=%llu inspectedVertices=%llu\n",s.selectedTotal,
    s.sampledBoundaries,s.sampledEvents,s.boundaryExact,s.boundaryMismatch,s.boundaryExpired,
    s.checkedBoundaries,s.contextChanges,s.sameForest,s.changedForest,s.matchingChanged,
    s.formationChanged,s.dissolutionChanged,s.nextSamples,s.nextExact,s.nextChangedKey,
    s.nextSameToken,s.nextChangedToken,s.pendingConsumed,s.pending?1:0,
    s.inspectedNodes,s.inspectedVertices);
  for(int i=1;i<EVAL_CODES;++i) std::printf("RESTART_SAMPLE code=%d boundary=%llu next=%llu\n",
    i,s.boundaryCodes[i],s.nextCodes[i]);
#endif
}
} }
#endif
