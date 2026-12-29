#ifndef MATCHBOX_CLASSIC_MEASUREMENT_H
#define MATCHBOX_CLASSIC_MEASUREMENT_H
// Observer only. No queue keys, tree labels, duals or stopping decisions change.
#include <chrono>
#include <cstdio>
#include <vector>
#include <algorithm>
namespace Matchbox { namespace ClassicMeasurement {
typedef unsigned long long Count;
enum Stage { INIT=0, SELECT_D12, SELECT_D3, SELECT_D4, DISPATCH_DUAL,
  GROW, CONTRACT, EXPAND, AUGMENT, SETTLE, TREE_TEARDOWN,
  CANDIDATE_DISCOVERY, FINALIZATION, CLEANUP, OTHER, OBSERVER, STAGES };
inline const char* name(int i) {
  static const char* names[STAGES]={"init","select_d12","select_d3","select_d4",
    "dispatch_dual","grow","contract","expand","augment","settle",
    "tree_teardown","candidate_discovery","finalization","cleanup","other","observer"};
  return names[i];
}
inline Count now() {
#ifdef MEASUREMENT_COARSE_TIMING
  return (Count)std::chrono::duration_cast<std::chrono::nanoseconds>(
    std::chrono::steady_clock::now().time_since_epoch()).count();
#else
  return 0;
#endif
}
struct State {
  State() : active(false), phase(OTHER), tick(0), start(0), computeNs(0),
    contractions(0), contractionChildren(0), contractionVertices(0),
    maxContractionVertices(0), maxNesting(0), expansions(0), expansionChildren(0),
    expansionVertices(0), treeTeardowns(0), teardownListed(0), teardownVisited(0),
    teardownRelabelled(0), treeAdds(0), pathPairWrites(0), matePairWrites(0),
    materializeFrames(0), maxMaterializeFrames(0), peakD3Queue(0),
    d3Invalid(0), d3StateStale(0), d3Superseded(0), d3KeyChanged(0) {
    for(int i=0;i<STAGES;++i) ns[i]=segments[i]=0;
  }
  bool active; int phase; Count tick,start,computeNs,ns[STAGES],segments[STAGES];
  Count contractions,contractionChildren,contractionVertices,maxContractionVertices,maxNesting;
  Count expansions,expansionChildren,expansionVertices,treeTeardowns,teardownListed;
  Count teardownVisited,teardownRelabelled,treeAdds,pathPairWrites,matePairWrites;
  Count materializeFrames,maxMaterializeFrames,peakD3Queue;
  Count d3Invalid,d3StateStale,d3Superseded,d3KeyChanged;
  std::vector<Count> nesting;
};
inline State& state() { static State s; return s; }
inline void reset() { state()=State(); }
inline void set(int phase) {
  State& s=state(); if(!s.active || s.phase==phase) return;
#ifdef MEASUREMENT_COARSE_TIMING
  const Count t=now(); s.ns[s.phase]+=t-s.tick;
  s.tick=t;
#endif
  s.phase=phase; ++s.segments[phase];
}
struct Scope {
  explicit Scope(int phase) : previous(state().phase) { set(phase); }
  ~Scope() { set(previous); }
  int previous;
};
struct ComputeScope {
  ComputeScope() {
    State& s=state(); s.active=true; s.phase=INIT;
#ifdef MEASUREMENT_COARSE_TIMING
    s.start=s.tick=now();
#endif
    ++s.segments[INIT];
  }
  ~ComputeScope() {
    State& s=state();
#ifdef MEASUREMENT_COARSE_TIMING
    const Count t=now(); s.ns[s.phase]+=t-s.tick;
    s.computeNs+=t-s.start;
#endif
    s.active=false;
  }
};
inline void contract(Size id,const std::vector<Size>& children,Size vertices) {
  Scope observer(OBSERVER);
  State& s=state(); ++s.contractions; s.contractionChildren+=children.size();
  s.contractionVertices+=vertices;
  s.maxContractionVertices=std::max(s.maxContractionVertices,(Count)vertices);
  if(id>=s.nesting.size()) s.nesting.resize(id+1,0);
  Count depth=1;
  for(Size child:children) if(child<s.nesting.size()) depth=std::max(depth,s.nesting[child]+1);
  s.nesting[id]=depth; s.maxNesting=std::max(s.maxNesting,depth);
}
inline void print(FILE* out=stdout) {
  const State& s=state(); Count sum=0; for(int i=0;i<STAGES;++i) sum+=s.ns[i];
  std::fprintf(out,"CLASSIC_CAPABILITY schema=classic-measurement-v2 counts=measured timing=%s scope=compute-body-exclusive hotTimers=disabled nestingScope=contraction-child-depth pathScope=pair-writes-not-distinct-path-length materializeScope=frame-processing-iterations expansionScope=materialized-header-memberships\n",
#ifdef MEASUREMENT_COARSE_TIMING
    "measured"
#else
    "disabled"
#endif
  );
  std::fprintf(out,"CLASSIC_PHASE_TOTAL compute_ns=%llu accounted_ns=%llu stages=%d active=%d\n",s.computeNs,sum,STAGES,s.active?1:0);
  for(int i=0;i<STAGES;++i) std::fprintf(out,"CLASSIC_STAGE stage=%s ns=%llu segments=%llu\n",name(i),s.ns[i],s.segments[i]);
  std::fprintf(out,"CLASSIC_WORK contractions=%llu contractionChildren=%llu contractionVertices=%llu maxContractionVertices=%llu maxNesting=%llu expansions=%llu expansionChildren=%llu expansionVertices=%llu treeTeardowns=%llu teardownListed=%llu teardownVisited=%llu teardownRelabelled=%llu treeAdds=%llu pathPairWrites=%llu matePairWrites=%llu materializeFrames=%llu maxMaterializeFrames=%llu peakD3Queue=%llu d3Invalid=%llu d3StateStale=%llu d3Superseded=%llu d3KeyChanged=%llu nestingCapacityBytes=%llu\n",
    s.contractions,s.contractionChildren,s.contractionVertices,s.maxContractionVertices,s.maxNesting,
    s.expansions,s.expansionChildren,s.expansionVertices,s.treeTeardowns,s.teardownListed,
    s.teardownVisited,s.teardownRelabelled,s.treeAdds,s.pathPairWrites,s.matePairWrites,
    s.materializeFrames,s.maxMaterializeFrames,s.peakD3Queue,s.d3Invalid,s.d3StateStale,
    s.d3Superseded,s.d3KeyChanged,(Count)(s.nesting.capacity()*sizeof(Count)));
}
} }
#endif
