#ifndef MBX_SECTION4_NCA_MEASUREMENT_H
#define MBX_SECTION4_NCA_MEASUREMENT_H
// Observation only. No clocks are read in counting or coarse-profile modes.
// Timing is hierarchical EXCLUSIVE time: child reset/retire/GC/capacity work
// is removed from its parent constructor/clear/add interval before aggregation.
#include <cstdint>
#include <cstdio>
#include <algorithm>
#include <stdexcept>
#ifdef MEASUREMENT_NCA_DETAIL
#include <chrono>
#endif
#ifndef MEASUREMENT_COUNTING
#error "Section 4 NCA observer must not enter clean or trace builds"
#endif
namespace Matchbox { namespace NcaMeasurement {
using Count=std::uint64_t;
enum Operation { CONSTRUCTOR, RESET, ADD_LEAF, QUERY, RETIRE, CLEAR,
                 GC, PARENT, DEPTH, CAPACITY_OBSERVER, OPERATIONS };
class Clock;
struct Stats {
  Count generation=0,queryBackend=0,calls[OPERATIONS]{},ns[OPERATIONS]{},inclusiveNs[OPERATIONS]{};
  Count queryValidCalls=0,queryInvalidCalls=0,queryNullResults=0;
  Count addRootCalls=0,addLeafNonRootCalls=0,resetSlots=0;
  Count retiredActive=0,retirementNoops=0,releasedOccurrences=0;
  Count gcCalls=0,gcCopiedOccurrences=0,highWaterOccurrences=0,maxDepth=0;
  Count sampledCurrentCapacityBytes=0,sampledPeakCapacityBytes=0,capacitySamples=0;
  Count observedNs=0,clockReads=0,clockNestingErrors=0;
  Clock* top=nullptr;
};
inline Stats& stats(){static Stats value;return value;}
inline bool timingEnabled(){
#ifdef MEASUREMENT_NCA_DETAIL
  return true;
#else
  return false;
#endif
}
inline void begin(bool queryBackend){
  if(stats().top)throw std::logic_error("resetting active NCA measurement clock");
  const Count next=stats().generation+1;
  stats()=Stats();stats().generation=next;stats().queryBackend=queryBackend?1:0;
}
class Clock {
 public:
  explicit Clock(Operation op,bool active=true):operation_(op),active_(active){
    if(!active_)return;
#ifdef MEASUREMENT_NCA_DETAIL
    parent_=stats().top;stats().top=this;start_=now();
#endif
    ++stats().calls[operation_];
  }
  Clock(const Clock&)=delete;Clock& operator=(const Clock&)=delete;
  ~Clock(){stop();}
  void stop(){
    if(!active_)return;
#ifdef MEASUREMENT_NCA_DETAIL
    const Count stop=now(),elapsed=stop-start_;
    if(stats().top!=this || elapsed<children_){++stats().clockNestingErrors;}
    else {
      stats().ns[operation_]+=elapsed-children_;
      stats().inclusiveNs[operation_]+=elapsed;
      if(parent_)parent_->children_+=elapsed;
      else stats().observedNs+=elapsed;
    }
    stats().top=parent_;
#endif
    active_=false;
  }
 private:
  Operation operation_;bool active_;
#ifdef MEASUREMENT_NCA_DETAIL
  Clock* parent_=nullptr;Count start_=0,children_=0;
  static Count now(){
    ++stats().clockReads;
    return static_cast<Count>(std::chrono::duration_cast<std::chrono::nanoseconds>(
      std::chrono::steady_clock::now().time_since_epoch()).count());
  }
#endif
};
inline Count sumExclusive(){Count total=0;for(unsigned i=0;i<OPERATIONS;++i)total+=stats().ns[i];return total;}
inline void sampleCapacity(Count generation,Count oldBytes,Count nextBytes){
  Stats& s=stats();
  if(generation==s.generation){
    if(s.sampledCurrentCapacityBytes<oldBytes)throw std::logic_error("NCA capacity observer accounting underflow");
    s.sampledCurrentCapacityBytes-=oldBytes;
  }
  s.sampledCurrentCapacityBytes+=nextBytes;
  s.sampledPeakCapacityBytes=std::max(s.sampledPeakCapacityBytes,s.sampledCurrentCapacityBytes);
  ++s.capacitySamples;
}
inline void detachCapacity(Count generation,Count bytes) noexcept {
  Stats& s=stats();
  if(generation==s.generation){
    if(s.sampledCurrentCapacityBytes<bytes){++s.clockNestingErrors;return;}
    s.sampledCurrentCapacityBytes-=bytes;
  }
}
inline void print(FILE* output=stdout){
  const Stats& s=stats();
  std::fprintf(output,
    "NCA_CAPABILITY schema=nca-section4-v2 backend=section4-constant-query "
    "structureObserved=1 queryBackend=%llu counting=1 timing=%d capacity=sampled "
    "capacityScope=lifecycle-boundary-owned-capacity-not-RSS destructionTiming=0 "
    "timingScope=exclusive-inclusive-instrumented nestedTiming=exclusive-additive "
    "coreEpochWork=not-collected binaryLiftingWork=not-applicable\n",
    static_cast<unsigned long long>(s.queryBackend),timingEnabled()?1:0);
  std::fprintf(output,"NCA_WORK");
#define MBX_S4_NCA_VALUE(name,value) std::fprintf(output," " name "=%llu",static_cast<unsigned long long>(value))
  MBX_S4_NCA_VALUE("queryCalls",s.calls[QUERY]);
  MBX_S4_NCA_VALUE("queryValidCalls",s.queryValidCalls);
  MBX_S4_NCA_VALUE("queryInvalidCalls",s.queryInvalidCalls);
  MBX_S4_NCA_VALUE("queryNullResults",s.queryNullResults);
  MBX_S4_NCA_VALUE("addLeafCalls",s.calls[ADD_LEAF]);
  MBX_S4_NCA_VALUE("addRootCalls",s.addRootCalls);
  MBX_S4_NCA_VALUE("addLeafNonRootCalls",s.addLeafNonRootCalls);
  MBX_S4_NCA_VALUE("resetCalls",s.calls[RESET]);
  MBX_S4_NCA_VALUE("resetSlots",s.resetSlots);
  MBX_S4_NCA_VALUE("constructorCalls",s.calls[CONSTRUCTOR]);
  MBX_S4_NCA_VALUE("clearCalls",s.calls[CLEAR]);
  MBX_S4_NCA_VALUE("retireCalls",s.calls[RETIRE]);
  MBX_S4_NCA_VALUE("retiredActive",s.retiredActive);
  MBX_S4_NCA_VALUE("retirementNoops",s.retirementNoops);
  MBX_S4_NCA_VALUE("releasedOccurrences",s.releasedOccurrences);
  MBX_S4_NCA_VALUE("gcCalls",s.gcCalls);
  MBX_S4_NCA_VALUE("gcCopiedOccurrences",s.gcCopiedOccurrences);
  MBX_S4_NCA_VALUE("highWaterOccurrences",s.highWaterOccurrences);
  MBX_S4_NCA_VALUE("maxDepth",s.maxDepth);
  MBX_S4_NCA_VALUE("parentCalls",s.calls[PARENT]);
  MBX_S4_NCA_VALUE("depthCalls",s.calls[DEPTH]);
  MBX_S4_NCA_VALUE("sampledCurrentCapacityBytes",s.sampledCurrentCapacityBytes);
  MBX_S4_NCA_VALUE("sampledPeakCapacityBytes",s.sampledPeakCapacityBytes);
  MBX_S4_NCA_VALUE("capacitySamples",s.capacitySamples);
  MBX_S4_NCA_VALUE("constructorNs",s.ns[CONSTRUCTOR]);
  MBX_S4_NCA_VALUE("resetNs",s.ns[RESET]);
  MBX_S4_NCA_VALUE("addLeafNs",s.ns[ADD_LEAF]);
  MBX_S4_NCA_VALUE("queryNs",s.ns[QUERY]);
  MBX_S4_NCA_VALUE("retireNs",s.ns[RETIRE]);
  MBX_S4_NCA_VALUE("clearNs",s.ns[CLEAR]);
  MBX_S4_NCA_VALUE("gcNs",s.ns[GC]);
  MBX_S4_NCA_VALUE("parentNs",s.ns[PARENT]);
  MBX_S4_NCA_VALUE("depthNs",s.ns[DEPTH]);
  MBX_S4_NCA_VALUE("capacityObserverNs",s.ns[CAPACITY_OBSERVER]);
  MBX_S4_NCA_VALUE("constructorInclusiveNs",s.inclusiveNs[CONSTRUCTOR]);
  MBX_S4_NCA_VALUE("resetInclusiveNs",s.inclusiveNs[RESET]);
  MBX_S4_NCA_VALUE("addLeafInclusiveNs",s.inclusiveNs[ADD_LEAF]);
  MBX_S4_NCA_VALUE("retireInclusiveNs",s.inclusiveNs[RETIRE]);
  MBX_S4_NCA_VALUE("clearInclusiveNs",s.inclusiveNs[CLEAR]);
  MBX_S4_NCA_VALUE("gcInclusiveNs",s.inclusiveNs[GC]);
  MBX_S4_NCA_VALUE("observedNs",s.observedNs);
  MBX_S4_NCA_VALUE("exclusiveSumNs",sumExclusive());
  MBX_S4_NCA_VALUE("apiBodyNs",sumExclusive()-s.ns[CAPACITY_OBSERVER]);
  MBX_S4_NCA_VALUE("clockReads",s.clockReads);
  MBX_S4_NCA_VALUE("clockNestingErrors",s.clockNestingErrors);
#undef MBX_S4_NCA_VALUE
  std::fprintf(output,"\n");
}
} }
#endif
