#ifndef DYNAMIC_NCA_H
#define DYNAMIC_NCA_H

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>
#include "Types.h"
#include "NcaMeasurement.h"
#include "section4_nca.h"

#if defined(MBX_NCA_COLLECT_STATS) || defined(MBX_NCA_CANDIDATE_REPORT) || \
    defined(MBX_NCA_SECTION4_WORKCOUNTS) || defined(MBX_GABOW_SEARCH_AUDIT)
#define MBX_NCA_SECTION4_OPT_STATS_ENABLED 1
#else
#define MBX_NCA_SECTION4_OPT_STATS_ENABLED 0
#endif

namespace Matchbox {

#ifdef MBX_GABOW_SEARCH_AUDIT
// Compatibility diagnostics only: this backend performs no binary lifts.
inline unsigned long long& dncaNcaCalls() { static unsigned long long n=0; return n; }
inline unsigned long long& dncaNcaSteps() { static unsigned long long n=0; return n; }
inline unsigned long long& dncaAddLeafCalls() { static unsigned long long n=0; return n; }
inline unsigned long long& dncaAddLeafSteps() { static unsigned long long n=0; return n; }
inline unsigned long long& dncaMaxLift() { static unsigned long long n=0; return n; }
#endif

// ISOLATED CANDIDATE, not selected by any production or paper build.
// Immutable occurrences backed by the Section 4 three-level constant-query core.
// N original IDs, at most N retained occurrences, at most 3N allocated history.
// refs = one active-endpoint reference + unreleased retained-child references.
// Retirements cascade only when refs reaches zero (O(K) releases over K adds).
// Compaction is insertion-only: after at least 2N historical insertions it
// first gathers/checks <=N retained nodes, then resets/reuses ONE core and its
// allocated storage. Reusable Kept/remap scratch is included in memory_bytes.
// No second persistent or transient full core is constructed by collection.
// It rebuilds <=N retained nodes with linear Section 4 epoch-build work. With
// K actual installations, core insertions including GC copies are O(K+N).
// Reset, lifecycle updates, and queries total O(N+K+Q), including insertion-only
// GC scans/initialization. Updates are amortized O(1), NOT worst-case O(1).
// This accounting requires the Section 4 core's linear total update guarantee;
// capacity-dependent constructor setup is included in each O(N) epoch build.
// Query path: fixed active/current checks and the fixed-work core nca only.
// reset clears the entire solve. Explicit clearNode clears scalar caches;
// retirement alone deliberately preserves them, as the engine expects.
// Observational statistics and the last-installed array are compiled out by
// default. statistics()/coreInsertions() return zero in that configuration.
// All reference counts, current/active maps, cached scalars, and guards remain.
class DynamicNCA {
 public:
#if defined(MBX_NCA_WIDE_MASKS) && MBX_NCA_WIDE_MASKS
  using Core = gabow_nca_section4::Section4Nca;
#else
  using Core = gabow_nca_section4::CompactSection4Nca;
#endif
  using Handle = Core::Handle;
#if defined(MBX_NCA_WIDE_METADATA) && MBX_NCA_WIDE_METADATA
  using MetadataScalar = Size;
#else
  using MetadataScalar = std::uint32_t;
#endif
  // Public only for diagnostic storage accounting; the public ID/cache API
  // remains Size. checkedOriginals bounds all stored IDs and depths to 32 bits.
  using Scalar = MetadataScalar;
  struct Statistics {
    std::uint64_t installs=0, queries=0, retirements=0, retirement_noops=0;
    std::uint64_t safe_reentries=0, rejected_reentries=0, compactions=0;
    std::uint64_t released_occurrences=0, copied_occurrences=0;
    std::size_t high_water_occurrences=0;
  };
  static constexpr bool collectsStatistics() noexcept {
    return MBX_NCA_SECTION4_OPT_STATS_ENABLED != 0;
  }

  explicit DynamicNCA(Size maxNodes = 0) {
    NcaMeasurement::Clock measurementClock(NcaMeasurement::CONSTRUCTOR);

    [&]() { reset(maxNodes); 
    }();

  }
  DynamicNCA(const DynamicNCA&) = delete;
  DynamicNCA& operator=(const DynamicNCA&) = delete;
  ~DynamicNCA() noexcept {
        measurementCapacitySnapshot();
    [&]() {
#ifdef MBX_NCA_CANDIDATE_REPORT
    if (mStats.installs) reportCandidate();
#endif
  
    }();
    NcaMeasurement::detachCapacity(mMeasurementGeneration,mMeasurementBytes);
  }

  void reset(Size maxNodes) {
    NcaMeasurement::Clock measurementClock(NcaMeasurement::RESET);
    NcaMeasurement::stats().resetSlots+=maxNodes;
    measurementCapacitySnapshot();
    [&]() {
    const std::size_t n = checkedOriginals(maxNodes);
#ifdef MBX_NCA_CANDIDATE_REPORT
    if (mStats.installs) reportCandidate();
#endif
    mCore.reset();
    mOccurrences.clear();
    // Discard historical capacities across solves rather than retaining an
    // arbitrarily large previous graph behind a tiny new original universe.
    std::vector<Occurrence>().swap(mOccurrences);
    std::vector<KeptOccurrence>().swap(mScratchKept);
    std::vector<Handle>().swap(mScratchRemap);
    std::vector<Handle>(n, invalid()).swap(mCurrent);
    std::vector<unsigned char>(n, 0).swap(mActive);
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
    std::vector<unsigned char>(n, 0).swap(mLastInstalled);
#endif
    std::vector<MetadataScalar>(n, metadataNull()).swap(mLastParent);
    std::vector<MetadataScalar>(n, 0).swap(mLastDepth);
    mOriginals = n;
    mCoreCapacity = 3 * n;
    mRoot = cNullItm;
    mRetained = 0;
    mMaxDepth = 0;
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
    mStats = Statistics();
#endif
  
    }();
    measurementCapacitySnapshot();
  }

  void addLeaf(Size x, Size par) {
    NcaMeasurement::Clock measurementClock(NcaMeasurement::ADD_LEAF);
    const bool measurementRoot=par==cNullItm;
    if(measurementRoot)++NcaMeasurement::stats().addRootCalls;else ++NcaMeasurement::stats().addLeafNonRootCalls;
    [&]() {
    checkId(x);
    if (mActive[x]) {
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
      ++mStats.rejected_reentries;
#endif
      throw std::logic_error("cannot reinstall an active original ID");
    }
    if (mCurrent[x] != invalid() && mOccurrences[mCurrent[x]].refs != 0) {
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
      ++mStats.rejected_reentries;
#endif
      throw std::logic_error("reentry would replace an ancestor of an active endpoint");
    }
    const bool root = par == cNullItm;
    if (root) {
      if (mRoot != cNullItm)
        throw std::logic_error("the supporting dummy root is unique");
    } else {
      checkId(par);
      if (!mActive[par] || mCurrent[par] == invalid())
        throw std::logic_error("addLeaf requires an active parent");
      if (mRoot == cNullItm)
        throw std::logic_error("supporting root must be installed first");
    }
    // All request-precondition checks precede compaction or any forest mutation.
    if (!root && mOccurrences.size() >= mCoreCapacity) compact();
    const Handle physicalParent = root ? invalid() : mCurrent[par];
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
    const bool reentry = mLastInstalled[x] != 0;
#endif
    if (root) mCore.reset(new Core(mCoreCapacity));
    const Insertion inserted = root ? rootInsertion() : insertLeaf(physicalParent);
    const Handle h = inserted.handle;
    if (h != mOccurrences.size())
      throw std::logic_error("core/occurrence handle mismatch");
    const auto depth = inserted.depth;
    mOccurrences.push_back(Occurrence{static_cast<MetadataScalar>(x), physicalParent, 1});
    if (physicalParent != invalid()) ++mOccurrences[physicalParent].refs;
    mCurrent[x] = h;
    mActive[x] = 1;
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
    mLastInstalled[x] = 1;
#endif
    mLastParent[x] = encodeParent(par);
    mLastDepth[x] = static_cast<MetadataScalar>(depth);
    if (root) mRoot = x;
    mMaxDepth = std::max(mMaxDepth, static_cast<Size>(depth));
    ++mRetained;
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
    ++mStats.installs;
    if (reentry) ++mStats.safe_reentries;
    mStats.high_water_occurrences =
        std::max(mStats.high_water_occurrences, mOccurrences.size());
#endif
#ifdef MBX_GABOW_SEARCH_AUDIT
    ++dncaAddLeafCalls();
#endif
  
    }();
    auto& measurementStats=NcaMeasurement::stats();
    measurementStats.highWaterOccurrences=std::max(measurementStats.highWaterOccurrences,static_cast<NcaMeasurement::Count>(mOccurrences.size()));
    measurementStats.maxDepth=std::max(measurementStats.maxDepth,static_cast<NcaMeasurement::Count>(mMaxDepth));
    if(measurementRoot)measurementCapacitySnapshot();
  }

  void retireNode(Size x) {
    NcaMeasurement::Clock measurementClock(NcaMeasurement::RETIRE);
    const bool measurementEffective=x<mOriginals && mActive[x];
    [&]() {
    checkId(x);
    if (x == mRoot)
      throw std::logic_error("the supporting dummy root cannot retire");
    if (!mActive[x]) {
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
      ++mStats.retirement_noops;
#endif
      return;
    }
    mActive[x] = 0;
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
    ++mStats.retirements;
#endif
    Handle h = mCurrent[x];
    if (h == invalid() || mOccurrences[h].refs == 0)
      throw std::logic_error("active occurrence lost its reference");
    --mOccurrences[h].refs;
    while (mOccurrences[h].refs == 0) {
      --mRetained;
      ++NcaMeasurement::stats().releasedOccurrences;
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
      ++mStats.released_occurrences;
#endif
      const Handle p = mOccurrences[h].parent;
      if (p == invalid()) break;
      if (mOccurrences[p].refs == 0)
        throw std::logic_error("occurrence release underflow");
      --mOccurrences[p].refs;
      h = p;
    }
  
    }();
    if(measurementEffective)++NcaMeasurement::stats().retiredActive;else ++NcaMeasurement::stats().retirementNoops;
  }
  void retire(Size x) { retireNode(x); }

  void clearNode(Size x) {
    NcaMeasurement::Clock measurementClock(NcaMeasurement::CLEAR);

    [&]() {
    if (x >= mOriginals) return;
    retireNode(x);
    mLastParent[x] = metadataNull();
    mLastDepth[x] = 0;
  
    }();

  }

  Size nca(Size u, Size v) {
    NcaMeasurement::Clock measurementClock(NcaMeasurement::QUERY);
    const bool measurementValid=u<mOriginals && v<mOriginals;
    if(measurementValid)++NcaMeasurement::stats().queryValidCalls;else ++NcaMeasurement::stats().queryInvalidCalls;
    const Size measurementResult=[&]() -> Size {
    if (u >= mOriginals || v >= mOriginals) return cNullItm;
    if (!mActive[u] || !mActive[v])
      throw std::logic_error("NCA endpoint is inactive");
    if (mCurrent[u] == invalid() || mCurrent[v] == invalid() || !mCore)
      throw std::logic_error("active NCA endpoint has no current occurrence");
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
    ++mStats.queries;
#endif
#ifdef MBX_GABOW_SEARCH_AUDIT
    ++dncaNcaCalls();
#endif
    return static_cast<Size>(mOccurrences[mCore->nca(mCurrent[u], mCurrent[v])].original);
  
    }();
    if(measurementResult==cNullItm)++NcaMeasurement::stats().queryNullResults;
    return measurementResult;
  }

  Size depth(Size x) const {
    NcaMeasurement::Clock measurementClock(NcaMeasurement::DEPTH);

    const Size measurementResult=[&]() -> Size { return x<mOriginals ? static_cast<Size>(mLastDepth[x]) : 0; 
    }();

    return measurementResult;
  }
  Size parent(Size x) const {
    NcaMeasurement::Clock measurementClock(NcaMeasurement::PARENT);

    const Size measurementResult=[&]() -> Size { return x<mOriginals ? decodeParent(mLastParent[x]) : cNullItm; 
    }();

    return measurementResult;
  }
  Size maxDepth() const noexcept { return mMaxDepth; }
  bool exists(Size x) const noexcept { return x<mOriginals; }
  bool active(Size x) const { checkId(x); return mActive[x]!=0; }
  std::size_t originalCapacity() const noexcept { return mOriginals; }
  std::size_t allocatedOccurrences() const noexcept { return mOccurrences.size(); }
  std::size_t retainedOccurrences() const noexcept { return mRetained; }
  const Statistics& statistics() const noexcept { return mStats; }

  // Includes the root and every retained occurrence copied into a new epoch.
  // No iteration over the core or discarded epochs is needed to report this.
  std::uint64_t coreInsertions() const noexcept {
    return mStats.installs + mStats.copied_occurrences;
  }
  std::size_t memory_bytes() const noexcept {
    return sizeof(*this)+mOccurrences.capacity()*sizeof(Occurrence)
        +mScratchKept.capacity()*sizeof(KeptOccurrence)
        +mScratchRemap.capacity()*sizeof(Handle)
        +mCurrent.capacity()*sizeof(Handle)+mActive.capacity()*sizeof(unsigned char)
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
        +mLastInstalled.capacity()*sizeof(unsigned char)
#endif
        +(mLastParent.capacity()+mLastDepth.capacity())*sizeof(MetadataScalar)
        +(mCore ? mCore->memory_bytes() : 0);
  }

  // Explicit diagnostic only; never on add/query/retire clean paths.
  void validate() const {
    if(mOccurrences.size()>mCoreCapacity || mRetained>mOriginals)
      throw std::logic_error("bounded occurrence capacity invariant");
    if((bool)mCore!=!mOccurrences.empty() || (mCore && mCore->size()!=mOccurrences.size()))
      throw std::logic_error("core allocation invariant");
    if(!mScratchKept.empty()) throw std::logic_error("collection scratch retained live entries");
    std::vector<std::uint32_t> refs(mOccurrences.size(),0);
    std::vector<unsigned char> seen(mOriginals,0);
    std::size_t retained=0;
    for(Size x=0;x<mOriginals;++x) if(mActive[x]) {
      const Handle h=mCurrent[x];
      if(h>=mOccurrences.size() || mOccurrences[h].original!=x)
        throw std::logic_error("active current occurrence invariant");
      const Handle p=mOccurrences[h].parent;
      if(p!=invalid() && p>=h) throw std::logic_error("active immutable parent order invariant");
      const Size expectedParent=p==invalid() ? cNullItm : mOccurrences[p].original;
      if(decodeParent(mLastParent[x])!=expectedParent || mLastDepth[x]!=mCore->depth(h))
        throw std::logic_error("active cached scalar invariant");
      ++refs[h];
    }
    for(Handle h=0;h<mOccurrences.size();++h) {
      const auto& node=mOccurrences[h];
      if(node.parent!=invalid() && node.parent>=h) throw std::logic_error("immutable parent order invariant");
      const auto expectedDepth=node.parent==invalid() ? 0u : mCore->depth(node.parent)+1;
      if(mCore->parent(h)!=node.parent || mCore->depth(h)!=expectedDepth)
        throw std::logic_error("physical core geometry invariant");
      if(mCore->depth(h)>mMaxDepth) throw std::logic_error("historical maximum depth invariant");
      if(!node.refs) continue;
      ++retained;
      if(node.original>=mOriginals || seen[node.original] || mCurrent[node.original]!=h)
        throw std::logic_error("retained original uniqueness invariant");
      seen[node.original]=1;
      if(node.parent!=invalid()) {
        if(!mOccurrences[node.parent].refs) throw std::logic_error("retained parent closure invariant");
        ++refs[node.parent];
      }
    }
    for(Handle h=0;h<mOccurrences.size();++h)
      if(refs[h]!=mOccurrences[h].refs) throw std::logic_error("occurrence reference accounting invariant");
    if(retained!=mRetained) throw std::logic_error("retained occurrence count invariant");
    if(mRoot!=cNullItm && (!mActive[mRoot] || mCurrent[mRoot]!=0))
      throw std::logic_error("permanent root invariant");
  }

  void reportCandidate() const noexcept {
#ifdef MBX_NCA_CANDIDATE_REPORT
    std::fprintf(stderr,"NCA_SECTION4 mode=bounded-section4 originals=%llu adds=%llu core_insertions=%llu queries=%llu retirements=%llu reentries=%llu rejected_reentries=%llu compactions=%llu copied=%llu released=%llu allocated=%llu retained=%llu high_water=%llu max_depth=%llu capacity_bytes=%llu\n",
      (unsigned long long)mOriginals,(unsigned long long)mStats.installs,(unsigned long long)coreInsertions(),(unsigned long long)mStats.queries,
      (unsigned long long)mStats.retirements,(unsigned long long)mStats.safe_reentries,
      (unsigned long long)mStats.rejected_reentries,(unsigned long long)mStats.compactions,
      (unsigned long long)mStats.copied_occurrences,(unsigned long long)mStats.released_occurrences,
      (unsigned long long)mOccurrences.size(),(unsigned long long)mRetained,
      (unsigned long long)mStats.high_water_occurrences,(unsigned long long)mMaxDepth,
      (unsigned long long)memory_bytes());
#endif
  }

 private:
  friend struct BoundedDynamicNcaTestAccess;
  NcaMeasurement::Count mMeasurementGeneration=~NcaMeasurement::Count(0),mMeasurementBytes=0;
  void measurementCapacitySnapshot() {
    NcaMeasurement::Clock observerClock(NcaMeasurement::CAPACITY_OBSERVER);
    // memory_bytes scans macro rows/pool. Bound snapshots to reset/root/GC/
    // destruction boundaries: never add an input-sized scan to ordinary
    // insertion, retirement, parent/depth access or successful query.
    const auto bytes=static_cast<NcaMeasurement::Count>(memory_bytes());
    NcaMeasurement::sampleCapacity(mMeasurementGeneration,mMeasurementBytes,bytes);
    mMeasurementGeneration=NcaMeasurement::stats().generation;mMeasurementBytes=bytes;
  }
  struct Occurrence {
    MetadataScalar original;
    Handle parent;
    std::uint32_t refs;
  };
  // Only collection scratch needs an independent old depth. In particular a
  // clearNode'd inactive ancestor can have a zero scalar cache but nonzero
  // immutable depth while an active descendant still retains it.
  struct KeptOccurrence {
    MetadataScalar original;
    Handle parent;
    std::uint32_t refs, depth;
  };
  std::size_t mOriginals = 0, mCoreCapacity = 0, mRetained = 0;
  Size mRoot = cNullItm, mMaxDepth = 0;
  std::unique_ptr<Core> mCore;
  std::vector<Occurrence> mOccurrences;
  std::vector<KeptOccurrence> mScratchKept;
  std::vector<Handle> mScratchRemap;
  std::vector<Handle> mCurrent;
  std::vector<unsigned char> mActive;
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
  std::vector<unsigned char> mLastInstalled;
#endif
  std::vector<MetadataScalar> mLastParent, mLastDepth;
  Statistics mStats;
  static constexpr Handle invalid() noexcept { return Core::invalid(); }
  static constexpr MetadataScalar metadataNull() noexcept {
#if defined(MBX_NCA_WIDE_METADATA) && MBX_NCA_WIDE_METADATA
    return cNullItm;
#else
    return std::numeric_limits<std::uint32_t>::max();
#endif
  }
  static MetadataScalar encodeParent(Size parent) noexcept {
    return parent==cNullItm ? metadataNull() : static_cast<MetadataScalar>(parent);
  }
  static Size decodeParent(MetadataScalar parent) noexcept {
    return parent==metadataNull() ? cNullItm : static_cast<Size>(parent);
  }
  struct Insertion { Handle handle; std::uint32_t depth; };
  Insertion rootInsertion() const {
    const Handle h=mCore->root();
#if defined(MBX_NCA_SPLIT_INSERT_DEPTH) && MBX_NCA_SPLIT_INSERT_DEPTH
    return Insertion{h,mCore->depth(h)};
#else
    return Insertion{h,0u};
#endif
  }
  Insertion insertLeaf(Handle parent) {
#if defined(MBX_NCA_SPLIT_INSERT_DEPTH) && MBX_NCA_SPLIT_INSERT_DEPTH
    const Handle h=mCore->add_leaf(parent);
    return Insertion{h,mCore->depth(h)};
#else
    const auto result=mCore->add_leaf_with_depth(parent);
    return Insertion{result.handle,result.depth};
#endif
  }
  static std::size_t checkedOriginals(Size n) {
    if (n > std::size_t{0x7fffffff} / 3)
      throw std::invalid_argument("3*N exceeds the immutable core capacity limit");
    return static_cast<std::size_t>(n);
  }
  void checkId(Size x) const {
    if (x >= mOriginals)
      throw std::out_of_range("original ID outside bounded NCA capacity");
  }
  void compact() {
        const bool measurementGC=mCore && mOccurrences.size()>=mCoreCapacity;
    NcaMeasurement::Clock measurementClock(NcaMeasurement::GC,measurementGC);
    if(measurementGC)measurementCapacitySnapshot();
    [&]() {
    if (!mCore || mOccurrences.size() < mCoreCapacity) return;
    if(mOccurrences.size()>mCoreCapacity || mCore->size()!=mOccurrences.size() || mRetained>mOriginals)
      throw std::logic_error("GC allocation/count preflight invariant");
    mScratchKept.clear();
    if(mScratchKept.capacity()<mOriginals) mScratchKept.reserve(mOriginals);
    if(mScratchRemap.empty()) mScratchRemap.assign(mCoreCapacity,invalid());
    else {
      if(mScratchRemap.size()!=mCoreCapacity) throw std::logic_error("GC remap scratch capacity invariant");
    }
    // Phase 1 is read-only with respect to the live core/occurrences/maps. The
    // current-original equality alone rejects duplicate retained originals:
    // two different old slots cannot both equal the one mCurrent[original].
    for (Handle old = 0; old < mOccurrences.size(); ++old) {
      const Occurrence& node = mOccurrences[old];
      // Initialize in this existing parent-before-child scan instead of a
      // separate full-buffer pass. Every parent lookup below refers to an
      // earlier entry written in THIS collection, never a previous epoch.
      if (!node.refs) {
        mScratchRemap[old]=invalid();
        continue;
      }
      if (node.original >= mOriginals || mCurrent[node.original] != old)
        throw std::logic_error("GC retained duplicate/replaced original");
      if (node.parent != invalid() && node.parent >= old)
        throw std::logic_error("GC found invalid immutable parent order");
      if(mCore->parent(old)!=node.parent) throw std::logic_error("GC old core parent disagreement");
      const Handle p = node.parent == invalid() ? invalid() : mScratchRemap[node.parent];
      if (node.parent != invalid() && p == invalid())
        throw std::logic_error("GC lost immutable parent closure/order");
      const Handle h=static_cast<Handle>(mScratchKept.size());
      const auto depth=mCore->depth(old);
      if (mScratchKept.empty()) {
        if (node.parent != invalid() || node.original != mRoot)
          throw std::logic_error("GC lost permanent root");
        if(depth!=0) throw std::logic_error("GC old root depth disagreement");
      } else {
        if (p == invalid()) throw std::logic_error("GC found a second root");
        if(p>=mScratchKept.size() || depth!=mScratchKept[p].depth+1)
          throw std::logic_error("GC old core depth disagreement");
      }
      mScratchRemap[old]=h;
      mScratchKept.push_back(KeptOccurrence{node.original,p,node.refs,depth});
    }
    if (mScratchKept.size() != mRetained || mScratchKept.size() > mOriginals)
      throw std::logic_error("GC retained count mismatch");
    for (Size x = 0; x < mOriginals; ++x) {
      if(mActive[x]) {
        const Handle old=mCurrent[x];
        if(old>=mOccurrences.size() || mOccurrences[old].original!=x || !mOccurrences[old].refs ||
           mScratchRemap[old]==invalid() || mScratchRemap[old]>=mScratchKept.size() ||
           mScratchKept[mScratchRemap[old]].original!=x)
          throw std::logic_error("GC lost active endpoint/original identity");
      }
    }
    if(mRoot==cNullItm || mRoot>=mOriginals || !mActive[mRoot] || mCurrent[mRoot]!=0)
      throw std::logic_error("GC permanent root preflight invariant");
    // Phase 2 reuses the single core and existing occurrence/current storage.
    // An allocation failure or internal core failure is fatal to this instance;
    // invalid external requests have already failed before entering collection.
    mCore->reset_reuse();
    if(mCore->root()!=0 || mCore->size()!=1 || mCore->depth(0)!=0)
      throw std::logic_error("GC reused core root invariant");
    mOccurrences.clear();
    std::fill(mCurrent.begin(),mCurrent.end(),invalid());
    for(Handle h=0;h<mScratchKept.size();++h) {
      const KeptOccurrence& node=mScratchKept[h];
      const Insertion inserted=h==0 ? rootInsertion() : insertLeaf(node.parent);
      if(inserted.handle!=h || inserted.depth!=node.depth || mCore->parent(inserted.handle)!=node.parent)
        throw std::logic_error("GC changed immutable geometry");
      mOccurrences.push_back(Occurrence{node.original,node.parent,node.refs});
      mCurrent[node.original]=h;
    }
    mScratchKept.clear();
#if MBX_NCA_SECTION4_OPT_STATS_ENABLED
    ++mStats.compactions;
    mStats.copied_occurrences += mRetained;
#endif
  
    }();
    if(measurementGC){auto& measurementStats=NcaMeasurement::stats();++measurementStats.gcCalls;measurementStats.gcCopiedOccurrences+=mRetained;measurementCapacitySnapshot();}
  }
};

} // namespace Matchbox
#endif
