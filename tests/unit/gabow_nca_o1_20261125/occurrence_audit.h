#ifndef MBX_EXPERIMENTAL_OCCURRENCE_AUDIT_H
#define MBX_EXPERIMENTAL_OCCURRENCE_AUDIT_H

// Diagnostic lifecycle model only. Ancestor walks and compaction deliberately
// use linear work; this is neither the production NCA nor a complexity proof.
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace MatchboxNcaO1Audit {

class OccurrenceAudit {
public:
  typedef std::size_t Id;
  typedef std::size_t Slot;
  static Slot none() { return std::numeric_limits<Slot>::max(); }

  struct Ref {
    std::uint64_t epoch;
    Slot slot;
    Ref(std::uint64_t e = 0, Slot s = none()) : epoch(e), slot(s) {}
  };

  struct Node {
    Id original;
    Slot parent;
    std::size_t depth;
    Node(Id x, Slot p, std::size_t d) : original(x), parent(p), depth(d) {}
  };

  struct Statistics {
    std::uint64_t installs = 0;
    std::uint64_t safe_reentries = 0;
    std::uint64_t rejected_reentries = 0;
    std::uint64_t retirements = 0;
    std::uint64_t retirement_noops = 0;
    std::uint64_t queries = 0;
    std::uint64_t rejected_queries = 0;
    std::uint64_t ancestor_steps = 0;
    std::uint64_t compactions = 0;
    std::uint64_t reclaimed_occurrences = 0;
    std::size_t high_water_occurrences = 0;
  };

  explicit OccurrenceAudit(std::size_t originals = 0) : mEpoch(0) {
    reset(originals);
  }

  void reset(std::size_t originals) {
    const std::uint64_t next = nextEpoch();
    mNodes.clear();
    mCurrent.assign(originals, none());
    mActive.assign(originals, false);
    mEverInstalled.assign(originals, false);
    mLastDepth.assign(originals, 0);
    mStats = Statistics();
    mEpoch = next;
  }

  Ref addRoot(Id x) { return install(x, none()); }

  Ref addLeaf(Id x, Id parent) {
    checkId(parent);
    if (!mActive[parent] || mCurrent[parent] == none())
      throw std::logic_error("addLeaf requires an active parent");
    return install(x, mCurrent[parent]);
  }

  // Retirement can occur in any order. An inactive ancestor stays retained
  // while a live descendant refers to it; that alone is not an error.
  void retire(Id x) {
    checkId(x);
    if (!mActive[x]) {
      ++mStats.retirement_noops;
      return;
    }
    mActive[x] = false;
    ++mStats.retirements;
  }

  bool active(Id x) const { checkId(x); return mActive[x]; }
  std::size_t lastDepth(Id x) const { checkId(x); return mLastDepth[x]; }
  Ref latestOccurrence(Id x) const { checkId(x); return Ref(mEpoch, mCurrent[x]); }
  std::size_t allocatedOccurrences() const { return mNodes.size(); }
  std::size_t originalCapacity() const { return mCurrent.size(); }
  std::size_t activeCount() const {
    return static_cast<std::size_t>(std::count(mActive.begin(), mActive.end(), true));
  }
  std::size_t retainedOccurrences() const {
    const std::vector<bool> keep = retainedClosure();
    return static_cast<std::size_t>(std::count(keep.begin(), keep.end(), true));
  }
  const Statistics& statistics() const { return mStats; }

  Id nca(Id x, Id y) {
    checkId(x);
    checkId(y);
    return ncaOccurrences(latestOccurrence(x), latestOccurrence(y));
  }

  // Tokens deliberately include an epoch: compaction/reset invalidate all old
  // tokens, even if a numeric slot happens to be reused for another occurrence.
  Id ncaOccurrences(Ref x, Ref y) {
    ++mStats.queries;
    try {
      checkQueryRef(x);
      checkQueryRef(y);
    } catch (const std::logic_error&) {
      ++mStats.rejected_queries;
      throw;
    }
    Slot a = x.slot, b = y.slot;
    while (mNodes[a].depth > mNodes[b].depth) {
      a = mNodes[a].parent;
      ++mStats.ancestor_steps;
    }
    while (mNodes[b].depth > mNodes[a].depth) {
      b = mNodes[b].parent;
      ++mStats.ancestor_steps;
    }
    while (a != b) {
      a = mNodes[a].parent;
      b = mNodes[b].parent;
      mStats.ancestor_steps += 2;
      if (a == none() || b == none()) return none();
    }
    return mNodes[a].original;
  }

  std::vector<Id> activeAncestry(Id x) const {
    checkId(x);
    const Ref ref = latestOccurrence(x);
    checkQueryRef(ref);
    std::vector<Id> result;
    for (Slot p = ref.slot; p != none(); p = mNodes[p].parent)
      result.push_back(mNodes[p].original);
    return result;
  }

  // Rebuild only the immutable parent closure of active endpoints. No flattening
  // or original-ID parent reconstruction is allowed. Retired scalar depths are
  // intentionally kept, including vertices whose occurrence is now reclaimed.
  void compact() {
    const std::vector<bool> keep = retainedClosure();
    verifyUniqueOriginals(keep);
    const std::uint64_t next = nextEpoch();
    std::vector<Slot> remap(mNodes.size(), none());
    std::vector<Node> rebuilt;
    rebuilt.reserve(static_cast<std::size_t>(std::count(keep.begin(), keep.end(), true)));
    for (Slot old = 0; old < mNodes.size(); ++old) {
      if (!keep[old]) continue;
      const Node& node = mNodes[old];
      const Slot parent = node.parent == none() ? none() : remap[node.parent];
      if (node.parent != none() && parent == none())
        throw std::logic_error("retained closure lost a parent");
      remap[old] = rebuilt.size();
      rebuilt.push_back(Node(node.original, parent, node.depth));
    }
    std::vector<Slot> current(mCurrent.size(), none());
    for (Id x = 0; x < mCurrent.size(); ++x)
      if (mCurrent[x] != none()) current[x] = remap[mCurrent[x]];
    const std::size_t removed = mNodes.size() - rebuilt.size();
    mNodes.swap(rebuilt);
    mCurrent.swap(current);
    mEpoch = next;
    ++mStats.compactions;
    mStats.reclaimed_occurrences += removed;
  }

  bool compactIfNeeded(std::size_t allocationThreshold) {
    if (allocatedOccurrences() <= allocationThreshold) return false;
    compact();
    return true;
  }

  void validate() const {
    for (Slot i = 0; i < mNodes.size(); ++i) {
      const Node& n = mNodes[i];
      if (n.original >= mCurrent.size()) throw std::logic_error("invalid original ID");
      if (n.parent != none() && n.parent >= i)
        throw std::logic_error("non-immutable parent order");
      const std::size_t expected = n.parent == none() ? 0 : mNodes[n.parent].depth + 1;
      if (n.depth != expected) throw std::logic_error("occurrence depth changed");
    }
    for (Id x = 0; x < mCurrent.size(); ++x) {
      if (mActive[x]) {
        checkQueryRef(latestOccurrence(x));
        if (mLastDepth[x] != mNodes[mCurrent[x]].depth)
          throw std::logic_error("active cached depth mismatch");
      }
    }
    verifyUniqueOriginals(retainedClosure());
  }

  // Stable model-state serialization, excluding diagnostics. Rejected requests
  // may increment rejection counters but must leave this string unchanged.
  std::string state() const {
    std::ostringstream out;
    out << "epoch=" << mEpoch << ";nodes=";
    for (const Node& node : mNodes)
      out << node.original << ',' << node.parent << ',' << node.depth << ';';
    out << "ids=";
    for (Id x = 0; x < mCurrent.size(); ++x)
      out << x << ',' << mCurrent[x] << ',' << mActive[x] << ','
          << mEverInstalled[x] << ',' << mLastDepth[x] << ';';
    return out.str();
  }

  std::string describe() const {
    std::ostringstream out;
    out << "OccurrenceAudit active=" << activeCount()
        << " allocated=" << allocatedOccurrences()
        << " retained=" << retainedOccurrences()
        << " installs=" << mStats.installs
        << " reentries=" << mStats.safe_reentries
        << " rejected_reentries=" << mStats.rejected_reentries
        << " retirements=" << mStats.retirements
        << " queries=" << mStats.queries
        << " rejected_queries=" << mStats.rejected_queries
        << " compactions=" << mStats.compactions
        << " reclaimed=" << mStats.reclaimed_occurrences
        << " high_water=" << mStats.high_water_occurrences;
    return out.str();
  }

private:
  std::uint64_t mEpoch;
  std::vector<Node> mNodes;
  std::vector<Slot> mCurrent;
  std::vector<bool> mActive;
  std::vector<bool> mEverInstalled;
  std::vector<std::size_t> mLastDepth;
  Statistics mStats;

  void checkId(Id x) const {
    if (x >= mCurrent.size()) throw std::out_of_range("original ID outside audit capacity");
  }
  std::uint64_t nextEpoch() const {
    if (mEpoch == std::numeric_limits<std::uint64_t>::max())
      throw std::overflow_error("occurrence epoch exhausted");
    return mEpoch + 1;
  }

  Ref install(Id x, Slot parent) {
    checkId(x);
    if (mActive[x]) throw std::logic_error("cannot reinstall an active original ID");
    // Check before changing nodes, maps, active flags, or cached depths.
    for (Id endpoint = 0; endpoint < mCurrent.size(); ++endpoint) {
      if (!mActive[endpoint]) continue;
      for (Slot p = mCurrent[endpoint]; p != none(); p = mNodes[p].parent) {
        ++mStats.ancestor_steps;
        if (mNodes[p].original == x) {
          ++mStats.rejected_reentries;
          throw std::logic_error("reentry would replace an ancestor of an active endpoint");
        }
      }
    }
    const std::size_t depth = parent == none() ? 0 : mNodes[parent].depth + 1;
    const Slot slot = mNodes.size();
    mNodes.push_back(Node(x, parent, depth));
    if (mEverInstalled[x]) ++mStats.safe_reentries;
    mEverInstalled[x] = true;
    mCurrent[x] = slot;
    mActive[x] = true;
    mLastDepth[x] = depth;
    ++mStats.installs;
    mStats.high_water_occurrences = std::max(mStats.high_water_occurrences, mNodes.size());
    return Ref(mEpoch, slot);
  }

  void checkQueryRef(Ref ref) const {
    if (ref.epoch != mEpoch || ref.slot >= mNodes.size())
      throw std::logic_error("query references a stale occurrence token");
    const Id x = mNodes[ref.slot].original;
    if (!mActive[x]) throw std::logic_error("query endpoint is inactive");
    if (mCurrent[x] != ref.slot) throw std::logic_error("query endpoint is replaced");
    for (Slot p = ref.slot; p != none(); p = mNodes[p].parent)
      if (mCurrent[mNodes[p].original] != p)
        throw std::logic_error("query has a replaced ancestor occurrence");
  }

  std::vector<bool> retainedClosure() const {
    std::vector<bool> keep(mNodes.size(), false);
    for (Id x = 0; x < mCurrent.size(); ++x) {
      if (!mActive[x]) continue;
      if (mCurrent[x] >= mNodes.size()) throw std::logic_error("active endpoint has no occurrence");
      for (Slot p = mCurrent[x]; p != none() && !keep[p]; p = mNodes[p].parent)
        keep[p] = true;
    }
    return keep;
  }

  void verifyUniqueOriginals(const std::vector<bool>& keep) const {
    std::vector<bool> seen(mCurrent.size(), false);
    for (Slot i = 0; i < mNodes.size(); ++i) {
      if (!keep[i]) continue;
      const Id x = mNodes[i].original;
      if (seen[x]) throw std::logic_error("retained closure contains multiple occurrences of one ID");
      seen[x] = true;
    }
  }
};

} // namespace MatchboxNcaO1Audit
#endif
