#ifndef GABOW_NCA_SECTION4_OPTIMIZED_20261126_H
#define GABOW_NCA_SECTION4_OPTIMIZED_20261126_H

// Isolated Section 4 / Figure 4 construction; no production selector uses it.
// Two mask levels share mu=ceil(log2(H)), above the tested Section 2 macro.
// H is the declared immutable capacity. No arbitrary links, cuts or rerooting.
#include "fat_preorder_macro.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

#ifdef MBX_NCA_SECTION4_WORKCOUNTS
namespace gabow_nca_o1 {
// Read-only diagnostic access through the macro's existing test friend.
// No access from a successful NCA query. The feature guard also supports the
// isolated slot-only ablation paired with the previous non-pooled macro.
struct FatPreorderMacroTestAccess {
  static std::size_t root_table_width(const FatPreorderMacro& tree) {
    return tree.nodes_.empty() ? 0 : tree.nodes_[0].ancestors.size();
  }
  static std::size_t thresholds(const FatPreorderMacro& tree) {
    return tree.thresholds_.size();
  }
  static std::size_t scratch_capacity(const FatPreorderMacro& tree) {
    return tree.scratch_order_.capacity();
  }
  static const void* threshold_storage(const FatPreorderMacro& tree) {
    return tree.thresholds_.data();
  }
  static std::size_t retained_buffer_bytes(const FatPreorderMacro& tree) {
    std::size_t total = tree.nodes_.capacity() * sizeof(tree.nodes_[0])
        + tree.thresholds_.capacity() * sizeof(tree.thresholds_[0])
        + tree.scratch_order_.capacity() * sizeof(tree.scratch_order_[0]);
    for (const auto& node : tree.nodes_)
      total += node.ancestors.capacity() * sizeof(node.ancestors[0]);
#ifdef GABOW_NCA_ANCESTOR_ROW_POOL
    total += tree.ancestor_rows_.capacity() * sizeof(tree.ancestor_rows_[0]);
    for (const auto& row : tree.ancestor_rows_)
      total += row.capacity() * sizeof(row[0]);
#endif
    return total;
  }
  static std::size_t insertion_ancestor_visits(const FatPreorderMacro& tree,
                                             FatPreorderMacro::Handle p) {
    std::size_t count=1;  // The new node itself.
    if (p==FatPreorderMacro::invalid()) return count;
    auto a=tree.nodes_[p].apex ? p : tree.nodes_[p].d_parent;
    for (; a!=FatPreorderMacro::invalid(); a=tree.nodes_[a].d_parent) ++count;
    return count;
  }
};
}
#endif

namespace gabow_nca_section4 {

using Handle=std::uint32_t;
static constexpr Handle invalid_handle() noexcept {
  return std::numeric_limits<Handle>::max();
}
struct Ca { Handle ancestor, x_child, y_child; };
struct Insertion { Handle handle; std::uint32_t depth; };

// Counts named logical work, NOT clocks, CPU instructions or bit complexity.
// Macro cursor/child scans are bounded by its table/recompression accounting;
// constructor-only exact-arithmetic setup is accounted separately in the note.
// Counters describe the current logical epoch. reset_reuse starts a new epoch:
// no constructor/setup is charged again; macro_reuse_resets records the reset.
struct Work {
  std::uint64_t mask_insertions=0, mask_slot_copies=0, mask_promotions=0;
  std::uint64_t macro_insertions=0, macro_recompressed_nodes=0;
  std::uint64_t macro_table_writes=0, macro_ancestor_visits=0;
  std::uint64_t macro_constructors=0, threshold_entries=0;
  std::uint64_t macro_reuse_resets=0;
  std::uint64_t query_layer_visits=0, local_ca_calls=0, macro_queries=0;
  Work& operator+=(const Work& other) noexcept {
    mask_insertions+=other.mask_insertions;
    mask_slot_copies+=other.mask_slot_copies;
    mask_promotions+=other.mask_promotions;
    macro_insertions+=other.macro_insertions;
    macro_recompressed_nodes+=other.macro_recompressed_nodes;
    macro_table_writes+=other.macro_table_writes;
    macro_ancestor_visits+=other.macro_ancestor_visits;
    macro_constructors+=other.macro_constructors;
    threshold_entries+=other.threshold_entries;
    macro_reuse_resets+=other.macro_reuse_resets;
    query_layer_visits+=other.query_layer_visits;
    local_ca_calls+=other.local_ca_calls;
    macro_queries+=other.macro_queries;
    return *this;
  }
};

inline unsigned msb_nonzero(std::uint64_t x) noexcept {
  return 63u-static_cast<unsigned>(__builtin_clzll(x));
}
inline unsigned msb_nonzero(std::uint32_t x) noexcept {
  return 31u-static_cast<unsigned>(__builtin_clz(x));
}
inline unsigned lsb_nonzero(std::uint32_t x) noexcept {
  return static_cast<unsigned>(__builtin_ctz(x));
}
inline unsigned lsb_nonzero(std::uint64_t x) noexcept {
  return static_cast<unsigned>(__builtin_ctzll(x));
}

class MacroLevel {
 public:
  MacroLevel(std::size_t capacity,unsigned) : tree_(capacity) {
#ifdef MBX_NCA_SECTION4_WORKCOUNTS
    work_.macro_constructors=1;
    work_.threshold_entries=gabow_nca_o1::FatPreorderMacroTestAccess::thresholds(tree_);
#endif
  }
  void reset_reuse() noexcept {
    tree_.reset_reuse();
    work_ = Work{};
#ifdef MBX_NCA_SECTION4_WORKCOUNTS
    work_.macro_reuse_resets = 1;
#endif
  }
  Handle add_leaf(Handle p) {
#ifdef MBX_NCA_SECTION4_WORKCOUNTS
    const auto before=tree_.nodes_recompressed();
    work_.macro_ancestor_visits+=
      gabow_nca_o1::FatPreorderMacroTestAccess::insertion_ancestor_visits(tree_,p);
#endif
    const Handle result=tree_.add_leaf(p);
#ifdef MBX_NCA_SECTION4_WORKCOUNTS
    ++work_.macro_insertions;
    const auto changed=tree_.nodes_recompressed()-before;
    work_.macro_recompressed_nodes+=changed;
    // Every node in the single recompressed subtree gets the current root's
    // table width. Thus this is an exact count of ancestor-cell assignments.
    work_.macro_table_writes+=changed*
      gabow_nca_o1::FatPreorderMacroTestAccess::root_table_width(tree_);
#endif
    return result;
  }
  Ca ca(Handle x,Handle y) const {
#ifdef MBX_NCA_SECTION4_WORKCOUNTS
    ++work_.query_layer_visits; ++work_.macro_queries;
#endif
    const auto result=tree_.ca(x,y);
    return {result.ancestor,result.x_child,result.y_child};
  }
  Handle parent(Handle x) const { return tree_.parent(x); }
  std::uint32_t depth(Handle x) const { return tree_.depth(x); }
  std::size_t size() const noexcept { return tree_.size(); }
  std::size_t memory_bytes() const noexcept { return sizeof(*this)+tree_.memory_bytes()-sizeof(tree_); }
  Work work() const noexcept { return work_; }
  std::size_t macro_count() const noexcept { return tree_.size(); }
  std::uint64_t threshold_setup_count() const noexcept { return tree_.threshold_setup_count(); }
 private:
  gabow_nca_o1::FatPreorderMacro tree_;
  mutable Work work_;
};

template<class Upper,class Word=std::uint64_t> class MaskLevel {
  static_assert(std::is_same_v<Word,std::uint32_t> || std::is_same_v<Word,std::uint64_t>,
                "mask words must be explicitly unsigned 32 or 64 bit");
 public:
  MaskLevel(std::size_t capacity,unsigned mu)
      : capacity_(capacity),mu_(checked_mu(mu)),upper_(std::max(std::size_t{1},capacity/mu_),mu_) {}
  static constexpr std::size_t node_bytes() noexcept { return sizeof(Node); }
  static constexpr unsigned word_bits() noexcept { return std::numeric_limits<Word>::digits; }

  // Preserve geometric buffer capacities, not stale handles or group state.
  // No O(capacity) allocation is introduced: only prior-used buffers survive.
  void reset_reuse() noexcept {
    nodes_.clear();
    groups_.clear();
    slots_.clear();
    upper_groups_.clear();
    work_ = Work{};
    upper_.reset_reuse();
  }

  Handle add_leaf(Handle p) { return install<false>(p); }
  Insertion add_leaf_with_depth(Handle p) { return install<true>(p); }

 private:
  // Compile-time result selection keeps the legacy handle-only path intact.
  // The fused path returns the depth actually written to the new node, not a
  // second lookup or an independently inferred adapter-side value.
  template<bool WithDepth>
  std::conditional_t<WithDepth,Insertion,Handle> install(Handle p) {
    if (nodes_.size()==capacity_) throw std::length_error("mask level capacity exhausted");
    if (nodes_.empty()) {
      if (p!=invalid_handle()) throw std::invalid_argument("first mask node must be root");
    } else check(p);
    const Handle h=static_cast<Handle>(nodes_.size());
    const bool root=p==invalid_handle();
    const std::uint32_t inserted_depth=root ? 0u : nodes_[p].depth+1;
    const Handle parent_group=root ? invalid_handle() : nodes_[p].group;
    if (root || full(parent_group)) {
      const Handle g=static_cast<Handle>(groups_.size());
      const auto first=slots_.size();
      slots_.push_back(h);
      groups_.push_back(Group{h,invalid_handle(),first,1,1});
      nodes_.push_back(Node{Word{1},p,inserted_depth,g});
      if (mu_==1) promote(g);
    } else {
      const Node parent=nodes_[p];
      auto& g=groups_[parent_group];
      grow_slots(g);
      const unsigned bit=g.used;
      slots_[g.first+bit]=h; ++g.used;
      nodes_.push_back(Node{parent.ancestors|(Word{1}<<bit),p,inserted_depth,parent_group});
      if (g.used==mu_) promote(parent_group);
    }
#ifdef MBX_NCA_SECTION4_WORKCOUNTS
    ++work_.mask_insertions;
#endif
    if constexpr(WithDepth) return Insertion{h,inserted_depth};
    else return h;
  }

 public:
  Ca ca(Handle x,Handle y) const {
    check(x); check(y);
#ifdef MBX_NCA_SECTION4_WORKCOUNTS
    ++work_.query_layer_visits;
#endif
    if (nodes_[x].group==nodes_[y].group) return local_ca(x,y);
    const auto gx=nodes_[x].group,gy=nodes_[y].group;
    const bool partial_x=!full(gx),partial_y=!full(gy);
    const Handle partial_root_x=groups_[gx].root,partial_root_y=groups_[gy].root;
    const Handle replacement_x=partial_x ? nodes_[partial_root_x].parent : invalid_handle();
    const Handle replacement_y=partial_y ? nodes_[partial_root_y].parent : invalid_handle();
    if (partial_x) x=replacement_x;
    if (partial_y) y=replacement_y;

    // Figure 4: ascend in the contracted tree, then restore the first lower
    // branch if its ancestor coincides with the lower representative.
    const auto high=upper_.ca(groups_[nodes_[x].group].upper,
                              groups_[nodes_[y].group].upper);
    Handle branch_x=invalid_handle(),branch_y=invalid_handle();
    if (high.x_child!=high.ancestor) {
      branch_x=groups_[upper_groups_[high.x_child]].root;
      x=nodes_[branch_x].parent;
    }
    if (high.y_child!=high.ancestor) {
      branch_y=groups_[upper_groups_[high.y_child]].root;
      y=nodes_[branch_y].parent;
    }
    Ca result=local_ca(x,y);
    if (result.x_child==result.ancestor && branch_x!=invalid_handle()) result.x_child=branch_x;
    if (result.y_child==result.ancestor && branch_y!=invalid_handle()) result.y_child=branch_y;

    // The partial-group paragraph must be interpreted using the ANCESTOR,
    // not merely child==replacement: a proper ancestor may legitimately have
    // replacement as its first child. See the explicit regression/proof note.
    if (partial_x && result.ancestor==replacement_x) {
      if (result.x_child!=replacement_x) throw std::logic_error("partial x CA invariant");
      result.x_child=partial_root_x;
    }
    if (partial_y && result.ancestor==replacement_y) {
      if (result.y_child!=replacement_y) throw std::logic_error("partial y CA invariant");
      result.y_child=partial_root_y;
    }
    return result;
  }

  Handle parent(Handle x) const { check(x); return nodes_[x].parent; }
  std::uint32_t depth(Handle x) const { check(x); return nodes_[x].depth; }
  std::size_t size() const noexcept { return nodes_.size(); }
  std::size_t macro_count() const noexcept { return upper_.macro_count(); }
  std::uint64_t threshold_setup_count() const noexcept { return upper_.threshold_setup_count(); }
  std::size_t memory_bytes() const noexcept {
    return sizeof(*this)+nodes_.capacity()*sizeof(Node)+groups_.capacity()*sizeof(Group)
      +(slots_.capacity()+upper_groups_.capacity())*sizeof(Handle)+upper_.memory_bytes()-sizeof(upper_);
  }
  Work work() const noexcept { Work all=work_; all+=upper_.work(); return all; }
 private:
  struct Node { Word ancestors; Handle parent; std::uint32_t depth; Handle group; };
  struct Group { Handle root,upper; std::size_t first; unsigned used,capacity; };
  std::size_t capacity_;
  unsigned mu_;
  Upper upper_;
  std::vector<Node> nodes_;
  std::vector<Group> groups_;
  std::vector<Handle> slots_,upper_groups_;
  mutable Work work_;
  static unsigned checked_mu(unsigned mu) {
    if(!mu || mu>word_bits()) throw std::invalid_argument("mask capacity exceeds selected word width");
    return mu;
  }
  void check(Handle h) const { if (h>=nodes_.size()) throw std::out_of_range("invalid mask handle"); }
  bool full(Handle g) const noexcept { return groups_[g].used==mu_; }
  void grow_slots(Group& g) {
    if (g.used<g.capacity) return;
    const auto capacity=std::min(2*g.capacity,mu_);
    // This group's current block is the tail: extend it without abandoning
    // the old block or explicitly copying its live slots. slots_ may itself
    // reallocate, but all group references are indices, not element pointers.
    // Geometric growth is unchanged; this appends at most the fallback size.
    if (g.first+g.capacity==slots_.size()) {
      slots_.resize(g.first+capacity);
      g.capacity=capacity;
      return;
    }
    const auto before=g.first,next=slots_.size();
    slots_.resize(next+capacity);
    for (unsigned i=0;i<g.used;++i) slots_[next+i]=slots_[before+i];
#ifdef MBX_NCA_SECTION4_WORKCOUNTS
    work_.mask_slot_copies+=g.used;
#endif
    g.first=next;g.capacity=capacity;
  }
  void promote(Handle g) {
    const auto p=nodes_[groups_[g].root].parent;
    const auto upper_parent=p==invalid_handle() ? invalid_handle() : groups_[nodes_[p].group].upper;
    const auto h=upper_.add_leaf(upper_parent);
    if (h!=upper_groups_.size()) throw std::logic_error("upper/lower group translation mismatch");
    upper_groups_.push_back(g);groups_[g].upper=h;
#ifdef MBX_NCA_SECTION4_WORKCOUNTS
    ++work_.mask_promotions;
#endif
  }
  Ca local_ca(Handle x,Handle y) const {
    if (nodes_[x].group!=nodes_[y].group) throw std::logic_error("CA did not reduce to one mask group");
    const auto ax=nodes_[x].ancestors,ay=nodes_[y].ancestors,common=ax&ay;
    if (!common) throw std::logic_error("empty common ancestor mask");
    const auto& group=groups_[nodes_[x].group];
    const Handle a=slots_[group.first+msb_nonzero(common)];
    const auto dx=ax&~ay,dy=ay&~ax;
    if ((a!=x && !dx)||(a!=y && !dy)) throw std::logic_error("missing characteristic branch bit");
#ifdef MBX_NCA_SECTION4_WORKCOUNTS
    ++work_.local_ca_calls;
#endif
    return {a,a==x ? x : slots_[group.first+lsb_nonzero(dx)],
              a==y ? y : slots_[group.first+lsb_nonzero(dy)]};
  }
};

template<class Word> class Section4NcaImpl {
 public:
  using Handle=gabow_nca_section4::Handle;
  static constexpr Handle invalid() noexcept { return invalid_handle(); }
  explicit Section4NcaImpl(std::size_t capacity,unsigned diagnostic_mu=0)
      : capacity_(checked_capacity(capacity)),mu_(choose_mu(capacity_,diagnostic_mu)),tree_(capacity_,mu_) {
    if (tree_.add_leaf(invalid())!=0) throw std::logic_error("root handle mismatch");
  }
  Handle root() const noexcept { return 0; }
  std::size_t capacity() const noexcept { return capacity_; }
  std::size_t size() const noexcept { return tree_.size(); }
  unsigned micro_limit() const noexcept { return mu_; }
  // Reuse the same capacity, mu, immutable threshold setup and global buffers.
  // Handles from the previous epoch are invalid; root is installed again as 0.
  // Reset/rebuild is update-side work, never dispatched by a successful query.
  void reset_reuse() {
    tree_.reset_reuse();
    if (tree_.add_leaf(invalid()) != 0)
      throw std::logic_error("reused root handle mismatch");
  }
  Handle add_leaf(Handle parent) { return tree_.add_leaf(parent); }
  Insertion add_leaf_with_depth(Handle parent) { return tree_.add_leaf_with_depth(parent); }
  static constexpr std::size_t mask_node_bytes() noexcept { return Tree::node_bytes(); }
  static constexpr unsigned mask_word_bits() noexcept { return Tree::word_bits(); }
  Handle parent(Handle x) const { return tree_.parent(x); }
  std::uint32_t depth(Handle x) const { return tree_.depth(x); }
  Ca ca(Handle x,Handle y) const { return tree_.ca(x,y); }
  Handle nca(Handle x,Handle y) const { return tree_.ca(x,y).ancestor; }
  std::size_t macro_count() const noexcept { return tree_.macro_count(); }
  std::uint64_t threshold_setup_count() const noexcept { return tree_.threshold_setup_count(); }
  std::size_t memory_bytes() const noexcept { return sizeof(*this)+tree_.memory_bytes()-sizeof(tree_); }
  Work work() const noexcept { return tree_.work(); }
 private:
  std::size_t capacity_;
  unsigned mu_;
  using Tree=MaskLevel<MaskLevel<MacroLevel,Word>,Word>;
  Tree tree_;
  static std::size_t checked_capacity(std::size_t capacity) {
    if (!capacity||capacity>0x7fffffffu) throw std::invalid_argument("Section 4 capacity must be in [1,2^31-1]");
    return capacity;
  }
  static unsigned choose_mu(std::size_t capacity,unsigned requested) {
    if (requested>std::numeric_limits<Word>::digits)
      throw std::invalid_argument("diagnostic mask capacity exceeds selected word width");
    if (requested) return requested; // Correctness stress only, not a linear-work configuration.
    return capacity==1 ? 1u : msb_nonzero(static_cast<std::uint64_t>(capacity-1))+1;
  }
};

// Preserve the wide diagnostic construction (including mu=33..64). The
// bounded adapter selects the compact type directly: no runtime width switch
// or extra query dispatch is added to normal matching runs. Its H<=2^31-1
// admission bound implies the default mu=ceil(log2(H)) is at most 31.
using Section4Nca=Section4NcaImpl<std::uint64_t>;
using CompactSection4Nca=Section4NcaImpl<std::uint32_t>;

} // namespace gabow_nca_section4
#endif
