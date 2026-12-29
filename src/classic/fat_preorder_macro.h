#ifndef GABOW_NCA_OPTIMIZED_20261126_FAT_PREORDER_MACRO_H
#define GABOW_NCA_OPTIMIZED_20261126_FAT_PREORDER_MACRO_H

// Feature marker for external diagnostic memory accounting and header-mix
// ablations. The original and v1 headers do not define this marker.
#define GABOW_NCA_ANCESTOR_ROW_POOL 1

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace gabow_nca_o1 {

// Optimized isolated fork of Gabow arXiv:1611.07055, Section 2.
// add_leaf only: no reparenting, deletion, general link, or add_root.
// alpha=6/5, beta=10/7, e=4, c=5. Queries use fixed-work word operations;
// updates perform highest-violator recompression and rebuild ancestor tables.
// Standalone Section 2 bounds: O(m+n log^2 n) time, O(n log n) space.
// Capacity is a checked label/handle bound, NOT an eager allocation request.
class FatPreorderMacro {
 public:
  using Handle = std::uint32_t;
  using Label = unsigned __int128;
  struct Ca { Handle ancestor, x_child, y_child; };
  static constexpr Handle invalid() noexcept { return std::numeric_limits<Handle>::max(); }

  explicit FatPreorderMacro(std::size_t capacity) : capacity_(capacity) {
    if (capacity == 0 || capacity > 0x7fffffffULL)
      throw std::invalid_argument("fat-preorder capacity must be in [1,2^31-1]");
    label_limit_ = 5 * fourth(capacity);
    make_thresholds();
  }

  std::size_t capacity() const noexcept { return capacity_; }
  std::size_t size() const noexcept { return nodes_.size(); }
  std::uint64_t recompression_count() const noexcept { return recompressions_; }
  std::uint64_t nodes_recompressed() const noexcept { return reorganized_nodes_; }
  std::uint64_t threshold_setup_count() const noexcept { return threshold_setups_; }
  Handle parent(Handle x) const { check(x); return nodes_[x].parent; }
  std::uint32_t depth(Handle x) const { check(x); return nodes_[x].depth; }

  // New logical epoch, unchanged capacity and exact lookup tables. Return each
  // active ancestor row to its historical-handle pool slot before destroying
  // node headers. Every pool slot already exists: reset is allocation-free.
  // Retained memory is bounded by this object's prior high-water allocation,
  // not by the new (initially zero) logical size. memory_bytes includes it all.
  void reset_reuse() noexcept {
    for (std::size_t i=0; i<nodes_.size(); ++i) {
      ancestor_rows_[i].swap(nodes_[i].ancestors);
      ancestor_rows_[i].clear();
    }
    nodes_.clear();
    scratch_order_.clear();
    recompressions_ = 0;
    reorganized_nodes_ = 0;
  }

  Handle add_leaf(Handle parent_handle = invalid()) {
    if (nodes_.size() == capacity_) throw std::length_error("fat-preorder capacity exhausted");
    if (nodes_.empty()) {
      if (parent_handle != invalid()) throw std::invalid_argument("first node must be the root");
    } else {
      check(parent_handle);
    }
    const Handle result = static_cast<Handle>(nodes_.size());
    // Grow lazily, not to declared capacity. While a node is active its pool
    // slot owns no allocation. After reset, reuse the same slot's old backing
    // row but never its old logical entries or width.
    if (ancestor_rows_.size()<=result) ancestor_rows_.emplace_back();
    Node fresh;
    fresh.ancestors.swap(ancestor_rows_[result]);
    fresh.ancestors.clear();
    fresh.parent = parent_handle;
    if (parent_handle != invalid()) {
      fresh.depth = nodes_[parent_handle].depth + 1;
      fresh.next_sibling = nodes_[parent_handle].first_child;
      fresh.d_parent = nodes_[parent_handle].apex ? parent_handle : nodes_[parent_handle].d_parent;
    }
    nodes_.push_back(std::move(fresh));
    if (parent_handle != invalid()) nodes_[parent_handle].first_child = result;
    Handle violator = result;
    for (Handle a = result; a != invalid(); a = nodes_[a].d_parent) {
      ++nodes_[a].current_size;
      if (5 * nodes_[a].current_size >= 6 * nodes_[a].sigma) violator = a;
    }
    recompress(violator);
    return result;
  }

  // No input-sized loop, recursion, search, allocation, rebuild, or bigint use.
  Ca ca(Handle x, Handle y) const {
    check(x); check(y);
    if (x == y) return Ca{x, x, x};
    const Label px = nodes_[x].p, py = nodes_[y].p;
    const Label difference = px > py ? px - py : py - px;
    const unsigned index = logarithm(difference);
    const auto sx = compressed_side(x, y, difference, index);
    const auto sy = compressed_side(y, x, difference, index);
    if (sx.first != sy.first) throw std::logic_error("compressed characteristic ancestors disagree");
    const Handle c = sx.first, cx = sx.second, cy = sy.second;
    const Handle bx = nodes_[cx].apex && cx != c ? nodes_[cx].parent : cx;
    const Handle by = nodes_[cy].apex && cy != c ? nodes_[cy].parent : cy;
    const Handle a = nodes_[bx].depth <= nodes_[by].depth ? bx : by;
    const Handle ax = a != bx ? nodes_[a].path_down : cx;
    const Handle ay = a != by ? nodes_[a].path_down : cy;
    return Ca{a, ax, ay};
  }

  std::size_t memory_bytes() const noexcept {
    std::size_t result = sizeof(*this) + nodes_.capacity() * sizeof(Node)
        + thresholds_.capacity() * sizeof(Label)
        + scratch_order_.capacity() * sizeof(Handle)
        + ancestor_rows_.capacity() * sizeof(std::vector<Handle>);
    for (const Node& n : nodes_) result += n.ancestors.capacity() * sizeof(Handle);
    for (const auto& row : ancestor_rows_) result += row.capacity() * sizeof(Handle);
    return result;
  }

  // Deliberately expensive diagnostic; NEVER invoked from the query path.
  void validate_invariants() const {
    ensure(nodes_.size()<=ancestor_rows_.size() && ancestor_rows_.size()<=capacity_,
           "ancestor row pool high-water bound");
    for (std::size_t i=0;i<ancestor_rows_.size();++i) {
      ensure(ancestor_rows_[i].empty(),"pooled ancestor row retained logical values");
      if(i<nodes_.size()) ensure(ancestor_rows_[i].capacity()==0,"active ancestor row also owned by pool");
    }
    if (nodes_.empty()) return;
    std::vector<std::uint64_t> sizes(nodes_.size(), 1);
    for (std::size_t i = nodes_.size(); i-- > 0;) {
      const Node& n = nodes_[i];
      if (n.d_parent != invalid()) sizes[n.d_parent] += sizes[i];
    }
    for (Handle x = 0; x < nodes_.size(); ++x) {
      const Node& n = nodes_[x];
      ensure(n.current_size == sizes[x], "dynamic compressed size");
      ensure(5 * n.current_size < 6 * n.sigma, "alpha size invariant");
      ensure(n.hi - n.lo == 5 * fourth(n.sigma) && n.p - n.lo == fourth(n.sigma)
             && n.hi - n.q == fourth(n.sigma), "fat interval lengths");
      ensure(n.p < n.q && n.q <= label_limit_ && n.Q <= n.q, "fat interval bounds");
      if (n.d_parent != invalid()) {
        const Node& p = nodes_[n.d_parent];
        ensure(7 * p.sigma >= 10 * n.sigma, "beta shrinking");
        ensure(p.p < n.lo && n.hi <= p.q, "nested outer interval");
        Handle expected = n.parent;
        while (!nodes_[expected].apex) expected = nodes_[expected].d_parent;
        ensure(n.d_parent == expected, "compressed parent/apex partition");
      }
      for (unsigned i = 0; i < n.ancestors.size(); ++i) {
        Handle expected = invalid();
        for (Handle a = x; a != invalid() && nodes_[a].tau < thresholds_[i]; a = nodes_[a].d_parent)
          expected = a;
        ensure(n.ancestors[i] == expected, "threshold ancestor table");
      }
      for (Handle y = 0; y < nodes_.size(); ++y) {
        bool descendant = false;
        for (Handle a = y; a != invalid(); a = nodes_[a].d_parent)
          if (a == x) { descendant = true; break; }
        ensure(descendant == contains(x, y), "fat preorder ancestry");
        ensure(!(n.lo <= nodes_[y].p && nodes_[y].p < n.p)
               && !(n.q <= nodes_[y].p && nodes_[y].p < n.hi), "guarding intervals");
      }
    }
  }

 private:
  friend struct FatPreorderMacroTestAccess;
  struct Node {
    Handle parent = invalid(), first_child = invalid(), next_sibling = invalid();
    Handle d_parent = invalid(), path_down = invalid();
    std::uint32_t depth = 0;
    bool apex = true;
    std::uint64_t current_size = 0, sigma = 0, work_size = 0;
    Label lo = 0, p = 0, q = 0, hi = 0, Q = 0, tau = 0;
    std::vector<Handle> ancestors;
  };

  // Constructor-only exact arithmetic: powers 10^i and 7^i can exceed 128 bits
  // even when their quotient fits. This small binary integer has no query use.
  struct BigUnsigned {
    std::vector<std::uint32_t> words{1};
    void multiply(unsigned factor) {
      std::uint64_t carry = 0;
      for (auto& w : words) {
        const std::uint64_t value = std::uint64_t(w) * factor + carry;
        w = static_cast<std::uint32_t>(value); carry = value >> 32;
      }
      if (carry) words.push_back(static_cast<std::uint32_t>(carry));
    }
    unsigned bits() const { return static_cast<unsigned>((words.size() - 1) * 32 + 32 - __builtin_clz(words.back())); }
    bool bit(unsigned i) const { return (words[i / 32] >> (i % 32)) & 1u; }
    void shift_bit(bool value) {
      std::uint64_t carry = value;
      for (auto& w : words) {
        const std::uint64_t current = (std::uint64_t(w) << 1) | carry;
        w = static_cast<std::uint32_t>(current); carry = current >> 32;
      }
      if (carry) words.push_back(static_cast<std::uint32_t>(carry));
    }
    bool at_least(const BigUnsigned& other) const {
      if (words.size() != other.words.size()) return words.size() > other.words.size();
      for (std::size_t i = words.size(); i-- > 0;)
        if (words[i] != other.words[i]) return words[i] > other.words[i];
      return true;
    }
    void subtract(const BigUnsigned& other) {
      std::uint64_t borrow = 0;
      for (std::size_t i = 0; i < words.size(); ++i) {
        const std::uint64_t sub = (i < other.words.size() ? std::uint64_t(other.words[i]) : 0) + borrow;
        const std::uint64_t old = words[i];
        words[i] = static_cast<std::uint32_t>(old - sub); borrow = old < sub;
      }
      while (words.size() > 1 && words.back() == 0) words.pop_back();
    }
    static Label ceiling_quotient(const BigUnsigned& numerator, const BigUnsigned& denominator) {
      BigUnsigned remainder; remainder.words[0] = 0;
      Label quotient = 0;
      for (unsigned i = numerator.bits(); i-- > 0;) {
        remainder.shift_bit(numerator.bit(i));
        if (remainder.at_least(denominator)) {
          remainder.subtract(denominator);
          if (i >= 128) throw std::overflow_error("threshold quotient exceeds label width");
          quotient |= Label{1} << i;
        }
      }
      if (remainder.words.size() > 1 || remainder.words[0] != 0) ++quotient;
      return quotient;
    }
  };

  std::size_t capacity_;
  Label label_limit_ = 0;
  std::vector<Node> nodes_;
  // At most one row allocation per historical handle: active in Node, or
  // inactive here. Unused historical slots survive smaller later epochs.
  // High-water slots<=capacity, each backing row O(log capacity) handles.
  std::vector<std::vector<Handle>> ancestor_rows_;
  std::vector<Handle> scratch_order_;
  std::vector<Label> thresholds_;
  std::array<unsigned, 128> base_{};
  std::uint64_t recompressions_ = 0, reorganized_nodes_ = 0;
  std::uint64_t threshold_setups_ = 0;

  static Label fourth(std::uint64_t value) noexcept { const Label square = Label(value) * value; return square * square; }
  static void ensure(bool condition, const char* message) { if (!condition) throw std::logic_error(message); }
  void check(Handle x) const { if (x >= nodes_.size()) throw std::out_of_range("invalid macro handle"); }
  static unsigned msb(Label value) noexcept {
    const auto high = static_cast<std::uint64_t>(value >> 64);
    if (high) return 127u - static_cast<unsigned>(__builtin_clzll(high));
    return 63u - static_cast<unsigned>(__builtin_clzll(static_cast<std::uint64_t>(value)));
  }
  void make_thresholds() {
    ++threshold_setups_;
    BigUnsigned numerator, denominator;
    for (;;) {
      const Label threshold = BigUnsigned::ceiling_quotient(numerator, denominator);
      thresholds_.push_back(threshold);
      if (threshold > label_limit_) break;
      numerator.multiply(10); denominator.multiply(7);
    }
    const unsigned last_real = static_cast<unsigned>(thresholds_.size() - 1);
    thresholds_.push_back(~Label{0}); thresholds_.push_back(~Label{0});
    unsigned index = 0;
    for (unsigned bit = 0; bit <= msb(label_limit_); ++bit) {
      const Label lower = Label{1} << bit;
      while (index < last_real && thresholds_[index + 1] <= lower) ++index;
      base_[bit] = index;
    }
  }
  unsigned logarithm(Label value) const noexcept {
    unsigned index = base_[msb(value)];
    if (thresholds_[index + 1] <= value) ++index;
    if (thresholds_[index + 1] <= value) ++index;
    return index;
  }
  bool contains(Handle ancestor, Handle x) const noexcept {
    return nodes_[ancestor].p <= nodes_[x].p && nodes_[x].p < nodes_[ancestor].q;
  }
  std::pair<Handle, Handle> compressed_side(Handle x, Handle y, Label difference, unsigned index) const {
    const Handle v = nodes_[x].ancestors[index];
    const Handle w = v == invalid() ? x : nodes_[v].d_parent;
    const bool w_is_a = nodes_[w].tau > difference;
    const Handle a = w_is_a ? w : nodes_[w].d_parent;
    const Handle before_a = w_is_a ? v : w;
    if (contains(a, y)) return {a, a == x ? x : before_a};
    return {nodes_[a].d_parent, a};
  }
  void recompress(Handle v) {
    ++recompressions_;
    scratch_order_.clear();
    scratch_order_.push_back(v);
    auto& order = scratch_order_;
    for (std::size_t i = 0; i < order.size(); ++i)
      for (Handle child = nodes_[order[i]].first_child; child != invalid(); child = nodes_[child].next_sibling)
        order.push_back(child);
    reorganized_nodes_ += order.size();
    for (Handle u : order) { nodes_[u].work_size = 1; nodes_[u].path_down = invalid(); }
    for (std::size_t i = order.size(); i-- > 1;) {
      const Handle u = order[i]; nodes_[nodes_[u].parent].work_size += nodes_[u].work_size;
    }
    for (Handle u : order) {
      Node& n = nodes_[u];
      for (Handle child = n.first_child; child != invalid(); child = nodes_[child].next_sibling) {
        const bool heavy = 2 * nodes_[child].work_size > n.work_size;
        nodes_[child].apex = !heavy;
        if (heavy) n.path_down = child;
      }
      if (u != v) {
        const Node& p = nodes_[n.parent]; n.d_parent = p.apex ? n.parent : p.d_parent;
      }
      n.sigma = n.current_size = n.apex ? n.work_size : 1;
      n.tau = 3 * fourth(n.sigma);
    }
    Node& top = nodes_[v];
    const Label length = 5 * fourth(top.sigma);
    if (top.d_parent == invalid()) top.lo = 0;
    else {
      Node& outside = nodes_[top.d_parent];
      top.lo = outside.Q;
      ensure(top.lo + length <= outside.q, "recompression exhausted expansion interval");
      outside.Q = top.lo + length;
    }
    top.hi = top.lo + length;
    ensure(top.hi <= label_limit_, "fat preorder exceeded checked label capacity");
    for (Handle u : order) {
      Node& n = nodes_[u];
      const Label padding = fourth(n.sigma);
      if (u != v) {
        Node& p = nodes_[n.d_parent];
        n.lo = p.Q; n.hi = n.lo + 5 * padding;
        ensure(n.hi <= p.q, "static numbering exhausted inner interval");
        p.Q = n.hi;
      }
      n.p = n.lo + padding; n.q = n.hi - padding; n.Q = n.p + 1;
    }
    const unsigned width = logarithm(nodes_[0].tau) + 1;
    for (Handle u : order) {
      Node& n = nodes_[u]; n.ancestors.resize(width);
      Handle cursor = u, last = invalid();
      for (unsigned i = 0; i < width; ++i) {
        while (cursor != invalid() && nodes_[cursor].tau < thresholds_[i]) {
          last = cursor; cursor = nodes_[cursor].d_parent;
        }
        n.ancestors[i] = last;
      }
    }
  }
};

}  // namespace gabow_nca_o1
#endif
