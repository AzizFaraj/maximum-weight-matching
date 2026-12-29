#include "bounded_section4_nca.h"
#include "../gabow_nca_o1_20261125/occurrence_audit.h"
#include <algorithm>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

using Matchbox::DynamicNCA;
using Matchbox::Size;
using Matchbox::cNullItm;
using Audit=MatchboxNcaO1Audit::OccurrenceAudit;
static_assert(!DynamicNCA::collectsStatistics(), "clean test must compile statistics out");
static void check(bool value,const char* message) { if(!value) throw std::runtime_error(message); }
static void zero_stats(const DynamicNCA& tree) {
  const auto& s=tree.statistics();
  check(s.installs==0 && s.queries==0 && s.retirements==0 && s.retirement_noops==0 &&
        s.safe_reentries==0 && s.rejected_reentries==0 && s.compactions==0 &&
        s.released_occurrences==0 && s.copied_occurrences==0 && s.high_water_occurrences==0 &&
        tree.coreInsertions()==0,"clean path updated observational counters");
}
namespace Matchbox {
struct BoundedDynamicNcaTestAccess {
  static const void* core(const DynamicNCA& tree) { return tree.mCore.get(); }
  static std::uint64_t setups(const DynamicNCA& tree) { return tree.mCore->threshold_setup_count(); }
  static std::size_t occurrence_bytes() { return sizeof(DynamicNCA::Occurrence); }
  static void bad_parent(DynamicNCA& tree,Size x) {
    auto& node=tree.mOccurrences[tree.mCurrent[x]];
    const auto old=node.parent;
    node.parent=DynamicNCA::invalid()-1;
    bool rejected=false;
    try { tree.validate(); } catch(const std::logic_error&) { rejected=true; }
    node.parent=old;
    check(rejected,"validate failed to reject corrupt active parent before dereference");
    tree.validate();
  }
};
}
int main() {
  try {
    std::mt19937 rng(20261126);
    std::uint64_t queries=0,collections=0;
    for(Size n:{Size(2),Size(8),Size(33),Size(137)}) {
      DynamicNCA tree(n); Audit oracle(n);
      const Size root=n-1;
      tree.addLeaf(root,cNullItm); oracle.addRoot(root);
      const void* core=Matchbox::BoundedDynamicNcaTestAccess::core(tree);
      std::vector<Size> order(n-1); std::iota(order.begin(),order.end(),Size{0});
      for(unsigned round=0;round<200;++round) {
        std::shuffle(order.begin(),order.end(),rng);
        std::vector<Size> active{root};
        for(Size x:order) {
          const Size parent=active[static_cast<std::size_t>(rng())%active.size()];
          const auto allocated=tree.allocatedOccurrences();
          oracle.addLeaf(x,parent); tree.addLeaf(x,parent);
          if(tree.allocatedOccurrences()<allocated) ++collections;
          active.push_back(x);
          check(tree.depth(x)==oracle.lastDepth(x),"clean insertion depth differs");
        }
        for(unsigned q=0;q<500;++q) {
          const auto x=active[static_cast<std::size_t>(rng())%active.size()];
          const auto y=active[static_cast<std::size_t>(rng())%active.size()];
          check(tree.nca(x,y)==oracle.nca(x,y),"clean NCA differs from independent model"); ++queries;
        }
        std::shuffle(order.begin(),order.end(),rng);
        for(Size x:order) {
          oracle.retire(x);
          if((round+static_cast<unsigned>(x))%3==0) tree.clearNode(x); else tree.retire(x);
          tree.validate();
        }
        check(tree.retainedOccurrences()==1,"clean release retained dead occurrences");
        check(Matchbox::BoundedDynamicNcaTestAccess::core(tree)==core,"clean GC replaced core");
        check(Matchbox::BoundedDynamicNcaTestAccess::setups(tree)==1,"clean GC reconstructed constant tables");
        zero_stats(tree);
      }
    }
    check(collections>0,"clean test missed history compaction");
    DynamicNCA tree(8); tree.addLeaf(7,cNullItm); tree.addLeaf(1,7); tree.addLeaf(2,1);
    tree.clearNode(1);
    for(unsigned i=0;i<200;++i) {
      tree.addLeaf(3,7); check(tree.nca(2,3)==7,"cleared inactive ancestor lost through clean GC");
      tree.retire(3); check(tree.depth(1)==0 && tree.parent(1)==cNullItm,"clean GC restored cleared scalar cache");
    }
    const auto before=tree.allocatedOccurrences();
    bool rejected=false; try { tree.addLeaf(1,7); } catch(const std::logic_error&) { rejected=true; }
    check(rejected && tree.allocatedOccurrences()==before,"clean retained reentry changed history");
    tree.retire(2); tree.addLeaf(1,7); tree.validate();
    Matchbox::BoundedDynamicNcaTestAccess::bad_parent(tree,1);
    zero_stats(tree);
    std::cout<<"CLEAN_BOUNDED_PASS queries="<<queries<<" collections="<<collections
             <<" statistics=compiled-out occurrence_bytes="
             <<Matchbox::BoundedDynamicNcaTestAccess::occurrence_bytes()<<'\n';
  } catch(const std::exception& e) { std::cerr<<"CLEAN_BOUNDED_FAIL "<<e.what()<<'\n'; return 1; }
}
