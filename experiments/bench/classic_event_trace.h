#ifndef MBX_ISOLATED_CLASSIC_EVENT_TRACE_H
#define MBX_ISOLATED_CLASSIC_EVENT_TRACE_H
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <vector>

// Diagnostic-only. No queue operations or calls into mutating engine helpers.
namespace Matchbox { namespace ClassicEventTrace {
using U64 = std::uint64_t;
constexpr U64 none = std::numeric_limits<U64>::max();
inline U64 bits(double value) { U64 out; std::memcpy(&out, &value, 8); return out; }
inline U64 mix(U64 x) {
  x += UINT64_C(0x9e3779b97f4a7c15);
  x = (x ^ (x >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  x = (x ^ (x >> 27)) * UINT64_C(0x94d049bb133111eb);
  return x ^ (x >> 31);
}
struct Signature {
  U64 count=0, a=0, b=0;
  static Signature atom(U64 vertex) { return {1, mix(vertex), mix(vertex ^ UINT64_C(0xd6e8feb86659fd93))}; }
  void add(const Signature& other) { count+=other.count; a+=other.a; b+=other.b; }
};
struct Hash {
  U64 a=UINT64_C(0xcbf29ce484222325), b=UINT64_C(0x84222325cbf29ce4);
  void word(U64 x) {
    // Explicit little-endian wire order, independent of host representation.
    for (int i=0;i<8;++i) {
      const U64 byte=(x>>(8*i))&255;
      a=(a^byte)*UINT64_C(0x100000001b3);
      b=mix(b ^ (byte + UINT64_C(0x9e3779b97f4a7c15)));
    }
  }
  void string(const char* value) { word(std::strlen(value)); for(;*value;++value) word((unsigned char)*value); }
};
enum Action { Settle=1, Grow=2, Shrink=3, AugmentArc=4, AugmentEdge=5, Expand=6, Terminate=7, Dispatch=8 };
inline const char* name(Action a) {
  static const char* names[]={"invalid","settle","grow","shrink","augment-arc","augment-edge","expand","terminate","dispatch"};
  return names[(unsigned)a];
}
class Sink {
  FILE* file_=nullptr;
  U64 length_=0, blockStart_=1, checkpoint_=4096, from_=none, to_=0;
  Hash prefix_, block_;
  int queue_=0;
  double key_=0, validated_=0, old_=0, clock_=0;
  double yu_=0,yv_=0,weight_=0;
  U64 selectedU_=none, selectedV_=none;
  U64 dispatch_=0;
  U64 slotReuses_=0,nestedShrinks_=0,maxMembers_=0;
  const char* abortReason_=nullptr;
  U64 actions_[9]={};
  static U64 setting(const char* key,U64 fallback) {
    const char* s=std::getenv(key); if(!s||!*s)return fallback;
    char* end=nullptr; const unsigned long long n=std::strtoull(s,&end,10);
    if(s[0]=='-'||!end||*end)throw std::runtime_error("invalid CLASSIC_TRACE numeric setting");
    return (U64)n;
  }
  void check() { if(file_ && std::ferror(file_))throw std::runtime_error("classic event trace write failed"); }
  void checkpoint() {
    std::fprintf(file_,"{\"kind\":\"checkpoint\",\"lo\":%llu,\"hi\":%llu,\"length\":%llu,\"prefix\":\"%016llx%016llx\",\"block\":\"%016llx%016llx\"}\n",
      (unsigned long long)blockStart_,(unsigned long long)length_,(unsigned long long)length_,
      (unsigned long long)prefix_.a,(unsigned long long)prefix_.b,(unsigned long long)block_.a,(unsigned long long)block_.b);
    blockStart_=length_+1; block_=Hash(); check();
    if(std::fflush(file_)!=0)throw std::runtime_error("classic event checkpoint flush failed");
  }
public:
  ~Sink() { if(file_)std::fclose(file_); }
  bool enabled() const { return file_!=nullptr; }
  template<class Adj,class Weights> void begin(U64 n,const char* backend,const Adj& adj,const Weights& weights) {
    if(file_)throw std::runtime_error("unfinished classic event trace");
    const char* path=std::getenv("CLASSIC_TRACE_FILE"); if(!path||!*path)return;
    file_=std::fopen(path,"wbx"); if(!file_)throw std::runtime_error("cannot exclusively create CLASSIC_TRACE_FILE");
    length_=0; blockStart_=1; prefix_=Hash(); block_=Hash(); abortReason_=nullptr;dispatch_=0;
    slotReuses_=0;nestedShrinks_=0;maxMembers_=0;
    std::fill(actions_,actions_+9,0);
    checkpoint_=setting("CLASSIC_TRACE_BLOCK",4096); if(!checkpoint_)throw std::runtime_error("CLASSIC_TRACE_BLOCK must be positive");
    from_=setting("CLASSIC_TRACE_FROM",none); to_=setting("CLASSIC_TRACE_TO",none);
    Hash graph; graph.word(n);
    U64 m=0; for(U64 u=0;u<n;++u)for(U64 i=0;i<adj[u].size();++i)if(adj[u][i]>u) {
      graph.word(u); graph.word(adj[u][i]); graph.word(bits(weights[u][i])); ++m;
    }
    // Graph identity/schema domain-separate the prefix; backend intentionally excluded.
    prefix_.word(1); prefix_.word(graph.a); prefix_.word(graph.b);
    std::fprintf(file_,"{\"kind\":\"header\",\"schema\":\"classic-logical-v1\",\"coverage\":\"accepted-dispatch-and-commit-v1\",\"numeric_hash\":\"accepted-clocks-only\",\"backend\":\"%s\",\"n\":%llu,\"m\":%llu,\"graph\":\"%016llx%016llx\",\"block_size\":%llu,\"from\":%llu,\"to\":%llu}\n",
      backend,(unsigned long long)n,(unsigned long long)m,(unsigned long long)graph.a,(unsigned long long)graph.b,
      (unsigned long long)checkpoint_,(unsigned long long)from_,(unsigned long long)to_); check();
  }
  void selected(int queue,double key,double validated,double old,double clock,U64 u,U64 v,
                double yu=0,double yv=0,double weight=0) {
    queue_=queue; key_=key; validated_=validated; old_=old; clock_=clock; selectedU_=u; selectedV_=v;
    yu_=yu;yv_=yv;weight_=weight;
    if(queue)++dispatch_;
  }
  void aborted(const char* reason) { if(!abortReason_)abortReason_=reason; }
  void shrinkLifecycle(bool reused,bool nested,U64 count) {
    slotReuses_+=reused?1:0;nestedShrinks_+=nested?1:0;maxMembers_=std::max(maxMembers_,count);
  }
  void commit(Action action,U64 u=none,U64 v=none,U64 base=none,Signature signature=Signature(),
              U64 aux1=none,U64 aux2=none,U64 tree1=none,U64 tree2=none,int variant=0,const char* reason="") {
    if(!file_)return;
    ++length_; ++actions_[(unsigned)action];
    const U64 orientationU=u,orientationV=v;
    U64 selectedU=selectedU_,selectedV=selectedV_;
    double yu=yu_,yv=yv_;
    if(queue_==3 && selectedU>selectedV){std::swap(selectedU,selectedV);std::swap(yu,yv);}
    // An undirected D3 edge is one logical witness, not two orientations.
    if((action==Shrink || action==AugmentEdge || (action==Dispatch && queue_==3)) && u>v) {
      std::swap(u,v);
      if(action==AugmentEdge || action==Dispatch)std::swap(tree1,tree2);
    }
    // Accepted clocks, not backend-specific queue publication/dual arithmetic,
    // define numeric logical semantics. Raw/validated keys and operands below
    // are intentionally auxiliary (the comparator reports them separately).
    const U64 words[]={length_,(U64)action,(U64)variant,(U64)queue_,dispatch_,bits(old_),bits(clock_),bits(clock_-old_),bits(action==Dispatch?clock_-old_:0),
      selectedU,selectedV,u,v,std::min(u,v),std::max(u,v),base,signature.count,signature.a,signature.b,aux1,aux2,tree1,tree2};
    for(U64 x:words){prefix_.word(x);block_.word(x);} prefix_.string(reason);block_.string(reason);
    if(length_>=from_&&length_<=to_) {
      std::fprintf(file_,"{\"kind\":\"event\",\"seq\":%llu,\"action\":\"%s\",\"variant\":%d,\"queue\":%d,\"queue_key\":\"0x%016llx\",\"validated_key\":\"0x%016llx\",\"clock_before\":\"0x%016llx\",\"clock_after\":\"0x%016llx\",\"delta\":\"0x%016llx\",\"selected_u\":%llu,\"selected_v\":%llu,\"u\":%llu,\"v\":%llu,\"edge_lo\":%llu,\"edge_hi\":%llu,\"base\":%llu,\"members\":%llu,\"member_a\":\"%016llx\",\"member_b\":\"%016llx\",\"aux1\":%llu,\"aux2\":%llu,\"tree1\":%llu,\"tree2\":%llu,\"reason\":\"%s\"}\n",
        (unsigned long long)length_,name(action),variant,queue_,(unsigned long long)bits(key_),(unsigned long long)bits(validated_),
        (unsigned long long)bits(old_),(unsigned long long)bits(clock_),(unsigned long long)bits(clock_-old_),
        (unsigned long long)selectedU,(unsigned long long)selectedV,(unsigned long long)u,(unsigned long long)v,
        (unsigned long long)std::min(u,v),(unsigned long long)std::max(u,v),(unsigned long long)base,
        (unsigned long long)signature.count,(unsigned long long)signature.a,(unsigned long long)signature.b,
        (unsigned long long)aux1,(unsigned long long)aux2,(unsigned long long)tree1,(unsigned long long)tree2,reason);
      // Deliberately unhashed metadata: orientation alone is not a D3 divergence.
      std::fprintf(file_,"{\"kind\":\"orientation\",\"seq\":%llu,\"u\":%llu,\"v\":%llu,\"selected_u\":%llu,\"selected_v\":%llu}\n",
        (unsigned long long)length_,(unsigned long long)orientationU,(unsigned long long)orientationV,
        (unsigned long long)selectedU_,(unsigned long long)selectedV_);
      std::fprintf(file_,"{\"kind\":\"arithmetic\",\"seq\":%llu,\"has_edge_duals\":%s,\"eff_y_u\":\"0x%016llx\",\"eff_y_v\":\"0x%016llx\",\"weight\":\"0x%016llx\"}\n",
        (unsigned long long)length_,queue_==2||queue_==3?"true":"false",(unsigned long long)bits(yu),(unsigned long long)bits(yv),(unsigned long long)bits(weight_));
      std::fprintf(file_,"{\"kind\":\"dispatch-context\",\"seq\":%llu,\"dispatch_id\":%llu,\"applied_delta\":\"0x%016llx\"}\n",
        (unsigned long long)length_,(unsigned long long)dispatch_,(unsigned long long)bits(action==Dispatch?clock_-old_:0));
    }
    if(length_%checkpoint_==0)checkpoint(); check();
  }
  void finish(bool aborted,U64 unmatched,double clock,U64 card,double weight) {
    if(!file_)return;
    selected(0,0,0,clock,clock,none,none);
    const char* reason=aborted?(abortReason_?abortReason_:"aborted"):(unmatched?"no-candidate":"unmatched-exhausted");
    commit(Terminate,none,none,none,Signature(),unmatched,none,none,none,aborted?1:0,reason);
    if(blockStart_<=length_)checkpoint();
    std::fprintf(file_,"{\"kind\":\"end\",\"length\":%llu,\"prefix\":\"%016llx%016llx\",\"aborted\":%s,\"card\":%llu,\"weight\":\"0x%016llx\",\"counts\":{",
      (unsigned long long)length_,(unsigned long long)prefix_.a,(unsigned long long)prefix_.b,aborted?"true":"false",(unsigned long long)card,(unsigned long long)bits(weight));
    for(int i=1;i<=8;++i)std::fprintf(file_,"%s\"%s\":%llu",i==1?"":",",name((Action)i),(unsigned long long)actions_[i]);
    std::fprintf(file_,"},\"member_slot_reuses\":%llu,\"nested_shrinks\":%llu,\"max_members\":%llu}\n",
      (unsigned long long)slotReuses_,(unsigned long long)nestedShrinks_,(unsigned long long)maxMembers_);
    check(); if(std::fclose(file_)!=0){file_=nullptr;throw std::runtime_error("classic event trace close failed");}file_=nullptr;
  }
};
}}
#endif
