#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <string>
#include <vector>
#include "Graph.h"
#include "MatchingEngine.h"
#include "suite_b_matrix_market.h"
#include "classic_event_trace.h"
using namespace Matchbox;
int main(int argc,char** argv) {
  if(argc!=4 && argc!=5) {std::fprintf(stderr,"usage: driver edmonds|gabow graph.mtx mates.txt [general|bipartite]\n");return 2;}
  const std::string backend=argv[1];
  if(backend!="edmonds"&&backend!="gabow")return 2;
  try {
    Size n=0;std::vector<SuiteBMatrixMarket::InputEdge> edges;std::string error;
    if(!SuiteBMatrixMarket::readMatrixMarket(argv[2],argc==5?argv[4]:"general",&n,&edges,&error)) {
      std::fprintf(stderr,"INPUT_ERROR %s\n",error.c_str());return 2;
    }
    std::vector<Size> u(edges.size()),v(edges.size());std::vector<Val>w(edges.size());
    for(Size i=0;i<edges.size();++i){u[i]=edges[i].u;v[i]=edges[i].v;w[i]=(Val)edges[i].weight;}
    std::uint64_t digest=1469598103934665603ULL;
    const auto hash=[&](std::uint64_t word){for(int i=0;i<8;++i){digest^=(word>>(8*i))&0xffU;digest*=1099511628211ULL;}};
    hash(n);hash(edges.size());for(const auto& edge:edges){hash(edge.u);hash(edge.v);hash((std::uint64_t)edge.weight);}
    std::printf("INPUT n=%llu m=%llu digest=%016llx\n",(unsigned long long)n,(unsigned long long)edges.size(),(unsigned long long)digest);
    std::fflush(stdout);
    Graph graph(n,edges.size(),u,v,w);Err initError;graph.GetInitErr(&initError);if(initError!=eErrNone)return 2;
    FastMatchingEngineV2 engine(backend=="gabow"?FastMatchingEngineV2::kGabow2018:FastMatchingEngineV2::kGMG1986);
    std::vector<Size> mate;Size card=0;Val weight=0;engine.compute(graph,&mate,&card,&weight);
    bool valid=mate.size()==n;long long exact=0;Size counted=0;
    for(Size i=0;valid&&i<n;++i)if(mate[i]!=cNullItm)valid=mate[i]<n&&mate[i]!=i&&mate[mate[i]]==i;
    for(Size i=0;valid&&i<edges.size();++i)if(mate[u[i]]==v[i]&&mate[v[i]]==u[i]){exact+=edges[i].weight;++counted;}
    valid=valid&&counted==card&&exact==std::llround(weight);
    FILE* out=std::fopen(argv[3],"wbx");if(!out)throw std::runtime_error("cannot exclusively create mate file");
    for(Size value:mate)std::fprintf(out,"%llu\n",(unsigned long long)value);
    if(std::fclose(out)!=0)throw std::runtime_error("mate file close failed");
    std::printf("RESULT backend=%s valid=%d card=%llu exact=%lld weight_hex=0x%016llx\n",backend.c_str(),valid?1:0,
      (unsigned long long)card,exact,(unsigned long long)ClassicEventTrace::bits(weight));
    return valid?0:1;
  } catch(const std::exception& e){std::fprintf(stderr,"ERROR %s\n",e.what());return 2;}
}
