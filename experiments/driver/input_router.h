#ifndef MWM_FINAL_INPUT_ROUTER_H
#define MWM_FINAL_INPUT_ROUTER_H
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <string>
#include "../input/suite_a_matrix_market.h"
namespace CampaignInput {
using SuiteBMatrixMarket::InputEdge;
inline bool readMatrixMarket(const char* path,const std::string& kind,std::size_t* n,std::vector<InputEdge>* edges,std::string* error){
  const char* suite=std::getenv("HPC_INPUT_SUITE");
  if(!suite||(std::string(suite)!="A"&&std::string(suite)!="B")){*error="explicit HPC_INPUT_SUITE=A or B required";return false;}
  bool ok=std::string(suite)=="A"?SuiteAMatrixMarket::readMatrixMarket(path,kind,n,edges,error):SuiteBMatrixMarket::readMatrixMarket(path,kind,n,edges,error);
  if(!ok)return false;
  std::uint64_t digest=1469598103934665603ULL;auto hash=[&](std::uint64_t x){for(int i=0;i<8;++i){digest^=(x>>(8*i))&255;digest*=1099511628211ULL;}};
  hash(*n);hash(edges->size());for(const auto& edge:*edges){hash(edge.u);hash(edge.v);hash(edge.weight);}
  char encoded[17];std::snprintf(encoded,sizeof(encoded),"%016llx",(unsigned long long)digest);
  const char* expectedN=std::getenv("HPC_EXPECT_N"),*expectedM=std::getenv("HPC_EXPECT_M"),*expectedDigest=std::getenv("HPC_EXPECT_DIGEST");
  if(!expectedN||!expectedM||!expectedDigest){
    *error="all normalized input guards are required before solver";return false;}
  if((expectedN&&std::to_string(*n)!=expectedN)||(expectedM&&std::to_string(edges->size())!=expectedM)||(expectedDigest&&std::string(encoded)!=expectedDigest)){
    *error="normalized graph identity differs before solver; no weights were changed";return false;}
  return true;
}
}
#endif
