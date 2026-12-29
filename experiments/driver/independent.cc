#include <string>
#include "cpu_audit.h"
#include "input_router.h"
#include <sys/resource.h>
#define SuiteBMatrixMarket CampaignInput
#define main frozen_oracle_main
#include "oracle_base.cc"
#undef main
#undef SuiteBMatrixMarket
int main(int argc,char** argv){
  if(!complete_cpu_audit())return 5;
  int result=frozen_oracle_main(argc,argv);
  struct rusage usage;
  if(getrusage(RUSAGE_SELF,&usage)==0)
    std::printf("MEMORY scope=whole-process units=KiB peak_rss=%lld measurement=getrusage-RUSAGE_SELF\n",(long long)usage.ru_maxrss);
  return result;
}
