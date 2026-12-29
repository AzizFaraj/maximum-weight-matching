#include <string>
#include <sys/resource.h>
#include "cpu_audit.h"
#include "input_router.h"
#define SuiteBMatrixMarket CampaignInput
#define main frozen_trace_main
#include "trace_base.cc"
#undef main
#undef SuiteBMatrixMarket
int main(int argc,char** argv){
  if(!complete_cpu_audit())return 5;
  int result=frozen_trace_main(argc,argv);
  struct rusage usage;if(getrusage(RUSAGE_SELF,&usage)==0)
    std::printf("MEMORY scope=whole-process units=KiB peak_rss=%lld measurement=getrusage-RUSAGE_SELF\n",(long long)usage.ru_maxrss);
  return result;
}
