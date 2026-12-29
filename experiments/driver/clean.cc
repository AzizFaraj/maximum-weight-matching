// Identical frozen frontend/solver clock, with required input and CPU guards.
#include <string>
#include "cpu_audit.h"
#include "input_router.h"
#define SuiteBMatrixMarket CampaignInput
#define main frozen_clean_main
#include "clean_base.cc"
#undef main
#undef SuiteBMatrixMarket
int main(int argc,char** argv){
  if(!complete_cpu_audit())return 5;
  return frozen_clean_main(argc,argv);
}
