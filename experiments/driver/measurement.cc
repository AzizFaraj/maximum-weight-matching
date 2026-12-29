#include <string>
#include "cpu_audit.h"
#define main frozen_measurement_main
#include "measurement_modes.cc"
#undef main
int main(int argc,char** argv){
  if(!complete_cpu_audit())return 5;
  return frozen_measurement_main(argc,argv);
}
