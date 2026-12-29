#ifndef COMPLETE_CPU_AUDIT_H
#define COMPLETE_CPU_AUDIT_H
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <sched.h>
#include <unistd.h>
#include <cstdio>
#include <cstdlib>
inline bool complete_cpu_audit() {
  cpu_set_t mask;CPU_ZERO(&mask);
  if(sched_getaffinity(0,sizeof(mask),&mask)!=0 || CPU_COUNT(&mask)!=1)return false;
  const int cpu=sched_getcpu();const char* expected=std::getenv("HPC_EXPECT_CPU");
  if(cpu<0 || !expected || std::to_string(cpu)!=expected || !CPU_ISSET(cpu,&mask))return false;
  char host[256]={};if(gethostname(host,sizeof(host)-1)!=0)return false;
  std::printf("CPU_AUDIT hostname=%s cpu=%d affinity_count=1\n",host,cpu);
  return std::fflush(stdout)==0;
}
#endif
