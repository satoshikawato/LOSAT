// Linux CLI measurement from a small parent. Optional phase-aligned memory trace.
#define _GNU_SOURCE
#include <stdio.h>
#include <sys/resource.h>
#include <time.h>
#include <sys/wait.h>
#include <unistd.h>
#include <stdlib.h>
#include <string.h>
#include <errno.h>
#include <stdint.h>
static int64_t ns(int id){struct timespec t;clock_gettime(id,&t);return (int64_t)t.tv_sec*1000000000+t.tv_nsec;}
static int field(char *s,const char *k){char *p=strstr(s,k);return p?atoi(p+strlen(k)):-1;}
int main(int argc,char**argv){
 if(argc<2)return 2;
 FILE*trace=getenv("TRACE_MEM")?fopen(getenv("TRACE_MEM"),"w"):NULL;
 int64_t start=ns(CLOCK_MONOTONIC),last=start,delay=0;
 int pid=fork();if(pid<0)return 3;
 if(!pid){execv(argv[1],argv+1);_exit(127);}
 char path[128],data[8192];snprintf(path,sizeof(path),"/proc/%d/status",pid);
 struct rusage r;int st=0,maxanon=0,hwm=0,num=0;
 for(;;){
   int j=wait4(pid,&st,WNOHANG,&r);
   if(j==pid)break;
   if(j<0){if(errno==EINTR)continue;return 4;}
   FILE*f=fopen(path,"r");
   if(f){size_t n=fread(data,1,sizeof(data)-1,f);fclose(f);data[n]=0;
     int a=field(data,"RssAnon:"),h=field(data,"VmHWM:");
     if(a>=0){int64_t t=ns(CLOCK_MONOTONIC);if(t-last>delay)delay=t-last;last=t;num++;
       if(a>maxanon)maxanon=a;
       if(h>hwm)hwm=h;
       if(trace)fprintf(trace,"%lld,%d,%d,%d\n",(long long)ns(CLOCK_REALTIME),field(data,"VmRSS:"),a,h);
     }}
   struct timespec d={0,1000000};nanosleep(&d,NULL);
 }
 int64_t stop=ns(CLOCK_MONOTONIC);if(stop-last>delay)delay=stop-last;
 if(trace)fclose(trace);
 FILE*g=fopen("meter.txt","w");if(!g)return 5;
 fprintf(g,"%.9f %ld %d %d %d %.9f %.6f %.6f %ld %ld %ld %ld\n",(stop-start)/1e9,r.ru_maxrss,maxanon,hwm,num,delay/1e9,
 r.ru_utime.tv_sec+1e-6*r.ru_utime.tv_usec,r.ru_stime.tv_sec+1e-6*r.ru_stime.tv_usec,r.ru_inblock,r.ru_oublock,r.ru_minflt,r.ru_majflt);
 fclose(g);return WIFEXITED(st)?WEXITSTATUS(st):128+WTERMSIG(st);
}
