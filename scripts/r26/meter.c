// Linux wall and resource probe for a single exec. Times are in seconds and resident sets in KiB.
#define _GNU_SOURCE
#include <sys/wait.h>
#include <sys/resource.h>
#include <time.h>
#include <unistd.h>
#include <fcntl.h>
#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
static double stamp(void){
 struct timespec ts;
 clock_gettime(CLOCK_MONOTONIC, &ts);
 return (double)ts.tv_sec+ts.tv_nsec/1e9;
}
static double cpu(struct timeval x){ return x.tv_sec + x.tv_usec/1e6; }
int main(int n, char **v){
 if(n<2)return 2;
 struct rusage usage;
 unsigned samples=0;
 int status=0,ma=0,mh=0;
 double t0=stamp(),last=t0,miss=0;
 pid_t child=fork();
 if(child==0){execv(v[1],v+1);_exit(127);}
 if(child<0)return 3;
 char name[100];
 snprintf(name,sizeof name,"/proc/%d/status",child);
 for(;;){
  pid_t got=wait4(child,&status,WNOHANG,&usage);
  if(got==child)break;
  if(got<0&&errno!=EINTR)return 4;
  char data[16384];
  int fd=open(name,O_RDONLY);
  if(fd>=0){
   ssize_t len=read(fd,data,sizeof data-1);
   close(fd);
   if(len>0){
    data[len]=0;
    char *a=strstr(data,"RssAnon:"),*h=strstr(data,"VmHWM:");
    if(a){
      int value=atoi(a+8);
      if(value>ma)ma=value;
      double t=stamp();
      if(t-last>miss)miss=t-last;
      last=t;
      ++samples;
    }
    if(h && atoi(h+6)>mh)mh=atoi(h+6);
   }
  }
  nanosleep(&(struct timespec){.tv_nsec=1000000},NULL);
 }
 double end=stamp();
 if(end-last>miss)miss=end-last;
 FILE *stream=fopen("meter.txt","w");
 if(!stream)return 5;
 fprintf(stream,"%.9f %ld %d %d %u %.9f %.9f %.9f %ld %ld %ld %ld\n",end-t0,usage.ru_maxrss,ma,mh,samples,miss,cpu(usage.ru_utime),cpu(usage.ru_stime),usage.ru_inblock,usage.ru_oublock,usage.ru_minflt,usage.ru_majflt);
 fclose(stream);
 return WIFEXITED(status)?WEXITSTATUS(status):128+WTERMSIG(status);
}
