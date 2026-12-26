// Linux benchmark helper. Fork the CLI from a tiny process so the Python driver's
// own high-water mark cannot mask the child's ru_maxrss. Peak RssAnon is sampled.
#define _GNU_SOURCE
#include <sys/resource.h>
#include <sys/wait.h>
#include <time.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>
#include <string.h>
#include <errno.h>
static double now(void){
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec * 1e-9;
}
int main(int argc, char **argv){
    if(argc<2) return 2;
    double start=now();
    pid_t x=fork();
    if(x<0) return 3;
    if(!x){ execv(argv[1],argv+1); perror("execv"); _exit(127); }
    char path[100],buf[8192];
    sprintf(path,"/proc/%d/status",x);
    int st=0, anon=0, n=0, hwm=0;
    double last=start,maxgap=0;
    struct rusage u;
    while(1){
        pid_t w=wait4(x,&st,WNOHANG,&u);
        if(w==x) break;
        if(w<0){if(errno==EINTR) continue; return 4;}
        FILE *f=fopen(path,"r");
        if(f){
            size_t sz=fread(buf,1,sizeof(buf)-1,f);
            buf[sz]=0; fclose(f);
            char *a=strstr(buf,"RssAnon:"),*h=strstr(buf,"VmHWM:");
            if(a){
                int v=atoi(a+8); if(v>anon) anon=v;
                double t=now(); if(t-last>maxgap) maxgap=t-last;
                last=t; n++;
            }
            if(h){ int v=atoi(h+6); if(v>hwm) hwm=v; }
        }
        struct timespec gap={0,1000000}; nanosleep(&gap,NULL);
    }
    double end=now(), wall=end-start;
    if(end-last>maxgap) maxgap=end-last;
    FILE *out=fopen("meter.txt","w"); if(!out) return 5;
    fprintf(out,"%.6f %ld %d %d %d %.6f %.6f %.6f %ld %ld %ld %ld\n",
        wall,u.ru_maxrss,anon,hwm,n,maxgap,
        u.ru_utime.tv_sec+u.ru_utime.tv_usec*1e-6,
        u.ru_stime.tv_sec+u.ru_stime.tv_usec*1e-6,u.ru_inblock,u.ru_oublock,u.ru_minflt,u.ru_majflt);
    fclose(out);
    return WIFEXITED(st)?WEXITSTATUS(st):128+WTERMSIG(st);
}

