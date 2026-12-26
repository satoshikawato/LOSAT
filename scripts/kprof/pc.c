// Only for Linux x86_64 diagnostic runs. ITIMER_PROF samples the thread group.
#define _GNU_SOURCE
#include <stdint.h>
#include <unistd.h>
#include <fcntl.h>
#include <ucontext.h>
#include <signal.h>
#include <sys/time.h>
#include <link.h>
#include <errno.h>
static int dest;
static uintptr_t bias;
static int first(struct dl_phdr_info* i,size_t n,void* arg){bias=i->dlpi_addr;return 1;}
static void tick(int s,siginfo_t* i,void* vp){
    int saved=errno;
    uintptr_t pc=((ucontext_t*)vp)->uc_mcontext.gregs[REG_RIP]-bias;
    write(dest,&pc,sizeof(pc));
    errno=saved;
}
__attribute__((constructor)) static void start(){
    dl_iterate_phdr(first,NULL);
    dest=open("samples.pc",O_WRONLY|O_CREAT|O_TRUNC|O_APPEND,0600);
    struct sigaction act={.sa_sigaction=tick,.sa_flags=SA_SIGINFO|SA_RESTART};
    sigaction(SIGPROF,&act,NULL);
    struct itimerval it={{0,1000},{0,1000}};
    setitimer(ITIMER_PROF,&it,NULL);
}
