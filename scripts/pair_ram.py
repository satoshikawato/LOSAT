#!/usr/bin/env python3
"""Optional Linux cgroup-v2 check for a main panel created with scripts/bench.py.

Run from checkout root after 'bench.py main --threads 4 --reps 1 --warm 0
--modes dev'. The database pages are already warm, typically charged to the
preparation process's cgroup. These are incremental completion limits including
a small monitor, not cold-system RAM requirements. The service and CLI run as
the caller, and their memory limits apply only to ephemeral, per-run groups.
"""
import argparse
from pathlib import Path
import json
import os
import re
import shutil
import subprocess as sp
import time
from bench import BINS, D_HASH, Q_HASH, PRIOR_HASH, ENV, digest

FOLDER=Path("pair-input/main")
MONITOR=r'''
#define _GNU_SOURCE
#include <assert.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <sys/resource.h>
#include <unistd.h>
static char base[4096];
static long long read_num(const char *name, const char *key) {
    char file[4200], buf[128], field[80];
    long long num=-1, x;
    snprintf(file,sizeof file,"%s/%s",base,name);
    FILE *f=fopen(file,"r");
    if(!f) return -1;
    while(fgets(buf,sizeof buf,f)) {
        if(!key && sscanf(buf,"%lld",&x)==1) { num=x; break; }
        if(key && sscanf(buf,"%79s%lld",field,&x)==2 && !strcmp(field,key)) { num=x; break; }
    }
    fclose(f);
    return num;
}
int main(int argc,char **argv) {
    if(argc<3 || getuid()==0 || geteuid()==0) return 90;
    FILE *in=fopen("/proc/self/cgroup","r");
    char line[4000];
    if(!in || !fgets(line,sizeof line,in) || strncmp(line,"0::/",4)) return 91;
    fclose(in);
    line[strcspn(line,"\n")]=0;
    snprintf(base,sizeof base,"/sys/fs/cgroup%s",line+3);
    long long cap=read_num("memory.max",NULL), swap=read_num("memory.swap.max",NULL);
    printf("RAM_BEGIN cap=%lld swap=%lld uid=%d watcher=%lld\n",cap,swap,(int)getuid(),
           read_num("memory.current",NULL));
    fflush(stdout);
    if(cap!=atoll(argv[1])*1048576LL || swap!=0) return 92;
    int status;
    struct rusage ru;
    pid_t child=fork();
    if(child<0) return 93;
    if(!child){execv(argv[2],argv+2); perror("execv"); _exit(127);}
    while(wait4(child,&status,0,&ru)<0) if(errno!=EINTR) return 94;
    int rc=WIFEXITED(status)?WEXITSTATUS(status):128+WTERMSIG(status);
    printf("RAM_END rc=%d rss=%ld peak=%lld oom=%lld kills=%lld maxevents=%lld\n",
           rc,ru.ru_maxrss,read_num("memory.peak",NULL),read_num("memory.events","oom"),
           read_num("memory.events","oom_kill"),read_num("memory.events","max"));
    return 0;
}
'''


def run_service(prefix,mib,mode,argv):
    env={k:ENV[k] for k in ["GLIBC_TUNABLES","LOSAT_X_NEWTONEXACT_LEVEL","RUST_MIN_STACK",
                             "NCBI_DONT_USE_NCBIRC","NCBI_DONT_USE_LOCAL_CONFIG","BLAST_USAGE_REPORT"]
         if k in ENV}
    env["LOSAT_PAIR"]=mode if mode!="dev" else "off"
    cmd=[*prefix,"--no-ask-password","--quiet","--wait","--collect","--pipe","--same-dir",
         "-p","NoNewPrivileges=yes","-p","MemoryAccounting=yes","-p",f"MemoryMax={mib}M",
         "-p","MemorySwapMax=0","-p","OOMPolicy=continue","-p","LimitCORE=0",
         "-p","RuntimeMaxSec=900",*(f"--setenv={k}={v}" for k,v in env.items()),
         "--",str(Path("pair-cgroup-monitor").resolve()),str(mib),*argv]
    t=time.monotonic()
    r=sp.run(cmd,capture_output=True,text=True,errors="replace",stdin=sp.DEVNULL)
    d=dict(service_rc=r.returncode,service_wall=time.monotonic()-t,stderr=r.stderr[-480:])
    for line in r.stdout.splitlines():
        if line.startswith(("RAM_BEGIN ","RAM_END ")):
            d.update({k:int(v) for k,v in re.findall(r"(\w+)=(-?\d+)",line)})
    return d


def choose_service(log):
    if not shutil.which("systemd-run") or not Path("/sys/fs/cgroup/cgroup.controllers").exists() or os.getuid()==0:
        return None
    sp.run(["gcc","-Wall","-O2","-x","c","-","-o","pair-cgroup-monitor"],input=MONITOR,text=True,check=True)
    choices=[["systemd-run","--user"]]
    if os.getenv("GITHUB_ACTIONS")=="true" and os.getenv("RUNNER_ENVIRONMENT")=="github-hosted" and shutil.which("sudo"):
        # The hosted runner can create a unit even without a user bus. The unit
        # switches back to the runner before loading a workspace executable.
        choices.append(["sudo","-n","/usr/bin/systemd-run",f"--uid={os.getuid()}",f"--gid={os.getgid()}"])
    for prefix in choices:
        d=run_service(prefix,64,"dev",["/usr/bin/true"])
        log("check",prefix=prefix,**d)
        if d.get("rc")==0 and d["service_rc"]==0 and d.get("uid")==os.getuid() and d.get("kills")==0:
            return prefix
    return None

def panel(prefix,mode,log,initial_a):
    is_a=mode.startswith("a")
    step=16 if is_a else 4
    out=FOLDER/("cap-"+mode)
    argv=[BINS[0 if mode=="dev" else 1],"blastp","-db",str(FOLDER/"prot"),
          "-query",str(FOLDER/"q.fa"),"-num_threads","4","-outfmt","6","-out",str(out)]
    passed=failed=peak_hint=None
    x=initial_a if is_a else 32
    for trial in range(1,5 if is_a else 8):
        out.unlink(missing_ok=True)
        log("start",mode=mode,trial=trial,mib=x,argv=argv)
        d=run_service(prefix,x,mode,argv)
        h=digest(out.read_bytes()) if out.exists() else ""
        valid=d["service_rc"]==0 and d.get("uid")==os.getuid() and d.get("cap")==x*1048576 and d.get("swap")==0
        ok=valid and d.get("rc")==0 and h==PRIOR_HASH and d.get("kills")==0
        oom=valid and d.get("kills",0)>0 and d.get("rc",0)!=0
        log("sample",mode=mode,trial=trial,mib=x,ok=ok,oom_failure=oom,sha=h,**d)
        if ok:
            passed=x
            peak_hint=(d.get('peak',-1)//(1048576*step))*step
        elif oom:
            failed=x
        else:
            log("inconclusive",mode=mode,trial=trial,mib=x)
            break
        if passed is None:
            x=x*2 if is_a else x+max(8,(x//(2*step))*step)
        elif failed is None:
            if passed<=step:
                break
            # The service charges include page tables, allocations and possible
            # reclaimable cache. Use the observed peak to pick a lower trial.
            x=max(step,min(passed-step,peak_hint)) if peak_hint>0 else (passed//(step*2))*step
        elif passed-failed<=step:
            break
        elif peak_hint and failed==peak_hint and passed-failed>2*step:
            x=failed+step
        else:
            x=failed+((passed-failed)//(2*step))*step
    log("summary",mode=mode,largest_observed_oom_mib=failed,smallest_observed_success_mib=passed,
        resolution_mib=passed-failed if passed and failed else None)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("modes",nargs="*",default=["dev","b2","a2"])
    p.add_argument("--initial-a",type=int,default=128)
    args=p.parse_args()
    if any(m not in ("dev","off","b","b2","b3","a","a2","a3","ab","ab2","ab3") for m in args.modes):
        p.error("unknown mode")
    if args.initial_a<=0 or args.initial_a%16:
        p.error("A start must be a positive multiple of 16 MiB")
    Path("results").mkdir(exist_ok=True)
    with Path("results","ram-"+"-".join(args.modes)+".jsonl").open("w",buffering=1) as f:
        def log(kind,**row):
            s=json.dumps(dict(kind=kind,**row),separators=(",",":"))
            print(s,file=f)
            print("RAMJSON",s,flush=True)
        service=choose_service(log)
        if not service:
            log("unavailable",reason="no verified unprivileged cgroup-v2 monitor")
            return
        for fn,expected in [("q.fa",Q_HASH),("db.fa",D_HASH),("out",PRIOR_HASH)]:
            actual=digest((FOLDER/fn).read_bytes())
            log("input",file=fn,sha=actual)
            if actual!=expected:
                raise ValueError("expected an already prepared and successful main run")
        for mode in args.modes:
            panel(service,mode,log,args.initial_a)


if __name__=="__main__":
    main()
