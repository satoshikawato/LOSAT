#!/usr/bin/env python3
"""Run from root: python3 -u lab/run.py CASE THREADS TYPE [REPS].
Uses test-only BLAST+ binaries via PATH. Linux/GCC required.
The generator and /proc sampler are from the prior BLASTP pair/X-drop trial.
No timing includes database creation. No output file is sorted or rewritten.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import re
import subprocess as sp
import sys
import time

import gzip
import shutil
AA=b"ACDEFGHIKLMNPQRSTVWY"
DELETE=bytes(range(240,256))
ENV = {k:v for k,v in os.environ.items() if not k.startswith("LOSAT_") and k != "BATCH_SIZE"}
ENV["LOSAT_X_NEWTONEXACT_LEVEL"]="1"
ENV.update(BLAST_USAGE_REPORT="false", NCBI_DONT_USE_NCBIRC="1", NCBI_DONT_USE_LOCAL_CONFIG="1")
D_HASH="b08b191782608e9a5de18e2197589f8a3b145e148fd04f990f8810aa79371d90"
Q_HASH="3f77da34ccf608ba43925e631fbcfd894fe044e4765d95f9cb8f487a7b21d4b3"
PRIOR_HASH="9db7a8113902a59ae4c4977d83bc1246048e14a92c5d88ffd7b4d13195d16727"
EXT="6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore score qseq sseq"
SIZES=dict(main=(50_000_000,2000), q2=(50_000_000,4000), d2=(100_000_000,2000),
           both=(100_000_000,4000), pilot=(400_000,2000), medium=(5_000_000,2000))
SMALL=["tiny","edge","mixed","real","biased","ambiguous","mask","random0","random1","random2"]
WEIGHTS = [20, 3, 13, 16, 9, 17, 5, 14, 14, 23, 6, 10, 11, 10, 13, 16, 13, 16, 3, 8]
LETTER_MAP = bytes(a for a, n in zip(AA, WEIGHTS) for _ in range(n))
assert len(LETTER_MAP) == 240
LETTER_MAP += bytes(16)
ROOT = Path(__file__).resolve().parent
RESULTS = Path("result")
BINS = ["bin/base", "bin/trial"]
TUNE_SEED, EVAL_SEED = 26122517, 26122641

def digest(data):
    return hashlib.sha256(data).hexdigest()


def letters(rng, n):
    buf = bytearray()
    while len(buf) < n:
        buf.extend(rng.randbytes((n - len(buf)) * 11 // 10 + 32)
                   .translate(LETTER_MAP, DELETE))
    return bytes(buf[:n])


def lengths(style, rng, n):
    if style == "short":
        # Each 200-query block has 10,000 letters. Shuffle each
        # separately so that shorter series are prefixes of longer ones.
        assert n % 200 == 0
        for _ in range(n // 200):
            first = [rng.randrange(30, 51) for _ in range(100)]
            group = first + [100 - x for x in first]
            rng.shuffle(group)
            yield from group
    else:
        for i in range(n):
            lo, hi = [(40, 91), (120, 261), (200, 381), (300, 621)][i % 4]
            yield rng.randrange(lo, hi)


def independent(folder, style, target, nq, seed):
    db_rng, q_rng, len_rng = (random.Random(seed + i) for i in range(3))
    db, query = folder / "db.fa", folder / "q.fa"
    total = count = 0
    subjects, queries = set(), set()
    with db.open("wb") as handle:
        while total < target:
            seq = letters(db_rng, db_rng.randint(120, 580))
            subjects.add(seq)
            total += len(seq)
            count += 1
            handle.write(b">s%d\n%s\n" % (count, seq))
    lens = list(lengths(style, len_rng, nq))
    with query.open("wb") as handle:
        for i, size in enumerate(lens, 1):
            seq = letters(q_rng, size)
            queries.add(seq)
            handle.write(b">q%d\n%s\n" % (i, seq))
    dups = [count - len(subjects), nq - len(queries), len(subjects & queries)]
    if any(dups):
        raise ValueError(f"Unexpected independent-input duplicates {dups}")
    return dict(mode=style, seed=seed, query_seed=seed+1, length_seed=seed+2,
                alphabet=AA.decode(), weights=WEIGHTS,
                nseq=count, naa=total, nq=nq, qaa=sum(lens), qmin=min(lens), qmax=max(lens),
                db_dups=dups[0], query_dups=dups[1], shared_sequences=dups[2],
                planted_hits=0, db_sha256=digest(db.read_bytes()),
                query_sha256=digest(query.read_bytes()))


def first_diff(a, b):
    if a == b:
        return None
    at = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
    return dict(pos=at, dev=repr(a[at:at+120]), trial=repr(b[at:at+120]))


def measured(cmd, opts):
    out = Path(cmd[-1])
    out.unlink(missing_ok=True)
    env = {**ENV,**opts}
    meter = Path("meter.txt")
    meter.unlink(missing_ok=True)
    status = sp.run(["./left-meter", *cmd], env=env, capture_output=True)
    if not meter.is_file():
        raise RuntimeError(repr((cmd, opts, status.stderr[-1000:])))
    fields = meter.read_text().split()
    wall, rss, anon, hwm, samples, gap, user, system, inputs = fields[:9]
    extras = dict(zip(("outputs", "minflt", "majflt","file","vmrss"), map(int, fields[9:])))
    exists = out.is_file()
    data = out.read_bytes() if exists else b""
    stdout, stderr, rc = status.stdout, status.stderr, status.returncode
    stats = dict(wall=float(wall), rss=int(rss), anon=int(anon), hwm=int(hwm),
                 n=int(samples), maxgap=float(gap), user=float(user), system=float(system),
                 cpu=round(float(user)+float(system), 6), inputs=int(inputs), **extras,
                 rows=data.count(b"\n"), size=len(data), sha=digest(data), exists=exists,
                 stdout=digest(stdout), stderr=digest(stderr), rc=rc)
    return (data, stdout, stderr, rc), stats


METER = r'''// Linux benchmark helper. Fork the CLI from a tiny process so the Python driver's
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
    if(!x){ execvp(argv[1],argv+1); perror("execv"); _exit(127); }
    char path[100],buf[8192];
    sprintf(path,"/proc/%d/status",x);
    int vmrss=0, file=0, st=0, anon=0, n=0, hwm=0;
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
            char *r=strstr(buf,"VmRSS:");
            if(r){ int v=atoi(r+6); if(v>vmrss) vmrss=v; }
            char *g=strstr(buf,"RssFile:");
            if(g){ int v=atoi(g+8); if(v>file) file=v; }
            if(h){ int v=atoi(h+6); if(v>hwm) hwm=v; }
        }
        struct timespec gap={0,1000000}; nanosleep(&gap,NULL);
    }
    double end=now(), wall=end-start;
    if(end-last>maxgap) maxgap=end-last;
    FILE *out=fopen("meter.txt","w"); if(!out) return 5;
    fprintf(out,"%.6f %ld %d %d %d %.6f %.6f %.6f %ld %ld %ld %ld %d %d\n",
        wall,u.ru_maxrss,anon,hwm,n,maxgap,
        u.ru_utime.tv_sec+u.ru_utime.tv_usec*1e-6,
        u.ru_stime.tv_sec+u.ru_stime.tv_usec*1e-6,u.ru_inblock,u.ru_oublock,u.ru_minflt,u.ru_majflt,file,vmrss);
    fclose(out);
    return WIFEXITED(st)?WEXITSTATUS(st):128+WTERMSIG(st);
}

'''

def prepare(folder,case):
    folder.mkdir(exist_ok=True,parents=True)
    if case in NATIVE:
        return native(folder,case),[]
    if case in SIZES:
        info=independent(folder,"short",*SIZES[case],TUNE_SEED if case=="pilot" else EVAL_SEED)
        if case in ("main","q2"):
            assert info["db_sha256"]==D_HASH
        if case in ("main","d2","medium"):
            assert info["query_sha256"]==Q_HASH
        return info,[]
    seed=TUNE_SEED+(int(case[-1])+50 if case.startswith("random") else 0)
    db,q,l=[random.Random(seed+i) for i in range(3)]
    subjects,queries,options=[],[],[]
    if case=="real":
        for name in ["NZ_CP006932","AP027078","AP027131","AP027132","AP027133"]:
            raw=Path("LOSAT/tests/fasta",name+".faa").read_bytes()
            subjects.extend(b"".join(x.splitlines()[1:]) for x in raw[1:].split(b"\n>"))
        assert len(subjects)==2822 and sum(map(len,subjects))==973452
        queries=[s[:100] for s in subjects if len(s)>=100][:256]
    elif case=="edge":
        for positions in [[0,2,41],[39,41,80],[0,2],[0,3],[0,39],[0,40],
                          [0,1,2,3,5,7,9,11,49,51], [0,39,78,117]]:
            n=max(positions)+3
            a,b=bytearray(b"A"*n),bytearray(b"D"*n)
            for i in positions:
                a[i:i+3]=b[i:i+3]=b"WKW"
            subjects.append(bytes(a))
            queries.append(bytes(b))
        queries += [letters(q,k) for k in [2,3,4,5,6,7,39,40,41,42,63,64,65,511,4096]]
        subjects += queries[-12:]+[queries[-1],letters(db,8195)]
        options=["-seg","no"]
    elif case=="tiny":
        subjects=[letters(db,k) for k in [3,9,65,80,200,37]]
        queries=[subjects[2],letters(q,32)]
        subjects.append(subjects[2])
    elif case=="biased":
        subjects=[bytes(db.choice(b"AAAAALLLVVPGTIK") for _ in range(135+i)) for i in range(80)]
        queries=[s[:64] for s in subjects[:48]]
        subjects.append(b"A"*145)
        queries.append(b"A"*60)
        options=["-seg","no"]
    else:
        subjects=[letters(db,db.randint(80,535)) for _ in range(600)]
        queries=[letters(q,l.randint(30,550 if case=="mixed" else 130)) for _ in range(256)]
        queries[::16]=[s[:80] for s in subjects[:16]]
        subjects.append(subjects[0])
        if case=="ambiguous":
            subjects[1]=b"X"*20+subjects[1]+b"BZX"
            queries[1]=queries[1][:12]+b"XXBZ"+subjects[1][20:102]
        if case=="mask":
            queries[1]=b"L"*50+subjects[1][:80]+b"Q"*30
            options=["-seg","yes"]
        if case.startswith("random"):
            options=["-seg","no"]
    info=dict(seed=seed,nseq=len(subjects),naa=sum(map(len,subjects)),nq=len(queries),
              qaa=sum(map(len,queries)),qmin=min(map(len,queries)),qmax=max(map(len,queries)))
    for stem,prefix,seqs in [("db",b"s",subjects),("query",b"q",queries)]:
        f=folder/(("q" if stem=="query" else stem)+".fa")
        with f.open("wb") as out:
            for i,s in enumerate(seqs,1):
                out.write(b">%s%d\n%s\n"%(prefix,i,s))
        info[stem+"_sha256"]=digest(f.read_bytes())
    return info,options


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
    if mode not in ("dev","O"):
        env["LOSAT_X_LEFT"]=mode
    cmd=[*prefix,"--no-ask-password","--quiet","--wait","--collect","--pipe","--same-dir",
         "-p","NoNewPrivileges=yes","-p","MemoryAccounting=yes","-p",f"MemoryMax={mib}M",
         "-p","MemorySwapMax=0","-p","OOMPolicy=continue","-p","LimitCORE=0",
         "-p","RuntimeMaxSec=900",*(f"--setenv={k}={v}" for k,v in env.items()),
         "--",str(Path("left-cgroup-monitor").resolve()),str(mib),*argv]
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
    sp.run(["gcc","-Wall","-O2","-x","c","-","-o","left-cgroup-monitor"],input=MONITOR,text=True,check=True)
    choices=[["systemd-run","--user"]]
    for prefix in choices:
        d=run_service(prefix,64,"dev",["/usr/bin/true"])
        log("check",prefix=prefix,**d)
        if d.get("rc")==0 and d["service_rc"]==0 and d.get("uid")==os.getuid() and d.get("kills")==0:
            return prefix
    return None

NATIVE = {'AP027078': '23718848701b78cba76c478f008c7eabd9030b0e3516a0cff3ae40573f86f369',
 'AP027131': '0f3557080fe0b0ae0cb453803859228c35b2459e92550e4fe28f5b7ea989d9a8'}
FASTA = {'NZ_CP006932': '1b40c6afa93d0c6dd0e49f58a017432b205b04cc1c8f47706a04f014c0712db2',
 'AP027078': '541a29e152ff3b4be406ee71618b6294530a034175d003bf8a0988018152a5b7',
 'AP027131': '7389181c47021a82770a2dfd5ec4ec78b8682d00867b196298cba4e2f1864084',
 'AP027132': '7947c0c9ab62a004f03000acdab0c6532a74b79ad6638289b944a715e6628a8a',
 'AP027133': '758384b6c2c6f6baf2c46133808d54f780136565b5ddac2c61fc5adad9f6b46d'}
ORACLE_EXT = "f43d554f81d67cb8cc67cc1f45e8cbff29161a8281cc0cff222daa85c2f04a3d"
MODES = ["dev","O","S","V1","V2"]

def native(folder,case):
    """Leave one proteome out. Keep source identifiers and all full-length sequences."""
    info={"query_id":case, "db_ids":[k for k in FASTA if k!=case],"sources":{}}
    raw={}
    def sequences(buf):
        return [b"".join(r.splitlines()[1:]) for r in buf[1:].split(b"\n>")]
    for k,expected in FASTA.items():
        path=Path("LOSAT/tests/fasta",k+".faa")
        raw[k]=path.read_bytes()
        seqs=sequences(raw[k])
        assert digest(raw[k])==expected, path
        info["sources"][k]=dict(path=str(path),n=len(seqs),aa=sum(map(len,seqs)),sha=expected)
    db=b"".join(raw[i].rstrip()+b"\n" for i in info["db_ids"])
    query=raw[case].rstrip()+b"\n"
    (folder/"q.fa").write_bytes(query)
    (folder/"db.fa").write_bytes(db)
    subjects,queries=sequences(db),sequences(query)
    info.update(nseq=len(subjects),naa=sum(map(len,subjects)),nq=len(queries),
                qaa=sum(map(len,queries)),qmin=min(map(len,queries)),qmax=max(map(len,queries)),
                dmin=min(map(len,subjects)),dmax=max(map(len,subjects)),
                db_sha256=digest(db),query_sha256=digest(query),
                shared_sequences=len(set(subjects)&set(queries)))
    assert info["shared_sequences"]==0 and digest(db)==NATIVE[case] and digest(query)==FASTA[case]
    return info


def ram(prefix,mode,params,out,reference,log):
    """Warm-input incremental service limit. Probe both sides with a verified swap cap."""
    passed=failed=None
    x=28
    argv=[BINS[mode!="dev"],"blastp",*params,"-outfmt","6","-out",str(out)]
    for trial in range(1,10):
        out.unlink(missing_ok=True)
        log("ram_start",mode=mode,trial=trial,mib=x,argv=argv)
        d=run_service(prefix,x,mode,argv)
        data=out.read_bytes() if out.exists() else None
        valid=(d.get("service_rc")==0 and d.get("uid")==os.getuid()
               and d.get("cap")==x*1048576 and d.get("swap")==0)
        ok=valid and d.get("rc")==0 and data==reference and d.get("kills")==0
        oom=valid and d.get("kills",0)>0 and d.get("rc")==137
        log("ram_sample",mode=mode,trial=trial,mib=x,ok=ok,oom_failure=oom,
            sha=digest(data) if data is not None else None,**d)
        if ok:
            passed=x
        elif oom:
            failed=x
        else:
            log("ram_inconclusive",mode=mode,trial=trial,mib=x)
            break
        if passed is None:
            x+=max(4,x//5)
        elif failed is None:
            if x==1: break
            x=max(1,x-4)
        elif passed-failed<=1:
            break
        else:
            x=(passed+failed)//2
    log("ram_summary",mode=mode,largest_observed_oom_mib=failed,smallest_observed_success_mib=passed,
        resolution_mib=passed-failed if passed and failed else None)


def order_for(modes,rep):
    # Williams design: each mode occurs at each position once in every N trials.
    # Reverse odd-sized rows in the next set of N trials to balance carry-over.
    n=len(modes)
    idx=[0]
    for j in range(1,n):
        idx.append((j+1)//2 if j%2 else -(j//2))
    order=[modes[(i+rep-1)%n] for i in idx]
    return order[::-1] if n%2 and ((rep-1)//n)%2 else order


def run_case(case,args,label,log,save):
    folder=Path("left-input")/case
    src="main" if case=="mainlosat" else case
    info,opts=prepare(folder,src)
    if src=="real":
        assert info["db_sha256"]=="bc3f0ba1d454188c3d2e19eaa33bbe78654e73dcc35b782378077a26ad6e7a8a"
        assert info["query_sha256"]=="e48b6ea1aa2093fab2294953b92963751c4b93b9362f5768626ce555c7c0be21"
    log("input",**info)
    prefix=str(folder/"prot")
    make=["makeblastdb","-dbtype","prot","-in",str(folder/"db.fa"),"-out",prefix]
    make=([BINS[0],*make] if case=="mainlosat" else make+["-blastdb_version","4"])
    start=time.monotonic()
    made=sp.run(make,capture_output=True,env=ENV)
    log("build",cmd=make,elapsed=time.monotonic()-start,rc=made.returncode,
        stderr=made.stderr[-500:].decode(errors="replace"),
        bytes=sum(f.stat().st_size for f in folder.glob("prot.*")))
    made.check_returncode()
    modes=MODES[:-1] if args.task=="pilot" else MODES
    if args.task.startswith("audit"):
        variant=args.task[len("audit"):]
        modes=[variant] if variant else MODES[1:]
    if args.modes:
        modes=args.modes
    out=folder/"out"
    params=["-db",prefix,"-query",str(folder/"q.fa"),"-num_threads",str(args.threads),*opts]
    log("plan",argv=params,modes=modes,out=str(out),extended=EXT)
    refs={}
    errors=[]
    def block(phase,rep,order,ext=False):
        batch=[]
        diag=phase in ("diag","audit")
        fmt=EXT if ext else "6"
        log("block",phase=phase,rep=rep,planned=order,extended=ext)
        for pos,mode in enumerate(order):
            binary=BINS[mode!="dev"]
            config={} if mode in ("dev","O","ncbi") else {"LOSAT_X_LEFT":mode}
            if diag:
                config["LOSAT_TIMING"]="1"
                if phase=="audit" and mode!="dev":
                    config["LOSAT_X_LEFT_AUDIT"]="1"
            cli=["blastp"] if mode=="ncbi" else [binary,"blastp"]
            tag=f"{label}-{phase}-{rep}-{mode}"
            print("LEFT_START",case,phase,rep,pos,mode,flush=True)
            result,stats=measured([*cli,*params,"-outfmt",fmt,"-out",str(out)],config)
            data,stdout,stderr,rc=result
            if mode=="dev" or (phase=="audit" and "dev" not in order):
                refs.setdefault(ext,((data,stdout,b"" if diag else stderr,rc),stats["exists"],mode))
            if diag or stderr:
                stderr_path=RESULTS/f"{case}.{args.threads}.{mode}.stderr"
                if phase=="audit" and mode!="dev":
                    stderr_path.write_bytes(stderr)
                    if rc==0:
                        sp.run(["python3","lab/diag.py",str(stderr_path)],check=True)
                archive=Path(str(stderr_path)+".gz") if phase=="audit" else RESULTS/(tag+".stderr.gz")
                archive.write_bytes(gzip.compress(stderr,1,mtime=0))
                if phase=="audit":
                    stderr_path.unlink(missing_ok=True)
                if phase=="diag":
                    log("timing",mode=mode,lines=stderr.decode(errors="replace").splitlines()[:45])
                if rc:
                    log("failure",phase=phase,rep=rep,mode=mode,rc=rc,
                        stderr=stderr[-1200:].decode(errors="replace"))
            row=dict(phase=phase,mode=mode,rep=rep,order=pos,naa=info["naa"],
                     nq=info["nq"],qaa=info["qaa"],binary=cli[0],config=config,**stats)
            batch.append((row,(data,stdout,b"" if diag else stderr,rc)))
            del result,stderr
            print("LEFT_EXIT",mode,stats["wall"],stats["sha"],stats["rc"],flush=True)
        ref,present,refmode=refs[ext]
        oracle=next((b for a,b in batch if a["mode"]=="ncbi"),None)
        actual=[row["mode"] for row,_ in batch]
        log("order",phase=phase,rep=rep,actual=actual,ok=actual==order)
        assert actual==order
        for row,result in batch:
            mode=row["mode"]
            data,stdout,stderr,rc=result
            row.update(reference=refmode,
                       ok=bool(present and row["exists"] and rc==ref[3]==0 and data==ref[0]),
                       ncbi=bool(row["exists"] and rc==oracle[3]==0 and data==oracle[0]) if oracle else None,
                       stdio=stdout==ref[1] and stderr==ref[2] if not diag else None,
                       prior=row["sha"]==(ORACLE_EXT if ext else PRIOR_HASH) if src=="main" else None)
            save(row)
            log("sample",**row)
            tag=f"{label}-{phase}-{rep}-{mode}"
            if not row["ok"] or row["stdio"] is False or mode=="ncbi" or phase=="audit":
                (RESULTS/(tag+".tsv.gz")).write_bytes(gzip.compress(data,1,mtime=0))
            if not row["ok"] or row["stdio"] is False:
                log("diff",mode=mode,phase=phase,rep=rep,rc=rc,ref_rc=ref[3],
                    file=first_diff(ref[0],data),stdout=first_diff(ref[1],stdout),
                    stderr=first_diff(ref[2],stderr) if not diag else None)
                (RESULTS/f"{label}-{phase}-{rep}-{refmode}.tsv.gz").write_bytes(gzip.compress(ref[0],1,mtime=0))
                if not row["ok"] and (mode!="ncbi" or rc):
                    errors.append(f"{phase}-{mode}-{rep}")
    if args.task=="perf":
        block("warm",0,modes)
        for rep in range(1,args.reps+1):
            block("time",rep,order_for(modes,rep))
    elif args.task=="pairwarm":
        adjacent=args.reps+1 if args.reps%len(modes) else args.reps+1-len(modes)
        block("warm",0,order_for(modes,adjacent))
        block("time",args.reps,order_for(modes,args.reps))
    elif args.task=="pair":
        block("pair",args.reps,order_for(modes,args.reps))
    elif args.task=="single":
        block("single",1,[*modes,"ncbi"])
    elif args.task=="check":
        block("oracle",0,[*modes,"ncbi"])
        block("extended",0,[*modes,"ncbi"],True)
    elif args.task=="ram":
        block("warm",0,["dev"])
        if not errors:
            service=choose_service(log)
            if service:
                for mode in modes:
                    ram(service,mode,params,out,refs[False][0][0],log)
            else:
                log("ram_unavailable",reason="no verified unprivileged cgroup-v2 monitor")
    else:
        block("audit" if args.task.startswith("audit") else args.task,0,modes)
    log("end",errors=errors)
    return errors


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("case",choices=[*SIZES,"small",*SMALL,"native",*NATIVE,"mainlosat"])
    p.add_argument("threads",type=int)
    p.add_argument("task",choices="perf pilot single check pair pairwarm diag audit auditO auditS auditV1 auditV2 ram".split())
    p.add_argument("reps",type=int,nargs="?",default=5)
    p.add_argument("--modes",nargs="+",choices=MODES)
    args=p.parse_args()
    if args.threads<1 or args.reps<1:
        p.error("positive thread count and reps required")
    if args.modes and args.task!="ram" and not args.task.startswith("audit") and ("dev" not in args.modes or len(set(args.modes))!=len(args.modes)):
        p.error("need dev and unique modes")
    RESULTS.mkdir(exist_ok=True)
    sp.run(["gcc","-Wall","-O2","-x","c","-","-o","left-meter"],input=METER.encode(),check=True)
    versions={n:sp.check_output([n,"-version"],env=ENV,text=True).strip()
              for n in ("blastp","makeblastdb") if shutil.which(n)}
    bins={b:digest(Path(b).read_bytes()) for b in BINS if Path(b).exists()}
    cpu=next((s.split(":",1)[-1].strip() for s in Path("/proc/cpuinfo").read_text().splitlines()
              if s.startswith("model name")),"?")
    aff=sorted(os.sched_getaffinity(0))
    def readfile(f):
        path=Path(f)
        return path.read_text().strip() if path.is_file() else None
    phys={(readfile(f"/sys/devices/system/cpu/cpu{i}/topology/physical_package_id"),
           readfile(f"/sys/devices/system/cpu/cpu{i}/topology/core_id")) for i in aff}
    errors=[]
    cases=SMALL if args.case=="small" else list(NATIVE) if args.case=="native" else [args.case]
    for case in cases:
        label=f"{case}-{args.threads}-{args.task}-{args.reps}"
        if args.modes: label+="-"+"-".join(args.modes)
        common=dict(case=case,threads=args.threads,task=args.task,run=os.getenv("GITHUB_RUN_ID"),
                    host=os.uname().nodename,index=args.reps,attempt=os.getenv("GITHUB_RUN_ATTEMPT"))
        with (RESULTS/(label+".jsonl")).open("w",buffering=1) as raw, \
                (RESULTS/(label+".csv")).open("w",newline="",buffering=1) as out:
            writer=None
            def log(kind,**fields):
                line=json.dumps(dict(**common,kind=kind,**fields),separators=(",",":"))
                print(line,file=raw)
                print("LEFTJSON",line,flush=True)
            def save(row):
                nonlocal writer
                rec={**common,**row}
                if writer is None:
                    writer=csv.DictWriter(out,fieldnames=list(rec))
                    writer.writeheader()
                writer.writerow(rec)
            log("env",python=sys.version.split()[0],cli=sys.argv,versions=versions,sha=bins,
                cpu=cpu,ncpu=os.cpu_count(),affinity=aff,cores=None if (None,None) in phys else len(phys),
                cpu_max=readfile("/sys/fs/cgroup/cpu.max"),memory_max=readfile("/sys/fs/cgroup/memory.max"),
                job=os.getenv("GITHUB_JOB"),commit=os.getenv("GITHUB_SHA"),
                env={k:ENV.get(k) for k in ("GLIBC_TUNABLES","LOSAT_X_NEWTONEXACT_LEVEL","RUST_MIN_STACK")})
            errors.extend(run_case(case,args,label,log,save))
    if errors:
        raise SystemExit(str(errors))


if __name__=="__main__":
    main()
