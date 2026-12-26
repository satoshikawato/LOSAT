#!/usr/bin/env python3
"""Paired blastp CLI measurements from repository root. Requires bin/base,
bin/trial and gcc. Install NCBI BLAST+ in PATH for --ncbi.
Reads each binary through CLI exit. Never reorder final result lines.
"""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import re
from statistics import median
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
RESULTS = Path("results")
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
    status = sp.run(["./pair-meter", *cmd], env=env, capture_output=True)
    if not meter.is_file():
        raise RuntimeError(repr((cmd, opts, status.stderr[-1000:])))
    fields = meter.read_text().split()
    wall, rss, anon, hwm, samples, gap, user, system, inputs = fields[:9]
    extras = dict(zip(("outputs", "minflt", "majflt","file"), map(int, fields[9:])))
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
    int file=0, st=0, anon=0, n=0, hwm=0;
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
            char *g=strstr(buf,"RssFile:");
            if(g){ int v=atoi(g+8); if(v>file) file=v; }
            if(h){ int v=atoi(h+6); if(v>hwm) hwm=v; }
        }
        struct timespec gap={0,1000000}; nanosleep(&gap,NULL);
    }
    double end=now(), wall=end-start;
    if(end-last>maxgap) maxgap=end-last;
    FILE *out=fopen("meter.txt","w"); if(!out) return 5;
    fprintf(out,"%.6f %ld %d %d %d %.6f %.6f %.6f %ld %ld %ld %ld %d\n",
        wall,u.ru_maxrss,anon,hwm,n,maxgap,
        u.ru_utime.tv_sec+u.ru_utime.tv_usec*1e-6,
        u.ru_stime.tv_sec+u.ru_stime.tv_usec*1e-6,u.ru_inblock,u.ru_oublock,u.ru_minflt,u.ru_majflt,file);
    fclose(out);
    return WIFEXITED(st)?WEXITSTATUS(st):128+WTERMSIG(st);
}

'''

def prepare(folder,case):
    folder.mkdir(exist_ok=True,parents=True)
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


def diagnostic(stderr):
    groups={}
    traces={}
    other=[]
    for line in stderr.decode(errors="replace").splitlines():
        if "PAIR_TRACE" in line:
            fields=dict(re.findall(r"(\w+)=([^\s]+)",line))
            for k,v in fields.items():
                if k!="oid":
                    traces.setdefault(k,[]).append((int(fields.get("oid",0)),v))
        elif "PAIR_A " in line or "PAIR_B " in line:
            name="A" if "PAIR_A " in line else "B"
            row=groups.setdefault(name,{"lines":0})
            row["lines"]+=1
            for k,v in re.findall(r"(\w+)=(-?\d+)\b",line):
                x=int(v)
                if k.endswith("_min"):
                    row[k]=min(row.get(k,x),x)
                elif k.endswith("_max"):
                    row[k]=max(row.get(k,x),x)
                else:
                    row[k]=row.get(k,0)+x
        else:
            other.append(line)
    hashes={}
    for k,v in traces.items():
        # Each record is one ordered sequence digest. Only independent work units
        # are sorted, never the individual events entering those digests.
        hashes[k]=[len(v),digest("".join(f"{oid} {h}\n" for oid,h in sorted(v)).encode())]
    return dict(counters=groups,trace=hashes,lines=other[:50],nlines=len(other))

def experiment(case, args, label, log, save):
    folder=Path("pair-input")/case
    info,opts=prepare(folder,case)
    log("input",**info)
    prefix=str(folder/"prot")
    if shutil.which("makeblastdb") and args.index!=35:
        mk=["makeblastdb"]
    else:
        mk=[BINS[0],"makeblastdb"]
    make=[*mk,"-dbtype","prot","-in",str(folder/"db.fa"),"-out",prefix,"-blastdb_version","4"]
    if args.index==35: make=make[:-2]
    start=time.monotonic()
    sp.run(make,env=ENV,check=True,stdout=sp.DEVNULL)
    log("build",cmd=make,elapsed=time.monotonic()-start,
        bytes=sum(f.stat().st_size for f in folder.glob("prot.*")))
    modes=list(dict.fromkeys(["dev",*(m for m in args.modes if m!="ncbi")]))
    ncbi=args.ncbi or "ncbi" in args.modes
    out=folder/"out"
    params=["-db",prefix,"-query",str(folder/"q.fa"),"-num_threads",str(args.threads),*opts]
    log("plan",argv=params,modes=modes,ncbi=ncbi,out=str(out),extended=EXT)
    refs={}
    errors=[]
    def block(phase,rep,order):
        batch=[]
        ext=phase=="extended"
        diag=phase in ("diag","audit")
        fmt=EXT if ext else "6"
        for pos,mode in enumerate(order):
            cli=["blastp"] if mode=="ncbi" else [BINS[mode!="dev"],"blastp"]
            config={} if mode in ("dev","off","ncbi") else {"LOSAT_PAIR":mode}
            if diag:
                config["LOSAT_TIMING"]="1"
                if phase=="audit" and mode!="dev":
                    config["LOSAT_PAIR_AUDIT"]="1"
            print("PAIR_START",case,phase,rep,mode,flush=True)
            result,stats=measured([*cli,*params,"-outfmt",fmt,"-out",str(out)],config)
            data,stdout,stderr,rc=result
            if mode=="dev":
                refs.setdefault(ext,result)
            if diag or stderr:
                (RESULTS/f"{label}-{phase}-{rep}-{mode}.stderr.gz").write_bytes(gzip.compress(stderr,1,mtime=0))
                log("diagnostic",mode=mode,phase=phase,rep=rep,**diagnostic(stderr))
            row=dict(phase=phase,mode=mode,rep=rep,order=pos,naa=info["naa"],
                     nq=info["nq"],qaa=info["qaa"],**stats)
            batch.append((row,result))
            print("PAIR_EXIT",mode,stats["wall"],stats["sha"],stats["rc"],flush=True)
        ref=refs[ext]
        for row,result in batch:
            mode=row["mode"]
            data,stdout,stderr,rc=result
            row.update(ok=bool(row["exists"] and rc==ref[3]==0 and data==ref[0]),
                       stdio=stdout==ref[1] and stderr==ref[2] if not diag else None,
                       prior=row["sha"]==PRIOR_HASH if case=="main" and not ext else None)
            save(row)
            log("sample",**row)
            if not row["ok"] or row["stdio"] is False or mode=="ncbi":
                (RESULTS/f"{label}-{phase}-{rep}-{mode}.tsv.gz").write_bytes(gzip.compress(data,1,mtime=0))
            if not row["ok"] or row["stdio"] is False:
                log("diff",mode=mode,phase=phase,rep=rep,rc=rc,dev_rc=ref[3],
                    file=first_diff(ref[0],data),stdout=first_diff(ref[1],stdout),
                    stderr=first_diff(ref[2],stderr) if not diag else None)
                (RESULTS/f"{label}-{phase}-{rep}-dev.tsv.gz").write_bytes(gzip.compress(ref[0],1,mtime=0))
                if not row["ok"]:
                    errors.append(f"{phase}-{mode}-{rep}")
    if args.warm:
        block("warm",0,modes)
    for rep in range(1,args.reps+1):
        i=args.index+rep-1
        shift=i%len(modes)
        order=modes[shift:]+modes[:shift]
        if i%2 and len(modes)>2:
            order.reverse()
        block("time",rep,order)
    if ncbi:
        block("oracle",0,["ncbi"] if False in refs else ["dev","ncbi"])
    if args.extended:
        block("extended",0,modes+(["ncbi"] if ncbi else []))
    if args.diag:
        block("diag",0,modes)
    if args.audit:
        block("audit",0,list(dict.fromkeys(["dev","off",*modes])))
    log("end",errors=errors)
    return errors

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("case",choices=[*SIZES,"small",*SMALL])
    p.add_argument("--threads",type=int,default=4)
    p.add_argument("--reps",type=int,default=3)
    p.add_argument("--index",type=int,default=0)
    p.add_argument("--warm",type=int,choices=[0,1],default=1)
    p.add_argument("--modes",nargs="+",default="dev off a b ab a2 b2 ab2 auto".split())
    p.add_argument("--ncbi",action="store_true")
    p.add_argument("--extended",action="store_true")
    p.add_argument("--audit",action="store_true")
    p.add_argument("--diag",action="store_true")
    args=p.parse_args()
    if args.threads<1 or args.reps<0:
        p.error("positive thread count and nonnegative reps required")
    RESULTS.mkdir(exist_ok=True)
    sp.run(["gcc","-Wall","-O2","-x","c","-","-o","pair-meter"],input=METER.encode(),check=True)
    versions={n:sp.check_output([n,"-version"],env=ENV,text=True).strip()
              for n in ("blastp","makeblastdb") if shutil.which(n)}
    bins={b:digest(Path(b).read_bytes()) for b in BINS}
    cpu=next((s.split(":",1)[-1].strip() for s in Path("/proc/cpuinfo").read_text().splitlines()
              if s.startswith("model name")),"?")
    errors=[]
    for case in (SMALL if args.case=="small" else [args.case]):
        label=f"{case}-{args.threads}-{args.index}"
        common=dict(case=case,threads=args.threads,index=args.index)
        with (RESULTS/(label+".jsonl")).open("w",buffering=1) as raw, \
                (RESULTS/(label+".csv")).open("w",newline="",buffering=1) as out:
            writer=None
            def log(kind,**fields):
                line=json.dumps(dict(**common,kind=kind,**fields),separators=(",",":"))
                print(line,file=raw)
                print("PAIRJSON",line,flush=True)
            def save(row):
                nonlocal writer
                rec={**common,**row}
                if writer is None:
                    writer=csv.DictWriter(out,fieldnames=list(rec))
                    writer.writeheader()
                writer.writerow(rec)
            log("env",python=sys.version.split()[0],cli=sys.argv,versions=versions,sha=bins,
                cpu=cpu,ncpu=os.cpu_count(),job=os.getenv("GITHUB_JOB"),run=os.getenv("GITHUB_RUN_ID"),
                env={k:ENV.get(k) for k in ("GLIBC_TUNABLES","LOSAT_X_NEWTONEXACT_LEVEL")})
            errors.extend(experiment(case,args,label,log,save))
    if errors:
        raise SystemExit(str(errors))


if __name__=="__main__":
    main()
