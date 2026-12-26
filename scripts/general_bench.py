#!/usr/bin/env python3
"""General diagonal-update trial. Run at checkout root with NCBI BLAST+ in PATH.

python3 -u scripts/general_bench.py p --out results
python3 -u scripts/general_bench.py words scoring --out results
All measured searches use a prebuilt BLAST database. The NCBI oracle and
diagnostic executable run separately and are excluded from trial samples.
"""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import shutil
from statistics import median
import subprocess as sp
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parent
GROUPS = {'words':['w2','w4'], 'longwords':['w5','w6'],
          'scoring':['win24','win64','thr13','b80'], 'lengths':['few','long']}
# Search, database letters, queries, length range, extra CLI arguments.
# The matching task is explicit so blastn is never mistaken for megablast.
CASES = {
    'p':     ('blastp', 6_000_000, 800, 40, 100, ''),
    'fast':  ('blastp', 24_000_000, 800, 40, 100, '-task blastp-fast'),
    'short': ('blastp', 4_000_000, 1200, 16, 29, '-task blastp-short'),
    'w2':    ('blastp', 3_000_000, 480, 40, 100, '-word_size 2'),
    'w4':    ('blastp', 6_000_000, 280, 40, 100, '-word_size 4'),
    'w5':    ('blastp', 18_000_000, 600, 40, 100, '-word_size 5'),
    'w6':    ('blastp', 18_000_000, 600, 40, 100, '-word_size 6'),
    'win24': ('blastp', 3_000_000, 600, 40, 100, '-window_size 24'),
    'win64': ('blastp', 3_000_000, 600, 40, 100, '-window_size 64'),
    'thr13': ('blastp', 3_000_000, 600, 40, 100, '-threshold 13'),
    'b80':   ('blastp', 3_000_000, 600, 40, 100, '-matrix BLOSUM80'),
    'few':   ('blastp', 24_000_000, 8, 180, 320, ''),
    'long':  ('blastp', 3_000_000, 32, 1000, 1800, ''),
    'x':     ('blastx', 4_000_000, 128, 150, 330, ''),
    'xf':    ('blastx', 8_000_000, 128, 150, 330, '-task blastx-fast'),
    'tn':    ('tblastn', 5_000_000, 224, 60, 140, ''),
    'tnf':   ('tblastn', 8_000_000, 224, 60, 140, '-task tblastn-fast'),
    'tx':    ('tblastx', 1_600_000, 64, 150, 330, ''),
    'n':     ('blastn', 20_000_000, 480, 300, 600, '-task blastn'),
    'mega':  ('blastn', 20_000_000, 480, 300, 600, '-task megablast'),
    'dc':    ('blastn', 20_000_000, 480, 300, 600, '-task dc-megablast'),
}
AA = b'ACDEFGHIKLMNPQRSTVWY'
FREQ = (20,3,13,16,9,17,5,14,14,23,6,10,11,10,13,16,13,16,3,8)
AA_MAP = bytes(a for a,n in zip(AA,FREQ) for _ in range(n)) + bytes(16)
DELETE = bytes(range(240,256))
NT_MAP = b'ACGT'*64
CODON = dict(zip(AA,b'GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT'.split()))
OPT = {'dev':{},'off':{},'gd':{'LOSAT_X_DEADLINE':'gd'}}
ENV = {k:v for k,v in os.environ.items() if not k.startswith('LOSAT_')
       and k not in ('BATCH_SIZE','CHUNK_SIZE','OVERLAP_CHUNK_SIZE')}
ENV.update(LC_ALL='C', BLAST_USAGE_REPORT='false', NCBI_DONT_USE_NCBIRC='1',
           NCBI_DONT_USE_LOCAL_CONFIG='1')


def sha(data):
    return hashlib.sha256(data).hexdigest() if data is not None else None


def sequence(rng, n, dna):
    if dna:
        return rng.randbytes(n).translate(NT_MAP)
    buf=bytearray()
    while len(buf)<n:
        buf.extend(rng.randbytes((n-len(buf))*11//10+32).translate(AA_MAP,DELETE))
    return bytes(buf[:n])


def prepare(folder, case, seed):
    prog, target, nq, low, high, _ = CASES[case]
    qdna = prog in ('blastn','blastx','tblastx')
    sdna = prog in ('blastn','tblastn','tblastx')
    # Matched seeds across related settings. The only engineered alignment
    # is q1 against a single deliberately tied subject pair s1/s2.
    dr, qr, ctrl = (random.Random(seed+i) for i in (0,1,2))
    if prog == 'blastn':
        q1 = core = sequence(ctrl,high,True)
    else:
        aa = sequence(ctrl,high//3 if qdna else high,False)
        nt = b''.join(CODON[a] for a in aa)
        q1, core = (nt if qdna else aa), (nt if sdna else aa)
    pad = 90 if sdna else 30
    tie = sequence(ctrl,pad,sdna) + core + sequence(ctrl,pad,sdna)
    db, q = folder/'db.fa', folder/'q.fa'
    count = total = 0
    seen = set()
    with db.open('wb') as f:
        while total<target:
            count += 1
            size = dr.randint(600,2400) if sdna else dr.randint(120,580)
            s = tie if count <= 2 else sequence(dr,size,sdna)
            seen.add(s)
            total += len(s)
            f.write(b'>s%d\n%s\n' % (count,s))
    qseqs = [q1]+[sequence(qr,qr.randint(low,high),qdna) for _ in range(nq-1)]
    q.write_bytes(b''.join(b'>q%d\n%s\n'%(i,s) for i,s in enumerate(qseqs,1)))
    dup = [count-len(seen),nq-len(set(qseqs)),len(seen.intersection(qseqs))]
    if dup != [1,0,0]:
        raise ValueError((case,dup))
    return dict(dbtype='nucl' if sdna else 'prot',qtype='nucl' if qdna else 'prot',
                db_seed=seed,q_seed=seed+1,ctrl_seed=seed+2,db_letters=total,nseq=count,
                nq=nq,q_letters=sum(map(len,qseqs)),qmin=min(map(len,qseqs)),qmax=max(map(len,qseqs)),
                db_dups=dup[0],query_dups=dup[1],shared_sequences=dup[2],
                control='q1 exact core in s1=s2',db_sha256=sha(db.read_bytes()),query_sha256=sha(q.read_bytes()))


def machine():
    def read(path):
        try:
            return Path(path).read_text().strip()
        except OSError:
            return None
    cpu = read('/proc/cpuinfo') or ''
    return dict(cpu=next((s.split(':',1)[1].strip() for s in cpu.splitlines()
                          if s.startswith('model name')),None),
                avx2='avx2' in cpu.split(), affinity=sorted(os.sched_getaffinity(0)),
                cpu_max=read('/sys/fs/cgroup/cpu.max'),memory_max=read('/sys/fs/cgroup/memory.max'),
                python=sys.version,run=os.getenv('GITHUB_RUN_ID'),sha=os.getenv('GITHUB_SHA'))


def output(r, report):
    data = report.read_bytes() if report.exists() else None
    return data,r.stdout,r.stderr,r.returncode


def describe(r):
    data,stdout,stderr,rc=r
    controls = [line.split(b'\t') for line in (data or b'').splitlines() if line.startswith(b'q1\t')]
    tied = {z[1]:z[-1] for z in reversed(controls) if len(z)==12 and z[1] in (b's1',b's2')}
    return dict(sha=sha(data),rows=(data or b'').count(b'\n'),size=len(data or b''),
                stdout=sha(stdout),stderr=sha(stderr),rc=rc,
                control_ok=len(tied)==2 and tied[b's1']==tied[b's2'])


def differences(a,b):
    result={}
    for name,x,y in zip(('file','stdout','stderr','rc'),a,b):
        if x==y:
            continue
        if not isinstance(x,bytes) or not isinstance(y,bytes):
            result[name]=[str(type(x)) if isinstance(x,bytes) else x,
                          str(type(y)) if isinstance(y,bytes) else y]
            continue
        n=next((i for i,(u,v) in enumerate(zip(x,y)) if u!=v),min(len(x),len(y)))
        result[name]=[n,repr(x[n:n+100]),repr(y[n:n+100])]
    return result


def measure(folder,cmd,opts,report):
    meter=folder/'meter.txt'
    meter.unlink(missing_ok=True)
    report.unlink(missing_ok=True)
    r=sp.run(['./meter',*cmd],env={**ENV,**opts},cwd=folder,capture_output=True)
    if not meter.exists():
        raise RuntimeError((cmd,r.returncode,r.stderr[-500:]))
    fields=meter.read_text().split()
    names='wall rss anon hwm n maxgap user system inputs outputs minflt majflt'.split()
    stats={k:float(v) if k in ('wall','maxgap','user','system') else int(v)
           for k,v in zip(names,fields,strict=True)}
    stats['cpu']=round(stats['user']+stats['system'],6)
    return output(r,report),stats


def workload(case,args,folder,log,out):
    prog,_,_,_,_,extra=CASES[case]
    info=prepare(folder,case,args.seed)
    log('input',**info)
    ncbi=shutil.which(prog)
    make=[shutil.which('makeblastdb') or 'makeblastdb','-in','db.fa','-dbtype',info['dbtype'],
          '-blastdb_version','4','-title','general','-out','db']
    start=time.monotonic()
    build=sp.run(make,capture_output=True,cwd=folder,env=ENV)
    log('build',command=make,rc=build.returncode,elapsed=time.monotonic()-start,
        message=build.stderr.decode(errors='replace')[:500])
    build.check_returncode()
    report=folder/'report'
    search=[*extra.split(),'-query','q.fa','-db','db','-num_threads',str(args.threads),
            '-outfmt','6','-out',str(report)]
    bins={'dev':args.base,'off':args.trial,'gd':args.trial}
    log('plan',program=prog,argv=search,options=OPT,binaries=bins,reps=args.reps,warmup=1)
    oracle=None
    if ncbi:
        version=sp.run([ncbi,'-version'],capture_output=True,env=ENV)
        try:
            r=sp.run([ncbi,*search],cwd=folder,env=ENV,capture_output=True,timeout=120)
            oracle=output(r,report)
            (args.out/(case+'.ncbi.stderr')).write_bytes(r.stderr)
            log('oracle',version=version.stdout.decode(errors='replace')[:200],exe=ncbi,
                message=r.stderr.decode(errors='replace')[:500],**describe(oracle))
        except sp.TimeoutExpired:
            log('oracle',error='timeout 120 s')
    else:
        log('oracle',error='executable missing')
    ref=writer=None
    retained={m:{} for m in OPT}
    errors=[]
    for rep in range(args.reps+1):
        order=list(OPT)
        if rep:
            shift=((rep-1)//2+1)%3
            order=order[shift:]+order[:shift]
            if rep%2==0:
                order.reverse()
        for idx,mode in enumerate(order):
            result,stats=measure(folder,[bins[mode],prog,*search],OPT[mode],report)
            if ref is None:
                ref=result
                if oracle is not None:
                    log('oracle_diff',diff=differences(oracle,ref))
            ok=result==ref
            valid=result[3]==0 and result[0] is not None
            ncbi_ok=(oracle[0]==result[0] and valid if oracle is not None and
                     oracle[3]==0 and oracle[0] is not None else None)
            if rep==0:
                (args.out/(case+'.'+mode+'.stderr')).write_bytes(result[2])
            if not ok:
                log('difference',mode=mode,rep=rep,diff=differences(ref,result))
                errors.append(f'{mode}/{rep}')
            meter=min(stats['anon'],stats['rss'],stats['n'])>0
            row=dict(case=case,mode=mode,rep=rep,order=idx,warm=rep==0,threads=args.threads,
                     ok=ok,valid=valid,meter=meter,ncbi_ok=ncbi_ok,**stats,**describe(result))
            if writer is None:
                writer=csv.DictWriter(out,fieldnames=list(row))
                writer.writeheader()
            writer.writerow(row)
            log('sample',**row)
            if rep:
                retained[mode][rep]=row
    for mode,rows in retained.items():
        metrics={}
        for k in ('wall','rss','anon','cpu','maxgap','hwm','n','user','system'):
            vals=[r[k] for r in rows.values()]
            metrics[k]=[min(vals),median(vals),max(vals)]
        speeds=[retained['dev'][i]['wall']/r['wall'] for i,r in rows.items()]
        log('summary',mode=mode,n=len(rows),metrics=metrics,
            paired_speedup=[min(speeds),median(speeds),max(speeds)],
            measured_ok=all(r['valid'] and r['meter'] and r['ok'] for r in rows.values()))
    report.unlink(missing_ok=True)
    diag_env={**OPT['gd'],'LOSAT_DEAD_STATS':'1'}
    try:
        r=sp.run([args.diag,prog,*search],cwd=folder,env={**ENV,**diag_env},
                 capture_output=True,timeout=180)
        diag=output(r,report)
        (args.out/(case+'.diag.stderr')).write_bytes(r.stderr)
        log('diag',options=diag_env,file_matches=diag[0]==ref[0] and ref[0] is not None,
            **describe(diag))
        for line in r.stderr.decode(errors='replace').splitlines()[:80]:
            print('GENDIAG',case,line,flush=True)
    except (OSError,sp.TimeoutExpired) as e:
        log('diag',error=str(e))
    log('end',differences=errors,baseline_rc=ref[3])
    return errors


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cases',nargs='+',choices=[*GROUPS,*CASES])
    p.add_argument('--out',type=Path,default=Path('results'))
    p.add_argument('--base',default='bin/base')
    p.add_argument('--trial',default='bin/trial')
    p.add_argument('--diag',default='bin/diag')
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--reps',type=int,default=5)
    p.add_argument('--seed',type=int,default=26122841)
    args=p.parse_args()
    if min(args.threads,args.reps)<1:
        p.error('invalid threads or reps')
    args.out.mkdir(exist_ok=True,parents=True)
    hashes={}
    for label in ('base','trial','diag'):
        binary=Path(getattr(args,label)).resolve()
        setattr(args,label,str(binary))
        hashes[label]=sha(binary.read_bytes()) if binary.exists() else None
    machine_info=machine()
    errors=[]
    for case in dict.fromkeys(c for g in args.cases for c in GROUPS.get(g,[g])):
        with tempfile.TemporaryDirectory(prefix='losat-general-') as tmp, \
             (args.out/(case+'.csv')).open('w',newline='',buffering=1) as out, \
             (args.out/(case+'.jsonl')).open('w',buffering=1) as raw:
            folder=Path(tmp).resolve()
            def log(kind,**fields):
                line=json.dumps({'case':case,'kind':kind,**fields},separators=(',',':'))
                print(line,file=raw)
                print('GENJSON '+line,flush=True)
            log('env',argv=sys.argv,hashes=hashes,**machine_info)
            sp.run(['gcc','-Wall','-O2',str(ROOT/'tile_meter.c'),'-o',str(folder/'meter')],check=True)
            failures=workload(case,args,folder,log,out)
            if failures:
                errors.append([case,failures])
    if errors:
        raise SystemExit(f'unexpected raw changes against dev: {errors}')


if __name__=='__main__':
    main()
