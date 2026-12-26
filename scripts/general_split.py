#!/usr/bin/env python3
"""G2. Holdout comparison of the general kernel and existing batching options.

  python3 -u scripts/general_split.py main --out results
  python3 -u scripts/general_split.py p x tn tx --small --reps 1 --out smoke

Run from the checkout root. Read bin/{base,trial,diag} and NCBI BLAST+ on PATH.
The fixed main and real workloads always keep their previously checked hashes.
The seven other workloads use G1's generator with a separate seed and two
times the queries. --small reduces only those seven workloads for smoke tests.
"""
import argparse
import csv
import json
from pathlib import Path
import shutil
from statistics import median
import subprocess as sp
import sys
import tempfile
import time

import dead_bench as old
import general_bench as g

FIXED=('main','real')
MULTIPLE={'p':2,'fast':2,'x':2,'xf':3,'tn':2,'tnf':3,'tx':3}


def prepare(folder,case,seed,small):
    if case in FIXED:
        meta=old.prepare(folder,*old.CASES[case])
        assert meta['verified_against']==case
        meta.update(dbtype='prot',qtype='prot',db_letters=meta['naa'],
                    q_letters=meta['qaa'],small=False,control=meta.get('positive_control'))
        return 'blastp','',meta
    program,target,nq,lo,hi,flags=g.CASES[case]
    # Register one distinct input spec without changing the original G1 case.
    target,nq=(100_000,16) if small else (target*MULTIPLE[case],nq*2)
    key='g2-'+case
    g.CASES[key]=(program,target,nq,lo,hi,flags)
    meta=g.prepare(folder,key,seed)
    meta.update(small=small,db_factor=None if small else MULTIPLE[case],
                q_factor=None if small else 2)
    return program,flags,meta


def settings(case,program):
    split=old.settings('ctl12') if program=='blastp' else {'BATCH_SIZE':'12600'}
    opts={**g.OPT,'ctl12':split,'gd12':{**split,**g.OPT['gd']}}
    if case=='main':
        opts['d']={'LOSAT_X_DEADLINE':'d'}
    return opts


def describe(case,info,result):
    desc=g.describe(result)
    if case=='main':
        desc['control_ok']=None
    if case=='real':
        # tile_inputs.subjects emits all original records before the tie.
        tie=('s'+str(info['origins']['original']+1)).encode()
        rows=[l.split(b'\t') for l in (result[0] or b'').splitlines() if l.startswith(b'q1\t')]
        top={r[1]:r[-1] for r in reversed(rows) if len(r)==12 and r[1] in (b's1',tie)}
        desc['control_ok']=len(top)==2 and top[b's1']==top[tie]
    return desc


def workload(case,args,folder,log,out):
    prog,flags,info=prepare(folder,case,args.seed,args.small)
    log('input',**info)
    opts=settings(case,prog)
    if args.refine:
        opts={**g.OPT,'gr':{'LOSAT_X_DEADLINE':'gr'},'ga':{'LOSAT_X_DEADLINE':'ga'}}
    bins={m:args.base if m in ('dev','ctl12') else args.trial for m in opts}
    make=[shutil.which('makeblastdb') or 'makeblastdb','-in','db.fa',
          '-dbtype',info['dbtype'],'-blastdb_version','4','-title','general','-out','db']
    start=time.monotonic()
    build=sp.run(make,capture_output=True,cwd=folder,env=g.ENV)
    log('build',command=make,rc=build.returncode,elapsed=time.monotonic()-start,
        message=build.stderr.decode(errors='replace')[:500])
    build.check_returncode()
    report=folder/'report'
    search=[*flags.split(),'-query','q.fa','-db','db','-num_threads',str(args.threads),
            '-outfmt','6','-out',str(report)]
    log('plan',program=prog,argv=search,options=opts,binaries=bins,reps=args.reps,warmup=1)
    oracle=None
    ncbi=shutil.which(prog)
    if ncbi:
        version=sp.run([ncbi,'-version'],capture_output=True,env=g.ENV)
        try:
            r=sp.run([ncbi,*search],cwd=folder,env=g.ENV,capture_output=True,timeout=300)
            oracle=g.output(r,report)
            (args.out/(case+'.ncbi.stderr')).write_bytes(r.stderr)
            log('oracle',version=version.stdout.decode(errors='replace')[:200],exe=ncbi,
                message=r.stderr.decode(errors='replace')[:500],**describe(case,info,oracle))
        except sp.TimeoutExpired:
            log('oracle',error='timeout 300 s')
    else:
        log('oracle',error='executable missing')
    writer=ref=None
    retained={m:{} for m in opts}
    errors=[]
    splitref=None
    for rep in range(args.reps+1):
        order=list(opts)
        if rep:
            shift=((rep-1)//2+1)%len(order)
            order=order[shift:]+order[:shift]
            if rep%2==0:
                order.reverse()
        for idx,mode in enumerate(order):
            result,stats=g.measure(folder,[bins[mode],prog,*search],opts[mode],report)
            if ref is None:
                assert rep==0 and mode=='dev'
                ref=result
                if oracle is not None:
                    log('oracle_diff',diff=g.differences(oracle,ref))
            if rep==0:
                (args.out/(case+'.'+mode+'.stderr')).write_bytes(result[2])
                if mode=='ctl12':
                    splitref=result
            ok=result==ref
            pair_ok=result==(splitref if mode in ('ctl12','gd12') else ref)
            valid=result[3]==0 and result[0] is not None
            ncbi_ok=(oracle[0]==result[0] and valid if oracle is not None and
                     oracle[3]==0 and oracle[0] is not None else None)
            if not ok or not pair_ok:
                log('difference',mode=mode,rep=rep,diff=g.differences(ref,result),
                    splitdiff=g.differences(splitref,result) if mode in ('ctl12','gd12') else None)
                errors.append(f'{mode}/{rep}')
            meter=min(stats['anon'],stats['rss'],stats['n'])>0
            row=dict(case=case,mode=mode,rep=rep,order=idx,warm=rep==0,threads=args.threads,
                     ok=ok,valid=valid,meter=meter,ncbi_ok=ncbi_ok,**stats,**describe(case,info,result))
            row['pair_ok']=pair_ok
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
        def speed(refmode):
            v=[retained[refmode][i]['wall']/r['wall'] for i,r in rows.items()]
            return [min(v),median(v),max(v)]
        log('summary',mode=mode,n=len(rows),metrics=metrics,paired_speedup=speed('dev'),
            paired_vs_ctl12=speed('ctl12') if mode=='gd12' else None,
            measured_ok=all(r['valid'] and r['meter'] and r['ok'] and r['pair_ok'] for r in rows.values()))
    for mode in (('gd','gr','ga') if args.refine else ('gd','gd12')):
        report.unlink(missing_ok=True)
        diag_env={**opts[mode],'LOSAT_DEAD_STATS':'1'}
        try:
            r=sp.run([args.diag,prog,*search],cwd=folder,env={**g.ENV,**diag_env},
                     capture_output=True,timeout=300)
            diag=g.output(r,report)
            key=case if mode=='gd' else case+'.'+mode
            (args.out/(key+'.diag.stderr')).write_bytes(r.stderr)
            log('diag' if mode=='gd' else 'diag12' if mode=='gd12' else 'diag_'+mode,mode=mode,options=diag_env,
                file_matches=diag[0]==ref[0] and ref[0] is not None,**describe(case,info,diag))
            for line in r.stderr.decode(errors='replace').splitlines()[:80]:
                print('GENDIAG',key,line,flush=True)
        except (OSError,sp.TimeoutExpired) as e:
            log('diag' if mode=='gd' else 'diag12' if mode=='gd12' else 'diag_'+mode,mode=mode,error=str(e))
    log('end',differences=errors,baseline_rc=ref[3])
    return errors


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('cases',nargs='+',choices=[*FIXED,*MULTIPLE])
    p.add_argument('--out',type=Path,default=Path('results'))
    p.add_argument('--base',default='bin/base')
    p.add_argument('--trial',default='bin/trial')
    p.add_argument('--diag',default='bin/diag')
    p.add_argument('--threads',type=int,default=4)
    p.add_argument('--reps',type=int,default=5)
    p.add_argument('--seed',type=int,default=26122941)
    p.add_argument('--small',action='store_true',help='smoke sizes except fixed main and real')
    p.add_argument('--refine',action='store_true',help='G3. Repeat unsplit G2 cases with refined and selective dispatch')
    args=p.parse_args()
    if min(args.threads,args.reps)<1:
        p.error('invalid threads or reps')
    args.out.mkdir(exist_ok=True,parents=True)
    hashes={}
    for label in ('base','trial','diag'):
        binary=Path(getattr(args,label)).resolve()
        setattr(args,label,str(binary))
        hashes[label]=g.sha(binary.read_bytes()) if binary.exists() else None
    machine_info=g.machine()
    errors=[]
    for case in dict.fromkeys(args.cases):
        with tempfile.TemporaryDirectory(prefix='losat-g2-') as tmp, \
             (args.out/(case+'.csv')).open('w',newline='',buffering=1) as out, \
             (args.out/(case+'.jsonl')).open('w',buffering=1) as raw:
            folder=Path(tmp).resolve()
            def log(kind,**fields):
                line=json.dumps({'case':case,'kind':kind,**fields},separators=(',',':'))
                print(line,file=raw)
                print('GENJSON '+line,flush=True)
            log('env',argv=sys.argv,hashes=hashes,**machine_info)
            sp.run(['gcc','-Wall','-O2',str(g.ROOT/'tile_meter.c'),'-o',str(folder/'meter')],check=True)
            failures=workload(case,args,folder,log,out)
            if failures:
                errors.append([case,failures])
    if errors:
        raise SystemExit(f'unexpected raw changes against dev: {errors}')


if __name__=='__main__':
    main()
