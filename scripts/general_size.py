#!/usr/bin/env python3
"""G4. Explore BLASTP query batches with the GA dispatcher, then check a locked choice.

python3 scripts/general_size.py p --out grid
python3 scripts/general_size.py p --chosen 11500 --seed 26123041 --out test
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
from general_split import prepare

GRID = {'p': (10500,11500,12400,12600), 'fast': (15000,16500,18000,21000)}
GA = {'LOSAT_X_DEADLINE':'ga'}


def modes(case,chosen):
    opts={'dev':{},'ga':GA}
    for n in ([chosen] if chosen else GRID[case]):
        split={**old.settings('ctl12'),'BATCH_SIZE':str(n)}
        if chosen:
            opts[f'ctl{n}']=split
        opts[f'ga{n}']={**split,**GA}
    return opts


def run(args,folder,log,out):
    case=args.case
    prog,flags,info=prepare(folder,case,args.seed,False)
    log('input',**info)
    opts=modes(case,args.chosen)
    ctl=f'ctl{args.chosen}' if args.chosen else None
    bins={m:args.base if m in ('dev',ctl) else args.trial for m in opts}
    make=[shutil.which('makeblastdb') or 'makeblastdb','-in','db.fa','-dbtype','prot',
          '-blastdb_version','4','-title','general','-out','db']
    start=time.monotonic()
    build=sp.run(make,capture_output=True,cwd=folder,env=g.ENV)
    log('build',command=make,rc=build.returncode,elapsed=time.monotonic()-start,
        message=build.stderr.decode(errors='replace')[:500])
    build.check_returncode()
    report=folder/'report'
    search=[*flags.split(),'-query','q.fa','-db','db','-num_threads','4','-outfmt','6','-out',str(report)]
    log('plan',program=prog,argv=search,options=opts,binaries=bins,reps=args.reps,warmup=1,
        chosen=args.chosen,independent_seed=args.seed!=26122941)
    ncbi=shutil.which(prog) or prog
    version=sp.check_output([ncbi,'-version'],env=g.ENV).decode(errors='replace')[:200]
    oracle=None
    try:
        r=sp.run([ncbi,*search],cwd=folder,env=g.ENV,capture_output=True,timeout=300)
        oracle=g.output(r,report)
        (args.out/(case+'.ncbi.stderr')).write_bytes(r.stderr)
        log('oracle',version=version,exe=ncbi,message=r.stderr.decode(errors='replace')[:500],
            **g.describe(oracle))
    except sp.TimeoutExpired:
        log('oracle',error='timeout 300 s',version=version)
    writer=None
    refs={}
    retained={m:{} for m in opts}
    errors=[]
    for rep in range(args.reps+1):
        order=list(opts)
        if rep:
            shift=((rep-1)//2+1)%len(order)
            order=order[shift:]+order[:shift]
            if rep%2==0:
                order.reverse()
        for idx,mode in enumerate(order):
            result,stats=g.measure(folder,[bins[mode],prog,*search],opts[mode],report)
            if not rep:
                (args.out/(case+'.'+mode+'.stderr')).write_bytes(result[2])
                if mode in ('dev',ctl):
                    refs[mode]=result
                if mode=='dev' and oracle is not None:
                    log('oracle_diff',diff=g.differences(oracle,result))
            refmode=ctl if ctl and mode in (ctl,'ga'+str(args.chosen)) else 'dev'
            ok=result==refs['dev']
            pair_ok=result==refs[refmode]
            valid=result[3]==0 and result[0] is not None
            ncbi_ok=(oracle[0]==result[0] and valid if oracle is not None and
                     oracle[3]==0 and oracle[0] is not None else None)
            if not ok or not pair_ok or not valid:
                log('difference',mode=mode,rep=rep,diff=g.differences(refs['dev'],result),
                    splitdiff=g.differences(refs[refmode],result) if refmode==ctl else None)
                errors.append(f'{mode}/{rep}')
            row=dict(case=case,mode=mode,rep=rep,order=idx,warm=rep==0,threads=4,
                     ok=ok,valid=valid,meter=min(stats['anon'],stats['rss'],stats['n'])>0,
                     ncbi_ok=ncbi_ok,**stats,**g.describe(result),pair_ok=pair_ok)
            if writer is None:
                writer=csv.DictWriter(out,fieldnames=list(row))
                writer.writeheader()
            writer.writerow(row)
            log('sample',**row)
            if rep:
                retained[mode][rep]=row
    def describe(values):
        return [min(values),median(values),max(values)]
    for mode,rows in retained.items():
        metrics={k:describe([r[k] for r in rows.values()])
                 for k in ('wall','rss','anon','cpu','maxgap','hwm','n','user','system')}
        def speed(label):
            return describe([retained[label][i]['wall']/r['wall'] for i,r in rows.items()])
        log('summary',mode=mode,n=len(rows),metrics=metrics,paired_speedup=speed('dev'),
            paired_vs_ctl=speed(ctl) if ctl and mode==f'ga{args.chosen}' else None,
            measured_ok=all(r['valid'] and r['meter'] and r['ok'] and r['pair_ok'] for r in rows.values()))
    log('end',differences=errors,baseline_rc=refs['dev'][3])
    return errors


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('case',choices=GRID)
    p.add_argument('--out',type=Path,default=Path('results'))
    p.add_argument('--base',type=Path,default=Path('bin/base'))
    p.add_argument('--trial',type=Path,default=Path('bin/trial'))
    p.add_argument('--reps',type=int)
    p.add_argument('--chosen',type=int)
    p.add_argument('--seed',type=int,default=26122941)
    args=p.parse_args()
    if args.chosen is not None and args.chosen<1:
        p.error('choose a positive batch size')
    if args.reps is None:
        args.reps=5 if args.chosen else 3
    if args.reps<1:
        p.error('choose positive reps')
    args.out.mkdir(exist_ok=True,parents=True)
    hashes={k:g.sha(getattr(args,k).read_bytes()) for k in ('base','trial')}
    args.base,args.trial=str(args.base.resolve()),str(args.trial.resolve())
    with tempfile.TemporaryDirectory(prefix='losat-g4-') as tmp, \
         (args.out/(args.case+'.csv')).open('w',newline='',buffering=1) as out, \
         (args.out/(args.case+'.jsonl')).open('w',buffering=1) as raw:
        folder=Path(tmp).resolve()
        def log(kind,**fields):
            line=json.dumps({'case':args.case,'kind':kind,**fields},separators=(',',':'))
            print(line,file=raw)
            print('GENJSON '+line,flush=True)
        log('env',argv=sys.argv,hashes=hashes,**g.machine())
        sp.run(['gcc','-Wall','-O2',str(g.ROOT/'tile_meter.c'),'-o',str(folder/'meter')],check=True)
        failures=run(args,folder,log,out)
    if failures:
        raise SystemExit(f'unexpected raw changes or failed searches: {failures}')


if __name__=='__main__':
    main()
