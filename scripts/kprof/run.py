"""Reproducible release comparisons. All reports are checked without sorting.
Examples: python3 scripts/kprof/run.py tune blastp dev off A B C W AB ABC
          python3 scripts/kprof/run.py close blastp dev ga ABC all -n 3 --odd
"""
import argparse, csv, hashlib, json, os, platform, random, re, shutil, subprocess as sp, sys, time, tempfile
from pathlib import Path
from collections import Counter
import proteomes
P=Path(__file__).resolve().parent
ROOT=Path.cwd()
F=ROOT/'LOSAT/tests/fasta'
Q=ROOT/'inputs'
AA=['NZ_CP006932','AP027078','AP027131','AP027132','AP027133']
def h(b):return hashlib.sha256(b).hexdigest()
def paths(case,odd,w):
    if case in AA[1:3]:
        q=F/(case+'.faa')
        db=w/'db.fa'
        db.write_bytes(b''.join((F/(key+'.faa')).read_bytes().rstrip()+b'\n' for key in AA if case!=key))
        assert h(db.read_bytes())=={'AP027131':'0f3557080fe0b0ae0cb453803859228c35b2459e92550e4fe28f5b7ea989d9a8','AP027078':'23718848701b78cba76c478f008c7eabd9030b0e3516a0cff3ae40573f86f369'}[case]
        return q,db
    if case in ('main','real','short'):
        sys.path.insert(0,str(ROOT/'scripts'))
        import dead_bench as old, general_bench as g
        if case=='short':
            z=g.prepare(w,'short',26122841)
            assert z['db_sha256']=='e3680e48dd4a236a0d446f631065f25837288e5d4e8d22634fcc8b7d74ece360'
            assert z['query_sha256']=='3d7fdcb2649ed1751f051a1c6d9bc7495e89e9618bab2ebdd2c24d28d82f4b93'
        else:assert old.prepare(w,*old.CASES[case])['verified_against']==case
        return w/'q.fa',w/'db.fa'
    q,db={'tune':('AP027078','AP027131'),'small':('AP027132','AP027133'),'natshort':('short','NZ_CP006932'),'close':('kl','sc'),'far':('ec','yl')}[case]
    get=lambda name:(F if name in AA else Q)/(name+'.faa')
    return get(q+('odd' if odd else '')),get(db)
split={'LOSAT_X_BPQBLOCK':'10000','LOSAT_X_BPLKPAHEAD':'1','LOSAT_X_BPLK16':'1'}
def settings(mode):
    d={}
    for token in mode.split('+'):
        if token in ('dev','off','ncbi','pilot'):continue
        if token=='ga':d['LOSAT_X_DEADLINE']='ga'
        elif token in ('D','DPA'):d['LOSAT_X_DEADLINE']='d'
        elif token not in ('PA','split'):
            for k in token:d['LOSAT_X_'+dict(A='KPREF',B='KLOG',C='KMEM',W='KWINDOW')[k]]='1'
        if token in ('DPA','PA','split'):d.update(split)
        if token=='split':d['LOSAT_X_BPLKPAHEAD']='0'
    return d
def go(a,w,o):
    env={k:v for k,v in os.environ.items() if not k.startswith('LOSAT_') and k not in ('BATCH_SIZE','CHUNK_SIZE','OVERLAP_CHUNK_SIZE','MALLOC_ARENA_MAX')}
    env.update(LC_ALL='C',BLAST_USAGE_REPORT='false',NCBI_DONT_USE_NCBIRC='1',NCBI_DONT_USE_LOCAL_CONFIG='1')
    q,db=paths(a.case,a.odd,w)
    meta=dict(vars(a),cpu=next(l.split(':',1)[1].strip() for l in Path('/proc/cpuinfo').read_text().splitlines() if l.startswith('model name')),affinity=sorted(os.sched_getaffinity(0)),kernel=platform.release(),python=platform.python_version(),ncbi=sp.check_output(['blastp','-version'],env=env).decode(),options={m:settings(m) for m in a.modes},binary={f.name:h(f.read_bytes()) for f in (ROOT/'bin').iterdir() if f.name in ('dev','trial','meter','diag','pilot')})
    assert '2.17.0+' in meta['ncbi']
    if a.case in ('real','short','main'):
        meta['stats']=[{'file':p.name,'sha256':h(p.read_bytes()),'n':p.read_bytes().count(b'>')} for p in (q,db)]
    else:
        x,y=proteomes.read(q),proteomes.read(db)
        meta.update(stats=[x[3],y[3]],pairs=proteomes.pair(a.case,x,y))
        del x,y
    sp.run(['makeblastdb','-dbtype','prot','-in',str(db),'-out','db','-blastdb_version','4'],cwd=w,env=env,check=True,stdout=(o/'make.log').open('wb'))
    std=['-task',a.task,'-db','db','-query',str(q),'-outfmt','6','-num_threads',str(a.threads),'-out','result']
    meta['args']=std
    (o/'run.json').write_text(json.dumps(meta,indent=2))
    print('Ready',a.case,a.task,meta['cpu'],meta['affinity'],flush=True)
    file=w/'result'
    writer=None
    f=(o/'trials.csv').open('w',buffering=1)
    ref=dev=None
    def one(m,rep,order,diag=''):
        nonlocal ref,dev,writer
        exe='dev' if m in ('dev','PA','split') else ('pilot' if m.startswith('pilot') else 'trial')
        if diag=='probe':exe='diag'
        cmd=([shutil.which('blastp')] if m=='ncbi' else [str(ROOT/'bin'/exe),'blastp'])+std
        file.unlink(missing_ok=True)
        e={**env,**settings(m)}
        if diag:
            e['LOSAT_TIMING']='1'
            if diag=='probe':e['TRACE_MEM']=str(o/(m+'.trace'))
        start=time.time_ns()
        r=sp.run([str(ROOT/'bin/meter'),*cmd],env=e,cwd=w,capture_output=True)
        report=file.read_bytes() if file.exists() else b''
        t=tuple([report,r.stdout,r.stderr,r.returncode])
        if m=='ncbi':ref=t
        if m=='dev' and dev is None:dev=t
        if diag:
            (o/(m+'.'+diag)).write_bytes(r.stderr)
            if not r.returncode and dev and report==dev[0]:return
            raise RuntimeError((m,'diagnostic difference',r.stderr[-800:]))
        raw=(w/'meter.txt').read_text().split()
        values=dict(zip('wall rss anon hwm n maxgap user system inblock outblock minflt majflt'.split(),map(float,raw)))
        values['cpu']=values['user']+values['system']
        n=report.count(b'\n')
        ok=dev is None or dev==t
        nc=ref is None or ref==t
        exact=ref is None or ref[0]==report
        if rep==0 and m in ('ncbi','dev'):
            (o/(m+'.stderr')).write_bytes(r.stderr)
            if n<=200000:
                import gzip
                (o/(m+'.tsv.gz')).write_bytes(gzip.compress(report,compresslevel=1))
        if not ok or not nc:
            base=dev if not ok else ref
            diff=next(((i,l[:400],v[:400]) for i,(l,v) in enumerate(zip(base[0].splitlines(),report.splitlines()),1) if l!=v),None)
            (o/(m+'.diff')).write_text(str((diff,len(base[0]),len(report),r.stderr[:1000],r.returncode)))
        row=dict(stage=a.stage,case=a.case,odd=int(a.odd),task=a.task,threads=a.threads,rep=rep,order=order,mode=m,exe='ncbi' if m=='ncbi' else exe,start_ns=start,**values,rows=n,bytes=len(report),sha=h(report),stdout=h(r.stdout),stderr=h(r.stderr),rc=r.returncode,dev_ok=ok if dev else '',ncbi_ok=nc if ref else '',ncbi_file=exact if ref else '',run=env.get('GITHUB_RUN_ID','local'))
        if not writer:writer=csv.DictWriter(f,fieldnames=row);writer.writeheader()
        writer.writerow(row)
        print(rep,m,values['wall'],values['rss'],values['anon'],n,ok,nc,flush=True)
        if r.returncode or not file.exists():raise RuntimeError((m,r.returncode,r.stderr[:600]))
        if not ok:raise RuntimeError((m,'new difference'))
        if rep==0 and a.case=='real':
            ties={x[1]:x[-1] for x in reversed([l.split(b'\t') for l in report.splitlines() if l.startswith(b'q1\t')]) if x[1] in (b's1',b's2823')}
            assert len(ties)==2 and len(set(ties.values()))==1
    assert a.modes[0]=='dev'
    if a.saved_reference:
        import gzip
        assert a.case in ('close','far') and a.threads==4
        name=q.stem+'-'+a.task
        location=ROOT/'oracle'
        def load(suffix):return (location/(name+'.'+suffix)).read_bytes()
        report=gzip.decompress(load('tsv.gz'))
        expected=next(l.split()[0] for l in (ROOT/'logs/ref').read_text().splitlines() if l.endswith('oracle/'+name+'.tsv') and len(l.split()[0])==64)
        assert h(report)==expected
        ref=(report,load('stdout'),load('stderr'),0)
        (o/'ncbi.tsv.gz').write_bytes(load('tsv.gz'))
        (o/'ncbi.stderr').write_bytes(ref[2])
    elif not a.no_ref:one('ncbi',0,-1)
    rng=random.Random(261226)
    for i in range(a.reps+1):
        if i==0:order=a.modes
        elif i%2:
            order=a.modes.copy();rng.shuffle(order)
        else:order=order[::-1]
        for k,mode in enumerate(order):one(mode,i,k)
    f.close()
    for m in a.timing:one(m,-1,0,'time')
    for m in a.probe:one(m,-2,0,'probe')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('case');p.add_argument('task');p.add_argument('modes',nargs='+')
    p.add_argument('-n','--reps',type=int,default=5);p.add_argument('-t','--threads',type=int,default=4)
    p.add_argument('--odd',action='store_true');p.add_argument('--no-ref',action='store_true')
    p.add_argument('--saved-reference',action='store_true')
    p.add_argument('--stage',default='final');p.add_argument('--out',default='out')
    p.add_argument('--timing',nargs='*',default=[]);p.add_argument('--probe',nargs='*',default=[])
    a=p.parse_args();o=Path(a.out).resolve();o.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory(prefix='redo-') as w:go(a,Path(w),o)
