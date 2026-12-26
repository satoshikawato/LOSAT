"""CLI only. Launch from repository root with bin/base and bin/trial."""
import hashlib, json, os, pathlib, subprocess as sp, sys, time, statistics, re
from pathlib import Path
def log(kind, **kw):
    print('TILEJSON '+json.dumps(dict(case=case, kind=kind, **kw),separators=(',',':')),flush=True)
def sha(b):
    return hashlib.sha256(b).hexdigest()
case=sys.argv[1]
# Outer target in amino acids, NCBI batches per inner tile, KiB per DB tile.
cfg={'dev':None, 'off':(0,0,0), 'ctl20':(20000,0,0), 'ctl40':(40000,0,0),
     'ctl50':(50000,0,0), 't20':(20000,1,64), 't40':(40000,2,64),
     't40s':(40000,2,16), 't40w':(40000,2,192), 't60':(60000,3,64),
     't100':(100000,5,64), 't50':(50000,1,64)}
source,naa,nq,length,modes={
 'check':('real',140000,1200,100,['dev','off','t20','t40','t60','t100']),
 'tuning':('real',3000000,1200,100,['dev','off','ctl20','t20','ctl40','t40','t40s','t40w','t60','t100']),
 'protein':('real',12000000,900,256,['dev','t20','t40']),
 'many':('real',8000000,5000,48,['dev','t20','t40']),
 'large':('random',50000000,2400,50,['dev','t40']),
}[case]
sp.run(['gcc','-O2','-Wall','scripts/tile_meter.c','-o','meter'],check=True)
start=time.monotonic()
params=[sys.executable,'scripts/tile_inputs.py','data',source,str(naa),str(nq),str(length)]
info=json.loads(sp.check_output(params))
log('input',**info)
make=['bin/base','makeblastdb','-in','data/db.fa','-dbtype','prot','-out','data/prot']
start=time.monotonic()
sp.run(make,check=True)
log('build',cmd=make,elapsed=time.monotonic()-start,exes={x:sha(Path('bin',x).read_bytes()) for x in ('base','trial')})
def run(mode,rep,threads=4,fmt='6',extra=()):
    env=os.environ.copy()
    for k in list(env):
        if k.startswith('LOSAT_'): del env[k]
    prog='bin/base' if mode=='dev' else 'bin/trial'
    if mode not in ('dev','off'):
        a,b,c=cfg[mode]
        env.update(LOSAT_X_BPQBLOCK=str(a),LOSAT_X_BPLKPAHEAD='0',LOSAT_TILE_BATCHES=str(b),LOSAT_TILE_KIB=str(c))
    if rep==0 and mode!='dev':
        env['LOSAT_TILE_STATS']='1'
    out=Path('data/out')
    out.unlink(missing_ok=True)
    cmd=[prog,'blastp','-db','data/prot','-query','data/q.fa','-num_threads',str(threads),
         '-outfmt',fmt,'-out',str(out),*extra]
    r=sp.run(['./meter',*cmd],env=env,capture_output=True)
    if r.returncode:
        print('FAILED',cmd,mode,r.returncode,r.stderr[-3000:]);raise SystemExit(1)
    data=out.read_bytes()
    parts=[]; err=b''
    for l in r.stderr.splitlines(keepends=True):
        if l.startswith(b'[TILES] '):
            parts.append({k.decode():int(v) for k,v in re.findall(rb'(\w+)=(\d+)',l)})
        else: err+=l
    if rep==0:
        log('trace',mode=mode,fmt=fmt,threads=threads,cmd=cmd,params=cfg[mode],parts=parts)
        if mode.startswith('t') and not any(p.get('parts',0)>=2 for p in parts):
            print('no tile reached',r.stderr[:500]);raise SystemExit(2)
    wall,rss,anon,hwm,n,gap,user,system,inputs=map(float,Path('meter.txt').read_text().split())
    assert n>0 and anon>0 and len(data)>0
    tag=(threads,fmt,tuple(extra))
    ref=refs.setdefault(tag,(data,err,r.stdout))
    same=(data,err,r.stdout)==ref
    log('sample',mode=mode,rep=rep,threads=threads,fmt=fmt,wall=wall,rss=rss,anon=anon,
        hwm=hwm,n=n,maxgap=gap,cpu=user+system,inputs=inputs,rows=data.count(b'\n'),
        size=len(data),sha=sha(data),stderr=sha(err),stdout=sha(r.stdout),ok=same)
    if not same:
        print('mismatch',mode,tag,sha(ref[0]),sha(data),err[:300],ref[1][:300])
        raise SystemExit(3)
    return wall,rss,anon
refs={}
if case=='check':
    for nt,fmt,extra in [(4,'6',()),(1,'7',('-seg','yes','-max_target_seqs','5')),
          (4,'6 qseqid sseqid score evalue bitscore qstart qend sstart send qseq sseq btop',('-comp_based_stats','0',)),
          (4,'0',('-num_descriptions','10','-num_alignments','10'))]:
        for mode in modes:
            run(mode,0,nt,fmt,extra)
else:
    results={m:[] for m in modes}
    for rep in range(4):
        order=modes[rep%len(modes):]+modes[:rep%len(modes)]
        if rep==3: order=order[::-1]
        for m in order:
            v=run(m,rep)
            if rep: results[m].append(v)
    for m,rows in results.items():
        log('summary',mode=m,metrics=[[min(v),statistics.median(v),max(v)] for v in zip(*rows)])
