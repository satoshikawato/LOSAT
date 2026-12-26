import os,sys,subprocess as sp,hashlib,json,statistics,time,re
from pathlib import Path
import inputs as I
from bench import Study,EXT
base=Path('data');base.mkdir(exist_ok=True)
def sha(p):
    with Path(p).open('rb') as f:
        return hashlib.sha256(f.read()).hexdigest()
def getdb(kind,k):
    p=base/(kind+str(k))
    fa=p.with_suffix('.faa')
    info=p.with_suffix('.json')
    if not info.exists():
        n,aa=I.write(fa,I.db(kind,k),'s')
        cmd=['makeblastdb','-in',str(fa),'-dbtype','prot','-blastdb_version','4','-out',str(p)]
        t=time.perf_counter()
        text=sp.check_output(cmd,text=True)
        sec=time.perf_counter()-t
        meta=dict(n=n,aa=aa,cmd=cmd,sha256=sha(fa),output=text,seconds=sec,version=sp.check_output(['makeblastdb','-version'],text=True))
        info.write_text(json.dumps(meta,indent=2))
        print('DB',p,n,aa,sec,flush=True)
    return p
def getq(panel,n=32,length=300,group=0):
    q=base/f'{panel}g{group}_{n}_{length}.faa'
    if not q.exists():
        seqs=I.queries(panel,n,length,group)
        nq,aa=I.write(q,seqs)
        part=[seqs[i:i+32] for i in range(0,len(seqs),32)]
        # Skip redundant large sums for the timing inputs; computed offline.
        meta=dict(panel=panel,group=group,n=nq,aa=aa,length=length,unique=len(set(seqs)),sha256=sha(q))
        if panel.startswith('real'):
            by_seq={s:name for name,s in I.real_pairs(length)}
            meta['ids']=[by_seq[s] for s in seqs]
        q.with_suffix('.json').write_text(json.dumps(meta,indent=2))
    return q
def trace(panel,n,length,kind,extra,group=0):
    out=Path('evidence/trace');out.mkdir(parents=True,exist_ok=True)
    name=f'{panel}_{n}_{length}'
    cmd=['bin/trial','blastp','-query',str(getq(panel,n,length,group)),'-db',str(getdb(kind,1)),'-num_threads','1','-outfmt',EXT,*extra]
    for mode in ['off','force','auto']:
        env=dict(os.environ,LOSAT_TWO_HIT=mode,LOSAT_TH_TRACE='1')
        job=sp.run(cmd,env=env,check=True,capture_output=True)
        lines=[x for x in job.stderr.splitlines() if x.startswith((b'THC ',b'THB ',b'THE ',b'THD '))]
        if mode=='off': ref=lines
        ix=next((i for i,(x,y) in enumerate(zip(ref,lines)) if x!=y),None)
        if ix is None and len(ref)!=len(lines): ix=min(len(lines),len(ref))
        payload=b'\n'.join(lines)+b'\n'
        if mode=='off' or ix!=None:
            import gzip
            (out/(name+'_'+mode+'.txt.gz')).write_bytes(gzip.compress(payload))
        info=dict(name=name,mode=mode,cmd=cmd,th=[x.decode() for x in job.stderr.splitlines() if x.startswith(b'TH ')],
                  sha=hashlib.sha256(payload).hexdigest(),result=hashlib.sha256(job.stdout).hexdigest(),first=ix,
                  **{m:sum(x.startswith(m.encode()) for x in lines) for m in ('THC','THB','THE','THD')})
        (out/(name+'_'+mode+'.json')).write_text(json.dumps(info,indent=2));print('TRACE',info,flush=True)
def cases(job):
    b=Study("bin/dev","bin/trial",out="evidence/"+job)
    def run(p='near',n=32,k=1,l=300,t=4,kind='repeat',g=0,reps=5,modes=None,extra=(),env=None,fmt=('6',),warm=True,limit=None,suffix=''):
        db=getdb(kind,k);q=getq(p,n,l,g)
        if modes==None:modes=['dev','off','force','auto']+(['split32'] if n>32 else [])
        name=(p+('g'+str(g) if p in I.ORIGINAL or g else ''))+f'_{n}_{l}_{kind}{k}_t{t}'+suffix
        rows=b.run(name,q,db,t,reps,modes,fmt,extra,warm,limit,env,db_fasta=db.with_suffix('.faa'))
        if any(r['rc'] for r in rows): raise RuntimeError(name)
    if job=='checks':
        for n in (31,32,33,63,64,65):
            run(n=n,l=100,reps=0,fmt=('6','ext'),modes=['dev','off','force','auto','split32','ncbi'])
        for p,l,kind,opt in [('edge',64,'edge',('-seg','no','-comp_based_stats','0')),('edge',64,'edge',()),
                ('dup',300,'repeat',()),('low',100,'repeat',('-seg','yes')),('masked',100,'repeat',('-lcase_masking',)),
                ('ambig',100,'repeat',()),('indel',300,'repeat',()),('lengths',100,'repeat',()),
                ('near',300,'repeat',()),('diverse',300,'repeat',()),('real',300,'repeat',()),('ultra',300,'repeat',()),
                ('near',100,'repeat',('-threshold','12')),('near',100,'repeat',('-window_size','0')),
                ('near',100,'repeat',('-word_size','2')),('near',100,'repeat',('-matrix','BLOSUM50'))]:
            run(p,l=l,t=1,kind=kind,reps=0,fmt=('6','ext'),extra=opt,modes=['dev','off','force','auto','ncbi'],suffix=('_'+opt[0][1:] if opt else ''))
        trace('edge',32,64,'edge',['-seg','no','-comp_based_stats','0'])
        for p,n,l in [('near',33,100),('near',65,30),('diverse',32,300),('ultra',32,300)]:
            trace(p,n,l,'edge',[])
        run(n=128,reps=0,limit=64)
    elif job=='pilot':
        for p in ('p01','sample','p05','p10'):
            run(p,reps=2,env={'LOSAT_TH_V1':'1'},modes=['dev','force'])
    elif job=='retest':
        for p in ('p01','sample','p05','p10'):
            run(p,reps=2,modes=['dev','force'])
    elif job=='historical':
        for g in range(4):
            for p in ('p01','p05','p10','sample'):
                run(p,g=g,reps=5)
    elif job=='diag':
        for p,n,k in [('p01',32,1),('p05',32,1),('p10',32,1),('sample',32,1),('near',32,1),('diverse',32,1),('near',128,1),('near',1024,1),('near',32,12),('near',32,80)]:
            run(p,n,k,reps=0,modes=['dev','off','force','auto'],env={'LOSAT_TIMING':'1','LOSAT_TH_STATS':'1'})
    elif job=='main':
        for p in ['near','diverse']:
            for n in [32,128,1024]:run(p,n)
    elif job=='dbl':
        for n in (4,8,16,64,256,512):run(n=n,reps=3,modes=['dev','force'])
        for k in (2,4,6,24):run(k=k,reps=3,modes=['dev','force'])
    elif job=='variants':
        for p in ['real','real_unsorted','mixed','sorted','family','near05','near10','ultra','dup','indel']:
            run(p,128 if p not in ['near05','near10','ultra','dup','indel'] else 32,reps=3)
        for l,n,t in [(30,1,1),(30,32,4),(30,1024,4),(30,4096,4),(100,128,4),(900,32,4),(300,32,1),(300,128,1)]:
            run(n=n,l=l,t=t,reps=3)
        for kind,k in [('extra',1),('shuffle',12)]:
            run(kind=kind,k=k,reps=3)
    elif job.startswith('scale'):
        _,p,n,k,reps=job.split('-')
        run(p,int(n),int(k),reps=int(reps),warm=int(reps)>1)
    else:raise ValueError(job)
if __name__=='__main__':
    for job in sys.argv[1:]:
        if job=='prepare':
            for kind,k in [('repeat',1),('edge',1),('extra',1),('repeat',12),('repeat',80),('repeat',2),('repeat',4),('repeat',6),('repeat',24),('shuffle',12)]:
                getdb(kind,k)
        else:cases(job)
