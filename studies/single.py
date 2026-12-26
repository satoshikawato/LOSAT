import sys,os
from matrix import Study,getq,getdb,trace
job=sys.argv[1]
b=Study("bin/dev","bin/trial",out="evidence/"+job)
def run(p='near',n=32,k=1,l=300,kind='repeat',g=0,reps=5,modes=None,extra=(),env=None,fmt=('6',),warm=True,suffix=''):
    db=getdb(kind,k);q=getq(p,n,l,g)
    if modes==None:modes=['dev','off','force','auto']+(['split32'] if n>32 else [])
    name=(p+('g'+str(g) if p in ['p01','p05','p10','sample'] or g else ''))+f'_{n}_{l}_{kind}{k}_t1'+suffix
    rows=b.run(name,q,db,1,reps,modes,fmt,extra,warm,None,env,db_fasta=db.with_suffix('.faa'))
    if any(r['rc'] for r in rows): raise RuntimeError(name)
d=['dev','force']
if job=='smoke':
    for n in (31,32,33,63,64,65):run(n=n,l=100,reps=0,fmt=('6','ext'),modes=['dev','off','force','auto','split32','ncbi'])
    for p,l,kind,opt in [('edge',64,'edge',('-seg','no','-comp_based_stats','0')),('edge',64,'edge',()),
        ('dup',300,'repeat',()),('low',100,'repeat',('-seg','yes')),('masked',100,'repeat',('-lcase_masking',)),
        ('ambig',100,'repeat',()),('indel',300,'repeat',()),('lengths',100,'repeat',()),
        ('near',300,'repeat',()),('diverse',300,'repeat',()),('real',300,'repeat',()),('ultra',300,'repeat',()),
        ('near',100,'repeat',('-threshold','12')),('near',100,'repeat',('-window_size','0')),
        ('near',100,'repeat',('-word_size','2')),('near',100,'repeat',('-matrix','BLOSUM50'))]:
        run(p,l=l,kind=kind,reps=0,fmt=('6','ext'),extra=opt,modes=['dev','off','force','auto','ncbi'],suffix=('_'+opt[0][1:] if opt else ''))
    trace('edge',32,64,'edge',['-seg','no','-comp_based_stats','0'])
    for p,n,l in [('near',33,100),('near',65,30),('diverse',32,300),('ultra',32,300)]:
        trace(p,n,l,'edge',[])
elif job=='pairs':
    for g in range(4):
        for p in ('p01','p05','p10','sample'):run(p,g=g)
elif job=='replicate':
    for p in ('p01','p05','p10','sample','near','diverse','ultra','dup'):
        run(p,modes=d,env={'LOSAT_TH_V1':'1'})
        run(p,modes=d)
elif job in ('near','diverse'):
    for n in (32,128,1024,4,8,16,64,256,512):
        run(job,n,reps=5 if n in (32,128,1024) else 3,modes=None if n in (32,128,1024) else d)
elif job=='variants':
    for p in ['real','real_unsorted','mixed','sorted','family','near05','near10','ultra','dup','indel']:
        run(p,128 if p not in ['near05','near10','ultra','dup','indel'] else 32,reps=3)
    for l,n in [(30,1),(30,32),(30,1024),(30,4096),(100,128),(900,32)]:
        run(n=n,l=l,reps=3)
    for kind,k in [('extra',1),('shuffle',12)]: run(kind=kind,k=k,reps=3)
elif job in ('dbnear','dbdiverse'):
    for k in (1,2,4,12,80,6,24):
        run(job[2:],k=k,reps=5 if k in (1,12,80) else 3,modes=None if k in (1,12,80) else d)
elif job=='bigend':
    for n,k,r in [(128,1,3),(128,12,5),(128,80,1),(1024,12,1)]:
        run(n=n,k=k,reps=r,warm=r>1)
elif job=='diag':
    for p,n,k in [('p01',32,1),('p05',32,1),('p10',32,1),('sample',32,1),('near',32,1),('diverse',32,1),('near',128,1),('near',1024,1),('near',32,12),('near',32,80)]:
        run(p,n,k,reps=0,modes=['dev','off','force','auto'],env={'LOSAT_TIMING':'1','LOSAT_TH_STATS':'1'})
