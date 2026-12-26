"""Same-trial-binary measurements. Explicitly label the reference path as off."""
from matrix import *
job=sys.argv[1]
class Local(Study):
    def emit(self,row):
        if row['mode']=='dev':row['mode']='off'
        if row['mode']=='split32':row['mode']='split32_trial_off'
        super().emit(row)
b=Local('bin/trial','bin/trial',out='evidence/'+job)
def run(p,n=32,k=1,reps=5,modes=['dev','force','auto'],t=4,l=300,env=None,kind='repeat',warm=True,g=0):
    db=getdb(kind,k);q=getq(p,n,l,g)
    name=(p+('g'+str(g) if p in I.ORIGINAL or g else ''))+f'_{n}_{l}_{kind}{k}_t{t}'
    rows=b.run(name,q,db,t,reps,modes,('6',),(),warm,None,env,db_fasta=db.with_suffix('.faa'))
    assert all(not r['rc'] for r in rows)
if job=='dbsteps':
    for k in [1,2,4,12,80]:run('near',k=k,reps=5 if k<=12 else 3)
elif job=='splitoff':
    for n,k in [(32,1),(128,1),(1024,1),(128,12)]:
        run('near',n,k,reps=3 if n==128 and k==1 else 1,warm=n==128 and k==1,modes=['dev','force','auto','split32'])
elif job=='v1test':
    for p in ['p01','p05','p10','sample']:
        for g in range(1,4):run(p,g=g,reps=1,warm=False)
elif job=='xlarge':
    for n,k in [(128,80),(1024,12),(1024,80)]:
        run('near',n,k,reps=1,warm=False,modes=['dev','force'])
elif job=='medium':
    for p in ['diverse','near']:
        for n,k in [(128,1),(1024,1),(128,12)]:
            run(p,n,k,reps=1,warm=False,modes=['dev','force','auto'])
elif job=='dbcontrol':
    for k in [1,2,4,12,80]:run('diverse',k=k,reps=5 if k<=4 else 1,warm=k<=4)
elif job=='smallv2':
    for n in [128,1024]:
        for target in [None,9600,19200,38400]:
            run('near',n,reps=3 if n<1024 else 1,warm=n<1024,modes=['dev','force'],env={'LOSAT_X_BPQBLOCK':str(target)} if target else None)
