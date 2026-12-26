from matrix import Study,getdb,getq
import sys,os
task=sys.argv[1]
b=Study('bin/dev','bin/trial',out='evidence/'+task)
def case(p='near',n=32,k=1,t=4,l=300,reps=5,modes=['dev','off','force','auto','split32'],limit=None,warm=True,env=None):
    db=getdb("repeat",k)
    name=f'{p}_{n}_{l}_repeat{k}_t{t}'
    rows=b.run(name,getq(p,n,l),db,t,reps,modes,('6',),(),warm,limit,env,db_fasta=db.with_suffix('.faa'))
    if limit is None and any(r['rc'] for r in rows):raise RuntimeError(name)
if task=='ram':
    for m in [256,128,64,48,32]:
        case(n=1024,k=1,l=100,reps=0,limit=m)
    for m in [128,64,32]:
        case(n=128,k=12,reps=0,limit=m)
elif task=='qseries':
    for p in ['near','diverse']:
        for n in [32,64,128,256,512,1024]:
            case(p,n,1,reps=5 if n in (32,128,1024) else 3)
elif task=='minor':
    for n,l in [(32,300),(128,300),(1024,30)]:
        for t in (1,4,16):
            case(n=n,l=l,t=t,reps=3)
elif task.startswith('grid'):
    _,panel,n,k,reps=task.split('-')
    case(panel,int(n),int(k),reps=int(reps),warm=int(reps)>1)
elif task=='quick':
    for k in (1,2,4,12):
        case(k=k,reps=5,modes=['dev','off','force','auto'])
    for n in (128,1024):
        case(n=n,reps=5)
else:raise ValueError(task)
