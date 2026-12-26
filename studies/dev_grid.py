"""A paired local series on identical release profiles, with per-run byte checks."""
from matrix import *
dev=os.environ.get('DEV','bin/dev')
job=sys.argv[1]
out='evidence/'+job
b=Study(dev,'bin/trial',out=out)
Path(out,'build.json').write_text(json.dumps({dev:sha(dev),'bin/trial':sha('bin/trial')}))
def study(p,n=32,k=1,reps=5,t=4,l=300,m=None,w=True,fmt=('6',),g=0,env=None):
    db=getdb('repeat',k);q=getq(p,n,l,g)
    if m is None:m=['dev','off','force','auto']+(['split32'] if n>32 else [])
    name=(p+('g'+str(g) if p in I.ORIGINAL or g else ''))+f'_{n}_{l}_repeat{k}_t{t}'
    rows=b.run(name,q,db,t,reps,m,fmt,(),w,None,env,db_fasta=db.with_suffix('.faa'))
    assert all(not r['rc'] for r in rows)
if job=='devmain':
    for p in ['near','diverse']:
        study(p)
    study('near',128)
    study('near',1024,reps=1,w=False)
    study('diverse',128,reps=3)
    study('diverse',1024,reps=1,w=False)
elif job=='devdb':
    for k in [1,2,4,12,80]:
        study('near',k=k,reps=5 if k<80 else 3)
    for k in [1,12,80]:
        study('diverse',k=k,reps=3 if k<=12 else 1,w=k<=12)
elif job=='devhist':
    for p in ['p01','p05','p10','sample','ultra','dup']:
        study(p)
elif job=='devn':
    for n in (4,8,16,32,64,128,256,512,1024):
        study('near',n,reps=5 if n<=128 else 3,m=['dev','force'])
elif job=='devcheck':
    for p in ['p01','p05','p10','sample','ultra','dup','near','diverse','real','real_unsorted','mixed','sorted','family']:
        study(p,128 if p in ['real','real_unsorted','mixed','sorted','family'] else 32,reps=0,fmt=('6','ext'))
elif job=='devvariants':
    for n,l,t in [(1,30,1),(32,30,4),(128,100,4),(32,900,4),(4096,30,4),(32,300,1),(32,300,16)]:
        study('near',n,t=t,l=l,reps=3 if n<=128 else 1,w=n<=128)
elif job=='devtile':
    for n in (128,1024):
        for target in (None,9600,19200,38400):
            study('near',n,reps=3 if n==128 else 1,w=n==128,m=['dev','force'],env={} if target==None else {'LOSAT_X_BPQBLOCK':str(target)})
