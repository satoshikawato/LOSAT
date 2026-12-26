"""Measure trial's two implementations against the ordinary path of that same binary."""
from matrix import *
from bench import monitor,check
import tempfile,csv
exe='bin/trial'
job=sys.argv[1] if len(sys.argv)>1 else 'ab'
out=Path('evidence')/job
out.mkdir(exist_ok=True,parents=True)
def run(p,n=32,k=1,reps=3,modes=('off','v1','force','auto'),l=300,kind='repeat',t=4,g=0):
    q=getq(p,n,l,g)
    db=getdb(kind,k)
    name=(p+('g'+str(g) if p in I.ORIGINAL else ''))+f'_{n}_{l}_{kind}{k}_t{t}'
    cmd=[exe,'blastp','-query',str(q),'-db',str(db),'-num_threads',str(t),'-outfmt','6']
    with tempfile.TemporaryDirectory() as folder:
        ref=None
        for j in range(reps+1):
            order=j%len(modes)
            for pos,m in enumerate(modes[order:]+modes[:order]):
                env=dict(os.environ,LOSAT_TWO_HIT=m if m!='v1' else 'force')
                if m=='v1':env['LOSAT_TH_V1']='1'
                filepath=Path(folder)/'out'
                with filepath.open('wb') as stdout, (Path(folder)/'err').open('wb') as stderr:
                    a=time.perf_counter_ns()
                    z=monitor(cmd,stdout,stderr,env,None)
                    wall=time.perf_counter_ns()-a
                e=(Path(folder)/'err').read_text();assert z['rc']==0,e
                c=check(filepath,ref)
                if ref==None:
                    ref=Path(folder)/'ref';filepath.rename(ref);c['match']='ref'
                row=dict(name=name,query=q.name,db=db.name,n=n,aa=l*n,threads=t,fmt='6',mode=m,rep=j,order=pos,limit_mib='',procs=1,wall_ns=wall,qps=round(n*1e9/wall,5),query_sha256=sha(q),th='|'.join(e.splitlines()),extra='',env='{}',**z,**c)
                with (out/'trials.csv').open('a') as f:
                    w=csv.DictWriter(f,row.keys())
                    if f.tell()==0:w.writeheader()
                    w.writerow(row)
                print(name,j,m,round(wall/1e9,3),round(z['cpu_us']/1e6,3),z['hwm_kib'],z['anon_kib'],c['match'],flush=True)
                assert c['match']!=0
if job=='ab':
    for p in ['near','p01','ultra','diverse','p05','p10','sample','dup']:run(p,reps=5)
elif job=='absmall':
    for p in ['near','ultra','dup','p01','diverse','p05','p10','sample']:run(p,reps=5,modes=('off','v1','force'))
elif job=='abdb':
    for k in [1,2,4,12,80]:run('near',k=k,reps=3 if k<80 else 1,modes=('off','force'))
elif job=='ablen':
    for n,l in [(1,300),(4,300),(8,300),(16,300),(32,300),(64,300),(128,300),(1024,300),(32,30),(32,100),(32,900),(4096,30)]:
        run('near',n=n,l=l,reps=3 if n<=128 else 1,modes=('off','force'))
