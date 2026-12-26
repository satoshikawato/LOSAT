"""Independent fixed panel series for selector acceptance. No adaptive thresholds."""
from within import *
import re
for g in range(4):
    for p,l in [('ultra',100),('near',100),('diverse',100)]:
        # The per-group labels must be distinct.
        q=getq(p,32,l,g)
        db=getdb('repeat',1)
        name=f'{p}g{g}_32_{l}_repeat1_t1'
        th=[]
        cmd=[exe,'blastp','-query',str(q),'-db',str(db),'-num_threads','1','-outfmt','6']
        modes=('off','force','auto')
        with tempfile.TemporaryDirectory() as folder:
            ref=None
            for j in range(6):
                order=j%len(modes)
                for pos,m in enumerate(modes[order:]+modes[:order]):
                    env=dict(os.environ,LOSAT_TWO_HIT=m)
                    filepath=Path(folder)/'out'
                    with filepath.open('wb') as stdout, (Path(folder)/'err').open('wb') as stderr:
                        a=time.perf_counter_ns()
                        z=monitor(cmd,stdout,stderr,env,None)
                        wall=time.perf_counter_ns()-a
                    e=(Path(folder)/'err').read_text();assert z['rc']==0,e
                    c=check(filepath,ref)
                    if ref==None:
                        ref=Path(folder)/'ref';filepath.rename(ref);c['match']='ref'
                    row=dict(name=name,query=q.name,db=db.name,n=32,aa=l*32,threads=1,fmt='6',mode=m,rep=j,order=pos,limit_mib='',procs=1,wall_ns=wall,qps=round(32*1e9/wall,5),query_sha256=sha(q),th='|'.join(e.splitlines()),extra='',env='{}',**z,**c)
                    with (out/'trials.csv').open('a') as f:
                        w=csv.DictWriter(f,row.keys())
                        if f.tell()==0:w.writeheader()
                        w.writerow(row)
                    if m=='auto' and j==0:print(name,row['th'],flush=True)
                    assert c['match']!=0
