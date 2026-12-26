"""Measure aligned blocks directly on the unmodified binary, without CLI restarts."""
from matrix import *
import bench
monitor=bench.monitor
dev=str(Path('bin/dev').resolve())
def install(cmd,out,err,env,group):
    m=active.pop(0)
    env=env.copy()
    if m.startswith('dev'):
        cmd=[dev,*cmd[1:]]
    if '_' in m:
        env.update(BATCH_SIZE='9600',LOSAT_X_BPQBLOCK=str(int(m.split('_')[1])*300))
    env['LOSAT_TWO_HIT']='force' if m.startswith('force') else 'off'
    return monitor(cmd,out,err,env,group)
bench.monitor=install
job=sys.argv[1] if len(sys.argv)>1 else 'confirm'
b=Study('bin/dev','bin/trial',out='evidence/'+job)
for n,k,reps in ([(1024,1,5)] if job=='confirm' else [(128,12,3)]):
    db=getdb('repeat',k)
    modes=['dev','dev_32','force_32','dev_64']
    active=[]
    for rep in range(0,reps+1):
        rot=rep%len(modes)
        active.extend(modes[rot:]+modes[:rot])
    res=b.run(f'near_{n}_300_repeat{k}_t4',getq('near',n,300),db,4,reps,modes,('6',),(),True,None,None,db_fasta=db.with_suffix('.faa'))
    assert not active and all(r['rc']==0 and r['match']!=0 for r in res)
