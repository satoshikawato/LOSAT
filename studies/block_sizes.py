"""Control for number of DB passes, same single CLI process, aligned 32- or 64-query blocks."""
import bench
from matrix import getdb,getq
import sys,os
monitor=bench.monitor
# Bind flags separately for each measured mode; share only dev's reference stdout.
def run(cmd,out,err,env,group):
    env=env.copy()
    if cmd[0].endswith('/trial'):
        name=active.pop(0)
        env['LOSAT_TWO_HIT']=name.split('_')[0]
        if '_' in name:
            env.update(BATCH_SIZE='9600',LOSAT_X_BPQBLOCK=str(int(name.split('_')[1])*300))
    return monitor(cmd,out,err,env,group)
bench.monitor=run
for n,reps in [(128,5),(1024,1)]:
    db=getdb('repeat',1)
    q=getq('near',n,300)
    b=bench.Study('bin/dev','bin/trial','evidence/aligned')
    modes=['dev','off','force','off_32','force_32','off_64','force_64'] if n==128 else ['dev','off_32','force_32','off_64','force_64']
    active=[]
    for rep in range(0 if n==128 else 1,reps+1):
        rot=(rep if n==128 else rep-1)%len(modes)
        active.extend(x for x in modes[rot:]+modes[:rot] if x!='dev')
    res=b.run(f'near_{n}_300_repeat1_t4',q,db,4,reps,modes,('6',),(),n==128,None,None,db_fasta=db.with_suffix('.faa'))
    assert not active and all(r['rc']==0 and r['match']!=0 for r in res)
