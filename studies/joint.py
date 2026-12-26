"""Same-runner simultaneous growth, with an unmodified one-process block control."""
import os
from pathlib import Path
from matrix import Study,getdb,getq
import bench

# Dispatch before process creation, retaining a common byte oracle across modes.
# split32 still invokes the original dev once per part in order.
monitor=bench.monitor
def launch(cmd,out,err,env,group):
    flags=env.copy()
    if isinstance(cmd[0],Dispatch):cmd=[os.fspath(cmd[0]),*cmd[1:]]
    path=Path(cmd[0]).name
    if path in ('dev_32','force_32'):
        flags.update(BATCH_SIZE='9600',LOSAT_X_BPQBLOCK='9600')
        flags['LOSAT_TWO_HIT']='force' if path=='force_32' else 'off'
        cmd=['bin/trial' if path=='force_32' else 'bin/dev',*cmd[1:]]
    return monitor(cmd,out,err,flags,group)
bench.monitor=launch
class Dispatch:
    # Study chooses the trial binary before setting the mode flag.
    # Pass the case's active mode via the ordering of the cyclic schedule.
    def __init__(self,modes,reps):
        self.plan=[]
        for rep in range(reps+1):
            rot=rep%len(modes)
            self.plan.extend(m for m in modes[rot:]+modes[:rot] if m not in ('dev','split32'))
    def __fspath__(self):
        m=self.plan.pop(0)
        return 'bin/trial' if m=='force' else 'bin/'+m

b=Study('bin/dev','bin/trial',out='evidence/joint')
for n,k,reps in [(16,1,5),(32,2,5),(64,4,5),(128,8,5),(128,12,5),(256,16,3),(1024,1,5)]:
    db=getdb('repeat',k)
    modes=['dev','force','dev_32','force_32','split32']
    b.trial=Dispatch(modes,reps)
    results=b.run(f'near_{n}_300_repeat{k}_t4',getq('near',n,300),db,4,reps,modes,
                  ('6',),(),True,None,None,db_fasta=db.with_suffix('.faa'))
    assert not b.trial.plan
    for r in results:
        assert not r['rc'] and r['match'] in ('ref',1)
        if r['mode']=='force_32':
            assert r['th'].count('shared n=')==(n+31)//32
        if r['mode']=='dev_32':assert r['procs']==1 and not r['th']
