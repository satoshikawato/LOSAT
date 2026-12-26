"""Retain the original 157 tests, add representable dbsize and dense-output cases."""
import parity as p
from pathlib import Path
import os
old=p.cases
def cases(root, env):
    for db,t,name,data,fmt,opt,io,batch,block in old(root,env):
        if name in ('natural_long_tail','later_overflow'):
            yield db,t,name+'_within_i64',data,fmt,('-dbsize',str((2**63-1)//6000)),io,batch,block
        elif name in ('natural','natural_warn','natural_invalid','natural_dup','count_640','natural_write_full'):
            yield db,t,name,data,fmt,opt,io,batch,block
    seq=b'IEKFEASVKAAIGYDIPKQGNKFLSYIAQNTPARHMLKSTNVEQTHGTLWPADLSEREWF'
    Path(root/'tie.fa').write_bytes(b''.join(b'>u%d\n%s\n'%(i,seq) for i in range(48)))
    for parsed in (0,1):
        db='dense'+str(parsed)
        p.subprocess.run(['makeblastdb','-in','tie.fa','-dbtype','prot','-blastdb_version','4','-out',db]+(['-parse_seqids'] if parsed else []),cwd=root,check=True,capture_output=True)
        for nt in (1,4):
            rows=b''.join(b'>r%d\n%s\n'%(i,seq) for i in range(2200))
            for fmt in ('6','7'):
                yield db,nt,'high',rows,fmt,(),'new',None,None
                yield db,nt,'high_late',rows+b'>tail\n123456789\n',fmt,(),'existing',None,None
p.cases=cases
run=p.run
def invoke(root,env,case,k):
    # The adaptive flag is passed only to B/D.
    return run(root,dict(env,LOSAT_BPS_ADAPT='1') if k in ('B','D') else env,case,k)
p.run=invoke
p.main()
