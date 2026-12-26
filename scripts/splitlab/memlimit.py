"""Only a delegated, private cgroup, no changes to existing groups or swap."""
from common import *
def run():
    v2=Path("/sys/fs/cgroup/cgroup.controllers")
    if not v2.exists():return 'no v2 controller mount'
    if 'memory' not in v2.read_text().split():return 'memory unavailable'
    if not os.access(v2.parent,os.W_OK):return 'no delegated writable subtree'
    child=v2.parent/('splitbench-'+str(os.getpid()))
    try:child.mkdir()
    except OSError as e:return 'cannot create delegated subgroup '+str(e.errno)
    try:
        if not (child/'memory.swap.max').exists(): return 'no independent memory.swap.max'
        with tempfile.TemporaryDirectory() as d:
            db,q,info=prepare('compare',Path(d),1,4)
            for mb in (64,96,128,192,256):
                for k in 'ABCD':
                    (child/'memory.max').write_text(str(mb*1024**2))
                    (child/'memory.swap.max').write_text('0')
                    assert int((child/'memory.swap.max').read_text())==0
                    def enter():
                        (child/'cgroup.procs').write_text(str(os.getpid()))
                    r=subprocess.run(['bin/'+k,'blastp','-db',db,'-query',q,'-num_threads','4','-outfmt','6'],capture_output=True,preexec_fn=enter)
                    with Path('results/cgroup.jsonl').open('a') as out:
                        print(json.dumps(dict(cap_mib=mb,key=k,rc=r.returncode,sha=hashlib.sha256(r.stdout).hexdigest(),events=(child/'memory.events').read_text())),file=out)
        return 'completed'
    finally:child.rmdir()
Path('results/cgroup.txt').write_text(run()+'\n')
