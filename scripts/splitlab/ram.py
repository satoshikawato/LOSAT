"""Isolated cgroup v2 systemd services on a disposable Actions runner only."""
from pathlib import Path
import subprocess as sp,os,sys,json,hashlib,tempfile
def child():
    cg=Path('/sys/fs/cgroup') / next(x.split('::',1)[1].lstrip('/') for x in Path('/proc/self/cgroup').read_text().splitlines() if x.startswith('0::'))
    assert int((cg/'memory.max').read_text())==int(sys.argv[2])*1024**2
    assert int((cg/'memory.swap.max').read_text())==0
    print('CAP_VERIFIED',flush=True)
    os.execv(sys.argv[3],sys.argv[3:])
def main():
    from common import prepare
    if not Path('/sys/fs/cgroup/cgroup.controllers').exists():return 'cgroup v2 unavailable'
    if not Path('/run/systemd/system').is_dir():return 'no systemd user services'
    with tempfile.TemporaryDirectory(dir='.') as d:
        db,q,info=prepare('compare',Path(d).resolve(),True,4)
        argv=['-query',str(q),'-db',str(db),'-num_threads','4','-outfmt','6']
        oracle=sp.check_output(['blastp',*argv])
        repeat='RAM_RECHECK' in os.environ
        base=list('NABCDE' if Path('bin/E').exists() else 'NABCD')
        orders=[['C','C10','E','C20','N'],['N','C20','E','C10','C'],['C10','N','C','E','C20']] if repeat else [base]
        for m in ([48,64] if repeat else [256,128,96,64,48]):
          for rep,order in enumerate(orders,1):
            for label in order:
                switch=['--setenv=LOSAT_X_BPQBLOCK='+label[1:]+'000'] if len(label)>1 else []
                program=[os.environ['NCBI_REF']] if label=='N' else [str(Path('bin',label[0]).resolve()),'blastp']
                out=q.parent/'res'
                out.unlink(missing_ok=True)
                args=['sudo','-n','systemd-run','--quiet','--wait','--pipe','--collect',
                      '--uid='+str(os.getuid()),'--gid='+str(os.getgid()),
                      '-p','MemoryMax='+str(m)+'M','-p','MemorySwapMax=0','-p','RuntimeMaxSec=110',
                      '--setenv=BLAST_USAGE_REPORT=false','--setenv=NCBI_DONT_USE_NCBIRC=1',
                      '--setenv=NCBI_DONT_USE_LOCAL_CONFIG=1','--setenv=MALLOC_ARENA_MAX=2',
                      '--setenv=RUST_MIN_STACK=8388608',*switch,sys.executable,str(Path(__file__).resolve()),
                      'child',str(m),*program,*argv,'-out',str(out)]
                p=sp.run(args,capture_output=True,timeout=140)
                if not p.stdout.startswith(b'CAP_VERIFIED'):
                    return 'cap verification failed '+repr(p.stderr[:220])
                row={'rep':rep,'mib':m,'lane':label,'rc':p.returncode,'match':out.exists() and out.read_bytes()==oracle,
                     'stderr':repr(p.stderr[:170]),'db':info['db_fasta_sha'],'q':info['query_sha']}
                print(m,label,p.returncode,row['match'],flush=True)
                with Path('results/ram.jsonl').open('a') as f:print(json.dumps(row),file=f)
    return 'completed'
if len(sys.argv)>1:child()
else:Path('results/ram.txt').write_text(main()+'\n')
