"""One-runner check with the same binary set, independent of the locked comparisons."""
import os,sys,subprocess as sp,ctypes,gc
from pathlib import Path
import controlbench as b
def setup(name):
    b.case=name
    b.out=Path('out')/name
    b.wd=Path('work')/name
    for p in (b.out,b.wd):p.mkdir(exist_ok=True,parents=True)
    b.env()
    path=Path('/sys/fs/cgroup')/Path(Path('/proc/self/cgroup').read_text().split('::',1)[1].strip().lstrip('/'))
    with (b.out/'host.txt').open('a') as f:
        for d in (path,*path.parents):
            if not str(d).startswith('/sys/fs/cgroup'):break
            for k in ('cpu.max','memory.max','memory.swap.max','cpuset.cpus.effective'):
                p=d/k
                if p.exists():print(p,p.read_text().strip(),file=f)
    print('SERIES',name,flush=True)
def data(n,q):
    v=b.data(n,q)
    gc.collect()
    ctypes.CDLL(None).malloc_trim(0)
    with (b.out/'host.txt').open('a') as f:
        proc=sp.Popen(['/usr/bin/true'],preexec_fn=lambda:os.sched_setaffinity(0,b.cpus))
        _,status,usage=os.wait4(proc.pid,0)
        proc.returncode=os.waitstatus_to_exitcode(status)
        print('Pre-exec floor control (KiB)',usage.ru_maxrss,file=f)
        print(next(x for x in Path('/proc/self/status').read_text().splitlines() if x.startswith('VmRSS:')),file=f)
    return v
def diag(copies):
    setup('controlScan'+str(copies))
    inp=data(copies,16)
    for rep in range(4):
        modes=['read','word','prelim']
        for k in (modes[::-1] if rep%2 else modes):
            n=8 if k!='prelim' else 4
            r=b.run('diagbin',inp,b.t,{'LOSAT_X_BPQBLOCK':'0','LOSAT_RAM_DIAG':k+':'+str(n)},k,rep,'diag')
            assert len([x for x in r['lines'] if x.startswith('RAMDIAG ')])==n
    if copies==640:b.measure(inp,{'A':b.base,'off':('newbin',{}),'C50':b.cache(50)})
def cli(copies,q):
    setup('control'+str(copies)+'q'+str(q))
    inp=data(copies,q)
    # Test limiting the L3 budget even on a VM exposing the socket's full L3.
    from json import loads
    caches=loads((b.out/'records.jsonl').read_text().splitlines()[0])['cache']
    size=next((int(c['size'][:-1])*1024 for c in caches.values() if c['level']=='3' and c['size'].endswith('K')),33554432)
    opts={'LOSAT_X_BPCACHE':'12','LOSAT_X_BPCACHE_NARROW':'1','LOSAT_X_BPCACHE_L3':str(min(33554432,size))}
    if copies>32:opts['LOSAT_X_BPCACHE_MIN']='20000'
    b.measure(inp,{'A':b.base,'B10':b.fixed(10000),'B20':b.fixed(20000),'cap':('newbin',opts)})
try:
    if sys.argv[1]=='confirm-large':
        cli(80,4096)
    else:
        for n in (12,80,640):diag(n)
        for n,q in ((12,1024),(80,1024),(12,4096)):cli(n,q)
finally:b.pack()
