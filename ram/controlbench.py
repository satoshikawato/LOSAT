"""Isolated Linux CLI measurements. Run from repository root with ram/ on sys.path."""
import os, sys, platform, time, hashlib, ctypes as c, mmap, subprocess as sp, random, statistics, json, shutil, re, collections, math, base64, zlib, io, zipfile
from pathlib import Path as P
import datasets as ds
case=sys.argv[1]
out=P('out')/case
out.mkdir(exist_ok=True,parents=True)
wd=P('work')/case
wd.mkdir(exist_ok=True,parents=True)
cpus=sorted(os.sched_getaffinity(0))[:4]
t=1 if case.endswith('1t') else len(cpus)
def log(kind,**kw):
    with (out/'records.jsonl').open('a') as f: print(json.dumps(dict(kind=kind,case=case,**kw),separators=(',',':')),file=f)
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):h.update(chunk)
    return h.hexdigest()
def env():
    cache={}
    for i in cpus:
        for p in P(f'/sys/devices/system/cpu/cpu{i}/cache').glob('index*'):
            cache[str(p)]={n:(p/n).read_text().strip() for n in ('level','type','size','shared_cpu_list','coherency_line_size')}
    if not any(v['level']=='3' for v in cache.values()):
        os.environ.setdefault('LOSAT_X_BPCACHE_L3','33554432')
        os.environ.setdefault('LOSAT_X_BPCACHE_L2','1048576')
    info=sp.getoutput("""uname -a; head -30 /proc/cpuinfo; lscpu; lscpu -e; free -b; cat /proc/self/cgroup /sys/fs/cgroup/{cpu.max,memory.max,memory.swap.max} /proc/sys/kernel/perf_event_paranoid
perf stat -e cycles,instructions,cache-references,cache-misses,LLC-loads,LLC-load-misses true
./devbin --version; python3 --version""".replace('/sys/fs/cgroup/{cpu.max,memory.max,memory.swap.max}','/sys/fs/cgroup/cpu.max /sys/fs/cgroup/memory.max /sys/fs/cgroup/memory.swap.max'))
    (out/'host.txt').write_text(info)
    log('env',affinity=cpus,threads=t,cache=cache,run=os.getenv('GITHUB_RUN_ID'),commit=os.getenv('GITHUB_SHA'),binaries={p:sha(p) for p in ['devbin','newbin','diagbin'] if P(p).exists()},flags={k:v for k,v in os.environ.items() if k.startswith(('LOSAT_X_','MALLOC_ARENA','CARGO_PROFILE_RELEASE','RUST_MIN_STACK','NCBI_DONT_'))})
    print(info[:1200],flush=True)
def items(f):
    for x in P(f).read_bytes()[1:].split(b'\n>'):yield b''.join(x.splitlines()[1:])
def data(copies,n,mode='short',seed=20261226):
    if mode=='short':
        db,q,d=ds.prepare(P('devbin').resolve(),wd,copies,n,'short')
        fa=db.with_suffix('.faa')
    else:
        gen=random.Random(seed)
        alpha='ARNDCQEGHILKMFPSTWYV'
        weights=[78.05,51.29,44.87,53.64,19.25,42.64,62.95,73.77,21.99,51.42,90.19,57.44,22.43,38.56,52.03,71.20,58.41,13.30,32.16,64.41]
        def seq(n):return ''.join(gen.choices(alpha,weights=weights,k=n)).encode()
        db=wd/('db'+str(copies))
        q=wd/('query'+str(copies)+'.faa')
        fa=db.with_suffix('.faa')
        with fa.open('wb') as f:
            for i in range(copies):f.write(b'>s%d\n%s\n'%(i,seq(gen.randint(50,550))))
        with q.open('wb') as f:
            for i in range(n):f.write(b'>q%d\n%s\n'%(i,seq(60 if mode=='60' else gen.randint(50,550))))
        cmd=['./devbin','makeblastdb','-in',str(fa),'-dbtype','prot','-blastdb_version','4','-out',str(db)]
        a=time.monotonic_ns()
        sp.run(cmd,check=True,stdout=sp.DEVNULL)
        d=dict(workload=mode,seed=seed,weights=weights,alpha=alpha,cmd=cmd,build_ns=time.monotonic_ns()-a,oids=copies,queries=n,aa=sum(map(len,items(fa))),letters=sum(map(len,items(q))),db_sha256=sha(fa),query_sha256=sha(q))
    paths=sorted(db.parent.glob(db.name+'.p*'))
    seen=set()
    for s in items(fa):seen.add(hashlib.sha256(s).digest())
    qs=set(items(q))
    d.update(db_duplicates=d['oids']-len(seen),query_duplicates=n-len(qs),exact_overlap=sum(hashlib.sha256(x).digest() in seen for x in qs),files={p.name:[p.stat().st_size,sha(p)] for p in paths})
    log('input',**d)
    print('INPUT',d['aa'],d['letters'],d['db_sha256'],d['query_sha256'],flush=True)
    return db,q,paths,d
def resident(paths):
    counts=[]
    for p in paths:
        with p.open('rb') as f, mmap.mmap(f.fileno(),0,access=mmap.ACCESS_COPY) as mm:
            n=math.ceil(len(mm)/mmap.PAGESIZE)
            vec=(c.c_ubyte*n)()
            if c.CDLL(None,use_errno=True).mincore(c.c_void_p(c.addressof(c.c_char.from_buffer(mm))),c.c_size_t(len(mm)),vec)!=0: raise OSError(c.get_errno())
            counts.append((sum(i&1 for i in vec),n))
    return sum(i for i,n in counts),sum(n for i,n in counts)
def run(bin,inp,thr,extra,label,rep,kind='trial'):
    db,q,paths,d=inp
    report=wd/'result'
    cmd=['./'+bin,'blastp','-db',str(db),'-query',str(q),'-num_threads',str(thr),'-outfmt','6','-out',str(report)]
    report.unlink(missing_ok=True)
    err=wd/'stderr'
    peak=samples=mx=hwm=0
    args={**os.environ,**extra}
    sp.run(['cat',*paths],stdout=sp.DEVNULL,check=True)
    before,pages=resident(paths)
    def pin():os.sched_setaffinity(0,cpus[:thr])
    with err.open('wb') as ef:
        a=last=time.perf_counter_ns()
        proc=sp.Popen(cmd,env=args,stderr=ef,stdout=sp.DEVNULL,preexec_fn=pin)
        stat=P(f'/proc/{proc.pid}/status')
        try:io_fd=open(f'/proc/{proc.pid}/io')
        except OSError:io_fd=None
        while os.waitid(os.P_PID,proc.pid,os.WEXITED|os.WNOHANG|os.WNOWAIT) is None:
            status=stat.read_bytes()
            high=status.partition(b'\nVmHWM:')[2]
            if high:hwm=max(hwm,int(high.split(None,1)[0]))
            b=status.partition(b'\nRssAnon:')[2]
            if b:
                peak=max(peak,int(b.split(None,1)[0]));samples+=1
                k=time.perf_counter_ns();mx=max(mx,k-last);last=k
            time.sleep(.001)
        ns=time.perf_counter_ns()-a
        io_counts={}
        if io_fd:
            try:io_counts={k:int(v) for k,v in (line.split(':') for line in io_fd.read().splitlines())}
            except OSError:pass
            io_fd.close()
        _,s,r=os.wait4(proc.pid,0);proc.returncode=os.waitstatus_to_exitcode(s)
    after,_=resident(paths)
    h=sha(report) if report.exists() else '-'
    diag=err.read_text(errors='replace')
    ext={}
    if kind!='trial':
        ext['lines']=diag.splitlines()
    row=dict(threads=thr,label=label,rep=rep,cmd=cmd,extra=extra,before=before,pages=pages,after=after,aa=d['aa'],letters=d['letters'],ns=ns,usr=r.ru_utime,sys=r.ru_stime,rss=r.ru_maxrss,vmhwm_kib=hwm,anon=peak,samples=samples,max_gap_ns=mx,minflt=r.ru_minflt,majflt=r.ru_majflt,sha=h,stderr=sha(err),exit=proc.returncode,rows=report.read_bytes().count(b'\n') if report.exists() else 0,**io_counts,**ext)
    log(kind,**row)
    if proc.returncode:raise RuntimeError((cmd,proc.returncode,diag[:2500]))
    return row
def measure(inp,modes,thr=t,reps=3,trace=True):
    rows=collections.defaultdict(list)
    ref=None
    for rep in range(reps+1):
        order=list(modes)
        if rep%2:order.reverse()
        if rep>=3:order=order[len(order)//2:]+order[:len(order)//2]
        for label in order:
            b,extra=modes[label]
            r=run(b,inp,thr,extra,label,rep)
            if ref is None:ref=(r['sha'],r['stderr'])
            if (r['sha'],r['stderr'])!=ref:print('DIFF',case,rep,label,r['sha'],r['stderr'],flush=True)
            if rep:rows[label].append(r)
        print('REP',rep,[(k,round(v[-1]['ns']/1e9,3)) for k,v in rows.items()],flush=True)
    if trace:
        for label,(b,extra) in modes.items():
            r=run('diagbin',inp,thr,{**extra,'LOSAT_X_BPCACHE_LOG':'1','LOSAT_RAM_TRACE':'1','LOSAT_TIMING':'1'},label,-1,'trace')
            if r['sha']!=ref[0]:print('TRACE DIFF',label)
            print('TRACE',label,[l[:500] for l in r['lines'] if l.startswith(('CACHE_BLOCK','RAMTRACE'))][:3],flush=True)
    return rows
base=('devbin',{})
fixed=lambda n:('devbin',{'LOSAT_X_BPQBLOCK':str(n)})
cache=lambda n:('newbin',{'LOSAT_X_BPCACHE':str(n)})
def pack():
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in sorted(P('out').rglob('*')):
            if p.is_file():z.write(p)
    s=base64.b64encode(buf.getvalue()).decode()
    for i in range(0,len(s),3500):print('RAMDATA '+s[i:i+3500])
    print('RAMEND',hashlib.sha256(buf.getvalue()).hexdigest(),flush=True)
def diagnostic():
    copies={'scan12':12,'scan80':80,'scan256':256}[case]
    inp=data(copies,16)
    modes=['read','word','prelim']
    for thr in ([1,t] if copies==12 and t>1 else [t]):
        for rep in range(4):
            for k in (modes if rep%2==0 else modes[::-1]):
                count=8 if k=='prelim' else 16
                row=run('diagbin',inp,thr,{'LOSAT_X_BPQBLOCK':'0','LOSAT_RAM_DIAG':k+':'+str(count)},k,rep,'diag')
                info=[json.loads(x[8:]) for x in row['lines'] if x.startswith('RAMDIAG ')]
                assert len(info)==count and len(set(x['checksum'] for x in info))==1,(len(info),row['lines'][:4])
                print('SCAN',thr,rep,k,[round(x['ns']/1e6,3) for x in info],info[0]['checksum'],flush=True)
    if copies==256:measure(inp,{'A':base,'off':('newbin',{}),'C50':cache(50)},trace=True)
def calib():
    inp=data(600 if case=="calib1t" else 2400,2000,'60',938222)
    modes={'A':base,'off':('newbin',{}),**{'B'+str(k):fixed(k*1000) for k in [0,10,20,40,50,60,80,100]},**{'C'+str(k):cache(k) for k in [25,50,75]}}
    rows=measure(inp,modes)
    med=lambda key,field:statistics.median(r[field] for r in rows[key])
    def choose(choices):
        allowed=[k for k in choices if med(k,'ns')<=med('A','ns')*1.05 and all(r['sha']==rows['A'][0]['sha'] for r in rows[k])]
        return min(allowed,key=lambda k:(med(k,'anon'),med(k,'rss'),med(k,'ns'))) if allowed else min(choices,key=lambda k:med(k,'ns'))
    b=choose([k for k in modes if k.startswith('B')])
    c=choose([k for k in modes if k.startswith('C')])
    print('SELECT',b,c,flush=True)
    P('selection.json').write_text(json.dumps([b,c]))
    # Guard against a width jump and test the measured cost of a plan.
    extra=dict(modes[c][1],LOSAT_X_BPCACHE_NARROW='1')
    control=run('newbin',inp,t,{**extra,'LOSAT_X_BPCACHE_LOG':'1'},'plan',-1,'plan')
    ends=list(dict.fromkeys(re.findall(r'CACHE_BLOCK start=\d+ end=(\d+)', '\n'.join(control['lines']))))
    print('BOUNDARY',ends,flush=True)
    test={'A':base,'selected':modes[b],'original':modes[c],'narrow':('newbin',extra),'force32':('newbin',{**extra,'LOSAT_X_BPLK16':'0'}),'noL3':('newbin',{'LOSAT_X_BPCACHE':'25','LOSAT_X_BPCACHE_L3':'0'})}
    if ends:test['replay']=('newbin',{'LOSAT_X_BPCACHE_ENDS':','.join(ends)})
    measure(inp,test,reps=3)
if __name__=='__main__':
    try:
        env()
        if case.startswith('calib'):calib()
        elif case.startswith('scan'):diagnostic()
        elif case=='compat':
            sp.run(['python3','ram/compat.py'],check=True)
        else:
            from final import evaluate
            evaluate(sys.modules[__name__])
    finally:pack()
