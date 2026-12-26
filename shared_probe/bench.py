"""Run from repository root on Linux. Use one worker per machine."""
from pathlib import Path
from collections import Counter
from itertools import zip_longest
from tempfile import TemporaryDirectory
import argparse, hashlib, json, os, platform, re, select, shutil, signal
import subprocess as sp
import time
from data import Dataset

EXT = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore score nident positive gaps qlen slen qseq sseq"
FIELDS = ("case mode rep order fmt wall_ns hwm_kib maxrss_kib anon_kib file_kib "
          "samples rchar read_bytes minor major rc lines bytes sha256 same procs").split()
DEFAULT = ["dev","off","force","auto"]
CLOCK = time.monotonic_ns

def log(k,v):
    print(k, json.dumps(v,separators=(',',':')),flush=True)

def digest(buf):
    return hashlib.sha256(buf).hexdigest()

def logslice(x):
    return x[:550].decode("utf-8","replace") if x is not None else None

def sudo(*a,**kw):
    return sp.run(["sudo","-n",*a],check=True,stdout=sp.DEVNULL,**kw)

def limited(mib):
    p=Path('/sys/fs/cgroup') / f'losat-share-{os.getpid()}'
    sudo('mkdir',str(p))
    try:
        for key,v in [('memory.max',mib*1048576),('memory.swap.max',0)]:
            sudo('tee',str(p/key),input=str(v).encode())
        assert (p/'memory.swap.max').read_text().strip()=='0'
        return p
    except Exception:
        sudo("rmdir",str(p))
        raise

def run(cmd,env,out,err,cg=None):
    if cg:
        cmd=['/bin/sh','-c','kill -STOP $$; exec "$@"','probe',*cmd]
    t=CLOCK()
    child=sp.Popen(cmd,stdout=out,stderr=err,env=env)
    pid=child.pid
    if cg:
        os.waitpid(pid,os.WUNTRACED)
        try:
            sudo('tee',str(cg/'cgroup.procs'),input=str(pid).encode())
        except Exception:
            child.kill()
            child.wait()
            raise
        os.kill(pid,signal.SIGCONT)
        t=CLOCK()
    hwm=aa=ff=n=0
    st=Path(f"/proc/{pid}/status")
    fd=os.pidfd_open(pid)
    try:
        io_file=Path(f"/proc/{pid}/io").open()
    except OSError:
        io_file=None
    try:
        while True:
            rows=st.read_bytes()
            n+=1
            vals=dict(re.findall(rb'^(VmHWM|RssAnon|RssFile):\s+(\d+)', rows, re.M))
            hwm=max(hwm,int(vals.get(b'VmHWM',0)))
            aa=max(aa,int(vals.get(b'RssAnon',0)))
            ff=max(ff,int(vals.get(b'RssFile',0)))
            if select.select([fd],[],[],.001)[0]:
                break
        elapsed=CLOCK()-t
        try:
            io=dict(i.split(': ') for i in io_file.read().splitlines()) if io_file else {}
        except OSError:
            io={}
    finally:
        if io_file: io_file.close()
        os.close(fd)
        _,status,ru=os.wait4(pid,0)
        child.returncode=os.waitstatus_to_exitcode(status)
    return [elapsed,hwm,ru.ru_maxrss,aa,ff,n,int(io.get('rchar',-1)),int(io.get('read_bytes',-1)),
            ru.ru_minflt,ru.ru_majflt,child.returncode]

def compare(a,b):
    for i,(x,y) in enumerate(zip_longest(a.splitlines(True),b.splitlines(True)),1):
        if x!=y:
            return [i,logslice(x),logslice(y)]

def traces(err):
    return b''.join(x for x in err.splitlines(True) if x.startswith(b'TRACE '))

def stats(err):
    keys=Counter()
    for line in err.splitlines():
        if line.startswith((b'[TIMING] x_bpdiag:',b'[TIMING] x_bpmasked:')):
            for k,v in re.findall(rb'(\w+)=(\d+)',line):
                keys['simd_'+k.decode()]+=int(v)
            m=re.search(rb'mode=([a-z0-9-]+)',line)
            if m: keys['simd_mode_'+m[1].decode()]+=1
        if line.startswith(b'STAT '):
            for k,v in re.findall(rb'(\w+)=(-?\d+)',line):
                keys[k.decode()]+=int(v)
        for k,v,calls in re.findall(rb'\[TIMING\] blastp_(\w+): ([0-9.]+)s(?: \(calls=(\d+)\))?',line):
            key="tim_"+k.decode()
            keys[key+"_ns"]+=round(float(v)*1e9)
            if calls: keys[key+"_calls"]+=int(calls)
    return keys

def cases(s):
    def c(p,n=32,d=1,l=300,t=4,kind='real',g=0,args='',limit=0,r=5):
        return dict(panel=p,n=n,copies=d,length=l,threads=t,kind=kind,group=g,
                    args=args,mib=limit,reps=r)
    pair=['near','diverse']
    if s in ('panels','pilot'):
        for g in range(4 if s=='panels' else 1):
            for p in ['p01','p05','p10','sample']:
                yield c(p,g=g)
        if s=='pilot':
            yield c('p01',128,r=2)
    elif s=='test':
        for p in ['boundary','near','diverse','dupe','indel','ambig','low','mask','lengths']:
            edge=p=='boundary'
            yield c(p,l=60 if edge else 100,t=1,kind='boundary' if edge else 'tiny',
                    args='-seg yes -lcase_masking' if p=='mask' else '')
        for n in [31,32,33,63,64,65]:
            yield c('near',n,kind='tiny')
        for a in ['-window_size 20','-threshold 12','-matrix BLOSUM50 -gapopen 13 -gapextend 2','-task blastp-fast']:
            yield c('near',kind='tiny',args=a)
        for p in ['p01','sample','near','diverse']:
            yield c(p)
        for n in [128,170,171,1024]:
            yield c('near',n,kind='tiny')
        for n in [1,31,32,33,64,65]:
            yield c('boundary',n,l=60,t=1,kind='boundary')
        yield c('near',args='-window_size 0',kind='tiny')
        yield c('near',args='-word_size 2',kind='tiny')
    elif s=='scale':
        for n,d in [(32,1),(128,1),(16,1),(64,1),(1,1),(4,1),(8,1),
                    (32,2),(32,4),(32,8),(32,12),(256,1),(512,1),(32,80),(1024,1)]:
            for p in pair:
                yield c(p,n,d,r=2 if n*d>=1024 else 5)
    elif s=='double':
        for n,d in [(16,1),(32,1),(64,1),(128,1),(256,1),(512,1),(1024,1),(32,2),(32,4),(32,8),(32,12),(32,80)]:
            for p in pair:
                yield c(p,n,d,r=5)
    elif s=='extra':
        for p in ['real','mixed','indel','dupe']:
            yield c(p)
        for k,d in [('shuffle',12),('extra',1)]:
            for p in pair:
                yield c(p,kind=k,d=d,r=3)
        for l in [30,100,900]:
            for p in pair:
                yield c(p,l=l,r=3)
        for t in [1,16]:
            if len(os.sched_getaffinity(0))>=t:
                for p in pair:
                    yield c(p,t=t,r=3)
        for p in pair:
            yield c(p,4096,l=30,r=1)
        yield c('family',5)
        yield c('globin',32,l=100,kind='globin')
        yield c('globin',16,l=141,kind='globin')
    elif s in ['large','giant']:
        for n,d in ([(128,12),(128,80),(1024,12)] if s=='large' else [(1024,80)]):
            for p in pair:
                yield c(p,n,d,r=1)
    elif s in ['held','longcheck']:
        for g,l in [(0,900),(17,300),(17,450),(17,600),(17,900),(29,300),(29,450),(29,600),(29,900)]:
            yield c('near',g=g,l=l)
        for g in (17,29):
            yield c('diverse',g=g,l=900)
    elif s=='bound':
        for n,d in [(128,1),(128,12),(1024,1),(1024,12),(1024,80)]:
            for p in pair:
                yield c(p,n,d,r=5 if n*d<=1536 else 0)
    elif s=='limits':
        for p in pair:
            for m in [128,64,32,16]:
                yield c(p,128,limit=m,r=0)
    else:
        raise ValueError(s)

def measure(opts,ds,tmp,i,case):
    p,n,l,d=case['panel'],case['n'],case['length'],case['copies']
    cid=f'{opts.suite}-{i}'
    q=ds.query(p,n,l,case['group'])
    db=ds.db(case['kind'],d)
    sf=q.read_bytes().split(b'>')[1:]
    assert len(sf)==n, (q,n,len(sf))
    pieces=[]
    for j in range(0,n,32):
        chunk=tmp/f'{j}.faa'
        chunk.write_bytes(b''.join(b'>'+record for record in sf[j:j+32]))
        pieces.append(chunk)
    test=opts.suite in ('test','longcheck')
    heavy=opts.suite in ('large','giant','limits')
    if opts.suite=='bound' and d*n>1536: heavy=True
    modes=DEFAULT.copy()
    if n>32 and not test and not case['mib']:
        modes+=['split']
    if (test or case['mib']) and shutil.which('blastp'):
        modes+=['ncbi']
    if opts.modes:
        modes=opts.modes.split(',')
    reps=opts.reps if opts.reps is not None else case['reps']
    if test: reps=0
    log('CASE',dict(case,case=cid,sha=digest(q.read_bytes()),modes=modes,reps=reps))
    refs={}
    prev=None
    for fmt in (['6','ext'] if test else ['6']):
        for rep in range(reps+1):
            shift=rep%len(modes)
            schedule=modes[shift:]+modes[:shift]
            for order,mode in enumerate(schedule):
                argv=['blastp'] if mode=='ncbi' else ['./devbin' if mode in ('dev','split','b32','b64') else './newbin','blastp']
                env=dict(os.environ,LOSAT_SHARE=mode if mode in ('force','auto') else 'off')
                if mode=='guard':
                    argv[0]='./guardbin'
                    env['LOSAT_SHARE']='auto'
                if mode in ('b32','b64','u32','u64'):
                    # At length 300 a batch of 9600 letters is exactly 32 records.
                    # Keep the native CLI and one process with multiple engine blocks.
                    env.update(BATCH_SIZE='9600',LOSAT_X_BPQBLOCK=str(300*int(mode[1:])),
                               LOSAT_SHARE='auto' if mode[0]=='u' else 'off')
                env.pop('LOSAT_PROBE',None)
                env.pop('LOSAT_TIMING',None)
                if rep==0 and fmt=='6' and not heavy:
                    env['LOSAT_TIMING']='1'
                trace=test and p=='boundary' and fmt=='6' and mode in ('off','force','auto')
                if trace:
                    env['LOSAT_PROBE']='trace'
                elif rep==0 and fmt=='6' and not heavy and mode in ('off','force','auto','u32','u64','guard'):
                    env['LOSAT_PROBE']='1'
                qs=pieces if mode=='split' else [q]
                totals=[0]*11
                with (tmp/'out').open('w+b') as out, (tmp/'err').open('w+b') as err:
                    for path in qs:
                        cmd=argv+['-query',str(path),'-db',str(db),'-num_threads',str(case['threads']),
                                  '-outfmt','6' if fmt=='6' else EXT]+case['args'].split()
                        cg=limited(case['mib']) if case['mib'] else None
                        try:
                            metrics=run(cmd,env,out,err,cg)
                            if cg:
                                peak=(cg/'memory.peak')
                                log('LIMIT',[cid,mode,int(peak.read_text()) if peak.exists() else None,
                                             (cg/'memory.events').read_text().strip(),metrics[-1]])
                        finally:
                            if cg:
                                sudo('rmdir',str(cg))
                        for j,v in enumerate(metrics):
                            if j in [6,7] and (v<0 or totals[j]<0):
                                totals[j]=-1
                            else:
                                totals[j]=max(totals[j],v) if j in [1,2,3,4] else totals[j]+v
                        if totals[-1]:
                            break
                    out.seek(0)
                    err.seek(0)
                    buf=out.read()
                    diag=err.read()
                rc=totals[-1]
                if mode=='dev' and not rc:
                    refs.setdefault(fmt,buf)
                same=int(buf==refs[fmt]) if fmt in refs and not rc else None
                log('ROW',[cid,mode,rep,order,fmt,*totals,buf.count(b'\n'),len(buf),digest(buf),same,len(qs)])
                if rc:
                    log('FAIL',[cid,mode,rc,logslice(diag[-550:])])
                if 'LOSAT_TIMING' in env and mode!='ncbi':
                    log('PROBE',[cid,mode,stats(diag)])
                if trace:
                    data=traces(diag)
                    diff=compare(prev,data) if prev is not None else None
                    if opts.trace_dir:
                        Path(opts.trace_dir).mkdir(exist_ok=True,parents=True)
                        (Path(opts.trace_dir)/(cid+'-'+mode+'.trace')).write_bytes(data)
                    log('TRACECHK',[cid,mode,data.count(b'\n'),digest(data),diff])
                    if mode=='off': prev=data
                if same==0:
                    diff=compare(refs[fmt],buf)
                    log('DIFF',[cid,mode,fmt,*diff])
                    for line in diff[1:]:
                        if line:
                            qid=line.split('\t')[0]
                            ex=next((r for r in sf if r.split()[0]==qid.encode()),None)
                            if ex:
                                log('REPRO',[cid,mode,fmt,'>'+ex.decode().strip()])
                                if test and mode!='split':
                                    single=tmp/'single.faa'
                                    single.write_bytes(b'>'+ex)
                                    answers=[]
                                    for prefix in (['./devbin','blastp'],argv):
                                        args=prefix+['-query',str(single),'-db',str(db),'-num_threads',
                                                     str(case['threads']),'-outfmt','6' if fmt=='6' else EXT]
                                        check=sp.run(args+case['args'].split(),env=env,capture_output=True)
                                        if check.returncode:
                                            break
                                        answers.append(check.stdout)
                                    if len(answers)==2:
                                        log('SINGLE',[cid,mode,fmt,qid,*map(digest,answers),
                                                      compare(*answers)])
                                break

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--trace-dir')
    ap.add_argument('--suite',default='pilot')
    ap.add_argument('--shard',type=int,default=0)
    ap.add_argument('--shards',type=int,default=1)
    ap.add_argument('--reps',type=int)
    ap.add_argument('--modes')
    ap.add_argument('--budget',type=int,default=0)
    ap.add_argument('--only',help='case numbers, comma-separated')
    opts=ap.parse_args()
    os.environ['BLAST_USAGE_REPORT']='false'
    start=CLOCK()
    log('INFO',dict(options=vars(opts),runner=platform.platform(),python=platform.python_version(),
        cpu=next((line.split(':',1)[1].strip() for line in Path('/proc/cpuinfo').read_text().splitlines() if line.startswith('model name')),platform.machine()+' '+platform.processor()),
        cpus=sorted(os.sched_getaffinity(0)),builds={bin:digest(Path(bin).read_bytes()) for bin in ['devbin','newbin']+(['guardbin'] if Path('guardbin').is_file() else [])},
        commit=os.getenv('GITHUB_SHA'),run=os.getenv('GITHUB_RUN_ID'),arena=os.getenv('MALLOC_ARENA_MAX'),
        ncbi=sp.check_output(['blastp','-version'],text=True).strip() if shutil.which('blastp') else None,
        ext=EXT,fields=FIELDS))
    selected=[(i,k) for i,k in enumerate(cases(opts.suite)) if i%opts.shards==opts.shard and
              (not opts.only or str(i) in opts.only.split(','))]
    with TemporaryDirectory() as w:
        tmp=Path(w)
        ds=Dataset(tmp/'inputs')
        for i,c in selected:
            if opts.budget and CLOCK()-start>=opts.budget*10**9:
                log('SKIP',[i,'budget'])
                continue
            try:
                measure(opts,ds,tmp,i,c)
            except (OSError,sp.CalledProcessError) as e:
                if c['panel']=='globin' and isinstance(e,OSError):
                    log('SKIP',[i,str(e)])
                    continue
                if opts.suite=='limits':
                    log('SKIP',[i,str(e)])
                    break
                raise
    log('END',[opts.suite,opts.shard,CLOCK()-start])

if __name__=='__main__':
    main()
