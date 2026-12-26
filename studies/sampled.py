"""Additional RSS time series, separate from the speed runs."""
from matrix import *
import csv,gzip,select
from bench import STAT
home=Path('evidence/time_series')
home.mkdir(exist_ok=True,parents=True)
for n,k in [(32,1),(128,1),(32,12)]:
    q=getq('near',n,300)
    db=getdb('repeat',k)
    for mode in ['off','force','auto']:
        flags=dict(os.environ,LOSAT_TWO_HIT=mode)
        cmd=['bin/trial','blastp','-query',str(q),'-db',str(db),'-num_threads','4','-outfmt','6']
        target=home/f'q{n}_db{k}_{mode}.csv.gz'
        output=home/'tmp'
        log=[]
        with output.open('wb') as dst:
            t=time.perf_counter_ns()
            with sp.Popen(cmd,stdout=dst,stderr=sp.PIPE,env=flags) as proc:
                fd=os.pidfd_open(proc.pid)
                path=Path(f'/proc/{proc.pid}/status')
                while True:
                    try:
                        vals=dict(STAT.findall(path.read_bytes()))
                        if len(vals)==3:log.append([(time.perf_counter_ns()-t)/1e6]+[int(vals[key]) for key in (b'VmHWM',b'RssAnon',b'RssFile')])
                    except (FileNotFoundError,ProcessLookupError):break
                    if select.select([fd],[],[],.001)[0]:break
                os.close(fd);err=proc.stderr.read(); assert proc.wait()==0
        b=output.read_bytes()
        if mode=='off':ref=b
        assert ref==b
        output.unlink()
        with gzip.open(target,'wt') as f:
            w=csv.writer(f);w.writerow(['ms','VmHWM_kib','RssAnon_kib','RssFile_kib']);w.writerows(log)
        gaps=sorted(y[0]-x[0] for x,y in zip(log,log[1:]))
        item=dict(log=target.name,cmd=cmd,th=err.decode(),sha=hashlib.sha256(b).hexdigest(),samples=len(log),median_ms=statistics.median(gaps),p95_ms=gaps[int(.95*len(gaps))],max_ms=gaps[-1],hwm=max(x[1] for x in log),anon=max(x[2] for x in log),file=max(x[3] for x in log))
        with (home/'index.jsonl').open('a') as f:f.write(json.dumps(item)+'\n')
        print(item['log'],item['samples'],item['median_ms'],item['p95_ms'],flush=True)
