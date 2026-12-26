#!/usr/bin/env python3
"""Run a dedicated diagnostic binary, saving absolute epoch_ns and /proc memory samples.
python3 profile.py path/prefix executable blastp -db DB -query Q -outfmt 6 -num_threads 4
Use one prefix per process. Pass -out explicitly, if desired.
"""
from pathlib import Path
import sys,os,csv,time,subprocess,re,hashlib,json
prefix=Path(sys.argv[1]); cmd=sys.argv[2:]
prefix.parent.mkdir(exist_ok=True,parents=True)
def out(s):return Path(str(prefix)+'.'+s)
if '-out' not in cmd: cmd+=['-out',str(out('tsv'))]
env=dict(os.environ,LOSAT_TIMING='1',LOSAT_X_STATS='1')
lst=[]
pattern=re.compile(rb'^(VmRSS|RssAnon|VmHWM):\s+(\d+)',re.M)
with open(out('stderr'),'wb') as ef, open(out('stdout'),'wb') as of:
    start=time.monotonic_ns()
    p=subprocess.Popen(cmd,env=env,stdout=of,stderr=ef)
    status=Path('/proc')/str(p.pid)/'status'
    while True:
        try:
            item=dict(pattern.findall(status.read_bytes()))
            sample=time.time_ns()
            if b'VmRSS' in item:
                fields=status.with_name('stat').read_bytes().rsplit(b') ',1)[-1].split()
                cpu=(int(fields[11])+int(fields[12]))/os.sysconf('SC_CLK_TCK')
                lst.append((sample,int(item[b'VmRSS']),int(item.get(b'RssAnon',0)),int(item.get(b'VmHWM',0)),cpu))
        except (FileNotFoundError,ProcessLookupError):pass
        pid,rc,ru=os.wait4(p.pid,os.WNOHANG)
        if pid:break
        time.sleep(.001)
    end=time.monotonic_ns()
    p.returncode=os.waitstatus_to_exitcode(rc)
with out('mem.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['epoch_ns','rss_kib','anon_kib','hwm_kib','cpu_s']);w.writerows(lst)
def sha(f):
    with open(f,'rb') as s:
        h=hashlib.sha256()
        while b:=s.read(1<<20):h.update(b)
        return h.hexdigest()
target=Path(cmd[cmd.index('-out')+1])
row=dict(argv=cmd,env={k:v for k,v in env.items() if k.startswith('LOSAT_') and not any(x in k for x in ['SECRET','TOKEN','KEY','PASS','AUTH'])},rc=p.returncode,elapsed_s=(end-start)/1e9,utime_s=ru.ru_utime,stime_s=ru.ru_stime,peak_kib=ru.ru_maxrss,maxgap_ms=max(((x[0]-y[0])/1e6 for x,y in zip(lst[1:],lst)),default=0),sha256=sha(target) if target.is_file() else None)
out('json').write_text(json.dumps(row,indent=2)+'\n')
print(prefix,row['elapsed_s'],row['rc'],row['sha256'])
sys.exit(p.returncode)
