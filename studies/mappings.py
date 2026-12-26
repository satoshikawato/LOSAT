"""Diagnose RssFile differences; intentionally not used for benchmark timing."""
from matrix import *
import collections,csv
def account(text,exe):
    m=collections.Counter()
    for line in text.splitlines():
        if re.match(r'^[a-f0-9]+-[a-f0-9]+ ',line):
            path=line.split(None,5)
            name=path[-1] if len(path)>5 else ''
            label='binary' if name.endswith('/'+exe) else 'db' if '/data/repeat1.' in name else 'libs' if '.so' in name else 'other'
        elif line.startswith('Rss:'):
            size=int(line.split()[1])
            m[label]+=size
            m['total']+=size
        elif line.startswith('Anonymous:'):
            size=int(line.split()[1])
            m['anon']+=size;m[label]-=size
    return m
p=Path('evidence/mappings');p.mkdir(parents=True,exist_ok=True)
q=getq('near',32,300);db=getdb('repeat',1)
for i in range(3):
    modes=['dev','off','force']
    for v in modes[i:]+modes[:i]:
        exe='bin/dev' if v=='dev' else 'bin/trial'
        cmd=[exe,'blastp','-query',str(q),'-db',str(db),'-num_threads','4','-outfmt','6']
        env=dict(os.environ,LOSAT_TWO_HIT=v if v!='dev' else 'off')
        f=p/'tmp'
        rows=[]
        with f.open('wb') as dst,sp.Popen(cmd,env=env,stdout=dst,stderr=sp.PIPE) as proc:
            while proc.poll()==None:
                try:
                    m=account(Path(f'/proc/{proc.pid}/smaps').read_text(),exe)
                    if m['binary'] and m['total']:rows.append(m)
                except (FileNotFoundError,ProcessLookupError):break
                time.sleep(.015)
            assert proc.returncode==0
        if not rows:continue
        r=max(rows,key=lambda a:a['total'])
        row=dict(rep=i,mode=v,samples=len(rows),sha=sha(f),**{k:r[k] for k in ['total','binary','libs','db','other','anon']})
        f.unlink()
        with (p/'breakdown_kib.csv').open('a') as out:
            w=csv.DictWriter(out,row.keys())
            if out.tell()==0:w.writeheader()
            w.writerow(row)
        print(row,flush=True)
