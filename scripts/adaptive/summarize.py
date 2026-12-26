"""Recompute request quantiles, median/range, Pareto and joint thresholds."""
from pathlib import Path
from collections import defaultdict
import csv,gzip,math,statistics,sys

def save(path,rows):
    with path.open('w',newline='') as f:
        keys=list(dict.fromkeys(k for r in rows for k in r))
        if keys:
            w=csv.DictWriter(f,keys)
            w.writeheader()
            w.writerows(rows)

def read(p):
    with (gzip.open(p,'rt') if p.name.endswith('.gz') else p.open()) as f:
        yield from csv.DictReader(f)

def extract(root):
    rows=[]
    groups=[]
    for p in sorted(root.glob('*/trials.csv')):
        for r in read(p):
            d=p.parent/(r["label"]+"_"+r["rep"])
            if (d/"latency.csv.gz").exists():
                lat=list(read(d/"latency.csv.gz"))
                assert len(lat)==int(r['queries'])
                for key in ('latency_ns','block_ns','after_accept_ns'):
                    scores=sorted([int(x[key]) if key!="after_accept_ns" else max(0,int(x["return_ns"])-int(x["accepted_ns"])) for x in lat])
                    for pct in (50,95,99,100):
                        r[key+"_p"+str(pct)]=scores[math.ceil(len(lat)*pct/100)-1]
            if (d/"groups.csv.gz").exists():
                detail=list(read(d/"groups.csv.gz"))
                if detail:
                    assert sum(int(x['n']) for x in detail)==int(r['queries'])
                    assert len(detail)==int(r['groups'])
                    assert all(int(x['n'])<=int(r['max_queries']) and int(x['aa'])<=int(r['max_residues']) for x in detail)
                    for x in detail:groups.append(dict(scenario=r['scenario'],label=r['label'],rep=r['rep'],**x))
            if int(r['budget_mib']):
                for k in ('rss_kib','sampled_anon_kib','peak_heap'):
                    r['over_'+k]=max(0,int(r[k])-int(r['budget_mib'])*(1048576 if k=='peak_heap' else 1024))
            rows.append(r)
    return rows,groups

def collapse(rows):
    out={}
    by=defaultdict(list)
    for r in rows:
        by[r['scenario'],r['label']].append(r)
    for (s,l),trials in by.items():
        if sorted(int(t['rep']) for t in trials)!=[0,1,2,3]:
            continue
        r={k:trials[0][k] for k in ('scenario','label','mode','threads','clock','queries','aa','oids','letters','budget_mib','reference','wait_ms','max_queries','max_residues')}
        r['consistent']=all(t['matches']=='True' for t in trials)
        for k in trials[0]:
            if k in r or k=='rep':continue
            try:v=[float(t[k]) for t in trials if int(t['rep'])>0]
            except (KeyError,ValueError):continue
            r[k],r[k+'_min'],r[k+'_max']=statistics.median(v),min(v),max(v)
        out[s,l]=r
    for (s,l),r in out.items():
        comp=[x for (a,b),x in out.items() if a==s and b!='ncbi' and x['consistent']]
        keys=('wall_ns','rss_kib','sampled_anon_kib')
        if l=='ncbi' or not r['consistent']:continue
        r['pareto']=not any(all(x[k]<=r[k] for k in keys) and any(x[k]<r[k] for k in keys) for x in comp)
        batch=out.get((s,'batch'))
        if batch and batch['consistent']:
            for k in keys+('total_ns','real_ns','peak_heap','sampled_file_kib','passes'):
                if k in r and batch.get(k):r[k+'_pct']=100*(r[k]/batch[k]-1)
            r['separated']=all(r[k+'_max']<batch[k+'_min'] for k in keys)
    return list(out.values())

def frontier(summary):
    for limit in (0,1,3,5,10):
        for name,allowed in [('ABC',list('ABC')),('fixed',['q32','q128','q512']),('S',['S'])]:
            best=[r for r in summary if r['label'] in allowed and r.get('wall_ns_pct',999)<=limit and r.get('rss_kib_pct',0)<0 and r.get('sampled_anon_kib_pct',0)<0]
            for k in ('rss_kib_pct','sampled_anon_kib_pct'):
                row=min(best,key=lambda x:x[k],default={})
                yield dict(family=name,limit_pct=limit,criterion=k,eligible=len(best),**{t:row.get(t) for t in ('scenario','label','wall_ns_pct','rss_kib_pct','sampled_anon_kib_pct','separated')})

if __name__=='__main__':
    root=Path(sys.argv[1])
    dst=Path(sys.argv[2])
    dst.mkdir(exist_ok=True,parents=True)
    rows,groups=extract(root)
    summary=collapse(rows)
    save(dst/'trials.csv',rows)
    save(dst/'summary.csv',summary)
    save(dst/'groups.csv',groups)
    save(dst/'frontier.csv',list(frontier(summary)))
    print(len(rows),'runs',len(summary),'complete groups',len(groups),'adaptive batches')
