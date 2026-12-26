from cases import *
from statistics import median,geometric_mean
rows=list(csv.DictReader((O/'trials.csv').open()))
summ=[]
for name in dict.fromkeys(r['case'] for r in rows):
    group={}
    for mode in MODES:
        rr=[r for r in rows if r['case']==name and r['mode']==mode]
        assert sorted(int(r['round']) for r in rr)==[0,1,2,3], (name,mode)
        assert len({r['report_sha256'] for r in rr})==1
        assert all(r['report_sha256']==sha(path(name,'ncbi').read_bytes()) for r in rr)
        group[mode]={}
        for key,scale in [('wall_ns',1e6),('cpu_ns',1e6),('maxrss_kib',1024),('involuntary_switches',1)]:
            v=[int(r[key])/scale for r in rr if r['round']!='0']
            for which,stat in [('med',median),('min',min),('max',max)]:
                unit={'wall_ns':'wall_ms','cpu_ns':'cpu_ms','maxrss_kib':'peak_rss_mib','involuntary_switches':'involuntary_switches'}[key]
                group[mode][unit+'_'+which]=stat(v)
    for mode,r in group.items():
        for ref in ('base','off'):
            for k in ('wall','cpu'):
                r[k+'_speedup_vs_'+ref]=group[ref][k+'_ms_med']/r[k+'_ms_med']
        summ.append({'case':name,'mode':mode,**r})
    print(name,*[f"{m} {r['wall_ms_med']:.1f}ms {r['wall_speedup_vs_base']:.3f}x (CPU {r['cpu_speedup_vs_base']:.3f}x)" for m,r in group.items()])
with (O/'summary.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=summ[0].keys()); w.writeheader();w.writerows(summ)
for mode in MODES:
    print(mode,{(metric,ref):round(geometric_mean(r[metric+'_speedup_vs_'+ref] for r in summ if r['mode']==mode),4) for metric in ['wall','cpu'] for ref in ['base','off']})
