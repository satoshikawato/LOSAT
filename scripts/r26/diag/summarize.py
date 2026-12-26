#!/usr/bin/env python3
"""Usage: python3 summarize.py logs/*.stderr >diag.csv
Optional per-run memory data: replace .stderr by .mem.csv (epoch_ns,rss_kib,anon_kib,hwm_kib).
All named timers are inclusive, elapsed on the thread where measured. Consult notes.md.
"""
import csv,re,sys,hashlib,bisect
from pathlib import Path
from collections import Counter,defaultdict
def parse(path,threads=4):
    text=Path(path).read_text(errors='replace')
    row={'path':str(path)}
    def lines(tag):
        for m in re.finditer(r'\['+tag+r'\][: ]*([^\n]+)',text):
            yield dict(re.findall(r'([A-Za-z_0-9]+)=([^\s,]+)',m[1]))
    def inner(tag):
        return [dict(re.findall(r'([A-Za-z_0-9]+)=([^\s,]+)',m[1])) for m in re.finditer(r'\[TIMING\] '+tag+r': ([^\n]+)',text)]
    getfloat=lambda name:sum(map(float,re.findall(r'\[TIMING\] blastp_'+name+r': ([0-9.]+)s',text)))
    getint=lambda name:sum(map(int,re.findall(r'\[TIMING\] blastp_'+name+r': (\d+)',text)))
    m=re.search(r'common: since_start ([.\d]+)s',text)
    if not m:raise ValueError(str(path)+': no common clock')
    row['wall_s']=total=float(m[1])
    for k in ['kappa_redo','scan_ungapped','prelim_gapped','prelim_merge_sort','build_lookup','final_traceback_stats','output_format']:
        row[k+'_s']=getfloat(k)
    redo=row['kappa_redo_s']
    row['redo_pct']=100*redo/total if total else None
    row['required_redo_save_pct']=10*total/redo if redo else None
    pars=inner('x_bpredopar')
    for name in ['matches','jobs','windows','split','skipped','wasted','ended','lpt_windows','par_s','replay_s']:
        row[name]=sum((float if name.endswith('_s') else int)(r.get(name,0)) for r in pars)
    row['par_pct']=100*row['par_s']/redo if redo else None
    seg=inner('blastp_kappa_subject_seg_cache')
    hits,misses=[sum(int(r[k]) for r in seg) for k in ['hits','misses']]
    row.update(cache_hits=hits,cache_misses=misses,cache_pct=100*hits/(hits+misses) if hits+misses else None)
    for k in ['query','subject']:row[k+'_copy_B']=getint('kappa_'+k+'_range_bytes_copied')
    row['batches']=len(inner('blastp_kappa_redo'))
    row['paths']='|'.join(sorted(set(r['path'] for r in lines('R26path'))))
    timed={}
    for r in lines('R26'):
        key=r['metric']
        row[key+'_n']=int(r['calls'])
        row[key+'_s']=timed[key]=float(r['ns'])/1e9
    for r in lines('R26max'):row[r['metric']+'_max']=int(r['max'])
    if row['par_s'] and 'JOB' in timed:
        room=threads*row['par_s']
        row['worker_capacity_s']=room
        row['outside_job_worker_s']=room-timed['JOB']
        row['job_coverage_pct']=100*timed['JOB']/room
        busy=[int(m[1])/1e9 for m in re.finditer(r'\[R26worker\].*? JOB=\d+,(\d+)',text)]
        row['worker_job_s_min']=min(busy,default=0)
        row['worker_job_s_max']=max(busy,default=0)
        row['space_wait_net_worker_s']=timed['SPACE_WAIT']-timed['QUERY_WORK']
        row['matrix_plus_solve_worker_s']=timed['SOLVE_VEC']+timed['ADJUST']
        row['kernel_excl_walk_worker_s']=timed['DP_KERNEL']-timed['WALK']
        for k in ['MATCH_DP','SOLVE_VEC','ADJUST','GET_RANGE','FETCH','EVAL_PURGE','matrix_plus_solve_worker']:
            row[k+'_equiv_pct_est']=100*row[k+'_s']/threads/total if total else None
            row[k+'_needed_save_pct_est']=10*total*threads/row[k+'_s'] if row[k+'_s'] else None
    for r in lines('X_STATS'):
        for k in ['prefetched','hits','misses','unused','batches','lane_rounds','busy_lane_rounds','matrix_adjust_calls','distinct_inputs','kept']:
            if k in r and ('lane_rounds' in r or 'matrix_adjust_calls' in r):row['newton_'+k]=int(r[k])
    if row.get('newton_lane_rounds'):row['newton_lane_busy_pct']=100*row['newton_busy_lane_rounds']/row['newton_lane_rounds']
    if row.get('newton_matrix_adjust_calls'):row['recurrent_matrix_pct']=100*(1-row['newton_distinct_inputs']/row['newton_matrix_adjust_calls'])
    lists=list(lines('R26list'))
    for stage in ['prelim_full','prelim_compact','final']:
        subset=[r for r in lists if r['stage']==stage]
        if not subset:continue
        for k in ['pairs','hsps']:row[stage+'_'+k]=sum(int(r[k]) for r in subset)
        row[stage+'_peak_list_B']=max(int(r['slots_b'])+int(r['gaps_b']) for r in subset)
        row[stage+'_ordered_digest']=hashlib.sha256('|'.join(r['ordered'] for r in subset).encode()).hexdigest()
    if lists:
        for k in ['pairs','hsps']:row['prelim_'+k]=sum(row.get(stage+'_'+k,0) for stage in ['prelim_full','prelim_compact'])
        for k in ['bytes','hsps']:row['heap_peak_'+k]=max((int(r[k]) for r in lines('R26heap')),default=0)
    live={}
    for r in lines('R26sched'):
        tid=r['tid']; rec=(int(r['cpu_ns']),int(r['rq_ns']))
        if r['tag']=='redo':live[tid]=rec
        elif tid in live:
            old=live.pop(tid)
            for i,k in enumerate(['redo_sched_cpu_s','redo_sched_runqueue_s']):row[k]=row.get(k,0)+(rec[i]-old[i])/1e9
    events=sorted((int(r['epoch_ns']),r['tag'],int(r['rss_kib']),int(r['anon_kib']),int(r['hwm_kib'])) for r in lines('R26phase'))
    mp=Path(path).with_suffix('.mem.csv')
    if events:
        if mp.exists():
            with mp.open() as f:
                samples=[]
                cpu=[]
                for rec in csv.DictReader(f):
                    samples.append(tuple(int(rec[k]) for k in ['epoch_ns','rss_kib','anon_kib','hwm_kib']))
                    if rec.get('cpu_s'):cpu.append(float(rec['cpu_s']))
                if cpu and len(cpu)==len(samples):
                    clock=[a[0] for a in samples]
                    for (start,stage,*_), (end,*_) in zip(events,events[1:]):
                        if stage!='redo':continue
                        left=min(len(cpu)-1,bisect.bisect_left(clock,start))
                        right=min(len(cpu)-1,bisect.bisect_left(clock,end))
                        row['redo_sampled_cpu_s_est']=row.get('redo_sampled_cpu_s_est',0.)+cpu[right]-cpu[left]
                    if redo and row.get('redo_sampled_cpu_s_est'):row['redo_sampled_cpu_occupancy_pct_est']=100*row['redo_sampled_cpu_s_est']/threads/redo
        else:samples=[(x[0],*x[2:]) for x in events]
        row['mem_source']='1ms' if mp.exists() else 'markers'
        times=[r[0] for r in events]
        bins=defaultdict(list)
        for ts,rss,anon,hwm in samples:
            pos=bisect.bisect_right(times,ts)-1
            tag=events[pos][1] if pos>=0 else 'startup'
            bins[tag].append((rss,anon,hwm))
        for j,k in enumerate(['rss','anon','hwm']):
            pk={tag:max(a[j] for a in vals) for tag,vals in bins.items()}
            if not pk:continue
            row[k+'_peak_kib']=max(pk.values())
            row[k+'_peak_first_phase']=max(pk,key=pk.get)
            for tag,val in pk.items():row[k+'_'+tag+'_kib']=val
    return row
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('logs',nargs='+')
    args=parser.parse_args()
    rows=[parse(f,args.threads) for f in args.logs]
    out=csv.DictWriter(sys.stdout,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
    out.writeheader();out.writerows(rows)
