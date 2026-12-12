"""Derive a per-task table from the complete process-level evidence."""
import csv
import json
from pathlib import Path
from series import readseries,ORDER,TITLES
root=Path(__file__).resolve().parent
with (root/'tasks.tsv').open('w',newline='') as stream:
    out=csv.writer(stream,delimiter='\t',lineterminator='\n')
    out.writerow(['scale','task','query_count','query_letters','db_count','db_letters','rows','NCBI1_equal','NCBI4_equal','dev_equal','speedup_NCBI','speedup_dev','rss_change_percent_NCBI','all_three','all_three_full_range']+
                 [f'{label}_{metric}_{p}' for label in ('ncbi','dev','losat') for metric in ('seconds','peak_RSS_MiB') for p in ('median','min','max')]+['stdout_sha256','CPU','job'])
    for name,file in [('A','measurements.json'),('B','large.json'),('Diverse','diverse.json')]:
        p=root/file
        data,sizes=readseries(p)
        jobs={r['code']:j for j in json.loads(p.read_text()) for r in j['result']}
        for code in ORDER:
            if code not in data: continue
            row,strict=data[code]
            job=jobs[code]
            cpu=next(x.split(':',1)[1].strip() for x in job['machine'] if x.startswith('Model name:'))
            url=f"https://github.com/satoshikawato/LOSAT/actions/runs/{job['run']}/job/{job['id']}"
            out.writerow([name,TITLES[code],*sizes[code],row['rows'],row['match1_L'],row['match4'],row['match_dev'],row['speed'],row['vs_dev'],round(100*(1/row['rss_gain']-1),3),row['pass_all'],strict]+
                [round(v / (1024 if metric=='rss' else 1),6) for k in 'NDL' for metric in ('wall','rss') for v in row['stats'][k][metric]]+[row['sha'],cpu,url])
