"""Recalculate every comparison from the unrounded child process measurements."""
import json
import statistics
import sys
from pathlib import Path

def verify(job):
    for row in job['result']:
        code = row['code']
        raw = [r for r in job['raw'] if r['label'].startswith(code+'-')]
        assert [r['label'].split('-', 1)[-1] for r in raw] == [
            'Nwarm','Dwarm','Lwarm','N1','D1','L1','D2','L2','N2','L3','N3','D3','Noracle'
        ], (code,'incomplete or unexpected order')
        assert all(r['exit']==0 for r in raw), (code,'exit')
        byarm = {k:[r for r in raw[:-1] if r['label'].startswith(code+'-'+k)] for k in 'NDL'}
        assert all(r['argv'][-2:]==['-num_threads','4'] for r in raw[:-1])
        assert raw[-1]['argv'][-2:]==['-num_threads','1']
        prog,*flags = row['mode'].split()
        flags += ['-evalue','0.001','-outfmt','6']
        for r in raw:
            assert [Path(r['argv'][0]).name,*r['argv'][1:]][-(len(flags)+3):-2] == [prog,*flags]
            assert '-db' in r['argv'] and '-subject' not in r['argv']
        assert row['serial_sha']==raw[-1]['sha']
        def same(runs,ref):
            return all((r['sha'],r['length'],r['rows']) == (ref['sha'],ref['length'],ref['rows']) for r in runs)
        for k, runs in byarm.items():
            assert same(runs,raw[-1]) == row['match1_'+k]
            for key in ('wall','rss','anon','file','cpu'):
                a = [r[key] for r in runs[1:]]
                triple = None if None in a else [round(f(a),6) for f in (statistics.median,min,max)]
                assert row['stats'][k][key] == triple, (code,k,key)
        assert same(byarm['N']+byarm['L'],raw[0]) == row['match4']
        assert same(byarm['D']+byarm['L'],raw[2]) == row['match_dev']
        assert raw[2]['sha']==row['sha'] and raw[2]['rows']==row['rows']
        stat=row['stats']
        for key,col,ref in [('wall','speed','N'),('wall','vs_dev','D'),('rss','rss_gain','N'),('anon','anon_gain','N')]:
            a,b=stat[ref][key],stat['L'][key]
            assert (round(a[0]/b[0],6) if a and b and b[0] else None)==row[col]
        exact=row['match1_L'] and row['match4'] and row['rows']>0
        assert row['pass_all']==(exact and row['speed']>=2 and row['rss_gain']>1)
        robust=exact and stat['N']['wall'][1]>=2*stat['L']['wall'][2] and stat['N']['rss'][1]>stat['L']['rss'][2]
        yield row,robust

def read(paths):
    seen={}
    for path in paths:
        jobs=json.loads(Path(path).read_text())
        for job in (jobs if isinstance(jobs,list) else [jobs]):
            assert job['status']=='success', (job['id'],job['status'])
            assert len(job['result'])==len(job['env']) and len(job['result'])*13==len(job['raw'])
            for row,robust in verify(job):
                code=row['code']
                assert code not in seen
                seen[code]=(row,robust)
    return seen

if __name__ == '__main__':
    paths = sys.argv[1:] or [Path(__file__).with_name('measurements.json')]
    data=read(paths)
    print('task\trows\tNCBI1\tNCBI4\tdev\tspeed_N\tspeed_D\tRSS_ratio_N\tpass\tfull_range')
    for code,(row,robust) in data.items():
        print(code,*[row[k] for k in ('rows','match1_L','match4','match_dev','speed','vs_dev','rss_gain','pass_all')],robust,sep='\t')
    print('verified',len(data),'cases')
