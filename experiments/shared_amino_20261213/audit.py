"""Verify results and regenerate the timing/peak-memory tables from child records (Python 3.11+)."""
import csv
import json
import sys
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "joined_scans_20261212"))
from series import ORDER, TITLES
sys.path.insert(0, str(ROOT.parent / "round_tiles_20261213"))
from run import OPTIONS
ARMS = 'NDPL'
PLANS = [('warm','NDPL'),('1','NDPL'),('2','LPND'),('3','PLDN'),('oracle','N')]
HASHES = dict(D='41ab80eb030a501c70ddafca0087c9223ae90ee93ecdaa2e1206cf5e8be33dcc',
              P='925d1183372c4826b751177b41cfd11dab8ad2aa41f0440e4b05e28a6d1f29d6',
              L='627c86bfaf67650a59c83c64a66072efdefe424584e762b3d55b18655e2225d2')

def verify(j, row, env):
    c = env['code']
    assert j['status']=='success' and row['code']==c and env['mode']==row['mode']==OPTIONS[c]
    assert j['run']==49098264351 and env['git']=='406cc37ace2fd62e2629e3b46e7a763c8a095f14'
    assert len(env['affinity'])>=4 and env['threads']==4 and '2.17.0+' in env['ncbi_version']
    for k,v in HASHES.items():
        assert env['binary_sha256'][k]==v, (c,k)
    raw=[r for r in j['raw'] if r['label'].startswith(c+'-')]
    assert [r['label'] for r in raw]==[f'{c}-{arm}{rep}' for rep,arms in PLANS for arm in arms]
    for i,r in enumerate(raw):
        assert r['exit']==0 and r['wall']>0 and r['rss']>0 and r['cpu']>0
        cmd=r['argv']
        tail=OPTIONS[c].split()+['-evalue','0.001','-outfmt','6','-num_threads','1' if i==16 else '4']
        name=r['label'].split('-')[1][0]
        if name=='N':
            assert [Path(cmd[0]).name]+cmd[1:]==tail
        else:
            assert cmd[1:]==tail and Path(cmd[0]).name==dict(D='dev-losat',P='previous',L='losat')[name]
        assert '-db' in cmd and '-subject' not in cmd
    def signature(r):
        return r['sha'],r['rows'],r['length']
    assert row['serial_sha']==raw[-1]['sha'] and row['sha']==raw[3]['sha'] and row['rows']==raw[3]['rows']
    values={}
    exact={}
    for arm in ARMS:
        selected=[r for r in raw[:-1] if r['label'].startswith(f'{c}-{arm}')]
        assert len(selected)==4
        exact[arm]=all(signature(r)==signature(raw[-1]) for r in selected)
        assert row['match1_'+arm]==exact[arm]
        values[arm]={}
        for key in ('wall','cpu','rss','anon','file'):
            series=[r[key] for r in selected[1:]]
            stats=None if None in series else [f(series) for f in (median,min,max)]
            assert row['stats'][arm][key]==(None if stats is None else [round(x,6) for x in stats])
            values[arm][key]=stats
    n,d,p,l=[values[k] for k in ARMS]
    for a,b,key,field in [(n,l,'wall','speed'),(d,l,'wall','vs_dev'),(p,l,'wall','vs_previous'),
                          (n,l,'rss','rss_gain'),(n,l,'anon','anon_gain')]:
        ratio=round(round(a[key][0],6)/round(b[key][0],6),6) if a[key] and b[key] and b[key][0] else None
        assert ratio==row[field],(j['name'],c,field,ratio,row[field])
    def good(arm,strict=False):
        lo,hi=(1,2) if strict else (0,0)
        other=values[arm]
        return (raw[-1]['rows']>0 and exact['N'] and exact[arm]
                and n['wall'][lo]>=2*other['wall'][hi] and n['rss'][lo]>other['rss'][hi])
    def size(arg):
        flags=OPTIONS[c].split()
        if arg not in flags:
            return 0,0
        name=flags[flags.index(arg)+1].split('.')[0]
        inputs=j['prep']['inputs.json']
        profile=j['prep'].get('profile-meta.json',{})
        if name in inputs:
            return inputs[name]['records'],inputs[name]['letters']
        if name=='profiledb':
            return profile['profiles'],profile['profile_letters']
        return profile[name]['count'],profile[name]['letters']
    assert row['pass_all']==good('L')
    return dict(code=c,title=TITLES.get(c,c),job=j['id'],cpu=j['machine']['Model name'],
                rows=row['rows'],q=size('-query'),db=size('-db'),sha=row['sha'],
                match=exact['N'] and exact['L'] and row['rows']>0,all_match=all(exact.values()),
                same_err=len({r['err_sha'] for r in raw})==1,passed=good('L'),strict=good('L',True),
                prev=good('P'),dev=good('D'),faster=l['wall'][2]<p['wall'][1],
                slower=l['wall'][1]>p['wall'][2],rss=l['rss'][0]<n['rss'][0],
                anon=bool(l['anon'] and n['anon'] and l['anon'][0]<n['anon'][0]),
                speed=n['wall'][0]/l['wall'][0],vs_prev=p['wall'][0]/l['wall'][0],
                vs_dev=d['wall'][0]/l['wall'][0],stats=values)

def load_series(name):
    jobs=json.loads((ROOT/f'{name}.json').read_text())
    results={}
    for j in jobs:
        assert len(j['result'])==len(j['env']) and len(j['raw'])==17*len(j['env'])>0
        for row,env in zip(j['result'],j['env']):
            c=row['code']
            assert c not in results
            results[c]=verify(j,row,env)
    return {k:results[k] for k in ORDER+['phi','pssm','msa','tpssm'] if k in results}

def cell(r,k,field):
    a=r['stats'][k][field]
    if not a: return '—'
    if field in ['rss','anon','file']:
        return '{:.1f} [{:.1f}–{:.1f}]'.format(*(v/1024 for v in a))
    return '{:.3f} [{:.3f}–{:.3f}]'.format(*a)

def details(name,data):
    out=['# '+dict(main='合成入力 A',large='合成入力 B',diverse='スコアの種類を増やしたプロファイル',fish='ゼブラフィッシュの配列を使った検索')[name],'',
         '各欄は3回の中央値と [最小–最大]。速度比はNCBIの所要時間を今回版で割った値。判定には丸め前の値を使った。◎は測定範囲の両端でも3条件を満たし、○は中央値で達成。×は未達。','',
         '|タスク|クエリ件数 / 総長|DB件数 / 総長|出力行|出力一致|対NCBI|対前回版|対dev|判定|',
         '|---|---:|---:|---:|:---:|---:|---:|---:|:---:|']
    def size(pair):
        return '{:,} / {:,}'.format(*pair) if pair[0] else '単一入力'
    for r in data.values():
        label='◎' if r['strict'] else '○' if r['passed'] else '×'
        out.append(f"|{r['title']}|{size(r['q'])}|{size(r['db'])}|{r['rows']:,}|{'一致' if r['match'] else '差あり'}|{r['speed']:.4f}×|{r['vs_prev']:.4f}×|{r['vs_dev']:.4f}×|{label}|")
    for field,heading in [('wall','経過時間（秒）'),('rss','ピークRSS（MiB）'),('anon','匿名メモリの観測最大値（MiB）'),('file','ファイル由来のメモリの観測最大値（MiB）'),('cpu','CPU時間（秒）')]:
        out+=['','## '+heading,'','|タスク|NCBI|dev|前回版|今回|','|---|---:|---:|---:|---:|']
        for r in data.values():
            out.append('|'+r['title']+'|'+'|'.join(cell(r,k,field) for k in ARMS)+'|')
    out+=['','## 実行環境','','|タスク|CPU|ジョブ|','|---|---|---|']
    for r in data.values():
        out.append(f"|{r['title']}|{r['cpu']}|[{r['job']}](https://github.com/satoshikawato/LOSAT/actions/runs/49098264351/job/{r['job']})|")
    (ROOT/f'{name}.md').write_text('\n'.join(out)+'\n')

def main():
    assert __debug__
    all_data={name:load_series(name) for name in ['main','large','diverse','fish']}
    assert set(all_data['main'])==set(ORDER+['phi','pssm','msa','tpssm'])
    assert set(all_data['large'])==set(ORDER)
    assert set(all_data['diverse'])=={'rps','rpst'}
    assert set(all_data['fish'])==set('mega nucl short p ps tx tn psi'.split())
    w=json.loads((ROOT/'wasi.json').read_text())['results']
    assert len(w)==7 and all(x['wasi']==x['ncbi'] and x['rows']>0 for x in w)
    print("WASI",len(w),sum(x['rows'] for x in w))
    # Verify pairing across the two runs without mixing elapsed times or memory across hosts.
    for name,old in [('main','main'),('fish','fish'),('large','large'),('diverse','diverse')]:
        past=json.loads((ROOT.parent/'round_tiles_20261213'/f'{old}.json').read_text())
        prev={e['code']:(j,e) for j in past for e in j['env']}
        now=json.loads((ROOT/f'{name}.json').read_text())
        for j in now:
            for phase in j['phase']:
                assert phase['exit']==0 and phase['same']
                assert phase['sha']==all_data[name][phase['code']]['sha']
            for env in j['env']:
                code=env['code']
                base,oldenv=prev[code]
                assert oldenv['binary_sha256']['L']==env['binary_sha256']['P']
                assert oldenv['binary_sha256']['N']==env['binary_sha256']['N']
                assert oldenv['binary_sha256']['D']==env['binary_sha256']['D']
                for key,val in j['prep']['inputs.json'].items():
                    assert base['prep']['inputs.json'][key]['sha256']==val['sha256']
                if 'profile-meta.json' in j['prep']:
                    assert base['prep']['profile-meta.json']['smp_sha256']==j['prep']['profile-meta.json']['smp_sha256']
                oldref=next(r for r in base['raw'] if r['label']==code+'-Noracle')
                newref=next(r for r in j['raw'] if r['label']==code+'-Noracle')
                assert oldref['sha']==newref['sha'],(name,code,'control output changed')
    print("48 matched controls across experiment rounds")
    a,b=[{c:all_data[name][c] for c in ORDER} for name in ['main','large']]
    for c in ORDER:
        assert all(v>u for u,v in zip(a[c]['q']+a[c]['db'],b[c]['q']+b[c]['db'])),c
    control=json.loads((ROOT/'edge.json').read_text())
    points=control['checkpoint']
    assert [p['case'] for p in points]==[f'ord{i}' for i in (3,7,12,24,33,39)]
    for p in points:
        arms=p['arms']
        assert p['parity'] and arms['N1']==arms['L1']==arms['L4']
        assert arms['N1']['exit']==0 and arms['N1']['lines']>0
        matrices=arms['N1']['matrices']
        assert any('txt' in x for x in matrices) and any('asn' in x for x in matrices)
        assert all(x['length']>0 for x in matrices.values())
    print('checkpoints',len(points),sum(len(p['arms']['N1']['matrices']) for p in points))
    edge=control['edge']
    extra=control['round']
    assert [x['case'] for x in extra]==['two','three','five','unequal','limits','spill','six','minus','code4']
    assert sum(x['arms']['N1']['rows'] for x in extra if x['case']!='spill')==19461
    assert extra[4]['arms']['N1']['largest']>256*1024
    assert extra[5]['arms']['N1']['largest']>1024*1024
    for row in extra:
        arms=row['arms']
        assert set(arms)=={'N1','N4','P4','L1','L2','L4'}
        assert all(r['exit']==0 and r['same'] and r==arms['N1'] for r in arms.values()),row['case']
    print('round and strand controls',len(extra),sum(x['arms']['N1']['rows'] for x in extra))
    assert len(edge)==18 and sum(e['arms']['N']['rows'] for e in edge)==4132
    assert all(set(e['arms'])==set('NDLS') and e['parity'] for e in edge)
    print('edge',sum(all(x==e['arms']['N'] and x['exit']==0 and x['rows']>0 for x in e['arms'].values()) for e in edge))
    for d in [a,b,all_data['diverse'],all_data['fish']]:
        print(len(d),{k:sum(r[k] for r in d.values()) for k in ('match','all_match','same_err','rss','anon','passed','strict','prev','dev','faster','slower')})
    print('Both:',[c for c in ORDER if a[c]['passed'] and b[c]['passed']])
    with (ROOT/'tasks.tsv').open('w') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        labels=['group','task','job','cpu','rows','query_count','query_letters','db_count','db_letters','match','all_match','same_err','pass','strict','previous_pass','dev_pass','speed','vs_previous','vs_dev','sha256']
        writer.writerow(labels+[f'{k}_{m}_{agg}' for k in ARMS for m in ('wall','rss','cpu','anon','file') for agg in ('median','min','max')])
        for name,ds in all_data.items():
            details(name,ds)
            for r in ds.values():
                writer.writerow([name,r['title'],r['job'],r['cpu'],r['rows'],*r['q'],*r['db'],r['match'],r['all_match'],r['same_err'],r['passed'],r['strict'],r['prev'],r['dev'],r['speed'],r['vs_prev'],r['vs_dev'],r['sha']]+[x for k in ARMS for m in ('wall','rss','cpu','anon','file') for x in (r['stats'][k][m] or ['']*3)])
if __name__=='__main__':
    main()
