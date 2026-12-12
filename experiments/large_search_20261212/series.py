from pathlib import Path
import json
from check_results import read
from statistics import median
DIR=Path(__file__).resolve().parent
ORDER='mega nucl dc short rm p pf ps x xf tn tf tx psi delta rps rpst'.split()
POPULAR='mega nucl dc short p pf x tn tx psi rps rpst'.split()
TITLES=dict(zip(ORDER,['MegaBLAST','BLASTN','DC-MegaBLAST','BLASTN-short','RMBlastN','BLASTP','BLASTP-fast','BLASTP-short','BLASTX','BLASTX-fast','TBLASTN','TBLASTN-fast','TBLASTX','PSI-BLAST','DELTA-BLAST','RPS-BLAST','RPSTBLASTN']))
def readseries(path):
    rows=read([path])
    sizes={}
    for j in json.loads(Path(path).read_text()):
        for env in j['env']:
            assert env['binary_sha256']['D']=='41ab80eb030a501c70ddafca0087c9223ae90ee93ecdaa2e1206cf5e8be33dcc'
            assert env['binary_sha256']['L']=='3952680f1a0cac4eccf74e7dc6663eb1dda585be1aeafecc3bdf2270fb94700e'
            assert '2.17.0+' in env['ncbi_version'] and env['threads']==4
            assert len(env['affinity'])>=4
            c=env['code']
            if c not in ORDER:continue
            flags=env['mode'].split()
            q=flags[flags.index('-query')+1].split('.')[0]
            db=flags[flags.index('-db')+1]
            profile=j['prep'].get('profile-meta.json',{})
            meta=j['prep']['inputs.json']
            if q in meta:qc,ql=meta[q]['records'],meta[q]['letters']
            else:qc,ql=profile[q]['count'],profile[q]['letters']
            if db in meta:dc,dl=meta[db]['records'],meta[db]['letters']
            else:dc,dl=profile['profiles'],profile['profile_letters']
            if c=='delta':assert profile['profiles']==6400 and 'profiledb.rps' in profile['files']
            sizes[c]=(qc,ql,dc,dl)
    return rows,sizes

def report(main,large):
    a,s=readseries(main)
    b,t=readseries(large)
    assert set(a)==set(ORDER+['phi','pssm','tpssm','msa'])
    assert set(b)==set(ORDER)
    for c in ORDER:
        assert all(y>x for x,y in zip(s[c],t[c])), (c,s[c],t[c])
    for cs in [POPULAR,ORDER]:
        print('対象',len(cs),'両規模で達成',', '.join(TITLES[c] for c in cs if a[c][0]['pass_all'] and b[c][0]['pass_all']))
        for name,ds in [('A',a),('B',b)]:
            rr=[ds[c][0] for c in cs]
            print(name,'一致 速さ RSS 同時 全範囲 匿名 dev一致',sum(bool(r['rows']) and r['match1_L'] and r['match4'] for r in rr),
                sum(r['speed']>=2 for r in rr),sum(r['rss_gain']>1 for r in rr),sum(r['pass_all'] for r in rr),
                sum(ds[c][1] for c in cs),sum(r['anon_gain']>1 for r in rr),sum(r['match_dev'] for r in rr))
    print('変更版 対dev 速度比の中央値',median(b[c][0]['vs_dev'] for c in ORDER))
    print('|検索|A 速度比|B 速度比|B NCBI 秒|B 変更版 秒|B NCBI MiB|B 変更版 MiB|B 速度比 対dev|B 3条件|')
    print('|---|---:|---:|---:|---:|---:|---:|---:|:---:|')
    for c in ORDER:
        r,robust=b[c]
        n,l=r['stats']['N'],r['stats']['L']
        print(f"|{TITLES[c]}|{a[c][0]['speed']:.3f}×|{r['speed']:.3f}×|{n['wall'][0]:.3f}|{l['wall'][0]:.3f}|{n['rss'][0]/1024:.1f}|{l['rss'][0]/1024:.1f}|{r['vs_dev']:.3f}×|{'◎' if robust else '○' if r['pass_all'] else '×'}|")

if __name__=='__main__':
    report(DIR/'measurements.json',DIR/'large.json')
