"""Validate both measurement sets and compare only within each paired job."""
from pathlib import Path
import json
from check_results import read
from series import ORDER,TITLES
root=Path(__file__).resolve().parent
def files(d,f):
    p=root/d/f
    data=read([p])
    info={}
    for j in json.loads(p.read_text()):
        meta=j['prep']
        hashes={name:value['sha256'] for name,value in meta['inputs.json'].items()}
        profiles=meta.get('profile-meta.json')
        if profiles:
            hashes['smp']=profiles['smp_sha256']
            for name,value in profiles['files'].items():
                if name.endswith(('.fa','.pat','.pssm')):hashes[name]=value['sha256']
        for env in j['env']:
            code=env['code']
            info[code]=(hashes,env['binary_sha256']['N'],env['binary_sha256']['D'],data[code][0]['serial_sha'])
    return data,info
print('## 第一版からの変更と再測定\n')
print('両版でFASTA、合成プロファイルの元データ、NCBI・devのバイナリ、NCBI 1スレッドの出力ハッシュを再照合した。各版は別の仮想マシンで計測したため、下表は同じジョブで順に測ったdevとの速度比と各版のピークRSSを比較した。1を超えるとdevより速い。\n')
print('|入力|検索|第一版 対dev|最終版 対dev|第一版 MiB|最終版 MiB|最終版 NCBI MiB|')
print('|---|---|---:|---:|---:|---:|---:|')
for name,f in [('A','measurements.json'),('B','large.json'),('追加','diverse.json')]:
    first,hash0=files('round1',f)
    selected,hash1=files('.',f)
    assert hash0==hash1
    if name=='追加': continue
    for c in ['psi','delta','tn','tf']:
        a,b=first[c][0],selected[c][0]
        print(f"|{name}|{TITLES[c]}|{a['vs_dev']:.3f}×|{b['vs_dev']:.3f}×|{a['stats']['L']['rss'][0]/1024:.1f}|{b['stats']['L']['rss'][0]/1024:.1f}|{b['stats']['N']['rss'][0]/1024:.1f}|")
print('\n[第一版の全結果と共有走査の実行確認](round1/README.md)も保存した。第一版はAで9件、Bで8件が3条件を満たした。最終版の表はすべて同じ1本の実行ファイルを用いている。各実装の最速値を組み合わせていない。')
