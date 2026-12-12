"""Recheck both implementations of the DELTA-BLAST domain stage."""
import json
from pathlib import Path
from check_results import read
root=Path(__file__).resolve().parent
def job(filename,series):
    alljobs=json.loads((root/filename).read_text())
    j,=[j for j in alljobs if j['series']==series and j['group']=='delta']
    return j
print('## DELTAの補助DBを共有する効果\n')
print('初期版では複数クエリで主DBを共有走査しても、補助DBの検索中はロックを保持していた。変更版は、1ボリュームの補助DBに対して同時に検索している間だけ読み取り専用マッピングを共有し、ワーカーごとに作業領域を分離した。補助DBの全スコア行が収まる場合は、行の辞書をクエリ間で再利用する。\n')
print('初期版と変更版は別のジョブで測定した。各行で同じランナー上のdevとの速度比とNCBIとの速度比を示す。異なるランナー間で秒数を直接割っていない。初期版は[未集約の測定値](domain-initial.json)、変更版は[A](measurements.json)と[B](large.json)から再検算できる。\n')
print('|規模|ビルド|NCBI一致|実時間 秒 [最小–最大]|対dev|対NCBI|ピークRSS MiB|NCBI MiB|')
print('|---|---|:---:|---:|---:|---:|---:|---:|')
from check_results import verify
for size,series,f in [('A','main','measurements.json'),('B','large','large.json')]:
    ref=None
    for name,source in [('初期版','domain-initial.json'),('変更版',f)]:
        j=job(source,series)
        (r,robust),=list(verify(j))
        assert r['code']=='delta' and j['status']=='success'
        env=j['env'][0]
        inputs=j['prep']['inputs.json']
        side=j['prep']['profile-meta.json']
        key=(inputs['prot']['sha256'],side['files']['deltaq.fa']['sha256'],side['smp_sha256'],r['serial_sha'],env['binary_sha256']['N'],env['binary_sha256']['D'])
        if ref is None:ref=key
        assert ref==key
        link=f"https://github.com/satoshikawato/LOSAT/actions/runs/{j['run']}/job/{j['id']}"
        med,lo,hi=r['stats']['L']['wall']
        print(f"|{size}|[{name}]({link})|{'○' if r['match1_L'] and r['match4'] else '×'}|{med:.3f} [{lo:.3f}–{hi:.3f}]|{r['vs_dev']:.3f}×|{r['speed']:.3f}×|{r['stats']['L']['rss'][0]/1024:.1f}|{r['stats']['N']['rss'][0]/1024:.1f}|")
