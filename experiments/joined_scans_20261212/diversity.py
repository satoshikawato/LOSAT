"""Check identical queries and report the diverse control separately."""
import json
from pathlib import Path
from series import readseries,TITLES
root=Path(__file__).resolve().parent
def results(name):
    p=root/(name+'.json')
    data,size=readseries(p)
    jobs={r['code']:j for j in json.loads(p.read_text()) for r in j['result']}
    return {k:(v[0],v[1],size[k],jobs[k]) for k,v in data.items() if k in ['rps','rpst']}
b,alt=results('large'),results('diverse')
assert set(b)==set(alt)=={'rps','rpst'}
print('## RPSでスコア行の多様性を変えた対照試験\n')
print('B と同じクエリと同じ12,800件の合成プロファイルの元配列を使った。スコア表を構成する列の候補を、8行の合成アラインメント1個の240列から、計32個の245,760列に増やした。各行で置換する割合も20%から45%に上げたため、得点分布やヒット件数も変化する。各条件で同じジョブのdev・NCBIと比較する。\n')
print('|入力|検索|異なる行の割合|出力行数|NCBI 1t・4t一致|対NCBI|対dev|RSS NCBI→変更版 MiB|3条件|')
print('|---|---|---:|---:|:---:|---:|---:|---:|:---:|')
for c in ('rps','rpst'):
    assert b[c][2]==alt[c][2]
    hashes=[]
    for name,table,ncol in [('B',b,240),('追加',alt,245760)]:
        row,ok,size,job=table[c]
        prep=job['prep']['profile-meta.json']
        assert prep['source_columns']==ncol
        hashes.append((job['prep']['inputs.json']['prot']['sha256'],prep['files']['rpstq.fa']['sha256'],prep['files']['rpsq.fa']['sha256']))
        vols=prep['score_rows']
        density=sum(e['distinct'] for e in vols.values())/sum(e['rows'] for e in vols.values())
        parity='○' if row['match1_L'] and row['match4'] and row['rows'] else '×'
        print(f"|{name}|{TITLES[c]}|{density*100:.1f}%|{row['rows']:,}|{parity}|{row['speed']:.3f}×|{row['vs_dev']:.3f}×|{row['stats']['N']['rss'][0]/1024:.1f}→{row['stats']['L']['rss'][0]/1024:.1f}|{'○' if row['pass_all'] else '×'}|")
    assert hashes[0]==hashes[1]
print('\nスコア行は28個の32ビット整数からなる。各ボリューム内で異なる行数を求め、その合計を全行数で割った。共有表は異なる行がボリューム内の25%以下かつ65,536以下などの条件で使う。追加条件の[3回の測定結果](diverse.md)と[測定データ](diverse.json)は、A・Bの17タスクの判定に含めていない。')
