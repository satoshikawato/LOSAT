"""Report built-in phase diagnostics independently of the timing comparison."""
import json
import re
from pathlib import Path
import audit

ROOT = Path(__file__).resolve().parent


def main():
    lines = ['# 計測とは別に実行した処理時間の内訳', '',
             '4スレッドで各1回、LOSAT_TIMINGを有効にした。各値の単位は秒。'
             '計測自体が処理経路や時間に影響し得るため、本計測の経過時間とは比較しない。'
             'search は検索として記録した時間区間の和集合。検索表構築やSEGは累積値で、検索区間と重なり得る。'
             '各列の足し算は総時間にならない。search が0の行は検索区間を取得できていないため「未記録」とした。'
             'ほかの列の0.000は未計測、処理なし、丸めのいずれもあり得る。', '',
             '|入力|タスク|起動からの時間|search|検索表構築|SEG|翻訳|出力|',
             '|---|---|---:|---:|---:|---:|---:|---:|']
    count = 0
    for name, label in [('main','合成A'), ('large','合成B'), ('diverse','多様な得点列'), ('fish','実配列')]:
        jobs = json.loads((ROOT / (name+'.json')).read_text())
        records = {x['code']: x for j in jobs for x in j['phase']}
        for code in audit.ORDER:
            if code not in records:
                continue
            r = records[code]
            assert r['same'] and not r['exit']
            parts = dict(re.findall(r'([a-z_]+) ([0-9.]+)s', r['common'][0]))
            if float(parts['search']) == 0:
                parts['search'] = '未記録'
            values = [parts[k] for k in ['since_start','search','build_lookup','seg','translate','output']]
            lines.append('|'+'|'.join([label,audit.TITLES[code]]+values)+'|')
            count += 1
    print(count,'diagnostics')
    (ROOT/'phases.md').write_text('\n'.join(lines)+'\n')


if __name__ == '__main__':
    main()
