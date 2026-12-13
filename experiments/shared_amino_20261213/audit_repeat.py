"""Recompute repeated contrasts without changing any of the original three-trial verdicts."""
import json
from pathlib import Path
from statistics import median
import audit

ROOT = Path(__file__).resolve().parent
RUN = 49104918293
REVISION = 'd5829a8e47df9f9bd15cbaa59eb7e96b863eccfa'


def verify(j):
    series, code = j['name'].split('(')[1].rstrip(')').split('_')
    env, = j['env']
    assert j['run'] == RUN and j['status'] == 'success'
    assert env['git'] == REVISION and env['code'] == code and env['threads'] == 4
    assert len(env['affinity']) >= 4 and env['binary_sha256']['L'] == audit.HASHES['L']
    jobs = json.loads((ROOT / (series + '.json')).read_text())
    base, = [b for b in jobs if code in {item['code'] for item in b['env']}]
    orig, = [item for item in base['env'] if item['code'] == code]
    assert env['binary_sha256']['N'] == orig['binary_sha256']['N']
    for k, seq in j['prep']['inputs.json'].items():
        assert seq['sha256'] == base['prep']['inputs.json'][k]['sha256']
    if 'profile-meta.json' in j['prep']:
        assert j['prep']['profile-meta.json']['smp_sha256'] == base['prep']['profile-meta.json']['smp_sha256']
    ref, = [r for r in base['raw'] if r['label'] == code + '-Noracle']
    assert len(j['raw']) == 21
    plan = [(str(i) if i else 'warm', a) for i in range(10) for a in ('LN' if i % 2 else 'NL')]
    for r, (rep, key) in zip(j['raw'], plan + [('oracle', 'N')]):
        assert r['label'] == code + '-' + key + rep and r['exit'] == 0
        assert r['wall'] > 0 and r['rss'] > 0 and r['rows'] > 0
        assert all(r[f] == ref[f] for f in ('sha','rows','length'))
        cmd = r['argv']
        flags = audit.OPTIONS[code].split() + ['-evalue', '0.001', '-outfmt', '6',
                                                '-num_threads', '1' if rep == 'oracle' else '4']
        assert [Path(cmd[0]).name] + cmd[1:] == (['losat'] if key == 'L' else []) + flags

    def stats(key, field):
        vals = [r[field] for r in j['raw'][2:-1] if r['label'].startswith(code + '-' + key)]
        assert len(vals) == 9
        return median(vals), min(vals), max(vals)

    n, l = [stats(k, 'wall') for k in 'NL']
    nr, lr = [stats(k, 'rss') for k in 'NL']
    ok = n[0] >= 2*l[0] and nr[0] > lr[0]
    label = audit.TITLES[code] + '・合成' + ('A' if series == 'main' else 'B')
    job = f"https://github.com/satoshikawato/LOSAT/actions/runs/{RUN}/job/{j['id']}"

    def cell(values, scale=1):
        return '{:.3f} [{:.3f}–{:.3f}]'.format(*(x/scale for x in values))
    return (f"|[{label}]({job})|{n[0]/l[0]:.4f}×|{cell(n)}|{cell(l)}|{cell(nr,1024)}|"
            f"{cell(lr,1024)}|{'○' if ok else '×'}|")


def main():
    assert __debug__
    jobs = json.loads((ROOT / 'repeat.json').read_text())
    assert len(jobs) == 4 and {j['name'] for j in jobs} == {
        f'repeat ({k})' for k in ('main_ps','large_ps','main_rpst','main_delta')}
    rows = [verify(j) for j in sorted(jobs, key=lambda j:j['name'])]
    text = ['# 閾値付近の追加計測', '',
            'BLASTP-shortとRPSTBLASTNは前回の計測で、DELTA-BLASTは今回の計測で閾値に近かった。'
            '別ジョブでNCBIと今回版を各1回予熱し、4スレッドで実行順を交互に入れ替えながら各9回測定した。'
            '同じ入力とバイナリであることを確認し、全出力をNCBIの単一スレッドの結果と照合した。'
            '経過時間とピークRSSは中央値 [最小–最大]。○は中央値で3条件を達成。'
            '追加計測は独立に集計し、本計測の判定は維持した。', '',
            '|条件|速度比|NCBI 秒|今回 秒|NCBI MiB|今回 MiB|判定|',
            '|---|---:|---:|---:|---:|---:|:---:|', *rows]
    (ROOT / 'repeat.md').write_text('\n'.join(text)+'\n')
    print(*rows, sep='\n')


if __name__ == '__main__':
    main()
