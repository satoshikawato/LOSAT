"""Recheck the three incremental changes within each four-arm job."""
import json
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "round_tiles_20261213"))
from run import OPTIONS, checksum, execute


def main(code):
    prog, *flags = OPTIONS[code].split()
    args = flags + ['-evalue', '0.001', '-outfmt', '6', '-num_threads']
    td = Path('data').resolve()
    folder = Path('evidence').resolve() / code
    folder.mkdir()
    bins = Path('bin').resolve()
    programs = {k: [str(bins / k), prog] for k in 'BQRP'}
    programs['N'] = [shutil.which(prog)]
    env = dict(code=code, git=os.environ.get('GITHUB_SHA'), threads=4,
               affinity=sorted(os.sched_getaffinity(0)),
               binary_sha256={k: checksum(Path(v[0])) for k, v in programs.items()})
    print('ENV', json.dumps(env), flush=True)
    runs = []
    for rep, order in [('warm','BQRP'), ('1','BQRP'), ('2','RPBQ'), ('3','PRQB'), ('oracle','N')]:
        for key in order:
            label = f'{code}-{key}{rep}'
            command = programs[key] + args + ['1' if key == 'N' else '4']
            result = execute(command, label, folder, td)
            runs.append((result['sha'], result['rows'], result['length']))
            (td / (label + '.tsv')).unlink()
    if len(set(runs)) != 1 or not runs[-1][1]:
        raise SystemExit(f'Output mismatch or empty output in {code}')


if __name__ == '__main__':
    main(sys.argv[1])
