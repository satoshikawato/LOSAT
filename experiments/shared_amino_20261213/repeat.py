"""Nine new measurements per arm on cases close to either threshold."""
import json
import os
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'round_tiles_20261213'))
from run import OPTIONS, checksum, execute


def main(code):
    td = Path('data').resolve()
    folder = Path('evidence').resolve() / code
    folder.mkdir()
    prog, *flags = OPTIONS[code].split()
    arms = {'N': [shutil.which(prog)], 'L': [str(Path('bin/losat').resolve()), prog]}
    env = dict(code=code, git=os.environ.get('GITHUB_SHA'), threads=4,
               affinity=sorted(os.sched_getaffinity(0)),
               binary_sha256={k: checksum(Path(v[0])) for k, v in arms.items()})
    print('ENV', json.dumps(env), flush=True)
    signatures = set()
    for index in range(11):
        rep = 'oracle' if index == 10 else str(index) if index else 'warm'
        keys = 'N' if index == 10 else 'NL' if index % 2 == 0 else 'LN'
        for k in keys:
            cmd = arms[k] + flags + ['-evalue', '0.001', '-outfmt', '6', '-num_threads',
                                     '1' if index == 10 else '4']
            label = f'{code}-{k}{rep}'
            r = execute(cmd, label, folder, td)
            signatures.add((r['sha'], r['rows'], r['length']))
            (td / (label + '.tsv')).unlink()
    assert len(signatures) == 1 and r['rows'] > 0


if __name__ == '__main__':
    main(sys.argv[1])
