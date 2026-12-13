"""Untimed run with the built-in diagnostic enabled, kept separate from timed trials."""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path


def main(code):
    d = Path('evidence') / code
    raw = [json.loads(s) for s in (d / 'runs.jsonl').read_text().splitlines()]
    cmd = next(r['argv'] for r in raw if r['label'] == code + '-L1')
    with (d / 'diagnostic.err').open('wb') as err, (d / 'diagnostic.tsv').open('wb') as out:
        p = subprocess.run(cmd, cwd='data', env=dict(os.environ, LOSAT_TIMING='1'),
                           stdout=out, stderr=err, timeout=900)
    path = d / 'diagnostic.tsv'
    with path.open('rb') as f:
        h = hashlib.file_digest(f, 'sha256').hexdigest()
    path.unlink()
    lines = (d / 'diagnostic.err').read_text(errors='replace').splitlines()
    info = dict(code=code, exit=p.returncode, sha=h, same=h == raw[-1]['sha'],
                common=[s for s in lines if '[TIMING] common:' in s][-1:],
                sample=[s[:320] for s in lines if '[TIMING]' in s][:6])
    print('PHASE', json.dumps(info), flush=True)
    if not info['same'] or p.returncode:
        raise SystemExit('Diagnostics changed search outcome')


if __name__ == '__main__':
    main(sys.argv[1])
