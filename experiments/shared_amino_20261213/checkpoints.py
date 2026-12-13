"""Compare single-query iteration outputs, including every saved ASCII and ASN.1 PSSM."""
import hashlib
import json
import subprocess
from pathlib import Path


def signature(data):
    return dict(length=len(data), sha=hashlib.sha256(data).hexdigest())


def main():
    data = Path('round_data').resolve()
    queries = (data / 'q42.fa').read_bytes().split(b'>')[1:]
    losat = str(Path('bin/losat').resolve())
    problems = []
    for index in [3, 7, 12, 24, 33, 39]:
        name = f'ord{index}'
        q = data / (name + '.fa')
        q.write_bytes(b'>' + queries[index])
        args = ['psiblast', '-db', 'mixed', '-query', q.name, '-num_iterations', '5',
                '-save_pssm_after_last_round', '-save_each_pssm', '-out_pssm', 'chk.asn',
                '-out_ascii_pssm', 'chk.txt', '-outfmt', '6', '-evalue', '0.001']
        arms = {}
        for key, prefix, threads in [('N1', [], '1'), ('L1', [losat], '1'), ('L4', [losat], '4')]:
            p = subprocess.run(prefix + args + ['-num_threads', threads], cwd=data,
                               capture_output=True, timeout=150)
            out = dict(exit=p.returncode, stdout=signature(p.stdout), lines=len(p.stdout.splitlines()),
                       matrices={})
            if p.returncode:
                out['err'] = p.stderr.decode(errors='replace')[:300]
            for f in sorted(data.glob('chk.*')):
                out['matrices'][f.name] = signature(f.read_bytes())
                f.unlink()
            arms[key] = out
        good = (arms['N1'] == arms['L1'] == arms['L4'] and arms['N1']['exit'] == 0 and
                arms['N1']['lines'] > 0 and len(arms['N1']['matrices']) >= 2 and
                all(f['length'] for f in arms['N1']['matrices'].values()))
        print('CHECKPOINT', json.dumps(dict(case=name, args=args, arms=arms, parity=good)), flush=True)
        if not good:
            problems.append(name)
    if problems:
        raise SystemExit('Check PSSM saves in ' + ', '.join(problems))


if __name__ == '__main__':
    main()
