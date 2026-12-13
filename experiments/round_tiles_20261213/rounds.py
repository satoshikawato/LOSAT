"""Untimed differential tests. Use plain outfmt 6 to exercise PSI's multi-query driver."""
from pathlib import Path
from collections import Counter
import json
import random
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "joined_scans_20261212"))
from inputs import AA, checksum, encode, write


def generate(d):
    rng = random.Random(135792468)
    meta = {}

    def sample(n):
        return bytes(rng.choices(AA, k=n))

    def changed(seq, step):
        out = bytearray(seq)
        for i in range(step//2, len(out), step):
            out[i] = rng.choice(AA)
        return bytes(out)

    aa = [sample(83+(i*97)%220) for i in range(131)]
    # Vary family size, alignment length and the number of queries with no matching family.
    proteins = [sample(181) for _ in range(941)]
    for i, seq in enumerate(aa[:42]):
        proteins.extend(changed(seq, 2+j%6) for j in range(i % 13))
        if i % 4 != 0:
            proteins.append(seq)
    write(d, 'mixed', 'ref', proteins, 'prot', meta)
    q = [sample(len(seq)) if i%5==1 else seq for i,seq in enumerate(aa[:42])]
    for n in (5,6,9,42):
        write(d, f'q{n}', 'ord', q[:n], None, meta)

    # The second query has enough equal-score hits to exceed a 256 KiB replay
    # buffer. Its neighbours finish in fewer iterations. The input order matters.
    bulk = sample(92)
    write(d, 'bulk', 'many', proteins+[bulk]*2600, 'prot', meta)
    # In the revision, a single query can now buffer up to 1 MiB.
    write(d, 'spill', 'many', proteins+[bulk]*10700, 'prot', meta)
    write(d, 'limits', 'lim', [q[4],bulk,*q[6:12]], None, meta)

    def strands():
        for i, seq in enumerate(aa):
            dna = encode(seq)
            if i % 3 == 0:
                dna = dna[:29] + b'NNN' + dna[32:]
            if i % 2:
                dna = dna.translate(bytes.maketrans(b'ACGT',b'TGCA'))[::-1]
            yield dna[i%3:]

    write(d, 'tq', 'nt', strands(), None, meta)
    write(d, 'td', 'ts', (encode(seq) for seq in proteins+aa), 'nucl', meta)
    return meta


def main():
    d = Path('round_data').resolve()
    d.mkdir()
    meta = generate(d)
    cases = {
        'two': 'psiblast -query q5.fa -db mixed -num_iterations 2',
        'three': 'psiblast -query q6.fa -db mixed -num_iterations 3',
        'five': 'psiblast -query q9.fa -db mixed -num_iterations 5 -comp_based_stats 0',
        'unequal': 'psiblast -query q42.fa -db mixed -num_iterations 4',
        'limits': 'psiblast -query limits.fa -db bulk -num_iterations 3 -max_target_seqs 2800',
        'spill': 'psiblast -query limits.fa -db spill -num_iterations 3 -max_target_seqs 11000',
        'six': 'tblastx -query tq.fa -db td',
        'minus': 'tblastx -query tq.fa -db td -strand minus',
        'code4': 'tblastx -query tq.fa -db td -db_gencode 4 -query_gencode 4',
    }
    records = []
    for name, command in cases.items():
        f = '6' if command.startswith('psi') else '6 qseqid sseqid qstart qend sstart send score evalue bitscore frames btop'
        flags = command.split()+['-outfmt',f,'-evalue','0.001']
        arms = {}
        ref = None
        for arm, binary, n in [('N1',None,1),('N4',None,4),('P4','previous',4),
                               ('L1','losat',1),('L2','losat',2),('L4','losat',4)]:
            path = [str(Path('bin').resolve()/binary)] if binary else []
            out = d / (name+'-'+arm+'.tsv')
            with out.open('wb') as fp:
                proc = subprocess.run(path+flags+['-num_threads',str(n)],cwd=d,stdout=fp,
                                      stderr=subprocess.PIPE,timeout=420)
            buf = out.read_bytes()
            if ref is None:
                ref = buf
            by_query = Counter()
            for line in buf.splitlines(keepends=True):
                if b'\t' in line:
                    by_query[line.split(b'\t',1)[0]] += len(line)
            arms[arm] = dict(exit=proc.returncode,sha=checksum(out),rows=len(buf.splitlines()),
                             largest=max(by_query.values(),default=0),same=bool(buf and buf==ref))
            if proc.returncode:
                arms[arm]['error'] = proc.stderr.decode(errors='replace')[:240]
        rec = dict(case=name,flags=flags,arms=arms)
        print('ROUND',json.dumps(rec,separators=(',',':')),flush=True)
        records.append(rec)
    dest = Path('evidence')
    dest.mkdir(exist_ok=True)
    (dest/'round-tests.json').write_text(json.dumps(dict(inputs=meta,cases=records),indent=2)+'\n')
    if any(row['arms'][a]['sha']!=row['arms']['P4']['sha'] or row['arms'][a]['exit']
           for row in records for a in ('L1','L2','L4')):
        raise SystemExit('New output differs from previous release or between threads')


if __name__=='__main__':
    main()
