"""An independent Ensembl zebrafish benchmark. Reindex without changing letters."""
import gzip
import json
import random
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "joined_scans_20261212"))
from inputs import write, checksum

DATA = {
    'pep': ('5f8850155649d9561d33dc70bf8fd2de4f4ad6c932f362f0ddf62e7b2566182c', 52089, 26804937),
    'cdna': ('5e6cb08e8419743f104f970b67509bef3a7911e15a6058aab6630e5b27a6252b', 57775, 121902979),
}
SIZES = {
    'mega': ('cdna', 'nt', 'nq', 12000, 360),
    'nucl': ('cdna', 'nt', 'nq', 3000, 240),
    'short': ('cdna', 'nt', 'nq', 2500, 24),
    'p': ('pep', 'prot', 'pq', 320, 240),
    'ps': ('pep', 'prot', 'pq', 3200, 24),
    'tx': ('cdna', 'tnt', 'xq', 80, 540),
    'tn': ('cdna', 'tnt', 'pq', 120, 240),
    'psi': ('pep', 'prot', 'pq', 80, 240),
}

def sequences(path):
    with gzip.open(path, 'rb') as f:
        seq = bytearray()
        for line in f:
            if line.startswith(b'>'):
                if seq:
                    yield bytes(seq).upper()
                    seq.clear()
            else:
                seq.extend(line.strip())
        if seq:
            yield bytes(seq).upper()

def load(kind, meta):
    name = f'Danio_rerio.GRCz11.{kind}.all.fa.gz'
    path = Path('reference') / name
    sha, n, size = DATA[kind]
    if checksum(path) != sha:
        raise RuntimeError(f'unexpected file: {name}')
    seqs = list(sequences(path))
    assert len(seqs) == n and sum(map(len, seqs)) == size
    meta['source_'+kind] = dict(url=f'https://ftp.ensembl.org/pub/release-113/fasta/danio_rerio/{kind}/{name}',
                                sha256=sha, records=n, letters=size)
    return seqs

def fragments(seqs, n, size):
    rng = random.Random(20261213)
    records = [i for i,s in enumerate(seqs) if len(s) >= size]
    for i in rng.sample(records, n):
        start = rng.randrange(len(seqs[i]) - size + 1)
        yield seqs[i][start:start+size]

def main(group, out):
    out.mkdir(parents=True)
    meta={}
    kind, db, q, count, width = SIZES[group]
    seqs = load(kind, meta)
    write(out, db, 'ds', seqs, 'prot' if kind == 'pep' else 'nucl', meta)
    if group == 'tn':
        seqs = load('pep', meta)
    write(out, q, 'dq', fragments(seqs,count,width), None, meta)
    (out/'inputs.json').write_text(json.dumps(meta,indent=2)+'\n')

if __name__ == '__main__':
    main(sys.argv[1],Path(sys.argv[2]))
