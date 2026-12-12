"""Reproducible random data carrying planted matches. No sequence downloads."""
import hashlib
import os
import json
from pathlib import Path
import random
import subprocess
import sys
import time

BASE = 12122026
# Additional high-load series. Query count and subject count, respectively.
# FASTA prefixes, planted variants and RNG seeds are shared with the primary run.
LARGE = os.environ.get('BENCH_SERIES') == 'large'
COUNTS = {
    'mega': (48000, 600000), 'dc': (16000, 500000),
    'nucl': (8000, 200000), 'rm': (8000, 200000), 'short': (20000, 50000),
    'p': (2000, 40000), 'pf': (12000, 40000), 'ps': (12000, 80000),
    'x': (1024, 48000), 'xf': (3000, 48000),
    'tn': (1024, 24000), 'tf': (2400, 24000), 'tx': (768, 16384),
    'psi': (512, 24000), 'tpssm': (384, 24000),
}
AA = b'ACDEFGHIKLMNPQRSTVWY'
DNA = b'ACGT'
TRIPLETS = b'GCT TGT GAT GAA TTT GGT CAT ATT AAA CTT ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT'.split()
CODE = dict(zip(AA, TRIPLETS))

def checksum(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def write(out, name, prefix, seqs, kind, data):
    path = out / (name + '.fa')
    letters = 0
    with path.open('wb') as dst:
        for n, seq in enumerate(seqs, 1):
            letters += len(seq)
            dst.write(b'>' + prefix.encode() + str(n-1).encode() + b'\n')
            for a in range(0, len(seq), 80):
                dst.write(seq[a:a+80] + b'\n')
    meta = data[name] = dict(letters=letters, records=n, sha256=checksum(path))
    if kind:
        cmd = ['makeblastdb','-dbtype',kind,'-in',str(path),'-out',str(out/name),'-blastdb_version','5']
        begin = time.perf_counter()
        proc = subprocess.run(cmd, text=True, capture_output=True)
        meta.update(makeblastdb=cmd, seconds=time.perf_counter()-begin, log=proc.stdout+proc.stderr)
        if proc.returncode: raise RuntimeError(meta['log'])
        meta['components'] = {p.name:checksum(p) for p in sorted(out.glob(name+'.*')) if p != path}
    print('INPUT', name, n, letters, meta['sha256'], flush=True)

def encode(seq):
    return b''.join(CODE[x] for x in seq)

def variant(src, abc, seed, step):
    rng = random.Random(BASE+seed)
    for i,s in enumerate(src):
        if i%4 == 0:
            yield s
        elif i%4 == 3:
            yield bytes(rng.choices(abc, k=len(s)))
        else:
            v=bytearray(s)
            for j in range(i%step, len(v), step):
                v[j]=rng.choice(abc)
            yield bytes(v)

def make(group, out):
    out.mkdir(exist_ok=True,parents=True)
    meta = {}
    def put(*args):
        write(out, *args, meta)
    if group in ['mega','nucl','short','dc','rm']:
        rng = random.Random(BASE)
        m = {'mega':300000,'nucl':100000,'rm':100000,'dc':100000,'short':25000}[group]
        q = 32000 if group=='mega' else 5000
        if LARGE: q, m = COUNTS[group]
        trans = bytes(DNA[i%4] for i in range(256))
        src = [rng.randbytes(480).translate(trans) for _ in range(m)]
        put('nt','n',src,'nucl')
        if group == 'short':
            put('nq','nq', (s[70:94] for s in src[:q if LARGE else 10000]),None)
        else:
            put('nq','nq',variant(src[:q],DNA,3,13 if group=='mega' else 9),None)
    else:
        rng=random.Random(BASE+1)
        total = COUNTS[group][1] if LARGE else 16000
        seq=[bytes(rng.choices(AA,k=240)) for _ in range(total)]
        if group in ('tn','tf','tx','tpssm'):
            count=4096 if group=='tx' else 10000
            if LARGE: count = total
            put('tnt','td',(encode(s) for s in seq[:count]),'nucl')
        if group not in ('tn','tf','tx'):
            put('prot','prot',seq,'prot')
        n={'p':1200,'pf':8000,'ps':3000,'x':512,'xf':1500,'tn':512,'tf':1200,
           'tx':192,'psi':384}.get(group,384)
        if LARGE: n = COUNTS[group][0]
        v = list(variant(seq[:n],AA,5,7))
        if group in ('x','xf','tx'):
            put('xq','xq',(encode(s) for s in v),None)
        elif group=='ps':
            put('pq','pep',(s[:24] for s in v),None)
        else:
            put('pq','pq',v,None)
    return meta

if __name__=='__main__':
    out=Path(sys.argv[2])
    result=make(sys.argv[1],out)
    (out/'inputs.json').write_text(json.dumps(result,indent=2)+'\n')
