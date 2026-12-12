"""Build deterministic CPU benchmark inputs for the profile searches.

Usage: PROFILE_COUNT=6400 python3 profile_inputs.py OUT
OUT/prot.fa and its NCBI database OUT/prot must already exist. The profile
columns are synthetic, not CDD annotations, and have no biological meaning.
Only untimed dataset preparation invokes NCBI's builders here.
"""
from collections import Counter, defaultdict
import hashlib
import json
import os
from pathlib import Path
import random
import re
import subprocess
import sys
import tempfile
import time

ALPHABET = "ACDEFGHIKLMNPQRSTVWY"
CODES = "-ABCDEFGHIKLMNPQRSTVWXYZU*OJ"
TRIPLETS = dict(zip(ALPHABET, "GCT TGT GAT GAA TTT GGT CAT ATT AAA CTG ATG AAT CCT CAA CGT TCT ACT GTT TGG TAT".split()))


def digest(path):
    with path.open('rb') as f:
        h = hashlib.sha256()
        for b in iter(lambda: f.read(1024 * 1024), b''):
            h.update(b)
        return h.hexdigest()


def sequences(path):
    for record in path.read_text().split('>')[1:]:
        seq = ''.join(record.splitlines()[1:]).strip().upper()
        if seq and set(seq).issubset(ALPHABET):
            yield seq


def write_fasta(path, records, key):
    with path.open('w') as f:
        for i, s in enumerate(records):
            f.write(f'>{key}{i}\n{s}\n')


def alignment(seqs, *, seed=908, fraction=0.2):
    # Exactly eight rows allow every observed column frequency to be
    # represented exactly both in decimal notation and in a double.
    master = next((s for s in seqs if len(set(s)) == 20), seqs[0])
    if len(set(master)) < 20:
        master = master + ''.join(sorted(set(ALPHABET) - set(master)))
    rng = random.Random(seed)
    rows = [master]
    for _ in range(7):
        row = list(master)
        for i in rng.sample(range(len(row)), max(1, int(len(row) * fraction))):
            row[i] = rng.choice(ALPHABET.replace(row[i], ''))
        rows.append(''.join(row))
    return rows


def profile_columns(asn, msa):
    # Read the column-major freqRatios list in the ASN.1 text from
    # psiblast -in_msa -out_pssm. Sample only columns with the same
    # master letter. Reuse the corresponding empirical alignment counts.
    assert len(CODES) == 28 and len(msa) == 8
    assert re.search(r'numRows\s+28\b', asn) and not re.search(r'byRow\s+TRUE', asn)
    field = re.search(r'\bfreqRatios\s*\{((?:\s*\{[^{}]*\}\s*,?)+)\s*\}', asn)
    if not field:
        raise ValueError('freqRatios missing in NCBI checkpoint')
    vals = re.findall(r'\{[^{}]*\}', field.group(1))
    if len(vals) != len(msa[0]) * 28:
        raise ValueError(f'unexpected number of frequency ratios: {len(vals)}')
    banks = defaultdict(list)
    for i, col in enumerate(zip(*msa)):
        counts = Counter(col)
        weighted = ','.join('{%d,10,-3}' % (125 * counts[c]) if counts[c] else '{0,10,0}' for c in CODES)
        ratios = ','.join(''.join(z.split()) for z in vals[28*i:28*(i+1)])
        banks[col[0]].append((weighted, ratios))
    assert set(banks) == set(ALPHABET)
    return banks


def synthetic_smp(number, seq, banks, rng):
    # ASN.1 shape matches tests/fixtures/makeprofiledb/in/d_freqonly.smp.
    # Leave finalData unset: NCBI makeprofiledb constructs each profile's
    # scores, scaled as for its normal frequency-only profile inputs.
    rows = [rng.choice(banks[c]) for c in seq]
    n = len(seq)
    return (f'PssmWithParameters ::= {{ pssm {{ isProtein TRUE, numRows 28, numColumns {n}, byRow FALSE,\n'
            f'query seq {{ id {{ general {{ db "CDD", tag id {number} }} }},\n'
            f'descr {{ title "Synthetic benchmark {number}" }},\n'
            f'inst {{ repr raw, mol aa, length {n}, seq-data ncbieaa "{seq}" }} }},\n'
            'intermediateData {\nweightedResFreqsPerPos {\n' + ',\n'.join(a for a, _ in rows) +
            '\n},\nfreqRatios {\n' + ',\n'.join(b for _, b in rows) +
            '\n},\nnumIndeptObsr {\n' + ','.join(['{7,10,0}'] * n) +
            '\n}\n}\n},\nparams { pseudocount 10, rpsdbparams { matrixName "BLOSUM62" } }\n}\n').encode('ascii')


def score_cardinality(rps):
    # Identical rows include all 28 little-endian i32 scores, including
    # ambiguous letters and stop. The position table has n+1 offsets.
    import struct
    raw = rps.read_bytes()
    magic, count = struct.unpack_from('<II',raw)
    assert magic == 0x1e17 and count > 0
    start = 8 + 4 * (count + 1)
    nrows = struct.unpack_from('<I', raw, start-4)[0]
    stride = 28 * 4
    assert start + nrows * stride <= len(raw)
    ids = {raw[i:i+stride] for i in range(start, start+nrows*stride, stride)}
    return dict(profiles=count, rows=nrows, distinct=len(ids))


def wide_banks(out, proteins, run):
    # Independent batches keep per-checkpoint memory bounded. Calibration
    # uses only 32 synthetic subjects. The actual query and main
    # DB are exactly the large series' inputs.
    result = defaultdict(list)
    with tempfile.TemporaryDirectory(prefix='bank-', dir=out) as tmp:
        directory = Path(tmp)
        write_fasta(directory / 'tiny.fa', proteins[::32][:32], 's')
        run(['makeblastdb','-dbtype','prot','-in','tiny.fa','-out','tiny'], directory)
        for i in range(32):
            source = ''.join(proteins[32*i:32*i+32])
            assert len(source) == 7680
            rows = alignment([source],seed=2908+i,fraction=0.45)
            write_fasta(directory / 'msa.fa', rows, 'm')
            run(['psiblast','-in_msa','msa.fa','-db','tiny','-out_pssm','chunk.pssm',
                 '-num_iterations','1','-outfmt','6','-num_threads','1','-out','hits'],directory)
            columns=profile_columns((directory/'chunk.pssm').read_text(), rows)
            for c,v in columns.items():
                result[c].extend(v)
    assert sum(map(len,result.values())) == 245760
    return result


def main(folder):
    out = Path(folder).resolve()
    count = int(os.getenv('PROFILE_COUNT', '6400'))
    if count < 1:
        raise ValueError('PROFILE_COUNT must be positive')
    start = time.monotonic()
    meta = {'source': 'synthetic profile columns sampled from a synthetic 8-row MSA, not CDD',
            'requested_profiles': count, 'commands': [], 'files': {}}

    def run(args, cwd):
        t0 = time.monotonic()
        result = subprocess.run(args, cwd=cwd, capture_output=True, text=True)
        meta['commands'].append(dict(command=args, elapsed_s=round(time.monotonic()-t0, 5),
                                     exit=result.returncode, stdout=result.stdout[-2000:],
                                     stderr=result.stderr[-2000:]))
        if result.returncode:
            print(result.stdout[-2000:], result.stderr[-2000:], file=sys.stderr)
            result.check_returncode()
        return result.stdout

    try:
        proteins = list(dict.fromkeys(sequences(out / 'prot.fa')))
        if not proteins:
            raise ValueError('no unambiguous synthetic protein records')
        profiles = proteins[:count]
        meta['profiles'] = len(profiles)
        meta['profile_letters'] = sum(map(len, profiles))
        # One unique synthetic target per profile. Preserve a mix of queries
        # with and without hits when the source database is larger.
        samples = profiles[::2][:384] + proteins[len(profiles):len(profiles)+128]
        samples = samples[:min(len(profiles), 512)]
        translated = [ ''.join(TRIPLETS[c] for c in s) for s in samples[:128] ]
        delta = profiles[:96]
        if os.environ.get('BENCH_SERIES') == 'large':
            if os.environ.get('PROFILE_VOLUME') == '20000':
                delta = profiles[:192]
            else:
                samples = profiles[::2][:768] + proteins[len(profiles):len(profiles)+256]
                translated = [''.join(TRIPLETS[c] for c in s) for s in samples[:256]]
        msa = alignment(proteins)
        token = proteins[0][12:15]
        assert len(token) == 3
        phi = [s for s in proteins if token in s][:96]
        (out/'phi.pat').write_text('ID  Synthetic\nPA  ' + '-'.join(token) + '\n')
        for name, records in [('msa', msa), ('phi', phi), ('deltaq', delta),
                              ('rpsq', samples), ('rpstq', translated)]:
            write_fasta(out / (name + '.fa'), records, name)
            meta[name] = {'count': len(records), 'letters': sum(map(len, records))}
        print('profile inputs', meta, flush=True)
        run(['psiblast', '-version'], out)
        run(['makeprofiledb', '-version'], out)
        run(['psiblast', '-in_msa', 'msa.fa', '-db', 'prot', '-out_pssm', 'seed.pssm',
             '-num_iterations', '1', '-outfmt', '6', '-num_threads', '1', '-out', 'seed.out'], out)
        banks = profile_columns((out / 'seed.pssm').read_text(), msa)
        if os.environ.get('PROFILE_VARIANTS') == 'wide':
            banks = wide_banks(out, proteins, run)
        meta['source_columns'] = sum(map(len, banks.values()))
        # Raw SMPs are disposable. Record their ordered aggregate digest.
        rng = random.Random(621940)
        with tempfile.TemporaryDirectory(prefix='smp-', dir=out) as tmp:
            temp = Path(tmp)
            source = hashlib.sha256()
            total = 0
            with (temp / 'profiles.lst').open('w') as listing:
                for i, seq in enumerate(profiles):
                    raw = synthetic_smp(i+10000001, seq, banks, rng)
                    filename = f's{i:06d}.smp'
                    (temp / filename).write_bytes(raw)
                    print(filename, file=listing)
                    source.update(raw)
                    total += len(raw)
            meta.update(smp_bytes=total, smp_sha256=source.hexdigest())
            print('starting NCBI makeprofiledb', len(profiles), total, flush=True)
            run(['makeprofiledb', '-in', 'profiles.lst', '-dbtype', 'delta',
                 '-out', str(out/'profiledb'), '-title', 'Synthetic',
                 '-max_smp_vol', os.getenv('PROFILE_VOLUME', '2500'), '-blastdb_version', '5'], temp)
        info = run(['blastdbcmd','-db','profiledb','-info'], out)
        print(info, flush=True)
        desc = re.search(r'([0-9,]+) sequences?;\s*([0-9,]+) total', info)
        if desc and [int(v.replace(',', '')) for v in desc.groups()] != [len(profiles),meta['profile_letters']]:
            raise ValueError('profile database size does not match the synthetic source')
        for suffix in ('rps','loo','freq','wcounts','obsr'):
            if not any(out.glob(f'profiledb*.{suffix}')):
                raise ValueError('missing profile file: ' + suffix)
        meta['score_rows'] = {f.name:score_cardinality(f) for f in sorted(out.glob('profiledb*.rps'))}
        print('RPS row cardinality', meta['score_rows'])
        meta['status'] = 'ok'
    except Exception as error:
        meta['status'] = 'error'
        meta['error'] = str(error)
        raise
    finally:
        names = ['prot.fa','rpsq.fa','rpstq.fa','deltaq.fa','msa.fa','phi.fa','phi.pat','seed.pssm']
        names += sorted(p.name for p in out.glob('profiledb.*'))
        for name in names:
            path = out / name
            if path.is_file():
                meta['files'][name] = {'bytes': path.stat().st_size, 'sha256': digest(path)}
        meta['elapsed_s'] = round(time.monotonic()-start, 4)
        (out / 'profile-meta.json').write_text(json.dumps(meta, indent=2)+'\n')


if __name__ == '__main__':
    main(sys.argv[1])
