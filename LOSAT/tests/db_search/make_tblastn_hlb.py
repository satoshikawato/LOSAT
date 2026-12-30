#!/usr/bin/env python3
"""Builds the nucleotide databases of the rows db.hlb.tn.* (line DBID hlb, step 2e) in tests/db_search/multidb/.

Usage: make_tblastn_hlb.py MAKEBLASTDB   (writes multidb/{xnN,vnN,s140nN,bnP,bnU}.fa and their databases)

Each is a back-translation of a protein set of the rows db.hlb.bp.* / db.hlb.ps.* (multidb/xpP, vpP, pP, pU): one fixed
codon per residue (frame +1 is the protein), and `NP_` becomes `NM_` in the definition lines.
- O2 (a weak id): `xnN` (`gi|5201|ref|NM_100001.1|`, 900 bases, of xpP) and `vnN` (`ref|NM_100001|`, 420 bases, of vpP).
  With `-db "xnN vnN"` vnN is database sequence 0 and xnN sequence 1.
- O3u (one exact id in two volumes): `s140nN` (`gi|5195|ref|NM_100001.1|`, 420 bases: the 140 residues of pP's second
  record with the last 45 reversed), `bnP` (of pP: `ref|NM_100000.1|` and `ref|NM_100001.1|`, 420 bases each) and `bnU`
  (of pU, three records without ids). With `-db "s140nN bnP bnU"` the subject is database sequence 1, the holder 5.
`-dbtype nucl -parse_seqids` (bnU without `-parse_seqids`), makeblastdb 2.17.0, run in multidb/ (the title is the
FASTA's name).
"""
import os
import subprocess
import sys

MULTIDB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "multidb")
CODON = dict(A='GCT', R='CGT', N='AAC', D='GAC', C='TGC', Q='CAG', E='GAA', G='GGT', H='CAC', I='ATC', L='CTG',
             K='AAA', M='ATG', F='TTC', P='CCG', S='TCT', T='ACC', W='TGG', Y='TAC', V='GTT', X='NNN')
SETS = {'xpP': 'xnN', 'vpP': 'vnN', 'pP': 'bnP', 'pU': 'bnU'}
PARSED = {'xnN': True, 'vnN': True, 's140nN': True, 'bnP': True, 'bnU': False}


def records(name):
    recs = []
    for line in open(os.path.join(MULTIDB, name + '.fa')):
        line = line.rstrip('\n')
        if line.startswith('>'):
            recs.append([line, ''])
        else:
            recs[-1][1] += line.strip()
    return recs


def write(name, recs):
    with open(os.path.join(MULTIDB, name + '.fa'), 'w') as out:
        for head, prot in recs:
            nt = ''.join(CODON[a] for a in prot)
            out.write(head + '\n')
            for i in range(0, len(nt), 60):
                out.write(nt[i:i + 60] + '\n')


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    for src, dst in SETS.items():
        write(dst, [(head.replace('NP_', 'NM_'), prot) for head, prot in records(src)])
    held = records('pP')[1][1]
    assert len(held) == 140, len(held)
    write('s140nN', [('>gi|5195|ref|NM_100001.1| stitle holder of 140 letters, the last 45 reversed',
                      held[:95] + held[95:][::-1])])
    for name, parsed in PARSED.items():
        cmd = [sys.argv[1], '-in', name + '.fa', '-dbtype', 'nucl', '-out', name]
        if parsed:
            cmd.append('-parse_seqids')
        subprocess.run(cmd, cwd=MULTIDB, check=True, stdout=subprocess.DEVNULL)


if __name__ == '__main__':
    main()
