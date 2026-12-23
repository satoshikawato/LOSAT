#!/usr/bin/env python3
"""Write the FASTA of the `db.x1bq.qcovgrp.*` rows (line PAUD-D1B, item D1b-QCOVGRP, 2026-12-24).

Queries P0, P1, X, M, Y (`qcovgrp_q.fna`), searched with `-task megablast -strand minus -xdrop_ungap 1e10`: the
concatenated query is P0- # P1- # X- # M- # Y- # (the geometry of the `rneg` rows, `db.x1bq.rneg.*`, with X of 150
letters instead of 30). Subject B (`qcovgrp_b.fna`): B[0] at the P0-|P1- sentinel, P1- all mismatches, X-[:30] exact
(the seed), X-[30:] net zero, M- all mismatches, Y-[:450] exact: the exact walk wraps its Int4 sum at both sentinel
pairs and the greedy start (the middle of the ungapped hit) falls past X's context, so X gets a gapped class N HSP on
Y-'s letters (B offsets 244..347). Subject A (`qcovgrp_a.fna`): X- whole at A offsets 220..370 (a normal X HSP,
score 150 above the class N HSP's ~103, covering its subject range), with P0- and P1- exact to its left so that its
walk does not wrap. Both records are `>sdup copy`: with `-parse_seqids` the two databases hold the same id, so X's
HSPs on A and on B are one subject group of `qcovs` and `qcovus`.

The databases are `makeblastdb -dbtype nucl -parse_seqids -in tests/db_search/x1bq/qcovgrp_<a|b>.fna -out
tests/db_search/x1bq/qcovgrp_<a|b>` (NCBI BLAST+ 2.17.0, run from `LOSAT/`); they hold the creation date in their
index files, so the frozen outputs need the committed files, not a new run of this script.

usage: make_qcovgrp.py [--out LOSAT/tests/db_search/x1bq]"""
import os
import random
import sys


def main(out):
    rng = random.Random(20261223)
    rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
    rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
    mm = lambda s: s.translate(str.maketrans('ACGT', 'CGTA'))
    zero_net = lambda s: ''.join(mm(c) if i % 3 == 0 else c for i, c in enumerate(s))
    wrap = lambda s: '\n'.join(s[i:i + 70] for i in range(0, len(s), 70))
    P0m, P1m, Xm, Mm, Ym = rnd(60), rnd(60), rnd(150), rnd(30), rnd(560)
    MY = 450
    B = 'A' + mm(P1m) + 'A' + Xm[:30] + zero_net(Xm[30:]) + 'A' + mm(Mm) + 'A' + Ym[:MY] + mm(Ym[MY:MY + 40])
    A = rnd(98) + P0m + 'A' + P1m + 'A' + Xm + rnd(60)
    with open(os.path.join(out, 'qcovgrp_q.fna'), 'w') as f:
        for name, m in [('P0', P0m), ('P1', P1m), ('X', Xm), ('M', Mm), ('Y', Ym)]:
            f.write('>%s\n%s\n' % (name, wrap(rc(m))))
    with open(os.path.join(out, 'qcovgrp_a.fna'), 'w') as f:
        f.write('>sdup copy\n%s\n' % wrap(A))
    with open(os.path.join(out, 'qcovgrp_b.fna'), 'w') as f:
        f.write('>sdup copy\n%s\n' % wrap(B))
    print('A', len(A), 'B', len(B), 'Xm in A at', A.index(Xm), 'Y run in B at', B.index(Ym[:MY]))


if __name__ == '__main__':
    args = sys.argv[1:]
    if args[:1] == ['--out'] and len(args) == 2:
        main(args[1])
    elif not args:
        main(os.path.dirname(os.path.abspath(__file__)))
    else:
        sys.exit(__doc__.rsplit('\n', 1)[-1])
