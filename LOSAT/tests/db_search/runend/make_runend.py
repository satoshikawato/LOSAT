#!/usr/bin/env python3
"""Line RG-XT item X7-2h-U12: the queries of the rows `db.runend.*` (README.md of `tests/db_search`, section
"Batches after the run's end"), and line WPUB SORT: those of the rows `db.sortjoin.<program>.end.*` (same README.md,
"Two records that match, in a run that a load ends").

Writes, from LOSAT/ (`python3 tests/db_search/runend/make_runend.py`), the query files of `tests/db_search/runend/`
from the records of other fixtures (each copied byte for byte, or a record of two records' letters): the first query
of `multidb/mix2_qc.faa` (`multidb/mix2_q.fna`) hits `ids/noacc_v5` (`multidb/nnp`) alone, and the second looks the
parsed Seq-id of `multidb/pa` (`multidb/na`) up in a list with that database without an accession table, which stops
NCBI's prefetch or, with `PRE_FETCH_SEQS_LIMIT=0`, throws at its report's load and ends NCBI's run; the third query
reads a database of `tchar/` (README.md, section "Titles with bytes outside the visible ASCII range"):

- `q_cu2.faa`: mix2_qc's two queries, then `tchar/tc_qu8.faa`'s qu2 (`tc_u85_p`'s titles: 0xE9 and a UTF8String header);
- `q_mz.faa`: mix2_qc's two queries, then `tchar/tc_qv5z.faa`'s z1 (`tc_v5z_p`'s `lcl|` id with 0xE9);
- `q_ca.faa` / `q_ma.fna`: mix2_qc's (mix2_q's) two queries, then FAM's family A (`tchar/tc_qaba`'s first query:
  `tc_fam5`'s titles with 0xE9);
- `q_cpa.faa`: mix2_qc's first query, then one query `pc` of mix2_qc's second query's letters followed by FAM A's
  (its report's `Hit`s of FAM A come after the one whose load throws);
- `q_mw.fna`: mix2_q's two queries, then `tchar/tc_qv5.fna`'s w1 (`tc_v5_n`'s parsed subject with 0xE9);
- `q_txsrc.fna` (the twin of `ids/ndupg_q.faa`, row `db.runend.tx.src.0`): `ids/ndup_q.fna`'s ndq (the letters of
  `ids/ndupe`'s accession, whose lookup throws in a list with `multidb/nnp`), then one query `nb3` of `ids/ndupg.fna`'s
  letters (the copies of `gi|9006|`, which only its report shows);
- `q_nhpa.fna`: `ids/nsort_q4.fna`'s q0, which hits nothing at `-evalue 1e-10`, then one query `pa` of FAM A's
  letters followed by the first 90 of mix2_q's second query (its load throws after the rows of FAM A);
- `q_ejp.faa` / `q_ejn.fna`: `t5/thr_qy.faa`'s (`t5/thr_nqy.fna`'s) two queries, then `ids/psort_q.faa`'s
  (`ids/nsort_q.fna`'s);
- `q_ejx.fna` / `q_ejt.faa`: `ids/ndup_q.fna`'s ndq (`ids/pdup_q.faa`'s pdq), then `ids/nsort_q.fna`'s
  (`ids/psort_q.faa`'s) query;
- `q_ejf.faa`: pdq, then `ids/pfound_q4.faa`'s query;
- `q_ejx_one.fna` / `q_ejf_one.faa`: the letters of `q_ejx.fna`'s (`q_ejf.faa`'s) two queries as one query.
"""

import os

HERE = os.path.dirname(os.path.abspath(__file__))
SEARCH = os.path.dirname(HERE)


def records(path, first, end):
    """The records `first` to `end` (exclusive, counted from 0) of the FASTA file `path` (under
    `tests/db_search/`), each as its bytes."""
    text = open(os.path.join(SEARCH, path), "rb").read()
    parts = [b">" + part for part in text.split(b">")[1:]]
    return parts[first:end]


def letters(record):
    """The letters of the FASTA record `record`, on one line."""
    return b"".join(record.split(b"\n")[1:])


def main():
    qc, q = "multidb/mix2_qc.faa", "multidb/mix2_q.fna"
    famA = records("tchar/tc_qaba.faa", 0, 1)[0]
    pair_p, pair_n = records("ids/psort_q.faa", 0, 1), records("ids/nsort_q.fna", 0, 1)
    pdq, ndq = records("ids/pdup_q.faa", 0, 1), records("ids/ndup_q.fna", 0, 1)
    pq4 = records("ids/pfound_q4.faa", 0, 1)
    queries = {
        "q_cu2.faa": records(qc, 0, 2) + records("tchar/tc_qu8.faa", 1, 2),
        "q_mz.faa": records(qc, 0, 2) + records("tchar/tc_qv5z.faa", 1, 2),
        "q_ca.faa": records(qc, 0, 2) + [famA],
        "q_cpa.faa": records(qc, 0, 1)
        + [b">pc mix2_c then famA\n" + letters(records(qc, 1, 2)[0]) + letters(famA) + b"\n"],
        "q_ma.fna": records(q, 0, 2) + records("tchar/tc_qaba.fna", 0, 1),
        "q_mw.fna": records(q, 0, 2) + records("tchar/tc_qv5.fna", 0, 1),
        "q_txsrc.fna": records("ids/ndup_q.fna", 0, 1)
        + [b">nb3 the letters of ndupg\n" + letters(records("ids/ndupg.fna", 0, 1)[0]) + b"\n"],
        "q_nhpa.fna": records("ids/nsort_q4.fna", 0, 1)
        + [
            b">pa famA then mix2_u2\n"
            + letters(records("tchar/tc_qaba.fna", 0, 1)[0])
            + letters(records(q, 1, 2)[0])[:90]
            + b"\n"
        ],
        "q_ejp.faa": records("t5/thr_qy.faa", 0, 2) + pair_p,
        "q_ejn.fna": records("t5/thr_nqy.fna", 0, 2) + pair_n,
        "q_ejx.fna": ndq + pair_n,
        "q_ejx_one.fna": [b">ndq_nsq1 one query\n" + letters(ndq[0]) + letters(pair_n[0]) + b"\n"],
        "q_ejt.faa": pdq + pair_p,
        "q_ejf.faa": pdq + pq4,
        "q_ejf_one.faa": [b">pdq_pq4 one query\n" + letters(pdq[0]) + letters(pq4[0]) + b"\n"],
    }
    for name, parts in queries.items():
        open(os.path.join(HERE, name), "wb").write(b"".join(parts))


if __name__ == "__main__":
    main()
