#!/usr/bin/env python3
"""Line DBID item pdbblank (review 8 B1 and O2, 2026-12-27): the lookup of a blank pdb chain's id gives a sequence
whose own reads would write to stderr.

Writes, from LOSAT/ (`python3 tests/db_search/kb12i/make_pv7.py NCBI_BIN`, NCBI_BIN the directory of NCBI BLAST+
2.17.0's makeblastdb), the version 5 protein database pv7 of pv6's records (pv6.faa, make_pv6.py), with two changes in
C (pdb|1ABC|A), the sequence that the lookup of B's id pdb|1ABC| gives:
- its taxid is 99990 (pv7.taxid_map; 562 for A and B), the last entry of tests/seqdb/taxdb/taxdb.tsv: with
  BLASTDB=tests/seqdb/taxdb/offset_last_past_end a read of its names writes `Offset error at end of taxdb file.`;
- its title is a UTF8String (tag 0x0c) in pv7.phr where makeblastdb writes a VisibleString (0x1a), the length the
  same: a read of its definition lines writes the warning (803.10).
A hit on B alone makes NCBI read B's record and not C's, so NCBI writes neither.
"""

import os
import subprocess
import sys

from make_nv4 import HERE

TITLE = b"chain A"


def main(ncbi_bin):
    with open(os.path.join(HERE, "pv7.taxid_map"), "w") as f:
        f.write("1ABC_A 99990\nAAA00001.1 562\nAAA00001 562\n")
    work = os.path.join(HERE, "work")
    os.makedirs(work, exist_ok=True)
    env = {"PATH": "/usr/bin:/bin", "HOME": work, "BLAST_USAGE_REPORT": "false"}
    subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", "pv6.faa", "-dbtype", "prot", "-parse_seqids",
                    "-blastdb_version", "5", "-title", "pv7", "-out", "pv7", "-taxid_map", "pv7.taxid_map"],
                   check=True, cwd=HERE, env=env, stdout=subprocess.DEVNULL)
    os.rmdir(work)
    header = os.path.join(HERE, "pv7.phr")
    with open(header, "rb") as f:
        data = f.read()
    text = bytes([len(TITLE)]) + TITLE
    if data.count(b"\x1a" + text) != 1:
        raise SystemExit("pv7.phr: C's title is not there once")
    with open(header, "wb") as f:
        f.write(data.replace(b"\x1a" + text, b"\x0c" + text))


if __name__ == "__main__":
    main(sys.argv[1])
