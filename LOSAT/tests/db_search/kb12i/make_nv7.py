#!/usr/bin/env python3
"""Line WQA, WALK-F2 (PR #2426, 2026-12-27): pv7 (make_pv7.py) for BLASTN.

Writes, from LOSAT/ (`python3 tests/db_search/kb12i/make_nv7.py NCBI_BIN`, NCBI_BIN the directory of NCBI BLAST+
2.17.0's makeblastdb), the version 5 nucleotide database nv7 of nv6's records (nv6.fna, make_pv6.py), with pv7's two
changes in C (pdb|1ABC|A), the sequence that the lookup of B's id pdb|1ABC| gives: the taxid 99990 (pv7.taxid_map) and
a UTF8String title in nv7.nhr.
"""

import os
import subprocess
import sys

from make_nv4 import HERE
from make_pv7 import TITLE


def main(ncbi_bin):
    work = os.path.join(HERE, "work")
    os.makedirs(work, exist_ok=True)
    env = {"PATH": "/usr/bin:/bin", "HOME": work, "BLAST_USAGE_REPORT": "false"}
    subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", "nv6.fna", "-dbtype", "nucl", "-parse_seqids",
                    "-blastdb_version", "5", "-title", "nv7", "-out", "nv7", "-taxid_map", "pv7.taxid_map"],
                   check=True, cwd=HERE, env=env, stdout=subprocess.DEVNULL)
    os.rmdir(work)
    header = os.path.join(HERE, "nv7.nhr")
    with open(header, "rb") as f:
        data = f.read()
    text = bytes([len(TITLE)]) + TITLE
    if data.count(b"\x1a" + text) != 1:
        raise SystemExit("nv7.nhr: C's title is not there once")
    with open(header, "wb") as f:
        f.write(data.replace(b"\x1a" + text, b"\x0c" + text))


if __name__ == "__main__":
    main(sys.argv[1])
