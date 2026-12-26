#!/usr/bin/env python3
"""Line DBID item pdbblank (review 10 S1, 2026-12-27): the warning (803.10) of a lookup in one prefetch with a load
that asks the taxonomy database and whose place to the warning's load is not known.

Writes, from LOSAT/ (`python3 tests/db_search/kb12i/make_pv9.py NCBI_BIN`, NCBI_BIN the directory of NCBI BLAST+
2.17.0's makeblastdb), version 5 protein databases of the four sequences of pv9.faa and the query pq9_gzx.faa (G, Z, X):
- G gb|GGG00003.1|, whose Seq-id handle is packed, so NCBI loads it first;
- Z lcl|zz9 and X pdb|2XYZ| ^A gb|EEE00001.1|, whose handles are not packed: NCBI orders them by the addresses of
  their infos;
- E pdb|2XYZ|B, which the lookup of X's id gives. Its title is a UTF8String (tag 0x0c) in the .phr where makeblastdb
  writes a VisibleString (0x1a), the length the same, so X's load writes the warning. E and X are pv8's (make_pv8.py).
- pv9n (G, Z, E, X; Z of taxid 9606), with BLASTDB=tests/seqdb/taxdb/bad_magic: only Z's load opens the taxonomy
  database, so NCBI writes its error before or after the warning, which changes from run to run: LOSAT refuses.
- pv9o (the same; G and Z of taxid 99990), with offset_last_past_end: G's load writes the offset error, then X's the
  warning, and Z's asks for a taxid that the volume holds: one order, NCBI's bytes.
- pv9g (G, E, X) and pv9z (Z) as one -db, with the taxids and the taxonomy database of pv9o: the volume of Z asks for
  the taxid itself, so its offset error comes before or after the warning: LOSAT refuses.
"""

import os
import random
import subprocess
import sys

from make_nv4 import HERE
from make_pv8 import LETTERS, TITLE, records

IDS = {"g": ["GGG00003.1"], "z": ["zz9"], "e": ["2XYZ_B"], "x": ["EEE00001.1"]}


def main(ncbi_bin):
    rnd = random.Random(2241)
    g, z = ("".join(rnd.choice(LETTERS) for _ in range(n)) for n in (140, 125))
    e, x = list(records(os.path.join(HERE, "pv8.faa")))[3:]
    recs = {"g": ("gb|GGG00003.1| packed", g), "z": ("lcl|zz9 local z", z), "e": e, "x": x}

    def write(name, items):
        with open(os.path.join(HERE, name), "w") as f:
            for title, seq in items:
                f.write(">%s\n%s\n" % (title, "\n".join(seq[k:k + 60] for k in range(0, len(seq), 60))))

    write("pv9.faa", recs.values())
    write("pq9_gzx.faa", [("qg", g), ("qz", z), ("qx", x[1])])
    work = os.path.join(HERE, "work")
    os.makedirs(work, exist_ok=True)
    env = {"PATH": "/usr/bin:/bin", "HOME": work, "BLAST_USAGE_REPORT": "false"}
    for name, members, taxids in (("pv9n", "gzex", {"z": 9606}), ("pv9o", "gzex", {"g": 99990, "z": 99990}),
                                  ("pv9g", "gex", {"g": 99990}), ("pv9z", "z", {"z": 99990})):
        write("work/in.faa", [recs[key] for key in members])
        with open(os.path.join(work, "taxids"), "w") as f:
            f.writelines("%s %d\n" % (seq_id, taxid) for key, taxid in taxids.items() for seq_id in IDS[key])
        subprocess.run([os.path.join(ncbi_bin, "makeblastdb"), "-in", "work/in.faa", "-dbtype", "prot",
                        "-parse_seqids", "-blastdb_version", "5", "-title", name, "-out", name,
                        "-taxid_map", "work/taxids"], check=True, cwd=HERE, env=env, stdout=subprocess.DEVNULL)
        if "e" in members:
            header = os.path.join(HERE, name + ".phr")
            with open(header, "rb") as f:
                data = f.read()
            text = bytes([len(TITLE)]) + TITLE
            if data.count(b"\x1a" + text) != 1:
                raise SystemExit("%s.phr: E's title is not there once" % name)
            with open(header, "wb") as f:
                f.write(data.replace(b"\x1a" + text, b"\x0c" + text))
    for name in ("in.faa", "taxids"):
        os.remove(os.path.join(work, name))
    os.rmdir(work)


if __name__ == "__main__":
    main(sys.argv[1])
