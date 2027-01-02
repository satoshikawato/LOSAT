"""Writes the inputs of the databases `nia` and `nib` of dbmaskt/ (README.md, `dbmaskt/`): two sequences of the
id `nid1`, aligned to `ni_q.fna` in frames 1/-3 (`ni_qp.faa`: that query's frame 1, for TBLASTN), and the mask of
one base of each (0-based base 61).

usage: make_dbmaskt_nident.py DIR
"""

import random
import sys
from pathlib import Path

OTHER = {"TTT": "TAC", "ATT": "GTG"}  # F over Y, I over V: positive scores without an identity


def main() -> None:
    out = Path(sys.argv[1])
    rng = random.Random(20270101)
    query = [rng.choice(("TTT", "ATT")) for _ in range(40)]
    subject = [OTHER[codon] for codon in query]
    other = [query[i] if i in (3, 4, 30) else codon for i, codon in enumerate(subject)]

    def write(name: str, header: str, codons: list[str], middle: str, minus: bool) -> None:
        letters = "".join([*codons[:20], middle, *codons[20:]])
        if minus:
            letters = "C" + letters.translate(str.maketrans("ACGT", "TGCA"))[::-1] + "CC"
        (out / name).write_text(f">{header}\n{letters}\n", encoding="ascii")

    write("ni_q.fna", "niq query", query, "ATG", False)
    residues = ["F" if codon == "TTT" else "I" for codon in query]
    (out / "ni_qp.faa").write_text(f">niq ni_q.fna in frame 1\n{''.join([*residues[:20], 'M', *residues[20:]])}\n",
                                   encoding="ascii")
    write("ni_a.fna", "nid1 another sequence of the same id", other, "GCA", True)
    write("ni_b.fna", "nid1 one identical residue, a base of its codon masked", subject, "ATG", True)
    (out / "ni.asnt").write_text(
        'Blast-db-mask-info ::= {\n  algo-id 2,\n  algo-program dust,\n  algo-options "ni",\n  masks {\n    masks {\n'
        "      packed-int {\n        {\n          from 61,\n          to 61,\n          id local str \"nid1\"\n"
        "        }\n      }\n    },\n    more FALSE\n  }\n}\n",
        encoding="ascii",
    )


if __name__ == "__main__":
    main()
