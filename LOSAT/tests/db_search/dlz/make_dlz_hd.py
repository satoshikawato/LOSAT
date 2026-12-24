#!/usr/bin/env python3
"""deltablast `-show_domain_hits` with a domain database whose record NCBI's loader cannot read.

Writes, from LOSAT/ (`python3 tests/db_search/dlz/make_dlz_hd.py`), for each edit EDIT of EDITS the
copy `tests/db_search/dlz/hd/<EDIT>/dg2.*` of the domain database `tests/db_search/dlz/dg2` (version
4) whose header record of OID 2 (`lcl|888 ^A gi|888`, which the domain loader finds first for the
`-db pg2` hit `gi|888`) is edited by `tests/db_search/t5/make_t5.py`'s `HEADER_EDITS[EDIT]`:
`title` (NCBI's `CSerialException`: `unexpected tag: OctetString (4), should be: VisibleString
(26)`), `cut` (the record cut 4 bytes before its end: a `CSerialException::eEOF` in the taxid's
member frame) and `eof` (the record cut after its first byte: the `CEofException` that
`HandleEOF` rethrows, which the search programs' `CATCH_ALL` ends without a post). The base name
stays `dg2`, the name the probes used. No NCBI program is needed: the files are copied and
patched.
"""
import os
import shutil
import sys

HERE = os.path.join("tests", "db_search", "dlz")
EDITS = ("title", "cut", "eof")
# The OID of `lcl|888 ^A gi|888` in `dg2`.
OID = 2


def main():
    sys.path.insert(0, os.path.join("tests", "db_search", "t5"))
    import make_t5

    names = sorted(name for name in os.listdir(HERE) if name.startswith("dg2."))
    assert names, "run from LOSAT/"
    for edit in EDITS:
        out = os.path.join(HERE, "hd", edit)
        os.makedirs(out, exist_ok=True)
        for name in names:
            shutil.copyfile(os.path.join(HERE, name), os.path.join(out, name))
        make_t5.patch_record(os.path.join(out, "dg2"), "p", OID, make_t5.HEADER_EDITS[edit][1])


if __name__ == "__main__":
    main()
