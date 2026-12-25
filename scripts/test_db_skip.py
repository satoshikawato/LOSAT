#!/usr/bin/env python3
"""Check both binaries against the repository's BLAST+ 2.17.0 freezes.

Run at any working directory. This does not regenerate any fixture. The unit tests
separately force cold and warm database paths and test an A-B-A query order.
"""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

ENGINE = Path(__file__).resolve().parents[1] / "LOSAT"
sys.path.insert(0, str(ENGINE / "tests"))
import db_search_fixtures as fixtures  # noqa: E402


ROWS = (
    "db.blastn.mega.6", "db.blastn.task_blastn.6", "db.blastn.dc.6",
    "db.blastn.ungapped.short.6", "db.rm.bn.6", "db.id.blastn.stream.q25.6.v5",
    "db.v4.all.6", "db.residues.fast.6", "db.sc8b.w4.short.6",
    "db.gap.blastx.6", "db.bxfast.def.6",
    "db.tblastn.default.6", "db.tfast.amrf.6",
    "db.tblastx.default.6", "db.id.tblastx.stream.6.v5",
    "db.ps.tk.6", "db.ps.inpssm.it.rnd.it3.e1000.6", "db.phi.6",
    "db.dl.d.6", "db.dl.it3.6", "db.rps.mini.q40.7", "db.rpstbn.win.6",
)


def cases():
    rows = {r["row_id"]: r for r in fixtures.read_manifest()[1]}
    chosen = [rows[key] for key in ROWS]
    if {r["program"] for r in chosen} != set(fixtures.PROGRAMS):
        raise RuntimeError("missing search program")
    for row in chosen:
        if (row["kind"], row["rc"]) != ("ncbi", "0"):
            raise RuntimeError(row["row_id"])
    return chosen


def build(features, destination):
    flags = ["--features", features] if features else []
    subprocess.run(["cargo", "build", "--locked", "--bin", "losat", *flags],
                   cwd=ENGINE, check=True)
    target = Path(os.environ.get("CARGO_TARGET_DIR", "target"))
    destination.parent.mkdir()
    shutil.copy2(ENGINE / target / "debug" / "losat", destination)


def main():
    rows = cases()
    print(f"selected {len(rows)} frozen cases from {len(fixtures.PROGRAMS)} programs", flush=True)
    if sys.argv[1:] == ["--list"]:
        print("\n".join(ROWS))
        return
    fixtures.no_core_dumps()
    fixtures.refuse_engine_ncbirc()
    with tempfile.TemporaryDirectory(prefix="losat-index-") as tmp:
        folder = Path(tmp)
        env = fixtures.ncbi_env(fixtures.clean_env(dict(os.environ), tmp))
        baseline, indexed = folder / "old" / "losat", folder / "new" / "losat"
        if len(sys.argv) == 4 and sys.argv[1] == "--binaries":
            for source, dest in zip(sys.argv[2:], (baseline, indexed)):
                dest.parent.mkdir()
                shutil.copy2(Path(source).resolve(strict=True), dest)
        else:
            build("", baseline)
            build("experimental-db-skip", indexed)
        failed = []
        for r in rows:
            for label, exe in (("control", baseline), ("index", indexed)):
                status, detail = fixtures.check_row(r, exe, 1, env)
                print(r["row_id"], label, status, detail[:350], flush=True)
                if status != "same":
                    failed.append((r["row_id"], label, status))
        if failed:
            raise SystemExit(f"fixture failures: {failed}")
        print(f"{2 * len(rows)} comparisons passed")


if __name__ == "__main__":
    main()
