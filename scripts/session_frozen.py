#!/usr/bin/env python3
"""Check the CLI and experimental Rust session against existing NCBI 2.17.0 freezes.

Run from the repository root with --losat and --probe. No oracle is regenerated.
Each JSON line describes one comparison. Nonzero exit means at least one failed.
The session accepts FASTA and emits outfmt 6. Two CLI-only rows have independent
FASTA/outfmt 6 counterparts, each with its own original NCBI bytes and arguments.
"""

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ENGINE = Path(__file__).resolve().parents[1] / "LOSAT"
sys.path.insert(0, str(ENGINE / "tests"))
import db_search_fixtures as fixtures  # noqa: E402

# NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_usage_report.cpp:195-220
# Reuse the environment, word mapping, compressed RPS databases and freeze files
# of the repository's db_search_fixtures harness for offline comparison.
CLI_ROWS = (
    "db.blastn.mega.6", "db.blastn.task_blastn.6", "db.blastn.dc.6",
    "db.blastn.ungapped.short.6", "db.rm.bn.6", "db.id.blastn.stream.q25.6.v5",
    "db.v4.all.6", "db.residues.fast.6", "db.sc8b.w4.short.6",
    "db.gap.blastx.6", "db.bxfast.def.6",
    "db.tblastn.default.6", "db.tfast.amrf.6",
    "db.tblastx.default.6", "db.id.tblastx.stream.6.v5",
    "db.ps.tk.6", "db.ps.inpssm.it.rnd.it3.e1000.6", "db.phi.6",
    "db.dl.d.6", "db.dl.it3.6", "db.rps.mini.q40.7", "db.rpstbn.win.6",
)
FASTA_ROWS = {
    "db.ps.inpssm.it.rnd.it3.e1000.6": "db.ps.it.it3.tk.6",
    "db.rps.mini.q40.7": "db.rps.mini.win20.6",
}
THREADS = 2


def cases():
    manifest = {row["row_id"]: row for row in fixtures.read_manifest()[1]}
    for route in ("cli", "session"):
        keys = CLI_ROWS if route == "cli" else [FASTA_ROWS.get(k, k) for k in CLI_ROWS]
        rows = [manifest[key] for key in keys]
        if len(set(keys)) != 22 or {r["program"] for r in rows} != set(fixtures.PROGRAMS):
            raise ValueError("incomplete frozen case set")
        for row in rows:
            if (row["kind"], row["rc"], row["files"]) != ("ncbi", "0", ""):
                raise ValueError(row["row_id"])
            yield route, row


def probe_command(probe, row, output):
    args = fixtures.search_argv(row)
    if args[::2][:2] != ["-db", "-query"] or args[-2:] != ["-outfmt", "6"]:
        raise ValueError(f"unexpected session arguments {args}")
    extra = args[4:-2]
    if "-phi_pattern" in extra:
        i = extra.index("-phi_pattern")
        extra = ["--session-phi", extra[i + 1], *extra[:i], *extra[i + 2:]]
    # One frozen CLI invocation is a single logical request. Its warnings
    # and query numbers belong to this specific record grouping.
    return [str(probe), "whole", row["program"], args[1], args[3], str(output),
            str(THREADS), "8", "65536", *extra]


def expected(row):
    key = fixtures.frozen_id(row)
    report = (fixtures.FROZEN / f"{key}.out").read_bytes()
    path = fixtures.FROZEN / f"{key}.err"
    diag = path.read_bytes() if path.exists() else b""
    if (fixtures.sha256(report) != row["stdout_sha256"]
            or len(report) != int(row["stdout_bytes"])
            or (fixtures.sha256(diag) if diag else "") != row["stderr_sha256"]
            or path.exists() != bool(row["stderr_sha256"])):
        raise ValueError("freeze does not match the manifest")
    effective = min(THREADS, fixtures.online_cpus())
    counts = fixtures.thread_counts(key)
    if effective > 1 and counts:
        if effective not in counts:
            raise ValueError(f"no {effective}-thread freeze")
        rc, report, diag = fixtures.read_threads_freeze(key, effective)
        if rc:
            raise ValueError("thread-specific oracle has a nonzero status")
    words = fixtures.losat_wording.losat_output_bytes
    return words(report), words(diag)


def check_session(probe, row, work, env):
    expected_out, expected_diag = expected(row)
    output = work / f"{row['row_id']}.out"
    command = probe_command(probe, row, output)
    db_dir = None
    try:
        if fixtures.rps_cell(row["db"]) is not None:
            db_dir = fixtures.inflate_rps(row["db"], fixtures.rps_dir_token(row))
            run_env = fixtures.rps_env(row, env, db_dir)
        else:
            run_env = fixtures.row_env(row, env)
        run = subprocess.run(command, cwd=fixtures.row_cwd(row), env=run_env,
                             capture_output=True, timeout=fixtures.TIMEOUT)
    finally:
        if db_dir is not None:
            shutil.rmtree(db_dir, ignore_errors=True)
    if run.returncode:
        return {"status": "error", "rc": run.returncode,
                "detail": run.stderr.decode(errors="replace")[:300]}
    actual_out = output.read_bytes()
    actual_diag = Path(str(output) + ".diag").read_bytes()
    differences = []
    if actual_out != expected_out:
        differences.append("out " + fixtures.first_difference(expected_out, actual_out))
    if actual_diag != expected_diag:
        differences.append("diag " + fixtures.first_difference(expected_diag, actual_diag))
    return {"status": "differs" if differences else "same",
            "out": actual_out == expected_out, "diag": actual_diag == expected_diag,
            "bytes": len(actual_out), "detail": "; ".join(differences)[:480]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--probe", type=Path)
    parser.add_argument("--losat", type=Path)
    parser.add_argument("--list", action="store_true")
    args = parser.parse_args()
    if not args.list:
        if not args.probe or not args.losat:
            parser.error("--probe and --losat are required")
        probe, losat = args.probe.resolve(strict=True), args.losat.resolve(strict=True)
        fixtures.no_core_dumps()
        fixtures.refuse_engine_ncbirc()
    failed = False
    with tempfile.TemporaryDirectory(prefix="losat-session-") as tmp:
        env = fixtures.ncbi_env(fixtures.clean_env(dict(os.environ), tmp))
        for route, row in cases():
            event = {"route": route, "program": row["program"], "row": row["row_id"],
                     "threads": 1 if route == "cli" else THREADS}
            try:
                if args.list:
                    if route == "session":
                        probe_command("probe", row, "output")
                    event["status"] = "listed"
                elif route == "cli":
                    status, detail = fixtures.check_row(row, losat, 1, env)
                    event.update(status=status, detail=detail[:480])
                else:
                    event.update(check_session(probe, row, Path(tmp), env))
            except (Exception, SystemExit) as exc:
                event.update(status="error", detail=str(exc)[:480])
            failed |= event["status"] not in ("same", "listed")
            print(json.dumps(event, separators=(",", ":")), flush=True)
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
