#!/usr/bin/env python3
"""Compare CLI v2 with frozen pre-migration output and the NCBI oracle."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess


# NCBI c++/src/algo/blast/blastinput/cmdline_flags.cpp:46-94:
# CLI flag names for query (`kArgQuery`), subject (`kArgSubject`), and threads (`kArgNumThreads`).
# Frozen before CLI v2 from e2abf5848b09309c761c44a373d3bd188daafd80
# plus the existing working tree. All four outputs also matched NCBI 2.17.0+.
# The outfmt 7 digest was refrozen on 2026-11-30 over the bytes with the program/version
# comment line replaced by VERSION_LINE_TOKEN (see mask_version_line). It is the digest of
# that masking applied to the NCBI 2.17.0+ output, whose unmasked digest is the earlier
# value e8b6e54f9f42f7f73f1d91c0cf8dc465942b8234f22eb5826f7253f084c9baf2.
CASES = [
    ("blastn", "blastn_parity_compact.fasta", "blastn_parity_compact.fasta",
     ["-task", "blastn", "-word_size", "11"], "6",
     "ac4a20b64c8da3eaea725ed09dc89880294f58e971b7207c943489faacdbe03e"),
    ("blastn", "blastn_parity_compact.fasta", "blastn_parity_compact.fasta",
     ["-task", "blastn", "-word_size", "11"], "7",
     "afa66cb637742f9afffe8bf45b6d3bd20992ca514af13d5078750a9c7dc19f7e"),
    ("blastp", "SicyWSV.faa", "PajaWSV.faa", ["-max_hsps", "1"], "6",
     "fd4b010800e32ce6c823cb38b42a10b7845f3342edae892acccc8f554f9edf34"),
    ("tblastx", "LC738874.fasta", "LC738875.fasta", [], "6",
     "86c05a04efb50e4026720e2d44fe2db2e6446f9594e174f3fde56931d09d5b49"),
]

# Since the Owner's 2026-11-21 decision, LOSAT writes its own program/version comment line in
# outfmt 7 (`# BLASTN (LOSAT 0.2.0)`) where NCBI writes `# BLASTN 2.17.0+`. Only that line is
# masked; every other byte is compared as is.
VERSION_LINE = re.compile(rb"^# (?:BLASTN|BLASTP|BLASTX|TBLASTN|TBLASTX) [^\r\n]*", re.MULTILINE)
VERSION_LINE_TOKEN = b"# <PROGRAM VERSION LINE>"


def mask_version_line(data, outfmt):
    if outfmt != "7":
        return data
    return VERSION_LINE.sub(VERSION_LINE_TOKEN, data)


def main():
    root = Path(__file__).resolve().parents[2]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--losat-bin", type=Path, default=root / "LOSAT/target/release/losat")
    parser.add_argument("--ncbi-dir", type=Path, help="Otherwise use NCBI programs on PATH")
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    environment = {key: value for key, value in os.environ.items() if not key.startswith("LOSAT_")}
    records = []
    for program, query, subject, extra, outfmt, expected in CASES:
        oracle = str(args.ncbi_dir / program) if args.ncbi_dir else program
        version = subprocess.check_output([oracle, "-version"], text=True).splitlines()[0]
        for threads in (1, 2):
            command = [program, "-query", f"LOSAT/tests/fasta/{query}",
                       "-subject", f"LOSAT/tests/fasta/{subject}", "-outfmt", outfmt,
                       "-num_threads", str(threads), "-evalue", "10", *extra]
            case = f"{program}-n{threads}-fmt{outfmt}"
            result = subprocess.run([str(args.losat_bin.resolve()), *command], cwd=root,
                                    env=environment, capture_output=True, check=True)
            (args.output_dir / f"{case}.raw").write_bytes(result.stdout)
            compared = mask_version_line(result.stdout, outfmt)
            digest = hashlib.sha256(compared).hexdigest()
            record = {"case": case, "argv": command, "sha256": digest,
                      "baseline_equal": digest == expected, "ncbi_version": version}
            if threads == 1:
                reference = subprocess.run([oracle, *command[1:]], cwd=root,
                                           capture_output=True, check=True)
                (args.output_dir / f"{case}.ncbi.raw").write_bytes(reference.stdout)
                record["ncbi_equal"] = compared == mask_version_line(reference.stdout, outfmt)
            records.append(record)
            (args.output_dir / "results.json").write_text(json.dumps(records, indent=2) + "\n")
            if not record["baseline_equal"] or not record.get("ncbi_equal", True):
                raise SystemExit(f"raw-byte regression: {case}; see {args.output_dir}")
            print(f"{case}: exact", flush=True)


    common = ["blastp", "-query", "LOSAT/tests/fasta/SicyWSV.faa",
              "-subject", "LOSAT/tests/fasta/PajaWSV.faa", "-outfmt", "6",
              "-num_threads", "1", "-max_hsps", "1"]
    # NCBI api/blast_options_handle.cpp:381-400 (`Create` for `eBlastp` and locality).
    # v0.1.0 exposes only the ordinary, comparison-supported task.
    command = common + ["-task", "blastp"]
    result = subprocess.run([str(args.losat_bin.resolve()), *command], cwd=root,
                            env=environment, capture_output=True, check=True)
    digest = hashlib.sha256(result.stdout).hexdigest()
    expected = "fd4b010800e32ce6c823cb38b42a10b7845f3342edae892acccc8f554f9edf34"
    (args.output_dir / "blastp-explicit-task.raw").write_bytes(result.stdout)
    records.append({"case": "blastp-explicit-task", "argv": command,
                    "sha256": digest, "baseline_equal": digest == expected})
    if digest != expected:
        raise SystemExit("explicit ordinary blastp task changed output")
    # These options were refused at the parser in v0.1.0; they are public since they were
    # implemented, and each now has to give NCBI's bytes: LOSAT and the NCBI oracle both exit 0 with
    # equal stdout. NCBI's bytes are also pinned by manifest rows (blastp.oseed.tsv,
    # blastp.pmask.tsv) and by tests/blastp_sw_tback.rs.
    oracle = str(args.ncbi_dir / "blastp") if args.ncbi_dir else "blastp"
    for name, extra in [("blastp-task-short", ["-task", "blastp-short"]),
                        ("blastp-task-fast", ["-task", "blastp-fast"]),
                        ("blastp-use-sw-tback", ["-use_sw_tback"])]:
        command = common + extra
        result = subprocess.run([str(args.losat_bin.resolve()), *command], cwd=root,
                                env=environment, capture_output=True)
        reference = subprocess.run([oracle, *command[1:]], cwd=root, capture_output=True)
        (args.output_dir / f"{name}.raw").write_bytes(result.stdout)
        (args.output_dir / f"{name}.ncbi.raw").write_bytes(reference.stdout)
        (args.output_dir / f"{name}.stderr").write_bytes(result.stderr)
        equal = (result.returncode == 0 and reference.returncode == 0
                 and result.stdout == reference.stdout)
        records.append({"case": name, "argv": command, "exit_code": result.returncode,
                        "ncbi_exit_code": reference.returncode, "ncbi_equal": equal})
        if not equal:
            raise SystemExit(f"raw-byte regression: {name}; see {args.output_dir}")
        print(f"{name}: exact", flush=True)
    (args.output_dir / "results.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
