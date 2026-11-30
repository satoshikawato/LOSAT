#!/usr/bin/env python3
"""Compare CLI v2 with NCBI 2.17.0's frozen output (in LOSAT's wording) and the NCBI oracle.

The frozen files `LOSAT/tests/fixtures/cli_v2/<program>-fmt<outfmt>.raw.gz` are NCBI 2.17.0+'s stdout of
the CASES (the pre-CLI-v2 freeze; the recorded sha256 is that of the decompressed bytes). LOSAT's stdout
must equal `losat_wording.losat_output_bytes(<NCBI bytes>)` (AGENTS.md rule 8), so the check does not
depend on LOSAT's version.
"""

import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import losat_wording  # noqa: E402  (LOSAT's words in NCBI's frozen bytes, AGENTS.md rule 8)

FROZEN = Path(__file__).resolve().parent / "fixtures" / "cli_v2"


# NCBI c++/src/algo/blast/blastinput/cmdline_flags.cpp:46-94:
# CLI flag names for query (`kArgQuery`), subject (`kArgSubject`), and threads (`kArgNumThreads`).
# Frozen before CLI v2 from e2abf5848b09309c761c44a373d3bd188daafd80
# plus the existing working tree. All four outputs matched NCBI 2.17.0+; the fixtures hold NCBI's bytes.
CASES = [
    ("blastn", "blastn_parity_compact.fasta", "blastn_parity_compact.fasta",
     ["-task", "blastn", "-word_size", "11"], "6",
     "ac4a20b64c8da3eaea725ed09dc89880294f58e971b7207c943489faacdbe03e"),
    ("blastn", "blastn_parity_compact.fasta", "blastn_parity_compact.fasta",
     ["-task", "blastn", "-word_size", "11"], "7",
     "e8b6e54f9f42f7f73f1d91c0cf8dc465942b8234f22eb5826f7253f084c9baf2"),
    ("blastp", "SicyWSV.faa", "PajaWSV.faa", ["-max_hsps", "1"], "6",
     "fd4b010800e32ce6c823cb38b42a10b7845f3342edae892acccc8f554f9edf34"),
    ("tblastx", "LC738874.fasta", "LC738875.fasta", [], "6",
     "86c05a04efb50e4026720e2d44fe2db2e6446f9594e174f3fde56931d09d5b49"),
]


def frozen(program, outfmt, expected):
    """NCBI 2.17.0+'s frozen bytes of a case; their sha256 must be the recorded one."""
    data = gzip.decompress((FROZEN / f"{program}-fmt{outfmt}.raw.gz").read_bytes())
    if hashlib.sha256(data).hexdigest() != expected:
        raise SystemExit(f"frozen NCBI output of {program} outfmt {outfmt} changed")
    return data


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
        want = losat_wording.losat_output_bytes(frozen(program, outfmt, expected))
        for threads in (1, 2):
            command = [program, "-query", f"LOSAT/tests/fasta/{query}",
                       "-subject", f"LOSAT/tests/fasta/{subject}", "-outfmt", outfmt,
                       "-num_threads", str(threads), "-evalue", "10", *extra]
            case = f"{program}-n{threads}-fmt{outfmt}"
            result = subprocess.run([str(args.losat_bin.resolve()), *command], cwd=root,
                                    env=environment, capture_output=True, check=True)
            (args.output_dir / f"{case}.raw").write_bytes(result.stdout)
            record = {"case": case, "argv": command, "baseline_equal": result.stdout == want,
                      "ncbi_version": version}
            if threads == 1:
                reference = subprocess.run([oracle, *command[1:]], cwd=root,
                                           capture_output=True, check=True)
                (args.output_dir / f"{case}.ncbi.raw").write_bytes(reference.stdout)
                record["ncbi_equal"] = result.stdout == losat_wording.losat_output_bytes(reference.stdout)
            records.append(record)
            (args.output_dir / "results.json").write_text(json.dumps(records, indent=2) + "\n")
            if not record["baseline_equal"] or not record.get("ncbi_equal", True):
                raise SystemExit(f"raw-byte regression: {case}; see {args.output_dir}")
            print(f"{case}: exact", flush=True)


    common = ["blastp", "-query", "LOSAT/tests/fasta/SicyWSV.faa",
              "-subject", "LOSAT/tests/fasta/PajaWSV.faa", "-outfmt", "6",
              "-num_threads", "1", "-max_hsps", "1"]
    # NCBI api/blast_options_handle.cpp:381-400 (`Create` for `eBlastp` and locality).
    # The ordinary task, spelled out.
    command = common + ["-task", "blastp"]
    result = subprocess.run([str(args.losat_bin.resolve()), *command], cwd=root,
                            env=environment, capture_output=True, check=True)
    expected = CASES[2][5]  # the same blastp outfmt 6 case, with `-task blastp` spelled out
    equal = result.stdout == losat_wording.losat_output_bytes(frozen("blastp", "6", expected))
    (args.output_dir / "blastp-explicit-task.raw").write_bytes(result.stdout)
    records.append({"case": "blastp-explicit-task", "argv": command,
                    "baseline_equal": equal})
    if not equal:
        raise SystemExit("explicit ordinary blastp task changed output")
    # The tasks and options v0.1.0 refused at parsing are accepted since v0.2.0 (the release contract's
    # `blastp_tasks`); each must give NCBI's output in LOSAT's wording.
    oracle = str(args.ncbi_dir / "blastp") if args.ncbi_dir else "blastp"
    for name, extra in [("task-short", ["-task", "blastp-short"]),
                        ("task-fast", ["-task", "blastp-fast"]),
                        ("use-sw-tback", ["-use_sw_tback"])]:
        command = common + extra
        result = subprocess.run([str(args.losat_bin.resolve()), *command], cwd=root,
                                env=environment, capture_output=True, check=True)
        reference = subprocess.run([oracle, *command[1:]], cwd=root, capture_output=True, check=True)
        (args.output_dir / f"{name}.raw").write_bytes(result.stdout)
        (args.output_dir / f"{name}.ncbi.raw").write_bytes(reference.stdout)
        equal = result.stdout == losat_wording.losat_output_bytes(reference.stdout)
        records.append({"case": name, "argv": command, "ncbi_equal": equal})
        if not equal:
            raise SystemExit(f"raw-byte regression: {name}; see {args.output_dir}")
        print(f"{name}: exact", flush=True)
    (args.output_dir / "results.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    main()
