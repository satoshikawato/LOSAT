#!/usr/bin/env python3
"""The shared `freeze` and `check` of the frozen-output fixture sets of NCBI BLAST+ 2.17.0.

blastn_regression_fixtures.py, tblastx_regression_fixtures.py and range_regression_fixtures.py each hold
their cases (and a generator, except range) and describe the set in a `FixtureSet`; this module runs it.

- freeze runs NCBI (comparison oracle only) from LOSAT/ and writes <case>.out, <case>.err and the hash
  columns of manifest.tsv. Every NCBI run, `-version` included, gets BLAST_USAGE_REPORT=false
  (db_search_fixtures.ncbi_env), so that NCBI BLAST+ does not send the run's parameters to NCBI.
- check runs `losat <program> <argv> <losat_extra>` from LOSAT/ and compares stdout, stderr and the exit
  status with the frozen files (LOSAT's runs keep their cleaned environment).

A case may set environment variables (`env`, space-separated KEY=VALUE) for both programs; every other
variable that changes NCBI's batches or report is unset. `oracle_env` is NCBI's environment for an approved
exception instead of `env`, and `oracle_argv` NCBI's arguments for one that is an argument. NCBI's runs
always have BLAST_USAGE_REPORT=false, whatever a case names. A case id ending in `.merged` runs with standard
error merged into standard output (`2>&1`).

`--only` takes comma-separated case id prefixes; each must match a case (an empty one, as after a trailing
comma, never does), or the command stops before it runs anything.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import hashlib
import os
import shlex
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

sys.path.insert(0, str(Path(__file__).resolve().parent))
import losat_wording  # noqa: E402  (LOSAT's words in NCBI's frozen bytes)
from db_search_fixtures import ncbi_env  # noqa: E402  (NCBI's runs: the usage report off)

ENGINE = Path(__file__).resolve().parents[1]
FIELDS = ["case_id", "argv", "losat_extra", "exit", "stdout_sha256", "stdout_bytes", "stderr_sha256", "env",
          "oracle_env"]
# NCBI reads these and each one changes the batches or the report.
REPORT_ENV = ("BL2SEQ_LEGACY", "CTOOLKIT_COMPATIBLE", "OLD_FSC", "BATCH_SIZE", "CHUNK_SIZE", "ADAPTIVE_CBS",
              "OVERLAP_CHUNK_SIZE", "PRE_FETCH_SEQS_LIMIT")


@dataclass(frozen=True)
class FixtureSet:
    """One fixture set. `cases` are (case_id, argv, losat_extra, env, oracle_env) rows. `program` is the one
    program of a set (argv follows it); empty when argv starts with the program, and freeze then takes the
    programs from the directory of --bin-dir. `prepare` writes the inputs that the cases need at run time."""
    title: str
    script: str
    fixtures: Path
    cases: list
    oracle_argv: dict = field(default_factory=dict)
    program: str = ""
    prepare: Callable[[], None] | None = None

    @property
    def manifest(self) -> Path:
        return self.fixtures / "manifest.tsv"

    @property
    def oracle_option(self) -> str:
        return "--oracle" if self.program else "--bin-dir"


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def clean_env(case_env: str = "") -> dict[str, str]:
    # LOSAT_X_REACH is kept (LOSAT/src/utils/xreach.rs): it records the switch paths and changes no output.
    env = {key: value for key, value in os.environ.items()
           if key == "LOSAT_X_REACH"
           or (key not in REPORT_ENV and not key.startswith(("LOSAT_", "RAYON_")))}
    for item in shlex.split(case_env):
        key, _, value = item.partition("=")
        env[key] = value
    return env


def run_case(program: str, prefix: list[str], case_id: str, argv: str, case_env: str, extra: str = "",
             env_of=None):
    """The run of a case; `env_of` (when given) turns the cleaned environment into the run's (NCBI's:
    db_search_fixtures.ncbi_env)."""
    command = [program, *prefix, *shlex.split(argv), *shlex.split(extra)]
    env = clean_env(case_env)
    if env_of is not None:
        env = env_of(env)
    if case_id.endswith(".merged"):
        result = subprocess.run(command, cwd=ENGINE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                env=env)
        result.stderr = b""
        return result
    return subprocess.run(command, cwd=ENGINE, capture_output=True, env=env)


def read_manifest(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"))


def only_prefixes(only: str | None, ids) -> tuple[str, ...]:
    """The prefixes of `--only` (empty: no `--only`). Each must match one of `ids`: a typo or an empty
    prefix would otherwise search less, or all, in silence."""
    prefixes = tuple(only.split(",")) if only is not None else ()
    for prefix in prefixes:
        if not prefix or not any(case_id.startswith(prefix) for case_id in ids):
            raise SystemExit(f"--only: the prefix {prefix!r} matches no case")
    return prefixes


def split_program(fs: FixtureSet, argv: str) -> tuple[str, str]:
    """(program name, arguments after it) of a case's argv."""
    if fs.program:
        return fs.program, argv
    program, rest = argv.split(" ", 1)
    return program, rest


def freeze(fs: FixtureSet, oracle: Path, only: str | None = None) -> int:
    """Runs NCBI for the cases of `fs` (`oracle`: the program, or the directory of the programs when the set
    has none) and writes the frozen files and the manifest. `only` runs again the cases with these id
    prefixes; the other rows and files stay."""
    prefixes = only_prefixes(only, [case[0] for case in fs.cases])
    if any(key in os.environ for key in REPORT_ENV) or (Path.home() / ".ncbirc").exists():
        raise SystemExit(f"unset {REPORT_ENV} and remove ~/.ncbirc before freezing")
    if fs.prepare:
        fs.prepare()
    oracle = Path(oracle).resolve()
    version_program = oracle if fs.program else oracle / "blastn"
    version = subprocess.run([str(version_program), "-version"], capture_output=True, text=True,
                             env=ncbi_env(dict(os.environ))).stdout.strip().replace("\n", "; ")
    fs.fixtures.mkdir(parents=True, exist_ok=True)
    rows = []
    kept = {row["case_id"]: row for row in read_manifest(fs.manifest)} if prefixes else {}
    for case_id, argv, extra, case_env, oracle_env in fs.cases:
        if prefixes and not case_id.startswith(prefixes):
            if case_id in kept:
                rows.append(kept[case_id])
            continue
        program, rest = split_program(fs, fs.oracle_argv.get(case_id, argv))
        result = run_case(str(oracle if fs.program else oracle / program), [], case_id, rest,
                          oracle_env or case_env, env_of=ncbi_env)
        (fs.fixtures / f"{case_id}.out").write_bytes(result.stdout)
        err = fs.fixtures / f"{case_id}.err"
        if result.stderr:
            err.write_bytes(result.stderr)
        elif err.exists():
            err.unlink()
        rows.append({"case_id": case_id, "argv": argv, "losat_extra": extra, "exit": str(result.returncode),
                     "stdout_sha256": sha256(result.stdout), "stdout_bytes": str(len(result.stdout)),
                     "stderr_sha256": sha256(result.stderr) if result.stderr else "", "env": case_env,
                     "oracle_env": oracle_env})
        line_count = result.stdout.count(b"\n")
        print(f"{case_id}\texit {result.returncode}\t{line_count} lines\t{len(result.stderr)} stderr bytes", flush=True)
    command = f"{fs.program} <argv>" if fs.program else "<argv>"
    losat_command = f"losat {fs.program} <argv>" if fs.program else "losat <argv>"
    with open(fs.manifest, "w", newline="") as handle:
        handle.write(f"# Frozen {fs.title} of {version} (comparison oracle only; see {fs.script}).\n")
        handle.write(f"# Run from LOSAT/: env <env> {command} (LOSAT: {losat_command} <losat_extra>). "
                     "Written by `freeze`; do not edit.\n")
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return 0


def check_one(fs: FixtureSet, losat: str, row: dict[str, str], threads: int | None = None) -> tuple[str, str]:
    extra = row["losat_extra"]
    if threads and "-num_threads" not in extra:
        extra = f"{extra} -num_threads {threads}".strip()
    program, rest = split_program(fs, row["argv"])
    result = run_case(losat, [program], row["case_id"], rest, row.get("env") or "", extra)
    expected_out = (fs.fixtures / f"{row['case_id']}.out").read_bytes()
    err_path = fs.fixtures / f"{row['case_id']}.err"
    expected_err = err_path.read_bytes() if err_path.exists() else b""
    problems = []
    if sha256(expected_out) != row["stdout_sha256"]:
        problems.append("frozen stdout file does not match the manifest")
    expected_out = losat_wording.losat_output_bytes(expected_out)
    expected_err = losat_wording.losat_output_bytes(expected_err)
    if str(result.returncode) != row["exit"]:
        problems.append(f"exit {result.returncode}, expected {row['exit']}")
    if result.stdout != expected_out:
        expected_lines, actual_lines = expected_out.split(b"\n"), result.stdout.split(b"\n")
        line = next((n for n, (a, b) in enumerate(zip(expected_lines, actual_lines), 1) if a != b),
                    min(len(expected_lines), len(actual_lines)))
        problems.append(f"stdout differs (expected {len(expected_lines) - 1} lines, got {len(actual_lines) - 1}; first difference at line {line})")
    if result.stderr != expected_err:
        problems.append(f"stderr differs: {result.stderr[:200]!r}")
    return row["case_id"], "; ".join(problems) or "same"


def check(fs: FixtureSet, losat: Path, jobs: int, out: str | None = None, only: str | None = None,
          threads: int | None = None) -> int:
    """Runs `losat` on the manifest's cases (those kept by `only`) and prints one line per case."""
    rows = read_manifest(fs.manifest)
    prefixes = only_prefixes(only, [row["case_id"] for row in rows])
    if fs.prepare:
        fs.prepare()
    losat = str(Path(losat).resolve())
    rows = [row for row in rows if not prefixes or row["case_id"].startswith(prefixes)]
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        results = list(pool.map(lambda row: check_one(fs, losat, row, threads), rows))
    lines = [f"{case_id}\t{verdict}" for case_id, verdict in results]
    if out:
        Path(out).write_text("case_id\tresult\n" + "\n".join(lines) + "\n")
    print("\n".join(lines))
    differing = [case_id for case_id, verdict in results if verdict != "same"]
    print(f"{len(results)} cases, {len(differing)} differ")
    return 1 if differing else 0


def main(fs: FixtureSet, doc: str | None, generate: Callable | None = None) -> int:
    """The command line of a set: [generate,] freeze and check."""
    parser = argparse.ArgumentParser(description=doc, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="action", required=True)
    if generate:
        sub.add_parser("generate")
    freeze_parser = sub.add_parser("freeze")
    freeze_parser.add_argument(fs.oracle_option, required=True)
    freeze_parser.add_argument("--only", help="run only the cases whose id starts with this prefix (new cases)")
    check_parser = sub.add_parser("check")
    check_parser.add_argument("--losat", required=True)
    check_parser.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    check_parser.add_argument("--out")
    check_parser.add_argument("--threads", type=int, help="LOSAT's -num_threads for the cases that give none")
    check_parser.add_argument("--only", help="check only the cases whose id starts with this prefix")
    args = parser.parse_args()
    if args.action == "generate":
        return generate(args)
    if args.action == "freeze":
        return freeze(fs, getattr(args, fs.oracle_option.lstrip("-").replace("-", "_")), args.only)
    return check(fs, args.losat, args.jobs, args.out, args.only, args.threads)
