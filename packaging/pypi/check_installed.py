#!/usr/bin/env python3
"""Check the `losat` command that pip installed from a wheel of packaging/pypi/build_wheels.py.

No NCBI counterpart: LOSAT's own packaging (.github/workflows/losat-wheels.yml runs it).

Run it with the Python of the fresh virtual environment that holds the wheel:

    <venv>/bin/python -I <checkout>/packaging/pypi/check_installed.py --repo <checkout> --wheel <wheel>

- `losat` is in the environment's folder of commands, the only command the wheel brought, with the
  bytes the wheel holds (which are the release archive's: build_wheels.py), and says its version.
- A blastp search writes the report and the diagnostics with the frozen hashes of the row
  `blastp pairwise_default_serial` of docs/evidence/losat_web_e1a/baseline/hashes.tsv, against which
  ci.yml checks the command line on every pull request.
- `losat --install-shims` makes NCBI's program names in that same folder, and the same search
  through the name `blastp` writes the same bytes.

Prints one Markdown table row for the job summary.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import subprocess
import sys
import sysconfig
import tempfile
import zipfile
from pathlib import Path

HASHES = Path("docs/evidence/losat_web_e1a/baseline/hashes.tsv")
CASE = ("blastp", "pairwise_default_serial")
FIXTURES = "LOSAT/tests/fasta/"


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def frozen_case(repo: Path) -> tuple[list[str], str, str]:
    """The frozen search: its words after the program, and the hashes of its report and diagnostics."""
    with open(repo / HASHES, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if (row["program"], row["case_id"]) == CASE:
                words = [str(repo / FIXTURES / word.split(FIXTURES)[1]) if FIXTURES in word else word
                         for word in json.loads(row["command"])]
                return words[1:], row["output_sha256"], row["stderr_sha256"]
    raise SystemExit(f"{HASHES}: no row {CASE}")


def search(command: list[str], words: list[str], folder: Path) -> tuple[str, str]:
    """Runs the search and returns the hashes of its report and of its diagnostics."""
    report = folder / "report.txt"
    run = subprocess.run([*command, *(str(report) if word == "{OUT}" else word for word in words)],
                         capture_output=True, timeout=300)
    if run.returncode != 0:
        raise SystemExit(f"{command} exited with {run.returncode}: {run.stderr.decode(errors='replace')}")
    return sha256(report.read_bytes()), sha256(run.stderr)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    args = parser.parse_args()
    if sys.prefix == sys.base_prefix:
        raise SystemExit("run this with the Python of the virtual environment that holds the wheel")

    suffix = ".exe" if platform.system() == "Windows" else ""
    commands = Path(sysconfig.get_path("scripts"))
    losat = commands / f"losat{suffix}"
    version = args.wheel.name.split("-")[1]
    with zipfile.ZipFile(args.wheel) as bundle:
        scripts = [name for name in bundle.namelist() if ".data/" in name]
        if scripts != [f"losat-{version}.data/scripts/{losat.name}"]:
            raise SystemExit(f"{args.wheel.name} brings other files than the command: {scripts}")
        if bundle.read(scripts[0]) != losat.read_bytes():
            raise SystemExit(f"{losat} differs from the executable in the wheel")
    said = subprocess.run([losat, "--version"], check=True, capture_output=True, text=True, timeout=60).stdout.split("\n")[0]
    if said != f"losat {version}":
        raise SystemExit(f"{losat} --version says {said!r}, the wheel is {version}")

    words, report, diagnostics = frozen_case(args.repo.resolve())
    with tempfile.TemporaryDirectory() as folder:
        found = search([str(losat), "blastp"], words, Path(folder))
        if found != (report, diagnostics):
            raise SystemExit(f"losat blastp: report and diagnostics {found}, frozen {(report, diagnostics)}")
        subprocess.run([losat, "--install-shims"], check=True, capture_output=True, timeout=60)
        found = search([str(commands / f"blastp{suffix}")], words, Path(folder))
        if found != (report, diagnostics):
            raise SystemExit(f"the name blastp: report and diagnostics {found}, frozen {(report, diagnostics)}")
    print(f"| {platform.python_version()} | {args.wheel.name} | {args.wheel.stat().st_size:,} | {said} | {report[:12]} |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
