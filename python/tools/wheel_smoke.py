"""One search through an installed pylosat wheel (.github/workflows/python-wheels.yml).

Run it with the Python of a virtual environment that holds the wheel, with `-I` and from outside the
checkout, so that `import pylosat` finds the wheel's package and not python/pylosat:

    <venv>/bin/python -I <checkout>/python/tools/wheel_smoke.py --repo <checkout> --wheel <wheel>

The environment is a fresh one, or one where the wheel took the place of a published pylosat: the
installed package must have the wheel's files and no other. With `--arrow`, pyarrow (which the
environment then also holds) must read the search's HSP table with the values of the report, and the
e-values and bit scores, which the report rounds, as the table's rows give them.

The search is the row `blastp pairwise_default_serial` of the command line's frozen hashes
(docs/evidence/losat_web_e1a/baseline/hashes.tsv; ci.yml checks the command line against them on
every pull request). Its words go to `Search.from_argv` as they are, but for the inputs and the
format, which are arguments of `run`, and `-out`. The report must have the row's frozen hash and
the diagnostics that of the row's standard error. The wheel must also carry the license files
of pyproject.toml's `license-files` in its .dist-info/licenses/, each the same bytes as in python/
(LOSAT's MIT license and the third-party notices and licenses), and name each in METADATA
(`License-File`, PEP 639). Prints one Markdown table row for the job summary: the Python, the
wheel's file name, tags and size, the hash, and what pyarrow read.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import platform
import sys
import zipfile
from pathlib import Path

HASHES = Path("docs/evidence/losat_web_e1a/baseline/hashes.tsv")
CASE = ("blastp", "pairwise_default_serial")
FIXTURES = "LOSAT/tests/fasta/"
ARGUMENTS_OF_RUN = ("-query", "-subject", "-outfmt", "-out")
# pyproject.toml's `license-files`, in python/.
LICENSE_FILES = ("LICENSE", "THIRD_PARTY_NOTICES", "THIRD_PARTY_LICENSES")
# The columns of the default `-outfmt 6`, in its order, whose text is the table's value as it is
# (`pident`: to three decimals). The two after them, the e-value and the bit score, are rounded.
REPORT_COLUMNS = (
    "qaccver", "saccver", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send",
)


def frozen_row(repo: Path) -> dict[str, str]:
    with open(repo / HASHES, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if (row["program"], row["case_id"]) == CASE:
                if row["exit"] != "0" or row["matches_expected"] != "true":
                    raise SystemExit(f"{HASHES}: {CASE} is not a passing frozen case")
                return row
    raise SystemExit(f"{HASHES}: no row {CASE}")


def wheel_metadata(wheel: Path) -> tuple[str, list[str]]:
    """The wheel's version and tags, from its .dist-info."""
    with zipfile.ZipFile(wheel) as archive:
        names = archive.namelist()

        def read(suffix: str) -> list[str]:
            """The header of a .dist-info file: its lines before the first empty one (the description)."""
            (name,) = [name for name in names if name.endswith(f".dist-info/{suffix}")]
            return archive.read(name).decode().split("\n\n", 1)[0].splitlines()

        tags = [line.split(":", 1)[1].strip() for line in read("WHEEL") if line.startswith("Tag:")]
        (version,) = [line.split(":", 1)[1].strip() for line in read("METADATA") if line.startswith("Version:")]
    return version, tags


def license_failures(wheel: Path, repo: Path) -> list[str]:
    """How the wheel's license files differ from python/'s: missing, other bytes, not in METADATA."""
    failures = []
    with zipfile.ZipFile(wheel) as archive:
        names = archive.namelist()
        (metadata,) = [name for name in names if name.endswith(".dist-info/METADATA")]
        declared = {
            line.split(":", 1)[1].strip()
            for line in archive.read(metadata).decode().split("\n\n", 1)[0].splitlines()
            if line.startswith("License-File:")
        }
        for file in LICENSE_FILES:
            found = [name for name in names if name.endswith(f".dist-info/licenses/{file}")]
            if not found:
                failures.append(f"no .dist-info/licenses/{file}")
            elif archive.read(found[0]) != (repo / "python" / file).read_bytes():
                failures.append(f"{found[0]} differs from python/{file}")
            if file not in declared:
                failures.append(f"METADATA has no License-File: {file}")
    return failures


def package_failures(wheel: Path, package: Path) -> list[str]:
    """How the installed `package` (its directory) differs from the wheel's: missing or other files,
    or files that the wheel does not have, such as those of the version it replaced."""
    with zipfile.ZipFile(wheel) as archive:
        expected = {name: archive.read(name) for name in archive.namelist() if name.startswith(f"{package.name}/")}
    installed = {
        path.relative_to(package.parent).as_posix(): path.read_bytes()
        for path in package.rglob("*")
        if path.is_file() and path.suffix != ".pyc"
    }
    return [
        *(f"{name} is not installed" for name in sorted(expected.keys() - installed.keys())),
        *(f"{name} is installed, but not in the wheel" for name in sorted(installed.keys() - expected.keys())),
        *(
            f"{name} is not the wheel's"
            for name in sorted(expected.keys() & installed.keys())
            if installed[name] != expected[name]
        ),
    ]


def arrow_failures(
    columns: list[str],
    scores: list[tuple[float, float]],
    table_columns: list[str],
    rows: list[dict[str, object]],
    report: str,
) -> list[str]:
    """How the table that an Arrow consumer read (its column names and its rows) differs from
    the table's `columns`, from the `report` in the default `-outfmt 6`, and from the e-value and
    bit score of each HSP (`scores`)."""
    if table_columns != columns:
        return [f"Arrow columns {table_columns}, not {columns}"]
    read = [
        (
            [f"{row[name]:.3f}" if name == "pident" else str(row[name]) for name in REPORT_COLUMNS],
            (row["evalue"], row["bitscore"]),
        )
        for row in rows
    ]
    lines = [line.split("\t")[: len(REPORT_COLUMNS)] for line in report.splitlines()]
    if not len(read) == len(lines) == len(scores):
        return [f"Arrow table of {len(read)} rows, a report of {len(lines)} and {len(scores)} HSPs"]
    for number, (found, expected) in enumerate(zip(read, zip(lines, scores)), 1):
        if found != expected:
            return [f"Arrow row {number} is {found}, not {expected}"]
    return [] if rows else ["Arrow table without a row"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--repo", type=Path, required=True, help="the checkout: fixtures and frozen hashes")
    parser.add_argument("--wheel", type=Path, required=True, help="the wheel installed in this environment")
    parser.add_argument("--arrow", action="store_true", help="read the HSP table with pyarrow too")
    args = parser.parse_args()

    row = frozen_row(args.repo)
    program, *words = json.loads(row["command"])
    named: dict[str, str] = {}
    options: list[str] = []
    rest = iter(words)
    for word in rest:
        if word in ARGUMENTS_OF_RUN:
            named[word] = next(rest)
        else:
            options.append(word)

    def fixture(path: str) -> Path:
        return args.repo / FIXTURES / path.rsplit(FIXTURES, 1)[1]

    version, tags = wheel_metadata(args.wheel)
    if sys.prefix == sys.base_prefix:
        raise SystemExit("not in a virtual environment")

    import pylosat

    module = Path(pylosat.__file__).resolve()
    if not module.is_relative_to(Path(sys.prefix).resolve()):
        raise SystemExit(f"pylosat was imported from {module}, not from this environment ({sys.prefix})")
    installed = importlib.metadata.version("pylosat")
    if installed != version:
        raise SystemExit(f"pylosat {installed} is installed, the wheel is {version}")
    if (count := len(list(importlib.metadata.distributions(name="pylosat")))) != 1:
        raise SystemExit(f"the environment has the metadata of {count} versions of pylosat")

    search = pylosat.Search.from_argv(program, options)
    outcome = search.run(
        pylosat.Sequences.from_fasta(fixture(named["-query"])),
        pylosat.Sequences.from_fasta(fixture(named["-subject"])),
        outfmt=named["-outfmt"],
    )
    report = hashlib.sha256(outcome.reports[0].bytes).hexdigest()
    diagnostics = hashlib.sha256(outcome.diagnostics.encode()).hexdigest()
    failures = license_failures(args.wheel, args.repo) + package_failures(args.wheel, module.parent)
    if report != row["expected_sha256"]:
        failures.append(f"report sha256 {report}, frozen {row['expected_sha256']}")
    if diagnostics != row["stderr_sha256"]:
        failures.append(f"diagnostics {outcome.diagnostics!r}, frozen stderr sha256 {row['stderr_sha256']}")
    arrow = ""
    if args.arrow:
        import pyarrow

        table = pyarrow.table(outcome.hsps)
        failures += arrow_failures(
            outcome.hsps.columns,
            [(hsp.e_value, hsp.bit_score) for hsp in outcome.hsps],
            table.column_names,
            table.to_pylist(),
            outcome.reports[0].text,
        )
        arrow = f"; pyarrow {pyarrow.__version__}: {table.num_rows} x {table.num_columns}"
    size = args.wheel.stat().st_size
    verdict = "**differs**" if failures else "= frozen"
    print(
        f"| {platform.python_implementation()} {platform.python_version()} | `{args.wheel.name}` | "
        f"{', '.join(f'`{tag}`' for tag in tags)} | {size:,} B ({size / 2**20:.1f} MiB) | "
        f"`{report[:12]}` {verdict}{arrow} |"
    )
    if failures:
        raise SystemExit(f"{args.wheel.name} ({HASHES.as_posix()}, {' '.join(CASE)}): " + "; ".join(failures))


if __name__ == "__main__":
    main()
