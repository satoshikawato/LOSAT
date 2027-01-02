#!/usr/bin/env python3
"""Run the read-only checks of the repository, or the tests of its Python tools, side by side.

No NCBI counterpart: this is LOSAT's own CI wiring. The one table of the checks is CHECKS below;
ci.yml (job `rust lint`) and dev-quick.yml call this script, and a person runs it before a push:

  python3 LOSAT/tests/run_checks.py              the checks (about a minute on four cores)
  python3 LOSAT/tests/run_checks.py --tests      every `test_*.py` file of the tools, one process each
  python3 LOSAT/tests/run_checks.py --list [--tests]            what would run, and why
  python3 LOSAT/tests/run_checks.py --only NAME [NAME ...]     part of the table

A new check is a row of CHECKS, a new test file needs no row (the patterns find it); neither needs
a workflow edit. What a row needs is stated in it: PyYAML (`pyyaml`), cargo (`cargo`), the base
commit of the pull request (`base`, `--base SHA`) and a change of cargo's files (`cargo-files`,
`--cargo-files true|false`; true when the option is not given). A tool that is missing is reported
as `not run`, and is an error under `--ci`; a row that needs `--base` or a change of cargo's files
that this run does not have is shown as `n/a` (as ci.yml has always left such a step out on a
push). Nothing is left out without a line. Without `--base`, a check that can compare with the
base commit runs without that comparison, as before.

Every check script of LOSAT/tests and every test file of the repository is either run here or in
CHECKS_ELSEWHERE / TESTS_ELSEWHERE with its reason and the workflow that runs it; the script fails
when the tables and the files disagree (`table_problems`).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import fnmatch
import os
import re
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Sequence

ROOT = Path(__file__).resolve().parents[2]

# Where the tests of the tools are (one process per file); a file here that a row of
# TESTS_ELSEWHERE names is not run here.
TEST_PATTERNS = ("LOSAT/tests/test_*.py", "tests/test_*.py")
SKIPPED_DIRS = frozenset({".git", ".worktrees", "target", "node_modules", ".venv", "__pycache__"})
TEST_FILE_RE = re.compile(r"^test_.*\.(py|js)$")


@dataclass(frozen=True)
class Options:
    base: str | None = None
    pr: str | None = None
    cargo_files: bool = True
    ci: bool = False
    yaml_python: str = sys.executable


@dataclass(frozen=True)
class Check:
    """One row: the command (python3 stands for the interpreter that runs this script), what it protects, what it needs."""

    name: str
    why: str
    command: Callable[[Options], list[str]]
    needs: tuple[str, ...] = ()


def py(script: str, *args: str, isolated: bool = False) -> Callable[[Options], list[str]]:
    flags = ["-I"] if isolated else []
    return lambda o: ["python3", *flags, script, *args]


def with_base(script: str, *args: str, isolated: bool = False) -> Callable[[Options], list[str]]:
    """`--base` is added when this run has a base commit; without one the check runs as it did without."""
    flags = ["-I"] if isolated else []
    return lambda o: ["python3", *flags, script, *args, *(["--base", o.base] if o.base else [])]


# In an argument: the commit of origin/main, fetched when the row runs (a merge of main into dev
# brings main's decision fragments, so check_decision_fragments.py compares with them).
MAIN_OF_ORIGIN = "<origin/main>"


def decision_fragments(o: Options) -> list[str]:
    args = ["--root", "."]
    if o.base:
        args += ["--base", o.base, *(["--pr", o.pr] if o.pr else []), "--main", MAIN_OF_ORIGIN]
    return ["python3", "-I", "LOSAT/tests/check_decision_fragments.py", *args]


def fetch_main(root: Path) -> tuple[str, str]:
    """(origin/main's commit, the output of the commands that fetched it)."""
    # Depth 1 only in a shallow checkout (CI's): in a full clone it would make the repository shallow.
    shallow = subprocess.run(["git", "rev-parse", "--is-shallow-repository"], cwd=root, capture_output=True,
                             text=True, check=False).stdout.strip() == "true"
    fetch = subprocess.run(["git", "fetch", "--no-tags", *(["--depth=1"] if shallow else []), "origin", "main"],
                           cwd=root, capture_output=True, text=True, check=False)
    if fetch.returncode != 0:
        return "", f"git fetch origin main failed:\n{fetch.stdout}{fetch.stderr}"
    head = subprocess.run(["git", "rev-parse", "FETCH_HEAD"], cwd=root, capture_output=True, text=True, check=False)
    return head.stdout.strip(), head.stderr


CHECKS: tuple[Check, ...] = (
    Check("conflict-markers",
          "No line of a tracked text file is a Git conflict marker. `git merge-tree --write-tree` exits 1 "
          "on a conflict and still writes a tree that holds the markers; #2168 committed such a tree and "
          "its six hunks reached main and failed losat.app's deploy (2026-12-22, #2170).",
          py("LOSAT/tests/check_conflict_markers.py", "--root", ".", isolated=True)),
    Check("pure-rust-boundary",
          "No new project-owned native implementation boundary (NCBI reference (598d8ae6): "
          "c++/src/algo/blast/core/blast_hits.c:1379-1381 calls qsort for HSP ordering; "
          "c++/src/algo/blast/core/link_hsps.c:483-486).",
          py("LOSAT/tests/check_pure_rust_runtime_boundary.py", "--root", "."), ("cargo",)),
    Check("lint-allow",
          "No new blanket `#![allow(warnings ...)]`, which silences the clippy `-D warnings` gate in its "
          "crate or module (SWEBOK 2026-11-04 audit, KA4). LOSAT/tests/lint_allow_warnings.tsv only shrinks.",
          py("LOSAT/tests/check_lint_allow_ratchet.py", "--root", ".")),
    Check("foreign-quotes",
          "Comments cite source code by path and lines and hold no source text, NCBI's included; NCBI's is "
          "cited in the pinned tree (598d8ae6), whose files and line counts are "
          "LOSAT/tests/ncbi_source_lines.tsv (maintainer, 2026-11-20, AGENTS.md rule 4).",
          py("LOSAT/tests/check_foreign_quotes.py", "--root", ".")),
    Check("program-edges",
          "No reference between the programs under LOSAT/src/algorithm/ that LOSAT/tests/program_edges.tsv "
          "does not list, and none up the layering common < blastn < tblastx < blastp < tblastn < blastx "
          "(SWEBOK 2026-11-04 audit, KA3). Rows are added only by review, for an edge down the layering.",
          py("LOSAT/tests/check_program_edges.py", "--root", ".")),
    Check("module-edges",
          "Most top-level modules of LOSAT/src/ are in one dependency cycle (SWEBOK 2026-12-22 audit), so no "
          "two of them start to name each other. With `--base` the list is compared with that of the base "
          "commit (dev, as GitHub merged the pull request with it).",
          with_base("LOSAT/tests/check_module_edges.py", "--root", ".")),
    Check("owner-sites",
          "No new site that goes around a concept's one owner (NCBI environment variables, OS names as "
          "text, direct output, 32-bit database lengths, fixed waits in the Web tests, the batch driver: "
          "NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-304 reads, searches and reports "
          "the query batches in one loop per application; the scope: NCBI answers which holder a Seq-id "
          "resolves to with one scope, CScope). LOSAT/tests/owner_sites.tsv freezes the sites per family, "
          "file and key; with `--base` the list and scope_owners.tsv are compared with the base commit's "
          "(a policy cannot return from shrink-only to reasons, a frozen count rises only with a site "
          "moving files, a shrink-only family's sites may not rise).",
          with_base("LOSAT/tests/check_owner_sites.py", "--root", ".")),
    Check("manifest-sizes",
          "LOSAT/tests/db_search_manifest/ keeps one fixture list per program; a file over 512 KiB is split "
          "by row family before it reaches the 1 MB limit on committed files.",
          py("LOSAT/tests/check_manifest_sizes.py", "--root", ".")),
    Check("crate-test-files",
          "The source files that only unit tests read (`#[cfg(test)] mod x_tests;`, a table a test "
          "`include!`s) stay out of the published crate (`exclude` in LOSAT/Cargo.toml), and every file the "
          "build reads stays in. Without cargo: Git's file list less what `exclude` matches.",
          py("LOSAT/tests/check_crate_test_files.py", "--root", ".")),
    Check("inline-test-modules",
          "A unit test is a sibling `<stem>_tests.rs` file, never an inline `#[cfg(test)] mod x { ... }` of "
          "a packaged source file (`check_inline_test_modules.py --fix` moves it).",
          py("LOSAT/tests/check_inline_test_modules.py", "--root", ".")),
    Check("support-module",
          "A test file below LOSAT/tests/ starts `losat` through LOSAT/tests/support (the cleaned environment): "
          "no new file, and no file that goes back, with its own `env!(\"CARGO_BIN_EXE_losat\")` or an older "
          "helper module (`temp_support`, `reach_support`, `run_local_support`). The files that do it in the base "
          "commit (dev) may keep doing it until they are converted; no list is kept. In the same way a unit test "
          "file below LOSAT/src/ gets no generator of pseudorandom numbers besides `utils::random_tests::Random`.",
          lambda o: ["python3", "-I", "LOSAT/tests/check_support_module.py", "--root", ".", "--base", o.base or ""],
          ("base",)),
    Check("tests-in-ci",
          "Every test file that this script does not run (TESTS_ELSEWHERE) is named in a `run:` command of a "
          "workflow that runs on push, pull request or schedule, and ci.yml runs `run_checks.py --tests` "
          "(SWEBOK 2026-11-04 audit, KA5: five files and 35 tests ran in none).",
          py("LOSAT/tests/check_tests_in_ci.py", "--root", ".")),
    Check("github-yaml",
          "Every YAML file under .github/ parses with PyYAML's safe loader, no mapping gives a key twice, and "
          "no plain scalar loses text to a YAML comment: a `run:` line that held \": \" did not load "
          "(2026-11-20), and one that held \" #\" lost the rest of its command (2026-12-11, #2050, #2094). "
          "PyYAML, the one module of these checks outside Python's own, is installed by version and wheel "
          "hash (LOSAT/tests/requirements-github-yaml.txt) into a virtual environment: `--yaml-python`.",
          py("LOSAT/tests/check_github_yaml.py", "--root", ".", isolated=True), ("pyyaml",)),
    Check("third-party-licenses",
          "The license texts of the code in LOSAT's binaries: THIRD_PARTY_LICENSES is generated from the three "
          "Cargo.lock files, the Rust standard library inputs and wasi-libc; a dependency change that leaves "
          "it stale fails here, and so does a copy of LICENSE or THIRD_PARTY_NOTICES (LOSAT/, python/) that "
          "differs from the root file. It runs `cargo fetch --locked` (network).",
          py("scripts/third_party_licenses.py", "--check"), ("cargo",)),
    Check("fp-contract",
          "Boost (NCBI 598d8ae6 copy): c++/src/algo/blast/core/boost_erf.c:143 (a long-double product). "
          "LOSAT's one mul_add emulates that line; nothing else may fuse or reassociate floating-point "
          "operations (docs/agents/diagnostics.md, \"Floating-point contract\"). The source and cargo "
          "configuration; the binary is checked where it is built.",
          py("LOSAT/tests/check_fp_contract.py", "source")),
    Check("ncbi-unit-ledger",
          "NCBI reference (598d8ae6): c++/src/algo/blast/unit_tests/api/blasthits_unit_test.cpp:1094-1099, "
          "`BOOST_AUTO_TEST_CASE` case `testHSPListSort`. Ported NCBI unit-test cases are cited above their "
          "Rust tests and counted in docs/evidence/ncbi_unit_cases.",
          py("LOSAT/tests/ncbi_unit_case_ledger.py", "check", "--root", ".")),
    Check("local-time-glibc",
          "NCBI's Linux build: makeblastdb's dates come from glibc's localtime. The unit tests of "
          "LOSAT/src/writedb/local_offset.rs compare LOSAT's local time with the fixture "
          "LOSAT/tests/unit/local_time_glibc_vectors.tsv; this compares the fixture with this machine's glibc "
          "(every form of TZ and TZDIR of the fixture).",
          py("scripts/local_time_glibc_vectors.py", "--check", isolated=True)),
    Check("changelog-fragments",
          "Release bookkeeping: pending CHANGELOG entries are one file per pull request "
          "(changelog.d/README.md), so two pull requests never conflict in CHANGELOG.md.",
          py("scripts/changelog_fragments.py", "check")),
    Check("pd-numbers",
          "Maintainer bookkeeping: no Product Decision version or exception number twice (#1451 and #1460 "
          "both wrote PD-LOSAT-NCBI-DEFECTS 1.68 = approved exception 20, 2026-11-21). New entries are "
          "fragments named by their pull request's number; this checks the version lists of the records' files.",
          py("LOSAT/tests/check_pd_numbers.py", "--root", ".", isolated=True)),
    Check("decision-fragments",
          "Maintainer bookkeeping: a pull request writes what it adds to a decision record into one file of "
          "its own named by its number (docs/product_decisions/README.md, docs/decisions/README.md). Every run "
          "checks the fragments' names and the first lines of the Product Decision fragments; with `--base` "
          "(and `--pr`) the fragments added are named by the pull request's number and the records' files take "
          "no new entry; a merge of main into dev brings main's fragments (`git fetch origin main`).",
          decision_fragments),
    Check("line-ids",
          "Maintainer bookkeeping: line and stage IDs cited in CHANGELOG.md, changelog.d/ and docs/ that have "
          "no row in docs/decisions/LINE_IDS.md or LINE_IDS.d/ (warnings only).",
          py("scripts/line_ids.py", "check")),
    Check("function-size",
          "The length of LOSAT's own functions. `cargo test` holds every function at 1,000 lines or its cap "
          "(LOSAT/tests/function_size_limit.rs); pull requests are not tested together before they merge, and "
          "three times in three days two that each kept the bounds made a function one line too long on dev "
          "(2026-12-24 to 12-26). So a pull request into dev may not lengthen a function to less than 20 lines "
          "below its bound (Owner, 2026-12-26). Compiles that one test file, not the crate. Pull requests into "
          "dev only (`--base`), and only when cargo's files changed.",
          lambda o: ["python3", "-I", "LOSAT/tests/check_function_size.py", "--root", ".", "--base", o.base or ""],
          ("base", "cargo-files", "cargo")),
)

# Check scripts of LOSAT/tests that this script does not run: file -> (reason, where it runs: a
# workflow file name or the script that reads it).
CHECKS_ELSEWHERE: dict[str, tuple[str, str]] = {
    "check_binary_requirements.py": ("reads a built binary (glibc version, shared libraries, DLLs)", "platform-checks.yml"),
    "check_published_binary.py": ("downloads the published binaries", "published-binaries.yml"),
    "check_public_api.py": ("needs the pinned nightly toolchain's rustdoc JSON (job `public-api`)", "ci.yml"),
    "check_review_record.py": ("reads a pull request through `gh api` (job `review-record`)", "ci.yml"),
    "check_scope_sites.py": ("the finder of owner-sites' family `scope`, imported by it", "check_owner_sites.py"),
    "check_tblastx_thread_thresholds.py": ("runs the Wasm builds", "wasm-threading.yml"),
    "check_wasm_threading.py": ("runs the Wasm builds", "wasm-threading.yml"),
    "check_wasm_threading_regressions.py": ("runs the Wasm builds", "wasm-threading.yml"),
}

# Test files (or directories, with a trailing `/`) that this script does not run: path -> (what the
# test needs that the lint job has not, the workflow that runs it). check_tests_in_ci.py reads this
# table and fails when that workflow (for a directory row: its command that runs the directory) does not
# name the file.
TESTS_ELSEWHERE: dict[str, tuple[str, str]] = {
    "python/tests/": ("pytest, a built `losat` and the pylosat wheel", "python.yml"),
    "packaging/pypi/test_build_wheels.py": ("beside the packer that it imports", "losat-wheels.yml"),
    "web/tools/test_web_deploy_build.js": ("node", "web.yml"),
    "web/tools/test_web_deploy_tools.js": ("node", "web.yml"),
    "LOSAT/tests/test_simple_comparison.py": ("matplotlib and numpy (requirements-wasm-threading.txt)", "wasm-threading.yml"),
    "LOSAT/tests/test_wasi_runners.js": ("node and the Wasm artifacts", "wasm-threading.yml"),
    "LOSAT/tests/test_wasi_shared_memory.js": ("node and the Wasm artifacts", "wasm-threading.yml"),
    "LOSAT/tests/test_benchmark_wasi_reuse.js": ("node and the Wasm artifacts", "wasm-threading.yml"),
}

# What a test file needs beyond the plain interpreter: file name -> needs.
TEST_NEEDS: dict[str, tuple[str, ...]] = {
    "test_check_github_yaml.py": ("pyyaml",),
    "test_check_function_size.py": ("cargo-files", "cargo"),
    "test_prepare_release_candidate.py": ("rustc",),
}


def have_pyyaml(o: Options) -> bool:
    try:
        return subprocess.run([o.yaml_python, "-c", "import yaml"], capture_output=True, check=False).returncode == 0
    except OSError:
        return False


# need -> (is it there, what to say). A tool is a need of the machine; a context is a need of this run.
TOOLS: dict[str, Callable[[Options], bool]] = {
    "pyyaml": have_pyyaml,
    "cargo": lambda o: shutil.which("cargo") is not None,
    "rustc": lambda o: shutil.which("rustc") is not None,
}
CONTEXTS: dict[str, Callable[[Options], bool]] = {
    "base": lambda o: bool(o.base),
    "cargo-files": lambda o: o.cargo_files,
}
CONTEXT_WORDS = {"base": "no --base: not a pull request into dev", "cargo-files": "no cargo file changed"}


def unmet(needs: Sequence[str], o: Options) -> tuple[list[str], list[str]]:
    """(the missing tools, the contexts this run does not have)."""
    return ([n for n in needs if n in TOOLS and not TOOLS[n](o)],
            [n for n in needs if n in CONTEXTS and not CONTEXTS[n](o)])


# ---- the tests -----------------------------------------------------------------------------------

def all_test_files(root: Path) -> list[str]:
    """Every test_*.py and test_*.js file of the repository (python/tests/ is one suite: see TESTS_ELSEWHERE)."""
    found = []
    for directory, subdirs, files in os.walk(root):
        subdirs[:] = sorted(d for d in subdirs if d not in SKIPPED_DIRS)
        for name in sorted(files):
            if TEST_FILE_RE.match(name):
                found.append((Path(directory) / name).relative_to(root).as_posix())
    return found


def excluded(path: str) -> bool:
    return any(path == key or (key.endswith("/") and path.startswith(key)) for key in TESTS_ELSEWHERE)


def test_files(root: Path) -> list[str]:
    """The files this script runs: the patterns, less TESTS_ELSEWHERE."""
    patterns = {path for pattern in TEST_PATTERNS for path in (p.relative_to(root).as_posix() for p in root.glob(pattern))}
    return sorted(p for p in patterns if not excluded(p))


def run_by_pattern(path: str) -> bool:
    """Whether `run_checks.py --tests` runs this file (a repository-relative path with `/`)."""
    directory, name = path.rsplit("/", 1) if "/" in path else ("", path)
    return any(directory == pattern.rsplit("/", 1)[0] and fnmatch.fnmatchcase(name, pattern.rsplit("/", 1)[1])
               for pattern in TEST_PATTERNS) and not excluded(path)


def test_check(path: str) -> Check:
    name = path.rsplit("/", 1)[-1]
    directory = path.rsplit("/", 1)[0]
    return Check(name, f"the tests of {path}",
                 lambda o: ["python3", "-m", "unittest", "discover", "-s", directory, "-p", name],
                 TEST_NEEDS.get(name, ()))


def table_problems(root: Path = ROOT) -> list[str]:
    """Where the tables and the files disagree."""
    problems = []
    names = [c.name for c in CHECKS]
    problems += [f"two rows are named {n}" for n in sorted({n for n in names if names.count(n) > 1})]
    for check in CHECKS:
        for need in check.needs:
            if need not in TOOLS and need not in CONTEXTS:
                problems.append(f"{check.name}: unknown need {need}")
    used = " ".join(" ".join(c.command(Options(base="b"))) for c in CHECKS)
    scripts = sorted(p.name for p in (root / "LOSAT/tests").glob("check_*.py"))
    for script in scripts:
        if script not in used and script not in CHECKS_ELSEWHERE:
            problems.append(f"LOSAT/tests/{script} is in no row of CHECKS and not in CHECKS_ELSEWHERE: add a row")
    for script, (_reason, where) in CHECKS_ELSEWHERE.items():
        if script not in scripts:
            problems.append(f"CHECKS_ELSEWHERE names LOSAT/tests/{script}, which is gone: remove the row")
        elif script in used:
            problems.append(f"LOSAT/tests/{script} is in CHECKS and in CHECKS_ELSEWHERE: remove one")
        problems += named_in(root, where, script)
    present = all_test_files(root)
    for path in present:
        if run_by_pattern(path) or excluded(path):
            continue
        problems.append(f"{path} is run by no pattern of TEST_PATTERNS and is not in TESTS_ELSEWHERE: add a row")
    for key, (_reason, workflow) in TESTS_ELSEWHERE.items():
        if not any(p == key or (key.endswith("/") and p.startswith(key)) for p in present):
            problems.append(f"TESTS_ELSEWHERE names {key}, which is gone: remove the row")
        if not (root / ".github/workflows" / workflow).is_file():
            problems.append(f"TESTS_ELSEWHERE row {key}: .github/workflows/{workflow} does not exist")
    return problems


def named_in(root: Path, where: str, script: str) -> list[str]:
    """CHECKS_ELSEWHERE's `where`: the file it names exists and mentions the script."""
    path = root / ".github/workflows" / where if where.endswith((".yml", ".yaml")) else root / "LOSAT/tests" / where
    if not path.is_file():
        return [f"CHECKS_ELSEWHERE row {script}: {path.relative_to(root)} does not exist"]
    if script.removesuffix(".py") not in path.read_text(encoding="utf-8"):
        return [f"CHECKS_ELSEWHERE row {script}: {path.relative_to(root)} does not mention it"]
    return []


# ---- running ---------------------------------------------------------------------------------------

@dataclass
class Result:
    check: Check
    status: str  # ok, FAIL, not run, n/a
    seconds: float = 0.0
    output: str = ""
    note: str = ""


def run_one(check: Check, o: Options, root: Path) -> Result:
    tools, contexts = unmet(check.needs, o)
    if tools:
        return Result(check, "not run", note="needs " + ", ".join(tools))
    if contexts:
        return Result(check, "n/a", note="; ".join(CONTEXT_WORDS[c] for c in contexts))
    argv = check.command(o)
    interpreter = o.yaml_python if "pyyaml" in check.needs else sys.executable
    argv = [interpreter if part == "python3" else part for part in argv]
    started = time.monotonic()
    if MAIN_OF_ORIGIN in argv:
        main_commit, problem = fetch_main(root)
        if not main_commit:
            return Result(check, "FAIL", time.monotonic() - started, problem, "exit 1")
        argv = [main_commit if part == MAIN_OF_ORIGIN else part for part in argv]
    done = subprocess.run(argv, cwd=root, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, errors="replace", check=False)
    seconds = time.monotonic() - started
    return Result(check, "ok" if done.returncode == 0 else "FAIL", seconds, done.stdout,
                  "" if done.returncode == 0 else f"exit {done.returncode}")


# What a passing row still says: GitHub annotations (`::warning`), the words WARNING, NOTE and STALE
# (check_owner_sites.py, check_module_edges.py) and the tests that unittest skipped.
NOTE_RE = re.compile(r"^(?:::(?:warning|notice)\b.*|.*\b(?:WARNING|NOTE|STALE)\b.*|.*\bskipped=\d+.*)$", re.MULTILINE)


def notes_of(output: str) -> list[str]:
    return NOTE_RE.findall(output)


def run_all(checks: Sequence[Check], o: Options, root: Path = ROOT, jobs: int | None = None, out=None) -> int:
    """Run the rows side by side, say one line per row as it ends, then the output of every failure. 0 or 1."""
    out = out or sys.stdout
    started = time.monotonic()
    results: list[Result] = []
    github = os.environ.get("GITHUB_ACTIONS") == "true"
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, jobs or os.cpu_count() or 1)) as pool:
        futures = [pool.submit(run_one, c, o, root) for c in checks]
        for future in concurrent.futures.as_completed(futures):
            r = future.result()
            results.append(r)
            note = f"  ({r.note})" if r.note else ""
            print(f"{r.status:<8}{r.seconds:6.1f}s  {r.check.name}{note}", file=out, flush=True)
    failed = [r for r in results if r.status == "FAIL"]
    not_run = [r for r in results if r.status == "not run"]
    for r in sorted((r for r in results if r.status == "ok"), key=lambda r: r.check.name):
        if notes := notes_of(r.output):
            print(f"\n----- {r.check.name}: what the passing row said -----", file=out)
            print("\n".join(notes), file=out)
    for r in sorted(failed, key=lambda r: r.check.name):
        print(f"\n{'::group::' if github else ''}===== FAILED: {r.check.name} ({r.note}) =====", file=out)
        print(r.output.rstrip(), file=out)
        if github:
            print("::endgroup::", file=out)
            print(f"::error::{r.check.name} failed", file=out)
    slowest = sorted((r for r in results if r.status in ("ok", "FAIL")), key=lambda r: -r.seconds)[:3]
    counts = {s: sum(r.status == s for r in results) for s in ("ok", "FAIL", "not run", "n/a")}
    print(f"\n{counts['ok']} ok, {counts['FAIL']} failed, {counts['not run']} not run, {counts['n/a']} n/a; "
          f"{time.monotonic() - started:.1f} s; slowest: "
          + ", ".join(f"{r.check.name} {r.seconds:.1f} s" for r in slowest), file=out)
    if not_run and o.ci:
        print("--ci: a check that could not run is an error: " + ", ".join(r.check.name for r in not_run), file=out)
    return 1 if failed or (not_run and o.ci) else 0


def parse_args(argv: Sequence[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--tests", action="store_true", help="run the tests of the tools, one process per test file")
    parser.add_argument("--list", action="store_true", help="print what would run (and what is left out, and why), run nothing")
    parser.add_argument("--only", nargs="+", metavar="NAME", help="only these rows")
    parser.add_argument("--base", metavar="SHA", help="the commit that a pull request into dev is compared with; locally `$(git merge-base HEAD origin/dev)`")
    parser.add_argument("--pr", metavar="N", help="the pull request's number")
    parser.add_argument("--cargo-files", choices=("true", "false"), default="true",
                        help="false: no file that cargo reads changed (ci.yml's job `scope`); default true")
    parser.add_argument("--ci", action="store_true", help="a check that cannot run for want of a tool is an error")
    parser.add_argument("--yaml-python", default=sys.executable, metavar="PYTHON",
                        help="the interpreter that has PyYAML (CI: the virtual environment's); default this one")
    parser.add_argument("--jobs", type=int, metavar="N", help="processes at once (default: the CPUs)")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    o = Options(args.base, args.pr, args.cargo_files == "true", args.ci, args.yaml_python)
    problems = table_problems()
    if problems:
        for problem in problems:
            print(f"run_checks table: {problem}", file=sys.stderr)
        return 2
    rows = [test_check(p) for p in test_files(ROOT)] if args.tests else list(CHECKS)
    if args.only:
        unknown = [n for n in args.only if n not in {r.name for r in rows}]
        if unknown:
            print(f"run_checks: no such {'test' if args.tests else 'check'}: {', '.join(unknown)}; "
                  f"`--list{' --tests' if args.tests else ''}` shows them", file=sys.stderr)
            return 2
        rows = [r for r in rows if r.name in args.only]
    if args.list:
        for r in rows:
            need = f"  [needs {', '.join(r.needs)}]" if r.needs else ""
            print(f"{r.name}{need}\n    {' '.join(r.command(o))}\n    why: {r.why}")
        if args.tests:
            for key, (reason, workflow) in sorted(TESTS_ELSEWHERE.items()):
                print(f"not run here: {key}  ({reason}; {workflow})")
        else:
            for key, (reason, where) in sorted(CHECKS_ELSEWHERE.items()):
                print(f"not run here: LOSAT/tests/{key}  ({reason}; {where})")
        return 0
    return run_all(rows, o, ROOT, args.jobs)


if __name__ == "__main__":
    raise SystemExit(main())
