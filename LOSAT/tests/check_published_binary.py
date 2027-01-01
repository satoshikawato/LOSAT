#!/usr/bin/env python3
"""Check published LOSAT binaries against the frozen NCBI outputs of the release they were built from.

No NCBI counterpart: this checks the files that users install, not ported behavior. No NCBI program is run.

The repository's CI builds LOSAT with one compiler (rust-toolchain.toml). A channel may build the same source with
another: Bioconda's v0.2.0 files come from conda-forge's rustc (1.95.0 for osx-64, 1.100.0 for the other three), and its
recipe tests only `--version` and `-help`;
`cargo install losat` uses whatever rustc the user has. rustc 1.97.0 miscompiled a comparison that LOSAT uses
(rust-lang/rust#159035), so each channel's own file is compared here with the frozen bytes.

A binary is named CHANNEL:PLATFORM:
  github:TRIPLE       the archive LOSAT-<version>-TRIPLE.tar.gz (.zip for Windows) of the newest GitHub release
  bioconda:SUBDIR     the newest version and build of the Bioconda package for SUBDIR (linux-64, osx-arm64, ...)
  crates:TOOLCHAIN    the newest version on crates.io, built by `cargo install --locked` with that rustup toolchain
Not here: the PyPI wheel `pylosat` carries no command line (python.yml and python-wheels.yml test it); the PyPI wheel
`losat` holds the GitHub release archives' executables, byte for byte (checked under `github:` above), and
losat-wheels.yml checks each wheel when it is made; and the two WASI modules of the GitHub release are not native
programs (the release workflow checks their archives before the release: SHA-256, version and the output of five
searches; no workflow runs the full set of frozen outputs on them).

Each file is compared with the SHA-256 its channel publishes. Its version X.Y.Z must be a tag vX.Y.Z of this
repository (fetched from `origin`; no caller names a ref to check out unless it gives --tag), LOSAT/Cargo.toml of
that tag must say X.Y.Z, and so must the binary's `-version`. The checkers and the frozen outputs are the tag's own:
  Linux               LOSAT/tests/ci_fast_regressions.py --programs all, the gate of ci.yml
  macOS and Windows   its two largest parts, which run outside Linux: check_losat.py (-subject rows) and
                      db_search_fixtures.py check (-db rows) at 1 and 4 threads. The rows of 7 GiB (`mem:` in their covers
                      cell) are left out, as these runners have 7 to 16 GB; the checkers skip what a platform or its number
                      of CPUs cannot run (statuses that end in `-skip`), and a run of skips alone is a failure.
A channel whose newest version is older than the newest GitHub release (in a workflow run that a release started: than
that release) is checked at its own version, with a warning.

Usage: check_published_binary.py --work DIR [--tag vX.Y.Z] [--jobs N] CHANNEL:PLATFORM [CHANNEL:PLATFORM ...]
Exit status: 0 when every binary passed, 1 on any difference or failed fetch.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import dataclasses
import hashlib
import http.client
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
import zipfile
from pathlib import Path
from typing import Callable

ROOT = Path(__file__).resolve().parents[2]
REPOSITORY = "satoshikawato/LOSAT"
RELEASES = f"https://api.github.com/repos/{REPOSITORY}/releases"
BIOCONDA_FILES = "https://api.anaconda.org/package/bioconda/losat/files"
CRATES_INDEX = "https://index.crates.io/lo/sa/losat"
VERSION_RE = re.compile(r"\d+\.\d+\.\d+")
# The programs of the two checkers (check_losat.py --programs, db_search_fixtures.py --program).
SUBJECT_PROGRAMS = ("blastn", "blastp", "tblastn", "tblastx", "blastx", "psiblast")
DB_PROGRAMS = ("blastp", "blastn", "tblastn", "blastx", "tblastx", "psiblast", "deltablast", "rpsblast", "rpstblastn")
# The statuses of a compared row that is no difference (check_losat.py's and db_search_fixtures.py's). The checkers are the
# tag's, which may skip rows for a reason this script does not know: every status that ends in `-skip` is a skip.
PASSING = frozenset({"same", "exception", "rejection"})
SKIP = "-skip"
# GitHub's token, for `download` alone: `main` takes it out of the environment, so that no downloaded program gets it.
api_token = ""


class CheckError(RuntimeError):
    """A file that cannot be had or is not what its channel says it is."""


@dataclasses.dataclass(frozen=True)
class Published:
    """One published file: what its channel says about it."""
    version: str
    name: str
    url: str
    sha256: str


def download(url: str) -> bytes:
    """The bytes at `url`, tried three times."""
    headers = {"User-Agent": "losat-published-binary-check"}
    # GitHub's API allows few requests without a token from one address (the runners share theirs).
    if url.startswith("https://api.github.com/") and api_token:
        headers["Authorization"] = f"Bearer {api_token}"
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=120) as reply:
                return reply.read()
        except (OSError, http.client.HTTPException) as error:  # The second: a reply that was cut off.
            if attempt == 2:
                raise CheckError(f"{url}: {error!r}") from error
            time.sleep(10 * (attempt + 1))
    raise AssertionError("unreachable")


def version_key(version: str) -> tuple[int, ...]:
    return tuple(int(part) for part in version.split("."))


def version_of_tag(tag: str) -> str:
    """X.Y.Z of the tag vX.Y.Z; any other name is refused."""
    if not tag.startswith("v") or not VERSION_RE.fullmatch(tag[1:]):
        raise CheckError(f"not a release tag (vX.Y.Z): {tag!r}")
    return tag[1:]


def github_file(release: dict, triple: str, fetch: Callable[[str], bytes] = download) -> Published:
    """The archive of `triple` in `release` (GitHub's JSON), with its line of the release's SHA256SUMS."""
    version = version_of_tag(release["tag_name"])
    name = f"LOSAT-{version}-{triple}." + ("zip" if "windows" in triple else "tar.gz")
    urls = {asset["name"]: asset["browser_download_url"] for asset in release["assets"]}
    if name not in urls or "SHA256SUMS" not in urls:
        raise CheckError(f"release v{version} has no {name} or no SHA256SUMS: {sorted(urls)}")
    sums = dict(reversed(line.split(maxsplit=1)) for line in fetch(urls["SHA256SUMS"]).decode().splitlines() if line)
    if name not in sums:
        raise CheckError(f"SHA256SUMS of v{version} does not name {name}")
    return Published(version, name, urls[name], sums[name])


def bioconda_file(files: list[dict], subdir: str, version: str | None) -> Published:
    """The newest build of `version` (None: of the newest version) for `subdir` in Bioconda's file list."""
    found = [entry for entry in files if entry["attrs"]["subdir"] == subdir and entry["basename"].endswith(".conda")
             and VERSION_RE.fullmatch(entry["version"]) and version in (None, entry["version"])]
    if not found:
        raise CheckError(f"Bioconda has no losat {version or ''} for {subdir}")
    best = max(found, key=lambda entry: (version_key(entry["version"]), entry["attrs"]["build_number"]))
    return Published(best["version"], best["basename"],
                     f"https://conda.anaconda.org/bioconda/{best['basename']}", best["sha256"])


def crates_file(index: str, version: str | None) -> Published:
    """`version` (None: the newest release that is not yanked) in crates.io's index of the crate."""
    lines = [json.loads(line) for line in index.splitlines() if line]
    found = [line for line in lines if not line["yanked"] and VERSION_RE.fullmatch(line["vers"])
             and version in (None, line["vers"])]
    if not found:
        raise CheckError(f"crates.io has no losat {version or ''}")
    best = max(found, key=lambda line: version_key(line["vers"]))
    # cargo compares the package with this checksum itself.
    return Published(best["vers"], f"losat-{best['vers']}.crate", "", best["cksum"])


def member(archive: bytes, name: str) -> bytes:
    """The bytes of the one file `name` of a .zip or .tar.gz archive; nothing is unpacked to the disk."""
    try:
        if archive[:2] == b"PK":
            return zipfile.ZipFile(io.BytesIO(archive)).read(name)
        with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as tar:
            found = tar.extractfile(name)
            if found is not None:
                return found.read()
    except KeyError:
        pass
    raise CheckError(f"the archive has no file {name}")


def conda_member(package: bytes, name: str, work: Path) -> bytes:
    """The file `name` of a .conda package: a zip that holds pkg-*.tar.zst. The system's tar reads zstd (GNU tar with
    the program zstd, macOS's bsdtar by itself); Python has a decoder only since 3.14."""
    with zipfile.ZipFile(io.BytesIO(package)) as outer:
        inner = [entry for entry in outer.namelist() if entry.startswith("pkg-") and entry.endswith(".tar.zst")]
        if len(inner) != 1:
            raise CheckError(f"the package does not hold one pkg-*.tar.zst: {outer.namelist()}")
        path = work / "pkg.tar.zst"
        path.write_bytes(outer.read(inner[0]))
    run = subprocess.run(["tar", "-xOf", str(path), name], capture_output=True)
    path.unlink()
    if run.returncode or not run.stdout:
        raise CheckError(f"tar found no {name} in the package: {run.stderr.decode(errors='replace').strip()}")
    return run.stdout


def compiler(binary: bytes) -> str:
    """The rustc that built `binary`: the version in ELF's .comment section, else the commit in the standard library's
    source paths."""
    named = re.search(rb"rustc version (\d+\.\d+\.\d+[^\0]*)", binary)
    if named:
        return "rustc " + named.group(1).decode(errors="replace")
    commit = re.search(rb"/rustc/([0-9a-f]{40})", binary)
    return f"rustc commit {commit.group(1).decode()[:10]}" if commit else "unknown"


def git(*words: str) -> bytes:
    run = subprocess.run(["git", "-C", str(ROOT), *words], capture_output=True)
    if run.returncode:
        raise CheckError(f"git {' '.join(words[:3])}: {run.stderr.decode(errors='replace').strip()}")
    return run.stdout


def export_tag(version: str, work: Path) -> Path:
    """The tree of tag v`version`, exported below `work` (once per version), its Cargo.toml read for the version."""
    tree = work / f"tree-{version}"
    if tree.is_dir():
        return tree
    tag = f"refs/tags/v{version}"
    if subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--quiet", "--verify", f"{tag}^{{commit}}"],
                      capture_output=True).returncode:
        # `--depth` would cut the history of a full clone.
        depth = ["--depth=1"] if git("rev-parse", "--is-shallow-repository").strip() == b"true" else []
        git("fetch", "--quiet", *depth, "origin", f"{tag}:{tag}")
    archive = work / "tree.tar"
    # The frozen bytes as they are: Git for Windows would write CRLF.
    git("-c", "core.autocrlf=false", "-c", "core.eol=lf", "archive", f"--output={archive}", tag)
    partial = work / "tree.partial"
    shutil.rmtree(partial, ignore_errors=True)
    with tarfile.open(archive) as tar:
        tar.extractall(partial, filter="data")
    archive.unlink()
    manifest = (partial / "LOSAT/Cargo.toml").read_text(encoding="utf-8")
    if f'\nversion = "{version}"\n' not in manifest:
        raise CheckError(f"LOSAT/Cargo.toml of tag v{version} does not say version {version}")
    partial.rename(tree)
    return tree


def obtain(channel: str, platform: str, version: str | None, work: Path) -> tuple[Published, Path]:
    """Fetch (or build) the binary and put it into `work`."""
    if channel == "github":
        published = github_file(json.loads(download(f"{RELEASES}/tags/v{version}")), platform)
    elif channel == "bioconda":
        published = bioconda_file(json.loads(download(BIOCONDA_FILES)), platform, version)
    else:
        published = crates_file(download(CRATES_INDEX).decode(), version)
        run = subprocess.run(["cargo", f"+{platform}", "install", "losat", "--version", published.version, "--locked",
                              "--root", str(work / "cargo-root"), "--target-dir", str(work / "cargo-target")], cwd=work)
        if run.returncode:
            raise CheckError(f"cargo install losat {published.version} ended with status {run.returncode}")
        shutil.rmtree(work / "cargo-target", ignore_errors=True)
        return published, work / "cargo-root/bin/losat"
    data = download(published.url)
    if hashlib.sha256(data).hexdigest() != published.sha256:
        raise CheckError(f"{published.name}: SHA-256 {hashlib.sha256(data).hexdigest()}, published {published.sha256}")
    if channel == "github":
        suffix = ".exe" if "windows" in platform else ""
        content = member(data, f"LOSAT-{published.version}-{platform}/losat{suffix}")
    else:
        suffix, content = "", conda_member(data, "bin/losat", work)
    binary = work / f"losat{suffix}"
    binary.write_bytes(content)
    binary.chmod(0o755)
    return published, binary


def fixture_commands(tree: Path, binary: Path) -> dict[str, list[str]]:
    """The two checkers' runs by name: one per program and thread count, the slower -db ones first."""
    commands = {}
    for program in DB_PROGRAMS:
        for threads in (4, 1):
            commands[f"db-{program}-n{threads}"] = [
                sys.executable, str(tree / "LOSAT/tests/db_search_fixtures.py"), "check", "--losat", str(binary),
                "--program", program, "--threads", str(threads), "--mem-rows", "skip"]
    for program in SUBJECT_PROGRAMS:
        for threads in (4, 1):
            commands[f"subject-{program}-n{threads}"] = [
                sys.executable, str(tree / "docs/evidence/losat_web_e2a/check_losat.py"), "--losat", str(binary),
                "--programs", program, "--threads", str(threads)]
    return commands


def read_rows(text: str) -> tuple[dict[str, int], list[str]]:
    """A checker's rows (`id<TAB>status<TAB>detail`): how many of each status, and the lines that are a difference."""
    counts: dict[str, int] = {}
    bad = []
    for line in text.splitlines():
        cells = line.split("\t")
        if len(cells) < 2 or line.startswith("#"):
            continue
        counts[cells[1]] = counts.get(cells[1], 0) + 1
        if cells[1] not in PASSING and not cells[1].endswith(SKIP):
            bad.append(line)
    return counts, bad


def run_fixtures(tree: Path, binary: Path, out: Path, jobs: int) -> tuple[str, list[str]]:
    """The two checkers, `jobs` runs at once: a line of counts and the failures. A run that compared no row is a failure."""
    def run(name: str, command: list[str]) -> tuple[str, int, str]:
        done = subprocess.run(command, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        text = done.stdout.decode(errors="replace")
        (out / f"{name}.log").write_text(text, encoding="utf-8")
        return name, done.returncode, text

    totals: dict[str, int] = {}
    failures = []
    with concurrent.futures.ThreadPoolExecutor(jobs) as pool:
        for name, status, text in pool.map(lambda item: run(*item), fixture_commands(tree, binary).items()):
            counts, bad = read_rows(text)
            print(f"  {name}: status {status}, {counts}", flush=True)
            for key, count in counts.items():
                totals[key] = totals.get(key, 0) + count
            failures += [f"{name}: {line}" for line in bad]
            if all(key.endswith(SKIP) for key in counts) or bool(bad) != bool(status):
                failures.append(f"{name}: status {status} with {sum(counts.values())} rows and {len(bad)} differences: "
                                + " ".join(text.split()[-30:]))
    return ", ".join(f"{count} {key}" for key, count in sorted(totals.items())), failures


def run_ci_regressions(tree: Path, binary: Path, out: Path, jobs: int, all_cases: bool = False) -> tuple[str, list[str]]:
    """The gate of ci.yml for all programs (ci_fast_regressions.py), with `all_cases` the one of nightly.yml: its last line
    and its failures."""
    run = subprocess.run([sys.executable, str(tree / "LOSAT/tests/ci_fast_regressions.py"), "--losat", str(binary),
                          "--out", str(out), "--programs", "all", "--jobs", str(jobs),
                          *(["--all-cases"] if all_cases else [])],
                         stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    text = run.stdout.decode(errors="replace")
    (out / "ci_fast_regressions.log").write_text(text, encoding="utf-8")
    lines = text.splitlines() or [""]
    failures = [line for line in lines if line.startswith("FAILED: ")]
    summary = out / "summary.json"
    cases = json.loads(summary.read_text(encoding="utf-8")).get("cases", 0) if summary.is_file() else 0
    if not cases or bool(failures) != bool(run.returncode):
        failures.append(f"ci_fast_regressions.py: status {run.returncode} with {cases} cases: " + " ".join(lines[-5:]))
    return lines[-1].split(" -> ")[0], failures


def says_version(shown: str, version: str) -> bool:
    """Whether the text of `-version` names LOSAT `version`, and not a longer one (0.2.10 for 0.2.1)."""
    return re.search(rf"\bLOSAT {re.escape(version)}(?![\w.-])", shown) is not None


def newest_release() -> str:
    """The version of the release that started this workflow run, else of the newest GitHub release."""
    if os.environ.get("GITHUB_EVENT_NAME") == "release":
        return version_of_tag(os.environ["GITHUB_REF_NAME"])
    return version_of_tag(json.loads(download(f"{RELEASES}/latest"))["tag_name"])


def check(name: str, tag: str | None, newest: str, work: Path, jobs: int) -> tuple[list[str], list[str]]:
    """One binary: the cells of its row in the summary, and its failures."""
    channel, _, platform = name.partition(":")
    here = work / re.sub(r"[^A-Za-z0-9.]+", "-", name)
    out = here / "out"
    out.mkdir(parents=True)
    wanted = version_of_tag(tag) if tag else newest if channel == "github" else None
    published, binary = obtain(channel, platform, wanted, here)
    if not tag and published.version != newest:
        print(f"::warning::{name} is at {published.version}; the newest GitHub release is {newest}", flush=True)
    tree = export_tag(published.version, work)
    shown = subprocess.run([str(binary), "blastn", "-version"], capture_output=True).stdout.decode(errors="replace")
    built = compiler(binary.read_bytes())
    print(f"{name}: {published.name}, {built}, {' '.join(shown.split())}", flush=True)
    started = time.monotonic()
    runner = run_ci_regressions if sys.platform.startswith("linux") else run_fixtures
    counts, failures = runner(tree, binary, out, jobs)
    if not says_version(shown, published.version):
        failures.append(f"`losat blastn -version` does not say LOSAT {published.version}: {shown!r}")
    return [published.version, published.name, built, counts, f"{(time.monotonic() - started) / 60:.0f} min"], failures


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--work", type=Path, required=True, help="a new directory for the files, trees and logs")
    parser.add_argument("--tag", help="check this release (default: the newest of each channel)")
    parser.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    parser.add_argument("binaries", nargs="+", metavar="CHANNEL:PLATFORM")
    args = parser.parse_args()
    for name in args.binaries:
        if not re.fullmatch(r"(github|bioconda|crates):[a-z0-9._-]+", name):
            parser.error(f"not CHANNEL:PLATFORM: {name!r}")
    global api_token
    api_token = os.environ.pop("GH_TOKEN", "")
    work = args.work.resolve()
    work.mkdir(parents=True)
    newest = newest_release()
    table = ["| binary | version | file | compiler | rows | time | result |", "| --- | --- | --- | --- | --- | --- | --- |"]
    failed = False
    for name in args.binaries:
        try:
            cells, failures = check(name, args.tag, newest, work, args.jobs)
        except Exception as error:  # A file that cannot be read or started: this one's failure, and the others are checked.
            cells, failures = [""] * 5, [str(error) if isinstance(error, CheckError) else repr(error)]
        for line in failures[:40]:
            print(f"::error::{name}: {line}", flush=True)
        if len(failures) > 40:
            print(f"::error::{name}: {len(failures)} failures in all", flush=True)
        failed |= bool(failures)
        table.append("| " + " | ".join([name, *cells, f"**{len(failures)} failures**" if failures else "passed"]) + " |")
    print("\n".join(table))
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as summary:
            summary.write("\n".join(table) + "\n")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
