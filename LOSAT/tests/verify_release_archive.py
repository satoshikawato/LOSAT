#!/usr/bin/env python3
"""Verify one downloaded LOSAT release-candidate archive on a fresh runner.

Checks the archive's sha256 against its `.sha256` sidecar, extracts it with the assembler's
path-safe extractor, runs `losat --version` (must be `losat <version>`) and the contract's five
smoke searches from the extracted binary, and prints the smoke table.  With `--frozen-outputs DIR`
a native binary is then compared with the frozen outputs of this checkout (the logs go to DIR): on
Linux with all that nightly.yml compares, on Windows and macOS with the `-subject` and `-db` rows, as
`check_published_binary.py` does with the published file.  The source crate has no binary: its hash and archive layout are checked.  Any failure exits 1
with a clear message.
Contract, extraction, version and smoke rules are those of `prepare_release_candidate.py`.
"""

from __future__ import annotations

import argparse
import os
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path
from typing import Sequence

sys.path.insert(0, str(Path(__file__).resolve().parent))

import check_published_binary as published  # noqa: E402
import prepare_release_candidate as rc  # noqa: E402


def read_checksum_sidecar(archive: Path) -> str:
    sidecar = archive.with_name(f"{archive.name}.sha256")
    try:
        text = sidecar.read_text(encoding="utf-8")
    except OSError as error:
        raise rc.ReleaseFailure(f"cannot read checksum sidecar {sidecar}: {error}") from error
    parts = text.split()
    if len(parts) != 2 or not rc.is_hex(parts[0], 64) or parts[1] != archive.name:
        raise rc.ReleaseFailure(
            f"checksum sidecar {sidecar.name} is not '<sha256>  {archive.name}'"
        )
    return parts[0]


def check_metadata(archive: Path, archive_sha256: str, binary_sha256: str | None) -> None:
    """Cross-check the metadata sidecar when it travels with the archive."""
    path = archive.with_name(f"{archive.name}.metadata.json")
    if not path.is_file():
        return
    metadata = rc.read_sidecar(path)
    artifact = metadata.get("artifact")
    recorded = metadata.get("artifact_sha256")
    if recorded is None and isinstance(artifact, dict):
        recorded = artifact.get("sha256")
    if recorded != archive_sha256:
        raise rc.ReleaseFailure(
            f"{path.name} records archive sha256 {recorded}, observed {archive_sha256}"
        )
    binary = metadata.get("binary")
    if binary_sha256 is not None and isinstance(binary, dict):
        if binary.get("sha256") != binary_sha256:
            raise rc.ReleaseFailure(
                f"{path.name} records binary sha256 {binary.get('sha256')}, "
                f"extracted {binary_sha256}"
            )


def compare_frozen_outputs(repo_root: Path, binary: Path, out: Path) -> str:
    """Linux: every case of nightly.yml, since zig linked this file and the sets A to H ran on another linker's. Windows
    and macOS: the rows that `published-binaries.yml` compares after the release."""
    out.mkdir(parents=True, exist_ok=True)
    jobs = os.cpu_count() or 4
    if sys.platform.startswith("linux"):
        counts, failures = published.run_ci_regressions(repo_root, binary, out, jobs, all_cases=True)
    else:
        counts, failures = published.run_fixtures(repo_root, binary, out, jobs)
    if failures:
        shown = "\n  ".join(failures[:20])
        raise rc.ReleaseFailure(f"{len(failures)} differences from the frozen outputs ({counts}):\n  {shown}")
    return counts


def verify(
    repo_root: Path,
    archives: Path,
    target: str,
    node: str,
    runner: Path | None,
    frozen_outputs: Path | None = None,
) -> dict[str, object]:
    contract = rc.load_contract(repo_root)
    specs = [item for item in contract["artifacts"] if item["target"] == target]
    if len(specs) != 1:
        raise rc.ReleaseFailure(f"target {target} is not one artifact of the RC contract")
    spec = specs[0]
    kind = str(spec["kind"])
    if frozen_outputs is not None and kind != "native":
        raise rc.ReleaseFailure("--frozen-outputs is for a native archive")
    archive = archives / str(spec["filename"])
    if not archive.is_file():
        raise rc.ReleaseFailure(f"archive is missing: {archive}")

    observed = rc.sha256_path(archive)
    expected = read_checksum_sidecar(archive)
    if observed != expected:
        raise rc.ReleaseFailure(
            f"archive sha256 differs from its sidecar: sidecar {expected}, observed {observed}"
        )

    filename = str(spec["filename"])
    root_name = filename.removesuffix(".tar.gz").removesuffix(".zip").removesuffix(".crate")
    result: dict[str, object] = {"archive": archive.name, "target": target, "archive_sha256": observed}
    with tempfile.TemporaryDirectory(prefix="losat-rc-verify-") as temp_dir:
        try:
            extracted_root = rc.extract_archive(archive, Path(temp_dir), root_name)
        except (tarfile.TarError, zipfile.BadZipFile) as error:
            raise rc.ReleaseFailure(f"cannot extract {archive.name}: {error}") from error
        if kind == "source":
            check_metadata(archive, observed, None)
            result["status"] = "PASS"
            return result
        binary = extracted_root / str(spec["binary_name"])
        if not binary.is_file():
            raise rc.ReleaseFailure(f"extracted archive has no {spec['binary_name']}")
        if kind == "native":
            binary.chmod(0o755)
            prefix = [str(binary)]
        else:
            script = runner if runner is not None else repo_root / str(spec["runner_script"])
            if not script.is_file():
                raise rc.ReleaseFailure(f"WASI runner script is missing: {script}")
            if target == "wasm32-wasip1-threads":
                result["shared_memory_guard"] = rc.threaded_guard_record(node, repo_root, binary)
            prefix = rc.wasm_command_prefix(node, script.resolve(), binary)
        result["version"] = rc.version_output(prefix, repo_root, contract)
        result["smoke"] = rc.run_smoke(prefix, repo_root, contract)
        binary_sha256 = rc.sha256_path(binary)
        result["binary_sha256"] = binary_sha256
        check_metadata(archive, observed, binary_sha256)
        if frozen_outputs is not None:
            result["frozen_outputs"] = compare_frozen_outputs(repo_root, binary, frozen_outputs)
    result["status"] = "PASS"
    return result


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, required=True)
    parser.add_argument("--archives", type=Path, required=True, help="the folder with the archive and its sidecars")
    parser.add_argument("--target", required=True)
    parser.add_argument("--node", default="node")
    parser.add_argument("--runner", type=Path, default=None)
    parser.add_argument(
        "--frozen-outputs", type=Path, metavar="DIR", help="compare a native binary with the frozen outputs, logs in DIR"
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        result = verify(
            args.repo_root.resolve(),
            args.archives.resolve(),
            args.target,
            args.node,
            args.runner,
            args.frozen_outputs.resolve() if args.frozen_outputs else None,
        )
    except (OSError, rc.ReleaseFailure, rc.subprocess.SubprocessError) as error:
        print(f"RC_ARCHIVE_VERIFY_FAILED: {error}", file=sys.stderr)
        return 1
    print(f"archive  {result['archive']}")
    print(f"sha256   {result['archive_sha256']} (matches sidecar)")
    if "version" in result:
        print(f"version  {result['version']}")
        print(f"binary   {result['binary_sha256']}")
        print("program   case_id                    output_sha256                                                     status")
        for case in result["smoke"]["cases"]:
            print(
                f"{case['program']:<9} {case['case_id']:<26} "
                f"{case['output_sha256']} {case['status']}"
            )
    if "frozen_outputs" in result:
        print(f"frozen   {result['frozen_outputs']}")
    print(f"RC_ARCHIVE_VERIFIED {result['archive']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
