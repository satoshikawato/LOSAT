#!/usr/bin/env python3
"""Assemble and verify the artifacts of a LOSAT release candidate (v0.3.0 on), each for one exact commit.

The release is the version in `LOSAT/Cargo.toml`; its contract is `docs/release/v<version>_rc_contract.json`
(schema 3).  Three commits matter (RELEASE.md, "Release source"; docs/release/v0.3.0_certification_plan.md):

- C, the tested commit of `dev` that the contract names;
- R, the head of `main` to release: C plus commits that change no runtime input;
- the release source of R, its child without the development comments, made by
  `scripts/release_source.py`.  It is the commit built here, and the tag goes on it.

A set of tests may have run on an earlier commit than C when nothing that the set reads changed from
there to C (`unread` in the contract: the paths that a set does not read; it reads every other runtime input).

v0.2.0's contract has schema 2; the tools that read it, and those of v0.1.0, are at the tag v0.2.0.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import importlib.util
import json
import os
import platform
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import zipfile
from pathlib import Path, PurePosixPath
from typing import Callable, Iterable, Sequence


def _load(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


_strip = _load(
    "_losat_strip_release_binary", Path(__file__).resolve().parents[2] / "scripts/strip_release_binary.py"
)

OUTPUT_ENV_KEYS = (
    "CARGO_BUILD_RUSTFLAGS",
    "CARGO_ENCODED_RUSTFLAGS",
    "CC",
    "CFLAGS",
    "CPPFLAGS",
    "LDFLAGS",
    "RUSTC_LINKER",
    "RUSTFLAGS",
)


class ReleaseFailure(RuntimeError):
    """A fail-closed release-candidate gate failure."""


def sha256_path(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def json_bytes(value: object) -> bytes:
    return (json.dumps(value, indent=2, sort_keys=True) + "\n").encode("utf-8")


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(json_bytes(value))


def run_capture(
    command: Sequence[str], cwd: Path, *, clean_losat_environment: bool = False
) -> subprocess.CompletedProcess[str]:
    environment = os.environ.copy()
    if clean_losat_environment:
        for name in tuple(environment):
            if name.startswith("LOSAT_"):
                del environment[name]
    return subprocess.run(
        list(command),
        cwd=cwd,
        env=environment,
        capture_output=True,
        text=True,
        check=False,
    )


def require_success(result: subprocess.CompletedProcess[str], label: str) -> None:
    if result.returncode != 0:
        details = (result.stderr or result.stdout).strip()
        raise ReleaseFailure(f"{label} failed ({result.returncode}): {details}")


def require_sha(value: str, label: str) -> str:
    if len(value) != 40 or any(character not in "0123456789abcdef" for character in value):
        raise ReleaseFailure(f"{label} must be exactly 40 lowercase hexadecimal digits")
    return value


def package_version(repo_root: Path) -> str:
    cargo_toml = repo_root / "LOSAT/Cargo.toml"
    with cargo_toml.open("rb") as handle:
        manifest = tomllib.load(handle)
    value = manifest.get("package", {}).get("version")
    if not isinstance(value, str):
        raise ReleaseFailure("LOSAT package version is missing")
    return value


def capture_toolchain(
    repo_root: Path,
    target: str,
    contract: dict[str, object],
    *,
    require_native_host: bool,
    node: str | None = None,
) -> dict[str, object]:
    rustc = run_capture(["rustc", "-vV"], repo_root)
    cargo = run_capture(["cargo", "-V"], repo_root)
    require_success(rustc, "rustc identity")
    require_success(cargo, "Cargo identity")
    authority = contract["cert_toolchain"]
    rust_version = str(authority["rust"])
    cargo_version = str(authority["cargo"])
    if not rustc.stdout.startswith(f"rustc {rust_version} "):
        raise ReleaseFailure("rustc differs from CERT_TOOLCHAIN")
    if not cargo.stdout.startswith(f"cargo {cargo_version} "):
        raise ReleaseFailure("Cargo differs from CERT_TOOLCHAIN")
    host = next(
        (
            line.removeprefix("host: ")
            for line in rustc.stdout.splitlines()
            if line.startswith("host: ")
        ),
        "",
    )
    if require_native_host and host != target:
        raise ReleaseFailure(f"native target/host mismatch: target={target}, host={host}")
    expected_environment = authority["output_affecting_environment"]
    environment = {key: os.environ.get(key, "") for key in OUTPUT_ENV_KEYS}
    if environment != expected_environment:
        raise ReleaseFailure(
            f"output-affecting build environment differs from RC contract: {environment}"
        )
    metadata: dict[str, object] = {
        "rustc_vV": rustc.stdout.splitlines(),
        "cargo_V": cargo.stdout.strip(),
        "host": host,
        "target": target,
        "profile": authority["profile"],
        "locked": authority["locked"],
        "environment": environment,
        "python": sys.version,
        "runner": {
            "platform": platform.platform(),
            "machine": platform.machine(),
            "RUNNER_OS": os.environ.get("RUNNER_OS", ""),
            "RUNNER_ARCH": os.environ.get("RUNNER_ARCH", ""),
            "ImageOS": os.environ.get("ImageOS", ""),
            "ImageVersion": os.environ.get("ImageVersion", ""),
        },
    }
    if node is not None:
        node_result = run_capture([node, "--version"], repo_root)
        require_success(node_result, "Node identity")
        if node_result.stdout.strip() != f"v{authority['node']}":
            raise ReleaseFailure("Node differs from CERT_TOOLCHAIN")
        metadata["node_V"] = node_result.stdout.strip()
    return metadata


def binary_architecture(path: Path) -> str:
    data = path.read_bytes()[:4096]
    if data.startswith(b"\x7fELF") and len(data) >= 20:
        byteorder = "little" if data[5] == 1 else "big"
        machine = int.from_bytes(data[18:20], byteorder)
        return {62: "x86_64", 183: "arm64"}.get(machine, "unknown")
    if data.startswith(b"MZ") and len(data) >= 64:
        pe_offset = int.from_bytes(data[60:64], "little")
        with path.open("rb") as handle:
            handle.seek(pe_offset)
            header = handle.read(6)
        if header[:4] != b"PE\0\0":
            raise ReleaseFailure(f"invalid PE header: {path}")
        return {0x8664: "x86_64", 0xAA64: "arm64"}.get(
            int.from_bytes(header[4:6], "little"), "unknown"
        )
    if len(data) >= 8 and data[:4] in {b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe"}:
        cpu_type = int.from_bytes(data[4:8], "little")
        return {0x01000007: "x86_64", 0x0100000C: "arm64"}.get(cpu_type, "unknown")
    if len(data) >= 8 and data[:4] in {b"\xfe\xed\xfa\xcf", b"\xfe\xed\xfa\xce"}:
        cpu_type = int.from_bytes(data[4:8], "big")
        return {0x01000007: "x86_64", 0x0100000C: "arm64"}.get(cpu_type, "unknown")
    raise ReleaseFailure(f"unsupported native executable format: {path}")


def expected_architecture(target: str) -> str:
    if target.startswith("x86_64-"):
        return "x86_64"
    if target.startswith("aarch64-"):
        return "arm64"
    raise ReleaseFailure(f"unsupported native release target: {target}")


def tar_bytes(entries: Iterable[tuple[str, bytes, int]]) -> bytes:
    with tempfile.TemporaryFile() as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0) as compressed:
            with tarfile.open(
                fileobj=compressed, mode="w", format=tarfile.USTAR_FORMAT
            ) as archive:
                for name, data, mode in sorted(entries):
                    info = tarfile.TarInfo(name)
                    info.size = len(data)
                    info.mode = mode
                    info.mtime = 0
                    info.uid = 0
                    info.gid = 0
                    info.uname = ""
                    info.gname = ""
                    archive.addfile(info, fileobj=_BytesReader(data))
        raw.seek(0)
        return raw.read()


class _BytesReader:
    def __init__(self, data: bytes):
        self.data = data
        self.offset = 0

    def read(self, size: int = -1) -> bytes:
        if size < 0:
            size = len(self.data) - self.offset
        chunk = self.data[self.offset : self.offset + size]
        self.offset += len(chunk)
        return chunk


def zip_bytes(entries: Iterable[tuple[str, bytes, int]]) -> bytes:
    with tempfile.TemporaryFile() as raw:
        with zipfile.ZipFile(
            raw, mode="w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
        ) as archive:
            for name, data, mode in sorted(entries):
                info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
                info.compress_type = zipfile.ZIP_DEFLATED
                info.create_system = 3
                info.external_attr = (stat.S_IFREG | mode) << 16
                archive.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
        raw.seek(0)
        return raw.read()


def safe_member_name(name: str, expected_root: str) -> None:
    path = PurePosixPath(name)
    if path.is_absolute() or ".." in path.parts or not path.parts:
        raise ReleaseFailure(f"unsafe archive member: {name}")
    if path.parts[0] != expected_root:
        raise ReleaseFailure(f"archive member is outside expected root {expected_root}: {name}")


def extract_archive(archive: Path, destination: Path, expected_root: str) -> Path:
    if archive.suffix == ".zip":
        with zipfile.ZipFile(archive) as handle:
            for info in handle.infolist():
                safe_member_name(info.filename, expected_root)
                mode = info.external_attr >> 16
                if stat.S_ISLNK(mode):
                    raise ReleaseFailure(f"archive contains a symlink: {info.filename}")
            handle.extractall(destination)
    else:
        with tarfile.open(archive, "r:gz") as handle:
            for member in handle.getmembers():
                safe_member_name(member.name, expected_root)
                if not member.isfile():
                    raise ReleaseFailure(f"archive contains a non-file member: {member.name}")
            handle.extractall(destination, filter="data")
    root = destination / expected_root
    if not root.is_dir():
        raise ReleaseFailure("extracted artifact root is missing")
    return root


def write_sidecars(
    artifact: Path, output_dir: Path, metadata: dict[str, object]
) -> None:
    write_json(output_dir / f"{artifact.name}.metadata.json", metadata)
    checksum = sha256_path(artifact)
    (output_dir / f"{artifact.name}.sha256").write_text(
        f"{checksum}  {artifact.name}\n", encoding="utf-8", newline="\n"
    )


def crate_members(crate: Path, expected_root: str) -> list[str]:
    members: list[str] = []
    manifest_bytes: bytes | None = None
    with tarfile.open(crate, "r:gz") as handle:
        for member in handle.getmembers():
            safe_member_name(member.name, expected_root)
            if not member.isfile():
                raise ReleaseFailure(f"source crate contains a non-file member: {member.name}")
            members.append(member.name)
            if member.name == f"{expected_root}/Cargo.toml":
                extracted = handle.extractfile(member)
                if extracted is None:
                    raise ReleaseFailure("source crate Cargo.toml cannot be read")
                manifest_bytes = extracted.read()
    required = {
        f"{expected_root}/Cargo.toml",
        f"{expected_root}/Cargo.lock",
        f"{expected_root}/README.md",
    }
    missing = required.difference(members)
    if missing:
        raise ReleaseFailure(f"source crate is missing required files: {sorted(missing)}")
    try:
        manifest = tomllib.loads((manifest_bytes or b"").decode("utf-8"))
    except (UnicodeDecodeError, tomllib.TOMLDecodeError) as error:
        raise ReleaseFailure(f"source crate Cargo.toml is invalid: {error}") from error
    package = manifest.get("package", {})
    license_id = package.get("license")
    license_file = package.get("license-file") or package.get("license_file")
    if not isinstance(license_id, str) or not license_id.strip():
        if not isinstance(license_file, str) or not license_file.strip():
            raise ReleaseFailure("source crate has no license metadata")
        if f"{expected_root}/{license_file}" not in members:
            raise ReleaseFailure("source crate license-file is missing")
    forbidden_parts = {"target", "__pycache__", ".tmp", "losat_out", "blast_out", "ncbi_out"}
    for name in members:
        if forbidden_parts.intersection(PurePosixPath(name).parts):
            raise ReleaseFailure(f"source crate contains generated/scratch content: {name}")
        if name.endswith((".pyc", ".tmp")) or (
            name.endswith(".orig") and name != f"{expected_root}/Cargo.toml.orig"
        ):
            raise ReleaseFailure(f"source crate contains generated/scratch content: {name}")
    return sorted(members)


def read_sidecar(path: Path) -> dict[str, object]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ReleaseFailure(f"cannot read artifact metadata {path}: {error}") from error
    if not isinstance(value, dict):
        raise ReleaseFailure(f"artifact metadata is not an object: {path}")
    return value


# The license files of a binary archive, from the repository root, in archive order: LOSAT's license
# and the licenses of the code in the binary (THIRD_PARTY_NOTICES by hand, THIRD_PARTY_LICENSES
# generated by scripts/third_party_licenses.py, which CI checks). v0.1.0's archives carry LICENSE only.
LICENSE_DOCUMENTS = ("LICENSE", "THIRD_PARTY_NOTICES", "THIRD_PARTY_LICENSES")


def archive_entries(
    repo_root: Path,
    root_name: str,
    binary_name: str,
    binary: Path,
    metadata: dict[str, object],
) -> list[tuple[str, bytes, int]]:
    return [
        (f"{root_name}/{binary_name}", binary.read_bytes(), 0o755),
        *((f"{root_name}/{name}", (repo_root / name).read_bytes(), 0o644) for name in LICENSE_DOCUMENTS),
        (f"{root_name}/README.md", (repo_root / "README.md").read_bytes(), 0o644),
        (f"{root_name}/RELEASE-METADATA.json", json_bytes(metadata), 0o644),
    ]


SCHEMA_VERSION = 3
SIDECAR_SCHEMA_VERSION = 3
EXPECTED_ARTIFACTS = (
    ("native", "x86_64-unknown-linux-gnu"),
    ("native", "aarch64-unknown-linux-gnu"),
    ("native", "x86_64-pc-windows-msvc"),
    ("native", "aarch64-apple-darwin"),
    ("native", "x86_64-apple-darwin"),
    ("wasm", "wasm32-wasip1"),
    ("wasm", "wasm32-wasip1-threads"),
    ("source", "source"),
)
SMOKE_PROGRAMS = frozenset({"blastn", "blastp", "blastx", "tblastn", "tblastx"})
SMOKE_PLACEHOLDERS = ("{query}", "{subject}", "{output}")
WASM_KIND_BY_TARGET = {
    "wasm32-wasip1": "serial-command",
    "wasm32-wasip1-threads": "threaded-command",
}
EXPECTED_RUN_KEYS = ("B", "C", "F", "G", "H", "I")
TESTED_RUN_KEYS = ("B", "C", "F", "G", "H")
LOCAL_EVIDENCE_KEYS = ("A", "D", "E")
SET_KEYS = (*LOCAL_EVIDENCE_KEYS, *TESTED_RUN_KEYS, "J")
HEX = "0123456789abcdef"


def is_hex(value: object, length: int) -> bool:
    return (
        isinstance(value, str)
        and len(value) == length
        and all(character in HEX for character in value)
    )


def contract_path(version: str) -> Path:
    return Path(f"docs/release/v{version}_rc_contract.json")


def load_contract(repo_root: Path, version: str | None = None) -> dict[str, object]:
    """The contract of `version`, by default the version of the checkout's LOSAT/Cargo.toml."""
    version = version or package_version(repo_root)
    path = repo_root / contract_path(version)
    try:
        contract = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ReleaseFailure(f"cannot read RC contract {path}: {error}") from error
    if not isinstance(contract, dict):
        raise ReleaseFailure("RC contract is not an object")
    if contract.get("schema_version") != SCHEMA_VERSION:
        raise ReleaseFailure("unsupported RC contract schema")
    if contract.get("release") != f"v{version}" or contract.get("package_version") != version:
        raise ReleaseFailure(f"RC contract {path.name} is not of version {version}")
    artifacts = contract.get("artifacts")
    if not isinstance(artifacts, list) or len(artifacts) != len(EXPECTED_ARTIFACTS):
        raise ReleaseFailure(f"RC contract must declare exactly {len(EXPECTED_ARTIFACTS)} artifacts")
    if not all(isinstance(item, dict) for item in artifacts):
        raise ReleaseFailure("RC contract artifacts must be objects")
    filenames = [item.get("filename") for item in artifacts]
    if (
        len(filenames) != len(set(filenames))
        or any(not isinstance(name, str) or not name for name in filenames)
    ):
        raise ReleaseFailure("RC artifact filenames must be unique and non-empty")
    if any(f"-{version}" not in name for name in filenames):
        raise ReleaseFailure(f"RC artifact filenames must name version {version}")
    observed = sorted((str(item.get("kind")), str(item.get("target"))) for item in artifacts)
    if observed != sorted(EXPECTED_ARTIFACTS):
        raise ReleaseFailure("RC contract artifacts must be one per release target")
    hash_policy = contract.get("binary_hash_policy")
    if (
        not isinstance(hash_policy, dict)
        or hash_policy.get("cross_runner_binary_equality_required") is not False
    ):
        raise ReleaseFailure("RC binary hash policy must reject cross-runner equality claims")
    for item in artifacts:
        if item["kind"] == "wasm":
            runner = item.get("runner_script")
            if not isinstance(runner, str) or not runner:
                raise ReleaseFailure("RC wasm artifacts require a runner_script")
        if item["kind"] != "source" and not item.get("binary_name"):
            raise ReleaseFailure("RC executable artifacts require a binary_name")
    validate_smoke_definitions(contract.get("smoke"))
    validate_lineage_shape(contract.get("certification_lineage"))
    publication = contract.get("publication")
    if (
        not isinstance(publication, dict)
        or not publication
        or any(value is not False for value in publication.values())
    ):
        raise ReleaseFailure("RC contract publication flags must all be false")
    toolchain = contract.get("cert_toolchain")
    if not isinstance(toolchain, dict) or any(
        not isinstance(toolchain.get(key), str) or not toolchain[key]
        for key in ("rust", "cargo", "node", "profile")
    ):
        raise ReleaseFailure("RC contract toolchain is incomplete")
    return contract


def validate_smoke_definitions(smoke: object) -> None:
    if not isinstance(smoke, list) or len(smoke) != len(SMOKE_PROGRAMS):
        raise ReleaseFailure("RC contract must declare exactly five smoke cases")
    programs = []
    for case in smoke:
        if not isinstance(case, dict):
            raise ReleaseFailure("RC smoke case is not an object")
        programs.append(case.get("program"))
        arguments = case.get("arguments")
        if not isinstance(arguments, list) or not all(isinstance(a, str) for a in arguments):
            raise ReleaseFailure("RC smoke arguments must be a list of strings")
        if arguments[:1] != [case.get("program")]:
            raise ReleaseFailure("RC smoke arguments must start with the program name")
        for placeholder in SMOKE_PLACEHOLDERS:
            if arguments.count(placeholder) != 1:
                raise ReleaseFailure(f"RC smoke arguments need exactly one {placeholder}")
        if (
            "-num_threads" not in arguments
            or arguments[arguments.index("-num_threads") + 1 : arguments.index("-num_threads") + 2]
            != ["1"]
        ):
            raise ReleaseFailure("RC smoke arguments must pass -num_threads 1")
        if not is_hex(case.get("expected_output_sha256"), 64):
            raise ReleaseFailure("RC smoke expected_output_sha256 must be 64 hex digits")
        for key in ("case_id", "query", "subject"):
            if not isinstance(case.get(key), str) or not case[key]:
                raise ReleaseFailure(f"RC smoke case needs {key}")
    if set(programs) != SMOKE_PROGRAMS or len(set(programs)) != len(programs):
        raise ReleaseFailure("RC smoke cases must cover each of the five programs once")


def validate_lineage_shape(lineage: object) -> None:
    if not isinstance(lineage, dict):
        raise ReleaseFailure("RC contract has no certification_lineage")
    paths = lineage.get("runtime_input_paths")
    excludes = lineage.get("runtime_input_excludes")
    if (
        not isinstance(paths, list)
        or not paths
        or not all(isinstance(item, str) and item for item in paths)
        or not isinstance(excludes, list)
        or not all(isinstance(item, str) and item for item in excludes)
    ):
        raise ReleaseFailure("RC lineage runtime input paths are malformed")
    documents = lineage.get("runtime_input_documents")
    if not isinstance(documents, list) or not all(isinstance(item, str) and item for item in documents):
        raise ReleaseFailure("RC lineage runtime input documents are malformed")
    unread = lineage.get("unread")
    if not isinstance(unread, list) or not all(
        isinstance(item, dict)
        and isinstance(item.get("paths"), list)
        and item["paths"]
        and all(isinstance(path, str) and path for path in item["paths"])
        and isinstance(item.get("sets"), list)
        and item["sets"]
        and set(item["sets"]) <= set(SET_KEYS)
        for item in unread
    ):
        raise ReleaseFailure("RC lineage unread paths are malformed")
    runs = lineage.get("runs")
    if not isinstance(runs, dict) or sorted(runs) != list(EXPECTED_RUN_KEYS):
        raise ReleaseFailure("RC lineage runs must be B, C, F, G, H, I")
    if not all(isinstance(runs[label].get("jobs"), list) and runs[label]["jobs"] for label in TESTED_RUN_KEYS):
        raise ReleaseFailure("RC lineage runs must name the jobs that decide")
    local = lineage.get("local_evidence")
    if not isinstance(local, dict) or sorted(local) != list(LOCAL_EVIDENCE_KEYS):
        raise ReleaseFailure("RC lineage local_evidence must be A, D, E")
    ws = lineage.get("ws_evidence")
    if (
        not isinstance(ws, dict)
        or not isinstance(ws.get("J"), dict)
        or not isinstance(ws["J"].get("records"), dict)
        or not ws["J"]["records"]
    ):
        raise ReleaseFailure("RC lineage ws_evidence needs the records of J")


def artifact_spec(
    contract: dict[str, object], kind: str, target: str
) -> dict[str, object]:
    matches = [
        item
        for item in contract["artifacts"]
        if isinstance(item, dict)
        and item.get("kind") == kind
        and item.get("target") == target
    ]
    if len(matches) != 1:
        raise ReleaseFailure(f"RC contract has no unique {kind}/{target} artifact")
    return matches[0]


def require_run(label: str, run: object) -> None:
    run_id = run.get("run_id") if isinstance(run, dict) else None
    if not isinstance(run_id, int) or isinstance(run_id, bool) or run_id <= 0:
        raise ReleaseFailure(f"contract not filled: run {label} has no positive run_id")
    if run.get("conclusion") != "success":
        raise ReleaseFailure(f"run {label} ({run_id}) did not conclude with success")


def git_has_commit(repo_root: Path, commit: str) -> bool:
    return run_capture(["git", "cat-file", "-e", f"{commit}^{{commit}}"], repo_root).returncode == 0


def git_is_ancestor(repo_root: Path, ancestor: str, descendant: str) -> bool:
    result = run_capture(
        ["git", "merge-base", "--is-ancestor", ancestor, descendant], repo_root
    )
    if result.returncode not in (0, 1):
        raise ReleaseFailure(
            f"git cannot compare {ancestor} with {descendant}: {result.stderr.strip()}"
        )
    return result.returncode == 0


def require_unchanged(
    repo_root: Path, old: str, new: str, lineage: dict[str, object], unread: Sequence[str], failure: str,
    also: Sequence[str] = (),
) -> None:
    """Fail with `failure` and the files when a runtime input outside `unread`, or a file of `also`, differs from
    `old` to `new`."""
    def changed(paths: Sequence[str], left_out: Sequence[str] = ()) -> list[str]:
        if not paths:
            return []
        command = ["git", "diff", "--name-only", "--no-renames", old, new, "--", *paths, *left_out]
        result = run_capture(command, repo_root)
        require_success(result, "runtime input diff")
        return result.stdout.splitlines()

    not_read = [f":(exclude,glob){item}" for item in unread]
    excludes = [f":(exclude){item}" for item in lineage["runtime_input_excludes"]]
    names = sorted(
        {
            *changed(lineage["runtime_input_paths"], [*excludes, *not_read]),
            *changed(lineage["runtime_input_documents"], not_read),
            *changed(also),
        }
    )
    if names:
        more = f" and {len(names) - 5} more" if len(names) > 5 else ""
        raise ReleaseFailure(f"{failure}: {', '.join(names[:5])}{more}")


def tested_commits(lineage: dict[str, object]) -> dict[str, object]:
    """The commit that each set of tests ran on."""
    sets = {**lineage["local_evidence"], **lineage["runs"], "J": lineage["ws_evidence"]["J"]}
    return {
        label: sets[label].get("commit") if isinstance(sets[label], dict) else None for label in SET_KEYS
    }


def rules_of(contract: dict[str, object]) -> dict[str, object]:
    """The contract without the values that are filled in after the tests."""
    rules = json.loads(json.dumps(contract))
    lineage = rules["certification_lineage"]
    lineage["candidate_sha"] = None
    for run in lineage["runs"].values():
        run.update(commit=None, run_id=None, conclusion=None)
    for item in lineage["local_evidence"].values():
        item.update(commit=None, evidence_sha256=None)
    records = lineage["ws_evidence"]["J"]
    records.update(commit=None, records=dict.fromkeys(records["records"]))
    return rules


def require_rules_of_the_tested_commit(repo_root: Path, tested: str, contract: dict[str, object]) -> None:
    """The commit that fills the contract changes none of its rules (what a set reads, commands, smoke cases)."""
    path = contract_path(str(contract["package_version"])).as_posix()
    result = run_capture(["git", "show", f"{tested}:{path}"], repo_root)
    require_success(result, f"read {path} at the tested commit")
    old, new = rules_of(json.loads(result.stdout)), rules_of(contract)
    if old != new:
        lineages = old.pop("certification_lineage"), new.pop("certification_lineage")
        names = [key for a, b in ((old, new), lineages) for key in sorted({*a, *b}) if a.get(key) != b.get(key)]
        raise ReleaseFailure(f"the contract's rules changed after the tested commit {tested}: {', '.join(names)}")


def evidence_file(repo_root: Path, name: object, label: str) -> Path:
    """The file `name` of the repository."""
    path = (repo_root / name).resolve() if isinstance(name, str) and name else None
    if path is None or not path.is_relative_to(repo_root.resolve()) or not path.is_file():
        raise ReleaseFailure(f"{label} is no file of the repository: {name}")
    return path


def require_evidence(repo_root: Path, label: str, item: dict[str, object]) -> None:
    """The manifest has the contract's hash, and every file it lists (path, bytes, sha256) is there as listed."""
    if not is_hex(item.get("evidence_sha256"), 64):
        raise ReleaseFailure(f"contract not filled: local evidence {label} has no 64-hex evidence_sha256")
    manifest = evidence_file(repo_root, item.get("evidence_manifest"), f"local evidence {label}: the manifest")
    if sha256_path(manifest) != item["evidence_sha256"]:
        raise ReleaseFailure(f"local evidence {label}: {item['evidence_manifest']} is not the file of evidence_sha256")
    header, *rows = manifest.read_text(encoding="utf-8").splitlines() or [""]
    if header.split("\t") != ["path", "bytes", "sha256"] or not rows:
        raise ReleaseFailure(f"local evidence {label}: {item['evidence_manifest']} lists no file")
    for row in rows:
        name, _, digest = (row.split("\t") + ["", ""])[:3]
        if sha256_path(evidence_file(repo_root, name, f"local evidence {label}: a listed file")) != digest:
            raise ReleaseFailure(f"local evidence {label}: {name} differs from its manifest")
    if item.get("commit_file") not in [row.split("\t")[0] for row in rows]:
        raise ReleaseFailure(f"local evidence {label}: the manifest does not list {item.get('commit_file')}")
    require_commit_named(repo_root, item["commit_file"], item["commit"], f"local evidence {label}")


def require_commit_named(repo_root: Path, name: str, commit: str, label: str) -> None:
    """The evidence names the commit that the contract gives its set: it is not that of an earlier commit."""
    if commit not in evidence_file(repo_root, name, label).read_text(encoding="utf-8"):
        raise ReleaseFailure(f"{label}: {name} does not name the set's commit {commit}")


def check_runs(contract: dict[str, object], repository: str, fetch: Callable[[str], object]) -> list[str]:
    """Compare every run of the contract with GitHub: its workflow, its commit, its result (unless other jobs than the
    named ones may fail), and the jobs and steps that decide: a run that skipped them ends with success too.
    `fetch` reads a path of GitHub's API."""
    lines = []
    for label in TESTED_RUN_KEYS:
        run = contract["certification_lineage"]["runs"][label]
        require_run(label, run)
        where = f"repos/{repository}/actions/runs/{run['run_id']}"
        found = fetch(where)
        workflow = str(found.get("path", "")).partition("@")[0]
        if workflow != f".github/workflows/{run['workflow']}":
            raise ReleaseFailure(f"run {label} ({run['run_id']}) is a run of {workflow}, not of {run['workflow']}")
        if found.get("head_sha") != run["commit"]:
            raise ReleaseFailure(
                f"run {label} ({run['run_id']}) ran on {found.get('head_sha')}, not on {run['commit']}"
            )
        jobs = fetch(f"{where}/jobs?per_page=100")["jobs"]
        results = [] if run.get("other_jobs_may_fail") else [("the run", [found.get("conclusion")])]
        results += [(f"job {name}", [job["conclusion"] for job in jobs if job["name"] == name]) for name in run["jobs"]]
        steps = [step for job in jobs if job["name"] in run["jobs"] for step in job.get("steps", [])]
        results += [
            (f"step {name}", [step["conclusion"] for step in steps if step["name"] == name])
            for name in run.get("steps", [])
        ]
        for what, ends in results:
            if ends != ["success"]:
                ended = ", ".join(map(str, ends)) or "nothing: it is not there"
                raise ReleaseFailure(f"run {label} ({run['run_id']}): {what} ended with {ended} on GitHub")
        lines.append(f"{label}: {run['workflow']} {run['run_id']} on {run['commit']}, {', '.join(run['jobs'])}")
    return lines


def github_api(path: str) -> object:
    result = subprocess.run(["gh", "api", path], capture_output=True, text=True, check=False)
    if result.returncode:
        raise ReleaseFailure(f"GitHub does not answer for {path}: {result.stderr.strip()}")
    return json.loads(result.stdout)


def same_tree(repo_root: Path, one: str, other: str) -> bool:
    result = run_capture(["git", "rev-parse", f"{one}^{{tree}}", f"{other}^{{tree}}"], repo_root)
    require_success(result, "compare two trees")
    return len(set(result.stdout.split())) == 1


def released_commit(repo_root: Path, candidate_sha: str) -> str:
    """The commit whose release source the candidate is (scripts/release_source.py)."""
    result = run_capture(
        [sys.executable, "-I", str(repo_root / "scripts/release_source.py"), "verify", candidate_sha], repo_root
    )
    if result.returncode:
        raise ReleaseFailure(f"the candidate is not a release source: {result.stderr.strip()}")
    parent = run_capture(["git", "rev-parse", "--verify", f"{candidate_sha}^"], repo_root)
    require_success(parent, "resolve the released commit")
    return parent.stdout.strip()


def validate_candidate(
    repo_root: Path,
    candidate_sha: str,
    contract: dict[str, object],
    *,
    allow_unfilled_lineage: bool = False,
) -> bool:
    """Check the commit and the lineage; return whether the lineage was checked."""
    require_sha(candidate_sha, "candidate SHA")
    head = run_capture(["git", "rev-parse", "HEAD"], repo_root)
    require_success(head, "resolve candidate HEAD")
    if head.stdout.strip() != candidate_sha:
        raise ReleaseFailure(
            f"candidate SHA mismatch: expected {candidate_sha}, observed {head.stdout.strip()}"
        )
    if package_version(repo_root) != contract["package_version"]:
        raise ReleaseFailure("Cargo package version differs from the RC contract")

    if allow_unfilled_lineage:
        if os.environ.get("GITHUB_ACTIONS"):
            raise ReleaseFailure(
                "--allow-unfilled-lineage is a local dry-run flag and is refused under GITHUB_ACTIONS"
            )
        print(
            "WARNING: certification lineage and run identifiers are NOT checked "
            "(--allow-unfilled-lineage); the output is not a release candidate",
            file=sys.stderr,
        )
        return False

    released = released_commit(repo_root, candidate_sha)
    lineage = contract["certification_lineage"]
    tested = lineage.get("candidate_sha")
    if not is_hex(tested, 40):
        raise ReleaseFailure(
            "contract not filled: certification_lineage.candidate_sha must be 40 lowercase hex digits"
        )
    if not git_is_ancestor(repo_root, tested, released):
        raise ReleaseFailure(f"{released} does not descend from the tested commit {tested}")
    require_unchanged(
        repo_root, tested, released, lineage, (), f"{released} changes runtime inputs after the tested commit"
    )
    require_rules_of_the_tested_commit(repo_root, tested, contract)

    for label, commit in tested_commits(lineage).items():
        if not is_hex(commit, 40):
            raise ReleaseFailure(f"contract not filled: set {label} names no commit")
        # A run of the promotion's pull request may stand on a merge commit that holds C's files.
        if commit == tested or (git_has_commit(repo_root, commit) and same_tree(repo_root, commit, tested)):
            continue
        if not git_is_ancestor(repo_root, commit, tested):
            raise ReleaseFailure(f"set {label} ran on {commit}, which is no ancestor of {tested}")
        unread = [path for item in lineage["unread"] if label in item["sets"] for path in item["paths"]]
        run = lineage["runs"].get(label)
        require_unchanged(
            repo_root, commit, tested, lineage, unread,
            f"set {label} must run again: what it reads changed after its commit {commit}",
            [f".github/workflows/{run['workflow']}"] if run else [],
        )

    for label in TESTED_RUN_KEYS:
        require_run(label, lineage["runs"][label])
    for label, item in sorted(lineage["local_evidence"].items()):
        require_evidence(repo_root, label, item)
    for label, record in sorted(lineage["ws_evidence"]["J"]["records"].items()):
        if not isinstance(record, str) or not record:
            raise ReleaseFailure(f"contract not filled: ws evidence J {label} has no record")
        evidence_file(repo_root, record, f"ws evidence J {label}: the record")
        require_commit_named(repo_root, record, lineage["ws_evidence"]["J"]["commit"], f"ws evidence J {label}")
    return True


def version_output(command_prefix: Sequence[str], repo_root: Path, contract: dict[str, object]) -> str:
    result = run_capture(
        [*command_prefix, "--version"], repo_root, clean_losat_environment=True
    )
    require_success(result, "LOSAT --version")
    if result.stderr:
        raise ReleaseFailure(f"LOSAT --version wrote stderr: {result.stderr.strip()}")
    expected = f"losat {contract['package_version']}"
    observed = result.stdout.strip()
    if observed != expected:
        raise ReleaseFailure(
            f"LOSAT version mismatch: expected {expected}, observed {observed}"
        )
    return observed


def wasm_command_prefix(
    node: str, runner: Path, binary: Path
) -> list[str]:
    return [node, "--no-warnings", str(runner), str(binary)]


def smoke_command(
    command_prefix: Sequence[str], repo_root: Path, case: dict[str, object], output: Path
) -> list[str]:
    # The WASI runners preopen "/" so the inputs are passed as absolute paths.
    replacements = {
        "{query}": str((repo_root / str(case["query"])).resolve()),
        "{subject}": str((repo_root / str(case["subject"])).resolve()),
        "{output}": str(output),
    }
    arguments = [replacements.get(str(item), str(item)) for item in case["arguments"]]
    return [*command_prefix, *arguments]


# NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/cmdline_flags.cpp:46-107
# The RC smoke invokes already-certified LOSAT CLI arguments for each program; this
# release helper does not implement, normalize, or classify BLAST behavior.
def run_smoke(
    command_prefix: Sequence[str], repo_root: Path, contract: dict[str, object]
) -> dict[str, object]:
    records: list[dict[str, str]] = []
    for case in contract["smoke"]:
        program = str(case["program"])
        for key in ("query", "subject"):
            if not (repo_root / str(case[key])).is_file():
                raise ReleaseFailure(f"RC smoke fixture is missing: {case[key]}")
        with tempfile.TemporaryDirectory(prefix="losat-rc-smoke-") as temp_dir:
            output = Path(temp_dir) / "smoke.out"
            result = run_capture(
                smoke_command(command_prefix, repo_root, case, output),
                repo_root,
                clean_losat_environment=True,
            )
            require_success(result, f"representative {program} smoke")
            if result.stdout or result.stderr:
                raise ReleaseFailure(
                    f"representative {program} smoke wrote unexpected console output"
                )
            if not output.is_file():
                raise ReleaseFailure(f"representative {program} smoke did not create output")
            observed = sha256_path(output)
        expected = str(case["expected_output_sha256"])
        if observed != expected:
            raise ReleaseFailure(
                f"representative {program} smoke hash mismatch: "
                f"expected {expected}, observed {observed}"
            )
        records.append(
            {
                "program": program,
                "case_id": str(case["case_id"]),
                "output_sha256": observed,
                "status": "PASS",
            }
        )
    return {"status": "PASS", "cases": records}


def check_smoke_record(record: object, contract: dict[str, object], label: str) -> None:
    cases = record.get("cases") if isinstance(record, dict) else None
    expected = [
        {
            "program": case["program"],
            "case_id": case["case_id"],
            "output_sha256": case["expected_output_sha256"],
            "status": "PASS",
        }
        for case in contract["smoke"]
    ]
    if not isinstance(record, dict) or record.get("status") != "PASS" or cases != expected:
        raise ReleaseFailure(f"smoke record of {label} differs from the contract")


# NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:172-176
# Host compatibility only: the threaded Wasm artifact is published with the shared-memory
# guard (`LOSAT/tests/wasi_shared_memory.js guard`, release v0.2.0 DECISIONS 52), so that
# browser hosts run guarded bytes too. An artifact whose guard does not verify is refused.
def threaded_guard_record(node: str, repo_root: Path, binary: Path) -> dict[str, object]:
    result = subprocess.run(
        [node, str(repo_root / "LOSAT/tests/wasi_shared_memory.js"), "verify", str(binary)],
        cwd=repo_root,
        capture_output=True,
        text=True,
        check=False,
    )
    if result.returncode:
        raise ReleaseFailure(
            f"the threaded Wasm artifact has no verified shared-memory guard: {result.stderr.strip()}"
        )
    return json.loads(result.stdout)


# The contract's build command writes the unguarded module. The artifact must be the guard's
# output of that module, and the sidecar names both (the guard's output as `names_removed.input_sha256`),
# so that the bytes trace back to the command.
def threaded_guard_lineage(
    node: str, repo_root: Path, binary: Path, unguarded: Path | None
) -> dict[str, object]:
    record = threaded_guard_record(node, repo_root, binary)
    if unguarded is None:
        raise ReleaseFailure(
            "the threaded Wasm artifact needs --unguarded-binary, the output of the contract's build command"
        )
    with tempfile.TemporaryDirectory(prefix="losat-rc-guard-") as temp_dir:
        result = subprocess.run(
            [
                node,
                str(repo_root / "LOSAT/tests/wasi_shared_memory.js"),
                "guard",
                str(unguarded),
                str(Path(temp_dir) / "guarded.wasm"),
            ],
            cwd=repo_root,
            capture_output=True,
            text=True,
            check=False,
        )
    if result.returncode:
        raise ReleaseFailure(f"cannot guard {unguarded}: {result.stderr.strip()}")
    guard = json.loads(result.stdout)
    if guard["guarded_before"] or guard["output_sha256"] != record["sha256"]:
        raise ReleaseFailure(f"the threaded Wasm artifact is not the guard's output of {unguarded}")
    return {**record, "unguarded_sha256": guard["input_sha256"], "guard_sha256": guard["guard_sha256"]}


def without_names(built: Path, binary: Path) -> dict[str, object]:
    """Write the built file without its function names to `binary` (scripts/strip_release_binary.py)."""
    try:
        return _strip.strip(built, binary)
    except _strip.StripFailure as error:
        raise ReleaseFailure(f"cannot take the function names out of {built}: {error}") from error


def installed_build_tools(spec: dict[str, object], python: str | None) -> dict[str, str]:
    """The versions of the target's build tools in the environment that built it, which must be the contract's."""
    wanted = spec.get("build_tools") or {}
    if not wanted:
        return {}
    if python is None:
        raise ReleaseFailure(f"{spec['target']} needs --build-tools-python: the contract names {', '.join(wanted)}")
    read = "import importlib.metadata as m, sys; print(*map(m.version, sys.argv[1:]), sep='\\n')"
    result = subprocess.run([python, "-I", "-c", read, *wanted], capture_output=True, text=True, check=False)
    require_success(result, "versions of the build tools")
    found = dict(zip(wanted, result.stdout.split(), strict=True))
    if found != wanted:
        raise ReleaseFailure(f"build tools differ from the contract: {found}, not {wanted}")
    return found


def assemble_binary(args: argparse.Namespace, kind: str) -> None:
    with tempfile.TemporaryDirectory(prefix="losat-rc-binary-") as folder:
        assemble_binary_in(args, kind, Path(folder))


def assemble_binary_in(args: argparse.Namespace, kind: str, folder: Path) -> None:
    repo_root = args.repo_root.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    allow_unfilled = bool(getattr(args, "allow_unfilled_lineage", False))
    contract = load_contract(repo_root)
    lineage_checked = validate_candidate(
        repo_root, args.candidate_sha, contract, allow_unfilled_lineage=allow_unfilled
    )
    spec = artifact_spec(contract, kind, args.target)
    built = args.binary.resolve()
    if not built.is_file():
        raise ReleaseFailure(f"built artifact is missing: {built}")
    # Everything below reads the file that is shipped: the built one without its function names.
    binary = folder / str(spec["binary_name"])
    names_removed = without_names(built, binary)
    build_tools = installed_build_tools(spec, getattr(args, "build_tools_python", None))
    toolchain = capture_toolchain(
        repo_root,
        args.target,
        contract,
        require_native_host=kind == "native",
        node=args.node if kind == "wasm" else None,
    )
    wasm_identity: object = None
    guard_record: object = None
    runner: Path | None = None
    if kind == "native":
        observed_architecture = binary_architecture(binary)
        required_architecture = expected_architecture(args.target)
        if observed_architecture != required_architecture:
            raise ReleaseFailure(
                f"binary architecture mismatch: expected {required_architecture}, "
                f"observed {observed_architecture}"
            )
        command_prefix = [str(binary)]
    else:
        runner_option = getattr(args, "runner", None)
        runner = (
            runner_option.resolve()
            if runner_option is not None
            else (repo_root / str(spec["runner_script"])).resolve()
        )
        if not runner.is_file():
            raise ReleaseFailure(f"WASI runner script is missing: {runner}")
        # NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:172-176
        # Reject a reactor or a wrong-threading artifact before running its entry point.
        inspection = subprocess.run(
            [
                args.node,
                str(repo_root / "LOSAT/tests/wasi_artifact.js"),
                str(binary),
                WASM_KIND_BY_TARGET[args.target],
            ],
            cwd=repo_root,
            capture_output=True,
            text=True,
            check=False,
        )
        if inspection.returncode:
            raise ReleaseFailure(
                f"invalid {WASM_KIND_BY_TARGET[args.target]} artifact: {inspection.stderr.strip()}"
            )
        wasm_identity = json.loads(inspection.stdout)
        if args.target == "wasm32-wasip1-threads":
            guard_record = {
                **threaded_guard_lineage(
                    args.node, repo_root, built, getattr(args, "unguarded_binary", None)
                ),
                **threaded_guard_record(args.node, repo_root, binary),
            }
        observed_architecture = "wasm32"
        command_prefix = wasm_command_prefix(args.node, runner, binary)

    observed_version = version_output(command_prefix, repo_root, contract)
    smoke = run_smoke(command_prefix, repo_root, contract)
    binary_sha256 = sha256_path(binary)

    filename = str(spec["filename"])
    archive = output_dir / filename
    root_name = filename.removesuffix(".tar.gz").removesuffix(".zip")
    metadata: dict[str, object] = {
        "schema_version": SIDECAR_SCHEMA_VERSION,
        "release": contract["release"],
        "candidate_sha": args.candidate_sha,
        "lineage_checked": lineage_checked,
        "artifact": {
            "kind": kind,
            "target": args.target,
            "filename": filename,
            "archive_format": spec["archive_format"],
            "features": spec["features"],
            "build_command": spec["build_command"],
            "build_tools": build_tools,
        },
        "binary": {
            "filename": spec["binary_name"],
            "sha256": binary_sha256,
            "size": binary.stat().st_size,
            "architecture": observed_architecture,
            "version": observed_version,
            "names_removed": names_removed,
        },
        "binary_hash_policy": contract["binary_hash_policy"],
        "toolchain": toolchain,
        "pre_archive_smoke": smoke,
        "certification_lineage": contract["certification_lineage"],
        "publication": contract["publication"],
    }
    if kind == "wasm":
        metadata["binary"]["wasi_identity"] = wasm_identity
        metadata["binary"]["runner_script"] = spec["runner_script"]
        if args.target == "wasm32-wasip1-threads":
            metadata["binary"]["shared_memory_guard"] = guard_record
    entries = archive_entries(
        repo_root, root_name, str(spec["binary_name"]), binary, metadata
    )
    if spec["archive_format"] == "zip":
        archive.write_bytes(zip_bytes(entries))
    elif spec["archive_format"] == "tar.gz":
        archive.write_bytes(tar_bytes(entries))
    else:
        raise ReleaseFailure(f"unsupported archive format: {spec['archive_format']}")

    with tempfile.TemporaryDirectory(prefix="losat-rc-extract-") as temp_dir:
        extracted_root = extract_archive(archive, Path(temp_dir), root_name)
        extracted_binary = extracted_root / str(spec["binary_name"])
        if kind == "native":
            extracted_binary.chmod(0o755)
            extracted_prefix = [str(extracted_binary)]
        else:
            assert runner is not None
            extracted_prefix = wasm_command_prefix(args.node, runner, extracted_binary)
        extracted_version = version_output(extracted_prefix, repo_root, contract)
        extracted_smoke = run_smoke(extracted_prefix, repo_root, contract)
        extracted_binary_sha256 = sha256_path(extracted_binary)
        if extracted_binary_sha256 != binary_sha256:
            raise ReleaseFailure("extracted binary differs from the assembled input")
    metadata["extracted_artifact"] = {
        "binary_sha256": extracted_binary_sha256,
        "version": extracted_version,
        "smoke": extracted_smoke,
        "status": "PASS",
    }
    metadata["artifact_sha256"] = sha256_path(archive)
    metadata["status"] = "PASS"
    write_sidecars(archive, output_dir, metadata)
    print(f"{kind.upper()}_ARTIFACT_READY {archive}")


def prepare_source(args: argparse.Namespace) -> None:
    repo_root = args.repo_root.resolve()
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    allow_unfilled = bool(getattr(args, "allow_unfilled_lineage", False))
    contract = load_contract(repo_root)
    lineage_checked = validate_candidate(
        repo_root, args.candidate_sha, contract, allow_unfilled_lineage=allow_unfilled
    )
    spec = artifact_spec(contract, "source", "source")
    toolchain = capture_toolchain(
        repo_root,
        "x86_64-unknown-linux-gnu",
        contract,
        require_native_host=True,
    )
    source_crate = args.crate.resolve()
    if source_crate.name != spec["filename"] or not source_crate.is_file():
        raise ReleaseFailure("source crate filename or path differs from RC contract")
    expected_root = spec["filename"].removesuffix(".crate")
    members = crate_members(source_crate, expected_root)
    with tempfile.TemporaryDirectory(prefix="losat-rc-source-") as temp_dir:
        temp_root = Path(temp_dir)
        extracted = extract_archive(source_crate, temp_root / "extract", expected_root)
        install_root = temp_root / "install"
        build_root = temp_root / "target"
        result = run_capture(
            [
                "cargo",
                "install",
                "--path",
                str(extracted),
                "--locked",
                "--offline",
                "--root",
                str(install_root),
                "--target-dir",
                str(build_root),
            ],
            repo_root,
        )
        require_success(result, "clean source-crate installation")
        installed_binary = install_root / "bin/losat"
        if not installed_binary.is_file():
            raise ReleaseFailure("clean source-crate installation produced no LOSAT binary")
        installed_version = version_output([str(installed_binary)], repo_root, contract)
        smoke = run_smoke([str(installed_binary)], repo_root, contract)

    copied = output_dir / source_crate.name
    shutil.copyfile(source_crate, copied)
    metadata: dict[str, object] = {
        "schema_version": SIDECAR_SCHEMA_VERSION,
        "release": contract["release"],
        "candidate_sha": args.candidate_sha,
        "lineage_checked": lineage_checked,
        "artifact": {
            "kind": "source",
            "target": "source",
            "filename": copied.name,
            "archive_format": "crate",
            "features": spec["features"],
            "build_command": spec["build_command"],
            "sha256": sha256_path(copied),
            "size": copied.stat().st_size,
            "file_count": len(members),
        },
        "toolchain": toolchain,
        "clean_install": {
            "command": "cargo install --path <extracted-crate> --locked --offline",
            "version": installed_version,
            "smoke": smoke,
            "status": "PASS",
        },
        "certification_lineage": contract["certification_lineage"],
        "binary_hash_policy": contract["binary_hash_policy"],
        "publication": contract["publication"],
        "status": "PASS",
    }
    write_sidecars(copied, output_dir, metadata)
    print(f"SOURCE_ARTIFACT_READY {copied}")


def run_id_text(run: object) -> str:
    run_id = run.get("run_id") if isinstance(run, dict) else None
    return str(run_id) if run_id is not None else "not recorded"


def handoff_markdown(
    contract: dict[str, object], candidate_sha: str, workflow_run_id: str
) -> str:
    lineage = contract["certification_lineage"]
    runs = lineage["runs"]
    toolchain = contract["cert_toolchain"]
    lines = [
        f"# LOSAT {contract['release']} release-candidate handoff",
        "",
        "`RC_HANDOFF_READY`",
        "",
        f"- Release source, built here and to be tagged: `{candidate_sha}`",
        f"- Tested commit (C): `{lineage['candidate_sha']}`",
        f"- Release-candidate workflow run (I): `{workflow_run_id}`",
        "- Test runs:",
    ]
    for label in TESTED_RUN_KEYS:
        run = runs[label]
        lines.append(f"  - {label} `{run['workflow']}` on `{run['commit']}`: `{run_id_text(run)}`")
    lines += [
        f"- Toolchain: Rust `{toolchain['rust']}`, Cargo `{toolchain['cargo']}`, "
        f"Node `{toolchain['node']}`, profile `{toolchain['profile']}`, `--locked`",
        "- Code signing/notarization: not performed",
        "- No tag / release / upload performed (tag, GitHub Release, registry, Bioconda)",
        "",
        "## Platform claims",
        "",
        "| Platform | Status | Evidence sets |",
        "| --- | --- | --- |",
    ]
    for claim in contract["platform_claims"]:
        evidence = ", ".join(str(item) for item in claim["evidence_sets"])
        lines.append(
            f"| {claim['platform']} | {claim['wording']} | {evidence} |"
        )
    lines += [
        "",
        "Artifact hashes are in `SHA256SUMS`; the machine-readable record of this handoff is in `RC-HANDOFF.json`.",
        f"The workflow's job `handoff` then adds `LOSAT-{contract['package_version']}.cdx.json` (CycloneDX SBOM) and two GitHub artifact "
        "attestations: the build provenance, checked with `gh attestation verify <file> --repo satoshikawato/LOSAT`, "
        "and the SBOM, checked with the same command and `--predicate-type https://cyclonedx.org/bom`.",
        "",
    ]
    return "\n".join(lines)


ARCHIVE_SUFFIXES = (".tar.gz", ".zip", ".crate")


def aggregate(args: argparse.Namespace) -> None:
    repo_root = args.repo_root.resolve()
    input_root = args.input_root.resolve()
    output_dir = args.output_dir.resolve()
    contract = load_contract(repo_root)
    validate_candidate(repo_root, args.candidate_sha, contract)
    if output_dir.exists() and any(output_dir.iterdir()):
        raise ReleaseFailure("aggregate output directory must be empty")

    expected_names = sorted(str(spec["filename"]) for spec in contract["artifacts"])
    observed_names = sorted(
        path.name
        for path in input_root.rglob("*")
        if path.is_file() and path.name.endswith(ARCHIVE_SUFFIXES)
    )
    if observed_names != expected_names:
        raise ReleaseFailure(
            f"downloaded artifact set differs from the contract's files: {observed_names}"
        )
    output_dir.mkdir(parents=True, exist_ok=True)

    records: list[dict[str, object]] = []
    checksum_lines: list[str] = []
    for spec in sorted(contract["artifacts"], key=lambda item: str(item["filename"])):
        filename = str(spec["filename"])
        matches = list(input_root.rglob(filename))
        if len(matches) != 1:
            raise ReleaseFailure(f"expected exactly one downloaded {filename}, found {len(matches)}")
        source = matches[0]
        metadata_matches = list(input_root.rglob(f"{filename}.metadata.json"))
        checksum_matches = list(input_root.rglob(f"{filename}.sha256"))
        if len(metadata_matches) != 1 or len(checksum_matches) != 1:
            raise ReleaseFailure(f"{filename} does not have exactly one metadata/checksum sidecar")
        metadata = read_sidecar(metadata_matches[0])
        observed_sha256 = sha256_path(source)
        expected_line = f"{observed_sha256}  {filename}\n"
        if checksum_matches[0].read_text(encoding="utf-8") != expected_line:
            raise ReleaseFailure(f"checksum sidecar mismatch for {filename}")
        if metadata.get("lineage_checked") is not True:
            raise ReleaseFailure(
                f"{filename} was assembled without the lineage check (lineage_checked is not true)"
            )
        if (
            metadata.get("candidate_sha") != args.candidate_sha
            or metadata.get("release") != contract["release"]
            or metadata.get("status") != "PASS"
            or metadata.get("publication") != contract["publication"]
            or metadata.get("binary_hash_policy") != contract["binary_hash_policy"]
        ):
            raise ReleaseFailure(f"artifact metadata identity/status mismatch for {filename}")
        artifact_metadata = metadata.get("artifact")
        if not isinstance(artifact_metadata, dict) or any(
            artifact_metadata.get(key) != spec[key]
            for key in ("kind", "target", "filename")
        ):
            raise ReleaseFailure(f"artifact metadata contract mismatch for {filename}")
        metadata_sha256 = (
            artifact_metadata.get("sha256")
            if spec["kind"] == "source"
            else metadata.get("artifact_sha256")
        )
        if metadata_sha256 != observed_sha256:
            raise ReleaseFailure(f"artifact metadata checksum mismatch for {filename}")
        if metadata.get("certification_lineage") != contract["certification_lineage"]:
            raise ReleaseFailure(f"artifact metadata lineage mismatch for {filename}")
        if spec["target"] == "wasm32-wasip1-threads":
            binary_metadata = metadata.get("binary")
            guard = binary_metadata.get("shared_memory_guard") if isinstance(binary_metadata, dict) else None
            if not isinstance(guard, dict) or guard.get("sha256") != binary_metadata.get("sha256"):
                raise ReleaseFailure(f"{filename} does not record the shared-memory guard of its binary")
        smoke_holder = (
            metadata.get("clean_install")
            if spec["kind"] == "source"
            else metadata.get("extracted_artifact")
        )
        check_smoke_record(
            smoke_holder.get("smoke") if isinstance(smoke_holder, dict) else None,
            contract,
            filename,
        )
        shutil.copyfile(source, output_dir / filename)
        shutil.copyfile(metadata_matches[0], output_dir / metadata_matches[0].name)
        records.append(
            {
                "filename": filename,
                "kind": spec["kind"],
                "target": spec["target"],
                "sha256": observed_sha256,
                "size": source.stat().st_size,
                "metadata": metadata_matches[0].name,
            }
        )
        checksum_lines.append(f"{observed_sha256}  {filename}\n")

    (output_dir / "SHA256SUMS").write_text(
        "".join(checksum_lines), encoding="utf-8", newline="\n"
    )
    handoff: dict[str, object] = {
        "schema_version": SIDECAR_SCHEMA_VERSION,
        "decision": "RC_HANDOFF_READY",
        "release": contract["release"],
        "candidate_sha": args.candidate_sha,
        "certified_candidate_sha": contract["certification_lineage"]["candidate_sha"],
        "workflow_run_id": str(args.workflow_run_id),
        "artifacts": records,
        "cert_toolchain": contract["cert_toolchain"],
        "platform_claims": contract["platform_claims"],
        "certification_lineage": contract["certification_lineage"],
        "binary_hash_policy": contract["binary_hash_policy"],
        "publication": contract["publication"],
    }
    write_json(output_dir / "RC-HANDOFF.json", handoff)
    (output_dir / "RC-HANDOFF.md").write_text(
        handoff_markdown(contract, args.candidate_sha, str(args.workflow_run_id)),
        encoding="utf-8",
        newline="\n",
    )
    print("RC_HANDOFF_READY")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    version = subparsers.add_parser("version", help="print the version of the release, LOSAT/Cargo.toml's")
    version.add_argument("--repo-root", type=Path, required=True)
    runs = subparsers.add_parser("runs", help="compare the contract's runs with GitHub (needs gh and a token)")
    runs.add_argument("--repo-root", type=Path, required=True)
    runs.add_argument("--repository", required=True, help="OWNER/NAME")

    def common(subparser: argparse.ArgumentParser, *, dry_run_flag: bool = True) -> None:
        subparser.add_argument("--repo-root", type=Path, required=True)
        subparser.add_argument("--candidate-sha", required=True)
        subparser.add_argument("--output-dir", type=Path, required=True)
        if dry_run_flag:
            subparser.add_argument(
                "--allow-unfilled-lineage",
                action="store_true",
                help="local dry run: skip the lineage and run checks (refused under GITHUB_ACTIONS)",
            )

    native = subparsers.add_parser("native", help="assemble and smoke a native artifact")
    common(native)
    native.add_argument("--target", required=True)
    native.add_argument("--binary", type=Path, required=True)
    native.add_argument(
        "--build-tools-python",
        default=None,
        help="the Python that holds the contract's build_tools of the target (Linux: ziglang, cargo-zigbuild)",
    )

    wasm = subparsers.add_parser("wasm", help="assemble and smoke a command-Wasm artifact")
    common(wasm)
    wasm.add_argument("--target", default="wasm32-wasip1")
    wasm.add_argument("--binary", type=Path, required=True)
    wasm.add_argument("--node", default="node")
    wasm.add_argument(
        "--unguarded-binary",
        type=Path,
        default=None,
        help="wasm32-wasip1-threads: the build command's output, of which --binary is the guarded form",
    )
    wasm.add_argument(
        "--runner",
        type=Path,
        default=None,
        help="override the contract's runner_script for the target",
    )

    source = subparsers.add_parser("source", help="verify and smoke a Cargo source crate")
    common(source)
    source.add_argument("--crate", type=Path, required=True)

    aggregate_parser = subparsers.add_parser(
        "aggregate", help="verify and aggregate the exact artifact handoff"
    )
    common(aggregate_parser, dry_run_flag=False)
    aggregate_parser.add_argument("--input-root", type=Path, required=True)
    aggregate_parser.add_argument("--workflow-run-id", required=True)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "version":
            print(package_version(args.repo_root))
        elif args.command == "runs":
            print("\n".join(check_runs(load_contract(args.repo_root), args.repository, github_api)))
        elif args.command == "native":
            assemble_binary(args, "native")
        elif args.command == "wasm":
            if args.target not in WASM_KIND_BY_TARGET:
                raise ReleaseFailure(f"unsupported wasm target: {args.target}")
            assemble_binary(args, "wasm")
        elif args.command == "source":
            prepare_source(args)
        elif args.command == "aggregate":
            aggregate(args)
        else:
            raise ReleaseFailure(f"unknown command: {args.command}")
    except (OSError, ReleaseFailure, subprocess.SubprocessError) as error:
        print(f"RC_HANDOFF_FAILED: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
