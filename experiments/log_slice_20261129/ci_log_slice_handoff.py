#!/usr/bin/env python3
"""Same-run Actions executable handoff; binary artifacts are never raw evidence."""
from __future__ import annotations
import json
import os
from pathlib import Path
import re
import shutil

from ci_log_slice_common import BASELINE_SHA, BRANCH, STATES, GLIBC_TUNABLES_AVX2, info, sha, save, byte_sha

REPOSITORY = "satoshikawato/LOSAT"
WORKFLOW_PATH = ".github/workflows/experimental-log-slice.yml"
CONFIGURATION_FILES = ("LOSAT/Cargo.toml", "LOSAT/Cargo.lock", "LOSAT/.cargo/config.toml",
                       "rust-toolchain.toml")
PRODUCERS = {"baseline": "baseline_build", "candidate": "native_gate"}


def tool_output(gate, label):
    rows = [row for row in gate.records if row["label"] == label]
    if len(rows) != 1:
        raise RuntimeError("missing or ambiguous tool identity: " + label)
    return gate.bytes(rows[0]).decode("utf-8", "strict").strip()


def source_tree(gate, commit, label):
    row = gate.command(label, ["git", "rev-parse", commit + ":LOSAT"])
    return gate.bytes(row).decode().strip()


def publish_binary(gate, role, binary, source_root, summary):
    """Called only after the producing job's required checks have passed."""
    if role not in PRODUCERS or os.environ.get("GITHUB_JOB") != PRODUCERS[role]:
        raise RuntimeError("wrong executable producer job")
    commit = BASELINE_SHA if role == "baseline" else os.environ["GITHUB_SHA"]
    build_label = "baseline-release-build" if role == "baseline" else "command-build"
    builds = [row for row in gate.records if row["label"] == build_label]
    if len(builds) != 1 or builds[0]["returncode"] or builds[0]["timeout"]:
        raise RuntimeError("missing successful ordinary release build")
    summary_path = gate.evidence / "summary.json"
    if json.loads(summary_path.read_text()) != summary or summary.get("status") != "pass":
        raise RuntimeError("handoff requires the exact successful producing summary")
    if role == "candidate" and (summary.get("target") != "native" or not summary.get("fp_contract_binary_passed")
                                or not summary.get("log_slice_reached")):
        raise RuntimeError("candidate executable has not passed the native log-slice gate")
    root = gate.repo / "build-handoff" / ("log-slice-" + role)
    root.mkdir(parents=True, exist_ok=False)
    destination = root / "losat"
    shutil.copyfile(binary, destination)
    destination.chmod(0o755)
    if sha(destination) != sha(binary):
        raise RuntimeError("executable changed while creating handoff")
    manifest = {
        "schema": 1, "status": "pass", "role": role, "repository": REPOSITORY,
        "workflow_path": WORKFLOW_PATH, "workflow_ref": BRANCH,
        "run_id": os.environ["GITHUB_RUN_ID"], "run_attempt": os.environ["GITHUB_RUN_ATTEMPT"],
        "producer_job": PRODUCERS[role], "workflow_head_sha": os.environ["GITHUB_SHA"],
        "source_commit": commit, "baseline_commit": BASELINE_SHA,
        "source_runtime_tree": source_tree(gate, commit, "handoff-runtime-tree"),
        "binary": info(destination, root),
        "configuration": [info(Path(source_root) / name, Path(source_root)) for name in CONFIGURATION_FILES],
        "rustc_verbose": tool_output(gate, "rustc"), "cargo_version": tool_output(gate, "cargo"),
        "target": "x86_64-unknown-linux-gnu", "profile": "release", "features": "default",
        "build_command": {key: builds[0][key] for key in ("command", "environment", "returncode", "timeout", "wall_seconds")},
        "source_clean": True,
        "producer_summary": {"bytes": summary_path.stat().st_size, "sha256": sha(summary_path)},
        "validation": "native exact-output and FMA contract gates" if role == "candidate" else "fixed-source ordinary release build and FMA contract checks; no semantic search gate in this job",
        "engine_environments": {key: STATES[key] for key in (("baseline",) if role == "baseline" else ("candidate-off", "candidate-on"))},
        "storage_role": "short-lived same-run CI executable input; excluded from raw text-evidence release inventory",
    }
    save(root / "manifest.json", manifest)
    receipt = {"manifest": manifest, "manifest_sha256": sha(root / "manifest.json"),
               "manifest_bytes": (root / "manifest.json").stat().st_size,
               "artifact_name": "losat-log-slice-executable-" + role + "-" + os.environ["GITHUB_SHA"],
               "binary_artifact_is_archival_raw_evidence": False}
    gate.write("binary-handoff.json", receipt)
    if os.environ.get("GITHUB_OUTPUT"):
        with Path(os.environ["GITHUB_OUTPUT"]).open("a") as output:
            output.write(role + "_binary_sha256=" + manifest["binary"]["sha256"] + "\n")
            output.write(role + "_manifest_sha256=" + receipt["manifest_sha256"] + "\n")
    return receipt


def validate_bundle(root, role, *, head, run_id, run_attempt, expected_binary_sha256,
                    expected_manifest_sha256, expected_summary, rustc_verbose, cargo_version):
    """Validate downloaded bytes and their exact producing run before chmod or execution."""
    root = Path(root)
    if role not in PRODUCERS or not re.fullmatch(r"[0-9a-f]{40}", head):
        raise RuntimeError("invalid executable identity")
    if {path.name for path in root.iterdir()} != {"manifest.json", "losat"}:
        raise RuntimeError("unexpected executable artifact contents")
    manifest_path, binary = root / "manifest.json", root / "losat"
    if any(path.is_symlink() or not path.is_file() for path in (manifest_path, binary)):
        raise RuntimeError("handoff contains a symlink or non-regular file")
    if not all(re.fullmatch(r"[0-9a-f]{64}", value) for value in (expected_binary_sha256, expected_manifest_sha256)):
        raise RuntimeError("missing workflow-output executable or manifest hash")
    if sha(manifest_path) != expected_manifest_sha256:
        raise RuntimeError("downloaded manifest differs from producing job output")
    manifest = json.loads(manifest_path.read_text())
    commit = BASELINE_SHA if role == "baseline" else head
    expected = {"schema": 1, "status": "pass", "role": role, "repository": REPOSITORY,
                "workflow_path": WORKFLOW_PATH, "workflow_ref": BRANCH,
                "workflow_head_sha": head, "run_id": str(run_id), "run_attempt": str(run_attempt),
                "producer_job": PRODUCERS[role], "source_commit": commit, "baseline_commit": BASELINE_SHA,
                "target": "x86_64-unknown-linux-gnu", "profile": "release", "features": "default",
                "source_clean": True, "rustc_verbose": rustc_verbose, "cargo_version": cargo_version,
                "producer_summary": {"bytes": Path(expected_summary).stat().st_size, "sha256": sha(expected_summary)}}
    for key, value in expected.items():
        if manifest.get(key) != value:
            raise RuntimeError("handoff identity mismatch: " + key)
    record = manifest.get("binary", {})
    if record.get("path") != "losat" or record.get("sha256") != expected_binary_sha256 or record.get("bytes") != binary.stat().st_size or sha(binary) != expected_binary_sha256:
        raise RuntimeError("downloaded executable differs from producing job identity")
    with binary.open("rb") as stream:
        header = stream.read(20)
    if len(header) != 20 or header[:6] != b"\x7fELF\x02\x01" or int.from_bytes(header[18:20], "little") != 62:
        raise RuntimeError("handoff is not a little-endian ELF64 x86-64 executable")
    build = manifest.get("build_command", {})
    if build.get("returncode") != 0 or build.get("timeout") is not False or build.get("command") != ["cargo", "build", "--release", "--locked", "--bin", "losat"]:
        raise RuntimeError("handoff was not built by the ordinary locked release command")
    env = build.get("environment", {})
    if any(key in env for key in ("RUSTFLAGS", "CARGO_ENCODED_RUSTFLAGS", "CARGO_BUILD_RUSTFLAGS")) or any(key.startswith("CARGO_PROFILE_RELEASE_") for key in env):
        raise RuntimeError("handoff contains unreviewed release-codegen flags")
    if any(env.get(key) != value for key, value in STATES["baseline"].items()):
        raise RuntimeError("handoff build environment did not fix the isolated OFF/LEVEL1 state")
    if env.get("GLIBC_TUNABLES") != GLIBC_TUNABLES_AVX2:
        raise RuntimeError("handoff build environment lacks the fixed glibc mask")
    configuration = manifest.get("configuration", [])
    if len(configuration) != len(CONFIGURATION_FILES) or {row.get("path") for row in configuration} != set(CONFIGURATION_FILES):
        raise RuntimeError("incomplete handoff source configuration")
    expected_states = {key: STATES[key] for key in (("baseline",) if role == "baseline" else ("candidate-off", "candidate-on"))}
    if manifest.get("engine_environments") != expected_states:
        raise RuntimeError("handoff engine-state identity mismatch")
    return manifest


def consume_binary(gate, root, role, expected_binary_sha256, expected_manifest_sha256, summary_path):
    manifest = validate_bundle(root, role, head=os.environ["GITHUB_SHA"],
                               run_id=os.environ["GITHUB_RUN_ID"], run_attempt=os.environ["GITHUB_RUN_ATTEMPT"],
                               expected_binary_sha256=expected_binary_sha256,
                               expected_manifest_sha256=expected_manifest_sha256,
                               expected_summary=summary_path, rustc_verbose=tool_output(gate, "rustc"),
                               cargo_version=tool_output(gate, "cargo"))
    commit = manifest["source_commit"]
    if source_tree(gate, commit, role + "-handoff-tree") != manifest["source_runtime_tree"]:
        raise RuntimeError("handoff runtime tree differs from pinned Git source")
    for index, row in enumerate(manifest["configuration"]):
        found = gate.command(role + "-handoff-configuration-" + str(index),
                             ["git", "show", commit + ":" + row["path"]], preserve_stdout=False)
        data = gate.bytes(found)
        if len(data) != row["bytes"] or byte_sha(data) != row["sha256"]:
            raise RuntimeError("handoff configuration differs from pinned Git source")
    binary = Path(root) / "losat"
    binary.chmod(0o755)
    gate.write(role + "-binary-handoff.json", {"manifest": manifest,
               "manifest_sha256": expected_manifest_sha256, "downloaded_binary": info(binary, gate.repo),
               "source_commit_verified": True, "runtime_tree_verified": True, "configuration_verified": True,
               "same_workflow_run_and_attempt": True, "rebuilt_in_formal": False,
               "binary_artifact_is_archival_raw_evidence": False})
    return binary
