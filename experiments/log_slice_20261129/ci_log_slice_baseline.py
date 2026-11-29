#!/usr/bin/env python3
"""Build the fixed ordinary-release baseline concurrently with semantic gates."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path
import sys

from ci_log_slice_common import Run, BASELINE_SHA, info
from ci_log_slice_gates import hardware
from ci_log_slice_handoff import publish_binary


def execute(gate):
    metadata = gate.identity()
    hardware(gate, "native")
    root = gate.repo / "log-slice-baseline"
    gate.command("baseline-worktree", ["git", "worktree", "add", "--detach", root, BASELINE_SHA], timeout=300)
    head = gate.command("baseline-head", ["git", "rev-parse", "HEAD"], cwd=root)
    if gate.bytes(head).decode().strip() != BASELINE_SHA:
        raise RuntimeError("wrong fixed-baseline checkout")
    gate.command("baseline-clean-before", ["git", "diff", "--exit-code"], cwd=root)
    gate.command("baseline-index-clean", ["git", "diff", "--cached", "--exit-code"], cwd=root)
    checker = root / "LOSAT/tests/check_fp_contract.py"
    gate.command("baseline-fp-contract-source", [sys.executable, checker, "source", "--root", root], timeout=300)
    directory = gate.repo / "targets/log-slice-baseline-command"
    gate.command("baseline-release-build", ["cargo", "build", "--release", "--locked", "--bin", "losat"],
                 cwd=root / "LOSAT", env={"CARGO_TARGET_DIR": str(directory)}, timeout=1800, resource_measure=True)
    binary = directory / "release/losat"
    gate.command("baseline-fp-contract-binary", [sys.executable, checker, "binary", "--losat", binary,
                 "--out", gate.evidence / "fp-contract-counts.tsv"], timeout=300)
    gate.command("baseline-clean-after", ["git", "diff", "--exit-code"], cwd=root)
    gate.command("source-clean-at-end", ["git", "diff", "--exit-code"])
    summary = {"status": "pass", "kind": "fixed-baseline-build", "target": "native",
               "candidate_sha": os.environ["GITHUB_SHA"], "baseline_sha": BASELINE_SHA,
               "source_commit": BASELINE_SHA, "binary": info(binary, gate.repo),
               "features": "ordinary default release", "fp_contract_source_passed": True,
               "fp_contract_binary_passed": True, "search_processes": 0,
               "formal_performance_measurement": False,
               "scope": "concurrent build of pinned baseline and unchanged FP contract checks; semantic comparisons occur in formal",
               "experiment_scope": metadata["scope"]}
    gate.write("summary.json", summary)
    publish_binary(gate, "baseline", binary, root, summary)
    gate.memory_snapshot("memory-after.json")
    print("LOG_SLICE_BASELINE_BUILD_JSON " + json.dumps(summary, sort_keys=True), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    args = parser.parse_args()
    gate = Run(args.repo, args.evidence, "log-slice-baseline-build", seconds=2700)
    try:
        execute(gate)
    except Exception as error:
        gate.write("failure.json", {"status": "fail", "error": repr(error),
                   "candidate_sha": os.environ.get("GITHUB_SHA"), "baseline_sha": BASELINE_SHA,
                   "completed_commands": len(gate.records), "completed_searches": len(gate.rows)})
        raise


if __name__ == "__main__":
    main()
