#!/usr/bin/env python3
"""Strict formatter preflight; a failure blocks all expensive build jobs."""
from __future__ import annotations
import argparse
import json
import os
from pathlib import Path

from ci_log_slice_common import Run, BASELINE_SHA
from ci_log_slice_gates import formatter, source_isa_contract


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--evidence", required=True, type=Path)
    args = parser.parse_args()
    gate = Run(args.repo, args.evidence, "log-slice-preflight", seconds=600)
    try:
        gate.identity()
        formatter(gate)
        source_isa_contract(gate)
        summary = {"status": "pass", "candidate_sha": os.environ["GITHUB_SHA"],
                   "baseline_sha": BASELINE_SHA, "strict_rustfmt_check": True,
                   "reviewed_source_hashes_and_unchanged_arithmetic": True,
                   "source_formatted_during_execution": False, "build_processes": 0,
                   "scope": "cheap source preflight; only its success admits the three concurrent build jobs"}
        gate.write("summary.json", summary)
        print("LOG_SLICE_PREFLIGHT_JSON " + json.dumps(summary, sort_keys=True), flush=True)
    except Exception as error:
        gate.write("failure.json", {"status": "fail", "error": repr(error),
                   "candidate_sha": os.environ.get("GITHUB_SHA"), "baseline_sha": BASELINE_SHA,
                   "completed_commands": len(gate.records), "heavy_builds_may_run": False})
        raise


if __name__ == "__main__":
    main()
