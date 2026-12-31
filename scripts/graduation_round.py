#!/usr/bin/env python3
"""List the speed-up switches (`LOSAT_X_*`) that are due to graduate.

No NCBI counterpart: this reads LOSAT's own branches and CI runs.

The rule is AGENTS.md, "Speed-up switches", "Lifetime"; CONTRIBUTING.md, "Branches and auto-merge",
says when a round is due (after each promotion to `main`). No date is kept by hand: `git` and GitHub
have them all.

- on dev since: the first-parent commit of `dev` from which on LOSAT/tests/switch_reach_expected.tsv
  has the switch in the class it has today. A switch that became `always` starts anew: its always-on
  form has to run for as long as a new switch's.
- runs: the passing full-set platform-checks runs of a commit of `main` that has the switch in that
  class, begun since `main` has it so. A run passes when every `outputs (<id>)` job, `same hashes on all platforms` and every
  `cargo test (<id>)` job ended with success.

A decision about one switch can ask for more: where a line of docs/decisions/ names the switch and
speaks of graduation, `due` names the file to read instead of saying yes.

Usage (needs `git fetch origin` and `gh`):
  graduation_round.py [--root .] [--main origin/main] [--dev origin/dev]

Prints a TSV: switch, class, on_dev_since, on_main_since, runs, due (yes, or what is missing or to be read).
"""

from __future__ import annotations

import argparse
import csv
import datetime
import json
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor

TABLE = "LOSAT/tests/switch_reach_expected.tsv"
WORKFLOW = "platform-checks.yml"
DAYS = 7
RUNS = 2
# In a run of the full set and in no run of a pull request's set (platform-checks.yml).
FULL_SET_JOB = "outputs (macos-x64)"
COMPARE_JOB = "same hashes on all platforms"


def output(root: str, *command: str) -> str:
    return subprocess.run(command, cwd=root, check=True, capture_output=True, encoding="utf-8").stdout


def classes_at(root: str, commit: str) -> dict[str, str]:
    """Switch -> class in the table of `commit`; empty before the table existed."""
    shown = subprocess.run(
        ["git", "show", f"{commit}:{TABLE}"], cwd=root, capture_output=True, encoding="utf-8")
    if shown.returncode != 0:
        return {}
    lines = [line for line in shown.stdout.splitlines() if not line.startswith("#")]
    return {row["switch"]: row["class"] for row in csv.DictReader(lines, delimiter="\t")}


def since(root: str, branch: str, today: dict[str, str]) -> dict[str, str]:
    """Switch -> date from which on `branch` has it in its class of `today`."""
    log = output(root, "git", "log", "--first-parent", "--reverse", "--format=%H %cI", branch, "--", TABLE)
    commits = [line.split() for line in log.splitlines()]
    with ThreadPoolExecutor(8) as pool:
        tables = list(pool.map(lambda commit: classes_at(root, commit[0]), commits))
    dates: dict[str, str] = {}
    for (_, date), table in zip(commits, tables):
        for switch, wanted in today.items():
            if table.get(switch) != wanted:
                dates.pop(switch, None)
            else:
                dates.setdefault(switch, date)
    return dates


def passed(jobs: list[dict[str, str]]) -> bool:
    checked = [job for job in jobs
               if job["name"].startswith(("outputs (", "cargo test (")) or job["name"] == COMPARE_JOB]
    names = {job["name"] for job in checked}
    return ({FULL_SET_JOB, COMPARE_JOB} <= names
            and any(name.startswith("cargo test (") for name in names)
            and all(job["conclusion"] == "success" for job in checked))


def decisions(root: str, dev: str) -> list[tuple[str, str]]:
    """(file, line) of every line of the decision records that speaks of graduation."""
    found = output(root, "git", "grep", "-i", "graduat", dev, "--", "docs/decisions")
    return [tuple(line.split(":", 2)[1:]) for line in found.splitlines()]


def passing_runs(root: str, main: str, after: str) -> list[tuple[int, datetime.datetime, dict[str, str]]]:
    """The passing full-set runs of `main` since the day `after` (UTC): id, begin, its commit's classes."""
    api = "repos/{owner}/{repo}/actions"
    listed = json.loads(output(
        root, "gh", "api", f"{api}/workflows/{WORKFLOW}/runs?branch=main&status=success"
        f"&created=%3E%3D{after}&per_page=100"))["workflow_runs"]
    on_main = set(output(root, "git", "rev-list", "--first-parent", main).split())

    def read(run: dict) -> tuple[int, datetime.datetime, dict[str, str]] | None:
        jobs = json.loads(output(root, "gh", "api", f"{api}/runs/{run['id']}/jobs?per_page=100"))["jobs"]
        begun = datetime.datetime.fromisoformat(run["created_at"].replace("Z", "+00:00"))
        return (run["id"], begun, classes_at(root, run["head_sha"])) if passed(jobs) else None

    with ThreadPoolExecutor(4) as pool:
        runs = pool.map(read, [run for run in listed if run["head_sha"] in on_main])
        return [run for run in runs if run is not None]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", default=".")
    parser.add_argument("--main", default="origin/main")
    parser.add_argument("--dev", default="origin/dev")
    args = parser.parse_args()

    strict_set = output(args.root, "git", "show", f"{args.dev}:LOSAT/src/utils/xswitch.rs")
    strict_set = strict_set.split("STRICT_SET: &[&str] = &[", 1)[1].split("];", 1)[0]
    today = {switch: kind for switch, kind in classes_at(args.root, args.dev).items()
             if f'"{switch}"' in strict_set}
    on_dev = since(args.root, args.dev, today)
    on_main = since(args.root, args.main, today)
    main_dates = {switch: datetime.datetime.fromisoformat(date) for switch, date in on_main.items()}
    first = min(main_dates.values()).astimezone(datetime.timezone.utc).date().isoformat() if on_main else ""
    runs = passing_runs(args.root, args.main, first) if on_main else []
    records = decisions(args.root, args.dev)
    latest = datetime.datetime.now(datetime.timezone.utc) - datetime.timedelta(days=DAYS)

    print("switch\tclass\ton_dev_since\ton_main_since\truns\tdue")
    for switch, kind in sorted(today.items(), key=lambda item: (item[1], item[0])):
        seen = [run for run, begun, classes in runs
                if classes.get(switch) == kind and begun >= main_dates[switch]] if switch in on_main else []
        missing = []
        if switch not in on_main:
            missing.append("not on main in this class")
        if datetime.datetime.fromisoformat(on_dev[switch]) > latest:
            missing.append(f"on dev for less than {DAYS} days")
        if len(seen) < RUNS:
            missing.append(f"{len(seen)} of {RUNS} runs")
        name = re.compile(rf"\b(LOSAT_X_)?{switch.removeprefix('LOSAT_X_')}\b")
        missing += [f"read {path}" for path in sorted({p for p, line in records if name.search(line)})]
        print(switch, kind, on_dev[switch][:10], on_main.get(switch, "-")[:10],
              ",".join(str(run) for run in seen) or "-", "; ".join(missing) or "yes", sep="\t")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
