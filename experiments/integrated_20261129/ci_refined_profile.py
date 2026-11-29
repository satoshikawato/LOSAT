#!/usr/bin/env python3
"""One timing-enabled Ecoli run after all formal searches; never a speed sample."""

import hashlib
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import time

ROOT = Path.cwd()
FORMAL = ROOT / "evidence/formal"
EVIDENCE = ROOT / "evidence/refined-profile"
WORK = ROOT / ".refined-profile-work"
CANONICAL = "7cb1364c1527201b33d69af5c1638cea408a98ef5aebfd0ecff6df229b973fa0"


def save(name, value):
    (EVIDENCE / name).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def sha(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def info(path):
    path = Path(path)
    return {"path": str(path), "bytes": path.stat().st_size, "sha256": sha(path)}


def parse_timing(text):
    # Same parser as the baseline profile: retain occurrence order and raw lines.
    number = r"[-+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][-+]?[0-9]+)?"
    result = []
    for line in text.splitlines():
        match = re.match(r"\[TIMING\]\s+([^:]+):\s*(.*)", line)
        if not match:
            continue
        name, body = match.groups()
        seconds = {k: float(v) for k, v in re.findall(r"\b([A-Za-z][A-Za-z0-9_]*)\s+(" + number + r")s\b", body)}
        leading = re.match(r"(" + number + r")s\b", body)
        if leading:
            seconds["value"] = float(leading.group(1))
        assignments = {k: v for k, v in re.findall(r"\b([A-Za-z][A-Za-z0-9_]*)=([^\s,)]+)", body)}
        item = {"name": name, "raw": line, "seconds": seconds, "assignments": assignments}
        count = re.match(r"([0-9]+)(?=\s|$|\()", body)
        if count and not leading:
            item["leading_count"] = int(count.group(1))
        result.append(item)
    return result


def main():
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    WORK.mkdir(parents=True, exist_ok=True)
    formal = json.loads((FORMAL / "summary.json").read_text())
    assert formal["status"] == "pass" and formal["search_processes"] == 73
    assert formal["measured_processes"] == 51
    records = [json.loads(line) for line in (FORMAL / "raw.jsonl").read_text().splitlines()]
    assert len(records) == 73
    choices = [row for row in records if row["case"] == "ecoli-self-blastp"
               and row["engine"] == "candidate-off" and row["phase"] == "measured"]
    assert len(choices) == 3
    source = choices[0]
    command = list(source["command"])
    assert source["returncode"] == 0 and source["output_sha256"] == CANONICAL
    assert source["experiment_environment"] == {"LOSAT_X_DPADJTABLE": "0"}
    environment_record = json.loads((FORMAL / "environment.json").read_text())
    assert sha(command[0]) == environment_record["candidate_binary_sha256"]
    assert 0 in os.sched_getaffinity(0)
    assert command[command.index("-num_threads") + 1] == "1"
    query = Path(command[command.index("-query") + 1])
    inputs = json.loads((FORMAL / "inputs.json").read_text())
    expected_query = next(row for row in inputs if (ROOT / row["path"]).resolve() == query.resolve())
    assert sha(query) == expected_query["sha256"]
    output = WORK / "search.out"
    command[command.index("-out") + 1] = str(output)
    output.unlink(missing_ok=True)
    environment = {k: v for k, v in os.environ.items() if not k.startswith(("LOSAT_", "RAYON_")) and k != "BL2SEQ_LEGACY"}
    environment.update(LOSAT_X_DPADJTABLE="0", LOSAT_TIMING="1", OMP_NUM_THREADS="1",
                       OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", LC_ALL="C", LANG="C", TZ="UTC")
    timer = EVIDENCE / "ecoli.time.tsv"
    wrapped = ["/usr/bin/time", "-f", "%U\t%S\t%M\t%F\t%R\t%I\t%O\t%w\t%c", "-o", str(timer),
               "taskset", "-c", "0"] + command
    save("provenance.json", {
        "candidate_commit": os.environ.get("GITHUB_SHA"), "source_formal_record": source,
        "command": command, "wrapped_command": wrapped, "binary": info(command[0]), "query": info(query),
        "source": info(ROOT / "LOSAT/src/algorithm/blastp/blast_engine.rs"),
        "harness": info(Path(__file__).resolve()), "formal_summary": info(FORMAL / "summary.json"),
        "formal_performance_measurement": False, "runs": 1, "threads": 1, "cpu": 0,
        "argv_change": "only the report output path; candidate OFF arguments and existing DB reused",
        "environment_changes": {"LOSAT_X_DPADJTABLE": "0", "LOSAT_TIMING": "1"},
        "expected_output_sha256": CANONICAL,
        "interpretation": "Instrumented diagnostic after all 73 formal-stage processes; excluded from every speed median.",
    })
    start = time.perf_counter()
    process = subprocess.Popen(wrapped, env=environment, stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, start_new_session=True)
    expired = False
    try:
        stdout, stderr = process.communicate(timeout=180)
    except subprocess.TimeoutExpired:
        expired = True
        os.killpg(process.pid, signal.SIGKILL)
        stdout, stderr = process.communicate()
    wall = time.perf_counter() - start
    (EVIDENCE / "ecoli.stdout").write_bytes(stdout)
    (EVIDENCE / "ecoli.stderr").write_bytes(stderr)
    timings = parse_timing(stderr.decode("utf-8", "replace"))
    save("timing.json", timings)
    blocks = [item for item in timings if item["name"] == "blastp_prelim_block"]
    query_count = sum(int(item["assignments"]["queries"]) for item in blocks)
    scan_calls = sum(int(item["assignments"]["scan_calls"]) for item in blocks)
    intervals = sorted(
        [{"first_query": int(item["assignments"]["first_query"]),
          "queries": int(item["assignments"]["queries"])} for item in blocks],
        key=lambda item: item["first_query"],
    )
    cursor = 0
    exact_once = bool(intervals)
    for interval in intervals:
        interval["end_query_exclusive"] = interval["first_query"] + interval["queries"]
        exact_once = exact_once and interval["queries"] > 0 and interval["first_query"] == cursor
        cursor = interval["end_query_exclusive"]
    exact_once = exact_once and cursor == 4321
    aggregate = {key: sum(item["seconds"].get(key, 0) for item in blocks)
                 for key in sorted({key for item in blocks for key in item["seconds"]})}
    row = {"case": "ecoli-self-blastp", "phase": "refined-diagnostic", "formal_timing_eligible": False,
           "returncode": process.returncode, "timeout": expired, "wall_seconds_diagnostic_only": wall,
           "output": info(output) if output.is_file() else None,
           "stdout": info(EVIDENCE / "ecoli.stdout"), "stderr": info(EVIDENCE / "ecoli.stderr"),
           "prelim_block_lines": len(blocks), "prelim_block_queries_sum": query_count,
           "prelim_block_query_intervals": intervals, "prelim_block_exact_once_coverage": exact_once,
           "prelim_block_scan_calls_sum": scan_calls, "prelim_block_seconds_sum": aggregate,
           "timing_lines": len(timings),
           "timing_interpretation": "prelim_merge_sort wraps DB search and contains scan_ungapped/prelim_gapped; do not add overlapping fields. common.search is a union and search_sum is a nested sum."}
    if process.returncode == 0 and not expired:
        values = timer.read_text().splitlines()[-1].split("\t")
        assert len(values) == 9
        row.update(user_seconds=float(values[0]), system_seconds=float(values[1]), max_rss_kib=int(values[2]),
                   major_page_faults=int(values[3]), minor_page_faults=int(values[4]), filesystem_inputs=int(values[5]),
                   filesystem_outputs=int(values[6]), voluntary_context_switches=int(values[7]), involuntary_context_switches=int(values[8]))
    save("raw.json", row)
    print("REFINED_PROFILE_RAW_JSON " + json.dumps(row, sort_keys=True), flush=True)
    for item in timings:
        print("REFINED_PROFILE_TIMING_JSON " + json.dumps(item, sort_keys=True), flush=True)
    assert process.returncode == 0 and not expired
    assert row["output"] and row["output"]["sha256"] == CANONICAL
    assert row["stdout"]["sha256"] == source["stdout_sha256"]
    assert query_count == 4321 and scan_calls > 0 and blocks
    assert exact_once, "preliminary block intervals must cover [0, 4321) exactly once"
    assert any(item["name"] == "common" for item in timings)
    assert sha(command[0]) == environment_record["candidate_binary_sha256"]
    summary = {"status": "pass", "runs": 1, "formal_performance_measurement": False, **row}
    save("summary.json", summary)
    print("REFINED_PROFILE_SUMMARY_JSON " + json.dumps(summary, sort_keys=True), flush=True)


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        EVIDENCE.mkdir(parents=True, exist_ok=True)
        save("failure.json", {"status": "fail", "failure": type(error).__name__, "message": str(error),
                              "formal_performance_measurement": False})
        raise
