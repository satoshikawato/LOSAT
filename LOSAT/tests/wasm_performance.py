#!/usr/bin/env python3
"""Runs one command under a watchdog and checks the thread records of a Wasm run.

`execute` runs a command in its own process group under `/usr/bin/time` with a monotonic deadline and
writes its result file; `validate_thread_evidence` checks the thread-pool, stage and worker records of
a log against the requested thread count. check_wasm_threading.py, check_wasm_threading_regressions.py
and check_tblastx_thread_thresholds.py use them; test_wasm_performance.py tests them.

No NCBI counterpart: this is LOSAT's own test orchestration. It measures processes and never decides
search behavior; the notes at the code name NCBI's prelim_stage.cpp, which starts and joins the search
threads.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
import signal
import subprocess
import threading
import time

import certify_platform_native_v010 as authority
import certify_integrated_runtime_v010 as integrated

ROOT = Path(__file__).resolve().parents[2]


class GateFailure(RuntimeError):
    pass


def digest(path):
    return integrated.sha256_path(Path(path))


def dump(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


# NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
# A stage with one job does not shrink the already constructed search pool.
# Missing or contradictory records fail; old guessed evidence is not upgraded.
def validate_thread_evidence(logtext, requested, kind):
    pools = re.findall(r"\[losat-thread-pool\] program=(\w+) requested_threads=(\d+) pool_threads=(\d+) caller_participates=(\w+)", logtext)
    if len(pools) != 1:
        raise GateFailure("expected exactly one constructed-pool diagnostic")
    program, recorded_request, pool, caller = pools[0]
    pool = int(pool)
    expected = 0 if requested == 1 else requested
    expected_caller = "false" if requested == 1 else "true"
    if int(recorded_request) != requested or pool != expected or caller != expected_caller:
        raise GateFailure("requested/pool/caller diagnostic mismatch")
    stages = [dict(program=p, stage=stage, work_items=int(items), parallel_selected=parallel == "true", measured_activity=None)
              for p, stage, items, parallel in re.findall(r"\[losat-thread-stage\] program=(\w+) stage=([\w-]+) work_items=(\d+) parallel_selected=(true|false)", logtext)]
    # BLASTX names its pool BLASTX (the with_search_pool label) but its stage lines say blastx.
    if any(stage["program"].lower() != program.lower() or (stage["parallel_selected"] and (pool <= 1 or stage["work_items"] <= 1)) for stage in stages):
        raise GateFailure("stage/pool diagnostic mismatch")
    counts = None
    if kind == "threaded":
        events = [json.loads(line) for line in re.findall(r"\[losat-wasi-event\] ([^\n]+)", logtext)]
        tids = {}
        for event in ("spawn_attempt", "spawned", "ready", "exited"):
            records = [e for e in events if e["event"] == event]
            tids[event] = {e["tid"] for e in records}
            if len(records) != requested - 1 or len(tids[event]) != requested - 1:
                raise GateFailure(f"host {event} count disagrees with pool")
            if event == "exited" and any(e["code"] != 0 for e in records):
                raise GateFailure("worker did not exit successfully")
        if any(value != tids["spawn_attempt"] for value in tids.values()) or any(e["event"] == "spawn_rejected" for e in events):
            raise GateFailure("host lifecycle records disagree")
        counts = {event: len(value) for event, value in tids.items()}
    return {"requested_threads": requested, "pool_threads": pool, "caller_participates": caller == "true",
            "effective_compute_threads": requested, "thread_stages": stages,
            "host_worker_counts": counts, "measured_activity": None}


def execute(argv, cwd, directory, env, timeout):
    directory.mkdir(parents=True, exist_ok=False)
    output = directory / "output.txt"
    argv = authority.replace_output(argv, output)
    dump(
        directory / "command.json",
        {
            "ordered_argv": argv,
            "cwd": str(cwd),
            "shell": False,
            "sink": str(output),
            "environment_overrides": {
                k: v
                for k, v in env.items()
                if k.startswith(("LOSAT_", "RAYON_", "NODE_"))
            },
        },
    )
    usage = directory / "usage.txt"
    measured = ["/usr/bin/time", "-f", "%U\t%S\t%M\t%e", "-o", str(usage), *argv]
    # NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:178-188
    # Independent clock evidence covers the same process-completion boundary.
    realtime_start = time.time()
    boottime_start = time.clock_gettime(time.CLOCK_BOOTTIME) if hasattr(time, "CLOCK_BOOTTIME") else None
    start = time.monotonic()
    started_utc = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    status, exit_code, reason = "PASS", None, None
    watchdog_clocks = {}
    with (
        (directory / "stdout.txt").open("wb") as stdout,
        (directory / "stderr.txt").open("wb") as stderr,
    ):
        try:
            process = subprocess.Popen(
                measured,
                cwd=cwd,
                env=env,
                stdout=stdout,
                stderr=stderr,
                start_new_session=True,
            )
            expired = threading.Event()

            def expire():
                # NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:178-188
                # Test-only deadline: CPython 3.13 parking_lot.c uses realtime
                # sem_timedwait when HAVE_SEM_CLOCKWAIT is absent. A forward
                # clock step may wake Timer early; verify the monotonic deadline.
                while True:
                    remaining = watchdog_deadline - time.monotonic()
                    if remaining <= 0:
                        break
                    watchdog_clocks["early_wakeups"] = watchdog_clocks.get("early_wakeups", 0) + 1
                    if watchdog.finished.wait(remaining):
                        return
                if process.poll() is None:
                    expired.set()
                    watchdog_clocks["fired"] = {"monotonic": time.monotonic(), "realtime": time.time()}
                    try:
                        os.killpg(process.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass

            watchdog = threading.Timer(timeout, expire)
            watchdog_clocks["started"] = {"monotonic": time.monotonic(), "realtime": time.time()}
            watchdog_deadline = watchdog_clocks["started"]["monotonic"] + timeout
            watchdog.start()
            try:
                exit_code = process.wait()  # Blocking waitpid: no timeout polling bias.
            finally:
                watchdog.cancel()
                watchdog.join()
            if expired.is_set():
                status, reason = "TIMEOUT", f"exceeded {timeout}s"
            if status == "PASS" and exit_code != 0:
                status, reason = "BAD_EXIT", f"subprocess exit {exit_code}"
        except OSError as error:
            status, reason = "BAD_EXIT", str(error)
    # NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:178-188
    # Record the exact existing elapsed-time endpoints for process overlap audits.
    monotonic_end = time.monotonic()
    elapsed = monotonic_end - start
    realtime_elapsed = time.time() - realtime_start
    boottime_elapsed = time.clock_gettime(time.CLOCK_BOOTTIME) - boottime_start if boottime_start is not None else None
    process_ended_utc = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    if status == "PASS" and not output.is_file():
        status, reason = "MISSING_OUTPUT", "successful subprocess did not write output"
    user = system = rss = gnu_elapsed = None
    if usage.exists():
        fields = (
            usage.read_text().strip().splitlines()[-1].split("\t")
            if usage.read_text().strip()
            else []
        )
        if len(fields) in (3, 4):
            user, system, rss = (
                float(fields[0]),
                float(fields[1]),
                int(fields[2]) * 1024,
            )
            if len(fields) == 4:
                gnu_elapsed = float(fields[3])
    result = {
        "status": status,
        "reason": reason,
        "exit_status": exit_code,
        "wall_seconds": elapsed,
        "monotonic_start": start,
        "monotonic_end": monotonic_end,
        "realtime_seconds": realtime_elapsed,
        "boottime_seconds": boottime_elapsed,
        "gnu_elapsed_seconds": gnu_elapsed,
        "process_ended_utc": process_ended_utc,
        "watchdog_clocks": watchdog_clocks,
        "realtime_clock_agreement": abs(realtime_elapsed - elapsed) <= max(0.1, 0.05 * elapsed),
        "monotonic_clock_agreement": boottime_elapsed is None or abs(boottime_elapsed - elapsed) <= max(0.1, 0.05 * elapsed),
        "elapsed_clock": "CLOCK_MONOTONIC; realtime and GNU elapsed are adjustable-clock diagnostics",
        "cpu_user_seconds": user,
        "cpu_system_seconds": system,
        "peak_rss_bytes": rss,
        "output": str(output),
        "raw_output_sha256": digest(output) if output.is_file() else None,
        "raw_output_bytes": output.stat().st_size if output.is_file() else None,
    }
    # NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:178-188
    # Join every preliminary-search worker thread and reset the sequence-source thread count to zero via `BlastSeqSrcSetNumberOfThreads`.
    # End-to-end evidence ends after process/worker completion, including failures.
    result["started_utc"] = started_utc
    result["ended_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    result["timeout_seconds"] = timeout
    result["unavailable_metrics"] = {
        key: "GNU time did not finish reporting (for example, process-group timeout)"
        for key in ("cpu_user_seconds", "cpu_system_seconds", "peak_rss_bytes")
        if result[key] is None
    }
    dump(directory / "result.json", result)
    return result
