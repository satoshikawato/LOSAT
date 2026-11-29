#!/usr/bin/env python3
"""Full-CLI comparison for the opt-in adjusted-matrix table experiment.

No search implementation lives here. Official NCBI is a comparison oracle only.
Run from the candidate checkout root after ci_candidate.yml builds both binaries.
"""
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import signal
import statistics
import subprocess
import time

ROOT = Path.cwd()
EVIDENCE = ROOT / "evidence/formal"
EVIDENCE.mkdir(parents=True, exist_ok=True)
BASELINE = ROOT / "binaries/baseline/losat"
CANDIDATE = ROOT / "binaries/candidate/losat"
ORACLE = ROOT / "comparison-tools/ncbi-blast-2.17.0+/bin"
DIAMOND = ROOT / "comparison-tools/diamond"
FASTA = ROOT / "baseline/LOSAT/tests/fasta"
ECOLI = ROOT / "comparison-inputs/Ecoli_K12_MG1655.faa"
OUTPUT = EVIDENCE / "search.out"
BASELINE_SHA = "f58753e096b9f7e2d7021c7cec650f79d821eca6"
FIELDS = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore".split()
TIMEOUT = 180
DEADLINE = time.monotonic() + 1500
ROWS = []
PREPARATIONS = []
DATABASES = {}


def save(name, value):
    (EVIDENCE / name).write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def info(path):
    return {"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": sha(path)}


def clean_environment():
    result = {k: v for k, v in os.environ.items() if not k.startswith(("LOSAT_", "RAYON_")) and k != "BL2SEQ_LEGACY"}
    result.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", LC_ALL="C", LANG="C", TZ="UTC")
    return result


def execute(command, environment, timeout):
    process = subprocess.Popen(list(map(str, command)), stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, env=environment, start_new_session=True)
    expired = False
    try:
        stdout, stderr = process.communicate(timeout=timeout)
    except subprocess.TimeoutExpired:
        expired = True
        os.killpg(process.pid, signal.SIGKILL)
        stdout, stderr = process.communicate()
    return process.returncode, stdout, stderr, expired


def byte_difference(expected, actual):
    common = min(len(expected), len(actual))
    index = next((i for i in range(common) if expected[i] != actual[i]), common)
    left, right = expected.splitlines(), actual.splitlines()
    line = next((i for i in range(min(len(left), len(right))) if left[i] != right[i]), min(len(left), len(right)))
    a = left[line] if line < len(left) else b""
    b = right[line] if line < len(right) else b""
    result = {"first_byte_0based": index, "first_line_1based": line + 1,
              "expected_bytes": len(expected), "actual_bytes": len(actual),
              "expected_sha256": hashlib.sha256(expected).hexdigest(),
              "actual_sha256": hashlib.sha256(actual).hexdigest(),
              "expected_line": a[:2000].decode("utf-8", "replace"),
              "actual_line": b[:2000].decode("utf-8", "replace")}
    aa, bb = a.decode("utf-8", "replace").split("\t"), b.decode("utf-8", "replace").split("\t")
    if len(aa) == 12 or len(bb) == 12:
        result["fields"] = {key: {"expected": aa[i] if i < len(aa) else None,
                                  "actual": bb[i] if i < len(bb) else None}
                            for i, key in enumerate(FIELDS)
                            if (aa[i] if i < len(aa) else None) != (bb[i] if i < len(bb) else None)}
    return result


def require_equal(expected, actual, case, engine, phase, trial):
    if expected == actual:
        return
    difference = {"case": case, "engine": engine, "phase": phase, "trial": trial,
                  "expected_exit_code": expected[0], "actual_exit_code": actual[0]}
    for i, name in enumerate(("output_file", "stdout", "stderr"), 1):
        if expected[i] != actual[i]:
            difference[name] = byte_difference(expected[i], actual[i])
    save("first-divergence.json", difference)
    raise RuntimeError("exact comparison failed: " + case + " " + engine)


def prepare_databases(cases):
    for name, mode, query, subject, kind, canonical in cases:
        if subject in DATABASES:
            continue
        label = "db-" + str(len(DATABASES))
        db = EVIDENCE / label
        command = [ORACLE / "makeblastdb", "-in", subject, "-dbtype", kind,
                   "-parse_seqids", "-blastdb_version", "4", "-out", db]
        tasks = [(label + "-ncbi", command)]
        diamond_db = None
        if subject == ECOLI:
            diamond_db = EVIDENCE / (label + "-diamond")
            tasks.append((label + "-diamond", [DIAMOND, "makedb", "--in", subject,
                                               "--db", diamond_db, "--threads", "1"]))
        for task_name, command in tasks:
            before = time.perf_counter()
            code, stdout, stderr, expired = execute(command, clean_environment(), TIMEOUT)
            row = {"label": task_name, "command": list(map(str, command)), "returncode": code,
                   "timeout": expired, "seconds": time.perf_counter() - before,
                   "stdout_sha256": hashlib.sha256(stdout).hexdigest(), "stderr_sha256": hashlib.sha256(stderr).hexdigest()}
            PREPARATIONS.append(row)
            save("database-preparation.json", PREPARATIONS)
            if code or expired:
                save("failure.json", {"failure": "database_preparation", "record": row,
                                      "stderr": stderr.decode("utf-8", "replace")})
                raise RuntimeError("database preparation failed")
        DATABASES[subject] = db, diamond_db
    save("database-files.json", [info(p) for p in sorted(EVIDENCE.glob("db-*")) if p.is_file()])


def run(case, engine, phase, trial):
    name, mode, query, subject, kind, canonical = case
    db, diamond_db = DATABASES[subject]
    environment = clean_environment()
    experiment = {}
    if engine == "candidate-off":
        experiment["LOSAT_X_DPADJTABLE"] = "0"
    elif engine == "candidate-on":
        experiment["LOSAT_X_DPADJTABLE"] = "1"
    environment.update(experiment)
    if engine.startswith("diamond-"):
        assert subject == ECOLI and mode == "blastp"
        command = [DIAMOND, "blastp", "--query", query, "--db", diamond_db, "--threads", "1",
                   "--evalue", "10", "--max-target-seqs", "500", "--outfmt", "6", "--out", OUTPUT]
        if engine == "diamond-sensitive":
            command += ["--sensitive"]
    else:
        prefix = [ORACLE / mode] if engine == "ncbi" else [BASELINE if engine == "baseline" else CANDIDATE, mode]
        command = prefix + ["-query", query, "-db", db, "-outfmt", "6", "-num_threads", "1",
                            "-evalue", "10", "-max_target_seqs", "500", "-matrix", "BLOSUM62",
                            "-word_size", "3", "-out", OUTPUT]
        if mode in ("blastx", "tblastx"):
            command += ["-query_gencode", "1"]
        if mode in ("tblastn", "tblastx"):
            command += ["-db_gencode", "1"]
    timer = EVIDENCE / (name + "-" + engine + "-" + phase + "-" + str(trial) + ".time.tsv")
    wrapped = ["/usr/bin/time", "-f", "%U\t%S\t%M\t%F\t%R\t%I\t%O\t%w\t%c", "-o", timer,
               "taskset", "-c", "0"] + command
    remaining = DEADLINE - time.monotonic()
    if remaining <= 0:
        raise RuntimeError("1500-second search budget exceeded")
    OUTPUT.unlink(missing_ok=True)
    before = time.perf_counter()
    code, stdout, stderr, expired = execute(wrapped, environment, min(TIMEOUT, remaining))
    wall = time.perf_counter() - before
    output = OUTPUT.read_bytes() if OUTPUT.exists() else b""
    (EVIDENCE / (name + "-" + engine + "-" + phase + "-" + str(trial) + ".stderr")).write_bytes(stderr)
    row = {"case": name, "mode": mode, "engine": engine, "phase": phase, "trial": trial,
           "command": list(map(str, command)), "wrapped_command": list(map(str, wrapped)),
           "experiment_environment": experiment, "returncode": code, "timeout": expired,
           "wall_seconds": wall, "formal_timing_eligible": phase == "measured" and engine != "ncbi",
           "stdout_sha256": hashlib.sha256(stdout).hexdigest(), "stderr_sha256": hashlib.sha256(stderr).hexdigest(),
           "output_sha256": hashlib.sha256(output).hexdigest(), "output_bytes": len(output), "output_lines": output.count(b"\n")}
    if not code and not expired:
        values = timer.read_text().splitlines()[-1].split("\t")
        assert len(values) == 9
        row.update(user_seconds=float(values[0]), system_seconds=float(values[1]), max_rss_kib=int(values[2]),
                   major_page_faults=int(values[3]), minor_page_faults=int(values[4]), filesystem_inputs=int(values[5]),
                   filesystem_outputs=int(values[6]), voluntary_context_switches=int(values[7]), involuntary_context_switches=int(values[8]))
    ROWS.append(row)
    with (EVIDENCE / "raw.jsonl").open("a") as handle:
        handle.write(json.dumps(row, sort_keys=True) + "\n")
    print("CANDIDATE_RAW_JSON " + json.dumps(row, sort_keys=True), flush=True)
    if expired:
        save("failure.json", {"failure": "search_timeout", "record": row})
        raise RuntimeError("search timeout: " + name + " " + engine)
    return code, output, stdout, stderr


def main():
    assert 0 in os.sched_getaffinity(0), "CPU 0 not allowed"
    assert subprocess.check_output(["git", "-C", "baseline", "rev-parse", "HEAD"], text=True).strip() == BASELINE_SHA
    subprocess.run(["git", "diff", "--exit-code"], check=True)
    subprocess.run(["git", "-C", "baseline", "diff", "--exit-code"], check=True)
    expected_binary = os.environ["EXPECTED_BASELINE_BINARY_SHA256"]
    assert sha(BASELINE) == expected_binary, "baseline differs from verified profile binary"
    baseline_binary_hash, candidate_binary_hash = sha(BASELINE), sha(CANDIDATE)
    module_path = ROOT / "LOSAT/tests/losat_wording.py"
    specification = importlib.util.spec_from_file_location("losat_wording", module_path)
    wording = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(wording)
    cases = [
        ("viral-blastp", "blastp", FASTA/"MjeNMV.faa", FASTA/"MeenMJNV.faa", "prot", "a8ef0a3e396ba1991350efb0c6424753daf55fb96b14a8691ad0665f5f519f03"),
        ("viral-blastx", "blastx", FASTA/"MjeNMV.fasta", FASTA/"MeenMJNV.faa", "prot", "dd16b5959b4fdf0d3e66606e3d1ca0cd79dea992e8f1ffc4536c00928c1f3446"),
        ("viral-tblastn", "tblastn", FASTA/"MjeNMV.faa", FASTA/"MeenMJNV.fasta", "nucl", "e38d30c40ef214fad354d943a753b8174f170f4866f176d0df07e608c8424007"),
        ("viral-tblastx", "tblastx", FASTA/"MjeNMV.fasta", FASTA/"MeenMJNV.fasta", "nucl", "eb6237a6c27d7a4bc1a0c94a276a54675c916973404ba384a95d493b527437ea"),
        ("ecoli-self-blastp", "blastp", ECOLI, ECOLI, "prot", "7cb1364c1527201b33d69af5c1638cea408a98ef5aebfd0ecff6df229b973fa0"),
    ]
    expected_inputs = {"MjeNMV.faa": "28978f3829521be1ea03f5e5cf94d4a5401010f4186b7f6fb81d317ab5bc50fd",
                       "MjeNMV.fasta": "46789440577a4a874e148dec44a2b65ca57655b8254c10c2537f3c44fee4ddd1",
                       "MeenMJNV.faa": "4d686e0cdd0c4bd386507cb60838d34014205f9b1e8dae1cbc5f9528b56e9f54",
                       "MeenMJNV.fasta": "0cea593f509539b0ca6cc7782fa1a1c79b24ba081f2e8cf2495f2bed17357f54",
                       "Ecoli_K12_MG1655.faa": "295d1df9c925468db10e67919b20e36ac6217b539785b0284544bb83c6c8978f"}
    inputs = sorted({path for _, _, query, subject, *_ in cases for path in (query, subject)})
    save("inputs.json", [info(p) for p in inputs])
    for path in inputs:
        assert sha(path) == expected_inputs[path.name], "input checksum mismatch"
    binaries = [BASELINE, CANDIDATE, DIAMOND] + [ORACLE / x for x in ("blastp", "blastx", "tblastn", "tblastx", "makeblastdb")]
    save("environment.json", {
        "baseline_sha": BASELINE_SHA, "candidate_sha": os.environ.get("GITHUB_SHA"),
        "candidate_source_base_sha": os.environ.get("CANDIDATE_SOURCE_BASE_SHA"),
        "profile_run_id": 46230930194, "profile_binary_sha256_expected": expected_binary,
        "baseline_binary_sha256": baseline_binary_hash, "candidate_binary_sha256": candidate_binary_hash,
        "candidate_off_on_same_binary": True, "binaries": [info(p) for p in binaries],
        "build_cache_hit": os.environ.get("BUILD_CACHE_HIT"), "platform": platform.platform(),
        "python": platform.python_version(), "threads": 1, "pinned_cpu": 0, "allowed_cpus": sorted(os.sched_getaffinity(0)),
        "warmups": 1, "retained_trials": 3, "rotation": "rotate engine order by case index plus repetition index",
        "formal_losat_features": "default release; no diagnostics or xstats features",
        "formal_losat_environment": "all LOSAT_* cleared except candidate LOSAT_X_DPADJTABLE=0 or 1",
        "ncbi_role": "one live oracle per case only; its recorded elapsed time is excluded from all formal speed summary rows",
        "diamond_role": "Ecoli only, default and sensitive separate; algorithmic comparator, not parity oracle or matched-sensitivity claim",
        "ncbi_version": "2.17.0", "diamond_version": "2.2.9", "max_target_seqs": 500,
        "evalue": 10, "matrix": "BLOSUM62", "word_size": 3, "genetic_code": 1, "outfmt": 6,
        "timing_scope": "full CLI process with prebuilt DB; preparation separately recorded",
        "rss_scope": "GNU time per-search process maximum resident set size in KiB; not total job/page-cache usage",
        "mapper": info(module_path), "expected_search_processes": 73,
    })
    source_names = ["LOSAT/src/utils/xdrop_simd.rs", "LOSAT/src/utils/xdrop_simd_tests.rs",
                    "LOSAT/src/utils/xdrop_adjtable_tests.rs", "LOSAT/src/utils/xstats.rs",
                    "LOSAT/src/algorithm/blastp/gapalign.rs", "LOSAT/src/algorithm/blastp/gapalign_tests.rs",
                    "LOSAT/src/algorithm/blastp/blast_engine.rs",
                    "LOSAT/Cargo.toml", "LOSAT/Cargo.lock", "LOSAT/.cargo/config.toml",
                    "LOSAT/src/wording.rs", "LOSAT/tests/losat_wording.py"]
    save("source-files.json", [{"path": name, "candidate_sha256": sha(ROOT/name),
                                "baseline_sha256": sha(ROOT/"baseline"/name) if (ROOT/"baseline"/name).exists() else None}
                               for name in source_names if (ROOT/name).exists()])
    prepare_databases(cases)
    parity = []
    for case_index, case in enumerate(cases):
        name = case[0]
        raw_oracle = run(case, "ncbi", "oracle", 0)
        if raw_oracle[0] != 0:
            save("failure.json", {"failure": "live_oracle_exit", "case": name, "returncode": raw_oracle[0]})
            raise RuntimeError("live oracle failed")
        oracle = (raw_oracle[0], wording.losat_output_bytes(raw_oracle[1]),
                  wording.losat_output_bytes(raw_oracle[2]), wording.losat_bytes(raw_oracle[3]))
        engines = ["baseline", "candidate-off", "candidate-on"]
        if name == "ecoli-self-blastp":
            engines += ["diamond-default", "diamond-sensitive"]
        warm = {}
        for engine in engines:
            warm[engine] = run(case, engine, "warmup", 0)
            if engine.startswith("diamond-"):
                if warm[engine][0] != 0:
                    raise RuntimeError("DIAMOND warmup failed")
            else:
                require_equal(oracle, warm[engine], name, engine, "warmup", 0)
        assert hashlib.sha256(warm["baseline"][1]).hexdigest() == case[5], "baseline canonical output hash changed"
        parity.append({"case": name, "status": "pass", "compared": "exit code, mapped output file, mapped stdout, mapped stderr",
                       "output_sha256": hashlib.sha256(oracle[1]).hexdigest()})
        save("parity.json", parity)
        for trial in range(3):
            offset = (case_index + trial) % len(engines)
            for engine in engines[offset:] + engines[:offset]:
                actual = run(case, engine, "measured", trial)
                if engine.startswith("diamond-"):
                    # Progress/timing stderr changes between runs; only exit and search output are stable.
                    require_equal(warm[engine][:3] + (b"",), actual[:3] + (b"",), name, engine, "measured", trial)
                else:
                    require_equal(oracle, actual, name, engine, "measured", trial)
    assert len(ROWS) == 73
    assert sha(BASELINE) == baseline_binary_hash and sha(CANDIDATE) == candidate_binary_hash
    summary = []
    for case in cases:
        measured = [r for r in ROWS if r["case"] == case[0] and r["formal_timing_eligible"]]
        for engine in dict.fromkeys(r["engine"] for r in measured):
            sample = [r for r in measured if r["engine"] == engine]
            assert len(sample) == 3 and {r["trial"] for r in sample} == {0, 1, 2}
            row = {"case": case[0], "engine": engine, "retained_trials": 3, "output_sha256": sample[0]["output_sha256"]}
            for field in ("wall_seconds", "user_seconds", "system_seconds", "max_rss_kib"):
                values = [r[field] for r in sample]
                row.update({field + "_median": statistics.median(values), field + "_min": min(values), field + "_max": max(values)})
            summary.append(row)
    result = {"status": "pass", "rows": summary, "search_processes": 73, "live_oracles": 5,
              "warmups": 17, "measured_processes": 51, "ncbi_speed_summary": "not measured; oracle rows excluded",
              "parity": parity, "scope": "declared full-CLI cases/options; opt-in candidate, not a general certification"}
    save("summary.json", result)
    with (EVIDENCE / "summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)
    print("CANDIDATE_SUMMARY_JSON " + json.dumps(result, sort_keys=True), flush=True)


if __name__ == "__main__":
    try:
        main()
    except BaseException as error:
        if not (EVIDENCE / "failure.json").exists():
            save("failure.json", {"failure": type(error).__name__, "message": str(error), "completed_processes": len(ROWS)})
        raise
