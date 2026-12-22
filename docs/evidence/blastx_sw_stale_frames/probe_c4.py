#!/usr/bin/env python3
"""RL4 s79 C4 probe: native x3, MALLOC_PERTURB_=170, valgrind (not -q) and a gdb trace of the SW redo calls."""
import hashlib, os, subprocess, sys, tempfile
from pathlib import Path
sys.path.insert(0, str(Path("LOSAT/tests").resolve()))
import db_search_fixtures as d  # noqa: E402
d.TIMEOUT = 600
NCBI, VG, OUT = Path(sys.argv[1]).resolve(), sys.argv[2], Path(sys.argv[3]).resolve()
GDBX = OUT / "trace.gdb"
rows = {r["row_id"]: r for r in d.read_manifest()[1]}
for rid in sys.argv[4:]:
    row = rows[rid]
    env = d.ncbi_env(d.clean_env(dict(os.environ), tempfile.mkdtemp(dir=OUT)))
    base = [str(NCBI / row["program"]), *d.search_argv(row), "-num_threads", "1"]
    print(rid, "frozen rc", row.get("exit_code", row.get("rc", "?")), flush=True)
    for tag, cmd, extra in (("native1", base, {}), ("native2", base, {}), ("native3", base, {}),
                            ("perturb170", base, {"MALLOC_PERTURB_": "170"}),
                            ("vgfull", [VG, f"--log-file={OUT}/{rid}.vgfull"] + base, {})):
        e = dict(env); e.update(extra)
        got = d.ncbi_row_run(row, cmd, e)
        print(" ", tag, "rc", got.run.returncode, "len", len(got.out), "same", d.sha256(got.out) == row["stdout_sha256"],
              "err", got.err[:120], flush=True)
    r = subprocess.run(["gdb", "-batch", "-x", str(GDBX), "--args", *base], env=env, capture_output=True, timeout=600)
    lines = [l for l in (r.stdout + r.stderr).decode(errors="replace").splitlines() if "SWTRACE" in l or "exited" in l]
    (OUT / f"{rid}.gdb.txt").write_text("\n".join(lines) + "\n")
    print("  gdb lines", len(lines), flush=True)
