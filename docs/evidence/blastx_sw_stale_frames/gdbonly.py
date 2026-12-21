#!/usr/bin/env python3
import os, subprocess, sys, tempfile
from pathlib import Path
sys.path.insert(0, str(Path("LOSAT/tests").resolve()))
import db_search_fixtures as d  # noqa: E402
NCBI, OUT = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
rows = {r["row_id"]: r for r in d.read_manifest()[1]}
for rid in sys.argv[3:]:
    row = rows[rid]
    env = d.row_env(row, d.ncbi_env(d.clean_env(dict(os.environ), tempfile.mkdtemp(dir=OUT))))
    base = [str(NCBI / row["program"]), *d.search_argv(row), "-num_threads", "1"]
    print(rid, base, "cwd", d.row_cwd(row), flush=True)
    r = subprocess.run(["gdb", "-batch", "-x", str(OUT / "trace.gdb"), "--args", *base], env=env, cwd=d.row_cwd(row),
                       capture_output=True, timeout=600, stdin=subprocess.DEVNULL)
    txt = (r.stdout + r.stderr).decode(errors="replace")
    (OUT / f"{rid}.gdb.txt").write_text(txt)
    print([l for l in txt.splitlines() if "SWTRACE" in l or "rror" in l or "exited" in l][:60], flush=True)
