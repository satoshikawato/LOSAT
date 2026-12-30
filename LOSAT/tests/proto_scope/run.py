#!/usr/bin/env python3
"""run.py LOSAT_DIR BIN IDS OUT [--print]: the rows IDS of the db_search manifest (and of the
unmerged ones in tests/proto_scope/extra), dev's way (arm dev), the scope with the gate (gate) and
without it (all), against NCBI's frozen stdout (put into LOSAT's words, tests/losat_wording.py) and
exit status: `=`, `refused` (exit status 1 or 2 where NCBI has another), `rcN` (the output alone is
equal) or `DIFF`. OUT.d keeps the outputs of the rows that differ from NCBI's or from dev's.
--print: the commands only."""
import collections, glob, os, shlex, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
show = "--print" in sys.argv
root, binary, ids, out = [os.path.abspath(a) for a in sys.argv[1:5]]
os.chdir(root)
sys.path.insert(0, os.path.join(root, "tests"))
import losat_wording
order = open(ids).read().split()
first = [f"db.pd.blastp.{x}" for x in ("5", "6", "7", "col")] + [f"db.hr2.bp.zpA.{x}" for x in ("5", "7", "10", "6x")]
first += ["db.hr1.bp.nf.zq7.V.5", "db.hr1.bp.nf.zq7.V.6t", "db.hlb.bp.o2.b1q21.6", "db.hlb.bp.o2.b1q21.7"]
order = [i for i in first if i in order] + [i for i in order if i not in first]
extra = os.path.join(root, "tests/proto_scope/extra")
rows = {}
for base in (extra, root):
    for path in glob.glob(f"{base}/tests/db_search_manifest/*.tsv"):
        for line in open(path, encoding="utf-8"):
            f = line.rstrip("\n").split("\t")
            if f[0] in order and len(f) > 8:
                rows[f[0]] = (base, f)
missing = [i for i in order if i not in rows]
def frozen(base, name):
    for ext in ("out", "xml", "json"):
        p = f"{base}/tests/fixtures/db_search/{name}.{ext}"
        if os.path.exists(p):
            return open(p, "rb").read()
def command(name):
    f = rows[name][1]
    env, args = {}, []
    for t in shlex.split(f[5]):
        k, eq, _ = t.partition("=")
        if eq and k.replace("_", "").isalnum() and k.isupper():
            env[k] = t[len(k) + 1:]
        else:
            args.append(t)
    db = ["-subject", f[3][8:]] if f[3].startswith("subject:") else ["-db", f[3]]
    return env, [binary, f[1], *db, "-query", f[4], *args, "-outfmt", f[6]]
clean = lambda e: [l for l in e.splitlines() if not l.startswith(b"PROTO_SCOPE")]
def one(name):
    base, f = rows[name]
    env0, cmd = command(name)
    ref, res = frozen(base, name), []
    for arm in (None, "1", "all"):
        env = {**os.environ, **env0, "LOSAT_PROTO_SCOPE": "0"}
        if arm:
            env.update(LOSAT_PROTO_SCOPE=arm, LOSAT_PROTO_SCOPE_COUNT="1")
        try:
            r = subprocess.run(cmd, cwd=base, env=env, capture_output=True, timeout=300)
            res.append((r.returncode, r.stdout, r.stderr))
        except subprocess.TimeoutExpired:
            res.append((None, b"", b"timeout"))
    words = None if ref is None else (ref, losat_wording.losat_output_bytes(ref))
    def cell(rc, o):
        same = words is not None and o in words
        if same and str(rc) == f[7]:
            return "="
        return "refused" if rc in (1, 2) and str(rc) != f[7] else f"rc{rc}" if same else "DIFF"
    cells = [cell(rc, o) for rc, o, _ in res]
    count = " ".join([l for l in res[1][2].decode("utf-8", "replace").splitlines() if l.startswith("PROTO_SCOPE")][-1:])
    err = "".join("=" if clean(r[2]) == clean(res[0][2]) else "x" for r in res[1:])
    same = "".join("=" if r[:2] == res[0][:2] else "x" for r in res[1:])
    if "x" in err + same or cells != ["="] * 3:
        os.makedirs(f"{out}.d", exist_ok=True)
        for arm, r in zip(("dev", "gate", "all"), res):
            open(f"{out}.d/{name}.{arm}", "wb").write(r[1][:200000])
            open(f"{out}.d/{name}.{arm}.err", "wb").write(r[2][:20000])
        open(f"{out}.d/{name}.ncbi", "wb").write((ref or b"NO FROZEN OUTPUT")[:200000])
    last = (clean(res[1][2]) or [b""])[-1][:200].decode("utf-8", "replace")
    return "\t".join([name, f[6].split()[0], f[7], *cells, same, err, count.replace("PROTO_SCOPE batches ", ""), last])
if show:
    for name in order:
        if name in rows:
            env, cmd = command(name)
            print(name, os.path.relpath(rows[name][0], root), env, shlex.join(cmd[1:]), "frozen" if frozen(rows[name][0], name) is not None else "NO FROZEN")
    sys.exit()
with ThreadPoolExecutor(8) as pool:
    lines = list(pool.map(one, [i for i in order if i in rows]))
head = "id\tfmt\trc\tdev\tgate\tall\tsame_as_dev\terr_as_dev\tcount\tlast_err"
open(out, "w").write("\n".join([head, *lines, *(f"{i}\tNO COMMAND" for i in missing)]) + "\n")
print(len(lines), "rows of", len(order))
table = collections.Counter(tuple(line.split("\t")[3:6]) for line in lines)
for cells, number in table.most_common():
    print(number, *cells)
for line in lines:
    c = line.split("\t")
    if c[3:6] != ["="] * 3:
        print(*c[:6], c[8].replace("skipped", "s").replace("played", "p"), c[9][:110])
