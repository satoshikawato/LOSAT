"""Audit the four LOSAT builds in isolate.json and regenerate isolate.md (stdlib only)."""
import json
import math
import re
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
REPO = "https://github.com/satoshikawato/LOSAT"
ARMS = "BQRP"
PLAN = (("warm", ARMS), ("1", ARMS), ("2", "RPBQ"), ("3", "PRQB"), ("oracle", "N"))
SERIES = {"main": "合成 A", "large": "合成 B", "fish": "ゼブラフィッシュ"}
TASKS = {"tx": "TBLASTX", "psi": "PSI-BLAST", "delta": "DELTA-BLAST"}
MODE = {
    "tx": "tblastx -db tnt -query xq.fa",
    "psi": "psiblast -db prot -query pq.fa -num_iterations 3",
    "delta": "deltablast -db prot -rpsdb profiledb -query deltaq.fa -num_iterations 3",
}
CASES = [(s, c) for s in SERIES for c in TASKS if (s, c) != ("fish", "delta")]
# Pin builds against the workflow. Every digest must also agree across jobs.
HASHES = {
    "R": "c59e1594de052a70a4e4a8f4b5c39f88b9f9fbf32c8e8a5330654253b49cf2c9",
    "Q": "5264593edc2ca355ced0361113ff2ef4aaaa92a87bf65a9d2f65f7d9035f2264",
    "B": "40ae61882123d52ebeea3dddbd2dc6b8b5b78560cd2fdbbdb8fbcdd1d0fe5fd3",
    "P": "925d1183372c4826b751177b41cfd11dab8ad2aa41f0440e4b05e28a6d1f29d6",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(job, series, code, hashes):
    name = job["name"]
    require(job["status"] == "success" and len(job["env"]) == 1, f"{name}: incomplete job")
    env = job["env"][0]
    require(env["code"] == code and env.get("mode", MODE[code]) == MODE[code], f"{name}: mode")
    require(env["threads"] == 4 and len(set(env["affinity"])) >= 4, f"{name}: threads")
    if "ncbi_version" in env:
        require("2.17.0+" in env["ncbi_version"], f"{name}: NCBI version")
    for arm in ARMS + "N":
        digest = env["binary_sha256"][arm]
        key = arm if arm != "N" else "N-" + code
        require(re.fullmatch("[0-9a-f]{64}", digest) and hashes.setdefault(key, digest) == digest,
                f"{name}: inconsistent binary SHA-256 for {arm}")

    raw = job["raw"]
    order = [(arm, rep) for rep, arms in PLAN for arm in arms]
    require([r["label"] for r in raw] == [f"{code}-{arm}{rep}" for arm, rep in order],
            f"{name}: missing or misordered records")
    measured = {a: [] for a in ARMS}
    bad = []
    ref = raw[-1]
    require(ref["rows"] > 0 and ref["length"] > 0, f"{name}: empty oracle output")
    for (arm, rep), r in zip(order, raw):
        label = name + " " + r["label"]
        require(r["exit"] == 0, f"{label}: exit {r['exit']}")
        cmd = r["argv"]
        args = [Path(cmd[0]).name] + cmd[1:] if arm == "N" else cmd[1:]
        expected = MODE[code].split() + ["-evalue", "0.001", "-outfmt", "6",
                                         "-num_threads", "1" if arm == "N" else "4"]
        require(args == expected, f"{label}: arguments")
        if arm != "N":
            require(Path(cmd[0]).name == arm, f"{label}: executable does not match arm")
        require(re.fullmatch("[0-9a-f]{64}", r["sha"]), f"{label}: invalid output SHA-256")
        if any(r[k] != ref[k] for k in ("sha", "rows", "length")):
            bad.append(r["label"])
        if rep in ("1", "2", "3"):
            require(all(math.isfinite(r[k]) and r[k] > 0 for k in ("wall", "rss")),
                    f"{label}: invalid measurement")
            measured[arm].append(r)
    stats = {k: {a: median(r[k] for r in measured[a]) for a in ARMS} for k in ("wall", "rss")}
    return dict(title=f"{SERIES[series]} · {TASKS[code]}", rows=ref["rows"], bad=bad,
                cpu=job["machine"]["Model name"], url=f"{REPO}/actions/runs/{job['run']}/job/{job['id']}",
                **stats)


def audit(jobs):
    by_name = {job["name"]: job for job in jobs}
    expected = [f"isolate ({s}_{c})" for s, c in CASES]
    require(len(jobs) == len(expected) and set(by_name) == set(expected),
            "expected one isolate job per case: " + ", ".join(expected))
    require(len({job["id"] for job in jobs}) == len(jobs), "duplicate job IDs")
    hashes = HASHES.copy()
    data = [verify(by_name[name], s, c, hashes) for name, (s, c) in zip(expected, CASES)]
    require(len({(j["run"], j["env"][0]["git"]) for j in jobs}) == 1, "mixed runs or revisions")
    return data


def report(data):
    out = [
        "# 検索処理の変更別比較", "",
        f"B は[基準版]({REPO}/commit/f93ab23)、P は[全変更を含む版]({REPO}/commit/8b4976e)。"
        f"Q と R は [4acc4e3]({REPO}/commit/4acc4e3) から[個別にビルドした]({REPO}/actions/runs/49092731675)。"
        f"Q は B に [PSI 関連の変更]({REPO}/commit/fd47e58)だけを適用した版、"
        "R は TBLASTX のシード走査を基準版に戻した版。", "",
        "NCBI BLAST+ は1スレッドで照合用に実行した。各版の予熱1回と計測3回について、"
        "標準出力（outfmt 6）の SHA-256、行数、バイト数を照合した。"
        "入力名のリンクから実行ログを確認できる。[測定記録](isolate.json)", "",
        "## 出力と速度比", "",
        "速度比は同じジョブ内の経過時間の中央値を割った値。B/Q が1を超えると Q が B より速い。"
        "出力に差がある行では速度比を示さない。NCBI との速度比較は対象外。", "",
        "|入力・検索|NCBI 行数|照合|B/Q|B/R|R/P|CPU|",
        "|---|---:|---|---:|---:|---:|---|",
    ]
    for row in data:
        wall = row["wall"]
        result = "差あり " + ", ".join(row["bad"]) if row["bad"] else "一致"
        ratios = ["—" if row["bad"] else f"{wall[x] / wall[y]:.4f}×" for x, y in ("BQ", "BR", "RP")]
        out.append(f"|[{row['title']}]({row['url']})|{row['rows']:,}|{result}|"
                   + "|".join(ratios) + f"|{row['cpu']}|")
    for key, title, scale, digits in (("wall", "経過時間（秒）", 1, 3), ("rss", "ピーク RSS（MiB）", 1024, 1)):
        out.extend(["", f"## {title}", "", "4スレッドで計測した3回の中央値。", "",
                    "|入力・検索|B|Q|R|P|", "|---|---:|---:|---:|---:|"])
        for row in data:
            values = [f"{row[key][a] / scale:.{digits}f}" for a in ARMS]
            out.append(f"|{row['title']}|" + "|".join(values) + "|")
    return "\n".join(out) + "\n"


def main():
    data = audit(json.loads((ROOT / "isolate.json").read_text(encoding="utf-8")))
    (ROOT / "isolate.md").write_text(report(data), encoding="utf-8")
    if any(row["bad"] for row in data):
        raise SystemExit("output mismatch: see isolate.md")


if __name__ == "__main__":
    main()
