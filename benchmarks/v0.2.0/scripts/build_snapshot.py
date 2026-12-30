#!/usr/bin/env python3
"""Build frozen benchmark snapshot tables in benchmarks/v0.2.0/snapshot/ from measured TSV/JSON/log outputs.

Every input path is an argument (defaults: the v0.2.0 release-candidate and comparative runs under
LOSAT_BASELINES_DIR). metadata.json records the sha256 of every input file read, paired `-db` parity
from <ext-dir>/bp_db_parity.tsv, and the exact LOSAT build commit of every data source:
- --losat-commit for the standard 12-mode grid, utilities, generations (Fig 6), and scaling runs;
- with --tier1-only no older-build input is read at all: every table comes from one run set's files (--tier1,
  --suite-e, --subset-builds, --scop-tsv, --manifest) whose rows carry the --losat-commit build (`build_sha`);
  the grid, utilities, generations and webassembly come from the Suite A / C / G2 / G1 rows (run set
  tier1_v22@<label>), and scaling / large_workflows / downstream_tools are not written;
- toolmt.json `build` for published multi-thread tools, large-scale workflows, cold-cache, and core_nt;
- <dt-dir>/<tag>_sha.txt for single-thread published tools;
- --uniref50-losat-commit for the UniRef50 LOSAT vs NCBI/DIAMOND/MMseqs2 comparison;
- --silva-losat-commit for the SILVA 144 LOSAT vs NCBI/vsearch comparison;
- webassembly CSV `commit` (with wasm_derived / wasm_derived_from unless --wasm-paired or --tier1-only);
- the --memory-limit LABEL for memory_limit.tsv (searches under a hard memory limit) and the --tool-memory-limit LABEL
  for whole_tool_memory_limit.tsv (published tools under one); --only TABLE rewrites one of the two and its
  metadata.json entries alone.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import statistics
import sys
from collections import defaultdict
from collections.abc import Callable
from pathlib import Path

MODES_ORDER = [
    # group, case_id, program, task, label, short_desc, query_desc, subj_desc, target, options
    ("Nucleotide", "mb", "blastn", "megablast", "megablast", "100 16S vs 28k RefSeq",
     "16S rRNA genes, full length", "RefSeq 16S rRNA", "-subject", "-"),
    ("Nucleotide", "dc", "blastn", "dc-megablast", "dc-megablast", "31k cDNA vs 3 Mb chr2L",
     "D. melanogaster cDNA", "D. melanogaster chr. 2L (3 Mb)", "-subject", "-task dc-megablast"),
    ("Nucleotide", "bn", "blastn", "blastn", "blastn", "31k cDNA vs 3 Mb chr2L",
     "D. melanogaster cDNA", "D. melanogaster chr. 2L (3 Mb)", "-subject", "-task blastn"),
    ("Nucleotide", "bns", "blastn", "blastn-short", "blastn-short", "30k 24-mers vs 3 Mb",
     "Synthetic 24-mer reads", "D. melanogaster chr. 2L (3 Mb)", "-subject", "-task blastn-short -evalue 0.001"),
    ("Protein", "bp", "blastp", "blastp", "blastp", "3k human vs yeast",
     "Human proteome (first 3,000)", "S. cerevisiae proteome", "-subject", "-evalue 0.001"),
    ("Protein", "bpff", "blastp", "blastp-fast", "blastp-fast", "24k human vs yeast",
     "Human proteome", "S. cerevisiae proteome", "-subject", "-task blastp-fast -evalue 0.001"),
    ("Translated", "bx", "blastx", "blastx", "blastx", "50 kb DNA vs fly prot",
     "D. melanogaster chr. 2L (50 kb)", "D. melanogaster proteome", "-db", "-evalue 1e-5"),
    ("Translated", "tbn", "tblastn", "tblastn", "tblastn", "1 protein vs GRCh38",
     "Human protein ENSP00000343742.5", "Human genome GRCh38", "-db", "-evalue 1e-5 -max_target_seqs 5"),
    ("Translated", "tbx", "tblastx", "tblastx", "tblastx", "3 Candidatus genomes",
     "Candidatus genomes (3 seqs)", "Candidatus genomes (3 seqs)", "-subject", "-query_gencode 4 -db_gencode 4"),
    ("Profile & Domain", "psi", "psiblast", "psiblast", "psiblast", "20 E. coli vs Swiss-Prot (3x)",
     "E. coli MG1655 proteins (20)", "UniProtKB/Swiss-Prot", "-db", "-num_iterations 3 -evalue 0.001"),
    ("Profile & Domain", "rps", "rpsblast", "rpsblast", "rpsblast", "300 E. coli vs CDD v3.22",
     "E. coli MG1655 proteins (300)", "NCBI CDD v3.22 (29 vol.)", "-db", "-evalue 0.01"),
    ("Profile & Domain", "rpstbn", "rpstblastn", "rpstblastn", "rpstblastn", "100x5 kb vs CDD v3.22",
     "E. coli MG1655 5-kb segments", "NCBI CDD v3.22 (29 vol.)", "-db", "-"),
]

DT_TAGS = ("dt1", "dt13", "dt15")

ST_TOOLS = [
    ("blastn", "ResFinder / PlasmidFinder", "1", "dt15", ["CGE_core.cgecore", "CGE_pf.cgecore", "CGE_res01.cgecore", "CGE_res03.cgecore", "CGE_res05.cgecore"]),
    ("blastn", "Bakta", "1", "dt15", ["BAK_oric.Bakta", "BAK_orit.Bakta", "BAK_toy.Bakta"]),
    ("blastn", "Easyfig", "1", "dt15", ["EFG_ex1.Easyfig", "EFG_ex2a.Easyfig", "EFG_ex2b.Easyfig"]),
    ("blastn", "SISTR", "1", "dt15", ["SIS_cent.SISTR", "SIS_fliC.SISTR", "SIS_full.SISTR", "SIS_wzx.SISTR"]),
    ("blastn", "pyani ANIb", "1", "dt15", [
        "PYA_NC_002696_vs_NC_010338.pyani", "PYA_NC_002696_vs_NC_011916.pyani",
        "PYA_NC_002696_vs_NC_014100.pyani", "PYA_NC_010338_vs_NC_002696.pyani",
        "PYA_NC_010338_vs_NC_011916.pyani", "PYA_NC_010338_vs_NC_014100.pyani",
        "PYA_NC_011916_vs_NC_002696.pyani", "PYA_NC_011916_vs_NC_010338.pyani",
        "PYA_NC_011916_vs_NC_014100.pyani", "PYA_NC_014100_vs_NC_002696.pyani",
        "PYA_NC_014100_vs_NC_010338.pyani", "PYA_NC_014100_vs_NC_011916.pyani",
    ]),
    ("blastn", "ECTyper", "1", "dt15", ["ECT02.ECTyper", "ECT04.ECTyper"]),
    ("blastn", "rBLAST (R)", "1", "dt15", ["RBL04.rBLAST", "RBL05.rBLAST"]),
    ("blastx", "Biopython", "1", "dt1", ["BIO01.Biopython"]),
    ("tblastn", "Unicycler", "1", "dt13", ["UNI02.Unicycler"]),
    ("tblastx", "Easyfig", "1", "dt1", ["EFG_ex1tx.Easyfig"]),
]

LARGE_WORKFLOW_SPECS = [
    # toolmt case, label, workflow, program, detail
    ("M2_reads1e6s", "1M reads \u00d7 16S (stdin)", "megablast stdin", "blastn", "1M reads (150 nt) vs 16S rRNA, piped stdin"),
    ("M2_reads1e6", "1M reads \u00d7 16S (file)", "megablast file", "blastn", "1M reads (150 nt) vs 16S rRNA, query file"),
    ("M2_amp1e5", "QIIME 2 (100k amplicons)", "QIIME 2", "blastn", "100k amplicons (253 nt) vs 16S rRNA"),
    ("SPB", "Trinotate proteome", "Trinotate", "blastp", "Proteome vs UniProtKB/Swiss-Prot"),
    ("UR50_q100", "UniRef50 (100 proteins)", "UniRef50", "blastp", "100 human proteins vs 38.8M seqs (19 GB)"),
    ("M2_amp1e4", "QIIME 2 (10k amplicons)", "QIIME 2", "blastn", "10k amplicons vs 16S rRNA (NCBI 16t drifts)"),
    ("SPX", "Trinotate transcripts", "Trinotate", "blastx", "Transcripts vs UniProtKB/Swiss-Prot"),
    ("M3_rpr", "BlobToolKit (ref_prok, 27 GB)", "BlobToolKit", "blastn", "210 contigs vs ref_prok_rep_genomes (warm)"),
    ("M3_cnt", "BlobToolKit (core_nt, 319 GB)", "BlobToolKit", "blastn", "210 contigs vs NCBI core_nt (warm)"),
]

RunRecord = tuple[float, float, str]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sanitize_input_key(path: Path, base: Path) -> str:
    resolved_base = base.resolve()
    resolved_path = path.resolve()
    try:
        rel = resolved_path.relative_to(resolved_base)
    except ValueError:
        sys.exit(f"input path is outside baselines root {resolved_base}: {resolved_path}")
    return f"losat-baselines/{rel.as_posix()}"


def collect_input_checksums(paths: list[Path], base: Path) -> dict[str, str]:
    checksums: dict[str, str] = {}
    for p in paths:
        key = sanitize_input_key(p, base)
        if key in checksums:
            sys.exit(f"duplicate sanitized input_checksums key: {key} (from {p})")
        try:
            checksums[key] = sha256_file(p)
        except OSError as exc:
            sys.exit(f"cannot read input file {p}: {exc}")
    return checksums


def row_sha16(row: dict[str, str]) -> str:
    return (row.get("sha16") or "").strip()


def require_single_sha16(values: list[str], context: str) -> str:
    cleaned = {(v or "").strip() for v in values}
    if not cleaned or "" in cleaned:
        sys.exit(f"missing or empty sha16 for {context}")
    if len(cleaned) != 1:
        sys.exit(f"sha16 differs across rounds for {context}: {sorted(cleaned)}")
    return next(iter(cleaned))


def validate_bp_db_parity(rows: list[dict[str, str]], path: Path) -> list[dict[str, str]]:
    if not rows:
        sys.exit(f"empty bp_db_parity provenance file: {path}")
    seen: set[str] = set()
    validated: list[dict[str, str]] = []
    for row in rows:
        if None in row:
            sys.exit(f"malformed row in {path}: {row}")
        cid = (row.get("case") or "").strip()
        if not cid:
            sys.exit(f"missing or empty case in {path}: {row}")
        if cid in seen:
            sys.exit(f"duplicate case {cid!r} in {path}")
        seen.add(cid)
        lo_sha = (row.get("losat_db_sha16") or "").strip()
        nc_sha = (row.get("ncbi_db_sha16") or "").strip()
        if not lo_sha or not nc_sha:
            sys.exit(f"missing or empty db sha16 for {cid} in {path}: {row}")
        equal = (row.get("equal") or "").strip()
        expected_equal = "yes" if lo_sha == nc_sha else "no"
        if equal != expected_equal:
            sys.exit(f"inconsistent equal field for {cid} in {path}: got {equal!r}, expected {expected_equal!r}")
        normalized = dict(row)
        normalized["case"] = cid
        normalized["losat_db_sha16"] = lo_sha
        normalized["ncbi_db_sha16"] = nc_sha
        normalized["equal"] = equal
        validated.append(normalized)
    missing = [cid for cid in ("bp", "bpff") if cid not in seen]
    if missing:
        sys.exit(f"missing required bp_db_parity row(s) {missing} in {path}")
    return validated


def parse_disk_bytes(inputs_ext: dict[str, dict[str, str]], inp_key: str) -> int:
    if inp_key not in inputs_ext:
        sys.exit(f"missing inputs_ext entry for {inp_key}")
    raw = (inputs_ext[inp_key].get("disk_bytes") or "").strip()
    try:
        val = int(raw)
    except ValueError:
        sys.exit(f"invalid disk_bytes for inputs_ext entry {inp_key}: {raw!r}")
    if val <= 0:
        sys.exit(f"non-positive disk_bytes for inputs_ext entry {inp_key}: {raw!r}")
    return val


# Decimals of a table's median wall seconds and memory. exact (--tier1-only): seconds as measured (raw rows have 4
# decimals, a median of two rounds 5), MiB to 4 and GiB to 6, so that a figure's own rounding is the only one. Without
# exact: the decimals of the committed snapshot.
def _sec_dp(exact: bool) -> int:
    return 5 if exact else 3


def _mib_dp(exact: bool) -> int:
    return 4 if exact else 2


def make_standard_row(
    *,
    group: str,
    cid: str,
    prog: str,
    task: str,
    label: str,
    short_desc: str,
    th: int,
    qdesc: str,
    sdesc: str,
    target: str,
    opts: str,
    lo_list: list[RunRecord],
    nc_list: list[RunRecord],
    v0_list: list[RunRecord],
    is_ncbi_timeout: bool = False,
    subject_vs_db: bool = False,
    ncbi_n1_sha: set[str] | None = None,
    exact: bool = False,
) -> dict[str, object]:
    s_dp, m_dp = _sec_dp(exact), _mib_dp(exact)
    if not lo_list:
        sys.exit(f"missing LOSAT runs for {cid} t={th}")
    lo_w = statistics.median(x[0] for x in lo_list)
    lo_w_min = min(x[0] for x in lo_list)
    lo_w_max = max(x[0] for x in lo_list)
    lo_m = statistics.median(x[1] for x in lo_list)
    lo_sha16 = require_single_sha16([x[2] for x in lo_list], f"standard {cid} LOSAT t={th}")
    lo_sha = {lo_sha16}

    nc_w = statistics.median(x[0] for x in nc_list) if nc_list else None
    nc_m = statistics.median(x[1] for x in nc_list) if nc_list else None
    nc_sha = {(x[2] or "").strip() for x in nc_list}
    if nc_list and "" in nc_sha:
        sys.exit(f"missing or empty sha16 for standard {cid} NCBI t={th}")
    cleaned_n1_sha: set[str] | None = None
    if ncbi_n1_sha is not None:
        cleaned_n1_sha = {(v or "").strip() for v in ncbi_n1_sha}
        if not cleaned_n1_sha or "" in cleaned_n1_sha:
            sys.exit(f"missing or empty NCBI 1-thread sha16 for {cid} t={th}")
    v0_w = statistics.median(x[0] for x in v0_list) if v0_list else ""
    v0_m = round(statistics.median(x[1] for x in v0_list), m_dp) if v0_list else ""

    parity = "same"
    ncbi_runs = len(nc_list)
    if not nc_list and th == 1 and is_ncbi_timeout:
        parity = "ncbi_timeout_6000s"
        ncbi_runs = 1
    elif subject_vs_db:
        parity = "subject_vs_db"
    elif cleaned_n1_sha is not None and th == 16 and lo_sha != nc_sha:
        parity = "same_as_ncbi_n1" if lo_sha == cleaned_n1_sha else "diff"
    elif lo_sha != nc_sha:
        parity = "diff"

    row_entry: dict[str, object] = {
        "group": group,
        "case": cid,
        "program": prog,
        "task": task,
        "label": label,
        "short_desc": short_desc,
        "threads": th,
        "losat_wall_s": round(lo_w, s_dp),
        "losat_wall_min_s": round(lo_w_min, s_dp),
        "losat_wall_max_s": round(lo_w_max, s_dp),
        "losat_rss_mib": round(lo_m, m_dp),
        "ncbi_wall_s": round(nc_w, s_dp) if nc_w is not None else "",
        "ncbi_rss_mib": round(nc_m, m_dp) if nc_m is not None else "",
        "v010_wall_s": round(v0_w, s_dp) if v0_w != "" else "",
        "v010_rss_mib": v0_m,
        "speedup": round(nc_w / lo_w, 4) if nc_w else "",
        "mem_reduction": round(nc_m / lo_m, 4) if nc_m else "",
        "losat_runs": len(lo_list),
        "ncbi_runs": ncbi_runs,
        "losat_sha16": lo_sha16,
        "ncbi_sha16": ",".join(sorted(nc_sha)),
        "parity": parity,
        "query_desc": qdesc,
        "subject_desc": sdesc,
        "target": target,
        "options": opts,
    }
    return row_entry


def build_large_workflows(toolmt_list: list[dict[str, object]]) -> list[dict[str, object]]:
    by_case = {str(r["case"]): r for r in toolmt_list if r.get("mode") == "n16"}
    out: list[dict[str, object]] = []
    for cid, label, workflow, prog, detail in LARGE_WORKFLOW_SPECS:
        r = by_case.get(cid)
        if not r:
            sys.exit(f"missing large workflow {cid} in toolmt.json")
        ncbi_s = float(r["ncbi_s"])
        losat_s = float(r["losat_s"])
        ncbi_rss = float(r["ncbi_rss_mib"])
        losat_rss = float(r["losat_rss_mib"])
        out.append({
            "case": cid,
            "label": label,
            "workflow": workflow,
            "program": prog,
            "threads": int(r["threads"]),
            "detail": detail,
            "ncbi_wall_s": round(ncbi_s, 3),
            "losat_wall_s": round(losat_s, 3),
            "speedup": round(ncbi_s / losat_s, 4),
            "ncbi_rss_mib": round(ncbi_rss, 2),
            "losat_rss_mib": round(losat_rss, 2),
            "mem_reduction": round(ncbi_rss / losat_rss, 4),
            "same_output": "yes" if r["same_output"] == "はい" else "no",
            "ncbi_mt_differs": "yes" if r.get("ncbi_mt_differs") == "はい" else "no",
        })
    return out


def build_downstream_tools(toolmt_list: list[dict[str, object]], dt_dir: Path) -> list[dict[str, object]]:
    by_prog_tool: dict[tuple[str, str], list[dict[str, object]]] = defaultdict(list)
    for r in toolmt_list:
        cid = str(r["case"])
        if cid.startswith(("M2_", "M3_", "M4_", "UR50", "SP")):
            continue
        if r["tool"] == "ABRicate":
            if r["threads"] != 8:
                continue
        elif r["threads"] != 16:
            continue
        tool_name = "nf-core blast" if r["tool"] == "nf-core" else str(r["tool"])
        by_prog_tool[(str(r["program"]), tool_name)].append(r)

    out: list[dict[str, object]] = []
    for (prog, tool), rs in sorted(by_prog_tool.items()):
        form = rs[0]["form"]
        if form == "プロセス並列":
            th_label = "16 × 1"
            th_num = 16
        else:
            th_num = int(rs[0]["threads"])
            th_label = str(th_num)

        ncbi_mt = sum(float(r["ncbi_s"]) for r in rs)
        losat_mt = sum(float(r["losat_s"]) for r in rs)
        mt_x: object = round(ncbi_mt / losat_mt, 4) if losat_mt > 0 else ""

        ncbi_mt_rss = max(float(r["ncbi_rss_mib"]) for r in rs)
        losat_mt_rss = max(float(r["losat_rss_mib"]) for r in rs)
        mt_mem_red: object = round(ncbi_mt_rss / losat_mt_rss, 4) if losat_mt_rss > 0 else ""

        has_n1 = all(r.get("n1_ncbi_s") is not None and r.get("n1_losat_s") is not None for r in rs)
        if has_n1:
            ncbi_n1 = sum(float(r["n1_ncbi_s"]) for r in rs)
            losat_n1 = sum(float(r["n1_losat_s"]) for r in rs)
            n1_x: object = round(ncbi_n1 / losat_n1, 4) if losat_n1 > 0 else ""
        else:
            ncbi_n1 = None
            losat_n1 = None
            n1_x = ""

        note = ""
        if prog == "blastn" and tool == "Galaxy" and losat_mt == 0.0:
            note = "losat_under_10ms"
        out.append({
            "program": prog,
            "tool": tool,
            "threads_label": th_label,
            "threads_num": th_num,
            "cases_count": len(rs),
            "ncbi_mt_s": round(ncbi_mt, 3),
            "losat_mt_s": round(losat_mt, 3),
            "mt_speedup": mt_x,
            "ncbi_mt_rss_mib": round(ncbi_mt_rss, 2),
            "losat_mt_rss_mib": round(losat_mt_rss, 2),
            "mt_mem_reduction": mt_mem_red,
            "ncbi_n1_s": round(ncbi_n1, 3) if ncbi_n1 is not None else "",
            "losat_n1_s": round(losat_n1, 3) if losat_n1 is not None else "",
            "n1_speedup": n1_x,
            "ncbi_n1_rss_mib": "",
            "losat_n1_rss_mib": "",
            "n1_mem_reduction": "",
            "same_output": "yes" if all(r["same_output"] == "はい" for r in rs) else "no",
            "ncbi_mt_differs": "yes" if any(r.get("ncbi_mt_differs") == "はい" for r in rs) else "no",
            "note": note,
        })

    # Single-thread tools from DT1 / DT13 / DT15
    dt_wall: dict[str, dict[tuple[str, str], list[float]]] = {}
    dt_rss: dict[str, dict[tuple[str, str], list[float]]] = {}
    dt_sha: dict[str, dict[tuple[str, str], list[str]]] = {}
    wanted: dict[str, set[str]] = defaultdict(set)
    for _prog, _tool, _th, tag, case_ids in ST_TOOLS:
        wanted[tag].update(case_ids)
    for tag in DT_TAGS:
        p = dt_dir / f"{tag}.tsv"
        gw: dict[tuple[str, str], list[float]] = defaultdict(list)
        gr: dict[tuple[str, str], list[float]] = defaultdict(list)
        gs: dict[tuple[str, str], list[str]] = defaultdict(list)
        for row in read_tsv(p):
            if row["case"] in wanted.get(tag, set()) and row.get("rc", "0") != "0":
                sys.exit(f"{tag} rc != 0: {row}")
            gw[(row["case"], row["arm"])].append(float(row["wall_s"]))
            if row.get("maxrss_kib"):
                gr[(row["case"], row["arm"])].append(int(row["maxrss_kib"]) / 1024.0)
            gs[(row["case"], row["arm"])].append(row_sha16(row))
        dt_wall[tag] = gw
        dt_rss[tag] = gr
        dt_sha[tag] = gs

    for prog, tool, th_label, tag, case_ids in ST_TOOLS:
        gw, gr, gs = dt_wall[tag], dt_rss[tag], dt_sha[tag]
        nc_tot = 0.0
        lo_tot = 0.0
        nc_peak_rss = 0.0
        lo_peak_rss = 0.0
        shas_match = True
        for cid in case_ids:
            nc_vals = gw.get((cid, "ncbi"))
            lo_vals = gw.get((cid, "losat"))
            if not nc_vals or not lo_vals:
                sys.exit(f"missing {cid} in {tag}")
            nc_sha = require_single_sha16(gs.get((cid, "ncbi"), []), f"{tag} {cid} NCBI")
            lo_sha = require_single_sha16(gs.get((cid, "losat"), []), f"{tag} {cid} LOSAT")
            nc_tot += statistics.median(nc_vals)
            lo_tot += statistics.median(lo_vals)
            if gr.get((cid, "ncbi")):
                nc_peak_rss = max(nc_peak_rss, statistics.median(gr[(cid, "ncbi")]))
            if gr.get((cid, "losat")):
                lo_peak_rss = max(lo_peak_rss, statistics.median(gr[(cid, "losat")]))
            if nc_sha != lo_sha:
                shas_match = False
        out.append({
            "program": prog,
            "tool": tool,
            "threads_label": th_label,
            "threads_num": 1,
            "cases_count": len(case_ids),
            "ncbi_mt_s": "",
            "losat_mt_s": "",
            "mt_speedup": "",
            "ncbi_mt_rss_mib": "",
            "losat_mt_rss_mib": "",
            "mt_mem_reduction": "",
            "ncbi_n1_s": round(nc_tot, 3),
            "losat_n1_s": round(lo_tot, 3),
            "n1_speedup": round(nc_tot / lo_tot, 4),
            "ncbi_n1_rss_mib": round(nc_peak_rss, 2) if nc_peak_rss > 0 else "",
            "losat_n1_rss_mib": round(lo_peak_rss, 2) if lo_peak_rss > 0 else "",
            "n1_mem_reduction": round(nc_peak_rss / lo_peak_rss, 4) if lo_peak_rss > 0 else "",
            "same_output": "yes" if shas_match else "no",
            "ncbi_mt_differs": "no",
            "note": f"1t_only_{tag}",
        })
    return out


def _parse_recall_file(path: Path) -> dict[str, tuple[float, float]]:
    """Parse recall_q100.txt / recall_q1000.txt -> {arm: (uncapped_recall, best_hit_recall)}."""
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if len(lines) < 3:
        sys.exit(f"malformed recall file: {path}")
    hdr = lines[1].split("\t")
    try:
        idx_arm = hdr.index("arm")
        idx_unc = hdr.index("uncapped")
        idx_best = hdr.index("best-hit")
    except ValueError as exc:
        sys.exit(f"missing column in recall file {path}: {exc}")
    out: dict[str, tuple[float, float]] = {}
    for ln in lines[2:]:
        parts = ln.split("\t")
        out[parts[idx_arm].strip()] = (float(parts[idx_unc]), float(parts[idx_best]))
    return out


def build_vs_heuristics_uniref50(
    ur50_main: Path,
    bp16_summary: Path,
    mmseqs_noidx: Path,
    mmseqs_idx_log: Path,
    recall_q100: Path,
    recall_q1000: Path,
    losat_commit: str,
) -> list[dict[str, object]]:
    """Parse raw UniRef50 benchmark logs (32 threads, 38.8M seqs) into a normalized comparison table."""
    rec = {"q100": _parse_recall_file(recall_q100), "q1000": _parse_recall_file(recall_q1000)}

    def _ur50_head(parts: list[str], src: Path, raw_line: str) -> tuple[str, str, int]:
        qs, ar, rd, code = parts[0], parts[1], int(parts[2]), int(parts[3])
        if code != 0:
            sys.exit(f"non-zero rc in {src}: {raw_line}")
        return qs, ar, rd

    # 1. summary_main.tsv (no header: qset, arm, round, rc, wall_s, user_s, sys_s, maxrss_kb, anon_kb, file_kb, rows, sha16, ...)
    # Uniform max RSS definition across all UniRef50 inputs: raw kernel maxrss_kb (column 7) in GiB.
    # Report convention: round 2 for q100 (round 1 NCBI had concurrent load), round 1 for q1000.
    main_by: dict[tuple[str, str], dict[int, tuple[float, float, float, str]]] = defaultdict(dict)
    for ln in ur50_main.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        p = ln.split("\t")
        qset, arm, rnd = _ur50_head(p, ur50_main, ln)
        main_by[(qset, arm)][rnd] = (
            float(p[4]),
            int(p[7]) / (1024.0 * 1024.0),  # GiB max RSS (kernel maxrss_kb)
            int(p[8]) / (1024.0 * 1024.0),  # GiB RssAnon
            p[11].strip(),
        )

    # 2. bp16_summary.tsv (updated LOSAT dev 995281681: same schema p[7]=maxrss_kb, p[8]=anon_kb)
    bp16_by: dict[tuple[str, str], dict[int, tuple[float, float, float, str]]] = defaultdict(dict)
    for ln in bp16_summary.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        p = ln.split("\t")
        qset, arm, rnd = _ur50_head(p, bp16_summary, ln)
        bp16_by[(qset, arm)][rnd] = (
            float(p[4]),
            int(p[7]) / (1024.0 * 1024.0),
            int(p[8]) / (1024.0 * 1024.0),
            p[11].strip(),
        )

    # 3. MMseqs2 unindexed (summary.tsv)
    mm_noidx: dict[tuple[str, str], dict[int, tuple[float, float, float]]] = defaultdict(dict)
    for ln in mmseqs_noidx.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        p = ln.split("\t")
        qset, arm, rnd = _ur50_head(p, mmseqs_noidx, ln)
        mm_noidx[(qset, arm)][rnd] = (
            float(p[4]),
            int(p[7]) / (1024.0 * 1024.0),
            int(p[8]) / (1024.0 * 1024.0),
        )

    # 4. MMseqs2 indexed (b3i.txt)
    mm_idx: dict[tuple[str, str], dict[int, tuple[float, float, float]]] = defaultdict(dict)
    pat = re.compile(
        r"^\S+\s+(q\d+)\s+(\S+)\s+r(\d+)\s+rc=(\d+)\s+index\s+([\d.]+)\s+[\d.]+\s+[\d.]+\s+(\d+)\s+(\d+)\s+(\d+)"
    )
    for ln in mmseqs_idx_log.read_text(encoding="utf-8").splitlines():
        m = pat.match(ln.strip())
        if not m:
            continue
        qset, arm, rnd, rc = m.group(1), m.group(2), int(m.group(3)), int(m.group(4))
        if rc != 0:
            sys.exit(f"non-zero rc in {mmseqs_idx_log}: {ln}")
        mm_idx[(qset, arm)][rnd] = (
            float(m.group(5)),
            int(m.group(6)) / (1024.0 * 1024.0),
            int(m.group(7)) / (1024.0 * 1024.0),
        )

    out: list[dict[str, object]] = []
    for qset in ("q100", "q1000"):
        rnd = 2 if qset == "q100" else 1
        # Check LOSAT output SHA matches NCBI exact SHA
        ncbi_def_sha = main_by[(qset, "ncbi_def")][rnd][3]
        ncbi_fast_sha = main_by[(qset, "ncbi_fast")][rnd][3]
        lo_bp_sha = bp16_by[(qset, "losat_bp")][rnd][3]
        lo_fast_sha = bp16_by[(qset, "losat_fast")][rnd][3]
        if lo_bp_sha != ncbi_def_sha or lo_fast_sha != ncbi_fast_sha:
            sys.exit(f"UniRef50 parity mismatch for {qset}: {lo_bp_sha} vs {ncbi_def_sha}, {lo_fast_sha} vs {ncbi_fast_sha}")

        entries = [
            ("losat_bp", "LOSAT", "blastp", "no", bp16_by[(qset, "losat_bp")][rnd][:3], (1.0, 1.0), "yes", f"LOSAT {losat_commit}"),
            ("losat_fast", "LOSAT", "blastp-fast", "no", bp16_by[(qset, "losat_fast")][rnd][:3], rec[qset]["ncbi_fast"], "yes_fast", f"LOSAT {losat_commit}"),
            ("ncbi_def", "NCBI BLAST+", "blastp", "no", main_by[(qset, "ncbi_def")][rnd][:3], (1.0, 1.0), "baseline", "NCBI BLAST+ 2.17.0"),
        ]
        if qset == "q100":
            bp16_ncbi = bp16_by.get(("q100", "ncbi"), {}).get(1)
            if bp16_ncbi is None:
                sys.exit(f"missing q100 ncbi round 1 in {bp16_summary}")
            if bp16_ncbi[3] != ncbi_def_sha:
                sys.exit(f"UniRef50 re-timed q100 NCBI parity mismatch: {bp16_ncbi[3]} vs {ncbi_def_sha}")
            entries.append(
                ("ncbi_def_bp16", "NCBI BLAST+", "blastp", "no", bp16_ncbi[:3], (1.0, 1.0), "baseline_retimed", "NCBI BLAST+ 2.17.0 (re-timed in the LOSAT run, 2026-11-02)")
            )
        entries.extend([
            ("ncbi_fast", "NCBI BLAST+", "blastp-fast", "no", main_by[(qset, "ncbi_fast")][rnd][:3], rec[qset]["ncbi_fast"], "baseline_fast", "NCBI BLAST+ 2.17.0"),
            ("dmnd_def", "DIAMOND", "default", "no", main_by[(qset, "dmnd_def")][rnd][:3], rec[qset]["dmnd_def"], "no", "DIAMOND 2.2.8"),
            ("dmnd_ms", "DIAMOND", "--more-sensitive", "no", main_by[(qset, "dmnd_ms")][rnd][:3], rec[qset]["dmnd_ms"], "no", "DIAMOND 2.2.8"),
            ("dmnd_us", "DIAMOND", "--ultra-sensitive", "no", main_by[(qset, "dmnd_us")][rnd][:3], rec[qset]["dmnd_us"], "no", "DIAMOND 2.2.8"),
            ("mmseqs_s57_noidx", "MMseqs2", "-s 5.7 (no index)", "no", mm_noidx[(qset, "s57_bioconda")][rnd], rec[qset]["s57"], "no", "MMseqs2 18.8cc5c"),
            ("mmseqs_s75_noidx", "MMseqs2", "-s 7.5 (no index)", "no", mm_noidx[(qset, "s75_bioconda")][rnd], rec[qset]["s75"], "no", "MMseqs2 18.8cc5c"),
            ("mmseqs_s57_idx", "MMseqs2", "-s 5.7 (101 GiB idx)", "yes", mm_idx[(qset, "s57_bioconda")][rnd], rec[qset]["s57"], "no", "MMseqs2 18.8cc5c"),
            ("mmseqs_s75_idx", "MMseqs2", "-s 7.5 (101 GiB idx)", "yes", mm_idx[(qset, "s75_bioconda")][rnd], rec[qset]["s75"], "no", "MMseqs2 18.8cc5c"),
        ])
        for arm_id, tool, mode, indexed, (wall, rss_g, anon_g), (r_unc, r_best), parity, bnote in entries:
            out.append({
                "query_set": qset,
                "arm_id": arm_id,
                "tool": tool,
                "mode": mode,
                "indexed": indexed,
                "threads": 32,
                "wall_s": round(wall, 2),
                "max_rss_gib": round(rss_g, 3),
                "rss_anon_gib": round(anon_g, 3),
                "recall_uncapped": round(r_unc, 4),
                "recall_best_hit": round(r_best, 4),
                "exact_ncbi_parity": parity,
                "build_note": bnote,
            })
    return out


def _parse_silva_state(silva_state: Path) -> tuple[int, str, int, int]:
    """Extract amp1e4 NCBI 1-thread reference (rows, sha16) and vsearch/NCBI pair overlap from STATE.md."""
    text = silva_state.read_text(encoding="utf-8")
    m_ref = re.search(r"NCBI amp1e4 n1\s+([\d,]+)\s+rows,\s+([0-9a-f]{16})", text)
    if not m_ref:
        sys.exit(f"missing NCBI amp1e4 n1 reference row count/sha16 in {silva_state}")
    m_ov = re.search(r"vsearch vs NCBI pairs on amp1e3[^:]*:\s*([\d,]+)\s+of NCBI's\s+([\d,]+)", text)
    if not m_ov:
        sys.exit(f"missing vsearch vs NCBI amp1e3 overlap counts in {silva_state}")
    n1_rows = int(m_ref.group(1).replace(",", ""))
    n1_sha = m_ref.group(2)
    ov_both = int(m_ov.group(1).replace(",", ""))
    ov_ncbi = int(m_ov.group(2).replace(",", ""))
    if n1_rows <= 0 or ov_ncbi <= 0 or ov_both <= 0 or ov_both > ov_ncbi:
        sys.exit(f"invalid parsed SILVA provenance values in {silva_state}: {(n1_rows, n1_sha, ov_both, ov_ncbi)}")
    return n1_rows, n1_sha, ov_both, ov_ncbi


def _read_silva_timed(silva_tsv: Path) -> dict[tuple[str, str], list[tuple[float, float, float, int, str]]]:
    """bench-silva-20261031 summary_timed.tsv -> (case, arm) -> [(wall_s, max RSS MiB, RssAnon MiB, rows, sha16)]."""
    grouped: dict[tuple[str, str], list[tuple[float, float, float, int, str]]] = defaultdict(list)
    for ln in silva_tsv.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        p = ln.split("\t")
        cid, arm, rc = p[0], p[1], int(p[3])
        if rc != 0:
            sys.exit(f"non-zero rc in {silva_tsv}: {ln}")
        grouped[(cid, arm)].append((
            float(p[4]),
            int(p[7]) / 1024.0,   # max RSS MiB
            int(p[8]) / 1024.0,   # RssAnon MiB
            int(p[10]),           # rows
            p[11].strip(),        # sha16
        ))
    return grouped


def build_vs_heuristics_silva(silva_tsv: Path, silva_state: Path, losat_commit: str) -> list[dict[str, object]]:
    """Parse bench-silva-20261031/logs_ws/summary_timed.tsv and check hashes against NCBI / STATE.md."""
    amp1e4_n1_rows, amp1e4_n1_sha, ov_both, ov_ncbi = _parse_silva_state(silva_state)
    ov_pct = round(100.0 * ov_both / ov_ncbi)

    grouped = _read_silva_timed(silva_tsv)

    order = [
        ("reads1e6", "1M shotgun reads (megablast)", ("losat", "ncbi")),
        ("amp1e3", "1,000 amplicons (QIIME 2)", ("losat", "ncbi", "vsearch")),
        ("amp1e4", "10,000 amplicons (QIIME 2)", ("losat", "ncbi")),
    ]
    tool_names = {"losat": "LOSAT", "ncbi": "NCBI BLAST+", "vsearch": "vsearch"}
    builds = {"losat": f"LOSAT {losat_commit}", "ncbi": "NCBI BLAST+ 2.17.0", "vsearch": "vsearch 2.32.0"}
    out: list[dict[str, object]] = []
    for cid, label, arms in order:
        parsed_arms: dict[str, tuple[float, float, float, int, str, int]] = {}
        for arm in arms:
            recs = grouped.get((cid, arm))
            if not recs:
                sys.exit(f"missing SILVA case {cid} arm {arm} in {silva_tsv}")
            rows_set = {x[3] for x in recs}
            if len(rows_set) != 1:
                sys.exit(f"SILVA {cid} {arm} row count varies across rounds: {sorted(rows_set)}")
            parsed_arms[arm] = (
                statistics.mean(x[0] for x in recs),
                statistics.mean(x[1] for x in recs),
                statistics.mean(x[2] for x in recs),
                recs[0][3],
                require_single_sha16([x[4] for x in recs], f"SILVA {cid} {arm}"),
                len(recs),
            )

        lo_rows, lo_sha = parsed_arms["losat"][3], parsed_arms["losat"][4]
        nc_rows, nc_sha = parsed_arms["ncbi"][3], parsed_arms["ncbi"][4]
        if cid in ("reads1e6", "amp1e3"):
            if lo_sha != nc_sha or lo_rows != nc_rows:
                sys.exit(f"SILVA {cid} parity mismatch: LOSAT {lo_sha} ({lo_rows}) vs NCBI {nc_sha} ({nc_rows})")
            lo_parity, nc_parity = "same", "baseline"
        else:
            if lo_sha != amp1e4_n1_sha or lo_rows != amp1e4_n1_rows:
                sys.exit(
                    f"SILVA amp1e4 LOSAT mismatch vs NCBI 1-thread reference: "
                    f"LOSAT {lo_sha} ({lo_rows}) vs NCBI n1 {amp1e4_n1_sha} ({amp1e4_n1_rows})"
                )
            lo_parity = "same_as_ncbi_n1"
            if nc_sha == amp1e4_n1_sha:
                nc_parity = "baseline"
            else:
                drift = nc_rows - amp1e4_n1_rows
                nc_parity = f"mt_drifts_{abs(drift)}_rows" if drift != 0 else "mt_drifts_sha"

        for arm in arms:
            wall, rss, anon, rows_n, sha16, n_runs = parsed_arms[arm]
            if arm == "losat":
                parity = lo_parity
            elif arm == "ncbi":
                parity = nc_parity
            else:
                parity = f"heuristic_{ov_pct}pct_overlap"
            out.append({
                "case": cid,
                "label": label,
                "arm": arm,
                "tool": tool_names[arm],
                "threads": 16,
                "runs": n_runs,
                "wall_s": round(wall, 2),
                "max_rss_mib": round(rss, 2),
                "rss_anon_mib": round(anon, 2),
                "rows": rows_n,
                "sha16": sha16,
                "parity": parity,
                "build_note": builds[arm],
            })
    return out


def build_webassembly(wasm_csv: Path) -> list[dict[str, object]]:
    rows = []
    with wasm_csv.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            mode_order = int(r["mode_order"])
            if mode_order > 8:
                continue
            c = r["mode"]
            th = int(r["threads"])
            nat = float(r["native_s"])
            was = float(r["wasm_s"])
            ncbi = float(r["ncbi_s"]) if r["ncbi_s"] else None
            rows.append(make_wasm_row(c, r["mode_label"], th, r["commit"], nat, was, ncbi,
                                      r["native_mib"], r["wasm_mib"], r["ncbi_mib"] or ""))
    return rows


# ---------------------------------------------------------------------------
# Spec v2.2 tables (MAN s4): Tier 1 search cases and their figure views, Suite E whole-tool rows, SCOPe40 AUC1 arms.
# Written only when the matching options are given; the schema is in the MAN line's SNAPSHOT_SCHEMA_V22.md.
# ---------------------------------------------------------------------------

V22_MODE_ORDER = [spec[3] for spec in MODES_ORDER]
V22_MODE_GROUP = {spec[3]: spec[0] for spec in MODES_ORDER}
V22_SUITE_A_CASE = {spec[3]: f"A_{spec[1]}" for spec in MODES_ORDER}
STANDARD_GRID_MODE = {spec[1]: spec[3] for spec in MODES_ORDER}
D3_THREADS = (1, 2, 4, 8, 16)
# Tier 1 search suites that feed search_cases.tsv and its views, in the runner's catalog order (bench_v2/scripts/
# run_tier1_bench.py build_catalog); the order also breaks ties between cases that ran the same experiment (Fig 1).
TIER1_SEARCH_SUITES = (
    "suite_a", "suite_b1", "suite_b2", "suite_b3", "suite_d1_n", "suite_d1_p", "suite_d1_t", "suite_d1_sub_rpr",
    "suite_d1_sub_ur50", "suite_d2", "suite_d3", "suite_d4_dist", "suite_d5_id",
)
SUITE_RANK = {s: i for i, s in enumerate(TIER1_SEARCH_SUITES)}
DIST_EXCLUDED_SUITES = frozenset({"suite_d3"})
ARMS = ("ncbi", "losat")
# Suites F2 (UniRef50 vs DIAMOND/MMseqs2) and F4 (SILVA 144) feed vs_heuristics_uniref50.tsv / vs_heuristics_silva.tsv
# instead of search_cases; suite -> accepted arm ids (F2 heuristic arm ids = run_tier1_bench.py F2_HEURISTIC_ARMS).
F2_HEURISTIC_ARMS = (
    "dmnd_def", "dmnd_ms", "dmnd_us", "mmseqs_s57_noidx", "mmseqs_s75_noidx", "mmseqs_s57_idx", "mmseqs_s75_idx",
)
HEURISTIC_SUITE_ARMS: dict[str, tuple[str, ...]] = {"suite_f2": (*ARMS, *F2_HEURISTIC_ARMS), "suite_f4": (*ARMS, "vsearch")}
# Suites C (utilities), G1 (paired Wasm) and G2 (v0.1.0 anchors) feed utilities.tsv, webassembly.tsv and
# generations.tsv only with --tier1-only (Suite A then also feeds standard_workloads.tsv); without it their rows
# are skipped and counted. suite -> accepted arm ids (run_tier1_bench.py default_arms_for).
CORE_SUITE_ARMS: dict[str, tuple[str, ...]] = {
    "suite_c": ARMS,
    "suite_g1_wasm": (*ARMS, "wasm_threads", "wasm_serial"),
    "suite_g2_v010": ("ncbi_subj", "ncbi_db", "losat", "v010"),
}
# Rows of these suites come back from load_tier1 per suite, apart from the search rows.
SIDE_SUITE_ARMS: dict[str, tuple[str, ...]] = {**HEURISTIC_SUITE_ARMS, **CORE_SUITE_ARMS}
# --tier1-only catalog (run_tier1_bench.py build_catalog, default_arms_for): threads of the core lanes (n0_1t,
# n1_16t_core, n1_16t_wasm) and the cases of each core table.
CORE_THREADS = (1, 16)
# Suite C case -> (label, short_desc, query_seqs the short_desc names); table case = runner case without "C_".
SUITE_C_CASES: dict[str, tuple[str, str, int]] = {
    "C_mkdb_16s": ("makeblastdb (nucl)", "28k 16S rRNA seqs", 28036),
    "C_mkdb_grch38": ("makeblastdb (nucl)", "GRCh38, 194 seqs (3.1 Gb)", 194),
    "C_mkdb_sprot": ("makeblastdb (prot)", "576k Swiss-Prot seqs", 575748),
    "C_mkdb_ur50": ("makeblastdb (prot)", "38.8M UniRef50 seqs", 38840027),
    "C_rpsbproc": ("rpsbproc", "4,300 E. coli XML vs CDD", 4300),
}
# Suite A workload (Spec v2.2 Suite A table, runner suite_a args): MODES_ORDER id -> (short_desc, query_desc,
# subject_desc, options = the runner's arguments without -query, -db and -outfmt 6).
SUITE_A_DESC: dict[str, tuple[str, str, str, str]] = {
    "mb": ("210 contigs vs ref_prok", "Bacterial draft assembly contigs (210)", "NCBI ref_prok_rep_genomes (26.8 GB)",
           "-task megablast -evalue 1e-25 -max_target_seqs 10 -lcase_masking -dust \"20 64 1\""),
    "dc": ("2k mouse cDNA vs GRCh38", "M. musculus cDNA (2,000)", "Human genome GRCh38",
           "-task dc-megablast -evalue 1e-5 -max_target_seqs 5"),
    "bn": ("100 16S amplicons vs SILVA", "16S rRNA amplicons (100 x 253 bp)", "SILVA 144 NR99",
           "-task blastn -evalue 0.001 -perc_identity 80 -qcov_hsp_perc 80 -max_target_seqs 10"),
    "bns": ("1k miRNA/sgRNA vs GRCh38", "Human miRNA (500) and sgRNA (500)", "Human genome GRCh38",
            "-task blastn-short -evalue 1 -max_target_seqs 10"),
    "bp": ("250 human vs Swiss-Prot", "Human proteins (250)", "UniProtKB/Swiss-Prot", "-task blastp -evalue 1e-3"),
    "bpff": ("3k human vs Swiss-Prot", "Human proteome (first 3,000)", "UniProtKB/Swiss-Prot",
             "-task blastp-fast -evalue 1e-3 -max_target_seqs 20"),
    "bx": ("250 human cDNA vs Swiss-Prot", "Human cDNA (250)", "UniProtKB/Swiss-Prot", "-evalue 1e-5 -max_target_seqs 5"),
    "tbn": ("50 human prot. vs GRCh38", "Human proteins (50)", "Human genome GRCh38", "-evalue 1e-5 -max_target_seqs 10"),
    "tbx": ("20 fly cDNA vs zebrafish cDNA", "D. melanogaster cDNA (20)", "D. rerio cDNA", "-evalue 1e-5 -max_target_seqs 10"),
    "psi": ("100 E. coli vs Swiss-Prot (3x)", "E. coli MG1655 proteins (100)", "UniProtKB/Swiss-Prot",
            "-num_iterations 3 -evalue 0.001"),
    "rps": ("4,300 E. coli vs CDD v3.22", "E. coli MG1655 proteome (4,300)", "NCBI CDD v3.22 (29 vol.)", "-evalue 0.01"),
    "rpstbn": ("100x5 kb vs CDD v3.22", "E. coli MG1655 5-kb segments (100)", "NCBI CDD v3.22 (29 vol.)", "-evalue 0.01"),
}
# Suite G1 (paired Wasm) mirrors these Suite A cases.
SUITE_G1_IDS = ("mb", "dc", "bn", "bns", "bp", "bpff", "bx", "tbn", "tbx")
# generations.tsv (Fig 6): v0.1.0's four search modes (Suite G2 cases G2_<id>; J2 cases <id>).
GENERATION_MODES = ("megablast", "blastn", "blastp", "tblastx")
# Suite G2: the NCBI arm whose output v0.1.0's and LOSAT's -subject output must equal. ncbi_subj ran their command line
# (BLAST+'s own blastp outputs with -db and -subject differ); tblastx: ncbi_db, because BLAST+ translates a -subject with
# genetic code 1 whatever -db_gencode is (AGENTS.md "Benchmark target protocol", PD-TBLASTX-LOCAL-SUBJECT-GENCODE).
GENERATION_PARITY_ARM = {"megablast": "ncbi_subj", "blastn": "ncbi_subj", "blastp": "ncbi_subj", "tblastx": "ncbi_db"}
# J2 standard cases whose outputs are not compared: J2's NCBI arm ran -db while LOSAT and v0.1.0 ran -subject, and
# BLAST+'s own blastp outputs with -db and -subject differ (parity subject_vs_db).
J2_NCBI_DB_CASES = frozenset({"bp", "bpff"})
GENERATION_FIELDS = [
    "case", "mode_label", "program", "task", "threads", "form", "v010_wall_s", "v010_rss_mib", "ncbi_arm",
    "ncbi_wall_s", "ncbi_rss_mib", "ncbi_subj_wall_s", "ncbi_subj_rss_mib", "losat_wall_s", "losat_rss_mib",
    "parity_arm", "v010_parity", "losat_parity", "runs", "run_set",
]

# Spec v2.2 case catalog (bench_v2/scripts/run_tier1_bench.py build_catalog) for v2.0-format Tier 1 rows, which carry
# no query/DB columns: case -> (mode, query asset, target asset, query_len_class, lineage); assets are MANIFEST.tsv
# asset ids, so sizes and counts come from MANIFEST. D3_<x> uses the A_<x> entry (D3 mirrors Suite A).
CASE_META: dict[str, tuple[str, str, str, str, str]] = {
    "A_mb": ("megablast", "draft200", "db_ref_prok_rep_genomes", "contig/genome", "Bacteria"),
    "A_dc": ("dc-megablast", "mmus_cdna_2000", "db_hsap_dna", "transcript", "Metazoa"),
    "A_bn": ("blastn", "amp100", "db_silva144_nr99", "short", "Bacteria"),
    "A_bns": ("blastn-short", "short_mirna_sgrna_1000", "db_hsap_dna", "ultra-short", "Metazoa"),
    "A_bp": ("blastp", "hsap_q250", "db_swissprot", "protein", "Metazoa"),
    "A_bpff": ("blastp-fast", "sp4_first3000", "db_swissprot", "protein", "Metazoa"),
    "A_bx": ("blastx", "hsap_cdna_250", "db_swissprot", "transcript", "Metazoa"),
    "A_tbn": ("tblastn", "hsap_p50", "db_hsap_dna", "protein", "Metazoa"),
    "A_tbx": ("tblastx", "dmel_cdna_20", "db_drer_cdna", "transcript", "Metazoa"),
    "A_psi": ("psiblast", "ecoli_100", "db_swissprot", "protein", "Bacteria"),
    "A_rps": ("rpsblast", "mg1655_proteome", "db_cdd", "protein", "Bacteria"),
    "A_rpstbn": ("rpstblastn", "mg5k_100", "db_cdd", "contig/genome", "Bacteria"),
    "B1_bn_pair": ("blastn", "mg1655_genome", "sakai_genome", "contig/genome", "Bacteria"),
    "B1_bp_pair": ("blastp", "sp4_first3000", "scer_proteome_sp6", "protein", "Metazoa"),
    "B1_tbx_phage": ("tblastx", "phage10", "phage10", "contig/genome", "Virus/Phage"),
    "B1_tbx_cand": ("tblastx", "txB_q", "txB_s", "contig/genome", "Bacteria"),
    "B2_mb_mt": ("megablast", "reads1e5", "db_16s_all", "short", "Mixed"),
    "B2_bp_mt": ("blastp", "hsap_q250", "db_swissprot", "protein", "Metazoa"),
    "B2_bns_mt": ("blastn-short", "short_mirna_sgrna_1000", "db_hsap_dna", "ultra-short", "Metazoa"),
    "B3_ont_silva_mb": ("megablast", "ont_zymo_10000", "db_silva144_nr99", "long-read", "Mixed"),
    "B3_ont_rpr_mb": ("megablast", "ont_zymo_2000", "db_ref_prok_rep_genomes", "long-read", "Mixed"),
    "B3_ont_rpr_dc": ("dc-megablast", "ont_zymo_2000", "db_ref_prok_rep_genomes", "long-read", "Mixed"),
    "B3_hifi_rpr_mb": ("megablast", "hifi_zymo_1000", "db_ref_prok_rep_genomes", "long-read", "Mixed"),
    "B3_hifi_cnt_mb": ("megablast", "hifi_zymo_1000", "db_core_nt", "long-read", "Mixed"),
    "D1N_abr": ("megablast", "draft200", "db_abr_genes", "contig/genome", "Bacteria"),
    "D1N_16s": ("megablast", "draft200", "db_16s_all", "contig/genome", "Bacteria"),
    "D1N_silva": ("megablast", "draft200", "db_silva144_nr99", "contig/genome", "Bacteria"),
    "D1N_rpr_warm": ("megablast", "draft200", "db_ref_prok_rep_genomes", "contig/genome", "Bacteria"),
    "D1P_bp_scer": ("blastp", "hsap_q100", "db_scer_pep", "protein", "Metazoa"),
    "D1P_bp_dmel": ("blastp", "hsap_q100", "db_dmel_pep", "protein", "Metazoa"),
    "D1P_bp_sprot": ("blastp", "hsap_q100", "db_swissprot", "protein", "Metazoa"),
    "D1P_bx_scer": ("blastx", "hsap_cdna_100", "db_scer_pep", "transcript", "Metazoa"),
    "D1P_bx_dmel": ("blastx", "hsap_cdna_100", "db_dmel_pep", "transcript", "Metazoa"),
    "D1P_bx_sprot": ("blastx", "hsap_cdna_100", "db_swissprot", "transcript", "Metazoa"),
    "D1T_tbn_ecoli": ("tblastn", "hsap_p20", "db_mg1655", "protein", "Metazoa"),
    "D1T_tbn_dmel": ("tblastn", "hsap_p20", "db_dmel_dna", "protein", "Metazoa"),
    "D1T_tbn_drer": ("tblastn", "hsap_p20", "db_drer_dna", "protein", "Metazoa"),
    "D1T_tbn_hsap": ("tblastn", "hsap_p20", "db_hsap_dna", "protein", "Metazoa"),
    "D1T_tbx_ecoli": ("tblastx", "dmel_cdna_20", "db_mg1655", "transcript", "Metazoa"),
    "D1T_tbx_dmel": ("tblastx", "dmel_cdna_20", "db_dmel_dna", "transcript", "Metazoa"),
    "D1T_tbx_drer": ("tblastx", "dmel_cdna_20", "db_drer_dna", "transcript", "Metazoa"),
    "D2_mb_1e4": ("megablast", "reads1e4", "db_16s_all", "short", "Mixed"),
    "D2_mb_1e5": ("megablast", "reads1e5", "db_16s_all", "short", "Mixed"),
    "D2_mb_1e6": ("megablast", "reads1e6", "db_16s_all", "short", "Mixed"),
    "D2_bp_100": ("blastp", "hsap_p100", "db_swissprot", "protein", "Metazoa"),
    "D2_bp_1k": ("blastp", "hsap_p1k", "db_swissprot", "protein", "Metazoa"),
    "D2_bp_10k": ("blastp", "hsap_p10k", "db_swissprot", "protein", "Metazoa"),
}

# MAN Decision 25 (v2.1) changed these cases' inputs, and Decision 29 (2026-11-24) moved the D2_bp points from
# q100/q1000 to nested prefixes of hsap_p10k, so their v2.0-format rows take no catalog metadata.
V20_INPUTS_CHANGED = frozenset({
    "A_bn", "A_bns", "A_bp", "A_bpff", "A_bx", "A_tbx", "B2_bns_mt", "B2_bp_mt",
    "B3_ont_rpr_mb", "B3_ont_rpr_dc", "B3_hifi_rpr_mb", "B3_hifi_cnt_mb",
    "D2_bp_100", "D2_bp_1k", "D2_bp_10k",
})

# Fig 3 named-DB points (never joined by a line): case -> display label.
NAMED_DB_LABELS: dict[str, str] = {
    "D1N_abr": "abr_genes",
    "D1N_16s": "16S",
    "D1N_silva": "SILVA 144",
    "D1N_rpr_warm": "ref_prok",
    "D1N_rpr_cold": "ref_prok (cold)",
    "D1N_cnt_warm": "core_nt",
    "D1N_cnt_cold": "core_nt (cold)",
    "D1P_bp_scer": "S. cer. pep",
    "D1P_bp_dmel": "D. mel. pep",
    "D1P_bp_sprot": "Swiss-Prot",
    "D1P_bp_ur50": "UniRef50",
    "D1P_bx_scer": "S. cer. (bx)",
    "D1P_bx_dmel": "D. mel. (bx)",
    "D1P_bx_sprot": "Swiss-Prot (bx)",
    "D1P_bx_ur50": "UniRef50 (bx)",
    "D1T_tbn_ecoli": "MG1655 (tbn)",
    "D1T_tbn_dmel": "D. mel. DNA (tbn)",
    "D1T_tbn_drer": "D. rer. DNA (tbn)",
    "D1T_tbn_hsap": "GRCh38 (tbn)",
    "D1T_tbx_ecoli": "MG1655 (tbx)",
    "D1T_tbx_dmel": "D. mel. DNA (tbx)",
    "D1T_tbx_drer": "D. rer. DNA (tbx)",
}
# Dev standard scaling panel db_size (megablast, 210 contigs): (case, inputs_ext key, toolmt key or None for the
# bench-v020-ext 16-thread runs, cache, named-DB case it anchors in named_dbs.tsv).
DB_SIZE_SCALING_CASES: list[tuple[str, str, str | None, str, str]] = [
    ("m3_abr", "m3_abr", None, "warm", "D1N_abr"),
    ("m3_16s", "m3_16s", None, "warm", "D1N_16s"),
    ("m3_rpr", "m3_rpr", None, "warm", "D1N_rpr_warm"),
    ("m3_rprc", "m3_rpr", "M3_rprc", "cold", "D1N_rpr_cold"),
    ("m3_cnt", "m3_cnt", "M3_cnt", "warm", "D1N_cnt_warm"),
    ("m3_cntc", "m3_cnt", "M3_cntc", "cold", "D1N_cnt_cold"),
]
QUERY_VOLUME_SERIES: dict[str, str] = {
    "D2_mb": "megablast: short reads vs 16S rRNA",
    "D2_bp": "blastp: human proteins vs Swiss-Prot",
}
# Nested subset family -> (display label, MANIFEST asset of the full DB = the 1/1 point).
SUBSET_FAMILIES: dict[str, tuple[str, str]] = {
    "rpr": ("ref_prok", "db_ref_prok_rep_genomes"),
    "ur50": ("UniRef50", "db_uniref50"),
}
SCOP_TOOL_ORDER = ("NCBI BLAST+", "LOSAT", "DIAMOND", "MMseqs2")
# Every Spec v2.2 table this script can write; a build removes the ones it does not write from --out (stale tables).
V22_TABLE_NAMES = (
    "search_cases", "identity_sweep", "db_subsets", "named_dbs", "query_volume", "thread_scaling", "whole_tool",
    "scop_auc1", "memory_limit", "whole_tool_memory_limit",
)
SCOP_SHA256 = "85ec793791a78c0d6ffc2dbfcfbbed46962f1c37b540be1e2588d52f2fd2b820"

TIER1_COLUMNS = (
    "suite", "case", "program", "form", "threads", "mt_mode", "cache", "round", "arm", "wall_s",
    "maxrss_kb", "rss_anon_kb", "rss_file_kb", "rc", "rows", "sha16", "note",
)
TIER1_V22_COLUMNS = ("mode", "tree_rss_peak_kb", "query_len_class", "query_seqs", "db_bytes", "db_residues", "lineage")
TIER1_VALUE_FIELDS = ("wall_s", "maxrss_kb", "rss_anon_kb", "rss_file_kb", "tree_rss_peak_kb", "rows")
SUITE_E_COLUMNS = (
    "case", "tool", "dataset_kind", "program_primary", "threads", "round", "arm", "tool_wall_s",
    "tree_rss_peak_kb", "tree_anon_peak_kb", "tree_file_peak_kb", "blast_calls", "blast_search_calls", "blast_sum_s",
    "blast_union_s", "blast_peak_rss_kb", "peak_in_blast", "rc", "output_files", "output_sha16", "masked_fields", "note",
)
SUITE_E_VALUE_FIELDS = (
    "tool_wall_s", "blast_union_s", "blast_sum_s", "tree_rss_peak_kb", "tree_anon_peak_kb", "tree_file_peak_kb",
    "blast_peak_rss_kb", "blast_calls", "blast_search_calls", "output_files",
)

VIEW_FIELDS = [
    "threads", "cache", "ncbi_status", "losat_status", "ncbi_wall_s", "losat_wall_s", "ncbi_rss_mib", "losat_rss_mib",
    "ncbi_anon_mib", "losat_anon_mib", "same_output", "speedup", "mem_share_pct", "source", "build",
]
SEARCH_CASE_FIELDS = [
    "case", "suite", "mode", "mode_group", "program", "form", "threads", "mt_mode", "cache", "db_name",
    "query_len_class", "query_seqs", "db_bytes", "db_residues", "hit_density", "lineage", "meta_source",
    "ncbi_status", "losat_status", "ncbi_rounds", "losat_rounds", "ncbi_wall_s", "losat_wall_s",
    "ncbi_rss_mib", "losat_rss_mib", "ncbi_anon_mib", "losat_anon_mib", "ncbi_file_mib", "losat_file_mib",
    "ncbi_tree_rss_mib", "losat_tree_rss_mib", "ncbi_out_rows", "losat_out_rows", "ncbi_sha16", "losat_sha16",
    "same_output", "speedup",
    "mem_share_pct", "suite_a_rep", "dist_eligible", "dist_note", "source", "build", "note",
]
IDENTITY_SWEEP_FIELDS = ["mode", "case", "identity_pct", "query_seqs", "db_name", "db_bytes", *VIEW_FIELDS]
DB_SUBSET_FIELDS = [
    "family", "family_label", "mode", "case", "frac_label", "frac", "frac_display", "seqs", "residues", "disk_bytes",
    *VIEW_FIELDS,
]
NAMED_DB_FIELDS = ["case", "label", "mode", "db_name", "db_bytes", "anchor", *VIEW_FIELDS]
QUERY_VOLUME_FIELDS = ["series", "series_label", "mode", "case", "n_queries", "db_name", "db_bytes", *VIEW_FIELDS]
THREAD_SCALING_FIELDS = [
    "series_id", "series_source", "run_set", "mode", "case", "series_complete", "preferred_series", *VIEW_FIELDS,
]
WHOLE_TOOL_FIELDS = [
    "case", "tool", "dataset_kind", "program", "threads", "rounds", "ncbi_status", "losat_status",
    "ncbi_rounds", "losat_rounds", "ncbi_tool_wall_s", "losat_tool_wall_s", "whole_tool_speedup",
    "ncbi_blast_union_s", "losat_blast_union_s", "blast_only_speedup", "ncbi_blast_sum_s", "losat_blast_sum_s",
    "blast_share_ncbi", "blast_share_losat", "blast_calls_ncbi", "blast_search_calls_ncbi", "ncbi_blast_s_per_call",
    "passes_1s_blast_rule", "ncbi_tree_rss_mib", "losat_tree_rss_mib", "mem_share_pct", "ncbi_tree_anon_mib",
    "losat_tree_anon_mib", "ncbi_tree_file_mib", "losat_tree_file_mib", "ncbi_blast_peak_rss_mib",
    "losat_blast_peak_rss_mib", "peak_in_blast_ncbi", "peak_in_blast_losat", "final_output_same",
    "ncbi_output_files", "losat_output_files", "masked_fields", "source", "build", "note",
]
SCOP_FIELDS = [
    "tool", "version", "mode", "setting_label", "query_set", "n_queries", "threads", "auc1", "wall_s", "s_per_query",
    "speedup_vs_blastp", "maxrss_mib", "anon_mib", "losat_eq_ncbi", "same_output_as_ncbi", "ncbi_pair_mode",
    "baseline", "build_sha", "from_query_set", "from_n_queries", "from_auc1", "from_s_per_query",
    "from_speedup_vs_blastp", "source", "build",
]

_TIMEOUT_NOTE_RE = re.compile(r"timeout_(\d+)s")
_CAP_NOTE_RE = re.compile(r"did_not_finish_under_(\d+)GiB")
_ABS_PATH_RE = re.compile(r"/[^\s'\"|,;:()]+")


def classify_status(rc: int, note: str, wall_s: float | None) -> str:
    """Status of one run. A memory-cap hit is known only from the runner's note did_not_finish_under_<N>GiB; rc 137
    without it (external SIGKILL, kernel OOM killer) is fail_137. rc 143 (SIGTERM) without a cap or timeout note is a
    run stopped by hand after wall_s seconds, rounded: stopped_<N>s (MAN DECISIONS 55). The Suite E runner's note
    fail_nooutput (rc -2: exit 0, but none of the compared output files) is no_output."""
    if rc == 0:
        return "ok"
    m = _CAP_NOTE_RE.search(note)
    if m:
        return f"cap_{m.group(1)}g"
    m = _TIMEOUT_NOTE_RE.search(note)
    if m:
        return f"timeout_{m.group(1)}s"
    if rc == 124:
        return "timeout"
    if rc == 143 and wall_s is not None:
        return f"stopped_{round(wall_s)}s"
    if note == "fail_nooutput":
        return "no_output"
    return f"fail_{rc}"


def _fmt(val: float | None, dp: int) -> str:
    return "" if val is None else f"{val:.{dp}f}"


def _mib(kib: float | None) -> float | None:
    return None if kib is None else kib / 1024.0


def _ratio(num: float | None, den: float | None) -> float | None:
    return None if num is None or den is None or den <= 0 else num / den


def _int_field(row: dict[str, str], key: str, ctx: str) -> int:
    raw = (row.get(key) or "").strip()
    try:
        return int(raw)
    except ValueError:
        sys.exit(f"invalid integer {key}={raw!r} in {ctx}")


def _float_or_none(raw: str | None, key: str, ctx: str) -> float | None:
    raw = (raw or "").strip()
    if raw in ("", "-"):
        return None
    try:
        return float(raw)
    except ValueError:
        sys.exit(f"invalid number {key}={raw!r} in {ctx}")


def short_note(note: str, limit: int = 160) -> str:
    text = _ABS_PATH_RE.sub(lambda m: m.group(0).rstrip("/").rsplit("/", 1)[-1], note)
    text = " ".join(text.replace("\"", "'").split())
    return text if len(text) <= limit else text[: limit - 3] + "..."


def parse_label_path(spec: str, opt: str) -> tuple[str, Path]:
    label, sep, path = spec.partition("=")
    if not sep or not label.strip() or not path.strip():
        sys.exit(f"{opt} expects LABEL=PATH, got {spec!r}")
    p = Path(path.strip())
    if not p.is_file():
        sys.exit(f"missing completed input file: {p}")
    return label.strip(), p


def read_checked_tsv(path: Path, required: tuple[str, ...]) -> list[dict[str, str]]:
    rows = read_tsv(path)
    if not rows:
        sys.exit(f"no rows in {path}")
    missing = [c for c in required if c not in rows[0]]
    if missing:
        sys.exit(f"missing column(s) {missing} in {path}")
    for r in rows:
        if None in r:
            sys.exit(f"malformed row in {path}: {r}")
    return rows


def aggregate_arm(rows: list[dict[str, str]], fields: tuple[str, ...], ctx: str) -> dict[str, object]:
    """One arm of one case: warm-up (round 0) ignored; ok only if every counted round has rc 0; medians of the ok
    rounds, else of the failing rounds whose status is the reported one (the first failing round's)."""
    counted = sorted((r for r in rows if _int_field(r, "round", ctx) != 0), key=lambda r: _int_field(r, "round", ctx))
    if not counted:
        sys.exit(f"only warm-up rows for {ctx}")
    wall_col = "tool_wall_s" if "tool_wall_s" in counted[0] else "wall_s"  # Suite E rows; every other suite
    failing = [(r, classify_status(_int_field(r, "rc", ctx), r.get("note") or "",
                                   _float_or_none(r.get(wall_col), wall_col, ctx)))
               for r in counted if _int_field(r, "rc", ctx) != 0]
    if failing:
        status = failing[0][1]
        used = [r for r, st in failing if st == status]
    else:
        status, used = "ok", counted
    values: dict[str, float | None] = {}
    for f in fields:
        nums = [v for v in (_float_or_none(r.get(f), f, ctx) for r in used) if v is not None]
        values[f] = statistics.median(nums) if nums else None
    return {"status": status, "rounds": len(counted), "values": values, "rows": used}


def load_manifest(path: Path) -> dict[str, dict[str, str]]:
    rows = read_checked_tsv(path, ("asset_id", "role", "sequences", "residues", "disk_bytes"))
    out: dict[str, dict[str, str]] = {}
    for r in rows:
        aid = r["asset_id"].strip()
        if aid in out:
            sys.exit(f"duplicate asset_id {aid!r} in {path}")
        out[aid] = r
    return out


def _manifest_int(manifest: dict[str, dict[str, str]], aid: str, key: str) -> int:
    if aid not in manifest:
        sys.exit(f"MANIFEST has no asset {aid!r}")
    raw = (manifest[aid].get(key) or "").strip()
    try:
        return int(raw)
    except ValueError:
        sys.exit(f"MANIFEST asset {aid!r} has no integer {key}: {raw!r}")


def _manifest_db_by_bytes(manifest: dict[str, dict[str, str]]) -> dict[int, str]:
    seen: dict[int, list[str]] = defaultdict(list)
    for aid, r in manifest.items():
        if r["role"] in ("db", "subject", "query_subject"):
            raw = (r.get("disk_bytes") or "").strip()
            if raw.isdigit():
                seen[int(raw)].append(aid)
    return {b: ids[0] for b, ids in seen.items() if len(ids) == 1}


def case_meta(case: str) -> tuple[str, str, str, str, str] | None:
    if case in CASE_META:
        return CASE_META[case]
    if case.startswith("D3_"):
        return CASE_META.get("A_" + case[3:])
    return None


def v20_inputs_changed(case: str) -> bool:
    return case in V20_INPUTS_CHANGED or (case.startswith("D3_") and "A_" + case[3:] in V20_INPUTS_CHANGED)


Tier1Keyed = dict[tuple[str, int, int, str], tuple[str, Path, list[dict[str, str]]]]


def _tier1_key(r: dict[str, str], ctx: str) -> tuple[str, int, int, str]:
    return (r["case"].strip(), _int_field(r, "threads", ctx), _int_field(r, "mt_mode", ctx), r["cache"].strip())


def resolve_retries(
    rows: list[dict[str, str]], key_of: Callable[[dict[str, str], str], tuple[object, ...]], path: Path, what: str,
) -> list[dict[str, str]]:
    """One row per (case, arm, round) key of one TSV. The runners' --resume measures a failed row again and appends
    the new row, so a later row replaces an earlier row whose rc is not 0 (the kept row counts the rows it replaced in
    `_retries`); a row for a key whose earlier row has rc 0 exits."""
    out: dict[tuple[object, ...], dict[str, str]] = {}
    for r in rows:
        ctx = f"{path} case {r['case']}"
        k = key_of(r, ctx)
        prev = out.get(k)
        if prev is not None:
            if _int_field(prev, "rc", ctx) == 0:
                sys.exit(f"duplicate {what} row {k} in {path}: an earlier row for it has rc 0")
            r["_retries"] = str(int(prev.get("_retries", "0")) + 1)
        out[k] = r
    return list(out.values())


def retry_notes(rows: list[dict[str, str]]) -> list[str]:
    """Note tokens retried_<arm>_r<round>_x<n> for counted rows (round != 0, like the rest of the note) that replaced
    n failed rows of their key (resolve_retries)."""
    return sorted(f"retried_{r['arm'].strip()}_r{r['round'].strip()}_x{r['_retries']}" for r in rows
                  if r.get("_retries") and int(r["round"]) != 0)


def claim_tier1_keys(
    rows: list[dict[str, str]], path: Path, owners: dict[tuple[object, ...], tuple[Path, set[frozenset[tuple[str, str]]]]],
) -> list[str]:
    """--tier1-only: the first file with a row of a (suite, case key) gives that key's rows. A later file (rows = its raw
    rows, as read) may repeat the key only with rows identical to rows of that file (a job's TSV beside the lane TSV its
    rows were copied into); returns every other row, named. Rows are never pooled across files."""
    mine: dict[tuple[object, ...], set[frozenset[tuple[str, str]]]] = defaultdict(set)
    other: list[str] = []
    for r in rows:
        key = (r["suite"].strip(), *_tier1_key(r, f"{path} case {r['case']}"))
        raw = frozenset(r.items())
        if key not in owners:
            mine[key].add(raw)
        elif raw not in owners[key][1]:
            other.append(f"{path} {' '.join(f'{c}={r[c]}' for c in _BUILD_ROW_COLUMNS['tier1'])}: not a row of "
                         f"{owners[key][0]}, which has this case's rows")
    owners.update({k: (path, raws) for k, raws in mine.items()})
    return other


def load_tier1(
    specs: list[tuple[str, Path]], core: bool = False,
) -> tuple[Tier1Keyed, dict[str, int], dict[str, Tier1Keyed]]:
    """Tier 1 rows (Spec v2.0 and v2.2 runner format) keyed (case, threads, mt_mode, cache); earlier files win,
    and with core a later file that has other rows for a key exits (claim_tier1_keys).

    Returns the search rows (suites TIER1_SEARCH_SUITES), the number of skipped rows per suite of CORE_SUITE_ARMS
    (all 0 with core), and per side suite (heuristic suites F2 / F4; with core also Suites C, G1, G2) its rows keyed
    the same way. F2/F4 rows whose note starts with idx_check_failed (an MMseqs2 run whose log contradicts its index
    mode, measured again on --resume) are dropped before the duplicate check; within one file a later row for a
    (case key, arm, round) replaces an earlier failed row (resolve_retries).
    Exits when a search case's ok NCBI arm has a different output hash in a v2.0 file than in a v2.2 file at the same
    key (its inputs changed between the runner versions; such cases belong in V20_INPUTS_CHANGED). The LOSAT arm is
    not compared: its output may change between LOSAT builds, while NCBI is pinned at NCBI_VERSION."""
    keyed: Tier1Keyed = {}
    side_arms = SIDE_SUITE_ARMS if core else HEURISTIC_SUITE_ARMS
    heur: dict[str, Tier1Keyed] = {s: {} for s in side_arms}
    skipped = {s: 0 for s in CORE_SUITE_ARMS}
    # (case key, arm) -> runner format -> sha16 of the ok counted rounds in files of that format
    ok_shas: dict[tuple[tuple[str, int, int, str], str], dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    owners: dict[tuple[object, ...], tuple[Path, set[frozenset[tuple[str, str]]]]] = {}
    other_rows: list[str] = []
    for label, path in specs:
        rows = read_checked_tsv(path, TIER1_COLUMNS)
        if core:
            other_rows += claim_tier1_keys(rows, path, owners)
        is_v22 = "mode" in rows[0]
        if is_v22:
            missing = [c for c in TIER1_V22_COLUMNS if c not in rows[0]]
            if missing:
                sys.exit(f"missing v2.2 column(s) {missing} in {path}")
        fmt = "v22" if is_v22 else "v20"
        groups: dict[tuple[str, int, int, str], list[dict[str, str]]] = defaultdict(list)
        hgroups: dict[str, dict[tuple[str, int, int, str], list[dict[str, str]]]] = {s: defaultdict(list) for s in heur}
        kept: list[dict[str, str]] = []
        for r in rows:
            suite = r["suite"].strip()
            ctx = f"{path} case {r['case']}"
            if suite in heur:
                if (r.get("note") or "").startswith("idx_check_failed"):
                    continue
                accepted = side_arms[suite]
            elif suite in skipped:
                skipped[suite] += 1
                continue
            elif r["form"].strip() == "utility":
                sys.exit(f"utility row of suite {suite!r} in {ctx}")
            elif suite in SUITE_RANK:
                accepted = ARMS
            else:
                sys.exit(f"suite {suite!r} in {ctx} feeds no snapshot table (search suites: {', '.join(TIER1_SEARCH_SUITES)}; "
                         f"other suites: {', '.join(SIDE_SUITE_ARMS)})")
            if r["arm"].strip() not in accepted:
                sys.exit(f"unknown arm {r['arm'].strip()!r} for {suite} in {ctx}")
            kept.append(r)
        for r in resolve_retries(kept, lambda r, c: (*_tier1_key(r, c), r["arm"].strip(), _int_field(r, "round", c)),
                                 path, "Tier 1"):
            suite = r["suite"].strip()
            ctx = f"{path} case {r['case']}"
            key = _tier1_key(r, ctx)
            if suite in heur:
                hgroups[suite][key].append(r)
                continue
            groups[key].append(r)
            if (r["arm"].strip() == "ncbi" and _int_field(r, "round", ctx) != 0 and _int_field(r, "rc", ctx) == 0
                    and hashed_sha16(r)):
                ok_shas[(key, "ncbi")][fmt].add(hashed_sha16(r))
        for key, grp in groups.items():
            if key not in keyed:
                keyed[key] = (label, path, grp)
        for suite, sg in hgroups.items():
            for key, grp in sg.items():
                heur[suite].setdefault(key, (label, path, grp))
    if other_rows:
        sys.exit("--tier1-only: a case's rows (one threads, mt_mode, cache) must come from one --tier1 file:\n  "
                 + "\n  ".join(other_rows))
    for (key, arm), by_fmt in sorted(ok_shas.items()):
        if len(by_fmt) == 2 and by_fmt["v20"] != by_fmt["v22"] and not v20_inputs_changed(key[0]):
            sys.exit(f"{key} {arm}: ok output sha16 {sorted(by_fmt['v20'])} in v2.0 rows but {sorted(by_fmt['v22'])} in "
                     f"v2.2 rows; the case's inputs changed (add it to V20_INPUTS_CHANGED with the decision that changed it)")
    return keyed, skipped, heur


def hashed_sha16(row: dict[str, str]) -> str:
    """sha16 of a run's output; the runner writes 0 when it hashed nothing (handled like a missing hash)."""
    sha = row_sha16(row)
    return "" if sha == "0" else sha


def arm_sha16(agg: dict[str, object], ctx: str) -> str:
    """The one output hash of an ok arm's counted rounds (exits when it is missing, unhashed or differs)."""
    return require_single_sha16([hashed_sha16(r) for r in agg["rows"]], f"{ctx} (sha16 0 = output not hashed)")


def build_search_cases(tier1: Tier1Keyed, manifest: dict[str, dict[str, str]]) -> list[dict[str, object]]:
    db_by_bytes = _manifest_db_by_bytes(manifest)
    out: list[dict[str, object]] = []
    for key, (label, path, rows) in tier1.items():
        case, threads, mt_mode, cache = key
        ctx = f"{path} {key}"
        first = rows[0]
        for col in ("suite", "program", "form"):
            if len({r[col].strip() for r in rows}) != 1:
                sys.exit(f"{col} differs across rows of {ctx}")
        cm = case_meta(case)
        if "mode" in first:
            for col in ("mode", "query_len_class", "query_seqs", "db_bytes", "db_residues", "lineage"):
                if len({r[col].strip() for r in rows}) != 1:
                    sys.exit(f"{col} differs across rows of {ctx}")
            mode = first["mode"].strip()
            qlen, lineage = first["query_len_class"].strip(), first["lineage"].strip()
            qseqs = _int_field(first, "query_seqs", ctx)
            db_bytes = _int_field(first, "db_bytes", ctx)
            db_res = _int_field(first, "db_residues", ctx)
            db_name = db_by_bytes.get(db_bytes, "")
            meta_source = "row"
            if cm is not None and first["form"].strip() == "db":
                exp = (cm[0], _manifest_int(manifest, cm[1], "sequences"), _manifest_int(manifest, cm[2], "disk_bytes"))
                if (mode, qseqs, db_bytes) != exp:
                    sys.exit(f"{ctx}: (mode, query_seqs, db_bytes) {(mode, qseqs, db_bytes)} != catalog/MANIFEST {exp}")
        elif cm is None:
            sys.exit(f"{ctx}: v2.0-format row of a case without catalog metadata (add it to CASE_META)")
        elif v20_inputs_changed(case):
            mode, qlen, lineage, qseqs, db_bytes, db_res, db_name = cm[0], "", "", None, None, None, ""
            meta_source = "none_v20_inputs"
        else:
            mode, qlen, lineage = cm[0], cm[3], cm[4]
            qseqs = _manifest_int(manifest, cm[1], "sequences")
            db_bytes = _manifest_int(manifest, cm[2], "disk_bytes")
            db_res = _manifest_int(manifest, cm[2], "residues")
            db_name = cm[2]
            meta_source = "case_meta"
        if mode not in V22_MODE_GROUP:
            sys.exit(f"{ctx}: unknown mode {mode!r}")
        arms = {a: aggregate_arm([r for r in rows if r["arm"].strip() == a], TIER1_VALUE_FIELDS, f"{ctx} {a}")
                for a in ARMS if any(r["arm"].strip() == a for r in rows)}
        rec: dict[str, object] = {
            "case": case, "suite": first["suite"].strip(), "mode": mode, "mode_group": V22_MODE_GROUP[mode],
            "program": first["program"].strip(), "form": first["form"].strip(), "threads": threads,
            "mt_mode": mt_mode, "cache": cache, "db_name": db_name, "query_len_class": qlen,
            "query_seqs": "" if qseqs is None else qseqs, "db_bytes": "" if db_bytes is None else db_bytes,
            "db_residues": "" if db_res is None else db_res, "lineage": lineage, "meta_source": meta_source,
        }
        vals: dict[str, dict[str, float | None]] = {}
        for a in ARMS:
            agg = arms.get(a)
            v = agg["values"] if agg else {f: None for f in TIER1_VALUE_FIELDS}
            vals[a] = v
            rec[f"{a}_status"] = agg["status"] if agg else "not_run"
            rec[f"{a}_rounds"] = agg["rounds"] if agg else ""
            rec[f"{a}_wall_s"] = _fmt(v["wall_s"], 5)
            rec[f"{a}_rss_mib"] = _fmt(_mib(v["maxrss_kb"]), 4)
            rec[f"{a}_anon_mib"] = _fmt(_mib(v["rss_anon_kb"]), 4)
            rec[f"{a}_file_mib"] = _fmt(_mib(v["rss_file_kb"]), 4)
            rec[f"{a}_tree_rss_mib"] = _fmt(_mib(v["tree_rss_peak_kb"]), 4)
            rec[f"{a}_out_rows"] = "" if v["rows"] is None else _fmt(v["rows"], 0 if float(v["rows"]).is_integer() else 1)
            rec[f"{a}_sha16"] = arm_sha16(agg, f"{ctx} {a}") if agg and agg["status"] == "ok" else ""
        both_ok = all(rec[f"{a}_status"] == "ok" for a in ARMS)
        rec["same_output"] = ("yes" if rec["ncbi_sha16"] == rec["losat_sha16"] else "no") if both_ok else ""
        rec["speedup"] = _fmt(_ratio(vals["ncbi"]["wall_s"], vals["losat"]["wall_s"]), 4) if both_ok else ""
        share = _ratio(vals["losat"]["maxrss_kb"], vals["ncbi"]["maxrss_kb"])
        rec["mem_share_pct"] = _fmt(None if share is None else 100.0 * share, 4) if both_ok else ""
        dens_arm = next((a for a in ("losat", "ncbi") if rec[f"{a}_status"] == "ok"), None)
        dens = _ratio(vals[dens_arm]["rows"], float(qseqs)) if dens_arm and qseqs else None
        rec["hit_density"] = _fmt(dens, 4)
        rec["suite_a_rep"] = "yes" if case == V22_SUITE_A_CASE[mode] else "no"
        rec["source"], rec["build"] = path.stem, label
        counted = [r for r in rows if _int_field(r, "round", ctx) != 0]
        rec["note"] = ";".join([*sorted({short_note(r.get("note") or "") for r in counted if (r.get("note") or "").strip()}),
                                *retry_notes(rows)])
        out.append(rec)
    _mark_dist_eligible(out)
    order = {m: i for i, m in enumerate(V22_MODE_ORDER)}
    out.sort(key=lambda r: (order[str(r["mode"])], str(r["case"]), int(r["threads"]), int(r["mt_mode"]), str(r["cache"])))
    return out


def _experiment_id(r: dict[str, object]) -> tuple[object, ...]:
    return (r["mode"], r["form"], r["query_seqs"], r["db_bytes"], int(r["threads"]), r["ncbi_sha16"], r["losat_sha16"])


def _mark_dist_eligible(rows: list[dict[str, object]]) -> None:
    """Fig 1: per case, the warm mt_mode 0 row with both arms ok whose threads are closest to 16, but no -subject row with
    more than one thread (AGENTS.md: BLAST+ runs those on one thread, so its time is no multithreaded one); then one row per
    experiment (cases that ran the same mode, form, query, DB and threads with the same outputs): the Suite A
    representative, else the first case in suite order; the others get dist_note same_experiment_as_<case>."""
    best: dict[str, dict[str, object]] = {}
    for r in rows:
        if r["cache"] != "warm":
            note = "cold_cache"
        elif r["mt_mode"] != 0:
            note = "mt_mode_1"
        elif r["form"] == "subject" and int(r["threads"]) > 1:
            note = "subject_one_thread"
        elif r["suite"] in DIST_EXCLUDED_SUITES:
            note = "suite_excluded"
        elif r["meta_source"] == "none_v20_inputs":
            note = "v20_inputs_changed"
        elif r["ncbi_status"] != "ok" or r["losat_status"] != "ok":
            note = "arm_not_ok"
        else:
            note = ""
            prev = best.get(str(r["case"]))
            rank = (abs(int(r["threads"]) - 16), int(r["threads"]))
            if prev is None or rank < (abs(int(prev["threads"]) - 16), int(prev["threads"])):
                best[str(r["case"])] = r
        r["dist_note"] = note
    for r in rows:
        if r["dist_note"] == "" and best.get(str(r["case"])) is not r:
            r["dist_note"] = "not_closest_to_16t"
    same: dict[tuple[object, ...], list[dict[str, object]]] = defaultdict(list)
    for r in rows:
        if r["dist_note"] == "":
            same[_experiment_id(r)].append(r)
    for grp in same.values():
        keep = min(grp, key=lambda r: (r["suite_a_rep"] != "yes", SUITE_RANK[str(r["suite"])], str(r["case"])))
        for r in grp:
            if r is not keep:
                r["dist_note"] = f"same_experiment_as_{keep['case']}"
    for r in rows:
        r["dist_eligible"] = "yes" if r["dist_note"] == "" else "no"


def _view(rec: dict[str, object], **head: object) -> dict[str, object]:
    return {**head, **{f: rec[f] for f in VIEW_FIELDS}}


def build_identity_sweep(cases: list[dict[str, object]]) -> list[dict[str, object]]:
    out = []
    for r in cases:
        m = re.fullmatch(r"D5_(mb|dc|bn)_id(\d+)", str(r["case"]))
        if m:
            out.append(_view(r, mode=r["mode"], case=r["case"], identity_pct=int(m.group(2)),
                             query_seqs=r["query_seqs"], db_name=r["db_name"], db_bytes=r["db_bytes"]))
    order = {mo: i for i, mo in enumerate(V22_MODE_ORDER)}
    out.sort(key=lambda v: (order[str(v["mode"])], int(v["identity_pct"]), int(v["threads"]), str(v["cache"])))
    return out


def load_subset_builds(paths: list[Path]) -> dict[tuple[str, str], dict[str, str]]:
    out: dict[tuple[str, str], dict[str, str]] = {}
    for p in paths:
        for r in read_checked_tsv(p, ("family", "frac", "seqs", "residues", "disk_bytes")):
            k = (r["family"].strip(), r["frac"].strip())
            if k in out:
                sys.exit(f"duplicate subset build {k} in {p}")
            out[k] = r
    return out


def build_db_subsets(
    cases: list[dict[str, object]], builds: dict[tuple[str, str], dict[str, str]], manifest: dict[str, dict[str, str]],
) -> list[dict[str, object]]:
    out = []
    for r in cases:
        case = str(r["case"])
        m = re.fullmatch(r"D1N_sub_(1_(\d+))", case) or re.fullmatch(r"D1P_sub_(?:bp|bx)_(1_(\d+))", case)
        if not m:
            continue
        family = "rpr" if case.startswith("D1N_") else "ur50"
        flabel, parent = SUBSET_FAMILIES[family]
        frac_lbl, den = m.group(1), int(m.group(2))
        if den == 1:
            seqs, res, disk = (_manifest_int(manifest, parent, k) for k in ("sequences", "residues", "disk_bytes"))
        else:
            b = builds.get((family, frac_lbl))
            if b is None:
                sys.exit(f"no subset build row for {family} {frac_lbl} (case {case})")
            seqs, res, disk = (_int_field(b, k, f"subset build {family} {frac_lbl}") for k in ("seqs", "residues", "disk_bytes"))
        if r["db_bytes"] != "" and (int(r["db_bytes"]) != disk or int(r["db_residues"]) != res):
            sys.exit(f"{case}: row db_bytes/db_residues {r['db_bytes']}/{r['db_residues']} != subset build {disk}/{res}")
        out.append(_view(r, family=family, family_label=flabel, mode=r["mode"], case=case, frac_label=frac_lbl,
                         frac=repr(1 / den) if den != 1 else "1", frac_display=f"1/{den}", seqs=seqs, residues=res,
                         disk_bytes=disk))
    _exit_on_duplicate_points(out, ("family", "mode", "frac_label", "cache"), "db_subsets")
    out.sort(key=lambda v: (str(v["family"]), str(v["mode"]), int(v["disk_bytes"]), int(v["threads"]), str(v["cache"])))
    return out


def build_named_dbs(cases: list[dict[str, object]], anchors: list[dict[str, object]]) -> list[dict[str, object]]:
    out = []
    for r in cases:
        if r["case"] in NAMED_DB_LABELS:
            out.append(_view(r, case=r["case"], label=NAMED_DB_LABELS[str(r["case"])], mode=r["mode"],
                             db_name=r["db_name"], db_bytes=r["db_bytes"], anchor="no"))
    for a in anchors:
        has_ok = any(
            v["case"] == a["case"] and v["cache"] == a["cache"] and int(v["threads"]) == int(a["threads"])
            and v["ncbi_status"] == "ok" and v["losat_status"] == "ok"
            for v in out
        )
        if not has_ok:
            out.append({"label": NAMED_DB_LABELS[str(a["case"])], "anchor": "yes", "db_name": "", **a})
    order = list(NAMED_DB_LABELS)
    out.sort(key=lambda v: (order.index(str(v["case"])), v["anchor"], int(v["threads"])))
    return out


def _exit_on_duplicate_points(rows: list[dict[str, object]], key: tuple[str, ...], table: str) -> None:
    """One point per key: the renderer joins a series over these keys only, so two thread counts (or two cases at one
    x value) would be drawn as one line."""
    seen: dict[tuple[object, ...], dict[str, object]] = {}
    for r in rows:
        k = tuple(r[f] for f in key)
        if k in seen:
            sys.exit(f"{table}: two points for {dict(zip(key, k))}: {seen[k]['case']} at {seen[k]['threads']} threads "
                     f"and {r['case']} at {r['threads']} threads")
        seen[k] = r


def build_query_volume(cases: list[dict[str, object]]) -> list[dict[str, object]]:
    """D2 rows; v2.0 rows of cases whose inputs changed later (meta_source none_v20_inputs) are left out."""
    out = []
    for r in cases:
        m = re.fullmatch(r"(D2_(?:mb|bp))_\w+", str(r["case"]))
        if m and r["meta_source"] != "none_v20_inputs":
            if r["query_seqs"] == "":
                sys.exit(f"{r['case']}: no query_seqs for the query-volume view")
            out.append(_view(r, series=m.group(1), series_label=QUERY_VOLUME_SERIES[m.group(1)], mode=r["mode"],
                             case=r["case"], n_queries=r["query_seqs"], db_name=r["db_name"], db_bytes=r["db_bytes"]))
    _exit_on_duplicate_points(out, ("series", "n_queries", "cache"), "query_volume")
    out.sort(key=lambda v: (str(v["series"]), int(v["n_queries"]), int(v["threads"]), str(v["cache"])))
    return out


def tier1_run_set(r: dict[str, object]) -> str:
    """Run set of a Tier 1 row: runner version (v2.2 rows carry their own metadata, meta_source row) and build label."""
    return f"{'tier1_v22' if r['meta_source'] == 'row' else 'tier1_v20'}@{r['build']}"


def build_thread_scaling(
    cases: list[dict[str, object]], grid: list[dict[str, object]], source_order: list[str],
) -> list[dict[str, object]]:
    """Thread series, each from one run set (one harness and one build), so that no step comes from mixing runs.

    tier1: per D3 case and run set, the D3 rows plus the rows of its Suite A case (a D3 row wins at equal threads);
    v2.0 rows of cases whose inputs changed are left out, and the points must share mode, query_seqs and db_bytes.
    standard_grid: the committed dev scaling runs per run set (`run_set` of the grid rows). A series is complete with
    both arms ok at every one of D3_THREADS; the first complete series per mode (tier1 before standard_grid; within
    tier1 the run set of the earliest --tier1 file) is preferred."""
    src_rank = {stem: i for i, stem in enumerate(source_order)}
    t1: list[tuple[tuple[object, ...], str, str, list[dict[str, object]]]] = []
    for d3 in sorted({str(r["case"]) for r in cases if str(r["case"]).startswith("D3_")}):
        family = (d3, "A_" + d3[3:])
        groups: dict[str, dict[int, dict[str, object]]] = defaultdict(dict)
        for r in cases:
            if (r["case"] not in family or r["cache"] != "warm" or r["mt_mode"] != 0
                    or r["meta_source"] == "none_v20_inputs"):
                continue
            pts = groups[tier1_run_set(r)]
            th = int(r["threads"])
            if th not in pts or r["case"] == d3:
                pts[th] = r
        for rs, pts in groups.items():
            rows = [pts[t] for t in sorted(pts)]
            ident = {(str(p["mode"]), str(p["query_seqs"]), str(p["db_bytes"])) for p in rows}
            if len(ident) != 1:
                sys.exit(f"thread series {d3} ({rs}): points differ in (mode, query_seqs, db_bytes): {sorted(ident)}")
            mode = str(rows[0]["mode"])
            rank = (V22_MODE_ORDER.index(mode), d3, min(src_rank[str(p["source"])] for p in rows), rs)
            t1.append((rank, f"tier1:{d3}:{rs}", rs, rows))
    series: list[tuple[str, str, str, str, list[dict[str, object]]]] = [
        ("tier1", str(rows[0]["mode"]), sid, rs, rows) for _rank, sid, rs, rows in sorted(t1, key=lambda x: x[0])
    ]
    for mode in V22_MODE_ORDER:
        by_rs: dict[str, list[dict[str, object]]] = defaultdict(list)
        for x in grid:
            if x["mode"] == mode:
                by_rs[str(x["run_set"])].append(x)
        for rs, g in sorted(by_rs.items(), key=lambda kv: min(int(x["threads"]) for x in kv[1])):
            g.sort(key=lambda x: int(x["threads"]))
            series.append(("standard_grid", mode, f"standard_grid:{g[0]['case']}:{rs}", rs, g))
    out = []
    preferred: set[str] = set()
    for src, mode, sid, rs, pts in series:
        ok_threads = {int(p["threads"]) for p in pts if p["ncbi_status"] == "ok" and p["losat_status"] == "ok"}
        complete = all(t in ok_threads for t in D3_THREADS)
        pref = complete and mode not in preferred
        if pref:
            preferred.add(mode)
        for p in pts:
            out.append(_view(p, series_id=sid, series_source=src, run_set=rs, mode=mode, case=p["case"],
                             series_complete="yes" if complete else "no", preferred_series="yes" if pref else "no"))
    return out


def build_whole_tool(specs: list[tuple[str, Path]]) -> list[dict[str, object]]:
    by_case: dict[str, tuple[str, Path, list[dict[str, str]]]] = {}
    for label, path in specs:
        groups: dict[str, list[dict[str, str]]] = defaultdict(list)
        raw = read_checked_tsv(path, SUITE_E_COLUMNS)
        for r in raw:
            if r["arm"].strip() not in ARMS:
                sys.exit(f"unknown arm {r['arm'].strip()!r} in {path} case {r['case']}")
        for r in resolve_retries(raw, lambda r, c: (r["case"].strip(), r["arm"].strip(), _int_field(r, "round", c)),
                                 path, "Suite E"):
            ctx = f"{path} case {r['case']}"
            arm = r["arm"].strip()
            wall = _float_or_none(r["tool_wall_s"], "tool_wall_s", ctx)
            union = _float_or_none(r["blast_union_s"], "blast_union_s", ctx)
            if wall is not None and union is not None and union > wall:
                sys.exit(f"{ctx} {arm}: blast_union_s {union} > tool_wall_s {wall}")
            groups[r["case"].strip()].append(r)
        for case, grp in groups.items():
            by_case.setdefault(case, (label, path, grp))
    out = []
    for case, (label, path, rows) in by_case.items():
        ctx = f"{path} case {case}"
        first = rows[0]
        for col in ("tool", "dataset_kind", "program_primary", "threads", "masked_fields"):
            if len({r[col].strip() for r in rows}) != 1:
                sys.exit(f"{col} differs across rows of {ctx}")
        arms = {a: aggregate_arm([r for r in rows if r["arm"].strip() == a], SUITE_E_VALUE_FIELDS, f"{ctx} {a}")
                for a in ARMS if any(r["arm"].strip() == a for r in rows)}
        empty = {f: None for f in SUITE_E_VALUE_FIELDS}
        v = {a: (arms[a]["values"] if a in arms else empty) for a in ARMS}
        st = {a: (arms[a]["status"] if a in arms else "not_run") for a in ARMS}
        both_ok = st["ncbi"] == "ok" and st["losat"] == "ok"
        rec: dict[str, object] = {
            "case": case, "tool": first["tool"].strip(), "dataset_kind": first["dataset_kind"].strip(),
            "program": first["program_primary"].strip(), "threads": _int_field(first, "threads", ctx),
            "ncbi_status": st["ncbi"], "losat_status": st["losat"],
            "ncbi_rounds": arms["ncbi"]["rounds"] if "ncbi" in arms else "",
            "losat_rounds": arms["losat"]["rounds"] if "losat" in arms else "",
        }
        rec["rounds"] = min(int(rec[f"{a}_rounds"] or 0) for a in ARMS)
        for a in ARMS:
            rec[f"{a}_tool_wall_s"] = _fmt(v[a]["tool_wall_s"], 5)
            rec[f"{a}_blast_union_s"] = _fmt(v[a]["blast_union_s"], 5)
            rec[f"{a}_blast_sum_s"] = _fmt(v[a]["blast_sum_s"], 5)
            rec[f"blast_share_{a}"] = _fmt(_ratio(v[a]["blast_union_s"], v[a]["tool_wall_s"]), 4) if st[a] == "ok" else ""
            rec[f"{a}_tree_rss_mib"] = _fmt(_mib(v[a]["tree_rss_peak_kb"]), 4)
            rec[f"{a}_tree_anon_mib"] = _fmt(_mib(v[a]["tree_anon_peak_kb"]), 4)
            rec[f"{a}_tree_file_mib"] = _fmt(_mib(v[a]["tree_file_peak_kb"]), 4)
            rec[f"{a}_blast_peak_rss_mib"] = _fmt(_mib(v[a]["blast_peak_rss_kb"]), 4)
            rec[f"{a}_output_files"] = _fmt(v[a]["output_files"], 0)
            if a in arms:
                used = arms[a]["rows"]
                yes = sum(r["peak_in_blast"].strip() == "yes" for r in used)
                rec[f"peak_in_blast_{a}"] = "yes" if yes * 2 >= len(used) else "no"
            else:
                rec[f"peak_in_blast_{a}"] = ""
        rec["whole_tool_speedup"] = _fmt(_ratio(v["ncbi"]["tool_wall_s"], v["losat"]["tool_wall_s"]), 4) if both_ok else ""
        rec["blast_only_speedup"] = _fmt(_ratio(v["ncbi"]["blast_union_s"], v["losat"]["blast_union_s"]), 4) if both_ok else ""
        share = _ratio(v["losat"]["tree_rss_peak_kb"], v["ncbi"]["tree_rss_peak_kb"])
        rec["mem_share_pct"] = _fmt(None if share is None else 100.0 * share, 4) if both_ok else ""
        calls, scalls = v["ncbi"]["blast_calls"], v["ncbi"]["blast_search_calls"]
        rec["blast_calls_ncbi"] = "" if calls is None else int(round(calls))
        rec["blast_search_calls_ncbi"] = "" if scalls is None else int(round(scalls))
        if st["ncbi"] == "ok":
            spc = _ratio(v["ncbi"]["blast_sum_s"], None if scalls is None else float(int(round(scalls))))
            rec["ncbi_blast_s_per_call"] = _fmt(spc, 4)
            rec["passes_1s_blast_rule"] = "yes" if spc is not None and spc >= 1.0 else "no"
        else:
            rec["ncbi_blast_s_per_call"], rec["passes_1s_blast_rule"] = "", ""
        if both_ok:
            sets = [{r["output_sha16"].strip() for r in arms[a]["rows"]
                     if r["output_sha16"].strip() not in ("", "0") and _int_field(r, "output_files", ctx) > 0}
                    for a in ARMS]
            if not sets[0] and not sets[1]:
                rec["final_output_same"] = "not_hashed"
            else:
                rec["final_output_same"] = "yes" if len(sets[0]) == 1 and sets[0] == sets[1] else "no"
        else:
            rec["final_output_same"] = ""
        rec["masked_fields"] = first["masked_fields"].strip()
        rec["source"], rec["build"] = path.stem, label
        notes = []
        for a in ARMS:
            if st[a] not in ("ok", "not_run"):
                texts = sorted({short_note(r.get("note") or "") for r in arms[a]["rows"]} - {""})
                notes.append(f"{a}: " + (texts[0] if texts else st[a]))
        notes.extend(retry_notes(rows))
        rec["note"] = "; ".join(notes)
        out.append(rec)
    out.sort(key=lambda r: str(r["case"]))
    return out


def scop_setting_label(mode: str) -> str:
    s = mode.replace(" (paper: fast)", "").replace(" --max-seqs 12500", "").replace(" --max-seqs ", ", max-seqs ")
    return s[2:] if s.startswith("--") else s


def build_scop_auc1(path: Path, build_label: str | None = None) -> list[dict[str, object]]:
    """scop_auc1 rows; column `build` = the LOSAT rows' versions joined (default and pilot builds) or, under
    --tier1-only, build_label = the run set's --tier1 label (two builds of one version would look the same)."""
    rows = read_checked_tsv(path, (
        "tool", "version", "mode", "threads", "query_set", "n_queries", "round", "AUC1", "wall_s", "maxrss_kb",
        "rss_anon_kb", "losat_eq_ncbi", "build_sha", "timing", "s_per_query", "rc",
    ))
    cand = [
        r for r in rows
        if r["threads"].strip() == "32" and r["round"].strip() == "1" and r["AUC1"].strip()
        and "timed lease" in r["timing"] and "untimed" not in r["timing"]
    ]
    for r in cand:
        if r["tool"] not in SCOP_TOOL_ORDER:
            sys.exit(f"unknown SCOPe tool {r['tool']!r} in {path}")
    plotted: dict[tuple[str, str], dict[str, str]] = {}
    for r in cand:
        k = (r["tool"], r["mode"])
        n = _int_field(r, "n_queries", str(path))
        if k in plotted and _int_field(plotted[k], "n_queries", str(path)) == n:
            sys.exit(f"two SCOPe rows for {k} at n_queries {n} in {path}")
        if k not in plotted or n > _int_field(plotted[k], "n_queries", str(path)):
            plotted[k] = r
    s10k = {(r["tool"], r["mode"]): r for r in cand if r["query_set"] == "S10000"}
    base = s10k.get(("NCBI BLAST+", "blastp"))
    if base is None:
        sys.exit(f"no NCBI BLAST+ blastp S10000 32-thread timed row in {path}")

    def spq(r: dict[str, str]) -> float:
        val = float(r["wall_s"]) / _int_field(r, "n_queries", str(path))
        if abs(val - float(r["s_per_query"])) > 5e-7:
            sys.exit(f"s_per_query {r['s_per_query']} != wall_s/n_queries {val:.7f} for {r['tool']} {r['mode']}")
        return val

    used = [base, *plotted.values(), *(s10k[k] for k, r in plotted.items() if r["query_set"] != "S10000" and k in s10k)]
    for r in used:
        if _int_field(r, "rc", str(path)) != 0:
            sys.exit(f"SCOPe row {r['tool']} {r['mode']} {r['query_set']} has rc {r['rc']} in {path}")
    base_spq = spq(base)
    losat_builds = sorted({r["version"] for r in cand if r["tool"] == "LOSAT"})
    build = build_label if build_label is not None else ",".join(losat_builds)
    out = []
    for k in sorted(plotted, key=lambda k: SCOP_TOOL_ORDER.index(k[0])):
        r = plotted[k]
        th = r["threads"].strip()
        is_pair = r["tool"] in ("NCBI BLAST+", "LOSAT")
        rec: dict[str, object] = {
            "tool": r["tool"], "version": r["version"], "mode": r["mode"], "setting_label": scop_setting_label(r["mode"]),
            "query_set": r["query_set"], "n_queries": _int_field(r, "n_queries", str(path)), "threads": int(th),
            "auc1": f"{float(r['AUC1']):.6f}", "wall_s": f"{float(r['wall_s']):.4f}", "s_per_query": f"{spq(r):.7f}",
            "speedup_vs_blastp": f"{base_spq / spq(r):.4f}",
            "maxrss_mib": _fmt(_mib(_float_or_none(r["maxrss_kb"], "maxrss_kb", str(path))), 2),
            "anon_mib": _fmt(_mib(_float_or_none(r["rss_anon_kb"], "rss_anon_kb", str(path))), 2),
            "losat_eq_ncbi": r["losat_eq_ncbi"].strip() if r["tool"] == "LOSAT" else "",
            "same_output_as_ncbi": ("yes" if f"= NCBI t{th}" in r["losat_eq_ncbi"] else "no") if r["tool"] == "LOSAT" else "",
            "ncbi_pair_mode": r["mode"] if is_pair else "",
            "baseline": "yes" if r is base else "no",
            "build_sha": r["build_sha"].strip(),
        }
        tail = s10k.get(k) if r["query_set"] != "S10000" else None
        rec.update({
            "from_query_set": tail["query_set"] if tail else "",
            "from_n_queries": _int_field(tail, "n_queries", str(path)) if tail else "",
            "from_auc1": f"{float(tail['AUC1']):.6f}" if tail else "",
            "from_s_per_query": f"{spq(tail):.7f}" if tail else "",
            "from_speedup_vs_blastp": f"{base_spq / spq(tail):.4f}" if tail else "",
            "source": path.stem, "build": build,
        })
        if build_label is not None:  # the programs' runs can lie weeks apart: the README names the days
            rec["run_days"] = ",".join(sorted({d for x in (r, tail) if x is not None for d in _scop_days(x, rows, path)}))
        out.append(rec)
    return out


def _scop_days(r: dict[str, str], rows: list[dict[str, str]], path: Path) -> set[str]:
    """Days a SCOPe row ran on; a row joined from parts of the query set (started = joined) has its parts' days."""
    parts = [r]
    if r.get("started") == "joined":
        same = ("tool", "mode", "threads", "round")
        parts = [x for x in rows if re.fullmatch(re.escape(r["query_set"]) + r"c\d+", x["query_set"]) and all(x[k] == r[k] for k in same)]
    days = {x.get("started", "")[:10] for x in parts}
    if not days or not all(re.fullmatch(r"\d{4}-\d{2}-\d{2}", d) for d in days):
        sys.exit(f"SCOPe row {r['tool']} {r['mode']} {r['query_set']} has no start day ({sorted(days)}) in {path}")
    return days


# ---------------------------------------------------------------------------
# memory_limit.tsv (--memory-limit): searches under a hard memory limit. The runner (memlimit.py) runs each search in
# its own cgroup v2 scope (memory.max = the limit, swap 0; the database's pages dropped from the page cache first) and
# writes one JSON line per run to <round dir>/<job>.jsonl. Round 1 tries 16 threads, then fewer while a run is stopped;
# later rounds repeat the settings that finished in round 1.
# ---------------------------------------------------------------------------
# case -> (mode, program, MANIFEST database asset, label); the table (and Figure 7) follow this order
MEMORY_LIMIT_CASES: dict[str, tuple[str, str, str, str]] = {
    "mb_reads1e6_16S": ("megablast", "blastn", "db_16s_all", "megablast: 1M short reads vs 16S rRNA"),
    "mb_reads1e7_16S": ("megablast", "blastn", "db_16s_all", "megablast: 10M short reads vs 16S rRNA"),
    "mb_draft_rpr": ("megablast", "blastn", "db_ref_prok_rep_genomes", "megablast: 210 draft contigs vs ref_prok"),
    "mb_draft_core_nt": ("megablast", "blastn", "db_core_nt", "megablast: 210 draft contigs vs core_nt"),
    "tbn_p20_zebrafish": ("tblastn", "tblastn", "db_drer_dna", "tblastn: 20 human proteins vs zebrafish genome"),
    "tbn_p20_grch38": ("tblastn", "tblastn", "db_hsap_dna", "tblastn: 20 human proteins vs GRCh38"),
    "bpf_sp4_swissprot": ("blastp-fast", "blastp", "db_swissprot", "blastp-fast: 23,879 proteins vs Swiss-Prot"),
}
MEMORY_LIMIT_FIELDS = [
    "case", "case_label", "mode", "program", "db_name", "arm", "limit_gib", "status", "threads", "form", "wall_s",
    "n_runs", "failed_repeats", "cg_anon_mib", "rss_anon_mib", "peak_rss_mib", "cg_file_mib", "cg_pagetables_mib",
    "time_cap_s", "tried", "failed_repeat_runs", "same_output", "reference", "source", "build",
]
# "<case>/split<N>": the same search with the query file in N parts, searched one after the other (BLAST+'s usual way
# around a memory limit); a form of <case> at the same limit, not a case of its own.
_ML_SPLIT_RE = re.compile(r"(\w+)/split(\d+)")
_ML_RUN_KEYS = ("case", "arm", "threads", "limit_gib", "at", "rc", "wall_s", "timed_out", "oom_kill", "memory_max",
                "swap_max")
# record field -> column, medians over the chosen setting's finished runs. RssAnon and VmHWM are of the process the
# runner started, for a split query the bash loop: empty there (False); the cgroup's fields include the searches.
_ML_MEDIANS = (("cg_anon_mib", "cg_anon_mib", True), ("RssAnon_mib", "rss_anon_mib", False),
               ("VmHWM_mib", "peak_rss_mib", False), ("cg_file_mib", "cg_file_mib", True),
               ("cg_pagetables_mib", "cg_pagetables_mib", True))
ML_SEC_DP, ML_MIB_DP = 4, 2  # the runner writes 3 and 1 decimals; a median of two runs needs one more
MlRun = dict[str, object]


def parse_label_dir(spec: str, opt: str) -> tuple[str, Path]:
    label, sep, path = spec.partition("=")
    if not sep or not label.strip() or not path.strip():
        sys.exit(f"{opt} expects LABEL=DIR, got {spec!r}")
    d = Path(path.strip())
    if not any(d.glob("*.jsonl")):
        sys.exit(f"{opt}: no *.jsonl in {d}")
    return label.strip(), d


def _ml_key(r: MlRun) -> tuple[object, ...]:
    return r.get("case"), r.get("arm"), r.get("threads"), r.get("limit_gib")


def _ml_limit(lim: object) -> str:
    return "none" if lim is None else f"{float(lim):g}"


def _ml_result(r: MlRun, parts: int) -> str:
    """ok; killed: ended by the OOM killer, not at the time cap (rc -9, or 137 from the bash loop of a split query, which
    passes on its child's 128 + signal); timeout_<N>s: stopped at the time cap after N s; otherwise failed_rc<N>."""
    if r["rc"] == 0:
        return "ok"
    if r["timed_out"]:
        return f"timeout_{int(float(r['wall_s']))}s"
    if int(r["oom_kill"]) > 0 and r["rc"] == (137 if parts else -9):
        return "killed"
    return f"failed_rc{r['rc']}"


def load_memory_limit_rounds(specs: list[tuple[str, Path]]) -> tuple[str, list[list[MlRun]], list[Path]]:
    """--memory-limit LABEL=DIR, round 1 first: the runs of every DIR/*.jsonl with their job (the file's stem), base
    case, parts (0 = whole query), result and round. A line without rc (a harness error) is dropped when a later line of
    its file has the same run (the runner repeats it on restart). Stops on one that stays, two results of a run in one
    round, an unknown case or arm, and a limit the cgroup did not have. Returns the build label, runs per round, files."""
    labels = sorted({label for label, _d in specs})
    if len(labels) != 1:
        sys.exit(f"--memory-limit: one build per table, got labels {labels}")
    rounds: list[list[MlRun]] = []
    files: list[Path] = []
    for n, (_label, d) in enumerate(specs, 1):
        runs: dict[tuple[object, ...], MlRun] = {}
        for p in sorted(d.glob("*.jsonl")):
            files.append(p)
            try:
                lines = [json.loads(x) for x in p.read_text(encoding="utf-8").splitlines() if x.strip()]
            except ValueError as exc:
                sys.exit(f"{p}: not JSON lines: {exc}")
            for i, r in enumerate(lines, 1):
                ctx = f"{p}:{i}"
                if "rc" not in r:
                    if any("rc" in x and _ml_key(x) == _ml_key(r) for x in lines[i:]):
                        continue
                    sys.exit(f"{ctx}: run without a result: {short_note(str(r.get('harness_error', r)))}")
                if miss := [k for k in _ML_RUN_KEYS if k not in r] + (["sha256"] if r["rc"] == 0 and "sha256" not in r else []):
                    sys.exit(f"{ctx}: missing {', '.join(miss)}")
                m = _ML_SPLIT_RE.fullmatch(str(r["case"]))
                base, parts = (m.group(1), int(m.group(2))) if m else (str(r["case"]), 0)
                if base not in MEMORY_LIMIT_CASES or r["arm"] not in ARMS:
                    sys.exit(f"{ctx}: unknown case {r['case']!r} or arm {r['arm']!r} (MEMORY_LIMIT_CASES, ARMS)")
                lim = r["limit_gib"]
                if (r["memory_max"], r["swap_max"]) != ("max" if lim is None else str(int(float(lim) * (1 << 30))), "0"):
                    sys.exit(f"{ctx}: limit {lim} GiB, but the cgroup had memory.max {r['memory_max']}, swap {r['swap_max']}")
                if _ml_key(r) in runs:
                    sys.exit(f"{ctx}: second result of {_ml_key(r)} in round {n} ({d})")
                runs[_ml_key(r)] = {**r, "job": p.stem, "base": base, "parts": parts, "result": _ml_result(r, parts),
                                    "round": n}
        rounds.append(list(runs.values()))
    return labels[0], rounds, files


def _ml_tokens(items: list[tuple[int, int, str]]) -> str:
    """(parts, threads, text) in order -> '16:killed 8:ok; 10 parts 16:ok' (the whole query first)."""
    return "; ".join(("" if p == 0 else f"{p} parts ") + " ".join(f"{t}:{s}" for q, t, s in items if q == p)
                     for p in sorted({p for p, _t, _s in items}))


def _ml_reference(runs: list[MlRun], case: str) -> tuple[str, str]:
    """The output a case's runs are compared with, and its name: BLAST+ without a limit; without such a run, BLAST+
    under a limit, then LOSAT without a limit (whole query, every round). Those runs must all have one output."""
    ok = [r for r in runs if r["base"] == case and r["result"] == "ok" and r["parts"] == 0]
    for arm, limited, name in (("ncbi", False, "BLAST+ without a limit"), ("ncbi", True, "BLAST+ under a limit ({} GiB)"),
                               ("losat", False, "LOSAT without a limit")):
        ref = [r for r in ok if r["arm"] == arm and (r["limit_gib"] is not None) == limited]
        if ref:
            shas = sorted({str(r["sha256"]) for r in ref})
            if len(shas) != 1:
                sys.exit(f"memory_limit {case}: the reference runs ({name.format('')}) differ in output: {shas}")
            return shas[0], name.format(", ".join(sorted({_ml_limit(r["limit_gib"]) for r in ref}, key=float)) if limited else "")
    return "", ""


def build_memory_limit(rounds: list[list[MlRun]], label: str) -> list[dict[str, object]]:
    """One row per case x program x limit tried in round 1 (limit_gib "none": no limit). Setting = (threads, form). The
    chosen setting: the shortest median wall time over the finished runs of every round, among the settings that
    finished in round 1; wall_s, n_runs and the memory columns are its medians. status ok: a setting finished; killed:
    none did, the OOM killer ended every try; timeout: none did and a try reached the time cap (time_cap_s, threads and
    form: the longest such try). tried: round 1's tries in order. failed_repeats / failed_repeat_runs: later-round runs (of any setting)
    that did not finish. same_output: every finished run of the row has the reference's output (_ml_reference)."""
    finished = {_ml_key(r) for r in rounds[0] if r["result"] == "ok"}
    if stray := sorted(str(_ml_key(r)) for rnd in rounds[1:] for r in rnd if _ml_key(r) not in finished):
        sys.exit("--memory-limit: later rounds have runs that did not finish in round 1: " + "; ".join(stray))
    runs = [r for rnd in rounds for r in rnd]
    out: list[dict[str, object]] = []
    for case, (mode, program, db_name, case_label) in MEMORY_LIMIT_CASES.items():
        ref_sha, ref_name = _ml_reference(runs, case)
        for arm in ARMS:
            limits = {r["limit_gib"] for r in rounds[0] if r["base"] == case and r["arm"] == arm}
            for lim in sorted(limits, key=lambda x: (x is None, x or 0)):
                ctx = f"memory_limit {case} {arm} {_ml_limit(lim)}"
                row = [r for r in runs if (r["base"], r["arm"], r["limit_gib"]) == (case, arm, lim)]
                tries = sorted((r for r in row if r["round"] == 1), key=lambda r: str(r["at"]))
                fails = [r for r in row if r["round"] > 1 and r["result"] != "ok"]
                done: dict[tuple[int, int], list[MlRun]] = {}
                for r in row:
                    if _ml_key(r) in finished and r["result"] == "ok":
                        done.setdefault((int(r["parts"]), int(r["threads"])), []).append(r)
                rec: dict[str, object] = dict.fromkeys(MEMORY_LIMIT_FIELDS, "")
                rec.update(case=case, case_label=case_label, mode=mode, program=program, db_name=db_name, arm=arm,
                           limit_gib=_ml_limit(lim), failed_repeats=len(fails),
                           tried=_ml_tokens([(int(r["parts"]), int(r["threads"]), str(r["result"])) for r in tries]),
                           failed_repeat_runs=_ml_tokens([(int(r["parts"]), int(r["threads"]),
                                                           f"{r['result']}@r{r['round']}") for r in fails]),
                           source=",".join(sorted({str(r["job"]) for r in tries})), build=label)
                if done:
                    med = {s: statistics.median(float(r["wall_s"]) for r in rs) for s, rs in done.items()}
                    best = min(done, key=lambda s: (med[s], s))
                    if not ref_sha:
                        sys.exit(f"{ctx}: no reference output (_ml_reference)")
                    rec.update(status="ok", threads=best[1], form="whole" if best[0] == 0 else f"{best[0]} parts",
                               wall_s=_fmt(med[best], ML_SEC_DP), n_runs=len(done[best]),
                               same_output="yes" if all(r["sha256"] == ref_sha for rs in done.values() for r in rs) else "no",
                               reference=ref_name)
                    for key, col, split_ok in _ML_MEDIANS:
                        if best[0] == 0 or split_ok:
                            if any(key not in r for r in done[best]):
                                sys.exit(f"{ctx}: a finished run has no {key}")
                            rec[col] = _fmt(statistics.median(float(r[key]) for r in done[best]), ML_MIB_DP)
                elif caps := [r for r in tries if str(r["result"]).startswith("timeout_")]:
                    last = max(caps, key=lambda r: float(r["wall_s"]))
                    rec.update(status="timeout", time_cap_s=int(float(last["wall_s"])), threads=last["threads"],
                               form=f"{last['parts']} parts" if last["parts"] else "whole")
                elif all(r["result"] == "killed" for r in tries):
                    rec["status"] = "killed"
                else:
                    sys.exit(f"{ctx}: no setting finished, and not every try was killed or timed out ({rec['tried']})")
                out.append(rec)
    return out


# ---------------------------------------------------------------------------
# whole_tool_memory_limit.tsv (--tool-memory-limit): the smallest memory limit under which each run of whole_tool.tsv
# finishes. The runner (pipe_memlimit.py) puts the whole tool run, all its processes, in one cgroup v2 scope as above and
# goes up and down a ladder of limits (LADDER_GIB), one run per limit, writing one JSON line per run to <dir>/<case>.jsonl.
# ---------------------------------------------------------------------------
LADDER_GIB = (0.25, 0.375, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32)
# the runner's verdict -> the table's word. A run counts as finished only with exit status 0, the final output of the
# published run and no process killed: a tool can end normally with another result after one of its processes was killed.
TOOL_LIMIT_RESULTS = {
    "pass": "ok", "oom": "killed", "same_after_oom": "killed_same_output", "differs_after_oom": "killed_other_output",
    "nooutput_after_oom": "killed_no_output", "timeout_after_oom": "killed_timeout", "timeout_at_limit": "timeout",
    "fail_rc_at_limit": "error", "nooutput_at_limit": "no_output", "differs_at_limit": "other_output",
    "oomd_at_limit": "stalled",  # stopped by systemd-oomd: every task waited for memory over half the time for 20 s
}
WHOLE_TOOL_LIMIT_FIELDS = [
    "case", "tool", "threads", "ncbi_smallest_ok_gib", "losat_smallest_ok_gib", "ncbi_largest_failed_gib",
    "losat_largest_failed_gib", "ncbi_failed_how", "losat_failed_how", "ncbi_cg_anon_mib", "losat_cg_anon_mib",
    "ncbi_tried", "losat_tried", "source", "build",
]


def build_whole_tool_memory_limit(d: Path, label: str, whole_tool: list[dict[str, object]]) -> list[dict[str, object]]:
    """One row per case of whole_tool.tsv. smallest_ok: the smallest limit of the ladder at which the run finished;
    largest_failed: the step below it, empty where the lowest step finished; failed_how: how that run failed; cg_anon:
    peak anonymous memory of the cgroup in the finished run with the largest limit; tried: every limit tried, ascending.
    cg_anon counts a page that forked processes share once (*_tree_anon_mib of whole_tool.tsv: once per process). It
    includes the runner itself, about 9 MiB, and is sampled every 20 ms (the tree sum: up to 0.2 s apart), so it is the
    higher of the two where little is shared. Stops on a case without a finished ladder in both arms, a run that failed
    for another reason than its limit, a limit the cgroup did not have, and a finished run without the published output."""
    if extra := sorted({p.stem for p in d.glob("*.jsonl")} - {str(w["case"]) for w in whole_tool}):
        sys.exit(f"--tool-memory-limit: {d} has cases that whole_tool.tsv does not: {', '.join(extra)}")
    out: list[dict[str, object]] = []
    for w in whole_tool:
        case, path = str(w["case"]), d / f"{w['case']}.jsonl"
        if not path.is_file():
            sys.exit(f"--tool-memory-limit: no {path}")
        rows = [json.loads(x) for x in path.read_text(encoding="utf-8").splitlines() if x.strip()]
        rec: dict[str, object] = {"case": case, "tool": w["tool"], "threads": w["threads"], "source": path.stem, "build": label}
        for arm in ARMS:
            ctx = f"{path} {arm}"
            if not any(r["kind"] == "arm_end" and r["arm"] == arm for r in rows):
                sys.exit(f"{ctx}: the ladder did not end")
            last = {float(r["limit_gib"]): r for r in rows if r["kind"] == "try" and r["arm"] == arm}
            tried: dict[float, str] = {}
            for lim, r in sorted(last.items()):
                if r["verdict"] not in TOOL_LIMIT_RESULTS:
                    sys.exit(f"{ctx} {lim:g} GiB: {r['verdict']} is no result of the limit")
                if str(r["threads"]) != str(w["threads"]):
                    sys.exit(f"{ctx} {lim:g} GiB: {r['threads']} threads, whole_tool.tsv has {w['threads']}")
                if r["limit_bytes"] != int(lim * (1 << 30)) or (
                        r["verdict"] != "oomd_at_limit" and (r["memory_max"], r["swap_max"]) != (str(r["limit_bytes"]), "0")):
                    sys.exit(f"{ctx} {lim:g} GiB: the cgroup had memory.max {r.get('memory_max')}, swap {r.get('swap_max')}")
                if r["verdict"] == "pass" and (r["rc"] != 0 or r["oom_kill"] or r["output_sha16"] != r["published_sha16"]):
                    sys.exit(f"{ctx} {lim:g} GiB: finished without the published output or with a killed process")
                tried[lim] = TOOL_LIMIT_RESULTS[r["verdict"]]
            ok = min((g for g, v in tried.items() if v == "ok"), default=None)
            if ok is None:
                sys.exit(f"{ctx}: finished at no limit ({tried})")
            below = LADDER_GIB[LADDER_GIB.index(ok) - 1] if ok != LADDER_GIB[0] else None
            if below is not None and below not in tried:
                sys.exit(f"{ctx}: finished at {ok:g} GiB, but {below:g} GiB was not tried")
            rec[f"{arm}_smallest_ok_gib"] = f"{ok:g}"
            rec[f"{arm}_largest_failed_gib"] = "" if below is None else f"{below:g}"
            rec[f"{arm}_failed_how"] = "" if below is None else tried[below]
            top = max(g for g, v in tried.items() if v == "ok")
            rec[f"{arm}_cg_anon_mib"] = f"{float(last[top]['cg_anon_peak_mib']):.1f}"
            rec[f"{arm}_tried"] = " ".join(f"{g:g}:{v}" for g, v in tried.items())
        out.append(rec)
    return out


def write_only(ap: argparse.ArgumentParser, args: argparse.Namespace, base: Path) -> int:
    """--only memory_limit / whole_tool_memory_limit: that table and its metadata.json entries (v22_sources,
    input_checksums) in --out, as a full build with the same input option writes them; every other table and metadata
    value stays as it is. whole_tool_memory_limit takes its cases from --out's whole_tool.tsv."""
    table = args.only
    dest = "tool_memory_limit" if table == "whole_tool_memory_limit" else table
    opt = f"--{dest.replace('_', '-')}"
    if given := sorted(f"--{k.replace('_', '-')}" for k, v in vars(args).items()
                       if k not in ("only", "out", dest) and v != ap.get_default(k)):
        sys.exit(f"--only {table} writes no other table; drop {', '.join(given)}")
    if not getattr(args, dest):
        sys.exit(f"--only {table} needs {opt}")
    meta_path = args.out / "metadata.json"
    if not meta_path.is_file():
        sys.exit(f"--only {table} updates {meta_path}, which does not exist (run a full build first)")
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    if table == "memory_limit":
        fields = MEMORY_LIMIT_FIELDS
        label, rounds, files = load_memory_limit_rounds([parse_label_dir(s, opt) for s in args.memory_limit])
        rows = build_memory_limit(rounds, label)
    else:
        fields = WHOLE_TOOL_LIMIT_FIELDS
        label, d = parse_label_dir(args.tool_memory_limit, opt)
        files = sorted(d.glob("*.jsonl"))
        rows = build_whole_tool_memory_limit(d, label, [dict(r) for r in read_tsv(args.out / "whole_tool.tsv")])
    name = f"{table}.tsv"
    sources = meta.setdefault("v22_sources", {})
    others = {s["input"] for t, srcs in sources.items() if t != name for s in srcs}
    checksums = meta["input_checksums"]
    for s in sources.get(name, []):
        if s["input"] not in others:
            checksums.pop(s["input"], None)
    checksums.update(collect_input_checksums(files, base))
    sources[name] = [{"input": sanitize_input_key(p, base), "build": label} for p in files]
    for t in ("memory_limit.tsv", "whole_tool_memory_limit.tsv"):  # a full build has these two last, in this order
        if t in sources:
            sources[t] = sources.pop(t)
            for s in sources[t]:
                checksums[s["input"]] = checksums.pop(s["input"])
    write_tsv(args.out / name, fields, rows)
    meta_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {args.out / name} ({len(rows)} rows) and its metadata.json entries")
    return 0


# Spec v2.2 Suite F2 / F4 rows (run_tier1_bench.py suite_f2 / suite_f4, passed with --tier1) -> the two heuristics
# tables, in the 10-14 / 10-31 tables' columns plus status, rounds/runs, source and note.
NCBI_VERSION = "2.17.0"
VSEARCH_1031_VERSION = "2.32.0"  # vsearch of the 2026-10-31 SILVA run (bench-silva-20261031 STATE.md)
VSEARCH_CITATION = "Rognes T"  # tool_version of the vsearch rows of 2026-12-21: how its citation begins
F2_CASE_RE = re.compile(r"F2_ur50_(q\d+)(_fast)?")
# arm_id, tool, mode, indexed, runner case suffix ("" = the -task blastp case), runner arm, exact_ncbi_parity
F2_TABLE_ARMS: tuple[tuple[str, str, str, str, str, str, str], ...] = (
    ("losat_bp", "LOSAT", "blastp", "no", "", "losat", "yes"),
    ("losat_fast", "LOSAT", "blastp-fast", "no", "_fast", "losat", "yes_fast"),
    ("ncbi_def", "NCBI BLAST+", "blastp", "no", "", "ncbi", "baseline"),
    ("ncbi_fast", "NCBI BLAST+", "blastp-fast", "no", "_fast", "ncbi", "baseline_fast"),
    ("dmnd_def", "DIAMOND", "default", "no", "", "dmnd_def", "no"),
    ("dmnd_ms", "DIAMOND", "--more-sensitive", "no", "", "dmnd_ms", "no"),
    ("dmnd_us", "DIAMOND", "--ultra-sensitive", "no", "", "dmnd_us", "no"),
    ("mmseqs_s57_noidx", "MMseqs2", "-s 5.7 (no index)", "no", "", "mmseqs_s57_noidx", "no"),
    ("mmseqs_s75_noidx", "MMseqs2", "-s 7.5 (no index)", "no", "", "mmseqs_s75_noidx", "no"),
    ("mmseqs_s57_idx", "MMseqs2", "-s 5.7 (precomputed index)", "yes", "", "mmseqs_s57_idx", "no"),
    ("mmseqs_s75_idx", "MMseqs2", "-s 7.5 (precomputed index)", "yes", "", "mmseqs_s75_idx", "no"),
)
F2_VALUE_FIELDS = ("wall_s", "maxrss_kb", "rss_anon_kb", "agreement_uncapped", "agreement_best_hit")
F4_CASES = (
    ("F4_silva_reads1e6", "reads1e6", "1M shotgun reads (megablast)"),
    ("F4_silva_amp1e3", "amp1e3", "1,000 amplicons (QIIME 2)"),
    ("F4_silva_amp1e4", "amp1e4", "10,000 amplicons (QIIME 2)"),
)
F4_TOOLS = {"losat": "LOSAT", "ncbi": "NCBI BLAST+", "vsearch": "vsearch"}
F4_VALUE_FIELDS = ("wall_s", "maxrss_kb", "rss_anon_kb", "rows", "agreement_all")
# the version number in a binary's version line: 2.17.0 (blastp: 2.17.0+), 2.2.9 (diamond version 2.2.9),
# 20.ae60e (MMseqs2), 2.32.0 (vsearch v2.32.0_linux_x86_64)
_VERSION_TOKEN_RE = re.compile(r"(?<![0-9A-Za-z.])v?(\d+\.[0-9A-Za-z]+(?:\.[0-9A-Za-z]+)*)")


def tool_version(rows: list[dict[str, str]], tool: str, fallback: str | None, ctx: str) -> str:
    """One tool's version in a table, from the runner's tool_version column (the binary's own version line); exits
    unless the rows give exactly one. Rows from TSVs without the column (older runners) take `fallback`, the version
    this script already states elsewhere (NCBI BLAST+ 2.17.0); without one the table would carry no version: exit."""
    with_col = [r for r in rows if "tool_version" in r]
    if not with_col:
        if fallback is None:
            sys.exit(f"{ctx}: the {tool} rows come from TSVs without a tool_version column, and nothing else gives "
                     f"their version")
        return fallback
    if len(with_col) != len(rows):
        sys.exit(f"{ctx}: {tool} rows mix TSVs with and without a tool_version column")
    vers: set[str] = set()
    for r in with_col:
        raw = r["tool_version"].strip()
        m = _VERSION_TOKEN_RE.search(raw)
        if not raw or raw.startswith("unknown") or not m:
            sys.exit(f"{ctx}: no version number in {tool} tool_version {raw!r} ({r['case']} {r['arm']} r{r['round']})")
        vers.add(m.group(1))
    if len(vers) != 1:
        sys.exit(f"{ctx}: {tool} rows give versions {sorted(vers)}; one version per tool and table")
    return vers.pop()


def _arm_note(rows: list[dict[str, str]], ctx: str, extra: tuple[str, ...] = ()) -> str:
    """Notes of an arm's counted rounds other than ok, its retries, and `extra`."""
    counted = {short_note(r.get("note") or "") for r in rows if _int_field(r, "round", ctx) != 0}
    return ";".join([*sorted(counted - {"", "ok"}), *retry_notes(rows), *extra])


def _heuristic_cases(rows: Tier1Keyed) -> dict[str, list[tuple[tuple[str, int, int, str], str, Path, list[dict[str, str]]]]]:
    by_case: dict[str, list[tuple[tuple[str, int, int, str], str, Path, list[dict[str, str]]]]] = defaultdict(list)
    for key, (label, path, grp) in rows.items():
        by_case[key[0]].append((key, label, path, grp))
    for entries in by_case.values():
        entries.sort(key=lambda e: (e[0][1], e[0][2], e[0][3]))
    return by_case


def _add_source(sources: list[tuple[str, Path]], label: str, path: Path) -> None:
    if (label, path) not in sources:
        sources.append((label, path))


def build_vs_heuristics_uniref50_v22(f2: Tier1Keyed) -> tuple[list[dict[str, object]], dict[str, object]]:
    """vs_heuristics_uniref50.tsv from v2.2 Suite F2 rows: per query set, LOSAT and NCBI blastp / blastp-fast from
    F2_ur50_q<N> / F2_ur50_q<N>_fast and the DIAMOND/MMseqs2 arms of F2_ur50_q<N>. Medians of the counted rounds
    (aggregate_arm); recall_* = the runner's agreement_* with NCBI -task blastp. LOSAT and NCBI must be ok with
    LOSAT's output = NCBI's; a failed heuristic arm stays as a row with its status and no recall."""
    by_case = _heuristic_cases(f2)
    for case, entries in sorted(by_case.items()):
        if not F2_CASE_RE.fullmatch(case):
            sys.exit(f"unknown Suite F2 case {case!r} in {entries[0][2]}")
        if len(entries) != 1:
            sys.exit(f"Suite F2 case {case} has rows at {len(entries)} (threads, mt_mode, cache) keys "
                     f"{[e[0][1:] for e in entries]}; the table takes one")
    qsets = sorted({m.group(1) for m in map(F2_CASE_RE.fullmatch, by_case) if m}, key=lambda q: int(q[1:]))
    out: list[dict[str, object]] = []
    sources: list[tuple[str, Path]] = []
    tool_rows: dict[str, list[dict[str, str]]] = defaultdict(list)
    built: list[tuple[str, tuple[str, str, str, str, str, str, str], dict[str, object], list[dict[str, str]], tuple[str, int, int, str], str, Path, str]] = []
    for q in qsets:
        aggs: dict[str, tuple[dict[str, object], str]] = {}
        for spec in F2_TABLE_ARMS:
            arm_id, tool, _mode, _idx, suffix, arm, _par = spec
            case = f"F2_ur50_{q}{suffix}"
            if case not in by_case:
                sys.exit(f"no Suite F2 rows for {case} (the {q} {arm_id} row of vs_heuristics_uniref50)")
            key, label, path, rows = by_case[case][0]
            arm_rows = [r for r in rows if r["arm"].strip() == arm]
            if not arm_rows:
                sys.exit(f"no {arm} rows for {case} in {path} (the {q} {arm_id} row of vs_heuristics_uniref50)")
            ctx = f"{path} {key} {arm}"
            agg = aggregate_arm(arm_rows, F2_VALUE_FIELDS, ctx)
            aggs[arm_id] = (agg, ctx)
            tool_rows[tool].extend(arm_rows)
            _add_source(sources, label, path)
            built.append((q, spec, agg, arm_rows, key, label, path, ctx))
        for lo, nc in (("losat_bp", "ncbi_def"), ("losat_fast", "ncbi_fast")):
            for a in (lo, nc):
                if aggs[a][0]["status"] != "ok":
                    sys.exit(f"UniRef50 {q} {a}: status {aggs[a][0]['status']} ({aggs[a][1]}); the LOSAT and NCBI arms "
                             f"must be ok (exact-parity column; Fig 4 b's share of hits is of NCBI blastp's)")
            lo_sha, nc_sha = arm_sha16(aggs[lo][0], aggs[lo][1]), arm_sha16(aggs[nc][0], aggs[nc][1])
            if lo_sha != nc_sha:
                sys.exit(f"UniRef50 parity mismatch for {q}: {lo} {lo_sha} vs {nc} {nc_sha}")
    versions = {"NCBI BLAST+": tool_version(tool_rows["NCBI BLAST+"], "NCBI BLAST+", NCBI_VERSION, "vs_heuristics_uniref50"),
                "DIAMOND": tool_version(tool_rows["DIAMOND"], "DIAMOND", None, "vs_heuristics_uniref50"),
                "MMseqs2": tool_version(tool_rows["MMseqs2"], "MMseqs2", None, "vs_heuristics_uniref50")}
    if versions["NCBI BLAST+"] != NCBI_VERSION:
        sys.exit(f"vs_heuristics_uniref50: NCBI BLAST+ rows give version {versions['NCBI BLAST+']}, but the snapshot "
                 f"states NCBI BLAST+ {NCBI_VERSION} (metadata.json ncbi_version)")
    for q, (arm_id, tool, mode, indexed, _sfx, _arm, parity), agg, arm_rows, key, label, path, ctx in built:
        v = agg["values"]
        ok = agg["status"] == "ok"
        if ok and (v["agreement_uncapped"] is None or v["agreement_best_hit"] is None):
            sys.exit(f"{ctx}: ok arm without agreement_uncapped / agreement_best_hit (no NCBI reference when it ran?)")
        out.append({
            "query_set": q,
            "arm_id": arm_id,
            "tool": tool,
            "mode": mode,
            "indexed": indexed,
            "threads": key[1],
            "wall_s": "" if v["wall_s"] is None else round(v["wall_s"], _sec_dp(True)),
            "max_rss_gib": "" if v["maxrss_kb"] is None else round(v["maxrss_kb"] / (1024.0 * 1024.0), 6),
            "rss_anon_gib": "" if v["rss_anon_kb"] is None else round(v["rss_anon_kb"] / (1024.0 * 1024.0), 6),
            "recall_uncapped": round(v["agreement_uncapped"], 4) if ok else "",
            "recall_best_hit": round(v["agreement_best_hit"], 4) if ok else "",
            "exact_ncbi_parity": parity,
            "build_note": f"LOSAT {label}" if tool == "LOSAT" else f"{tool} {versions[tool]}",
            "status": agg["status"],
            "rounds": agg["rounds"],
            "source": path.stem,
            "note": _arm_note(arm_rows, ctx),
        })
    losat_builds = list(dict.fromkeys(str(r["build_note"]).removeprefix("LOSAT ") for r in out if r["tool"] == "LOSAT"))
    return out, {"versions": versions, "losat_builds": losat_builds, "sources": sources}


def build_vs_heuristics_silva_v22(
    f4: Tier1Keyed, silva_tsv: Path | None, silva_state: Path | None,
) -> tuple[list[dict[str, object]], dict[str, object]]:
    """vs_heuristics_silva.tsv from v2.2 Suite F4 rows: per case the key with the most threads; a 1-thread key is
    the NCBI 1-thread reference (amp1e4: else the 2026-10-31 STATE.md one). LOSAT and NCBI must be ok; LOSAT = NCBI
    gives same/baseline, else LOSAT = the NCBI 1-thread reference gives same_as_ncbi_n1/mt_drifts_*, else exit.
    vsearch: its own arm (overlap = agreement_all), else amp1e3's row of the 2026-10-31 run with a note, valid only
    while NCBI amp1e3 gives that run's output. silva_tsv / silva_state None (--tier1-only): no 2026-10-31 row or
    reference is read; amp1e3 then needs its vsearch arm."""
    by_case = _heuristic_cases(f4)
    known = {rc for rc, _cid, _lbl in F4_CASES}
    for case in sorted(by_case):
        if case not in known:
            sys.exit(f"unknown Suite F4 case {case!r} in {by_case[case][0][2]}")
    old = _read_silva_timed(silva_tsv) if silva_tsv is not None else {}
    n1_rows_state, n1_sha_state, ov_both, ov_ncbi = (_parse_silva_state(silva_state) if silva_state is not None
                                                     else (None, None, 0, 0))
    src_1031 = "bench-silva-20261031"
    out: list[dict[str, object]] = []
    sources: list[tuple[str, Path]] = []
    tool_rows: dict[str, list[dict[str, str]]] = defaultdict(list)
    pending: list[tuple[dict[str, object], str, str]] = []  # (row, tool, label) whose build_note needs the version
    for rcase, cid, clabel in F4_CASES:
        entries = by_case.get(rcase, [])
        if not entries:
            sys.exit(f"no Suite F4 rows for {rcase} (the {cid} rows of vs_heuristics_silva)")
        top_th = entries[-1][0][1]
        top = [e for e in entries if e[0][1] == top_th]
        ref = [e for e in entries if e[0][1] == 1 and top_th != 1]
        if len(top) != 1 or len(top) + len(ref) != len(entries):
            sys.exit(f"Suite F4 {rcase}: keys {[e[0][1:] for e in entries]}; expected one key at the most threads "
                     f"and at most one 1-thread key (the NCBI 1-thread reference)")
        key, label, path, rows = top[0]
        _add_source(sources, label, path)
        aggs: dict[str, tuple[dict[str, object], list[dict[str, str]], str]] = {}
        for arm in F4_TOOLS:
            arm_rows = [r for r in rows if r["arm"].strip() == arm]
            if arm_rows:
                ctx = f"{path} {key} {arm}"
                aggs[arm] = (aggregate_arm(arm_rows, F4_VALUE_FIELDS, ctx), arm_rows, ctx)
        for arm in ARMS:
            if arm not in aggs or aggs[arm][0]["status"] != "ok":
                st = aggs[arm][0]["status"] if arm in aggs else "not_run"
                sys.exit(f"SILVA {rcase} {arm} at {top_th} threads: status {st}; LOSAT and NCBI must be ok")
        sha = {a: arm_sha16(aggs[a][0], aggs[a][2]) for a in ARMS}
        nrows = {a: int(aggs[a][0]["values"]["rows"]) for a in ARMS}
        ref_sha: str | None = None
        ref_rows: int | None = None
        ref_from = ""
        if ref:
            rkey, rlabel, rpath, rrows = ref[0]
            r_aggs = {a: aggregate_arm([r for r in rrows if r["arm"].strip() == a], ("rows",), f"{rpath} {rkey} {a}")
                      for a in ARMS if any(r["arm"].strip() == a for r in rrows)}
            if "ncbi" in r_aggs and r_aggs["ncbi"]["status"] == "ok":
                ref_sha = arm_sha16(r_aggs["ncbi"], f"{rpath} {rkey} ncbi")
                ref_rows = int(r_aggs["ncbi"]["values"]["rows"])
                ref_from = f"{rpath.stem}_1t"
                _add_source(sources, rlabel, rpath)
                if "losat" in r_aggs and r_aggs["losat"]["status"] == "ok":
                    lo1 = arm_sha16(r_aggs["losat"], f"{rpath} {rkey} losat")
                    if lo1 != ref_sha:
                        sys.exit(f"SILVA {rcase} at 1 thread: LOSAT {lo1} differs from NCBI {ref_sha} ({rpath})")
        if ref_sha is None and cid == "amp1e4" and silva_state is not None:
            ref_sha, ref_rows, ref_from = n1_sha_state, n1_rows_state, "20261031_state"
            _add_source(sources, src_1031, silva_state)
        if sha["losat"] == sha["ncbi"] and nrows["losat"] == nrows["ncbi"]:
            parity = {"losat": "same", "ncbi": "baseline"}
            extra: dict[str, tuple[str, ...]] = {"losat": (), "ncbi": ()}
        elif ref_sha is not None and sha["losat"] == ref_sha and nrows["losat"] == ref_rows:
            drift = nrows["ncbi"] - int(ref_rows or 0)
            parity = {"losat": "same_as_ncbi_n1", "ncbi": f"mt_drifts_{abs(drift)}_rows" if drift else "mt_drifts_sha"}
            extra = {"losat": (f"ncbi_n1_reference={ref_from}",), "ncbi": ()}
        else:
            sys.exit(f"SILVA {rcase}: LOSAT {sha['losat']} ({nrows['losat']} rows) differs from NCBI {sha['ncbi']} "
                     f"({nrows['ncbi']} rows) at {top_th} threads and from the NCBI 1-thread reference "
                     f"{ref_sha} ({ref_rows} rows; {ref_from or 'none'})")
        if "vsearch" in aggs:
            vagg, vrows, vctx = aggs["vsearch"]
            if vagg["status"] == "ok":
                ov = vagg["values"]["agreement_all"]
                if ov is None:
                    sys.exit(f"{vctx}: ok vsearch arm without agreement_all (its overlap with NCBI's pairs)")
                parity["vsearch"] = f"heuristic_{round(100.0 * ov)}pct_overlap"
                # vsearch's file differs from run to run (same rows, bytes and overlap): a hash only if all runs agree
                vsha = {hashed_sha16(r) for r in vagg["rows"]}
                sha["vsearch"] = vsha.pop() if len(vsha) == 1 else ""
            else:
                parity["vsearch"], sha["vsearch"] = "", ""
            extra["vsearch"] = ()
        for arm in F4_TOOLS:
            if arm not in aggs:
                continue
            agg, arm_rows, ctx = aggs[arm]
            v = agg["values"]
            tool_rows[F4_TOOLS[arm]].extend(arm_rows)
            row: dict[str, object] = {
                "case": cid, "label": clabel, "arm": arm, "tool": F4_TOOLS[arm], "threads": key[1],
                "runs": agg["rounds"],
                "wall_s": "" if v["wall_s"] is None else round(v["wall_s"], _sec_dp(True)),
                "max_rss_mib": "" if v["maxrss_kb"] is None else round(v["maxrss_kb"] / 1024.0, _mib_dp(True)),
                "rss_anon_mib": "" if v["rss_anon_kb"] is None else round(v["rss_anon_kb"] / 1024.0, _mib_dp(True)),
                "rows": "" if v["rows"] is None else int(v["rows"]),
                "sha16": sha[arm], "parity": parity[arm], "build_note": "",
                "status": agg["status"], "source": path.stem, "note": _arm_note(arm_rows, ctx, extra[arm]),
            }
            out.append(row)
            pending.append((row, F4_TOOLS[arm], label))
        if cid == "amp1e3" and "vsearch" not in aggs and (silva_tsv is None or silva_state is None):
            sys.exit(f"SILVA amp1e3: no vsearch arm in {path} and --tier1-only reads no 2026-10-31 row")
        if cid == "amp1e3" and "vsearch" not in aggs:
            # no vsearch arm in the v2.2 rows: the 2026-10-31 run's vsearch row, which describes NCBI's output only
            # while NCBI amp1e3 gives that run's output (the overlap counts in STATE.md are against it)
            old_nc = require_single_sha16([x[4] for x in old.get(("amp1e3", "ncbi"), [])], f"SILVA 10-31 amp1e3 ncbi ({silva_tsv})")
            if sha["ncbi"] != old_nc:
                sys.exit(f"SILVA amp1e3: v2.2 NCBI output {sha['ncbi']} differs from the 2026-10-31 run's {old_nc}, so "
                         f"that run's vsearch row and overlap would describe other hits; measure the vsearch arm")
            recs = old.get(("amp1e3", "vsearch"), [])
            if not recs:
                sys.exit(f"missing SILVA case amp1e3 arm vsearch in {silva_tsv}")
            rows_set = {x[3] for x in recs}
            if len(rows_set) != 1:
                sys.exit(f"SILVA amp1e3 vsearch row count varies across rounds: {sorted(rows_set)}")
            out.append({
                "case": cid, "label": clabel, "arm": "vsearch", "tool": "vsearch", "threads": 16, "runs": len(recs),
                "wall_s": round(statistics.mean(x[0] for x in recs), 2),
                "max_rss_mib": round(statistics.mean(x[1] for x in recs), 2),
                "rss_anon_mib": round(statistics.mean(x[2] for x in recs), 2),
                "rows": recs[0][3], "sha16": require_single_sha16([x[4] for x in recs], "SILVA 10-31 amp1e3 vsearch"),
                "parity": f"heuristic_{round(100.0 * ov_both / ov_ncbi)}pct_overlap",
                "build_note": f"vsearch {VSEARCH_1031_VERSION}", "status": "ok", "source": silva_tsv.stem,
                "note": "kept_from_20261031_silva_run(no_v22_vsearch_arm;16_threads)",
            })
            _add_source(sources, src_1031, silva_tsv)
            _add_source(sources, src_1031, silva_state)
    versions = {"NCBI BLAST+": tool_version(tool_rows["NCBI BLAST+"], "NCBI BLAST+", NCBI_VERSION, "vs_heuristics_silva")}
    if versions["NCBI BLAST+"] != NCBI_VERSION:
        sys.exit(f"vs_heuristics_silva: NCBI BLAST+ rows give version {versions['NCBI BLAST+']}, but the snapshot "
                 f"states NCBI BLAST+ {NCBI_VERSION} (metadata.json ncbi_version)")
    # vsearch prints its version on stderr and its citation on stdout, and the runner kept the citation; the binary is
    # the one of the 2026-10-31 run
    cited = all(r.get("tool_version", "").strip() == VSEARCH_CITATION for r in tool_rows["vsearch"])
    versions["vsearch"] = (VSEARCH_1031_VERSION if cited
                           else tool_version(tool_rows["vsearch"], "vsearch", None, "vs_heuristics_silva"))
    for row, tool, label in pending:
        row["build_note"] = f"LOSAT {label}" if tool == "LOSAT" else f"{tool} {versions[tool]}"
    losat_builds = list(dict.fromkeys(label for _row, tool, label in pending if tool == "LOSAT"))
    return out, {"versions": versions, "losat_builds": losat_builds, "sources": sources}


# ---------------------------------------------------------------------------
# --tier1-only: standard_workloads / utilities / webassembly / generations from Tier 1 Suite A / C / G1 / G2 rows
# (schema: SNAPSHOT_SCHEMA_V22.md). generations.tsv is written by every build (J2 rows by default).
# ---------------------------------------------------------------------------

CoreArms = dict[str, dict[str, object]]  # arm -> aggregate_arm result (status ok)
MODE_SPEC = {spec[3]: spec for spec in MODES_ORDER}
CORE_TABLES = ("standard_workloads", "utilities", "webassembly", "generations")

# --tier1-only plan: the master's lanes (bench_v2/scripts/master_tier1.sh lane_cmd: suite -> threads) over the runner's
# catalog (run_tier1_bench.py build_catalog: case ids, mt_modes, caches; default_arms_for: arms). Every planned
# (case, threads, mt_mode, cache, arm) must have counted rows and no other key may appear, so a stage B build never
# draws a figure with a silent gap. The MAN line's rehearsal (work/s4a/scripts/make_fake_c6.py, which derives its rows
# from the master and the runner) checks that this plan and the runner's agree.
_SUBSET_FRACS = ("1_128", "1_64", "1_32", "1_16", "1_8", "1_4", "1_2", "1_1")
TIER1_ONLY_PLAN: dict[str, tuple[tuple[int, ...], tuple[str, ...]]] = {
    "suite_a": ((1, 16), tuple(V22_SUITE_A_CASE.values())),
    "suite_b1": ((16,), ("B1_bn_pair", "B1_bp_pair", "B1_tbx_phage", "B1_tbx_cand")),
    "suite_b2": ((16,), ("B2_bp_mt", "B2_mb_mt", "B2_bns_mt")),
    "suite_b3": ((16,), ("B3_ont_rpr_mb", "B3_ont_rpr_dc", "B3_hifi_rpr_mb", "B3_ont_silva_mb", "B3_hifi_cnt_mb",
                         "B3_ont10k_rpr_mb")),
    "suite_c": ((1,), tuple(SUITE_C_CASES)),
    "suite_d1_n": ((16,), ("D1N_abr", "D1N_16s", "D1N_silva", "D1N_rpr_warm", "D1N_rpr_cold", "D1N_cnt_warm",
                           "D1N_cnt_cold")),
    "suite_d1_p": ((16,), ("D1P_bp_scer", "D1P_bp_dmel", "D1P_bp_sprot", "D1P_bp_ur50", "D1P_bx_scer", "D1P_bx_dmel",
                           "D1P_bx_sprot", "D1P_bx_ur50")),
    "suite_d1_t": ((16,), ("D1T_tbn_ecoli", "D1T_tbn_dmel", "D1T_tbn_drer", "D1T_tbn_hsap", "D1T_tbx_ecoli",
                           "D1T_tbx_dmel", "D1T_tbx_drer")),
    "suite_d1_sub_rpr": ((16,), tuple(f"D1N_sub_{f}" for f in _SUBSET_FRACS)),
    "suite_d1_sub_ur50": ((16,), tuple(f"D1P_sub_{m}_{f}" for f in _SUBSET_FRACS for m in ("bp", "bx"))),
    "suite_d2": ((16,), (*(f"D2_mb_{n}" for n in ("1e3", "3e3", "1e4", "3e4", "1e5", "3e5", "1e6", "3e6", "1e7")),
                         *(f"D2_bp_{n}" for n in ("10", "30", "100", "300", "1k", "3k", "10k")))),
    "suite_d3": ((2, 4, 8), tuple(f"D3_{x}" for x in ("mb", "bn", "bp", "bx", "tbn", "tbx", "psi", "rps", "rpstbn"))),
    "suite_d4_dist": ((16,), (
        "D4_dc_dmel_drer", "D4_dc_draft_silva", "D4_bns_dmel", "D4_bns_drer", "D4_bns_ecoli", "D4_bns_16s",
        "D4_bns_hsap_cdna", "D4_bpff_sp4_full", "D4_bpff_mg_sprot", "D4_bpff_mg_pdbaa", "D4_bpff_scer_dmel",
        "D4_bpff_q100_ur50", "D4_bx_dmel_sprot", "D4_bx_mg_pdbaa", "D4_tbn_ecoli_dmel", "D4_tbn_q100_drer",
        "D4_tbx_dmel_hsap", "D4_psi_h50_sprot", "D4_psi_ecoli_pdbaa", "D4_psi_ecoli_dmel", "D4_psi_mg300_scer",
        "D4_psi_h20_pdbaa5", "D4_rps_h250_cdd", "D4_rps_h1000_cdd", "D4_rps_scer_cdd", "D4_rps_mg300_cdd",
        "D4_rps_mg_cdd00", "D4_rpstbn_mg5k20_cdd", "D4_rpstbn_hcdna100_cdd", "D4_rpstbn_dcdna20_cdd",
        "D4_rpstbn_mg300k_cdd", "D4_rpstbn_mg5k100_cdd00")),
    "suite_d5_id": ((16,), tuple(f"D5_{m}_id{p}" for p in (70, 75, 80, 85, 90, 95, 100) for m in ("mb", "dc", "bn"))),
    "suite_f2": ((32,), ("F2_ur50_q100", "F2_ur50_q100_fast", "F2_ur50_q1000", "F2_ur50_q1000_fast")),
    "suite_f4": ((16,), ("F4_silva_reads1e6", "F4_silva_amp1e3", "F4_silva_amp1e4")),
    "suite_g1_wasm": (CORE_THREADS, tuple(f"G1_{cid}" for cid in SUITE_G1_IDS)),
    "suite_g2_v010": (CORE_THREADS, ("G2_bp", "G2_mb", "G2_bn", "G2_tbx")),
}
# keys outside the suite thread lists that may have no rows at all: the 1-thread reference of vs_heuristics_silva, which
# is needed only where LOSAT's and BLAST+'s outputs differ at the most threads (its run was stopped, MAN DECISIONS 66)
TIER1_ONLY_OPTIONAL_KEYS: tuple[tuple[str, str, int], ...] = (("suite_f4", "F4_silva_amp1e4", 1),)
TIER1_ONLY_MT_MODES: dict[str, tuple[int, ...]] = {"B2_bp_mt": (0, 1), "B2_mb_mt": (0, 1), "B2_bns_mt": (0, 1)}
TIER1_ONLY_COLD = frozenset({"D1N_rpr_cold", "D1N_cnt_cold"})
# counted rounds of a Suite D3 (case, arm) that are not (1, 2, 3): one BLAST+ tblastn run per thread count (MAN DECISIONS 56)
TIER1_ONLY_D3_ROUNDS: dict[tuple[str, str], tuple[int, ...]] = {("D3_tbn", "ncbi"): (1,)}
# arms that run a LOSAT build (the one-build guard); v010 is the LOSAT v0.1.0 release, a version of its own
LOSAT_BUILD_ARMS = ("losat", "wasm_threads", "wasm_serial")
# options that point at (or label) inputs of older builds; --tier1-only refuses them instead of ignoring them
TIER1_ONLY_REFUSED = (
    "j2_dir", "ext_dir", "toolmt", "dt_dir", "wasm_csv", "ur50_main", "ur50_losat", "ur50_mmseqs_noidx",
    "ur50_mmseqs_idx", "ur50_recall_q100", "ur50_recall_q1000", "silva_tsv", "silva_state", "uniref50_losat_commit",
    "silva_losat_commit", "wasm_paired", "wasm_derived_from",
)
# committed tables no figure reads and that only older-build inputs feed; --tier1-only does not write them (their
# content is in Fig 2 whole_tool.tsv, Fig 3 named_dbs / query_volume / thread_scaling.tsv, Fig 1 search_cases.tsv)
TIER1_ONLY_UNWRITTEN = ("scaling", "large_workflows", "downstream_tools")


def tier1_only_arms(suite: str, case: str, threads: int) -> tuple[str, ...]:
    """The arms run_tier1_bench.py default_arms_for runs for a planned key."""
    if suite in ("suite_g1_wasm", "suite_g2_v010"):
        return next(arms for s, c, th, arms, _m in core_required()[
            "webassembly" if suite == "suite_g1_wasm" else "generations"] if c == case and th == threads)
    if suite == "suite_f2":
        return (*ARMS, *(() if case.endswith("_fast") else F2_HEURISTIC_ARMS))
    if suite == "suite_f4" and case == "F4_silva_amp1e3":
        return (*ARMS, "vsearch")
    return ARMS


def tier1_only_planned() -> dict[tuple[str, int, int, str], str]:
    """Planned key (case, threads, mt_mode, cache) -> suite."""
    planned: dict[tuple[str, int, int, str], str] = {}
    keys = [(s, c, th) for s, (threads, cases) in TIER1_ONLY_PLAN.items() for c in cases for th in threads]
    for suite, case, th in [*keys, *TIER1_ONLY_OPTIONAL_KEYS]:
        for mt in TIER1_ONLY_MT_MODES.get(case, (0,)):
            planned[(case, th, mt, "cold" if case in TIER1_ONLY_COLD else "warm")] = suite
    return planned


def check_tier1_plan(search: Tier1Keyed, side: dict[str, Tier1Keyed]) -> None:
    """--tier1-only: exits naming, all at once, every planned (suite, case, threads, mt_mode, cache, arm) without
    counted rows (round >= 1; a key of TIER1_ONLY_OPTIONAL_KEYS may have no rows at all), every Suite D3 arm whose
    counted rounds are not the planned ones (TIER1_ONLY_D3_ROUNDS; its points are measured in separate jobs, so a short
    job would show only here; an arm that is not ok is left to its status) and every key that is not planned."""
    planned = tier1_only_planned()
    problems: list[str] = []
    for key, suite in planned.items():
        hit = (side[suite] if suite in side else search).get(key)
        if hit is None and (suite, key[0], key[1]) in TIER1_ONLY_OPTIONAL_KEYS:
            continue
        rows = hit[2] if hit is not None else []
        for arm in tier1_only_arms(suite, key[0], key[1]):
            counted = [r for r in rows if r["arm"].strip() == arm and _int_field(r, "round", f"{key} {arm}") != 0]
            cell = f"{suite} {key[0]} threads={key[1]} mt_mode={key[2]} cache={key[3]} arm {arm}"
            if not counted:
                problems.append(f"missing {cell}"
                                f"{' (only warm-up rows)' if any(r['arm'].strip() == arm for r in rows) else ''}")
            elif suite == "suite_d3" and all(_int_field(r, "rc", cell) == 0 for r in counted):
                got = sorted(_int_field(r, "round", cell) for r in counted)
                want = TIER1_ONLY_D3_ROUNDS.get((key[0], arm), (1, 2, 3))
                if got != list(want):
                    problems.append(f"rounds {cell}: counted rounds {got}, planned {list(want)}")
    for suite, keyed in (("search", search), *side.items()):
        for key, (_label, path, _rows) in keyed.items():
            if planned.get(key) is None or (suite != "search" and planned[key] != suite):
                problems.append(f"not planned: {suite} {key} in {path}")
    if problems:
        sys.exit("--tier1-only: the Tier 1 rows do not match the stage B plan (TIER1_ONLY_PLAN):\n  "
                 + "\n  ".join(sorted(problems)))


def is_commit_prefix(label: str, commit: str) -> bool:
    """label is a hex prefix (>= 7 digits) of commit (--tier1-only gives commit as the full 40-hex sha)."""
    a, b = label.strip().lower(), commit.strip().lower()
    return len(a) >= 7 and re.fullmatch(r"[0-9a-f]+", a) is not None and b.startswith(a)


# columns that name a row in the one-build guard's messages
_BUILD_ROW_COLUMNS = {
    "tier1": ("suite", "case", "threads", "mt_mode", "cache", "arm", "round"),
    "suite-e": ("case", "threads", "arm", "round"),
}


def check_one_build(
    tier1_specs: list[tuple[str, Path]], suite_e_specs: list[tuple[str, Path]], search: Tier1Keyed,
    side: dict[str, Tier1Keyed], scop_tsv: Path, losat_commit: str, losat_version: str,
) -> None:
    """--tier1-only: every row read is of the --losat-commit build; exits naming every row that is not.

    The build column: every Tier 1 row (run_tier1_bench.py) and every Suite E raw row (run_suite_e_tools.py) has a
    last column `build_sha` (every arm: it names the run set's LOSAT build), and SCOPe LOSAT rows (run_scop_losat.py
    --f1-merged-out) a `build_sha`, all from the master's --build-sha; each must be a hex prefix (>= 7 digits, or the
    full 40) of --losat-commit. Also: the --tier1 / --suite-e labels must be prefixes of --losat-commit, and the
    Tier 1 LOSAT arms' `tool_version` (the binary's `--version` line) must be `losat <--losat-version>` (two builds
    of one version look the same there, so build_sha decides)."""
    problems = [f"--{opt} label {label!r} ({path}) is not a prefix of --losat-commit {losat_commit!r}"
                for opt, specs in (("tier1", tier1_specs), ("suite-e", suite_e_specs))
                for label, path in specs if not is_commit_prefix(label, losat_commit)]
    for opt, specs in (("tier1", tier1_specs), ("suite-e", suite_e_specs)):
        for _label, path in specs:
            rows = read_tsv(path)
            if not rows or "build_sha" not in rows[0]:
                problems.append(f"{path}: no build_sha column (every --{opt} row must name its LOSAT build)")
                continue
            for r in rows:
                if not is_commit_prefix(r["build_sha"] or "", losat_commit):
                    name = " ".join(f"{c}={(r.get(c) or '').strip()}" for c in _BUILD_ROW_COLUMNS[opt])
                    problems.append(f"{path} {name}: build_sha {(r['build_sha'] or '').strip()!r}")
    want = f"losat {losat_version}"
    for keyed in (search, *side.values()):
        for key, (_label, path, rows) in keyed.items():
            for r in rows:
                arm = r["arm"].strip()
                if arm in LOSAT_BUILD_ARMS and (r.get("tool_version") or "").strip() != want:
                    problems.append(f"{path} {key} arm {arm} round {r['round'].strip()}: tool_version "
                                    f"{(r.get('tool_version') or '').strip()!r}, expected {want!r}")
    for r in read_checked_tsv(scop_tsv, ("tool", "mode", "query_set", "threads", "round", "build_sha")):
        if r["tool"].strip() == "LOSAT" and not is_commit_prefix(r["build_sha"], losat_commit):
            problems.append(f"{scop_tsv} LOSAT {r['mode'].strip()} {r['query_set'].strip()} threads="
                            f"{r['threads'].strip()} round {r['round'].strip()}: build_sha {r['build_sha'].strip()!r}")
    if problems:
        sys.exit(f"--tier1-only: rows not of the --losat-commit build {losat_commit}:\n  " + "\n  ".join(problems))


def core_required() -> dict[str, list[tuple[str, str, int, tuple[str, ...], str | None]]]:
    """Table -> its required (suite, case, threads, arms, mode or None), from the runner catalog (CORE_THREADS;
    run_tier1_bench.py default_arms_for: G1 runs wasm_serial at 1 thread only)."""
    return {
        "standard_workloads": [("suite_a", f"A_{s[1]}", th, ARMS, s[3]) for s in MODES_ORDER for th in CORE_THREADS],
        "utilities": [("suite_c", case, 1, ARMS, None) for case in SUITE_C_CASES],
        "webassembly": [
            ("suite_g1_wasm", f"G1_{cid}", th, ("losat", "wasm_threads", *(("wasm_serial",) if th == 1 else ()), "ncbi"),
             STANDARD_GRID_MODE[cid])
            for cid in SUITE_G1_IDS for th in CORE_THREADS
        ],
        "generations": [("suite_g2_v010", f"G2_{MODE_SPEC[m][1]}", th, CORE_SUITE_ARMS["suite_g2_v010"], m)
                        for m in V22_MODE_ORDER if m in GENERATION_MODES for th in CORE_THREADS],
    }


def load_core(
    search: Tier1Keyed, side: dict[str, Tier1Keyed], losat_commit: str,
) -> tuple[dict[str, dict[tuple[str, int], CoreArms]], str, dict[str, list[tuple[str, Path]]]]:
    """--tier1-only: the ok arms of every required (case, threads) of the four core tables.

    Exits naming, all at once, every required (case, threads, arm) that is missing or not ok, every key whose rows
    are v2.0-format or of another mode, every arm and every Suite C / G1 / G2 key that no table uses. All used rows
    must come from one --tier1 label that is a prefix (>= 7 hex digits) of losat_commit (the captions of
    Fig 1 and Fig 6 name losat_commit). Returns per table (case, threads) -> arm -> aggregate, the label, and per table its inputs."""
    problems: list[str] = []
    out: dict[str, dict[tuple[str, int], CoreArms]] = {}
    used: dict[str, list[tuple[str, Path]]] = {}
    labels: set[str] = set()
    required = core_required()
    for table, reqs in required.items():
        out[table], used[table] = {}, []
        for suite, case, th, arms, mode in reqs:
            hit = (search if suite == "suite_a" else side[suite]).get((case, th, 0, "warm"))
            where = f"{table}: {case} threads={th}"
            if hit is None:
                problems.append(f"{where}: no rows (arms {', '.join(arms)} missing)")
                continue
            label, path, rows = hit
            if "mode" not in rows[0]:
                problems.append(f"{where}: v2.0-format rows in {path} (needs Spec v2.2 runner rows)")
                continue
            if mode is not None and {r["mode"].strip() for r in rows} != {mode}:
                problems.append(f"{where}: mode {sorted({r['mode'].strip() for r in rows})} in {path}, expected {mode}")
                continue
            labels.add(label)
            if (label, path) not in used[table]:
                used[table].append((label, path))
            aggs: CoreArms = {}
            for arm in arms:
                ctx = f"{path} {case} threads={th} {arm}"
                arm_rows = [r for r in rows if r["arm"].strip() == arm]
                if not any(_int_field(r, "round", ctx) != 0 for r in arm_rows):
                    problems.append(f"{where} arm {arm}: {'only warm-up rows' if arm_rows else 'missing'}")
                    continue
                agg = aggregate_arm(arm_rows, TIER1_VALUE_FIELDS, ctx)
                if agg["status"] != "ok":
                    problems.append(f"{where} arm {arm}: {agg['status']}")
                    continue
                aggs[arm] = agg
            extra = sorted({r["arm"].strip() for r in rows} - set(arms))
            if extra:
                problems.append(f"{where}: arm(s) {', '.join(extra)} feed no core table")
            out[table][(case, th)] = aggs
    req_keys = {(case, th, 0, "warm") for reqs in required.values() for _s, case, th, _a, _m in reqs}
    for suite in CORE_SUITE_ARMS:
        problems.extend(f"{suite}: {key} feeds no core table" for key in sorted(side.get(suite, {})) if key not in req_keys)
    if problems:
        sys.exit("--tier1-only: the Tier 1 rows do not cover the core tables:\n  " + "\n  ".join(problems))
    if len(labels) != 1:
        sys.exit(f"--tier1-only: the core tables' rows come from several --tier1 labels {sorted(labels)} (one run set)")
    label = labels.pop()
    if not is_commit_prefix(label, losat_commit):
        sys.exit(f"--tier1-only: --tier1 label {label!r} is not a prefix of --losat-commit {losat_commit!r} "
                 f"(the captions of Fig 1 and Fig 6 name losat_commit as the build of these rows)")
    return out, label, used


def _run_records(agg: dict[str, object], ctx: str, hashed: bool = True) -> list[RunRecord]:
    """(wall s, max RSS MiB, sha16) of an ok arm's counted rounds, like the J2 loader; hashed: sha16 0 (the runner
    hashed nothing) becomes '' (not a hash)."""
    out: list[RunRecord] = []
    for r in agg["rows"]:
        wall = _float_or_none(r["wall_s"], "wall_s", ctx)
        if wall is None:
            sys.exit(f"missing wall_s in an ok round of {ctx}")
        out.append((wall, _int_field(r, "maxrss_kb", ctx) / 1024.0, hashed_sha16(r) if hashed else row_sha16(r)))
    return out


def build_standard_tier1(core: dict[tuple[str, int], CoreArms]) -> list[dict[str, object]]:
    """standard_workloads.tsv from Suite A (12 modes x 1/16 threads, -db). At 16 threads LOSAT's output is compared
    with the 1-thread NCBI output too (same_as_ncbi_n1), in every mode."""
    rows: list[dict[str, object]] = []
    for group, cid, prog, task, label, *_j2 in MODES_ORDER:
        short_desc, qdesc, sdesc, opts = SUITE_A_DESC[cid]
        case = f"A_{cid}"
        nc1 = _run_records(core[(case, 1)]["ncbi"], f"{case} threads=1 ncbi")
        for th in CORE_THREADS:
            arms = core[(case, th)]
            progs = {r["program"].strip() for a in arms.values() for r in a["rows"]}
            if progs != {prog}:
                sys.exit(f"{case} threads={th}: program {sorted(progs)}, expected {prog}")
            rows.append(make_standard_row(
                group=group, cid=cid, prog=prog, task=task, label=label, short_desc=short_desc, th=th, qdesc=qdesc,
                sdesc=sdesc, target="-db", opts=opts,
                lo_list=_run_records(arms["losat"], f"{case} threads={th} losat"),
                nc_list=_run_records(arms["ncbi"], f"{case} threads={th} ncbi"), v0_list=[],
                ncbi_n1_sha={x[2] for x in nc1} if th > 1 else None, exact=True,
            ))
    return rows


def make_utility_row(
    cid: str, label: str, short_desc: str, lo: list[RunRecord], nc: list[RunRecord], exact: bool = False,
) -> dict[str, object]:
    """One utilities.tsv row (1 thread); sha16 as the runner wrote it (0 = not hashed, makeblastdb)."""
    s_dp, m_dp = _sec_dp(exact), _mib_dp(exact)
    if not lo or not nc:
        sys.exit(f"missing utility runs for {cid} t=1")
    lo_w = statistics.median(x[0] for x in lo)
    nc_w = statistics.median(x[0] for x in nc)
    lo_m = statistics.median(x[1] for x in lo)
    nc_m = statistics.median(x[1] for x in nc)
    return {
        "case": cid,
        "label": label,
        "short_desc": short_desc,
        "threads": 1,
        "losat_wall_s": round(lo_w, s_dp),
        "ncbi_wall_s": round(nc_w, s_dp),
        "speedup": round(nc_w / lo_w, 4),
        "losat_rss_mib": round(lo_m, m_dp),
        "ncbi_rss_mib": round(nc_m, m_dp),
        "mem_reduction": round(nc_m / lo_m, 4),
        "losat_sha16": require_single_sha16([x[2] for x in lo], f"utility {cid} LOSAT t=1"),
        "ncbi_sha16": require_single_sha16([x[2] for x in nc], f"utility {cid} NCBI t=1"),
        "runs": len(lo),
    }


def build_utilities_tier1(core: dict[tuple[str, int], CoreArms]) -> list[dict[str, object]]:
    """utilities.tsv from Suite C (catalog order, 1 thread); the short_desc names the row's query_seqs."""
    rows: list[dict[str, object]] = []
    for case, (label, short_desc, n_seqs) in SUITE_C_CASES.items():
        arms = core[(case, 1)]
        seqs = {_int_field(r, "query_seqs", case) for a in arms.values() for r in a["rows"]}
        if seqs != {n_seqs}:
            sys.exit(f"{case}: query_seqs {sorted(seqs)} but utilities.tsv names {n_seqs} ({short_desc!r})")
        rows.append(make_utility_row(case.removeprefix("C_"), label, short_desc,
                                     _run_records(arms["losat"], f"{case} losat", hashed=False),
                                     _run_records(arms["ncbi"], f"{case} ncbi", hashed=False), exact=True))
    return rows


def make_wasm_row(
    case: str, mode_label: str, th: int, commit: str, nat: float, was: float, ncbi: float | None,
    native_mib: object, wasm_mib: object, ncbi_mib: object, exact: bool = False,
) -> dict[str, object]:
    """One webassembly.tsv row: native = LOSAT, wasm = the Wasm build run at both thread counts, ncbi optional."""
    s_dp = _sec_dp(exact)
    return {
        "case": case,
        "mode_label": mode_label,
        "threads": th,
        "commit": commit,
        "native_s": round(nat, s_dp),
        "wasm_s": round(was, s_dp),
        "ncbi_s": round(ncbi, s_dp) if ncbi is not None else "",
        "native_speedup": round(ncbi / nat, 4) if ncbi is not None else "",
        "wasm_speedup": round(ncbi / was, 4) if ncbi is not None else "",
        "wasm_overhead": round(was / nat, 4),
        "wasm_pct_of_native": round(100.0 * nat / was, 1),
        "native_mib": native_mib,
        "wasm_mib": wasm_mib,
        "ncbi_mib": ncbi_mib,
        "note": f"commit_{commit}",
    }


def build_webassembly_tier1(
    core: dict[tuple[str, int], CoreArms], label: str, suite_a: dict[tuple[str, int], CoreArms],
) -> list[dict[str, object]]:
    """webassembly.tsv from Suite G1: losat -> native, wasm_threads -> wasm, ncbi; wasm_serial (1 thread) -> the
    added columns wasm_serial_s / wasm_serial_mib; ncbi_source / native_ratio_suite_a (_g1_ncbi_source; suite_a =
    the standard_workloads core rows, Suite A of the same run); runs = counted rounds, native/wasm/ncbi."""
    s_dp, m_dp = _sec_dp(True), _mib_dp(True)
    rows: list[dict[str, object]] = []
    for cid in SUITE_G1_IDS:
        for th in CORE_THREADS:
            case = f"G1_{cid}"
            med = {a: (statistics.median(x[0] for x in rr), statistics.median(x[1] for x in rr))
                   for a, rr in ((a, _run_records(agg, f"{case} threads={th} {a}")) for a, agg in core[(case, th)].items())}
            row = make_wasm_row(cid, MODE_SPEC[STANDARD_GRID_MODE[cid]][4], th, label, med["losat"][0],
                                med["wasm_threads"][0], med["ncbi"][0], round(med["losat"][1], m_dp),
                                round(med["wasm_threads"][1], m_dp), round(med["ncbi"][1], m_dp), exact=True)
            serial = med.get("wasm_serial")
            row["wasm_serial_s"] = round(serial[0], s_dp) if serial else ""
            row["wasm_serial_mib"] = round(serial[1], m_dp) if serial else ""
            row["ncbi_source"], row["native_ratio_suite_a"] = _g1_ncbi_source(
                core[(case, th)]["ncbi"]["rows"], suite_a.get((f"A_{cid}", th)), med["losat"][0], f"A_{cid}",
                f"{case} threads={th} ncbi")
            row["runs"] = "/".join(str(core[(case, th)][a]["rounds"]) for a in ("losat", "wasm_threads", "ncbi"))
            rows.append(row)
    return rows


# note of a G1 NCBI row the runner copied from Suite A (run_tier1_bench.py g1_reused_row; MAN DECISIONS 49)
G1_REUSE_NOTE = re.compile(r"reused_same_run:([^:]+):(A_[a-z0-9]+):r([0-9]+)\(losat_ratio=([0-9]+\.[0-9]{4})\)")


def _g1_ncbi_source(
    nc_rows: list[dict[str, str]], a_arms: CoreArms | None, g1_losat_s: float, a_case: str, ctx: str,
) -> tuple[str, object]:
    """Where a G1 (case, threads)'s counted NCBI rounds come from, as webassembly.tsv (ncbi_source,
    native_ratio_suite_a): ('g1_runs', '') = NCBI rounds of this suite, not copied; ('suite_a_same_run', ratio) = the runner
    copied the NCBI rounds of a_case at the same threads in this run (note reused_same_run:<file>:<a_case>:r<k>
    (losat_ratio=<x>)), ratio = G1 / Suite A native LOSAT median wall, recomputed here from both tables' counted rows
    (a_arms = Suite A's arms at those threads). Exits on a mix of reused and measured rounds, a malformed note, a note
    naming another case or round, a reused row whose wall_s, maxrss_kb or sha16 differs from the Suite A NCBI row of
    its round (so Fig 5's NCBI values are the standard searches'), or a note ratio more than its rounding away from the recomputed
    one."""
    notes = [str(r.get("note") or "") for r in nc_rows]
    reused = [n.startswith("reused_same_run:") for n in notes]
    if not any(reused):
        return "g1_runs", ""
    if not all(reused):
        sys.exit(f"{ctx}: ncbi rounds mix reused Suite A rows and rounds measured in the G1 lane: {notes}")
    if a_arms is None or "ncbi" not in a_arms or "losat" not in a_arms:
        sys.exit(f"{ctx}: ncbi rounds reused from {a_case}, which has no ok ncbi and losat arms at these threads")
    a_nc = {_int_field(r, "round", f"{a_case} ncbi"): r for r in a_arms["ncbi"]["rows"]}
    a_losat_s = statistics.median(x[0] for x in _run_records(a_arms["losat"], f"{a_case} losat ({ctx})"))
    ratio = g1_losat_s / a_losat_s
    for r, n in zip(nc_rows, notes):
        m = G1_REUSE_NOTE.fullmatch(n)
        if m is None:
            sys.exit(f"{ctx}: malformed reuse note {n!r}")
        k = _int_field(r, "round", ctx)
        if m.group(2) != a_case or int(m.group(3)) != k:
            sys.exit(f"{ctx} round {k}: reuse note {n!r} names {m.group(2)} r{m.group(3)}, expected {a_case} r{k}")
        src = a_nc.get(k)
        if src is None:
            sys.exit(f"{ctx} round {k}: reused from {a_case}, which has no counted ncbi round {k}")
        diff = [f"{c} {r.get(c)!r} vs {src.get(c)!r}" for c in ("wall_s", "maxrss_kb", "sha16")
                if (r.get(c) or "").strip() != (src.get(c) or "").strip()]
        if diff:
            sys.exit(f"{ctx} round {k}: reused row differs from {a_case} ncbi round {k}: {'; '.join(diff)}")
        if not abs(float(m.group(4)) - ratio) <= 5e-5 + 1e-9:
            sys.exit(f"{ctx} round {k}: note losat_ratio={m.group(4)}, but G1 / {a_case} native LOSAT median wall "
                     f"= {g1_losat_s} / {a_losat_s} = {ratio:.6f}")
    return "suite_a_same_run", round(ratio, 6)


def _gen_sha(recs: list[RunRecord], required: bool, ctx: str) -> str:
    """The one output sha16 of an arm's runs; '' when one is missing (J2), exit when required (Tier 1) or differing."""
    shas = {x[2] for x in recs}
    if len(shas) > 1 and "" not in shas:
        sys.exit(f"sha16 differs across runs for {ctx}: {sorted(shas)}")
    if "" in shas or not shas:
        if required:
            sys.exit(f"missing or empty sha16 for {ctx} (sha16 0 = output not hashed)")
        return ""
    return next(iter(shas))


def make_generation_row(
    *, case: str, mode: str, threads: int, form: str, v010: list[RunRecord], ncbi_arm: str, ncbi: list[RunRecord],
    ncbi_subj: list[RunRecord] | None, losat: list[RunRecord], parity_arm: str, comparable: bool, run_set: str,
    sha_required: bool, exact: bool = False,
) -> dict[str, object]:
    """One generations.tsv row (Fig 6). Values are rounded as in make_standard_row (exact as there), so J2
    rows equal standard_workloads.tsv's. ncbi_arm is the plotted NCBI arm; ncbi_subj the -subject arm kept beside it
    (None: none was run). Parity of v0.1.0 and LOSAT against parity_arm, one of these two: same_as_ncbi / diff;
    subject_vs_db when not comparable (J2_NCBI_DB_CASES); '' when a sha16 is missing."""
    ctx = f"generations {case} threads={threads}"
    nc_arms = {ncbi_arm: ncbi, **({} if ncbi_subj is None else {"ncbi_subj": ncbi_subj})}
    for arm, recs in (("v010", v010), *nc_arms.items(), ("losat", losat)):
        if not recs:
            sys.exit(f"missing {arm} runs for {ctx}")
    nc_sha = {a: _gen_sha(recs, sha_required, f"{ctx} {a}") for a, recs in nc_arms.items()}[parity_arm]

    def parity(recs: list[RunRecord], arm: str) -> str:
        sha = _gen_sha(recs, sha_required, f"{ctx} {arm}")
        if not comparable:
            return "subject_vs_db"
        return "" if not sha or not nc_sha else ("same_as_ncbi" if sha == nc_sha else "diff")

    def wall(recs: list[RunRecord] | None) -> object:
        return round(statistics.median(x[0] for x in recs), _sec_dp(exact)) if recs else ""

    def mib(recs: list[RunRecord] | None) -> object:
        return round(statistics.median(x[1] for x in recs), _mib_dp(exact)) if recs else ""

    spec = MODE_SPEC[mode]
    return {
        "case": case, "mode_label": spec[4], "program": spec[2], "task": spec[3], "threads": threads, "form": form,
        "v010_wall_s": wall(v010), "v010_rss_mib": mib(v010), "ncbi_arm": ncbi_arm,
        "ncbi_wall_s": wall(ncbi), "ncbi_rss_mib": mib(ncbi), "ncbi_subj_wall_s": wall(ncbi_subj),
        "ncbi_subj_rss_mib": mib(ncbi_subj), "losat_wall_s": wall(losat), "losat_rss_mib": mib(losat),
        "parity_arm": parity_arm, "v010_parity": parity(v010, "v010"), "losat_parity": parity(losat, "losat"),
        "runs": f"{len(v010)}/{len(ncbi)}/{len(losat)}", "run_set": run_set,
    }


def build_generations_tier1(core: dict[tuple[str, int], CoreArms], label: str) -> list[dict[str, object]]:
    """generations.tsv from Suite G2: v0.1.0 and LOSAT ran -subject. BLAST+ is plotted with -db (ncbi_db): with -subject
    it runs all four modes on one thread, and tblastx is another search besides (GENERATION_PARITY_ARM); those times are
    kept as ncbi_subj_* (MAN DECISIONS 60)."""
    rows: list[dict[str, object]] = []
    for mode in (m for m in V22_MODE_ORDER if m in GENERATION_MODES):
        case = f"G2_{MODE_SPEC[mode][1]}"
        for th in CORE_THREADS:
            arms = core[(case, th)]
            forms = {r["form"].strip() for a in arms.values() for r in a["rows"]}
            if forms != {"subject"}:
                sys.exit(f"{case} threads={th}: form {sorted(forms)}, expected subject (v0.1.0 has no -db)")
            rec = {a: _run_records(agg, f"{case} threads={th} {a}") for a, agg in arms.items()}
            rows.append(make_generation_row(
                case=case, mode=mode, threads=th, form="subject", v010=rec["v010"], ncbi_arm="ncbi_db",
                ncbi=rec["ncbi_db"], ncbi_subj=rec["ncbi_subj"], losat=rec["losat"],
                parity_arm=GENERATION_PARITY_ARM[mode], comparable=True, run_set=f"tier1_v22@{label}",
                sha_required=True, exact=True,
            ))
    return rows


def standard_run_set(threads: int, losat_commit: str) -> str:
    """Run set of a committed standard (J2 / bench-v020-ext) run: J2 1-thread perf stat, ext 2/4/8 threads, J2 16."""
    return f"{'j2_n1_perfstat' if threads == 1 else 'j2_n16' if threads == 16 else 'ext_n1'}@{losat_commit}"


def main() -> int:
    base = Path(os.environ.get("LOSAT_BASELINES_DIR", Path.home() / "losat-baselines"))
    ap = argparse.ArgumentParser()
    ap.add_argument("--j2-dir", type=Path, default=base / "release-v020-20261025/work/j-speed/results2")
    ap.add_argument("--ext-dir", type=Path, default=base / "release-v020-20261025/work/bench-v020-ext/results")
    ap.add_argument("--toolmt", type=Path, default=base / "tool-mt-20261116/results/toolmt.json")
    ap.add_argument("--dt-dir", type=Path, default=base / "dropin-survey-20261029/perf/ws_results")
    ap.add_argument("--wasm-csv", type=Path, default=base / "v020-board-20261030/compact/data/wasm_scale.csv")
    ap.add_argument("--ur50-main", type=Path, default=base / "bench-ur50-20261014/logs/summary_main.tsv")
    ap.add_argument("--ur50-losat", type=Path, default=base / "bench-buildpolicy-20261014/logs_ws/bp16_summary.tsv")
    ap.add_argument("--ur50-mmseqs-noidx", type=Path, default=base / "bench-buildpolicy-20261014/logs_ws/summary.tsv")
    ap.add_argument("--ur50-mmseqs-idx", type=Path, default=base / "bench-buildpolicy-20261014/logs_ws/b3i.txt")
    ap.add_argument("--ur50-recall-q100", type=Path, default=base / "bench-buildpolicy-20261014/logs_ws/recall_q100.txt")
    ap.add_argument("--ur50-recall-q1000", type=Path, default=base / "bench-buildpolicy-20261014/logs_ws/recall_q1000.txt")
    ap.add_argument("--silva-tsv", type=Path, default=base / "bench-silva-20261031/logs_ws/summary_timed.tsv")
    ap.add_argument("--silva-state", type=Path, default=base / "bench-silva-20261031/STATE.md")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent.parent / "snapshot")
    ap.add_argument("--losat-commit", default="93ca2f652617acac09d416c28c293cc8a1a501d1")
    ap.add_argument("--uniref50-losat-commit", default="995281681")
    ap.add_argument("--silva-losat-commit", default="dde737f18")
    ap.add_argument("--losat-version", default="0.2.0")
    ap.add_argument("--wasm-paired", action="store_true")
    ap.add_argument("--wasm-derived-from", default="6a0a8719")
    ap.add_argument("--tier1", action="append", default=[], metavar="LABEL=PATH",
                    help="Spec v2.0/v2.2 Tier 1 rows (LABEL = build label); earlier files win per case key (with "
                         "--tier1-only a later file may repeat a key only with the same rows)")
    ap.add_argument("--suite-e", action="append", default=[], metavar="LABEL=PATH",
                    help="Suite E whole-tool raw rows (LABEL = build label); earlier files win per case")
    ap.add_argument("--subset-builds", action="append", type=Path, default=[], help="nested DB subset builds TSV")
    ap.add_argument("--manifest", type=Path, help="Spec v2.2 MANIFEST.tsv (required with --tier1)")
    ap.add_argument("--scop-tsv", type=Path, help="SCOPe40 F1_scop_blastp.tsv for scop_auc1.tsv")
    ap.add_argument("--scop-sha256", default=SCOP_SHA256, help="expected sha256 of --scop-tsv")
    ap.add_argument("--provisional-label", help="written to metadata.json provisional_label (pilot builds)")
    ap.add_argument("--memory-limit", action="append", default=[], metavar="LABEL=DIR",
                    help="memory-limit runs (memlimit.py DIR/*.jsonl, LABEL = build label) for memory_limit.tsv; "
                         "repeatable: round 1 first, then the repeat rounds")
    ap.add_argument("--tool-memory-limit", metavar="LABEL=DIR",
                    help="published tools under a memory limit (pipe_memlimit.py DIR/*.jsonl, LABEL = build label) for "
                         "whole_tool_memory_limit.tsv; needs --suite-e")
    ap.add_argument("--only", choices=["memory_limit", "whole_tool_memory_limit"],
                    help="write only this table and its metadata.json entries into --out, leaving the rest as it is")
    ap.add_argument("--tier1-only", action="store_true",
                    help="build every table from this run set's files only (--tier1, --suite-e, --subset-builds, "
                         "--scop-tsv, --manifest), never from J2 / ext / wasm CSV / toolmt / drop-in / 2026-10-14 "
                         "UniRef50 / 2026-10-31 SILVA rows; every planned Tier 1 (case, threads, arm) needs counted "
                         "rows and every row must carry the --losat-commit build")
    args = ap.parse_args()
    if args.only:
        return write_only(ap, args, base)
    ml_specs = [parse_label_dir(s, "--memory-limit") for s in args.memory_limit]
    tl_label, tl_dir = parse_label_dir(args.tool_memory_limit, "--tool-memory-limit") if args.tool_memory_limit else ("", None)
    tl_files = sorted(tl_dir.glob("*.jsonl")) if tl_dir is not None else []

    if args.tier1_only:
        refused = [f"--{o.replace('_', '-')}" for o in TIER1_ONLY_REFUSED if getattr(args, o) != ap.get_default(o)]
        if refused:
            sys.exit(f"--tier1-only reads no older-build input; drop {', '.join(refused)}")
        missing = [opt for opt, given in (
            ("--tier1", bool(args.tier1)), ("--suite-e", bool(args.suite_e)), ("--subset-builds", bool(args.subset_builds)),
            ("--manifest", args.manifest is not None), ("--scop-tsv", args.scop_tsv is not None),
        ) if not given]
        if missing:
            sys.exit(f"--tier1-only needs {', '.join(missing)} (every table comes from this run set's files)")
        if re.fullmatch(r"[0-9a-f]{40}", args.losat_commit) is None:
            sys.exit(f"--tier1-only needs --losat-commit as the full 40-hex sha, not {args.losat_commit!r}")
    # old_inputs: the build reads the committed older-build inputs (J2, ext, wasm CSV, toolmt, drop-in, 10-14 UniRef50,
    # 10-31 SILVA); --tier1-only reads none of them
    old_inputs = not args.tier1_only
    wasm_derived_from = args.wasm_derived_from.strip()
    if not (args.wasm_paired or args.tier1_only) and not wasm_derived_from:
        sys.exit("--wasm-derived-from must be non-empty unless --wasm-paired is set")

    tier1_specs = [parse_label_path(s, "--tier1") for s in args.tier1]
    suite_e_specs = [parse_label_path(s, "--suite-e") for s in args.suite_e]
    if tier1_specs and args.manifest is None:
        sys.exit("--tier1 needs --manifest")
    if (args.manifest is not None or args.subset_builds) and not tier1_specs:
        sys.exit("--manifest and --subset-builds are used only with --tier1")
    v22_paths = [
        *(p for _, p in tier1_specs), *(p for _, p in suite_e_specs), *args.subset_builds,
        *([args.manifest] if args.manifest is not None else []), *([args.scop_tsv] if args.scop_tsv is not None else []),
    ]
    for req in v22_paths:
        if not req.is_file():
            sys.exit(f"missing completed input file: {req}")
    if args.scop_tsv is not None:
        scop_sha = sha256_file(args.scop_tsv)
        if scop_sha != args.scop_sha256:
            sys.exit(f"sha256 of {args.scop_tsv} is {scop_sha}, expected {args.scop_sha256}")
    ml_label, ml_rounds, ml_files = load_memory_limit_rounds(ml_specs) if ml_specs else ("", [], [])
    if ml_specs and args.tier1_only and not is_commit_prefix(ml_label, args.losat_commit):
        sys.exit(f"--tier1-only: --memory-limit label {ml_label!r} is not a prefix of --losat-commit {args.losat_commit!r}")
    if tl_dir is not None and not suite_e_specs:
        sys.exit("--tool-memory-limit needs --suite-e")
    if tl_dir is not None and args.tier1_only and not is_commit_prefix(tl_label, args.losat_commit):
        sys.exit(f"--tier1-only: --tool-memory-limit label {tl_label!r} is not a prefix of --losat-commit {args.losat_commit!r}")
    tier1: Tier1Keyed = {}
    heur_v22: dict[str, Tier1Keyed] = {s: {} for s in HEURISTIC_SUITE_ARMS}
    skipped_suites: dict[str, int] = {}
    if tier1_specs:
        tier1, skipped_suites, heur_v22 = load_tier1(tier1_specs, core=args.tier1_only)
    core_rows: dict[str, dict[tuple[str, int], CoreArms]] = {}
    core_label = ""
    core_used: dict[str, list[tuple[str, Path]]] = {}
    if args.tier1_only:
        check_tier1_plan(tier1, heur_v22)
        core_rows, core_label, core_used = load_core(tier1, heur_v22, args.losat_commit)
        check_one_build(tier1_specs, suite_e_specs, tier1, heur_v22, args.scop_tsv, args.losat_commit,
                        args.losat_version)
    # the wasm CSV feeds only webassembly.tsv, which --tier1-only builds from Suite G1 rows
    wasm_csv_paths = [args.wasm_csv] if old_inputs else []
    # Spec v2.2 Suite F2 / F4 rows, when given, replace the 2026-10-14 UniRef50 summaries (not read then) and the
    # 2026-10-31 SILVA timings (still read without --tier1-only: vsearch fallback, NCBI 1-thread reference, overlap;
    # see the builders).
    f2_v22, f4_v22 = heur_v22["suite_f2"], heur_v22["suite_f4"]

    dt_source_paths = [args.toolmt, *(args.dt_dir / f"{tag}.tsv" for tag in DT_TAGS)] if old_inputs else []
    j_n16_path = args.j2_dir / "n16/runs.tsv"
    j_n1_paths = sorted((args.j2_dir / "n1").glob("perfstat_*.tsv")) if old_inputs else []
    j_inputs_path = args.j2_dir / "inputs.tsv"
    ext_n0_path = args.ext_dir / "n0.tsv"
    ext_n1_path = args.ext_dir / "n1.tsv"
    ext_inputs_path = args.ext_dir / "inputs_ext.tsv"
    ext_bp_path = args.ext_dir / "bp_db_parity.tsv"
    dt_sha_paths = [args.dt_dir / f"{tag}_sha.txt" for tag in DT_TAGS] if old_inputs else []
    heur_paths = [] if not old_inputs else [
        *([] if f2_v22 else [
            args.ur50_main,
            args.ur50_losat,
            args.ur50_mmseqs_noidx,
            args.ur50_mmseqs_idx,
            args.ur50_recall_q100,
            args.ur50_recall_q1000,
        ]),
        args.silva_tsv,
        args.silva_state,
    ]

    old_paths = [j_n16_path, j_inputs_path, ext_n0_path, ext_n1_path, ext_inputs_path, ext_bp_path] if old_inputs else []
    for req in (*old_paths, *dt_source_paths, *dt_sha_paths, *wasm_csv_paths, *heur_paths):
        if not req.is_file():
            sys.exit(f"missing completed input file: {req}")
    if old_inputs and not j_n1_paths:
        sys.exit(f"missing completed input files: {args.j2_dir / 'n1'}/perfstat_*.tsv")

    input_files = [
        *([j_n16_path, *j_n1_paths, j_inputs_path, ext_n0_path, ext_n1_path, ext_inputs_path, ext_bp_path]
          if old_inputs else []),
        *wasm_csv_paths, *dt_source_paths, *dt_sha_paths, *heur_paths, *v22_paths, *ml_files, *tl_files,
    ]
    input_checksums = collect_input_checksums(input_files, base)

    toolmt_list = json.loads(args.toolmt.read_text(encoding="utf-8")) if old_inputs else []
    dt_rows = build_downstream_tools(toolmt_list, args.dt_dir) if old_inputs else []
    large_rows = build_large_workflows(toolmt_list) if old_inputs else []
    f2_info: dict[str, object] = {}
    f4_info: dict[str, object] = {}
    if f2_v22:
        ur50_rows, f2_info = build_vs_heuristics_uniref50_v22(f2_v22)
    else:
        ur50_rows = build_vs_heuristics_uniref50(
            args.ur50_main, args.ur50_losat, args.ur50_mmseqs_noidx, args.ur50_mmseqs_idx,
            args.ur50_recall_q100, args.ur50_recall_q1000, args.uniref50_losat_commit,
        )
    if f4_v22:
        silva_rows, f4_info = build_vs_heuristics_silva_v22(
            f4_v22, args.silva_tsv if old_inputs else None, args.silva_state if old_inputs else None)
    else:
        silva_rows = build_vs_heuristics_silva(args.silva_tsv, args.silva_state, args.silva_losat_commit)

    def _to_run_record(row: dict[str, str]) -> RunRecord:
        return (float(row["wall_s"]), int(row["maxrss_kb"]) / 1024.0, row_sha16(row))

    def _load_ext_bucket(path: Path, tag: str) -> dict[tuple[str, int, str], list[RunRecord]]:
        bucket: dict[tuple[str, int, str], list[RunRecord]] = defaultdict(list)
        for row in read_tsv(path):
            if row["round"] == "0":
                continue
            if int(row["rc"]) != 0:
                sys.exit(f"ext {tag} rc != 0: {row}")
            bucket[(row["case"], int(row["threads"]), row["arm"])].append(_to_run_record(row))
        return bucket

    j_n16: dict[tuple[str, str], list[RunRecord]] = defaultdict(list)
    for r in (read_tsv(j_n16_path) if old_inputs else []):
        if r["round"] == "0":
            continue
        if int(r["rc"]) != 0:
            sys.exit(f"J2 n16 rc != 0: {r}")
        j_n16[(r["case"], r["arm"])].append(_to_run_record(r))

    j_n1: dict[tuple[str, str], list[RunRecord]] = defaultdict(list)
    j_n1_timeouts: set[tuple[str, str]] = set()
    for p in j_n1_paths:
        for r in read_tsv(p):
            if r.get("rc") == "124" or (r.get("rc") is None and r.get("user_s") == "124"):
                j_n1_timeouts.add((r["case"], r["arm"]))
                continue
            if int(r["rc"]) != 0:
                sys.exit(f"J2 n1 rc != 0: {r}")
            j_n1[(r["case"], r["arm"])].append(_to_run_record(r))

    ext_n0 = _load_ext_bucket(ext_n0_path, "n0") if old_inputs else {}
    ext_n1 = _load_ext_bucket(ext_n1_path, "n1") if old_inputs else {}

    std_rows: list[dict[str, object]] = []
    gen_rows: list[dict[str, object]] = []
    if args.tier1_only:
        std_rows = build_standard_tier1(core_rows["standard_workloads"])
        gen_rows = build_generations_tier1(core_rows["generations"], core_label)
    else:
        for group, cid, prog, task, label, short_desc, qdesc, sdesc, target, opts in MODES_ORDER:
            is_ext = cid in ("psi", "rps", "rpstbn")
            for th in (1, 16):
                if not is_ext:
                    lo_list = j_n1.get((cid, "cp"), []) if th == 1 else j_n16.get((cid, "cp"), [])
                    nc_list = j_n1.get((cid, "ncbi"), []) if th == 1 else j_n16.get((cid, "ncbi"), [])
                    v0_list = j_n1.get((cid, "v010"), []) if th == 1 else j_n16.get((cid, "v010"), [])
                else:
                    src = ext_n0 if th == 1 else ext_n1
                    lo_list = src.get((cid, th, "cp"), [])
                    nc_list = src.get((cid, th, "ncbi"), [])
                    v0_list = []

                ncbi_n1_sha = (
                    {x[2] for x in ext_n0[(cid, 1, "ncbi")]}
                    if cid in ("rps", "rpstbn") and th == 16
                    else None
                )
                std_rows.append(
                    make_standard_row(
                        group=group, cid=cid, prog=prog, task=task, label=label, short_desc=short_desc,
                        th=th, qdesc=qdesc, sdesc=sdesc, target=target, opts=opts,
                        lo_list=lo_list, nc_list=nc_list, v0_list=v0_list,
                        is_ncbi_timeout=(cid, "ncbi") in j_n1_timeouts,
                        subject_vs_db=cid in J2_NCBI_DB_CASES,
                        ncbi_n1_sha=ncbi_n1_sha,
                    )
                )
                if not is_ext and target == "-subject":
                    db_cid = f"{cid}_db"
                    db_lo = (j_n1 if th == 1 else j_n16).get((db_cid, "cp"), [])
                    db_nc = (j_n1 if th == 1 else j_n16).get((db_cid, "ncbi"), [])
                    if db_lo and db_nc:
                        std_rows.append(
                            make_standard_row(
                                group=group, cid=db_cid, prog=prog, task=task, label=f"{label} (-db)",
                                short_desc=short_desc, th=th, qdesc=qdesc, sdesc=sdesc, target="-db",
                                opts=opts, lo_list=db_lo, nc_list=db_nc, v0_list=[],
                            )
                        )

        # generations.tsv (Fig 6) from the same J2 arms: v0.1.0 (v010), NCBI (ncbi, which ran -db), LOSAT (cp)
        for _group, cid, _prog, task, _label, _sd, _qd, _sdesc, target, _opts in MODES_ORDER:
            if task not in GENERATION_MODES:
                continue
            for th in CORE_THREADS:
                src = j_n1 if th == 1 else j_n16
                gen_rows.append(make_generation_row(
                    case=cid, mode=task, threads=th, form=target.lstrip("-"), v010=src.get((cid, "v010"), []),
                    ncbi_arm="j2_ncbi", ncbi=src.get((cid, "ncbi"), []), ncbi_subj=None,
                    losat=src.get((cid, "cp"), []), parity_arm="j2_ncbi", comparable=cid not in J2_NCBI_DB_CASES,
                    run_set=standard_run_set(th, args.losat_commit), sha_required=False,
                ))

    std_fields = list(std_rows[0].keys())

    if args.tier1_only:
        util_rows = build_utilities_tier1(core_rows["utilities"])
    else:
        util_rows = [
            make_utility_row(cid, label, short_desc, ext_n0[(cid, 1, "cp")], ext_n0[(cid, 1, "ncbi")])
            for cid, label, short_desc in (
                ("mkdb_16s", "makeblastdb (nucl)", "28k 16S rRNA seqs"),
                ("mkdb_sprot", "makeblastdb (prot)", "576k Swiss-Prot seqs"),
                ("rpsbproc", "rpsbproc", "4,300 E. coli XML vs CDD"),
            )
        ]

    # (panel, case, x_value) -> unrounded (LOSAT, NCBI) MiB of each scaling.tsv row, for the v2.2 views' mem_share_pct
    sc_raw_mib: dict[tuple[str, str, object], tuple[float, float]] = {}

    def _scaling_row(
        panel: str, cid: str, x_val: object, x_lbl: str, cache: str,
        lo_w: float, nc_w: float, sp: float, lo_m: float, nc_m: float,
    ) -> dict[str, object]:
        sc_raw_mib[(panel, cid, x_val)] = (lo_m, nc_m)
        return {
            "panel": panel, "case": cid, "x_value": x_val, "x_label": x_lbl, "cache": cache,
            "losat_wall_s": round(lo_w, 3), "ncbi_wall_s": round(nc_w, 3),
            "speedup": round(sp, 4),
            "losat_rss_mib": round(lo_m, 2), "ncbi_rss_mib": round(nc_m, 2),
        }

    def _median_scaling_row(
        panel: str, cid: str, x_val: object, x_lbl: str, lo: list[RunRecord], nc: list[RunRecord],
    ) -> dict[str, object]:
        if not lo or not nc:
            sys.exit(f"missing {panel} scaling runs for {cid}")
        lo_w, nc_w = statistics.median(x[0] for x in lo), statistics.median(x[0] for x in nc)
        lo_m, nc_m = statistics.median(x[1] for x in lo), statistics.median(x[1] for x in nc)
        return _scaling_row(panel, cid, x_val, x_lbl, "warm", lo_w, nc_w, nc_w / lo_w, lo_m, nc_m)

    # scaling.tsv and the committed standard grid / db-size anchors: older-build inputs only (not with --tier1-only)
    sc_rows = []
    # run set of each threads-panel point: J2 1-thread perf stat runs, bench-v020-ext 2/4/8 threads, J2 16 threads
    grid_run_set: dict[tuple[str, int], str] = {}
    for cid in (("bn", "bp", "tbn") if old_inputs else ()):
        for th in (1, 2, 4, 8, 16):
            lo = j_n1[(cid, "cp")] if th == 1 else (j_n16[(cid, "cp")] if th == 16 else ext_n1[(cid, th, "cp")])
            nc = j_n1[(cid, "ncbi")] if th == 1 else (j_n16[(cid, "ncbi")] if th == 16 else ext_n1[(cid, th, "ncbi")])
            sc_rows.append(_median_scaling_row("threads", cid, th, str(th), lo, nc))
            grid_run_set[(cid, th)] = standard_run_set(th, args.losat_commit)
    for cid, qn in ((("m2_1e4", 10000), ("m2_1e5", 100000), ("m2_1e6", 1000000)) if old_inputs else ()):
        sc_rows.append(
            _median_scaling_row("query_size", cid, qn, f"{qn:,}", ext_n1[(cid, 16, "cp")], ext_n1[(cid, 16, "ncbi")])
        )

    inputs_ext = {r["case"]: r for r in read_tsv(ext_inputs_path)} if old_inputs else {}
    tm_by_case = {str(r["case"]): r for r in toolmt_list}

    def _db_mb(inp_key: str) -> float:
        return round(parse_disk_bytes(inputs_ext, inp_key) / 1e6, 4)

    def _std_view(sc_row: dict[str, object], build: str, **head: object) -> dict[str, object]:
        """A committed standard run (one scaling.tsv row) as a v2.2 VIEW row; mem_share_pct from the unrounded MiB."""
        lo_m, nc_m = sc_raw_mib[(str(sc_row["panel"]), str(sc_row["case"]), sc_row["x_value"])]
        return {
            **head, "cache": sc_row["cache"], "ncbi_status": "ok", "losat_status": "ok",
            "ncbi_wall_s": sc_row["ncbi_wall_s"], "losat_wall_s": sc_row["losat_wall_s"],
            "ncbi_rss_mib": sc_row["ncbi_rss_mib"], "losat_rss_mib": sc_row["losat_rss_mib"],
            "ncbi_anon_mib": "", "losat_anon_mib": "", "same_output": "", "speedup": sc_row["speedup"],
            "mem_share_pct": f"{100.0 * lo_m / nc_m:.4f}", "source": "standard_grid", "build": build,
        }

    db_size_anchors: list[dict[str, object]] = []
    # anchor case -> the committed inputs it was built from (v22_sources of named_dbs.tsv)
    anchor_inputs: dict[str, list[Path]] = {}
    for cid, inp_key, tm_key, cache, named_case in (DB_SIZE_SCALING_CASES if old_inputs else []):
        if tm_key is None:
            sc_row = _median_scaling_row(
                "db_size", cid, _db_mb(inp_key), inputs_ext[inp_key]["file"],
                ext_n1[(cid, 16, "cp")], ext_n1[(cid, 16, "ncbi")],
            )
            anchor_threads, anchor_build = 16, args.losat_commit
            anchor_inputs[named_case] = [ext_n1_path, ext_inputs_path]
        else:
            if tm_key not in tm_by_case:
                sys.exit(f"missing toolmt entry for {tm_key}")
            r = tm_by_case[tm_key]
            sc_row = _scaling_row(
                "db_size", cid, _db_mb(inp_key), inputs_ext[inp_key]["file"], cache,
                float(r["losat_s"]), float(r["ncbi_s"]), float(r["x"]),
                float(r["losat_rss_mib"]), float(r["ncbi_rss_mib"]),
            )
            anchor_threads, anchor_build = int(r["threads"]), str(r["build"])
            anchor_inputs[named_case] = [args.toolmt, ext_inputs_path]
        sc_rows.append(sc_row)
        db_size_anchors.append(_std_view(sc_row, anchor_build, case=named_case, mode="megablast",
                                         db_bytes=parse_disk_bytes(inputs_ext, inp_key), threads=anchor_threads))

    v22_tables: dict[str, tuple[list[str], list[dict[str, object]]]] = {}
    v22_sources: dict[str, list[dict[str, str]]] = {}
    v22_counts: list[str] = []
    def _src(paths: list[Path], build: str) -> list[dict[str, str]]:
        return [{"input": sanitize_input_key(p, base), "build": build} for p in paths]

    manifest: dict[str, dict[str, str]] = {}
    if tier1:
        manifest = load_manifest(args.manifest)
        cases = build_search_cases(tier1, manifest)
        grid = [
            _std_view(r, args.losat_commit, mode=STANDARD_GRID_MODE[str(r["case"])], case=r["case"],
                      threads=int(r["x_value"]), run_set=grid_run_set[(str(r["case"]), int(r["x_value"]))])
            for r in sc_rows if r["panel"] == "threads"
        ]
        named = build_named_dbs(cases, db_size_anchors)
        t1_used = {(label, path) for label, path, _rows in tier1.values()}
        t1_src = [s for (label, p) in tier1_specs if (label, p) in t1_used for s in _src([p], label)]
        man_src = _src([args.manifest], "assets")
        sub_src = _src(args.subset_builds, "assets")
        anchor_src = sorted(
            {(s["input"], s["build"]) for a in named if a["anchor"] == "yes"
             for s in _src(anchor_inputs[str(a["case"])], str(a["build"]))}
        )
        grid_src = _src([*j_n1_paths, j_n16_path, ext_n1_path], args.losat_commit) if old_inputs else []
        for name, fields, rows, srcs in (
            ("search_cases", SEARCH_CASE_FIELDS, cases, [*t1_src, *man_src]),
            ("identity_sweep", IDENTITY_SWEEP_FIELDS, build_identity_sweep(cases), [*t1_src, *man_src]),
            ("db_subsets", DB_SUBSET_FIELDS,
             build_db_subsets(cases, load_subset_builds(args.subset_builds), manifest), [*t1_src, *sub_src, *man_src]),
            ("named_dbs", NAMED_DB_FIELDS, named,
             [*t1_src, *man_src, *({"input": i, "build": b} for i, b in anchor_src)]),
            ("query_volume", QUERY_VOLUME_FIELDS, build_query_volume(cases), [*t1_src, *man_src]),
            ("thread_scaling", THREAD_SCALING_FIELDS,
             build_thread_scaling(cases, grid, [p.stem for _label, p in tier1_specs]), [*t1_src, *man_src, *grid_src]),
        ):
            v22_tables[name] = (fields, rows)
            v22_sources[f"{name}.tsv"] = srcs
    if tier1_specs:
        v22_counts.extend(f"tier1_rows_skipped_{suite}={n}" for suite, n in skipped_suites.items())
    for table in CORE_TABLES:
        if table in core_used:
            v22_sources[f"{table}.tsv"] = [s for label, p in core_used[table] for s in _src([p], label)]
    for table, info in (("vs_heuristics_uniref50.tsv", f2_info), ("vs_heuristics_silva.tsv", f4_info)):
        if info:
            v22_sources[table] = [*(s for label, p in info["sources"] for s in _src([p], label))]
    if suite_e_specs:
        v22_tables["whole_tool"] = (WHOLE_TOOL_FIELDS, build_whole_tool(suite_e_specs))
        v22_sources["whole_tool.tsv"] = [{"input": sanitize_input_key(p, base), "build": lb} for lb, p in suite_e_specs]
    if args.scop_tsv is not None:
        scop_rows = build_scop_auc1(args.scop_tsv, core_label if args.tier1_only else None)
        v22_tables["scop_auc1"] = (SCOP_FIELDS + ["run_days"] if args.tier1_only else SCOP_FIELDS, scop_rows)
        v22_sources["scop_auc1.tsv"] = [{"input": sanitize_input_key(args.scop_tsv, base), "build": str(scop_rows[0]["build"])}]
    if ml_specs:
        v22_tables["memory_limit"] = (MEMORY_LIMIT_FIELDS, build_memory_limit(ml_rounds, ml_label))
        v22_sources["memory_limit.tsv"] = _src(ml_files, ml_label)
    if tl_dir is not None:
        v22_tables["whole_tool_memory_limit"] = (
            WHOLE_TOOL_LIMIT_FIELDS, build_whole_tool_memory_limit(tl_dir, tl_label, v22_tables["whole_tool"][1]))
        v22_sources["whole_tool_memory_limit.tsv"] = _src(tl_files, tl_label)
    for name, (_fields, rows) in v22_tables.items():
        v22_counts.append(f"{name}={len(rows)}")

    wasm_rows = (build_webassembly_tier1(core_rows["webassembly"], core_label, core_rows["standard_workloads"])
                 if args.tier1_only else build_webassembly(args.wasm_csv))
    in_fields = ["source", "case", "role", "file", "sequences", "residues", "disk_bytes", "sha256", "db_name"]
    if old_inputs:
        in_rows = [{"source": "j2", **r} for r in read_tsv(j_inputs_path)] + [
            {"source": "bench_v020_ext", **r} for r in read_tsv(ext_inputs_path)
        ]
    else:
        # --tier1-only: the run set's inputs are the MANIFEST assets (case = the MANIFEST suite list)
        missing_cols = [c for c in ("suite", "path", "sha256") if c not in next(iter(manifest.values()))]
        if missing_cols:
            sys.exit(f"missing column(s) {missing_cols} in {args.manifest} (inputs.tsv of a --tier1-only build)")
        in_rows = [
            {"source": "manifest", "case": r["suite"].strip(), "role": r["role"].strip(),
             "file": Path(r["path"].strip()).name, "sequences": r["sequences"].strip(), "residues": r["residues"].strip(),
             "disk_bytes": r["disk_bytes"].strip(), "sha256": r["sha256"].strip(),
             "db_name": aid if r["role"].strip() == "db" else ""}
            for aid, r in manifest.items()
        ]
    bp_par = validate_bp_db_parity(read_tsv(ext_bp_path), ext_bp_path) if old_inputs else {}
    toolmt_builds = sorted({str(r.get("build", "")) for r in toolmt_list} - {""})
    wasm_commits = sorted({str(r["commit"]) for r in wasm_rows})
    dt_builds = {}
    for tag, sp in zip(DT_TAGS, dt_sha_paths):
        commit = sp.read_text(encoding="utf-8").strip()
        if not commit:
            sys.exit(f"empty commit in provenance file: {sp}")
        dt_builds[tag] = commit

    # Suite G1 rows (--tier1-only) and --wasm-paired CSVs are paired runs, not derived from another build
    wasm_derived = not (args.wasm_paired or args.tier1_only)
    meta: dict[str, object] = {
        "losat_version": args.losat_version,
        "losat_commit": args.losat_commit,
        "ncbi_version": NCBI_VERSION,
        "rpsbproc_version": "0.5.1",
        "diamond_version": "2.2.8",
        "mmseqs2_version": "18.8cc5c",
        "vsearch_version": VSEARCH_1031_VERSION,
        "uniref50_losat_commit": args.uniref50_losat_commit,
        "silva_losat_commit": args.silva_losat_commit,
        "wasm_commit": ",".join(wasm_commits),
        "wasm_derived": wasm_derived,
    }
    if wasm_derived:
        meta["wasm_derived_from"] = wasm_derived_from
    meta.update({
        **({"toolmt_commit": ",".join(toolmt_builds), "dt_commits": dt_builds} if old_inputs else {}),
        "hardware": "Dual Intel(R) Xeon(R) Gold 6338 CPU @ 2.00GHz (2 NUMA nodes, 64 physical cores total)",
        **({"bp_db_parity": bp_par} if old_inputs else {}),
        "input_checksums": input_checksums,
    })
    # v2.2 Suite F2 / F4 tables: the versions and LOSAT builds their rows were measured with
    if f2_info:
        meta["diamond_version"] = f2_info["versions"]["DIAMOND"]
        meta["mmseqs2_version"] = f2_info["versions"]["MMseqs2"]
        meta["uniref50_losat_commit"] = ",".join(f2_info["losat_builds"])
    if f4_info:
        meta["vsearch_version"] = f4_info["versions"]["vsearch"]
        meta["silva_losat_commit"] = ",".join(f4_info["losat_builds"])
    if v22_sources:
        meta["v22_sources"] = v22_sources
    if args.provisional_label is not None:
        meta["provisional_label"] = args.provisional_label

    old_tables = {"scaling": sc_rows, "large_workflows": large_rows, "downstream_tools": dt_rows}
    for name, rows in (
        ("standard_workloads", std_rows),
        ("utilities", util_rows),
        *(old_tables.items() if old_inputs else ()),
        ("vs_heuristics_uniref50", ur50_rows),
        ("vs_heuristics_silva", silva_rows),
        ("webassembly", wasm_rows),
        ("generations", gen_rows),
    ):
        if not rows:
            sys.exit(f"no rows for {name}.tsv")

    os.makedirs(args.out, exist_ok=True)
    write_tsv(args.out / "standard_workloads.tsv", std_fields, std_rows)
    write_tsv(args.out / "utilities.tsv", list(util_rows[0].keys()), util_rows)
    for name in TIER1_ONLY_UNWRITTEN:
        rows = old_tables[name]
        if old_inputs:
            write_tsv(args.out / f"{name}.tsv", list(rows[0].keys()), rows)
        elif (args.out / f"{name}.tsv").exists():
            (args.out / f"{name}.tsv").unlink()
            print(f"Removed {args.out / f'{name}.tsv'} (--tier1-only: older-build inputs only; not written)")
    write_tsv(args.out / "vs_heuristics_uniref50.tsv", list(ur50_rows[0].keys()), ur50_rows)
    write_tsv(args.out / "vs_heuristics_silva.tsv", list(silva_rows[0].keys()), silva_rows)
    write_tsv(args.out / "webassembly.tsv", list(wasm_rows[0].keys()), wasm_rows)
    write_tsv(args.out / "generations.tsv", GENERATION_FIELDS, gen_rows)
    write_tsv(args.out / "inputs.tsv", in_fields, in_rows)
    for name in V22_TABLE_NAMES:
        stale = args.out / f"{name}.tsv"
        if name not in v22_tables and stale.exists():
            stale.unlink()
            print(f"Removed {stale} (an earlier build's table; this build has no input for it)")
    for name, (fields, rows) in v22_tables.items():
        write_tsv(args.out / f"{name}.tsv", fields, rows)
    (args.out / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

    print(
        f"Wrote snapshot to {args.out}: std={len(std_rows)} util={len(util_rows)} "
        f"sc={len(sc_rows)} large={len(large_rows)} dt={len(dt_rows)} "
        f"ur50={len(ur50_rows)} silva={len(silva_rows)} wasm={len(wasm_rows)} gen={len(gen_rows)} in={len(in_rows)}"
    )
    if v22_counts:
        print("Spec v2.2 tables: " + " ".join(v22_counts))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
