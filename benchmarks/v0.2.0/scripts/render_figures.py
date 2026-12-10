#!/usr/bin/env python3
"""Deterministically render the 7-figure LOSAT v0.2.0 benchmark suite (light and dark PNGs).

Approved visual architecture:
  fig1_suite_overview : 12 search modes + 3 utilities (16t/1t speedup lollipops + shrinking memory % of BLAST+)
  fig2_real_pipelines : Published tools end to end (Suite E): whole-tool time with the BLAST part and share, in long/short
                        time bands, runs under 1 s per BLAST call below a dotted line + whole-tool peak tree memory share
  fig3_scaling        : 3x2 scaling grid (DB RAM, DB warm/cold time, query time+RAM, thread speed diagonal,
                        thread RAM curves for blastn/blastp/tblastn, and 1t->16t RAM shift across all 12 modes)
  fig4_vs_heuristics  : Memory-sized bubble Pareto on UniRef50 (vs DIAMOND & MMseqs2) + SILVA 144 horizontal dumbbells
  fig5_webassembly    : 3-engine physical-scale dumbbells (Native LOSAT, Wasm, Native BLAST+) + Wasm/native %
  fig6_v01_to_v02     : 3-stage generational slopegraph (LOSAT v0.1.0 -> NCBI BLAST+ 2.17.0 -> LOSAT v0.2.0)
  fig7_distribution   : per-mode strips of every search case (speedup, memory share; IQR, median, Fig 1 workload) +
                        read identity sweep (Suite D5)

Writes benchmarks/v0.2.0/figures/ and mirrors the exact PNG bytes to docs/manual/src/images/.
Deterministic bytes require Matplotlib 3.10.3, NumPy 2.2.5, and the Lato font (falls back to
Liberation Sans / DejaVu Sans when Lato is unavailable).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import shutil
import statistics
import sys
import textwrap
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, NullFormatter

# ---------------------------------------------------------------------------
# Colorblind-safe publication palette (Light & Dark)
# ---------------------------------------------------------------------------
LIGHT = dict(
    surface="#FFFFFF",
    band="#F6F8FA",
    zone="#FFF5F0",
    zone_edge="#FCD9C5",
    ink="#0F172A",
    ink2="#334155",
    muted="#64748B",
    grid="#E2E8F0",
    hairline="#CBD5E1",
    ref="#334155",
    losat="#D94E1F",
    losat_soft="#F3A285",
    losat_fill="#FBE4D8",
    ncbi="#475569",
    ncbi_bar="#CBD5E1",
    ncbi_bar_alpha=0.42,
    wasm="#0F766E",
    wasm_soft="#99F6E4",
    diamond="#2563EB",
    mmseqs="#7C3AED",
    vsearch="#B45309",
    v010="#94A3B8",
    badge_bg="#EEF2F6",
    badge_ink="#475569",
    # Fig 7 query length classes (build_snapshot.py search_cases.query_len_class)
    qlen={"ultra-short": "#7C3AED", "short": "#D94E1F", "long-read": "#DB2777", "transcript": "#0F766E",
          "protein": "#2563EB", "contig/genome": "#B45309", "other": "#64748B"},
)

DARK = dict(
    surface="#0F1117",
    band="#161B26",
    zone="#221612",
    zone_edge="#542B1D",
    ink="#F1F5F9",
    ink2="#CBD5E1",
    muted="#94A3B8",
    grid="#242C3D",
    hairline="#334155",
    ref="#CBD5E1",
    losat="#F27441",
    losat_soft="#9E4A29",
    losat_fill="#3A1F16",
    ncbi="#94A3B8",
    ncbi_bar="#334155",
    ncbi_bar_alpha=0.72,
    wasm="#2DD4BF",
    wasm_soft="#115E59",
    diamond="#60A5FA",
    mmseqs="#A78BFA",
    vsearch="#FBBF24",
    v010="#64748B",
    badge_bg="#1E2534",
    badge_ink="#94A3B8",
    qlen={"ultra-short": "#A78BFA", "short": "#F27441", "long-read": "#F472B6", "transcript": "#2DD4BF",
          "protein": "#60A5FA", "contig/genome": "#FBBF24", "other": "#94A3B8"},
)

GROUPS_FIG1 = [
    ("Nucleotide", ["mb", "dc", "bn", "bns"]),
    ("Protein", ["bp", "bpff"]),
    ("Translated", ["bx", "tbn", "tbx"]),
    ("Profile & Domain", ["psi", "rps", "rpstbn"]),
]
WASM_GROUPS = GROUPS_FIG1[:3]
STARTUP_S = 1.0  # Fig 2: BLAST+ seconds per search call under which a run is start-up dominated (passes_1s_blast_rule)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_meta(snap: Path) -> dict:
    p = snap / "metadata.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.is_file() else {}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def short_hw(meta: dict) -> str:
    hw = re.sub(r"\(R\)", "", meta.get("hardware", ""))
    hw = re.sub(r" CPU @ \S+", "", hw)
    return re.sub(r"\s*\(.*\)$", "", hw).strip()


def short_sha(sha: str) -> str:
    return ", ".join(x.strip()[:9] for x in str(sha).split(",") if x.strip())


def _fmt_ratio_num(val: float, exact_tenth: bool = False) -> str:
    if exact_tenth:
        return f"{val:.1f}" if val < 100 else f"{round(val):,.0f}"
    if val >= 99.5:
        return f"{round(val):,.0f}"
    if val >= 9.95:
        return f"{val:.0f}"
    if 0.95 <= val < 1.05:
        return f"{val:.2f}"
    return f"{val:.1f}"


def fmt_fold(val: float, exact_tenth: bool = False) -> str:
    return f"{_fmt_ratio_num(val, exact_tenth)}\u00d7"


def fmt_frac(val: float, exact_tenth: bool = False) -> str:
    return f"1/{_fmt_ratio_num(val, exact_tenth)}"


def fmt_pct(pct: float) -> str:
    if pct < 1.0:
        return f"{pct:.2f}%"
    if pct < 10.0:
        return f"{pct:.1f}%"
    return f"{pct:.0f}%"


def fmt_sec(val: float) -> str:
    if val >= 1000:
        return f"{val:,.0f}s"
    if val >= 100:
        return f"{val:.0f}s"
    if val >= 10:
        return f"{val:.1f}s"
    return f"{val:.2f}s"


def fmt_mem(mib: float, compact: bool = False) -> str:
    if mib >= 10240:
        return f"{mib / 1024.0:.0f}{'G' if compact else ' GiB'}"
    if mib >= 1024:
        return f"{mib / 1024.0:.1f}{'G' if compact else ' GiB'}"
    if mib >= 100:
        return f"{mib:.0f}{'M' if compact else ' MiB'}"
    if compact:
        return f"{mib:.0f}M"
    return f"{mib:.1f} MiB"


def fmt_mem_share(losat_mib: float, base_mib: float, compact: bool = False) -> str:
    """LOSAT's memory as a share of the baseline (DECISIONS 26 Q1=A): `44% (1/2.3)`, compact `1/2.3`.

    At or above the baseline there is no `1/N` form (`1/0.9` would read as a reduction): the percent alone (`101%`).
    """
    pct = 100.0 * losat_mib / base_mib
    if losat_mib >= base_mib:
        return fmt_pct(pct)
    frac = fmt_frac(base_mib / losat_mib)
    return frac if compact else f"{fmt_pct(pct)} ({frac})"


def fmt_bytes(b: float) -> str:
    """Decimal size label: `157 kB`, `1.2 MB`, `27 GB`."""
    for unit, scale in (("TB", 1e12), ("GB", 1e9), ("MB", 1e6), ("kB", 1e3)):
        if b >= scale:
            v = b / scale
            return f"{v:.0f} {unit}" if v >= 10 or v == int(v) else f"{v:.1f} {unit}"
    return f"{b:.0f} B"


def fmt_status(status: str) -> str:
    """Words for a Spec v2.2 snapshot arm status (`ok`, `cap_64g`, `timeout_<N>s`, `timeout`, `fail_<rc>`, `not_run`)."""
    if status == "cap_64g":
        return "did not finish under 64 GiB"
    m = re.fullmatch(r"timeout_(\d+)s", status)
    if m:
        return f"stopped at the {m.group(1)} s limit"
    m = re.fullmatch(r"fail_(\d+)", status)
    if m:
        return f"exit {m.group(1)}"
    return {"timeout": "timed out", "not_run": "not run"}.get(status, status)


# Text no figure may contain: memory as "N× lower/less/smaller" (DECISIONS 26 Q1=A) and the public words the
# project does not use for itself.
FORBIDDEN_TEXT_RE = re.compile(
    r"\d[\d.,]*\s*(?:×|x|-fold|times)\s*(?:lower|less|smaller)|\bverif(?:y|ied|ication)\b|\bcertifi(?:ed|cation)\b",
    re.IGNORECASE,
)

# Set by main() from the snapshot's metadata.json `provisional_label` (a pilot build); every figure then carries it.
PROVISIONAL_LABEL = ""


def audit_figure_text(fig: plt.Figure, stem: str) -> None:
    hits = [t.get_text() for t in fig.findobj(matplotlib.text.Text) if FORBIDDEN_TEXT_RE.search(t.get_text() or "")]
    if hits:
        raise SystemExit(f"{stem}: forbidden wording in figure text: {hits}")


def stamp_provisional(fig: plt.Figure, theme: dict[str, object]) -> None:
    if not PROVISIONAL_LABEL:
        return
    fig.text(0.980, 0.992, PROVISIONAL_LABEL.upper(), ha="right", va="top", fontsize=8.0, fontweight="bold", color=theme["losat"])
    fig.text(0.5, 0.5, PROVISIONAL_LABEL, ha="center", va="center", rotation=24, fontsize=46, fontweight="bold",
             color=theme["muted"], alpha=0.10, zorder=100)


def plain_log(v: float, _pos: object = None) -> str:
    return f"{v:,.0f}" if v >= 1 else f"{v:g}"


def style_rc(theme: dict[str, object]) -> None:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Lato", "Liberation Sans", "DejaVu Sans"],
        "font.size": 8.6,
        "text.color": theme["ink"],
        "axes.edgecolor": theme["hairline"],
        "axes.labelcolor": theme["ink2"],
        "xtick.color": theme["ink2"],
        "ytick.color": theme["ink"],
        "svg.fonttype": "none",
        "text.usetex": False,
    })


def new_fig(figsize: tuple[float, float], theme: dict[str, object]) -> plt.Figure:
    style_rc(theme)
    fig = plt.figure(figsize=figsize)
    fig.patch.set_facecolor(theme["surface"])
    return fig


def save_themed(fig: plt.Figure, out: Path, stem: str, dark: bool, theme: dict[str, object], dpi: int = 200) -> Path:
    p = out / f"{stem}{'_dark.png' if dark else '.png'}"
    stamp_provisional(fig, theme)
    audit_figure_text(fig, stem)
    fig.savefig(
        p,
        dpi=dpi,
        facecolor=theme["surface"],
        edgecolor="none",
        metadata={"Software": "LOSAT benchmark renderer v3"},
    )
    plt.close(fig)
    return p


def load_std_by_kt(snap: Path) -> tuple[list[dict[str, str]], dict[tuple[str, int], dict[str, str]]]:
    std = read_tsv(snap / "standard_workloads.tsv")
    return std, {(r["case"], int(r["threads"])): r for r in std}


def add_header(fig: plt.Figure, title: str, subtitle: str, theme: dict[str, object], y_title: float = 0.970, y_sub: float = 0.938) -> None:
    fig.text(0.020, y_title, title, ha="left", va="top", fontsize=12.8, fontweight="bold", color=theme["ink"])
    fig.text(0.020, y_sub, subtitle, ha="left", va="top", fontsize=8.4, color=theme["muted"])
    fig.add_artist(Line2D([0.020, 0.980], [y_sub - 0.028, y_sub - 0.028], transform=fig.transFigure, color=theme["grid"], linewidth=0.9))


def add_footer(fig: plt.Figure, text: str, theme: dict[str, object], y_rule: float = 0.056) -> None:
    fig.add_artist(Line2D([0.020, 0.980], [y_rule, y_rule], transform=fig.transFigure, color=theme["grid"], linewidth=0.7))
    fig.text(0.020, y_rule - 0.009, text, ha="left", va="top", fontsize=7.0, color=theme["muted"], linespacing=1.34)


def add_panel(ax: plt.Axes, letter: str, title: str, theme: dict[str, object], y: float = 1.024, sub: str = "") -> None:
    label = f"{letter}  {title}" if letter else title
    ax.text(0.0, y, label, transform=ax.transAxes, fontsize=9.4, fontweight="bold", va="bottom", ha="left", color=theme["ink"])
    if sub:
        ax.text(1.0, y + 0.003, sub, transform=ax.transAxes, fontsize=7.3, va="bottom", ha="right", color=theme["muted"])


def hide_minor_x(ax: plt.Axes) -> None:
    ax.xaxis.set_minor_formatter(NullFormatter())


def hide_minor_y(ax: plt.Axes) -> None:
    ax.yaxis.set_minor_formatter(NullFormatter())


def style_pct_mem_x(ax_m: plt.Axes, ticks: list[int], labels: list[str], theme: dict[str, object], tick_fs: float = 7.4, ref_lw: float = 1.1) -> None:
    for tk in ticks:
        ax_m.axvline(tk, color=theme["ref"] if tk == 100 else theme["grid"], linewidth=ref_lw if tk == 100 else 0.6, zorder=1)
    ax_m.set_xticks(ticks)
    ax_m.set_xticklabels(labels, fontsize=tick_fs, color=theme["ink2"])
    ax_m.tick_params(axis="x", which="major", color=theme["hairline"], labelcolor=theme["ink2"], length=3.0, width=0.8)
    for sp in ("top", "right", "left"):
        ax_m.spines[sp].set_visible(False)
    ax_m.spines["bottom"].set_color(theme["hairline"])
    ax_m.spines["bottom"].set_bounds(0, 100)


def style_log_x(
    ax: plt.Axes,
    ticks: list[float],
    labels: list[str],
    theme: dict[str, object],
    tick_fs: float = 7.4,
    skip_one: bool = False,
    bound_lo: float | None = None,
    bound_hi: float | None = None,
) -> None:
    ax.set_xscale("log")
    for tk in ticks:
        if not (skip_one and tk == 1):
            ax.axvline(tk, color=theme["grid"], linewidth=0.6, zorder=1)
    ax.set_xticks(ticks)
    ax.set_xticklabels(labels, fontsize=tick_fs, color=theme["ink2"])
    hide_minor_x(ax)
    ax.tick_params(axis="x", which="minor", length=0)
    ax.tick_params(axis="x", which="major", color=theme["hairline"], labelcolor=theme["ink2"], length=3.0, width=0.8)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.spines["bottom"].set_color(theme["hairline"])
    if bound_lo is not None and bound_hi is not None:
        ax.spines["bottom"].set_bounds(bound_lo, bound_hi)


def style_xy_grid(ax: plt.Axes, theme: dict[str, object], lw: float = 0.6, plain_y: bool = False, clear_mx: bool = True) -> None:
    if clear_mx:
        hide_minor_x(ax)
    hide_minor_y(ax)
    if plain_y:
        ax.yaxis.set_major_formatter(FuncFormatter(plain_log))
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(True, which="major", color=theme["grid"], linewidth=lw, zorder=0)


def draw_shrink_mem_bar(
    ax: plt.Axes,
    yv: float,
    losat_mib: float,
    ncbi_mib: float,
    theme: dict[str, object],
    height: float = 0.52,
) -> float:
    """Draw a 100% BLAST+ ghost bar with LOSAT's shrinking remaining footprint inside (shorter = smaller RAM)."""
    pct = 100.0 * losat_mib / ncbi_mib
    ax.barh([yv], [100.0], left=0.0, height=height, color=theme["ncbi_bar"], alpha=float(theme["ncbi_bar_alpha"]), edgecolor="none", zorder=2)
    vis = min(max(pct, 1.15), 100.0)
    ax.barh([yv], [vis], left=0.0, height=height, color=theme["wasm"], edgecolor="none", zorder=4)
    return pct


def add_legend(
    fig: plt.Figure,
    handles: list[object],
    y: float = 0.908,
    ncol: int = 3,
    fs: float = 7.5,
    colsp: float = 1.1,
    hlen: float | None = None,
) -> None:
    kw: dict[str, object] = dict(handles=handles, loc="upper left", bbox_to_anchor=(0.018, y), frameon=False, ncol=ncol, fontsize=fs, columnspacing=colsp)
    if hlen is not None:
        kw["handlelength"] = hlen
    fig.legend(**kw)


def mem_shrink_patch(theme: dict[str, object]) -> Patch:
    return Patch(facecolor=theme["wasm"], label="LOSAT memory (% of BLAST+, shorter = smaller)")


def draw_row_badge(ax_lbl: plt.Axes, yv: float, title: str, desc: str, badge: str, theme: dict[str, object]) -> None:
    ax_lbl.text(0.02, yv + 0.18, title, ha="left", va="center", fontsize=8.7, fontweight="bold", color=theme["ink"])
    ax_lbl.text(0.02, yv - 0.22, desc, ha="left", va="center", fontsize=6.9, color=theme["muted"])
    ax_lbl.text(
        0.96, yv + 0.02, badge, ha="right", va="center", fontsize=6.6, color=theme["badge_ink"],
        bbox=dict(boxstyle="round,pad=0.20", facecolor=theme["badge_bg"], edgecolor=theme["grid"], linewidth=0.6),
    )


# ---------------------------------------------------------------------------
# Figure 1 (Pattern 1B): Speedup Lollipops (16t & 1t) + Shrinking Memory Footprint (%)
# ---------------------------------------------------------------------------
def render_fig1(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    std, by_kt = load_std_by_kt(snap)
    util = read_tsv(snap / "utilities.tsv")
    meta = read_meta(snap)

    y_rows: list[tuple[str, float, object]] = []
    y = 0.0
    for gi, (gtitle, cids) in enumerate(GROUPS_FIG1):
        if gi > 0:
            y -= 0.58
        y_rows.append(("hdr", y, gtitle))
        y -= 0.90
        for cid in cids:
            y_rows.append(("std", y, cid))
            y -= 1.12
    y -= 0.72
    y_rows.append(("sep", y + 0.36, None))
    y_rows.append(("hdr", y, "Database & Domain Utilities (1 thread)"))
    y -= 0.90
    for ur in util:
        y_rows.append(("util", y, ur))
        y -= 1.12
    ymin, ymax = y + 0.30, 0.88

    std16 = [r for r in std if int(r["threads"]) == 16]
    non_tbx = sorted((float(r["speedup"]), r["label"]) for r in std16 if r["case"] != "tbx")
    tbx_sp = float(by_kt[("tbx", 16)]["speedup"])
    min_mem_r = min(std16, key=lambda r: float(r["losat_rss_mib"]) / float(r["ncbi_rss_mib"]))
    max_mem_r = max(std16, key=lambda r: float(r["losat_rss_mib"]) / float(r["ncbi_rss_mib"]))
    min_pct = 100.0 * float(min_mem_r["losat_rss_mib"]) / float(min_mem_r["ncbi_rss_mib"])
    max_pct = 100.0 * float(max_mem_r["losat_rss_mib"]) / float(max_mem_r["ncbi_rss_mib"])
    min_pct_red = float(min_mem_r["mem_reduction"])
    max_pct_red = float(max_mem_r["mem_reduction"])
    fig = new_fig((13.4, 8.8), theme)
    add_header(
        fig,
        f"LOSAT v{meta.get('losat_version', '0.2.0')} outperforms NCBI BLAST+ {meta.get('ncbi_version', '2.17.0')} across all {len(std16)} search modes and {len(util)} utilities",
        f"16-thread wall time: {fmt_fold(non_tbx[0][0])} ({non_tbx[0][1]}) to {fmt_fold(non_tbx[-1][0], True)} faster ({fmt_fold(tbx_sp)} on tblastx)  \u00b7  "
        f"Peak memory: {fmt_pct(min_pct)} ({fmt_frac(min_pct_red)}) to {fmt_pct(max_pct)} ({fmt_frac(max_pct_red)}) of BLAST+  \u00b7  Same output form for form (searches)",
        theme,
        y_title=0.974,
        y_sub=0.944,
    )

    handles = [
        Line2D([0], [0], marker="o", ls="none", ms=6.8, color=theme["losat"], label="16-thread speedup (BLAST+ \u00f7 LOSAT)"),
        Line2D([0], [0], marker="o", ls="none", ms=6.2, markerfacecolor=theme["surface"], markeredgecolor=theme["losat"], mew=1.6, label="1-thread speedup"),
        Line2D([0], [0], marker="o", ls="none", ms=6.4, color=theme["wasm"], label="1-thread utility speedup"),
        Patch(facecolor=theme["ncbi_bar"], alpha=float(theme["ncbi_bar_alpha"]), label="BLAST+ memory = 100%"),
        mem_shrink_patch(theme),
    ]
    add_legend(fig, handles)

    bot_y, top_h = 0.105, 0.700
    ax_lbl = fig.add_axes([0.020, bot_y, 0.220, top_h])
    ax_lbl.set_facecolor(theme["surface"])
    ax_lbl.set_xlim(0, 1)
    ax_lbl.set_ylim(ymin, ymax)
    ax_lbl.axis("off")

    ax_s = fig.add_axes([0.252, bot_y, 0.345, top_h])
    ax_m = fig.add_axes([0.630, bot_y, 0.348, top_h])
    for ax in (ax_s, ax_m):
        ax.set_facecolor(theme["surface"])
        ax.set_ylim(ymin, ymax)
        ax.set_yticks([])

    ax_s.set_xlim(0.85, 4200.0)
    ax_s.axvspan(1.0, 4200.0, color=theme["zone"], alpha=0.55, zorder=0)
    ax_m.set_xlim(0.0, 152.0)

    ri = 0
    for kind, yv, item in y_rows:
        if kind in ("std", "util"):
            if ri % 2 == 1:
                ax_lbl.axhspan(yv - 0.52, yv + 0.52, color=theme["band"], zorder=0)
                ax_s.axhspan(yv - 0.52, yv + 0.52, color=theme["band"], alpha=0.65, zorder=0)
                ax_m.axhspan(yv - 0.52, yv + 0.52, color=theme["band"], alpha=0.65, zorder=0)
            ri += 1
        elif kind == "sep":
            for ax in (ax_lbl, ax_s, ax_m):
                ax.axhline(yv, color=theme["hairline"], linewidth=0.8, linestyle="--", zorder=1)
        elif kind == "hdr":
            ax_lbl.text(0.0, yv, str(item).upper(), ha="left", va="center", fontsize=7.5, fontweight="bold", color=theme["losat"])
        if kind == "std":
            r = by_kt[(str(item), 16)]
            draw_row_badge(ax_lbl, yv, r["label"], r["short_desc"], "-db" if r["target"] == "-db" else "-subj", theme)
        elif kind == "util":
            r = item
            draw_row_badge(ax_lbl, yv, r["label"], r["short_desc"], "1t", theme)

    ax_s.axvline(1.0, color=theme["ref"], linewidth=1.15, zorder=2)
    style_log_x(ax_s, [1, 2, 5, 10, 50, 200, 600], ["1\u00d7", "2\u00d7", "5\u00d7", "10\u00d7", "50\u00d7", "200\u00d7", "600\u00d7"], theme, tick_fs=7.5, skip_one=True)
    ax_s.set_xlabel("Faster \u2192   Wall-time speedup (BLAST+ \u00f7 LOSAT)", fontsize=7.8, color=theme["ink2"], labelpad=4)
    add_panel(ax_s, "a", "Wall-time speedup (16t & 1t combined)", theme, y=1.018)

    style_pct_mem_x(ax_m, [0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%\n(BLAST+)"], theme, tick_fs=7.4, ref_lw=1.1)
    ax_m.set_xlabel("\u2190 Smaller   LOSAT peak memory (% of BLAST+ max RSS)", fontsize=7.8, color=theme["ink2"], labelpad=4)
    add_panel(ax_m, "b", "Memory footprint, 16t (shorter = smaller)", theme, y=1.018)

    def _put_mem_row(yv: float, lm: float, nm: float, red: float, bold: bool, col: object) -> None:
        pct = draw_shrink_mem_bar(ax_m, yv, lm, nm, theme)
        ax_m.text(103.5, yv + 0.16, f"{fmt_pct(pct)} ({fmt_frac(red)})",
                  ha="left", va="center", fontsize=7.5, fontweight="bold" if bold else "semibold", color=col)
        ax_m.text(103.5, yv - 0.21, f"{fmt_mem(lm)} vs {fmt_mem(nm)}", ha="left", va="center", fontsize=6.5, color=theme["muted"])

    for kind, yv, item in y_rows:
        if kind == "std":
            r16, r1 = by_kt[(str(item), 16)], by_kt[(str(item), 1)]
            s16, s1 = float(r16["speedup"]), float(r1["speedup"])
            ax_s.plot([1.0, max(s16, s1)], [yv, yv], color=theme["losat_soft"], linewidth=2.2, zorder=3)
            ax_s.scatter([s1], [yv], marker="o", s=38, facecolors=theme["surface"], edgecolors=theme["losat"], linewidths=1.6, zorder=4)
            ax_s.scatter([s16], [yv], marker="o", s=48, color=theme["losat"], zorder=5)
            ax_s.text(max(s16, s1) * 1.20, yv + 0.16, f"{fmt_fold(s16)} (16t)  \u00b7  {fmt_fold(s1)} (1t)",
                      ha="left", va="center", fontsize=7.5, fontweight="bold" if s16 >= 9.5 else "semibold", color=theme["ink"])
            ax_s.text(max(s16, s1) * 1.20, yv - 0.21, f"16t: {fmt_sec(float(r16['losat_wall_s']))} vs {fmt_sec(float(r16['ncbi_wall_s']))}",
                      ha="left", va="center", fontsize=6.5, color=theme["muted"])
            lm, nm = float(r16["losat_rss_mib"]), float(r16["ncbi_rss_mib"])
            pct_v = 100.0 * lm / nm
            _put_mem_row(yv, lm, nm, float(r16["mem_reduction"]), pct_v <= 12.0, theme["wasm"] if pct_v <= 18.0 else theme["ink"])
        elif kind == "util":
            r = item
            s1 = float(r["speedup"])
            ax_s.plot([1.0, s1], [yv, yv], color=theme["wasm_soft"], linewidth=2.2, zorder=3)
            ax_s.scatter([s1], [yv], marker="o", s=46, color=theme["wasm"], zorder=5)
            ax_s.text(s1 * 1.20, yv + 0.16, f"{fmt_fold(s1)} (1t utility)", ha="left", va="center", fontsize=7.5, fontweight="semibold", color=theme["wasm"])
            ax_s.text(s1 * 1.20, yv - 0.21, f"{fmt_sec(float(r['losat_wall_s']))} vs {fmt_sec(float(r['ncbi_wall_s']))}", ha="left", va="center", fontsize=6.5, color=theme["muted"])
            _put_mem_row(yv, float(r["losat_rss_mib"]), float(r["ncbi_rss_mib"]), float(r["mem_reduction"]), False, theme["wasm"])

    def _runs_summary(rows_t: list[dict[str, str]]) -> str:
        if not rows_t:
            return ""
        by_pair: dict[tuple[int, int], list[str]] = defaultdict(list)
        for r in rows_t:
            by_pair[(int(r["losat_runs"]), int(r["ncbi_runs"]))].append(r["label"])
        main_pair = max(by_pair, key=lambda k: len(by_pair[k]))
        lo_m, nc_m = main_pair
        head = f"{lo_m} rounds" if lo_m == nc_m else f"{lo_m} LOSAT / {nc_m} NCBI"
        excs = []
        for pair, lbls in sorted(by_pair.items(), key=lambda kv: (-len(kv[1]), kv[0])):
            if pair == main_pair:
                continue
            lo_n, nc_n = pair
            if lo_n == lo_m and nc_n != nc_m:
                excs.append(f"NCBI {', '.join(lbls)}: {nc_n}")
            elif lo_n == nc_n:
                excs.append(f"{', '.join(lbls)}: {lo_n}")
            else:
                excs.append(f"{', '.join(lbls)}: {lo_n} LOSAT / {nc_n} NCBI")
        return f"{head} ({'; '.join(excs)})" if excs else head

    std1 = [r for r in std if int(r["threads"]) == 1]
    util_runs_set = sorted({int(r["runs"]) for r in util})
    util_runs_txt = "/".join(str(x) for x in util_runs_set)
    add_footer(
        fig,
        f"LOSAT {short_sha(meta.get('losat_commit', ''))} vs NCBI BLAST+ {meta.get('ncbi_version', '2.17.0')} & rpsbproc {meta.get('rpsbproc_version', '0.5.1')}, {short_hw(meta)}. "
        f"Medians at 16t: {_runs_summary(std16)}; at 1t: {_runs_summary(std1)}; utilities: {util_runs_txt}.\n"
        f"[-db] paired BLAST databases; [-subj] LOSAT -subject vs BLAST+ -db (blastp/blastp-fast parity confirmed form-for-form). BLAST+ max RSS includes memory-mapped DB pages.",
        theme,
        y_rule=0.052,
    )
    return save_themed(fig, out, "fig1_suite_overview", dark, theme)


# ---------------------------------------------------------------------------
# Figure 2 (Spec v2.2 F2=A): whole-tool wall time with its BLAST part and share + whole-tool peak tree memory
# ---------------------------------------------------------------------------
# Runs spanning a wide time range are drawn in two linear time bands: long runs (slower arm >= this many seconds)
# above, short runs below, each on its own axis (the prototype's data rule; the same factor bounds the span).
FIG2_BAND_SPLIT_S = 15.0


def _base_tool(label: str) -> str:
    return label.split(" (")[0]


def _arm_failure_words(r: dict[str, str]) -> str:
    ns, ls = r["ncbi_status"], r["losat_status"]
    if ns != "ok" and ls != "ok" and ns == ls:
        return f"both arms {fmt_status(ns)}"
    return ", ".join(f"{arm} {fmt_status(st)}" for arm, st in (("BLAST+", ns), ("LOSAT", ls)) if st != "ok")


def _fig2_order(rows: list[dict[str, str]]) -> tuple[list[dict[str, str]], int | None]:
    """Runs where BLAST+ took >= 1 s per search call first, then the rest; each by whole-tool speedup, descending.

    Returns the ordered rows and the index of the first row under the dotted separator (None without one).
    """
    def key(r: dict[str, str]) -> tuple[float, float]:
        return (float(r["whole_tool_speedup"]), float(r["ncbi_tool_wall_s"]))

    ge = sorted((r for r in rows if r["passes_1s_blast_rule"] == "yes"), key=key, reverse=True)
    lt = sorted((r for r in rows if r["passes_1s_blast_rule"] != "yes"), key=key, reverse=True)
    return ge + lt, (len(ge) if ge and lt else None)


def render_fig2(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    rows = read_tsv(snap / "whole_tool.tsv")
    meta = read_meta(snap)
    ok = [r for r in rows if r["ncbi_status"] == "ok" and r["losat_status"] == "ok"]
    left_out = [r for r in rows if r not in ok]
    if not ok:
        sys.exit("fig2: whole_tool.tsv has no run with both arms ok")

    def num(r: dict[str, str], k: str) -> float:
        return float(r[k])

    def span(r: dict[str, str]) -> float:
        return max(num(r, "ncbi_tool_wall_s"), num(r, "losat_tool_wall_s"))

    long_rows = [r for r in ok if span(r) >= FIG2_BAND_SPLIT_S]
    short_rows = [r for r in ok if span(r) < FIG2_BAND_SPLIT_S]
    two_bands = (max(map(span, ok)) / max(0.01, min(map(span, ok))) >= FIG2_BAND_SPLIT_S
                 and len(long_rows) >= 2 and len(short_rows) >= 2)
    split_txt = f"{FIG2_BAND_SPLIT_S:g} s"
    band_specs = ([(long_rows, f"long runs, \u2265 {split_txt}"), (short_rows, f"short runs, < {split_txt}, own time axis")]
                  if two_bands else [(ok, "")])

    sep_gap = 0.85
    bands = []
    for band_rows, tag in band_specs:
        ordered, split = _fig2_order(band_rows)
        ys, cur = [], 0.0
        for i in range(len(ordered)):
            if split is not None and i == split:
                cur -= sep_gap
            ys.append(cur)
            cur -= 1.0
        bands.append((ordered, split, ys, tag))

    # Footer text first: its line count sets the bottom margin.
    builds = sorted({r["build"] for r in ok})
    rounds = sorted({int(r["rounds"]) for r in ok})
    rounds_txt = (f"{rounds[0]} counted round{'' if rounds[0] == 1 else 's'}" if len(rounds) == 1
                  else f"{rounds[0]}-{rounds[-1]} counted rounds")
    masked_by: dict[str, list[str]] = defaultdict(list)
    for r in ok:
        b = _base_tool(r["tool"])
        if b not in masked_by[r["masked_fields"]]:
            masked_by[r["masked_fields"]].append(b)
    masked_parts = [f"{', '.join(tools)} ({fields.replace(',', ', ')})" for fields, tools in sorted(masked_by.items()) if fields != "none"]
    if "none" in masked_by:
        masked_parts.append(f"nothing for {', '.join(masked_by['none'])}")
    differ = [r["tool"] for r in ok if r["final_output_same"] == "no"]
    unhashed = [r["tool"] for r in ok if r["final_output_same"] == "not_hashed"]
    n_same = sum(1 for r in ok if r["final_output_same"] == "yes")
    out_txt = f"Final tool outputs were equal in {n_same} of {len(ok)} runs after masking: {'; '.join(masked_parts)}."
    if differ:
        out_txt += f" \u2020 Outputs differ: {', '.join(differ)}."
    if unhashed:
        out_txt += f" \u2021 No output file hashed: {', '.join(unhashed)}."
    if left_out:
        by_reason: dict[str, list[str]] = defaultdict(list)
        for r in left_out:
            by_reason[_arm_failure_words(r)].append(r["tool"])
        left_txt = (f"Left out, {len(left_out)} runs where an arm did not exit 0: "
                    + "; ".join(f"{', '.join(tools)} ({why})" for why, tools in sorted(by_reason.items())) + ".")
    else:
        left_txt = "No run was left out."
    sep_txt = (f" Below a dotted line: runs where BLAST+ took under {STARTUP_S:g} s per search call (start-up dominated)."
               if any(b[1] is not None for b in bands) else "")
    foot_lines = [
        f"LOSAT {', '.join(builds)} via losat --install-shims vs NCBI BLAST+ {meta.get('ncbi_version', '2.17.0')}, {short_hw(meta)}; "
        f"medians of {rounds_txt} per arm. Solid bar = wall time covered by at least one BLAST process (interval union); "
        f"tinted = the rest of the tool run; label = whole-tool speedup (BLAST+ \u00f7 LOSAT) and BLAST's share of the BLAST+ run.{sep_txt}",
        "Whole-tool memory = peak of the summed VmRSS of the tool's whole process tree, sampled every \u2264 0.2 s (RssAnon and RssFile "
        "recorded alongside); a filled marker means that arm's peak fell inside a BLAST call in at least half the rounds.",
        out_txt,
        left_txt,
    ]
    foot_txt = "\n".join(textwrap.fill(line, width=272) for line in foot_lines)
    n_foot = foot_txt.count("\n") + 1

    row_in, top_in, gap_in = 0.42, 1.78, 0.80
    foot_in = 0.20 + 0.131 * n_foot
    bot_in = foot_in + 0.62
    units = [1.24 + (ys[0] - ys[-1]) for _o, _s, ys, _t in bands]
    fig_h = top_in + bot_in + gap_in * (len(bands) - 1) + row_in * sum(units)
    fig = new_fig((13.4, fig_h), theme)
    n_tools = len({_base_tool(r["tool"]) for r in ok})
    add_header(
        fig,
        "Published tools end to end: whole-tool time, BLAST's share of it, and whole-tool peak memory",
        f"The same tool commands with NCBI BLAST+ {meta.get('ncbi_version', '2.17.0')} or with LOSAT in its place  \u00b7  "
        f"{len(ok)} runs of {n_tools} tools with both arms finished  \u00b7  solid bar = time inside BLAST calls",
        theme,
        y_title=1 - 0.28 / fig_h,
        y_sub=1 - 0.58 / fig_h,
    )
    handles = [  # four columns: BLAST+ time, LOSAT time, memory bars, peak markers
        Patch(facecolor=theme["ncbi"], label="BLAST+ run: time inside BLAST calls"),
        Patch(facecolor=theme["ncbi_bar"], edgecolor=theme["ncbi"], linewidth=0.5, label="BLAST+ run: rest of the tool"),
        Patch(facecolor=theme["losat"], label="LOSAT run: time inside BLAST calls"),
        Patch(facecolor=theme["losat_fill"], edgecolor=theme["losat"], linewidth=0.5, label="LOSAT run: rest of the tool"),
        Patch(facecolor=theme["ncbi_bar"], alpha=float(theme["ncbi_bar_alpha"]), label="BLAST+ memory = 100%"),
        mem_shrink_patch(theme),
        Line2D([0], [0], marker="o", ls="none", ms=5.0, markerfacecolor=theme["ink"], markeredgecolor=theme["ink"], label="Peak memory inside a BLAST call"),
        Line2D([0], [0], marker="o", ls="none", ms=5.0, markerfacecolor=theme["surface"], markeredgecolor=theme["ink"], label="Peak memory outside BLAST calls"),
    ]
    add_legend(fig, handles, y=1 - 0.93 / fig_h, ncol=4, fs=7.4, colsp=1.6, hlen=1.4)

    y_top = 1 - top_in / fig_h
    for bi, (ordered, split, ys, tag) in enumerate(bands):
        h = row_in * units[bi] / fig_h
        bottom = y_top - h
        ax_l = fig.add_axes([0.020, bottom, 0.180, h])
        ax_t = fig.add_axes([0.208, bottom, 0.428, h])
        ax_m = fig.add_axes([0.672, bottom, 0.306, h])
        ylim = (ys[-1] - 0.62, 0.62)
        for a in (ax_l, ax_t, ax_m):
            a.set_facecolor(theme["surface"])
            a.set_ylim(*ylim)
            a.set_yticks([])
        ax_l.set_xlim(0, 1)
        ax_l.axis("off")
        last = bi == len(bands) - 1

        max_t = max(map(span, ordered)) * 1.42
        ax_t.set_xlim(0, max_t)
        ax_t.xaxis.grid(True, color=theme["grid"], linewidth=0.6, zorder=1)
        ax_t.tick_params(axis="x", which="major", color=theme["hairline"], labelcolor=theme["ink2"], labelsize=7.4, length=3.0, width=0.8)
        for sp in ("top", "right"):
            ax_t.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax_t.spines[sp].set_color(theme["hairline"])
        ax_m.set_xlim(0.0, 165.0)
        style_pct_mem_x(ax_m, [0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100%\n(BLAST+)" if last else "100%"], theme, tick_fs=7.4)

        title = "Whole-tool wall time (s)" + (f", {tag}" if tag else "")
        if bi == 0:
            add_panel(ax_t, "a", title, theme, sub="upper bar BLAST+, lower bar LOSAT")
            add_panel(ax_m, "b", "Whole-tool peak memory", theme, sub="markers: upper BLAST+, lower LOSAT")
        else:
            add_panel(ax_t, "", title, theme)
        if last:
            ax_t.set_xlabel("Whole-tool wall time (s, linear)", fontsize=7.8, color=theme["ink2"], labelpad=4)
            ax_m.set_xlabel("\u2190 Smaller   LOSAT whole-tool peak memory (% of the BLAST+ run's)", fontsize=7.8, color=theme["ink2"], labelpad=4)

        for i, (yv, r) in enumerate(zip(ys, ordered)):
            if i % 2 == 1:
                ax_l.axhspan(yv - 0.48, yv + 0.48, color=theme["band"], zorder=0)
                ax_t.axhspan(yv - 0.48, yv + 0.48, color=theme["band"], alpha=0.65, zorder=0)
                ax_m.axhspan(yv - 0.48, yv + 0.48, color=theme["band"], alpha=0.65, zorder=0)
            mark = {"no": " \u2020", "not_hashed": " \u2021"}.get(r["final_output_same"], "")
            calls = int(float(r["blast_search_calls_ncbi"]))
            sub = (f"{r['program']} \u00b7 {r['threads']}t \u00b7 {calls} search call{'' if calls == 1 else 's'}, "
                   f"{fmt_sec(num(r, 'ncbi_blast_s_per_call'))}/call" + (" \u00b7 full-size data" if r["dataset_kind"] == "fullsize" else ""))
            ax_l.text(0.01, yv + 0.15, f"{r['tool']}{mark}", ha="left", va="center", fontsize=8.1, fontweight="bold", color=theme["ink"])
            ax_l.text(0.01, yv - 0.21, sub, ha="left", va="center", fontsize=6.4, color=theme["muted"])

            for yb, blast, wall, solid, tint in (
                (yv + 0.19, num(r, "ncbi_blast_union_s"), num(r, "ncbi_tool_wall_s"), theme["ncbi"], theme["ncbi_bar"]),
                (yv - 0.19, num(r, "losat_blast_union_s"), num(r, "losat_tool_wall_s"), theme["losat"], theme["losat_fill"]),
            ):
                ax_t.barh([yb], [blast], height=0.34, color=solid, edgecolor="none", zorder=3)
                ax_t.barh([yb], [wall - blast], left=blast, height=0.34, color=tint, edgecolor=solid, linewidth=0.45, zorder=3)
            sp_v = num(r, "whole_tool_speedup")
            x_lbl = span(r) + max_t * 0.015
            ax_t.text(x_lbl, yv + 0.15, f"{fmt_fold(sp_v)} tool ({fmt_pct(100.0 * num(r, 'blast_share_ncbi'))} BLAST)", ha="left", va="center",
                      fontsize=7.6, fontweight="bold" if sp_v >= 1.5 else "semibold", color=theme["losat"] if sp_v >= 1.25 else theme["ink2"], zorder=5)
            ax_t.text(x_lbl, yv - 0.21, f"LOSAT {fmt_sec(num(r, 'losat_tool_wall_s'))} vs BLAST+ {fmt_sec(num(r, 'ncbi_tool_wall_s'))}",
                      ha="left", va="center", fontsize=6.3, color=theme["muted"], zorder=5)

            lm, nm = num(r, "losat_tree_rss_mib"), num(r, "ncbi_tree_rss_mib")
            pct = draw_shrink_mem_bar(ax_m, yv, lm, nm, theme, height=0.52)
            for xm, y_off, key in ((100.0, 0.13, "peak_in_blast_ncbi"), (min(max(pct, 1.15), 100.0), -0.13, "peak_in_blast_losat")):
                ax_m.scatter([xm], [yv + y_off], s=20, marker="o", facecolors=theme["ink"] if r[key] == "yes" else theme["surface"],
                             edgecolors=theme["ink"], linewidths=0.9, zorder=6)
            ax_m.text(105.0, yv + 0.15, fmt_mem_share(lm, nm), ha="left", va="center", fontsize=7.5,
                      fontweight="bold" if pct < 20.0 else "semibold", color=theme["wasm"] if pct < 25.0 else theme["ink"])
            ax_m.text(105.0, yv - 0.21, f"{fmt_mem(lm, True)} / {fmt_mem(nm, True)}", ha="left", va="center", fontsize=6.3, color=theme["muted"])

        if split is not None:
            sep_y = (ys[split - 1] + ys[split]) / 2.0
            for a in (ax_l, ax_t, ax_m):
                a.axhline(sep_y, color=theme["hairline"], linestyle=":", linewidth=1.0, zorder=2)
            ax_t.text(0.995, sep_y + 0.07, f"below: BLAST+ < {STARTUP_S:g} s per search call", transform=ax_t.get_yaxis_transform(),
                      ha="right", va="bottom", fontsize=6.8, style="italic", color=theme["muted"])
        y_top = bottom - gap_in / fig_h

    add_footer(fig, foot_txt, theme, y_rule=foot_in / fig_h)
    return save_themed(fig, out, "fig2_real_pipelines", dark, theme)


# ---------------------------------------------------------------------------
# Figure 3 (F3=A, MAN DECISIONS 32): 3x2 scaling grid: nested DB subsets + named DBs, query volume, threads
# ---------------------------------------------------------------------------
# Modes whose DBs Fig 3 a/b draws: the modes of the nested DB families (ref_prok megablast, UniRef50 blastp/blastx).
FIG3_DB_MODES = ("megablast", "blastp", "blastx")
MODE_MARKER = {"megablast": "o", "blastn": "o", "blastp": "D", "blastx": "^", "tblastn": "v", "tblastx": "P"}
# Layout only: named-DB label placement per panel ("rss" = a, "wall" = b), keyed by MANIFEST id: "below" (under the
# LOSAT point), "right" (right of the LOSAT point) or (dx, dy) points from the LOSAT point with a leader line;
# default above the BLAST+ point.
FIG3_LABEL_POS = {
    "rss": {"db_swissprot": "below", "db_dmel_pep": "below", "db_silva144_nr99": "right"},
    "wall": {"db_scer_pep": "below", "db_silva144_nr99": (-34, -30)},
}


def both_ok(r: dict[str, str]) -> bool:
    return r["ncbi_status"] == "ok" and r["losat_status"] == "ok"


def fmt_count(v: float) -> str:
    """Compact count label: `200k`, `1.7M`."""
    for div, unit in ((1e6, "M"), (1e3, "k")):
        if v >= div:
            q = v / div
            return f"{q:.0f}{unit}" if abs(q - round(q)) < 1e-9 else f"{q:.1f}{unit}"
    return f"{v:g}"


def set_mem_log_y(ax: plt.Axes, lo_mib: float, hi_mib: float, theme: dict[str, object], fs: float = 7.2) -> None:
    """Log memory axis with power-of-4 MiB ticks (every other one when more than six fit)."""
    ax.set_yscale("log")
    ax.set_ylim(lo_mib, hi_mib)
    ticks = [4.0 ** k for k in range(0, 12) if lo_mib <= 4.0 ** k <= hi_mib]
    if len(ticks) > 6:
        ticks = ticks[::2]
    ax.set_yticks(ticks)
    ax.set_yticklabels([fmt_mem(t, True) for t in ticks], fontsize=fs, color=theme["ink2"])
    hide_minor_y(ax)


def spread_positions(vals: list[float], min_gap: float) -> list[float]:
    """Push label positions apart (same order, at least min_gap) so end labels never overlap."""
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    out = list(vals)
    prev = None
    for i in order:
        if prev is not None and out[i] < prev + min_gap:
            out[i] = prev + min_gap
        prev = out[i]
    return out


def _fig3_db_panel(ax: plt.Axes, fams: dict[tuple[str, str], list[dict[str, str]]], fam_label: dict[tuple[str, str], str],
                   pts: list[dict[str, str]], kn: str, kl: str, xlim: tuple[float, float], theme: dict[str, object], is_mem: bool) -> None:
    lo_c, nc_c = theme["losat"], theme["ncbi"]
    ends = set()
    for (fam, mode), rs in fams.items():
        xs = [int(r["disk_bytes"]) for r in rs]
        mk = MODE_MARKER.get(mode, "o")
        yn, yl = [float(r[kn]) for r in rs], [float(r[kl]) for r in rs]
        ax.plot(xs, yn, ls="--", lw=1.5, color=nc_c, marker=mk, ms=4.2, mfc=theme["surface"], mec=nc_c, mew=1.1, zorder=3)
        ax.plot(xs, yl, ls="-", lw=2.0, color=lo_c, marker=mk, ms=4.6, zorder=4)
        ends.add((xs[-1], mode))
        mid = len(rs) // 2
        # Series label: above-left of the BLAST+ line in a (free space), below-right of the LOSAT line in b.
        lbl_xy, lbl_off, lbl_ha, lbl_va = ((xs[mid], yn[mid]), (-6, 8), "right", "bottom") if is_mem else \
            ((xs[mid], yl[mid]), (6, -9), "left", "top")
        ax.annotate(f"{fam_label[(fam, mode)]} ({mode}), nested {rs[0]['frac_display']}\u2013{rs[-1]['frac_display']}",
                    xy=lbl_xy, xytext=lbl_off, textcoords="offset points", ha=lbl_ha, va=lbl_va,
                    fontsize=6.9, fontweight="semibold", color=theme["ink2"])
        if is_mem:
            ax.annotate(fmt_mem_share(yl[-1], yn[-1], compact=True), xy=(xs[-1], math.sqrt(yn[-1] * yl[-1])), xytext=(6, 0),
                        textcoords="offset points", ha="left", va="center", fontsize=7.6, fontweight="bold", color=lo_c)
        else:
            ax.annotate(fmt_fold(yn[-1] / yl[-1]), xy=(xs[-1], math.sqrt(yn[-1] * yl[-1])), xytext=(6, 0),
                        textcoords="offset points", ha="left", va="center", fontsize=7.6, fontweight="bold", color=lo_c)
    groups: dict[int, list[dict[str, str]]] = defaultdict(list)
    for r in pts:
        x = int(r["db_bytes"])
        mk = MODE_MARKER.get(r["mode"], "o")
        yn, yl = float(r[kn]), float(r[kl])
        ax.plot([x, x], [yl, yn], color=theme["hairline"], lw=0.8, zorder=2)
        ax.scatter([x], [yn], marker=mk, s=28, facecolors=theme["surface"], edgecolors=nc_c, linewidths=1.1, zorder=5)
        ax.scatter([x], [yl], marker=mk, s=32, color=lo_c, edgecolors=theme["surface"], linewidths=0.5, zorder=6)
        if (x, r["mode"]) not in ends:
            groups[x].append(r)
    for x, rs in sorted(groups.items()):
        lbl = min((r["label"] for r in rs), key=len) + ("*" if any(r["anchor"] == "yes" for r in rs) else "")
        pos = next((FIG3_LABEL_POS["rss" if is_mem else "wall"][r["db_name"]] for r in rs
                    if r["db_name"] in FIG3_LABEL_POS["rss" if is_mem else "wall"]), "above")
        y_lo, y_hi = min(float(r[kl]) for r in rs), max(float(r[kn]) for r in rs)
        arrow = None
        if pos == "below":
            y, off, ha, va = y_lo, (0, -7), "center", "top"
        elif pos == "right":
            y, off, ha, va = y_lo, (7, -1), "left", "center"
        elif isinstance(pos, tuple):
            y, off, ha, va = y_lo, pos, "center", "center"
            arrow = dict(arrowstyle="-", color=theme["hairline"], lw=0.6, shrinkA=1, shrinkB=4)
        else:
            y, off, ha, va = y_hi, (0, 6), "center", "bottom"
        ax.annotate(lbl, xy=(x, y), xytext=off, textcoords="offset points", ha=ha, va=va, fontsize=6.7, color=theme["muted"],
                    arrowprops=arrow)
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    xt = [10.0 ** k for k in range(3, 14) if xlim[0] <= 10.0 ** k <= xlim[1]]
    ax.set_xticks(xt)
    ax.set_xticklabels([fmt_bytes(t) for t in xt], fontsize=7.2, color=theme["ink2"])
    style_xy_grid(ax, theme, lw=0.6, plain_y=not is_mem)
    ax.set_xlabel("Database size on disk (log)", fontsize=7.6, color=theme["ink2"])


def _fig3_query_panel(fig: plt.Figure, rect_t: list[float], rect_r: list[float], rows: list[dict[str, str]],
                      letter: str, theme: dict[str, object]) -> None:
    """Wall time (top) and peak memory (bottom) vs query count; an arm that is not ok is a marked status, not a value."""
    lo_c, nc_c = theme["losat"], theme["ncbi"]
    rows = sorted(rows, key=lambda r: int(r["n_queries"]))
    ax_t, ax_r = fig.add_axes(rect_t), fig.add_axes(rect_r)
    for ax in (ax_t, ax_r):
        ax.set_facecolor(theme["surface"])
        ax.set_xscale("log")
    notes: dict[str, list[str]] = defaultdict(list)
    walls: list[float] = []
    for arm, col, ls, name in (("ncbi", nc_c, "--", "BLAST+"), ("losat", lo_c, "-", "LOSAT")):
        ok = [r for r in rows if r[f"{arm}_status"] == "ok"]
        xs = [int(r["n_queries"]) for r in ok]
        mfc = theme["surface"] if arm == "ncbi" else col
        for ax, key in ((ax_t, f"{arm}_wall_s"), (ax_r, f"{arm}_rss_mib")):
            ax.plot(xs, [float(r[key]) for r in ok], ls=ls, lw=1.6 if arm == "ncbi" else 2.0, color=col, marker="o",
                    ms=4.2, mfc=mfc, mec=col, mew=1.1, zorder=3 if arm == "ncbi" else 4)
        walls += [float(r[f"{arm}_wall_s"]) for r in rows if r[f"{arm}_wall_s"]]
        for r in rows:
            st = r[f"{arm}_status"]
            if st in ("ok", "not_run") or not r[f"{arm}_wall_s"]:
                continue
            mk = "^" if st.startswith("timeout") else "X"
            ax_t.scatter([int(r["n_queries"])], [float(r[f"{arm}_wall_s"])], marker=mk, s=40, facecolors=theme["surface"],
                         edgecolors=col, linewidths=1.3, zorder=6)
            notes[fmt_status(st)].append(f"{name} {fmt_count(int(r['n_queries']))}")
            m = re.fullmatch(r"timeout_(\d+)s", st)
            if m:
                ax_t.axhline(float(m.group(1)), color=theme["muted"], ls=":", lw=0.9, zorder=2)
    if notes:
        txt = "; ".join((f"open triangles: {k} ({', '.join(v)})" if k.startswith(("stopped", "timed")) else f"crosses: {k} ({', '.join(v)})")
                       for k, v in sorted(notes.items()))
        ax_t.text(0.015, 0.97, textwrap.fill(txt, 120), transform=ax_t.transAxes, ha="left", va="top", fontsize=6.6, color=theme["muted"])
    pair = [r for r in rows if both_ok(r)]
    if pair:
        r = pair[-1]
        ln, ll = float(r["ncbi_rss_mib"]), float(r["losat_rss_mib"])
        ax_r.annotate(fmt_mem_share(ll, ln, compact=True), xy=(int(r["n_queries"]), math.sqrt(ln * ll)), xytext=(-6, 0),
                      textcoords="offset points", ha="right", va="center", fontsize=7.4, fontweight="bold", color=lo_c)
    qs = [int(r["n_queries"]) for r in rows]
    xlim = (min(qs) / 1.6, max(qs) * 1.6)
    xt = [10.0 ** k for k in range(0, 9) if xlim[0] <= 10.0 ** k <= xlim[1]]
    rss = [float(r[f"{a}_rss_mib"]) for r in rows for a in ("ncbi", "losat") if r[f"{a}_status"] == "ok"]
    ax_t.set_yscale("log")
    ax_t.set_ylim(min(walls) / 1.8, max(walls) * 20.0)
    set_mem_log_y(ax_r, min(rss) / 1.6, max(rss) * 1.8, theme)
    for ax in (ax_t, ax_r):
        ax.set_xlim(*xlim)
        ax.set_xticks(xt)
        style_xy_grid(ax, theme, lw=0.55, plain_y=ax is ax_t)
        ax.tick_params(axis="y", labelsize=7.0)
    ax_t.set_xticklabels([])
    ax_r.set_xticklabels([fmt_count(t) for t in xt], fontsize=7.2, color=theme["ink2"])
    ax_t.set_ylabel("Wall time (s)", fontsize=7.4, color=theme["ink2"])
    ax_r.set_ylabel("Peak memory", fontsize=7.4, color=theme["ink2"])
    r0 = rows[0]
    ax_r.set_xlabel(f"Query sequences ({fmt_count(min(qs))}\u2013{fmt_count(max(qs))}, nested; log)", fontsize=7.6, color=theme["ink2"])
    add_panel(ax_t, letter, f"Query volume: {r0['series_label']}", theme, y=1.06, sub=f"{r0['threads']} threads, warm")


def render_fig3(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    meta = read_meta(snap)
    subsets = read_tsv(snap / "db_subsets.tsv")
    named = read_tsv(snap / "named_dbs.tsv")
    qvol = read_tsv(snap / "query_volume.tsv")
    thr_all = read_tsv(snap / "thread_scaling.tsv")
    thr = [r for r in thr_all if r["preferred_series"] == "yes"]
    lo_c, nc_c = theme["losat"], theme["ncbi"]
    ncbi_v = meta.get("ncbi_version", "")

    fams: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for r in subsets:
        if r["cache"] == "warm" and both_ok(r):
            fams[(r["family"], r["mode"])].append(r)
    for rs in fams.values():
        rs.sort(key=lambda r: int(r["disk_bytes"]))
    fam_label = {(r["family"], r["mode"]): r["family_label"] for r in subsets}
    pts = [r for r in named if r["mode"] in FIG3_DB_MODES and r["cache"] == "warm" and both_ok(r)]
    cold = [r for r in named if r["mode"] in FIG3_DB_MODES and r["cache"] == "cold" and both_ok(r)]
    xs_all = [int(r["disk_bytes"]) for rs in fams.values() for r in rs] + [int(r["db_bytes"]) for r in pts]
    xlim = (min(xs_all) / 2.5, max(xs_all) * 3.0)

    full = next((rs[-1] for (fam, _m), rs in sorted(fams.items()) if float(rs[-1]["frac"]) == 1.0), None)
    if full:
        title = (f"LOSAT's peak memory stays near flat as the database grows: {fmt_mem(float(full['losat_rss_mib']))} on the full "
                 f"{full['family_label']}, {fmt_mem_share(float(full['losat_rss_mib']), float(full['ncbi_rss_mib']))} of BLAST+'s")
    else:
        title = "Scaling with database size, query volume and threads"
    q_ser = list(dict.fromkeys(r["series"] for r in qvol))
    by_ser = {s: [r for r in qvol if r["series"] == s] for s in q_ser}
    q_ser.sort(key=lambda s: (by_ser[s][0]["mode"] != "megablast", s))
    t_modes: list[str] = []
    for r in thr:
        if r["mode"] not in t_modes:
            t_modes.append(r["mode"])
    t_all = sorted({int(r["threads"]) for r in thr})
    fig = new_fig((13.4, 11.6), theme)
    add_header(
        fig,
        title,
        f"a, b  nested subsets of one database (lines) and named databases (points), 16 threads, warm cache  \u00b7  c, d  query volume  "
        f"\u00b7  e, f  {t_all[0]} \u2192 {t_all[-1]} threads ({', '.join(t_modes)})",
        theme,
        y_title=0.980,
        y_sub=0.955,
    )
    modes_drawn = [m for m in FIG3_DB_MODES if any(r["mode"] == m for r in pts) or any(k[1] == m for k in fams)]
    handles = [
        Line2D([0], [0], marker="o", color=lo_c, ms=5.4, lw=2.0, label="LOSAT (filled, solid)"),
        Line2D([0], [0], marker="o", color=nc_c, mfc=theme["surface"], mec=nc_c, ms=5.0, lw=1.5, ls="--", label=f"NCBI BLAST+ {ncbi_v} (open, dashed)"),
    ] + [
        Line2D([0], [0], marker=MODE_MARKER.get(m, "o"), ls="none", color=theme["muted"], ms=5.0, label=m) for m in modes_drawn
    ]
    if any(r["anchor"] == "yes" for r in pts):
        handles.append(Line2D([0], [0], ls="none", label="* committed standard runs"))
    add_legend(fig, handles, y=0.921, ncol=len(handles), fs=7.6, colsp=1.6)

    # Row 1: a (peak memory) and b (wall time) vs DB size
    rss_vals = [float(r[k]) for rs in fams.values() for r in rs for k in ("ncbi_rss_mib", "losat_rss_mib")]
    rss_vals += [float(r[k]) for r in pts for k in ("ncbi_rss_mib", "losat_rss_mib")]
    wall_vals = [float(r[k]) for rs in fams.values() for r in rs for k in ("ncbi_wall_s", "losat_wall_s")]
    wall_vals += [float(r[k]) for r in pts for k in ("ncbi_wall_s", "losat_wall_s")]
    ax_a = fig.add_axes([0.068, 0.672, 0.405, 0.200])
    ax_a.set_facecolor(theme["surface"])
    _fig3_db_panel(ax_a, fams, fam_label, pts, "ncbi_rss_mib", "losat_rss_mib", xlim, theme, True)
    set_mem_log_y(ax_a, min(rss_vals) / 1.7, max(rss_vals) * 3.0, theme)
    ax_a.set_ylabel("Peak memory (max RSS, log)", fontsize=7.8, color=theme["ink2"])
    add_panel(ax_a, "a", "Database size \u2192 peak memory", theme, y=1.04, sub="label at line end: LOSAT's share of BLAST+")
    ax_b = fig.add_axes([0.565, 0.672, 0.410, 0.200])
    ax_b.set_facecolor(theme["surface"])
    _fig3_db_panel(ax_b, fams, fam_label, pts, "ncbi_wall_s", "losat_wall_s", xlim, theme, False)
    ax_b.set_yscale("log")
    ax_b.set_ylim(min(wall_vals) / 2.0, max(wall_vals) * 5.0)
    style_xy_grid(ax_b, theme, lw=0.6, plain_y=True)
    ax_b.set_ylabel("Wall time (s, log)", fontsize=7.8, color=theme["ink2"])
    add_panel(ax_b, "b", "Database size \u2192 wall time", theme, y=1.04, sub="label at line end: LOSAT N\u00d7 faster")
    if cold:
        ctxt = "Cold cache, BLAST+ vs LOSAT:\n" + "\n".join(
            f"{r['label']}{'*' if r['anchor'] == 'yes' else ''}: {fmt_sec(float(r['ncbi_wall_s']))} vs {fmt_sec(float(r['losat_wall_s']))} "
            f"({fmt_fold(float(r['ncbi_wall_s']) / float(r['losat_wall_s']))} faster)" for r in cold)
        ax_b.text(0.015, 0.965, ctxt, transform=ax_b.transAxes, ha="left", va="top", fontsize=6.7, color=theme["ink2"], linespacing=1.3,
                  bbox=dict(boxstyle="round,pad=0.25", facecolor=theme["surface"], edgecolor=theme["grid"], lw=0.6))

    # Row 2: c, d query volume (time over memory)
    for letter, ser, x0, w in (("c", q_ser[0], 0.068, 0.405), ("d", q_ser[1] if len(q_ser) > 1 else None, 0.565, 0.410)):
        if ser is None:
            continue
        _fig3_query_panel(fig, [x0, 0.478, w, 0.105], [x0, 0.362, w, 0.105], by_ser[ser], letter, theme)

    # Row 3: e thread speed, f thread memory
    palette = [theme["diamond"], theme["mmseqs"], theme["wasm"], theme["vsearch"]]
    tcol = {m: palette[i % len(palette)] for i, m in enumerate(t_modes)}
    series = {m: sorted([r for r in thr if r["mode"] == m], key=lambda r: int(r["threads"])) for m in t_modes}
    t_hi = t_all[-1]
    ax_e = fig.add_axes([0.068, 0.094, 0.405, 0.190])
    ax_f = fig.add_axes([0.565, 0.094, 0.410, 0.190])
    ax_e.plot([1, t_hi], [1, t_hi], ls=":", color=theme["muted"], lw=1.2, zorder=1)
    ax_e.text(t_hi * 0.93, t_hi * 0.98, f"ideal (linear, {t_hi}\u00d7)", ha="right", va="bottom", fontsize=6.8, style="italic", color=theme["muted"])
    e_ends: list[tuple[float, str, str]] = []
    f_ends: list[tuple[float, str, str]] = []
    for m in t_modes:
        rs = series[m]
        col = tcol[m]
        xs = [int(r["threads"]) for r in rs]
        l1, n1 = float(rs[0]["losat_wall_s"]), float(rs[0]["ncbi_wall_s"])
        sl = [l1 / float(r["losat_wall_s"]) for r in rs]
        sn = [n1 / float(r["ncbi_wall_s"]) for r in rs]
        ax_e.plot(xs, sn, ls="--", lw=1.4, color=col, marker="o", ms=3.8, mfc=theme["surface"], mec=col, mew=1.0, alpha=0.85, zorder=3)
        ax_e.plot(xs, sl, ls="-", lw=2.0, color=col, marker="o", ms=4.4, zorder=4)
        e_ends.append((sl[-1], f"{m} {sl[-1]:.1f}\u00d7", col))
        ml, mn = [float(r["losat_rss_mib"]) for r in rs], [float(r["ncbi_rss_mib"]) for r in rs]
        ax_f.plot(xs, mn, ls="--", lw=1.4, color=col, marker="o", ms=3.8, mfc=theme["surface"], mec=col, mew=1.0, alpha=0.85, zorder=3)
        ax_f.plot(xs, ml, ls="-", lw=2.0, color=col, marker="o", ms=4.4, zorder=4)
        f_ends.append((math.log10(math.sqrt(ml[-1] * mn[-1])), f"{m} {fmt_mem_share(ml[-1], mn[-1], compact=True)}", col))
    for ax, ends, gap, logy in ((ax_e, e_ends, 1.05, False), (ax_f, f_ends, 0.16, True)):
        ys = spread_positions([e[0] for e in ends], gap)
        for (_v, txt, col), y in zip(ends, ys):
            ax.text(t_hi * 1.06, 10.0 ** y if logy else y, txt, ha="left", va="center", fontsize=7.2, fontweight="bold", color=col)
    sp = [float(r["speedup"]) for r in thr if r["speedup"]]
    if sp:
        ax_e.text(0.02, 0.95, f"LOSAT vs BLAST+ at the same thread count: {fmt_fold(min(sp))}\u2013{fmt_fold(max(sp))} faster",
                  transform=ax_e.transAxes, ha="left", va="top", fontsize=6.9, color=theme["ink2"])
    for ax in (ax_e, ax_f):
        ax.set_facecolor(theme["surface"])
        ax.set_xlim(0.4, t_hi * 1.42)
        ax.set_xticks(t_all)
        ax.set_xticklabels([str(t) for t in t_all], fontsize=7.2, color=theme["ink2"])
        ax.set_xlabel("Threads", fontsize=7.6, color=theme["ink2"])
    ax_e.set_ylim(0, t_hi * 1.12)
    style_xy_grid(ax_e, theme, lw=0.6, clear_mx=False)
    ax_e.set_ylabel("Self-speedup vs 1 thread (\u00d7)", fontsize=7.8, color=theme["ink2"])
    add_panel(ax_e, "e", f"Threads \u2192 speed ({t_all[0]}\u2013{t_hi})", theme, y=1.04, sub="solid = LOSAT \u00b7 dashed = BLAST+ \u00b7 label: LOSAT at 16t")
    mvals = [float(r[k]) for r in thr for k in ("ncbi_rss_mib", "losat_rss_mib")]
    set_mem_log_y(ax_f, min(mvals) / 1.6, max(mvals) * 1.8, theme)
    style_xy_grid(ax_f, theme, lw=0.6, clear_mx=False)
    ax_f.set_ylabel("Peak memory (max RSS, log)", fontsize=7.8, color=theme["ink2"])
    add_panel(ax_f, "f", f"Threads \u2192 peak memory ({t_all[0]}\u2013{t_hi})", theme, y=1.04, sub=f"solid = LOSAT \u00b7 dashed = BLAST+ \u00b7 label: LOSAT's share at {t_hi}t")

    def _builds(rows: list[dict[str, str]]) -> str:
        return ", ".join(sorted({short_sha(r["build"]) for r in rows}))

    anchors = [r for r in named if r["anchor"] == "yes"]
    not_drawn_mode = [r for r in named if r["mode"] not in FIG3_DB_MODES]
    not_ok = [r for r in named if r["mode"] in FIG3_DB_MODES and not both_ok(r)]
    sub_bad = [r for r in subsets if not both_ok(r)]
    miss = []
    if not_drawn_mode:
        miss.append(f"{len(not_drawn_mode)} named-DB rows of {', '.join(sorted({r['mode'] for r in not_drawn_mode}))}")
    if not_ok or sub_bad:
        bad = not_ok + sub_bad
        sts = sorted({fmt_status(r[f'{a}_status']) for r in bad for a in ("ncbi", "losat") if r[f"{a}_status"] != "ok"})
        miss.append(f"{len(bad)} DB rows with an arm not ok ({'; '.join(sts)})")
    fams_present = sorted({r["family_label"] for r in subsets})
    ur50_note = "" if any(r["family"] == "ur50" for r in subsets) else " UniRef50 nested subsets are not in this snapshot."
    th_src = sorted({r["series_source"] for r in thr})
    th_txt = "committed standard runs" if th_src == ["standard_grid"] else ", ".join(th_src)
    # Thread series of modes with no complete 1-16t series (schema: series_complete / preferred_series) are counted here.
    th_left = [r for r in thr_all if r["mode"] not in set(t_modes)]
    th_miss = ""
    if th_left:
        n_t = len(t_all)
        why = sorted({fmt_status(r[f"{a}_status"]) for r in th_left for a in ("ncbi", "losat") if r[f"{a}_status"] != "ok"})
        by_series = defaultdict(set)
        for r in th_left:
            by_series[r["series_id"]].add(int(r["threads"]))
        if any(len(ts) < n_t for ts in by_series.values()):
            why.append("a thread count not run")
        th_miss = (f" Not drawn in e, f: incomplete thread series of {', '.join(sorted({r['mode'] for r in th_left}))}"
                   f" ({', or '.join(why)}).")
    add_footer(
        fig,
        f"LOSAT builds: a, b {_builds([r for rs in fams.values() for r in rs] + [r for r in pts if r['anchor'] != 'yes'])}"
        f"{f' (* {_builds(anchors)})' if anchors else ''}; c, d {_builds(qvol)}; e, f {_builds(thr)} ({th_txt}). NCBI BLAST+ {ncbi_v}, {short_hw(meta)}.\n"
        f"Lines join only nested subsets of one database ({', '.join(fams_present)}); named databases are separate points joined to their BLAST+ value."
        f"{ur50_note} BLAST+ peak RSS includes memory-mapped database pages.\n"
        f"Not drawn in a, b: {'; '.join(miss) if miss else 'none'}.{th_miss}",
        theme,
        y_rule=0.046,
    )
    return save_themed(fig, out, "fig3_scaling", dark, theme, dpi=180)


# ---------------------------------------------------------------------------
# Figure 4 (MAN DECISIONS 32): SCOPe40 sensitivity vs speedup (main) + UniRef50 and SILVA 144 vs heuristic tools
# ---------------------------------------------------------------------------
FIG4_MARKER = {"NCBI BLAST+": "s", "LOSAT": "o", "DIAMOND": "^", "MMseqs2": "D", "vsearch": "P"}
# Layout only: SCOPe label offsets in points (dx, dy, ha) per (tool, setting_label); default right of the point.
FIG4_SCOP_LABEL = {
    ("NCBI BLAST+", "blastp"): (8, 0, "left"),
    ("NCBI BLAST+", "blastp-fast"): (8, 0, "left"),
    ("LOSAT", "blastp"): (9, 0, "left"),
    ("LOSAT", "blastp-fast"): (-9, 0, "right"),
    ("MMseqs2", "-s 7.5"): (34, 4, "left"),
    ("MMseqs2", "-s 7.5, precomputed index"): (40, -12, "left"),
    ("MMseqs2", "-s 7.5, max-seqs 100000"): (9, 0, "left"),
    ("MMseqs2", "-s 6.0"): (-9, 4, "right"),
    ("DIAMOND", "ultra-sensitive"): (9, 0, "left"),
    ("DIAMOND", "very-sensitive"): (9, 0, "left"),
}


def _fig4_scop_panel(ax: plt.Axes, scop: list[dict[str, str]], theme: dict[str, object], tcol: dict[str, str]) -> dict[str, object]:
    base = next(r for r in scop if r["baseline"] == "yes")
    ncbi_by_mode = {r["mode"]: r for r in scop if r["tool"] == "NCBI BLAST+"}
    xy: list[tuple[dict[str, str], float, float]] = []
    for r in scop:
        x = float(r["auc1"])
        if r["tool"] == "LOSAT" and r["same_output_as_ncbi"] == "yes" and r["ncbi_pair_mode"] in ncbi_by_mode:
            x = float(ncbi_by_mode[r["ncbi_pair_mode"]]["auc1"])
        xy.append((r, x, float(r["speedup_vs_blastp"])))
    for r, x, y in xy:
        col = tcol[r["tool"]]
        if r["from_speedup_vs_blastp"]:
            fx, fy = float(r["from_auc1"]), float(r["from_speedup_vs_blastp"])
            ax.scatter([fx], [fy], marker=FIG4_MARKER[r["tool"]], s=16, color=col, alpha=0.40, edgecolors="none", zorder=3)
            ax.annotate("", xy=(x, y), xytext=(fx, fy), zorder=3,
                        arrowprops=dict(arrowstyle="-|>", color=col, lw=0.8, alpha=0.55, ls=(0, (2.5, 2)), shrinkA=3, shrinkB=6, mutation_scale=7))
        if r["tool"] == "LOSAT" and r["ncbi_pair_mode"] in ncbi_by_mode:
            nr = ncbi_by_mode[r["ncbi_pair_mode"]]
            ax.plot([x, x], [float(nr["speedup_vs_blastp"]), y], ls=":", lw=1.3, color=col, zorder=4)
    q_base = base["query_set"]
    for r, x, y in xy:
        col = tcol[r["tool"]]
        is_lo = r["tool"] == "LOSAT"
        if is_lo:
            ax.scatter([x], [y], marker="o", s=74, facecolors=theme["surface"], edgecolors=col, linewidths=2.2, zorder=7)
        else:
            ax.scatter([x], [y], marker=FIG4_MARKER[r["tool"]], s=58 if r["tool"] != "MMseqs2" else 50, color=col, edgecolors=theme["surface"], linewidths=0.6, zorder=6)
        prefix = {"NCBI BLAST+": "BLAST+ ", "LOSAT": "LOSAT "}.get(r["tool"], "")
        tag = "" if r["query_set"] == q_base else f"  [{fmt_count(int(r['n_queries']))}]"
        dx, dy, ha = FIG4_SCOP_LABEL.get((r["tool"], r["setting_label"]), (8, 0, "left"))
        ax.annotate(f"{prefix}{r['setting_label']}  {fmt_fold(y)}{tag}", xy=(x, y), xytext=(dx, dy), textcoords="offset points",
                    ha=ha, va="center", fontsize=7.6 if is_lo else 7.0, fontweight="bold" if is_lo else "normal",
                    color=col if r["tool"] != "NCBI BLAST+" else theme["ink2"], zorder=8,
                    arrowprops=dict(arrowstyle="-", color=theme["hairline"], lw=0.6, shrinkA=0, shrinkB=5) if abs(dx) > 20 or abs(dy) > 10 else None)
    ys = [y for _r, _x, y in xy]
    ax.set_yscale("log")
    ax.set_ylim(min(ys) / 1.7, max(ys) * 2.4)
    yt = [10.0 ** k for k in range(0, 6) if 10.0 ** k <= max(ys) * 2.4]
    ax.set_yticks(yt)
    ax.set_yticklabels([f"{t:,.0f}\u00d7" for t in yt], fontsize=7.6, color=theme["ink2"])
    ax.set_xlim(0.10, 0.80)
    ax.set_xticks([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
    ax.set_xticklabels(["0.1", "0.2", "0.3", "0.4", "0.5", "0.6", "0.7"], fontsize=7.6, color=theme["ink2"])
    style_xy_grid(ax, theme, lw=0.6)
    ax.set_xlabel("Sensitivity: SCOPe40 AUC1 (family level, up to the first false positive)  \u2192", fontsize=8.0, color=theme["ink2"])
    ax.set_ylabel("Speedup over NCBI BLAST+ blastp (per-query wall time, log)  \u2191", fontsize=8.0, color=theme["ink2"])
    return {"base": base, "q_base": q_base}


def render_fig4(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    scop = read_tsv(snap / "scop_auc1.tsv")
    ur50 = [r for r in read_tsv(snap / "vs_heuristics_uniref50.tsv") if r["exact_ncbi_parity"] != "baseline_retimed"]
    silva = read_tsv(snap / "vs_heuristics_silva.tsv")
    tcol = {"LOSAT": theme["losat"], "NCBI BLAST+": theme["ncbi"], "DIAMOND": theme["diamond"], "MMseqs2": theme["mmseqs"], "vsearch": theme["vsearch"]}

    base = next(r for r in scop if r["baseline"] == "yes")
    lo_main = next(r for r in scop if r["tool"] == "LOSAT" and r["ncbi_pair_mode"] == base["mode"])
    fig = new_fig((14.4, 9.4), theme)
    add_header(
        fig,
        f"LOSAT {lo_main['setting_label']} keeps BLAST+'s SCOPe40 sensitivity (AUC1 {float(base['auc1']):.3f}) and runs "
        f"{fmt_fold(float(lo_main['speedup_vs_blastp']))} faster; heuristic aligners trade sensitivity for speed",
        f"a  SCOPe40, {base['threads']} threads: sensitivity vs speedup per query over NCBI BLAST+ blastp   "
        f"b  UniRef50, {ur50[0]['threads']} threads   c  SILVA 144, {silva[0]['threads']} threads",
        theme,
        y_title=0.976,
        y_sub=0.946,
    )
    vers: dict[str, list[str]] = defaultdict(list)
    for r in scop:
        if r["version"] not in vers[r["tool"]]:
            vers[r["tool"]].append(r["version"])
    for r in ur50 + silva:
        v = r["build_note"].replace(r["tool"], "").strip()
        if r["tool"] != "LOSAT" and v and v not in vers[r["tool"]]:
            vers[r["tool"]].append(v)
    lo_same = all(r["same_output_as_ncbi"] == "yes" for r in scop if r["tool"] == "LOSAT")
    handles = [
        Line2D([0], [0], marker=FIG4_MARKER["NCBI BLAST+"], ls="none", ms=6.4, color=tcol["NCBI BLAST+"], label=f"NCBI BLAST+ {', '.join(vers['NCBI BLAST+'])}"),
        Line2D([0], [0], marker=FIG4_MARKER["LOSAT"], ls="none", ms=7.0, mfc=theme["surface"], mec=tcol["LOSAT"], mew=2.0,
               label="LOSAT (same output as BLAST+: same AUC1, dotted line)" if lo_same else "LOSAT"),
        Line2D([0], [0], marker=FIG4_MARKER["DIAMOND"], ls="none", ms=6.8, color=tcol["DIAMOND"], label=f"DIAMOND {' (a) / '.join(vers['DIAMOND'])}{' (b)' if len(vers['DIAMOND']) > 1 else ''}"),
        Line2D([0], [0], marker=FIG4_MARKER["MMseqs2"], ls="none", ms=5.8, color=tcol["MMseqs2"], label=f"MMseqs2 {' (a) / '.join(vers['MMseqs2'])}{' (b)' if len(vers['MMseqs2']) > 1 else ''}"),
        Line2D([0], [0], marker=FIG4_MARKER["vsearch"], ls="none", ms=6.6, color=tcol["vsearch"], label=f"vsearch {', '.join(vers['vsearch'])} (c)"),
    ]
    add_legend(fig, handles, y=0.914, ncol=5, fs=7.6, colsp=1.6)

    # Panel a: SCOPe40
    ax_a = fig.add_axes([0.062, 0.135, 0.470, 0.680])
    ax_a.set_facecolor(theme["surface"])
    _fig4_scop_panel(ax_a, scop, theme, tcol)
    add_panel(ax_a, "a", f"SCOPe40: sensitivity vs speed ({base['threads']} threads)", theme, y=1.018)

    # Panel b: UniRef50 rows (wall time, memory share of BLAST+ blastp, agreement)
    qsets = sorted({r["query_set"] for r in ur50}, key=lambda q: int(re.sub(r"\D", "", q) or 0))
    q_big, q_small = qsets[-1], qsets[0]
    tool_rank = {"LOSAT": 0, "NCBI BLAST+": 1, "DIAMOND": 2, "MMseqs2": 3}
    arms: list[str] = []
    for r in ur50:
        if r["arm_id"] not in arms:
            arms.append(r["arm_id"])
    by = {(r["query_set"], r["arm_id"]): r for r in ur50}
    first = {a: next(r for r in ur50 if r["arm_id"] == a) for a in arms}
    modes_lo_nc = [m for m in dict.fromkeys(r["mode"] for r in ur50 if r["tool"] in ("LOSAT", "NCBI BLAST+"))]

    def _arm_key(a: str) -> tuple[int, int, int, int]:
        r = first[a]
        grp = 0 if r["tool"] in ("LOSAT", "NCBI BLAST+") else tool_rank[r["tool"]]
        mi = modes_lo_nc.index(r["mode"]) if grp == 0 else 0
        return (grp, mi, tool_rank[r["tool"]], tsv_order.index(a))

    tsv_order = list(arms)
    arms.sort(key=_arm_key)
    nc_base = {q: next(r for r in ur50 if r["query_set"] == q and r["exact_ncbi_parity"] == "baseline") for q in qsets}
    n_rows = len(arms)
    ys = [float(n_rows - 1 - i) for i in range(n_rows)]
    y0, h = 0.475, 0.300
    ax_w = fig.add_axes([0.674, y0, 0.098, h])
    ax_m = fig.add_axes([0.788, y0, 0.100, h])
    ax_r = fig.add_axes([0.904, y0, 0.074, h])
    walls = [float(r["wall_s"]) for r in ur50]
    shares = [100.0 * float(r["max_rss_gib"]) / float(nc_base[r["query_set"]]["max_rss_gib"]) for r in ur50]
    for ax in (ax_w, ax_m, ax_r):
        ax.set_facecolor(theme["surface"])
        ax.set_ylim(-0.6, n_rows - 0.4)
        for i, yv in enumerate(ys):
            if i % 2 == 1:
                ax.axhspan(yv - 0.5, yv + 0.5, color=theme["band"], zorder=0)
    for a, yv in zip(arms, ys):
        r0 = first[a]
        col = tcol[r0["tool"]]
        mk = FIG4_MARKER[r0["tool"]]
        for q, filled in ((q_small, False), (q_big, True)):
            r = by.get((q, a))
            if r is None:
                continue
            share = 100.0 * float(r["max_rss_gib"]) / float(nc_base[q]["max_rss_gib"])
            for ax, v in ((ax_w, float(r["wall_s"])), (ax_m, share), (ax_r, 100.0 * float(r["recall_uncapped"]))):
                ax.scatter([v], [yv], marker=mk, s=30 if filled else 26, facecolors=col if filled else theme["surface"],
                           edgecolors=col, linewidths=1.2, zorder=5 if filled else 4)
        rb = by.get((q_big, a))
        if r0["tool"] == "LOSAT" and rb is not None:
            ax_m.annotate(fmt_mem_share(float(rb["max_rss_gib"]), float(nc_base[q_big]["max_rss_gib"]), compact=True),
                          xy=(100.0 * float(rb["max_rss_gib"]) / float(nc_base[q_big]["max_rss_gib"]), yv), xytext=(6, 0),
                          textcoords="offset points", ha="left", va="center", fontsize=6.8, fontweight="bold", color=col)
    lbls = []
    for a in arms:
        r0 = first[a]
        lbls.append(f"{'BLAST+' if r0['tool'] == 'NCBI BLAST+' else r0['tool']} {r0['mode']}")
    ax_w.set_yticks(ys)
    ax_w.set_yticklabels(lbls, fontsize=6.8, color=theme["ink"])
    for t, a in zip(ax_w.get_yticklabels(), arms):
        if first[a]["tool"] == "LOSAT":
            t.set_color(theme["losat"])
            t.set_fontweight("bold")
    ax_w.tick_params(axis="y", length=0, pad=4)
    for ax in (ax_m, ax_r):
        ax.set_yticks([])
    w_lo, w_hi = min(walls) / 1.8, max(walls) * 1.8
    wt = [10.0 ** k for k in range(0, 6) if w_lo <= 10.0 ** k <= w_hi]
    style_log_x(ax_w, wt, [f"{t:,.0f}" for t in wt], theme, tick_fs=6.9)
    ax_w.set_xlim(w_lo, w_hi)
    s_lo, s_hi = min(shares) / 2.0, max(shares) * 2.0
    st = [10.0 ** k for k in range(-1, 5) if s_lo <= 10.0 ** k <= s_hi]
    style_log_x(ax_m, st, [f"{t:.0f}%" if t >= 1 else f"{t:g}%" for t in st], theme, tick_fs=6.7)
    ax_m.axvline(100.0, color=theme["ref"], lw=1.0, zorder=2)
    ax_m.set_xlim(s_lo, s_hi * 2.2)
    rec = [100.0 * float(r["recall_uncapped"]) for r in ur50]
    r_lo = math.floor(min(rec) / 10.0) * 10.0 - 2.0
    ax_r.set_xlim(r_lo, 103.0)
    rt = [v for v in (50, 60, 70, 80, 90, 100) if v >= r_lo]
    for tk in rt:
        ax_r.axvline(tk, color=theme["ref"] if tk == 100 else theme["grid"], lw=1.0 if tk == 100 else 0.6, zorder=1)
    rt_l = rt[::-2][::-1] if len(rt) > 3 else rt
    ax_r.set_xticks(rt_l)
    ax_r.set_xticklabels([f"{t}%" for t in rt_l], fontsize=6.9, color=theme["ink2"])
    for sp_ in ("top", "right", "left"):
        ax_r.spines[sp_].set_visible(False)
    ax_r.spines["bottom"].set_color(theme["hairline"])
    ax_r.tick_params(axis="x", color=theme["hairline"], length=3.0, width=0.8)
    for ax, ttl in ((ax_w, "Wall time (s, log)"), (ax_m, "Peak memory, share of\nBLAST+ blastp's (log)"),
                    (ax_r, "Agreement with BLAST+\n(share of BLAST+'s\nhits found)")):
        ax.text(0.5, 1.02, ttl, transform=ax.transAxes, ha="center", va="bottom", fontsize=6.8, fontweight="semibold", color=theme["ink2"], linespacing=1.15)
    n_big, n_small = int(re.sub(r"\D", "", q_big)), int(re.sub(r"\D", "", q_small))
    fig.text(0.583, y0 + h + 0.072, f"b  UniRef50 ({ur50[0]['threads']} threads)", fontsize=9.4, fontweight="bold", color=theme["ink"], va="bottom")
    fig.text(0.978, y0 + h + 0.072, f"filled = {n_big:,} queries \u00b7 open = {n_small:,}", fontsize=7.0, color=theme["muted"], va="bottom", ha="right")

    # Panel c: SILVA 144 dumbbells (wall time, peak memory)
    cases: list[str] = []
    for r in silva:
        if r["case"] not in cases:
            cases.append(r["case"])
    by_sc = {(r["case"], r["arm"]): r for r in silva}
    star = {c for c in cases if by_sc.get((c, "losat"), {}).get("parity", "").startswith("same_as_ncbi_n")}
    ys_s = [float(len(cases) - 1 - i) for i in range(len(cases))]
    yc, hc = 0.135, 0.215
    ax_ct = fig.add_axes([0.674, yc, 0.140, hc])
    ax_cm = fig.add_axes([0.838, yc, 0.140, hc])
    for p_idx, (ax, metric) in enumerate(((ax_ct, "wall_s"), (ax_cm, "max_rss_mib"))):
        ax.set_facecolor(theme["surface"])
        ax.set_ylim(-0.62, len(cases) - 0.35)
        vals_all = [float(r[metric]) for r in silva]
        for i, (yv, cid) in enumerate(zip(ys_s, cases)):
            if i % 2 == 1:
                ax.axhspan(yv - 0.5, yv + 0.5, color=theme["band"], zorder=0)
            arms_c = [r["arm"] for r in silva if r["case"] == cid]
            vals = [float(by_sc[(cid, a)][metric]) for a in arms_c]
            ax.plot([min(vals), max(vals)], [yv, yv], color=theme["hairline"], lw=1.6, zorder=2)
            for a in arms_c:
                r = by_sc[(cid, a)]
                ax.scatter([float(r[metric])], [yv], marker=FIG4_MARKER[r["tool"]], s=46 if a == "losat" else 38,
                           color=tcol[r["tool"]], zorder=5 if a == "losat" else 4)
            lo_v, nc_v = float(by_sc[(cid, "losat")][metric]), float(by_sc[(cid, "ncbi")][metric])
            lo_txt = fmt_sec(lo_v) if p_idx == 0 else f"{fmt_mem(lo_v, True)} ({fmt_mem_share(lo_v, nc_v, compact=True)})"
            ax.text(lo_v, yv + 0.22, lo_txt, ha="center", va="bottom", fontsize=6.7, fontweight="bold", color=theme["losat"])
            ax.text(nc_v, yv - 0.24, fmt_sec(nc_v) if p_idx == 0 else fmt_mem(nc_v, True), ha="center", va="top", fontsize=6.6, color=theme["ink2"])
            for a in arms_c:
                if a in ("losat", "ncbi"):
                    continue
                v = float(by_sc[(cid, a)][metric])
                ax.annotate(fmt_sec(v) if p_idx == 0 else fmt_mem(v, True), xy=(v, yv), xytext=(6, 0), textcoords="offset points",
                            ha="left", va="center", fontsize=6.6, fontweight="semibold", color=tcol[by_sc[(cid, a)]["tool"]])
        lo_x, hi_x = min(vals_all) / 2.2, max(vals_all) * 3.2
        if p_idx == 0:
            dec = [10.0 ** k for k in range(0, 7) if lo_x <= 10.0 ** k <= hi_x]
        else:
            dec = [4.0 ** k for k in range(0, 12) if lo_x <= 4.0 ** k <= hi_x]
            dec = dec[::2] if len(dec) > 4 else dec
        style_log_x(ax, dec, [fmt_sec(t) if p_idx == 0 else fmt_mem(t, True) for t in dec], theme, tick_fs=6.9)
        ax.set_xlim(lo_x, hi_x)
        ax.set_xlabel("\u2190 Faster   Wall time (log)" if p_idx == 0 else "\u2190 Smaller   Peak memory (log)", fontsize=7.2, color=theme["ink2"])
        ax.set_yticks(ys_s)
        if p_idx == 0:
            ax.set_yticklabels([textwrap.fill(by_sc[(c, "losat")]["label"], 17) + ("*" if c in star else "") for c in cases],
                               fontsize=6.8, color=theme["ink"], linespacing=1.1)
        else:
            ax.set_yticklabels([])
        ax.tick_params(axis="y", length=0, pad=4)
    fig.text(0.583, yc + hc + 0.035, f"c  SILVA 144 ({silva[0]['threads']} threads)", fontsize=9.4, fontweight="bold", color=theme["ink"], va="bottom")
    fig.text(0.978, yc + hc + 0.035, "LOSAT memory label: share of BLAST+", fontsize=7.0, color=theme["muted"], va="bottom", ha="right")
    fig.add_artist(Line2D([0.565, 0.565], [0.10, 0.84], transform=fig.transFigure, color=theme["grid"], lw=0.9))

    # Footer
    sets = sorted({(int(r["n_queries"]), r["query_set"]) for r in scop})
    set_txt = ", ".join(f"{q} = {n:,}" for n, q in sets)
    lo_scop = sorted({r["version"] for r in scop if r["tool"] == "LOSAT"})
    ur_builds = ", ".join(dict.fromkeys(r["build_note"] for r in ur50 if r["tool"] == "LOSAT"))
    sv_builds = ", ".join(dict.fromkeys(r["build_note"] for r in silva if r["tool"] == "LOSAT"))
    vs = next((r for r in silva if r["arm"] not in ("losat", "ncbi")), None)
    m_ov = re.search(r"(\d+)pct", vs["parity"]) if vs else None
    ov_txt = f"; {vs['tool']} finds {m_ov.group(1)}% of BLAST+'s hits" if m_ov else ""
    drift = ""
    for c in sorted(star):
        dn = int(by_sc[(c, "ncbi")]["rows"]) - int(by_sc[(c, "losat")]["rows"])
        drift += (f"\n    *{by_sc[(c, 'losat')]['label']}: BLAST+ at {by_sc[(c, 'ncbi')]['threads']} threads differs from its 1-thread output "
                  f"({dn:+d} rows); LOSAT matches 1-thread BLAST+.")

    def _mib_range(vals: list[float]) -> str:
        words = list(dict.fromkeys(fmt_mem(v) for v in sorted(vals)))
        return words[0] if len(words) == 1 else f"{words[0]}–{words[-1]}"

    # Only the BLAST+ rows whose anonymous memory is under half of max RSS (reads1e6 BLAST+ is mostly anonymous).
    mapped = [r for r in silva if r["arm"] == "ncbi" and float(r["rss_anon_mib"]) < 0.5 * float(r["max_rss_mib"])]
    mapped_txt = (" BLAST+ peak RSS is mostly memory-mapped DB pages on " + " and ".join(r["label"] for r in mapped)
                  + f" (RssAnon {_mib_range([float(r['rss_anon_mib']) for r in mapped])} of "
                  + f"{_mib_range([float(r['max_rss_mib']) for r in mapped])}).") if mapped else ""
    add_footer(
        fig,
        f"a  SCOPe40 ({base['threads']} threads; LOSAT {', '.join(lo_scop)}): query sets {set_txt}; [N] = arm timed on N queries; "
        f"faint marker + dashed arrow = the same arm on {fmt_count(int(base['n_queries']))} queries. Speedup = BLAST+ blastp's wall time per query / the arm's.\n"
        f"b  UniRef50: {ur_builds}; agreement counted on uncapped queries; memory = peak RSS as a share of BLAST+ blastp's on the same queries.\n"
        f"c  SILVA 144: {sv_builds}{ov_txt}.{mapped_txt}{drift}",
        theme,
        y_rule=0.072,
    )
    return save_themed(fig, out, "fig4_vs_heuristics", dark, theme)


# ---------------------------------------------------------------------------
# Figure 5 (Pattern 5A): WebAssembly 3-Engine Physical-Scale Dumbbells
# ---------------------------------------------------------------------------
def render_fig5(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    rows = read_tsv(snap / "webassembly.tsv")
    by_kt = {(r["case"], int(r["threads"])): r for r in rows}
    meta = read_meta(snap)

    wasm_derived = bool(meta.get("wasm_derived", False))
    base_sha = short_sha(meta.get("wasm_derived_from") or "")
    if wasm_derived and not base_sha:
        sys.exit("metadata.json has wasm_derived=true without wasm_derived_from")

    y_rows: list[tuple[str, float, str | None]] = []
    y = 0.0
    for gi, (gtitle, cids) in enumerate(WASM_GROUPS):
        if gi > 0:
            y -= 0.52
        y_rows.append(("hdr", y, gtitle))
        y -= 0.88
        for cid in cids:
            y_rows.append(("case", y, cid))
            y -= 1.04
    ymin, ymax = y + 0.30, 0.85

    fig = new_fig((13.6, 7.0), theme)
    rows16_m = [r for r in rows if int(r["threads"]) == 16 and r["ncbi_s"]]
    clear_wins16 = [r for r in rows16_m if float(r["ncbi_s"]) / float(r["wasm_s"]) >= 1.05]
    near_eq16 = [r for r in rows16_m if 0.95 <= float(r["ncbi_s"]) / float(r["wasm_s"]) < 1.05]
    n_wins16 = sum(1 for r in rows16_m if float(r["wasm_s"]) < float(r["ncbi_s"]))
    ncbi_ver = meta.get("ncbi_version", "2.17.0")
    if wasm_derived:
        eq_note = f" ({', '.join(r['mode_label'] for r in near_eq16)} ~equal)" if near_eq16 else ""
        fig5_title = (
            f"Inside WebAssembly, LOSAT is estimated faster than native NCBI BLAST+ {ncbi_ver} "
            f"in {len(clear_wins16)} of {len(rows16_m)} modes at 16t{eq_note}"
        )
        sub_extra = f"  \u00b7  Estimated times scaled from build {base_sha} via side-by-side ratio"
    else:
        fig5_title = f"Inside WebAssembly, LOSAT is faster than native NCBI BLAST+ {ncbi_ver} in {n_wins16} of {len(rows16_m)} measured modes at 16t"
        sub_extra = "  \u00b7  Direct paired runs under Node.js"
    add_header(
        fig,
        fig5_title,
        f"Physical-scale comparison (left = faster / smaller): Native LOSAT vs. wasm32-wasip1-threads (Node.js) vs. Native NCBI BLAST+ {ncbi_ver}{sub_extra}",
        theme,
        y_title=0.968,
        y_sub=0.932,
    )
    handles = [
        Line2D([0], [0], marker="o", ls="none", ms=6.8, color=theme["losat"], label="LOSAT native"),
        Line2D([0], [0], marker="^", ls="none", ms=7.0, color=theme["wasm"], label="LOSAT WebAssembly (wasm32-wasip1-threads, Node.js)"),
        Line2D([0], [0], marker="D", ls="none", ms=6.0, color=theme["ncbi"], label="Native NCBI BLAST+ 2.17.0"),
    ]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.018, 0.888), frameon=False, ncol=3, fontsize=7.9, columnspacing=1.5)

    bot_y, h_ax = 0.130, 0.665
    ax_lbl = fig.add_axes([0.020, bot_y, 0.132, h_ax])
    ax_lbl.set_facecolor(theme["surface"]); ax_lbl.set_xlim(0, 1); ax_lbl.set_ylim(ymin, ymax); ax_lbl.axis("off")
    ri = 0
    for kind, yv, txt in y_rows:
        if kind == "hdr":
            ax_lbl.text(0.0, yv, str(txt).upper(), ha="left", va="center", fontsize=7.5, fontweight="bold", color=theme["losat"])
        else:
            if ri % 2 == 1:
                ax_lbl.axhspan(yv - 0.47, yv + 0.47, color=theme["band"], zorder=0)
            ri += 1
            ax_lbl.text(0.04, yv, by_kt[(str(txt), 16)]["mode_label"], ha="left", va="center", fontsize=8.7, fontweight="bold", color=theme["ink"])

    for plot_rect, pct_rect, let, title, th, xlim, ticks, tlbls in [
        ([0.162, bot_y, 0.205, h_ax], [0.370, bot_y, 0.052, h_ax], "a", "Wall time, 16t (s)", 16, (0.35, 52.0), [0.5, 2, 5, 15, 35], ["0.5", "2", "5", "15", "35"]),
        ([0.442, bot_y, 0.205, h_ax], [0.650, bot_y, 0.052, h_ax], "b", "Wall time, 1t (s)",  1,  (5.0, 420.0), [10, 30, 100, 300],   ["10", "30", "100", "300"]),
    ]:
        ax, ax_p = fig.add_axes(plot_rect), fig.add_axes(pct_rect)
        ax.set_facecolor(theme["surface"]); ax.set_xlim(*xlim); ax.set_ylim(ymin, ymax); ax.set_yticks([])
        ax_p.set_facecolor(theme["surface"]); ax_p.set_xlim(0, 1); ax_p.set_ylim(ymin, ymax); ax_p.axis("off")
        ri = 0
        for kind, yv, _ in y_rows:
            if kind == "case":
                if ri % 2 == 1:
                    ax.axhspan(yv - 0.47, yv + 0.47, color=theme["band"], zorder=0)
                    ax_p.axhspan(yv - 0.47, yv + 0.47, color=theme["band"], zorder=0)
                ri += 1
        style_log_x(ax, ticks, tlbls, theme, tick_fs=7.5)
        ax.set_xlabel("\u2190 Faster   Wall time (s)", fontsize=7.7, color=theme["ink2"])
        add_panel(ax, let, title, theme, y=1.024)
        ax_p.text(0.5, ymax - 0.12, "Wasm /\nnative", ha="center", va="center", fontsize=7.0, color=theme["muted"])

        for kind, yv, txt in y_rows:
            if kind != "case":
                continue
            r = by_kt[(str(txt), th)]
            nl, wl = float(r["native_s"]), float(r["wasm_s"])
            bl = float(r["ncbi_s"]) if r["ncbi_s"] else None
            pts = [nl, wl] + ([bl] if bl else [])
            ax.plot([min(pts), max(pts)], [yv, yv], color=theme["hairline"], lw=1.8, zorder=2)
            if bl:
                ax.scatter([bl], [yv], marker="D", s=40, color=theme["ncbi"], zorder=3)
            ax.scatter([wl], [yv], marker="^", s=52, color=theme["wasm"], zorder=4)
            ax.scatter([nl], [yv], marker="o", s=48, color=theme["losat"], zorder=5)
            ax_p.text(0.5, yv, f"{float(r['wasm_pct_of_native']):.0f}%", ha="center", va="center", fontsize=8.1, fontweight="semibold", color=theme["wasm"])

    ax_c = fig.add_axes([0.728, bot_y, 0.252, h_ax])
    ax_c.set_facecolor(theme["surface"]); ax_c.set_xlim(10.0, 12000.0); ax_c.set_ylim(ymin, ymax); ax_c.set_yticks([])
    ri = 0
    for kind, yv, _ in y_rows:
        if kind == "case":
            if ri % 2 == 1:
                ax_c.axhspan(yv - 0.47, yv + 0.47, color=theme["band"], zorder=0)
            ri += 1
    style_log_x(ax_c, [20, 100, 500, 2000, 5000], ["20", "100", "500", "2k", "5k"], theme, tick_fs=7.5)
    ax_c.set_xlabel("\u2190 Smaller   Peak memory, 16t (MiB)", fontsize=7.7, color=theme["ink2"])
    add_panel(ax_c, "c", "Peak memory, 16t (MiB)", theme, y=1.024)
    for kind, yv, txt in y_rows:
        if kind != "case":
            continue
        r = by_kt[(str(txt), 16)]
        nm, wm = float(r["native_mib"]), float(r["wasm_mib"])
        bm = float(r["ncbi_mib"]) if r["ncbi_mib"] else None
        pts = [nm, wm] + ([bm] if bm else [])
        ax_c.plot([min(pts), max(pts)], [yv, yv], color=theme["hairline"], lw=1.6, zorder=2)
        if bm:
            ax_c.scatter([bm], [yv], marker="D", s=40, color=theme["ncbi"], zorder=3)
        ax_c.scatter([wm], [yv], marker="^", s=52, color=theme["wasm"], zorder=4)
        ax_c.scatter([nm], [yv], marker="o", s=48, color=theme["losat"], zorder=5)

    wasm_sha = short_sha(meta.get("wasm_commit") or "")
    derived_note = (
        f"Note: {wasm_sha} times are scaled from measured build {base_sha} by a side-by-side ratio run; "
        f"'~equal' means within \u00b15% of the estimate (ratio 0.95\u20131.05). NCBI BLAST+ tblastx was not timed in this set."
        if wasm_derived
        else "Direct paired native, WebAssembly, and NCBI BLAST+ runs in the same lease."
    )
    add_footer(
        fig,
        f"LOSAT {wasm_sha} (native & wasm32-wasip1-threads under Node.js) vs native NCBI BLAST+ {meta.get('ncbi_version', '2.17.0')}, {short_hw(meta)}. "
        f"Wasm / native % = native time \u00f7 Wasm time (100% = native parity).\n{derived_note}",
        theme,
        y_rule=0.064,
    )
    return save_themed(fig, out, "fig5_webassembly", dark, theme)


# ---------------------------------------------------------------------------
# Figure 6 (Pattern 6A): 3-Stage Generational Slopegraph (v0.1.0 -> NCBI BLAST+ -> v0.2.0)
# ---------------------------------------------------------------------------
def render_fig6(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    _std, by_kt = load_std_by_kt(snap)
    meta = read_meta(snap)

    cases = [
        ("bn",  "blastn",     theme["losat"],   "o"),
        ("tbx", "tblastx*",   theme["wasm"],    "^"),
        ("mb",  "megablast*", theme["diamond"], "s"),
        ("bp",  "blastp",     theme["mmseqs"],  "D"),
    ]

    max_sp_v = max(float(by_kt[(cid, 16)]["v010_wall_s"]) / float(by_kt[(cid, 16)]["losat_wall_s"]) for cid, *_ in cases)
    min_mem_cid = min((cid for cid, *_ in cases), key=lambda c: float(by_kt[(c, 16)]["losat_rss_mib"]) / float(by_kt[(c, 16)]["v010_rss_mib"]))
    min_mem_pct = 100.0 * float(by_kt[(min_mem_cid, 16)]["losat_rss_mib"]) / float(by_kt[(min_mem_cid, 16)]["v010_rss_mib"])
    max_rm_v = float(by_kt[(min_mem_cid, 16)]["v010_rss_mib"]) / float(by_kt[(min_mem_cid, 16)]["losat_rss_mib"])
    fig = new_fig((12.6, 6.2), theme)
    add_header(
        fig,
        f"LOSAT v0.1.0 \u2192 v{meta.get('losat_version', '0.2.0')}: up to {max_sp_v:.1f}\u00d7 faster and down to {fmt_pct(min_mem_pct)} ({fmt_frac(max_rm_v, True)}) of v0.1.0 memory, below NCBI BLAST+ in all {len(cases)} modes",
        f"All {len(cases)} search modes present in v0.1.0 (16 threads) alongside NCBI BLAST+ {meta.get('ncbi_version', '2.17.0')}  \u00b7  v{meta.get('losat_version', '0.2.0')} also expands from 3 to 17 programs and adds -db support",
        theme,
        y_title=0.964,
        y_sub=0.918,
    )

    for p_i, (rect, let, title, k0, kn, kl, ylab, ylim, yticks, ylbls, fmt_fn) in enumerate([
        ([0.078, 0.160, 0.392, 0.655], "a", "Wall time, 16 threads (log s)", "v010_wall_s", "ncbi_wall_s", "losat_wall_s",
         "\u2190 Faster   Wall time (s)", (1.5, 6500.0), [2, 10, 50, 200, 1000, 3000], ["2s", "10s", "50s", "200s", "1,000s", "3,000s"], fmt_sec),
        ([0.556, 0.160, 0.406, 0.655], "b", "Peak memory, 16 threads (log MiB)", "v010_rss_mib", "ncbi_rss_mib", "losat_rss_mib",
         "\u2190 Smaller   Peak memory (max RSS)", (25.0, 8000.0), [30, 100, 300, 1000, 4000], ["30M", "100M", "300M", "1 GiB", "4 GiB"], fmt_mem),
    ]):
        ax = fig.add_axes(rect)
        ax.set_facecolor(theme["surface"])
        xs = [0.0, 1.0, 2.0]
        for x in xs:
            ax.axvline(x, color=theme["grid"], lw=1.1, zorder=1)
        ax.axvspan(1.65, 2.65, color=theme["zone"], alpha=0.52, zorder=0)

        r_pos = {"tbx": 9.4, "bn": 5.6, "mb": 3.5, "bp": 2.15} if p_i == 0 else {"tbx": 567.0, "bn": 86.0, "mb": 56.0, "bp": 37.0}
        nudge_l = {"bn": 1.18, "tbx": 0.78, "mb": 1.0, "bp": 1.0} if p_i == 0 else {"bn": 1.0, "tbx": 0.85, "mb": 1.15, "bp": 1.0}

        for cid, lbl, col, mk in cases:
            r = by_kt[(cid, 16)]
            y0, yn, yl = float(r[k0]), float(r[kn]), float(r[kl])
            ax.plot(xs, [y0, yn, yl], color=col, lw=2.3, alpha=0.90, zorder=3)
            ax.scatter(xs, [y0, yn, yl], marker=mk, s=[48, 42, 62], color=col, edgecolors=theme["surface"], linewidths=0.8, zorder=5)
            ax.text(-0.07, y0 * nudge_l[cid], f"{lbl}\n{fmt_fn(y0)}", ha="right", va="center", fontsize=7.4, fontweight="semibold", color=col)
            ratio_lbl = fmt_frac(y0 / yl, True) if p_i == 1 else fmt_fold(y0 / yl, True)
            ax.annotate(
                f"{lbl}: {fmt_fn(yl)} ({ratio_lbl})",
                xy=(2.0, yl), xytext=(2.14, r_pos[cid]), ha="left", va="center",
                fontsize=7.4, fontweight="bold", color=col,
                arrowprops=dict(arrowstyle="-", color=col, alpha=0.45, lw=0.8, shrinkA=2, shrinkB=4),
            )

        ax.set_yscale("log"); ax.set_xlim(-0.62, 3.05); ax.set_ylim(*ylim)
        ax.set_xticks(xs)
        ax.set_xticklabels(["LOSAT\nv0.1.0", "NCBI BLAST+\n2.17.0", "LOSAT\nv0.2.0"], fontsize=8.3, fontweight="bold", color=theme["ink"])
        ax.set_yticks(yticks); ax.set_yticklabels(ylbls, fontsize=7.5, color=theme["ink2"])
        hide_minor_y(ax)
        for sp in ("top", "right", "bottom"):
            ax.spines[sp].set_visible(False)
        ax.spines["left"].set_color(theme["hairline"])
        ax.tick_params(axis="x", length=0, pad=6)
        ax.set_ylabel(ylab, fontsize=8.0, color=theme["ink2"])
        add_panel(ax, let, title, theme, y=1.035)

    add_footer(
        fig,
        f"LOSAT v0.1.0 release binary vs LOSAT {short_sha(meta.get('losat_commit', ''))} (v0.2.0) and NCBI BLAST+ {meta.get('ncbi_version', '2.17.0')}, {short_hw(meta)}, 16 threads.\n"
        f"*v0.1.0 outputs for megablast and tblastx differed from NCBI BLAST+; v0.2.0 matches NCBI BLAST+ {meta.get('ncbi_version', '2.17.0')} form for form (Table 2 notes).",
        theme,
        y_rule=0.072,
    )
    return save_themed(fig, out, "fig6_v01_to_v02", dark, theme)


# ---------------------------------------------------------------------------
# Figure 7 (Spec v2.2 D=A): speedup and memory share of every search case, per mode, + read identity sweep
# ---------------------------------------------------------------------------
# Query length classes in legend order (build_snapshot.py vocabulary); colours come from the theme's `qlen` map.
QLEN_ORDER = ["ultra-short", "short", "long-read", "transcript", "protein", "contig/genome"]
DIST_NOTE_WORDS = {
    "cold_cache": "cold cache",
    "mt_mode_1": "-mt_mode 1",
    "suite_excluded": "thread, Wasm and utility suites",
    "v20_inputs_changed": "v2.0 rows whose inputs changed later",
    "arm_not_ok": "an arm did not exit 0",
    "not_closest_to_16t": "other thread counts of a plotted case",
}
FIG7_DB_SIZE_KEYS = (1e6, 1e8, 1e10)  # dot-area legend keys, bytes


def _db_dot_area(db_bytes: float) -> float:
    return 24.0 + 7.5 * max(0.0, math.log10(max(db_bytes, 1e5)) - 5.0)


def _rank_offsets(values: list[float], spread: float) -> list[float]:
    """Deterministic vertical offsets from each value's rank (neighbours in value land on different offsets)."""
    pattern = [0.0, -0.5, 0.5, -1.0, 1.0, -0.25, 0.25, -0.75, 0.75]
    out = [0.0] * len(values)
    if len(values) > 1:
        for rank, idx in enumerate(sorted(range(len(values)), key=lambda i: values[i])):
            out[idx] = pattern[rank % len(pattern)] * spread
    return out


def _quartiles(vals: list[float]) -> tuple[float, float, float]:
    if len(vals) == 1:
        return vals[0], vals[0], vals[0]
    q1, med, q3 = statistics.quantiles(vals, n=4, method="inclusive")
    return q1, med, q3


def render_fig7(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    rows = read_tsv(snap / "search_cases.tsv")
    sweep = read_tsv(snap / "identity_sweep.tsv")
    meta = read_meta(snap)
    plot = [r for r in rows if r["dist_eligible"] == "yes"]
    if not plot:
        sys.exit("fig7: search_cases.tsv has no row with dist_eligible=yes")
    qcol: dict[str, str] = theme["qlen"]  # type: ignore[assignment]

    modes: list[str] = []
    group_of: dict[str, str] = {}
    for r in rows:  # rows come in mode order
        if r["mode"] not in group_of:
            modes.append(r["mode"])
            group_of[r["mode"]] = r["mode_group"]
    by_mode = {m: [r for r in plot if r["mode"] == m] for m in modes}

    ys: dict[str, float] = {}
    headers: list[tuple[float, str]] = []
    cur, prev = 0.0, None
    for m in modes:
        if group_of[m] != prev:
            if prev is not None:
                cur += 0.55
            headers.append((cur - 0.52, group_of[m]))
            prev = group_of[m]
        ys[m] = cur
        cur += 1.0
    y_lo, y_hi = cur - 1.0 + 0.65, -0.85

    sw = [r for r in sweep if r["ncbi_status"] == "ok" and r["losat_status"] == "ok"]
    unit_in, top_in, mid_in, c_in = 0.33, 1.72, 1.02, 1.55
    builds = sorted({r["build"] for r in plot})
    thr = sorted({int(r["threads"]) for r in plot})
    thr_txt = f"all at {thr[0]} threads" if len(thr) == 1 else f"{thr[0]}-{thr[-1]} threads"
    excl: dict[str, int] = defaultdict(int)
    for r in rows:
        if r["dist_eligible"] != "yes":
            excl[r["dist_note"]] += 1
    no_rep = []
    for m in modes:
        if not any(r["suite_a_rep"] == "yes" for r in by_mode[m]):
            reps = [r for r in rows if r["mode"] == m and r["suite_a_rep"] == "yes" and r["cache"] == "warm"]
            if reps:
                rep = min(reps, key=lambda r: (abs(int(r["threads"]) - 16), int(r["threads"])))
                no_rep.append(f"{m} ({_arm_failure_words(rep) or DIST_NOTE_WORDS.get(rep['dist_note'], rep['dist_note'])})")
            else:
                no_rep.append(f"{m} (not measured)")
    foot_lines = [
        f"One point per search case ({len(plot)} cases): warm cache, -mt_mode 0, both arms exited 0, the run with the thread count closest to 16 "
        f"({thr_txt}). LOSAT {', '.join(builds)} vs NCBI BLAST+ {meta.get('ncbi_version', '2.17.0')}, {short_hw(meta)}; medians of the counted rounds.",
        "Speedup = BLAST+ \u00f7 LOSAT wall time. Memory = LOSAT's peak RSS as a share of BLAST+'s (BLAST+ max RSS includes memory-mapped DB pages). "
        "Colour = query length class; dot area = DB size on disk; diamond = the mode's Fig 1 workload (Suite A).",
        f"Not plotted: {sum(excl.values())} rows ("
        + "; ".join(f"{DIST_NOTE_WORDS.get(k, k)}: {n}" for k, n in sorted(excl.items(), key=lambda kv: (-kv[1], kv[0]))) + ")."
        + (f" No Fig 1 workload point: {'; '.join(no_rep)}." if no_rep else "")
        + f" Panel c: {len(sw)} Suite D5 runs with both arms exited 0"
        + (f"; {len(sweep) - len(sw)} left out (an arm did not exit 0)." if len(sweep) > len(sw) else "."),
    ]
    foot_txt = "\n".join(textwrap.fill(line, width=272) for line in foot_lines)
    n_foot = foot_txt.count("\n") + 1
    foot_in = 0.20 + 0.131 * n_foot
    strip_in = unit_in * (y_lo - y_hi)
    fig_h = top_in + strip_in + mid_in + c_in + 0.55 + foot_in
    fig = new_fig((13.4, fig_h), theme)
    add_header(
        fig,
        f"Speedup and memory over every measured search case, per mode ({len(plot)} cases, {sum(1 for m in modes if by_mode[m])} modes)",
        f"Each dot is one search workload, LOSAT vs NCBI BLAST+ {meta.get('ncbi_version', '2.17.0')}  \u00b7  colour = query length class  \u00b7  "
        "dot area = DB size  \u00b7  diamond = the mode's Fig 1 workload",
        theme,
        y_title=1 - 0.28 / fig_h,
        y_sub=1 - 0.58 / fig_h,
    )
    present = {r["query_len_class"] or "other" for r in plot}
    classes = [c for c in QLEN_ORDER if c in present] + sorted(present - set(QLEN_ORDER))
    handles = [Line2D([0], [0], marker="o", ls="none", ms=5.6, markerfacecolor=qcol.get(c, qcol["other"]), markeredgecolor="none", label=c)
               for c in classes]
    handles.append(Line2D([0], [0], marker="D", ls="none", ms=6.0, markerfacecolor=theme["surface"], markeredgecolor=theme["ink"],
                          markeredgewidth=1.2, label="Fig 1 workload (Suite A)"))
    handles += [Line2D([0], [0], marker="o", ls="none", ms=math.sqrt(_db_dot_area(b)), markerfacecolor=theme["muted"], markeredgecolor="none",
                       label=f"DB {fmt_bytes(b)}") for b in FIG7_DB_SIZE_KEYS]
    add_legend(fig, handles, y=1 - 0.88 / fig_h, ncol=len(handles), fs=7.4, colsp=1.3, hlen=1.0)

    s_bottom = 1 - (top_in + strip_in) / fig_h
    s_h = strip_in / fig_h
    ax_s = fig.add_axes([0.115, s_bottom, 0.345, s_h])
    ax_m = fig.add_axes([0.555, s_bottom, 0.345, s_h])

    sps = [float(r["speedup"]) for r in plot]
    mps = [float(r["mem_share_pct"]) for r in plot]
    sp_lo, sp_hi = min(min(sps) * 0.8, 0.8), max(sps) * 1.3
    mp_lo, mp_hi = min(mps) * 0.6, max(max(mps) * 1.2, 125.0)
    sp_ticks = [t for t in (0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000) if sp_lo <= t <= sp_hi]
    mp_ticks = [t for t in (0.1, 0.2, 1, 5, 25, 100) if mp_lo <= t <= mp_hi]
    style_log_x(ax_s, sp_ticks, [f"{t:g}\u00d7" for t in sp_ticks], theme, tick_fs=7.4, skip_one=True)
    style_log_x(ax_m, mp_ticks, ["100%\n(BLAST+)" if t == 100 else f"{t:g}%\n(1/{100 / t:g})" for t in mp_ticks], theme, tick_fs=7.4)
    ax_s.set_xlim(sp_lo, sp_hi)
    ax_m.set_xlim(mp_lo, mp_hi)
    ax_s.axvline(1.0, color=theme["ref"], linewidth=1.1, zorder=2)
    ax_m.axvline(100.0, color=theme["ref"], linewidth=1.1, zorder=2)
    for ax in (ax_s, ax_m):
        ax.set_facecolor(theme["surface"])
        ax.set_ylim(y_lo, y_hi)
        ax.set_yticks([ys[m] for m in modes])
        ax.tick_params(axis="y", length=0)
    ax_s.set_yticklabels(modes, fontsize=8.1, fontweight="bold", color=theme["ink"])
    ax_m.set_yticklabels([])
    for gy, gname in headers:
        ax_s.text(-0.015, gy, gname.upper(), transform=ax_s.get_yaxis_transform(), ha="right", va="bottom", fontsize=6.8,
                  fontweight="bold", color=theme["muted"])

    for idx, m in enumerate(modes):
        y = ys[m]
        if idx % 2 == 1:
            for ax in (ax_s, ax_m):
                ax.axhspan(y - 0.45, y + 0.45, color=theme["band"], zorder=0)
        mc = by_mode[m]
        if not mc:
            ax_s.text(1.012, y, "n=0", transform=ax_s.get_yaxis_transform(), ha="left", va="center", fontsize=7.2, color=theme["muted"])
            continue
        for ax, key in ((ax_s, "speedup"), (ax_m, "mem_share_pct")):
            vals = [float(r[key]) for r in mc]
            q1, med, q3 = _quartiles(vals)
            ax.plot([q1, q3], [y, y], color=theme["hairline"], linewidth=5.0, solid_capstyle="round", zorder=2)
            ax.plot([med, med], [y - 0.26, y + 0.26], color=theme["ink"], linewidth=1.6, zorder=7)
            for r, v, off in zip(mc, vals, _rank_offsets(vals, 0.22)):
                col = qcol.get(r["query_len_class"] or "other", qcol["other"])
                if r["suite_a_rep"] == "yes":
                    ax.scatter([v], [y], s=74, marker="D", facecolors=col, edgecolors=theme["ink"], linewidths=1.3, zorder=6)
                else:
                    ax.scatter([v], [y + off], s=_db_dot_area(float(r["db_bytes"] or 0)), marker="o", facecolors=col,
                               edgecolors=theme["surface"], linewidths=0.5, alpha=0.84, zorder=5)
            txt = f"n={len(mc)}  med {fmt_fold(med)}" if key == "speedup" else f"med {fmt_mem_share(med, 100.0)}"
            ax.text(1.012, y, txt, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7.2, color=theme["ink2"])

    add_panel(ax_s, "a", "Speedup over BLAST+", theme, y=1.0 + 0.30 / strip_in, sub="bar = interquartile range, tick = median")
    add_panel(ax_m, "b", "LOSAT peak memory as a share of BLAST+'s", theme, y=1.0 + 0.30 / strip_in, sub="dot area = DB size on disk")
    ax_s.set_xlabel("Faster \u2192   Speedup (BLAST+ \u00f7 LOSAT wall time, log)", fontsize=7.8, color=theme["ink2"], labelpad=4)
    ax_m.set_xlabel("\u2190 Smaller   LOSAT peak RSS as % of BLAST+ (log)", fontsize=7.8, color=theme["ink2"], labelpad=4)

    c_bottom = s_bottom - (mid_in + c_in) / fig_h
    ax_c = fig.add_axes([0.115, c_bottom, 0.700, c_in / fig_h])
    ax_c.set_facecolor(theme["surface"])
    series: dict[str, list[tuple[int, float]]] = {}
    for r in sw:
        series.setdefault(r["mode"], []).append((int(r["identity_pct"]), float(r["speedup"])))
    colors = [theme["losat"], theme["wasm"], theme["diamond"], theme["mmseqs"], theme["vsearch"]]
    ax_c.axhline(1.0, color=theme["ref"], linewidth=0.9, linestyle="--", zorder=1)
    for i, (m, pts) in enumerate(series.items()):
        pts.sort()
        ax_c.plot([p[0] for p in pts], [p[1] for p in pts], marker="o", linewidth=1.8, markersize=4.6, color=colors[i % len(colors)], label=m, zorder=3)
    ids = sorted({int(r["identity_pct"]) for r in sw})
    if ids:
        ax_c.set_xlim(ids[0] - 2, ids[-1] + 2)
        ax_c.set_xticks(ids)
        ax_c.set_xticklabels([f"{v}%" for v in ids], fontsize=7.4)
        ax_c.set_ylim(0, max(float(r["speedup"]) for r in sw) * 1.18)
    style_xy_grid(ax_c, theme)
    ax_c.tick_params(axis="both", which="major", color=theme["hairline"], labelcolor=theme["ink2"], labelsize=7.4, length=3.0, width=0.8)
    for sp in ("left", "bottom"):
        ax_c.spines[sp].set_color(theme["hairline"])
    ax_c.set_ylabel("Speedup (\u00d7)", fontsize=7.8, color=theme["ink2"])
    q_txt = ", ".join(sorted({f"{int(r['query_seqs']):,}" for r in sw}))
    db_txt = ", ".join(sorted({r["db_name"] for r in sw}))
    thr_c = ", ".join(sorted({r["threads"] for r in sw}, key=int))
    ax_c.set_xlabel(f"Identity of the simulated reads to the target (Suite D5: {q_txt} reads per point vs {db_txt}, {thr_c} threads)",
                    fontsize=7.8, color=theme["ink2"], labelpad=4)
    mem_sw = [float(r["mem_share_pct"]) for r in sw]
    sub_c = f"LOSAT memory over the sweep: {fmt_pct(min(mem_sw))} to {fmt_pct(max(mem_sw))} of BLAST+" if mem_sw else ""
    add_panel(ax_c, "c", "Speedup across read identity (nucleotide modes)", theme, y=1.06, sub=sub_c)
    leg = ax_c.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=7.6, handlelength=2.0)
    for t in leg.get_texts():
        t.set_color(theme["ink"])

    add_footer(fig, foot_txt, theme, y_rule=foot_in / fig_h)
    return save_themed(fig, out, "fig7_distribution", dark, theme)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--snapshot", type=Path, default=Path(__file__).resolve().parent.parent / "snapshot")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent.parent / "figures")
    ap.add_argument("--only", choices=["fig1", "fig2", "fig3", "fig4", "fig5", "fig6", "fig7"], default=None)
    ap.add_argument("--manual-images", default=str(Path(__file__).resolve().parents[3] / "docs/manual/src/images"),
                    help="also copy every PNG here (the user manual's copy); '' to skip")
    args = ap.parse_args()

    global PROVISIONAL_LABEL
    PROVISIONAL_LABEL = str(read_meta(args.snapshot).get("provisional_label", ""))
    args.out.mkdir(parents=True, exist_ok=True)
    mirror = Path(args.manual_images) if args.manual_images else None
    if mirror:
        mirror.mkdir(parents=True, exist_ok=True)
    renderers = {
        "fig1": render_fig1,
        "fig2": render_fig2,
        "fig3": render_fig3,
        "fig4": render_fig4,
        "fig5": render_fig5,
        "fig6": render_fig6,
        "fig7": render_fig7,
    }
    targets = [args.only] if args.only else list(renderers.keys())
    for k in targets:
        for dark, theme in ((False, LIGHT), (True, DARK)):
            p = renderers[k](args.snapshot, args.out, theme, dark)
            if mirror:
                shutil.copyfile(p, mirror / p.name)
            print(p.name, sha256_file(p)[:16])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
