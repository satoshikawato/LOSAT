#!/usr/bin/env python3
"""Deterministically render the 6-figure LOSAT v0.2.0 benchmark suite (light and dark PNGs).

  fig1_suite_overview : every search case per mode (speedup, share of BLAST+'s memory) with the median + makeblastdb and
                        rpsbproc
  fig2_real_pipelines : published tools end to end: whole-run time as a share of the BLAST+ run's, split into BLAST
                        calls and the rest, + peak memory share
  fig3_scaling        : wall time (top) and peak memory (bottom) against database size, number of queries and threads
  fig4_vs_heuristics  : SCOPe40 AUC1 vs speedup over BLAST+ blastp + UniRef50 rows (time, memory, BLAST+ hits found)
  fig5_webassembly    : native LOSAT, WebAssembly and native BLAST+ per mode (time, peak memory)
  fig6_v01_to_v02     : LOSAT v0.1.0, LOSAT v0.2.0 and BLAST+ per mode (time, peak memory)

The figures hold no title, subtitle or footnote: the captions in benchmarks/v0.2.0/README.md and in the manual say what
was run, and the README's tables hold the values that no figure draws. Every figure is FIG_W inches wide with text of
FS_NOTE points or more, so that it stays readable at the width of a README. LOSAT is orange with filled round markers,
BLAST+ grey; in Figure 3, where the marker's shape is the mode, BLAST+ is open and dashed.

Writes benchmarks/v0.2.0/figures/ and mirrors the exact PNG bytes to docs/manual/src/images/. figures/captioned/ holds
each light figure once more with a title above it and its README caption below, for places that show an image without
the text around it.
Deterministic bytes require Matplotlib 3.10.3, NumPy 2.2.5, Pillow 13.0.0 and the Lato 2.015 font (falls back to
Liberation Sans / DejaVu Sans when Lato is unavailable).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import statistics
import sys
from collections.abc import Callable, Iterable
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, findfont
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Text
from PIL import Image, ImageDraw, ImageFont, PngImagePlugin

# ---------------------------------------------------------------------------
# Colorblind-safe publication palette (Light & Dark)
# ---------------------------------------------------------------------------
LIGHT = dict(
    surface="#FFFFFF",
    band="#F6F8FA",
    ink="#0F172A",
    ink2="#334155",
    muted="#64748B",
    grid="#E2E8F0",
    hairline="#CBD5E1",
    ref="#334155",
    losat="#D94E1F",
    losat_text="#B93E14",  # LOSAT orange for text: 4.5:1 on the surface
    losat_soft="#F3A285",
    ncbi="#475569",
    ncbi_bar="#CBD5E1",
    ncbi_bar_alpha=0.42,
    wasm="#0F766E",
    diamond="#2563EB",
    mmseqs="#7C3AED",
)

DARK = dict(
    surface="#0F1117",
    band="#161B26",
    ink="#F1F5F9",
    ink2="#CBD5E1",
    muted="#94A3B8",
    grid="#242C3D",
    hairline="#334155",
    ref="#CBD5E1",
    losat="#F27441",
    losat_text="#F27441",
    losat_soft="#9E4A29",
    ncbi="#94A3B8",
    ncbi_bar="#334155",
    ncbi_bar_alpha=0.72,
    wasm="#2DD4BF",
    diamond="#60A5FA",
    mmseqs="#A78BFA",
)

FIG_W = 8.5  # inches: at 200 dpi 1,700 px, two image pixels per CSS pixel in an 850 px README column
FS_TITLE, FS_TEXT, FS_NOTE = 11.0, 10.0, 9.0  # panel titles; row names and axis labels; ticks, legends and notes

GROUPS_FIG1 = [
    ("Nucleotide", ["megablast", "dc-megablast", "blastn", "blastn-short"]),
    ("Protein", ["blastp", "blastp-fast"]),
    ("Translated", ["blastx", "tblastn", "tblastx"]),
    ("Profile & Domain", ["psiblast", "rpsblast", "rpstblastn"]),
]
WASM_GROUPS = GROUPS_FIG1[:3]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def read_meta(snap: Path) -> dict:
    p = snap / "metadata.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.is_file() else {}


def need_meta(meta: dict, key: str, what: str) -> str:
    """A metadata.json value a figure prints; a missing one stops the render (no hand-typed fallback)."""
    val = str(meta.get(key, "")).strip()
    if not val:
        sys.exit(f"{what}: metadata.json has no {key}")
    return val


def both_ok(r: dict[str, str]) -> bool:
    return r["ncbi_status"] == "ok" and r["losat_status"] == "ok"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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



def fmt_count(v: float) -> str:
    """Compact count label: `200k`, `1.7M`."""
    for div, unit in ((1e6, "M"), (1e3, "k")):
        if v >= div:
            q = v / div
            return f"{q:.0f}{unit}" if abs(q - round(q)) < 1e-9 else f"{q:.1f}{unit}"
    return f"{v:g}"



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


def audit_layout(fig: plt.Figure, stem: str) -> None:
    """Stop when a text leaves the canvas (its end would be cut off) or is smaller than FS_NOTE."""
    r = fig.canvas.get_renderer()
    fig.draw_without_rendering()
    bad = []
    for t in fig.findobj(Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        b = t.get_window_extent(r)
        if b.x0 < 0 or b.y0 < 0 or b.x1 > fig.bbox.width or b.y1 > fig.bbox.height:
            bad.append(f"{t.get_text()!r} leaves the canvas")
        if t.get_fontsize() < FS_NOTE:
            bad.append(f"{t.get_text()!r} is smaller than {FS_NOTE:g} pt")
    if bad:
        raise SystemExit(f"{stem}: {'; '.join(bad)}")


def stamp_provisional(fig: plt.Figure, theme: dict[str, object]) -> None:
    if PROVISIONAL_LABEL:
        fig.text(0.5, 0.5, PROVISIONAL_LABEL, ha="center", va="center", rotation=24, fontsize=40, fontweight="bold",
                 color=theme["muted"], alpha=0.16, zorder=100)


def new_fig(height: float, theme: dict[str, object]) -> plt.Figure:
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Lato", "Liberation Sans", "DejaVu Sans"],
        "font.size": FS_NOTE,
        "text.color": theme["ink"],
        "axes.edgecolor": theme["ink2"],
        "axes.labelcolor": theme["ink2"],
        "axes.facecolor": theme["surface"],
        "axes.linewidth": 0.8,
        "xtick.color": theme["ink2"],
        "ytick.color": theme["ink"],
        "text.usetex": False,
    })
    fig = plt.figure(figsize=(FIG_W, height))
    fig.patch.set_facecolor(theme["surface"])
    return fig


def save_themed(fig: plt.Figure, snap: Path, out: Path, stem: str, dark: bool, theme: dict[str, object]) -> Path:
    """Write the PNG. The compared builds, which no figure prints, go into its metadata."""
    p = out / f"{stem}{'_dark.png' if dark else '.png'}"
    meta = read_meta(snap)
    audit_layout(fig, stem)
    stamp_provisional(fig, theme)
    audit_figure_text(fig, stem)
    fig.savefig(
        p, dpi=200, facecolor=theme["surface"], edgecolor="none",
        metadata={"Software": "LOSAT benchmark renderer v4",
                  "Description": f"LOSAT {short_sha(need_meta(meta, 'losat_commit', stem))} vs NCBI BLAST+ {need_meta(meta, 'ncbi_version', stem)}"},
    )
    plt.close(fig)
    return p


def complete_rows(rows: list[dict[str, str]], what: str) -> list[dict[str, str]]:
    """The rows whose two arms finished; the others are named on stderr, because the captions must then name them."""
    for r in rows:
        if not both_ok(r):
            name = r.get("tool") or r.get("case")
            print(f"{what}: left out {name} (BLAST+ {r['ncbi_status']}, LOSAT {r['losat_status']})", file=sys.stderr)
    ok = [r for r in rows if both_ok(r)]
    if not ok:
        sys.exit(f"{what}: no row with both arms ok")
    return ok


def num(r: dict[str, str], key: str) -> float:
    return float(r[key])


# --- shared drawing -------------------------------------------------------
def style_axes(ax: plt.Axes, theme: dict[str, object], grid: str = "x", left: bool = False) -> None:
    """Bottom axis (and left one with `left`), light gridlines behind the data, no minor ticks."""
    for sp in ("top", "right") + (() if left else ("left",)):
        ax.spines[sp].set_visible(False)
    ax.minorticks_off()
    ax.set_axisbelow(True)
    ax.grid(True, axis=grid, which="major", color=theme["grid"], linewidth=0.7)
    ax.tick_params(axis="x", labelsize=FS_NOTE, length=3.0, width=0.8, labelcolor=theme["ink2"])
    ax.tick_params(axis="y", labelsize=FS_NOTE, length=3.0 if left else 0.0, width=0.8, labelcolor=theme["ink2"])


def log_x(ax: plt.Axes, lo: float, hi: float, ticks: Iterable[float], fmt: Callable[[float], str]) -> None:
    ticks = [t for t in ticks if lo <= t <= hi]
    ax.set_xscale("log")
    ax.set_xlim(lo, hi)
    ax.set_xticks(ticks, [fmt(t) for t in ticks])
    ax.minorticks_off()


def panel_title(ax: plt.Axes, letter: str, title: str, theme: dict[str, object]) -> None:
    ax.set_title(f"{letter}  {title}", loc="left", fontsize=FS_TITLE, fontweight="bold", color=theme["ink"], pad=7)


def side_text(ax: plt.Axes, x: float, y: float, text: str, theme: dict[str, object], **kw: object) -> Text:
    """Text beside the axes: x in axes widths, y in data units."""
    style: dict[str, object] = dict(ha="left", va="center", fontsize=FS_TEXT, color=theme["ink"])
    return ax.text(x, y, text, transform=ax.get_yaxis_transform(), **{**style, **kw})


def row_bands(axes: Iterable[plt.Axes], ys: list[float], theme: dict[str, object]) -> None:
    for ax in axes:
        for y in ys[1::2]:
            ax.axhspan(y - 0.5, y + 0.5, color=theme["band"], linewidth=0, zorder=0)


def top_legend(fig: plt.Figure, handles: list[object], theme: dict[str, object], **kw: object) -> None:
    style: dict[str, object] = dict(loc="upper right", bbox_to_anchor=(0.995, 1.0), ncol=len(handles), frameon=False, fontsize=FS_NOTE,
                                    labelcolor=theme["ink"], handletextpad=0.4, columnspacing=1.5, borderaxespad=0.5)
    fig.legend(handles=handles, **{**style, **kw})


def key(marker: str, color: object, label: str, face: object = None, ms: float = 7.0, mew: float = 0.0) -> Line2D:
    return Line2D([], [], marker=marker, ls="none", ms=ms, mfc=color if face is None else face, mec=color, mew=mew, label=label)


def grouped_rows(groups: list[tuple[str, list[str]]], gap: float = 0.35) -> dict[str, float]:
    """Row positions, one unit apart, with a gap between the groups; the axis runs downwards."""
    ys: dict[str, float] = {}
    y = 0.0
    for _name, members in groups:
        for m in members:
            ys[m] = y
            y += 1.0
        y += gap
    return ys


TICKS_MIB = [1.0, 10.0, 100.0, 1024.0, 10240.0, 102400.0]  # 1, 10 and 100 of each unit


def fmt_tick_mem(mib: float) -> str:
    return f"{mib / 1024.0:g} GiB" if mib >= 1024.0 else f"{mib:g} MiB"


def fmt_tick_s(sec: float) -> str:
    return f"{sec:,.0f} s" if sec >= 1.0 else f"{sec:g} s"


def fmt_tick_pct(pct: float) -> str:
    return f"{pct:g}%"


# ---------------------------------------------------------------------------
# Figure 1: every search case per mode, and the utilities
# ---------------------------------------------------------------------------
FIG1_UTILITY = {"mkdb_16s": "makeblastdb, 16S rRNA", "mkdb_grch38": "makeblastdb, GRCh38", "mkdb_sprot": "makeblastdb, Swiss-Prot",
                "mkdb_ur50": "makeblastdb, UniRef50", "rpsbproc": "rpsbproc, E. coli"}


def rank_offsets(vals: list[float], spread: float) -> list[float]:
    """Deterministic vertical offsets from each value's rank (neighbours in value land on different offsets)."""
    pattern = [0.0, 1.0, -1.0, 0.5, -0.5]
    out = [0.0] * len(vals)
    for rank, i in enumerate(sorted(range(len(vals)), key=lambda i: vals[i])):
        out[i] = pattern[rank % len(pattern)] * spread if len(vals) > 1 else 0.0
    return out


def render_fig1(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    cases = complete_rows([r for r in read_tsv(snap / "search_cases.tsv") if r["dist_eligible"] == "yes"], "fig1")
    util = read_tsv(snap / "utilities.tsv")
    by_mode = {m: [r for r in cases if r["mode"] == m] for _g, ms in GROUPS_FIG1 for m in ms}
    if left := sorted({r["mode"] for r in cases} - set(by_mode)):
        sys.exit(f"fig1: search_cases.tsv has modes without a row: {', '.join(left)}; add them to GROUPS_FIG1")
    ys = grouped_rows(GROUPS_FIG1)
    y_sep = max(ys.values()) + 0.75
    uy = [y_sep + 0.75 + i for i in range(len(util))]
    y_end = uy[-1] + 0.6

    fig = new_fig(5.5, theme)
    ax_s, ax_m = fig.subplots(1, 2, sharey=True, gridspec_kw=dict(left=0.205, right=0.920, top=0.895, bottom=0.095, wspace=0.24))
    row_bands((ax_s, ax_m), list(ys.values()), theme)
    orange = theme["losat"]
    for ax, k, ref, over, fmt in ((ax_s, "speedup", 1.0, lambda v: v < 1.0, fmt_fold), (ax_m, "mem_share_pct", 100.0, lambda v: v > 100.0, fmt_pct)):
        ax.axvline(ref, color=theme["ref"], linewidth=1.2, zorder=2)
        for m, y in ys.items():
            rows = by_mode[m]
            vals = [num(r, k) for r in rows]
            for v, off in zip(vals, rank_offsets(vals, 0.27)):
                ax.scatter([v], [y + off], s=24, color=orange, edgecolors=theme["surface"], linewidths=0.5, zorder=3)
                if over(v):  # slower than BLAST+, or more memory: its value, on the side away from the reference line
                    side = -1 if v < ref else 1
                    ax.annotate(fmt(v), (v, y + off), xytext=(5 * side, 0), textcoords="offset points", ha="left" if side > 0 else "right",
                                va="center", fontsize=FS_NOTE, color=theme["muted"])
            med = statistics.median(vals)
            ax.plot([med, med], [y - 0.40, y + 0.40], color=theme["ink"], linewidth=2.0, zorder=4)
            side_text(ax, 1.02, y, fmt(med), theme)
        for r, y in zip(util, uy):
            v = num(r, "speedup") if k == "speedup" else 100.0 / num(r, "mem_reduction")
            ax.scatter([v], [y], s=44, facecolors=theme["surface"], edgecolors=orange, linewidths=1.6, zorder=5)
            side_text(ax, 1.02, y, fmt(v), theme)
        ax.axhline(y_sep, color=theme["hairline"], linewidth=0.8, linestyle=(0, (4, 3)), zorder=1)
        side_text(ax, 1.02, -0.78, "median", theme, fontsize=FS_NOTE, color=theme["muted"], va="bottom")
    sp = [num(r, "speedup") for r in cases + util]
    mem = [num(r, "mem_share_pct") for r in cases]
    style_axes(ax_s, theme)
    style_axes(ax_m, theme)
    log_x(ax_s, min(min(sp) * 0.38, 0.8), max(sp) * 1.4, [1, 3, 10, 30, 100, 300], lambda v: f"{v:g}\u00d7")
    log_x(ax_m, min(mem) * 0.65, max(max(mem) * 5.0, 150.0), [0.1, 1, 10, 100], fmt_tick_pct)
    ax_s.set_ylim(y_end, -0.65)
    ax_s.set_yticks(list(ys.values()) + uy, [f"{m}  ({len(by_mode[m])})" for m in ys] + [FIG1_UTILITY.get(r["case"], f"{r['label']}, {r['short_desc']}") for r in util],
                    fontsize=FS_TEXT, color=theme["ink"])
    ax_m.tick_params(axis="y", labelleft=False)
    ax_s.set_xlabel("Speedup over BLAST+  (faster \u2192)", fontsize=FS_TEXT)
    ax_m.set_xlabel("Peak memory, share of BLAST+'s  (\u2190 smaller)", fontsize=FS_TEXT)
    panel_title(ax_s, "a", "Speed", theme)
    panel_title(ax_m, "b", "Memory", theme)
    top_legend(fig, [key("o", orange, "single search", ms=5.2),
                     Line2D([], [], marker="|", ls="none", ms=10, mew=2.0, color=theme["ink"], label="median"),
                     key("o", orange, "makeblastdb, rpsbproc (1 thread)", face=theme["surface"], ms=6.4, mew=1.6)], theme)
    return save_themed(fig, snap, out, "fig1_suite_overview", dark, theme)


# ---------------------------------------------------------------------------
# Figure 2: published tools end to end
# ---------------------------------------------------------------------------
def render_fig2(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    rows = complete_rows(read_tsv(snap / "whole_tool.tsv"), "fig2")
    rows.sort(key=lambda r: -num(r, "whole_tool_speedup"))
    n = len(rows)
    fig = new_fig(1.09 + 0.2 * n, theme)
    h = fig.get_figheight()
    bottom, height = 0.55 / h, 0.2 * n / h
    ax_t = fig.add_axes([0.245, bottom, 0.355, height])
    ax_m = fig.add_axes([0.790, bottom, 0.190, height], sharey=ax_t)
    row_bands((ax_t, ax_m), [float(i) for i in range(n)], theme)
    for y, r in enumerate(rows):
        base, wall, blast = num(r, "ncbi_tool_wall_s"), num(r, "losat_tool_wall_s"), num(r, "losat_blast_union_s")
        rest, inside = 100.0 * (wall - blast) / base, 100.0 * blast / base
        ax_t.barh([y], [100.0], height=0.62, color=theme["ncbi_bar"], alpha=float(theme["ncbi_bar_alpha"]), linewidth=0, zorder=2)
        ax_t.barh([y], [rest], height=0.62, color=theme["losat_soft"], linewidth=0, zorder=3)
        ax_t.barh([y], [inside], left=[rest], height=0.62, color=theme["losat"], linewidth=0, zorder=3)
        sp = num(r, "whole_tool_speedup")
        side_text(ax_t, 1.03, y, fmt_fold(sp), theme, fontweight="bold", color=theme["losat_text"])
        side_text(ax_t, 1.18, y, f"{fmt_sec(base)[:-1]} \u2192 {fmt_sec(wall)[:-1]} s", theme, fontsize=FS_NOTE, color=theme["muted"])
        pct = num(r, "mem_share_pct")
        ax_m.plot([pct, 100.0], [y, y], color=theme["hairline"], linewidth=1.6, zorder=2)
        ax_m.scatter([pct], [y], s=32, color=theme["losat"], edgecolors=theme["surface"], linewidths=0.6, zorder=4)
    ax_m.axvline(100.0, color=theme["ref"], linewidth=1.2, zorder=3)
    for ax, hi in ((ax_t, max(100.0, max(100.0 / num(r, "whole_tool_speedup") for r in rows))), (ax_m, max(108.0, 1.08 * max(num(r, "mem_share_pct") for r in rows)))):
        style_axes(ax, theme)
        ax.set_xlim(0.0, hi)
        ax.set_xticks([0, 50, 100], ["0%", "50%", "100%"])
    ax_t.grid(False)
    ax_t.set_ylim(n - 0.5, -0.5)
    ax_t.set_yticks(range(n), [r["tool"] for r in rows], fontsize=FS_TEXT, color=theme["ink"])
    for t, r in zip(ax_t.get_yticklabels(), rows):
        t.set_fontweight("bold" if r["dataset_kind"] == "fullsize" else "normal")
    ax_m.tick_params(axis="y", labelleft=False)
    ax_t.set_xlabel("Whole-run time, share of the BLAST+ run's  (\u2190 faster)", fontsize=FS_TEXT)
    ax_m.set_xlabel("Peak memory, share", fontsize=FS_TEXT)
    panel_title(ax_t, "a", "Time", theme)
    panel_title(ax_m, "b", "Memory", theme)
    top_legend(fig, [Patch(color=theme["losat_soft"], label="LOSAT run: rest of the tool"), Patch(color=theme["losat"], label="LOSAT run: BLAST calls"),
                     Patch(color=theme["ncbi_bar"], alpha=float(theme["ncbi_bar_alpha"]), label="BLAST+ run = 100%")], theme, handlelength=1.2)
    return save_themed(fig, snap, out, "fig2_real_pipelines", dark, theme)


# ---------------------------------------------------------------------------
# Figure 3: database size, number of queries, threads
# ---------------------------------------------------------------------------
MODE_MARKER = {"megablast": "o", "blastp": "D", "tblastn": "^"}
FIG3_NAMED = ("core_nt",)  # named_dbs.tsv labels drawn as single points in a


def render_fig3(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    subsets = [r for r in read_tsv(snap / "db_subsets.tsv") if r["cache"] == "warm"]
    qvol = read_tsv(snap / "query_volume.tsv")
    threads = [r for r in read_tsv(snap / "thread_scaling.tsv") if r["preferred_series"] == "yes"]
    points = [r for r in read_tsv(snap / "named_dbs.tsv") if r["cache"] == "warm" and r["label"] in FIG3_NAMED]
    cols = [("Database size", "Database on disk (GB)", subsets, "disk_bytes", ("megablast", "blastp")),
            ("Number of queries", "Query sequences", qvol, "n_queries", ("megablast", "blastp")),
            ("Threads", "Threads", threads, "threads", ("blastp", "tblastn"))]
    fig = new_fig(4.9, theme)
    axs = fig.subplots(2, 3, sharex="col", sharey="row", gridspec_kw=dict(left=0.115, right=0.985, top=0.885, bottom=0.110, wspace=0.09, hspace=0.10))
    lo_c, nc_c = theme["losat"], theme["ncbi"]
    values: dict[str, list[float]] = {"wall_s": [], "rss_mib": []}
    for ci, (title, xlabel, table, xk, modes) in enumerate(cols):
        for m in modes:
            rows = sorted(complete_rows([r for r in table if r["mode"] == m], f"fig3 {title}"), key=lambda r: num(r, xk))
            xs = [num(r, xk) for r in rows]
            for ax, metric in zip(axs[:, ci], values):
                nc, lo = ([num(r, f"{arm}_{metric}") for r in rows] for arm in ("ncbi", "losat"))
                values[metric] += nc + lo
                ax.plot(xs, nc, color=nc_c, ls=(0, (4, 2)), lw=1.4, marker=MODE_MARKER[m], mfc=theme["surface"], mec=nc_c, mew=1.0, ms=5.5, zorder=3)
                ax.plot(xs, lo, color=lo_c, lw=1.8, marker=MODE_MARKER[m], mec=theme["surface"], mew=0.5, ms=5.8, zorder=4)
        panel_title(axs[0, ci], "abc"[ci], title, theme)
        axs[1, ci].set_xlabel(xlabel, fontsize=FS_TEXT)
    for r in complete_rows(points, "fig3 named databases"):
        x = num(r, "db_bytes")
        for ax, metric in zip(axs[:, 0], values):
            nc, lo = num(r, f"ncbi_{metric}"), num(r, f"losat_{metric}")
            values[metric] += [nc, lo]
            ax.plot([x, x], [lo, nc], color=theme["hairline"], lw=1.2, zorder=2)
            ax.scatter([x], [nc], s=30, marker=MODE_MARKER[r["mode"]], facecolors=theme["surface"], edgecolors=nc_c, linewidths=1.1, zorder=3)
            ax.scatter([x], [lo], s=34, marker=MODE_MARKER[r["mode"]], color=lo_c, edgecolors=theme["surface"], linewidths=0.5, zorder=4)
        axs[0, 0].annotate(r["label"], (x, num(r, "ncbi_wall_s")), xytext=(0, 7), textcoords="offset points", ha="center", va="bottom", fontsize=FS_NOTE)
        axs[1, 0].annotate(r["label"], (x, num(r, "ncbi_rss_mib")), xytext=(-7, 0), textcoords="offset points", ha="right", va="center", fontsize=FS_NOTE)
    for ax in axs.flat:
        ax.set_yscale("log")
        style_axes(ax, theme, grid="both", left=True)
    sizes = [num(r, "disk_bytes") for r in subsets] + [num(r, "db_bytes") for r in points]
    log_x(axs[1, 0], min(sizes) * 0.65, max(sizes) * 2.8, [10.0 ** k for k in range(6, 13)], lambda v: f"{v / 1e9:g}")
    nq = [num(r, "n_queries") for r in qvol]
    log_x(axs[1, 1], min(nq) * 0.6, max(nq) * 1.7, [10.0 ** k for k in range(1, 9, 2)], fmt_count)
    nt = sorted({num(r, "threads") for r in threads})
    log_x(axs[1, 2], nt[0] * 0.8, nt[-1] * 1.25, nt, lambda v: f"{v:g}")
    for ax, metric, ticks, fmt in ((axs[0, 0], "wall_s", [10.0 ** k for k in range(-2, 6)], fmt_tick_s), (axs[1, 0], "rss_mib", TICKS_MIB, fmt_tick_mem)):
        lo, hi = min(values[metric]) * 0.6, max(values[metric]) * 3.2
        shown = [t for t in ticks if lo <= t <= hi]
        ax.set_ylim(lo, hi)
        ax.set_yticks(shown, [fmt(t) for t in shown])
        ax.minorticks_off()
    axs[0, 0].set_ylabel("Wall time", fontsize=FS_TEXT)
    axs[1, 0].set_ylabel("Peak memory", fontsize=FS_TEXT)
    fig.align_ylabels(axs[:, 0])
    top_legend(fig, [Line2D([], [], color=lo_c, lw=1.8, label="LOSAT (filled)"), Line2D([], [], color=nc_c, lw=1.4, ls=(0, (4, 2)), label="BLAST+ (open)")]
               + [key(mk, theme["muted"], m, ms=6.0) for m, mk in MODE_MARKER.items()], theme)
    return save_themed(fig, snap, out, "fig3_scaling", dark, theme)


# ---------------------------------------------------------------------------
# Figure 4: against DIAMOND, MMseqs2 and vsearch (SILVA 144 with vsearch is a table of the README)
# ---------------------------------------------------------------------------
FIG4_TOOLS = {"LOSAT": ("losat", "o"), "NCBI BLAST+": ("ncbi", "s"), "DIAMOND": ("diamond", "^"), "MMseqs2": ("mmseqs", "D")}
# a: (tool, setting_label) -> shorter label, offset in points, alignment. A setting not listed is written right of its point.
FIG4_LABEL = {
    ("NCBI BLAST+", "blastp"): ("BLAST+ blastp", (-9, 0), "right"),
    ("NCBI BLAST+", "blastp-fast"): ("BLAST+ blastp-fast", (-9, 0), "right"),
    ("LOSAT", "blastp"): ("LOSAT blastp", (-9, 0), "right"),
    ("LOSAT", "blastp-fast"): ("LOSAT blastp-fast", (-9, 0), "right"),
    ("MMseqs2", "-s 6.0"): ("-s 6.0", (-7, 4), "right"),
    ("MMseqs2", "-s 7.5"): ("-s 7.5", (-8, 1), "right"),
    ("MMseqs2", "-s 7.5, precomputed index"): ("indexed", (-6, -9), "right"),
    ("MMseqs2", "-s 7.5, max-seqs 100000"): ("max-seqs 100k", (8, 0), "left"),
}


def render_fig4(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    scop = read_tsv(snap / "scop_auc1.tsv")
    ur50 = [r for r in read_tsv(snap / "vs_heuristics_uniref50.tsv") if r["exact_ncbi_parity"] != "baseline_retimed"]
    if unknown := sorted({r["tool"] for r in scop + ur50} - set(FIG4_TOOLS)):
        sys.exit(f"fig4: no colour and marker for {', '.join(unknown)}; add them to FIG4_TOOLS")
    if bad := [f"{r['arm_id']} {r['query_set']}" for r in ur50 if r.get("status", "ok") != "ok"]:
        sys.exit(f"fig4: UniRef50 rows without a complete result: {', '.join(bad)}")
    look = {t: (theme[c], mk) for t, (c, mk) in FIG4_TOOLS.items()}
    fig = new_fig(4.1, theme)

    # a: SCOPe40, sensitivity against speed
    ax = fig.add_axes([0.088, 0.125, 0.437, 0.740])
    by_mode = {r["mode"]: r for r in scop if r["tool"] == "NCBI BLAST+"}
    for r in scop:
        col, mk = look[r["tool"]]
        x, y = num(r, "auc1"), num(r, "speedup_vs_blastp")
        if r["from_speedup_vs_blastp"]:  # the same setting on the 10,000 queries that BLAST+ and LOSAT ran
            fx, fy = num(r, "from_auc1"), num(r, "from_speedup_vs_blastp")
            ax.plot([fx, x], [fy, y], color=col, lw=0.8, alpha=0.55, zorder=2)
            ax.scatter([fx], [fy], s=15, marker=mk, color=col, alpha=0.55, linewidths=0, zorder=3)
        if r["tool"] == "LOSAT" and r["ncbi_pair_mode"] in by_mode:
            ax.plot([x, x], [num(by_mode[r["ncbi_pair_mode"]], "speedup_vs_blastp"), y], color=col, lw=1.3, ls=":", zorder=3)
        ax.scatter([x], [y], s=66 if r["tool"] == "LOSAT" else 44, marker=mk, color=col, edgecolors=theme["surface"], linewidths=0.7, zorder=5)
        text, off, ha = FIG4_LABEL.get((r["tool"], r["setting_label"]), (r["setting_label"], (8, 0), "left"))
        own = r["tool"] in ("LOSAT", "NCBI BLAST+")
        ax.annotate(f"{text}  {fmt_fold(y)}" if own else text, (x, y), xytext=off, textcoords="offset points", ha=ha, va="center", fontsize=FS_NOTE,
                    fontweight="bold" if r["tool"] == "LOSAT" else "normal", color=theme["losat_text"] if r["tool"] == "LOSAT" else col, zorder=6)
    ax.set_yscale("log")
    sp = [num(r, "speedup_vs_blastp") for r in scop]
    lo, hi = min(sp) * 0.5, max(sp) * 2.2
    yt = [10.0 ** k for k in range(-1, 6) if lo <= 10.0 ** k <= hi]
    style_axes(ax, theme, grid="both", left=True)
    ax.set_ylim(lo, hi)
    ax.set_yticks(yt, [f"{t:,g}\u00d7" for t in yt])
    ax.minorticks_off()
    ax.set_xlim(0.1, 0.8)
    ax.set_xticks([0.2, 0.4, 0.6, 0.8])
    ax.set_xlabel("Sensitivity, AUC1  (better \u2192)", fontsize=FS_TEXT)
    ax.set_ylabel("Speedup over BLAST+ blastp", fontsize=FS_TEXT)
    panel_title(ax, "a", "SCOPe40", theme)

    # b: UniRef50, the largest query set
    n_of = {q: int(re.sub(r"\D", "", q)) for q in {r["query_set"] for r in ur50}}
    q_big = max(n_of, key=lambda q: n_of[q])
    rows = [r for r in ur50 if r["query_set"] == q_big]
    modes = list(dict.fromkeys(r["mode"] for r in rows if r["tool"] in ("LOSAT", "NCBI BLAST+")))
    order = {id(r): i for i, r in enumerate(rows)}
    rows.sort(key=lambda r: (0, modes.index(r["mode"]), r["tool"] != "LOSAT", 0) if r["mode"] in modes else (1, list(FIG4_TOOLS).index(r["tool"]), 0, order[id(r)]))
    ax_t = fig.add_axes([0.725, 0.125, 0.095, 0.740])
    ax_m = fig.add_axes([0.838, 0.125, 0.095, 0.740], sharey=ax_t)
    row_bands((ax_t, ax_m), [float(i) for i in range(len(rows))], theme)
    for y, r in enumerate(rows):
        col, mk = look[r["tool"]]
        for a, k in ((ax_t, "wall_s"), (ax_m, "max_rss_gib")):
            a.scatter([num(r, k)], [y], s=48 if r["tool"] == "LOSAT" else 36, marker=mk, color=col, zorder=4)
        side_text(ax_m, 1.10, y, fmt_pct(100.0 * num(r, "recall_uncapped")), theme)
    for a, k, ticks, label in ((ax_t, "wall_s", [100, 10000], "Time (s)"), (ax_m, "max_rss_gib", [1, 100], "Memory (GiB)")):
        style_axes(a, theme)
        v = [num(r, k) for r in rows]
        log_x(a, min(v) / 2.2, max(v) * 2.2, ticks, lambda t: f"{t:,g}")
        a.set_xlabel(label, fontsize=FS_TEXT)
    names = [f"{'BLAST+' if r['tool'] == 'NCBI BLAST+' else r['tool']} {r['mode']}".replace(" (no index)", "").replace(" (precomputed index)", ", indexed") for r in rows]
    ax_t.set_ylim(len(rows) - 0.5, -0.5)
    ax_t.set_yticks(range(len(rows)), names, fontsize=FS_NOTE, color=theme["ink"])
    for t, r in zip(ax_t.get_yticklabels(), rows):
        t.set_fontweight("bold" if r["tool"] == "LOSAT" else "normal")
    ax_m.tick_params(axis="y", labelleft=False)
    side_text(ax_m, 1.10, -0.62, "hits", theme, fontsize=FS_NOTE, color=theme["muted"], va="bottom")
    fig.text(0.548, ax_t.get_position().y1 + 7 / 72 / fig.get_figheight(), f"b  UniRef50, {n_of[q_big]:,} queries", fontsize=FS_TITLE, fontweight="bold", va="baseline")
    top_legend(fig, [key(mk, col, "BLAST+" if t == "NCBI BLAST+" else t) for t, (col, mk) in look.items()], theme)
    return save_themed(fig, snap, out, "fig4_vs_heuristics", dark, theme)


# ---------------------------------------------------------------------------
# Figures 5 and 6: dumbbells, one row per search
# ---------------------------------------------------------------------------
# (column of the values, theme colour, marker, filled), drawn in this order
Arm = tuple[str, str, str, bool]


def draw_dumbbells(ax: plt.Axes, rows: list[dict[str, str]], ys: list[float], arms: list[Arm], theme: dict[str, object]) -> None:
    for r, y in zip(rows, ys):
        vals = [num(r, k) for k, _c, _m, _f in arms]
        ax.plot([min(vals), max(vals)], [y, y], color=theme["hairline"], linewidth=1.6, zorder=2)
        for z, (v, (_k, c, mk, filled)) in enumerate(zip(vals, arms), 3):
            ax.scatter([v], [y], s=52 if mk == "o" else 44, marker=mk, facecolors=theme[c] if filled else theme["surface"], edgecolors=theme[c] if not filled else theme["surface"],
                       linewidths=0.6 if filled else 1.6, zorder=z)


def dumbbell_axes(fig: plt.Figure, rows: list[dict[str, str]], ys: list[float], names: list[str], time_arms: list[Arm], mem_arms: list[Arm],
                  rects: tuple[tuple[float, float], tuple[float, float]], theme: dict[str, object]) -> tuple[plt.Axes, plt.Axes]:
    """The time and memory panels of Fig 5 and 6; rects: (left, width) of each, in figure widths."""
    h = fig.get_figheight()
    bottom, height = 0.55 / h, 1.0 - (0.55 + 0.58) / h
    ax_t = fig.add_axes([rects[0][0], bottom, rects[0][1], height])
    ax_m = fig.add_axes([rects[1][0], bottom, rects[1][1], height], sharey=ax_t)
    row_bands((ax_t, ax_m), ys, theme)
    for ax, arms, ticks, fmt, label, letter, title in (
        (ax_t, time_arms, [10.0 ** k for k in range(-1, 6)], fmt_tick_s, "Wall time  (\u2190 faster)", "a", "Time, 16 threads"),
        (ax_m, mem_arms, TICKS_MIB, fmt_tick_mem, "Peak memory  (\u2190 smaller)", "b", "Memory, 16 threads"),
    ):
        draw_dumbbells(ax, rows, ys, arms, theme)
        style_axes(ax, theme)
        v = [num(r, k) for r in rows for k, _c, _m, _f in arms]
        log_x(ax, min(v) / 1.5, max(v) * 1.5, ticks, fmt)
        ax.set_xlabel(label, fontsize=FS_TEXT)
        panel_title(ax, letter, title, theme)
    ax_t.set_ylim(ys[-1] + 0.6, ys[0] - 0.6)
    ax_t.set_yticks(ys, names, fontsize=FS_TEXT, color=theme["ink"])
    ax_m.tick_params(axis="y", labelleft=False)
    return ax_t, ax_m


def render_fig5(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    at16 = {r["mode_label"]: r for r in read_tsv(snap / "webassembly.tsv") if int(r["threads"]) == 16}
    pos = grouped_rows([(g, [m for m in ms if m in at16]) for g, ms in WASM_GROUPS])
    if left := sorted(set(at16) - set(pos)):
        sys.exit(f"fig5: webassembly.tsv has modes without a row: {', '.join(left)}")
    rows, ys = [at16[m] for m in pos], list(pos.values())
    fig = new_fig(1.13 + 0.235 * (ys[-1] + 1.2), theme)
    ax_t, _ax_m = dumbbell_axes(
        fig, rows, ys, list(pos),
        [("ncbi_s", "ncbi", "s", True), ("native_s", "losat", "o", True), ("wasm_s", "wasm", "^", True)],
        [("ncbi_mib", "ncbi", "s", True), ("native_mib", "losat", "o", True), ("wasm_mib", "wasm", "^", True)],
        ((0.140, 0.360), (0.625, 0.360)), theme)
    for r, y in zip(rows, ys):
        side_text(ax_t, 1.04, y, f"{100.0 * num(r, 'native_s') / num(r, 'wasm_s'):.0f}%", theme, color=theme["wasm"], fontweight="bold")
    side_text(ax_t, 1.02, ys[0] - 0.62, "of native speed", theme, fontsize=FS_NOTE, color=theme["muted"], va="bottom")
    top_legend(fig, [key("o", theme["losat"], "LOSAT, native", ms=7.4), key("^", theme["wasm"], "LOSAT, WebAssembly"), key("s", theme["ncbi"], "BLAST+, native", ms=6.4)], theme)
    return save_themed(fig, snap, out, "fig5_webassembly", dark, theme)


FIG6_MODES = ("blastn", "tblastx", "megablast", "blastp")  # drawing order
FIG6_THREADS = 16  # Fig 6 draws the generations.tsv rows at this thread count
# The BLAST+ arm that the caption describes: `-db`, because with -subject BLAST+ runs all four modes on one thread
# (MAN DECISIONS 60).
FIG6_NCBI_ARM = "ncbi_db"
# Output digest of an arm against parity_arm's (SNAPSHOT_SCHEMA_V22 generations.tsv): only `diff` is a difference.
FIG6_PARITY = ("same_as_ncbi", "diff", "subject_vs_db", "")


def fig6_rows(snap: Path) -> tuple[list[dict[str, str]], list[str]]:
    """The generations.tsv rows Fig 6 draws (FIG6_THREADS, FIG6_MODES order) and the problems that stop the render before
    anything is written (main's pre-check): a LOSAT output that differs from BLAST+'s at any thread count, a mode that is
    unknown or drawn twice, an unknown parity, another BLAST+ arm or input form than the caption's."""
    all_rows = read_tsv(snap / "generations.tsv")
    bad = [f"{r['mode_label']} {r['threads']} threads: LOSAT output differs from NCBI BLAST+'s (losat_parity diff)"
           for r in all_rows if r["losat_parity"] == "diff"]
    rows = [r for r in all_rows if int(r["threads"]) == FIG6_THREADS]
    bad += [] if rows else [f"no {FIG6_THREADS}-thread rows"]
    for r in rows:
        m = r["mode_label"]
        if m not in FIG6_MODES:
            bad.append(f"{m}: not in FIG6_MODES")
        bad += [f"{m}: unknown {k} {r[k]!r}" for k in ("v010_parity", "losat_parity") if r[k] not in FIG6_PARITY]
        if r["ncbi_arm"] != FIG6_NCBI_ARM or r["form"] != "subject":
            bad.append(f"{m}: BLAST+ arm {r['ncbi_arm']!r}, form {r['form']!r}: not what the caption says")
    labels = [r["mode_label"] for r in rows]
    bad += [f"{m}: {labels.count(m)} rows" for m in sorted(set(labels)) if labels.count(m) > 1]
    rows.sort(key=lambda r: FIG6_MODES.index(r["mode_label"]) if r["mode_label"] in FIG6_MODES else len(FIG6_MODES))
    return rows, bad


def render_fig6(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    rows, bad = fig6_rows(snap)
    if bad:
        sys.exit("fig6: " + "; ".join(bad))
    ys = [float(i) for i in range(len(rows))]
    fig = new_fig(1.13 + 0.29 * (len(rows) + 0.2), theme)
    ax_t, ax_m = dumbbell_axes(
        fig, rows, ys, [r["mode_label"] + ("*" if r["v010_parity"] == "diff" else "") for r in rows],
        [("ncbi_wall_s", "ncbi", "s", True), ("v010_wall_s", "losat", "o", False), ("losat_wall_s", "losat", "o", True)],
        [("ncbi_rss_mib", "ncbi", "s", True), ("v010_rss_mib", "losat", "o", False), ("losat_rss_mib", "losat", "o", True)],
        ((0.120, 0.335), (0.565, 0.335)), theme)
    for r, y in zip(rows, ys):
        side_text(ax_t, 1.04, y, f"{num(r, 'v010_wall_s') / num(r, 'losat_wall_s'):.1f}\u00d7", theme, color=theme["losat_text"], fontweight="bold")
        side_text(ax_m, 1.04, y, fmt_pct(100.0 * num(r, "losat_rss_mib") / num(r, "v010_rss_mib")), theme, color=theme["losat_text"], fontweight="bold")
    side_text(ax_t, 1.02, ys[0] - 0.62, "speedup", theme, fontsize=FS_NOTE, color=theme["muted"], va="bottom")
    side_text(ax_m, 1.02, ys[0] - 0.62, "of v0.1.0's", theme, fontsize=FS_NOTE, color=theme["muted"], va="bottom")
    top_legend(fig, [key("o", theme["losat"], "LOSAT v0.1.0", face=theme["surface"], ms=6.6, mew=1.6), key("o", theme["losat"], "LOSAT v0.2.0", ms=7.4),
                     key("s", theme["ncbi"], "BLAST+", ms=6.4)], theme)
    return save_themed(fig, snap, out, "fig6_v01_to_v02", dark, theme)


# What each figure reads from the snapshot; main() checks every selected figure's inputs before it writes anything.
FIG_INPUTS = {
    "fig1": ("search_cases.tsv", "utilities.tsv"),
    "fig2": ("whole_tool.tsv",),
    "fig3": ("db_subsets.tsv", "named_dbs.tsv", "query_volume.tsv", "thread_scaling.tsv"),
    "fig4": ("scop_auc1.tsv", "vs_heuristics_uniref50.tsv"),
    "fig5": ("webassembly.tsv",),
    "fig6": ("generations.tsv",),
}
META_KEYS = ("losat_commit", "ncbi_version")  # metadata.json keys every figure needs
RENDERERS = {"fig1": render_fig1, "fig2": render_fig2, "fig3": render_fig3, "fig4": render_fig4, "fig5": render_fig5, "fig6": render_fig6}
FIG_PRECHECKS: dict[str, Callable[[Path], list[str]]] = {"fig6": lambda snap: fig6_rows(snap)[1]}


# Titles of the captioned images; the captions come from the README.
CAPTIONED_TITLES = {
    "fig1": "LOSAT v0.2.0 vs. NCBI BLAST+ 2.17.0: speed and memory in 126 searches",
    "fig2": "Published tools end to end, with LOSAT and with BLAST+",
    "fig3": "LOSAT and BLAST+ by database size, number of queries, and threads",
    "fig4": "LOSAT, BLAST+, DIAMOND, and MMseqs2: speed and sensitivity",
    "fig5": "LOSAT in WebAssembly: speed and memory",
    "fig6": "From LOSAT v0.1.0 to v0.2.0: speed and memory",
}


def standalone_caption(readme: Path, n: str) -> str:
    """Figure n's README caption for an image on its own: the release's name for its commit, no README section."""
    m = re.search(rf"^\*\*Figure {n}\.\*\* .+$", readme.read_text(encoding="utf-8"), re.M)
    if not m:
        sys.exit(f"render_figures: {readme} has no caption of Figure {n}")
    commit = r"`[0-9a-f]{9}`"
    text = re.sub(rf"(?<=v0\.2\.0 \(){commit}, ", "", m.group(0))
    text = re.sub(rf"(build )?{commit}", "v0.2.0", text)
    text = re.sub(r" of §\d+", "", text).replace("`", "")
    if left := re.findall(r"§|\]\(|<[a-z]", text):
        sys.exit(f"render_figures: caption of Figure {n} has text that needs the README around it: {left}")
    return text


def wrap_runs(text: str, regular: ImageFont.FreeTypeFont, bold: ImageFont.FreeTypeFont, width: int) -> list[list[tuple[str, ImageFont.FreeTypeFont]]]:
    """Break text with **bold** parts into lines no wider than width; each line is a list of (text, font)."""
    lines: list[list[tuple[str, ImageFont.FreeTypeFont]]] = [[]]
    used = 0.0
    for i, part in enumerate(text.split("**")):
        font = bold if i % 2 else regular
        for piece in re.findall(r"\S+|\s+", part):
            w = font.getlength(piece)
            if used + w > width and not piece.isspace():
                lines.append([])
                used = 0.0
            if lines[-1] or not piece.isspace():
                lines[-1].append((piece, font))
                used += w
    return lines


def render_captioned(png: Path, readme: Path, fig_key: str, theme: dict[str, object]) -> Path:
    """Write captioned/<name>: the figure with its title above and its caption below."""
    def font(weight: str, points: float) -> ImageFont.FreeTypeFont:
        return ImageFont.truetype(findfont(FontProperties(family=["Lato", "Liberation Sans", "DejaVu Sans"], weight=weight)), round(points * 200 / 72))

    fig = Image.open(png).convert("RGB")
    margin, gap = 50, 36
    title_font, regular, bold = font("bold", 15.0), font("normal", FS_TEXT + 1), font("bold", FS_TEXT + 1)
    title = wrap_runs(CAPTIONED_TITLES[fig_key], title_font, title_font, fig.width - 2 * margin)
    caption = wrap_runs(standalone_caption(readme, fig_key.removeprefix("fig")), regular, bold, fig.width - 2 * margin)
    title_h, line_h = round(title_font.size * 1.25), round(regular.size * 1.42)
    top = margin + title_h * len(title) + gap
    page = Image.new("RGB", (fig.width, top + fig.height + gap + line_h * len(caption) + margin), str(theme["surface"]))
    page.paste(fig, (0, top))
    draw = ImageDraw.Draw(page)
    for lines, y0, step, color in ((title, margin, title_h, theme["ink"]), (caption, top + fig.height + gap, line_h, theme["ink2"])):
        for i, line in enumerate(lines):
            x = float(margin)
            for text, f in line:
                draw.text((x, y0 + i * step + f.getmetrics()[0]), text, font=f, fill=str(color), anchor="ls")
                x += f.getlength(text)
    out = png.parent / "captioned" / png.name
    out.parent.mkdir(exist_ok=True)
    info = PngImagePlugin.PngInfo()
    info.add_text("Software", "LOSAT benchmark renderer v4")
    page.save(out, dpi=(200, 200), pnginfo=info, optimize=True)
    return out


def missing_inputs(snap: Path, targets: list[str]) -> dict[str, list[str]]:
    meta = read_meta(snap)
    out: dict[str, list[str]] = {}
    for k in targets:
        miss = [f for f in FIG_INPUTS[k] if not (snap / f).is_file()]
        miss += [f"metadata.json {m}" for m in META_KEYS if not str(meta.get(m, "")).strip()]
        if miss:
            out[k] = miss
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--snapshot", type=Path, default=Path(__file__).resolve().parent.parent / "snapshot")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent.parent / "figures")
    ap.add_argument("--only", choices=list(RENDERERS), default=None)
    ap.add_argument("--manual-images", default=str(Path(__file__).resolve().parents[3] / "docs/manual/src/images"),
                    help="also copy every PNG here (the user manual's copy); '' to skip")
    ap.add_argument("--readme", type=Path, default=Path(__file__).resolve().parent.parent / "README.md",
                    help="the README whose captions go into captioned/")
    args = ap.parse_args()

    targets = [args.only] if args.only else list(FIG_INPUTS)
    missing = missing_inputs(args.snapshot, targets)
    if missing:
        have = [k for k in targets if k not in missing]
        sys.exit(f"render_figures: nothing written; snapshot {args.snapshot} lacks inputs of {', '.join(missing)}:\n"
                 + "\n".join(f"  {k}: {', '.join(v)}" for k, v in missing.items())
                 + (f"\nRender the figures it has one at a time with --only ({', '.join(have)})." if have else ""))
    # Data that must stop a figure, checked for every selected figure before anything is written.
    stops = {k: p for k in targets if k in FIG_PRECHECKS and (p := FIG_PRECHECKS[k](args.snapshot))}
    if stops:
        sys.exit(f"render_figures: nothing written; snapshot {args.snapshot}:\n"
                 + "\n".join(f"  {k}: {'; '.join(v)}" for k, v in stops.items()))
    global PROVISIONAL_LABEL
    PROVISIONAL_LABEL = str(read_meta(args.snapshot).get("provisional_label", ""))
    args.out.mkdir(parents=True, exist_ok=True)
    mirror = Path(args.manual_images) if args.manual_images else None
    if mirror:
        mirror.mkdir(parents=True, exist_ok=True)
    for k in targets:
        for dark, theme in ((False, LIGHT), (True, DARK)):
            p = RENDERERS[k](args.snapshot, args.out, theme, dark)
            if mirror:
                shutil.copyfile(p, mirror / p.name)
            print(p.name, sha256_file(p)[:16])
            if not dark:
                c = render_captioned(p, args.readme, k, theme)
                print(f"captioned/{c.name}", sha256_file(c)[:16])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
