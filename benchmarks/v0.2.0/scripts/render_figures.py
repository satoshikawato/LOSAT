#!/usr/bin/env python3
"""Deterministically render the 7-figure LOSAT v0.2.0 benchmark suite (light and dark PNGs).

Approved visual architecture:
  fig1_suite_overview : 12 search modes + 3 utilities (16t/1t speedup lollipops + shrinking memory % of BLAST+); its
                        height follows the number of rows, its speedup axis the data
  fig2_real_pipelines : Published tools end to end (Suite E): whole-tool time with the BLAST part and share, in long/short
                        time bands, runs under 1 s per BLAST call below a dotted line + whole-tool peak tree memory share
  fig3_scaling        : 3x2 scaling grid: peak memory and wall time vs DB size (nested subsets as lines, named DBs as
                        points), query volume (time over memory), threads (self-speedup and peak memory)
  fig4_vs_heuristics  : SCOPe40 AUC1 vs speedup over BLAST+ blastp (main panel) + UniRef50 rows (time, memory share,
                        agreement) and SILVA 144 dumbbells against DIAMOND, MMseqs2 and vsearch
  fig5_webassembly    : 3-engine physical-scale dumbbells (Native LOSAT, Wasm, Native BLAST+) + Wasm/native %
  fig6_v01_to_v02     : 3-stage generational slopegraph (LOSAT v0.1.0 -> NCBI BLAST+ -> LOSAT v0.2.0) of the
                        16-thread generations.tsv rows; asterisks and the footer's output notes from its parity columns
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
from collections.abc import Callable, Iterable, Iterator
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.text import Annotation, Text
from matplotlib.ticker import FuncFormatter, NullFormatter, NullLocator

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
    vsearch="#15803D",
    # LOSAT memory at or above the baseline's (Fig 1/2 memory bars past 100 %): amber, CIE76 dE >= 30 from `losat`
    # in both themes so the two legend colours never read as one (light 33.2, dark 48.5; #B45309 was 17.4).
    over="#A16207",
    v010="#94A3B8",
    badge_bg="#EEF2F6",
    badge_ink="#475569",
    # Fig 7 query length classes (build_snapshot.py search_cases.query_len_class)
    qlen={"ultra-short": "#7C3AED", "short": "#D94E1F", "long-read": "#DB2777", "transcript": "#0F766E",
          "protein": "#2563EB", "contig/genome": "#5B3A1A", "other": "#64748B"},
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
    vsearch="#4ADE80",
    over="#FBBF24",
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


def fmt_mem(mib: float) -> str:
    """Memory data label, the one memory form of every figure: `41.9 MiB`, `579 MiB`, `1,020 MiB`, `2.0 GiB`, `60 GiB`.

    The axis labels of fmt_tick_13 use the same unit words (`300 MiB`, `1 GiB`).
    """
    if mib >= 10240:
        return f"{mib / 1024.0:.0f} GiB"
    if mib >= 1024:
        return f"{mib / 1024.0:.1f} GiB"
    if mib >= 100:
        return f"{mib:,.0f} MiB"
    return f"{mib:.1f} MiB"


def log_ticks_13(lo: float, hi: float, max_n: int, mib: bool) -> tuple[list[float], list[float]]:
    """Log-axis (major, minor) ticks inside [lo, hi]. Major: the 1-3-10 sequence (1 and 3 per decade; 1 per decade when
    more than max_n fit); minor: the other steps 2-9 of each decade.

    With mib (memory in MiB) both restart at 1 GiB (100 MiB, 300 MiB, 1 GiB, 3 GiB, 10 GiB; minor 2 GiB, 4 GiB), so
    each tick is a round number in the unit fmt_tick_13 writes it in (1,000 MiB is not 1 GiB). Every memory axis of
    every figure takes its ticks from here.
    """
    def seq(steps: tuple[int, ...]) -> list[float]:
        vals = [s * 10.0 ** k for k in range(-3, 8) for s in steps]
        if mib:
            vals = [v for v in vals if v < 1000.0] + [v * 1024.0 for v in vals if v >= 1.0]
        return sorted(v for v in vals if lo <= v <= hi)

    major = seq((1, 3))
    if len(major) > max_n:
        major = seq((1,))
    return major, [v for v in seq(tuple(range(2, 10))) if v not in major]


def fmt_tick_13(val: float, mib: bool) -> str:
    """Axis label of a log_ticks_13 tick in the data labels' units (fmt_mem, fmt_sec): `300 MiB`, `1 GiB`, `3s`, `1,000s`."""
    if mib:
        return f"{val / 1024.0:,g} GiB" if val >= 1024.0 else f"{val:g} MiB"
    return f"{val:,.0f}s" if val >= 1.0 else f"{val:g}s"


def fmt_mem_share(losat_mib: float, base_mib: float, compact: bool = False) -> str:
    """LOSAT's memory as a share of the baseline (DECISIONS 26 Q1=A): `44% (1/2.3)`, compact `1/2.3`.

    At or above the baseline there is no `1/N` form (`1/0.9` would read as a reduction): the percent alone (`101%`).
    From 99.5 to 100.5 the percent alone with one decimal, in every form (`99.9%`, `100.4%`): whole percents would
    write a smaller and a larger share alike, and `1/1.00` says nothing.
    """
    pct = 100.0 * losat_mib / base_mib
    if 99.5 <= pct <= 100.5:
        return f"{pct:.1f}%"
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
    """Words for a Spec v2.2 snapshot arm status (`ok`, `cap_<N>g`, `timeout_<N>s`, `timeout`, `stopped_<N>s`,
    `no_output`, `fail_<rc>`, `not_run`)."""
    m = re.fullmatch(r"cap_(\d+)g", status)
    if m:
        return f"did not finish under {m.group(1)} GiB"
    m = re.fullmatch(r"timeout_(\d+)s", status)
    if m:
        return f"stopped at the {m.group(1)} s limit"
    m = re.fullmatch(r"stopped_(\d+)s", status)
    if m:
        sec = int(m.group(1))
        return f"stopped after {sec / 3600:.1f} h, not finished" if sec >= 3600 else f"stopped after {sec} s, not finished"
    m = re.fullmatch(r"fail_(\d+)", status)
    if m:
        return f"exit {m.group(1)}"
    return {"timeout": "timed out", "no_output": "wrote none of the compared output files",
            "not_run": "not run"}.get(status, status)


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


def grow_bottom(fig: plt.Figure, extra_in: float) -> None:
    """Add extra_in inches under a finished fixed-fraction layout: every axes, figure text, figure line and legend keeps
    its size and its distance from the top."""
    h0 = fig.get_figheight()
    h1 = h0 + extra_in

    def fy(y: float) -> float:
        return (y * h0 + extra_in) / h1

    anchors = []
    for lg in fig.legends:
        bb = lg.get_bbox_to_anchor()
        anchors.append((lg, bb.x0 / fig.bbox.width, bb.y0 / fig.bbox.height))
    fig.set_size_inches(fig.get_figwidth(), h1)
    for ax in fig.axes:
        p = ax.get_position()
        ax.set_position([p.x0, fy(p.y0), p.width, p.height * h0 / h1])
    for t in fig.texts:
        x, y = t.get_position()
        t.set_position((x, fy(y)))
    for a in fig.artists:
        if isinstance(a, Line2D):
            a.set_ydata([fy(y) for y in a.get_ydata()])
    for lg, x, y in anchors:
        lg.set_bbox_to_anchor((x, fy(y)), transform=fig.transFigure)


def fit_footer(fig: plt.Figure, lines: list[str], theme: dict[str, object], y_rule: float) -> None:
    """Footer of a fixed-fraction layout (Fig 3-6): each line wrapped to the figure width (272 characters per 13.4 in,
    as Fig 2 and 7); when the wrapped text needs more room than lies under y_rule, the figure grows at the bottom."""
    txt = "\n".join(textwrap.fill(part, width=int(272 * fig.get_figwidth() / 13.4)) for ln in lines for part in ln.split("\n"))
    n = txt.count("\n") + 1
    h0 = fig.get_figheight()
    need_in = 0.009 * h0 + 7.0 / 72.0 * (1.34 * (n - 1) + 1.1) + 0.05  # add_footer's gap + text height + bottom margin
    if need_in > y_rule * h0:
        grow_bottom(fig, need_in - y_rule * h0)
        y_rule = need_in / fig.get_figheight()
    add_footer(fig, txt, theme, y_rule=y_rule)


def plural(n: int, word: str) -> str:
    return f"{n} {word}{'' if n == 1 else 's'}"


def runs_words(rounds: Iterable[int]) -> str:
    """`medians of 1 to 3 runs` from the numbers of runs behind the drawn values."""
    vals = sorted(rounds)
    lo, hi = vals[0], vals[-1]
    if hi == 1:
        return "one run each"
    if (lo, hi) == (1, 2):
        return "1 to 2 runs"
    return f"medians of {lo} runs" if lo == hi else f"medians of {lo} to {hi} runs"


def add_panel(ax: plt.Axes, letter: str, title: str, theme: dict[str, object], y: float = 1.024, sub: str = "") -> None:
    label = f"{letter}  {title}" if letter else title
    ax.text(0.0, y, label, transform=ax.transAxes, fontsize=9.4, fontweight="bold", va="bottom", ha="left", color=theme["ink"])
    if sub:
        ax.text(1.0, y + 0.003, sub, transform=ax.transAxes, fontsize=7.3, va="bottom", ha="right", color=theme["muted"])


def hide_minor_x(ax: plt.Axes) -> None:
    ax.xaxis.set_minor_formatter(NullFormatter())


def hide_minor_y(ax: plt.Axes) -> None:
    ax.yaxis.set_minor_formatter(NullFormatter())


GRID_GID = "grid"  # gid of a gridline drawn as a line (background: labels may cross it, place_labels ignores it)


def style_pct_mem_x(ax_m: plt.Axes, ticks: list[int], labels: list[str], theme: dict[str, object], tick_fs: float = 7.4, ref_lw: float = 1.1) -> None:
    for tk in ticks:
        ax_m.axvline(tk, color=theme["ref"] if tk == 100 else theme["grid"], linewidth=ref_lw if tk == 100 else 0.6, zorder=1,
                     gid=None if tk == 100 else GRID_GID)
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
            ax.axvline(tk, color=theme["grid"], linewidth=0.6, zorder=1, gid=GRID_GID)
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
    """Draw a 100% BLAST+ ghost bar with LOSAT's footprint inside (shorter = smaller RAM).

    At or above the baseline the LOSAT bar runs to its true value past 100% in the theme's `over` colour.
    """
    pct = 100.0 * losat_mib / ncbi_mib
    ax.barh([yv], [100.0], left=0.0, height=height, color=theme["ncbi_bar"], alpha=float(theme["ncbi_bar_alpha"]), edgecolor="none", zorder=2)
    ax.barh([yv], [max(pct, 1.15)], left=0.0, height=height, color=theme["wasm"] if pct < 100.0 else theme["over"], edgecolor="none", zorder=4)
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


FIG1_ROW_IN = 0.30  # Fig 1: inches per row unit (rows are 1.12 units apart), room for the two text lines of a row
FIG1_SAME_OUTPUT = {"same", "same_as_ncbi_n1"}  # standard_workloads.tsv parity: LOSAT's output equals BLAST+'s


def draw_two_lines(ax: plt.Axes, x: float, yv: float, top: str, sub: str, theme: dict[str, object], dx: float = 0.0,
                   fs: float = 7.5, weight: str = "semibold", color: object = None) -> list[Text]:
    """The two text lines of a Fig 1 row, left-aligned dx points right of x: baselines at fixed distances (points) from
    the row centre, so that every column of a row has the same lines and no line touches another."""
    return [
        ax.annotate(top, (x, yv), xytext=(dx, 2.2), textcoords="offset points", ha="left", va="baseline", fontsize=fs,
                    fontweight=weight, color=theme["ink"] if color is None else color),
        ax.annotate(sub, (x, yv), xytext=(dx, -7.2), textcoords="offset points", ha="left", va="baseline", fontsize=6.9,
                    color=theme["muted"]),
    ]


def draw_row_name(ax_lbl: plt.Axes, yv: float, title: str, desc: str, badge: str, theme: dict[str, object]) -> None:
    draw_two_lines(ax_lbl, 0.02, yv, title, desc, theme, fs=8.7, weight="bold")
    if badge:
        ax_lbl.text(
            0.96, yv, badge, ha="right", va="center", fontsize=6.9, color=theme["badge_ink"],
            bbox=dict(boxstyle="round,pad=0.20", facecolor=theme["badge_bg"], edgecolor=theme["grid"], linewidth=0.6),
        )


def speedup_ticks(lo: float, top: float, max_n: int = 8) -> list[float]:
    """Ticks of a log speedup axis from lo to the first step at or above top: 1-2-5 per decade; 1-3, then 1, when more
    than max_n would be drawn."""
    ticks: list[float] = []
    for steps in ((1, 2, 5), (1, 3), (1,)):
        seq = [s * 10.0 ** k for k in range(-2, 7) for s in steps]
        last = next(v for v in seq if v >= top)
        ticks = [v for v in seq if lo <= v <= last]
        if len(ticks) <= max_n:
            break
    return ticks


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
    slow_r = min(std16, key=lambda r: float(r["speedup"]))
    fast_r = max(std16, key=lambda r: float(r["speedup"]))
    min_mem_r = min(std16, key=lambda r: float(r["losat_rss_mib"]) / float(r["ncbi_rss_mib"]))
    max_mem_r = max(std16, key=lambda r: float(r["losat_rss_mib"]) / float(r["ncbi_rss_mib"]))
    min_pct = 100.0 * float(min_mem_r["losat_rss_mib"]) / float(min_mem_r["ncbi_rss_mib"])
    max_pct = 100.0 * float(max_mem_r["losat_rss_mib"]) / float(max_mem_r["ncbi_rss_mib"])
    min_pct_red = float(min_mem_r["mem_reduction"])
    max_pct_red = float(max_mem_r["mem_reduction"])

    def _share(pct: float, red: float) -> str:
        """`44% (1/2.3)` from the row's mem_reduction; near, at or above BLAST+'s the percent alone (fmt_mem_share)."""
        return f"{fmt_pct(pct)} ({fmt_frac(red)})" if pct < 99.5 else fmt_mem_share(pct, 100.0)

    # b: a row at or above BLAST+'s memory runs past 100 % (draw_shrink_mem_bar); its label moves right of the bar, the
    # axis grows to hold it, and the legend gains the `over` row, as in Fig 2.
    mem_pcts = [100.0 * float(r["losat_rss_mib"]) / float(r["ncbi_rss_mib"]) for r in std16 + util]
    # The title names each utility program once: one can have several rows (`makeblastdb (nucl)`, `makeblastdb (prot)`).
    measured = _and_list([f"one search of each of {len(std16)} modes", *dict.fromkeys(_base_tool(r["label"]) for r in util)])
    lo_txt, hi_txt = (f"{fmt_fold(float(r['speedup']))} ({r['label']})" for r in (slow_r, fast_r))
    if float(slow_r["speedup"]) >= 1.0:
        speed_txt = f"16-thread wall time: {lo_txt} to {fmt_fold(float(fast_r['speedup']))} faster ({fast_r['label']})"
    else:
        speed_txt = f"At 16 threads LOSAT runs at {lo_txt} to {hi_txt} the speed of BLAST+"
    any_over = max(mem_pcts) >= 100.0
    better = not any_over and all(float(r["speedup"]) >= 1.0 for r in std + util)
    same_output = all(r["parity"] in FIG1_SAME_OUTPUT for r in std)
    # Header and legend are laid out on 8.8 in; the figure then gets the height its rows need (FIG1_ROW_IN each), so
    # that the header, the legend and the footer keep their size in inches.
    base_h, top_in, axis_in, foot_in = 8.8, 1.716, 0.52, 0.46
    rows_in = (ymax - ymin) * FIG1_ROW_IN
    fig = new_fig((13.4, base_h), theme)
    add_header(
        fig,
        f"LOSAT v{need_meta(meta, 'losat_version', 'fig1')} {'outperforms' if better else 'vs'} NCBI BLAST+ {need_meta(meta, 'ncbi_version', 'fig1')} in {measured}",
        f"{speed_txt}  \u00b7  "
        f"Peak memory: {_share(min_pct, min_pct_red)} to {_share(max_pct, max_pct_red)} of BLAST+"
        + ("  \u00b7  Same output as BLAST+ in every search" if same_output else ""),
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
    if any_over:
        handles.append(Patch(facecolor=theme["over"], label="LOSAT memory at or above BLAST+'s (bar runs past 100%)"))
    add_legend(fig, handles)
    fig_h = top_in + rows_in + axis_in + foot_in
    grow_bottom(fig, fig_h - base_h)

    # -db / -subj badges only when the searches differ in it; otherwise the footer says it once.
    badges = {r["case"]: "-db" if r["target"] == "-db" else "-subj" for r in std}
    if len(set(badges.values())) == 1:
        badges = {}
    lbl_w = 0.220 if badges else 0.182
    bot_y, top_h = (axis_in + foot_in) / fig_h, rows_in / fig_h
    ax_lbl = fig.add_axes([0.020, bot_y, lbl_w, top_h])
    ax_lbl.set_facecolor(theme["surface"])
    ax_lbl.set_xlim(0, 1)
    ax_lbl.set_ylim(ymin, ymax)
    ax_lbl.axis("off")

    ax_s = fig.add_axes([0.032 + lbl_w, bot_y, 0.565 - lbl_w, top_h])
    ax_m = fig.add_axes([0.630, bot_y, 0.348, top_h])
    for ax in (ax_s, ax_m):
        ax.set_facecolor(theme["surface"])
        ax.set_ylim(ymin, ymax)
        ax.set_yticks([])

    ax_m.set_xlim(0.0, max(152.0, max(mem_pcts) + 57.0))  # 152: room right of 100 % for the two-line label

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
            draw_row_name(ax_lbl, yv, r["label"], r["short_desc"], badges.get(r["case"], ""), theme)
        elif kind == "util":
            r = item
            draw_row_name(ax_lbl, yv, r["label"], r["short_desc"], "", theme)

    y_panel = 1.0 + 0.111 / rows_in  # panel titles 0.111 in above the axes
    grey = "small grey text: LOSAT vs BLAST+"
    style_pct_mem_x(ax_m, [0, 25, 50, 75, 100], ["0%", "25%", "50%", "75%", "100% (BLAST+)"], theme, tick_fs=7.5, ref_lw=1.1)
    ax_m.set_xlabel("\u2190 Smaller   LOSAT's peak memory (% of BLAST+'s)", fontsize=7.8, color=theme["ink2"], labelpad=4)
    add_panel(ax_m, "b", "Peak memory at 16 threads (utilities: 1 thread)", theme, y=y_panel, sub=grey)

    def _put_mem_row(yv: float, lm: float, nm: float, red: float) -> None:
        pct = draw_shrink_mem_bar(ax_m, yv, lm, nm, theme)
        x_lab = max(103.5, pct + 5.0)
        draw_two_lines(ax_m, x_lab, yv, _share(pct, red), f"{fmt_mem(lm)} vs {fmt_mem(nm)}", theme,
                       weight="semibold", color=theme["over"] if pct >= 100.0 else theme["ink"])

    lbl_gap = 8.0  # points from a speedup marker's centre to its label
    ends: list[tuple[float, list[Text]]] = []  # (rightmost value, label) of each row of a; a label stands right of 1x
    for kind, yv, item in y_rows:
        if kind == "std":
            r16, r1 = by_kt[(str(item), 16)], by_kt[(str(item), 1)]
            s16, s1 = float(r16["speedup"]), float(r1["speedup"])
            ax_s.plot([1.0, max(s16, s1)], [yv, yv], color=theme["losat_soft"], linewidth=2.2, solid_capstyle="butt", zorder=3)
            # The 1t ring is filled under the 16t dot and outlined above it, with a surface-coloured edge around the
            # outline: where the two speedups are close, both marks show (a dot inside a ring).
            ax_s.scatter([s1], [yv], marker="o", s=38, color=theme["surface"], linewidths=0, zorder=4)
            ax_s.scatter([s16], [yv], marker="o", s=48, color=theme["losat"], zorder=5)
            for col, lw in ((theme["surface"], 3.2), (theme["losat"], 1.6)):
                ax_s.scatter([s1], [yv], marker="o", s=38, facecolors="none", edgecolors=col, linewidths=lw, zorder=6)
            ends.append((max(s16, s1), draw_two_lines(
                ax_s, max(s16, s1, 1.0), yv, f"{fmt_fold(s16)} (16t)  \u00b7  {fmt_fold(s1)} (1t)",
                f"16t: {fmt_sec(float(r16['losat_wall_s']))} vs {fmt_sec(float(r16['ncbi_wall_s']))}", theme, dx=lbl_gap)))
            _put_mem_row(yv, float(r16["losat_rss_mib"]), float(r16["ncbi_rss_mib"]), float(r16["mem_reduction"]))
        elif kind == "util":
            r = item
            s1 = float(r["speedup"])
            ax_s.plot([1.0, s1], [yv, yv], color=theme["wasm_soft"], linewidth=2.2, solid_capstyle="butt", zorder=3)
            ax_s.scatter([s1], [yv], marker="o", s=46, color=theme["wasm"], zorder=5)
            ends.append((s1, draw_two_lines(
                ax_s, max(s1, 1.0), yv, f"{fmt_fold(s1)} (1t utility)",
                f"{fmt_sec(float(r['losat_wall_s']))} vs {fmt_sec(float(r['ncbi_wall_s']))}", theme, dx=lbl_gap, color=theme["wasm"])))
            _put_mem_row(yv, float(r["losat_rss_mib"]), float(r["ncbi_rss_mib"]), float(r["mem_reduction"]))

    # a: ticks up to the first step at or above the largest speedup; the axis ends where every label still lies inside.
    x_lo = min(0.85, 0.80 * min(float(r["speedup"]) for r in std + util))
    x_ticks = speedup_ticks(x_lo, max(v for v, _ in ends))
    renderer = fig.canvas.get_renderer()
    ax_w = ax_s.get_position().width * fig.bbox.width
    pt = fig.dpi / 72.0
    x_hi = 1.06 * x_ticks[-1]
    for v, texts in ends:
        room = ax_w - max(t.get_window_extent(renderer).width for t in texts) - (lbl_gap + 7.0) * pt
        x_hi = max(x_hi, x_lo * (max(v, 1.0) / x_lo) ** (ax_w / room))
    style_log_x(ax_s, x_ticks, [f"{v:,g}\u00d7" for v in x_ticks], theme, tick_fs=7.5, skip_one=True)
    ax_s.set_xlim(x_lo, x_hi)
    ax_s.axvspan(1.0, x_hi, color=theme["zone"], alpha=0.55, zorder=0)
    ax_s.axvline(1.0, color=theme["ref"], linewidth=1.15, zorder=2)
    ax_s.set_xlabel("Faster \u2192   Wall-time speedup (BLAST+ \u00f7 LOSAT, log)", fontsize=7.8, color=theme["ink2"], labelpad=4)
    add_panel(ax_s, "a", "Speedup at 16 threads (16t) and 1 thread (1t)", theme, y=y_panel, sub=grey)

    def _runs_summary(rows_t: list[dict[str, str]]) -> str:
        if not rows_t:
            return ""
        by_pair: dict[tuple[int, int], list[str]] = defaultdict(list)
        for r in rows_t:
            by_pair[(int(r["losat_runs"]), int(r["ncbi_runs"]))].append(r["label"])
        main_pair = max(by_pair, key=lambda k: len(by_pair[k]))
        lo_m, nc_m = main_pair
        head = ("one run each" if lo_m == 1 else f"{lo_m} runs") if lo_m == nc_m else f"{lo_m} LOSAT / {nc_m} NCBI"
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
    util_runs = [{"label": f"{r['label']}, {r['short_desc']}", "losat_runs": r["runs"], "ncbi_runs": r["runs"]} for r in util]
    if len({(r["losat_runs"], r["ncbi_runs"]) for r in std}) == 1:
        runs_txt = _runs_summary(std + util_runs)
        runs_txt = f"from {runs_txt}" if runs_txt.startswith("one run") else f"medians of {runs_txt}"
    else:
        runs_txt = f"medians; at 16t: {_runs_summary(std16)}; at 1t: {_runs_summary(std1)}; utilities: {_runs_summary(util_runs)}"

    def _modes_with(*parity: str) -> str:
        return ", ".join(dict.fromkeys(r["label"] for r in std if r["parity"] in parity))

    if badges:
        db_txt = ("-db: both programs searched a BLAST database. -subj: LOSAT read the subject sequences from a file (-subject), "
                  "BLAST+ searched them as a database (-db).")
    else:
        db_txt = ("All searches ran on BLAST databases (-db)." if std[0]["target"] == "-db"
                  else "All searches read the subject sequences from a file (-subject).")
    if n1 := _modes_with("same_as_ncbi_n1"):
        db_txt += f" BLAST+'s output changes with the number of threads in {n1}: LOSAT's is the same as BLAST+'s with 1 thread."
    if differs := _modes_with("diff"):
        db_txt += f" Output differs from BLAST+'s: {differs}."
    if unknown := _modes_with(*({r["parity"] for r in std} - FIG1_SAME_OUTPUT - {"diff"})):
        db_txt += f" Outputs not compared: {unknown}."
    fit_footer(
        fig,
        [f"LOSAT {short_sha(meta.get('losat_commit', ''))} vs NCBI BLAST+ {need_meta(meta, 'ncbi_version', 'fig1')} & rpsbproc {need_meta(meta, 'rpsbproc_version', 'fig1')}, {short_hw(meta)}. "
         f"Times and memory are {runs_txt}.",
         f"{db_txt} BLAST+'s peak memory includes the database pages it maps into memory."],
        theme,
        y_rule=foot_in / fig_h,
    )
    return save_themed(fig, out, "fig1_suite_overview", dark, theme)


# ---------------------------------------------------------------------------
# Figure 2 (Spec v2.2 F2=A): whole-tool wall time with its BLAST part and share + whole-tool peak tree memory
# ---------------------------------------------------------------------------
# Runs spanning a wide time range are drawn in two linear time bands: long runs (slower arm >= this many seconds)
# above, short runs below, each on its own axis (the prototype's data rule; the same factor bounds the span).
FIG2_BAND_SPLIT_S = 15.0
# Words for the Suite E harness's masked output fields (run_suite_e_tools.py); a field without words stops the render.
FIG2_MASK_WORDS = {
    "col0_file_path": "input file path in column 1",
    "Results_date_dir": "dated results folder name",
    "Date_line": "date line",
    "gff_date": "GFF date",
    "gbk_locus_date": "GenBank LOCUS date",
    "workdir_path": "work-folder paths",
    "xml_version_tag": "BLAST version tag in the XML",
    "busco_version": "BUSCO version line",
    "timestamp": "time stamps",
    "orthogroup_id_order": "orthogroup numbering and order",
}
# Why a run or row whose arms are not both ok is left out (Fig 2, 7): true for every status that fmt_status knows.
NO_RESULT_WORDS = "BLAST+ or LOSAT gave no complete result"


def _base_tool(label: str) -> str:
    return label.split(" (")[0]


def _arm_failure_words(r: dict[str, str]) -> str:
    ns, ls = r["ncbi_status"], r["losat_status"]
    if ns != "ok" and ls != "ok" and ns == ls:
        return f"both {fmt_status(ns)}"
    return ", ".join(f"{arm} {fmt_status(st)}" for arm, st in (("BLAST+", ns), ("LOSAT", ls)) if st != "ok")


def left_out_words(rows: list[dict[str, str]]) -> str:
    """Fig 2's footer sentence for the runs it does not draw (rows: whole_tool.tsv rows whose arms are not both ok)."""
    if not rows:
        return "No run was left out."
    by_reason: dict[str, list[str]] = defaultdict(list)
    for r in rows:
        by_reason[_arm_failure_words(r)].append(r["tool"])
    return (f"Left out, {plural(len(rows), 'run')} where {NO_RESULT_WORDS}: "
            + "; ".join(f"{', '.join(tools)} ({why})" for why, tools in sorted(by_reason.items())) + ".")


def fig2_labels(r: dict[str, str]) -> tuple[str, str]:
    """The two lines right of a run's bars in Fig 2 a: the whole tool's speedup with BLAST's share of the BLAST+ run, then
    both times and the BLAST step's own speedup (solid bars). No step number under STARTUP_S per search call, where
    start-up time dominates."""
    step = f" \u00b7 BLAST step {fmt_fold(float(r['blast_only_speedup']))}" if _has_step_speedup(r) else ""
    return (f"{fmt_fold(float(r['whole_tool_speedup']))} tool ({fmt_pct(100.0 * float(r['blast_share_ncbi']))} BLAST)",
            f"LOSAT {fmt_sec(float(r['losat_tool_wall_s']))} vs BLAST+ {fmt_sec(float(r['ncbi_tool_wall_s']))}{step}")


def _has_step_speedup(r: dict[str, str]) -> bool:
    return r["passes_1s_blast_rule"] == "yes" and r["blast_only_speedup"] != ""


def text_width_in(fig: plt.Figure, s: str, **kw: object) -> float:
    """Width of a text in inches as the figure would draw it."""
    t = fig.text(0.0, 0.0, s, **kw)
    w = t.get_window_extent(fig.canvas.get_renderer()).width / fig.dpi
    t.remove()
    return w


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
    ncbi_v = need_meta(meta, "ncbi_version", "fig2")
    ok = [r for r in rows if both_ok(r)]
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
    masked_by: dict[str, list[str]] = defaultdict(list)
    for r in ok:
        b = _base_tool(r["tool"])
        if b not in masked_by[r["masked_fields"]]:
            masked_by[r["masked_fields"]].append(b)
    unworded = sorted({f for fields in masked_by if fields != "none" for f in fields.split(",") if f not in FIG2_MASK_WORDS})
    if unworded:
        sys.exit(f"fig2: no words for masked field(s) {', '.join(unworded)}; add them to FIG2_MASK_WORDS")
    masked_parts = [f"{', '.join(tools)} ({', '.join(FIG2_MASK_WORDS[f] for f in fields.split(','))})"
                    for fields, tools in sorted(masked_by.items()) if fields != "none"]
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
    step_txt = "; BLAST step = speedup of the time inside BLAST calls (solid bars)" if any(map(_has_step_speedup, ok)) else ""
    sep_txt = (f" Runs where BLAST+ took under {STARTUP_S:g} s per search call have no BLAST step number: start-up time dominates there."
               if any(r["passes_1s_blast_rule"] != "yes" for r in ok) else "")
    foot_lines = [
        f"LOSAT {', '.join(builds)} (put in BLAST+'s place with losat --install-shims) vs NCBI BLAST+ {ncbi_v}, {short_hw(meta)}; "
        f"{runs_words(int(r['rounds']) for r in ok)}. Solid bar = time during which at least one BLAST process ran; "
        f"tinted = the rest of the tool run; label = whole-tool speedup (BLAST+ \u00f7 LOSAT) and BLAST's share of the BLAST+ run{step_txt}.{sep_txt}",
        "Whole-tool memory = the highest sum of the resident memory of all the tool's processes, sampled every 0.2 s or less; "
        "a filled marker means that the peak fell inside a BLAST call in at least half of the runs.",
        out_txt,
        left_out_words(left_out),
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
        f"The same tool commands with NCBI BLAST+ {ncbi_v} or with LOSAT in its place  \u00b7  "
        f"{len(ok)} runs of {n_tools} tools  \u00b7  solid bar = time inside BLAST calls",
        theme,
        y_title=1 - 0.28 / fig_h,
        y_sub=1 - 0.58 / fig_h,
    )
    mem_pcts = [100.0 * num(r, "losat_tree_rss_mib") / num(r, "ncbi_tree_rss_mib") for r in ok]
    any_over = max(mem_pcts) >= 100.0
    mem_hi = max(165.0, max(mem_pcts) + 60.0)  # room right of the longest bar for its label
    # Four columns (BLAST+ time, LOSAT time, memory bars, peak markers), filled column by column; a third row only for
    # the bar at or above BLAST+'s memory.
    columns = [
        [Patch(facecolor=theme["ncbi"], label="BLAST+ run: time inside BLAST calls"),
         Patch(facecolor=theme["ncbi_bar"], edgecolor=theme["ncbi"], linewidth=0.5, label="BLAST+ run: rest of the tool")],
        [Patch(facecolor=theme["losat"], label="LOSAT run: time inside BLAST calls"),
         Patch(facecolor=theme["losat_fill"], edgecolor=theme["losat"], linewidth=0.5, label="LOSAT run: rest of the tool")],
        [Patch(facecolor=theme["ncbi_bar"], alpha=float(theme["ncbi_bar_alpha"]), label="BLAST+ memory = 100%"),
         mem_shrink_patch(theme)],
        [Line2D([0], [0], marker="o", ls="none", ms=5.0, markerfacecolor=theme["ink"], markeredgecolor=theme["ink"], label="Peak memory inside a BLAST call"),
         Line2D([0], [0], marker="o", ls="none", ms=5.0, markerfacecolor=theme["surface"], markeredgecolor=theme["ink"], label="Peak memory outside BLAST calls")],
    ]
    if any_over:
        for ci, col in enumerate(columns):
            col.append(Patch(facecolor=theme["over"], label="LOSAT memory at or above BLAST+'s (bar runs past 100%)") if ci == 2
                       else Line2D([], [], ls="none", label=" "))
    add_legend(fig, [h for col in columns for h in col], y=1 - 0.93 / fig_h, ncol=4, fs=7.4, colsp=1.6, hlen=1.4)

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

        # The time axis ends where the label of every run (0.015 of the axis right of its bars) still fits, with 0.08 in to spare.
        t_in = 0.428 * fig.get_figwidth()
        max_t = max(span(r) / (1.0 - 0.015 - (max(text_width_in(fig, a, fontsize=7.6, fontweight="bold"),
                                                  text_width_in(fig, b, fontsize=6.3)) + 0.08) / t_in)
                    for r in ordered for a, b in [fig2_labels(r)])
        ax_t.set_xlim(0, max_t)
        ax_t.xaxis.grid(True, color=theme["grid"], linewidth=0.6, zorder=1)
        ax_t.tick_params(axis="x", which="major", color=theme["hairline"], labelcolor=theme["ink2"], labelsize=7.4, length=3.0, width=0.8)
        for sp in ("top", "right"):
            ax_t.spines[sp].set_visible(False)
        for sp in ("left", "bottom"):
            ax_t.spines[sp].set_color(theme["hairline"])
        ax_m.set_xlim(0.0, mem_hi)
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
            x_lbl = span(r) + max_t * 0.015
            lab_tool, lab_times = fig2_labels(r)
            ax_t.text(x_lbl, yv + 0.15, lab_tool, ha="left", va="center",
                      fontsize=7.6, fontweight="semibold", color=theme["losat"], zorder=5)
            ax_t.text(x_lbl, yv - 0.21, lab_times, ha="left", va="center", fontsize=6.3, color=theme["muted"], zorder=5)

            lm, nm = num(r, "losat_tree_rss_mib"), num(r, "ncbi_tree_rss_mib")
            pct = draw_shrink_mem_bar(ax_m, yv, lm, nm, theme, height=0.52)
            for xm, y_off, key in ((100.0, 0.13, "peak_in_blast_ncbi"), (pct, -0.13, "peak_in_blast_losat")):
                ax_m.scatter([xm], [yv + y_off], s=20, marker="o", facecolors=theme["ink"] if r[key] == "yes" else theme["surface"],
                             edgecolors=theme["ink"], linewidths=0.9, zorder=6)
            x_lab = max(105.0, pct + 5.0)
            ax_m.text(x_lab, yv + 0.15, fmt_mem_share(lm, nm), ha="left", va="center", fontsize=7.5,
                      fontweight="semibold", color=theme["over"] if pct >= 100.0 else theme["ink"])
            ax_m.text(x_lab, yv - 0.21, f"{fmt_mem(lm)} / {fmt_mem(nm)}", ha="left", va="center", fontsize=6.3, color=theme["muted"])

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
MODE_MARKER = {"megablast": "o", "blastp": "D", "blastx": "s"}  # a, b mode shapes (the triangle and cross mark a status)
# Footer words for thread_scaling.tsv series_source (schema: `tier1` = D3 + Suite A search-case rows, the runs of the
# other panels: no words; `standard_grid` = committed dev scaling runs); an unknown source stops the render.
FIG3_SERIES_SOURCE_WORDS = {"tier1": "", "standard_grid": "standard benchmark runs"}
# How busy the 32-core processor was during the `tier1` thread series: run_set of thread_scaling.tsv -> threads -> least
# and most busy cores, the run's own included. Each is a mean over one counted run, of the machine's one-a-minute CPU log
# (which counts every program on the processor); nine modes, both programs, all counted runs (MAN DECISIONS 64).
FIG3_LOAD_CORES: dict[str, dict[int, tuple[int, int]]] = {
    "tier1_v22@6739af03d": {1: (1, 28), 2: (11, 19), 4: (12, 23), 8: (11, 18), 16: (7, 16)},
}
FIG3_TICK_FS = 7.2  # tick labels of every panel of Fig 3
# Panels e and f of Fig 3, in inches: title baseline to the first row's panels, panel height, gap between two rows of
# panels (it holds the mode names), panel foot to the foot of the `Threads` label, gap between two columns, e to f.
FIG3_THREAD_HEAD_IN = 0.33
FIG3_THREAD_PANEL_IN = 1.50
FIG3_THREAD_ROW_GAP_IN = 0.30
FIG3_THREAD_FOOT_IN = 0.36
FIG3_THREAD_COL_GAP_IN = 0.12
FIG3_THREAD_GROUP_GAP_IN = 0.40
FIG3_SHARE_HEAD_PT = 18.0  # f: height of the free strip for `at 16 threads: 1/70` in each panel's top left corner


def fmt_count(v: float) -> str:
    """Compact count label: `200k`, `1.7M`."""
    for div, unit in ((1e6, "M"), (1e3, "k")):
        if v >= div:
            q = v / div
            return f"{q:.0f}{unit}" if abs(q - round(q)) < 1e-9 else f"{q:.1f}{unit}"
    return f"{v:g}"


def set_mem_log_y(ax: plt.Axes, lo_mib: float, hi_mib: float, theme: dict[str, object], fs: float = 7.2) -> None:
    """Log memory axis with the 1-3-10 MiB/GiB ticks of log_ticks_13 (one per decade when more than six fit), as Fig 6."""
    ax.set_yscale("log")
    ax.set_ylim(lo_mib, hi_mib)
    ticks, minor = log_ticks_13(lo_mib, hi_mib, 6, True)
    ax.set_yticks(ticks)
    ax.set_yticks(minor, minor=True)
    ax.set_yticklabels([fmt_tick_13(t, True) for t in ticks], fontsize=fs, color=theme["ink2"])
    hide_minor_y(ax)


def status_marker(status: str) -> str:
    """Marker of an arm that is not ok (Fig 3): open triangle for a run stopped by a time limit or by hand (its full
    time is longer than the point), cross for anything else."""
    return "^" if status.startswith(("timeout", "stopped")) else "X"


def limit_or_value(status: str, value: str, is_mem: bool, per_gib: float) -> float | None:
    """Where a figure draws an arm: its value when ok; when not ok, at its limit (the N s of `timeout_<N>s` on a
    wall-time axis, the cap of `cap_<N>g` on a memory axis, per_gib units per GiB), else at the recorded value (medians
    of the failing rounds; for `stopped_<N>s` how long it ran until it was stopped); None when there is no value (an arm not run)."""
    if status != "ok":
        m = re.fullmatch(r"cap_(\d+)g", status) if is_mem else re.fullmatch(r"timeout_(\d+)s", status)
        if m:
            return float(m.group(1)) * (per_gib if is_mem else 1.0)
    return float(value) if value else None


def draw_status_marks(ax: plt.Axes, marks: list[tuple[float, float, str, str]], theme: dict[str, object]) -> None:
    """Fig 3 a/b status markers (x, y, marker, edge colour), above every line and label (zorder 8). Markers on one
    point (same x, y within 3 %: e.g. blastp and blastx of one subset DB at one limit) are spread sideways 10 pt apart
    so none hides another."""
    rest = sorted(marks)
    while rest:
        x, y = rest[0][0], rest[0][1]
        grp = [m for m in rest if m[0] == x and abs(math.log(m[1] / y)) < math.log(1.03)]
        rest = [m for m in rest if m not in grp]
        for k, (mx, my, mk, ec) in enumerate(grp):
            dx = 10.0 * (k - (len(grp) - 1) / 2.0)
            tr = ax.transData if dx == 0 else mtransforms.offset_copy(ax.transData, fig=ax.figure, x=dx, y=0.0, units="points")
            ax.update_datalim([(mx, my)])
            ax.scatter([mx], [my], marker=mk, s=40, facecolors=theme["surface"], edgecolors=ec, linewidths=1.3, zorder=8, transform=tr)


def fig3_arm_y(r: dict[str, str], arm: str, key: str, is_mem: bool) -> float | None:
    """Where Fig 3 a/b draws an arm (limit_or_value; memory columns in MiB)."""
    return limit_or_value(r[f"{arm}_status"], r[key], is_mem, 1024.0)


# Data-label spots: (anchor, dx pt, dy pt, ha, va). END_LABEL_SPOTS for a line-end label at x with the two arms' values:
# anchor `mid` = between them, `lo` / `hi` = the lower / upper one.
END_LABEL_SPOTS = (
    ("mid", 6, 0, "left", "center"),
    ("mid", -6, 0, "right", "center"),
    ("lo", 6, -4, "left", "top"),
    ("hi", -6, 4, "right", "bottom"),
    ("lo", 0, -8, "center", "top"),
    ("hi", 0, 8, "center", "bottom"),
)
# A place_labels spot: (anchor xy in data coordinates, (dx, dy) offset in points, ha, va, leader line to the anchor).
Spot = tuple[tuple[float, float], tuple[float, float], str, str, bool]
# A place_labels item: (text, spots, text style, own points: the data points (data coordinates) the label names).
LabelItem = tuple[str, list[Spot], dict[str, object], list[tuple[float, float]]]


LEADER_SHRINK_PT = 4.0  # a leader line stops this far from its data point
COINCIDE_PT = 1.0  # a data vertex drawn this close to a label's own point is at that point (place_labels)
FAR_REACH = 6  # ring_spots reach of the leader spots a label tries when none of its own spots is free


def ring_spots(anchors: list[tuple[float, float]], reach: int = 3) -> list[Spot]:
    """Leader-line spots around data points, nearest first (offset length, then anchor order): right / left of a point
    at 6 + 9 i pt and up to `reach` 9-pt steps up or down, above / below it at 6 + 9 i pt and up to `reach` steps
    sideways (i = 0..reach), except the four plain 6-pt spots."""
    offs: list[tuple[float, tuple[float, float], str, str]] = []
    for i in range(reach + 1):
        for j in range(-reach, reach + 1):
            if j == 0 and i == 0:
                continue
            a, b = 6.0 + 9.0 * i, 9.0 * j
            offs += [(a * a + b * b, (a, b), "left", "center"), (a * a + b * b, (-a, b), "right", "center"),
                     (a * a + b * b, (b, -a), "center", "top"), (a * a + b * b, (b, a), "center", "bottom")]
    offs.sort(key=lambda o: o[0])  # stable: equal lengths keep right, left, below, above
    return [(xy, off, ha, va, True) for _d, off, ha, va in offs for xy in anchors]


def end_label_spots(x: float, yns: list[float], yls: list[float]) -> list[Spot]:
    """Spots for a line-end label at x, where one or more pairs of lines end (BLAST+ values yns, LOSAT values yls):
    END_LABEL_SPOTS, then leader spots around LOSAT's end points."""
    lo, hi = min(yns + yls), max(yns + yls)
    anchor = {"mid": math.sqrt(lo * hi), "lo": lo, "hi": hi}
    return ([((x, anchor[a]), (float(dx), float(dy)), ha, va, False) for a, dx, dy, ha, va in END_LABEL_SPOTS]
            + ring_spots([(x, yl) for yl in dict.fromkeys(yls)]))


def _seg_hits_box(p: tuple[float, float], q: tuple[float, float], bb: object) -> bool:
    """Whether segment p-q (display coords) touches box bb (Liang-Barsky clipping)."""
    t0, t1 = 0.0, 1.0
    dx, dy = q[0] - p[0], q[1] - p[1]
    for pk, qk in ((-dx, p[0] - bb.x0), (dx, bb.x1 - p[0]), (-dy, p[1] - bb.y0), (dy, bb.y1 - p[1])):
        if pk == 0:
            if qk < 0:
                return False
            continue
        t = qk / pk
        if pk < 0:
            t0 = max(t0, t)
        else:
            t1 = min(t1, t)
        if t0 > t1:
            return False
    return True


def _segs_cross(p: tuple[float, float], q: tuple[float, float], r: tuple[float, float], s: tuple[float, float]) -> bool:
    """Whether segments p-q and r-s (display coords) cross or touch."""
    def side(a: tuple[float, float], b: tuple[float, float], c: tuple[float, float]) -> float:
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])

    def within(a: tuple[float, float], b: tuple[float, float], c: tuple[float, float]) -> bool:  # c on line a-b: inside a-b
        return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])

    d1, d2, d3, d4 = side(r, s, p), side(r, s, q), side(p, q, r), side(p, q, s)
    if ((d1 > 0) != (d2 > 0)) and ((d3 > 0) != (d4 > 0)) and 0 not in (d1, d2, d3, d4):
        return True
    return ((d1 == 0 and within(r, s, p)) or (d2 == 0 and within(r, s, q)) or (d3 == 0 and within(p, q, r))
            or (d4 == 0 and within(p, q, s)))


def _text_box(t: Text, renderer: object) -> object:
    """Display box of a text without its annotation arrow."""
    if isinstance(t, Annotation):
        t.update_positions(renderer)
    return Text.get_window_extent(t, renderer)


def _point_box_dist(x: float, y: float, bb: object) -> float:
    """Distance from point (x, y) to box bb (display coords; 0 inside)."""
    return math.hypot(max(bb.x0 - x, 0.0, x - bb.x1), max(bb.y0 - y, 0.0, y - bb.y1))


def _seg_box_dist(p: tuple[float, float], q: tuple[float, float], bb: object) -> float:
    """Distance from segment p-q to box bb (display coords; 0 when they touch): when apart, the nearest pair has an
    end of the segment or a corner of the box."""
    if _seg_hits_box(p, q, bb):
        return 0.0
    dx, dy = q[0] - p[0], q[1] - p[1]
    n2 = dx * dx + dy * dy

    def to_seg(x: float, y: float) -> float:
        t = 0.0 if n2 == 0 else min(1.0, max(0.0, ((x - p[0]) * dx + (y - p[1]) * dy) / n2))
        return math.hypot(x - p[0] - t * dx, y - p[1] - t * dy)

    return min(_point_box_dist(*p, bb), _point_box_dist(*q, bb), *(to_seg(x, y) for x in (bb.x0, bb.x1) for y in (bb.y0, bb.y1)))


def _seg_seg_dist(p: tuple[float, float], q: tuple[float, float], r: tuple[float, float], s: tuple[float, float]) -> float:
    """Distance between segments p-q and r-s (display coords; 0 when they cross or touch): when apart, the nearest pair
    has an end of one of them."""
    if _segs_cross(p, q, r, s):
        return 0.0

    def to_seg(c: tuple[float, float], a: tuple[float, float], b: tuple[float, float]) -> float:
        dx, dy = b[0] - a[0], b[1] - a[1]
        n2 = dx * dx + dy * dy
        t = 0.0 if n2 == 0 else min(1.0, max(0.0, ((c[0] - a[0]) * dx + (c[1] - a[1]) * dy) / n2))
        return math.hypot(c[0] - a[0] - t * dx, c[1] - a[1] - t * dy)

    return min(to_seg(p, r, s), to_seg(q, r, s), to_seg(r, p, q), to_seg(s, p, q))


def place_labels(ax: plt.Axes, items: list[LabelItem], theme: dict[str, object]) -> None:
    """The one placer for data labels inside an axes (Fig 3 a-d, Fig 4 a, Fig 4 b memory, Fig 4 c). Call once the
    axes' limits and fixed texts are final. Items (text, spots, text style, own points) are placed one by one, the item
    with the fewest free spots among the fixed obstacles first (list order among equals). A spot is free when the text
    box is inside the axes and 1.5 pt clear of every line (data or reference line, or an arrow drawn between two data
    points), marker and text (fixed, or a label placed before; 6 pt from markers when the label has a leader, so it is
    not read as their label), the leader (a segment) 1.5 pt clear of every text and of every leader placed before and
    clear of every marker but its own; and the label reads as the label of its own points. The data elements are the line
    segments, markers and arrows between two data points (an annotation without text) drawn in data coordinates (not
    gridlines or reference lines); a label's own ones are drawn only for its own points: a segment's two ends, a
    marker's centre, the point an arrow points at, each the same data point as one of its own or drawn within
    COINCIDE_PT of it (a point of another series drawn there cannot be told apart from it). Without a
    leader the label's nearest data element is one of its own and every other one is at least twice as far; with a
    leader (which shows whose it is) every other one is 6 pt away. Among the free spots a label takes the one whose
    leader crosses the fewest data lines that are not its own (no leader crosses none), the first among equals. When
    none of its spots is free, or every free one's leader crosses another series' line, it adds leader spots farther
    out around its leader anchors (ring_spots up to FAR_REACH steps) and chooses again among all; with still no free
    spot it takes the spot inside the axes with the fewest contacts (the first among equals). A placed label is an
    obstacle for the next ones as its text box and its leader segment (a line)."""
    rend = ax.figure.canvas.get_renderer()
    pt = ax.figure.dpi / 72.0
    pad = 1.5 * pt  # clearance
    far = 6.0 * pt  # clearance of a leader label from markers and other series, so it is not read as their label
    segs: list[tuple[tuple[float, float], tuple[float, float]]] = []
    leads: list[tuple[tuple[float, float], tuple[float, float]]] = []  # leaders of the labels placed before
    dots: list[tuple[float, float, float]] = []  # marker centre and radius, display px
    # Data elements: (the points it is drawn for, each in data coordinates and display px; its vertices as drawn, display
    # px; marker radius px): a line segment (two vertices, drawn for both, radius 0), a marker (one vertex), or an arrow
    # between two data points (two vertices; drawn for the point it points at).
    Pt = tuple[float, float]
    data: list[tuple[list[tuple[Pt, Pt]], list[Pt], float]] = []
    for ln in ax.lines:  # data lines and reference lines (axvline, axhline), each in its own transform; not gridlines
        if ln.get_gid() == GRID_GID:
            continue
        xd = [(float(x), float(y)) for x, y in zip(ln.get_xdata(), ln.get_ydata())]
        xy = [tuple(v) for v in ln.get_transform().transform(xd)]
        is_data = ln.get_transform().contains_branch(ax.transData)
        if ln.get_linestyle() not in ("None", "none", "", " "):
            segs += list(zip(xy[:-1], xy[1:]))
            if is_data:
                data += [([(a, p), (b, q)], [p, q], 0.0) for a, b, p, q in zip(xd[:-1], xd[1:], xy[:-1], xy[1:])]
        if ln.get_marker() not in (None, "None", "none", "", " "):
            dots += [(px, py, ln.get_markersize() / 2.0 * pt) for px, py in xy]
            if is_data:
                data += [([(a, p)], [p], ln.get_markersize() / 2.0 * pt) for a, p in zip(xd, xy)]
    for c in ax.collections:
        sizes = [math.sqrt(float(s)) / 2.0 * pt for s in c.get_sizes()] or [3.0 * pt]
        offs = c.get_offset_transform().transform(c.get_offsets())
        cd = [(float(v[0]), float(v[1]), sizes[i % len(sizes)]) for i, v in enumerate(offs)]
        dots += cd
        if c.get_offset_transform().contains_branch(ax.transData):
            data += [([((float(v[0]), float(v[1])), (x, y))], [(x, y)], r) for v, (x, y, r) in zip(c.get_offsets(), cd)]
    for t in ax.texts:  # an arrow between two data points (an annotation without text), as drawn: its ends shrunk
        if isinstance(t, Annotation) and t.arrow_patch is not None and not t.get_text() and t.xycoords == "data" and t.anncoords == "data":
            ends = [(float(t.xyann[0]), float(t.xyann[1])), (float(t.xy[0]), float(t.xy[1]))]
            (px, py), (qx, qy) = (tuple(v) for v in ax.transData.transform(ends))
            n = max(math.hypot(qx - px, qy - py), 1e-9)
            sa, sb = (float(t.arrowprops.get(k, 2.0)) * pt / n for k in ("shrinkA", "shrinkB"))  # FancyArrowPatch's defaults
            p, q = (px + (qx - px) * sa, py + (qy - py) * sa), (qx - (qx - px) * sb, qy - (qy - py) * sb)
            segs.append((p, q))
            data.append(([(ends[1], (qx, qy))], [p, q], 0.0))
    boxes = [_text_box(t, rend) for t in ax.texts if t.get_text()]
    ax_bb = ax.get_window_extent(rend)
    fx, fy = {"left": 0.0, "center": 0.5, "right": 1.0}, {"bottom": 0.0, "center": 0.5, "top": 1.0}

    def same(a: float, b: float) -> bool:
        return abs(a - b) <= 1e-9 * max(abs(a), abs(b), 1.0)

    def owners(own: list[tuple[float, float]]) -> set[int]:
        """The data elements drawn only for these points (each the same data point, or drawn within COINCIDE_PT)."""
        own_px = [tuple(v) for v in ax.transData.transform(own)] if own else []

        def at(v: tuple[float, float], d: tuple[float, float]) -> bool:
            return (any(same(v[0], ox) and same(v[1], oy) for ox, oy in own)
                    or any(math.hypot(d[0] - ox, d[1] - oy) <= COINCIDE_PT * pt for ox, oy in own_px))

        return {k for k, (vs, _ds, _r) in enumerate(data) if all(at(v, d) for v, d in vs)}

    def geom(spot: Spot, w: float, h: float) -> tuple[object, object, bool]:
        """(text box, leader or None, inside the axes) of a spot. The leader is (start,
        text centre, anchor): drawn from LEADER_SHRINK_PT off the anchor, as the annotation arrow is (it ends at the
        text's edge, so the start-centre segment holds it)."""
        xy, (dx, dy), ha, va, leader = spot
        ax_x, ax_y = (float(v) for v in ax.transData.transform([xy])[0])
        bb = mtransforms.Bbox.from_bounds(ax_x + dx * pt - fx[ha] * w, ax_y + dy * pt - fy[va] * h, w, h)
        lead = None
        if leader:
            cx, cy = (bb.x0 + bb.x1) / 2.0, (bb.y0 + bb.y1) / 2.0
            f = min(1.0, LEADER_SHRINK_PT * pt / max(math.hypot(cx - ax_x, cy - ax_y), 1e-9))
            lead = ((ax_x + (cx - ax_x) * f, ax_y + (cy - ax_y) * f), (cx, cy), (ax_x, ax_y))
        return bb, lead, ax_bb.x0 <= bb.x0 and bb.x1 <= ax_bb.x1 and ax_bb.y0 <= bb.y0 and bb.y1 <= ax_bb.y1

    def reads_own(bb: object, lead: object, own: set[int]) -> bool:
        """Whether a label at box bb reads as its own points' label (see the docstring above)."""
        d_own = d_other = math.inf
        for k, (_vs, ds, r) in enumerate(data):
            d = _seg_box_dist(ds[0], ds[1], bb) if len(ds) == 2 else max(0.0, _point_box_dist(*ds[0], bb) - r)
            if k in own:
                d_own = min(d_own, d)
            else:
                d_other = min(d_other, d)
        return d_other >= far if lead is not None else d_other >= 2.0 * d_own

    def contacts(g: tuple[object, object, bool], own: set[int]) -> Iterator[bool]:
        bb, lead, _inside = g
        pb = bb.padded(pad)
        yield from (_seg_hits_box(p, q, pb) for p, q in segs)
        mp = pad if lead is None else far  # a label away from its point keeps off other points' markers
        yield from (bb.x0 - r - mp < qx < bb.x1 + r + mp and bb.y0 - r - mp < qy < bb.y1 + r + mp for qx, qy, r in dots)
        yield from (bb.overlaps(o.padded(pad)) for o in boxes)
        if lead is not None:  # a leader keeps pad off every text and every leader placed before, and passes no marker but its own
            yield from (_seg_hits_box(lead[0], lead[1], o.padded(pad)) for o in boxes)
            yield from (_seg_seg_dist(lead[0], lead[1], p, q) < pad for p, q in leads)
            lx, ly = lead[2]
            yield from (_seg_hits_box(lead[0], lead[1], mtransforms.Bbox.from_extents(qx - r - pad, qy - r - pad, qx + r + pad, qy + r + pad))
                        for qx, qy, r in dots if math.hypot(qx - lx, qy - ly) > r)
        yield not reads_own(bb, lead, own)

    def crossings(g: tuple[object, object, bool], own: set[int]) -> int:
        """Data lines (segments) that are not the label's own and that its leader crosses (0 without a leader)."""
        lead = g[1]
        return 0 if lead is None else sum(1 for k, (_vs, ds, _r) in enumerate(data)
                                          if len(ds) == 2 and k not in own and _segs_cross(lead[0], lead[1], ds[0], ds[1]))

    geoms, sizes, owns = [], [], []
    for txt, spots, style, own in items:
        probe = ax.annotate(txt, xy=spots[0][0], xytext=(0, 0), textcoords="offset points", **style)
        size = _text_box(probe, rend)
        probe.remove()
        sizes.append((size.width, size.height))
        geoms.append([geom(s, size.width, size.height) for s in spots])
        owns.append(owners(own))
    # The label with the fewest free spots among the fixed obstacles goes first (list order among equals).
    n_free = [sum(1 for g in gs if g[2] and not any(contacts(g, ow))) for gs, ow in zip(geoms, owns)]
    for i in sorted(range(len(items)), key=lambda i: (n_free[i], i)):
        txt, spots, style, _own = items[i]

        def pick() -> tuple[int | None, int]:  # (free spot with the fewest crossings, the first among equals; its crossings)
            free = [(crossings(g, owns[i]), k) for k, g in enumerate(geoms[i]) if g[2] and not any(contacts(g, owns[i]))]
            return (min(free)[1], min(free)[0]) if free else (None, 0)

        k, n_cross = pick()
        if k is None or n_cross:  # nothing free near, or only crossing leaders: leader spots farther out, then again
            have = set(spots)
            anchors = list(dict.fromkeys(sp[0] for sp in spots if sp[4]))
            more = [sp for sp in ring_spots(anchors, FAR_REACH) if sp not in have]
            spots = spots + more
            geoms[i] += [geom(s, *sizes[i]) for s in more]
            k, n_cross = pick()
        if k is None:
            k = min(range(len(spots)), key=lambda k: (not geoms[i][k][2], sum(contacts(geoms[i][k], owns[i])), k))
        xy, off, ha, va, leader = spots[k]
        bb, lead, _inside = geoms[i][k]
        arrow = dict(arrowstyle="-", color=theme["hairline"], lw=0.6, shrinkA=1, shrinkB=LEADER_SHRINK_PT) if leader else None
        ax.annotate(txt, xy=xy, xytext=off, textcoords="offset points", ha=ha, va=va, arrowprops=arrow, **style)
        boxes.append(bb)
        if lead is not None:
            segs.append(lead[:2])
            leads.append(lead[:2])


def _fig3_db_panel(ax: plt.Axes, fams: dict[tuple[str, str], list[dict[str, str]]], fam_label: dict[tuple[str, str], str],
                   pts: list[dict[str, str]], kn: str, kl: str, xlim: tuple[float, float], theme: dict[str, object],
                   is_mem: bool) -> list[LabelItem]:
    """Nested subsets as lines (an arm's line breaks at a subset where that arm is not ok), named DBs as points; an arm
    that is not ok is a status marker at its limit, as in c, d. Returns the labels for place_labels, in placement order:
    line-end labels (fixed to their line ends), series labels (long), named-DB labels."""
    lo_c, nc_c = theme["losat"], theme["ncbi"]
    series_items: list[LabelItem] = []
    db_items: list[LabelItem] = []
    marks: list[tuple[float, float, str, str]] = []  # status markers, drawn last by draw_status_marks

    def mark(x: float, r: dict[str, str], arm: str, key: str) -> None:
        y = fig3_arm_y(r, arm, key, is_mem)
        if y is not None:
            marks.append((float(x), y, status_marker(r[f"{arm}_status"]), nc_c if arm == "ncbi" else lo_c))

    ends = set()
    # disk_bytes of a line end -> the families that end there: (mode, BLAST+ value, LOSAT value, own points)
    line_ends: dict[int, list[tuple[str, float, float, list[tuple[float, float]]]]] = defaultdict(list)
    for (fam, mode), rs in fams.items():
        mk = MODE_MARKER.get(mode, "o")
        for arm, key in (("ncbi", kn), ("losat", kl)):
            seg: list[tuple[int, float]] = []
            for r in rs + [None]:
                if r is not None and r[f"{arm}_status"] == "ok":
                    seg.append((int(r["disk_bytes"]), float(r[key])))
                    continue
                if seg:
                    if arm == "ncbi":
                        ax.plot([p[0] for p in seg], [p[1] for p in seg], ls="--", lw=1.5, color=nc_c, marker=mk, ms=4.2,
                                mfc=theme["surface"], mec=nc_c, mew=1.1, zorder=3)
                    else:
                        ax.plot([p[0] for p in seg], [p[1] for p in seg], ls="-", lw=2.0, color=lo_c, marker=mk, ms=4.6, zorder=4)
                    seg = []
                if r is not None:
                    mark(int(r["disk_bytes"]), r, arm, key)
        ends.add((int(rs[-1]["disk_bytes"]), mode))
        # The family's points, both arms (an arm that is not ok at its status marker): own points of its labels.
        own = [(float(int(r["disk_bytes"])), y) for r in rs for arm, key in (("ncbi", kn), ("losat", kl))
               if (y := fig3_arm_y(r, arm, key, is_mem)) is not None]
        # Series label: first choice above-left of the BLAST+ line in a, below-right of the LOSAT line in b, at the middle
        # subset, then outward along the line; then the other diagonals on both lines; then leader spots around them.
        arms = (("ncbi", kn), ("losat", kl)) if is_mem else (("losat", kl), ("ncbi", kn))
        diag = [((-6.0, 8.0), "right", "bottom"), ((6.0, -9.0), "left", "top"), ((6.0, 8.0), "left", "bottom"), ((-6.0, -9.0), "right", "top")]
        if not is_mem:
            diag[:2] = diag[1::-1]
        pts_by_arm = []
        for arm, key in arms:
            ok_xy = [(float(r["disk_bytes"]), float(r[key])) for r in rs if r[f"{arm}_status"] == "ok"]
            mid = len(ok_xy) // 2
            pts_by_arm.append([ok_xy[i] for i in sorted(range(len(ok_xy)), key=lambda i: (abs(i - mid), i))])
        if pts_by_arm[0]:
            spots: list[Spot] = [(xy, off, ha, va, False) for xy in pts_by_arm[0] for off, ha, va in diag[:1]]
            spots += [(xy, off, ha, va, False) for pts_a in pts_by_arm for xy in pts_a for off, ha, va in diag]
            spots += ring_spots([xy for pts_a in pts_by_arm for xy in pts_a])
            series_items.append((f"{fam_label[(fam, mode)]} ({mode}), nested {rs[0]['frac_display']}\u2013{rs[-1]['frac_display']}",
                                 spots, dict(fontsize=6.9, fontweight="semibold", color=theme["ink2"]), own))
        pair = [r for r in rs if both_ok(r)]
        if pair:  # line-end label at the largest subset with both arms ok
            line_ends[int(pair[-1]["disk_bytes"])].append((mode, float(pair[-1][kn]), float(pair[-1][kl]), own))
    # One label per database where lines end. Families that end at the same database can end on the same spot, so they
    # share it: a line of text each, with the mode, in the order of their ends from top to bottom.
    end_items: list[LabelItem] = []
    for x, es in line_ends.items():
        es.sort(key=lambda e: -e[1] * e[2])
        end_items.append(("\n".join((f"{mode} " if len(es) > 1 else "") + (fmt_mem_share(yl, yn, compact=True) if is_mem else fmt_fold(yn / yl))
                                    for mode, yn, yl, _own in es),
                          end_label_spots(float(x), [e[1] for e in es], [e[2] for e in es]),
                          dict(fontsize=7.6, fontweight="bold", color=lo_c, zorder=7), [xy for e in es for xy in e[3]]))
    groups: dict[int, list[dict[str, str]]] = defaultdict(list)
    for r in pts:
        x = int(r["db_bytes"])
        mk = MODE_MARKER.get(r["mode"], "o")
        if both_ok(r):
            yn, yl = float(r[kn]), float(r[kl])
            ax.plot([x, x], [yl, yn], color=theme["hairline"], lw=0.8, zorder=2)
        if r["ncbi_status"] == "ok":
            ax.scatter([x], [float(r[kn])], marker=mk, s=28, facecolors=theme["surface"], edgecolors=nc_c, linewidths=1.1, zorder=5)
        else:
            mark(x, r, "ncbi", kn)
        if r["losat_status"] == "ok":
            ax.scatter([x], [float(r[kl])], marker=mk, s=32, color=lo_c, edgecolors=theme["surface"], linewidths=0.5, zorder=6)
        else:
            mark(x, r, "losat", kl)
        if (x, r["mode"]) not in ends:
            groups[x].append(r)
    for x, rs in sorted(groups.items()):
        lbl = min((r["label"] for r in rs), key=len) + ("*" if any(r["anchor"] == "yes" for r in rs) else "")
        drawn = [y for r in rs for y in (fig3_arm_y(r, "losat", kl, is_mem), fig3_arm_y(r, "ncbi", kn, is_mem)) if y is not None]
        if not drawn:
            continue
        lo_xy, hi_xy = (float(x), min(drawn)), (float(x), max(drawn))
        db_items.append((lbl, [(hi_xy, (0.0, 6.0), "center", "bottom", False), (lo_xy, (0.0, -7.0), "center", "top", False),
                               (lo_xy, (7.0, -1.0), "left", "center", False), (lo_xy, (-7.0, -1.0), "right", "center", False),
                               (hi_xy, (7.0, 0.0), "left", "center", False), (hi_xy, (-7.0, 0.0), "right", "center", False)]
                         + ring_spots([lo_xy, hi_xy]), dict(fontsize=6.7, color=theme["muted"]), [(float(x), y) for y in drawn]))
    draw_status_marks(ax, marks, theme)
    ax.set_xscale("log")
    ax.set_xlim(*xlim)
    xt = [10.0 ** k for k in range(3, 14) if xlim[0] <= 10.0 ** k <= xlim[1]]
    ax.set_xticks(xt)
    ax.set_xticklabels([fmt_bytes(t) for t in xt], fontsize=7.2, color=theme["ink2"])
    style_xy_grid(ax, theme, lw=0.6, plain_y=not is_mem)
    ax.set_xlabel("Database size on disk (log)", fontsize=7.6, color=theme["ink2"])
    return end_items + series_items + db_items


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
            # Both arms not ok at one query count: dodge the two markers sideways so neither hides the other.
            other = r["losat_status" if arm == "ncbi" else "ncbi_status"]
            dodge = (0.90 if arm == "ncbi" else 1.0 / 0.90) if other not in ("ok", "not_run") else 1.0
            ax_t.scatter([int(r["n_queries"]) * dodge], [float(r[f"{arm}_wall_s"])], marker=status_marker(st), s=40,
                         facecolors=theme["surface"], edgecolors=col, linewidths=1.3, zorder=6)
            notes[st].append(f"{name} {fmt_count(int(r['n_queries']))}")
            m = re.fullmatch(r"timeout_(\d+)s", st)
            if m:
                ax_t.axhline(float(m.group(1)), color=theme["muted"], ls=":", lw=0.9, zorder=2)
    if notes:
        txt = "; ".join(f"{'open triangles' if status_marker(st) == '^' else 'crosses'}: {fmt_status(st)} ({', '.join(v)})"
                        for st, v in sorted(notes.items()))
        ax_t.text(0.015, 0.97, textwrap.fill(txt, 120), transform=ax_t.transAxes, ha="left", va="top", fontsize=6.6, color=theme["muted"])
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
        ax.tick_params(axis="both", which="major", labelsize=FIG3_TICK_FS, labelcolor=theme["ink2"])
    ax_t.set_xticklabels([])
    ax_r.set_xticklabels([fmt_count(t) for t in xt], fontsize=7.2, color=theme["ink2"])
    pair = [r for r in rows if both_ok(r)]
    if pair:  # line-end label (LOSAT's share) at the largest query count with both arms ok
        r = pair[-1]
        ln, ll = float(r["ncbi_rss_mib"]), float(r["losat_rss_mib"])
        own = [(float(int(q["n_queries"])), float(q[f"{a}_rss_mib"])) for q in rows for a in ("ncbi", "losat") if q[f"{a}_status"] == "ok"]
        place_labels(ax_r, [(fmt_mem_share(ll, ln, compact=True), end_label_spots(float(r["n_queries"]), [ln], [ll]),
                             dict(fontsize=7.4, fontweight="bold", color=lo_c), own)], theme)
    ax_t.set_ylabel("Wall time (s, log)", fontsize=7.4, color=theme["ink2"])
    ax_r.set_ylabel("Peak memory (log)", fontsize=7.4, color=theme["ink2"])
    r0 = rows[0]
    ax_r.set_xlabel(f"Query sequences ({fmt_count(min(qs))}\u2013{fmt_count(max(qs))}, nested; log)", fontsize=7.6, color=theme["ink2"])
    add_panel(ax_t, letter, f"Query volume: {r0['series_label']}", theme, y=1.06, sub=f"{r0['threads']} threads, warm cache")


def _fig3_thread_grid(n: int) -> tuple[int, int]:
    """(columns, rows) of the small panels of n modes: one row up to nine modes, two rows above."""
    return (n, 1) if n <= 9 else ((n + 1) // 2, 2)


def _fig3_thread_group_in(n: int) -> float:
    """Height (in) of panel e or f, from its title's baseline to the foot of its `Threads` label."""
    rows = _fig3_thread_grid(n)[1]
    return FIG3_THREAD_HEAD_IN + rows * FIG3_THREAD_PANEL_IN + (rows - 1) * FIG3_THREAD_ROW_GAP_IN + FIG3_THREAD_FOOT_IN


def _fig3_thread_panels(fig: plt.Figure, thr: list[dict[str, str]], t_modes: list[str], t_all: list[int],
                        theme: dict[str, object], x0: float, x1: float, y_top_in: float) -> None:
    """e: speedup against the program's own 1-thread run, f: peak memory; one small panel per mode (its preferred
    series) in each, LOSAT and BLAST+ drawn as in a-d. The panels of a group share both axes: tick labels at the left
    column and the lowest panel of each column only. y_top_in: the baseline of e's title, inches above the figure's foot."""
    lo_c, nc_c = theme["losat"], theme["ncbi"]
    fw, fh = fig.get_figwidth(), fig.get_figheight()
    n_col, _n_row = _fig3_thread_grid(len(t_modes))
    series = {m: sorted([r for r in thr if r["mode"] == m], key=lambda r: int(r["threads"])) for m in t_modes}
    t_lo, t_hi = t_all[0], t_all[-1]
    speed = {m: {a: [float(rs[0][f"{a}_wall_s"]) / float(r[f"{a}_wall_s"]) for r in rs] for a in ("ncbi", "losat")} for m, rs in series.items()}
    rss = {m: {a: [float(r[f"{a}_rss_mib"]) for r in rs] for a in ("ncbi", "losat")} for m, rs in series.items()}
    all_speed = [v for d in speed.values() for vs in d.values() for v in vs]
    all_rss = [v for d in rss.values() for vs in d.values() for v in vs]
    gain = [float(r["speedup"]) for r in thr]
    if min(gain) >= 1.0:
        same_t = f"at the same thread count LOSAT is {fmt_fold(min(gain))} to {fmt_fold(max(gain))} faster than BLAST+"
    else:
        same_t = f"at the same thread count LOSAT runs at {fmt_fold(min(gain))} to {fmt_fold(max(gain))} the speed of BLAST+"
    gap = FIG3_THREAD_COL_GAP_IN / fw
    pw = (x1 - x0 - gap * (n_col - 1)) / n_col
    groups = (
        ("e", "Threads \u2192 speedup over 1 thread", f"dotted line: ideal  \u00b7  numbers: speedup at {t_hi} threads  \u00b7  {same_t}", speed),
        ("f", "Threads \u2192 peak memory", f"numbers: LOSAT's share of BLAST+ at {t_hi} threads", rss),
    )
    for g, (letter, title, sub, vals) in enumerate(groups):
        y_title = y_top_in - g * (_fig3_thread_group_in(len(t_modes)) + FIG3_THREAD_GROUP_GAP_IN)
        fig.text(x0, y_title / fh, f"{letter}  {title}", fontsize=9.4, fontweight="bold", va="bottom", ha="left", color=theme["ink"])
        fig.text(x1, (y_title + 0.01) / fh, sub, fontsize=7.3, va="bottom", ha="right", color=theme["muted"])
        for i, m in enumerate(t_modes):
            row, col = divmod(i, n_col)
            y_in = y_title - FIG3_THREAD_HEAD_IN - (row + 1) * FIG3_THREAD_PANEL_IN - row * FIG3_THREAD_ROW_GAP_IN
            ax = fig.add_axes([x0 + col * (pw + gap), y_in / fh, pw, FIG3_THREAD_PANEL_IN / fh])
            ax.set_facecolor(theme["surface"])
            ax.set_xscale("log", base=2)
            ax.set_xlim(t_lo / 1.30, t_hi * 1.45)
            xs = [int(r["threads"]) for r in series[m]]
            if letter == "e":
                ax.plot([t_lo, t_hi], [1, t_hi / t_lo], ls=":", color=theme["muted"], lw=1.0, zorder=2)
            # BLAST+'s open circles are wider than LOSAT's filled ones, so both show where the two lines run together.
            ax.plot(xs, vals[m]["ncbi"], ls="--", lw=1.5, color=nc_c, marker="o", ms=5.4, mfc=theme["surface"], mec=nc_c, mew=1.1, zorder=3)
            ax.plot(xs, vals[m]["losat"], ls="-", lw=2.0, color=lo_c, marker="o", ms=3.6, mew=0.5, zorder=4)
            ax.text(0.0, 1.03, m, transform=ax.transAxes, fontsize=7.8, fontweight="semibold", va="bottom", ha="left", color=theme["ink"])
            if letter == "e":
                ax.set_yscale("log", base=2)
                ax.set_ylim(min(1.0, min(all_speed)) / 1.25, max(float(t_hi) / t_lo, max(all_speed)) * 2.5)
                yt = [2.0 ** k for k in range(-3, 12) if ax.get_ylim()[0] <= 2.0 ** k <= max(float(t_hi) / t_lo, max(all_speed))]
                ax.set_yticks(yt)
                ax.set_yticklabels([f"{t:g}\u00d7" for t in yt])
                ax.yaxis.set_minor_locator(NullLocator())
                for k, (name, arm, c, w) in enumerate((("LOSAT", "losat", lo_c, "bold"), ("BLAST+", "ncbi", nc_c, "semibold"))):
                    ax.annotate(f"{name} {fmt_fold(speed[m][arm][-1])}", xy=(0.0, 1.0), xycoords="axes fraction", xytext=(4.0, -3.0 - 9.6 * k),
                                textcoords="offset points", ha="left", va="top", fontsize=7.2, fontweight=w, color=c)
            else:
                # The top FIG3_SHARE_HEAD_PT of the panel stay free of points for the share of the last thread count.
                lo_y = min(all_rss) / 1.8
                hi_y = lo_y * (max(all_rss) / lo_y) ** (1.0 / (1.0 - FIG3_SHARE_HEAD_PT / (72.0 * FIG3_THREAD_PANEL_IN)))
                set_mem_log_y(ax, lo_y, hi_y, theme, fs=FIG3_TICK_FS)
                ax.annotate(f"at {plural(xs[-1], 'thread')}: {fmt_mem_share(rss[m]['losat'][-1], rss[m]['ncbi'][-1], compact=True)}",
                            xy=(0.0, 1.0), xycoords="axes fraction", xytext=(4.0, -3.0), textcoords="offset points",
                            ha="left", va="top", fontsize=7.2, fontweight="bold", color=lo_c)
            style_xy_grid(ax, theme, lw=0.55)
            ax.grid(False, axis="x")
            ax.set_xticks(t_all)
            ax.xaxis.set_minor_locator(NullLocator())
            lowest = i + n_col >= len(t_modes)
            ax.set_xticklabels([str(t) for t in t_all] if lowest else [])
            ax.tick_params(axis="both", which="major", labelsize=FIG3_TICK_FS, labelcolor=theme["ink2"], length=2.5)
            if col:
                ax.tick_params(axis="y", which="both", length=0, labelleft=False)
            elif letter == "e":
                ax.set_ylabel("Speedup (log)", fontsize=7.8, color=theme["ink2"])
            else:
                ax.set_ylabel("Peak memory (log)", fontsize=7.8, color=theme["ink2"])
        y_foot = y_title - _fig3_thread_group_in(len(t_modes))
        fig.text((x0 + x1) / 2.0, y_foot / fh, "Threads (log)", fontsize=7.6, va="bottom", ha="center", color=theme["ink2"])


def fig3_builds_text(panels: list[tuple[str, list[dict[str, str]], str]]) -> str:
    """The LOSAT builds behind the panels (name, rows, words on where the rows come from): one build is named once,
    several (or rows with words of their own) panel by panel."""
    panels = [(name, sorted({short_sha(r["build"]) for r in rows}), words) for name, rows, words in panels if rows]
    if len({b for _n, bs, _w in panels for b in bs}) == 1 and not any(w for _n, _b, w in panels):
        return f"LOSAT build {panels[0][1][0]}"
    return "LOSAT builds: " + "; ".join(f"{name} {', '.join(bs)}{f' ({w})' if w else ''}" for name, bs, w in panels)


def fig3_load_text(thr: list[dict[str, str]]) -> str:
    """What else ran on the processor during the `tier1` runs of e, f (FIG3_LOAD_CORES), for the thread counts drawn. A
    thread count had the processor to itself when no more cores were busy than it has threads. A run set (or a thread
    count) without numbers: no words, a note on stderr."""
    tier1 = [r for r in thr if r["series_source"] == "tier1"]
    drawn = sorted({(r["run_set"], int(r["threads"])) for r in tier1})
    if unknown := sorted({rs for rs, t in drawn if t not in FIG3_LOAD_CORES.get(rs, {})}):
        print(f"fig3: FIG3_LOAD_CORES lacks {', '.join(unknown)} (or one of its thread counts); the footer does not say how busy "
              "the processor was", file=sys.stderr)
        return ""
    most = {t: max(FIG3_LOAD_CORES[rs][t][1] for rs, u in drawn if u == t) for _rs, t in drawn}
    shared, alone = [t for t in sorted(most) if most[t] > t], [t for t in sorted(most) if most[t] <= t]
    if not shared:
        return ""
    who = "" if len(tier1) == len(thr) else _and_list(list(dict.fromkeys(r["mode"] for r in tier1))) + " "
    busy = [f"up to {most[t]} cores were busy at {plural(t, 'thread')}" if i == 0 else f"{most[t]} at {t}" for i, t in enumerate(shared)]
    txt = f"In e, f other programs ran on the same 32-core processor during many {who}runs: {_and_list(busy)} (the run's own included)."
    if alone:
        ts = _and_list([str(t) for t in alone])
        txt += f" The {who}runs at {ts} thread{'' if alone == [1] else 's'} had the processor to themselves."
    return txt


def fig3_rounds_text(cases: list[dict[str, str]], db: list[dict[str, str]], qvol: list[dict[str, str]], thr: list[dict[str, str]]) -> str:
    """How many runs are behind the values of a, b (db), c, d (qvol) and e, f (thr), from the rounds columns of
    search_cases.tsv (the same run: case, threads, cache, source, build). Panels with a row that has no such run (the
    committed standard runs) get no words."""
    names = {"ncbi": "BLAST+", "losat": "LOSAT"}
    key = ("case", "threads", "cache", "source", "build")
    found: dict[tuple[str, ...], set[tuple[str, str]]] = defaultdict(set)
    for r in cases:
        found[tuple(r[k] for k in key)].add((r["ncbi_rounds"], r["losat_rounds"]))
    words: dict[tuple[str, str], list[str]] = {}  # (number of runs, exceptions) -> panels
    for panel, rows in (("a, b", db), ("c, d", qvol), ("e, f", thr)):
        got: list[tuple[int, str, dict[str, str]]] = []
        complete = bool(rows)
        for r in rows:
            hit = found.get(tuple(r[k] for k in key), set())
            if len(hit) > 1:
                sys.exit(f"fig3: search_cases.tsv has {len(hit)} different round counts for {[r[k] for k in key]}")
            for arm, n in zip(names, next(iter(hit), ("", ""))):
                if r[f"{arm}_status"] == "ok":
                    complete = complete and n.isdigit()
                    if n.isdigit():
                        got.append((int(n), arm, r))
        if not complete or not got:
            continue
        lo, hi = min(g[0] for g in got), max(g[0] for g in got)
        runs, exc = f"{lo}" if lo == hi else f"{lo} to {hi}", ""
        if panel == "e, f" and lo < hi:  # name the points with fewer runs while they are few
            few: dict[tuple[int, str, str], set[int]] = defaultdict(set)
            for n, arm, r in got:
                if n < hi:
                    few[(n, names[arm], r["mode"])].add(int(r["threads"]))
            if len(few) <= 3:
                runs, exc = f"{hi}", ", except " + _and_list([
                    f"{name} {mode} at {_and_list([str(t) for t in sorted(ts)])} thread{'' if ts == {1} else 's'} ({plural(n, 'run')})"
                    for (n, name, mode), ts in sorted(few.items())])
        words.setdefault((runs, exc), []).append(panel)
    if not words:
        return ""
    if list(words.values()) == [["a, b", "c, d", "e, f"]]:
        ((runs, exc),) = words
        if runs == "1":
            return " Each value is from one run."
        return f" Each value is the median of {plural(int(runs), 'run')}{exc}." if runs.isdigit() else f" Each value is the median of {runs} runs."
    return " Each value is the median of its runs: " + "; ".join(
        f"{runs} in {', '.join(ps).replace('a, b, c, d', 'a-d')}{exc}" for (runs, exc), ps in words.items()) + "."


def render_fig3(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    meta = read_meta(snap)
    subsets = read_tsv(snap / "db_subsets.tsv")
    named = read_tsv(snap / "named_dbs.tsv")
    qvol = read_tsv(snap / "query_volume.tsv")
    thr_all = read_tsv(snap / "thread_scaling.tsv")
    thr = [r for r in thr_all if r["preferred_series"] == "yes"]
    lo_c, nc_c = theme["losat"], theme["ncbi"]
    ncbi_v = need_meta(meta, "ncbi_version", "fig3")

    # a, b draw warm rows; an arm that is not ok is a status marker (fig3_arm_y), not a value.
    fams: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for r in subsets:
        if r["cache"] == "warm":
            fams[(r["family"], r["mode"])].append(r)
    for rs in fams.values():
        rs.sort(key=lambda r: int(r["disk_bytes"]))
    fam_label = {(r["family"], r["mode"]): r["family_label"] for r in subsets}
    pts = [r for r in named if r["mode"] in FIG3_DB_MODES and r["cache"] == "warm"]
    cold = [r for r in named if r["mode"] in FIG3_DB_MODES and r["cache"] == "cold" and both_ok(r)]
    ab_rows = [r for rs in fams.values() for r in rs] + pts
    xs_all = [int(r["disk_bytes"]) for rs in fams.values() for r in rs] + [int(r["db_bytes"]) for r in pts]
    xlim = (min(xs_all) / 2.5, max(xs_all) * 3.0)

    # Title from the first nested family whose full database (frac 1) has both arms ok.
    title = "Scaling with database size, query volume and threads"
    for (_fam, _m), rs in sorted(fams.items()):
        okr = [r for r in rs if both_ok(r)]
        if len(okr) >= 2 and float(okr[-1]["frac"]) == 1.0:
            f0, f1 = okr[0], okr[-1]
            g_mem = float(f1["losat_rss_mib"]) / float(f0["losat_rss_mib"])
            g_db = int(f1["disk_bytes"]) / int(f0["disk_bytes"])
            verb = (f"grows {fmt_fold(g_mem)}" if g_mem >= 1.0
                    else f"falls to {fmt_mem_share(float(f1['losat_rss_mib']), float(f0['losat_rss_mib']))}")
            title = (f"LOSAT's peak memory {verb} while the {f1['family_label']} database grows {fmt_fold(g_db)}: "
                     f"{fmt_mem(float(f1['losat_rss_mib']))} on the full database, "
                     f"{fmt_mem_share(float(f1['losat_rss_mib']), float(f1['ncbi_rss_mib']))} of BLAST+'s")
            break
    q_ser = list(dict.fromkeys(r["series"] for r in qvol))
    by_ser = {s: [r for r in qvol if r["series"] == s] for s in q_ser}
    q_ser.sort(key=lambda s: (by_ser[s][0]["mode"] != "megablast", s))
    thr_ab = sorted({int(r["threads"]) for r in ab_rows})
    thr_ab_txt = f"{thr_ab[0]} threads" if len(thr_ab) == 1 else f"{thr_ab[0]}-{thr_ab[-1]} threads"
    t_modes: list[str] = []
    for r in thr:
        if r["mode"] not in t_modes:
            t_modes.append(r["mode"])
    t_all = sorted({int(r["threads"]) for r in thr})
    ef_txt = f"{t_all[0]} to {t_all[-1]} threads, one small panel per search mode" if thr else "threads (no complete series)"
    fig = new_fig((13.4, 11.6), theme)
    add_header(
        fig,
        title,
        f"a, b  nested subsets of one database (lines) and named databases (points), {thr_ab_txt}, warm cache  \u00b7  c, d  query volume  "
        f"\u00b7  e, f  {ef_txt}",
        theme,
        y_title=0.980,
        y_sub=0.955,
    )
    modes_drawn = [m for m in FIG3_DB_MODES if any(r["mode"] == m for r in pts) or any(k[1] == m for k in fams)]
    handles = [
        Line2D([0], [0], marker="o", color=lo_c, ms=5.4, lw=2.0, label="LOSAT (filled, solid)"),
        Line2D([0], [0], marker="o", color=nc_c, mfc=theme["surface"], mec=nc_c, ms=5.0, lw=1.5, ls="--", label=f"NCBI BLAST+ {ncbi_v} (open, dashed)"),
        Line2D([0], [0], ls="none", label="Shapes in a, b:"),
    ] + [
        Line2D([0], [0], marker=MODE_MARKER.get(m, "o"), ls="none", color=theme["muted"], ms=5.0, label=m) for m in modes_drawn
    ]
    if any(r["anchor"] == "yes" for r in pts):
        handles.append(Line2D([0], [0], ls="none", label="* standard benchmark runs"))
    add_legend(fig, handles, y=0.921, ncol=len(handles), fs=7.6, colsp=1.6)

    # Row 1: a (peak memory) and b (wall time) vs DB size
    rss_vals = [y for r in ab_rows for a in ("ncbi", "losat") if (y := fig3_arm_y(r, a, f"{a}_rss_mib", True)) is not None]
    wall_vals = [y for r in ab_rows for a in ("ncbi", "losat") if (y := fig3_arm_y(r, a, f"{a}_wall_s", False)) is not None]
    ax_a = fig.add_axes([0.068, 0.672, 0.405, 0.200])
    ax_a.set_facecolor(theme["surface"])
    end_a = _fig3_db_panel(ax_a, fams, fam_label, pts, "ncbi_rss_mib", "losat_rss_mib", xlim, theme, True)
    set_mem_log_y(ax_a, min(rss_vals) / 1.7, max(rss_vals) * 3.0, theme)
    place_labels(ax_a, end_a, theme)
    ax_a.set_ylabel("Peak memory (log)", fontsize=7.8, color=theme["ink2"])
    add_panel(ax_a, "a", "Database size \u2192 peak memory", theme, y=1.04, sub="label at line end: LOSAT's share of BLAST+")
    ax_b = fig.add_axes([0.565, 0.672, 0.410, 0.200])
    ax_b.set_facecolor(theme["surface"])
    end_b = _fig3_db_panel(ax_b, fams, fam_label, pts, "ncbi_wall_s", "losat_wall_s", xlim, theme, False)
    ax_b.set_yscale("log")
    ax_b.set_ylim(min(wall_vals) / 2.0, max(wall_vals) * 5.0)
    style_xy_grid(ax_b, theme, lw=0.6, plain_y=True)
    ax_b.set_ylabel("Wall time (s, log)", fontsize=7.8, color=theme["ink2"])
    for ax in (ax_a, ax_b):
        ax.tick_params(axis="both", which="major", labelsize=FIG3_TICK_FS, labelcolor=theme["ink2"])
    ends_b = [float(ok[-1]["ncbi_wall_s"]) / float(ok[-1]["losat_wall_s"]) for rs in fams.values() if (ok := [r for r in rs if both_ok(r)])]
    add_panel(ax_b, "b", "Database size \u2192 wall time", theme, y=1.04, sub="label at line end: "
              + ("LOSAT N\u00d7 faster" if min(ends_b, default=1.0) >= 1.0 else "LOSAT runs at N\u00d7 the speed of BLAST+"))
    def _speed_words(v: float) -> str:
        return f"{fmt_fold(v)} faster" if v >= 1.0 else f"{fmt_fold(v)} the speed"

    if cold:
        ctxt = "Cold cache, BLAST+ vs LOSAT:\n" + "\n".join(
            f"{r['label'].removesuffix(' (cold)')}{'*' if r['anchor'] == 'yes' else ''}: {fmt_sec(float(r['ncbi_wall_s']))} vs {fmt_sec(float(r['losat_wall_s']))} "
            f"({_speed_words(float(r['ncbi_wall_s']) / float(r['losat_wall_s']))})" for r in cold)
        ax_b.text(0.015, 0.965, ctxt, transform=ax_b.transAxes, ha="left", va="top", fontsize=6.7, color=theme["ink2"], linespacing=1.3,
                  bbox=dict(boxstyle="round,pad=0.25", facecolor=theme["surface"], edgecolor=theme["grid"], lw=0.6))
    place_labels(ax_b, end_b, theme)

    # Row 2: c, d query volume (time over memory)
    for letter, ser, x0, w in (("c", q_ser[0], 0.068, 0.405), ("d", q_ser[1] if len(q_ser) > 1 else None, 0.565, 0.410)):
        if ser is None:
            continue
        _fig3_query_panel(fig, [x0, 0.478, w, 0.105], [x0, 0.362, w, 0.105], by_ser[ser], letter, theme)

    # Rows 3 and 4: e speedup, f peak memory against threads (preferred series only), laid out in inches: the figure
    # grows at the foot by what the two rows need; with no series, two half-width boxes carry a note.
    y_rule = 0.046
    if thr:
        h0 = fig.get_figheight()
        top_in, rule_in = 0.292 * h0, y_rule * h0
        need_in = 2 * _fig3_thread_group_in(len(t_modes)) + FIG3_THREAD_GROUP_GAP_IN + 0.12
        extra_in = max(0.0, need_in - (top_in - rule_in))
        grow_bottom(fig, extra_in)
        y_rule = rule_in / fig.get_figheight()
        _fig3_thread_panels(fig, thr, t_modes, t_all, theme, 0.068, 0.975, top_in + extra_in)
    else:
        for rect, letter, what in (([0.068, 0.094, 0.405, 0.190], "e", "speedup"), ([0.565, 0.094, 0.410, 0.190], "f", "peak memory")):
            ax = fig.add_axes(rect)
            ax.set_facecolor(theme["surface"])
            ax.set_xticks([])
            ax.set_yticks([])
            ax.text(0.5, 0.5, "no complete thread series in these data", transform=ax.transAxes, ha="center", va="center",
                    fontsize=8.4, style="italic", color=theme["muted"])
            add_panel(ax, letter, f"Threads \u2192 {what}", theme, y=1.04)

    def _searches(n: int, kind: str = "") -> str:
        return f"{n} {kind}search{'' if n == 1 else 'es'}"

    not_drawn_mode = [r for r in named if r["mode"] not in FIG3_DB_MODES]
    cold_sub = [r for r in subsets if r["cache"] != "warm"]
    cold_bad = [r for r in named if r["mode"] in FIG3_DB_MODES and r["cache"] != "warm" and not both_ok(r)]
    miss = []
    if not_drawn_mode:
        miss.append(f"{_searches(len(not_drawn_mode))} of named databases with {_and_list(sorted({r['mode'] for r in not_drawn_mode}))}")
    if cold_sub:
        miss.append(f"{_searches(len(cold_sub), 'cold-cache ')} of the subsets")
    if cold_bad:
        sts = sorted({fmt_status(r[f'{a}_status']) for r in cold_bad for a in ("ncbi", "losat") if r[f"{a}_status"] != "ok"})
        miss.append(f"{_searches(len(cold_bad), 'cold-cache ')} without a complete result ({'; '.join(sts)})")
    n_not_run = sum(1 for r in ab_rows for a in ("ncbi", "losat") if r[f"{a}_status"] == "not_run")
    if n_not_run:
        miss.append(plural(n_not_run, "value") + " not measured")
    miss_txt = f"Not drawn in a, b: {'; '.join(miss)}." if miss else ""
    # Runs drawn as status markers in a, b (same markers as c, d), by status.
    ab_marks: dict[str, list[str]] = defaultdict(list)
    for r in ab_rows:
        where = f"{r['family_label']} {r['frac_display']} ({r['mode']})" if "frac_display" in r else f"{r['label']} ({r['mode']})"
        for a, name in (("ncbi", "BLAST+"), ("losat", "LOSAT")):
            if r[f"{a}_status"] not in ("ok", "not_run"):
                ab_marks[r[f"{a}_status"]].append(f"{name} {where}")
    marks_txt = ("Runs in a, b without a complete result, marked at their limit (or at the value recorded): " + "; ".join(
        f"{'open triangle' if status_marker(st) == '^' else 'cross'} = {fmt_status(st)} ({', '.join(v)})"
        for st, v in sorted(ab_marks.items())) + ".") if ab_marks else ""
    q_left = q_ser[2:]
    q_miss = f"Not drawn in c, d: {'; '.join(by_ser[q][0]['series_label'] for q in q_left)}." if q_left else ""
    fams_present = sorted({r["family_label"] for r in subsets})
    ur50_note = "" if any(r["family"] == "ur50" for r in subsets) else " There are no subsets of UniRef50 in these data."
    th_src = sorted({r["series_source"] for r in thr})
    for src in th_src:
        if src not in FIG3_SERIES_SOURCE_WORDS:
            sys.exit(f"fig3: no words for thread series_source {src!r}; add it to FIG3_SERIES_SOURCE_WORDS")
    # Every series not preferred (schema: one complete 1-16t series per mode is preferred) is counted here.
    th_by: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in thr_all:
        if r["preferred_series"] != "yes":
            th_by[r["series_id"]].append(r)
    th_parts = []
    inc = [rs for rs in th_by.values() if rs[0]["series_complete"] != "yes"]
    if inc:
        t_seen = {int(r["threads"]) for r in thr_all}
        why = sorted({fmt_status(r[f"{a}_status"]) for rs in inc for r in rs for a in ("ncbi", "losat") if r[f"{a}_status"] != "ok"})
        if not why or any({int(r["threads"]) for r in rs} != t_seen for rs in inc):
            why.append("a thread count not run")
        th_parts.append(f"{len(inc)} incomplete thread series ({', '.join(sorted({rs[0]['mode'] for rs in inc}))}: {', or '.join(why)})")
    dup = [rs for rs in th_by.values() if rs[0]["series_complete"] == "yes"]
    if dup:
        th_parts.append(f"{len(dup)} further complete series of {', '.join(sorted({rs[0]['mode'] for rs in dup}))} (one series per mode is drawn)")
    th_miss = f"Not drawn in e, f: {'; '.join(th_parts)}." if th_parts else ""
    builds_txt = fig3_builds_text([
        ("a, b", [r for r in ab_rows + cold if r.get("anchor") != "yes"], ""),
        ("*", [r for r in ab_rows + cold if r.get("anchor") == "yes"], ""),
        ("c, d", [r for q in q_ser[:2] for r in by_ser[q]], ""),
        ("e, f", thr, ", ".join(w for s in th_src if (w := FIG3_SERIES_SOURCE_WORDS[s])))])
    rounds_txt = fig3_rounds_text(read_tsv(snap / "search_cases.tsv"), ab_rows + cold, [r for q in q_ser[:2] for r in by_ser[q]], thr)
    fit_footer(
        fig,
        [ln for ln in (
            f"{builds_txt}. NCBI BLAST+ {ncbi_v}, {short_hw(meta)}.{rounds_txt}",
            fig3_load_text(thr),
            f"In a, b, lines join only nested subsets of one database ({', '.join(fams_present)}); named databases are separate points joined to "
            f"their BLAST+ value.{ur50_note} BLAST+'s peak memory includes the database files it maps into memory.",
            " ".join(t for t in (marks_txt, miss_txt, q_miss, th_miss) if t)) if ln],
        theme,
        y_rule=y_rule,
    )
    return save_themed(fig, out, "fig3_scaling", dark, theme, dpi=180)


# ---------------------------------------------------------------------------
# Figure 4 (MAN DECISIONS 32): SCOPe40 sensitivity vs speedup (main) + UniRef50 and SILVA 144 vs heuristic tools
# ---------------------------------------------------------------------------
FIG4_MARKER = {"NCBI BLAST+": "s", "LOSAT": "o", "DIAMOND": "^", "MMseqs2": "D", "vsearch": "P"}
# Fig 4 a label spots around a point, (dx, dy) in points, ha, va: right, left, above, below, then the diagonals; then
# leader spots (ring_spots). 9 pt clears the LOSAT ring (4.3 pt and its 2.2-pt edge) by 3.6 pt.
FIG4_SCOP_SPOTS = ((9, 0, "left", "center"), (-9, 0, "right", "center"), (0, 9, "center", "bottom"), (0, -9, "center", "top"),
                   (7, 7, "left", "bottom"), (7, -7, "left", "top"), (-7, 7, "right", "bottom"), (-7, -7, "right", "top"))


def _and_list(words: list[str]) -> str:
    return words[0] if len(words) == 1 else f"{', '.join(words[:-1])} and {words[-1]}"


def runs_by_name(counts: dict[str, list[int]]) -> str:
    """`medians of 3 runs; tblastx: one run`: name -> the numbers of runs behind its drawn values. The words of most
    names come first (ties: of more runs), then every other group with its names."""
    groups: dict[tuple[int, int], list[str]] = defaultdict(list)
    for name, ns in counts.items():
        groups[(min(ns), max(ns))].append(name)
    main = max(groups, key=lambda g: (len(groups[g]), g))
    rest = [f"{_and_list(names)}: {'one run' if g == (1, 1) and len(names) == 1 else runs_words(g)}"
            for g, names in groups.items() if g != main]
    return "; ".join([runs_words(main), *rest])


def _runs_column(rows: list[dict[str, str]], key: str, name: Callable[[dict[str, str]], str]) -> str:
    """runs_by_name of a table's run-count column (`3` or, one number per arm, `3/3/1`); '' for a table without it."""
    counts: dict[str, list[int]] = defaultdict(list)
    for r in rows:
        if r.get(key):
            counts[name(r)] += [int(n) for n in r[key].split("/")]
    return runs_by_name(counts) if counts else ""


def _fig4_scop_panel(ax: plt.Axes, scop: list[dict[str, str]], theme: dict[str, object], tcol: dict[str, str]) -> dict[str, object]:
    base = next(r for r in scop if r["baseline"] == "yes")
    ncbi_by_mode = {r["mode"]: r for r in scop if r["tool"] == "NCBI BLAST+"}
    xy: list[tuple[dict[str, str], float, float]] = []
    for r in scop:
        x = float(r["auc1"])
        if r["tool"] == "LOSAT" and r["same_output_as_ncbi"] == "yes" and r["ncbi_pair_mode"] in ncbi_by_mode:
            x = float(ncbi_by_mode[r["ncbi_pair_mode"]]["auc1"])
        xy.append((r, x, float(r["speedup_vs_blastp"])))
    # Own points of each label (place_labels): its point (and so the arrow from its 10-14 point, which points at it; the
    # faint 10-14 marker is not its own: the label names today's value); a LOSAT setting with the same output as a
    # BLAST+ setting and that BLAST+ setting are one pair, at one AUC1, joined by the dotted line, so both labels own
    # both points.
    own: list[list[tuple[float, float]]] = [[(x, y)] for _r, x, y in xy]
    for i, (r, x, y) in enumerate(xy):
        col = tcol[r["tool"]]
        if r["from_speedup_vs_blastp"]:
            fx, fy = float(r["from_auc1"]), float(r["from_speedup_vs_blastp"])
            ax.scatter([fx], [fy], marker=FIG4_MARKER[r["tool"]], s=16, color=col, alpha=0.40, edgecolors="none", zorder=3)
            ax.annotate("", xy=(x, y), xytext=(fx, fy), zorder=3,
                        arrowprops=dict(arrowstyle="-|>", color=col, lw=0.8, alpha=0.55, ls=(0, (2.5, 2)), shrinkA=3, shrinkB=6, mutation_scale=7))
        if r["tool"] == "LOSAT" and r["ncbi_pair_mode"] in ncbi_by_mode:
            nr = ncbi_by_mode[r["ncbi_pair_mode"]]
            ny = float(nr["speedup_vs_blastp"])
            ax.plot([x, x], [ny, y], ls=":", lw=1.3, color=col, zorder=4)
            own[i].append((x, ny))
            j = next(j for j, (rj, xj, _y) in enumerate(xy) if rj is nr)
            if xy[j][1] == x:
                own[j].append((x, y))
    q_base = base["query_set"]
    items: list[LabelItem] = []
    for (r, x, y), ow in zip(xy, own):
        col = tcol[r["tool"]]
        is_lo = r["tool"] == "LOSAT"
        if is_lo:
            ax.scatter([x], [y], marker="o", s=74, facecolors=theme["surface"], edgecolors=col, linewidths=2.2, zorder=7)
        else:
            ax.scatter([x], [y], marker=FIG4_MARKER[r["tool"]], s=58 if r["tool"] != "MMseqs2" else 50, color=col, edgecolors=theme["surface"], linewidths=0.6, zorder=6)
        prefix = {"NCBI BLAST+": "BLAST+ ", "LOSAT": "LOSAT "}.get(r["tool"], "")
        tag = "" if r["query_set"] == q_base else f"  [{fmt_count(int(r['n_queries']))}]"
        items.append((f"{prefix}{r['setting_label']}  {fmt_fold(y)}{tag}",
                      [((x, y), (float(dx), float(dy)), ha, va, False) for dx, dy, ha, va in FIG4_SCOP_SPOTS] + ring_spots([(x, y)]),
                      dict(fontsize=7.6 if is_lo else 7.0, fontweight="bold" if is_lo else "normal",
                           color=col if r["tool"] != "NCBI BLAST+" else theme["ink2"], zorder=8), ow))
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
    place_labels(ax, items, theme)
    return {"base": base, "q_base": q_base}


def _f4_status(r: dict[str, str]) -> str:
    """Arm status of a Fig 4 b/c row; tables of the 2026-10-14 builder have no status column (every arm finished)."""
    return r.get("status", "ok")


def _f4_kept_note(r: dict[str, str]) -> str:
    """Date of an earlier run a v2.2 heuristic-table row was kept from (`kept_from_<YYYYMMDD>_...` or
    `reused_<YYYYMMDD>_...` in its note), as YYYY-MM-DD; '' otherwise."""
    m = re.search(r"(?:kept_from|reused)_(\d{4})(\d{2})(\d{2})", r.get("note", ""))
    return f"{m.group(1)}-{m.group(2)}-{m.group(3)}" if m else ""


def _silva_pos(r: dict[str, str], metric: str) -> float | None:
    """Fig 4 c position of an arm (wall_s or max_rss_mib): an arm that did not finish sits at its limit, else at its
    recorded value."""
    return limit_or_value(_f4_status(r), r[metric], metric == "max_rss_mib", 1024.0)


def _scop_days_words(scop: list[dict[str, str]]) -> str:
    """Fig 4 a: the days of the runs when LOSAT's and the other programs' differ (`; LOSAT ran on 2026-12-21, the other
    programs on 2026-11-25 and 2026-11-26`); '' when they are the same or the table does not say (no `run_days`)."""
    days: dict[bool, set[str]] = {True: set(), False: set()}
    for r in scop:
        days[r["tool"] == "LOSAT"] |= {d for d in r.get("run_days", "").split(",") if d}
    if not days[True] or not days[False] or days[True] == days[False]:
        return ""
    return f"; LOSAT ran on {_and_list(sorted(days[True]))}, the other programs on {_and_list(sorted(days[False]))}"


def render_fig4(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    scop = read_tsv(snap / "scop_auc1.tsv")
    ur50_all = read_tsv(snap / "vs_heuristics_uniref50.tsv")
    ur50 = [r for r in ur50_all if r["exact_ncbi_parity"] != "baseline_retimed"]
    retimed = [r for r in ur50_all if r["exact_ncbi_parity"] == "baseline_retimed"]
    silva = read_tsv(snap / "vs_heuristics_silva.tsv")
    tcol = {"LOSAT": theme["losat"], "NCBI BLAST+": theme["ncbi"], "DIAMOND": theme["diamond"], "MMseqs2": theme["mmseqs"], "vsearch": theme["vsearch"]}

    base = next(r for r in scop if r["baseline"] == "yes")
    lo_main = next(r for r in scop if r["tool"] == "LOSAT" and r["ncbi_pair_mode"] == base["mode"])
    lo_sp = float(lo_main["speedup_vs_blastp"])
    speed_txt = f"{fmt_fold(lo_sp)} faster" if lo_sp >= 1.0 else f"{fmt_fold(1.0 / lo_sp)} slower"
    if lo_main["same_output_as_ncbi"] == "yes":
        title = (f"LOSAT {lo_main['setting_label']} matches BLAST+ {base['setting_label']}'s output and SCOPe40 sensitivity "
                 f"(AUC1 {float(base['auc1']):.3f}) and runs {speed_txt}")
    else:
        title = (f"LOSAT {lo_main['setting_label']}: SCOPe40 AUC1 {float(lo_main['auc1']):.3f} (BLAST+ {base['setting_label']} "
                 f"{float(base['auc1']):.3f}), {speed_txt}")
    fig = new_fig((14.4, 9.4), theme)
    add_header(
        fig,
        title,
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
    moved_note = (f"faint \u2192 solid: same setting, {fmt_count(int(base['n_queries']))} \u2192 [N] queries"
                  if any(r["from_speedup_vs_blastp"] for r in scop) else "")
    add_panel(ax_a, "a", f"SCOPe40: sensitivity vs speed ({base['threads']} threads)", theme, y=1.018, sub=moved_note)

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

    def _share(r: dict[str, str]) -> float | None:  # peak memory as % of BLAST+ blastp's on the same queries
        v = limit_or_value(_f4_status(r), r["max_rss_gib"], True, 1.0)
        return None if v is None else 100.0 * v / float(nc_base[r["query_set"]]["max_rss_gib"])

    y0, h = 0.475, 0.300
    ax_w = fig.add_axes([0.674, y0, 0.098, h])
    ax_m = fig.add_axes([0.788, y0, 0.100, h])
    ax_r = fig.add_axes([0.904, y0, 0.074, h])
    walls = [v for r in ur50 if (v := limit_or_value(_f4_status(r), r["wall_s"], False, 1.0)) is not None]
    shares = [v for r in ur50 if (v := _share(r)) is not None]
    for ax in (ax_w, ax_m, ax_r):
        ax.set_facecolor(theme["surface"])
        ax.set_ylim(-0.6, n_rows - 0.4)
        for i, yv in enumerate(ys):
            if i % 2 == 1:
                ax.axhspan(yv - 0.5, yv + 0.5, color=theme["band"], zorder=0)
    m_items: list[LabelItem] = []  # LOSAT memory-share labels, placed once the memory axis is final
    for a, yv in zip(arms, ys):
        r0 = first[a]
        col = tcol[r0["tool"]]
        mk = FIG4_MARKER[r0["tool"]]
        for q, filled in ((q_small, False), (q_big, True)):
            r = by.get((q, a))
            if r is None:
                continue
            st = _f4_status(r)
            for ax, v in ((ax_w, limit_or_value(st, r["wall_s"], False, 1.0)), (ax_m, _share(r)),
                          (ax_r, 100.0 * float(r["recall_uncapped"]) if st == "ok" else None)):
                if v is not None:  # an arm that did not finish: a cross at its limit (else its recorded value), no agreement
                    ax.scatter([v], [yv], marker=mk if st == "ok" else "X", s=30 if filled else 26, facecolors=col if filled else theme["surface"],
                               edgecolors=col, linewidths=1.2, zorder=5 if filled else 4)
        rb = by.get((q_big, a))
        if r0["tool"] == "LOSAT" and rb is not None:
            xy = (100.0 * float(rb["max_rss_gib"]) / float(nc_base[q_big]["max_rss_gib"]), yv)
            m_items.append((fmt_mem_share(float(rb["max_rss_gib"]), float(nc_base[q_big]["max_rss_gib"]), compact=True),
                            [(xy, (6.0, 0.0), "left", "center", False), (xy, (-6.0, 0.0), "right", "center", False)] + ring_spots([xy]),
                            dict(fontsize=6.8, fontweight="bold", color=col), [(_share(rb) or xy[0], yv)]))
    lbls = []
    for a in arms:
        r0 = first[a]
        lbl = f"{'BLAST+' if r0['tool'] == 'NCBI BLAST+' else r0['tool']} {r0['mode']}"
        lbls.append(lbl.replace(" (", "\n(", 1) if len(lbl) > 28 else lbl)  # e.g. "MMseqs2 -s 5.7\n(precomputed index)"
    ax_w.set_yticks(ys)
    ax_w.set_yticklabels(lbls, fontsize=6.8, color=theme["ink"], linespacing=1.05)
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
    style_log_x(ax_m, st, [f"{t:,.0f}%" if t >= 1 else f"{t:g}%" for t in st], theme, tick_fs=6.7)
    ax_m.axvline(100.0, color=theme["ref"], lw=1.0, zorder=2)
    ax_m.set_xlim(s_lo, s_hi * 2.2)
    place_labels(ax_m, m_items, theme)  # right of the LOSAT marker, else left (off the 100 % line and other markers)
    rec = [100.0 * float(r["recall_uncapped"]) for r in ur50 if _f4_status(r) == "ok"]
    r_lo = math.floor(min(rec) / 10.0) * 10.0 - 2.0
    ax_r.set_xlim(r_lo, 103.0)
    rt = [v for v in (50, 60, 70, 80, 90, 100) if v >= r_lo]
    for tk in rt:
        ax_r.axvline(tk, color=theme["ref"] if tk == 100 else theme["grid"], lw=1.0 if tk == 100 else 0.6, zorder=1,
                     gid=None if tk == 100 else GRID_GID)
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
        vals_all = [v for r in silva if (v := _silva_pos(r, metric)) is not None]
        labels: list[tuple[int, LabelItem]] = []
        for i, (yv, cid) in enumerate(zip(ys_s, cases)):
            if i % 2 == 1:
                ax.axhspan(yv - 0.5, yv + 0.5, color=theme["band"], zorder=0)
            arms_c = [r["arm"] for r in silva if r["case"] == cid and _silva_pos(r, metric) is not None]
            vals = [_silva_pos(by_sc[(cid, a)], metric) for a in arms_c]
            ax.plot([min(vals), max(vals)], [yv, yv], color=theme["hairline"], lw=1.6, zorder=2)
            for a in arms_c:
                r = by_sc[(cid, a)]
                if _f4_status(r) == "ok":
                    ax.scatter([_silva_pos(r, metric)], [yv], marker=FIG4_MARKER[r["tool"]], s=46 if a == "losat" else 38,
                               color=tcol[r["tool"]], zorder=5 if a == "losat" else 4)
                else:  # not finished: an open cross (surface face, tool-colour edge), as in Fig 3; never a filled tool shape
                    ax.scatter([_silva_pos(r, metric)], [yv], marker="X", s=46, facecolors=theme["surface"],
                               edgecolors=tcol[r["tool"]], linewidths=1.3, zorder=6)
            lo_v, nc_v = float(by_sc[(cid, "losat")][metric]), float(by_sc[(cid, "ncbi")][metric])
            lo_txt = fmt_sec(lo_v) if p_idx == 0 else f"{fmt_mem(lo_v)} ({fmt_mem_share(lo_v, nc_v, compact=True)})"
            # Value labels: LOSAT above its marker, BLAST+ below it, any other tool right of it, else below (the row
            # above is LOSAT's); each falls back to its next spots (place_labels) when one leaves the panel or touches a
            # marker, line or label.
            for v, txt, first, style, own in (
                (lo_v, lo_txt, 0, dict(fontsize=6.7, fontweight="bold", color=theme["losat"]), [(_silva_pos(by_sc[(cid, "losat")], metric), yv)]),
                (nc_v, fmt_sec(nc_v) if p_idx == 0 else fmt_mem(nc_v), 1, dict(fontsize=6.6, color=theme["ink2"]),
                 [(_silva_pos(by_sc[(cid, "ncbi")], metric), yv)]),
            ) + tuple((v, fmt_sec(v) if p_idx == 0 else fmt_mem(v), 2,
                       dict(fontsize=6.6, fontweight="semibold", color=tcol[by_sc[(cid, a)]["tool"]]), [(v, yv)])
                      for a in arms_c if a not in ("losat", "ncbi") for v in (_silva_pos(by_sc[(cid, a)], metric),)):
                # Above / below: centred on the marker, else starting or ending at it.
                side = {"above": [((v, yv + 0.22), (dx, 0.0), ha, "bottom", False) for dx, ha in ((0.0, "center"), (-3.0, "left"), (3.0, "right"))],
                        "below": [((v, yv - 0.24), (dx, 0.0), ha, "top", False) for dx, ha in ((0.0, "center"), (-3.0, "left"), (3.0, "right"))],
                        "right": [((v, yv), (6.0, 0.0), "left", "center", False)], "left": [((v, yv), (-6.0, 0.0), "right", "center", False)]}
                order = (("above", "below", "right", "left"), ("below", "above", "right", "left"), ("right", "below", "left", "above"))[first]
                labels.append((first, (txt, [sp for sd in order for sp in side[sd]] + ring_spots([(v, yv)]), style, own)))
        lo_x, hi_x = min(vals_all) / 2.2, max(vals_all) * 3.2
        dec = [10.0 ** k for k in range(0, 7) if lo_x <= 10.0 ** k <= hi_x] if p_idx == 0 else log_ticks_13(lo_x, hi_x, 4, True)[0]
        style_log_x(ax, dec, [f"{t:,.0f}s" if p_idx == 0 else fmt_tick_13(t, True) for t in dec], theme, tick_fs=6.9)
        ax.set_xlim(lo_x, hi_x)
        place_labels(ax, [it for _first, it in sorted(labels, key=lambda fl: fl[0])], theme)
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
    lo_scop = sorted({r["build"] for r in scop if r["tool"] == "LOSAT"})  # the LOSAT build, as the other figures name it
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

    def _ur_queries(r: dict[str, str]) -> str:
        """A UniRef50 row's query set in words (`100 queries`), never its raw token."""
        return f"{int(re.sub(r'[^0-9]', '', r['query_set'])):,} queries"

    def _ur_name(r: dict[str, str]) -> str:
        return f"{'BLAST+' if r['tool'] == 'NCBI BLAST+' else r['tool']} {r['mode']} on {_ur_queries(r)}"

    retimed_txt = ""
    if retimed:  # a second timing of the BLAST+ blastp baseline arm: a duplicate, counted here
        times = ", ".join(f"{fmt_sec(float(r['wall_s']))} on {_ur_queries(r)}" for r in retimed)
        retimed_txt = f"; not drawn: {len(retimed)} repeat timing{'' if len(retimed) == 1 else 's'} of the BLAST+ blastp baseline ({times})"

    def _sv_name(r: dict[str, str]) -> str:
        return f"{r['tool']} on {r['label']}"

    def _row_notes(rows: list[dict[str, str]], name: Callable[[dict[str, str]], str]) -> str:
        """Arms that did not finish (drawn as a cross at the limit, else at the recorded value) and rows kept from an
        earlier run, by the row's status and note."""
        bad = [f"{name(r)} ({fmt_status(_f4_status(r))})" for r in rows if _f4_status(r) != "ok"]
        kept = [f"{name(r)} ({d})" for r in rows if (d := _f4_kept_note(r))]
        return ((f"; did not finish (cross at the limit, else at the recorded value; no agreement): {', '.join(bad)}" if bad else "")
                + (f"; from an earlier run: {', '.join(kept)}" if kept else ""))

    # Only the BLAST+ rows whose anonymous memory is under half of max RSS (reads1e6 BLAST+ is mostly anonymous).
    mapped = [r for r in silva if r["arm"] == "ncbi" and float(r["rss_anon_mib"]) < 0.5 * float(r["max_rss_mib"])]
    mapped_txt = (" BLAST+'s peak memory is mostly database pages mapped from disk for " + " and ".join(r["label"] for r in mapped)
                  + f" (without them {_mib_range([float(r['rss_anon_mib']) for r in mapped])} of "
                  + f"{_mib_range([float(r['max_rss_mib']) for r in mapped])}).") if mapped else ""
    ur_runs = _runs_column([r for r in ur50 if _f4_status(r) == "ok"], "rounds", _ur_queries)
    sv_runs = _runs_column([r for r in silva if _f4_status(r) == "ok"], "runs", lambda r: r["label"].split(" (")[0])
    ur_runs, sv_runs = (f" ({t})" if t else "" for t in (ur_runs, sv_runs))
    fit_footer(
        fig,
        # one run each: build_snapshot.py build_scop_auc1 takes the round 1 row of every setting
        [f"a  SCOPe40 ({base['threads']} threads; LOSAT {', '.join(lo_scop)}; one run each{_scop_days_words(scop)}): timed on {int(base['n_queries']):,} queries, or on [N] queries where given; "
         f"faint marker + dashed arrow = the same setting on {fmt_count(int(base['n_queries']))} queries. Speedup = BLAST+ blastp's wall time per query \u00f7 the program's.",
         f"b  UniRef50: {ur_builds}{ur_runs}; agreement counted over the queries whose hit list -max_target_seqs does not cut; peak memory is shown as a share of BLAST+ blastp's on the same queries"
         f"{retimed_txt}{_row_notes(ur50, _ur_name)}.",
         f"c  SILVA 144: {sv_builds}{sv_runs}{ov_txt}{_row_notes(silva, _sv_name).replace('; no agreement', '')}.{mapped_txt}{drift}"],
        theme,
        y_rule=0.072,
    )
    return save_themed(fig, out, "fig4_vs_heuristics", dark, theme)


# ---------------------------------------------------------------------------
# Figure 5 (Pattern 5A): WebAssembly 3-Engine Physical-Scale Dumbbells
# ---------------------------------------------------------------------------
# webassembly.tsv ncbi_source (SNAPSHOT_SCHEMA_V22): BLAST+ rounds of Suite G1 itself, or copied by the runner from
# Suite A of the same run (MAN DECISIONS 49; native_ratio_suite_a = G1 / Suite A native LOSAT median).
FIG5_NCBI_SOURCES = ("g1_runs", "suite_a_same_run")


def _threads_words(threads: Iterable[int]) -> str:
    ths = sorted(threads)
    return f"{_and_list([str(t) for t in ths])} thread{'' if ths == [1] else 's'}"


def fig5_ncbi_note(rows: list[dict[str, str]]) -> str:
    """Fig 5 footer, second line of a measured (not wasm_derived) set: where the NCBI BLAST+ times and peak memory
    come from. A snapshot without the ncbi_source column (--wasm-paired) keeps the old sentence. The stated gap is the
    largest |1 / native_ratio_suite_a - 1| (Suite A's median against the one drawn here) within the half unit of the
    ratio's 6 decimals, rounded up to 0.1 %: never below the true gap of a reused pair, and never 0.0 %."""
    if all("ncbi_source" not in r for r in rows):
        return "Native LOSAT, LOSAT in WebAssembly and NCBI BLAST+ ran in turn on the same processor cores."
    gaps: list[float] = []
    own: dict[str, list[int]] = {}
    for r in rows:
        src = r.get("ncbi_source")
        if src not in FIG5_NCBI_SOURCES:
            sys.exit(f"webassembly.tsv {r['case']} {r['threads']}t: ncbi_source {src!r} (expected one of {FIG5_NCBI_SOURCES})")
        if src == "suite_a_same_run":
            try:
                ratio = float(r.get("native_ratio_suite_a") or "")
            except ValueError:
                ratio = math.nan
            if not (math.isfinite(ratio) and ratio > 5e-7):
                sys.exit(f"webassembly.tsv {r['case']} {r['threads']}t: ncbi_source suite_a_same_run needs a positive "
                         f"native_ratio_suite_a, got {r.get('native_ratio_suite_a')!r}")
            gaps += [abs(1.0 / (ratio + d) - 1.0) for d in (-5e-7, 5e-7)]
        elif r.get("ncbi_s"):
            own.setdefault(r["mode_label"], []).append(int(r["threads"]))
    lead = "Native LOSAT and LOSAT in WebAssembly ran in turn on the same processor cores"
    if not gaps:
        return f"{lead}; NCBI BLAST+ was timed for this figure with the same command."
    reused = (f"from the Figure 1 runs of the same command, where native LOSAT's median time is within "
              f"{math.ceil(max(gaps) * 1000.0) / 10.0:.1f}% of its median here.")
    if not own:
        return f"{lead}. NCBI BLAST+'s times and peak memory are {reused}"
    by_threads: dict[tuple[int, ...], list[str]] = defaultdict(list)
    for mode, ths in own.items():
        by_threads[tuple(sorted(ths))].append(mode)
    parts = [f"{_and_list(modes)} at {_threads_words(ths)}" for ths, modes in sorted(by_threads.items())]
    timed = parts[0] if len(parts) == 1 else f"{', '.join(parts[:-1])}, and {parts[-1]}"
    return (f"{lead}. NCBI BLAST+ was timed for this figure for {timed}; for the others, its times and peak memory are "
            f"{reused}")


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
    ncbi_ver = need_meta(meta, "ncbi_version", "fig5")
    if wasm_derived:
        eq_note = f" ({', '.join(r['mode_label'] for r in near_eq16)} ~equal)" if near_eq16 else ""
        fig5_title = (
            f"Inside WebAssembly, LOSAT is estimated faster than native NCBI BLAST+ {ncbi_ver} "
            f"in {len(clear_wins16)} of {len(rows16_m)} modes at 16t{eq_note}"
        )
        sub_extra = f"  \u00b7  Estimated times scaled from build {base_sha} via side-by-side ratio"
    else:
        fig5_title = f"Inside WebAssembly, LOSAT is faster than native NCBI BLAST+ {ncbi_ver} in {n_wins16} of {len(rows16_m)} measured modes at 16 threads"
        reused = any(r.get("ncbi_source") == "suite_a_same_run" for r in rows)
        sub_extra = ("  \u00b7  BLAST+ times: see the note below" if reused else
                     "")
    add_header(
        fig,
        fig5_title,
        f"Native LOSAT, LOSAT in WebAssembly (Node.js) and native NCBI BLAST+ {ncbi_ver}  \u00b7  left = faster / smaller{sub_extra}",
        theme,
        y_title=0.968,
        y_sub=0.932,
    )
    handles = [
        Line2D([0], [0], marker="o", ls="none", ms=6.8, color=theme["losat"], label="LOSAT native"),
        Line2D([0], [0], marker="^", ls="none", ms=7.0, color=theme["wasm"], label="LOSAT WebAssembly (wasm32-wasip1-threads, Node.js)"),
        Line2D([0], [0], marker="D", ls="none", ms=6.0, color=theme["ncbi"], label=f"Native NCBI BLAST+ {ncbi_ver}"),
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

    def _data_xlim(keys: tuple[str, ...], th: int) -> tuple[float, float]:
        """Axis range from the drawn values (every arm of every drawn row), padded x1.6 both sides."""
        vals = [float(r[k]) for r in rows if int(r["threads"]) == th and r["case"] in drawn for k in keys if r[k]]
        return min(vals) / 1.6, max(vals) * 1.6

    drawn = {str(c) for kind, _, c in y_rows if kind == "case"}
    for plot_rect, pct_rect, let, title, th in [
        ([0.162, bot_y, 0.205, h_ax], [0.370, bot_y, 0.052, h_ax], "a", "Wall time, 16 threads", 16),
        ([0.442, bot_y, 0.205, h_ax], [0.650, bot_y, 0.052, h_ax], "b", "Wall time, 1 thread", 1),
    ]:
        xlim = _data_xlim(("native_s", "wasm_s", "ncbi_s"), th)
        ticks = log_ticks_13(*xlim, 6, False)[0]
        tlbls = [fmt_tick_13(t, False) for t in ticks]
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
        ax.set_xlabel("\u2190 Faster   Wall time (s, log)", fontsize=7.7, color=theme["ink2"])
        add_panel(ax, let, title, theme, y=1.024)
        ax_p.text(0.5, ymax - 0.12, "speed vs\nnative", ha="center", va="center", fontsize=7.0, color=theme["muted"])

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
            ax_p.text(0.5, yv, f"{100.0 * nl / wl:.0f}%", ha="center", va="center", fontsize=8.1, fontweight="semibold", color=theme["wasm"])

    ax_c = fig.add_axes([0.728, bot_y, 0.252, h_ax])
    ax_c.set_facecolor(theme["surface"]); ax_c.set_xlim(*_data_xlim(("native_mib", "wasm_mib", "ncbi_mib"), 16)); ax_c.set_ylim(ymin, ymax); ax_c.set_yticks([])
    ri = 0
    for kind, yv, _ in y_rows:
        if kind == "case":
            if ri % 2 == 1:
                ax_c.axhspan(yv - 0.47, yv + 0.47, color=theme["band"], zorder=0)
            ri += 1
    mticks = log_ticks_13(*ax_c.get_xlim(), 6, True)[0]
    style_log_x(ax_c, mticks, [fmt_tick_13(t, True) for t in mticks], theme, tick_fs=7.5)
    ax_c.set_xlabel("\u2190 Smaller   Peak memory (log)", fontsize=7.7, color=theme["ink2"])
    add_panel(ax_c, "c", "Peak memory, 16 threads", theme, y=1.024)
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
        else fig5_ncbi_note(rows)
    )
    runs_txt = _runs_column([r for r in rows if r["case"] in drawn], "runs", lambda r: r["mode_label"])
    # fit_footer wraps each line to the figure width and grows the bottom per extra line; two unwrapped lines fit
    # under y_rule, so a two-line footer is drawn as add_footer drew it
    fit_footer(
        fig,
        [f"LOSAT {wasm_sha} (native & wasm32-wasip1-threads under Node.js) vs native NCBI BLAST+ {need_meta(meta, 'ncbi_version', 'fig5')}, {short_hw(meta)}. "
         f"Speed vs native = native time \u00f7 WebAssembly time (100% = as fast as native)."
         + (f" Values are {runs_txt}." if runs_txt else ""), derived_note],
        theme,
        y_rule=0.064,
    )
    return save_themed(fig, out, "fig5_webassembly", dark, theme)


# ---------------------------------------------------------------------------
# Figure 6 (Pattern 6A): 3-Stage Generational Slopegraph (v0.1.0 -> NCBI BLAST+ -> v0.2.0)
# ---------------------------------------------------------------------------
# generations.tsv mode_label -> (theme colour key, marker), in drawing order.
FIG6_STYLE = {"blastn": ("losat", "o"), "tblastx": ("wasm", "^"), "megablast": ("diamond", "s"), "blastp": ("mmseqs", "D")}
FIG6_THREADS = 16  # Fig 6 draws the generations.tsv rows at this thread count
# Drawn BLAST+ arm of a generations.tsv row: the Tier 1 `-db` arm or the J2 arm (also -db). A -subject arm stops the
# render: with it BLAST+ runs all four modes on one thread (MAN DECISIONS 60).
FIG6_NCBI_ARMS = ("ncbi_db", "j2_ncbi")
# Tier 1 parity_arm: the BLAST+ run whose output v0.1.0's and LOSAT's must equal -> how the footer names it.
FIG6_PARITY_ARMS = {"ncbi_subj": "-subject", "ncbi_db": "-db"}
# Output digest of an arm against parity_arm's (SNAPSHOT_SCHEMA_V22 generations.tsv): only `diff` is a difference;
# `subject_vs_db` = not compared (J2 blastp: BLAST+ ran -db, and its own -db and -subject outputs differ), "" = a digest
# is missing; neither draws a mark.
FIG6_PARITY = ("same_as_ncbi", "diff", "subject_vs_db", "")
# Programs of a LOSAT release: the subcommands of v0.1.0 (its LOSAT/src/cli.rs), ENTRY_NAMES of LOSAT/src/utils/
# entry_names.rs in v0.2.0. A version not listed here gets no count in the subtitle.
FIG6_PROGRAMS = {"0.1.0": 3, "0.2.0": 22}
FIG6_FORMS = ("subject", "db")  # generations.tsv `form`: the -subject or -db command line (footer names it)
# Layout (any data): y limits = data range widened by these factors (log axis); labels at their values, spread apart
# to at least FIG6_LABEL_GAP_PT (a two-line 7.4 pt label is ~18 pt tall).
FIG6_PAD_LO, FIG6_PAD_HI, FIG6_LABEL_GAP_PT = 1.9, 2.15, 19.0


def fig6_rows(snap: Path) -> tuple[list[dict[str, str]], list[str]]:
    """The generations.tsv rows Fig 6 draws (FIG6_THREADS, FIG6_STYLE order) and the problems that stop the render
    before anything is written (main's pre-check): a LOSAT output that differs from BLAST+'s, a mode with no style or
    drawn twice, an unknown parity, compared BLAST+ run or input form, and an unknown or mixed BLAST+ arm (one panel, one
    command-line form)."""
    all_rows = read_tsv(snap / "generations.tsv")
    # A LOSAT output that differs from BLAST+'s stops the render at any thread count, drawn or not (P2).
    bad = [f"{r['mode_label']} {r['threads']} threads: LOSAT output differs from NCBI BLAST+'s (losat_parity diff)"
           for r in all_rows if r["losat_parity"] == "diff"]
    rows = [r for r in all_rows if int(r["threads"]) == FIG6_THREADS]
    bad += [] if rows else [f"no {FIG6_THREADS}-thread rows"]
    for r in rows:
        m = r["mode_label"]
        if m not in FIG6_STYLE:
            bad.append(f"{m}: no colour and marker; add it to FIG6_STYLE")
        for k in ("v010_parity", "losat_parity"):
            if r[k] not in FIG6_PARITY:
                bad.append(f"{m}: unknown {k} {r[k]!r}")
        if r["form"] not in FIG6_FORMS:
            bad.append(f"{m}: unknown form {r['form']!r}")
        if r["ncbi_arm"] == "ncbi_db" and (r["form"] != "subject" or r.get("parity_arm") not in FIG6_PARITY_ARMS):
            bad.append(f"{m}: form {r['form']!r}, parity_arm {r.get('parity_arm')!r}: no footer words")
    labels = [r["mode_label"] for r in rows]
    bad += [f"{m}: {labels.count(m)} rows" for m in sorted(set(labels)) if labels.count(m) > 1]
    arms = sorted({r["ncbi_arm"] for r in rows})
    if len(arms) > 1:
        bad.append(f"mixed BLAST+ arms {', '.join(arms)}")
    bad += [f"unknown BLAST+ arm {a!r}" for a in arms if a not in FIG6_NCBI_ARMS]
    rows.sort(key=lambda r: list(FIG6_STYLE).index(r["mode_label"]) if r["mode_label"] in FIG6_STYLE else len(FIG6_STYLE))
    return rows, bad


def spread_labels(vals: list[float], gap: float, lo: float, hi: float) -> list[float]:
    """Label positions for vals (same order): each at its value, labels closer than gap moved apart as a block centred
    on its values' mean (least total movement), then kept inside [lo + gap/2, hi - gap/2]."""
    order = sorted(range(len(vals)), key=lambda i: vals[i])
    blocks: list[list[int]] = []  # runs of order positions, each laid out gap apart around its mean

    def start(b: list[int]) -> float:
        return sum(vals[order[k]] for k in b) / len(b) - gap * (len(b) - 1) / 2.0

    for k in range(len(order)):
        blocks.append([k])
        while len(blocks) > 1 and start(blocks[-1]) < start(blocks[-2]) + gap * len(blocks[-2]):
            blocks[-2:] = [blocks[-2] + blocks[-1]]
    pos = [start(b) + gap * j for b in blocks for j in range(len(b))]
    pos[0] = max(pos[0], lo + gap / 2.0)
    for k in range(1, len(pos)):
        pos[k] = max(pos[k], pos[k - 1] + gap)
    pos[-1] = min(pos[-1], hi - gap / 2.0)
    for k in range(len(pos) - 2, -1, -1):
        pos[k] = min(pos[k], pos[k + 1] - gap)
    out = [0.0] * len(vals)
    for k, i in enumerate(order):
        out[i] = pos[k]
    return out


def fig6_mem_share(losat_mib: float, v010_mib: float, compact: bool = False) -> str:
    """fmt_mem_share with the fraction to one decimal, as Fig 6 writes its ratios (`1/31.7`; `1/32` in the other figures)."""
    ratio = v010_mib / losat_mib
    return fmt_mem_share(losat_mib, v010_mib, compact).replace(fmt_frac(ratio), fmt_frac(ratio, True))


def render_fig6(snap: Path, out: Path, theme: dict[str, object], dark: bool) -> Path:
    rows, bad = fig6_rows(snap)
    if bad:
        sys.exit("fig6: " + "; ".join(bad))
    meta = read_meta(snap)
    losat_v, ncbi_v = need_meta(meta, "losat_version", "fig6"), need_meta(meta, "ncbi_version", "fig6")
    n = len(rows)
    # An asterisk marks a mode whose v0.1.0 output differs from BLAST+'s (v010_parity), named in the footer.
    # The asterisk marks a v0.1.0 output that differed (footer), so only the v0.1.0 labels carry it.
    v010_lbl = {r["mode_label"]: r["mode_label"] + ("*" if r["v010_parity"] == "diff" else "") for r in rows}

    def num(r: dict[str, str], k: str) -> float:
        return float(r[k])

    max_sp_v = max(num(r, "v010_wall_s") / num(r, "losat_wall_s") for r in rows)
    min_mem_r = min(rows, key=lambda r: num(r, "losat_rss_mib") / num(r, "v010_rss_mib"))
    min_mem = (num(min_mem_r, "losat_rss_mib"), num(min_mem_r, "v010_rss_mib"))
    speed_txt = f"up to {max_sp_v:.1f}\u00d7 faster" if max_sp_v >= 1.0 else f"at least {1.0 / max_sp_v:.1f}\u00d7 slower"
    mem_txt = f"{'down to' if min_mem[0] < min_mem[1] else 'at least'} {fig6_mem_share(*min_mem)} of v0.1.0 memory"
    n_below = sum(1 for r in rows if num(r, "losat_wall_s") < num(r, "ncbi_wall_s") and num(r, "losat_rss_mib") < num(r, "ncbi_rss_mib"))
    below_txt = f"below NCBI BLAST+ in all {n} modes" if n_below == n else f"below NCBI BLAST+ in time and memory in {n_below} of {n} modes"
    more_txt = f"expands from {FIG6_PROGRAMS['0.1.0']} to {FIG6_PROGRAMS[losat_v]} programs and " if losat_v in FIG6_PROGRAMS else ""
    fig = new_fig((12.6, 6.2), theme)
    add_header(
        fig,
        f"LOSAT v0.1.0 \u2192 v{losat_v}: {speed_txt} and {mem_txt}, {below_txt}",
        f"All {n} search modes present in v0.1.0 ({FIG6_THREADS} threads) alongside NCBI BLAST+ {ncbi_v}  \u00b7  v{losat_v} also {more_txt}adds -db support",
        theme,
        y_title=0.964,
        y_sub=0.918,
    )

    for rect, let, title, k0, kn, kl, ylab, fmt_fn, is_mem in (
        ([0.078, 0.160, 0.392, 0.655], "a", f"Wall time, {FIG6_THREADS} threads (log s)", "v010_wall_s", "ncbi_wall_s", "losat_wall_s",
         "\u2190 Faster   Wall time (s)", fmt_sec, False),
        ([0.556, 0.160, 0.406, 0.655], "b", f"Peak memory, {FIG6_THREADS} threads (log)", "v010_rss_mib", "ncbi_rss_mib", "losat_rss_mib",
         "\u2190 Smaller   Peak memory", fmt_mem, True),
    ):
        ax = fig.add_axes(rect)
        ax.set_facecolor(theme["surface"])
        xs = [0.0, 1.0, 2.0]
        for x in xs:
            ax.axvline(x, color=theme["grid"], lw=1.1, zorder=1, gid=GRID_GID)
        ax.axvspan(1.65, 2.65, color=theme["zone"], alpha=0.52, zorder=0)
        vals = [num(r, k) for r in rows for k in (k0, kn, kl)]
        y_lo, y_hi = min(vals) / FIG6_PAD_LO, max(vals) * FIG6_PAD_HI
        gap = FIG6_LABEL_GAP_PT * math.log10(y_hi / y_lo) / (rect[3] * fig.get_figheight() * 72.0)  # in decades
        lim = (math.log10(y_lo), math.log10(y_hi))
        pos_l = spread_labels([math.log10(num(r, k0)) for r in rows], gap, *lim)
        pos_r = spread_labels([math.log10(num(r, kl)) for r in rows], gap, *lim)
        for r, yp_l, yp_r in zip(rows, pos_l, pos_r):
            ck, mk = FIG6_STYLE[r["mode_label"]]
            col = theme[ck]
            y0, yn, yl = num(r, k0), num(r, kn), num(r, kl)
            ax.plot(xs, [y0, yn, yl], color=col, lw=2.3, alpha=0.90, zorder=3)
            ax.scatter(xs, [y0, yn, yl], marker=mk, s=[48, 42, 62], color=col, edgecolors=theme["surface"], linewidths=0.8, zorder=5)
            ax.text(-0.07, 10.0 ** yp_l, f"{v010_lbl[r['mode_label']]}\n{fmt_fn(y0)}", ha="right", va="center", fontsize=7.4, fontweight="semibold", color=col)
            ratio_lbl = fig6_mem_share(yl, y0, compact=True) if is_mem else fmt_fold(y0 / yl, True)
            # The leader ends at its label's left middle (relpos), not at the text centre: every anchor is at x = 2.0 and
            # every label starts at x = 2.14, so each leader stays left of every label, whatever spread_labels moves.
            ax.annotate(
                f"{r['mode_label']}: {fmt_fn(yl)} ({ratio_lbl})",
                xy=(2.0, yl), xytext=(2.14, 10.0 ** yp_r), ha="left", va="center",
                fontsize=7.4, fontweight="bold", color=col,
                arrowprops=dict(arrowstyle="-", color=col, alpha=0.45, lw=0.8, shrinkA=2, shrinkB=4, relpos=(0.0, 0.5)),
            )

        ax.set_yscale("log"); ax.set_xlim(-0.62, 3.05); ax.set_ylim(y_lo, y_hi)
        ax.set_xticks(xs)
        # Tier 1 arms: BLAST+ ran another input form than the two LOSAT versions, so each column names its own.
        lo_form, nc_form = (" (-subject)", " (-db)") if rows[0]["ncbi_arm"] == "ncbi_db" else ("", "")
        ax.set_xticklabels([f"LOSAT\nv0.1.0{lo_form}", f"NCBI BLAST+\n{ncbi_v}{nc_form}", f"LOSAT\nv{losat_v}{lo_form}"], fontsize=8.3, fontweight="bold", color=theme["ink"])
        yticks, yminor = log_ticks_13(y_lo, y_hi, 7, is_mem)
        ax.set_yticks(yticks)
        ax.set_yticks(yminor, minor=True)
        ax.set_yticklabels([fmt_tick_13(t, is_mem) for t in yticks], fontsize=7.5, color=theme["ink2"])
        hide_minor_y(ax)
        for sp in ("top", "right", "bottom"):
            ax.spines[sp].set_visible(False)
        ax.spines["left"].set_color(theme["hairline"])
        ax.tick_params(axis="x", length=0, pad=6)
        ax.set_ylabel(ylab, fontsize=8.0, color=theme["ink2"])
        add_panel(ax, let, title, theme, y=1.035)

    # Footer: the input form of each tool (Tier 1) and every output comparison, from the rows' columns.
    form_lines, same_txt = [], f"matches NCBI BLAST+ {ncbi_v} form for form"
    if rows[0]["ncbi_arm"] == "ncbi_db":
        by_ref = {a: [r["mode_label"] for r in rows if r["parity_arm"] == a] for a in FIG6_PARITY_ARMS}
        same_txt = f"gives the same output as NCBI BLAST+ {ncbi_v}"
        form_lines.append("Both LOSAT versions searched the subject as FASTA (-subject). BLAST+ searched the same subject as a "
                          "database (-db), because with -subject it runs on one thread only; the time to build the "
                          "database is not counted.")
        cmp_txt = ", and ".join(f"its {FIG6_PARITY_ARMS[a]} output for {_and_list(ms)}" for a, ms in by_ref.items() if ms)
        form_lines.append(f"LOSAT outputs were compared with BLAST+'s: with {cmp_txt}"
                          + (", because with -subject BLAST+ translates the subject with genetic code 1 whatever -db_gencode says."
                             if by_ref["ncbi_db"] else "."))
    runs_txt = _runs_column(rows, "runs", lambda r: r["mode_label"])
    v_diff = sorted(r["mode_label"] for r in rows if r["v010_parity"] == "diff")
    v_unk = sorted(r["mode_label"] for r in rows if r["v010_parity"] == "")
    l_unk = sorted(r["mode_label"] for r in rows if r["losat_parity"] == "")
    notes = []
    if v_diff:
        notes.append(f"*v0.1.0 outputs for {_and_list(v_diff)} differed from NCBI BLAST+")
    if v_unk:
        notes.append(f"v0.1.0 outputs for {_and_list(v_unk)} were not compared with NCBI BLAST+")
    if l_unk:
        notes.append(f"v{losat_v} outputs for {_and_list(l_unk)} were not compared with NCBI BLAST+")
    if len(l_unk) < n:
        notes.append(f"v{losat_v} {same_txt}" + (" in the other modes" if l_unk else ""))
    fit_footer(
        fig,
        [f"LOSAT v0.1.0 release binary vs LOSAT {short_sha(meta.get('losat_commit', ''))} (v{losat_v}) and NCBI BLAST+ {ncbi_v}, {short_hw(meta)}, {FIG6_THREADS} threads."
         + (f" Values are {runs_txt}." if runs_txt else ""),
         *form_lines,
         f"{'; '.join(notes)}."],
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
    "subject_one_thread": "BLAST+ runs -subject on one thread",
    "suite_excluded": "runs of the thread series in Fig 3 e, f",
    "v20_inputs_changed": "v2.0 rows whose inputs changed later",
    "arm_not_ok": NO_RESULT_WORDS,
    "not_closest_to_16t": "other thread counts of a plotted case",
    "same_experiment": "same search as another point",
}
FIG7_DB_SIZE_KEYS = (1e6, 1e8, 1e10)  # dot-area legend keys, bytes


def _dist_note_words(note: str) -> str:
    """Words for a search_cases.tsv dist_note (`same_experiment_as_<case>` counts as one reason); unknown notes stop."""
    key = "same_experiment" if note.startswith("same_experiment_as_") else note
    if key not in DIST_NOTE_WORDS:
        sys.exit(f"fig7: no words for dist_note {note!r}; add it to DIST_NOTE_WORDS")
    return DIST_NOTE_WORDS[key]


def _db_dot_area(db_bytes: float) -> float:
    """Scatter area (pt^2) for a DB size: the diameter grows 1.6 pt per decade from 3.6 pt at 100 kB."""
    return (3.6 + 1.6 * max(0.0, math.log10(max(db_bytes, 1e5)) - 5.0)) ** 2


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
    named = read_tsv(snap / "named_dbs.tsv")
    meta = read_meta(snap)
    ncbi_v = need_meta(meta, "ncbi_version", "fig7")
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

    sw = [r for r in sweep if both_ok(r)]
    unit_in, top_in, mid_in, c_in = 0.33, 1.72, 1.02, 1.55
    builds = sorted({r["build"] for r in plot})
    thr = sorted({int(r["threads"]) for r in plot})
    thr_txt = f"{thr[0]} threads" if len(thr) == 1 else f"{thr[0]}-{thr[-1]} threads"
    t_ref = max(thr, key=lambda t: (sum(1 for r in plot if int(r["threads"]) == t), t))  # the plotted thread count
    excl: dict[str, int] = defaultdict(int)
    for r in rows:
        if r["dist_eligible"] != "yes":
            excl[_dist_note_words(r["dist_note"])] += 1
    no_rep = []
    for m in modes:
        if not any(r["suite_a_rep"] == "yes" for r in by_mode[m]):
            reps = [r for r in rows if r["mode"] == m and r["suite_a_rep"] == "yes" and r["cache"] == "warm"]
            if reps:
                rep = min(reps, key=lambda r: (abs(int(r["threads"]) - t_ref), int(r["threads"])))
                no_rep.append(f"{m} ({_arm_failure_words(rep) or _dist_note_words(rep['dist_note'])})")
            else:
                no_rep.append(f"{m} (not measured)")
    caches = ", ".join(sorted({r["cache"] for r in plot}))
    mts = ", ".join(sorted({r["mt_mode"] for r in plot}))
    foot_lines = [
        f"One point per search ({len(plot)}): {thr_txt}, {caches} cache, -mt_mode {mts}. LOSAT {', '.join(builds)} vs NCBI BLAST+ {ncbi_v}, {short_hw(meta)}; {runs_words(int(r[k]) for r in plot for k in ('losat_rounds', 'ncbi_rounds'))}.",
        "Speedup = BLAST+ \u00f7 LOSAT wall time. Memory = LOSAT's peak memory as a share of BLAST+'s, which includes the database pages it maps into memory. "
        "Colour = query length class; dot area = DB size on disk; diamond = the mode's search in Fig 1.",
        f"Not plotted: {plural(sum(excl.values()), 'measurement')} ("
        + "; ".join(f"{k}: {n}" for k, n in sorted(excl.items(), key=lambda kv: (-kv[1], kv[0]))) + ")."
        + (f" No point for the Fig 1 search: {'; '.join(no_rep)}." if no_rep else "")
        + (f" Left out of c: {plural(len(sweep) - len(sw), 'run')} ({NO_RESULT_WORDS})." if len(sweep) > len(sw) else ""),
    ]
    foot_txt = "\n".join(textwrap.fill(line, width=272) for line in foot_lines)
    n_foot = foot_txt.count("\n") + 1
    foot_in = 0.20 + 0.131 * n_foot
    strip_in = unit_in * (y_lo - y_hi)
    fig_h = top_in + strip_in + mid_in + c_in + 0.55 + foot_in
    fig = new_fig((13.4, fig_h), theme)
    add_header(
        fig,
        f"Speedup and memory share per mode over {len(plot)} searches ({sum(1 for m in modes if by_mode[m])} modes)",
        f"Each dot is one search, LOSAT vs NCBI BLAST+ {ncbi_v}  \u00b7  colour = query length class  \u00b7  "
        "dot area = DB size  \u00b7  diamond = the mode's search in Fig 1",
        theme,
        y_title=1 - 0.28 / fig_h,
        y_sub=1 - 0.58 / fig_h,
    )
    present = {r["query_len_class"] or "other" for r in plot}
    classes = [c for c in QLEN_ORDER if c in present] + sorted(present - set(QLEN_ORDER))
    handles = [Line2D([0], [0], marker="o", ls="none", ms=5.6, markerfacecolor=qcol.get(c, qcol["other"]), markeredgecolor="none", label=c)
               for c in classes]
    handles.append(Line2D([0], [0], marker="D", ls="none", ms=6.0, markerfacecolor=theme["surface"], markeredgecolor=theme["ink"],
                          markeredgewidth=1.2, label="search of Fig 1"))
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
    mp_ticks = [t for t in (0.1, 1, 5, 25, 100, 300) if mp_lo <= t <= mp_hi]
    style_log_x(ax_s, sp_ticks, [f"{t:,g}\u00d7" for t in sp_ticks], theme, tick_fs=7.4, skip_one=True)
    style_log_x(ax_m, mp_ticks, ["100%\n(BLAST+)" if t == 100 else f"{t:g}%" if t > 100 else f"{t:g}%\n(1/{100 / t:,g})" for t in mp_ticks], theme, tick_fs=7.4)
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
    ax_m.set_xlabel("\u2190 Smaller   LOSAT's peak memory as % of BLAST+'s (log)", fontsize=7.8, color=theme["ink2"], labelpad=4)

    c_bottom = s_bottom - (mid_in + c_in) / fig_h
    ax_c = fig.add_axes([0.115, c_bottom, 0.700, c_in / fig_h])
    ax_c.set_facecolor(theme["surface"])
    series: dict[str, list[tuple[int, float]]] = {}
    for r in sw:
        series.setdefault(r["mode"], []).append((int(r["identity_pct"]), float(r["speedup"])))
    # One ink colour: the colours of a, b mean query length classes. The modes differ in line style and marker.
    looks = (("-", "o"), ("--", "s"), (":", "^"), ("-.", "D"), ((0, (7, 1.5)), "v"))
    ax_c.axhline(1.0, color=theme["ref"], linewidth=0.9, linestyle="--", zorder=1)
    for i, (m, pts) in enumerate(series.items()):
        pts.sort()
        ls, mk = looks[i % len(looks)]
        ax_c.plot([p[0] for p in pts], [p[1] for p in pts], ls=ls, marker=mk, linewidth=1.5, markersize=4.8, color=theme["ink"], label=m, zorder=3)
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
    def _db_label(db: str) -> str:  # named_dbs.tsv label without its "(mode)" / "(cold)" suffix
        labels = [re.sub(r"\s*\([^)]*\)$", "", r["label"]) for r in named if r["db_name"] == db]
        if not labels:
            sys.exit(f"fig7: identity_sweep.tsv DB {db} has no label in named_dbs.tsv")
        return min(labels, key=len)

    db_txt = ", ".join(sorted({_db_label(r["db_name"]) for r in sw}))
    thr_c = ", ".join(sorted({r["threads"] for r in sw}, key=int))
    ax_c.set_xlabel(f"Identity of the simulated reads to the target ({q_txt} reads per point vs {db_txt}, {thr_c} threads)",
                    fontsize=7.8, color=theme["ink2"], labelpad=4)
    mem_sw = [float(r["mem_share_pct"]) for r in sw]
    sub_c = f"LOSAT memory over the sweep: {fmt_mem_share(min(mem_sw), 100.0)} to {fmt_mem_share(max(mem_sw), 100.0)} of BLAST+" if mem_sw else ""
    add_panel(ax_c, "c", "Speedup across read identity (nucleotide modes)", theme, y=1.06, sub=sub_c)
    leg = ax_c.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=7.6, handlelength=3.4)
    for t in leg.get_texts():
        t.set_color(theme["ink"])

    add_footer(fig, foot_txt, theme, y_rule=foot_in / fig_h)
    return save_themed(fig, out, "fig7_distribution", dark, theme)


# What each figure reads from the snapshot (files, metadata.json keys); main() checks every selected figure's inputs
# before it writes anything.
FIG_INPUTS = {
    "fig1": ("standard_workloads.tsv", "utilities.tsv"),
    "fig2": ("whole_tool.tsv",),
    "fig3": ("db_subsets.tsv", "named_dbs.tsv", "query_volume.tsv", "thread_scaling.tsv", "search_cases.tsv"),
    "fig4": ("scop_auc1.tsv", "vs_heuristics_uniref50.tsv", "vs_heuristics_silva.tsv"),
    "fig5": ("webassembly.tsv",),
    "fig6": ("generations.tsv",),
    "fig7": ("search_cases.tsv", "identity_sweep.tsv", "named_dbs.tsv"),
}
FIG_META_KEYS = {
    "fig1": ("losat_version", "ncbi_version", "rpsbproc_version"),
    "fig2": ("ncbi_version",),
    "fig3": ("ncbi_version",),
    "fig4": (),
    "fig5": ("ncbi_version",),
    "fig6": ("losat_version", "ncbi_version"),
    "fig7": ("ncbi_version",),
}


FIG_PRECHECKS: dict[str, Callable[[Path], list[str]]] = {"fig6": lambda snap: fig6_rows(snap)[1]}


def missing_inputs(snap: Path, targets: list[str]) -> dict[str, list[str]]:
    meta = read_meta(snap)
    out: dict[str, list[str]] = {}
    for k in targets:
        miss = [f for f in FIG_INPUTS[k] if not (snap / f).is_file()]
        miss += [f"metadata.json {key}" for key in FIG_META_KEYS[k] if not str(meta.get(key, "")).strip()]
        if miss:
            out[k] = miss
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--snapshot", type=Path, default=Path(__file__).resolve().parent.parent / "snapshot")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent.parent / "figures")
    ap.add_argument("--only", choices=["fig1", "fig2", "fig3", "fig4", "fig5", "fig6", "fig7"], default=None)
    ap.add_argument("--manual-images", default=str(Path(__file__).resolve().parents[3] / "docs/manual/src/images"),
                    help="also copy every PNG here (the user manual's copy); '' to skip")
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
    renderers = {
        "fig1": render_fig1,
        "fig2": render_fig2,
        "fig3": render_fig3,
        "fig4": render_fig4,
        "fig5": render_fig5,
        "fig6": render_fig6,
        "fig7": render_fig7,
    }
    for k in targets:
        for dark, theme in ((False, LIGHT), (True, DARK)):
            p = renderers[k](args.snapshot, args.out, theme, dark)
            if mirror:
                shutil.copyfile(p, mirror / p.name)
            print(p.name, sha256_file(p)[:16])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
