#!/usr/bin/env python3
"""
Step 6. Figures.

  F1  Panel overview, as a table-figure (10 TFs, fold family, PDB, counts).
  F2  Confidence vs construct class, one facet per TF. The flatness figure.
  F3  P1 vs construct class, identical layout to F2 for direct contrast.
  F4  Discrimination by metric: AUROC against the non-site controls.
  F5  Cognate vs its dinucleotide shuffles, paired, per TF. The headline.
  F6  Within-ladder gradient for the three PWM TFs.
  F7  Fis case study: shape-readout positions against base-readout positions.

Design choices follow the project's data-visualisation rules:
  * Construct class is encoded by POSITION (a facet's x axis), not by hue, so
    the six classes never need six colors competing in one panel.
  * Where two series do share a panel they use categorical slots 1 and 2,
    which pass the all-pairs colorblind and normal-vision separation checks,
    and both are directly labelled as well as legended.
  * AUROC is polarity around 0.5, so it gets a two-pole diverging treatment
    with a neutral reference line, never a rainbow.
  * Grid and axes are recessive; all text uses text inks rather than series
    color; no panel has two y scales.

Inputs: the tables written by scripts 01, 03, 02_actifptm, 05 (and 04/07 when
the multi-seed folds have landed).
Outputs: results/figures/*.png and *.pdf
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import matplotlib.patheffects as pe

sys.path.insert(0, str(Path(__file__).resolve().parent))
import statlite as st

ROOT = Path(__file__).resolve().parent.parent
T = ROOT / "results" / "tables"
FIG = ROOT / "results" / "figures"
PANEL = ROOT / "data" / "panel" / "panel_in.csv"

# validated categorical slots 1-3 (all-pairs safe) + text inks
C1, C2, C3 = "#257de0", "#f47230", "#00b894"
CNEG = "#ec4647"
INK, INK2, GRID = "#191919", "#666666", "#d8d8d8"

# F4 is sequential (magnitude), F13 is diverging (direction). Keeping those
# two encodings distinct is what stops the pair being read as the same chart.
def SEQ_BLUE(t):
    """Single-hue ramp, light to dark, for magnitude. t in [0, 1]."""
    t = max(0.0, min(1.0, t))
    a = (0.82, 0.89, 0.98)          # light blue
    b = (0.08, 0.31, 0.63)          # dark blue
    return tuple(a[i] + (b[i] - a[i]) * t for i in range(3))


NEUTRAL_BAND = 0.10     # |rho| below this is drawn neutral, not blue or red

CLASS_ORDER = ["crystal", "cognate", "graded", "scrambled", "random",
               "swapped", "dinuc_shuffled"]
CLASS_LABEL = {"crystal": "crystal", "cognate": "cognate", "graded": "graded",
               "scrambled": "scram", "random": "GC-rand", "swapped": "swap",
               "dinuc_shuffled": "dinuc"}
SITE = {"cognate", "graded", "crystal"}
NONSITE = {"scrambled", "random", "swapped", "dinuc_shuffled"}


def read(path):
    if not Path(path).exists():
        return []
    with open(path) as fh:
        return list(csv.DictReader(
            (l for l in fh if not l.startswith("#")),
            delimiter="\t" if str(path).endswith(".tsv") else ","))


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def style(ax, ylab=None, xlab=None, title=None):
    ax.set_facecolor("white")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID)
        ax.spines[s].set_linewidth(0.8)
    ax.tick_params(colors=INK2, labelsize=8, length=3, width=0.8)
    ax.grid(axis="y", color=GRID, linewidth=0.6, alpha=0.7)
    ax.set_axisbelow(True)
    if ylab:
        ax.set_ylabel(ylab, color=INK, fontsize=9)
    if xlab:
        ax.set_xlabel(xlab, color=INK, fontsize=9)
    if title:
        ax.set_title(title, color=INK, fontsize=10, loc="left")


def save(fig, name):
    FIG.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", dpi=200, bbox_inches="tight",
                    facecolor="white")
    plt.close(fig)
    print(f"  {name}.png / .pdf")


# --------------------------------------------------------------- F1
def f1_panel():
    panel = read(PANEL)
    summ = read(T / "af3_summary.csv")
    nfold = defaultdict(set)
    for r in summ:
        if r.get("is_replicate") == "yes":
            continue
        nfold[r["tf"]].add((r["af3_dir"],))
    alias = {"Zif268_EGR1": "Zif268_EGR1", "CAP_CRP": "CAP_CRP"}
    rows = []
    for p in panel:
        tf = alias.get(p["tf"], p["tf"])
        rows.append([p["tf"], p["pdb"], p["fold_family"], p["organism"],
                     p["crystal_dna_bp"], p["jaspar_id"] or "none",
                     str(len(nfold.get(tf, ())))])
    head = ["TF", "PDB", "fold family", "organism", "DNA bp", "JASPAR", "folds"]
    fig, ax = plt.subplots(figsize=(10.5, 0.42 * (len(rows) + 2)))
    ax.axis("off")
    tbl = ax.table(cellText=rows, colLabels=head, cellLoc="left", loc="upper left")
    tbl.auto_set_font_size(False)
    tbl.set_fontsize(8.5)
    tbl.scale(1, 1.45)
    for (r, c), cell in tbl.get_celld().items():
        cell.set_edgecolor(GRID)
        cell.set_linewidth(0.6)
        if r == 0:
            cell.set_text_props(color=INK, fontweight="bold")
            cell.set_facecolor("#f4f4f4")
        else:
            cell.set_text_props(color=INK)
    ax.set_title("F1  Panel: 10 TF-DNA complexes, all with a solved structure",
                 color=INK, fontsize=10, loc="left", pad=14)
    save(fig, "F1_panel_overview")


# ------------------------------------------------- F2 / F3 shared facet plot
def facet_by_class(col, source, title, ylab, name, note=None):
    rows = [r for r in read(T / source) if r.get("is_replicate") != "yes"]
    per = defaultdict(lambda: defaultdict(list))
    for r in rows:
        v = fnum(r.get(col))
        if v is None:
            continue
        per[r["tf"]][r.get("construct_class", "")].append(v)
    tfs = sorted(per)
    if not tfs:
        return
    ncol = 5
    nrow = (len(tfs) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.5 * ncol, 2.5 * nrow),
                             sharey=True)
    axes = axes.ravel() if hasattr(axes, "ravel") else [axes]
    for ax in axes[len(tfs):]:
        ax.axis("off")
    for ax, tf in zip(axes, tfs):
        classes = [c for c in CLASS_ORDER if per[tf].get(c)]
        for i, c in enumerate(classes):
            vals = per[tf][c]
            # single hue: identity comes from the x position, not from color
            colr = C1 if c in SITE else C2
            ax.scatter([i] * len(vals), vals, s=14, color=colr, alpha=0.55,
                       linewidths=0, zorder=3)
            m = st.mean(vals)
            ax.plot([i - 0.3, i + 0.3], [m, m], color=colr, linewidth=2,
                    solid_capstyle="round", zorder=4)
        ax.set_xticks(range(len(classes)))
        ax.set_xticklabels([CLASS_LABEL.get(c, c) for c in classes],
                           rotation=45, ha="right", fontsize=7.5)
        style(ax, title=tf)
    axes[0].set_ylabel(ylab, color=INK, fontsize=9)
    handles = [Line2D([], [], color=C1, lw=2, label="site (cognate / graded)"),
               Line2D([], [], color=C2, lw=2, label="non-site control")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
               fontsize=8.5, labelcolor=INK, bbox_to_anchor=(0.5, -0.02))
    fig.suptitle(title, color=INK, fontsize=11, x=0.01, ha="left")
    if note:
        fig.text(0.01, -0.055, note, color=INK2, fontsize=8, ha="left")
    fig.tight_layout(rect=(0, 0.02, 1, 0.97))
    save(fig, name)


# --------------------------------------------------------------- F4
def f4_auroc():
    """Test 1 as MAGNITUDE: how strongly does each metric discriminate.

    Deliberately drawn differently from F13, which plots a signed quantity.
    Here every value is a magnitude on one scale, so the encoding is a single
    hue running light to dark, horizontal bars, with chance as the baseline.
    F13 is vertical and diverging. Same data family, different question, so
    the two should not be confusable at a glance.
    """
    ev = read(T / "evaluation.tsv")
    vals = [(r["metric"], fnum(r["stat"]), r["note"]) for r in ev
            if r["test"] == "1_auroc_pooled"]
    vals = [(m, v, n) for m, v, n in vals if v is not None]
    if not vals:
        return
    vals.sort(key=lambda x: x[1])
    lo, hi = 0.5, max(v for _, v, _ in vals)
    fig, ax = plt.subplots(figsize=(7.8, 0.44 * len(vals) + 1.6))
    for i, (m, v, _) in enumerate(vals):
        # sequential: one hue, light at chance to dark at the strongest
        frac = 0.0 if hi <= lo else (v - lo) / (hi - lo)
        ax.barh(i, v - 0.5, left=0.5, height=0.56,
                color=SEQ_BLUE(0.18 + 0.82 * frac), linewidth=0)
        ax.text(v + 0.006, i, f"{v:.2f}", va="center", ha="left",
                fontsize=8.5, color=INK)
    ax.axvline(0.5, color=INK2, linewidth=1.2, zorder=5)
    ax.text(0.5, len(vals) - 0.3, " chance", fontsize=8, color=INK2,
            va="center", ha="left")
    ax.set_yticks(range(len(vals)))
    ax.set_yticklabels([m for m, _, _ in vals], fontsize=9, color=INK)
    ax.set_xlim(0.5, 1.0)
    style(ax, xlab="AUROC, site vs non-site")
    ax.grid(axis="x", color=GRID, linewidth=0.6, alpha=0.7)
    ax.grid(axis="y", visible=False)
    ax.set_title("F4  How strongly does each metric separate a site from a "
                 "matched non-site?\nmean of per-TF AUROC; darker is stronger, "
                 "bars start at chance",
                 color=INK, fontsize=10, loc="left")
    save(fig, "F4_auroc_by_metric")


# --------------------------------------------------------------- F5
def f5_dinuc_paired():
    rows = [r for r in read(T / "metric_per_construct.csv")]
    if not rows:
        return
    pairs = [("iptm_protein_dna", "interface ipTM"),
             ("p1_major_edge_frac", "P1 base-edge fraction")]
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 4.2))
    for ax, (col, lab) in zip(axes, pairs):
        tfs = []
        for tf in sorted({r["tf"] for r in rows}):
            cog = [fnum(r[col]) for r in rows if r["tf"] == tf
                   and r["construct_class"] == "crystal" and fnum(r.get(col)) is not None]
            sh = [fnum(r[col]) for r in rows if r["tf"] == tf
                  and r["construct_class"] == "dinuc_shuffled"
                  and fnum(r.get(col)) is not None]
            if cog and sh:
                tfs.append((tf, st.mean(cog), st.mean(sh)))
        for tf, c, s in tfs:
            ax.plot([0, 1], [c, s], color=GRID, linewidth=1.2, zorder=2)
            ax.scatter([0], [c], s=36, color=C1, zorder=3, linewidths=0)
            ax.scatter([1], [s], s=36, color=C2, zorder=3, linewidths=0)
        # Direct labels, nudged apart so no two overlap. Without this the
        # close-packed TFs (CAP_CRP/Put3, LexA/Gcn4) print on top of each other.
        lo = min(min(c, s) for _, c, s in tfs)
        hi = max(max(c, s) for _, c, s in tfs)
        gap = (hi - lo) * 0.045
        placed = []
        for tf, c, _ in sorted(tfs, key=lambda t: t[1]):
            y = c if not placed else max(c, placed[-1] + gap)
            placed.append(y)
            ax.plot([-0.05, -0.02], [y, c], color=GRID, linewidth=0.6, zorder=1)
            ax.text(-0.07, y, tf, ha="right", va="center", fontsize=7.5, color=INK2)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["cognate", "dinucleotide\nshuffled"], fontsize=8.5)
        ax.set_xlim(-0.55, 1.25)
        style(ax, ylab=lab)
        ax.grid(axis="x", visible=False)
    handles = [Line2D([], [], marker="o", color=C1, lw=0, label="cognate crystal site"),
               Line2D([], [], marker="o", color=C2, lw=0, label="dinucleotide shuffle")]
    fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False,
               fontsize=8.5, labelcolor=INK, bbox_to_anchor=(0.5, -0.03))
    fig.suptitle("F5  The strictest negative control: base AND dinucleotide "
                 "composition held fixed", color=INK, fontsize=11, x=0.01, ha="left")
    fig.text(0.01, -0.08, "Confidence separates site from non-site in 9 of 10 TFs; "
             "P1 does not. Each point is the mean over 5 models (3 shuffles per TF).",
             color=INK2, fontsize=8, ha="left")
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    save(fig, "F5_dinuc_shuffle_paired")


# --------------------------------------------------------------- F6
def f6_ladder():
    rows = read(T / "metric_per_construct.csv")
    pwm = [tf for tf in sorted({r["tf"] for r in rows})
           if any(fnum(r["delta_vs_wt"]) is not None for r in rows
                  if r["tf"] == tf and r["construct_class"] in ("cognate", "graded"))]
    if not pwm:
        return
    cols = [("iptm_protein_dna", "interface ipTM", C1),
            ("actifptm", "P2 actifpTM", C3),
            ("p1_major_edge_frac", "P1 base-edge frac", C2)]
    fig, axes = plt.subplots(len(cols), len(pwm),
                             figsize=(2.7 * len(pwm), 2.4 * len(cols)))
    for j, tf in enumerate(pwm):
        for i, (col, lab, colr) in enumerate(cols):
            ax = axes[i][j] if len(cols) > 1 else axes[j]
            xs, ys = [], []
            for r in rows:
                if r["tf"] != tf or r["construct_class"] not in ("cognate", "graded"):
                    continue
                q, v = fnum(r["delta_vs_wt"]), fnum(r.get(col))
                if q is None or v is None:
                    continue
                xs.append(-q)
                ys.append(v)
            if not xs:
                ax.axis("off")
                continue
            ax.scatter(xs, ys, s=26, color=colr, alpha=0.75, linewidths=0, zorder=3)
            rho = st.spearman(xs, ys)
            if rho is not None:
                ax.text(0.97, 0.93, f"rho {-rho:+.2f}", transform=ax.transAxes,
                        ha="right", va="top", fontsize=8, color=INK2)
            style(ax, ylab=(lab if j == 0 else None),
                  xlab=("PWM log-odds penalty" if i == len(cols) - 1 else None),
                  title=(tf if i == 0 else None))
    fig.suptitle("F6  Inside the graded ladder: no metric tracks site quality\n"
                 "x is the PWM penalty (further right = worse site); "
                 "rho is signed so positive means the metric falls as the site worsens",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    save(fig, "F6_ladder_gradient")


# --------------------------------------------------------------- F7
def f7_fis():
    rows = [r for r in read(T / "contacts.csv")
            if r["tf"] == "Fis" and r.get("is_replicate") != "yes"]
    if not rows:
        return
    per = defaultdict(lambda: defaultdict(list))
    cls = {}
    for r in rows:
        for col in ("p1_major_edge_frac", "minor_width_min", "arg_minor_inserted",
                    "iptm_protein_dna"):
            v = fnum(r.get(col))
            if v is not None:
                per[r["label"]][col].append(v)
        cls[r["label"]] = (r.get("readout_class") or "", r.get("construct_class") or "")
    labels = sorted(per, key=lambda l: (cls[l][0] != "shape", l))
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    for ax, (col, lab) in zip(axes, [("p1_major_edge_frac", "P1 base-edge fraction"),
                                     ("minor_width_min", "narrowest minor groove (A)")]):
        for i, l in enumerate(labels):
            vals = per[l].get(col, [])
            if not vals:
                continue
            readout = cls[l][0]
            colr = C2 if readout == "shape" else (C1 if readout == "base" else INK2)
            ax.scatter([i] * len(vals), vals, s=16, color=colr, alpha=0.6,
                       linewidths=0, zorder=3)
            ax.plot([i - 0.3, i + 0.3], [st.mean(vals)] * 2, color=colr,
                    linewidth=2, solid_capstyle="round", zorder=4)
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels, rotation=60, ha="right", fontsize=7)
        style(ax, ylab=lab)
        ax.grid(axis="x", visible=False)
    handles = [Line2D([], [], color=C1, lw=2, label="base-readout positions"),
               Line2D([], [], color=C2, lw=2, label="shape-readout positions"),
               Line2D([], [], color=INK2, lw=2, label="control / unclassified")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
               fontsize=8.5, labelcolor=INK, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle("F7  Fis, the indirect-readout case: shape positions vs base positions",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.text(0.01, -0.12, "H5 predicts P1 moves for the base double (G1T+C15A) and "
             "stays flat for the shape double (T3G+A7C).\nAF3 builds no Arg "
             "minor-groove insertion in any Fis model, so that half of H5 is "
             "untestable on these folds.", color=INK2, fontsize=8, ha="left")
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    save(fig, "F7_fis_case_study")


def main():
    print("writing figures to results/figures/")
    f1_panel()
    facet_by_class(
        "iptm_protein_dna", "af3_summary.csv",
        "F2  AF3 interface confidence by construct class, per TF",
        "interface ipTM", "F2_confidence_by_class",
        note="Each point is one of 5 models. Horizontal bar is the mean. "
             "Confidence drops for non-site controls but is flat across the "
             "graded ladder.")
    facet_by_class(
        "p1_major_edge_frac", "contacts.csv",
        "F3  P1 base-edge contact fraction by construct class, per TF "
        "(same layout as F2)",
        "P1 = major-groove base-edge H-bonds / all contacts", "F3_p1_by_class",
        note="P1 does not separate the classes, and for several TFs the "
             "non-site controls score higher.")
    f4_auroc()
    f5_dinuc_paired()
    f8_roc()
    f9_before_after()
    f10_scorecard()
    f6_ladder()
    f7_fis()
    f16_operating_point()
    f13_gradient_bars()
    f14_p6_ladder()
    f15_metric_arc()
    f11_seed_variance()
    f12_strand_floor()
    print("done")




# ============================================================ added figures
# Series palette for multi-line panels: validated categorical slots 1-5.
# Four of the five sit below 3:1 contrast on white, so the relief rule
# applies and every curve carries a visible direct label, not color alone.
SERIES = [C1, C2, C3, "#f2a600", "#ee7fac"]

# (display name, table, column, higher_is_better) for the metrics F16 can
# draw a distribution for. Mirrors the METRICS list in scripts/05_evaluate.py.
METRICS_FOR_F16 = [
    ("ipTM", "af3_summary.csv", "iptm", True),
    ("ipTM_iface", "af3_summary.csv", "iptm_protein_dna", True),
    ("PAE_min_iface", "af3_summary.csv", "pae_min_protein_dna", False),
    ("P1_base_edge", "contacts.csv", "p1_major_edge_frac", True),
    ("P2_actifpTM", "actifptm.csv", "actifptm", True),
    ("P2_PAE_iface", "actifptm.csv", "pae_iface_best", False),
    ("ipSAE_15", "actifptm.csv", "ipsae_15", True),
    ("P5_determinacy", "determinacy.csv", "p5_residue_base", True),
    ("P6_core_vs_flank", "core_vs_flank.csv", "p6_contrast", True),
]


def _roc(pos, neg):
    """ROC points from two score lists, higher = more positive. Ties handled
    by walking the sorted union of thresholds."""
    pts = [(0.0, 0.0)]
    for t in sorted(set(pos + neg), reverse=True):
        tp = sum(1 for x in pos if x >= t) / len(pos)
        fp = sum(1 for x in neg if x >= t) / len(neg)
        pts.append((fp, tp))
    pts.append((1.0, 1.0))
    return [p[0] for p in pts], [p[1] for p in pts]


def _within_tf_percentile(rows, col, hib):
    """Each construct's score as a percentile within its own TF.

    ipTM is not comparable across proteins of different size, so curves may
    not be pooled on raw values. Ranking within TF first keeps every
    comparison inside a TF while still giving one curve per metric.
    """
    out = []
    for tf in sorted({r["tf"] for r in rows}):
        sub = [r for r in rows if r["tf"] == tf and fnum(r.get(col)) is not None]
        if len(sub) < 3:
            continue
        vals = [fnum(r[col]) * (1 if hib else -1) for r in sub]
        ranks = st.rankdata(vals)
        for r, k in zip(sub, ranks):
            out.append((r, (k - 1) / (len(sub) - 1)))
    return out


def f8_roc():
    rows = read(T / "metric_per_construct.csv")
    ev = {r["metric"]: fnum(r["stat"]) for r in read(T / "evaluation.tsv")
          if r["test"] == "1_auroc_pooled"}
    show = [("PAE_min_iface", "pae_min_protein_dna", False),
            ("ipSAE_15", "ipsae_15", True),
            ("P2_actifpTM", "actifptm", True),
            ("ipTM", "iptm", True),
            ("P1_base_edge", "p1_major_edge_frac", True)]
    show = [s for s in show if s[1] in (rows[0].keys() if rows else ())]
    if not show:
        return
    fig, ax = plt.subplots(figsize=(6.6, 6.0))
    ax.plot([0, 1], [0, 1], color=GRID, linewidth=1.1, linestyle=(0, (4, 3)),
            zorder=1)
    ax.text(0.88, 0.845, "chance", fontsize=8, color=INK2, rotation=45,
            ha="left", va="top")
    for i, (name, col, hib) in enumerate(show):
        pct = _within_tf_percentile(rows, col, hib)
        pos = [p for r, p in pct if r["construct_class"] in SITE]
        neg = [p for r, p in pct if r["construct_class"] in NONSITE]
        if not pos or not neg:
            continue
        fpr, tpr = _roc(pos, neg)
        colr = SERIES[i % len(SERIES)]
        ax.plot(fpr, tpr, color=colr, linewidth=2, solid_capstyle="round",
                zorder=3)
        # Direct label on each curve, required by the relief rule. Anchored at
        # a different fraction along each curve so five labels cannot collide,
        # with a leader dot and a white halo so they stay readable over a line.
        a = ev.get(name)
        frac = [0.26, 0.40, 0.55, 0.70, 0.86][i % 5]
        k = max(1, min(len(fpr) - 1, int(len(fpr) * frac)))
        dx, dy = (10, -14) if i % 2 == 0 else (10, 10)
        ax.scatter([fpr[k]], [tpr[k]], s=18, color=colr, zorder=4,
                   edgecolors="white", linewidths=1.2)
        ax.annotate(f"{name}  {a:.2f}" if a else name,
                    xy=(fpr[k], tpr[k]), xytext=(dx, dy),
                    textcoords="offset points", fontsize=8.5, color=INK,
                    zorder=6,
                    path_effects=[pe.withStroke(linewidth=3, foreground="white")],
                    arrowprops=dict(arrowstyle="-", color=colr, linewidth=0.8,
                                    shrinkA=0, shrinkB=2))
    ax.axvline(0.05, color=INK2, linewidth=0.9, linestyle=(0, (2, 2)), zorder=2)
    ax.text(0.062, 0.03, "5% false positives\n(Test 5 operating point)",
            fontsize=7.5, color=INK2)
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(-0.02, 1.02)
    style(ax, xlab="false positive rate", ylab="true positive rate")
    ax.grid(color=GRID, linewidth=0.6, alpha=0.7)
    ax.set_title("F8  ROC: separating a real site from a matched non-site\n"
                 "scores ranked within TF before pooling, since ipTM is not "
                 "comparable across proteins", color=INK, fontsize=10, loc="left")
    save(fig, "F8_roc_curves")


def f9_before_after():
    """Two before/after panels: templates on vs off, and server vs replica."""
    te = read(T / "template_effect.tsv")
    met = read(T / "replica_metrics_full.tsv")
    man = read(ROOT / "data" / "jobs" / "replica" / "manifest.tsv")
    if not te or not met or not man:
        return
    name_to = {r["name"]: r for r in man}
    per = defaultdict(lambda: defaultdict(list))
    for r in met:
        for m in ("iptm", "p1_major_edge_frac"):
            v = fnum(r.get(m))
            if v is not None:
                per[r["job"]][m].append(v)
    jm = {j: {m: st.mean(v) for m, v in d.items()} for j, d in per.items()}
    pairs = defaultdict(dict)
    for n, r in name_to.items():
        if n in jm:
            pairs[r["construct"]][r["arm"]] = n

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4))
    # panel 1: templates on vs off
    ax = axes[0]
    ds = []
    for c, v in sorted(pairs.items()):
        if "arm_b" not in v or "arm_c" not in v:
            continue
        b, a = jm[v["arm_b"]].get("iptm"), jm[v["arm_c"]].get("iptm")
        if b is None or a is None:
            continue
        ds.append((a, b))
    for i, (a, b) in enumerate(sorted(ds)):
        ax.plot([a, b], [i, i], color=GRID, linewidth=1.0, zorder=2)
        ax.scatter([a], [i], s=12, color=C2, zorder=3, linewidths=0)
        ax.scatter([b], [i], s=12, color=C1, zorder=3, linewidths=0)
    ax.set_yticks([])
    style(ax, xlab="ipTM", ylab=f"{len(ds)} constructs, sorted")
    ax.grid(axis="y", visible=False)
    med = st.median([b - a for a, b in ds])
    ax.set_title(f"templates ON vs OFF\nmedian shift {med:+.4f} ipTM",
                 color=INK, fontsize=9.5, loc="left")
    handles = [Line2D([], [], marker="o", lw=0, color=C1, label="templates on (arm B)"),
               Line2D([], [], marker="o", lw=0, color=C2, label="templates off (arm C)")]
    ax.legend(handles=handles, frameon=False, fontsize=8, labelcolor=INK,
              loc="lower right")

    # panel 2: server vs local replica, identity line
    ax = axes[1]
    srv = defaultdict(list)
    for r in read(T / "af3_summary.csv"):
        if r.get("is_replicate") == "yes":
            continue
        v = fnum(r.get("iptm"))
        if v is not None:
            srv[r["job_name"]].append(v)
    xs, ys = [], []
    for c, v in pairs.items():
        if "arm_b" not in v or c not in srv:
            continue
        s, b = st.mean(srv[c]), jm[v["arm_b"]].get("iptm")
        if s is None or b is None:
            continue
        xs.append(s)
        ys.append(b)
    lo, hi = min(xs + ys) - 0.03, max(xs + ys) + 0.03
    ax.plot([lo, hi], [lo, hi], color=GRID, linewidth=1.1, zorder=1)
    ax.scatter(xs, ys, s=22, color=C1, alpha=0.75, linewidths=0, zorder=3)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    style(ax, xlab="AlphaFold Server ipTM", ylab="local replica ipTM")
    mad = st.mean([abs(a - b) for a, b in zip(xs, ys)])
    ax.set_title(f"server vs local replica\nn={len(xs)}, mean |difference| {mad:.4f}",
                 color=INK, fontsize=9.5, loc="left")
    fig.suptitle("F9  Two controls on the pipeline itself", color=INK,
                 fontsize=11, x=0.01, ha="left")
    fig.text(0.01, -0.03, "Left: disabling template search moves nothing, so the "
             "retrieved same-family complexes are not what the confidence is "
             "reading.\nRight: the local replica reproduces the server, so a "
             "metric that fails here fails in the metric, not the "
             "implementation.", color=INK2, fontsize=8, ha="left")
    fig.tight_layout(rect=(0, 0.02, 1, 0.94))
    save(fig, "F9_before_after_controls")


def f10_scorecard():
    """Every metric against every test, in one grid."""
    ev = read(T / "evaluation.tsv")
    if not ev:
        return
    g = lambda t: {r["metric"]: fnum(r["stat"]) for r in ev if r["test"] == t}
    auroc = g("1_auroc_pooled")
    grad = g("2_gradient_logodds_pooled")
    gradn = g("3_graded_decay_nmut_pooled")
    recall = g("5_operating_point")
    dinuc = {r["metric"]: r["note"] for r in ev if r["test"] == "4_dinuc_shuffle"}
    dinuc_n = {m: fnum(n.split("cognate better in ")[1].split("/")[0])
               for m, n in dinuc.items() if "cognate better in " in n}
    metrics = sorted(auroc, key=lambda m: -auroc[m])
    cols = [("Test 1\nAUROC", auroc, 0.5, 1.0, "seq"),
            ("Test 4\ncognate wins /10", dinuc_n, 5.0, 10.0, "seq"),
            ("Test 2\nrho vs log-odds", grad, -0.6, 0.6, "div"),
            ("Test 3\nrho vs n mutations", gradn, -0.6, 0.6, "div"),
            ("Test 5\nrecall at 5% FPR", recall, 0.0, 0.35, "seq")]
    fig, ax = plt.subplots(figsize=(9.6, 0.42 * len(metrics) + 2.4))
    ax.set_xlim(0, len(cols))
    ax.set_ylim(0, len(metrics) + 1.15)   # headroom so the title clears the headers
    ax.axis("off")
    for j, (title, data, lo, hi, kind) in enumerate(cols):
        ax.text(j + 0.5, len(metrics) + 0.25, title, ha="center", va="bottom",
                fontsize=8.5, color=INK2)
        for i, m in enumerate(metrics):
            y = len(metrics) - 1 - i
            v = data.get(m)
            if v is None:
                continue
            frac = max(0.0, min(1.0, (v - lo) / (hi - lo)))
            if kind == "seq":                      # one hue, light to dark
                rgb, alpha = C1, 0.10 + 0.72 * frac
            else:                                  # two poles, neutral middle
                rgb = C1 if v >= 0 else CNEG
                alpha = 0.10 + 0.72 * min(1.0, abs(v) / max(abs(lo), abs(hi)))
            ax.add_patch(plt.Rectangle((j + 0.04, y + 0.08), 0.92, 0.84,
                                       facecolor=rgb, alpha=alpha, linewidth=0))
            txt = (f"{v:.0f}/10" if "cognate" in title
                   else (f"{v*100:.0f}%" if "recall" in title else f"{v:+.2f}"
                         if "rho" in title else f"{v:.3f}"))
            ax.text(j + 0.5, y + 0.5, txt, ha="center", va="center",
                    fontsize=8.5, color=INK)
    for i, m in enumerate(metrics):
        ax.text(-0.08, len(metrics) - 1 - i + 0.5, m, ha="right", va="center",
                fontsize=9, color=INK)
    ax.text(-0.08, len(metrics) + 0.95,
            "F10  Every metric against every test", fontsize=11, color=INK,
            ha="left", va="bottom", fontweight="bold")
    ax.text(-0.08, len(metrics) + 0.62,
            "shading is within column; blue is the direction the hypothesis "
            "wants, red is against it", fontsize=8.5, color=INK2,
            ha="left", va="bottom")
    fig.text(0.01, -0.02, "Tests 1 and 4 ask whether a metric tells a site from "
             "a non-site. Tests 2 and 3 ask whether it ranks sites by quality. "
             "Every metric passes the first pair and fails the second.",
             color=INK2, fontsize=8, ha="left")
    save(fig, "F10_scorecard")


def f11_seed_variance():
    """P3. Two questions in one figure: is the seed a real source of variation,
    and if so does the spread discriminate a site from a non-site?"""
    sv = read(T / "seed_variance.csv")
    if not sv:
        return
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 4.4))

    # Panel A: observed seed spread against what pure sampler noise predicts.
    ax = axes[0]
    xs, ys = [], []
    for r in sv:
        if r["metric"] != "iptm":
            continue
        b, w = fnum(r["sd_between_seeds"]), fnum(r.get("sd_within_seed"))
        k = fnum(r["n_samples"]) and fnum(r["n_seeds"])
        if b is None or w is None or not k:
            continue
        per_seed = fnum(r["n_samples"]) / fnum(r["n_seeds"])
        xs.append(w / (per_seed ** 0.5))
        ys.append(b)
    if xs:
        hi = max(xs + ys) * 1.1
        ax.plot([0, hi], [0, hi], color=GRID, linewidth=1.1, zorder=1)
        ax.scatter(xs, ys, s=24, color=C1, alpha=0.75, linewidths=0, zorder=3)
        ax.set_xlim(0, hi)
        ax.set_ylim(0, hi)
        ax.text(hi * 0.97, hi * 0.90, "above this line,\nthe seed adds spread",
                fontsize=7.5, color=INK2, ha="right")
    style(ax, xlab="expected from sampler noise alone (sd within / sqrt k)",
          ylab="observed spread of per-seed means")
    ax.set_title("is the seed a real source of variation?", color=INK,
                 fontsize=9.5, loc="left")

    # Panel B: seed spread by construct class.
    ax = axes[1]
    groups = [("site", SITE, C1), ("non-site", NONSITE, C2)]
    for gi, (lab, members, colr) in enumerate(groups):
        vals = [fnum(r["sd_between_seeds"]) for r in sv
                if r["metric"] == "iptm" and r["construct_class"] in members
                and fnum(r["sd_between_seeds"]) is not None]
        if not vals:
            continue
        ax.scatter([gi] * len(vals), vals, s=20, color=colr, alpha=0.55,
                   linewidths=0, zorder=3)
        ax.plot([gi - 0.25, gi + 0.25], [st.mean(vals)] * 2, color=colr,
                linewidth=2, solid_capstyle="round", zorder=4)
        ax.text(gi, -0.02, f"n={len(vals)}", transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=7.5, color=INK2)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([g[0] for g in groups], fontsize=9)
    ax.set_xlim(-0.6, len(groups) - 0.4)
    style(ax, ylab="seed-to-seed sd of ipTM")
    ax.grid(axis="x", visible=False)
    ax.set_title("does instability mark a non-site?", color=INK, fontsize=9.5,
                 loc="left")
    fig.suptitle("F11  P3, seed variance", color=INK, fontsize=11, x=0.01,
                 ha="left")
    fig.text(0.01, -0.04, "P3 predicted that a sequence the protein cannot bind "
             "is less determinate, so its prediction should move more from seed "
             "to seed.\nThe server cannot test this: it is deterministic and its "
             "5 models are one seed. These are local folds at 4 extra seeds.",
             color=INK2, fontsize=8, ha="left")
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    save(fig, "F11_seed_variance")


def f12_strand_floor():
    """The nuisance floor against the signal it has to clear."""
    so = read(T / "strand_order.tsv")
    if not so:
        return
    rows = [r for r in so if r["kind"] == "ladder_vs_floor"]
    if not rows:
        return
    tfs = [r["tf"] for r in rows]
    spread = [fnum(r["unswapped"]) or 0.0 for r in rows]
    floor = [fnum(r["swapped"]) or 0.0 for r in rows]
    order = sorted(range(len(tfs)), key=lambda i: -spread[i])
    fig, ax = plt.subplots(figsize=(8.2, 0.52 * len(tfs) + 2.2))
    for y, i in enumerate(order):
        ax.barh(y + 0.18, spread[i], height=0.32, color=C1, linewidth=0)
        ax.barh(y - 0.18, floor[i], height=0.32, color=C2, linewidth=0)
        if floor[i] and spread[i] <= floor[i]:
            ax.text(max(spread[i], floor[i]) * 1.04, y,
                    "ladder below the floor", va="center", fontsize=8,
                    color=CNEG)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([tfs[i] for i in order], fontsize=9, color=INK)
    style(ax, xlab="interface ipTM")
    ax.grid(axis="x", color=GRID, linewidth=0.6, alpha=0.7)
    ax.grid(axis="y", visible=False)
    handles = [Line2D([], [], color=C1, lw=6, label="full graded ladder spread"),
               Line2D([], [], color=C2, lw=6,
                      label="strand-order floor (mean |difference|)")]
    ax.legend(handles=handles, frameon=False, fontsize=8.5, labelcolor=INK,
              loc="lower right")
    ax.set_title("F12  The signal against the nuisance floor\n"
                 "a ladder shorter than its floor cannot be read, whatever the "
                 "metric", color=INK, fontsize=10, loc="left")
    fig.text(0.01, -0.03, "The floor is what a duplex scores differently when "
             "the two strands are simply listed in the opposite order, at the "
             "same seed.", color=INK2, fontsize=8, ha="left")
    save(fig, "F12_strand_order_floor")


def f13_gradient_bars():
    """The ladder test as DIRECTION: does the metric rise or fall with site
    quality.

    Drawn as upright columns about a zero baseline with a diverging palette
    and a neutral band, so it cannot be mistaken for F4's magnitude ranking.
    Sign is the whole point here, and a column crossing a baseline reads as
    sign far better than a bar growing from an axis.
    """
    ev = read(T / "evaluation.tsv")
    vals = [(r["metric"], fnum(r["stat"])) for r in ev
            if r["test"] == "2_gradient_logodds_pooled"]
    vals = [(m, v) for m, v in vals if v is not None]
    if not vals:
        return
    vals.sort(key=lambda x: -x[1])
    fig, ax = plt.subplots(figsize=(0.72 * len(vals) + 2.6, 5.4))
    for i, (m, v) in enumerate(vals):
        if abs(v) < NEUTRAL_BAND:
            colr = "#9aa0a6"                       # neutral midpoint
        else:
            colr = C1 if v > 0 else CNEG
        ax.bar(i, v, width=0.62, color=colr, linewidth=0, zorder=3)
        ax.text(i, v + (0.035 if v >= 0 else -0.035), f"{v:+.2f}",
                ha="center", va="bottom" if v >= 0 else "top",
                fontsize=8.5, color=INK)
    ax.axhline(0, color=INK, linewidth=1.3, zorder=5)
    ax.axhspan(-NEUTRAL_BAND, NEUTRAL_BAND, color="#9aa0a6", alpha=0.10,
               zorder=1)
    ax.set_xticks(range(len(vals)))
    ax.set_xticklabels([m for m, _ in vals], rotation=40, ha="right",
                       fontsize=8.5, color=INK)
    ax.set_xlim(-0.7, len(vals) - 0.3)
    ax.set_ylim(-0.78, 1.0)
    style(ax, ylab="Spearman rho vs PWM log-odds (Fisher-z mean)")
    ax.grid(axis="y", color=GRID, linewidth=0.6, alpha=0.7)
    ax.grid(axis="x", visible=False)
    ax.text(len(vals) - 0.4, 0.90, "metric FALLS as the site worsens\n"
            "(the direction the hypothesis needs)", fontsize=8, color=C1,
            ha="right", va="top")
    ax.text(len(vals) - 0.4, -0.70, "metric RISES as the site worsens",
            fontsize=8, color=CNEG, ha="right", va="bottom")
    ax.set_title("F13  Which direction does each metric move across the "
                 "graded ladder?\nshaded band is where the gradient is "
                 "indistinguishable from flat",
                 color=INK, fontsize=10, loc="left")
    save(fig, "F13_ladder_gradient_by_metric")


def f14_p6_ladder():
    """P6 against site quality, per TF, with the metrics it replaces."""
    rows = read(T / "metric_per_construct.csv")
    if not rows or "p6_contrast" not in rows[0]:
        return
    tfs = [tf for tf in sorted({r["tf"] for r in rows})
           if any(fnum(r["delta_vs_wt"]) is not None for r in rows
                  if r["tf"] == tf and r["construct_class"] in ("cognate", "graded"))]
    series = [("p6_contrast", "P6 core vs flank", C1),
              ("iptm_protein_dna", "interface ipTM", C2),
              ("p1_major_edge_frac", "P1 base edge", C3)]
    fig, axes = plt.subplots(len(series), len(tfs),
                             figsize=(2.8 * len(tfs), 2.4 * len(series)))
    for j, tf in enumerate(tfs):
        for i, (col, lab, colr) in enumerate(series):
            ax = axes[i][j]
            xs, ys = [], []
            for r in rows:
                if r["tf"] != tf or r["construct_class"] not in ("cognate", "graded"):
                    continue
                q, v = fnum(r["delta_vs_wt"]), fnum(r.get(col))
                if q is None or v is None:
                    continue
                xs.append(-q)
                ys.append(v)
            if not xs:
                ax.axis("off")
                continue
            ax.scatter(xs, ys, s=30, color=colr, alpha=0.8, linewidths=0, zorder=3)
            # least-squares guide line, to show direction not to fit a model
            n = len(xs)
            mx, my = sum(xs) / n, sum(ys) / n
            den = sum((x - mx) ** 2 for x in xs)
            if den > 0:
                b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den
                lo, hi = min(xs), max(xs)
                ax.plot([lo, hi], [my + b * (lo - mx), my + b * (hi - mx)],
                        color=colr, linewidth=1.2, alpha=0.5, zorder=2)
            rho = st.spearman(xs, ys)
            if rho is not None:
                ax.text(0.96, 0.94, f"rho {-rho:+.2f}", transform=ax.transAxes,
                        ha="right", va="top", fontsize=8.5, color=INK)
            style(ax, ylab=(lab if j == 0 else None),
                  xlab=("PWM penalty, worse ->" if i == len(series) - 1 else None),
                  title=(tf if i == 0 else None))
    fig.suptitle("F14  P6 against the two metrics it was built to replace\n"
                 "same constructs, same x axis: only the top row has a slope",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    save(fig, "F14_p6_ladder")


def f15_metric_arc():
    """P1 -> P5 -> P6 on the two things that matter, side by side."""
    ev = read(T / "evaluation.tsv")
    auroc = {r["metric"]: fnum(r["stat"]) for r in ev if r["test"] == "1_auroc_pooled"}
    grad = {r["metric"]: fnum(r["stat"]) for r in ev
            if r["test"] == "2_gradient_logodds_pooled"}
    arc = [("P1\nbase-edge count", "P1_base_edge", C2),
           ("ipTM\nAF3's own", "ipTM", INK2),
           ("P5\ndeterminacy", "P5_determinacy", C3),
           ("P6\ncore vs flank", "P6_core_vs_flank", C1)]
    arc = [a for a in arc if a[1] in auroc]
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.2))
    for ax, data, lab, ref, lo, hi in (
            (axes[0], auroc, "AUROC, site vs non-site", 0.5, 0.35, 1.0),
            (axes[1], grad, "ladder gradient (Fisher-z rho)", 0.0, -0.75, 0.95)):
        xs = range(len(arc))
        ys = [data.get(k) for _, k, _ in arc]
        ax.plot(list(xs), ys, color=GRID, linewidth=1.4, zorder=2)
        for i, ((name, key, colr), y) in enumerate(zip(arc, ys)):
            ax.scatter([i], [y], s=90, color=colr, zorder=3, linewidths=0)
            ax.text(i, y + (hi - lo) * 0.045, f"{y:+.2f}" if ref == 0 else f"{y:.2f}",
                    ha="center", fontsize=8.5, color=INK)
        ax.axhline(ref, color=INK2, linewidth=1.0, linestyle=(0, (3, 3)), zorder=1)
        ax.set_xticks(list(xs))
        ax.set_xticklabels([a[0] for a in arc], fontsize=8.5)
        ax.set_xlim(-0.5, len(arc) - 0.5)
        ax.set_ylim(lo, hi)
        style(ax, ylab=lab)
        ax.grid(axis="x", visible=False)
    fig.suptitle("F15  The method-development arc", color=INK, fontsize=11,
                 x=0.01, ha="left")
    fig.text(0.01, -0.04, "P1 was fixed before any fold was run. P5 and P6 were "
             "designed afterwards, from the diagnosis of why P1 failed, so their "
             "values are exploratory\nrather than confirmatory and are reported "
             "as such.", color=INK2, fontsize=8, ha="left")
    fig.tight_layout(rect=(0, 0.02, 1, 0.95))
    save(fig, "F15_method_arc")


def f16_operating_point():
    """Test 5. Why a high AUROC still makes a poor classifier here.

    Left: how many real sites each metric recovers at a 5% false-positive
    rate, with its AUROC printed alongside so the gap between the two is the
    thing you read.
    Right: the distributions behind the best metric, with the threshold drawn
    on, which is where the gap comes from.
    """
    ev = read(T / "evaluation.tsv")
    rows = read(T / "metric_per_construct.csv")
    auroc = {r["metric"]: fnum(r["stat"]) for r in ev if r["test"] == "1_auroc_pooled"}
    rec = [(r["metric"], fnum(r["stat"])) for r in ev
           if r["test"] == "5_operating_point"]
    rec = [(m, v) for m, v in rec if v is not None]
    if not rec or not rows:
        return
    rec.sort(key=lambda x: x[1])

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 0.40 * len(rec) + 2.6),
                             gridspec_kw={"width_ratios": [1.25, 1]})

    ax = axes[0]
    for i, (m, v) in enumerate(rec):
        colr = C1 if v > 0.05 else CNEG
        ax.barh(i, v * 100, height=0.54, color=colr, linewidth=0)
        a = auroc.get(m)
        ax.text(v * 100 + 0.8, i, f"{v*100:.1f}%"
                + (f"    (AUROC {a:.2f})" if a else ""),
                va="center", fontsize=8.5, color=INK)
    ax.set_yticks(range(len(rec)))
    ax.set_yticklabels([m for m, _ in rec], fontsize=9, color=INK)
    ax.set_xlim(0, 58)
    style(ax, xlab="real sites recovered at 5% false positives (%)")
    ax.grid(axis="x", color=GRID, linewidth=0.6, alpha=0.7)
    ax.grid(axis="y", visible=False)
    ax.set_title("almost none of the ranking power survives a threshold",
                 color=INK, fontsize=9.5, loc="left")

    # right: the distributions behind the best metric
    best = max(rec, key=lambda x: x[1])[0]
    col = {name: c for name, _, c, _ in METRICS_FOR_F16}.get(best)
    hib = {name: h for name, _, _, h in METRICS_FOR_F16}.get(best, True)
    ax = axes[1]
    if col and col in rows[0]:
        sgn = 1 if hib else -1
        pos = sorted(sgn * fnum(r[col]) for r in rows
                     if r["construct_class"] in SITE and fnum(r.get(col)) is not None)
        neg = sorted(sgn * fnum(r[col]) for r in rows
                     if r["construct_class"] in NONSITE and fnum(r.get(col)) is not None)
        thr = neg[min(len(neg) - 1, int(0.95 * len(neg)))]
        rng = (min(pos + neg), max(pos + neg))
        import random
        rnd = random.Random(0)
        for vals, y, colr, lab in ((neg, 0, C2, f"non-site (n={len(neg)})"),
                                   (pos, 1, C1, f"site (n={len(pos)})")):
            ax.scatter(vals, [y + rnd.uniform(-0.12, 0.12) for _ in vals],
                       s=20, color=colr, alpha=0.6, linewidths=0, zorder=3)
            ax.plot([st.mean(vals)] * 2, [y - 0.22, y + 0.22], color=colr,
                    linewidth=2, zorder=4)
            ax.text(rng[0] - (rng[1] - rng[0]) * 0.04, y, lab, ha="right",
                    va="center", fontsize=8.5, color=INK)
        ax.axvline(thr, color=INK, linewidth=1.3, linestyle=(0, (4, 3)), zorder=5)
        kept = sum(1 for v in pos if v > thr)
        ax.text(thr, 1.45, f"threshold at 5% FPR\n{kept} of {len(pos)} sites "
                f"are to the right", fontsize=8, color=INK, ha="center")
        ax.set_ylim(-0.6, 1.75)
        ax.set_yticks([])
        style(ax, xlab=f"{best} (sign-corrected so higher is better)")
        ax.grid(axis="y", visible=False)
        ax.set_title(f"the distributions behind {best}", color=INK,
                     fontsize=9.5, loc="left")
    fig.suptitle("F16  Operating point: AUROC overstates how usable the signal is",
                 color=INK, fontsize=11, x=0.01, ha="left")
    fig.text(0.01, -0.05, "The right panel pools constructs across TFs so the "
             "threshold can be drawn, which the within-TF AUROC analysis avoids; "
             "part of the overlap shown is\nbetween-TF variation rather than "
             "site against non-site. The ranking is genuine, the separation is "
             "not clean enough to classify on.", color=INK2, fontsize=8, ha="left")
    fig.tight_layout(rect=(0, 0.02, 1, 0.94))
    save(fig, "F16_operating_point")


if __name__ == "__main__":
    main()
