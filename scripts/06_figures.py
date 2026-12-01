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
    ev = read(T / "evaluation.tsv")
    vals = [(r["metric"], fnum(r["stat"]), r["note"]) for r in ev
            if r["test"] == "1_auroc_pooled"]
    vals = [(m, v, n) for m, v, n in vals if v is not None]
    if not vals:
        return
    vals.sort(key=lambda x: x[1])
    fig, ax = plt.subplots(figsize=(7.6, 0.44 * len(vals) + 1.5))
    for i, (m, v, _) in enumerate(vals):
        colr = C1 if v >= 0.5 else CNEG
        ax.barh(i, v - 0.5, left=0.5, height=0.52, color=colr, linewidth=0)
        ax.text(v + (0.008 if v >= 0.5 else -0.008), i, f"{v:.2f}",
                va="center", ha="left" if v >= 0.5 else "right",
                fontsize=8.5, color=INK)
    ax.axvline(0.5, color=INK2, linewidth=1.1, zorder=5)
    ax.set_yticks(range(len(vals)))
    ax.set_yticklabels([m for m, _, _ in vals], fontsize=9, color=INK)
    ax.set_xlim(0.0, 1.0)
    style(ax, xlab="AUROC, site vs non-site (0.5 = chance)")
    ax.grid(axis="x", color=GRID, linewidth=0.6, alpha=0.7)
    ax.grid(axis="y", visible=False)
    ax.set_title("F4  Which metrics separate a real site from a matched non-site\n"
                 "mean of per-TF AUROC; blue beats chance, red is worse than chance",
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
    f6_ladder()
    f7_fis()
    print("done")


if __name__ == "__main__":
    main()
