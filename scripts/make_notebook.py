#!/usr/bin/env python3
"""Generate notebooks/experiment_narrative.ipynb."""
import json
import pathlib

cells = []


def md(text):
    cells.append({"cell_type": "markdown", "metadata": {},
                  "source": text.strip("\n").split("\n")})


def code(text):
    cells.append({"cell_type": "code", "execution_count": None, "metadata": {},
                  "outputs": [], "source": text.strip("\n").split("\n")})


md(r"""
# Does AlphaFold3 confidence track TF-DNA binding specificity?

**CSB471 Project E.** Dennis Zhu and Francesca Chernous.

This notebook is the narrative of the experiment: what we asked, what we folded,
what we measured, and what came back. Every number below is read from the
derived tables in `results/tables/`, which regenerate from the raw AlphaFold
outputs with `scripts/01` through `scripts/08`. Nothing is typed in by hand.

## The premise

AlphaFold3 reports pTM and ipTM as confidence scores. Our starting claim was
that these score **structural determinacy, not binding specificity**: a
transcription factor can be folded confidently onto a DNA sequence it does not
actually bind, because the protein fold and the duplex are both predictable
regardless of whether recognition is real.

If that is true, two things follow and both are testable:

1. confidence should not separate a real binding site from a non-site, and
2. some structure-derived quantity that looks at *what the model actually
   built* should do better.

We proposed four such quantities.

| ID | Metric | Idea |
|----|--------|------|
| P1 | Base-edge contact fraction | Direct readout. H-bond-compatible contacts between protein side chains and major-groove base edges, over all protein-DNA contacts. |
| P2 | Interface-restricted confidence | ipTM reweighted to protein-DNA pairs only: actifpTM, a top-k variant, interface PAE, and ipSAE. |
| P3 | Seed variance | Spread across random seeds as an instability signal. |
| P4 | Composite | P1 to P3 combined against site quality. |

**The result inverts half of this**, which is why the notebook is worth reading
in order rather than skipping to the end.
""")

code(r"""
import csv, math
from collections import defaultdict
from pathlib import Path

import pandas as pd
from IPython.display import Image, display

ROOT = Path.cwd().parent if Path.cwd().name == "notebooks" else Path.cwd()
T, FIG = ROOT / "results" / "tables", ROOT / "results" / "figures"

def load(name, **kw):
    p = T / name
    if not p.exists():
        print(f"(not present yet: {name})"); return pd.DataFrame()
    sep = "\t" if name.endswith(".tsv") else ","
    return pd.read_csv(p, sep=sep, comment="#", **kw)

summary   = load("af3_summary.csv")        # per model, AF3's own confidences
contacts  = load("contacts.csv")           # per model, P1 family
actifptm  = load("actifptm.csv")           # per model, P2 family + ipSAE
wide      = load("metric_per_construct.csv")  # per construct, every metric
evaltab   = load("evaluation.tsv")         # the five tests
template  = load("template_effect.tsv")    # arm B vs arm C

print(f"{len(summary):>5} scored models")
print(f"{summary.af3_dir.nunique():>5} fold directories")
print(f"{len(wide):>5} constructs after averaging the 5 models of each job")
""")

md(r"""
## 1. The panel and the design

Ten transcription factors, every one with a solved protein-DNA crystal
structure and a known motif. The panel was curated against PDBe and JASPAR;
the decisions, including the four candidates we rejected as effector-dependent,
live in the shared curation sheet.

Two batches were folded on AlphaFold Server, plus one set of controls designed
separately by Francesca.

- **Batch 1**, 10 jobs: each TF on its own crystal DNA. The positive control.
- **Batch 2**, 72 jobs: 6 TFs x 12 constructs. Per TF: the cognate site, five
  graded single substitutions, two doubles, one triple, then three non-site
  controls (a scramble, a GC-matched random core, and another TF's site).
  Every core sits in the same constant flank padded to 24 bp, so ipTM is
  comparable within a TF. It is **not** comparable across TFs, because protein
  size differs.
- **Dinucleotide-shuffled controls**, 30 jobs: 3 per TF, matched to each TF's
  crystal DNA in length, base composition **and dinucleotide composition**.

That last set is the strictest negative control in the design. A plain scramble
preserves base composition only; holding dinucleotide frequencies fixed also
holds stacking and the shape propensities that follow from it, so a difference
cannot be explained away as "the shuffled sequence just has a different GC
content or a different bendability."
""")

code(r"""
# The panel itself, as a table: these are identifiers and sequences people
# need to read and copy, so they stay text rather than becoming a picture.
panel = pd.read_csv(ROOT / "data" / "panel" / "panel_in.csv")
folds = (summary[summary.get("is_replicate", "no") != "yes"]
         .groupby("tf").af3_dir.nunique().rename("folds"))
alias = {"Zif268 / EGR1": "Zif268_EGR1", "Lambda cI": "LambdacI",
         "CAP / CRP": "CAP_CRP"}
panel["key"] = panel.tf.replace(alias)
panel = panel.merge(folds, left_on="key", right_index=True, how="left")
panel_tbl = (panel[["tf","pdb","fold_family","organism","crystal_dna_bp",
                    "motif","jaspar_id","folds"]]
             .rename(columns={"tf":"TF","pdb":"PDB","fold_family":"fold family",
                              "organism":"organism","crystal_dna_bp":"DNA bp",
                              "motif":"motif","jaspar_id":"JASPAR"})
             .fillna({"JASPAR":"none"}))
panel_tbl["folds"] = panel_tbl["folds"].fillna(0).astype(int)
display(panel_tbl.set_index("TF"))
""")

md(r"""
And the construct classes those folds are divided into.
""")

code(r"""
cls = (wide.groupby(["construct_class"]).size()
       .rename("constructs").to_frame()
       .reindex(["crystal","cognate","graded","scrambled","random","swapped",
                 "dinuc_shuffled"]).dropna().astype(int))
cls["what it is"] = ["crystal complex, batch 1","consensus site, batch 2",
                     "1-3 substitutions from the consensus",
                     "base composition preserved, order destroyed",
                     "GC-matched random core","another panel TF's site",
                     "base AND dinucleotide composition preserved"]
display(cls)
""")

md(r"""
## 2. What AlphaFold actually returned, and three traps in it

Before any metric, four facts about the raw output changed how the analysis had
to be written. They are worth stating because each one would have produced a
wrong answer quietly.

**The five models per job are not five seeds.** They are five diffusion samples
from one seed. Seed variance (P3) therefore cannot be extracted from them at
all.

**The server is deterministic.** Three jobs were accidentally submitted twice,
and four constructs were folded independently by both of us on different
accounts hours apart. In every case pTM, ipTM and ranking score were identical
across all five models. The server is a function of (sequences, seed) and
nothing else, so resubmitting buys no new information.

**Chain letters are not request order.** AF3 groups chains by entity type:
proteins first, then each ion and ligand as its own chain, then DNA. A job
submitted as protein, DNA, DNA, 3x Zn comes back as A=protein, B/C/D=Zn,
E/F=DNA. Reading chains in request order labels the zinc atoms as DNA and
computes the interface against the wrong thing. This affected 16 of 45
directories before it was caught, so every script verifies chain identity by
token count against the declared sequence.

**A duplex and its reverse complement are the same molecule.** AF3 is given
both strands, so on a palindromic site a substitution and its mirror
substitution collapse into one fold. Pho4 and LexA each lost two designed
constructs this way; the generator now asserts no two rows share a canonical
duplex.
""")

code(r"""
# Determinism and the replicate flag, straight from the summary table.
if "is_replicate" in summary:
    rep = summary[summary.is_replicate == "yes"]
    print(f"{len(rep)} model rows flagged as re-submissions of a job already folded")
    print("these are bit-identical to their primary and are excluded everywhere\n")
print("seeds present in the whole server dataset:",
      sorted(summary.seed.astype(str).unique()))
print("\nmodels per job:", sorted(summary.groupby('af3_dir').size().unique()))
""")

md(r"""
## 3. The metrics, and one honest limitation in P2

**P1** is computed from the model coordinates, not from any confidence score.
It counts H-bond-compatible contacts (3.5 A) between a protein side-chain N or
O and a major-groove base edge N or O, divided by all protein-DNA heavy-atom
contacts (4.5 A). Watson-Crick atoms are excluded as buried, and protein
backbone N and O are excluded from the numerator because backbone contacts read
shape and phosphate position rather than base identity. AF3 writes no
hydrogens, so this is distance-only with no angle term: it counts
*H-bond-compatible* contacts, not verified H-bonds.

**P2** reweights confidence to the interface. Four variants: actifpTM (each
cross-chain pair weighted by its predicted contact probability), a top-k
variant over the 64 most-contacted pairs, raw interface PAE, and **ipSAE**,
the score that binder-design work has converged on, which counts only pairs
below a PAE cutoff and sizes its d0 term from how many partners pass.

One limitation has to be stated rather than buried. AF3 computes the pTM family
from the full PAE **probability distribution**, but the output files publish
only `pae`, the expected error. So any reimplementation computes f(E[pae])
rather than E[f(pae)], and these differ by about 0.13 here. We therefore
validate P2 **by rank, not by value**: our recomputed interface pTM ranks
against the server's own interface ipTM at Spearman +0.894, and actifpTM
exceeds plain interface pTM in 585 of 585 models, which is the published
sanity check for that metric. Every comparison we make is within TF and
between columns computed the same way, so a constant offset cancels.
""")

code(r"""
cols = ["iptm_recomp","actifptm","ifptm_topk","ipsae_10","ipsae_15",
        "pae_iface_best"]
present = [c for c in cols if c in actifptm.columns]
chk = actifptm[present].describe().T[["mean","min","max"]].round(3)
# Spearman as rank-then-Pearson: identical, and avoids a scipy dependency.
ref = actifptm["iptm_protein_dna"].rank()
chk["vs server interface ipTM (rho)"] = [
    round(actifptm[c].rank().corr(ref), 3) for c in present]
display(chk)
print("actifpTM >= plain interface pTM in "
      f"{int((actifptm.actifptm >= actifptm.iptm_recomp).sum())} of {len(actifptm)} models")
""")

md(r"""
## 4. Test 1: does any metric separate a real site from a non-site?

AUROC within each TF, cognate and graded constructs as positives against the
scrambled, GC-matched, swapped-site and dinucleotide-shuffled controls as
negatives. Within TF, because ipTM is not comparable across proteins of
different size. The per-TF AUROCs are then tested against 0.5 by exact
signed-rank.
""")

code(r"""
t1 = evaltab[evaltab.test == "1_auroc_pooled"][["metric","stat","p","note"]]
t1 = t1.rename(columns={"stat":"mean AUROC","p":"exact p"}).sort_values(
    "mean AUROC", ascending=False).reset_index(drop=True)
display(t1)
display(Image(filename=str(FIG / "F4_auroc_by_metric.png")))
display(Image(filename=str(FIG / "F8_roc_curves.png")))
""")

md(r"""
**The confidence family works and the P1 family does not.** Interface PAE leads
at 0.893, ipSAE reaches 0.860, AF3's own ipTM reaches 0.809. P1 sits at 0.510,
which is chance.

Worse for our hypothesis, P1 is *below* chance in four of six TFs: Fis 0.183,
Gcn4 0.267, Zif268 0.267, Pho4 0.283. On a site the protein cannot recognise,
AF3 builds **more** base-edge polar contacts, not fewer. A plausible reading is
that specific recognition produces a small number of well-defined contacts
while failed recognition collapses into a promiscuous polar clamp, but that is
a hypothesis these data do not establish.

This is a negative result for P1 as formulated. It stays as recorded.
Redefining P1 after seeing the numbers would not be a result.
""")

code(r"""
t1_tf = evaltab[evaltab.test == "1_auroc_site_vs_nonsite"]
pivot = t1_tf.pivot_table(index="metric", columns="tf", values="stat")
order = t1.metric.tolist()
display(pivot.reindex(order).round(3).style.background_gradient(
    cmap="RdYlBu", vmin=0.0, vmax=1.0, axis=None)
    if hasattr(pivot, "style") else pivot.reindex(order).round(3))
""")

md(r"""
## 5. Test 4: the dinucleotide-shuffled control, and the finding that inverts the premise

This is the cleanest test in the project and it needs no affinity data, because
the control is non-binding by construction. Each TF's cognate crystal complex
against its own three shuffles, paired within TF, exact Wilcoxon over the 10
TFs.
""")

code(r"""
t4 = evaltab[evaltab.test == "4_dinuc_shuffle"][["metric","stat","p","note"]]
t4["cognate better in"] = t4.note.str.extract(r"cognate better in (\d+/\d+)")
t4 = (t4.rename(columns={"stat":"median delta","p":"exact p"})
        [["metric","cognate better in","median delta","exact p"]]
        .sort_values("exact p").reset_index(drop=True))
display(t4)
display(Image(filename=str(FIG / "F5_dinuc_shuffle_paired.png")))
""")

md(r"""
**Interface confidence separates site from non-site in 9 or 10 of 10 TFs at
p = 0.002 to 0.004. P1 does it in 4 of 10, p = 0.28.**

This inverts the project's stated premise. Against a control that holds base
composition *and* dinucleotide composition fixed, AF3's confidence is not blind
to specificity: it is a real site detector. And it also disposes of the obvious
objection to the earlier scrambled controls, which was that the separation
might track base composition rather than recognition. It does not.

Rap1 is the single exception, 0.906 against 0.908, no separation at all. It is
also the panel's bipartite-site case, which is worth a sentence in the
Discussion.
""")

md(r"""
## 6. Tests 2 and 3: inside the graded ladder, nothing works

The previous section is about telling a site from a non-site. This section asks
the harder and more useful question: can a metric rank *how good* a site is?

**Ground truth, stated plainly.** No measured affinities exist for our designed
variants. `data/TF-panel-ground-truth.xlsx` is the panel curation sheet, and it
holds no Kd values. So site quality is the design's own variable: PWM log-odds
delta for the three TFs with a JASPAR matrix, and mutation count for the three
without. Two consequences belong in the Discussion rather than a footnote:

- The ladder was **generated** by PWM score, so correlating a metric against
  log-odds tests it against the quantity that designed the sequences. It is a
  legitimate designed independent variable, but it is not independent
  experimental validation.
- Mutation count ignores which position was hit, so the non-PWM TFs get the
  weaker of the two tests.
""")

code(r"""
g = evaltab[evaltab.test.isin(["2_gradient_logodds_pooled",
                               "3_graded_decay_nmut_pooled"])]
grad = g.pivot_table(index="metric", columns="test", values="stat").rename(
    columns={"2_gradient_logodds_pooled":"vs PWM log-odds",
             "3_graded_decay_nmut_pooled":"vs mutation count"})
display(grad.reindex(order).round(3))
print("Fisher-z mean of per-TF Spearman. Positive would mean the metric falls"
      "\nas the site gets worse, which is the direction the hypothesis needs.")
display(Image(filename=str(FIG / "F6_ladder_gradient.png")))
""")

md(r"""
**No metric tracks the ladder, and the confidence metrics lean the wrong way.**
ipTM gives -0.519 against log-odds: it drifts *up* slightly as the site
degrades. Gcn4's triple mutant scores the highest ipTM of its entire ladder.

Figure F2 shows why this is not a subtle effect. Within each TF, the crystal,
cognate and graded constructs sit at the same height, and only the non-site
controls drop away. AF3 confidence is close to binary: site or not site, with
no dynamic range in between.
""")

code(r"""
display(Image(filename=str(FIG / "F2_confidence_by_class.png")))
display(Image(filename=str(FIG / "F3_p1_by_class.png")))
""")

md(r"""
## 7. Test 5: how usable is the signal, really?

An AUROC near 0.9 sounds strong. Put it at an operating point and it is much
less impressive. Taking the threshold at the 95th percentile of the non-site
distribution, so 5% false positives:
""")

code(r"""
t5 = evaltab[evaltab.test == "5_operating_point"][["metric","stat","note"]].copy()
t5["recall at 5% FPR"] = (t5.stat.astype(float) * 100).round(1)
a5 = {r.metric: r.stat for r in
      evaltab[evaltab.test == "1_auroc_pooled"].itertuples()}
t5["AUROC"] = t5.metric.map(a5).round(3)
display(t5[["metric","AUROC","recall at 5% FPR","note"]]
        .sort_values("recall at 5% FPR", ascending=False).reset_index(drop=True))
display(Image(filename=str(FIG / "F16_operating_point.png")))
""")

md(r"""
The best metric recovers about a third of real sites at 5% false positives, and
P1 recovers none. The distributions overlap heavily. This belongs in the
writeup, because quoting AUROC alone would overstate how usable the signal is.
""")

md(r"""
## 8. A confound we expected to find, and did not

The AlphaFold Server silently rewrote every submission, adding
`useStructureTemplate: true` to each protein chain, and the templates it
retrieved included same-family protein-DNA complexes: Gcn4 got 1DGC, LexA got
1JHF/1JHH/1JHC, Fis got 1F36 and three relatives. So the worry was that
confidence reflected template retrieval rather than sequence recognition, which
would undermine every comparison above.

We tested it directly. Using the server's own MSAs and template mmCIFs, which
every job directory contains, we re-folded all 82 constructs locally twice:
once with those templates (arm B) and once with `"templates": []` (arm C).
Weights, seed, sequences and MSAs identical, so templates are the only
difference.
""")

code(r"""
if len(template):
    te = template[(template.comparison == "arm_b_minus_arm_c") &
                  (template.tf == "POOLED")]
    display(te[["metric","median_delta","mean_delta","note"]]
            .reset_index(drop=True))
    rs = template[template.comparison == "arm_b_minus_server"]
    print("\nLocal replica against the server, same construct and seed:")
    display(rs[["metric","n","mean_delta","max_abs_delta","note"]]
            .reset_index(drop=True))
display(Image(filename=str(FIG / "F9_before_after_controls.png")))
""")

md(r"""
**Disabling template search moves nothing**: median ipTM delta 0.0000 over 82
paired constructs. The confound is not present, so the training-set caveat in
the Discussion narrows to the model **weights**, which this project cannot
probe, and the server arm does not need re-running.

The same comparison validates the local pipeline: it reproduces the server's
ipTM to a mean absolute difference of 0.008 and P1 to 0.003, with rank
correlations above 0.93. So P1 is reproducible across pipelines even though it
fails as a metric. The failure is in the metric, not in the implementation.
""")

md(r"""
## 9. Fis, and the half of H5 that cannot be tested

H5 was the one place where the design predicted its own metric would fail. Fis
reads DNA by minor-groove **shape**, not by base edges, so its ladder was built
to contrast five shape positions against three base positions. The prediction:
P1 moves for the base double mutant and stays flat for the shape double, while
real affinity drops for both.

Half of that test is unavailable, for a reason worth reporting on its own.
""")

code(r"""
fis = contacts[contacts.tf == "Fis"]
print("Arg guanidinium inserted into the minor groove, Fis, all models:",
      sorted(fis.arg_minor_inserted.unique()))
z = contacts[contacts.tf == "Zif268_EGR1"]
print("the same count for Zif268, a textbook direct reader:   ",
      sorted(z.arg_minor_inserted.unique()))
key = fis[fis.label.isin(["wt","T3G+A7C","G1T+C15A","T3G+A7C+T10G"])]
display(key.groupby("label")[["p1_major_edge_frac","major_edge_hbonds",
                              "minor_width_min"]].mean().round(4))
display(Image(filename=str(FIG / "F7_fis_case_study.png")))
""")

md(r"""
**AF3 never builds the Fis arginine insertion.** Not in any of the 12
constructs, and not in the batch 1 crystal complex either, where the nearest
Arg guanidinium nitrogen is beyond 6 A of any minor-groove base edge. Zif268 by
comparison has five such arginines, the nearest at 3.45 A. The templates the
server retrieved for Fis included four Fis-family DNA complexes and it still
did not build the insertion.

So the canonical indirect-readout signature is simply absent from these models,
and that arm of H5 is untestable here. That is a finding about AF3 rather than
about Fis. It also sits consistently with Fis being the TF where P1 is furthest
below chance: P1 measures direct readout, and Fis is not a direct reader.
""")

md(r"""
## 10. P3 and the strand-order floor

Two questions needed folds the AlphaFold Server cannot provide, so they were
run on open-source AlphaFold 3 using the server's own MSAs and templates (the
replica arm, which reproduces the server's ipTM to a mean absolute difference
of 0.008). 44 jobs, 180 job-seeds, 900 samples.

### P3: is the seed a real source of variation?

The hypothesis was that a sequence the protein cannot bind is less
determinate, so its prediction should move more from seed to seed. Before
asking whether that discriminates anything, the prior question: does the seed
move the prediction at all, beyond the diffusion sampling we already have?

If the seed did nothing, the spread of per-seed means would sit at the
within-seed sampler spread divided by root 5. The ratio of observed to
expected is therefore the test.
""")

code(r"""
svt = load("seed_variance_tests.tsv")
if len(svt):
    t = (svt[svt.test == "seed_vs_sampler"][["metric","n","stat","p"]]
         .rename(columns={"stat":"observed / expected ratio","p":"exact p"}))
    display(t.reset_index(drop=True))
""")

md(r"""
For ipTM the ratio is 1.86 at p = 0.0017: the seed moves the prediction
roughly twice as much as diffusion sampling alone, so seed variance is a real
quantity and not a restatement of sampler noise. P1 is the exception at 0.93,
meaning its seed-to-seed movement is indistinguishable from sampling.

### P3 as a discriminator

Does that spread separate a site from a non-site?
""")

code(r"""
if len(svt):
    t = (svt[svt.test == "p3_cognate_vs_noncognate"]
         [["metric","n","stat","p","note"]]
         .rename(columns={"n":"TFs","stat":"median delta","p":"exact p"}))
    t["higher in"] = t.note.str.extract(r"^(\d+/\d+)")
    display(t[["metric","TFs","higher in","median delta","exact p"]]
            .reset_index(drop=True))
display(Image(filename=str(FIG / "F11_seed_variance.png")))
""")

md(r"""
**Directionally right, statistically underpowered.** Non-cognate constructs
show more seed spread in 5 of 6 TFs for most metrics, and the median
differences are all positive, but with 6 TFs the best p-value is 0.0625
(interface PAE). The honest statement is that P3 points the way the
hypothesis predicted and this design cannot confirm it. Confirming it needs
more TFs, not more seeds.

The ladder arm of P3 is weaker still. To finish inside the deadline the
multi-seed run was trimmed to the cognate site and three non-site controls
per TF, so only LexA retains graded constructs, and a single TF cannot
support a gradient claim.

### The strand-order floor, measured rather than inferred

AF3 is given both strands of a duplex, so a core and its reverse complement
are one molecule. On LexA's palindrome two designed constructs turned out to
be the same duplex with the strands listed in opposite order, and they scored
differently: mean absolute difference about 0.014 interface ipTM. Set against
each TF's whole ladder spread, that raised the possibility that the flat
ladders in section 6 are simply below the measurement floor.

Those were two accidental pairs from separate submissions, which confounds the
strand swap with everything else that differs between two uploads. The run
replaces them with swapped and unswapped folds **at identical seeds**, so the
swap is the only difference, and measures the seed-to-seed spread of the same
constructs for comparison.
""")

code(r"""
so = load("strand_order.tsv")
if len(so):
    f = (so[so.kind == "ladder_vs_floor"]
         [["tf","unswapped","swapped","delta"]]
         .rename(columns={"unswapped":"ladder spread",
                          "swapped":"strand-swap floor","delta":"verdict"}))
    display(f.reset_index(drop=True))
    sw = so[(so.kind == "summary") & (so.metric == "iptm")]
    if len(sw):
        print("\nstrand swap vs seed-to-seed spread, same metric and TF")
        print("(a ratio below 1 means swapping strands moves the answer LESS")
        print(" than simply changing the seed does)")
        display(sw[["tf","swapped","unswapped","delta"]]
                .rename(columns={"swapped":"mean |d| swap",
                                 "unswapped":"mean |d| seed",
                                 "delta":"ratio"}).reset_index(drop=True))
display(Image(filename=str(FIG / "F12_strand_order_floor.png")))
""")

md(r"""
**This corrects the earlier worry rather than confirming it.** Measured
properly, the strand-order floor is 0.004 to 0.020 interface ipTM, and in
five of six TFs it is *smaller* than the seed-to-seed spread of the same
construct: ratios of 0.25 for LexA, 0.39 for lambda cI and Zif268, 0.75 for
Gcn4. Strand order is therefore not a separate nuisance to be controlled, it
is seed noise reached by another route.

Five of six ladders clear their floor. Only lambda cI does not, with a ladder
spread of 0.0085 against a floor of 0.0185.

The consequence matters for how section 6 is read. The flat ladders are **not**
an artefact of a measurement floor: the signal is above the noise for almost
every TF, and the metrics still fail to track it. That makes the flatness a
real property of how these confidence scores summarise an interface, which is
exactly what the companion notebook on method development goes on to exploit.
""")

md(r"""
## 10b. Everything in one grid

Before the conclusion, the whole result set at once. Each row is a metric, each
column a test, shaded within column. The shape of the finding is readable
without reading a single number: the left columns are the site/non-site tests
and almost everything passes them, the middle columns are the ladder tests and
nothing passes those.
""")

code(r"""
display(Image(filename=str(FIG / "F10_scorecard.png")))
for f in ["F11_seed_variance.png", "F12_strand_order_floor.png"]:
    if (FIG / f).exists():
        display(Image(filename=str(FIG / f)))
    else:
        print(f"({f} appears once the P3 and strand-order folds are ingested)")
""")

md(r"""
## 11. What we conclude

The premise was half right, and the half that is wrong is the more interesting
one.

**What held.** AF3 confidence has essentially no resolution inside a graded
affinity ladder. A one-base change and a three-base change are
indistinguishable, and what little movement exists runs the wrong way. If you
want AF3 to rank variants of a site by affinity, it will not.

**What inverted.** Confidence is *not* blind to specificity. Against a control
matched on length, base composition and dinucleotide composition, interface
confidence separates site from non-site in 9 or 10 of 10 TFs. The premise as
written, that confidence tracks determinacy and not specificity, is too strong.

**What failed.** P1, our direct-readout metric, performs at chance overall and
below chance on four TFs. Our proposed replacement is worse than the thing it
was meant to replace. The P2 family, including ipSAE, does help but does not
solve the ladder problem: it improves discrimination from 0.809 to 0.86-0.89
AUROC while leaving the gradient flat.

**The best metric in the panel is the simplest one.** Minimum interface PAE,
straight out of the output with no TM transform and no d0 convention, is the
strongest discriminator we measured.

**The honest framing for the report:** AF3 interface confidence is a
near-binary site detector with little dynamic range across affinity, and the
structural metric we proposed to improve on it does not. Within-TF comparison
is mandatory throughout, every crystal complex in the panel is in AF3's
training set, and the ladder's ground truth is PWM-derived rather than
measured. Those three caveats bound every number above.
""")

md(r"""
### Reproducing this

```
python3 scripts/01_parse_af3_outputs.py     # index and validate the folds
python3 scripts/03_base_edge_contacts.py    # P1 from the coordinates
python3 scripts/02_actifptm.py              # P2 and ipSAE from the PAE matrices
python3 scripts/05_evaluate.py              # the five tests
python3 scripts/06_figures.py               # F1 to F7
python3 scripts/08_template_effect.py       # arm B vs arm C
```

`af3_results/` is gitignored: it is large, regenerable only by re-folding, and
covered by the server's terms of use. The raw ZIPs and their sha256 hashes are
recorded in `docs/methods_notes.md`, which is also where the decisions, the
mistakes and the corrections are written down in the order they happened.
""")

nb = {"cells": cells,
      "metadata": {"kernelspec": {"display_name": "Python 3",
                                  "language": "python", "name": "python3"},
                   "language_info": {"name": "python", "version": "3.13"}},
      "nbformat": 4, "nbformat_minor": 5}

out = pathlib.Path("/Users/Pixel/Documents/projects/af3-tf-dna-specificity/"
                   "notebooks/experiment_narrative.ipynb")
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(json.dumps(nb, indent=1) + "\n")
print(f"wrote {out}  ({len(cells)} cells, "
      f"{sum(1 for c in cells if c['cell_type']=='code')} code)")


# --------------------------------------------------------------------------
# Execute every code cell and store its outputs in the .ipynb, so the notebook
# shows its figures and tables when opened, without needing a kernel. There is
# no jupyter in this environment, so this is a minimal stand-in for
# `jupyter nbconvert --execute`: it runs the cells in one namespace, in order,
# and records stdout, DataFrames (as HTML and text) and figures (as base64
# PNG). If a cell raises, the error is recorded and the run stops, so a broken
# notebook cannot be committed looking fine.
# --------------------------------------------------------------------------
import base64
import contextlib
import io
import sys as _sys


def _lines(text):
    """Split for nbformat, keeping each newline so Jupyter does not join the
    lines into one run-on line. splitlines already drops no content, so there
    is nothing to trim: doing so silently loses the last row of every table."""
    return text.splitlines(keepends=True) or [text]


def _execute(nb_path):
    import pandas as pd

    nb = json.loads(pathlib.Path(nb_path).read_text())
    captured = []

    class _Img:
        def __init__(self, filename=None, **kw):
            self.path = pathlib.Path(filename)

    def _display(*objs, **kw):
        for o in objs:
            if isinstance(o, _Img):
                if not o.path.exists():
                    raise FileNotFoundError(o.path)
                b64 = base64.b64encode(o.path.read_bytes()).decode()
                captured.append({"output_type": "display_data",
                                 "data": {"image/png": b64},
                                 "metadata": {}})
            elif isinstance(o, (pd.DataFrame, pd.Series)):
                df = o.to_frame() if isinstance(o, pd.Series) else o
                html = df.to_html(border=0, justify="left")
                captured.append({"output_type": "display_data",
                                 "data": {"text/html": _lines(html),
                                          "text/plain": _lines(df.to_string())},
                                 "metadata": {}})
            else:
                captured.append({"output_type": "display_data",
                                 "data": {"text/plain": _lines(str(o))},
                                 "metadata": {}})

    ns = {"__name__": "__main__", "Image": _Img, "display": _display}
    n = 0
    for cell in nb["cells"]:
        if cell["cell_type"] != "code":
            continue
        n += 1
        captured.clear()
        src = "\n".join(cell["source"]).replace(
            "from IPython.display import Image, display", "")
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                exec(compile(src, f"cell{n}", "exec"), ns)
        except Exception as exc:                        # noqa: BLE001
            import traceback
            print(f"\ncell {n} FAILED:\n{traceback.format_exc()}", file=_sys.stderr)
            raise SystemExit(1) from exc
        outs = []
        text = buf.getvalue()
        if text:
            outs.append({"output_type": "stream", "name": "stdout",
                         "text": text.splitlines(keepends=True)})
        outs.extend(list(captured))
        cell["outputs"] = outs
        cell["execution_count"] = n
    pathlib.Path(nb_path).write_text(json.dumps(nb, indent=1) + "\n")
    size = pathlib.Path(nb_path).stat().st_size
    figs = sum(1 for c in nb["cells"] for o in c.get("outputs", [])
               if "image/png" in o.get("data", {}))
    print(f"executed {n} cells, embedded {figs} figures, {size/1e6:.1f} MB")


_execute(out)
