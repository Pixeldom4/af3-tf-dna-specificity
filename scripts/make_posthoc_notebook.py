#!/usr/bin/env python3
"""Generate notebooks/posthoc_method_development.ipynb."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from nbbuild import Notebook, execute

nb = Notebook()

nb.md(r"""
# From a failed metric to a working one

**Companion to `experiment_narrative.ipynb`.** That notebook reports the
experiment as designed. This one reports what we did after it failed.

Read the two in order. The first ends with a negative result: P1, the metric
we proposed to track binding specificity, performs at chance. This notebook
asks why, and builds two replacements from the answer.

> **Status of everything here.** P1 was fixed before a single structure was
> folded. P5 and P6 were designed *after* seeing P1 fail, on the same data
> they are evaluated against. That makes their numbers **exploratory, not
> confirmatory**, and we say so wherever they appear. Section 6 sets out
> exactly what would be needed to confirm them, and what can be claimed
> without it.
""")

nb.code(r"""
import csv
from collections import defaultdict
from pathlib import Path

import pandas as pd
from IPython.display import Image, display

ROOT = Path.cwd().parent if Path.cwd().name == "notebooks" else Path.cwd()
T, FIG = ROOT / "results" / "tables", ROOT / "results" / "figures"

def load(name):
    p = T / name
    if not p.exists():
        print(f"(not present: {name})"); return pd.DataFrame()
    return pd.read_csv(p, sep="\t" if name.endswith(".tsv") else ",", comment="#")

evaltab  = load("evaluation.tsv")
wide     = load("metric_per_construct.csv")
contacts = load("contacts.csv")
determ   = load("determinacy.csv")
corefl   = load("core_vs_flank.csv")

def live(df):
    # Drop re-submitted duplicates where the table records them. contacts.csv
    # does not carry the flag, so tolerate its absence rather than assume it.
    if len(df) and "is_replicate" in df.columns:
        return df[df.is_replicate != "yes"]
    return df

def test_table(test, cols=("metric","stat","p","note")):
    t = evaltab[evaltab.test == test][list(cols)]
    return t.reset_index(drop=True)

print(f"{len(wide)} constructs, {len(evaltab)} test rows")
""")

nb.md(r"""
## 1. What failed, precisely

P1 was defined as the fraction of protein-DNA contacts that are
H-bond-compatible contacts to major-groove base edges. The reasoning was that
base edges in the major groove are where base identity can physically be
read, so a protein reading a real site should make proportionally more of
them.

It does not work. Across the panel P1 separates real sites from non-sites at
AUROC 0.510, which is chance, and on four of six TFs it is **below** chance.
""")

nb.code(r"""
t1 = test_table("1_auroc_site_vs_nonsite", ("metric","tf","stat"))
p1_tf = (t1[t1.metric == "P1_base_edge"].set_index("tf")["stat"]
         .rename("P1 AUROC").to_frame())
p1_tf["verdict"] = ["below chance" if v < 0.5 else "above chance"
                    for v in p1_tf["P1 AUROC"]]
display(p1_tf.round(3))
""")

nb.md(r"""
## 2. The diagnosis

Being *below* chance is more informative than being at chance. It means the
signal is real but points the wrong way: non-cognate sites systematically
score **higher** on P1 than cognate ones.

The clearest single case is Zif268, the textbook direct-readout zinc finger,
folded onto its own site and onto Gcn4's.
""")

nb.code(r"""
z = live(contacts)
z = z[z.tf == "Zif268_EGR1"]
cmp = (z[z.label.isin(["wt","site_of_Gcn4"])]
       .groupby("label")[["p1_major_edge_frac","major_edge_hbonds",
                          "total_contacts","bases_read_major"]].mean().round(4))
display(cmp)
print("\nOn a site it cannot recognise, Zif268 makes MORE major-groove")
print("base-edge H-bonds, not fewer.")
""")

nb.md(r"""
So when recognition fails, AlphaFold does not build a sparse or incoherent
interface. It builds a **promiscuous polar clamp**: more hydrogen-bond-capable
contacts, spread over more bases. Specific recognition apparently looks like a
small number of well-placed contacts, and failed recognition looks like many
poorly-placed ones.

That diagnosis gives two design principles, and each one becomes a metric:

| Principle | Why P1 missed it | Metric |
|---|---|---|
| Measure **consistency**, not quantity | P1 counts contacts in one model and never asks whether the next model puts them in the same place | **P5** |
| Measure **location**, not level | P1 and ipTM are absolute scores that saturate; neither asks whether confidence is concentrated where the motif actually is | **P6** |
""")

nb.md(r"""
## 3. P5: interface determinacy

Every job returns 5 diffusion samples from one seed. Until now those have
been a nuisance, averaged over and otherwise ignored. Here they are the
measurement.

For each sample, list the set of contacting (protein residue, DNA base)
pairs. Then compare the 5 sets pairwise with the Jaccard index, and average
over all 10 pairs:

$$P5 = \frac{1}{10}\sum_{i<j} \frac{|C_i \cap C_j|}{|C_i \cup C_j|}$$

A site the protein can read should put the same arginine against the same
guanine every time. A site it cannot read should shuffle.

Two properties make this worth having next to ipTM rather than instead of it.
It is **orthogonal by construction**: ipTM is derived from the PAE matrix,
which is the model's own opinion about a single prediction, whereas this is
agreement between independent samples the model never compares. And it needs
**no new folds**.
""")

nb.code(r"""
d = live(determ)
grp = (d.groupby("construct_class")["p5_residue_base"]
       .agg(["count","mean","std"]).round(3)
       .reindex(["crystal","cognate","graded","scrambled","random","swapped",
                 "dinuc_shuffled"]).dropna())
display(grp)
print(f"range across all constructs: {d.p5_residue_base.min():.3f} "
      f"to {d.p5_residue_base.max():.3f}  (not saturated)")
""")

nb.md(r"""
## 4. P6: is the model confident where the motif is?

Every absolute score in this project saturates. Interface ipTM runs 0.70 to
0.86 for almost everything, which is why the graded ladder is flat: the
protein folds and the duplex forms whatever sequence is supplied, so most of
the score is carried by things that have nothing to do with recognition.

P6 removes the ceiling by making the metric relative to itself. The site
occupies a known handful of bases inside a longer duplex, so:

    core PAE  = mean over the motif bases of that base's best PAE to any protein token
    flank PAE = the same over every other base
    P6        = (flank - core) / (flank + core)

Positive means the interface is better resolved at the motif than off it. The
contrast form is bounded in [-1, 1] and cancels any overall scaling, which is
exactly the saturation that defeats the absolute scores.

A first sanity check before any comparison: is the core better resolved than
the flank at all?
""")

nb.code(r"""
c = live(corefl)
site = c[c.construct_class.isin(["crystal","cognate","graded"])]
print(f"core better resolved than flank in "
      f"{int((site.p6_contrast > 0).sum())} of {len(site)} site models")
grp = (c.groupby("construct_class")["p6_contrast"].agg(["count","mean"])
       .round(4).reindex(["crystal","cognate","graded","scrambled","random",
                          "swapped","dinuc_shuffled"]).dropna())
display(grp)
""")

nb.md(r"""
## 5. Did it work?

Two questions, asked separately throughout this project, because a metric can
pass one and fail the other.

**Question 1: can it tell a real site from a matched non-site?**
""")

nb.code(r"""
order = ["P1_base_edge","ipTM","ipTM_iface","P2_actifpTM","ipSAE_15",
         "PAE_min_iface","P5_determinacy","P6_core_vs_flank"]
a = test_table("1_auroc_pooled", ("metric","stat","p"))
a = (a[a.metric.isin(order)].set_index("metric")
     .reindex(order).rename(columns={"stat":"AUROC","p":"exact p"}))
per = (test_table("1_auroc_site_vs_nonsite", ("metric","tf","stat"))
       .pivot_table(index="metric", columns="tf", values="stat"))
a["worst TF"] = per.min(axis=1).round(3)
display(a.round(3))
""")

nb.md(r"""
P6 reaches 0.875 and P5 0.850, both above AF3's own ipTM at 0.809 and far
above P1 at 0.510.

The **worst TF** column matters as much as the mean, and it separates the two
new metrics. P5 never drops below 0.65, where ipTM collapses to 0.50 and P1 to
0.18. A metric that is merely good on average is less useful than one that is
never bad, because in practice you do not know in advance which TF you have.

P6 does not have that property: it reaches 0.875 on average but falls to
**0.467 on LexA**, below chance. The inversion is systematic rather than
noisy, with LexA's non-site controls scoring higher than its cognate site
(swapped 0.371, scrambled 0.321, against cognate 0.296).

The obvious explanation does not survive contact with the data. We expected
that LexA's 16 bp motif filling a 22 bp duplex left too little flank for a
contrast to form, but Zif268 (9 of 11 bp) and lambda cI (17 of 20 bp) have
even higher core coverage and score 0.933 and 0.950. So the cause is unknown
and we report it as unknown. It is worth noting that LexA is a weak TF for
most metrics here, not only this one: actifpTM and ipSAE both reach only 0.550
on it.

**Question 2: can it rank sites by quality?** This is the one every metric had
failed until now.
""")

nb.code(r"""
g = (test_table("2_gradient_logodds_pooled", ("metric","stat","note"))
     .set_index("metric").reindex(order)
     .rename(columns={"stat":"Fisher-z rho","note":"per TF"}))
display(g.round(3))
display(Image(filename=str(FIG / "F13_ladder_gradient_by_metric.png")))
""")

nb.md(r"""
**P6 is the first metric in this project that resolves the graded ladder.**
Fisher-z +0.718, with all three PWM TFs positive: Gcn4 +0.80, Pho4 +0.67,
Zif268 +0.67. Everything else, including AF3's own confidence, is flat or
backwards.

Pho4 is worth singling out. It inverts under every other metric in the panel,
scoring its cognate site *below* both its scrambled and its GC-matched
controls, and it is the panel's worst case for `fraction_disordered`. Under P6
it behaves like the others. That is a point in P6's favour that no amount of
tuning on Gcn4 could have produced.
""")

nb.code(r"""
display(Image(filename=str(FIG / "F14_p6_ladder.png")))
display(Image(filename=str(FIG / "F15_method_arc.png")))
""")

nb.md(r"""
## 6. What may be claimed, and what may not

This is the part that decides whether the section above is a result or a story.

**P1's failure is a clean result.** It was specified before any structure was
folded, evaluated once, and failed. Nothing about it was chosen with knowledge
of the outcome.

**P5 and P6 are post-hoc.** Both were designed after seeing P1 fail, using a
diagnosis drawn from the same folds they are then scored on. No amount of
statistical care removes that: the hypothesis was generated by the data.

What follows, concretely:

- **Do not** report P6's +0.718 as evidence that P6 ranks binding sites. It is
  evidence that a metric of this shape *can* rank these particular sites.
- **Do** report the direction and the mechanism. The diagnosis in section 2
  stands on its own, since the promiscuous-clamp observation is a measurement
  rather than a hypothesis.
- **Do** report the partial holdout below, which is the strongest independent
  evidence available here.

**The partial holdout.** The 30 dinucleotide-shuffled controls were designed
by a different person, outside this repository, and took no part in the
diagnosis. They are also the strictest negative control in the design, holding
length, base composition and dinucleotide composition fixed.
""")

nb.code(r"""
h = test_table("4_dinuc_shuffle", ("metric","stat","p","note"))
h["cognate better in"] = h.note.str.extract(r"cognate better in (\d+/\d+)")
h = (h[h.metric.isin(order)].set_index("metric").reindex(order)
     [["cognate better in","stat","p"]]
     .rename(columns={"stat":"median delta","p":"exact p"}))
display(h.round(4))
""")

nb.md(r"""
P6 scores 10/10 at p = 0.0020 and P5 9/10 at p = 0.027 on a control set that
played no part in their design. That is not a pre-registration, but it is not
circular either.

**What would actually confirm them**, in increasing order of cost:

1. **Technical replication.** Re-run P5 and P6 on the 82 local replica folds.
   Same constructs, different pipeline, different samples. This tests whether
   the metrics measure the sequence or one particular set of diffusion
   samples. Roughly 15 minutes of compute.
2. **A held-out TF.** Fit nothing, but state the metric definitions as frozen,
   then apply them to a TF outside this panel. Cheap in compute, needs a new
   panel entry.
3. **Measured affinity.** The ground truth here is PWM log-odds, and the
   ladder was generated by PWM score, so the gradient test is partly
   circular for every metric including P6. A measured affinity series, even
   for one TF, would break that.

Until at least (1), the honest sentence for the report is: *"P6 was derived
post-hoc from the failure of P1 and recovers a within-TF affinity gradient
that no pre-specified metric achieved; confirming it requires data that did
not inform its design."*
""")

nb.md(r"""
## 7. What this adds to the main result

The experiment's headline does not change. AF3 interface confidence is a
near-binary site detector: strong at telling a site from a composition-matched
non-site, with essentially no dynamic range across affinity.

What this notebook adds is a reason to think the second half of that is a
property of **how confidence is summarised**, not a hard limit of the model.
The information needed to rank the ladder appears to be present in the PAE
matrix; it is destroyed by averaging over the whole interface. Restricting the
same matrix to the motif and expressing it as a contrast recovers a gradient
from the very same folds.

That is a more useful conclusion than either "AF3 works" or "AF3 does not
work", and it points somewhere specific: summarise confidence positionally
rather than globally.
""")

out = nb.write(Path(__file__).resolve().parent.parent /
               "notebooks" / "posthoc_method_development.ipynb")
print(f"wrote {out}")
execute(out)
