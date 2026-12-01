#!/usr/bin/env python3
"""
Step 7. The strand-order nuisance floor, and what it means for the ladders.

The finding this exists to pin down
-----------------------------------
AF3 is given both strands of a duplex, so a core and its reverse complement
are the same molecule. On LexA's palindromic operator two designed constructs
collapsed into one duplex each (C1A == G16T, T8G == A9C), differing ONLY in
which strand was typed first in the submission. The outputs were not
identical: mean |delta| interface ipTM 0.0137 on the 5-model mean, up to 0.04
on individual models.

That is a problem, because the entire graded-ladder signal is of the same
size. Max minus min of per-construct mean interface ipTM over cognate plus
graded, on the server folds: LambdacI 0.0085, Gcn4 0.0215, Zif268 0.0280,
LexA 0.0535, Pho4 0.0795, Fis 0.1540. For three of six TFs the whole ladder
fits inside the movement caused by an arbitrary input-ordering choice.

But n was 2 accidental pairs, and those 2 pairs confound two things: the
strand swap AND the fact that they were separate submissions. This script
replaces that with a designed test.

Design
------
For every construct, the SS run folds the duplex with the two strands listed
in the opposite order, at seeds that the unswapped run also used. So each
comparison is paired at an IDENTICAL seed, and the swap is the only
difference:

  seed = the construct's original seed   SS vs arm_b
  seed = 20261202, 20261203             SS vs the P3 job at the same seed

The question is not "is there an effect" but "is the effect bigger than the
spread you get from the seed alone". Both are measured on the same folds:

  d_swap   |swapped - unswapped| at the same seed
  d_seed   |seed i - seed j| unswapped, over all seed pairs

If d_swap sits inside the d_seed distribution, strand order is not a
separate nuisance; it is seed noise by another name, and the measurement
floor is simply "one fold of this construct is worth +/- d_seed". Either way
the floor is what the ladder has to clear, and this script prints it next to
each TF's ladder spread so the comparison cannot be dodged.

Inputs  results/tables/local_metrics.tsv   (P3 and SS runs, per sample)
        results/tables/replica_metrics_full.tsv   (arm_b, the original seed)
        data/jobs/p3_strand/manifest.tsv
        results/tables/af3_summary.csv     (server ladder spreads)
Output  results/tables/strand_order.tsv
"""
import csv
import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import statlite as st

ROOT = Path(__file__).resolve().parent.parent
LOCAL = ROOT / "results" / "tables" / "local_metrics.tsv"
REP = ROOT / "results" / "tables" / "replica_metrics_full.tsv"
MAN = ROOT / "data" / "jobs" / "p3_strand" / "manifest.tsv"
SUMMARY = ROOT / "results" / "tables" / "af3_summary.csv"
OUT = ROOT / "results" / "tables" / "strand_order.tsv"

METRICS = ["iptm", "actifptm", "p1_major_edge_frac", "pae_iface_best"]


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def load_per_seed(paths):
    """(job, seed) -> metric -> mean over that seed's diffusion samples."""
    acc = defaultdict(lambda: defaultdict(list))
    for p in paths:
        if not p.exists():
            continue
        with p.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                for m in METRICS:
                    v = fnum(r.get(m))
                    if v is not None:
                        acc[(r["job"], r["seed"])][m].append(v)
    return {k: {m: st.mean(v) for m, v in d.items()} for k, d in acc.items()}


def main():
    if not LOCAL.exists():
        sys.exit(f"missing {LOCAL}; fetch the P3/SS metrics from the EC2 run first")
    man = list(csv.DictReader(MAN.open(), delimiter="\t"))
    by_construct = defaultdict(dict)
    for r in man:
        by_construct[r["construct"]][r["kind"]] = r

    per_seed = load_per_seed([LOCAL, REP])
    # arm_b jobs are named projE_RB_*, and hold the original seed unswapped
    rb_of = {}
    for r in man:
        if r["kind"] == "p3" and r["base_rb"]:
            rb_of[r["construct"]] = r["base_rb"]

    rows = []
    swap, seedpair = defaultdict(list), defaultdict(list)
    n_pairs = 0
    for construct, kinds in sorted(by_construct.items()):
        ss = kinds.get("ss")
        p3 = kinds.get("p3")
        if ss is None or p3 is None:
            continue
        tf = p3["tf"]
        ss_seeds = ss["seeds"].split(",")
        # unswapped counterpart for each seed: arm_b at the original seed,
        # the P3 job at the P3 seeds
        for seed in ss_seeds:
            a = per_seed.get((ss["name"], seed))
            if a is None:
                continue
            if seed == p3["orig_seed"] and construct in rb_of:
                b = per_seed.get((rb_of[construct], seed))
                src = "arm_b"
            else:
                b = per_seed.get((p3["name"], seed))
                src = "p3"
            if b is None:
                continue
            n_pairs += 1
            for m in METRICS:
                if a.get(m) is None or b.get(m) is None:
                    continue
                d = a[m] - b[m]
                swap[(tf, m)].append(d)
                rows.append({"kind": "swap_pair", "tf": tf, "construct": construct,
                             "metric": m, "seed": seed, "unswapped_from": src,
                             "swapped": round(a[m], 5), "unswapped": round(b[m], 5),
                             "delta": round(d, 5)})
        # seed-to-seed spread of the UNSWAPPED construct, same metric
        seeds = [s for s in p3["seeds"].split(",")]
        for m in METRICS:
            vals = [per_seed.get((p3["name"], s), {}).get(m) for s in seeds]
            vals = [v for v in vals if v is not None]
            for x, y in combinations(vals, 2):
                seedpair[(tf, m)].append(x - y)

    if not rows:
        sys.exit("no swapped/unswapped pairs at matched seeds yet; the SS run "
                 "may still be folding")

    print(f"matched swapped/unswapped seed pairs: {n_pairs}")
    print("\nStrand-order effect vs seed-to-seed spread, same metric, same TF")
    print(f"  {'TF':<13} {'metric':<20} {'n':>3} {'|d| swap':>9} {'|d| seed':>9} "
          f"{'ratio':>6} {'p':>7}")
    summary = []
    for (tf, m) in sorted(swap):
        ds, dd = swap[(tf, m)], seedpair.get((tf, m), [])
        if not ds:
            continue
        a = st.mean([abs(x) for x in ds])
        b = st.mean([abs(x) for x in dd]) if dd else None
        ratio = (a / b) if (b and b > 0) else None
        p = None
        if len(ds) >= 2:
            try:
                _, p, _ = st.wilcoxon_signed_rank(ds[:20])
            except ValueError:
                p = None
        print(f"  {tf:<13} {m:<20} {len(ds):>3} {a:>9.4f} "
              + (f"{b:>9.4f}" if b is not None else f"{'-':>9}")
              + (f" {ratio:>6.2f}" if ratio else f" {'-':>6}")
              + (f" {p:>7.4f}" if p is not None else f" {'-':>7}"))
        summary.append({"kind": "summary", "tf": tf, "construct": "ALL",
                        "metric": m, "seed": "", "unswapped_from": "",
                        "swapped": round(a, 5),
                        "unswapped": (round(b, 5) if b is not None else ""),
                        "delta": (round(ratio, 4) if ratio else ""),
                        })

    # ladder spread on the SERVER folds, for the comparison that matters
    if SUMMARY.exists():
        print("\nThe floor against the signal: mean |d| from a strand swap vs the "
              "full server ladder spread (interface ipTM)")
        lad = defaultdict(lambda: defaultdict(list))
        with SUMMARY.open() as fh:
            for r in csv.DictReader(fh):
                if r.get("is_replicate") == "yes" or r.get("batch") != "2":
                    continue
                if r.get("construct_class") not in ("cognate", "graded"):
                    continue
                v = fnum(r.get("iptm_protein_dna"))
                if v is not None:
                    lad[r["tf"]][r["label"]].append(v)
        for tf in sorted(lad):
            means = [st.mean(v) for v in lad[tf].values()]
            spread = max(means) - min(means)
            sw = st.mean([abs(x) for x in swap.get((tf, "iptm"), [])]) or None
            verdict = ("ladder below the floor" if sw and spread <= sw
                       else "ladder clears the floor" if sw else "no swap data")
            print(f"  {tf:<13} ladder spread {spread:.4f}   swap floor "
                  + (f"{sw:.4f}   {verdict}" if sw else f"{'-':>6}   {verdict}"))
            summary.append({"kind": "ladder_vs_floor", "tf": tf,
                            "construct": "ALL", "metric": "iptm_protein_dna",
                            "seed": "", "unswapped_from": "",
                            "swapped": (round(sw, 5) if sw else ""),
                            "unswapped": round(spread, 5), "delta": verdict})

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "kind", "tf", "construct", "metric", "seed", "unswapped_from",
            "swapped", "unswapped", "delta"])
        w.writeheader()
        w.writerows(rows + summary)
    print(f"\nstrand_order.tsv  {len(rows) + len(summary)} rows")


if __name__ == "__main__":
    main()
