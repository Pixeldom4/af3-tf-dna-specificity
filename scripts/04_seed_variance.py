#!/usr/bin/env python3
"""
Step 4. P3: seed variance, and whether it is distinguishable from sampler noise.

P3's hypothesis, stated before looking: a sequence the protein does not
actually bind should be LESS determinate, so predictions of it should move
more from seed to seed than predictions of the cognate site. If that holds,
spread is a specificity signal that confidence itself does not provide.

Why this needs its own folds
----------------------------
No server fold in this project can answer it. The AlphaFold Server is a
deterministic function of (sequences, seed): the same job submitted twice on
two different accounts hours apart returned bit-identical confidences. And
the 5 models a job returns are 5 DIFFUSION SAMPLES from ONE seed, not 5
seeds. So seed spread requires distinct values in modelSeeds, which is what
the local P3 run supplies (4 extra seeds per construct, 5 samples each).

The decomposition that makes or breaks P3
-----------------------------------------
Two sources of spread are separated here, because conflating them would let
ordinary sampler jitter be reported as a specificity signal:

  sd_within   spread across the 5 diffusion samples of ONE seed, averaged
              over seeds. Pure sampler noise.
  sd_between  spread of the 5 per-seed MEANS. This is P3.

If sd_between is not materially larger than sd_within / sqrt(5) then the
seed adds nothing beyond sampling, and P3 is dead regardless of how it
correlates with anything. That ratio is reported first, per metric, before
any specificity claim is made.

A second floor applies on top: the replica arm reproduces the server's ipTM
to a mean absolute difference of ~0.008 (0.007 above server ipTM 0.60, 0.043
below it), so spread smaller than that is not interpretable as a property of
the sequence at all. REPLICA_FLOOR records it.

Tests, each within TF and each reported with an exact or permutation p:
  1. cognate vs non-cognate: is sd_between higher for the non-binding
     controls (scrambled / GC-matched / swapped site / dinucleotide shuffle)?
     Paired by TF, Wilcoxon signed-rank.
  2. graded ladder: does sd_between rise as the site gets worse? Spearman
     against PWM log-odds delta where a PWM exists, else mutation count.
  3. the same two tests on the MEAN of each metric, so P3's spread can be
     compared against what the plain metric already does on the same folds.

Inputs  results/tables/local_metrics.tsv   (scripts/ec2/score_local_folds.py)
        data/jobs/p3_strand/manifest.tsv
        data/panel/sets/batch2_all.tsv
Outputs results/tables/seed_variance.csv        per construct and metric
        results/tables/seed_variance_tests.tsv  the tests above
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import statlite as st

ROOT = Path(__file__).resolve().parent.parent
METRICS = ROOT / "results" / "tables" / "local_metrics.tsv"
MANIFEST = ROOT / "data" / "jobs" / "p3_strand" / "manifest.tsv"
BATCH2 = ROOT / "data" / "panel" / "sets" / "batch2_all.tsv"
OUT = ROOT / "results" / "tables" / "seed_variance.csv"
OUT_TESTS = ROOT / "results" / "tables" / "seed_variance_tests.tsv"

REPLICA_FLOOR = 0.008        # mean |d ipTM| replica vs server, all 82 constructs
REPLICA_FLOOR_LOWCONF = 0.043   # the same below server ipTM 0.60

# Metrics carried through P3. Each is (column, higher_is_better).
TRACKED = [
    ("iptm", True),
    ("actifptm", True),
    ("iptm_recomp", True),
    ("p1_major_edge_frac", True),
    ("pae_iface_best", False),
    ("minor_width_min", None),
]
NONCOGNATE = {"scrambled", "random", "swapped", "dinuc_shuffled"}


def read_tsv(path, comment="#"):
    with open(path) as fh:
        return list(csv.DictReader(
            (l for l in fh if not l.startswith(comment)), delimiter="\t"))


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def main():
    if not METRICS.exists():
        sys.exit(f"missing {METRICS}\n"
                 f"Fetch it from the EC2 run first, e.g.\n"
                 f"  aws s3 cp s3://csb471-af3-217113048582/p3/p3_metrics.tsv "
                 f"{METRICS}")

    man = {r["name"]: r for r in read_tsv(MANIFEST)}
    # Keyed on the label with "+" normalised to "_": the design table writes
    # multi-substitution labels as C1A+A5C, while job names must use "_"
    # because the server rejects "+" in a name.
    design = {}
    for r in read_tsv(BATCH2):
        design[(r["tf"], r["label"])] = r
        design[(r["tf"], r["label"].replace("+", "_"))] = r

    # (job) -> seed -> list of per-sample values, per metric
    vals = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))
    for r in read_tsv(METRICS):
        job = r["job"]
        if job not in man:
            continue                      # arm_b / arm_c rows live in their own table
        for col, _ in TRACKED:
            v = fnum(r.get(col))
            if v is not None:
                vals[job][col][r["seed"]].append(v)

    if not vals:
        sys.exit(f"{METRICS} holds no rows matching {MANIFEST}")

    rows = []
    for job, per_metric in sorted(vals.items()):
        m = man[job]
        if m["kind"] != "p3":
            continue                      # strand-swap jobs are analysed by 07
        # Resolve the construct class through the SAME label the rest of this
        # script uses. Splitting the job name by hand gets it wrong for the
        # multi-token labels (site_of_Zif268_EGR1, T3A_A5C_C6A).
        if m["group"] == "dinuc_shuffled":
            cls = "dinuc_shuffled"
        elif m["group"] == "crystal":
            cls = "crystal"
        else:
            cls = design.get((m["tf"], _label_of(m)), {}).get("class", "")
            if not cls:
                raise SystemExit(
                    f"no design row for {m['tf']} / {_label_of(m)}; the label "
                    f"derived from {m['construct']!r} does not match "
                    f"batch2_all.tsv")
        for col, _ in TRACKED:
            per_seed = per_metric.get(col, {})
            seed_means = [st.mean(v) for v in per_seed.values() if v]
            within = [st.sd(v) for v in per_seed.values() if len(v) > 1]
            if len(seed_means) < 2:
                continue
            d = design.get((m["tf"], _label_of(m)), {})
            rows.append({
                "job": job, "kind": m["kind"], "tf": m["tf"],
                "group": m["group"], "construct": m["construct"],
                "label": _label_of(m), "construct_class": cls,
                "metric": col,
                "n_seeds": len(seed_means),
                "n_samples": sum(len(v) for v in per_seed.values()),
                "mean": round(st.mean(seed_means), 5),
                "sd_between_seeds": round(st.sd(seed_means), 5),
                "sd_within_seed": (round(st.mean(within), 5) if within else ""),
                "delta_vs_wt": d.get("delta_vs_wt", ""),
                "n_mut": d.get("n_mut", ""),
                "severity_tier": d.get("severity_tier", ""),
                "readout_class": d.get("readout_class", ""),
            })

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"seed_variance.csv  {len(rows)} rows, "
          f"{len({r['job'] for r in rows})} constructs")

    tests = []

    # --- 0. is seed spread even distinguishable from sampler noise? ---
    print("\nIs the seed a real source of variation?")
    print("  sd_between is the spread of per-seed means; if the seed did")
    print("  nothing, it would sit near sd_within/sqrt(5).")
    for col, _ in TRACKED:
        sub = [r for r in rows if r["metric"] == col and r["sd_within_seed"] != ""]
        if not sub:
            continue
        between = [r["sd_between_seeds"] for r in sub]
        expect = [r["sd_within_seed"] / (r["n_samples"] / r["n_seeds"]) ** 0.5
                  for r in sub]
        ratio = st.median([b / e for b, e in zip(between, expect) if e > 0])
        d = [b - e for b, e in zip(between, expect)]
        W, p, n = st.wilcoxon_signed_rank(d[:20])
        print(f"  {col:<20} median sd_between/expected = {ratio:.2f}  "
              f"(n={len(sub)}, Wilcoxon on first {n}: p={p:.4f})"
              if p is not None else f"  {col:<20} ratio {ratio:.2f}")
        tests.append({"test": "seed_vs_sampler", "metric": col, "tf": "ALL",
                      "n": len(sub), "stat": round(ratio, 4),
                      "p": (round(p, 5) if p is not None else ""),
                      "note": "median ratio of sd_between to sd_within/sqrt(k)"})

    # --- 1. cognate vs non-cognate, paired by TF ---
    print("\nP3 as a discriminator: sd_between, cognate vs non-cognate, per TF")
    for col, _ in TRACKED:
        deltas, detail = [], []
        for tf in sorted({r["tf"] for r in rows}):
            sub = [r for r in rows if r["tf"] == tf and r["metric"] == col]
            cog = [r["sd_between_seeds"] for r in sub
                   if r["construct_class"] in ("cognate", "crystal")]
            non = [r["sd_between_seeds"] for r in sub
                   if r["construct_class"] in NONCOGNATE]
            if not cog or not non:
                continue
            deltas.append(st.mean(non) - st.mean(cog))
            detail.append(f"{tf} {st.mean(cog):.4f}/{st.mean(non):.4f}")
        if len(deltas) < 3:
            continue
        W, p, n = st.wilcoxon_signed_rank(deltas)
        higher = sum(1 for d in deltas if d > 0)
        print(f"  {col:<20} non-cognate spread higher in {higher}/{len(deltas)} TFs, "
              f"median delta {st.median(deltas):+.4f}, p={p:.4f}")
        tests.append({"test": "p3_cognate_vs_noncognate", "metric": col,
                      "tf": "paired", "n": len(deltas),
                      "stat": round(st.median(deltas), 5),
                      "p": round(p, 5) if p is not None else "",
                      "note": f"{higher}/{len(deltas)} TFs; " + "; ".join(detail)})

    # --- 2. graded ladder, within TF ---
    print("\nP3 vs site quality within the graded ladder (positive rho = spread "
          "rises as the site gets worse)")
    for col, _ in TRACKED:
        rhos = []
        for tf in sorted({r["tf"] for r in rows}):
            sub = [r for r in rows if r["tf"] == tf and r["metric"] == col
                   and r["construct_class"] in ("cognate", "graded")]
            x, y = [], []
            for r in sub:
                gt = _ground_truth(r)
                if gt is None:
                    continue
                x.append(gt)
                y.append(r["sd_between_seeds"])
            rho = st.spearman(x, y)
            if rho is None:
                continue
            rhos.append((tf, rho, len(x)))
        if not rhos:
            continue
        pooled, k = st.fisher_z_mean([r for _, r, _ in rhos])
        print(f"  {col:<20} " + "  ".join(f"{t}:{r:+.2f}(n={n})" for t, r, n in rhos)
              + f"   Fisher-z mean {pooled:+.3f}")
        tests.append({"test": "p3_vs_site_quality", "metric": col, "tf": "fisher_z",
                      "n": k, "stat": round(pooled, 4), "p": "",
                      "note": "; ".join(f"{t}={r:+.3f}(n={n})" for t, r, n in rhos)})

    with open(OUT_TESTS, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t",
                           fieldnames=["test", "metric", "tf", "n", "stat", "p", "note"])
        w.writeheader()
        w.writerows(tests)
    print(f"\nseed_variance_tests.tsv  {len(tests)} tests")
    print(f"\nInterpretation floors: spread below {REPLICA_FLOOR} ipTM is within "
          f"replica-vs-server disagreement\n  (below {REPLICA_FLOOR_LOWCONF} for "
          f"constructs with server ipTM < 0.60) and is not a property of the "
          f"sequence.")


def _label_of(m):
    c = m["construct"]
    if m["group"] == "dinuc_shuffled":
        return c
    for pref in ("projE_B2_", "projE_B1_"):
        if c.startswith(pref):
            c = c[len(pref):]
            break
    tf = m["tf"]
    if c.startswith(tf + "_"):
        return c[len(tf) + 1:]
    return c.split("_", 1)[-1] if "_" in c else c


def _ground_truth(r):
    """Site quality, signed so LARGER means a WORSE site.

    PWM log-odds delta where the TF has a PWM (delta_vs_wt is <= 0, so it is
    negated), else mutation count. Returns None when neither is available.
    """
    d = fnum(r.get("delta_vs_wt"))
    if d is not None:
        return -d
    n = fnum(r.get("n_mut"))
    return n


if __name__ == "__main__":
    main()
