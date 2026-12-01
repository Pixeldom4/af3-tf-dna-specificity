#!/usr/bin/env python3
"""
Step 8. How much of AF3's confidence comes from template retrieval?

The server silently rewrote every submission in this project, adding
useStructureTemplate: true to each protein chain, and the templates it
retrieved include same-family protein-DNA complexes (Gcn4 got 1DGC, LexA got
1JHF/1JHH/1JHC, Fis got 1F36/1ETK/1ETQ/1ETW). So no server confidence number
here is template-free, and "AF3 recognises this site" and "AF3 retrieved a
homologous complex and copied its geometry" are not separated by the server
arm alone.

The two local arms separate them, because they differ in exactly one field:

  arm_b  server MSAs + the server's own retrieved templates
  arm_c  server MSAs + "templates": []        (empty list DISABLES search;
                                               omitting the field would mean
                                               search, which is the trap)

Same code, same weights, same seed, same sequences, same MSAs. So arm_b minus
arm_c is the template contribution, paired construct by construct.

Two questions, both answered per TF and never pooled alone:

  1. Does removing templates cost confidence, and how much? If ipTM barely
     moves, the server's confidence is not template-driven and the training
     -set caveat in Discussion can be narrowed to the weights. If it moves a
     lot, every within-ladder comparison on server folds inherits it.

  2. Does removing templates change the STRUCTURE the model builds, as P1
     and the groove geometry see it? A template effect that shows up in
     confidence but not in contacts means something different from one that
     changes both.

Also reported, because it is the cheapest check available on the P1 pipeline:
arm_b vs the SERVER's own P1 on the same construct. Those should agree if
the replica reproduces the server; where they do not, P1 is sensitive to
something the confidences hide.

Inputs  results/tables/replica_metrics_full.tsv  (scripts/ec2/score_local_folds.py)
        data/jobs/replica/manifest.tsv
        results/tables/contacts.csv              (server P1, script 03)
        results/tables/af3_summary.csv           (server confidences, script 01)
Output  results/tables/template_effect.tsv
"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import statlite as st

ROOT = Path(__file__).resolve().parent.parent
MET = ROOT / "results" / "tables" / "replica_metrics_full.tsv"
MAN = ROOT / "data" / "jobs" / "replica" / "manifest.tsv"
CONTACTS = ROOT / "results" / "tables" / "contacts.csv"
SUMMARY = ROOT / "results" / "tables" / "af3_summary.csv"
OUT = ROOT / "results" / "tables" / "template_effect.tsv"

METRICS = ["iptm", "actifptm", "p1_major_edge_frac", "major_edge_hbonds",
           "pae_iface_best", "minor_width_min", "arg_minor_inserted"]


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def main():
    for p in (MET, MAN):
        if not p.exists():
            sys.exit(f"missing {p}")

    man = {r["name"]: r for r in csv.DictReader(MAN.open(), delimiter="\t")}
    # per job, the mean over its 5 diffusion samples
    per_job = defaultdict(lambda: defaultdict(list))
    with MET.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            for m in METRICS:
                v = fnum(r.get(m))
                if v is not None:
                    per_job[r["job"]][m].append(v)
    job_mean = {j: {m: st.mean(v) for m, v in d.items()} for j, d in per_job.items()}

    # pair arm_b with arm_c on the construct they share
    pairs = defaultdict(dict)
    for name, m in man.items():
        if name in job_mean:
            pairs[m["construct"]][m["arm"]] = (name, m)
    paired = {c: v for c, v in pairs.items() if "arm_b" in v and "arm_c" in v}
    print(f"paired constructs: {len(paired)} of {len(pairs)}")

    rows = []
    print("\nTemplate effect, arm_b (templates) minus arm_c (none), per TF")
    print(f"  {'TF':<14} {'n':>3}  " + "  ".join(f"{m[:11]:>11}" for m in METRICS))
    tf_of = {c: v["arm_b"][1]["tf"] for c, v in paired.items()}
    for tf in sorted(set(tf_of.values())):
        cs = [c for c in paired if tf_of[c] == tf]
        cells, store = [], {}
        for m in METRICS:
            d = []
            for c in cs:
                b = job_mean[paired[c]["arm_b"][0]].get(m)
                a = job_mean[paired[c]["arm_c"][0]].get(m)
                if b is not None and a is not None:
                    d.append(b - a)
            store[m] = d
            cells.append(f"{st.median(d):+11.4f}" if d else f"{'-':>11}")
        print(f"  {tf:<14} {len(cs):>3}  " + "  ".join(cells))
        for m in METRICS:
            d = store[m]
            if len(d) < 2:
                continue
            W, p, n = st.wilcoxon_signed_rank(d[:20])
            rows.append({"comparison": "arm_b_minus_arm_c", "tf": tf, "metric": m,
                         "n": len(d), "median_delta": round(st.median(d), 5),
                         "mean_delta": round(st.mean(d), 5),
                         "max_abs_delta": round(max(abs(x) for x in d), 5),
                         "p_exact": round(p, 5) if p is not None else "",
                         "note": f"wilcoxon on n={n}"})

    print("\nPooled across all constructs (reported after the per-TF table, "
          "never instead of it)")
    for m in METRICS:
        d = []
        for c in paired:
            b = job_mean[paired[c]["arm_b"][0]].get(m)
            a = job_mean[paired[c]["arm_c"][0]].get(m)
            if b is not None and a is not None:
                d.append(b - a)
        if not d:
            continue
        higher = sum(1 for x in d if x > 0)
        print(f"  {m:<20} median {st.median(d):+.4f}  mean {st.mean(d):+.4f}  "
              f"templates higher in {higher}/{len(d)}")
        rows.append({"comparison": "arm_b_minus_arm_c", "tf": "POOLED", "metric": m,
                     "n": len(d), "median_delta": round(st.median(d), 5),
                     "mean_delta": round(st.mean(d), 5),
                     "max_abs_delta": round(max(abs(x) for x in d), 5),
                     "p_exact": "", "note": f"templates higher in {higher}/{len(d)}"})

    # --- replica vs server, on P1 and ipTM ---
    if CONTACTS.exists() and SUMMARY.exists():
        srv = defaultdict(lambda: defaultdict(list))
        with CONTACTS.open() as fh:
            for r in csv.DictReader(fh):
                if r.get("is_replicate") == "yes":
                    continue
                for m in ("p1_major_edge_frac", "major_edge_hbonds",
                          "minor_width_min", "arg_minor_inserted"):
                    v = fnum(r.get(m))
                    if v is not None:
                        srv[r["job_name"]][m].append(v)
        with SUMMARY.open() as fh:
            for r in csv.DictReader(fh):
                if r.get("is_replicate") == "yes":
                    continue
                v = fnum(r.get("iptm"))
                if v is not None:
                    srv[r["job_name"]]["iptm"].append(v)

        print("\nReplica arm_b vs the SERVER, same construct, same seed")
        for m in ("iptm", "p1_major_edge_frac", "major_edge_hbonds",
                  "minor_width_min"):
            d, xs, ys = [], [], []
            for c, v in paired.items():
                if c not in srv or m not in srv[c]:
                    continue
                b = job_mean[v["arm_b"][0]].get(m)
                s = st.mean(srv[c][m])
                if b is None or s is None:
                    continue
                d.append(b - s)
                xs.append(b)
                ys.append(s)
            if not d:
                continue
            mad = st.mean([abs(x) for x in d])
            rho = st.spearman(xs, ys)
            print(f"  {m:<20} n={len(d):<3} MAD {mad:.4f}  "
                  f"max |d| {max(abs(x) for x in d):.4f}  rho {rho:+.3f}"
                  if rho is not None else f"  {m:<20} MAD {mad:.4f}")
            rows.append({"comparison": "arm_b_minus_server", "tf": "POOLED",
                         "metric": m, "n": len(d),
                         "median_delta": round(st.median(d), 5),
                         "mean_delta": round(st.mean(d), 5),
                         "max_abs_delta": round(max(abs(x) for x in d), 5),
                         "p_exact": "",
                         "note": f"MAD {mad:.4f}" + (f", rho {rho:+.3f}"
                                                     if rho is not None else "")})

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "comparison", "tf", "metric", "n", "median_delta", "mean_delta",
            "max_abs_delta", "p_exact", "note"])
        w.writeheader()
        w.writerows(rows)
    print(f"\ntemplate_effect.tsv  {len(rows)} rows")


if __name__ == "__main__":
    main()
