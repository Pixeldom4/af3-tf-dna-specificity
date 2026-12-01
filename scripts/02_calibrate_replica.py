#!/usr/bin/env python3
"""
Does the local replica reproduce the AlphaFold Server?

The replica (arm_b) reuses the server's own MSAs and templates, so if the
public AF3 checkpoint is the model the server runs, confidences should agree.
Whether they do is the precondition for pooling locally-folded constructs with
server folds.

HOW SAMPLES ARE PAIRED, and why it matters
------------------------------------------
Each job yields 5 diffusion samples from ONE seed. The server returns them
RANKED (model_0 is its best), while local AF3 writes them in GENERATION order
(sample-0 is simply the first). Pairing by index therefore compares different
samples and manufactures disagreement: doing so inflates mean |d ipTM| from
0.0097 to 0.0162 and produces spurious outliers up to 0.12.

So this compares distributions, three ways:
  mean    the 5-sample mean, the stable summary
  best    max over samples, which is what a ranked server exposes first
  sorted  samples sorted within each job, then paired rank-for-rank

PRECISION LIMIT: the server publishes confidences to 2 decimal places, so
agreement can never be shown tighter than +/-0.01. A difference of 0.000 means
"equal at the precision the server publishes", not bitwise identity.

Results are reported PER PROTEIN and STRATIFIED BY SERVER CONFIDENCE, never
pooled alone. Calibration depth is very uneven (Zif268 13 constructs,
LambdacI 1), MSA depth spans two orders of magnitude, and agreement degrades
on low-confidence predictions. A single pooled number hides all three.

Usage: 02_calibrate_replica.py <replica_metrics.tsv> [--out <tsv>]
"""
import csv
import glob
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "af3_results"
MANIFEST = ROOT / "data" / "jobs" / "replica" / "manifest.tsv"
OUT_DEFAULT = ROOT / "results" / "tables" / "replica_calibration.tsv"
METRICS = ("iptm", "ptm", "ranking_score")
# Below this server ipTM the prediction is ambiguous and the sampler is not
# expected to be reproducible. Chosen to separate the scrambled / swapped-site
# controls from the cognate and point-mutant constructs.
LOWCONF = 0.60


def load_replica(path):
    per_job = defaultdict(lambda: defaultdict(list))
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            job = row.get("job", "")
            if not job.startswith("projE_R"):
                continue
            for m in METRICS:
                v = row.get(m)
                if v:
                    try:
                        per_job[job][m].append(float(v))
                    except ValueError:
                        pass
    return per_job


def load_server(server_dir):
    per = defaultdict(list)
    for f in glob.glob(str(RESULTS / server_dir / "*summary_confidences_*.json")):
        try:
            s = json.load(open(f))
        except Exception:
            continue
        for m in METRICS:
            if s.get(m) is not None:
                per[m].append(float(s[m]))
    return per


def summarise(vals):
    return {"mean": statistics.fmean(vals), "best": max(vals),
            "sorted": sorted(vals)}


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    metrics_path = sys.argv[1]
    out_path = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv \
        else OUT_DEFAULT

    replica = load_replica(metrics_path)
    rows = list(csv.DictReader(MANIFEST.open(), delimiter="\t"))
    cal = [r for r in rows if r["arm"] == "arm_b" and r["role"] == "calibration"]

    recs = []
    for r in cal:
        srv = load_server(r["server_dir"])
        rep = replica.get(r["name"], {})
        if "iptm" not in srv or "iptm" not in rep:
            continue
        if len(srv["iptm"]) < 5 or len(rep["iptm"]) < 5:
            continue
        rec = {"construct": r["construct"], "tf": r["tf"], "name": r["name"],
               "group": r["group"]}
        for m in METRICS:
            if m not in srv or m not in rep:
                continue
            s, p = summarise(srv[m]), summarise(rep[m])
            rec[f"srv_{m}_mean"] = s["mean"]
            rec[f"rep_{m}_mean"] = p["mean"]
            rec[f"d_{m}_mean"] = p["mean"] - s["mean"]
            rec[f"d_{m}_best"] = p["best"] - s["best"]
            rec[f"d_{m}_sorted_max"] = max(abs(a - b) for a, b
                                           in zip(s["sorted"], p["sorted"]))
        rec["lowconf"] = rec["srv_iptm_mean"] < LOWCONF
        recs.append(rec)

    if not recs:
        raise SystemExit("no comparable constructs found")

    def block(title, subset, keyfn):
        print(f"\n{title}")
        print(f"  {'key':<16}{'n':>4}{'mean|d|':>10}{'max|d|':>9}"
              f"{'mean|d|best':>13}{'max|d|sort':>12}")
        print("  " + "-" * 62)
        for k in sorted({keyfn(x) for x in subset}, key=str):
            g = [x for x in subset if keyfn(x) == k]
            dm = [abs(x["d_iptm_mean"]) for x in g]
            db = [abs(x["d_iptm_best"]) for x in g]
            ds = [x["d_iptm_sorted_max"] for x in g]
            print(f"  {str(k):<16}{len(g):>4}{statistics.fmean(dm):>10.4f}"
                  f"{max(dm):>9.3f}{statistics.fmean(db):>13.4f}{max(ds):>12.3f}")

    print("REPLICA CALIBRATION: local arm_b vs AlphaFold Server, ipTM")
    print(f"constructs compared: {len(recs)} of {len(cal)} calibration jobs")
    print(f"server publishes 2dp, so 0.01 is the floor of what is measurable")

    block("per protein", recs, lambda x: x["tf"])
    block(f"stratified by server confidence (ipTM {LOWCONF} split)", recs,
          lambda x: "low (<%.2f)" % LOWCONF if x["lowconf"] else "confident")

    allm = [abs(x["d_iptm_mean"]) for x in recs]
    print(f"\noverall mean |d ipTM(mean)| = {statistics.fmean(allm):.4f}, "
          f"max = {max(allm):.3f}")
    within = sum(1 for x in allm if x <= 0.01)
    print(f"constructs agreeing within 0.01: {within}/{len(allm)}")

    print("\nlargest disagreements (by 5-sample mean ipTM):")
    for x in sorted(recs, key=lambda y: -abs(y["d_iptm_mean"]))[:8]:
        tag = " [LOW CONF]" if x["lowconf"] else ""
        print(f"  {x['construct'].replace('projE_B2_',''):<30}"
              f"srv {x['srv_iptm_mean']:.3f}  rep {x['rep_iptm_mean']:.3f}  "
              f"d={x['d_iptm_mean']:+.3f}{tag}")

    prod = [r for r in rows if r["arm"] == "arm_b" and r["role"] == "production"]
    by_tf = defaultdict(int)
    for r in prod:
        by_tf[r["tf"]] += 1
    print("\nproduction folds this calibration is meant to license:")
    for tf in sorted(by_tf):
        n_cal = sum(1 for x in recs if x["tf"] == tf)
        warn = "   <-- thin calibration" if n_cal <= 4 else ""
        print(f"  {tf:<14} production={by_tf[tf]:<3} calibration={n_cal}{warn}")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    cols = sorted({k for r in recs for k in r})
    with out_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(recs)
    print(f"\nwrote {out_path.relative_to(ROOT)} ({len(recs)} rows)")


if __name__ == "__main__":
    main()
