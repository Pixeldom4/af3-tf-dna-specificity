#!/usr/bin/env python3
"""
Score local AlphaFold 3 outputs in place and emit one compact TSV.

Runs ON the EC2 host rather than downloading the folds: a single sample is
~0.4 MB of mmCIF plus ~1.7 MB of confidences, and the P3/SS run produces
~4000 samples, so scoring here and fetching one TSV moves megabytes instead
of gigabytes.

Metrics per (job, seed, sample), all computed by the SAME code the server
folds go through:
  * iptm / ptm / ranking_score / fraction_disordered / has_clash
      from summary_confidences.json
  * the P1 family (major-groove base-edge H-bond fraction, groove width,
      Arg insertion)            via scripts/03_base_edge_contacts.score_model
  * the P2 family (actifpTM, interface PAE)
      via the helpers in scripts/02_actifptm

Chain kinds come from the job's OWN input JSON, which carries an explicit
"id" per entity, so no chain-ordering heuristic is needed here (unlike the
server outputs, where order has to be inferred from entity type).

Idempotent: rows already in the output TSV are kept and their samples are
skipped, so this can be run repeatedly while folding continues.

Usage (inside the alphafold3 image, which already has numpy):
  python3 score_local_folds.py --out /opt/p3_metrics.tsv \
      --root /opt/p3_out --jobs /opt/p3_in/jobs
"""
import argparse
import csv
import glob
import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import numpy as np

import mmcif                                          # noqa: E402
import importlib
_p1 = importlib.import_module("03_base_edge_contacts")
_p2 = importlib.import_module("02_actifptm")

SAMPLE_RE = re.compile(r"seed-(\d+)_sample-(\d+)$")
FIELDS = [
    "job", "seed", "sample", "iptm", "ptm", "ranking_score",
    "fraction_disordered", "has_clash", "n_tokens",
    "p1_major_edge_frac", "major_edge_hbonds", "minor_edge_hbonds",
    "backbone_contacts", "total_contacts", "bases_read_major",
    "arg_minor_inserted", "minor_width_min", "minor_width_mean",
    "iptm_recomp", "actifptm", "ifptm_topk",
    "pae_iface_mean", "pae_iface_cw", "pae_iface_best",
    "contact_prob_max", "n_pairs_cp_gt_half",
]


def chain_kinds_from_input(path):
    """chain id -> 'protein' | 'dna' | 'other', read from the job definition."""
    job = json.loads(open(path).read())
    if isinstance(job, list):
        job = job[0]
    out = {}
    for e in job["sequences"]:
        k = next(iter(e))
        v = e[k]
        ids = v["id"] if isinstance(v.get("id"), list) else [v.get("id")]
        kind = "protein" if k == "protein" else ("dna" if k == "dna" else "other")
        for cid in ids:
            out[cid] = kind
    return out


def p2_for(conf_path, kinds, conv="all"):
    c = json.loads(open(conf_path).read())
    pae = np.asarray(c["pae"], dtype=np.float64)
    cp = np.asarray(c["contact_probs"], dtype=np.float64)
    tok = np.asarray(c["token_chain_ids"])
    n = pae.shape[0]
    k = np.array([kinds.get(t, "other") for t in tok])
    p, d = k == "protein", k == "dna"
    if not p.any() or not d.any():
        return {}, n
    n_eff = n if conv == "all" else int(p.sum() + d.sum())
    f = _p2.tm_terms(pae, _p2.d0(n_eff))
    iptm_recomp = max(f[np.ix_(p, d)].mean(axis=1).max(),
                      f[np.ix_(d, p)].mean(axis=1).max())
    actif, topk, cpmax, ncontact = _p2.weighted_scores(pae, cp, p, d, n_eff)
    pmean, pcw, pbest = _p2.pae_scores(pae, cp, p, d)
    return {
        "iptm_recomp": round(float(iptm_recomp), 5),
        "actifptm": round(actif, 5),
        "ifptm_topk": round(topk, 5),
        "pae_iface_mean": round(pmean, 4),
        "pae_iface_cw": round(pcw, 4),
        "pae_iface_best": round(pbest, 4),
        "contact_prob_max": round(cpmax, 5),
        "n_pairs_cp_gt_half": int(ncontact),
    }, n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--root", action="append", required=True)
    ap.add_argument("--jobs", action="append", required=True,
                    help="directory holding the job JSONs, searched recursively")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()

    inputs = {}
    for jd in args.jobs:
        for p in glob.glob(os.path.join(jd, "**", "*.json"), recursive=True):
            inputs.setdefault(os.path.basename(p)[:-5], p)

    done = set()
    rows = []
    if os.path.exists(args.out):
        with open(args.out) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                done.add((r["job"], r["seed"], r["sample"]))
                rows.append(r)

    todo = []
    for root in args.root:
        for job in sorted(os.listdir(root)):
            jd = os.path.join(root, job)
            if not os.path.isdir(jd):
                continue
            for sub in sorted(os.listdir(jd)):
                m = SAMPLE_RE.search(sub)
                if not m:
                    continue
                if (job, m.group(1), m.group(2)) in done:
                    continue
                todo.append((job, m.group(1), m.group(2), os.path.join(jd, sub)))
    if args.limit:
        todo = todo[: args.limit]
    print(f"{len(done)} rows already scored, {len(todo)} samples to do", flush=True)

    kinds_cache, n_err = {}, 0
    for i, (job, seed, sample, sd) in enumerate(todo, 1):
        if job not in kinds_cache:
            ip = inputs.get(job)
            if ip is None:
                print(f"  SKIP {job}: no input JSON found", flush=True)
                kinds_cache[job] = None
            else:
                kinds_cache[job] = chain_kinds_from_input(ip)
        kinds = kinds_cache[job]
        if kinds is None:
            continue

        cif = glob.glob(os.path.join(sd, "*_model.cif"))
        summ = glob.glob(os.path.join(sd, "*_summary_confidences.json"))
        conf = glob.glob(os.path.join(sd, "*_confidences.json"))
        conf = [c for c in conf if "summary" not in os.path.basename(c)]
        if not (cif and summ and conf):
            print(f"  SKIP {job} {seed}/{sample}: incomplete output", flush=True)
            continue
        row = {"job": job, "seed": seed, "sample": sample}
        try:
            s = json.loads(open(summ[0]).read())
            for k_out, k_in in (("iptm", "iptm"), ("ptm", "ptm"),
                                ("ranking_score", "ranking_score"),
                                ("fraction_disordered", "fraction_disordered"),
                                ("has_clash", "has_clash")):
                v = s.get(k_in)
                row[k_out] = "" if v is None else v
            row.update(_p1.score_model(cif[0]) or {})
            p2, ntok = p2_for(conf[0], kinds)
            row["n_tokens"] = ntok
            row.update(p2)
        except Exception as exc:                       # noqa: BLE001
            n_err += 1
            print(f"  ERROR {job} {seed}/{sample}: {exc}", flush=True)
            continue
        rows.append(row)
        if i % 100 == 0:
            print(f"  {i}/{len(todo)}", flush=True)

    tmp = args.out + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=FIELDS, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, args.out)
    jobs = len({r["job"] for r in rows})
    seeds = len({(r["job"], r["seed"]) for r in rows})
    print(f"wrote {args.out}: {len(rows)} samples, {seeds} job-seeds, {jobs} jobs, "
          f"{n_err} errors")


if __name__ == "__main__":
    main()
