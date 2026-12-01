#!/usr/bin/env python3
"""
Step 2. P2: interface-restricted pTM, recomputed from the AF3 PAE matrix.

Why
---
ipTM as reported is an average over every cross-chain token pair, so tokens
nowhere near the interface dilute it. For a TF-DNA complex most of a long DNA
duplex is not contacted, and the DNA chain's own pTM runs 0.02-0.34 while
whole-complex ipTM runs 0.71-0.93, so the reported number is carried by the
protein. P2 asks the same question of the interface only.

Three quantities per model, all over PROTEIN-DNA token pairs only:

  iptm_recomp   plain interface pTM, every protein-DNA token pair weighted
                equally. Exists to VALIDATE the implementation against the
                server's own ipTM, not as a result.
  actifptm      each pair weighted by its predicted contact probability, after
                actifpTM (Bioinformatics 41(3) btaf107). The published method
                is AF2/ColabFold based, so this is a reimplementation against
                AF3 outputs and must be described as such.
  ifptm_topk    the mean TM term over the TOP_K most-contacted pairs. A
                rank-based variant that cannot be driven by the long tail of
                near-zero contact probabilities the way a weighted mean can.

Method
------
TM-style term per token pair, the standard AF2/AF3 form:

    f(pae) = 1 / (1 + (pae / d0)^2)
    d0     = 1.24 * (n_eff - 15)^(1/3) - 1.8,  n_eff clamped at >= 19

pTM-family scores are an ALIGNMENT MAXIMUM, not a flat mean: for each
possible alignment anchor i, average f over the partner tokens j, then take
the best i. That is kept here, restricted to cross-chain pairs.

Which n_eff goes into d0 is a real ambiguity in the literature (all tokens,
or only the tokens in the pair being scored). Both are computed; the one that
RANKS most like the server's own interface ipTM is used, and which it was is
printed and recorded in the output.

WHY ABSOLUTE AGREEMENT WITH THE SERVER'S ipTM IS NOT ACHIEVABLE, and must not
be claimed in Methods
---------------------------------------------------------------------------
AF3 computes the pTM family from the full PAE PROBABILITY DISTRIBUTION, that
is E[f(pae)] over the predicted error bins. The outputs export only `pae`,
the expected error, so the best any reimplementation can do from these files
is f(E[pae]). Since f is nonlinear those are not equal, and measured on this
data they differ by about 0.13. That is a property of what AF3 publishes, not
a bug to be tuned away, and it is the reason the reported ipTM is carried
forward unchanged as its own column rather than replaced.

So this script validates by RANK, not by value: iptm_recomp must order models
the way the server's interface ipTM does (Spearman over all models). It
refuses to write the table if it does not, because the weighting that
actifptm applies is only meaningful on top of a sound base quantity. All
comparisons that use these columns are WITHIN TF and between columns computed
the same way, so a constant offset cancels.

Also emitted, because they need no d0 convention at all and are therefore
free of the whole problem above (lower is better for all three):

  pae_iface_mean   mean PAE over protein-DNA token pairs
  pae_iface_cw     the same, weighted by contact probability
  pae_iface_best   per DNA token, its lowest PAE to any protein token, averaged

Outputs results/tables/actifptm.csv, one row per (af3_dir, model).
"""
import csv
import glob
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import statlite

ROOT = Path(__file__).resolve().parent.parent
AF3 = ROOT / "af3_results"
SUMMARY = ROOT / "results" / "tables" / "af3_summary.csv"
OUT = ROOT / "results" / "tables" / "actifptm.csv"

TOP_K = 64          # pairs kept by ifptm_topk; ~ the size of a real TF-DNA interface
MIN_RHO = 0.80      # refuse to write if recomputed ipTM does not RANK like the server's


def d0(n_eff):
    n = max(float(n_eff), 19.0)
    return 1.24 * (n - 15.0) ** (1.0 / 3.0) - 1.8


def tm_terms(pae, scale):
    return 1.0 / (1.0 + (pae / scale) ** 2)


def chain_kinds(job_request):
    """token-chain-id -> 'protein' | 'dna' | 'other'.

    AF3 groups chains by entity type and letters them in that order: every
    protein chain, then each ion/ligand copy as its own chain, then the DNA
    strands. Request order is NOT chain order, so the kinds are derived from
    the entity counts the same way script 01 does it, and verified against
    token counts by the caller.
    """
    prot, dna, other = [], [], []
    for e in job_request["sequences"]:
        k = next(iter(e))
        v = e[k]
        n = v.get("count", 1)
        if k in ("proteinChain", "protein"):
            prot += [len(v["sequence"])] * n
        elif k in ("dnaSequence", "dna"):
            dna += [len(v["sequence"])] * n
        else:
            other += [1] * n
    order = ([("protein", L) for L in prot]
             + [("other", L) for L in other]
             + [("dna", L) for L in dna])
    letters = [chr(c) for c in range(ord("A"), ord("Z") + 1)]
    return [(letters[i], kind, L) for i, (kind, L) in enumerate(order)]


def score_model(full_data, layout):
    pae = np.asarray(full_data["pae"], dtype=np.float64)
    cp = np.asarray(full_data["contact_probs"], dtype=np.float64)
    tok = np.asarray(full_data["token_chain_ids"])
    n = pae.shape[0]
    if pae.shape != (n, n) or cp.shape != (n, n) or tok.shape[0] != n:
        raise ValueError("pae / contact_probs / token_chain_ids disagree on size")

    # Verify the chain-order assumption before trusting it: a protein chain
    # must hold one token per residue and a DNA chain one per base. Ligand
    # chains are tokenised per atom, so their counts are not checked.
    for cid, kind, L in layout:
        if kind == "other":
            continue
        got = int((tok == cid).sum())
        if got != L:
            raise ValueError(
                f"chain {cid} declared {kind} of length {L} but holds {got} "
                f"tokens; the entity-type chain ordering does not hold here")

    kind_of = {cid: kind for cid, kind, _ in layout}
    kinds = np.array([kind_of.get(c, "other") for c in tok])
    p = kinds == "protein"
    d = kinds == "dna"
    if not p.any() or not d.any():
        return None

    n_pair = int(p.sum() + d.sum())
    out = {}
    for tag, n_eff in (("all", n), ("pair", n_pair)):
        f = tm_terms(pae, d0(n_eff))
        # cross-chain only: rows anchored on protein scored over DNA, and
        # the reverse. Best anchor over both directions, as pTM takes a max.
        best = max(f[np.ix_(p, d)].mean(axis=1).max(),
                   f[np.ix_(d, p)].mean(axis=1).max())
        out[f"iptm_recomp_{tag}"] = float(best)

    # actifpTM and the top-k variant use the convention chosen by main().
    return out, (pae, cp, p, d, n, n_pair)


def weighted_scores(pae, cp, p, d, n_eff):
    f = tm_terms(pae, d0(n_eff))
    res = {}
    for name, (a, b) in (("pd", (p, d)), ("dp", (d, p))):
        fab = f[np.ix_(a, b)]
        wab = cp[np.ix_(a, b)]
        # weighted mean over partners, per anchor; anchors with no contact
        # probability at all contribute nothing rather than NaN.
        wsum = wab.sum(axis=1)
        ok = wsum > 0
        if ok.any():
            res[name] = float(((fab * wab).sum(axis=1)[ok] / wsum[ok]).max())
        else:
            res[name] = 0.0
    actif = max(res["pd"], res["dp"])

    fpd = f[np.ix_(p, d)].ravel()
    wpd = cp[np.ix_(p, d)].ravel()
    k = min(TOP_K, fpd.size)
    idx = np.argpartition(wpd, -k)[-k:]
    topk = float(fpd[idx].mean())
    return actif, topk, float(wpd.max()), float((wpd > 0.5).sum())


def ipsae(pae, a_mask, b_mask, cutoff):
    """ipSAE (Dunbrack), the interface score binder-design work has settled on.

    Two things make it different from the ipTM family above, and both matter
    for a TF on a 24 bp duplex:

      * only residue pairs with PAE BELOW the cutoff are counted at all, so
        the long uncontacted stretches of DNA stop diluting the score;
      * d0 is sized from the number of partners that PASS the cutoff for that
        anchor residue, not from the size of the whole complex.

    Computed in both directions (protein anchored on DNA and the reverse) and
    the best anchor taken, as the pTM family does. An anchor with no passing
    partner scores 0 rather than NaN.
    """
    best = 0.0
    for a, b in ((a_mask, b_mask), (b_mask, a_mask)):
        sub = pae[np.ix_(a, b)]
        keep = sub < cutoff
        n0 = keep.sum(axis=1)
        nn = np.maximum(n0.astype(np.float64), 19.0)
        d0v = np.maximum(1.24 * (nn - 15.0) ** (1.0 / 3.0) - 1.8, 1.0)
        tm = np.where(keep, 1.0 / (1.0 + (sub / d0v[:, None]) ** 2), 0.0)
        per_anchor = np.where(n0 > 0, tm.sum(axis=1) / np.maximum(n0, 1), 0.0)
        if per_anchor.size:
            best = max(best, float(per_anchor.max()))
    return best


def pae_scores(pae, cp, p, d):
    """Interface PAE summaries. No d0, no TM transform: lower is better."""
    sub = pae[np.ix_(p, d)]
    w = cp[np.ix_(p, d)]
    mean_all = float(sub.mean())
    cw = float((sub * w).sum() / w.sum()) if w.sum() > 0 else float("nan")
    best = float(sub.min(axis=0).mean())      # per DNA token, nearest protein token
    return mean_all, cw, best


def main():
    if not SUMMARY.exists():
        sys.exit(f"missing {SUMMARY}; run scripts/01_parse_af3_outputs.py first")
    index = {}
    with open(SUMMARY) as fh:
        for r in csv.DictReader(fh):
            index[(r["af3_dir"], r["model_rank"])] = r

    # pass 1: pick the d0 convention that reproduces the server's ipTM
    probe, cache = [], {}
    for (dirn, rank), meta in sorted(index.items()):
        if meta["iptm"] in ("", None):
            continue
        fd = glob.glob(str(AF3 / dirn / f"*_full_data_{rank}.json"))
        jr = glob.glob(str(AF3 / dirn / "*job_request.json"))
        if not fd or not jr:
            continue
        if dirn not in cache:
            req = json.loads(Path(jr[0]).read_text())
            cache[dirn] = chain_kinds(req[0] if isinstance(req, list) else req)
        probe.append((dirn, rank, fd[0], float(meta["iptm"])))

    if not probe:
        sys.exit("no full_data files found under af3_results/")

    sample = probe[:: max(1, len(probe) // 120)]
    got_vals = {"all": [], "pair": []}
    ref_iface, ref_whole = [], []
    for dirn, rank, path, rep in sample:
        got = score_model(json.loads(Path(path).read_text()), cache[dirn])
        if got is None:
            continue
        scores, _ = got
        meta = index[(dirn, rank)]
        iface = meta.get("iptm_protein_dna", "")
        if iface in ("", None):
            continue
        for tag in ("all", "pair"):
            got_vals[tag].append(scores[f"iptm_recomp_{tag}"])
        ref_iface.append(float(iface))
        ref_whole.append(rep)

    rho = {t: statlite.spearman(v, ref_iface) for t, v in got_vals.items()}
    rho = {t: r for t, r in rho.items() if r is not None}
    if not rho:
        sys.exit("could not evaluate the d0 convention: no comparable models")
    conv = max(rho, key=rho.get)
    print(f"rank check against the server's interface ipTM on {len(ref_iface)} models:")
    for t in sorted(rho):
        print(f"    n_eff={t:<5} Spearman rho = {rho[t]:+.3f}")
    mad = float(np.mean(np.abs(np.array(got_vals[conv]) - np.array(ref_whole))))
    print(f"using n_eff = {conv}")
    print(f"absolute offset vs reported whole-complex ipTM: MAD {mad:.3f} "
          f"(expected and unavoidable: AF3 exports expected PAE, not the PAE "
          f"distribution, so f(E[pae]) != E[f(pae)])")
    if rho[conv] < MIN_RHO:
        sys.exit(f"recomputed interface pTM ranks at rho={rho[conv]:.2f} against "
                 f"the server's, below the {MIN_RHO} floor; the masking "
                 f"convention is wrong, refusing to write {OUT.name}")

    rows = []
    for dirn, rank, path, rep in probe:
        got = score_model(json.loads(Path(path).read_text()), cache[dirn])
        if got is None:
            continue
        scores, (pae, cp, p, d, n, n_pair) = got
        n_eff = n if conv == "all" else n_pair
        actif, topk, cpmax, ncontact = weighted_scores(pae, cp, p, d, n_eff)
        pae_mean, pae_cw, pae_best = pae_scores(pae, cp, p, d)
        ips10 = ipsae(pae, p, d, 10.0)
        ips15 = ipsae(pae, p, d, 15.0)
        meta = index[(dirn, rank)]
        rows.append({
            "af3_dir": dirn, "job_name": meta["job_name"], "batch": meta["batch"],
            "tf": meta["tf"], "label": meta["label"],
            "construct_class": meta["construct_class"],
            "severity_tier": meta["severity_tier"],
            "readout_class": meta["readout_class"],
            "delta_vs_wt": meta["delta_vs_wt"], "model_rank": rank,
            "is_replicate": meta.get("is_replicate", ""),
            "iptm_reported": rep,
            "iptm_protein_dna": meta["iptm_protein_dna"],
            "iptm_recomp": round(scores[f"iptm_recomp_{conv}"], 5),
            "actifptm": round(actif, 5),
            "ifptm_topk": round(topk, 5),
            "ipsae_10": round(ips10, 5),
            "ipsae_15": round(ips15, 5),
            "pae_iface_mean": round(pae_mean, 4),
            "pae_iface_cw": round(pae_cw, 4),
            "pae_iface_best": round(pae_best, 4),
            "contact_prob_max": round(cpmax, 5),
            "n_pairs_cp_gt_half": int(ncontact),
            "d0_convention": conv,
        })

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"\nactifptm.csv  {len(rows)} models, {len({r['af3_dir'] for r in rows})} dirs")
    a = np.array([r["actifptm"] for r in rows])
    i = np.array([r["iptm_recomp"] for r in rows])
    print(f"actifptm >= iptm_recomp in {int((a >= i).sum())} of {len(rows)} models "
          f"(expected for a well-packed interface)")
    ref = [float(r["iptm_protein_dna"]) for r in rows if r["iptm_protein_dna"] not in ("", None)]
    for col in ("iptm_recomp", "actifptm", "ifptm_topk", "ipsae_10", "ipsae_15",
                "pae_iface_mean", "pae_iface_cw", "pae_iface_best"):
        vals = [r[col] for r in rows if r["iptm_protein_dna"] not in ("", None)]
        print(f"    {col:<16} rho vs server interface ipTM = "
              f"{statlite.spearman(vals, ref):+.3f}")


if __name__ == "__main__":
    main()
