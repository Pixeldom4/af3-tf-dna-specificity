#!/usr/bin/env python3
"""
Step 9. P5: interface determinacy, measured as contact reproducibility.

Why this metric exists
----------------------
P1 counted major-groove base-edge contacts and failed: it sits at chance
overall (AUROC 0.510) and BELOW chance on four of six TFs. The reason is
visible in the numbers. Zif268 folded onto the Gcn4 site builds 36.6
major-groove H-bonds against 22.2 on its own site. When recognition fails,
AlphaFold does not build fewer base contacts, it builds MORE: a promiscuous
polar clamp rather than a defined readout.

So contact COUNT is the wrong axis. What should separate specific from
non-specific recognition is whether the model puts the same contacts in the
same places every time.

The measurement
---------------
Each job returns 5 diffusion samples from one seed. For every sample we take
the SET of contacting (protein residue, DNA base) pairs, then compare the 5
sets pairwise:

    P5 = mean Jaccard index over all 10 sample pairs
       = mean |A n B| / |A u B|

A cognate complex should place the same arginine on the same guanine in all 5
samples, giving a high Jaccard. A complex that cannot read the sequence should
shuffle its contacts between samples, giving a low one.

Three properties make this worth reporting next to ipTM rather than instead
of it:

  * It is ORTHOGONAL to ipTM. ipTM is derived from the PAE matrix, which is
    the model's own opinion about one prediction. This is agreement BETWEEN
    independent samples, which the model never sees.
  * It needs no new folds. The 5 samples per job have been treated as a
    nuisance throughout this project; here they are the measurement.
  * It tests the project's actual premise. "Determinacy" is what we claimed
    confidence was really scoring, so measuring determinacy directly is the
    missing control.

Reported at two resolutions, because they answer different questions:
  p5_residue_base   exact (residue, base) pairs. Is the readout identical?
  p5_base_only      which DNA bases are touched at all, ignoring by what.
                    Is the register identical, even if side chains differ?

Known failure mode, stated up front: if AF3's sampler is tight enough that
even a scrambled duplex reproduces its own contacts, P5 saturates and
measures nothing. That outcome is reported rather than tuned away.

Outputs results/tables/determinacy.csv, one row per job.
"""
import csv
import glob
import itertools
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mmcif
import statlite as st

ROOT = Path(__file__).resolve().parent.parent
AF3 = ROOT / "af3_results"
SUMMARY = ROOT / "results" / "tables" / "af3_summary.csv"
OUT = ROOT / "results" / "tables" / "determinacy.csv"

CONTACT_CUT = 4.5          # same cut-off as P1's denominator, for comparability


def contact_sets(path):
    """Return (residue-base pairs, bases touched) for one model."""
    atoms = mmcif.read_atoms(path)
    kinds = mmcif.classify_chains(atoms)
    protein = [a for a in atoms if kinds.get(a.chain) == "protein" and a.element != "H"]
    dna = [a for a in atoms if kinds.get(a.chain) == "dna" and a.element != "H"]
    if not protein or not dna:
        return None, None

    # uniform grid, as in script 03: an all-pairs scan over 585 models is slow
    cell = CONTACT_CUT
    grid = defaultdict(list)
    for p in protein:
        grid[tuple(int(c // cell) for c in p.xyz)].append(p)

    pairs, bases = set(), set()
    for d in dna:
        kx, ky, kz = (int(c // cell) for c in d.xyz)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for p in grid.get((kx + dx, ky + dy, kz + dz), ()):
                        if (sum((a - b) ** 2 for a, b in zip(p.xyz, d.xyz))
                                <= CONTACT_CUT ** 2):
                            pairs.add(((p.chain, p.res_seq), (d.chain, d.res_seq)))
                            bases.add((d.chain, d.res_seq))
    return pairs, bases


def jaccard(a, b):
    u = len(a | b)
    return len(a & b) / u if u else None


def main():
    if not SUMMARY.exists():
        sys.exit(f"missing {SUMMARY}; run scripts/01_parse_af3_outputs.py first")

    meta, ranks = {}, defaultdict(list)
    with SUMMARY.open() as fh:
        for r in csv.DictReader(fh):
            meta.setdefault(r["af3_dir"], r)
            ranks[r["af3_dir"]].append(r["model_rank"])

    rows = []
    for i, (d, rr) in enumerate(sorted(ranks.items()), 1):
        sets_rb, sets_b = [], []
        for rank in sorted(rr):
            cif = glob.glob(str(AF3 / d / f"*_model_{rank}.cif"))
            if not cif:
                continue
            rb, b = contact_sets(cif[0])
            if rb is None:
                continue
            sets_rb.append(rb)
            sets_b.append(b)
        if len(sets_rb) < 2:
            continue
        j_rb = [jaccard(a, b) for a, b in itertools.combinations(sets_rb, 2)]
        j_b = [jaccard(a, b) for a, b in itertools.combinations(sets_b, 2)]
        j_rb = [x for x in j_rb if x is not None]
        j_b = [x for x in j_b if x is not None]
        if not j_rb:
            continue
        m = meta[d]
        rows.append({
            "af3_dir": d, "job_name": m["job_name"], "batch": m["batch"],
            "tf": m["tf"], "label": m["label"],
            "construct_class": m["construct_class"],
            "severity_tier": m["severity_tier"],
            "readout_class": m["readout_class"],
            "delta_vs_wt": m["delta_vs_wt"], "n_mut": "",
            "is_replicate": m.get("is_replicate", ""),
            "n_models": len(sets_rb),
            "p5_residue_base": round(st.mean(j_rb), 5),
            "p5_base_only": round(st.mean(j_b), 5) if j_b else "",
            "p5_sd": round(st.sd(j_rb), 5) if len(j_rb) > 1 else "",
            "mean_contacts": round(st.mean([len(s) for s in sets_rb]), 2),
            "iptm": m["iptm"], "iptm_protein_dna": m["iptm_protein_dna"],
        })
        if i % 25 == 0:
            print(f"  {i}/{len(ranks)} directories", flush=True)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\ndeterminacy.csv  {len(rows)} jobs")

    # quick read, so a dead metric is obvious immediately rather than after
    # it has been wired through the evaluation
    live = [r for r in rows if r["is_replicate"] != "yes"]
    site = [r["p5_residue_base"] for r in live
            if r["construct_class"] in ("cognate", "crystal", "graded")]
    non = [r["p5_residue_base"] for r in live
           if r["construct_class"] in ("scrambled", "random", "swapped",
                                       "dinuc_shuffled")]
    print(f"\n  site      mean P5 {st.mean(site):.4f}  (n={len(site)})")
    print(f"  non-site  mean P5 {st.mean(non):.4f}  (n={len(non)})")
    a, _, _, _ = st.auroc(site, non)
    print(f"  pooled AUROC {a:.3f}  (within-TF AUROC is what script 05 reports)")
    lo, hi = min(r["p5_residue_base"] for r in live), max(
        r["p5_residue_base"] for r in live)
    print(f"  range {lo:.3f} to {hi:.3f}")
    if hi - lo < 0.05:
        print("  WARNING: P5 is flat across every construct, so the sampler "
              "reproduces its contacts regardless of sequence and this metric "
              "measures nothing.")


if __name__ == "__main__":
    main()
