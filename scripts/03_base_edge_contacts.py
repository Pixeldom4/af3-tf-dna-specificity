#!/usr/bin/env python3
"""
Step 3. P1, the direct-readout metric. Base-edge contacts from the mmCIF.

Why this metric exists: batch 2 showed that ipTM, whole-complex and
interface-restricted alike, is flat across a graded ladder of single, double
and triple substitutions, and sometimes rises as the site gets worse. A
confidence score that cannot rank a one-base change is not a specificity
readout. P1 does not ask how confident the model is, it asks what the model
physically built: how much of the protein-DNA interface is hydrogen bonds to
base edges in the major groove, which is where base identity can actually be
read.

Definition
----------
    P1 = major-groove base-edge H-bonds / all protein-DNA heavy-atom contacts

The denominator matters. Without it P1 just tracks interface size, so a
bigger protein or a longer duplex would score higher for free.

An H-bond here is a protein side-chain N or O within HBOND_CUT (3.5 A) of a
base-edge N or O. Heavy atoms only, because AF3 writes no hydrogens, so
geometry is distance only with no angle term. That is a real limitation and
it is stated rather than papered over: this counts H-bond-compatible
contacts, not H-bonds verified by geometry.

Protein backbone N and O are excluded from the numerator. A backbone amide
contacting a base edge is possible but backbone contacts mostly read shape
and phosphate position, not base identity, and including them blurs exactly
the distinction the metric is built to make.

Also recorded, as separate columns for the Fis and indirect-readout story
    minor_edge_hbonds    the same count for minor-groove base edges
    backbone_contacts    protein to DNA phosphate and sugar
    arg_minor_inserted   Arg guanidinium N within ARG_CUT of a minor-groove
                         base edge, the canonical indirect-readout signature
    minor_width_min      narrowest minor groove, phosphate-to-phosphate proxy

Outputs results/tables/contacts.csv, one row per (af3_dir, model).
"""

import csv
import glob
import json
import math
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import mmcif  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
AF3 = ROOT / "af3_results"
OUT = ROOT / "results" / "tables"
SUMMARY = OUT / "af3_summary.csv"

HBOND_CUT = 3.5      # heavy-atom donor/acceptor distance
CONTACT_CUT = 4.5    # any protein/DNA heavy-atom pair, the denominator
ARG_CUT = 4.0        # Arg guanidinium N to minor-groove base edge
PP_RADII = 5.8       # phosphate van der Waals correction, Lavery/Curves+ convention

# Base-edge atoms, split by which groove presents them. Watson-Crick pairing
# atoms are excluded: purine N1 and pyrimidine N3 are buried in the base pair
# and cannot be read by a protein.
MAJOR_EDGE = {
    "DA": {"N6", "N7", "C5"},
    "DG": {"O6", "N7", "C5"},
    "DC": {"N4", "C5"},
    "DT": {"O4", "C5", "C7"},      # C7 is the thymine 5-methyl in AF3 output
}
MINOR_EDGE = {
    "DA": {"N3", "C2"},
    "DG": {"N3", "N2"},
    "DC": {"O2"},
    "DT": {"O2"},
}
BACKBONE_DNA = {"P", "OP1", "OP2", "OP3", "O5'", "C5'", "C4'", "O4'",
                "C3'", "O3'", "C2'", "C1'"}
PROTEIN_BACKBONE = {"N", "CA", "C", "O", "OXT"}
ARG_GUANIDINIUM = {"NE", "NH1", "NH2"}


def dist(a, b):
    return math.dist(a.xyz, b.xyz)


def polar(atom):
    """Protein side-chain nitrogen or oxygen, the only H-bond partners counted."""
    return atom.element in ("N", "O") and atom.name not in PROTEIN_BACKBONE


def neighbours(protein, dna, cut):
    """Every protein/DNA heavy-atom pair within cut, via a uniform grid.

    A grid rather than a double loop because this runs over 225 models and
    a 2000-atom all-pairs scan per model is 4 million distance calls.
    """
    cell = cut
    grid = {}
    for p in protein:
        key = tuple(int(math.floor(c / cell)) for c in p.xyz)
        grid.setdefault(key, []).append(p)
    out = []
    for d in dna:
        kx, ky, kz = (int(math.floor(c / cell)) for c in d.xyz)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for p in grid.get((kx + dx, ky + dy, kz + dz), ()):
                        if dist(p, d) <= cut:
                            out.append((p, d))
    return out


def minor_width(dna_chains):
    """Minor groove width proxy, in Angstrom.

    Measured as the distance between a phosphorus on one strand and the
    phosphorus three residues away on the partner strand, less PP_RADII to
    account for phosphate radius. This is the standard P-P shorthand, not a
    Curves+ computation: it needs no dependency and tracks real minor groove
    width well in B-form DNA, but it is a proxy and the Methods must say so.
    Returns (min, mean) over all measurable positions, or (None, None).
    """
    if len(dna_chains) != 2:
        return None, None
    (ca, ra), (cb, rb) = dna_chains
    pa = {i: next((a for a in atoms if a.name == "P"), None)
          for i, (_, _, _, atoms) in enumerate(ra)}
    pb = {i: next((a for a in atoms if a.name == "P"), None)
          for i, (_, _, _, atoms) in enumerate(rb)}
    L = len(ra)
    if len(rb) != L:
        return None, None
    vals = []
    for k in range(L):
        partner = L - 1 - k - 3        # 3 residues along the partner strand
        if partner < 0 or pa.get(k) is None or pb.get(partner) is None:
            continue
        vals.append(dist(pa[k], pb[partner]) - PP_RADII)
    if not vals:
        return None, None
    return round(min(vals), 2), round(sum(vals) / len(vals), 2)


def score_model(path):
    atoms = mmcif.read_atoms(path)
    kinds = mmcif.classify_chains(atoms)
    protein = [a for a in atoms if kinds.get(a.chain) == "protein" and a.element != "H"]
    dna = [a for a in atoms if kinds.get(a.chain) == "dna" and a.element != "H"]
    if not protein or not dna:
        return None

    contacts = neighbours(protein, dna, CONTACT_CUT)
    total = len(contacts)

    major = minor = backbone = 0
    arg_minor = 0
    major_res = set()
    for p, d in contacts:
        if dist(p, d) > HBOND_CUT and p.name not in ARG_GUANIDINIUM:
            continue
        in_major = d.name in MAJOR_EDGE.get(d.res_name, ())
        in_minor = d.name in MINOR_EDGE.get(d.res_name, ())
        if dist(p, d) <= HBOND_CUT and polar(p):
            if in_major:
                major += 1
                major_res.add((d.chain, d.res_seq))
            elif in_minor:
                minor += 1
            elif d.name in BACKBONE_DNA:
                backbone += 1
        if (p.res_name == "ARG" and p.name in ARG_GUANIDINIUM
                and in_minor and dist(p, d) <= ARG_CUT):
            arg_minor += 1

    res = mmcif.residues(atoms)
    dna_chain_ids = [c for c, k in kinds.items() if k == "dna"]
    dna_chains = [(c, [r for r in res if r[0] == c]) for c in sorted(dna_chain_ids)]
    wmin, wmean = minor_width(dna_chains)

    return {
        "p1_major_edge_frac": round(major / total, 5) if total else "",
        "major_edge_hbonds": major,
        "minor_edge_hbonds": minor,
        "backbone_contacts": backbone,
        "total_contacts": total,
        "bases_read_major": len(major_res),
        "arg_minor_inserted": arg_minor,
        "minor_width_min": wmin if wmin is not None else "",
        "minor_width_mean": wmean if wmean is not None else "",
    }


def main():
    if not SUMMARY.exists():
        sys.exit(f"missing {SUMMARY}. Run scripts/01_parse_af3_outputs.py first.")
    index = {}
    with open(SUMMARY) as fh:
        for r in csv.DictReader(fh):
            index[(r["af3_dir"], r["model_rank"])] = r

    rows, missing = [], []
    for (d, rank), meta in sorted(index.items()):
        cif = glob.glob(str(AF3 / d / f"*_model_{rank}.cif"))
        if not cif:
            missing.append((d, rank))
            continue
        s = score_model(cif[0])
        if s is None:
            missing.append((d, rank))
            continue
        rows.append({
            "af3_dir": d, "job_name": meta["job_name"], "batch": meta["batch"],
            "tf": meta["tf"], "label": meta["label"],
            "construct_class": meta["construct_class"],
            "severity_tier": meta["severity_tier"],
            "readout_class": meta["readout_class"],
            "delta_vs_wt": meta["delta_vs_wt"], "model_rank": rank,
            "iptm": meta["iptm"], "iptm_protein_dna": meta["iptm_protein_dna"],
            **s,
        })

    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "contacts.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"contacts.csv  {len(rows)} models over {len({r['af3_dir'] for r in rows})} dirs")
    if missing:
        print(f"no model cif for {len(missing)} entries, first few: {missing[:5]}")
    zero = [r for r in rows if r["total_contacts"] == 0]
    if zero:
        print(f"WARNING {len(zero)} models have no protein-DNA contact at "
              f"{CONTACT_CUT} A, which means the DNA was not docked")
        for r in zero[:10]:
            print(f"    {r['af3_dir']} model {r['model_rank']}")


if __name__ == "__main__":
    main()
