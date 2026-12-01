#!/usr/bin/env python3
"""
Register the dinucleotide-shuffled negative controls as a design set.

These 30 folds were designed and run outside this repo, by Francesca, and
arrived already folded in the shared Drive folder under
"Negative Ctrls/Dinucelotide shuffled". There is no generator here that
produced them, so this script does the opposite of the other 00_ scripts: it
reads the sequences back out of the folds and writes the design table they
imply.

That is reverse engineering, and it is recorded as such. The table is a record
of what was folded, not a specification that could regenerate it. If the
shuffle generator turns up, it should replace this and the two should be
checked against each other.

What the set is
---------------
3 shuffles per TF across all 10 panel TFs. Every construct is length-matched
to that TF's crystal DNA, not to the 24 bp batch 2 constructs, which makes
these the matched negative control for BATCH 1, the one complete arm:

    batch 1   10 TFs x 1 cognate crystal complex
    this set  10 TFs x 3 dinucleotide-shuffled controls

Why dinucleotide and not mononucleotide shuffling: a mononucleotide shuffle,
which is what the batch 2 "scrambled" constructs are, preserves base
composition only. A dinucleotide shuffle also preserves the frequency of every
adjacent base pair, which fixes stacking and the shape propensities that
follow from it, including minor groove width. So it holds the indirect-readout
substrate constant while destroying the site.

That matters because the batch 2 GC-matched random controls scored nearly as
high as the cognate sites despite carrying the largest PWM penalty, which
suggests whatever discrimination exists tracks composition rather than site
recognition. A mononucleotide shuffle cannot separate those two explanations.
This set can.

Outputs
    data/jobs/negctrl_dinuc_shuffled.json      30 jobs, server dialect
    data/panel/sets/negctrl_dinuc_shuffled.tsv the design table
"""

import csv
import glob
import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
AF3 = ROOT / "af3_results"
JOBS = ROOT / "data" / "jobs"
PANEL = ROOT / "data" / "panel"

OUT_JSON = JOBS / "negctrl_dinuc_shuffled.json"
OUT_TSV = PANEL / "sets" / "negctrl_dinuc_shuffled.tsv"


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def gc(s):
    return round(sum(c in "GC" for c in s) / len(s), 3) if s else 0.0


def dinuc_counts(s):
    return {s[i:i + 2]: 0 for i in range(len(s) - 1)} | {
        d: sum(1 for i in range(len(s) - 1) if s[i:i + 2] == d)
        for d in {s[i:i + 2] for i in range(len(s) - 1)}}


def job_dirs(base):
    out = []
    for dp, dn, fn in os.walk(base):
        if any(f.endswith("job_request.json") for f in fn):
            out.append(Path(dp))
            dn[:] = []
    return sorted(out)


def main():
    # protein sequence -> (tf, pdb), from the batch 1 design
    b1 = json.load(open(JOBS / "batch1_crystal_complexes.json"))
    panel = {r["tf"]: r for r in csv.DictReader(open(PANEL / "panel_in.csv"))}
    jm = [r for r in csv.reader(open(PANEL / "job_map.tsv"), delimiter="\t")
          if r and not r[0].startswith("#")][1:]
    tf_by_job = {r[0]: (r[2], r[3]) for r in jm}

    prot = {}
    for j in b1:
        tf, pdb = tf_by_job[j["name"]]
        for s in j["sequences"]:
            if "proteinChain" in s:
                prot[s["proteinChain"]["sequence"]] = (tf, pdb)

    found = []
    for p in job_dirs(AF3):
        jr = glob.glob(str(p / "*job_request.json"))
        if not jr:
            continue
        req = json.load(open(jr[0]))[0]
        name = req.get("name", "")
        if "dinuc" not in name.lower().replace("e", "e"):
            # match on the job name the SERVER recorded, which is clean, not
            # on the directory name, which carries four different misspellings
            # of "dinucleotide" plus "shufffle" and "shuffle" vs "shuffled"
            if "dinuc" not in name.lower():
                continue
        found.append((p, req))

    if not found:
        sys.exit("no dinucleotide-shuffled folds found under af3_results/")

    rows, jobs = [], []
    for p, req in sorted(found, key=lambda t: t[1].get("name", "")):
        name = req["name"]
        pcs = [s["proteinChain"] for s in req["sequences"] if "proteinChain" in s]
        dna = [s["dnaSequence"]["sequence"] for s in req["sequences"]
               if "dnaSequence" in s]
        ions = [(s["ion"]["ion"], s["ion"].get("count", 1))
                for s in req["sequences"] if "ion" in s]
        ligs = [(s["ligand"].get("ligand"), s["ligand"].get("count", 1))
                for s in req["sequences"] if "ligand" in s]
        if len(pcs) == 0 or len(dna) != 2:
            sys.exit(f"{name}: expected a protein and 2 DNA strands")
        if rc(dna[0]) != dna[1]:
            sys.exit(f"{name}: strands are not complementary")
        key = pcs[0]["sequence"]
        if key not in prot:
            sys.exit(f"{name}: protein does not match any panel TF")
        tf, pdb = prot[key]

        crystal = panel[tf]["crystal_dna_top"].upper()
        same_len = len(dna[0]) == len(crystal)
        same_comp = sorted(dna[0]) == sorted(crystal)
        same_dinuc = dinuc_counts(dna[0]) == dinuc_counts(crystal)

        # replicate index from the trailing number in the server job name
        digits = [t for t in name.replace("_", " ").split() if t.isdigit()]
        rep = digits[0] if digits else "?"
        label = f"dinuc_shuffle_{rep}"

        rows.append({
            "tf": tf, "pdb": pdb, "class": "dinuc_shuffled", "label": label,
            "replicate": rep,
            "core": dna[0], "core_len": len(dna[0]), "gc_core": gc(dna[0]),
            "crystal_len": len(crystal),
            "length_matched_to_crystal": "yes" if same_len else "NO",
            "base_composition_preserved": "yes" if same_comp else "no",
            "dinucleotide_composition_preserved": "yes" if same_dinuc else "no",
            "top_strand": dna[0], "bottom_strand": dna[1],
            "ions": ";".join(f"{i}x{n}" for i, n in ions),
            "ligands": ";".join(f"{c}x{n}" for c, n in ligs),
            "needs_affinity": "no",
            "server_job_name": name,
            "af3_dir": str(p.relative_to(AF3)),
        })
        jobs.append({
            "name": name,
            "modelSeeds": req.get("modelSeeds", []),
            "sequences": req["sequences"],
            "dialect": "alphafoldserver", "version": 1,
        })

    cols = list(rows[0].keys())
    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_TSV, "w") as fh:
        fh.write("# Reverse engineered from the folds by "
                 "scripts/00_register_dinuc_controls.py.\n")
        fh.write("# A record of what was folded, NOT a spec that regenerates it:\n"
                 "# these controls were designed outside this repo.\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    json.dump(jobs, open(OUT_JSON, "w"), indent=2)

    print(f"{len(rows)} dinucleotide-shuffled controls registered")
    print(f"  {OUT_TSV.relative_to(ROOT)}")
    print(f"  {OUT_JSON.relative_to(ROOT)}")
    print()
    print(f"{'TF':<13}{'n':>3}  {'len':>4} {'crystal':>8}  "
          f"{'len_match':>10}{'base_comp':>10}{'dinuc_comp':>11}")
    for tf in sorted({r["tf"] for r in rows}):
        sub = [r for r in rows if r["tf"] == tf]
        agree = lambda k, v: sum(1 for r in sub if r[k] == v)
        print(f"{tf:<13}{len(sub):>3}  {sub[0]['core_len']:>4} "
              f"{sub[0]['crystal_len']:>8}  "
              f"{agree('length_matched_to_crystal','yes'):>10}"
              f"{agree('base_composition_preserved','yes'):>10}"
              f"{agree('dinucleotide_composition_preserved','yes'):>11}")
    print()
    bad = [r for r in rows if r["dinucleotide_composition_preserved"] != "yes"]
    print(f"{len(rows) - len(bad)} of {len(rows)} preserve the crystal DNA's "
          f"exact dinucleotide composition")
    if bad:
        print("not an exact dinucleotide shuffle, so the stacking control is "
              "approximate for these:")
        for r in bad[:12]:
            print(f"    {r['server_job_name']:<42} "
                  f"base_comp={r['base_composition_preserved']}")


if __name__ == "__main__":
    main()
