#!/usr/bin/env python3
"""
Build the PWM-derived DNA sets for CSB471 Project E.

Inputs : data/panel/pwm_panel.json  (JASPAR PFMs, one per panel TF)
Outputs: data/panel/sets/<TF>_sets.tsv  and data/panel/sets/all_sets.tsv

Sets produced (none require primary literature):
  consensus  - the PWM consensus, 1 per TF
  graded     - every single-base substitution, plus sampled doubles and triples
  random     - GC-matched random cores
  swapped    - the other panel TFs' consensus cores

Every core is embedded in a constant neutral flank and padded to a fixed
total length, so every fold in the study is the same size.
"""
import json, random, itertools, os
from pathlib import Path

RNG = random.Random(20261124)          # fixed seed: regenerating gives the same sets
BASES = "ACGT"
TOTAL_LEN = 24                          # bp of dsDNA in every construct
FLANK = "CTAGCTAGCTAGCTAGCTAGCTAG"      # neutral repeat, sliced as needed
N_RANDOM = 10
N_DOUBLES = 12
N_TRIPLES = 8

ROOT = Path(__file__).resolve().parent.parent
PANEL_DIR = ROOT / "data" / "panel"
PANEL = json.loads((PANEL_DIR / "pwm_panel.json").read_text())


def consensus(pfm):
    L = len(pfm["A"])
    return "".join(max(BASES, key=lambda b: pfm[b][i]) for i in range(L))


def log_odds(pfm, pseudo=0.8, bg=0.25):
    """Column-wise log2 odds, used to score every generated sequence."""
    import math
    L = len(pfm["A"])
    m = []
    for i in range(L):
        col = {b: pfm[b][i] for b in BASES}
        n = sum(col.values())
        m.append({b: math.log2(((col[b] + pseudo) / (n + 4 * pseudo)) / bg) for b in BASES})
    return m


def score(seq, lom):
    return round(sum(lom[i][b] for i, b in enumerate(seq)), 3)


def gc(seq):
    return (seq.count("G") + seq.count("C")) / len(seq)


def embed(core):
    """Centre the core in the constant flank, pad to TOTAL_LEN."""
    pad = TOTAL_LEN - len(core)
    if pad < 0:
        raise ValueError(f"core {len(core)} bp exceeds TOTAL_LEN {TOTAL_LEN}")
    left = pad // 2
    right = pad - left
    return FLANK[:left] + core + FLANK[:right]


def revcomp(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def singles(cons):
    out = []
    for i, wt in enumerate(cons):
        for b in BASES:
            if b != wt:
                out.append((cons[:i] + b + cons[i + 1:], 1, f"{wt}{i+1}{b}"))
    return out


def multis(cons, k, n):
    out, seen = [], set()
    positions = list(range(len(cons)))
    tries = 0
    while len(out) < n and tries < n * 200:
        tries += 1
        ps = tuple(sorted(RNG.sample(positions, k)))
        muts = tuple(RNG.choice([b for b in BASES if b != cons[p]]) for p in ps)
        key = (ps, muts)
        if key in seen:
            continue
        seen.add(key)
        s = list(cons)
        label = []
        for p, b in zip(ps, muts):
            label.append(f"{cons[p]}{p+1}{b}")
            s[p] = b
        out.append(("".join(s), k, "+".join(label)))
    return out


def gc_matched_random(cons, n):
    target = gc(cons)
    L = len(cons)
    n_gc = round(target * L)
    out, seen = [], {cons}
    tries = 0
    while len(out) < n and tries < n * 500:
        tries += 1
        pool = ["G" if i < n_gc else "A" for i in range(L)]
        seq = "".join(RNG.choice("GC") if p == "G" else RNG.choice("AT") for p in pool)
        seq = "".join(RNG.sample(seq, L))
        if seq in seen:
            continue
        seen.add(seq)
        out.append(seq)
    return out


rows = []
cons_by_tf = {tf: consensus(d["pfm"]) for tf, d in PANEL.items()}

for tf, d in PANEL.items():
    cons = cons_by_tf[tf]
    lom = log_odds(d["pfm"])
    maxscore = score(cons, lom)
    recs = []

    recs.append(("consensus", cons, 0, "wt"))
    for seq, k, lab in singles(cons):
        recs.append(("graded", seq, k, lab))
    for seq, k, lab in multis(cons, 2, N_DOUBLES):
        recs.append(("graded", seq, k, lab))
    for seq, k, lab in multis(cons, 3, N_TRIPLES):
        recs.append(("graded", seq, k, lab))
    for seq in gc_matched_random(cons, N_RANDOM):
        recs.append(("random", seq, None, "gc_matched"))
    for other, ocons in cons_by_tf.items():
        if other == tf:
            continue
        core = ocons[:len(cons)] if len(ocons) >= len(cons) else ocons
        recs.append(("swapped", core, None, f"consensus_of_{other}"))

    for setname, core, nmut, label in recs:
        top = embed(core)
        rows.append({
            "tf": tf, "matrix_id": d["matrix_id"], "pdb": d["pdb"],
            "set": setname, "label": label,
            "n_mut": "" if nmut is None else nmut,
            "core": core, "core_len": len(core),
            "gc_core": round(gc(core), 3),
            "log_odds": score(core, lom) if len(core) == len(cons) else "",
            "delta_vs_consensus": round(score(core, lom) - maxscore, 3) if len(core) == len(cons) else "",
            "top_strand": top,
            "bottom_strand": revcomp(top),
            "total_len": len(top),
        })

cols = ["tf","matrix_id","pdb","set","label","n_mut","core","core_len","gc_core",
        "log_odds","delta_vs_consensus","top_strand","bottom_strand","total_len"]

outdir = PANEL_DIR / "sets"
outdir.mkdir(parents=True, exist_ok=True)
with open(outdir / "all_sets.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")

for tf in PANEL:
    sub = [r for r in rows if r["tf"] == tf]
    with open(outdir / f"{tf}_sets.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in sub:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

# summary
print(f"{'TF':<14}{'motif':<8}{'cons':<18}{'graded':>7}{'random':>8}{'swap':>6}{'total':>7}")
for tf in PANEL:
    sub = [r for r in rows if r["tf"] == tf]
    c = lambda s: sum(1 for r in sub if r["set"] == s)
    print(f"{tf:<14}{len(cons_by_tf[tf]):<8}{cons_by_tf[tf]:<18}{c('graded'):>7}{c('random'):>8}{c('swapped'):>6}{len(sub):>7}")
print(f"\nTOTAL sequences: {len(rows)}   construct length: {TOTAL_LEN} bp (all identical)")
