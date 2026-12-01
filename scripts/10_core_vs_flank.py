#!/usr/bin/env python3
"""
Step 10. P6: is the model confident WHERE the motif is?

Why this metric exists
----------------------
Every absolute confidence score in this project saturates. Interface ipTM
runs 0.70 to 0.86 for almost everything, so a one-base change and a
three-base change are indistinguishable and the whole graded ladder is flat.
That is not a failure of ipTM's definition, it is a ceiling: the protein
folds and the duplex forms whatever sequence is supplied, so most of the
score is carried by things that do not depend on recognition.

P6 removes the ceiling by making the metric RELATIVE TO ITSELF. The binding
site occupies a known handful of bases inside a longer duplex. If the protein
is really reading that site, the model should be confident about the
protein-DNA relationship THERE specifically, and less confident about the
flanking DNA it only touches incidentally. If it is confident uniformly
along the duplex, it has docked a protein onto a polymer without reading
anything.

    core PAE   = mean over motif bases of that base's best PAE to any protein token
    flank PAE  = the same over every other base
    P6         = (flank - core) / (flank + core)

A positive P6 means the interface is better resolved at the motif than off
it. The contrast form is bounded in [-1, 1] and cancels any overall scaling,
which is exactly the saturation that kills the absolute scores.

Locating the core, which is the only fiddly part
------------------------------------------------
  batch 2       the core is a literal substring of the construct, recorded in
                data/panel/sets/batch2_all.tsv. Found by string search.
  batch 1       the motif in panel_in.csv is degenerate, e.g. TGA(G/C)TCA.
                Parsed into a regex and matched against crystal_dna_top.
  dinuc shuffle the sequence is a shuffle, so it contains no motif. The core
                positions of that TF's COGNATE complex are used instead, which
                is the right comparison: it asks whether the model resolves
                the stretch of DNA where the site would be.

Both strands are scored. A core at positions [s, s+k) of the top strand sits
at [L-s-k, L-s) on the bottom strand, since AF3 is given the reverse
complement as a separate chain.

Known failure modes, stated up front:
  * if the model docks in the wrong register, P6 reports a low value for a
    reason that is about placement rather than about recognition. That is
    arguably the point, but it is not the same claim.
  * cores are 6 to 17 bases inside 17 to 31 bp duplexes, so core and flank
    are of similar size for the short-motif TFs and the contrast is noisier
    for them.

Outputs results/tables/core_vs_flank.csv, one row per (af3_dir, model).
"""
import csv
import glob
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import statlite as st

ROOT = Path(__file__).resolve().parent.parent
AF3 = ROOT / "af3_results"
T = ROOT / "results" / "tables"
SUMMARY = T / "af3_summary.csv"
BATCH2 = ROOT / "data" / "panel" / "sets" / "batch2_all.tsv"
PANEL = ROOT / "data" / "panel" / "panel_in.csv"
OUT = T / "core_vs_flank.csv"

IUPAC = {"R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]", "K": "[GT]",
         "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]",
         "N": "."}


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def motif_regex(motif):
    """Turn a curated motif into a regex.

    Handles the two notations used in panel_in.csv: bracketed alternatives
    written as (G/C), and n-runs written as (n8) for an 8 base spacer.
    """
    out, i = [], 0
    while i < len(motif):
        c = motif[i]
        if c == "(":
            j = motif.index(")", i)
            inner = motif[i + 1:j]
            m = re.fullmatch(r"[nN](\d+)", inner)
            if m:
                out.append("." * int(m.group(1)))
            else:
                out.append("[" + "".join(ch for ch in inner if ch.isalpha()) + "]")
            i = j + 1
        elif c in IUPAC:
            out.append(IUPAC[c])
            i += 1
        else:
            out.append(c)
            i += 1
    return "".join(out)


def find_core(top, motif):
    """(start, length) of the motif on the top strand, or None.

    Tries the motif and its reverse complement, since a crystal strand may be
    deposited in either orientation.
    """
    if not motif:
        return None
    pat = motif_regex(motif)
    for seq_pat in (pat, motif_regex(rc(re.sub(r"\(n\d+\)", "N" * 0, motif)))
                    if "(" not in motif else pat):
        m = re.search(seq_pat, top)
        if m:
            return m.start(), m.end() - m.start()
    # degenerate motifs sometimes will not match a crystal oligo exactly;
    # fall back to the central block of the motif's length
    k = len(re.sub(r"\[[^\]]*\]", "X", pat).replace(".", "X"))
    if 0 < k <= len(top):
        return (len(top) - k) // 2, k
    return None


def chain_layout(job_request):
    """[(chain_id, kind, length)] in AF3's own chain order."""
    prot, dna, other = [], [], []
    for e in job_request["sequences"]:
        k = next(iter(e))
        v = e[k]
        n = v.get("count", 1)
        if k in ("proteinChain", "protein"):
            prot += [len(v["sequence"])] * n
        elif k in ("dnaSequence", "dna"):
            dna += [(len(v["sequence"]), v["sequence"])] * n
        else:
            other += [1] * n
    letters = [chr(c) for c in range(ord("A"), ord("Z") + 1)]
    out, i = [], 0
    for L in prot:
        out.append((letters[i], "protein", L, None))
        i += 1
    for _ in other:
        out.append((letters[i], "other", 1, None))
        i += 1
    for L, seq in dna:
        out.append((letters[i], "dna", L, seq))
        i += 1
    return out


def main():
    if not SUMMARY.exists():
        sys.exit(f"missing {SUMMARY}")
    rows_meta = list(csv.DictReader(SUMMARY.open()))

    # core sequence per batch-2 construct, motif per panel TF
    core_of = {}
    with BATCH2.open() as fh:
        for r in csv.DictReader((l for l in fh if not l.startswith("#")),
                                delimiter="\t"):
            core_of[(r["tf"], r["label"])] = r["core"]
    motif_of = {r["tf"]: r["motif"] for r in csv.DictReader(PANEL.open())}

    # cognate core position per TF, reused by the dinucleotide shuffles
    cognate_pos = {}

    rows, skipped = [], defaultdict(int)
    seen = sorted({r["af3_dir"] for r in rows_meta})
    meta_by_dir = {}
    for r in rows_meta:
        meta_by_dir.setdefault(r["af3_dir"], r)

    for n, d in enumerate(seen, 1):
        m = meta_by_dir[d]
        jr = glob.glob(str(AF3 / d / "*job_request.json"))
        if not jr:
            skipped["no job_request"] += 1
            continue
        req = json.loads(Path(jr[0]).read_text())
        req = req[0] if isinstance(req, list) else req
        layout = chain_layout(req)
        dna_chains = [(cid, L, seq) for cid, kind, L, seq in layout if kind == "dna"]
        if not dna_chains:
            skipped["no dna"] += 1
            continue
        top = dna_chains[0][2]
        L = len(top)

        # where is the site?
        key = (m["tf"], m["label"])
        pos = None
        if key in core_of and core_of[key]:
            i = top.find(core_of[key])
            if i < 0:
                i = top.find(rc(core_of[key]))
            if i >= 0:
                pos = (i, len(core_of[key]))
        if pos is None and m["construct_class"] != "dinuc_shuffled":
            pos = find_core(top, motif_of.get(m["tf"], ""))
            if pos and m["construct_class"] == "crystal":
                cognate_pos[m["tf"]] = pos
        if pos is None and m["construct_class"] == "dinuc_shuffled":
            pos = cognate_pos.get(m["tf"])
        if pos is None:
            skipped[f"no core for {m['tf']}"] += 1
            continue
        s, k = pos
        if k >= L:
            skipped["core spans the whole duplex"] += 1
            continue

        # Token indices of the core, numbered WITHIN the DNA token block,
        # because that is how they are compared below (best[] is indexed over
        # DNA tokens only, not over all tokens).
        core_tokens, offset = set(), 0
        for cid, kind, Lc, seq in layout:
            if kind != "dna":
                continue
            if seq == top:
                rng = range(s, s + k)
            else:                                  # bottom strand, mirrored
                rng = range(L - s - k, L - s)
            core_tokens |= {offset + j for j in rng}
            offset += Lc

        for rank in sorted({r["model_rank"] for r in rows_meta
                            if r["af3_dir"] == d}):
            fd = glob.glob(str(AF3 / d / f"*_full_data_{rank}.json"))
            if not fd:
                continue
            c = json.loads(Path(fd[0]).read_text())
            pae = np.asarray(c["pae"], dtype=np.float64)
            tok = np.asarray(c["token_chain_ids"])
            kind_of = {cid: kind for cid, kind, _, _ in layout}
            kinds = np.array([kind_of.get(t, "other") for t in tok])
            p, dmask = kinds == "protein", kinds == "dna"
            if not p.any() or not dmask.any():
                continue
            dna_idx = np.where(dmask)[0]
            # per DNA token, its best PAE to any protein token
            best = pae[np.ix_(dna_idx, np.where(p)[0])].min(axis=1)
            is_core = np.array([i in core_tokens for i in range(len(dna_idx))])
            if is_core.sum() == 0 or (~is_core).sum() == 0:
                continue
            core_pae = float(best[is_core].mean())
            flank_pae = float(best[~is_core].mean())
            denom = core_pae + flank_pae
            rows.append({
                "af3_dir": d, "job_name": m["job_name"], "batch": m["batch"],
                "tf": m["tf"], "label": m["label"],
                "construct_class": m["construct_class"],
                "severity_tier": m["severity_tier"],
                "readout_class": m["readout_class"],
                "delta_vs_wt": m["delta_vs_wt"],
                "is_replicate": m.get("is_replicate", ""),
                "model_rank": rank,
                "core_start": s, "core_len": k, "dna_len": L,
                "p6_core_pae": round(core_pae, 4),
                "p6_flank_pae": round(flank_pae, 4),
                "p6_contrast": round((flank_pae - core_pae) / denom, 5) if denom else "",
            })
        if n % 30 == 0:
            print(f"  {n}/{len(seen)} directories", flush=True)

    if not rows:
        sys.exit("no rows produced; could not locate a core for any construct")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"\ncore_vs_flank.csv  {len(rows)} models over "
          f"{len({r['af3_dir'] for r in rows})} directories")
    for reason, c in sorted(skipped.items()):
        print(f"  skipped {c}: {reason}")

    live = [r for r in rows if r["is_replicate"] != "yes"]
    site = [r["p6_contrast"] for r in live
            if r["construct_class"] in ("cognate", "crystal", "graded")]
    non = [r["p6_contrast"] for r in live
           if r["construct_class"] in ("scrambled", "random", "swapped",
                                       "dinuc_shuffled")]
    if site and non:
        a, _, _, _ = st.auroc(site, non)
        print(f"\n  site     mean P6 {st.mean(site):+.4f} (n={len(site)})")
        print(f"  non-site mean P6 {st.mean(non):+.4f} (n={len(non)})")
        print(f"  pooled AUROC {a:.3f}")
        print(f"  positive (core better resolved than flank) in "
              f"{sum(1 for x in site if x > 0)}/{len(site)} site models")


if __name__ == "__main__":
    main()
