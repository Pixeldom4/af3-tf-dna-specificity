#!/usr/bin/env python3
"""
Organize af3_results/ into a layout a person can navigate.

The server names every download directory after the lowercased job name, so
af3_results/ arrives as 55 sibling directories called things like
proje_b2_gcn4_t3a_a5c. That is fine for a script and poor for a human, and
these outputs are meant to live in a shared drive where someone has to find
Gcn4's triple mutant without consulting a table.

Target layout

  af3_results/
    README.md                              written by this script
    manifest.tsv                           written by this script
    terms_of_use.md                        from the server, left in place
    archives/                              raw ZIPs, put them here by hand
    batch1_crystal_complexes/<TF>_<PDB>/
    batch2_graded_sets/<TF>/<construct>/
    excluded/superseded_by_design_fix/<construct>/
    excluded/duplicate_submission/<construct>/
    excluded/not_this_project/<dir>/

Nothing is renamed inside a directory. Scripts 01 and 03 glob by suffix
(*job_request.json, *_model_0.cif), so the server's file prefixes can stay as
they are and remain a record of the job name as submitted.

Run order matters. This reads results/tables/af3_summary.csv to learn which
construct each directory holds, so run scripts/01_parse_af3_outputs.py first.
It then re-reads every job_request.json and refuses to move a directory whose
DNA does not match what the summary claims, so a stale summary cannot silently
misfile anything.

Idempotent: a directory already in its target place is left alone, so this can
be re-run after every download. Dry run by default, --apply to move.

Usage
    python3 scripts/organize_af3_results.py            # show the plan
    python3 scripts/organize_af3_results.py --apply    # carry it out
"""

import argparse
import csv
import glob
import hashlib
import json
import os
import shutil
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
AF3 = ROOT / "af3_results"
SUMMARY = ROOT / "results" / "tables" / "af3_summary.csv"
LAYOUT_DOC = ROOT / "docs" / "af3_results_layout.md"

BATCH1_DIR = "batch1_crystal_complexes"
BATCH2_DIR = "batch2_graded_sets"
DINUC_DIR = "negative_controls_dinuc_shuffled"
STRAND_DIR = "strand_order_replicates"
EXCLUDED = "excluded"
MANAGED = (BATCH1_DIR, BATCH2_DIR, DINUC_DIR, STRAND_DIR, EXCLUDED)
KEEP_AT_TOP = {"terms_of_use.md", "README.md", "manifest.tsv", "archives"}


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def canon(s):
    return min(s, rc(s))


def job_dirs(base):
    """Every directory holding an AF3 job, at any depth, as a relative path."""
    out = []
    for dirpath, dirnames, filenames in os.walk(base):
        if any(f.endswith("job_request.json") for f in filenames):
            out.append(Path(dirpath).relative_to(base))
            dirnames[:] = []            # a job directory holds no other jobs
    return sorted(out)


def read_request(p):
    f = glob.glob(str(p / "*job_request.json"))
    if not f:
        return None
    return json.load(open(f[0]))[0]


def duplex(req):
    d = [s["dnaSequence"]["sequence"] for s in req["sequences"] if "dnaSequence" in s]
    return canon(d[0]) if d else ""


def panel_proteins():
    seqs = {}
    for name in ("batch1_crystal_complexes.json",
                 "batch2_design_gcn4_pho4_zif268.json",
                 "batch2_design_lambdaci_lexa_fis.json"):
        p = ROOT / "data" / "jobs" / name
        if not p.exists():
            continue
        for j in json.load(open(p)):
            for s in j["sequences"]:
                if "proteinChain" in s:
                    seqs[s["proteinChain"]["sequence"]] = j["name"]
    return seqs


def plan():
    if not SUMMARY.exists():
        sys.exit(f"missing {SUMMARY}. Run scripts/01_parse_af3_outputs.py first.")

    rows = list(csv.DictReader(open(SUMMARY)))
    known = {}
    for r in rows:
        known.setdefault(r["af3_dir"], r)

    proteins = panel_proteins()
    found = job_dirs(AF3)

    # Group by job_name so a job submitted more than once can be told apart
    # from the one copy that counts.
    by_job = defaultdict(list)
    for rel in found:
        meta = known.get(str(rel)) or known.get(rel.name)
        if meta:
            by_job[meta["job_name"]].append(rel)

    moves, notes = [], []
    for rel in found:
        src = AF3 / rel
        meta = known.get(str(rel)) or known.get(rel.name)

        if meta is None:
            req = read_request(src)
            has_panel_protein = req is not None and any(
                s.get("proteinChain", {}).get("sequence") in proteins
                for s in req["sequences"] if "proteinChain" in s)
            if has_panel_protein and duplex(req):
                dest = Path(EXCLUDED) / "superseded_by_design_fix" / _label_from(req)
                why = "folded, then replaced in the design; valid data, off-design"
            else:
                dest = Path(EXCLUDED) / "not_this_project" / rel.name
                why = "not a panel protein, left over on the account"
            moves.append((rel, dest, why))
            continue

        # a job present more than once: the extra copies are wasted folds
        siblings = sorted(by_job[meta["job_name"]], key=lambda p: (len(p.name), str(p)))
        if len(siblings) > 1 and rel != siblings[0]:
            n = siblings.index(rel) + 1
            kind = meta.get("replicate_kind", "")
            stem = f"{meta['tf']}_{meta['label']}".replace("+", "_")
            if kind == "strand_order":
                # Informative, not waste: the same duplex with its two strands
                # listed in the opposite order. Keep it out of the ladder so it
                # is not averaged in, but out of Excluded too.
                dest = Path(STRAND_DIR) / meta["tf"] / f"{stem}_strand_order"
                why = ("same duplex, strands listed in the opposite order; "
                       "output DIFFERS, so this measures the noise floor")
            else:
                dest = Path(EXCLUDED) / "duplicate_submission" / f"{stem}_run{n}"
                why = ("same job and seed submitted twice, server output is "
                       "bit-identical")
            moves.append((rel, dest, why))
            continue

        if meta["batch"] == "1":
            dest = Path(BATCH1_DIR) / f"{meta['tf']}_{meta['pdb']}"
        elif meta["construct_class"] == "dinuc_shuffled":
            dest = Path(DINUC_DIR) / meta["tf"] / meta["label"]
        else:
            dest = Path(BATCH2_DIR) / meta["tf"] / meta["label"].replace("+", "_")

        # Refuse to trust the summary blindly.
        req = read_request(src)
        if req is not None and meta.get("dna_top"):
            if duplex(req) != canon(meta["dna_top"]):
                notes.append(f"MISMATCH {rel}: DNA on disk does not match the "
                             f"summary row, refusing to move it")
                continue
        moves.append((rel, dest, ""))

    stray = [p.name for p in AF3.iterdir()
             if p.name not in KEEP_AT_TOP and p.name not in MANAGED
             and not any(str(m[0]).split(os.sep)[0] == p.name for m in moves)
             and p.name not in {str(r) for r in found}]
    return moves, notes, stray


def _label_from(req):
    """A directory name for a job the design no longer contains."""
    nm = req.get("name", "unknown")
    for pre in ("projE_B2_", "projE_B1_", "projE_TL_"):
        if nm.startswith(pre):
            nm = nm[len(pre):]
    return nm.replace("+", "_")


def write_manifest():
    rows = []
    for rel in job_dirs(AF3):
        p = AF3 / rel
        req = read_request(p)
        files = sorted(f for f in os.listdir(p) if (p / f).is_file())
        nbytes = sum((p / f).stat().st_size for f in files)
        sub = sum(1 for _ in p.rglob("*") if _.is_file())
        jr = glob.glob(str(p / "*job_request.json"))[0]
        h = hashlib.sha256(open(jr, "rb").read()).hexdigest()[:16]
        rows.append({
            "path": str(rel),
            "server_job_name": (req or {}).get("name", ""),
            "seed": ";".join(str(x) for x in (req or {}).get("modelSeeds", [])),
            "n_models": len(glob.glob(str(p / "*summary_confidences_*.json"))),
            "n_files": sub,
            "bytes": nbytes,
            "job_request_sha256_16": h,
        })
    cols = ["path", "server_job_name", "seed", "n_models", "n_files", "bytes",
            "job_request_sha256_16"]
    with open(AF3 / "manifest.tsv", "w") as fh:
        fh.write("# Written by scripts/organize_af3_results.py. One row per job\n")
        fh.write("# directory. Use it to check a shared-drive copy is complete:\n")
        fh.write("#   n_files and bytes catch a partial sync, and\n")
        fh.write("#   job_request_sha256_16 identifies which construct the\n")
        fh.write("#   directory actually holds, independent of its name.\n")
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    return rows


def write_readme(rows):
    """Copy the tracked layout doc in beside the data.

    af3_results/ is gitignored, so this README travels with the shared drive
    rather than with the repo. docs/af3_results_layout.md is the tracked
    original; this is a copy so the data is self-describing wherever it lands.
    """
    if not LAYOUT_DOC.exists():
        return False
    text = LAYOUT_DOC.read_text()
    nmod = sum(r["n_models"] for r in rows)
    total = sum(r["bytes"] for r in rows)
    text += (f"\n---\n\nThis copy written by scripts/organize_af3_results.py.\n"
             f"{len(rows)} job directories, {nmod} models, "
             f"{total / 1e9:.2f} GB.\nVerify a copy of this tree against "
             f"manifest.tsv in this directory.\n")
    (AF3 / "README.md").write_text(text)
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--apply", action="store_true", help="carry out the moves")
    args = ap.parse_args()

    moves, notes, stray = plan()
    todo = [(s, d, w) for s, d, w in moves if s != d]

    for n in notes:
        print(n)
    if notes and args.apply:
        sys.exit("refusing to move anything while a mismatch is unresolved")

    print(f"{len(moves)} job directories, {len(todo)} to move, "
          f"{len(moves) - len(todo)} already in place")
    if stray:
        print(f"top-level entries left alone: {', '.join(stray)}")
    print()
    for s, d, w in todo:
        print(f"  {s}")
        print(f"    -> {d}" + (f"   [{w}]" if w else ""))

    if not args.apply:
        print()
        print("dry run. re-run with --apply to move.")
        return

    for s, d, _ in todo:
        src, dest = AF3 / s, AF3 / d
        if dest.exists():
            sys.exit(f"target already exists, refusing to overwrite: {dest}")
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(src), str(dest))

    # clear out directories the moves emptied
    for _ in range(4):
        for dirpath, dirnames, filenames in os.walk(AF3, topdown=False):
            p = Path(dirpath)
            if p == AF3 or filenames or dirnames:
                continue
            if p.name in MANAGED or p.name in KEEP_AT_TOP:
                continue
            p.rmdir()

    rows = write_manifest()
    wrote = write_readme(rows)
    print()
    print(f"moved {len(todo)}, wrote manifest.tsv ({len(rows)} rows)"
          + (", wrote README.md" if wrote else ""))
    print("now re-run scripts/01_parse_af3_outputs.py: the paths it records "
          "have changed.")


if __name__ == "__main__":
    main()
