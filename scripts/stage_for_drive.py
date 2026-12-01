#!/usr/bin/env python3
"""
Stage af3_results/ for upload to the shared "AlphaFold Results" Drive folder.

The Drive folder already defines part of a taxonomy. As downloaded on
2026-12-01 it held four folders and no files:

    AlphaFold Results/
      Negative Ctrls/
        Batch 2/
        Dinucelotide shuffled/

So it groups by CONTROL TYPE at the top level, where af3_results/ groups by
batch and TF. This script maps ours onto theirs rather than imposing ours,
keeps their folder names exactly as they are including the spelling of
"Dinucelotide", and fills in the branches they had not created yet using the
same naming style: spaces, title case.

    AlphaFold Results/
      README.md                             written here
      Manifest.tsv                          written here
      Batch 1 Crystal Complexes/<TF> <PDB>/
      Batch 2 Graded Sets/<TF>/<construct>/      cognate + graded only
      Negative Ctrls/
        Batch 2/<TF>/<construct>/                scrambled, random, swapped
        Dinucelotide shuffled/                   left empty, not yet designed
      Shared Inputs/
        MSAs/<TF>/                               deduplicated
        Templates/<TF>/                          deduplicated
      Excluded/<reason>/<construct>/
      Archives/                                  raw ZIPs, by hand

Why Shared Inputs exists
------------------------
msas/ is 364 MB of the 564 MB total, and the MSA files are byte-identical
across every construct of a given protein: 110 files reduce to 20 distinct
ones, 381 MB to 69 MB. templates/ reduces 26 MB to 4 MB. Uploading 55 copies
of the same alignment costs 334 MB and conveys nothing.

The cost is that a job folder is then no longer a self-contained AF3 download.
Each one gets an Inputs.txt naming the Shared Inputs folder it uses, and
Manifest.tsv records the mapping, so a fold can be reassembled. Pass
--inline-inputs to keep every copy in place instead.

Usage
    python3 scripts/stage_for_drive.py <dest>              # dry run
    python3 scripts/stage_for_drive.py <dest> --apply
    python3 scripts/stage_for_drive.py <dest> --apply --inline-inputs

<dest> is the parent that will contain "AlphaFold Results", so point it at the
Google Drive folder that already holds it and the existing folders are reused.
Files are hardlinked when the destination is on the same filesystem, which
costs no extra disk, and copied otherwise.
"""

import argparse
import csv
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
AF3 = ROOT / "af3_results"
SUMMARY = ROOT / "results" / "tables" / "af3_summary.csv"

TOP = "AlphaFold Results"
NEGATIVE_CLASSES = {"scrambled", "random", "swapped"}
# Spelled as the shared Drive folder spells it, so nothing is duplicated.
DINUC_FOLDER = "Dinucelotide shuffled"
EXCLUDED_FOLDER = "Excluded"
LADDER_CLASSES = {"cognate", "graded"}
SHARED = ("msas", "templates")


def sha(p):
    x = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            x.update(c)
    return x.hexdigest()


def load_folds():
    """One record per job directory, from the summary table."""
    if not SUMMARY.exists():
        sys.exit(f"missing {SUMMARY}. Run scripts/01_parse_af3_outputs.py first.")
    folds = {}
    for r in csv.DictReader(open(SUMMARY)):
        folds.setdefault(r["af3_dir"], r)

    # directories on disk that the summary does not cover are the excluded ones
    for dirpath, dirnames, filenames in os.walk(AF3):
        if not any(f.endswith("job_request.json") for f in filenames):
            continue
        dirnames[:] = []
        rel = str(Path(dirpath).relative_to(AF3))
        if rel not in folds:
            folds[rel] = None
    return folds


def dest_for(rel, meta):
    """Where a job directory goes in the Drive taxonomy."""
    rel = Path(rel)
    if meta is None:
        parts = rel.parts
        reason = parts[1].replace("_", " ").title() if len(parts) > 2 else "Other"
        return Path(TOP) / "Excluded" / reason / rel.name

    tf, label, cls = meta["tf"], meta["label"], meta["construct_class"]
    if meta["batch"] == "1":
        return Path(TOP) / "Batch 1 Crystal Complexes" / f"{tf} {meta['pdb']}"
    if meta["is_replicate"] == "yes":
        if meta.get("replicate_kind") == "strand_order":
            # The same duplex with its strands listed the other way round.
            # Output differs, so this is a noise-floor measurement and does not
            # belong under Excluded.
            return Path(TOP) / "Strand Order Replicates" / tf / label
        return Path(TOP) / "Excluded" / "Duplicate Submission" / f"{tf} {label}"
    if cls == "dinuc_shuffled":
        # Straight into the folder Drive already had for these.
        return Path(TOP) / "Negative Ctrls" / DINUC_FOLDER / tf / label
    if cls in NEGATIVE_CLASSES:
        return Path(TOP) / "Negative Ctrls" / "Batch 2" / tf / label
    if cls in LADDER_CLASSES:
        return Path(TOP) / "Batch 2 Graded Sets" / tf / label
    return Path(TOP) / "Excluded" / "Unclassified" / f"{tf} {label}"


def sub_name(kind):
    return "MSAs" if kind == "msas" else "Templates"


def server_prefix(src):
    """The 'fold_<lowercased job name>_' prefix the server puts on every file.

    Shared inputs have to be deduplicated by CONTENT, not by filename: the
    same alignment arrives as fold_proje_b2_gcn4_wt_unpaired_msa_chains_b_a.a3m
    in one fold and fold_proje_b2_gcn4_t3a_unpaired_msa_chains_b_a.a3m in the
    next, so keying on the name dedupes nothing at all. Stripping this prefix
    gives the stable part of the name to store it under.
    """
    jr = next(iter(src.glob("*job_request.json")), None)
    if jr is None:
        return ""
    return jr.name[: -len("job_request.json")]


def tf_of(rel, meta):
    if meta:
        return meta["tf"]
    jr = next(iter((AF3 / rel).glob("*job_request.json")), None)
    if jr is None:
        return "Unknown"
    nm = json.load(open(jr))[0].get("name", "Unknown")
    for pre in ("projE_B1_", "projE_B2_", "projE_TL_"):
        if nm.startswith(pre):
            nm = nm[len(pre):]
    return nm.split("_")[0]


def link_or_copy(src, dst, mode):
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        return "skip"
    if mode == "link":
        try:
            os.link(src, dst)
            return "link"
        except OSError:
            pass
    shutil.copy2(src, dst)
    return "copy"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dest", help='parent folder that contains "AlphaFold Results"')
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--minimal", action="store_true",
                    help="only what the analysis reads: drop Archives, "
                         "Shared Inputs and Excluded")
    ap.add_argument("--inline-inputs", action="store_true",
                    help="keep a copy of msas/ and templates/ in every job folder")
    args = ap.parse_args()

    dest = Path(args.dest).expanduser().resolve()
    if AF3 in dest.parents or dest == AF3:
        sys.exit("destination must not be inside af3_results/: scripts 01 and 03 "
                 "walk that tree and would index the staged copy as real folds")
    if args.apply:
        dest.mkdir(parents=True, exist_ok=True)

    mode = "link"
    if args.apply:
        probe = dest / ".stage_probe"
        try:
            os.link(AF3 / "manifest.tsv", probe)
            probe.unlink()
        except OSError:
            mode = "copy"

    folds = load_folds()
    shared_index = {}        # (kind, tf) -> {filename: source path}
    plan = []

    for rel, meta in sorted(folds.items()):
        src = AF3 / rel
        d = dest_for(rel, meta)
        if args.minimal and d.parts[1] == EXCLUDED_FOLDER:
            continue
        tf = tf_of(rel, meta)
        files = []
        pre = server_prefix(src)
        for f in sorted(src.iterdir()):
            if f.is_file():
                files.append((f, d / f.name))
            elif f.is_dir() and f.name in SHARED:
                for g in sorted(f.iterdir()):
                    if not g.is_file():
                        continue
                    # The per-hit query-to-template index mapping stays with
                    # its fold. The server serialises those index pairs in a
                    # different order for every job, so they are not
                    # byte-identical even though the pairings are the same
                    # after sorting. They all normalise to one filename, so
                    # sharing them would keep one and drop the rest with no
                    # warning. They are ~2 KB each, so inline is free.
                    if args.minimal and not g.name.endswith("query_to_hit.json"):
                        continue
                    if args.inline_inputs or g.name.endswith("query_to_hit.json"):
                        files.append((g, d / f.name / g.name))
                        continue
                    stem = g.name[len(pre):] if pre and g.name.startswith(pre) else g.name
                    key = (f.name, tf)
                    bucket = shared_index.setdefault(key, {})
                    h = sha(g)
                    for oh, (ostem, _og) in bucket.items():
                        if ostem == stem and oh != h:
                            sys.exit(f"two different files both normalise to "
                                     f"{sub_name(f.name)}/{tf}/{stem}; refusing to "
                                     f"share them, re-run with --inline-inputs")
                    bucket[h] = (stem, g)
        plan.append((rel, d, tf, files))

    n_files = sum(len(f) for _, _, _, f in plan)
    shared_files = sum(len(v) for v in shared_index.values())
    nbytes = sum(s.stat().st_size for _, _, _, fs in plan for s, _ in fs)
    sbytes = sum(g.stat().st_size
                 for v in shared_index.values() for _, g in v.values())

    print(f'destination: {dest / TOP}')
    print(f"transfer mode: {'hardlink, no extra disk' if mode == 'link' else 'copy'}"
          + ("" if args.apply else "   (determined at --apply)"))
    print()
    print(f"{len(plan)} job folders, {n_files} files, {nbytes / 1e6:.1f} MB")
    if not args.inline_inputs:
        print(f"shared inputs: {shared_files} files, {sbytes / 1e6:.1f} MB "
              f"(deduplicated across folds)")
    print(f"total: {(nbytes + sbytes) / 1e6:.1f} MB")
    print()
    by_branch = {}
    for _, d, _, fs in plan:
        branch = "/".join(d.parts[1:-1]) or d.parts[-1]
        by_branch.setdefault(branch, 0)
        by_branch[branch] += 1
    for b, n in sorted(by_branch.items()):
        print(f"  {b:<42} {n:>3} folds")

    if not args.apply:
        print()
        print("dry run. re-run with --apply to stage.")
        return

    counts = {"link": 0, "copy": 0, "skip": 0}
    for rel, d, tf, files in plan:
        for s, t in files:
            counts[link_or_copy(s, dest / t, mode)] += 1
        if not args.inline_inputs:
            (dest / d).mkdir(parents=True, exist_ok=True)
            (dest / d / "Inputs.txt").write_text(
                f"The MSAs and template structures this fold used are shared with\n"
                f"every other {tf} fold, because they depend only on the protein\n"
                f"sequence and are byte-identical across constructs. They are in\n\n"
                f"    {TOP}/Shared Inputs/MSAs/{tf}/\n"
                f"    {TOP}/Shared Inputs/Templates/{tf}/\n\n"
                f"so this folder is not a self-contained AlphaFold Server download.\n"
                f"See Manifest.tsv at the top level.\n")

    for (kind, tf), files in sorted(shared_index.items()):
        sub = sub_name(kind)
        for _h, (stem, g) in sorted(files.items(), key=lambda kv: kv[1][0]):
            counts[link_or_copy(g, dest / TOP / "Shared Inputs" / sub / tf / stem,
                                mode)] += 1

    # The experiment's inputs, so the Drive copy is self-contained: what the
    # server was asked for alongside what it returned. Tiny, and it means
    # nobody has to clone the repo to see which construct a fold is.
    for rel, srcdir in (("Job Definitions", ROOT / "data" / "jobs"),
                        ("Panel and Design Tables", ROOT / "data" / "panel")):
        if not srcdir.is_dir():
            continue
        for f in sorted(srcdir.rglob("*")):
            if not f.is_file():
                continue
            if f.suffix.lower() not in (".json", ".tsv", ".csv", ".md"):
                continue
            if "templateless" in f.parts or "replica" in f.parts:
                continue
            counts[link_or_copy(
                f, dest / TOP / "Experiment Inputs" / rel / f.relative_to(srcdir),
                mode)] += 1

    extras = [f"Negative Ctrls/{DINUC_FOLDER}"]
    if not args.minimal:
        extras.append("Archives")
    for extra in extras:
        (dest / TOP / extra).mkdir(parents=True, exist_ok=True)

    # Top-level files that belong with the data rather than with any one fold.
    # terms_of_use.md is not optional: the server's output terms require it to
    # travel with the output, and it sits beside the folds rather than inside
    # one, so the per-fold walk above never sees it.
    for f in sorted(AF3.iterdir()):
        if f.is_file() and f.name not in ("README.md", "manifest.tsv"):
            counts[link_or_copy(f, dest / TOP / f.name, mode)] += 1

    # The raw ZIPs. They are the immutable provenance: the unpacked tree can be
    # rebuilt from them and not the other way round, since unpacking loses the
    # record of which download a fold came from. Hardlinked, so free.
    arch = AF3 / "archives"
    if arch.is_dir() and not args.minimal:
        for f in sorted(arch.rglob("*")):
            if f.is_file():
                counts[link_or_copy(
                    f, dest / TOP / "Archives" / f.relative_to(arch), mode)] += 1

    write_manifest(dest, plan, shared_index, args.inline_inputs)
    write_readme(dest, plan, shared_index, args.inline_inputs)
    print()
    print(f"staged: {counts['link']} hardlinked, {counts['copy']} copied, "
          f"{counts['skip']} already present")
    print(f"upload {dest / TOP} to Drive, or point --apply at the mounted "
          f"Drive folder to write straight into it")


def write_manifest(dest, plan, shared_index, inline):
    cols = ["drive_path", "repo_path", "tf", "construct", "batch", "class",
            "is_replicate", "n_models", "shared_inputs", "job_request_sha256_16"]
    out = dest / TOP / "Manifest.tsv"
    folds = {}
    for r in csv.DictReader(open(SUMMARY)):
        folds.setdefault(r["af3_dir"], r)
    with open(out, "w") as fh:
        fh.write("# One row per fold in this folder. Written by "
                 "scripts/stage_for_drive.py in the af3-tf-dna-specificity repo.\n")
        fh.write("# job_request_sha256_16 identifies which construct a folder holds\n"
                 "# regardless of its name or location. Compare it after any sync.\n")
        fh.write("\t".join(cols) + "\n")
        for rel, d, tf, files in plan:
            m = folds.get(rel)
            jr = next(iter((AF3 / rel).glob("*job_request.json")), None)
            fh.write("\t".join([
                str(d), rel, tf,
                m["label"] if m else Path(rel).name,
                m["batch"] if m else "",
                m["construct_class"] if m else "excluded",
                m["is_replicate"] if m else "",
                str(len(list((AF3 / rel).glob("*summary_confidences_*.json")))),
                "inline" if inline else f"Shared Inputs/*/{tf}",
                sha(jr)[:16] if jr else "",
            ]) + "\n")


def write_readme(dest, plan, shared_index, inline):
    nf = sum(len(f) for _, _, _, f in plan)
    sb = sum(g.stat().st_size
             for v in shared_index.values() for _, g in v.values())
    nb = sum(s.stat().st_size for _, _, _, fs in plan for s, _ in fs)
    (dest / TOP / "README.md").write_text(f"""# AlphaFold Results

Raw AlphaFold Server output for the CSB471 TF-DNA specificity project.
{len(plan)} folds, {nf} files, {(nb + sb) / 1e9:.2f} GB.

Generated by `scripts/stage_for_drive.py` in the `af3-tf-dna-specificity`
repo. The repo holds the code, the job definitions and the derived tables;
this folder holds the bytes the server returned.

## Folders

| Folder | What |
|---|---|
| `Batch 1 Crystal Complexes/` | the 10 panel TFs on their crystal DNA |
| `Batch 2 Graded Sets/` | per TF, the cognate site and the graded substitution ladder |
| `Negative Ctrls/Batch 2/` | per TF, the scrambled, GC-matched random and swapped-site controls |
| `Negative Ctrls/Dinucelotide shuffled/` | empty, see note below |
| `Shared Inputs/` | the MSAs and template structures the server used |
| `Excluded/` | valid folds the design no longer calls for, and duplicate submissions |
| `Archives/` | the raw ZIPs as downloaded |
| `Manifest.tsv` | one row per fold, with a hash that identifies it |

## Inside a fold folder

`*_model_0.cif` through `_model_4.cif` are the five predicted structures.
`*_summary_confidences_*.json` carry pTM, ipTM, chain-pair ipTM and PAE,
has_clash and fraction_disordered. `*_full_data_*.json` carry the PAE matrix,
contact probabilities and per-atom pLDDT. `*_job_request.json` is what the
server actually folded, after its own rewrites.

**The five models are diffusion samples from one seed, not five seeds.**
Resubmitting a job with the same seed returns bit-identical output, so
seed-to-seed variance needs distinct values in `modelSeeds`.

{'' if inline else '''`Inputs.txt` points at the Shared Inputs folder for that protein. The MSAs
and templates depend only on the protein sequence and are byte-identical
across every construct of a TF, so they are stored once instead of 55 times.
That saves 334 MB and means a fold folder is not a self-contained download.
'''}
## Two things not to do

**Do not read a construct out of a folder name.** The server lowercases job
names and rewrites `+` to `_` irreversibly, and two batch 1 jobs use a
different TF token than the panel CSV. Folder names here are for browsing.
Every script identifies a fold by the protein and DNA sequences inside its
`job_request.json`.

**Do not average over `Excluded/Duplicate Submission/`.** Those are the same
job submitted twice and the numbers are bit-identical, so including them
double counts one fold.

## Dinucelotide shuffled

That folder is empty because the control does not exist yet. It is worth
building: the GC-matched random controls score nearly as high as the cognate
sites despite carrying the largest PWM penalty, which suggests the
discrimination that does exist tracks base composition rather than site
recognition. A dinucleotide-preserving shuffle holds stacking and
minor-groove-shape propensity fixed while destroying the site, which is the
control that separates those two explanations. A mononucleotide shuffle,
which is what `scrambled` is, does not.

Note the folder name is spelled "Dinucelotide" in Drive. Left as created so
links do not break.
""")


if __name__ == "__main__":
    main()
