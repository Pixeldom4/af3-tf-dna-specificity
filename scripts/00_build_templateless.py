#!/usr/bin/env python3
"""
Build local-AF3-dialect job JSONs for the templateless arm.

Why this exists
---------------
Batch 1 and batch 2 were folded on alphafoldserver.com, which silently rewrote
the submission: dialect v1 -> v3, and useStructureTemplate: true added to
every protein chain (see docs/methods_notes.md). Retrieved templates included
same-family protein-DNA complexes. Server confidence numbers are therefore not
template-free, and any comparison using them as a baseline confounds sequence
effects with template retrieval.

This script emits the templateless counterpart, for open-source AlphaFold 3
with template search explicitly disabled via "templates": [].

It converts the SERVER job definitions directly rather than recombining
proteins and DNA from the construct tables. That guarantees each templateless
job folds the identical duplex and the identical protein as its server
counterpart, so the arms are paired one to one.

Inputs : data/jobs/batch1_crystal_complexes.json
         data/jobs/batch2_design_gcn4_pho4_zif268.json
         data/jobs/batch2_design_lambdaci_lexa_fis.json
         data/panel/job_map.tsv

Outputs: data/jobs/templateless/msa/<TF>.json    10 jobs, one per unique
                                                 protein. Run with
                                                 --norun_inference once; the
                                                 MSAs are then reused by every
                                                 fold job.
         data/jobs/templateless/fold/<name>.json 82 jobs, templates disabled.
         data/jobs/templateless/manifest.tsv

Groups:
  crystal  10 jobs, the batch 1 crystal complexes, seed 20261129.
  batch2   72 jobs, the batch 2 design, seed 20261201. 6 TFs x 12 constructs.

MSAs are keyed by PROTEIN SEQUENCE, not by TF name or job name. Every batch 2
protein is byte-identical to its batch 1 counterpart (verified 2026-12-01), so
10 MSAs cover all 82 folds. An unrecognised protein is a hard error rather
than a silent extra MSA run.

Dialect notes (docs/input.md, read 2026-12-01):
  - version 2. The docs contradict themselves: one line says "1 or 2", a later
    section lists up to 4. Version 2 is the one that added unpairedMsaPath,
    which is what the cached-MSA reuse depends on.
  - Entity keys are protein / dna / ligand. There is no "ion" type: ions are
    ligand entities with ccdCodes. The server dialect's dnaSequence and ion
    keys do not exist here.
  - templates: [] disables template search. OMITTING the field means SEARCH,
    so its absence would silently reintroduce the problem this arm exists to
    remove.
  - unpairedMsa and pairedMsa must both be null or both non-null. For cached
    MSAs we set unpairedMsaPath plus pairedMsa "", the docs' recommended
    unpaired-only form.

Job names follow the same rule the server imposes, [A-Za-z0-9_]{1,60} with no
"+", even though these never reach the server. Keeping the rule means a
templateless directory name lowercases to the same stem as its server
counterpart, so the two arms line up by inspection as well as by sequence.
"""
import csv
import json
import re
import string
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
JOBS = ROOT / "data" / "jobs"
JOB_MAP = ROOT / "data" / "panel" / "job_map.tsv"
OUT = JOBS / "templateless"

BATCH1 = JOBS / "batch1_crystal_complexes.json"
BATCH2 = [
    JOBS / "batch2_design_gcn4_pho4_zif268.json",
    JOBS / "batch2_design_lambdaci_lexa_fis.json",
]

VERSION = 2
MSA_DIR_ON_HOST = "/opt/af_msa"
NAME_RE = re.compile(r"^[A-Za-z0-9_]{1,60}$")


def load_tf_by_job():
    out = {}
    for line in JOB_MAP.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split("\t")
        if parts[0] == "job_name":
            continue
        out[parts[0]] = {"tf": parts[2], "pdb": parts[3]}
    return out


def split_entities(job):
    """Pull protein, DNA and cofactors out of a server-dialect job."""
    protein, dna, cofactors = None, [], []
    for entity in job["sequences"]:
        key = next(iter(entity))
        val = entity[key]
        if key == "proteinChain":
            protein = {"sequence": val["sequence"], "count": val.get("count", 1)}
        elif key == "dnaSequence":
            dna.append({"sequence": val["sequence"], "count": val.get("count", 1)})
        elif key == "ion":
            cofactors.append({"ccd": val["ion"], "count": val.get("count", 1)})
        elif key == "ligand":
            cofactors.append({"ccd": val["ligand"], "count": val.get("count", 1)})
        else:
            raise ValueError(f"unknown entity key {key!r} in {job['name']}")
    if protein is None:
        raise ValueError(f"no proteinChain in {job['name']}")
    if not dna:
        raise ValueError(f"no dnaSequence in {job['name']}")
    return protein, dna, cofactors


def build(name, protein, dna, cofactors, seed, msa_path=None):
    pool = list(string.ascii_uppercase)

    def take(n):
        if n > len(pool):
            raise ValueError(f"{name}: more than 26 chains")
        return [pool.pop(0) for _ in range(n)]

    pid = take(protein["count"])
    pentity = {
        "id": pid[0] if len(pid) == 1 else pid,
        "sequence": protein["sequence"],
        "templates": [],
    }
    if msa_path is None:
        pentity["unpairedMsa"] = None
        pentity["pairedMsa"] = None
    else:
        pentity["unpairedMsaPath"] = msa_path
        pentity["pairedMsa"] = ""

    seqs = [{"protein": pentity}]
    for d in dna:
        for cid in take(d["count"]):
            seqs.append({"dna": {"id": cid, "sequence": d["sequence"]}})
    for cof in cofactors:
        cid = take(cof["count"])
        seqs.append({"ligand": {
            "id": cid[0] if len(cid) == 1 else cid,
            "ccdCodes": [cof["ccd"]],
        }})

    return {
        "name": name,
        "modelSeeds": [seed],
        "sequences": seqs,
        "dialect": "alphafold3",
        "version": VERSION,
    }


def main():
    tf_by_job = load_tf_by_job()
    b1 = json.loads(BATCH1.read_text())

    (OUT / "msa").mkdir(parents=True, exist_ok=True)
    (OUT / "fold").mkdir(parents=True, exist_ok=True)
    for stale in (OUT / "fold").glob("*.json"):
        stale.unlink()

    # protein sequence -> TF, built from batch 1. This is the MSA key.
    tf_by_seq = {}
    b1_by_tf = {}
    for job in b1:
        meta = tf_by_job[job["name"]]
        protein, dna, cofactors = split_entities(job)
        tf_by_seq[protein["sequence"]] = meta["tf"]
        b1_by_tf[meta["tf"]] = {"protein": protein, "dna": dna,
                                "cofactors": cofactors, "pdb": meta["pdb"],
                                "seed": job["modelSeeds"][0]}

    manifest, seen = [], set()

    def emit(name, protein, dna, cofactors, seed, group, source):
        name = name.replace("+", "_")
        if not NAME_RE.match(name):
            raise ValueError(f"illegal job name {name!r}")
        if name in seen:
            raise ValueError(f"duplicate job name {name!r}")
        seen.add(name)
        tf = tf_by_seq.get(protein["sequence"])
        if tf is None:
            raise ValueError(
                f"{name}: protein not present in batch 1, so no cached MSA "
                f"exists for it: {protein['sequence'][:30]}...")
        j = build(name, protein, dna, cofactors, seed,
                  msa_path=f"{MSA_DIR_ON_HOST}/{tf}.a3m")
        (OUT / "fold" / f"{name}.json").write_text(json.dumps(j, indent=2) + "\n")
        manifest.append({"name": name, "tf": tf, "group": group,
                         "seed": seed, "source_file": source,
                         "n_dna": sum(d["count"] for d in dna)})

    # --- MSA phase inputs: one per unique protein ---
    for tf, rec in sorted(b1_by_tf.items()):
        j = build(f"msa_{tf}", rec["protein"], rec["dna"], rec["cofactors"],
                  rec["seed"])
        (OUT / "msa" / f"{tf}.json").write_text(json.dumps(j, indent=2) + "\n")

    # --- Group crystal: the batch 1 constructs, templateless ---
    for job in b1:
        meta = tf_by_job[job["name"]]
        protein, dna, cofactors = split_entities(job)
        emit(f"projE_TL_{meta['tf']}_{meta['pdb']}_crystal",
             protein, dna, cofactors, job["modelSeeds"][0],
             "crystal", BATCH1.name)

    # --- Group batch2: the 72 designed constructs, templateless ---
    for path in BATCH2:
        for job in json.loads(path.read_text()):
            protein, dna, cofactors = split_entities(job)
            emit(job["name"].replace("projE_B2_", "projE_TL_"),
                 protein, dna, cofactors, job["modelSeeds"][0],
                 "batch2", path.name)

    with (OUT / "manifest.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "name", "tf", "group", "seed", "source_file", "n_dna"])
        w.writeheader()
        w.writerows(manifest)

    from collections import Counter
    per_group = Counter(m["group"] for m in manifest)
    per_tf = Counter(m["tf"] for m in manifest)
    print(f"msa jobs  : {len(list((OUT / 'msa').glob('*.json')))}")
    print(f"fold jobs : {len(list((OUT / 'fold').glob('*.json')))}")
    for g in sorted(per_group):
        print(f"  {g:<9}{per_group[g]:>4}")
    print("per TF    : " + ", ".join(f"{t}={n}" for t, n in sorted(per_tf.items())))
    print(f"seeds     : {sorted({m['seed'] for m in manifest})}")
    print("templates : [] on every protein chain")


if __name__ == "__main__":
    main()
