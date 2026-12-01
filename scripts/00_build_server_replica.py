#!/usr/bin/env python3
"""
Build local-AF3 jobs that reuse the SERVER's own MSAs and templates.

Purpose
-------
The AlphaFold Server returns, in every job directory, the inputs it actually
used:

    msas/*_unpaired_msa_chains_*.a3m    the unpaired MSA
    msas/*_paired_msa_chains_*.a3m      the paired MSA
    templates/*_template_hit_N_*.cif    4 template structures
    templates/*_query_to_hit.json       name + queryIndices + templateIndices

Three properties, all verified on 2026-12-01 against af3_results/, make those
reusable for constructs the server never folded:

  1. Both MSAs are byte-identical across every construct of a given protein,
     and between batch 1 and batch 2. They depend on the protein only.
     (Checked by md5: all 15 Gcn4 jobs agree, all 12 Pho4 jobs agree.)
  2. The template hits contain NO DNA: 0 of 275 hit .cif files contain a
     polydeoxyribonucleotide entity, and the hit set is identical across
     constructs of a protein (one distinct set-hash per protein). So the
     templates do not depend on the duplex either.
  3. Every batch 2 protein is byte-identical to its batch 1 counterpart.

Together those mean the server's inputs for a protein can be replayed for any
duplex, including the 32 designed constructs the server has not folded.

Two arms, emitted on IDENTICAL MSAs so they differ in exactly one variable:

  arm_b  "replica"      server MSAs + server templates. Against the server's
                        own numbers this calibrates the replica; for the 32
                        unfolded constructs it is the production run.
  arm_c  "templateless" server MSAs + "templates": []. Against arm_b this
                        isolates the template effect with MSA, weights, seed
                        and sequence all held constant.

Each job is tagged calibration or production in the manifest. A calibration
job has a server fold to compare against; a production job does not, and is
only poolable with server results if calibration holds.

CAVEAT to carry into Methods. Calibration strength is very unevenly
distributed, and is weakest exactly where production need is greatest:
LambdacI has 12 constructs to produce and 1 server fold to check against,
Fis has 9 to produce and 3 to check. Gcn4 and Zif268, with 12 checks each,
need no production folds. Do not claim blanket server/local equivalence from
the pooled agreement alone; report it per protein.

What this CANNOT replicate: the model weights. Whether the hosted server runs
the same checkpoint as the public release is not verifiable here, and sampler
numerics sit on top of that. Identical inputs do not guarantee identical
output, which is the entire reason the calibration set exists.

Inputs : data/jobs/batch1_crystal_complexes.json
         data/jobs/batch2_design_*.json
         data/panel/job_map.tsv
         af3_results/<dir>/msas/, af3_results/<dir>/templates/

Outputs: data/jobs/replica/arm_b/<name>.json
         data/jobs/replica/arm_c/<name>.json
         data/jobs/replica/manifest.tsv
         data/jobs/replica/assets/<TF>/...   staged server inputs to ship
"""
import csv
import json
import os
import re
import shutil
import string
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
JOBS = ROOT / "data" / "jobs"
RESULTS = ROOT / "af3_results"
JOB_MAP = ROOT / "data" / "panel" / "job_map.tsv"
OUT = JOBS / "replica"

BATCH1 = JOBS / "batch1_crystal_complexes.json"
BATCH2 = [
    JOBS / "batch2_design_gcn4_pho4_zif268.json",
    JOBS / "batch2_design_lambdaci_lexa_fis.json",
]

VERSION = 2
ASSETS_ON_HOST = "/opt/server_assets"
NAME_RE = re.compile(r"^[A-Za-z0-9_]{1,60}$")


def load_job_map():
    out = {}
    for line in JOB_MAP.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        p = line.split("\t")
        if p[0] == "job_name":
            continue
        out[p[0]] = {"tf": p[2], "pdb": p[3], "dir": p[1]}
    return out


def load_results_manifest():
    """server job name -> path under af3_results/.

    Reads the manifest that scripts/organize_af3_results.py writes, rather
    than scanning directory names. af3_results/ is a nested tree
    (batch1_crystal_complexes/<TF>_<PDB>/, batch2_graded_sets/<TF>/<LABEL>/)
    and was reorganised on 2026-12-01, so paths are not derivable from job
    names. docs/af3_results_layout.md also warns against parsing them.

    Rows under excluded/ are skipped: those folds are real but are not part of
    the current design (superseded, duplicate, or not this project).
    """
    mf = RESULTS / "manifest.tsv"
    if not mf.exists():
        raise SystemExit(f"{mf} not found; run scripts/organize_af3_results.py")
    out, header = {}, None
    for line in mf.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split("\t")
        if header is None:
            header = parts
            continue
        row = dict(zip(header, parts))
        if row["path"].startswith("excluded/"):
            continue
        out[row["server_job_name"]] = row["path"]
    return out


def split_entities(job):
    protein, dna, cof = None, [], []
    for e in job["sequences"]:
        k = next(iter(e))
        v = e[k]
        if k == "proteinChain":
            protein = {"sequence": v["sequence"], "count": v.get("count", 1)}
        elif k == "dnaSequence":
            dna.append({"sequence": v["sequence"], "count": v.get("count", 1)})
        elif k == "ion":
            cof.append({"ccd": v["ion"], "count": v.get("count", 1)})
        elif k == "ligand":
            cof.append({"ccd": v["ligand"], "count": v.get("count", 1)})
        else:
            raise ValueError(f"unknown entity {k!r} in {job['name']}")
    if protein is None or not dna:
        raise ValueError(f"{job['name']}: missing protein or dna")
    return protein, dna, cof


def stage_assets(tf, server_dir):
    """Copy one protein's server MSAs and templates into assets/<TF>/.

    Returns (unpaired_name, paired_name, [(cif_name, qi, ti), ...]).
    """
    src = RESULTS / server_dir
    dst = OUT / "assets" / tf
    dst.mkdir(parents=True, exist_ok=True)

    msas = src / "msas"
    unpaired = [p for p in msas.glob("*unpaired_msa*.a3m")]
    paired = [p for p in msas.glob("*paired_msa*.a3m") if "unpaired" not in p.name]
    if not unpaired or not paired:
        raise ValueError(f"{tf}: server MSAs missing in {server_dir}")
    shutil.copyfile(unpaired[0], dst / "unpaired.a3m")
    shutil.copyfile(paired[0], dst / "paired.a3m")

    q2h = list((src / "templates").glob("*query_to_hit.json"))
    if not q2h:
        raise ValueError(f"{tf}: no query_to_hit.json in {server_dir}")
    hits = []
    for i, entry in enumerate(json.loads(q2h[0].read_text())):
        cif_src = src / "templates" / entry["name"]
        if not cif_src.exists():
            raise ValueError(f"{tf}: template cif {entry['name']} missing")
        cif_name = f"hit_{i}.cif"
        shutil.copyfile(cif_src, dst / cif_name)
        hits.append((cif_name, entry["queryIndices"], entry["templateIndices"]))
    return "unpaired.a3m", "paired.a3m", hits


def build(name, protein, dna, cof, seed, tf, templates):
    pool = list(string.ascii_uppercase)

    def take(n):
        if n > len(pool):
            raise ValueError(f"{name}: >26 chains")
        return [pool.pop(0) for _ in range(n)]

    base = f"{ASSETS_ON_HOST}/{tf}"
    pid = take(protein["count"])
    pent = {
        "id": pid[0] if len(pid) == 1 else pid,
        "sequence": protein["sequence"],
        # The server's own MSAs, both of them, so the arms differ only in
        # templates. version 2 is required for the *Path fields.
        "unpairedMsaPath": f"{base}/unpaired.a3m",
        "pairedMsaPath": f"{base}/paired.a3m",
        "templates": templates,
    }
    seqs = [{"protein": pent}]
    for d in dna:
        for cid in take(d["count"]):
            seqs.append({"dna": {"id": cid, "sequence": d["sequence"]}})
    for c in cof:
        cid = take(c["count"])
        seqs.append({"ligand": {"id": cid[0] if len(cid) == 1 else cid,
                                "ccdCodes": [c["ccd"]]}})
    return {"name": name, "modelSeeds": [seed], "sequences": seqs,
            "dialect": "alphafold3", "version": VERSION}


def main():
    jm = load_job_map()
    b1 = json.loads(BATCH1.read_text())

    for arm in ("arm_b", "arm_c"):
        (OUT / arm).mkdir(parents=True, exist_ok=True)
        for stale in (OUT / arm).glob("*.json"):
            stale.unlink()

    # protein sequence -> TF, and the canonical server dir per TF (batch 1,
    # which exists for all 10 and whose MSAs/templates are identical to batch 2)
    results = load_results_manifest()

    tf_by_seq, dir_by_tf = {}, {}
    for job in b1:
        meta = jm[job["name"]]
        protein, _, _ = split_entities(job)
        tf_by_seq[protein["sequence"]] = meta["tf"]
        path = results.get(job["name"])
        if path is None:
            raise ValueError(
                f"no server output listed for {job['name']}, so there is no "
                f"MSA or template source for {meta['tf']}")
        dir_by_tf[meta["tf"]] = path

    # stage one asset bundle per protein
    assets = {}
    for tf, d in sorted(dir_by_tf.items()):
        assets[tf] = stage_assets(tf, d)

    def server_dir_for(construct_name):
        return results.get(construct_name, "")

    manifest, seen = [], set()

    def emit(src_name, protein, dna, cof, seed, group):
        tf = tf_by_seq.get(protein["sequence"])
        if tf is None:
            raise ValueError(f"{src_name}: protein has no server MSA")
        _, _, hits = assets[tf]
        sdir = server_dir_for(src_name)
        role = "calibration" if sdir else "production"

        tmpl = [{"mmcifPath": f"{ASSETS_ON_HOST}/{tf}/{c}",
                 "queryIndices": qi, "templateIndices": ti} for c, qi, ti in hits]

        for arm, templates in (("arm_b", tmpl), ("arm_c", [])):
            tag = "RB" if arm == "arm_b" else "RC"
            name = (src_name.replace("projE_B2_", f"projE_{tag}_")
                            .replace("projE_B1_", f"projE_{tag}_")).replace("+", "_")
            if not NAME_RE.match(name):
                raise ValueError(f"illegal name {name!r}")
            if name in seen:
                raise ValueError(f"duplicate name {name!r}")
            seen.add(name)
            j = build(name, protein, dna, cof, seed, tf, templates)
            (OUT / arm / f"{name}.json").write_text(json.dumps(j, indent=2) + "\n")
            manifest.append({"name": name, "arm": arm, "tf": tf, "group": group,
                             "construct": src_name, "seed": seed,
                             "role": role, "server_dir": sdir,
                             "n_templates": len(templates)})

    for job in b1:
        protein, dna, cof = split_entities(job)
        emit(job["name"], protein, dna, cof, job["modelSeeds"][0], "crystal")
    for path in BATCH2:
        for job in json.loads(path.read_text()):
            protein, dna, cof = split_entities(job)
            emit(job["name"], protein, dna, cof, job["modelSeeds"][0], "batch2")

    with (OUT / "manifest.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "name", "arm", "tf", "group", "construct", "seed", "role",
            "server_dir", "n_templates"])
        w.writeheader()
        w.writerows(manifest)

    from collections import Counter
    print(f"arm_b jobs : {len(list((OUT/'arm_b').glob('*.json')))}")
    print(f"arm_c jobs : {len(list((OUT/'arm_c').glob('*.json')))}")
    roles = Counter((m["arm"], m["role"]) for m in manifest)
    for k in sorted(roles):
        print(f"  {k[0]} {k[1]:<12} {roles[k]:>4}")
    print()
    print("calibration / production per TF (arm_b):")
    for tf in sorted(dir_by_tf):
        c = sum(1 for m in manifest if m["arm"] == "arm_b" and m["tf"] == tf
                and m["role"] == "calibration")
        p = sum(1 for m in manifest if m["arm"] == "arm_b" and m["tf"] == tf
                and m["role"] == "production")
        flag = "  <-- thin calibration" if (p > 0 and c <= 3) else ""
        print(f"  {tf:<14} calibration={c:<3} production={p:<3}{flag}")
    sz = sum(f.stat().st_size for f in (OUT / "assets").rglob("*") if f.is_file())
    print(f"\nstaged server assets: {sz/1e6:.1f} MB across {len(assets)} proteins")


if __name__ == "__main__":
    main()
