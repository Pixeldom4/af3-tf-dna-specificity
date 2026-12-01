#!/usr/bin/env python3
"""
Build the local-AF3 jobs for P3 (seed variance) and the strand-order test.

Both run on the REPLICA arm (arm_b): open-source AlphaFold 3 fed the server's
own MSAs and templates. scripts/02_calibrate_replica.py showed arm_b
reproduces the server's ipTM to within the server's published precision
(+/-0.01) on 49 of 50 calibration constructs, so spread measured here stands
in for spread the server would show. The server itself cannot give P3: it is
a deterministic function of (sequences, seed), and every server fold in this
project used one seed.

Jobs are derived from the committed arm_b job files, not rebuilt from the
construct tables, so each one is byte-for-byte the arm_b input except for the
field under test. Two kinds:

  P3  projE_P3_<construct>   same input, modelSeeds = P3_SEEDS (4 new seeds).
      The arm_b run already holds the original seed, so each designed
      construct ends up with 5 seeds x 5 diffusion samples.

  SS  projE_SS_<construct>   the two DNA strands listed in the OPPOSITE order,
      modelSeeds = [original seed] + SS_EXTRA. Each swapped seed therefore
      has an unswapped partner at the identical seed (arm_b for the original
      seed, the P3 job for the others), so swap effects can be tested
      PAIRED against seed noise rather than inferred from 2 accidental pairs.

The 30 dinucleotide-shuffled controls (designed outside this repo, registered
by 00_register_dinuc_controls.py) have no arm_b job. They are built here from
their TF's arm_b crystal job: same protein entity, MSAs, templates and
cofactors, with the shuffled duplex substituted. Their P3 job carries the
seed the server used plus P3_SEEDS, so they too get 5 seeds.

Skipped for SS: any job whose DNA is one self-complementary strand with
count 2 (LexA 3JSO), where there is no order to swap.

Outputs data/jobs/p3_strand/{p3,ss}/<name>.json and manifest.tsv
"""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REP = ROOT / "data" / "jobs" / "replica"
DINUC_JSON = ROOT / "data" / "jobs" / "negctrl_dinuc_shuffled.json"
DINUC_TSV = ROOT / "data" / "panel" / "sets" / "negctrl_dinuc_shuffled.tsv"
OUT = ROOT / "data" / "jobs" / "p3_strand"

P3_SEEDS = [20261202, 20261203, 20261204, 20261205]
SS_EXTRA = P3_SEEDS[:2]

TF_FROM_SERVER_NAME = {          # dinuc server names use free-text TF tokens
    "CAP": "CAP_CRP", "Fis": "Fis", "Gal4": "Gal4", "Gcn4": "Gcn4",
    "Lambda": "LambdacI", "LexA": "LexA", "Pho4": "Pho4", "Put3": "Put3",
    "Rap1": "Rap1", "Zif268": "Zif268_EGR1",
}


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def dna_entities(job):
    return [e for e in job["sequences"] if "dna" in e]


def with_swapped_dna(job):
    """Same job, the DNA entities in reverse order, chain ids reassigned so
    ids still run A.. in listing order (protein, dna, ligands)."""
    prot = [e for e in job["sequences"] if "protein" in e]
    dna = dna_entities(job)
    lig = [e for e in job["sequences"] if "ligand" in e]
    seqs = json.loads(json.dumps(prot + dna[::-1] + lig))
    pool = [chr(c) for c in range(ord("A"), ord("Z") + 1)]

    def take(n):
        out = [pool.pop(0) for _ in range(n)]
        return out[0] if n == 1 else out

    for e in seqs:
        v = next(iter(e.values()))
        n = len(v["id"]) if isinstance(v["id"], list) else 1
        v["id"] = take(n)
    return seqs


def main():
    man = list(csv.DictReader((REP / "manifest.tsv").open(), delimiter="\t"))
    arm_b = [m for m in man if m["arm"] == "arm_b"]
    for kind in ("p3", "ss"):
        (OUT / kind).mkdir(parents=True, exist_ok=True)
        for f in (OUT / kind).glob("*.json"):
            f.unlink()

    rows, crystal_by_tf = [], {}

    def write(kind, name, job, meta):
        assert len(name) <= 60 and name.replace("_", "").isalnum(), name
        (OUT / kind / f"{name}.json").write_text(json.dumps(job, indent=2) + "\n")
        rows.append({"name": name, "kind": kind, **meta,
                     "seeds": ",".join(map(str, job["modelSeeds"]))})

    for m in arm_b:
        job = json.loads((REP / "arm_b" / f"{m['name']}.json").read_text())
        if m["group"] == "crystal":
            crystal_by_tf[m["tf"]] = job
        base = m["name"].replace("projE_RB_", "")
        orig_seed = int(job["modelSeeds"][0])
        meta = {"tf": m["tf"], "group": m["group"], "construct": m["construct"],
                "base_rb": m["name"], "orig_seed": orig_seed}

        p3 = dict(job, name=f"projE_P3_{base}", modelSeeds=P3_SEEDS)
        write("p3", p3["name"], p3, meta)

        dna = dna_entities(job)
        if len(dna) < 2 or dna[0]["dna"]["sequence"] == dna[1]["dna"]["sequence"]:
            continue                               # one strand x2, nothing to swap
        ss = dict(job, name=f"projE_SS_{base}",
                  modelSeeds=[orig_seed] + SS_EXTRA,
                  sequences=with_swapped_dna(job))
        write("ss", ss["name"], ss, meta)

    # dinucleotide-shuffled controls
    tsv = [r for r in csv.DictReader(
        (l for l in DINUC_TSV.open() if not l.startswith("#")), delimiter="\t")]
    by_server = {r["server_job_name"].strip(): r for r in tsv}
    for sj in json.loads(DINUC_JSON.read_text()):
        r = by_server[sj["name"].strip()]
        tf = r["tf"]
        assert TF_FROM_SERVER_NAME[sj["name"].split()[0]] == tf, sj["name"]
        tmpl = crystal_by_tf[tf]
        sdna = [e["dnaSequence"]["sequence"] for e in sj["sequences"]
                if "dnaSequence" in e]
        assert len(sdna) == 2 and sdna[1] == rc(sdna[0]), sj["name"]
        assert sdna[0] == r["top_strand"], sj["name"]
        # protein must be the crystal protein, so the TF's server MSA applies
        sprot = [e["proteinChain"]["sequence"] for e in sj["sequences"]
                 if "proteinChain" in e]
        tprot = [e["protein"]["sequence"] for e in tmpl["sequences"]
                 if "protein" in e]
        assert sprot == tprot, f"{sj['name']}: protein differs from crystal job"
        # cofactors must match the crystal job's
        scof = sorted((next(iter(e.values())).get("ion")
                       or next(iter(e.values())).get("ligand"),
                       next(iter(e.values())).get("count", 1))
                      for e in sj["sequences"] if "ion" in e or "ligand" in e)
        tcof = sorted((e["ligand"]["ccdCodes"][0],
                       len(e["ligand"]["id"]) if isinstance(e["ligand"]["id"], list) else 1)
                      for e in tmpl["sequences"] if "ligand" in e)
        assert scof == tcof, f"{sj['name']}: cofactors {scof} != {tcof}"

        seqs = json.loads(json.dumps(tmpl["sequences"]))
        di = [i for i, e in enumerate(seqs) if "dna" in e]
        assert len(di) == 2
        seqs[di[0]]["dna"]["sequence"] = sdna[0]
        seqs[di[1]]["dna"]["sequence"] = sdna[1]
        base = f"{tf}_dinuc{r['replicate']}"
        server_seed = int(sj["modelSeeds"][0])
        job = dict(tmpl, sequences=seqs)
        meta = {"tf": tf, "group": "dinuc_shuffled", "construct": sj["name"].strip(),
                "base_rb": "", "orig_seed": server_seed}
        p3 = dict(job, name=f"projE_P3_{base}", modelSeeds=[server_seed] + P3_SEEDS)
        write("p3", p3["name"], p3, meta)
        ss = dict(job, name=f"projE_SS_{base}",
                  modelSeeds=[server_seed] + SS_EXTRA,
                  sequences=with_swapped_dna(job))
        write("ss", ss["name"], ss, meta)

    with (OUT / "manifest.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=[
            "name", "kind", "tf", "group", "construct", "base_rb",
            "orig_seed", "seeds"])
        w.writeheader()
        w.writerows(rows)

    from collections import Counter
    c = Counter((r["kind"], r["group"]) for r in rows)
    for k in sorted(c):
        print(f"{k[0]:<3} {k[1]:<15} {c[k]:>4}")
    nseed = sum(len(r["seeds"].split(",")) for r in rows)
    print(f"jobs {len(rows)}, seed-runs {nseed}, samples {nseed*5}")


if __name__ == "__main__":
    main()
