#!/usr/bin/env python3
"""
Step 1. Walk af3_results/ and flatten every AF3 job into one tidy table.

Identity is resolved by sequence, not by directory name. Three things make
name parsing unsafe:

  * The server lowercases job names for the directory, and rewrites "+" to
    "_", so projE_B2_Gcn4_T3A+A5C arrives as proje_b2_gcn4_t3a_a5c and is
    not recoverable from the name alone.
  * Two batch 1 job names use a different TF token than panel_in.csv, and
    the jobs are already folded so the names cannot be corrected.
  * The same job submitted twice lands in <name> and <name>_2.

So batch 1 is joined on af3_dir through data/panel/job_map.tsv, and batch 2
is joined on the canonical duplex of its DNA (a core and its reverse
complement are the same molecule, because AF3 is given both strands).
Anything that matches neither is reported as unresolved rather than guessed.

Outputs
  results/tables/af3_summary.csv    one row per (af3_dir, model)
  results/tables/af3_coverage.tsv   one row per design construct, folded or not

Both are regenerable. af3_results/ is gitignored, these tables are not.
"""

import csv
import glob
import json
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
AF3 = ROOT / "af3_results"
PANEL = ROOT / "data" / "panel"
JOBS = ROOT / "data" / "jobs"
OUT = ROOT / "results" / "tables"

FRACTION_DISORDERED_WARN = 0.25
PLDDT_WARN = 50.0


def job_dirs(base):
    """Every directory holding an AF3 job, at any depth, as a relative path.

    af3_results/ started flat, one directory per job named after the server's
    lowercased job name. scripts/organize_af3_results.py nests it by batch and
    TF so it can be browsed in a shared drive, so discovery walks rather than
    listing one level. A job directory never contains another, so the walk
    stops as soon as it finds a job_request.json.
    """
    out = []
    for dirpath, dirnames, filenames in os.walk(base):
        if any(f.endswith("job_request.json") for f in filenames):
            out.append(str(Path(dirpath).relative_to(base)))
            dirnames[:] = []
    return sorted(out)


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def canon(s):
    """Canonical duplex form: a strand and its reverse complement are one
    molecule, so they must key to the same thing."""
    return min(s, rc(s))


def read_tsv(path):
    with open(path) as fh:
        rows = [l for l in fh if not l.startswith("#")]
    return list(csv.DictReader(rows, delimiter="\t"))


# ------------------------------------------------------------------ design
def load_design():
    """Return (by_dir, by_duplex, constructs).

    by_dir      af3_dir -> identity, for batch 1 where names are authoritative
    by_duplex   (protein_sequence, canonical duplex) -> identity, for batch 2
    constructs  every designed construct, for the coverage report
    """
    by_dir, by_duplex, constructs = {}, {}, []

    jm = read_tsv(PANEL / "job_map.tsv")
    b1 = {j["name"]: j for j in json.load(open(JOBS / "batch1_crystal_complexes.json"))}
    for r in jm:
        ident = {"batch": "1", "tf": r["tf"], "pdb": r["pdb"],
                 "construct_class": r["construct_type"], "label": "crystal",
                 "job_name": r["job_name"], "core": "", "n_mut": "",
                 "severity_tier": "crystal", "readout_class": "",
                 "needs_affinity": "no", "delta_vs_wt": ""}
        by_dir[r["af3_dir"]] = ident
        job = b1.get(r["job_name"])
        constructs.append({**ident, "expect_dir": r["af3_dir"],
                           "duplex_key": _duplex_key(job) if job else None})

    # Walk the design table and resolve each row to its submitted job by
    # name. Do not key the design on the DNA strand: a swapped construct
    # carries another TF's core verbatim, so projE_B2_Gcn4_site_of_Zif268_EGR1
    # and projE_B2_Zif268_EGR1_wt have byte-identical strands and one would
    # silently overwrite the other. Only protein plus strand is unique.
    jobs_by_name, owner = {}, {}
    for p in sorted(JOBS.glob("batch2_design_*.json")):
        set_id = p.stem[len("batch2_design_"):]
        for job in json.load(open(p)):
            jobs_by_name[job["name"]] = job
            owner[job["name"]] = set_id

    for d in read_tsv(PANEL / "sets" / "batch2_all.tsv"):
        # "+" is illegal in an AlphaFold Server job name, so the generator
        # joins substitutions with "_" there while the design label keeps the
        # "+" notation. Same transform here or nothing matches.
        name = f"projE_B2_{d['tf']}_{d['label']}".replace("+", "_")
        job = jobs_by_name.get(name)
        if job is None:
            continue
        ident = {"batch": "2", "tf": d["tf"], "pdb": d["pdb"],
                 "construct_class": d["class"], "label": d["label"],
                 "job_name": name, "core": d["core"],
                 "n_mut": d["n_mut"], "severity_tier": d["severity_tier"],
                 "readout_class": d["readout_class"],
                 "needs_affinity": d["needs_affinity"],
                 "delta_vs_wt": d["delta_vs_wt"], "design_set": owner[name]}
        key = _duplex_key(job)
        assert key not in by_duplex, (
            f"{name} and {by_duplex[key]['job_name']} are the same complex")
        by_duplex[key] = ident
        constructs.append({**ident, "expect_dir": name.lower().replace("+", "_"),
                           "duplex_key": key})

    # The dinucleotide-shuffled negative controls. Designed and folded outside
    # this repo, so their design table is reverse engineered from the folds by
    # scripts/00_register_dinuc_controls.py. Batch "1c" because they are
    # length-matched to the crystal DNA, not to the 24 bp batch 2 constructs,
    # which makes them the matched control for batch 1 rather than batch 2.
    nc_tsv = PANEL / "sets" / "negctrl_dinuc_shuffled.tsv"
    nc_json = JOBS / "negctrl_dinuc_shuffled.json"
    if nc_tsv.exists() and nc_json.exists():
        nc_jobs = {j["name"]: j for j in json.load(open(nc_json))}
        for d in read_tsv(nc_tsv):
            job = nc_jobs.get(d["server_job_name"])
            if job is None:
                continue
            ident = {"batch": "1c", "tf": d["tf"], "pdb": d["pdb"],
                     "construct_class": "dinuc_shuffled", "label": d["label"],
                     "job_name": d["server_job_name"], "core": d["core"],
                     "n_mut": "", "severity_tier": "nonbinder",
                     "readout_class": "", "needs_affinity": "no",
                     "delta_vs_wt": "", "design_set": "dinuc_shuffled"}
            key = _duplex_key(job)
            if key in by_duplex:
                continue
            by_duplex[key] = ident
            constructs.append({**ident, "expect_dir": d["af3_dir"],
                               "duplex_key": key})
    return by_dir, by_duplex, constructs


def _duplex_key(job):
    prot = tuple(sorted((s["proteinChain"]["sequence"], s["proteinChain"].get("count", 1))
                        for s in job["sequences"] if "proteinChain" in s))
    dna = [s["dnaSequence"]["sequence"] for s in job["sequences"] if "dnaSequence" in s]
    return (prot, canon(dna[0]) if dna else "")


# ------------------------------------------------------------------- chains
def chain_types(req, token_chain_ids):
    """Map chain id -> 'protein' | 'dna' | 'other'.

    AF3 does not letter the chains in request order. It groups them: every
    protein chain first, then each ion and ligand copy as a chain of its
    own, then the DNA strands. projE_B2_Zif268_EGR1_wt is submitted as
    protein, DNA, DNA, 3x Zn and comes back as A=protein(90), B/C/D=Zn(1
    each), E/F=DNA(24 each), so reading the request order would label the
    zinc chains as the DNA and compute the interface against the wrong
    thing.

    The grouping is an assumption, so it is checked: every protein chain
    must hold exactly as many tokens as its sequence has residues, and
    every DNA chain as many as its strand has bases. Ion and ligand chains
    are tokenised per atom, so their sizes are not predictable and are not
    checked, only their position in the lettering. A mismatch returns None
    and the caller flags the job rather than trusting a mislabelled
    interface.
    """
    letters = [chr(ord("A") + i) for i in range(26)] + \
              [chr(ord("A") + i) + chr(ord("A") + j) for i in range(26) for j in range(26)]
    blocks = {"protein": [], "other": [], "dna": []}
    for s in req["sequences"]:
        kind = list(s.keys())[0]
        v = s[kind]
        n = v.get("count", 1)
        if kind == "proteinChain":
            t, size = "protein", len(v["sequence"])
        elif kind == "dnaSequence":
            t, size = "dna", len(v["sequence"])
        else:
            t, size = "other", None
        blocks[t] += [(t, size)] * n

    expect, k = {}, 0
    for t in ("protein", "other", "dna"):
        for entry in blocks[t]:
            expect[letters[k]] = entry
            k += 1

    counts = Counter(token_chain_ids)
    if set(counts) != set(expect):
        return None
    for cid, (t, size) in expect.items():
        if size is not None and counts[cid] != size:
            return None
    return {cid: t for cid, (t, _) in expect.items()}


def pair_stats(matrix, chains, ids, a, b):
    """Mean over the off-diagonal block between chain groups a and b."""
    ia = [i for i, c in enumerate(ids) if chains[c] == a]
    ib = [i for i, c in enumerate(ids) if chains[c] == b]
    vals = [matrix[i][j] for i in ia for j in ib]
    return vals


# --------------------------------------------------------------------- main
def main():
    if not AF3.is_dir():
        sys.exit(f"missing {AF3}. Unpack the server ZIPs there first.")

    by_dir, by_duplex, constructs = load_design()

    rows, unresolved, flagged = [], [], []
    seen_identity = defaultdict(list)
    fingerprint = {}

    for d in job_dirs(AF3):
        p = AF3 / d
        jr = glob.glob(str(p / "*job_request.json"))
        if not jr:
            flagged.append((d, "no job_request.json"))
            continue
        req = json.load(open(jr[0]))[0]

        # by_dir is keyed on the directory name for batch 1, which predates
        # the reorganisation, so try the basename as well as the full
        # relative path.
        ident = (by_dir.get(d) or by_dir.get(Path(d).name)
                 or by_duplex.get(_duplex_key(req)))
        if ident is None:
            unresolved.append((d, req.get("name")))
            continue
        seen_identity[ident["job_name"]].append(d)

        dna = [s["dnaSequence"]["sequence"] for s in req["sequences"] if "dnaSequence" in s]
        seeds = req.get("modelSeeds", [])
        n_models = len(glob.glob(str(p / "*summary_confidences_*.json")))

        for i in range(n_models):
            sc = glob.glob(str(p / f"*summary_confidences_{i}.json"))
            fd = glob.glob(str(p / f"*full_data_{i}.json"))
            if not sc or not fd:
                flagged.append((d, f"model {i} incomplete"))
                continue
            s = json.load(open(sc[0]))
            f = json.load(open(fd[0]))

            ids = f["token_chain_ids"]
            chains = chain_types(req, ids)
            warn = []
            if chains is None:
                warn.append("chain_type_unresolved")
            if s.get("has_clash"):
                warn.append("has_clash")
            if s.get("fraction_disordered", 0) > FRACTION_DISORDERED_WARN:
                warn.append("fraction_disordered")
            if "contact_probs" not in f:
                warn.append("no_contact_probs")
            plddt = f.get("atom_plddts") or []
            if plddt and sum(plddt) / len(plddt) < PLDDT_WARN:
                warn.append("low_mean_plddt")

            cp_ids = s.get("chain_pair_iptm") and list(dict.fromkeys(ids))
            iptm_pd = pae_pd = dna_ptm = ""
            if chains:
                order = list(dict.fromkeys(ids))
                cpi = s.get("chain_pair_iptm")
                cpp = s.get("chain_pair_pae_min")
                if cpi:
                    v = pair_stats(cpi, chains, order, "protein", "dna")
                    iptm_pd = round(sum(v) / len(v), 4) if v else ""
                if cpp:
                    v = pair_stats(cpp, chains, order, "protein", "dna")
                    pae_pd = round(min(v), 4) if v else ""
                cptm = s.get("chain_ptm") or []
                dv = [cptm[j] for j, c in enumerate(order)
                      if chains[c] == "dna" and j < len(cptm) and cptm[j] is not None]
                dna_ptm = round(sum(dv) / len(dv), 4) if dv else ""

            rows.append({
                "af3_dir": d, "job_name": ident["job_name"], "batch": ident["batch"],
                "tf": ident["tf"], "pdb": ident["pdb"],
                "construct_class": ident["construct_class"], "label": ident["label"],
                "severity_tier": ident["severity_tier"],
                "readout_class": ident["readout_class"],
                "n_mut": ident["n_mut"], "delta_vs_wt": ident["delta_vs_wt"],
                "needs_affinity": ident["needs_affinity"],
                "core": ident["core"],
                "dna_top": dna[0] if dna else "", "dna_len": len(dna[0]) if dna else "",
                "seed": ";".join(str(x) for x in seeds), "model_rank": i,
                "ptm": s.get("ptm"), "iptm": s.get("iptm"),
                "iptm_protein_dna": iptm_pd, "pae_min_protein_dna": pae_pd,
                "dna_chain_ptm": dna_ptm,
                "ranking_score": s.get("ranking_score"),
                "fraction_disordered": s.get("fraction_disordered"),
                "has_clash": s.get("has_clash"),
                "n_tokens": len(ids),
                "contact_probs": "yes" if "contact_probs" in f else "no",
                "server_version": req.get("version"),
                "use_structure_template": all(
                    x["proteinChain"].get("useStructureTemplate") is True
                    for x in req["sequences"] if "proteinChain" in x),
                "warnings": ";".join(warn),
            })
            if i == 0:
                fingerprint[d] = (s.get("ptm"), s.get("iptm"), s.get("ranking_score"))

    # ------------------------------------------------------- replicate dirs
    replicates = {k: v for k, v in seen_identity.items() if len(v) > 1}

    # Mark the extra copies of a job submitted more than once. These carry
    # bit-identical output, so averaging over them double counts one fold.
    # Previously the only clue was a "_2" suffix on the directory name, which
    # meant every analysis had to filter on a naming accident; the column is
    # here so nothing downstream has to.
    # Two very different things land here and they must not be conflated.
    #
    # resubmission: the same job submitted twice. Output is bit-identical, so
    #   the second fold carries no information and averaging over it double
    #   counts one fold.
    # strand_order: the same DUPLEX submitted with the two strands listed in
    #   the opposite order, which happens when a palindromic site makes a
    #   substitution and its mirror substitution the same molecule. AF3 is not
    #   invariant to that ordering: the LexA pairs differ by up to 0.04 ipTM,
    #   which is larger than the entire Gcn4 ladder spread. So these are a
    #   free measurement of the metric's noise floor, not wasted folds.
    extra = {}
    for job, ds in replicates.items():
        keep = sorted(ds, key=lambda x: (len(Path(x).name), x))[0]
        for x in ds:
            if x == keep:
                continue
            extra[x] = ("resubmission" if fingerprint.get(x) == fingerprint.get(keep)
                        else "strand_order")
    for r in rows:
        r["is_replicate"] = "yes" if r["af3_dir"] in extra else "no"
        r["replicate_kind"] = extra.get(r["af3_dir"], "")

    OUT.mkdir(parents=True, exist_ok=True)
    cols = list(rows[0].keys())
    with open(OUT / "af3_summary.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    folded = {}
    for r in rows:
        folded.setdefault(r["job_name"], set()).add(r["af3_dir"])
    cov_cols = ["batch", "tf", "job_name", "label", "construct_class",
                "design_set", "expect_dir", "folded", "af3_dirs", "n_models"]
    nmod = Counter((r["job_name"],) for r in rows)
    with open(OUT / "af3_coverage.tsv", "w") as fh:
        fh.write("\t".join(cov_cols) + "\n")
        for c in constructs:
            dirs = sorted(folded.get(c["job_name"], []))
            fh.write("\t".join([
                c["batch"], c["tf"], c["job_name"], c["label"], c["construct_class"],
                c.get("design_set", ""), c["expect_dir"],
                "yes" if dirs else "no", ";".join(dirs),
                str(nmod[(c["job_name"],)]),
            ]) + "\n")

    # ------------------------------------------------------------- report
    print(f"af3_summary.csv   {len(rows)} rows, {len({r['af3_dir'] for r in rows})} dirs")
    print(f"af3_coverage.tsv  {len(constructs)} designed constructs")
    print()
    for b in ("1", "2"):
        cs = [c for c in constructs if c["batch"] == b]
        done = [c for c in cs if folded.get(c["job_name"])]
        print(f"  batch {b}: {len(done)} of {len(cs)} designed constructs folded")
    print()

    cp = Counter(r["contact_probs"] for r in rows)
    print(f"contact_probs present: {cp['yes']} of {len(rows)} models")
    bad = [r for r in rows if r["warnings"]]
    print(f"models with warnings : {len(bad)}")
    for w, n in Counter(x for r in bad for x in r["warnings"].split(";")).most_common():
        print(f"    {w:<26} {n}")

    if replicates:
        print()
        print("replicate directories, same job folded more than once:")
        for job, ds in sorted(replicates.items()):
            fps = {fingerprint.get(x) for x in ds}
            same = "identical output" if len(fps) == 1 else "DIFFERENT output"
            print(f"    {job:<38} {', '.join(ds)}  [{same}]")

    # Remaining work, derived rather than tracked by hand. Re-running this
    # after every download keeps the todo files honest, and they are what
    # gets uploaded next: never the full batch file again, which would
    # re-fold what is already done. Submitting an identical job with an
    # identical seed returns bit-identical output, so a re-fold buys nothing.
    missing = [c for c in constructs if not folded.get(c["job_name"])]
    sets = sorted({c["design_set"] for c in constructs if c.get("design_set")})
    stale = [JOBS / f"batch2_remaining_{s}.json" for s in sets]
    for p in stale:                      # never leave a previous run's answer
        p.unlink(missing_ok=True)        # lying around once it is satisfied
    if missing:
        jobs_by_name = {}
        for p in sorted(JOBS.glob("batch2_design_*.json")):
            for j in json.load(open(p)):
                jobs_by_name[j["name"]] = j
        print()
        print("designed but not folded:")
        for set_id in sets:
            todo = [jobs_by_name[c["job_name"]] for c in missing
                    if c.get("design_set") == set_id and c["job_name"] in jobs_by_name]
            if not todo:
                continue
            path = JOBS / f"batch2_remaining_{set_id}.json"
            json.dump(todo, open(path, "w"), indent=2)
            print(f"    {set_id}: {len(todo)} job(s) -> {path.relative_to(ROOT)}")
            for j in todo:
                print(f"        {j['name']}")
        orphan = [c for c in missing if c["job_name"] not in jobs_by_name]
        for c in orphan:
            print(f"    {c['job_name']:<38} (no job entry)")

    if unresolved:
        print()
        print("directories in af3_results/ matching no designed construct:")
        for d, nm in unresolved:
            print(f"    {d:<38} server name: {nm}")

    if flagged:
        print()
        print("file-level problems:")
        for d, msg in flagged:
            print(f"    {d:<38} {msg}")


if __name__ == "__main__":
    main()
