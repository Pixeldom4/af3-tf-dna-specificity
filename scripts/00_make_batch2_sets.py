#!/usr/bin/env python3
"""
Build the batch 2 construct sets and the AlphaFold Server job files.

6 TFs x 12 constructs = 72 folds, split into two job files of 36 so Dennis
and Francesca can upload one each without overlapping.

Design rules, all of them derived from data already in this repo. No sequence
is typed in from memory.

  WT core
    Where a JASPAR PFM exists (Gcn4, Pho4, Zif268) the PWM consensus is the
    WT core, so single substitutions can be ranked by log-odds drop. For
    Zif268 that consensus is the reverse complement of the crystal strand,
    which is the same site read the other way.
    Where no PFM exists (LambdacI, LexA, Fis) the WT core is the operator
    taken straight out of panel_in.csv's crystal_dna_top, asserted to be a
    substring of it.

  Severity of single substitutions
    PWM TFs: score every single substitution, take the 2 largest log-odds
    drops as severe, 2 near the median as mid, and the smallest as mild.
    Non-PWM TFs: these three all bind as dimers to pseudo-palindromes, so a
    position whose base matches its reverse-complement partner is part of the
    symmetric core and is called severe, and a position that breaks the
    symmetry is called mild. This is computed from the sequence itself.
    The substituted base is always the purine/pyrimidine transversion
    (A->C, T->G, G->T, C->A), so the choice is fixed and chemically maximal.

  readout_class, for H5
    Fis reads DNA shape, not base edges. Positions inside a run of 3 or more
    A or T are tagged shape, the rest base. P1 is predicted to respond to
    the base positions and miss the shape ones, which is the H5 test.

Outputs
  data/panel/sets/batch2_all.tsv          master table, 72 rows
  data/panel/sets/batch2_<TF>.tsv         one per TF
  data/jobs/batch2_design_gcn4_pho4_zif268.json    36 jobs
  data/jobs/batch2_design_lambdaci_lexa_fis.json   36 jobs

These are the DESIGN. What is still owed is derived from af3_results/ by
scripts/01_parse_af3_outputs.py, which writes batch2_remaining_<set>.json.
Upload the remaining file, never the design file, once anything has been
downloaded. See data/jobs/README.md.
"""
import json, csv, random, re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PANEL_DIR = ROOT / "data" / "panel"
JOBS_DIR = ROOT / "data" / "jobs"

RNG = random.Random(20261201)
BASES = "ACGT"
TOTAL_LEN = 24
FLANK = "CTAGCTAGCTAGCTAGCTAGCTAG"   # same flank and length as the batch 1 PWM sets
TRANSVERSION = {"A": "C", "T": "G", "G": "T", "C": "A"}

# One seed for now. The multi-seed probe decides whether this becomes three;
# if one job can carry three seeds, add them here and P3 covers all 72 folds.
SEEDS = [20261201]

# Protein chains, copied from 00_build_batch1.py so batch 2 folds the same
# constructs as batch 1. name -> (sequence, copies, ions)
PROTEIN = {
 "Gcn4": ("MKDPAALKRARNTEAARRSRARKLQRMKQLEDKVEELLSKNYHLENEVARLKKLVGER", 2, []),
 "Pho4": ("MKRESHKHAEQARRNRLAVALHELASLIPAEWKQQNVSAAPSKATTVEAACRYIRHLQQNGST", 2, []),
 "Zif268_EGR1": ("MERPYACPVESCDRRFSRSDELTRHIRIHTGQKPFQCRICMRNFSRSDHLTTHIRTHTGEKPFACDICGRKFARSDERKRHTKIHLRQKD", 1, [("ZN", 3)]),
 "LambdacI": ("STKKKPLTQEQLEDARRLKAIYEKKKNELGLSQESVADKMGMGQSGVGALFNGINALNAYNAALLAKILKVSVEEFSPSIAREIYEMYEAVS", 2, []),
 "LexA": ("MKALTARQQEVFDLIRDHISQTGMPPTRAEIAQRLGFRSPNAAEEHLKALARKGVIEIVSGASRGIRLLQEEEEGLPLVGRVAAGEPLLAQQHIEGHYQVDPSLFKPNADFLLRVSGMSMKDIGIMDGDLLAVHKTQDVRNGQVVVARIDDEVTVARLKKQGNKVELLPENSEFKPIVVDLRQQSFTIEGLAVGVIRNGDWL", 2, []),
 "Fis": ("MFEQRVNSDVLTVSTVNSQDQVTQKPLRDSVKQALKNYFAQLNGQDVNDLYELVLAEVEQPLLDMVMQYTRGNQTRAALMMGINRGTLRKKLKKYGMN", 2, []),
}

# Cores for the TFs with no PFM: sliced out of crystal_dna_top, asserted below.
CRYSTAL_CORE = {
 "LambdacI": "TACCACTGGCGGTGATA",      # 17 bp lambda operator, O_L1 as crystallised
 "LexA":     "CTGTATATATATACAG",      # 16 bp SOS box, CTGT-n8-ACAG
 "Fis":       "GTTTGAATTTTGAGC",      # 15 bp Fis site
}

# Non-cognate site donated by a TF of a different fold family.
SWAP_FROM = {"Gcn4": "Zif268_EGR1", "Pho4": "LexA", "Zif268_EGR1": "Gcn4",
             "LambdacI": "Fis", "LexA": "Pho4", "Fis": "LambdacI"}

# The two design sets, each a whole number of TFs so a quota failure costs a
# complete analysable TF rather than half of everyone's ladder.
#
# Named after their TFs rather than after who folds them. Execution diverged
# from the plan on 2026-12-01 (see docs/batch2_handoff.md): both halves of
# batch 2 ended up split across both accounts, so a file called
# batch2_francesca.json no longer described its own contents. The TFs in a set
# never change, so the name stays true.
SETS = {"gcn4_pho4_zif268": ["Gcn4", "Pho4", "Zif268_EGR1"],
        "lambdaci_lexa_fis": ["LambdacI", "LexA", "Fis"]}


def set_of(tf):
    return next(s for s, tfs in SETS.items() if tf in tfs)


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def gc(s):
    return (s.count("G") + s.count("C")) / len(s)


def embed(core):
    pad = TOTAL_LEN - len(core)
    if pad < 0:
        raise ValueError(f"core {len(core)} bp exceeds TOTAL_LEN {TOTAL_LEN}")
    left = pad // 2
    return FLANK[:left] + core + FLANK[:pad - left]


def consensus(pfm):
    L = len(pfm["A"])
    return "".join(max(BASES, key=lambda b: pfm[b][i]) for i in range(L))


def log_odds(pfm, pseudo=0.8, bg=0.25):
    import math
    L = len(pfm["A"])
    out = []
    for i in range(L):
        col = {b: pfm[b][i] for b in BASES}
        n = sum(col.values())
        out.append({b: math.log2(((col[b] + pseudo) / (n + 4 * pseudo)) / bg) for b in BASES})
    return out


def score(seq, lom):
    return round(sum(lom[i][b] for i, b in enumerate(seq)), 3)


def sym_mask(core):
    """True where a base matches its reverse-complement partner position."""
    r = rc(core)
    return [core[i] == r[i] for i in range(len(core))]


def canon(core):
    """Canonical form of a duplex.

    AF3 is given both strands, so a core and its reverse complement are the
    same molecule and would be the same fold. Two constructs that share a
    canonical form are one construct, not two.

    This matters because TRANSVERSION is complement-consistent: A->C pairs
    with T->G, and G->T pairs with C->A. On a palindromic core, substituting
    position i and substituting its mirror position therefore give duplexes
    that are reverse complements of each other, so they collapse. Pho4
    (GCACGTGC) and LexA (CTGTATATATATACAG) are both palindromes and both
    lost two constructs to this before it was caught. See docs/methods_notes.md.
    """
    return min(core, rc(core))


def at_tract_mask(core, minrun=3):
    """True where a position sits inside a run of >= minrun A or T."""
    m = [False] * len(core)
    i = 0
    while i < len(core):
        j = i
        while j < len(core) and core[j] in "AT":
            j += 1
        if j - i >= minrun:
            for k in range(i, j):
                m[k] = True
        i = max(j, i + 1)
    return m


def mutate(core, pos, base=None):
    b = base or TRANSVERSION[core[pos]]
    return core[:pos] + b + core[pos + 1:]


def scrambled(core):
    """Fixed shuffle of the WT core, forced far from WT and from its rc."""
    for _ in range(4000):
        s = "".join(RNG.sample(core, len(core)))
        d = sum(a != b for a, b in zip(s, core))
        dr = sum(a != b for a, b in zip(s, rc(core)))
        if d >= len(core) // 2 and dr >= len(core) // 2:
            return s
    raise RuntimeError("could not scramble " + core)


def gc_matched_random(core):
    n_gc = round(gc(core) * len(core))
    for _ in range(4000):
        pool = ["S"] * n_gc + ["W"] * (len(core) - n_gc)
        RNG.shuffle(pool)
        s = "".join(RNG.choice("GC") if p == "S" else RNG.choice("AT") for p in pool)
        if s != core and sum(a != b for a, b in zip(s, core)) >= len(core) // 2:
            return s
    raise RuntimeError("could not randomise " + core)


# ---------------------------------------------------------------- load panel
panel = {r["tf"]: r for r in csv.DictReader(open(PANEL_DIR / "panel_in.csv"))}
pwm = json.loads((PANEL_DIR / "pwm_panel.json").read_text())
TFS = ["Gcn4", "Pho4", "Zif268_EGR1", "LambdacI", "LexA", "Fis"]

wt, lom_of = {}, {}
for tf in TFS:
    if tf in pwm:
        c = consensus(pwm[tf]["pfm"])
        lom_of[tf] = log_odds(pwm[tf]["pfm"])
        src = f"PWM consensus {pwm[tf]['matrix_id']}"
        crystal = panel[tf]["crystal_dna_top"]
        if c not in crystal and rc(c) not in crystal:
            src += " (not an exact substring of the crystal strand)"
    else:
        c = CRYSTAL_CORE[tf]
        crystal = panel[tf]["crystal_dna_top"]
        assert c in crystal, f"{tf}: core {c} is not inside crystal_dna_top {crystal}"
        src = f"crystal site from {panel[tf]['pdb']}"
    wt[tf] = c
    print(f"{tf:<13} WT core {c:<18} {len(c):>2} bp   {src}")

# ------------------------------------------------------------ pick singles
def singles_for(tf):
    core = wt[tf]
    picks = []
    if tf in lom_of:
        lom = lom_of[tf]
        base = score(core, lom)
        cand = []
        for i in range(len(core)):
            for b in BASES:
                if b != core[i]:
                    s = mutate(core, i, b)
                    cand.append((round(score(s, lom) - base, 3), i, b))
        cand.sort()                                  # most negative first
        # one substitution per position, keeping that position's worst hit, so
        # doubles and triples always land on distinct positions
        best = {}
        for delta, i, b in cand:
            if i not in best:
                best[i] = (delta, i, b)
        bypos = sorted(best.values())
        mid = len(bypos) // 2
        chosen = [bypos[0], bypos[1], bypos[mid], bypos[mid + 1], bypos[-1]]
        tiers = ["severe", "severe", "mid", "mid", "mild"]
        for (delta, i, b), tier in zip(chosen, tiers):
            picks.append((i, b, tier, f"log-odds delta {delta}"))
    elif tf == "Fis":
        # Fis is the H5 case, so its ladder is built to contrast shape-reading
        # positions against base-reading ones rather than by severity alone.
        atm = at_tract_mask(core)
        sym = sym_mask(core)
        shape = [i for i in range(len(core)) if atm[i] and sym[i]]
        base = [i for i in range(len(core)) if not atm[i] and core[i] in "GC"]
        sel = [(shape[0], "severe", "A/T tract position, reads minor groove width"),
               (shape[len(shape) // 2], "severe", "A/T tract position, reads minor groove width"),
               (shape[-1], "mid", "A/T tract position, reads minor groove width"),
               (base[0], "severe", "conserved G/C framework position, base contact"),
               (base[-1], "mid", "conserved G/C framework position, base contact")]
        for i, tier, why in sel:
            picks.append((i, None, tier, why))
    else:
        sym = sym_mask(core)
        asy = [i for i, v in enumerate(sym) if not v]
        L = len(core)
        if asy:
            sy = [i for i, v in enumerate(sym) if v]
            sev_c = [sy[0], sy[len(sy) // 2], sy[-1]]
            mild_c = [asy[0], asy[-1]]
            why_sev, why_mild = "symmetric core position", "symmetry-breaking position"
        else:
            # A perfectly palindromic site makes every position look symmetric,
            # so symmetry cannot rank it. These sites are a conserved box at each
            # end around a tolerant centre (for LexA, CTGT-n8-ACAG), so take the
            # outer third as conserved and the central third as the spacer.
            outer = list(range(0, L // 3)) + list(range(L - L // 3, L))
            centre = list(range(L // 3, L - L // 3))
            sev_c = [outer[0], outer[L // 3 - 1], outer[-1]]
            mild_c = [centre[len(centre) // 2 - 1], centre[len(centre) // 2]]
            why_sev = "conserved outer box position of a palindromic site"
            why_mild = "central spacer position of a palindromic site"
        sev, seen = [], set()
        for i in sev_c:
            if i not in seen:
                sev.append(i); seen.add(i)
        for i in sev[:3]:
            picks.append((i, None, "severe", why_sev))
        for i in [j for j in mild_c if j not in seen][:2]:
            picks.append((i, None, "mild", why_mild))
    return picks[:5]


rows = []
for tf in TFS:
    core = wt[tf]
    lom = lom_of.get(tf)
    wt_score = score(core, lom) if lom else ""
    atm = at_tract_mask(core)

    def readout(positions):
        if tf != "Fis":
            return "base"
        return "shape" if all(atm[p] for p in positions) else "base"

    def add(cls, label, seq, nmut, positions, tier, rationale, needs_aff):
        rows.append({
            "tf": tf, "pdb": panel[tf]["pdb"], "class": cls, "label": label,
            "core": seq, "core_len": len(seq), "gc_core": round(gc(seq), 3),
            "n_mut": nmut,
            "mut_positions": ";".join(str(p + 1) for p in positions),
            "readout_class": readout(positions) if positions else "",
            "severity_tier": tier,
            "log_odds": score(seq, lom) if lom and len(seq) == len(core) else "",
            "delta_vs_wt": round(score(seq, lom) - wt_score, 3) if lom and len(seq) == len(core) else "",
            "top_strand": embed(seq), "bottom_strand": rc(embed(seq)),
            "total_len": TOTAL_LEN,
            "needs_affinity": needs_aff, "rationale": rationale,
        })

    add("cognate", "wt", core, 0, [], "wt", "crystal/consensus site, reference point", "no")

    # Resolve each picked position to a substitution whose duplex is new.
    # The preferred base is the transversion (or whatever the PWM branch chose);
    # on a palindromic core that can duplicate an earlier pick's duplex, in
    # which case fall back to the next base, worst-scoring first where a PWM
    # is available. Positions stay distinct so doubles and triples still stack.
    picks = singles_for(tf)
    used = {canon(core)}
    resolved = []
    for i, b, tier, why in picks:
        order = [b] if b else []
        order.append(TRANSVERSION[core[i]])
        rest = [x for x in BASES if x != core[i] and x not in order]
        if lom:
            rest.sort(key=lambda x: score(mutate(core, i, x), lom))
        order += rest
        chosen_b = next((x for x in order
                         if x != core[i] and canon(mutate(core, i, x)) not in used), None)
        assert chosen_b, f"{tf}: no substitution at position {i+1} gives a new duplex"
        used.add(canon(mutate(core, i, chosen_b)))
        if lom:
            why = f"log-odds delta {round(score(mutate(core, i, chosen_b), lom) - wt_score, 3)}"
        resolved.append((i, chosen_b, tier, why))

    for i, b, tier, why in resolved:
        add("graded", f"{core[i]}{i+1}{b}", mutate(core, i, b), 1, [i], tier, why, "yes")

    # doubles and a triple stacked on the picked positions, which are distinct
    pool = [(i, b) for i, b, _, _ in resolved]
    assert len({i for i, _ in pool}) == len(pool), f"{tf}: picks share a position"
    if tf == "Fis":
        # one shape-only and one base-only double. This pair is the H5 test:
        # P1 should move for the base double and stay flat for the shape one,
        # while measured affinity should drop for both.
        combo_spec = [((pool[0], pool[1]), "two A/T tract positions, shape only"),
                      ((pool[3], pool[4]), "two G/C framework positions, base only")]
    else:
        combo_spec = [((pool[0], pool[1]), "two most severe positions"),
                      ((pool[0], pool[2]), "severe plus intermediate position")]
    for combo, why in combo_spec:
        s, ps = core, []
        for i, b in combo:
            s = mutate(s, i, b); ps.append(i)
        add("graded", "+".join(f"{core[i]}{i+1}{b}" for i, b in combo), s, len(ps), ps,
            "double", why, "yes")
    tri = pool[:3]
    s, ps = core, []
    for i, b in tri:
        s = mutate(s, i, b); ps.append(i)
    add("graded", "+".join(f"{core[i]}{i+1}{b}" for i, b in tri), s, len(ps), ps,
        "triple", "deepest designed variant", "yes")

    add("scrambled", "scrambled", scrambled(core), None, [], "nonbinder",
        "WT base composition, order destroyed", "no")
    add("random", "gc_matched", gc_matched_random(core), None, [], "nonbinder",
        "GC-matched random core", "no")
    other = SWAP_FROM[tf]
    add("swapped", f"site_of_{other}", wt[other], None, [], "nonbinder",
        f"cognate site of {other}, different fold family", "no")

    # Nothing below this line may share a duplex with anything above it. Two
    # rows with the same canonical duplex are one fold, so the second is a
    # wasted job rather than a data point.
    sub = [r for r in rows if r["tf"] == tf]
    seen = {}
    for r in sub:
        k = canon(r["top_strand"])
        assert k not in seen, (
            f"{tf}: {r['label']} and {seen[k]} are the same duplex ({k})")
        seen[k] = r["label"]

# ------------------------------------------------------------------- write
cols = ["tf", "pdb", "class", "label", "core", "core_len", "gc_core", "n_mut",
        "mut_positions", "readout_class", "severity_tier", "log_odds",
        "delta_vs_wt", "top_strand", "bottom_strand", "total_len",
        "needs_affinity", "rationale"]

outdir = PANEL_DIR / "sets"
outdir.mkdir(parents=True, exist_ok=True)


def write_tsv(path, rs):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rs:
            fh.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")


write_tsv(outdir / "batch2_all.tsv", rows)
for tf in TFS:
    write_tsv(outdir / f"batch2_{tf}.tsv", [r for r in rows if r["tf"] == tf])

def job_name(r):
    """Server-legal job name for a design row.

    The construct label uses "+" to join substitutions, because C4A+G5C is
    how the variant is written everywhere else. AlphaFold Server rejects "+"
    in a job name outright ("Invalid Name"), so it cannot appear here.

    Underscore is the substitute, which also makes the name round-trip: the
    server lowercases job names for the download directory, so
    projE_B2_Gcn4_T3A_A5C arrives as proje_b2_gcn4_t3a_a5c and the directory
    matches the name it was submitted under. Script 01 still resolves
    identity from the sequences rather than the name, because "_" is
    ambiguous between the separator and the parts of a TF id like
    Zif268_EGR1.
    """
    name = f"projE_B2_{r['tf']}_{r['label']}".replace("+", "_")
    # Checked at generation time, because the server rejects a bad name only
    # at upload, one name at a time, after the file is already in Francesca's
    # hands. Letters, digits and underscore only.
    assert re.fullmatch(r"[A-Za-z0-9_]{1,60}", name), f"illegal job name: {name}"
    return name


JOBS_DIR.mkdir(parents=True, exist_ok=True)
jobs_by_set = {}
for set_id, tfs in SETS.items():
    jobs = []
    for r in rows:
        if r["tf"] not in tfs:
            continue
        seq, copies, ions = PROTEIN[r["tf"]]
        s = [{"proteinChain": {"sequence": seq, "count": copies}},
             {"dnaSequence": {"sequence": r["top_strand"], "count": 1}},
             {"dnaSequence": {"sequence": r["bottom_strand"], "count": 1}}]
        s += [{"ion": {"ion": i, "count": n}} for i, n in ions]
        jobs.append({"name": job_name(r),
                     "modelSeeds": SEEDS, "sequences": s,
                     "dialect": "alphafoldserver", "version": 1})
    assert len({j["name"] for j in jobs}) == len(jobs), f"{set_id}: duplicate job names"
    json.dump(jobs, open(JOBS_DIR / f"batch2_design_{set_id}.json", "w"), indent=2)
    jobs_by_set[set_id] = jobs

# -------------------------------------------------------------- summary
print()
print(f"{'TF':<13}{'cognate':>8}{'graded':>7}{'scram':>6}{'rand':>5}{'swap':>5}{'total':>6}{'needs_aff':>10}")
for tf in TFS:
    sub = [r for r in rows if r["tf"] == tf]
    c = lambda k: sum(1 for r in sub if r["class"] == k)
    print(f"{tf:<13}{c('cognate'):>8}{c('graded'):>7}{c('scrambled'):>6}{c('random'):>5}"
          f"{c('swapped'):>5}{len(sub):>6}{sum(1 for r in sub if r['needs_affinity']=='yes'):>10}")
print(f"\n{len(rows)} constructs, all {TOTAL_LEN} bp")
for set_id, jobs in jobs_by_set.items():
    print(f"  batch2_design_{set_id}.json  {len(jobs)} jobs  ({', '.join(SETS[set_id])})")
fis = [r for r in rows if r["tf"] == "Fis" and r["class"] == "graded"]
print(f"\nFis readout split for H5: "
      f"{sum(1 for r in fis if r['readout_class']=='shape')} shape, "
      f"{sum(1 for r in fis if r['readout_class']=='base')} base")
print(f"total affinity values needed: {sum(1 for r in rows if r['needs_affinity']=='yes')}")
