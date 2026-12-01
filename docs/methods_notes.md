# Methods notes, running

Things that must reach the report Methods section. Jot notes.

## Structures

- Rfree not reported for 1YSA, 1D66, 1CGP, 1LMB, 1TRO. Normal for early-90s
  depositions, flag rather than exclude.
- Rfree/Rwork gap above 5%: Rap1 1IGN (0.075), Put3 1ZME (0.084). Report.
- Zif268: structure is mouse, JASPAR motif is human EGR1. DBD orthologous.
- Gal4 1D66 crystallised with Cd substituting for Zn. Folded with Zn.
- Put3 1ZME crystal DNA contains 5-iodo-dU for phasing. Swapped to T.
- Rap1 1IGN and LexA 3JSO each hold 2 complexes. One folded.
- CAP 1CGP DNA is nicked into 18nt + 13nt strands. The two overlap into a
  clean 31bp duplex, consensus TGTGA-n6-TCACA at positions 8-24. Rebuilt.
  cAMP modelled as 2x CCD CMP.

## AlphaFold Server

- Seed 20261129 for all batch 1 crystal complexes.
- The Ligand dropdown holds only 19 entries and does not include cAMP. Use
  entity type "CCD Code" instead. In uploaded JSON the working syntax is
  {"ligand": {"ligand": "CMP", "count": 2}}. Rejected: "CCD_CMP",
  "ccdCodes", "ccdCode".
- Server is AF3 inference only, no weights, no local run. Quota-limited.

## Panel bookkeeping

- JASPAR matrix versions: pwm_panel.json is the source of record. Where a
  longer matrix version matched the crystal site better than the newest
  version, the longer one was taken, with the reason recorded per TF in that
  file's note field. Affects Gcn4 (MA0303.2 over .3), Rap1 (MA0359.2 over
  .3), Put3 (MA0358.1 over .2). panel_in.csv had carried the newest-version
  ids and was corrected to match.
- Job names must NOT be changed. All 10 batch 1 jobs were folded on the
  server on 2026-11-29 (CAP re-run 2026-11-30 18:32, after the cAMP ligand
  syntax was worked out), so the names are fixed upstream and the downloaded
  directories carry them. Two of them use a different TF token than
  panel_in.csv: Zif268_1AAY -> Zif268_EGR1, CAP_1CGP -> CAP_CRP.
  data/panel/job_map.tsv holds the mapping. Script 01 joins on job_name
  rather than parsing the TF out of it.
- Both 00_ scripts write into the repo tree and regenerate the committed
  artifacts byte for byte. Sets are reproducible from seed 20261124.

## AF3 outputs, batch 1 (downloaded 2026-11-30, folds_2026_12_01_00_32.zip)

Source archive folds_2026_12_01_00_32.zip, 25022181 bytes, sha256
800e5329a29b421cc8d592e22a515470dcd62fbaed64f7e564690dde72023e8b
Recorded here because af3_results/ is gitignored, so this is the only
provenance of the outputs that lives in version control.

All 10 jobs present, unpacked to af3_results/<job_name lowercased>/.
23 files per job: 5 models, each with model_N.cif, summary_confidences_N.json
and full_data_N.json, plus job_request.json, msas/ and templates/.

- contact_probs IS present in all 50 full_data files, shape (ntok, ntok),
  same as pae. P2 and the actifpTM recomputation are both viable. This was
  the open question in scripts 01 and 02; it is answered yes.
- full_data keys: atom_chain_ids, atom_plddts, contact_probs, pae,
  token_chain_ids, token_res_ids. Note plddt is per ATOM, pae and
  contact_probs are per TOKEN. Do not index one with the other.
- summary_confidences keys: chain_ids, chain_iptm, chain_pair_iptm,
  chain_pair_pae_min, chain_ptm, fraction_disordered, has_clash, iptm,
  ptm, ranking_score.
- THE 5 MODELS ARE NOT 5 SEEDS. modelSeeds is a single value (20261129) for
  every job, so model_0..4 are 5 diffusion samples from one seed. P3 as
  written still needs extra seeds. Sample spread within a seed is a
  different quantity from seed-to-seed spread and must not be reported as
  seed variance.
- The server rewrote the submission: we sent dialect version 1, the returned
  job_request says version 3, and useStructureTemplate: true was added to
  every protein chain. We did not ask for templates.
- Templates retrieved do NOT include the job's own PDB entry, so the server
  appears to filter self-hits. But same-protein and same-family DNA
  complexes do come back: Gcn4 got 1DGC (a Gcn4-DNA complex), LexA got
  1JHF/1JHH/1JHC, CAP got 4I09/4I0A, Fis got 1F36/1ETK/1ETQ/1ETW, and Put3
  got 1D66, which is Gal4's own panel structure. The training-set caveat in
  the Discussion needs to cover template retrieval too, not just weights.
  Consider re-folding a subset with useStructureTemplate false as a control.
- chain_ptm is null for ion and ligand chains (Gal4 and Put3 Zn, Zif268 Zn,
  CAP CMP). Script 01 must tolerate null, not coerce to 0.
- ranking_score is NOT bounded by 1. Put3 returns 1.04 to 1.10. Do not treat
  it as a probability or rescale it silently.
- fraction_disordered is high for Gal4 (0.27 to 0.55) and Put3 (0.44 to
  0.56), the same two TFs with the motif problems. Worth flagging per the
  warnings column in script 01 rather than dropping.
- has_clash is 0.0 for all 50 models.
- DNA chain_ptm is low throughout (0.02 to 0.34) while whole-complex ipTM is
  0.71 to 0.93. Expected for short chains, but it means ipTM is carried by
  the protein. Relevant to why ipTM may not track DNA specificity.

## Open items

- PWM arm covers 6 of the 10 panel TFs. LambdacI, LexA, Fis and CAP have no
  jaspar_id in panel_in.csv and no PFM in pwm_panel.json. Either source
  matrices for them or state that the PWM constructs are a 6-TF subset and
  the other four are crystal-complex only. Fis matters here: it is the
  headline shape-readout case and currently has no graded sequence set.
- PWM sequence sets were generated with seed 20261124, before the Gal4 and
  Put3 motif corrections. Regenerate or document that those two TFs' PWM
  sets use the superseded motifs.
- P3 needs multi-seed folds. Batch 1 is single-seed.
- Course code: slide header reads CSB417/CSB1482, syllabus and submission
  portal say CSB471. Confirm which appears on the report title page.

## Batch 2, templateless local arm (run 2026-12-01)

Why this batch exists. Batch 1 confidence numbers are not template-free: the
server added useStructureTemplate true to every protein chain and retrieved
same-family protein-DNA complexes. So any comparison that uses batch 1 as the
baseline confounds sequence effects with template retrieval. This batch is the
templateless counterpart, run on open-source AlphaFold 3 with templates
explicitly disabled.

Environment:
- AWS account 217113048582, us-east-1c, instance g6e.2xlarge (NVIDIA L40S
  46068 MiB, 8 vCPU, 64 GB RAM).
- alphafold3 repo commit ca7b2a3ba5584df8b334b824acb8d3b2c326e652.
- Model parameters af3.bin, 1146811260 bytes, downloaded direct from
  https://storage.googleapis.com/alphafold3/af3.bin.zst. NOTE: the weights are
  a direct download, not request-gated. Terms of use dated 2024-11-09 allow
  non-commercial use by non-commercial organizations and forbid redistributing
  the parameters. Source code is Apache 2.0. The weights are NOT open source;
  do not describe them that way in the report.
- Genetic databases v3.0, 627 GB, fetched 2026-12-01 from
  https://storage.googleapis.com/alphafold-databases/v3.0 via the repo's
  fetch_databases.sh. Snapshot snap-01dd0be2935f72aee, volume MANIFEST.txt
  holds per-file sizes and the mmCIF count.

What was run. 106 fold jobs, generated by scripts/00_build_templateless.py:
- crystal, 10 jobs. The batch 1 constructs, same protein, same DNA, same seed
  20261129, templates disabled. Pairs directly against batch 1.
- control, 96 jobs. 6 consensus, 60 GC-matched random cores, 30 swapped cores.
- The 321 graded rows were NOT folded. They are the P4 affinity gradient, not
  negative controls.

Dialect, local AF3 rather than alphafoldserver:
- version 2. docs/input.md contradicts itself (one line says 1 or 2, another
  lists up to 4); 2 is the version that added unpairedMsaPath, which is what
  we rely on.
- Entity keys are protein / dna / ligand. There is no ion type: Zn and CMP are
  ligand entities with ccdCodes. The server dialect's dnaSequence and ion keys
  do not exist here.
- templates: [] on every protein chain. Omitting the field means SEARCH, so
  its absence would silently reintroduce the batch 1 problem.

MSA handling. All 106 jobs share only 10 unique protein MSAs, since the
controls vary only in DNA. MSAs were built once per protein with
--norun_inference, cached as /opt/af_msa/<TF>.a3m, and reused via
unpairedMsaPath with pairedMsa "" (the docs' recommended unpaired-only form).
Gcn4: 272 sequences. Inference then ran with --norun_data_pipeline.

CAVEAT, read before interpreting. The local arm differs from batch 1 in TWO
ways, not one: templates are off AND the MSA comes from our own pipeline run
rather than the server's. So batch 1 vs batch 2 does not cleanly isolate the
template effect. To isolate it, a local TEMPLATED arm is needed: same code,
same cached MSAs, same seed, template search enabled. The mmCIF database is
already present, so this is 10 extra folds for the crystal group. Not yet run.

Performance notes, for anyone repeating this:
- MSA is the slow phase and is CPU-only. Gcn4 (58 residues) took 9.1 min with
  four jackhmmer searches each asking for --cpu 8 on an 8 vCPU host, so they
  contend about 4:1. A larger CPU host would cut this substantially.
- Inference is 48.6 s for 5 diffusion samples, but a cold JAX compile is about
  90 s. One container per job would have spent more time compiling than
  folding. Use --input_dir to batch jobs per TF in one process, plus
  --jax_compilation_cache_dir to persist compiles.
- Output layout matches batch 1: 5 samples per job under
  seed-<SEED>_sample-<N>/, each with model.cif, confidences.json and
  summary_confidences.json, plus a top-level ranking_scores.csv. As with batch
  1, the 5 samples are diffusion samples from ONE seed, not 5 seeds, so P3
  still needs extra seeds.

Resolves one open item above: regenerating the PWM sets with
scripts/00_make_dna_sets.py on 2026-12-01 reproduced the committed
data/panel/sets/ byte for byte, so the sets are consistent with the current
pwm_panel.json and no Gal4 or Put3 regeneration is outstanding. Gal4 MA0299.1
is the only version available. Put3 MA0358.1 still carries the CAUTION note in
pwm_panel.json (both JASPAR versions look like a CCCGGG half-site rather than
the everted repeat), so Put3 control results stay provisional until the motif
is checked against 1ZME.

A label collision worth knowing about if the server arm is built from the same
sets: every random row carries label "gc_matched", so job names keyed on
tf+set+label collapse 10 rows into 1. scripts/00_build_templateless.py numbers
them gc01..gc10 and raises on any duplicate name.

## AF3 outputs, batch 2 (downloaded 2026-12-01)

Two archives, Dennis's half of batch 2:

  dennis-batch-2.1.zip  66606673 bytes
    sha256 ec1d1bdbdf64e463408e994e7afdeaf228df5cfb6b344b5f9bf0ddaecbdec628
  dennis-batch-2.2.zip  3786752 bytes
    sha256 e3345d4878634621ce38ee89e7cca006ad5763a983819b66df736e32fd0eae11

37 batch 2 directories, 5 models each. All pass: both DNA strands present and
exactly reverse complementary, 24 bp, server rewrote the submission to version
3 and added useStructureTemplate: true as in batch 1, contact_probs present in
all 185 full_data files, has_clash 0.0 everywhere, every chain resolvable to
protein, DNA or ion/ligand.

Archive 2.1 also re-contains all 10 batch 1 directories. Their models and
confidences are byte-identical to the 2026-11-30 download. The only difference
is in templates/*_query_to_hit.json, where the query/template index pairs are
serialised in a different order; the pairings themselves are identical after
sorting, so this is an export-order quirk and not a re-fold. Archive 2.1 also
contains a directory 2026_08_11_12_21 holding an unrelated single-chain
protein that is not in this panel, left over from earlier use of the account.
It is excluded by script 01, which resolves identity from the design rather
than from directory names.

### The server is deterministic

Three jobs were submitted twice and came back in <name> and <name>_2:
Gcn4_gc_matched, Gcn4_site_of_Zif268_EGR1, Pho4_wt. Same sequences, same seed,
and the ptm, iptm and ranking_score of all 5 models are identical between the
two runs.

This settles how P3 has to work. Re-submitting a job buys no extra sample, so
seed variance can only come from distinct values in modelSeeds. It also means
the three duplicate submissions were three wasted folds, and that a download
can be checked for accidental duplication cheaply.

### Chain lettering is not request order

AF3 groups chains by entity type: all protein chains first, then each ion and
ligand copy as its own chain, then the DNA strands. projE_B2_Zif268_EGR1_wt
was submitted as protein, DNA, DNA, 3x Zn and came back as A=protein (90
tokens), B/C/D=Zn (1 token each), E/F=DNA (24 each). Reading chain ids in
request order labels the zinc chains as DNA and computes the interface against
the wrong chains. Script 01 assigns types by that grouping and verifies it:
each protein chain must hold as many tokens as its sequence has residues, each
DNA chain as many as its strand has bases. 16 of 45 directories, every one
with an ion or ligand, were mislabelled before this was fixed.

### Two Pho4 constructs were the same molecule (design bug, now fixed)

TRANSVERSION in scripts/00_make_batch2_sets.py is complement-consistent: A->C
pairs with T->G, and G->T pairs with C->A. On a palindromic core, substituting
position i and substituting its mirror position therefore produce duplexes
that are reverse complements of each other. AF3 is given both strands, so
those are one molecule and one fold.

Pho4's core GCACGTGC and LexA's CTGTATATATATACAG are both perfect palindromes,
so both lost two constructs:

  Pho4   A3C == T6G,  C4A == G5T
  LexA   C1A == G16T, T8G == A9C

Caught on 2026-12-01 from the download, before Francesca folded anything, so
LexA cost nothing. Pho4 cost two folds.

The generator now resolves each picked position to a substitution whose
canonical duplex, min(core, rc(core)), is new, falling back from the
transversion to the next base and preferring the worst-scoring alternative
where a PWM is available. It also asserts at the end of each TF that no two
rows share a canonical duplex, so this cannot ship again. The fix changed four
Pho4 job names:

  G5T -> G5C, T6G -> T6A, C4A+G5T -> C4A+G5C, C4A+G5T+A3C -> C4A+G5C+A3C

Two of those four, C4A+G5T and C4A+G5T+A3C, were already folded. They are
valid distinct duplexes, just no longer the ones the design names, so they
stay in af3_results/ and script 01 reports them as unresolved rather than
deleting them. The four replacements are in data/jobs/batch2_remaining_gcn4_pho4_zif268.json.

Fold accounting for Dennis's 37: 32 on-design, 2 off-design after the fix, 3
accidental duplicate submissions.

### Preliminary read, Dennis's three TFs

From results/tables/af3_summary.csv, means over the 5 models, iface_iptm being
the mean chain_pair_iptm over protein-DNA chain pairs. Ground-truth affinity is
not available yet, so the ladder is ranked by PWM log-odds delta as a proxy and
these numbers are provisional.

Within-TF Spearman, graded ladder plus wt, signed so that positive means
confidence falls as the site gets worse:

  TF            n    iptm   iface_iptm   pae_min
  Gcn4          9   -0.359       0.250     0.619
  Pho4          5   -0.900      -0.900    -0.300
  Zif268_EGR1   9   -0.528      -0.599     0.017

No consistent gradient, and mostly the wrong sign: confidence tends to rise
slightly as the site gets worse. Gcn4's triple mutant scores the highest
iptm of its whole ladder (0.722 against 0.704 for wt), and Zif268's wt is
beaten by five of its eight mutants.

Cognate against non-cognate is a different matter, iface_iptm:

  TF             wt   scrambled   gc_matched   foreign site
  Gcn4        0.651       0.466        0.573          0.549
  Pho4        0.498       0.599        0.578          0.278
  Zif268      0.812       0.454        0.772          0.396

So whole-complex and interface ipTM behave as a coarse cognate/non-cognate
discriminator with essentially no resolution inside the graded ladder, which
is what P1, P2 and P4 exist to improve on. Two caveats to carry into
Discussion either way. Pho4 is inverted at every level, its wt scoring below
both scrambled and GC-matched random, and it is also the panel's worst case
for fraction_disordered. And gc_matched scores far above scrambled in two of
three TFs despite carrying the larger PWM penalty, which suggests the
discrimination tracks something compositional rather than site recognition.

## P1 implemented (script 03), and it does not behave as hypothesised

scripts/mmcif.py reads the atom_site loop of an AF3 model directly, so there
is no gemmi or biotite dependency. The only CIF subtlety that matters is that
AF3 quotes primed sugar atom names ("O5'"), and a naive whitespace split keeps
the quotes, after which every sugar atom silently fails to match the backbone
atom set. The reader handles that and raises on anything else unexpected.

P1 = major-groove base-edge H-bonds / all protein-DNA heavy-atom contacts, the
numerator at 3.5 A between a protein side-chain N or O and a base-edge N or O,
the denominator at 4.5 A over all heavy atoms. Protein backbone N and O are
excluded from the numerator. AF3 writes no hydrogens, so this counts
H-bond-compatible contacts by distance alone with no angle term, which must be
stated in Methods as a limitation rather than implied to be H-bond detection.
Watson-Crick atoms (purine N1, pyrimidine N3) are excluded as buried.

Cross-TF on batch 1 the ranking looks right: Zif268 highest at P1 0.062, Gal4
lowest at 0.009 with Put3 next lowest. Zif268 is the textbook direct-readout
zinc finger and Gal4 and Put3 are the panel's two worst models, so this is
reassuring about the implementation. It is not evidence about the metric,
because cross-TF comparison is invalid here for the same reason it is invalid
for ipTM.

Within-TF on batch 2, signed so that positive means the metric falls as the
site gets worse:

  TF            n      P1   maj_hb    iptm   iface_iptm
  Gcn4          9  -0.750   -0.385  -0.359        0.250
  Pho4          5  -0.500   -0.200  -0.900       -0.900
  Zif268_EGR1   9  -0.300   -0.183  -0.528       -0.599

P1 runs the wrong way, and for Gcn4 strongly so. The non-cognate constructs
carry the highest P1 in all three TFs: Zif268 against the Gcn4 site scores
0.0835 with 36.6 major-groove H-bonds against 0.0518 and 22.2 for its own
site. So on a site it cannot recognise, AF3 builds more base-edge polar
contacts, not fewer. A plausible reading is that specific recognition gives a
small number of well-defined contacts while failed recognition collapses into
a promiscuous polar clamp, but that is a hypothesis and not something these
data establish.

This is a negative result for P1 as formulated. It is provisional for three
reasons: the ladder is ranked by PWM log-odds rather than measured affinity,
n is 5 to 9 constructs per TF, and every construct is single-seed. It is not a
reason to redefine P1 after seeing the numbers. If P1 is reformulated, the old
definition and this result stay in the record.

Interface ipTM is the one metric that separates classes consistently and in
the right direction: wt against the foreign site is 0.812 to 0.396 for Zif268,
0.651 to 0.549 for Gcn4, 0.498 to 0.278 for Pho4. It still has no resolution
inside the ladder.

### Fis cannot test the Arg-insertion half of H5 on server folds

H5 rests on Fis reading minor groove shape, and the canonical signature is an
arginine guanidinium inserted into the minor groove. In the batch 1 Fis model
there is no Arg guanidinium nitrogen within 6 A of any minor-groove base-edge
atom. Not a borderline miss: nothing is close. Zif268 by comparison has five
such arginines, the nearest at 3.45 A. Fis also has the panel's lowest
interface ipTM at 0.641, so the DNA is docked but the beta-hairpin arms are
not inserted.

Consequence for Francesca's Fis ladder: arg_minor_inserted will read 0 for all
12 constructs and that arm of H5 is untestable on these folds. The
minor_width_min proxy still works and the shape-against-base contrast of
T3G+A7C against G1T+C15A still runs on P1 and the contact counts. Worth
checking whether the templateless arm places the arms any better, since the
server retrieved Fis-family DNA complexes (1F36, 1ETK, 1ETQ, 1ETW) as
templates and still did not build the insertion.

## The "+" in job names is illegal, and it split batch 2 across two accounts

AlphaFold Server rejects a job name containing "+" with "Invalid Name" at
upload. This surfaced on 2026-12-01 when the four Pho4 replacement jobs were
submitted: the two single substitutions went through and the two multi-mutants
did not.

Batch 1 and the first batch 2 upload never hit this because none of their job
names carried a "+". The batch 2 multi-mutants that did fold, such as
projE_B2_Gcn4_T3A+A5C, were submitted before the name validation applied, and
the server silently rewrote "+" to "_" for the download directory, which is
why proje_b2_gcn4_t3a_a5c exists on disk.

The generator now joins substitutions with "_" in the job name while the
design label keeps the "+" notation, and asserts at generation time that every
name matches [A-Za-z0-9_]{1,60}. A name is only rejected at upload, one at a
time, after the file is already in the other person's hands, so it has to be
checked before the file is sent. Side benefit: names now round-trip, because
projE_B2_Gcn4_T3A_A5C lowercases to exactly the directory it comes back in.

### Consequence for Francesca's upload

The copy of data/jobs/batch2_design_lambdaci_lexa_fis.json sent to Francesca is
byte-identical to commit 0e485e7, which predates both today's fixes. Verified
by sha256: 10a2e9d73c8f22c6b4ed36eb0a4c60417d86cf662770103d731755e65d74799e.

Uploading it yields 25 of her 36 constructs:

  9 jobs rejected for "+" in the name
    LambdacI T1G+C10A, T1G+A17C, T1G+C10A+A17C
    LexA     C1A+A5C, C1A+G16T, C1A+A5C+G16T
    Fis      T3G+A7C, G1T+C15A, T3G+A7C+T10G
  2 pairs that are the same duplex, so 2 folds return a construct already
    covered: LexA C1A == G16T and LexA T8G == A9C

Rather than send a corrected file and have her upload twice, the 11 jobs the
stale copy cannot deliver were folded on Dennis's account instead: the 9
renamed multi-mutants plus the two LexA replacements G16A and A9G. Those 11
and the 4 Pho4 replacements were submitted together as

  data/jobs/batch2_submitted_2026-12-01_pho4_replacements_and_recovery.json

15 jobs, inside the 23 Dennis had left that day.

Verified before upload: the 25 constructs her stale file can still land, plus
these 11, cover all 36 of her designed constructs exactly, with no duplex
folded twice across the two accounts.

So batch 2 is split across accounts in a way the design does not describe.
Coverage comes from af3_results/ through script 01, which resolves identity
from sequences and not from names or from who submitted what, so the split
does not need to be tracked separately. docs/batch2_handoff.md records it for
anyone reading the design and wondering why the halves do not match.

## Second batch 2 download, 2026-12-01 08:46: 8 of 15

  folds_2026_12_01_08_46.zip  41574546 bytes
    sha256 4a32d017ccc3a6dfbb966090cee04dfcd46eb75d4c6cfb454f425b61137ad112

8 directories, all validating clean on the same checks as before. Batch 2 now
stands at 40 of 72 designed constructs folded.

Folded: LexA G16A, A9G, C1A_A5C, C1A_G16A, C1A_A5C_G16A and Fis T3G_A7C,
G1T_C15A, T3G_A7C_T10G.

Failed on the server: all 4 Pho4 replacements and all 3 LambdacI multi-mutants.

The failure pattern is the first 7 jobs in file order, and it is not explained
by anything in the job definitions. Every one of the 15 is two protein chains
plus two 24 bp strands with no ions or ligands, and the token counts run 174
for Pho4 and 232 for LambdacI against 452 for LexA, so the smallest jobs failed
while the largest succeeded. Not a size or composition limit. No error detail
is carried in the download. Treat the cause as unknown rather than inferring
one.

Note that projE_B2_Pho4_G5C and projE_B2_Pho4_T6A were also submitted earlier
the same day, in the attempt that produced the "Invalid Name" rejections for
the two "+" names, and those two were accepted at that point without error.
They have still never produced output, so acceptance at submission does not
imply a fold.

### Do not fold the remaining 7 on the open-source arm as a substitute

The obvious move is to run the 7 on EC2, but the EC2 arm is the templateless
arm: templates explicitly disabled, different MSA pipeline. Every comparison
in this project is within-TF, so filling 4 of Pho4's 12 constructs and 3 of
LambdacI's 12 from a different pipeline puts the pipeline difference inside the
one comparison the analysis rests on, and it lands on the doubles and triples,
which are the deep end of the ladder and the constructs the dose-response
depends on most.

Three options that do not confound:

  1. Retry the 7 on the server. Cheapest, keeps the arm pure, costs a day. The
     cause is unknown, so it may well be transient and worth one retry before
     spending compute.
  2. Run Pho4 and LambdacI complete on EC2, 24 folds, giving two internally
     consistent templateless ladders. This was already planned work, and for
     Pho4 it is independently valuable since Pho4 is the one TF whose server
     confidences are inverted, which a template effect could explain.
  3. Drop the 7 and report Pho4 at 8 of 12 and LambdacI at 9 of 12, saying
     which constructs are missing and that both gaps are at the deep end.

What is not acceptable is mixing arms inside a TF without saying so.

### The H5 key pair has landed but cannot be read yet

Fis T3G+A7C (shape positions) and G1T+C15A (base positions) are both folded:

  construct       readout   P1       major-groove H-bonds   minor width min
  G1T+C15A        base      0.0478   16.6                   10.80
  T3G+A7C         shape     0.0328   10.6                   10.12
  T3G+A7C+T10G    shape     0.0310   10.2                    9.64

The two doubles differ in P1 by 46 percent, so the metric is not blind to the
distinction. But H5 predicts movement relative to the cognate site, and Fis wt
is in the set still to be folded, so there is no anchor. If wt sits near 0.048
then the base double is flat and the shape double fell, which inverts the
prediction. If wt sits near 0.033 then the shape double is flat as predicted
while the base double rose rather than fell, which also is not the prediction.
Fold Fis wt before interpreting this at all.

arg_minor_inserted is 0 across all three, consistent with the batch 1 finding
that AF3 does not build the Fis arginine insertion.

LexA is flat like the others: P1 runs 0.0210 to 0.0240 across a severe single,
two doubles and a triple, with no ordering. It is also the lowest-P1 TF in the
panel so far.

## Correction: the EC2 arm is templateless by choice, and a server replica is possible

The entry above recommends against folding the 7 missing constructs on EC2
because that arm is templateless. That reasoning holds only for the arm as
currently built, and the conclusion was too broad. Recorded here rather than
edited away.

scripts/00_build_templateless.py sets "templates": [] deliberately, to answer
a different question: how much of the server's confidence comes from template
retrieval rather than from sequence. Open-source AF3 supports templates
perfectly well. Omitting the field means search, and the empty list is what
disables it. Templateless is a control, not a constraint.

### The server discloses the two things that matter

Every downloaded job directory carries the inputs the server actually used:

  msas/*_unpaired_msa_chains_*.a3m     the unpaired MSA
  msas/*_paired_msa_chains_*.a3m       the paired MSA
  templates/*_template_hit_N_*.cif     the template structures, 4 per protein
  templates/*_query_to_hit.json        per hit: name, queryIndices,
                                       templateIndices

Those are residue-level query-to-template mappings in the same two key names
the AF3 input schema uses for explicit templates, so they drop straight into a
local job definition in place of "templates": [].

Three properties make this reusable for constructs that never folded, verified
2026-12-01:

  1. Both MSAs are byte-identical across every construct of a given protein
     and between batch 1 and batch 2. They depend on the protein sequence
     only.
  2. The template hits are protein-only. Zero polydeoxyribonucleotide chains
     in any hit, and the same 4 PDB entries for every Pho4 construct whether
     cognate, scrambled or mutated. So they do not depend on the DNA either.
  3. The batch 2 protein sequence is byte-identical to its batch 1
     counterpart for both TFs in question: Pho4 63 aa, LambdacI 92 aa, across
     all 12 constructs each.

So for all 7 missing constructs the server's own MSAs and templates are
already on disk. Pho4's come from any of its 8 folded batch 2 constructs,
LambdacI's from proje_b1_lambdaci_1lmb.

### What still cannot be replicated

Model weights. Whether the hosted server model is the same checkpoint as the
public AlphaFold 3 release is not something this project can verify, and
sampler numerics and hardware nondeterminism sit on top of that. Identical
MSAs and identical templates do not guarantee identical output.

Confirm against the AlphaFold 3 input documentation that "templates" accepts
mmcifPath with queryIndices and templateIndices before building this. The key
names match the server's output exactly, which is good evidence but not a
reading of the spec.

### This does not have to be argued, it can be measured

There are 40 server folds in hand, so the replica is testable against folds
that already exist. Replay already-folded constructs locally with the server's
MSAs and templates, then compare ipTM and P1 against the server numbers.

  Pho4 calibrates well right now: 8 server folds, 8 paired comparisons, and it
  is one of the two TFs needed.
  LambdacI calibrates poorly right now: 1 server fold, the batch 1 crystal
  complex. It reaches 10 once Francesca's 9 land, so sequence LambdacI after
  her download.

If the replica reproduces the server within rounding on the Pho4 calibration
set, the 4 missing Pho4 constructs can be folded locally and pooled, and the
Methods can say so with evidence instead of assertion. If it does not
reproduce, that is worth knowing in itself and the arms stay separate. Either
way the calibration set is free, because those folds are already paid for.

## af3_results reorganised for a shared drive, 2026-12-01

The server names every download directory after the lowercased job name, so
af3_results/ had grown to 55 siblings called things like
proje_b2_gcn4_t3a_a5c. Fine for a script, poor for two people sharing a drive.
Reorganised by scripts/organize_af3_results.py into
batch1_crystal_complexes/<TF>_<PDB>/ and batch2_graded_sets/<TF>/<construct>/,
with excluded/ holding the folds the design no longer calls for. Layout
documented in docs/af3_results_layout.md, which the script copies in as
af3_results/README.md so the data is self-describing wherever it is stored.

Nothing inside a job directory was renamed. The file prefixes still carry the
job name as submitted, which is the only on-disk record of what was actually
asked for.

The reorganisation was safe to do precisely because nothing identifies a fold
by its path. Verified afterwards: 1266 files before and 1266 after plus
manifest.tsv and README.md, byte delta exactly the size of those two, and
af3_summary.csv reproduces all 265 rows with identical metrics for every
construct, differing only in the af3_dir column. Re-running the organizer
reports 55 already in place, so it is idempotent and can be run after each
download.

Two changes to script 01 came with it. Discovery now walks for directories
containing a job_request.json instead of listing one level, and af3_dir holds
a path relative to af3_results/ rather than a bare directory name.
data/panel/job_map.tsv was updated to the new batch 1 paths, since batch 1 is
the one part of the panel still resolved by directory rather than by sequence.

### is_replicate replaces filtering on a naming accident

af3_summary.csv now carries is_replicate. The three jobs that were submitted
twice used to be identifiable only by a "_2" suffix the server happened to
add, so every analysis had to filter on that suffix, and the reorganisation
would have broken each one silently. 15 rows are flagged, being 3 directories
at 5 models. Those rows are bit-identical to their primary, so including them
double counts one fold.

### archives/

af3_results/archives/ is for the raw ZIPs as downloaded, with the expected
sha256 of each listed in a README there. They are the immutable provenance:
the unpacked tree can be rebuilt from the archives, but not the reverse, since
unpacking loses the record of which download a given fold came from.

## Francesca's folds and the dinucleotide-shuffled controls, 2026-12-01

Two Drive downloads:

  AlphaFold Results-20261201T091155Z-1-001.zip
    sha256 f751fa5f23d6c99246ed4fcaf0628799df4f040d75a39b631ba03ac8ff46b66f
    4 folders, 0 files. A skeleton only.
  Negative Ctrls-20261201T092934Z-1-001.zip
    sha256 ffb77d43e4f71e46b78fad5e90eb0aeac45232f1985c2a0c49af305832f03acd
    Francesca's batch 2 in three ZIPs, plus 30 dinucleotide-shuffled controls.

66 incoming job directories, all validating clean. Batch 2 is now 68 of 72
designed constructs, the only gap being the 4 Pho4 replacements. Batch 1 is
10 of 10 and now has a matched negative control for the first time.

### "+" in a job name is not universally rejected

Francesca's folds include projE_B2_LexA_C1A_A5C_G16T and
projE_B2_LambdacI_T1G_C10A_A17C, so the 9 jobs predicted to be rejected for
carrying a "+" all folded on her account, with the server rewriting "+" to "_"
as it did for Dennis's first batch 2 upload. The "Invalid Name" errors Dennis
hit were specific to that session, not a standing server rule. The entry above
that treats it as a rule is too strong. Joining substitutions with "_" is still
the right call, because it round-trips and because the rejection is clearly
possible, but the recovery upload it triggered was avoidable: 4 of its folds
duplicated Francesca's work.

### Determinism holds across accounts and across days

4 constructs were folded by both of us from the same sequences and the same
seed, hours apart on different accounts. All 4 are bit-identical in ptm, iptm
and ranking_score across all 5 models. So the server is a deterministic
function of (sequences, seed) and nothing else. Duplicated effort between
collaborators yields exactly zero new information, and P3 requires distinct
modelSeeds.

### Strand order moves ipTM, and that bounds what any ladder can show

The LexA palindrome collision produced two accidental pairs: C1A and G16T are
the same duplex, as are T8G and A9C. The pair members differ only in WHICH
STRAND IS LISTED FIRST in the submission. Output is not identical:

  job                 iface ipTM A   iface ipTM B   |delta|
  projE_B2_LexA_C1A         0.7585         0.7815    0.0230
  projE_B2_LexA_T8G         0.7755         0.7800    0.0045

mean |delta| 0.0137 on the 5-model mean, and up to 0.04 on individual models.

Compare that to the full spread of each graded ladder, max minus min of the
per-construct mean interface ipTM over cognate plus graded:

  LambdacI 0.0085   Gcn4 0.0215   Zif268 0.0280
  LexA 0.0535   Pho4 0.0795   Fis 0.1540

For LambdacI, Gcn4 and Zif268 the entire ladder spread is at or below the
movement caused by an arbitrary choice of which strand to type first. That is
a measurement-floor result and it explains the flatness directly: there is no
gradient to see because the gradient is smaller than the nuisance. n is 2
pairs, so the estimate is crude, and a handful of deliberate strand-swapped
resubmissions would pin it down cheaply. It should be pinned down before any
claim rests on a within-ladder ordering.

### The dinucleotide-shuffled controls, and the result that inverts the premise

30 folds, 3 shuffles per TF across all 10 panel TFs, designed outside this
repo. Registered by scripts/00_register_dinuc_controls.py, which reverse
engineers the design table from the folds and records that it does so.

Verified for all 30: length-matched to that TF's crystal DNA, exact base
composition preserved, and exact dinucleotide composition preserved. So these
are length-matched to BATCH 1, not to the 24 bp batch 2 constructs, which
makes them the matched control for the one complete arm. And because
dinucleotide frequencies are held fixed, stacking and the shape propensities
that follow from it are held fixed too, which a mononucleotide shuffle such as
the batch 2 "scrambled" constructs does not do.

Cognate crystal complex against its 3 shuffles, within TF, 10 TFs, paired:

  metric            cognate higher   median delta   Wilcoxon exact p
  interface ipTM          9 of 10         +0.1397             0.0039
  P1                      4 of 10         -0.0029             1.0000

Per TF, interface ipTM, cognate then shuffled:

  CAP_CRP 0.722/0.550   Fis 0.641/0.594   Gal4 0.583/0.224
  Gcn4 0.710/0.642   LambdacI 0.840/0.587   LexA 0.860/0.629
  Pho4 0.596/0.488   Put3 0.718/0.439   Rap1 0.906/0.908
  Zif268 0.925/0.833

**This inverts the project's stated premise.** The premise is that AF3
confidence scores structural determinacy rather than binding specificity, and
P1 was proposed as the metric that would track specificity instead. Against a
control that holds base composition AND dinucleotide composition constant,
interface ipTM discriminates cognate from non-cognate in 9 of 10 TFs at
p=0.0039, and P1 does not discriminate at all.

It also disposes of the compositional confound raised earlier. The worry was
that ipTM's separation of scrambled from cognate tracked base composition.
These controls hold composition fixed to the dinucleotide level and the
separation survives.

The honest reframing: AF3 interface confidence is a real but nearly binary
site detector. It separates a site from a composition-matched non-site
robustly, and it has essentially no dynamic range across a graded ladder,
for the measurement-floor reason above. P1 as formulated fails both tests. The
single exception is Rap1, which shows no separation at all (0.906 against
0.908) and deserves its own look, given it is also the panel's bipartite-site
case.

Nothing here needs affinity data: the control is non-binding by construction.
So this analysis stands on its own while affinity_ranks.tsv is still missing.

## Batch 2 complete, 2026-12-01 09:48: the last 4 Pho4 replacements

  last 4-20261201T094917Z-1-001.zip   Drive export, 2228064 bytes
    sha256 e058ae7d09bb6da696608363c60f20f7f20262f9d5c92d09ad7e497aff4cccb4
    wraps folds_2026_12_01_09_48.zip
    sha256 54e0632bced0544f3f6180d308238090199e838743610ada3b5dc73bb1907727

Pho4 G5C, T6A, C4A+G5C and C4A+G5C+A3C, folded on Francesca's account from a
4-job file trimmed out of AF-server-Francesca.json. The other 3 jobs in that
file, the LambdacI multi-mutants, were dropped because her earlier download
already held them. All 4 validate clean: 5 models, contact_probs present,
has_clash 0.0.

G5C and T6A had been submitted twice on Dennis's account without producing
output. They folded first time here, so the earlier failures were most likely
transient on the server side, not anything in the job definitions.

Batch 1 is 10 of 10 and batch 2 is 72 of 72. No remaining_ file is left in
data/jobs/. af3_summary.csv and contacts.csv are regenerated over 117
directories, 585 models.

## The shared Drive folder is Francesca's, and that changes how to write to it

"AlphaFold Results" is owned by Francesca's Google account, folder id
1n5H7fS-WNVNez2OLxMQg1PN1gm9KrEQq, nested inside her folder
1boq5hpDbZUPyGzZbFnjzzXHA7DWSnHY-. It is not in Dennis's My Drive and he has
no folder of that name there.

That breaks addressing it by name. rclone resolves gdrive:"AlphaFold Results"
against the authorizing account's own My Drive root, so it would create a new
folder of that name there and upload into it, with no error. The
--drive-shared-with-me fallback does not rescue it either, because that only
resolves paths at the top level of "Shared with me" and this folder is one
level down inside a parent. Address it with --drive-root-folder-id.

### Never sync or overwrite that folder, only merge into it

As of 2026-12-01 09:48 UTC, Negative Ctrls contains a third subfolder, "last
4", that Francesca created while uploading and that does not exist in any local
copy. Replacing the Drive folder wholesale, or using rclone sync rather than
rclone copy, deletes anything at the destination that is not in the source, so
it would delete that folder. It is also her folder, not ours to prune.

"last 4" is most likely the four Pho4 replacement constructs, the only gap
left in batch 2 at 68 of 72. If so it is the only copy of the folds that
complete the arm, and it needs downloading and importing rather than
overwriting.

Use rclone copy, which adds what is missing and skips what matches, and verify
with rclone check --one-way so that files present only at the destination are
not reported as errors.
