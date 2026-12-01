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
