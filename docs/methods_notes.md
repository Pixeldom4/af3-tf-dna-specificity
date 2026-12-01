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

## Open items

- PWM sequence sets were generated with seed 20261124, before the Gal4 and
  Put3 motif corrections. Regenerate or document that those two TFs' PWM
  sets use the superseded motifs.
- P3 needs multi-seed folds. Batch 1 is single-seed.
- Course code: slide header reads CSB417/CSB1482, syllabus and submission
  portal say CSB471. Confirm which appears on the report title page.
