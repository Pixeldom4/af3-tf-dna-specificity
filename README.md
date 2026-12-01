# af3-tf-dna-specificity

Does AlphaFold3 confidence track TF-DNA binding specificity? Testing pTM/ipTM against alternative structure-based metrics.

CSB471 course project. Dennis Zhu and Francesca Chernous.

## Premise

AlphaFold3 confidence metrics (pTM, ipTM) score structural determinacy, not
binding specificity. A TF-DNA complex can fold confidently onto a sequence the
protein does not actually bind. We test this and propose metrics that track
specificity instead.

## Metrics under test

| ID | Metric | Idea |
|----|--------|------|
| P1 | Base-edge contact count | Direct readout. H-bonds between protein side chains and major-groove base edges, normalised by interface size. |
| P2 | Interface-restricted PAE | ipTM reweighted to protein-DNA cross-chain pairs only. |
| P3 | Seed variance | Spread of predictions across seeds as an instability signal. |
| P4 | Composite | Combination of P1-P3 scored against known affinity ranks. |

Indirect readout (minor groove width driving Arg insertion, Rohs et al. 2009)
is the biophysical basis for why confidence and specificity come apart. Fis
(3IV5) is the clearest test case.

## Panel

10 TFs, all with a solved protein-DNA crystal structure and low-throughput
affinity data. See `data/panel/panel_in.csv`.

Full curation table, including the rejected candidates and the reasoning for
each call, lives in the shared Google Sheet (source of record).

## Layout

```
data/panel/     panel CSV, PWM-derived sequence sets
data/jobs/      AlphaFold Server job JSONs (dialect alphafoldserver v1)
scripts/        pipeline, outlined in the order they run
results/tables/ parsed metric tables
results/figures/
docs/           methods notes
af3_results/    raw AF3 outputs - NOT in git, see below
```

## Getting the AF3 outputs

Raw AF3 results are gitignored. To reproduce:

1. Upload `data/jobs/batch1_crystal_complexes.json` to alphafoldserver.com
2. Download each completed job's ZIP
3. Unpack into `af3_results/<job_name>/`

Each job directory should contain `*_model_*.cif`, `*_full_data_*.json`
(PAE + contact probabilities), and `*_summary_confidences_*.json`
(pTM, ipTM, chain pair metrics).

## Seeds

All batch 1 jobs use seed 20261129. PWM sequence sets were generated with
seed 20261124.

## AI use

Claude was used for curation checking, data wrangling and code. All report
prose is written by the authors. See `docs/ai_use.md`.
