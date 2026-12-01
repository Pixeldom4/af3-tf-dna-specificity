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
data/panel/     panel CSV, PWM-derived sequence sets, job_map.tsv
data/jobs/      AlphaFold Server job JSONs, see data/jobs/README.md
scripts/        pipeline, outlined in the order they run
results/tables/ parsed metric tables
results/figures/
docs/           methods notes, handoff, af3_results layout
af3_results/    raw AF3 outputs - NOT in git, see below
```

## The AF3 outputs

Raw server output lives in `af3_results/`, which is **gitignored**: it is large,
reproducible only by re-folding, and covered by the server's terms of use. It
is kept in a shared drive instead. The repo holds the code and the derived
tables; the shared drive holds the bytes the server returned.

**`docs/af3_results_layout.md` is the reference for that tree**, and
`scripts/organize_af3_results.py` writes a copy of it as `af3_results/README.md`
so the data is self-describing wherever it is stored. In outline:

```
af3_results/
  batch1_crystal_complexes/<TF>_<PDB>/        10 crystal complexes
  batch2_graded_sets/<TF>/<construct>/        the graded ladders
  excluded/                                   valid folds the design dropped,
                                              duplicate submissions, strays
  archives/                                   the raw ZIPs as downloaded
  manifest.tsv                                per-directory sync check
  README.md  terms_of_use.md
```

Each job directory holds `*_model_{0..4}.cif`, `*_full_data_*.json` (PAE and
contact probabilities), `*_summary_confidences_*.json` (pTM, ipTM, chain-pair
metrics), the `*_job_request.json` the server actually folded after its own
rewrites, plus the `msas/` and `templates/` it used.

Two things to know before touching it:

* The 5 models per job are diffusion samples from **one** seed, not 5 seeds.
  Resubmitting a job with the same seed returns bit-identical output.
* **Do not read a construct out of a directory name.** The server lowercases
  job names and rewrites `+` to `_` irreversibly. Every script identifies a
  directory by the protein and DNA sequences in its `job_request.json`, which
  is why the tree can be reorganised freely.

After any download:

```
python3 scripts/01_parse_af3_outputs.py     # index, validate, report coverage
python3 scripts/organize_af3_results.py     # dry run, shows where things go
python3 scripts/organize_af3_results.py --apply
python3 scripts/01_parse_af3_outputs.py     # paths changed, re-index
python3 scripts/03_base_edge_contacts.py    # P1 and contact metrics
```

Analyse from `results/tables/af3_summary.csv`, not from the tree. Rows with
`is_replicate = yes` are the extra copy of a job submitted twice and carry
bit-identical numbers, so including them double counts one fold.

## Seeds

All batch 1 jobs use seed 20261129. PWM sequence sets were generated with
seed 20261124.

## AI use

Claude was used for curation checking, data wrangling and code. All report
prose is written by the authors. See `docs/ai_use.md`.
