# af3_results layout

Raw AlphaFold Server output. **Not version controlled**: `af3_results/` is in
`.gitignore` because it is large, regenerable only by re-folding, and bound by
the server's terms of use (`terms_of_use.md`, kept alongside the data).

This tree is the shared copy. The repo holds the code and the derived tables;
this holds the bytes the server returned.

## Layout

```
af3_results/
  README.md                                  copy of this file
  manifest.tsv                               one row per job directory
  terms_of_use.md                            from the server
  archives/                                  the raw ZIPs as downloaded
  batch1_crystal_complexes/
    Gcn4_1YSA/  Pho4_1A0A/  Zif268_EGR1_1AAY/  ...        10 directories
  batch2_graded_sets/
    Gcn4/   wt/ A1C/ T3A/ T3A_A5C/ T3A_A5C_C6A/ scrambled/ gc_matched/ ...
    Pho4/   ...
    Zif268_EGR1/ ...
    LexA/   ...
    Fis/    ...
    LambdacI/  ...
  excluded/
    superseded_by_design_fix/                valid folds, no longer in the design
    duplicate_submission/                    the same job folded twice
    not_this_project/                        strays left on the account
```

Written by `scripts/organize_af3_results.py`, which is idempotent: re-run it
after every download and it files the new directories and leaves the rest
alone.

## Inside a job directory

Nothing inside a directory is renamed, so the file prefixes still carry the
job name as submitted. That is deliberate: it is the only on-disk record of
what the server was actually asked for.

```
fold_<jobname>_job_request.json              what the server folded, AFTER its
                                             own rewrites: dialect v1 -> v3 and
                                             useStructureTemplate: true added
fold_<jobname>_model_{0..4}.cif              5 predicted structures
fold_<jobname>_summary_confidences_{0..4}.json  ptm, iptm, ranking_score,
                                             chain_pair_iptm, chain_pair_pae_min,
                                             chain_ptm, chain_iptm, has_clash,
                                             fraction_disordered
fold_<jobname>_full_data_{0..4}.json         pae, contact_probs, atom_plddts,
                                             token_chain_ids, token_res_ids
msas/   *_unpaired_msa_chains_*.a3m          the MSAs the server used
        *_paired_msa_chains_*.a3m
templates/ *_template_hit_N_*.cif            the 4 template structures it used
        *_query_to_hit.json                  residue-level query/template mapping
```

The five models are **diffusion samples from one seed, not five seeds**. Seed
variance needs distinct values in `modelSeeds`, and resubmitting a job with the
same seed returns bit-identical output.

The `msas/` and `templates/` contents are what make a local server replica
possible: both MSAs depend only on the protein sequence and are byte-identical
across every construct of a TF, and the template hits contain no DNA at all.
See `docs/methods_notes.md`.

## Do not read a construct out of a directory name

The server lowercases job names and rewrites `+` to `_`, irreversibly, and two
batch 1 job names use a different TF token than `panel_in.csv`. The directory
names in this tree are a convenience for browsing, nothing more.

Every script identifies a directory by the **protein and DNA sequences in its
`job_request.json`**, which is why reorganising this tree, renaming jobs, or
splitting a set across two accounts all cost nothing downstream.

## Checking a copy is complete

`manifest.tsv` has one row per job directory: path, the server job name, seed,
model count, file count, byte count, and the first 16 hex of the
`job_request.json` sha256.

File and byte counts catch a partial sync. The hash identifies which construct
a directory actually holds, independent of where it sits or what it is called.

## Which directories to analyse

Use `results/tables/af3_summary.csv`, not the tree.

* `is_replicate = yes` marks the extra copy of a job submitted twice. Those
  rows carry bit-identical numbers, so including them double counts one fold.
* Anything under `excluded/` is either absent from that table or flagged in
  it. Nothing under `excluded/` is corrupt; it is all valid server output that
  the design no longer calls for.

## Regenerating the derived tables

```
python3 scripts/01_parse_af3_outputs.py      # af3_summary.csv, af3_coverage.tsv
python3 scripts/03_base_edge_contacts.py     # contacts.csv
python3 scripts/organize_af3_results.py      # file any new downloads
```

Run 01 before the organizer, since the organizer reads the summary to learn
which construct each new directory holds, then re-run 01 afterwards because
the paths it records will have changed.
