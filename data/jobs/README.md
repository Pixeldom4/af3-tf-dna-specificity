# data/jobs

AlphaFold Server job definitions. Three kinds of file, distinguished by the
word after the batch number. Nothing here is hand-edited: change the
generating script and re-run it, or the job files and the master construct
table drift apart.

## `..._design_...` the plan

| File | Jobs | Contents |
|------|------|----------|
| `batch1_crystal_complexes.json` | 10 | the panel's crystal complexes, one per TF |
| `batch2_design_gcn4_pho4_zif268.json` | 36 | 3 TFs x 12 constructs |
| `batch2_design_lambdaci_lexa_fis.json` | 36 | 3 TFs x 12 constructs |

Written by `scripts/00_build_batch1.py` and `scripts/00_make_batch2_sets.py`.
Both regenerate byte-identically, so a diff here means the design changed.

The batch 2 sets are named after their TFs, not after who folds them. The
original plan gave one set to each person, but execution diverged on
2026-12-01 and both sets ended up split across both accounts, at which point a
file named after a person no longer described its own contents. The TFs in a
set do not change. `docs/batch2_handoff.md` records who folded what.

**Do not upload a design file once anything has been downloaded.** It asks for
every construct in the set, including the ones already folded, and the server
will happily fold them again for the same answer.

## `..._remaining_...` what is still owed

| File | Contents |
|------|----------|
| `batch2_remaining_gcn4_pho4_zif268.json` | designed but not yet in `af3_results/` |
| `batch2_remaining_lambdaci_lexa_fis.json` | same, other set |

Derived, not authored. `scripts/01_parse_af3_outputs.py` rewrites these on
every run from what is actually unpacked in `af3_results/`, and deletes one
once its set is complete. A missing file means that set is done.

**These are what you upload.** Because they are derived, they cannot ask for a
fold that already exists.

## `..._submitted_...` what was actually sent

| File | Jobs | Contents |
|------|------|----------|
| `batch2_submitted_2026-12-01_pho4_replacements_and_recovery.json` | 15 | the 4 Pho4 constructs that replaced the palindrome collisions, plus the 11 jobs recovered from a stale copy of the other set |

A dated record of one upload, kept because it does not correspond to any
design file and could not be reconstructed from one. `af3_results/` is
gitignored, so these files plus the archive hashes in
`docs/methods_notes.md` are the only surviving provenance for what was folded
and when.

## `templateless/`

The open-source AlphaFold 3 arm, where templates are explicitly disabled.
Separate because the server silently adds `useStructureTemplate: true` and
retrieves same-family protein-DNA complexes, so server confidence numbers are
not template-free. Built by `scripts/00_build_templateless.py`.

## Two things the server does to a job name

It rejects `+` outright with `Invalid Name`, so substitutions are joined with
`_` in the name while the construct label keeps the `+` notation. And it
lowercases the name for the download directory, so `projE_B2_Gcn4_T3A_A5C`
comes back as `proje_b2_gcn4_t3a_a5c`.

Do not read a construct back out of a directory name. Script 01 identifies
every directory by its actual protein and DNA sequences, which is also why
renaming jobs or splitting a set across accounts costs nothing downstream.
