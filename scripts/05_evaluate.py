"""
Step 5. P4 composite, and the actual test of the premise.

OUTLINE (not implemented)

 1. Join af3_summary, actifptm, contacts, seed_variance on (tf, construct).
 2. Build the ground truth column: measured affinity rank per TF from the
    low-throughput literature already recorded in the curation sheet.
    This is per-TF ordinal, not cross-TF, since the assays are not
    comparable between papers. Spearman within TF, then combine.
 3. Core comparison, one table:
      metric      | Spearman vs affinity rank | separates cognate from
                  |                           | non-cognate?
      ipTM        |                           |
      actifpTM    |                           |
      P1          |                           |
      P2          |                           |
      P4          |                           |
 4. The expected headline: ipTM is high and flat across cognate and
    non-cognate alike, P1 is not. State the null outcome plainly if ipTM
    does separate them, because that would falsify the premise.
 5. Caveat that must appear in Discussion either way: every crystal complex
    in the panel is in AF3's training set. Confident recovery of a cognate
    complex is partly memorisation. The non-cognate constructs are the
    informative half of the design.
 6. Emit results/tables/evaluation.csv.
"""
