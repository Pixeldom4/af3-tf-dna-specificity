"""
Step 4. P3, seed variance.

OUTLINE (not implemented)

 1. Group af3_summary.csv by (tf, construct) across seeds.
 2. Per group compute sd of iptm, sd of actifptm, sd of P1, and pairwise
    backbone RMSD of the DNA chain between seeds.
 3. Hypothesis to state up front: a non-cognate sequence that AF3 still
    scores confidently should show higher seed-to-seed spread than a
    cognate one. If it does not, P3 is dead and that is a real result worth
    reporting, not a failure to hide.
 4. Emit results/tables/seed_variance.csv.

NOTE: this needs more than one seed per construct. Batch 1 is single-seed
(20261129), so either re-fold a subset at 2-3 extra seeds or drop P3 and
say why. Decide before spending server quota.
"""
