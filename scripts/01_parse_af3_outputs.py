"""
Step 1. Walk af3_results/ and flatten every AF3 job into one tidy table.

OUTLINE (not implemented)

 1. Take af3_results/ as input, glob one directory per job.
 2. For each job dir:
      - parse job name -> tf, pdb, construct_type (crystal | pwm | control)
      - load *_summary_confidences_*.json  -> ptm, iptm, ranking_score,
        chain_pair_iptm matrix, chain_pair_pae_min, fraction_disordered,
        has_clash
      - load *_full_data_*.json            -> pae matrix, contact_probs,
        atom_plddts, token_chain_ids, token_res_ids
      - record model rank and seed
 3. CHECK FIRST, before writing any of the metric code:
      does full_data actually carry contact_probs?
      if it does not, P2 and the actifpTM recomputation both need rethinking.
 4. Emit results/tables/af3_summary.csv, one row per (job, seed, model).
 5. Emit a warnings column for has_clash or fraction_disordered above a
    threshold rather than silently dropping rows.

Flag anything ambiguous rather than guessing (CANNOT VERIFY).
"""
