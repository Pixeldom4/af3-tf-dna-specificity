"""
Step 2. Recompute actifpTM from the AF3 PAE + contact probability matrices.

OUTLINE (not implemented)

Background: actifpTM (Bioinformatics 41(3) btaf107) reweights interchain
token pairs by predicted contact probability, so residues that are not
actually at the interface stop diluting the score. The published method is
AF2/ColabFold based, so this is a reimplementation against AF3 outputs, not
a drop-in. Say so explicitly in Methods.

 1. Load pae and contact_probs for one model.
 2. Build a token mask for protein tokens and DNA tokens from
    token_chain_ids.
 3. Standard ipTM: TM-style f(d0, pae) averaged over interchain pairs.
      - d0 depends on the number of tokens scored; use the same convention
        as the AF3 paper and record which one.
 4. actifpTM: same, but weight each interchain pair by its contact
    probability before averaging.
 5. Sanity checks before trusting the number:
      - recomputed plain ipTM should reproduce the reported ipTM within
        rounding. If it does not, the d0 or masking convention is wrong.
      - actifpTM should be >= ipTM for a well-packed interface.
 6. Emit results/tables/actifptm.csv.
"""
