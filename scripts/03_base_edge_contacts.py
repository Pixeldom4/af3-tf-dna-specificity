"""
Step 3. P1, the direct-readout metric. Base-edge contacts from the mmCIF.

OUTLINE (not implemented)

 1. Parse the top-ranked model mmCIF (gemmi or biotite; both handle AF3 cif).
 2. Split chains into protein and DNA by polymer type, not by chain letter.
 3. For each nucleotide, classify its atoms:
      - BASE EDGE, major groove: purine N7, O6, N6, C5M/C7; pyrimidine O4,
        N4, C5 methyl
      - BASE EDGE, minor groove: purine N3, N2; pyrimidine O2
      - BACKBONE: phosphate OP1/OP2/O5'/O3', sugar
    Keeping major and minor separate matters: major-groove base contacts are
    direct readout, minor-groove and backbone contacts are mostly shape and
    electrostatics.
 4. Find protein side-chain donor/acceptor atoms within an H-bond distance
    cut (3.5 A heavy-atom) of each class. Side chain only, exclude backbone
    amide and carbonyl, since those read shape not base identity.
 5. P1 = major-groove base-edge H-bonds / total protein-DNA heavy atom
    contacts. Normalising matters or P1 just tracks interface size.
 6. Also record, as separate columns for the Fis / indirect-readout story:
      - Arg guanidinium atoms inserted into the minor groove
      - minor groove width per base step (Curves+ or a simple P-P distance
        proxy; say which)
 7. Emit results/tables/contacts.csv.
"""
