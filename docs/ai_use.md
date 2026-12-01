# AI use disclosure

Draft. Both authors to confirm before submission.

Claude (Anthropic) was used for:

- Cross-checking the TF panel against PDBe and JASPAR records, including
  catching errors in our own earlier curation (Zif268 motif off by one base,
  LacI Osym length, a Pho4 ligand that does not exist in the deposited entry)
- Reconstructing the nicked 1CGP crystal DNA into a continuous duplex
- Assembling AlphaFold Server job JSONs
- Data wrangling and plotting code

Not used for:

- Any prose in the report. All text written by the authors.
- Selecting which TFs enter the panel. Every include/exclude call was made
  by us and recorded with reasoning in the curation sheet.

Known limitation we are disclosing: AI-assisted curation produced at least
three errors that we caught on manual review, listed above. We flag this
because it is the reason every automated check in this project was verified
against the primary record.
