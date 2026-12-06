## CENP-A deep mutational scanning

- Every missense, nonsense and synonymous CENP-A variant measured by pooled deep mutational scanning in HEK293T landing-pad cells.
- Two backgrounds are overlaid: **wild type** (blue, `hsAS126`) and **CENP-B knockout** (vermillion, `hsMT073`). Toggle either in the legend.
- The **Fitness score** is the Rosace posterior mean for that variant. Negative scores mark depleting, deleterious variants.
- The line plot shows the per-site mean over the 20 amino acids, with stop codons excluded. The Rosace position-level estimate phi is on the tooltip instead.
- **Confidence** is `1 - LFSR` from Rosace. The slider is a lower bound, so sliding right keeps only the confident variants.
- Pick a structure from the dataset menu: `7PII` (CCAN-CENP-A nucleosome), `3R45` (CENP-A-H4-HJURP), `6BUZ` (nucleosome with CENP-N) or `6MUP` (nucleosome with CENP-C and CENP-N). Selected sites are coloured on whichever structure is open.
- The CENP-A N-terminal tail is unresolved in all four structures, so those sites appear on the heatmap but not on the protein.
- Data, build script and provenance: [malik-lab-fredhutch/dms-cenpa-2026](https://github.com/malik-lab-fredhutch/dms-cenpa-2026).
