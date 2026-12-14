# Headline numbers and provenance

All numbers below refer to the final 127-lead analysis.

| Quantity | Value | Source |
|---|---:|---|
| RC discovery sample | 570,662 | GCST90302074 + GCST90499341 |
| QC variants | 11,071,938 | `METAANALYSIS2.TBL` |
| Genome-wide significant variants | 19,414 | P < 5e-8 |
| Independent leads | 127 | `data/leads_127.tsv` |
| Candidate loci (>500 kb) | 13 | Table 1 / Table S6 |
| Leads within 500 kb | 114 | Table S6 (127 − 13) |
| SNP heritability | 0.077 (SE 0.0088) | LD score regression |
| Genetic correlation with LDL-C | 0.865 (SE 0.021) | `src/14_ldsc_rg/`, 1,169,260 HapMap3 variants |
| High-confidence credible-set variants | 315 (98.7% PIP=1) | `credsets_v2/` |
| MAGMA genes passing Bonferroni | 406 of 18,934 | `magma.genes.out` |
| FLAMES-nominated loci | 82 of 103 | `FLAMES_scores.pred` |
| Unique FLAMES genes | 80 | nomination table |
| SMR HEIDI-passing pairs | 589 (148 genes) | 49-tissue SMR |
| Colocalized associations | 21 of 36 | coloc PPH4 > 0.80 |
| FinnGen R13 endpoints | 824 | manifest + case-count filter |
| RC Bonferroni endpoints | 26 | UVMR, P < 6.07e-5 |
| RC endpoints after LDL conditioning | 7 | MVMR (2 lipid, 5 ocular) |
| PoPS reproducibility r | 0.984 (n=18,383) | full rerun vs published run |
| WebCSEA Bonferroni threshold | 3.69e-5 | 0.05 / 1,355 cell types |
| WebCSEA passing cell type | fetal liver hepatoblasts | combined P = 3.95e-6 |

## Lead/locus bookkeeping

The earlier 125-lead list was superseded after reconciling rsIDs and effect
alleles between the two input GWAS. All downstream layers were rerun on 127
leads; the repository does not mix 125-based and 127-based results.

- 127 leads → 13 distant + 114 within 500 kb.
- Single-linkage 500 kb chaining of 127 instruments → 100 loci.
- After harmonisation, 122 instruments → 97 loci.
- FLAMES merges leads separated by <250 kb → 103 annotation files.
- MAGMA display omits 23 genes with <10 SNPs; this changes the display only,
  not the Bonferroni count of 406.
