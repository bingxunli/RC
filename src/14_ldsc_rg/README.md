# 14 — cross-trait LD score regression (optional)

Genetic correlation between remnant cholesterol (RC) and LDL cholesterol.

## Why it is not in `run_all.sh`

`ldsc.py --rg` needs two reference files that are not bundled and that are
not reachable from every network:

| file | size | what it is |
|---|---|---|
| `eur_w_ld_chr.tar.bz2` | ~300 MB | 1000G EUR LD scores, HapMap3 SNPs, one file per chromosome |
| `w_hm3.snplist` | ~30 MB | HapMap3 SNP list used to restrict `munge_sumstats` |

Both ship with the [ldsc distribution](https://github.com/bulik/ldsc). The
Broad download hosts (`storage.googleapis.com/broad-alkesgroup-public/LDSCORE/`
and `alkesgroup.broadinstitute.org/LDSCORE/`) returned 404 on 2026-12-14, so
the step was left out of the pipeline rather than shipped half-working.

## Running it

```bash
git clone https://github.com/bulik/ldsc
# put eur_w_ld_chr/ and w_hm3.snplist in $REF_DIR

LDSC_DIR=/path/to/ldsc REF_DIR=/path/to/ref bash src/14_ldsc_rg/run_rg.sh
```

Inputs used:

- RC: `data source/RC_fullSS_munged.tsv.gz` (already in ldsc format, 5,561,400 SNPs)
- LDL-C: `data source/without_UKB_LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz`
  (GLGC 2021, UK Biobank excluded, ALT is the effect allele)

## How the result should be read

A high `rg` between RC and LDL-C is the expected outcome and would support the
shared-architecture reading of the null cardiovascular result. It does not
substitute for the multivariable MR: `rg` describes how much of the genetic
signal the two traits share, not whether either one has a direct effect on
disease once the other is conditioned on.

If `rg` comes out low (say below 0.4) while the marginal effect estimates still
sit on one line (Deming slope 1.52, weighted R² 0.882), that is a contradiction
worth investigating before anything is written into the manuscript.
