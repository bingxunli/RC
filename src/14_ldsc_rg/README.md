# 14 — cross-trait LD score regression

Genetic correlation between remnant cholesterol (RC) and LDL cholesterol.

## Result

| quantity | value |
|---|---|
| rg (RC vs LDL-C) | **0.865** (SE 0.021; z = 42.1) |
| variants entering the regression | 1,169,260 HapMap3 |
| RC SNP heritability (same run) | 0.080 (SE 0.010) |
| LDL-C SNP heritability | 0.046 (SE 0.006) |
| genetic covariance intercept | 0.177 (SE 0.066) |
| RC heritability intercept | 1.218 (SE 0.127) |

The heritability intercept above one means the RC input carries residual
inflation; `ldsc` estimates the correlation with a free intercept, so `rg` is
adjusted for it. This is stated in the manuscript rather than hidden.

## Reference files

`eur_w_ld_chr/` (1000G EUR LD scores, 22 chromosomes) and `w_hm3.snplist`
(1,217,312 variants). Both ship with the ldsc distribution. The Broad download
hosts (`storage.googleapis.com/broad-alkesgroup-public/LDSCORE/` and
`alkesgroup.broadinstitute.org/LDSCORE/`) were returning 404 in December 2026;
a working copy was taken from a local MR toolbox.

## Running it

```bash
LDSC_DIR=/path/to/ldsc REF_DIR=/path/to/1000G bash src/14_ldsc_rg/run_rg.sh
```

Inputs:

- RC: `data source/RC.txt.gz` — **not** `RC_fullSS_munged.tsv.gz`, see below
- LDL-C: `data source/without_UKB_LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz`
  (GLGC 2021, UK Biobank excluded, ALT is the effect allele)

## Three things that break on Python 3 / numpy 2

The published ldsc is Python 2 code. The PyPI package `ldsc==2.0.1` is the
Python 3 port and is what was used here, but it still needs three fixes:

1. **`bitarray` has no Python 3.13 build.** It is imported only by
   `ldscore/ldscore.py` for `PlinkBEDFile`, which `--rg` never touches. Wrap the
   import in `try/except ImportError` and set `ba = None`.
2. **`traceback.format_exc(ex)`** appears in `ldsc.py` and
   `ldscore/sumstats.py`. `format_exc` takes no arguments, so the real error is
   masked by a second `TypeError`. Change both calls to `format_exc()`.
3. **`float()` on a one-element array** fails in numpy 2. `regressions.py`
   around line 707 does `float(rg.jknife_est)` where `jknife_est` has shape
   `(1, 1)`. Use `float(np.asarray(x).ravel()[0])` for `rg_jknife`, `rg_se` and
   `rg_ratio`.

## The A1/A2 bug in `RC_fullSS_munged.tsv.gz`

`data source/RC_fullSS_munged.tsv.gz` has **A1 and A2 swapped relative to the
Z-score sign**. rs7412 is `A1=C, Z=-49.26` in that file, whereas `RC.txt.gz`
correctly has `effect_allele=T, Z=-49.26`; the T (ε2) allele lowers RC, so a
negative Z attached to C is wrong. Using the munged file gives `rg = -0.85`,
which is purely the allele flip.

Munge `RC.txt.gz` directly instead:

```bash
munge_sumstats.py --sumstats "data source/RC.txt.gz" \
  --snp rsid --a1 effect_allele --a2 other_allele \
  --p pval --signed-sumstats beta,0 --N-col N --frq eaf \
  --merge-alleles w_hm3.snplist --out rc
```

Sanity check before trusting any `rg`: rs1122608 should read `A1=T, Z≈-15` in
RC and `A1=T, Z≈-35` in LDL-C, i.e. the same sign on the same allele. If every
strong variant disagrees in sign, one input has its effect allele mislabelled.

## How to read the result

`rg = 0.865` says the two traits share most of their common-variant
architecture, which is the quantitative form of the shared-determination
reading the paper argues for. It does **not** substitute for the multivariable
MR: `rg` describes overlap in genetic signal, not whether either trait has a
direct effect on disease once the other is conditioned on.
