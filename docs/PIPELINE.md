# Analysis pipeline

## 0. Prerequisites

- Python 3.11+, R 4.4+.
- External binaries on `PATH`: `metal`, `plink` (1.9), `magma`, `smr`.
- Large reference data: 1000 Genomes phase 3 EUR PLINK bfile, GTEx v8/v10 QTL
  summary data, eQTLGen, deCODE pQTL, FinnGen R13 endpoint summaries,
  FLAMES annotation databases and model files, PoPS feature matrices.
- Set `RC_ROOT` if the repo is not the working directory. Other paths can be
  overridden through the variables in `config.sh`.

Run `bash env/check_env.sh` before any long stage. It stops with a non-zero
status and lists every missing input.

## 1. Input GWAS

`src/00_download/download_gwas.sh` fetches GCST90302074 (Karjalainen, N=136,016)
and GCST90499341 (Zoodsma, N=434,646) into `data/`. If automatic download
fails, open the GWAS Catalog study page and place the harmonised TSV manually.

`GCST90302074` stores GRCh37 positions in `variant_id` and GRCh38 positions in
`base_pair_location`. The pipeline uses `variant_id` throughout.

## 2. Meta-analysis

`src/01_meta/harmonise.R` writes per-cohort files with SNP, A1, A2, EAF, N, P
and a reconstructed beta/SE. `src/01_meta/metal_rc.txt` is the METAL config
(`SCHEME SAMPLESIZE`, genomic control on).

**SE formula.** The correct back-calculation from METAL Z scores is

```
se = 1 / sqrt(2 * f * (1 - f) * (N + Z^2))
```

An earlier script had an extra `f` inside the square root; `src/01_meta/
derive_betase.py` repairs it. Z and P are unchanged, so clumping and MAGMA are
unaffected, but MR weights are not. Verify that MR reads the corrected file.

## 3. Leads

`src/02_loci/clump_leads.R` clumps P < 5e-8 variants at r² < 0.001 within
10 Mb and flags leads >500 kb from either input GWAS as candidates. The final
set is 127 leads: 13 candidates, 114 within 500 kb.

## 4. Fine-mapping and prioritisation

`src/05_finemap/finemap.R` runs SuSiE-RSS in ±500 kb windows around all 127
leads; `build_cred1.py` collects PIP ≥ 0.99 variants (315 unique, 98.7% PIP=1).
`precompute_vep.py` and `precompute_cadd.py` cache remote annotations.

`src/06_pops/run_pops.sh` runs PoPS with the full feature matrix and the
pathway-naive sensitivity set. `src/07_flames/` contains the FLAMES driver,
the 250 kb locus merger, and the nomination summary. FLAMES groups by
`filename`, so several lead windows must be concatenated into one annotation
file to count as one locus; duplicated gene rows are removed on (locus, gene)
before counting.

## 5. Multi-omics and single cell

`src/08_smr/run_smr.sh` runs SMR/HEIDI over 49 GTEx v8 tissues against the
corrected GWAS; `run_coloc.R` computes coloc PPH4 in whole blood, liver, left
ventricle and plasma. `src/09_webcsea/run_webcsea.R` writes the 80-gene input,
gives the web-tool URL, and summarizes the downloaded result table.

## 6. Phenome-wide MR

`src/10_mr/config.R` holds all paths and constants. Run scripts in
`src/10_mr/scripts/` in numeric order. The UVMR layer uses 122 of 127 RC
instruments; the MVMR layer uses 250 union instruments (246 available per
endpoint). Single-linkage 500 kb chaining gives 100 loci before harmonisation
and 97 after.

`src/10_mr/30_mvmr_apob_tg.R` is an optional module that is **not** part of
`run_all.sh` and does not affect any published number. It re-estimates the RC
direct effect with apoB or triglycerides as the second exposure instead of
LDL-C, reusing the 250 jointly clumped instruments and the outcome extracts
already written by the main run. It needs two summary-statistics files that
are not distributed here; point at them with `RC_APOB` and `RC_TG`. The
published multivariable model conditions on LDL-C only, so this module answers
the follow-up question rather than reproducing a reported result.

## 7. CAUSE and calibration

`src/11_cause/` contains the RC–LDL-C and endpoint-level CAUSE fits.
`src/12_calibration/deming.R` reproduces the marginal-effect slope, ratio
meta-analysis and reliability diagnostics.

## 8. Figures

`src/13_figures/make_figS*.py` render Figures S2–S4, S5, S6 and S8.
`rebuild_supp_pages.py` rebuilds the A4 pages of the combined supplementary
PDF directly from the captions in the manuscript DOCX.

## 9. Genetic correlation

`src/14_ldsc_rg/run_rg.sh` runs cross-trait LD score regression between RC and
LDL-C and gives rg = 0.865 (SE 0.021) on 1,169,260 HapMap3 variants. It sits
outside `run_all.sh` because it needs the 1000G EUR LD scores
(`eur_w_ld_chr`, ~300 MB) and the HapMap3 SNP list, neither of which is
bundled. RC must be munged from `RC.txt.gz`, not from
`RC_fullSS_munged.tsv.gz`: the latter has A1/A2 swapped relative to the Z sign
and returns rg = -0.85.
