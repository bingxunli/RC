# RC-GWAS — remnant cholesterol meta-analysis and phenome-wide MR

Reproducible analysis code for the manuscript *No detectable LDL-independent
cardiovascular effect of remnant cholesterol: a 570,662-person GWAS and
phenome-wide Mendelian randomization study*.

All lead and locus counts in this repository use the final **127-lead** set:
127 independent leads = 13 candidate loci (>500 kb from either input GWAS lead)
+ 114 within 500 kb. Fine-mapping yields 315 high-confidence variants in 127
windows; FLAMES scoring uses 103 merged loci and nominates 82 gene–locus pairs
(80 unique genes). Phenome-wide MR identifies 26 Bonferroni-significant RC
endpoints among 824 FinnGen R13 endpoints.

## Quick start

```bash
git clone https://github.com/bingxunli/RC.git
cd RC

# 1. Install Python and R dependencies.
python3 -m pip install -r env/requirements.txt
Rscript env/R_packages.R

# 2. Put the external tools on PATH (or set METAL_BIN, PLINK_BIN,
#    MAGMA_BIN, SMR_BIN), and place large reference files under data/.
bash env/check_env.sh

# 3. Download the two GWAS Catalog files, then run everything.
bash run_all.sh
```

To run one stage only:

```bash
STAGE=mr bash run_all.sh
```

Valid stages: `check`, `download`, `meta`, `loci`, `annot`, `magma`, `finemap`,
`pops`, `flames`, `smr`, `webcsea`, `mr`, `cause`, `calibration`, `figures`.

## What is and is not bundled

Bundled: every analysis script, configuration templates, the 127-lead list,
the 80-gene WebCSEA input, and documentation.

Not bundled (too large or licence-restricted): GWAS Catalog summary statistics,
FinnGen R13 endpoint files, 1000 Genomes reference panels, GTEx QTL files,
ANNOVAR/CADD/VEP annotation databases, FLAMES model files, and PoPS feature
matrices. `env/check_env.sh` reports every missing input with the exact path
it expects.

`src/10_mr/30_mvmr_apob_tg.R` is an optional module that sits outside
`run_all.sh`: it repeats the multivariable MR with apoB or triglycerides as the
second exposure instead of LDL-C, reusing the same 250 instruments. It needs two
summary-statistics files that are not bundled (set `RC_APOB` and `RC_TG`) and it
does not affect any number reported in the paper.

## Software

Python 3.11+ · R 4.4+ · METAL · PLINK 1.9 · MAGMA 1.10 · SuSiE-RSS ·
PoPS 0.2 · FLAMES 1.1.2 (patched driver included) · SMR 1.03 · coloc 6 ·
CAUSE 1.2.0 · ANNOVAR · CADD v1.6.

## Key outputs

| Stage | Output |
|---|---|
| meta | `data/METAANALYSIS2.TBL`, `data/rc_with_rsid2.tsv` |
| loci | `results/mr/leads_127.tsv` |
| fine-mapping | `results/finemap/credsets_v2/`, `vep/`, `cadd/` |
| FLAMES | `results/flames/FLAMES_scores.pred`, nomination tables |
| MR | `results/mr/UVMR_results.csv`, `MVMR_primary.csv`, Table S7 |
| figures | `results/figures/` |

See [`docs/PIPELINE.md`](docs/PIPELINE.md) for the exact command order and
[`docs/NUMBERS.md`](docs/NUMBERS.md) for the provenance of every headline number.
