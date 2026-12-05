import os
"""Driver for FLAMES annotate (v1.1.2) so that the boolean flags stay real
booleans instead of the strings that argv would hand to `main()`.

Usage:  python run_flames_annotate.py <indexfile> <outdir>
Everything else is fixed to the RC setup (GRCh37, no VEP/CADD CLI, BP-based
gene window of 750 kb, no 95% credible-set trimming).
"""
import sys

sys.path.insert(0, os.environ.get("FLAMES_PKG", os.environ.get("RC_ROOT", ".") + "/FLAMES"))

import annotate  # noqa: E402

ANN_DIR = os.environ.get("RC_WSL_ROOT", "/home/bingxun_li") + "/FLAMES/Annotation_data"
POPS = os.environ.get("RC_WSL_ROOT", "/home/bingxun_li") + "/pops/results/my_trait_v2.preds"
MAGMA_Z = os.environ.get("RC_ROOT", ".") + "/results/magma/magma.genes.out"
MAGMA_TISSUE = (os.environ.get("FLAMES_PKG", os.environ.get("RC_ROOT", ".") + "/FLAMES")
                + "/magma_exp_gtex_v8_ts_avg_log2TPM.gsa.out")

index_file = sys.argv[1]
outdir = sys.argv[2]

annotate.main(
    "NA",          # credset_file (unused when index_file is given)
    index_file,    # index_file
    ANN_DIR,       # Annotation_dir
    "GRCh37",      # build
    POPS,          # pops_out
    MAGMA_Z,       # magma_z
    MAGMA_TISSUE,  # magma_tissue
    outdir,        # outdir
    "cred1",       # SNP_col
    "prob1",       # prob_col
    False,         # loci
    "NA",          # genes (nonexistent -> BP-based window)
    False,         # TP / trainset
    750000,        # filter (BP window for gene selection)
    False,         # cmd_vep
    False,         # vep_cache
    False,         # tabix
    False,         # CADD_file
    False,         # c95 (keep the full PIP >= 0.99 set)
)
