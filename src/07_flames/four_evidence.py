"""Four-line-of-evidence cross-tab for the RC manuscript (P48).

Lines of evidence
  1. SMR / HEIDI (GTEx v8, 49 tissues)  -> RC_smr_rerun_2026-12-04/genes_by_tissue.tsv
  2. MAGMA gene-level Bonferroni        -> 0.05 / n_genes in magma.genes.out
  3. FLAMES nomination                  -> FLAMES_scores.pred symbols
  4. PoPS top 100 (genome-wide)         -> my_trait_v2.preds

Usage:
    python four_evidence_v2.py <magma.genes.out> <pops.preds> <FLAMES.pred> <smr_genes.tsv> [out_prefix]
"""
import os
import sys

import pandas as pd

magma_path, pops_path, flames_path, smr_path = sys.argv[1:5]
prefix = sys.argv[5] if len(sys.argv) > 5 else "four_evidence"

magma = pd.read_csv(magma_path, sep=r"\s+")
magma["SYMBOL"] = magma.get("SYMBOL", magma["GENE"])
n_genes = len(magma)
thr = 0.05 / n_genes
magma_sig = set(magma.loc[magma["P"] < thr, "SYMBOL"].astype(str))
n_floor = int(((magma["P"] > 4.9e-10) & (magma["P"] < 5.1e-10)).sum())

pops = pd.read_csv(pops_path, sep="\t")
pops = pops[["ENSGID", "PoPS_Score"]].dropna()
pops_top100_ensg = set(pops.nlargest(100, "PoPS_Score")["ENSGID"])

flames = pd.read_csv(flames_path, sep="\t")
flames_genes = set(flames["symbol"].astype(str))

smr = pd.read_csv(smr_path, sep="\t")
smr_genes = set(smr["Gene"].astype(str))

# map SMR symbols -> ENSG so PoPS can be intersected on a common key
ensg_of = dict(zip(magma["SYMBOL"].astype(str), magma["GENE"].astype(str)))
smr_ensg = {ensg_of.get(g) for g in smr_genes} - {None}
pops_top100_sym = {s for s, e in ensg_of.items() if e in pops_top100_ensg}

a = smr_genes
b = a & magma_sig
c = a & flames_genes
d = a & pops_top100_sym
all4 = b & c & d

print(f"MAGMA genes tested: {n_genes}   Bonferroni threshold: {thr:.3e}")
print(f"genes at the 5e-10 backstop: {n_floor}")
print(f"SMR/HEIDI genes:            {len(a)}")
print(f"  also MAGMA-significant:   {len(b)}")
print(f"  also FLAMES-nominated:    {len(c)}")
print(f"  also PoPS top 100:        {len(d)}")
print(f"  all four:                 {len(all4)}")
print("  " + ", ".join(sorted(all4)))
print()
print(f"FLAMES nominations (all loci): {len(flames_genes)}")
print(f"FLAMES ∩ SMR: {len(c)}")

rows = []
for g in sorted(a):
    rows.append((g, g in magma_sig, g in flames_genes, g in pops_top100_sym,
                 1 + sum([g in magma_sig, g in flames_genes, g in pops_top100_sym])))
out = pd.DataFrame(rows, columns=["gene", "MAGMA", "FLAMES", "PoPS_top100", "n_evidence"])
out = out.sort_values(["n_evidence", "gene"], ascending=[False, True])
out.to_csv(prefix + ".tsv", sep="\t", index=False)
print("\nwrote", prefix + ".tsv")
