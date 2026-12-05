#!/usr/bin/env python
"""Add a SYMBOL column to a MAGMA genes.out file, as required by FLAMES.

FLAMES expects the header:
    GENE CHR START STOP NSNPS NPARAM N ZSTAT P SYMBOL

MAGMA emits everything except SYMBOL. Symbol and Ensembl ID are taken from the
gene.loc file used for annotation, so the mapping is guaranteed to be the one
that was actually annotated.

Usage:
    python to_flames_magma.py <genes.out> <gene.loc> <out.genes.out>
"""
import sys

import pandas as pd


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    genes_out, gene_loc, out = sys.argv[1:]

    loc = pd.read_csv(
        gene_loc,
        sep=r"\s+",
        header=None,
        names=["GENE", "LCHR", "START_LOC", "STOP_LOC", "STRAND", "SYMBOL"],
    )
    g = pd.read_csv(genes_out, sep=r"\s+")

    n_before = len(g)
    g = g.merge(loc[["GENE", "SYMBOL"]], on="GENE", how="left")
    missing = g.SYMBOL.isna().sum()
    if missing:
        # fall back to the Ensembl ID so no gene is silently dropped
        g.loc[g.SYMBOL.isna(), "SYMBOL"] = g.loc[g.SYMBOL.isna(), "GENE"]
        print(f"warning: {missing} genes had no symbol, Ensembl ID used instead")

    cols = ["GENE", "CHR", "START", "STOP", "NSNPS", "NPARAM", "N", "ZSTAT", "P", "SYMBOL"]
    g = g[cols]
    g.to_csv(out, sep="\t", index=False, float_format="%.6g")

    floor = (g.ZSTAT.round(4) == 6.1094).sum()
    print(f"wrote {out}")
    print(f"  genes            {len(g)} (input {n_before})")
    print(f"  Z == 6.1094       {floor}  (MAGMA v1.10 backstop, read as Z >= 6.11)")


if __name__ == "__main__":
    main()
