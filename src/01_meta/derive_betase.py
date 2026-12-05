#!/usr/bin/env python3
"""Recover beta and SE from METAL Z scores, allele frequencies and N.

The correct identity is

    se   = 1 / sqrt(2 * EAF * (1 - EAF) * (N + Z^2))
    beta = Z * se

An earlier script used an extra EAF factor inside the square root, inflating
both beta and SE by 1/sqrt(EAF). Z and P are unchanged, but MR weights are not.
This script applies the corrected identity to every row.
"""
import argparse
import math
import os

import pandas as pd


def derive(src: str, dst: str) -> None:
    d = pd.read_csv(src, sep="\t")
    required = {"Z", "eaf", "N"}
    missing = required - set(d.columns)
    if missing:
        raise SystemExit(f"missing columns: {sorted(missing)}")

    z = d["Z"].astype(float)
    eaf = d["eaf"].astype(float)
    n = d["N"].astype(float)
    valid = eaf.gt(0) & eaf.lt(1) & n.gt(0) & z.notna()
    se = pd.Series(float("nan"), index=d.index)
    se.loc[valid] = 1.0 / (
        2.0 * eaf.loc[valid] * (1.0 - eaf.loc[valid])
        * (n.loc[valid] + z.loc[valid] ** 2)
    ) ** 0.5
    d["se"] = se
    d["beta"] = z * se
    d.to_csv(dst, sep="\t", index=False, float_format="%.12g")
    print(f"wrote {len(d)} rows to {dst}; repaired {int(valid.sum())}")


if __name__ == "__main__":
    root = os.environ.get("RC_ROOT", ".")
    default_src = os.path.join(root, "data", "rc_with_rsid.tsv")
    default_dst = os.path.join(root, "data", "rc_betaSE_corrected.tsv")
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=default_src)
    ap.add_argument("--dst", default=default_dst)
    args = ap.parse_args()
    derive(args.src, args.dst)
