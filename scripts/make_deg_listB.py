"""Build 03_deg_listB.csv (B list) per protocol.

A. per-gene width 2q from intervals table -> med = median over all genes
B. drop genes with 2q > 2*med
C. remaining genes: two-sided Wilcoxon (Mann-Whitney U) on validation-cell yhat,
   left/right split at median x, BH FDR = 0.05
D/E. write result table + summary

Requires Dataset7 Locations.txt (from Zenodo) in addition to published tables.
Example:

  python scripts/make_deg_listB.py \\
    --intervals outputs/tables/02_intervals.csv \\
    --split outputs/tables/01_split_ids.csv \\
    --locations /path/to/DataUploadFinal/Dataset7/Locations.txt \\
    --outdir outputs/tables
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

EXPECTED_SHA = "540528103694fd232600bda69e47aa84972780e87e039130aa7df38f6be1b3c7"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--intervals", required=True)
    ap.add_argument("--split", required=True)
    ap.add_argument("--locations", required=True)
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--alpha", type=float, default=0.05)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    digest = sha256(args.intervals)
    if digest != EXPECTED_SHA:
        sys.exit(f"FATAL: intervals sha256 mismatch: {digest}")
    print(f"[check] intervals sha256 OK: {digest}")

    iv = pd.read_csv(args.intervals)
    for col in ("cell_id", "gene", "yhat", "q"):
        if col not in iv.columns:
            sys.exit(f"FATAL: intervals missing column {col}")

    sp = pd.read_csv(args.split)
    loc = pd.read_csv(args.locations, sep="\t")
    if list(loc.columns[:2]) != ["x", "y"]:
        sys.exit(f"FATAL: unexpected Locations columns: {list(loc.columns)}")

    cells = np.sort(iv["cell_id"].unique())
    if len(loc) != len(cells) or not np.array_equal(cells, np.arange(1, len(cells) + 1)):
        sys.exit("FATAL: Locations rows do not align 1:1 with cell_id 1..N")
    loc = loc.copy()
    loc["cell_id"] = np.arange(1, len(loc) + 1)

    # ---- A: per-gene 2q and global median -----------------------------------
    width = 2.0 * iv.groupby("gene")["q"].first()
    med = float(np.median(width.values))
    thr = 2.0 * med

    # ---- B: drop genes with 2q > 2*med -------------------------------------
    drop_mask = width > thr
    dropped = sorted(width.index[drop_mask])
    kept = sorted(width.index[~drop_mask])
    print(f"[A] med(2q) = {med:.10g}  threshold 2*med = {thr:.10g}")
    print(f"[B] dropped {len(dropped)} genes: {', '.join(dropped)}")
    print(f"[B] kept {len(kept)} genes")

    # ---- C: validation cells, left/right by median x ------------------------
    df = iv.merge(sp, on="cell_id", how="inner").merge(loc, on="cell_id", how="inner")
    val = df[df["split"] == "validation"].copy()
    if val.empty:
        sys.exit("FATAL: no validation cells after merge")
    med_x = float(val["x"].median())
    val["side"] = np.where(val["x"] < med_x, "left", "right")
    n_left = int(val.loc[val["side"] == "left", "cell_id"].nunique())
    n_right = int(val.loc[val["side"] == "right", "cell_id"].nunique())
    print(f"[C] validation cells: total={val['cell_id'].nunique()} "
          f"left={n_left} right={n_right} (median x={med_x:.10g})")

    rows = []
    for gene in kept:
        sub = val[val["gene"] == gene]
        left = sub.loc[sub["side"] == "left", "yhat"].to_numpy(float)
        right = sub.loc[sub["side"] == "right", "yhat"].to_numpy(float)
        if len(left) == 0 or len(right) == 0:
            sys.exit(f"FATAL: empty group for gene {gene}")
        res = stats.mannwhitneyu(left, right, alternative="two-sided")
        rows.append(
            {
                "gene": gene,
                "n_group_left": int(len(left)),
                "n_group_right": int(len(right)),
                "median_yhat_left": float(np.median(left)),
                "median_yhat_right": float(np.median(right)),
                "delta_median_yhat": float(np.median(right) - np.median(left)),
                "wilcoxon_u": float(res.statistic),
                "p_value": float(res.pvalue),
            }
        )

    res_df = pd.DataFrame(rows).sort_values("p_value", kind="mergesort").reset_index(drop=True)
    if res_df.empty:
        sys.exit("FATAL: no genes left to test")

    # BH over the genes actually tested (same convention as list A)
    reject, padj, _, _ = multipletests(res_df["p_value"].to_numpy(), alpha=args.alpha, method="fdr_bh")
    res_df["p_adj_bh"] = padj
    res_df["significant"] = reject
    res_df = res_df.sort_values(["p_adj_bh", "p_value"], kind="mergesort").reset_index(drop=True)

    sig = res_df[res_df["significant"]].copy()
    sig["significant"] = "TRUE"
    allt = res_df.copy()
    allt["significant"] = np.where(allt["significant"], "TRUE", "FALSE")

    cols = ["gene", "n_group_left", "n_group_right", "median_yhat_left",
            "median_yhat_right", "delta_median_yhat", "wilcoxon_u", "p_value",
            "p_adj_bh", "significant"]
    sig[cols].to_csv(outdir / "03_deg_listB.csv", index=False)
    allt[cols].to_csv(outdir / "03_deg_listB_all_tested.csv", index=False)

    summary = {
        "intervals_file": str(Path(args.intervals).resolve()),
        "intervals_sha256": digest,
        "split_file": str(Path(args.split).resolve()),
        "locations_file": str(Path(args.locations).resolve()),
        "q_width_definition": "2*q per gene (q constant per gene)",
        "med_2q": med,
        "threshold_2x_med": thr,
        "n_genes_total": int(len(width)),
        "n_dropped": len(dropped),
        "dropped_genes": dropped,
        "n_remaining": len(kept),
        "remaining_genes": kept,
        "validation_cells_total": int(val["cell_id"].nunique()),
        "median_x_validation": med_x,
        "n_left_cells": n_left,
        "n_right_cells": n_right,
        "test": "scipy.stats.mannwhitneyu two-sided (asymptotic, continuity=True)",
        "multiple_testing": f"Benjamini-Hochberg over {len(kept)} tested genes, alpha={args.alpha}",
        "n_significant": int(len(sig)),
        "significant_genes": sig["gene"].tolist(),
    }
    (outdir / "03_deg_listB_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (outdir / "03_deg_listB_dropped_genes.txt").write_text("\n".join(dropped) + "\n", encoding="utf-8")

    print(f"[D] significant genes ({args.alpha} FDR): {len(sig)}")
    if len(sig):
        print(sig[["gene", "wilcoxon_u", "p_value", "p_adj_bh"]].to_string(index=False))
    print("[out] 03_deg_listB.csv, 03_deg_listB_all_tested.csv, "
          "03_deg_listB_summary.json, 03_deg_listB_dropped_genes.txt")


if __name__ == "__main__":
    main()
