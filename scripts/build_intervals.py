"""Rebuild 02_intervals.csv for Dataset7 with the corrected feature set.

Predictors = every non-held-out gene of the spatial/scRNA intersection
(~8302 genes); no held-out gene is ever used as a feature. The 40 held-out
genes are treated as unmeasured in space for prediction: their spatial
columns are never used as predictors.

Pipeline
  1. read Dataset7 only (Spatial_count.txt / scRNA_count.txt)
  2. per-cell library-size normalisation to 1e4 then log1p on both matrices,
     then restrict to the spatial <-> scRNA gene intersection
  3. one Ridge (alpha=1, intercept, standardised features) per held-out gene,
     fit on an 80% scRNA split (seed 20261114)
  4. yhat for the 645 spatial cells from the non-held-out genes only
  5. q from the 322 calibration cells: k = ceil(0.9*(322+1)) = 291

Requires a local copy of Dataset7 plus calibration truth (not shipped here).
Example:

  python scripts/build_intervals.py \\
    --data-dir /path/to/DataUploadFinal/Dataset7 \\
    --split outputs/tables/01_split_ids.csv \\
    --truth /path/to/calibration_truth.csv \\
    --out /tmp/02_intervals.csv
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import math
import os
import tarfile
import tempfile
import time

import numpy as np
from scipy.linalg import eigh

SEED = 20261114
ALPHA = 1.0
TARGET_SUM = 1e4


def read_rows(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def extract_dataset7(tar_path):
    """Extract only DataUploadFinal/Dataset7 from the archive into a fresh temp dir."""
    root = tempfile.mkdtemp(prefix="ds7v3_")
    want = "DataUploadFinal/Dataset7/"
    with tarfile.open(tar_path, "r:gz") as tf:
        members = [m for m in tf.getmembers() if m.isfile() and m.name.startswith(want)]
        tf.extractall(root, members=members, filter="data")
    return os.path.join(root, "DataUploadFinal", "Dataset7"), root


def read_spatial_header(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        return fh.readline().rstrip("\r\n").split("\t")


def read_scrna_names(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        cells = fh.readline().rstrip("\r\n").split("\t")
        names = [line.split("\t", 1)[0] for line in fh if line.strip()]
    return cells, names


def load_scrna(path, genes):
    """Return (cells, genes x cells counts, per-cell totals over ALL scRNA genes)."""
    genes = list(genes)
    pos = {g: i for i, g in enumerate(genes)}
    with open(path, encoding="utf-8", errors="replace") as fh:
        cells = fh.readline().rstrip("\r\n").split("\t")
        mat = np.zeros((len(genes), len(cells)), dtype=np.float64)
        totals = np.zeros(len(cells), dtype=np.float64)
        for line in fh:
            if not line.strip():
                continue
            tab = line.find("\t")
            vals = np.fromstring(line[tab + 1:].rstrip("\r\n"), dtype=np.float64, sep="\t")
            totals += vals
            idx = pos.get(line[:tab])
            if idx is not None:
                mat[idx] = vals
    return cells, mat, totals


def load_spatial(path, genes):
    """Return (cells x genes counts for `genes`, per-cell totals over ALL spatial genes)."""
    first = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
        for i, g in enumerate(header):
            if g not in first:
                first[g] = i
        cols = np.array([first[g] for g in genes], dtype=np.intp)
        rows = []
        totals = []
        for line in fh:
            if not line.strip():
                continue
            vals = np.fromstring(line.rstrip("\r\n"), dtype=np.float64, sep="\t")
            totals.append(vals.sum())
            rows.append(vals[cols])
    return np.vstack(rows), np.array(totals, dtype=np.float64)


def normalize_counts(mat, totals, along="columns"):
    """counts / library size * 1e4 then log1p; `along` names the axis of `totals`."""
    mat = np.array(mat, dtype=np.float64, copy=True)
    safe = np.where(totals > 0, totals, 1.0)
    safe = safe[:, None] if along == "rows" else safe[None, :]
    block = max(1, int(2e7) // max(1, mat.shape[1]))
    for s in range(0, mat.shape[0], block):
        chunk = mat[s : s + block]
        chunk *= TARGET_SUM
        chunk /= safe
        np.log1p(chunk, out=chunk)
    return mat


def main():
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir", default=None, help="pre-extracted Dataset7 directory")
    ap.add_argument("--tar", default=None, help="DataUploadFinal.tar.gz (used if --data-dir omitted)")
    ap.add_argument(
        "--split",
        default=os.path.join(root, "outputs", "tables", "01_split_ids.csv"),
        help="calibration/validation split CSV",
    )
    ap.add_argument(
        "--truth",
        required=True,
        help="calibration truth CSV with columns cell_id,gene,y_true (not shipped)",
    )
    ap.add_argument(
        "--out",
        default=os.path.join(root, "outputs", "tables", "02_intervals.rebuilt.csv"),
        help="output intervals CSV path",
    )
    args = ap.parse_args()
    t0 = time.time()

    if args.data_dir:
        data, tmp_root = args.data_dir, None
    else:
        if not args.tar:
            raise SystemExit("Provide --data-dir or --tar")
        data, tmp_root = extract_dataset7(args.tar)
        print("[0] extracted Dataset7 ->", data)

    sp_path = os.path.join(data, "Spatial_count.txt")
    sc_path = os.path.join(data, "scRNA_count.txt")

    split = read_rows(args.split)
    truth = read_rows(args.truth)
    cal_ids = sorted(int(r["cell_id"]) for r in split if r["split"] == "calibration")
    held = sorted({r["gene"] for r in truth})
    truth_map = {(int(r["cell_id"]), r["gene"]): float(r["y_true"]) for r in truth}
    assert len(held) == 40, len(held)
    assert len(cal_ids) == 322, len(cal_ids)

    sp_genes = read_spatial_header(sp_path)
    cells, sc_genes = read_scrna_names(sc_path)
    common = sorted(set(sp_genes) & set(sc_genes))
    held_set = set(held)
    assert held_set <= set(common)
    feats = [g for g in common if g not in held_set]
    assert not (set(feats) & held_set)
    print(
        "[1] spatial genes=%d scRNA genes=%d scRNA cells=%d common=%d features=%d"
        % (len(sp_genes), len(sc_genes), len(cells), len(common), len(feats))
    )

    ncell = len(cells)
    perm = np.random.RandomState(SEED).permutation(ncell)
    ntrain = int(0.8 * ncell)
    train = perm[:ntrain]
    print("[1] ntrain=%d nheldout=%d" % (ntrain, ncell - ntrain))

    _, sc_mat, sc_tot = load_scrna(sc_path, common)
    pos = {g: i for i, g in enumerate(common)}
    feat_idx = np.array([pos[g] for g in feats], dtype=np.intp)
    held_idx = np.array([pos[g] for g in held], dtype=np.intp)

    y_all = normalize_counts(sc_mat[held_idx], sc_tot)
    x_all = normalize_counts(sc_mat[feat_idx], sc_tot)
    del sc_mat

    sp_mat, sp_tot = load_spatial(sp_path, feats)
    sp_x = normalize_counts(sp_mat, sp_tot, along="rows")
    del sp_mat
    print(
        "[2] scRNA features=%s targets=%s spatial features=%s"
        % (x_all.shape, y_all.shape, sp_x.shape)
    )

    X_train = np.ascontiguousarray(x_all[:, train].T)
    y_train = np.ascontiguousarray(y_all[:, train].T)
    del x_all, y_all

    mu = X_train.mean(axis=0)
    sd = X_train.std(axis=0, ddof=0)
    sd[sd == 0.0] = 1.0
    X_train -= mu
    X_train /= sd
    Z_sp = (sp_x - mu) / sd
    del sp_x

    y_bar = y_train.mean(axis=0)
    Y_c = y_train - y_bar[None, :]

    gram = X_train @ X_train.T
    print("[3] gram %s ready in %.1fs" % (gram.shape, time.time() - t0))
    w, V = eigh(gram, overwrite_a=True, check_finite=False)
    np.maximum(w, 0.0, out=w)
    M = V @ ((V.T @ Y_c) / (w + ALPHA)[:, None])
    del V, gram
    cross = Z_sp @ X_train.T
    del Z_sp, X_train
    yhat = y_bar[None, :] + cross @ M
    del cross, M
    print("[4] yhat %s in %.1fs" % (yhat.shape, time.time() - t0))

    k = math.ceil(0.9 * (len(cal_ids) + 1))
    cal_rows = np.array([c - 1 for c in cal_ids], dtype=np.intp)
    Y_true_cal = np.array([[truth_map[(c, g)] for g in held] for c in cal_ids], dtype=np.float64)
    resid = np.abs(Y_true_cal - yhat[cal_rows, :])
    q = np.sort(resid, axis=0)[k - 1, :]
    print(
        "[5] k=%d of n=%d | mean|resid|=%.4f | q min/med/max=%.4f/%.4f/%.4f"
        % (k, len(cal_ids), resid.mean(), q.min(), np.median(q), q.max())
    )

    lines = ["cell_id,gene,yhat,q,lo,hi"]
    for i in range(yhat.shape[0]):
        for j, g in enumerate(held):
            yh = float(yhat[i, j])
            qq = float(q[j])
            lines.append("%d,%s,%r,%r,%r,%r" % (i + 1, g, yh, qq, yh - qq, yh + qq))
    blob = ("\n".join(lines) + "\n").encode("utf-8")
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    with open(args.out, "wb") as fh:
        fh.write(blob)

    nrows = len(lines) - 1
    print("[6] wrote %s rows=%d bytes=%d" % (args.out, nrows, len(blob)))
    print("[6] sha256", hashlib.sha256(blob).hexdigest())
    assert nrows == yhat.shape[0] * len(held) == 645 * 40, nrows
    assert np.isfinite(yhat).all() and np.isfinite(q).all()
    print("[7] extraction dir:", tmp_root)


if __name__ == "__main__":
    main()
