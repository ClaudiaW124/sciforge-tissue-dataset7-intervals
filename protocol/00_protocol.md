# Case protocol: TISSUE / Zenodo Dataset 7 split-conformal intervals

This file restates the frozen analysis contract used in the SciForge three-role run.
It is a public summary of the sealed protocol fields; original SciForge account labels and local paths are omitted.

## Data

- Public input: Zenodo record **10.5281/zenodo.8259942**, archive `DataUploadFinal.tar.gz`, folder `DataUploadFinal/Dataset7/`.
- Spatial cohort after project filtering: **645** cells with coordinates (`Spatial_count.txt`, `Locations.txt`).
- Separate scRNA-seq reference matrix in the same folder (`scRNA_count.txt`) for training (not one-to-one paired profiles of the 645 spatial cells).

## Split and held-out genes

- Random seed: **20261114**.
- Spatial partition: **322** calibration / **323** validation cells (`outputs/tables/01_split_ids.csv`).
- Held-out targets: **40** alphabetically selected genes from the spatial ∩ scRNA intersection (see `outputs/tables/held_out_genes.txt`).
- Calibration / validation expression truth remained with the project owner during prediction and was **not** mounted into the interval workspace.

## Model and intervals

- Predictor set:
  \[
  \mathcal{F}
  = (\text{spatial} \cap \text{scRNA genes})
    \setminus
    (\text{all 40 held-out genes}).
  \]
  Approximately **8,302** features. No held-out gene may appear as a predictor.
- Per held-out gene: Ridge regression, \(\alpha = 1\), intercept, standardized features; fit on an **80%** scRNA subsample (same seed).
- Split-conformal intervals at nominal **90%** coverage with calibration quantile index \(k = \lceil 0.9\cdot(322+1)\rceil = 291\).
- Delivery schema for `02_intervals.csv`: `cell_id,gene,yhat,q,lo,hi` (**25,800** rows = 645 × 40).
- Adopted Round-2 artifact SHA-256:
  `540528103694fd232600bda69e47aa84972780e87e039130aa7df38f6be1b3c7`

## Validation (after owner adoption)

- Coverage on held-out validation pairs: `03_coverage.csv` (overall **11,686 / 12,920 ≈ 90.45%**).
- Review floor: every gene ≥ **80%** coverage.
- Spatial contrast: split validation cells at median \(x\) (161 left vs 162 right); two-sided Wilcoxon / Mann–Whitney on \(\hat{y}\); BH FDR.
- List A = all 40 genes; List B drops genes with interval width \(2q > 2\times\mathrm{median}(2q)\).

## Collaboration rules used in the run

1. Tasks declare inputs, deliverables, and acceptance criteria.
2. Deliveries are sealed; revision uses a new sealed revision (no in-place overwrite of prior bytes).
3. Held-out truth unlocks only after the interval delivery is adopted.
