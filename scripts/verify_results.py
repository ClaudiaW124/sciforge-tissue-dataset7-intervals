"""Verify the published case tables and local document links (stdlib only)."""
from __future__ import annotations

import csv
import hashlib
import re
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "outputs" / "tables"
EXPECTED_INTERVALS_SHA256 = "540528103694fd232600bda69e47aa84972780e87e039130aa7df38f6be1b3c7"
EXPECTED_DEG_A = ["AFF2", "AMBRA1", "AGPAT4", "ACAP1"]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    split = list(csv.DictReader((TABLES / "01_split_ids.csv").open(newline="", encoding="utf-8-sig")))
    assert len(split) == 645, len(split)
    n_cal = sum(1 for r in split if r["split"] == "calibration")
    n_val = sum(1 for r in split if r["split"] == "validation")
    assert (n_cal, n_val) == (322, 323), (n_cal, n_val)
    print("01_split_ids.csv: 645 rows (322 calibration / 323 validation)")

    intervals = TABLES / "02_intervals.csv"
    digest = sha256(intervals)
    assert digest == EXPECTED_INTERVALS_SHA256, digest
    with intervals.open(newline="", encoding="utf-8-sig") as fh:
        header = fh.readline().strip()
        rows = list(csv.DictReader([header] + fh.readlines()))
    assert header == "cell_id,gene,yhat,q,lo,hi", header
    assert len(rows) == 25800, len(rows)
    print(f"02_intervals.csv: 25800 rows; sha256={digest}")

    coverage = list(csv.DictReader((TABLES / "03_coverage.csv").open(newline="", encoding="utf-8-sig")))
    overall = next(r for r in coverage if r["level"] == "overall")
    assert int(overall["n_pairs"]) == 12920
    assert int(overall["n_covered"]) == 11686
    gene_rows = [r for r in coverage if r["level"] == "gene"]
    assert len(gene_rows) == 40, len(gene_rows)
    rates = [float(r["coverage"]) for r in gene_rows]
    assert min(rates) >= 0.80
    print(
        "03_coverage.csv: overall 11686/12920={:.6f}; per-gene [{:.4f}, {:.4f}]".format(
            float(overall["coverage"]), min(rates), max(rates)
        )
    )

    held = (TABLES / "held_out_genes.txt").read_text(encoding="utf-8").splitlines()
    assert held == sorted(r["gene"] for r in gene_rows)
    print("held_out_genes.txt: 40 genes match coverage table")

    deg_a = list(csv.DictReader((TABLES / "03_deg_listA.csv").open(newline="", encoding="utf-8-sig")))
    assert [r["gene"] for r in deg_a] == EXPECTED_DEG_A
    assert all(r["significant"].upper() == "TRUE" for r in deg_a)
    print("03_deg_listA.csv:", ", ".join(EXPECTED_DEG_A))

    deg_b = list(csv.DictReader((TABLES / "03_deg_listB.csv").open(newline="", encoding="utf-8-sig")))
    assert [r["gene"] for r in deg_b] == EXPECTED_DEG_A
    print("03_deg_listB.csv: same four significant genes after width filter")

    for path in (ROOT / "outputs" / "figures").glob("*.svg"):
        ET.parse(path)
        print(f"SVG OK: {path.name}")

    for path in ROOT.rglob("*.md"):
        for link in re.findall(r"\]\(([^)]+)\)", path.read_text(encoding="utf-8")):
            if link.startswith(("https://", "http://", "#")):
                continue
            target = (path.parent / link.split("#", 1)[0]).resolve()
            assert target.exists(), (path, link)

    print("PASS: splits, intervals hash, coverage, DEG, SVG XML and local document links")


if __name__ == "__main__":
    main()
