#!/usr/bin/env python3
"""Check archived inputs and the Table 3 reader without running simulations; optionally check a figure render."""
import argparse
import csv
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory

from summarize_table3 import DESIGN, main as summarize

ROOT = Path(__file__).resolve().parent
TABLE3 = ROOT / "artifacts/table3"
SEED_COLUMNS = ("scenario", "d", "n", "beta", "rep", "seed_data", "seed_bootstrap")


def read(path, delimiter=","):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def check_artifacts():
    for row in read(ROOT / "artifacts/manifest.tsv", "\t"):
        path = ROOT.parent / row["artifact"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == row["sha256"], path


def check_table3(output):
    manifest = read(TABLE3 / "fast_seed_manifest.csv")

    def rows_key(rows):
        return sorted(tuple(row[name] for name in SEED_COLUMNS) for row in rows)

    expected_keys = {(scenario, str(d), str(rep))
                     for scenario, d in DESIGN for rep in range(1, 1001)}
    assert len(manifest) == len(expected_keys)
    assert {(r["scenario"], r["d"], r["rep"]) for r in manifest} == expected_keys
    for method, archive in (("fast", "table3_fast_rates.csv"), ("slow", "table3_slow_summary.csv")):
        source = TABLE3 / f"{method}_batches"
        batches = [row for path in source.glob("S*_d*_rep*.csv") for row in read(path)
                   if row["status"] == "ok"]
        assert rows_key(manifest) == rows_key(batches), method

        result = output / f"{method}.csv"
        summarize(method, source, result)
        actual = read(result)
        expected = read(ROOT / "artifacts/tables" / archive)
        assert len(actual) == len(expected) == len(DESIGN)
        for live, saved in zip(actual, expected):
            assert live["scenario"] == saved["scenario"]
            for field in live.keys() - {"scenario", "source"}:
                assert float(live[field]) == float(saved[field]), (method, live["scenario"], field)

    bad = output / "S1_d2_rep0001_0001.csv"
    row = batches[0]
    for field, invalid, message in (("n", "101", "Unexpected Table 3 design"),
                                    ("scenario", "S9", "Unexpected Table 3 design"),
                                    ("ks_reject", "NA", "Invalid rejection flag")):
        with bad.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=row)
            writer.writeheader()
            writer.writerow({**row, field: invalid})
        try:
            summarize("slow", output, output / "invalid.csv")
        except ValueError as error:
            assert message in str(error), error
        else:
            raise AssertionError(f"Accepted invalid {field}")


def check_figures(output):
    for path in (ROOT / "artifacts/s1").glob("*.png"):
        assert (output / "s1" / path.name).read_bytes() == path.read_bytes(), path
    for group, pattern, count in (("vmf", "*.png", 12), ("sunspots", "*_hdr_bands.pdf", 5),
                                  ("wind", "*_r_density.pdf", 4), ("simplex", "*_contours.pdf", 5)):
        paths = list((output / group).glob(pattern))
        assert len(paths) == count and all(path.stat().st_size for path in paths), group
    for family, expected in (("simple", [5, 1, 0.85]), ("composite", [4.5, 1, 1])):
        rows = read(output / "vmf" / f"bandwidth_adjustments_{family}.csv")
        assert [int(r["n"]) for r in rows] == [50, 100, 500]
        assert [float(r["bandwidth_adjust"]) for r in rows] == expected


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figures", type=Path, help="check the outputs of rebuild_figures.sh")
    args = parser.parse_args()
    check_artifacts()
    if args.figures is not None:
        check_figures(args.figures)
        print("Figure outputs and both vMF bandwidth manifests passed.")
    with TemporaryDirectory() as tmp:
        check_table3(Path(tmp))
    print("Archived hashes, paired seeds and Table 3 checks passed.")
