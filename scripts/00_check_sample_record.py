"""Optional data validity check: one official GEO sample record against the series matrix.

Usage:  python scripts/00_check_sample_record.py [series_matrix.txt.gz] [GSM_sample_record.txt]
"""
import csv
import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]  # repository root
matrix = sys.argv[1] if len(sys.argv) > 1 else HERE / "data" / "GSE33000_series_matrix.txt.gz"
record = sys.argv[2] if len(sys.argv) > 2 else HERE / "data" / "GSM1423826_sample_record.txt"


def table(path, opener, begin, end):
    with opener(path, "rt", encoding="utf-8") as file:
        for line in file:
            if line.startswith(begin):
                break
        rows = csv.reader(file, delimiter="\t")
        header = next(rows)
        for row in rows:
            if row[0].startswith(end):
                return
            yield dict(zip(header, row))


with open(record, encoding="utf-8") as file:
    accession = next(l.split("=")[1].strip() for l in file if l.startswith("^SAMPLE"))
official = {r["ID_REF"]: r["VALUE"] for r in table(record, open, "!sample_table_begin", "!sample_table_end")}
ours = {r["ID_REF"]: r[accession] for r in
        table(matrix, gzip.open, "!series_matrix_table_begin", "!series_matrix_table_end")}


def same(a, b):
    try:
        return abs(float(a) - float(b)) < 1e-9
    except ValueError:
        return a.strip() in ("", "null", "NA", "NaN") and b.strip() in ("", "null", "NA", "NaN")


assert official.keys() == ours.keys(), "probe lists differ"
mismatched = [probe for probe in ours if not same(official[probe], ours[probe])]
print(accession, "probes compared:", len(ours), "mismatched:", len(mismatched))
assert not mismatched
