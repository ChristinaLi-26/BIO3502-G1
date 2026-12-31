"""Step 1. Build sample-level data and the two expression scores from the GEO files.

Usage:  python scripts/01_prepare_data.py [series_matrix.txt.gz] [GPL4372_annotation.tsv]
Python 3, standard library only.
"""
import csv
import gzip
import json
import math
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean, median, stdev

HERE = Path(__file__).resolve().parents[1]  # repository root
OUT = HERE / "output"
GENE_SETS = {
    "neuroimmune_score": "GOBP_NEUROINFLAMMATORY_RESPONSE",
    "synaptic_score": "GOBP_CHEMICAL_SYNAPTIC_TRANSMISSION_POSTSYNAPTIC",
}
DISEASE = {"alzheimersdisease": "AD", "huntingtonsdisease": "HD", "nondemented": "Control"}


def read_series_matrix(path):
    """Return sample metadata, {probe: values} and the sample characteristic names."""
    header, characteristics, probes = {}, defaultdict(dict), {}
    with gzip.open(path, "rt", encoding="utf-8") as file:
        rows = csv.reader(file, delimiter="\t")
        for row in rows:
            if not row:
                continue
            if row[0] == "!series_matrix_table_begin":
                break
            if row[0] == "!Sample_geo_accession":
                header["ids"] = row[1:]
            elif row[0].startswith("!Sample_characteristics_ch"):
                for i, cell in enumerate(row[1:]):
                    if ":" in cell:
                        key, value = cell.split(":", 1)
                        characteristics[key.strip().lower()][i] = value.strip()
        ids = next(rows)[1:]
        assert ids == header["ids"], "sample order differs between metadata and expression"
        for row in rows:
            if row[0] == "!series_matrix_table_end":
                break
            assert row[0] not in probes, "duplicated probe"
            probes[row[0]] = [float(x) if x.strip() not in ("", "NA", "null", "NaN") else math.nan
                              for x in row[1:]]

    samples = []
    for i, sample_id in enumerate(ids):
        status = re.sub(r"[^a-z]", "", characteristics["disease status"][i].lower())
        samples.append({
            "sample_id": sample_id,
            "disease": DISEASE[status],
            "age": int(characteristics["age"][i].split()[0]),
            "sex": characteristics["gender"][i].lower(),
        })
    assert len({s["sample_id"] for s in samples}) == len(samples), "duplicated sample"
    return samples, probes, sorted(characteristics)


def probe_to_gene(path):
    """Keep only probes annotated with exactly one Entrez Gene ID."""
    mapping = {}
    with open(path, encoding="utf-8-sig", newline="") as file:
        for row in csv.DictReader(file, delimiter="\t"):
            ids = set(filter(None, re.split(r"[\s,;|/]+", row["EntrezGeneID"].strip())))
            if len(ids) == 1 and re.fullmatch(r"[1-9][0-9]*", next(iter(ids))):
                mapping[row["ID"].strip()] = ids.pop()
    return mapping


def gene_matrix(probes, mapping):
    """Median of the available probes for each gene and specimen (NaN if none)."""
    grouped = defaultdict(list)
    for probe, values in probes.items():
        if probe in mapping:
            grouped[mapping[probe]].append(values)
    genes = {}
    for gene, rows in grouped.items():
        out = []
        for column in zip(*rows):
            seen = [x for x in column if math.isfinite(x)]
            out.append(median(seen) if seen else math.nan)
        genes[gene] = out
    return genes, sum(len(v) for v in grouped.values())


def scores(genes, n):
    """Mean of gene-wise z-scores over genes observed in every specimen with SD > 0."""
    result, coverage = {}, {}
    with open(HERE / "data" / "gene_sets.gmt", encoding="utf-8") as file:
        members = {row[0]: set(filter(None, row[2:])) for row in csv.reader(file, delimiter="\t")}
    for score, name in GENE_SETS.items():
        matched = sorted(members[name] & genes.keys(), key=int)
        total = [0.0] * n
        used = 0
        for gene in matched:
            values = genes[gene]
            if not all(map(math.isfinite, values)):
                continue
            center, sd = mean(values), stdev(values)
            if sd == 0:
                continue
            total = [t + (x - center) / sd for t, x in zip(total, values)]
            used += 1
        result[score] = [t / used for t in total]
        coverage[score] = {"listed": len(members[name]), "matched": len(matched), "used": used}
    return result, coverage


def main():
    matrix = Path(sys.argv[1] if len(sys.argv) > 1 else HERE / "data" / "GSE33000_series_matrix.txt.gz")
    annotation = Path(sys.argv[2] if len(sys.argv) > 2 else HERE / "data" / "GPL4372_annotation.tsv")
    OUT.mkdir(exist_ok=True)

    samples, probes, fields = read_series_matrix(matrix)
    genes, mapped = gene_matrix(probes, probe_to_gene(annotation))
    score_values, coverage = scores(genes, len(samples))

    with open(OUT / "sample_data.csv", "w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=[*samples[0], *GENE_SETS])
        writer.writeheader()
        for i, sample in enumerate(samples):
            writer.writerow({**sample, **{k: repr(v[i]) for k, v in score_values.items()}})

    with open(OUT / "gene_expression.csv", "w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["EntrezGeneID", *(s["sample_id"] for s in samples)])
        for gene in sorted(genes, key=int):
            writer.writerow([gene, *("" if math.isnan(x) else repr(x) for x in genes[gene])])

    missing = [[math.isnan(x) for x in row] for row in genes.values()]
    summary = {
        "samples": len(samples),
        "groups": dict(Counter(s["disease"] for s in samples)),
        "probes": len(probes),
        "probes_mapped_to_one_gene": mapped,
        "genes": len(genes),
        "missing_cells": sum(map(sum, missing)),
        "genes_with_missing": sum(any(row) for row in missing),
        "samples_with_missing": sum(any(column) for column in zip(*missing)),
        "coverage": coverage,
        "sample_characteristic_fields": fields,
    }
    (OUT / "data_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
