"""python subset.py prepared gf"""
import csv
import gzip
import hashlib
import heapq
import math
import sys
from pathlib import Path

prep, out = map(Path, sys.argv[1:])
with (prep / "environment_2021_sites.csv").open() as f:
    sites = [r["site_id"] for r in csv.DictReader(f)]
if len(set(sites)) != len(sites):
    raise ValueError("Duplicate site IDs")


def eligible():
    with gzip.open(prep / "matrix_2021_site_median.tsv.gz", "rt") as m, \
         gzip.open(prep / "variant_missingness_summary.tsv.gz", "rt") as q:
        rows = csv.reader(m, delimiter="\t")
        if next(rows) != ["variant_id", *sites]:
            raise ValueError("Check site order")
        qc = (r for r in csv.DictReader(q, delimiter="\t") if r["kept_2021"] == "1")
        for row, info in zip(rows, qc, strict=True):
            snp = row[0]
            if snp != info["variant_id"] or len(row) != len(sites) + 1:
                raise ValueError(f"QC mismatch at {snp}")
            miss = float(info["site_missing_fraction"])
            calls = float(info["individual_called_fraction"])
            if miss > 0.20 or not math.isfinite(calls):
                continue
            af = list(map(float, row[1:]))
            if all(map(math.isfinite, af)) and max(af) > min(af):
                rank = hashlib.blake2b(snp.encode(), digest_size=8).digest()
                yield rank, snp, calls, miss, af


chosen = heapq.nsmallest(300, eligible())
if len(chosen) < 10:
    raise ValueError("Too few variable SNPs for gradientForest")
names = [f"SNP_{i+1:05d}" for i in range(len(chosen))]
with (out / "GF_SNP_site_frequency.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["site_id", *names])
    for i, site in enumerate(sites):
        writer.writerow([site, *(r[4][i] for r in chosen)])
with (out / "GF_SNP_observation_audit.csv").open("w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["gf_column", "variant_id", "individual_called_fraction", "site_missing_fraction"])
    for name, row in zip(names, chosen):
        writer.writerow([name, *row[1:4]])
