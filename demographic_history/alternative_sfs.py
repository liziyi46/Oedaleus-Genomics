"""Separate easySFS projection check. Does not generate the four fitted blueprints."""
import csv
import gzip
from pathlib import Path
import subprocess
import sys

vcf = "data/CNMN87.nomask.02_mind50_geno20_nomaf.vcf.gz"
with gzip.open(vcf, "rt") as f:
    ids = next(s for s in f if s.startswith("#CHROM")).rstrip().split("\t")[9:]
country = {}
with open("data/location.region9.csv", encoding="utf-8-sig") as f:
    for row in csv.DictReader(f):
        key = row["sample"].strip()
        if key in country:
            raise ValueError(f"Duplicate sample {key}")
        country[key] = row["country"].strip()
groups = [country[i] for i in ids]
if len(set(ids)) != 86 or groups.count("China") != 62 or groups.count("Mongolia") != 24:
    raise ValueError("Check the 86-sample country assignments")
if any(country[i] != "China" for i in ["E1", "E2", "E3"]):
    raise ValueError("Check the corrected country assignments")

pops = Path("country.pops.txt")
pops.write_text("".join(f"{s}\t{country[s]}\n" for s in ids))
cmd = [sys.executable, sys.argv[1], "-i", vcf, "-p", str(pops), "--ploidy", "2", "-a", "-y"]
subprocess.run(cmd + ["--preview"], check=True)
subprocess.run(cmd + ["--order", "Mongolia,China", "--proj", "42,84", "--dtype", "int",
                      "--prefix", "CNMN86", "-o", "CNMN_country_proj42_84"], check=True)
