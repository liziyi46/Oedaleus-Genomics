import csv
import gzip
import sys
from pathlib import Path

panel, fam, metadata = sys.argv[1:]
out = Path(panel)
if panel == "eurasia":
    groups = "Portugal Spain France Switzerland Italy Greece Turkey Mongolia China Algeria Croatia".split()
    n = 173
else:
    groups = ("MN_West MN_Central MN_South MN_East CN_West CN_CentralWest "
              "CN_Central CN_North CN_Northeast CN_East").split()
    n = 86

with open(metadata, encoding="utf-8-sig", newline="") as f:
    reader = csv.DictReader(f)
    cols = {c.lower(): c for c in reader.fieldnames}
    key = "country" if panel == "eurasia" else next(c for c in ("region10", "location", "lab") if c in cols)
    sample_col = next(cols[c] for c in ("sample", "iid", "sample_id", "id") if c in cols)
    mapping = {}
    for row in reader:
        sample, group = row[sample_col].strip(), row[cols[key]].strip()
        if sample in mapping and mapping[sample] != group:
            raise ValueError(f"Conflicting groups for {sample}")
        mapping[sample] = group

ids = [line.split()[1] for line in Path(fam).read_text().splitlines() if line.strip()]
with (out / "input.vcf").open() as vcf, gzip.open(out / "counts.gz", "wt") as dest:
    samples = next(line for line in vcf if line.startswith("#CHROM")).rstrip().split("\t")[9:]
    if len(ids) != n or len(set(ids)) != n or sorted(samples) != sorted(ids):
        raise ValueError("Check FAM and VCF sample IDs")
    if {mapping[s] for s in samples} != set(groups):
        raise ValueError("Check population labels")
    indices = [[i for i, s in enumerate(samples) if mapping[s] == g] for g in groups]
    print(*groups, file=dest)
    total = used = 0
    for line in vcf:
        total += 1
        fields = line.rstrip().split("\t")
        fmt = fields[8].split(":")
        if "," in fields[4] or "GT" not in fmt:
            continue
        k = fmt.index("GT")
        calls = [s.split(":") for s in fields[9:]]
        gt = [c[k].replace("|", "/").split("/") if k < len(c) else [] for c in calls]
        counts = []
        for group in indices:
            alleles = [a for i in group for a in gt[i]]
            ref, alt = alleles.count("0"), alleles.count("1")
            if ref + alt == 0:
                break
            counts.append(f"{ref},{alt}")
        else:
            print(*counts, file=dest)
            used += 1
if used < 100:
    raise ValueError("Too few SNPs retained for TreeMix")
(out / "input.tsv").write_text(f"n\tgroups\tvcf_sites\tretained_sites\n{n}\t{len(groups)}\t{total}\t{used}\n")
