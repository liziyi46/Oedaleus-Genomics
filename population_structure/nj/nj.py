from itertools import combinations

import pandas as pd
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor


def group_distance(d, labels, order=None):
    labels = labels.reindex(d.index)
    if labels.isna().any() or labels.eq("").any():
        raise ValueError("Missing group label")
    groups = labels.groupby(labels).groups
    names = sorted(groups) if order is None else order
    if set(names) != set(groups):
        raise ValueError("Check group names")
    out = pd.DataFrame(0.0, index=names, columns=names)
    for a, b in combinations(names, 2):
        block = d.loc[groups[a], groups[b]]
        out.loc[a, b] = out.loc[b, a] = block.to_numpy().ravel().mean()
    return out


def write_nj(d, path):
    lower = [d.iloc[i, :i+1].tolist() for i in range(len(d))]
    matrix = DistanceMatrix(d.index.tolist(), lower)
    tree = DistanceTreeConstructor().nj(matrix)
    tree.ladderize()
    Phylo.write(tree, path, "newick", format_branch_length="%.8g")


# Both group trees use the 3,477 Eurasian SNPs.
ids = pd.read_csv("A173_IBS.mdist.id", sep=r"\s+", header=None, dtype=str)[1]
dist = pd.read_csv("A173_IBS.mdist", sep=r"\s+", header=None)
dist.index = dist.columns = ids

meta = pd.read_csv("data/location.region10.csv", dtype=str)
meta["sample"] = meta["sample"].str.strip()
region = meta.set_index("sample", verify_integrity=True)["region10"].str.strip()
region = region.reindex(ids).dropna()
region = region[region != ""]
if region.empty or not ids.is_unique:
    raise ValueError("Check sample IDs")

cnmn = dist.loc[region.index, region.index]

samples = pd.read_csv("data/location.cleaned.all.csv", dtype=str)
samples["sample"] = samples["sample"].str.strip()
country = samples.set_index("sample", verify_integrity=True)["country"].str.strip()
expected = region.str.split("_").str[0].map({"CN": "China", "MN": "Mongolia"})
bad = region.index[country.reindex(region.index) != expected]
if len(bad):
    raise ValueError(f"Check country labels for {', '.join(bad)}")

order = ["MN_West", "MN_Central", "MN_South", "MN_East", "CN_West",
         "CN_CentralWest", "CN_Central", "CN_North", "CN_Northeast", "CN_East"]

country_D = group_distance(dist, country)
region_D = group_distance(cnmn, region, order)

# The China–Mongolia individual tree uses the independent 48,838-SNP panel.
iid = pd.read_csv("CNMN86_IBS.mdist.id", sep=r"\s+", header=None, dtype=str)[1]
if not iid.is_unique or set(iid) != set(region.index):
    raise ValueError("Check China–Mongolia sample IDs")

d86 = pd.read_csv("CNMN86_IBS.mdist", sep=r"\s+", header=None)
d86.index = d86.columns = iid

write_nj(country_D, "A173_country_NJ_cladogram_source.nwk")
write_nj(region_D, "CNMN_region10_group_NJ_FINAL.nwk")
write_nj(dist, "A173_individual.nwk")
write_nj(d86, "CNMN86_individual.nwk")
