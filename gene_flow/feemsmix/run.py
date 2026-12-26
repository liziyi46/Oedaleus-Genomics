from importlib import resources
import sys

import numpy as np
import pandas as pd
from feems import SpatialGraph
from feems.cross_validation import run_cv_joint
from feems.utils import prepare_graph_inputs
from pandas_plink import read_plink
from sklearn.impute import SimpleImputer

prefix = "data/admixture_173_ldpruned"
_, fam, bed = read_plink(prefix, verbose=False)
sites = pd.read_csv("data/location.cleaned.all.csv", dtype={"sample": str})
sites["sample"] = sites["sample"].str.strip()
sites = sites.set_index("sample", verify_integrity=True)

ids = fam["iid"].astype(str)
if not ids.is_unique:
    raise ValueError("Duplicate sample IDs in FAM")
coordinates = sites.loc[ids, ["Longitude", "Latitude"]].to_numpy(dtype=float)
if not np.isfinite(coordinates).all():
    raise ValueError("Missing or invalid sampling coordinates")

genotype = SimpleImputer(strategy="mean").fit_transform(np.asarray(bed).T)

grid_path = resources.files("feems") / "data" / "grid_250.shp"
if not grid_path.is_file():
    raise FileNotFoundError(str(grid_path))

outer, edges, grid, _ = prepare_graph_inputs(
    coord=coordinates, ggrid=str(grid_path),
    translated=False, buffer=1, outer=None
)
sp_graph = SpatialGraph(genotype, coordinates, grid, edges, scale_snps=True)

lamb_grid = np.geomspace(0.01, 100, 10)[::-1]
lamb_q_grid = np.geomspace(0.01, 100, 5)[::-1]

errors = run_cv_joint(sp_graph, lamb_grid, lamb_q_grid, n_folds=5, factr=1e10)
if errors.shape != (5, len(lamb_q_grid), len(lamb_grid)):
    raise ValueError("Unexpected FEEMS CV dimensions")

mean_cv = np.nanmean(errors, axis=0)
if not np.isfinite(mean_cv).any():
    raise ValueError("No valid CV errors")
i, j = np.unravel_index(np.nanargmin(mean_cv), mean_cv.shape)
selected_lamb = float(lamb_grid[j])
selected_lamb_q = float(lamb_q_grid[i])

pd.DataFrame({
    "parameter": ["lambda", "lambda_q", "n_folds", "minimum_CV_error"],
    "value": [selected_lamb, selected_lamb_q, 5, mean_cv[i, j]]
}).to_csv("selected_CV_parameters.tsv", sep="\t", index=False)

sp_graph.fit(
    lamb=selected_lamb,
    lamb_q=selected_lamb_q,
    optimize_q="n-dim"
)

outliers_df = sp_graph.extract_outliers(fraction_of_pairs=0.01)
if outliers_df is None or outliers_df.empty:
    raise RuntimeError("No candidate deme pairs found")

results = sp_graph.sequential_fit(
    outliers_df, selected_lamb, selected_lamb_q,
    nedges=4, nedges_to_same_deme=2, top=10,
    search_area="all", fraction_of_pairs=0.05
)
if set(results) != set(range(5)):
    raise RuntimeError("Expected the baseline and four fitted edges")

rows = []
for k in range(1, 5):
    joint = results[k]["joint_surface_df"]
    best = joint.iloc[joint["log-lik"].argmax()]
    source, dest = best["(source, dest.)"]
    rows.append([k, source, dest, *grid[source], *grid[dest],
                 best["admix. prop."], best["log-lik"]])

pd.DataFrame(rows, columns=[
    "step", "source", "destination", "source_lon", "source_lat",
    "destination_lon", "destination_lat", "source_fraction_at_step", "log_likelihood"
]).to_csv("FEEMSmix_edges.tsv", sep="\t", index=False)

if "--plot" in sys.argv:
    from plot_feemsmix import draw
    draw(sp_graph, results)
