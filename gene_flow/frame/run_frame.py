"""FRAME for China and Mongolia, following NovembreLab/frame Example.ipynb (1c8efe3d)."""

import pickle
from importlib import resources

import numpy as np
import pandas as pd
from frame import Digraphstats, SpatialDiGraph
from frame.cross_validation import run_cv
from frame.utils import prepare_graph_inputs
from pandas_plink import read_plink
from sklearn.impute import SimpleImputer

prefix = "data/CNMN87.nomask.04_mind50_geno20_maf01_ldpruned"
_, fam, bed = read_plink(prefix, verbose=False)
ids = fam["iid"].astype(str)
sites = pd.read_csv("data/location.cleaned.all.csv", dtype={"sample": str})
sites["sample"] = sites["sample"].str.strip()
sites = sites.set_index("sample", verify_integrity=True).loc[ids]
coord = sites[["lon", "lat"]].to_numpy(float).round(10)
if not ids.is_unique or not np.isfinite(coord).all():
    raise ValueError("Duplicate sample or invalid coordinates")
if not np.allclose(sites.loc["N_35", ["lon", "lat"]].to_numpy(float),
                   [111.235355, 39.861549], atol=1e-6, rtol=0):
    raise ValueError("Use the corrected sampling coordinates for N_35")

genotypes = SimpleImputer(strategy="mean").fit_transform(np.asarray(bed).T)
if genotypes.shape != (86, 48838) or bed.shape != (48838, 86):
    raise ValueError("Check the China–Mongolia LD-pruned panel")
grid_file = resources.files("frame") / "data" / "grid_220.shp"
_, edges, grid, _ = prepare_graph_inputs(coord=coord, ggrid=str(grid_file),
                                         buffer=0, outer=None)
graph = SpatialDiGraph(genotypes, coord, grid, edges)

lambdas = np.geomspace(1e-3, 1e3, 20)[::-1]
errors, _ = run_cv(graph, lamb_m_grid=lambdas, lamb_m_warmup=1e3,
                   n_folds=10, factr=1e10, random_state=100, outer_verbose=False)
if not np.isfinite(errors).all():
    raise ValueError("Non-finite FRAME cross-validation error")
selected = float(f"{lambdas[np.argmin(errors)]:.3g}")
graph.fit(lamb_m=1e3, factr=1e10, verbose=False)
graph.fit(lamb_m=selected, factr=1e7, verbose=False,
          logm_init=np.log(graph.m), logc_init=np.log(graph.c),
          trans_alpha_init=-np.log(1 / graph.alpha - 1))

stats = Digraphstats(graph)
r2 = np.corrcoef(stats.D_data, stats.D_fit_data)[0, 1] ** 2
pd.DataFrame({"lambda_m": lambdas, "cv_error": errors}).to_csv(
    "FRAME_CV.tsv", sep="\t", index=False)
pd.DataFrame([{"lambda_m": selected, "R2": r2}]).to_csv(
    "FRAME_fit.tsv", sep="\t", index=False)
with open("FRAME86.pkl", "wb") as handle:
    pickle.dump(graph, handle, protocol=pickle.HIGHEST_PROTOCOL)
