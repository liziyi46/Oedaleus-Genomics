"""python plots/gf_map.py archive [projection_dir]"""
from pathlib import Path
import sys

import cartopy.crs as ccrs
import cartopy.feature as cf
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
import numpy as np
import pandas as pd

archive = Path(sys.argv[1])
colors = (archive / "shared_GF_palette_256.txt").read_text().split()
vmax = float((archive / "shared_GF_color_max.txt").read_text())
if len(colors) != 256 or not np.isfinite(vmax) or vmax <= 0:
    raise ValueError("Check the original shared GF colour scale")
cmap = LinearSegmentedColormap.from_list("GF", colors)
norm = Normalize(0, vmax)
gcms = ["GFDL-ESM4", "IPSL-CM6A-LR", "MPI-ESM1-2-HR", "MRI-ESM2-0", "UKESM1-0-LL"]


def grid(ssp):
    table = pd.read_csv(archive / f"GF4_{ssp}_2041-2070_5GCM_means.csv")
    z = table.pivot(index="lat", columns="lon", values="offset").sort_index().sort_index(axis=1)
    if z.shape != (54, 140) or not np.isfinite(z.to_numpy()).all():
        raise ValueError(f"Expected 7,560 complete GF4 cells for {ssp}")
    if z.min().min() < 0 or z.max().max() > vmax + 1e-10:
        raise ValueError(f"Offset outside the shared scale for {ssp}")
    if len(sys.argv) == 3:
        import rasterio
        layers = []
        for gcm in gcms:
            path = Path(sys.argv[2]) / f"GF4_{gcm}_{ssp}_2041-2070_local_raw.tif"
            with rasterio.open(path) as src:
                if src.shape != z.shape or not np.allclose(src.bounds, (70, 33, 140, 60)):
                    raise ValueError(f"Unexpected grid in {path}")
                layers.append(src.read(1, masked=True).astype(float).filled(np.nan)[::-1])
        # Use regenerated values only if they agree with the archived five-model means.
        mean = np.mean(layers, axis=0)
        np.testing.assert_allclose(mean, z.to_numpy(), rtol=1e-6, atol=1e-9)
        z.iloc[:, :] = mean
    return z


plt.rcParams.update({"font.family": "Arial", "font.size": 7.5, "axes.titlesize": 8,
                     "axes.linewidth": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none"})
proj = ccrs.PlateCarree()
fig, axes = plt.subplots(1, 2, figsize=(204/25.4, 56/25.4), subplot_kw={"projection": proj})
fig.subplots_adjust(left=0.02, right=0.87, bottom=0.06, top=0.88, wspace=0.08)
for ax, ssp, title in zip(axes, ["ssp126", "ssp370"], ["SSP1-2.6", "SSP3-7.0"]):
    z = grid(ssp)
    np.testing.assert_allclose(z.columns, np.arange(70.25, 140, 0.5))
    np.testing.assert_allclose(z.index, np.arange(33.25, 60, 0.5))
    image = ax.pcolormesh(z.columns, z.index, z.to_numpy(), transform=proj,
                          cmap=cmap, norm=norm, shading="auto", rasterized=True)
    ax.set_extent([70, 140, 33, 60], crs=proj)
    ax.add_feature(cf.BORDERS.with_scale("110m"), edgecolor=".25", linewidth=0.45)
    ax.coastlines("110m", linewidth=0.4)
    ax.set_title(f"{title} | 2041–2070")
cax = fig.add_axes([0.90, 0.22, 0.014, 0.52])
fig.colorbar(image, cax=cax, orientation="vertical", label="Genomic offset")
for ext in ("pdf", "svg", "png"):
    fig.savefig(f"Fig6gh_GF4.{ext}", dpi=600, facecolor="white")
plt.close(fig)
