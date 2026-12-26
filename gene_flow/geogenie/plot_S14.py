from pathlib import Path

import matplotlib.pyplot as plt
from PIL import Image

base = Path("FINAL_GeoGenIE")
a = base / "single_figures/Figure_B_Bootstrapped_Prediction_Error.png"
b = base / "figures/GeoGenIE_geographic_error_Eurasia.png"
plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "svg.fonttype": "none"})
fig = plt.figure(figsize=(179 / 25.4, 179 / 25.4), facecolor="white")
for image, label, bottom, top in [(a, "a", 0.54, 0.975), (b, "b", 0.045, 0.49)]:
    ax = fig.add_axes([0.055, bottom, 0.925, 0.435])
    with Image.open(image) as src:
        ax.imshow(src.convert("RGB"), interpolation="none")
    ax.axis("off")
    fig.text(0.022, top, label, weight="bold", fontsize=7.67, ha="left", va="top")
for ext in ["pdf", "png", "svg"]:
    fig.savefig(f"Figure_S14.{ext}", dpi=600 if ext == "png" else 300)
plt.close(fig)
