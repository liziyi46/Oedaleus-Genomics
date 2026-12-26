import matplotlib.pyplot as plt
import pandas as pd

x = pd.read_csv("scores264.tsv", sep="\t")
pct = pd.read_csv("variance264.tsv", sep="\t").set_index("PC").percent
if x.Source.value_counts().to_dict() != {"GBS": 77, "hyRAD": 187} or x.ID.nunique() != 264:
    raise ValueError("Expected 264 individual scores")
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42,
                     "svg.fonttype": "none", "axes.linewidth": 0.6})
fig, ax = plt.subplots(figsize=(4.6, 3.4))
for name, marker, color in [("GBS", "^", "#0072B2"), ("hyRAD", "o", "#D55E00")]:
    g = x[x.Source == name]
    ax.scatter(g.PC1, g.PC2, s=13, c=color, marker=marker, linewidths=0.25,
               edgecolors="black", alpha=0.78, label=f"{name} ({len(g)})")
ax.set(xlabel=f"PC1 ({pct[1]:.2f}%)", ylabel=f"PC2 ({pct[2]:.2f}%)")
ax.legend(frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1), ncol=2)
fig.tight_layout()
for ext in ["pdf", "svg", "png"]:
    fig.savefig("PCA264." + ext, dpi=600)
