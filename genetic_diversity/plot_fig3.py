"""Figure 3, adapted from draw_fig3.py and the population ordering in batch6.py."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from scipy.stats import gaussian_kde

font_manager.findfont("Arial", fallback_to_default=False)
plt.rcParams.update({"font.family": "Arial", "font.size": 5.97, "axes.labelsize": 6.39,
                     "axes.titlesize": 6.39, "axes.titleweight": "bold", "xtick.labelsize": 5.46,
                     "axes.linewidth": 0.6, "pdf.fonttype": 42, "svg.fonttype": "none",
                     "mathtext.fontset": "custom", "mathtext.rm": "Arial",
                     "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"})
regions = ("MN_West MN_Central MN_South MN_East CN_West CN_CentralWest CN_Central "
           "CN_North CN_Northeast CN_East").split()
countries = "China Switzerland Mongolia Italy Portugal France Turkey Spain Greece Algeria Croatia".split()
region_codes = dict(zip(regions, "M-W M-C M-S M-E C-W C-CW C-C C-N C-NE C-E".split()))
country_codes = dict(zip(countries, "CHN CHE MNG ITA PRT FRA TUR ESP GRC DZA HRV".split()))
colors = dict(zip(regions + countries, (
    "#9DBFD8 #5A9BC6 #246DA7 #173B63 #E9C96B #E6AD48 #E6A100 #D87914 #B95705 #623B20 "
    "#E5A100 #B36DA4 #3277AB #168B77 #754495 #419AC5 #B62D3F #C14E83 #896522 #CB6258 #749731"
).split()))
colors.update(CNMN="#A97918", EU="#3277AB")
people = pd.read_csv("Schmid_individual_Hobs_173.tsv", sep="\t")
tests = pd.read_csv("two_group_Wilcoxon_FINAL.tsv", sep="\t")
pvalues = tests.loc[tests.metric == "Hobs_all"].set_index("comparison").p_raw
assert people["sample"].nunique() == len(people) == 173
assert people.Region.isin(regions).sum() == 86
assert people.Lineage.value_counts().to_dict() == {"CNMN": 90, "EU": 83}

def population(name, codes):
    summary = pd.read_csv(f"SCHMID_{name}_summary.tsv", sep="\t", index_col=0)
    fst = pd.read_csv(f"SCHMID_{name}_pairwise_FST.tsv", sep="\t", index_col=0)
    groups = [g for g in codes if g in summary.index]
    assert len(groups) == 8 and (summary.n >= 4).all()
    matrix = fst.loc[groups, groups].to_numpy()
    assert np.allclose(matrix, matrix.T, equal_nan=True)
    assert np.isfinite(matrix[np.triu_indices(8, 1)]).all()
    return summary.loc[groups], matrix, [codes[g] for g in groups]

panels = [population("CNMN_regions", region_codes), population("country", country_codes)]
cmap = LinearSegmentedColormap.from_list("red", ["#ffffff", "#fbbba9", "#f36b51", "#ce2028", "#79000f"])
norm = Normalize(0, max(0.235, *(np.nanmax(m) for _, m, _ in panels)))
fig = plt.figure(figsize=(179 / 25.4, 116 / 25.4))

def axes(x, y, width, height):
    ax = fig.add_axes([x / 264, y / 132, width / 264, height / 132])
    ax.tick_params(pad=1.4, length=2, width=0.55)
    ax.yaxis.set_major_locator(MaxNLocator(5))
    return ax

def hobs(ax, key, codes, title, compare=False):
    rng = np.random.default_rng(42)
    labels, values = [], []
    for i, (g, code) in enumerate(codes.items(), 1):
        v = people.loc[people[key] == g, "Hobs"].to_numpy()
        labels.append(f"{code}\n(n={len(v)})")
        values.extend(v)
        rgb = np.array(to_rgb(colors[g]))
        edge = rgb * (0.76 if rgb @ [0.2126, 0.7152, 0.0722] >= 0.43 else 0.93)
        face = rgb * 0.78 + 0.22
        if not compare and len(v) > 1 and np.ptp(v) > 0:
            kde = gaussian_kde(v)
            bw = np.sqrt(kde.covariance[0, 0])
            y = np.linspace(v.min() - 2 * bw, v.max() + 2 * bw, 160)
            w = kde(y)
            w *= 0.4 / w.max()
            w[[0, -1]] = 0
            ax.fill_betweenx(y, i - w, i + w, facecolor=face, edgecolor=edge, linewidth=0.7)
        if compare or len(v) > 1:
            line = dict(color=edge, linewidth=0.75)
            ax.boxplot([v], positions=[i], widths=0.5 if compare else 0.19, patch_artist=True,
                       showfliers=False, boxprops=dict(facecolor=face if compare else "none",
                       edgecolor=edge, linewidth=0.8), whiskerprops=line, capprops=line,
                       medianprops=dict(color=edge, linewidth=1))
        jitter = 0.085 if compare else 0.045
        ax.scatter(i + rng.uniform(-jitter, jitter, len(v)), v, s=9 if compare else 7,
                   color=colors[g], edgecolors=[(0.12, 0.12, 0.12, 0.55)], linewidths=0.35, zorder=4)
    ax.set_xticks(range(1, len(codes) + 1), labels)
    ax.set_xlim(0.45, len(codes) + 0.55)
    if not compare:
        ax.tick_params(axis="x", labelsize=5.1)
    ax.set_ylabel("Observed heterozygosity", labelpad=2)
    ax.set_title(title, pad=3)
    if compare:
        p = pvalues["_vs_".join(codes)]
        m, e = f"{p:.2e}".split("e")
        text = rf"$P$ = {m} × 10$^{{{int(e)}}}$" if p < 0.001 else f"$P$ = {p:.3g}"
        span = np.ptp(values)
        y = max(values) + 0.07 * span
        ax.plot([1, 1, 2, 2], [y - 0.025 * span, y, y, y - 0.025 * span], color="black", lw=0.7)
        ax.text(1.5, y + 0.025 * span, text, ha="center", va="bottom")
        ax.set_ylim(min(values) - 0.07 * span, max(values) + 0.24 * span)

def diversity(top, summary, fst, names):
    ax = axes(158, top - 17, 89, 17)
    other = ax.twinx()
    other.tick_params(labelsize=5.97, length=2, pad=1)
    x = np.arange(len(names))
    for a, key, shift, color, title, ticks in [(ax, "Hexp", -0.09, "#777777", r"$H_{exp}$", 4),
                                             (other, "Ar", 0.09, "black", "AR", 3)]:
        a.errorbar(x + shift, summary[key], yerr=summary[key + "_SE"], fmt="o", color=color,
                   markeredgecolor="#333333", markeredgewidth=0.4, ms=3, lw=0.65, capsize=1.6)
        a.set_ylabel(title, labelpad=1)
        a.yaxis.set_major_locator(MaxNLocator(ticks))
        a.spines["top"].set_visible(False)
    ax.set_xticks(x, names)
    ax.set_xlim(-0.5, len(names) - 0.5)
    grid = axes(158, top - 46, 89, 25)
    grid.set(xlim=(-0.5, len(names) - 0.5), ylim=(len(names) - 1, 0))
    grid.axis("off")
    for i, name in enumerate(names[:-1]):
        grid.text(0.35, i + 0.5, name, fontsize=5.46, ha="right", va="center")
        for j in range(i + 1, len(names)):
            value = fst[i, j]
            color = cmap(norm(max(0, value)))
            grid.add_patch(Rectangle((j - 0.5, i), 1, 1, facecolor=color, edgecolor="#999999", lw=0.45))
            dark = np.dot(color[:3], [0.2126, 0.7152, 0.0722]) < 0.53
            label = f"{value:.4f}" if abs(value) < 0.01 else f"{value:.3f}"
            grid.text(j, i + 0.5, label, ha="center", va="center", fontsize=5.46,
                      color="white" if dark else "#111111")

for row, top in enumerate((120, 59)):
    for letter, x in zip(("abc", "def")[row], (2, 109, 149)):
        fig.text(x / 264, (top + 8) / 132, letter, va="top", fontsize=7.67, fontweight="bold")
    left, middle = axes(14, top - 46, 90, 46), axes(117, top - 46, 27, 46)
    if row == 0:
        hobs(left, "Region", region_codes, "China–Mongolia regions")
        hobs(middle, "Country", {"China": "China", "Mongolia": "Mongolia"}, "China vs Mongolia", True)
    else:
        hobs(left, "Country", country_codes, "Eurasian countries")
        hobs(middle, "Lineage", {"CNMN": "CNMN", "EU": "EU"}, "CNMN vs EU", True)
    diversity(top, *panels[row])
scale = axes(251, 62, 2.5, 35)
bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=scale,
                   ticks=[0, 0.05, 0.10, 0.15, 0.20, norm.vmax])
bar.ax.tick_params(labelsize=5.97, length=2, pad=1)
bar.ax.set_title(r"$F_{ST}$", pad=4)
bar.solids.set_rasterized(False)
for ext in ("pdf", "svg", "png"):
    fig.savefig("Fig3." + ext, dpi=600)
plt.close(fig)
