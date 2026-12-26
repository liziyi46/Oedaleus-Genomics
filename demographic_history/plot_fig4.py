from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib import colors, ticker
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd

# a–c. The Europe and OD panels use the same fitted curve.
sources = {
    "China": "Oa_China_124C_no_singleton/two-epoch_fold",
    "Mongolia": "Oa_Mongolia_48M_multi_epoch_no_singleton/Oa_Mongolia_multi_epoch_no_singleton",
    "Europe": "Oa_Europe_166OD_no_singleton/Oedaleus_decorus_asiaticus_Europe_demographic_history",
    "OA": "Oa_CN_MN_180OA_no_singleton/two-epoch_fold",
}
columns = ["year", "Ne_2.5%", "Ne_12.5%", "Ne_median", "Ne_87.5%", "Ne_97.5%"]
curves = {}
for key, prefix in sources.items():
    z = pd.read_csv(prefix + ".final.summary", sep=r"\s+")[columns].apply(pd.to_numeric, errors="coerce")
    z = z[(np.isfinite(z) & (z > 0)).all(axis=1)].sort_values("year", kind="stable")
    if len(z) < 2 or (np.diff(z.iloc[:, 1:], axis=1) < 0).any():
        raise ValueError("Check Stairway summary for " + key)
    curves[key] = z
curves["OD"] = curves["Europe"]

# d–e. Include individuals with no segments when averaging by country.
roh = Path("../genetic_diversity")
a = pd.read_table(roh / "individual_ROH_FROH_Hobs_FINAL.tsv", dtype={"sample": str}).set_index("sample")
h = pd.read_csv(roh / "roh.hom", sep=r"\s+", dtype={"IID": str})
order = "China Switzerland Mongolia Italy Portugal France Turkey Spain Greece Algeria Croatia".split()
codes = "CHN CHE MNG ITA PRT FRA TUR ESP GRC DZA HRV".split()
if len(a) != 173 or not a.index.is_unique or set(a.Country) != set(order) or not h.IID.isin(a.index).all():
    raise ValueError("Check the 173 ROH sample IDs and country labels")
bins = ["1.00–1.25", "1.25–1.50", "1.50–2.00", "≥2.00"]
h["bin"] = pd.cut(h.KB / 1000, [1, 1.25, 1.5, 2, np.inf], labels=bins, right=False)
bp = h.groupby(["IID", "bin"], observed=False).KB.sum().unstack().reindex(a.index, fill_value=0) * 1000
if h.bin.isna().any() or not np.allclose(bp.sum(axis=1), a.ROH_bp, atol=100, rtol=0):
    raise ValueError("Check segment lengths against individual totals")
means = (bp / 5949866259).groupby(a.Country).mean().loc[order, bins]
if not np.allclose(means.sum(axis=1), a.groupby("Country").FROH.mean().loc[order], atol=1e-7, rtol=0):
    raise ValueError("Check the genome denominator and ROH class totals")
means.to_csv("ROH_country_fractions.tsv", sep="\t")

plt.rcParams.update({"font.family": "Arial", "font.size": 6, "axes.linewidth": 0.7,
                     "pdf.fonttype": 42, "svg.fonttype": "none", "mathtext.fontset": "custom",
                     "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"})
fig = plt.figure(figsize=(179 / 25.4, 120 / 25.4))
axes = [fig.add_axes(p) for p in [(0.081, 0.555, 0.345, 0.323), (0.492, 0.555, 0.221, 0.323),
    (0.777, 0.555, 0.175, 0.323), (0.081, 0.105, 0.405, 0.30), (0.575, 0.105, 0.391, 0.30)]]
for ax, letter in zip(axes, "abcde"):
    ax.tick_params(direction="out", length=2.5, pad=2.5)
    ax.text(0, 1.035, letter, transform=ax.transAxes, fontsize=7.67, weight="bold", va="bottom")

def tone(color, strength=0.65, brightness=0.91):
    h, s, v = colors.rgb_to_hsv(colors.to_rgb(color))
    return colors.to_hex(colors.hsv_to_rgb([h, s + (1 - s) * strength, v * brightness]))

palette = dict(zip(curves, map(tone, ["#E69F00", "#0072B2", "#009E73", "#998866", "#5E91AF"])))
periods = [0, 11700, 129000, 774000, 2580000, np.inf]
shades = [tone(c, 0.28, 0.99) for c in ["#FAF2CD", "#E4F1E8", "#DCE9F1", "#E8DFF0", "#E8DFF0"]]
groups = [(["China", "Mongolia", "Europe"], "China–Mongolia–Europe"), (["OA"], "OA (n = 90)"), (["OD"], "OD (n = 83)")]
for ax, (names, title) in zip(axes, groups):
    t = pd.concat([curves[k] for k in names])
    x = np.log10([t.year.min(), t.year.max()])
    y = np.log10([t["Ne_2.5%"].min(), t["Ne_97.5%"].max()])
    xl = 10 ** (x + np.array([-0.025, 0.025]) * max(np.ptp(x), 0.1))
    yl = 10 ** (y + np.array([-0.045, 0.15]) * max(np.ptp(y), 0.1))
    ax.set(xscale="log", yscale="log", xlim=xl, ylim=yl, xlabel="Time before present (years)")
    ax.set_title(title, fontsize=6.4, weight="bold", pad=6)
    for name in names:
        z = curves[name]
        for left, right, opacity in [(1, 5, 0.17), (2, 4, 0.34)]:
            ax.fill_between(z.year, z.iloc[:, left], z.iloc[:, right], color=palette[name], alpha=opacity, lw=0)
        ax.plot(z.year, z.Ne_median, color=palette[name], lw=1.65, label=name)
    for start, end, color in zip(periods, periods[1:], shades):
        lo, hi = max(start, xl[0]), min(end, xl[1])
        if hi > lo:
            ax.add_patch(Rectangle((lo, 0.93), hi-lo, 0.07, transform=ax.get_xaxis_transform(),
                                   facecolor=color, alpha=0.83, edgecolor="white", lw=0.35))
        if xl[0] < start < xl[1]:
            ax.axvline(start, color="#A3A3A3", lw=0.55, linestyle=(0, (4, 3)), alpha=0.78)
    ax.xaxis.set_major_locator(ticker.LogLocator(numticks=7 if len(names) == 3 else 5))
    ax.yaxis.set_major_locator(ticker.LogLocator(numticks=5))
    ax.minorticks_off()
axes[0].set_ylabel(r"Effective population size ($N_e$)")
axes[0].legend(loc="lower left", frameon=False)
fig.legend(handles=[Line2D([], [], color="#555555", label="Median"),
    Patch(fc="#555555", alpha=0.34, label="75% interval"), Patch(fc="#555555", alpha=0.17, label="95% interval")],
    loc="upper left", bbox_to_anchor=(0.075, 0.99), ncol=3, frameon=False, columnspacing=0.85)
epochs = ["Holocene", "Late Pleist.", "Middle Pleist.", "Early Pleist. / older"]
fig.legend(handles=[Patch(fc=c, label=k) for c, k in zip(shades, epochs)], loc="upper right",
           bbox_to_anchor=(0.992, 0.955), ncol=4, frameon=False, columnspacing=0.65, handlelength=0.85)

def shade(c, light):
    rgb = np.array(colors.to_rgb(c))
    return rgb + (1 - rgb) * light if light >= 0 else rgb * (1 + light)

country = list(map(tone, ["#FFB300", "#D9A0C5", "#74A9CF", "#2A9D8F", "#8055A5", "#56B4E9",
                          "#C44E52", "#CC79A7", "#8C6D31", "#D55E5E", "#7BA23F"]))
rng = np.random.default_rng(42)
for i, (name, c) in enumerate(zip(order, country)):
    v = a.loc[a.Country == name, "FROH"]
    edge = shade(c, -0.28)
    axes[3].boxplot([v], positions=[i], widths=0.68, patch_artist=True, showfliers=False, manage_ticks=False,
                    boxprops={"facecolor": c, "edgecolor": edge}, medianprops={"color": edge, "linewidth": 1.6})
    axes[3].scatter(i + rng.uniform(-0.19, 0.19, len(v)), v, s=12, color=c, edgecolors="#444444", lw=0.35)
axes[3].set_ylabel(r"$F_{\mathrm{ROH}}$")
levels = [0, 0.2, 0.4, 0.58]
bottom = np.zeros(len(order))
for label, light in zip(bins, levels):
    values = means[label].to_numpy() * 100
    axes[4].bar(range(len(order)), values, bottom=bottom, width=0.88, color=[shade(c, light) for c in country],
                edgecolor=[shade(c, -0.36) for c in country], linewidth=0.65)
    bottom += values
axes[4].set_ylabel("Mean ROH fraction (%)")
axes[4].legend(handles=[Patch(fc=shade("#686868", v), label=k) for k, v in zip(bins, levels)],
               loc="lower center", bbox_to_anchor=(0.58, 1.012), ncol=4, frameon=False, title="ROH length (Mb)",
               handlelength=1, handletextpad=0.3, columnspacing=0.65)
for ax in axes[3:]:
    ax.set_xlim(-0.55, len(order)-0.45)
    ax.set_xticks(range(len(order)), [f"{k}\n(n={n})" for k, n in zip(codes, a.Country.value_counts()[order])])
for ext in ["pdf", "svg", "png"]:
    fig.savefig("Figure4." + ext, dpi=600 if ext == "png" else 300)
plt.close(fig)
