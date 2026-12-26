"""Plot the model produced locally by run_frame.py. FRAME traces lineages backward in time."""

import pickle
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
from matplotlib.text import Text
from frame import Digraphstats, Vis

with open("FRAME86.pkl", "rb") as handle:
    graph = pickle.load(handle)

plt.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42,
                     "mathtext.fontset": "custom", "mathtext.rm": "Arial",
                     "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"})
projection = ccrs.EquidistantConic(central_longitude=110, central_latitude=45)
extent = [95, 125, 35, 55]


def view(ax, small=False):
    return Vis(ax, graph, projection=projection, edge_width=0.8, edge_zorder=100,
               sample_pt_size=10 if small else 15, obs_node_size=4,
               sample_pt_color="black", cbar_font_size=5.5, cbar_ticklabelsize=5.5,
               cbar_width="22%", cbar_height="4%", compass_bbox_to_anchor=(0.02, 0.02),
               compass_font_size=5.5, compass_radius=0.12, compass_pad=0.2,
               mutation_scale=5 if small else 7)


def borders(ax):
    ax.set_extent(extent, crs=ccrs.PlateCarree())
    ax.add_feature(cfeature.LAND, facecolor="#f7f7f7", zorder=0)
    ax.add_feature(cfeature.OCEAN, facecolor="white", zorder=-1)
    ax.add_feature(cfeature.COASTLINE, linewidth=0.45, edgecolor="#444444", zorder=10)
    ax.add_feature(cfeature.BORDERS, linewidth=0.65, edgecolor="#111111", zorder=12)
    provinces = cfeature.NaturalEarthFeature("cultural", "admin_1_states_provinces_lines",
                                            "50m", facecolor="none")
    ax.add_feature(provinces, linewidth=0.3, edgecolor="#777777", zorder=8)


def save(fig, name):
    for text in fig.findobj(match=Text):
        text.set_text(text.get_text().replace("△", r"\Delta "))
        text.set_fontfamily("Arial")
    fig.savefig(name + ".pdf", dpi=600, facecolor="white")
    plt.close(fig)


fig = plt.figure(figsize=(85 / 25.4, 86 / 25.4))
ax = fig.add_axes([0.035, 0.1, 0.93, 0.84], projection=projection)
view(ax).draw_migration_rates(ax, mode="Summary", set_title=False)
borders(ax)
for lon, lat, label in [(101.5, 45.7, "MONGOLIA"), (118, 38, "CHINA")]:
    ax.text(lon, lat, label, transform=ccrs.PlateCarree(), ha="center", color="#333333")
save(fig, "Fig2c_FRAME")

fig, axes = plt.subplots(2, 4, figsize=(180 / 25.4, 130 / 25.4),
                        subplot_kw={"projection": projection})
for ax in axes.flat:
    ax.set_extent(extent, crs=ccrs.PlateCarree())
view(axes[0, 0], small=True).digraph_wrapper(axes, node_scale=[5, 5, 5])
for letter, ax in zip("abcdefgh", axes.flat):
    borders(ax)
    ax.text(0.02, 0.97, letter, transform=ax.transAxes, va="top", weight="bold", fontsize=8)
    ax.title.set_fontsize(7)
fig.subplots_adjust(left=0.025, right=0.985, bottom=0.07, top=0.87, hspace=0.26, wspace=0.22)
save(fig, "FigS11_FRAME")

stats = Digraphstats(graph)
fig, axes = plt.subplots(1, 3, figsize=(180 / 25.4, 72 / 25.4))
stats.distance_regression(axes[0], labelsize=7, R2_fontsize=8, legend_fontsize=6)
stats.z_score_distribution(axes[1])
stats.draw_heatmap(axes[2])
fig.subplots_adjust(left=0.075, right=0.97, bottom=0.16, top=0.89, wspace=0.48)
for letter, ax in zip("abc", axes):
    ax.text(-0.12, 1.1, letter, transform=ax.transAxes, va="top", weight="bold", fontsize=8)
    ax.xaxis.label.set_size(7)
save(fig, "FigS12_FRAME")
