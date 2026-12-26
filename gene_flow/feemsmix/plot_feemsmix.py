import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
from feems import Viz
from feems.viz import plot_FEEMSmix_summary


def draw(sp_graph, results):
    plot_FEEMSmix_summary(results, sequential=True)
    plt.savefig("FEEMSmix_summary.pdf", bbox_inches="tight")
    plt.close()

    proj = ccrs.PlateCarree()
    fig, ax = plt.subplots(figsize=(12, 8), dpi=300, subplot_kw={"projection": proj})
    for layer, width in [(cfeature.BORDERS, 0.5), (cfeature.COASTLINE, 0.45)]:
        ax.add_feature(layer.with_scale("50m"), linewidth=width,
                       edgecolor="black", zorder=30)
    admin = cfeature.NaturalEarthFeature(
        "cultural", "admin_1_states_provinces_lines", "50m", facecolor="none"
    )
    ax.add_feature(admin, linewidth=0.25, edgecolor="black", zorder=29)

    viz = Viz(ax, sp_graph, projection=proj, edge_width=0.5, edge_alpha=1,
              sample_pt_size=20, sample_pt_color="black")
    viz.draw_map()
    viz.draw_edges(use_weights=True)
    viz.draw_obs_nodes(use_ids=False)
    viz.draw_edge_colorbar()
    viz.draw_LREs(results)
    viz.draw_c_colorbar()
    viz.c_axins.set_position([0.895, 0.82, 0.075, 0.025])

    ax.set_extent([-40, 150, 18, 90], crs=proj)
    ax.set(xlim=(-40, 150), ylim=(18, 90))
    for artist in ax.get_children():
        artist.set_clip_on(False)
    fig.savefig("FEEMSmix_map.pdf", bbox_inches="tight")
    plt.close(fig)
