"""Sensitivity maps: |C| against slope aspect and slope angle (needs matplotlib)."""
from __future__ import annotations

import numpy as np

from .geometry import sensitivity_grid

ASPECT_TICKS = [0, 45, 90, 135, 180, 225, 270, 315, 360]
ASPECT_LABELS = ["N", "NE", "E", "SE", "S", "SW", "W", "NW", "N"]


def sensitivity_figure(geometries, out_path, max_slope=40.0, levels=(0.2, 0.3), title=None, dpi=160):
    """One |C| panel per geometry, plus "best of all" when there are two or more.

    geometries: dict {label: los vector (east, north, up), ground to satellite}.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    slopes = np.arange(0.0, max_slope + 0.25, 0.5)
    panels = []
    for label, los in geometries.items():
        c, aspects, _ = sensitivity_grid(los, slopes_deg=slopes)
        panels.append((label, np.abs(c)))
    if len(panels) > 1:
        panels.append(("Best of the geometries", np.max([p[1] for p in panels], axis=0)))

    fig, axes = plt.subplots(1, len(panels), figsize=(5 * len(panels), 4.6), sharey=True, squeeze=False)
    for ax, (label, c) in zip(axes[0], panels):
        m = ax.pcolormesh(aspects, slopes, c, vmin=0, vmax=1, cmap="viridis", shading="auto")
        cs = ax.contour(aspects, slopes, c, levels=list(levels), colors=["red", "white"][: len(levels)], linewidths=1.4)
        ax.clabel(cs, fmt={lv: f"{lv:g}" for lv in levels}, fontsize=9)
        ax.set_title(label, fontsize=11)
        ax.set_xticks(ASPECT_TICKS)
        ax.set_xticklabels(ASPECT_LABELS)
        ax.set_xlabel("Slope aspect (direction the slope faces)")
    axes[0][0].set_ylabel("Slope angle (deg)")
    fig.colorbar(m, ax=axes[0].tolist(), fraction=0.025, pad=0.02, label="|C| = share of downslope motion seen along the LOS")
    if title:
        fig.suptitle(title, fontsize=11)
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return out_path
