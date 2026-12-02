"""Slope and aspect from a DEM, and their averages over landslide polygons.

numpy only, except read_dem (rasterio), smooth (scipy) and rasterize_polygons
(rasterio + geopandas), which import their libraries when called.
Aspect follows geometry.py: direction the slope faces, degrees clockwise from north.
"""
from __future__ import annotations

import numpy as np

EARTH_RADIUS_M = 6371008.8


def slope_aspect(z, dx, dy):
    """Slope and aspect (degrees) with Horn's 3x3 gradient.

    z: 2-D elevation array, north up (row 0 is the northern edge).
    dx: pixel width in metres, a scalar or one value per row (geographic grids).
    dy: pixel height in metres (positive).
    Edge pixels and pixels touching NaN come back NaN. Aspect is NaN where the
    slope is exactly zero.
    """
    z = np.asarray(z, dtype=float)
    p = np.pad(z, 1, constant_values=np.nan)
    a, b, c = p[:-2, :-2], p[:-2, 1:-1], p[:-2, 2:]
    d, f = p[1:-1, :-2], p[1:-1, 2:]
    g, h, i = p[2:, :-2], p[2:, 1:-1], p[2:, 2:]
    dx = np.asarray(dx, dtype=float)
    if dx.ndim == 1:
        dx = dx[:, None]
    dzdx = ((c + 2 * f + i) - (a + 2 * d + g)) / (8.0 * dx)   # toward east
    dzdy = ((a + 2 * b + c) - (g + 2 * h + i)) / (8.0 * dy)   # toward north
    slope = np.degrees(np.arctan(np.hypot(dzdx, dzdy)))
    aspect = np.degrees(np.arctan2(-dzdx, -dzdy)) % 360.0
    aspect = np.where((dzdx == 0) & (dzdy == 0), np.nan, aspect)
    return slope, aspect


def circular_mean_deg(angles_deg, weights=None, axis=None):
    """Circular mean of angles in degrees, and the mean resultant length R (0 to 1).

    R near 1: the angles agree. R near 0: no dominant direction, so the mean aspect
    (and the C computed from it) is unreliable. NaNs are ignored.
    """
    t = np.radians(np.asarray(angles_deg, float))
    w = np.ones_like(t) if weights is None else np.asarray(weights, float)
    ok = np.isfinite(t) & np.isfinite(w)
    w = np.where(ok, w, 0.0)
    t = np.where(ok, t, 0.0)
    sw = np.sum(w, axis=axis)
    with np.errstate(invalid="ignore", divide="ignore"):
        s = np.sum(w * np.sin(t), axis=axis) / sw
        c = np.sum(w * np.cos(t), axis=axis) / sw
    return np.degrees(np.arctan2(s, c)) % 360.0, np.hypot(s, c)


def zonal_slope_aspect(slope, aspect, labels, n_labels=None, min_slope_for_aspect=1.0):
    """Mean slope and circular-mean aspect for every label of an integer raster.

    labels: int raster, 0 = outside every polygon, k = polygon k (1-based).
    Aspect averaging skips pixels flatter than min_slope_for_aspect degrees.
    Returns dict of arrays indexed by label (index 0 unused): slope, aspect, R, npix.
    """
    lab = np.asarray(labels).ravel()
    n = int(lab.max()) + 1 if n_labels is None else int(n_labels) + 1
    sl = np.asarray(slope, float).ravel()
    asp = np.radians(np.asarray(aspect, float).ravel())
    ok = np.isfinite(sl) & (lab > 0)
    npix = np.bincount(lab[ok], minlength=n)
    ssum = np.bincount(lab[ok], weights=sl[ok], minlength=n)
    oka = ok & np.isfinite(asp) & (sl >= min_slope_for_aspect)
    na = np.bincount(lab[oka], minlength=n)
    ssin = np.bincount(lab[oka], weights=np.sin(asp[oka]), minlength=n)
    scos = np.bincount(lab[oka], weights=np.cos(asp[oka]), minlength=n)
    with np.errstate(invalid="ignore", divide="ignore"):
        mslope = ssum / npix
        ms, mc = ssin / na, scos / na
    return {
        "slope": mslope,
        "aspect": np.degrees(np.arctan2(ms, mc)) % 360.0,
        "R": np.hypot(ms, mc),
        "npix": npix,
    }


def smooth(z, size):
    """Moving-average filter of size x size pixels that ignores NaNs (needs scipy)."""
    if not size or size <= 1:
        return np.asarray(z, float)
    from scipy.ndimage import uniform_filter

    z = np.asarray(z, float)
    ok = np.isfinite(z)
    num = uniform_filter(np.where(ok, z, 0.0), size=size, mode="nearest")
    den = uniform_filter(ok.astype(float), size=size, mode="nearest")
    with np.errstate(invalid="ignore", divide="ignore"):
        out = num / den
    return np.where(ok, out, np.nan)


def pixel_sizes(transform, crs, shape):
    """Pixel width per row (array) and height in metres for a north-up raster."""
    res_x, res_y = abs(transform.a), abs(transform.e)
    if crs is not None and crs.is_geographic:
        rows = np.arange(shape[0])
        lat = transform.f + (rows + 0.5) * transform.e
        k = np.pi / 180.0 * EARTH_RADIUS_M
        return res_x * k * np.cos(np.radians(lat)), res_y * k
    return np.full(shape[0], res_x), res_y


def read_dem(path, smooth_px=0):
    """Read a north-up DEM GeoTIFF and return (slope, aspect, transform, crs)."""
    import rasterio

    with rasterio.open(path) as src:
        if src.transform.b != 0 or src.transform.d != 0 or src.transform.e >= 0:
            raise ValueError("DEM must be north-up with no rotation")
        z = src.read(1, masked=True).astype(float).filled(np.nan)
        transform, crs = src.transform, src.crs
    z = smooth(z, smooth_px)
    dx, dy = pixel_sizes(transform, crs, z.shape)
    slope, aspect = slope_aspect(z, dx, dy)
    return slope, aspect, transform, crs


def rasterize_polygons(gdf, transform, shape, crs):
    """Integer raster of polygon labels 1..len(gdf) (row order of gdf), 0 elsewhere."""
    from rasterio import features

    g = gdf.to_crs(crs) if crs is not None and gdf.crs is not None else gdf
    shapes = ((geom, k + 1) for k, geom in enumerate(g.geometry) if geom is not None and not geom.is_empty)
    return features.rasterize(shapes, out_shape=shape, transform=transform, fill=0, dtype="int32")
