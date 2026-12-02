"""Project EGMS L2a/L2b point velocities onto the slope, and summarise per landslide.

Needs pandas, pyproj, rasterio (and geopandas for polygons).
EGMS L2a/L2b CSV columns used: pid, easting, northing (ETRS89-LAEA, EPSG:3035),
los_east, los_north, los_up, mean_velocity, mean_velocity_std.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from . import dem as _dem
from .geometry import combine_wls, plunge_test, project

EGMS_XY_CRS = "EPSG:3035"
COLUMNS = ["pid", "easting", "northing", "latitude", "longitude", "los_east", "los_north",
           "los_up", "mean_velocity", "mean_velocity_std"]


def read_egms_csv(path, nrows=None):
    """Read the columns this tool needs (the time series is skipped)."""
    head = pd.read_csv(path, nrows=0).columns
    use = [c for c in COLUMNS if c in head]
    missing = {"los_east", "los_north", "los_up", "mean_velocity"} - set(use)
    if missing:
        raise ValueError(f"{path}: missing EGMS columns {sorted(missing)}")
    df = pd.read_csv(path, usecols=use, nrows=nrows)
    df["source"] = os.path.basename(str(path))
    df["orbit"] = np.where(df["los_east"] < 0, "asc", "desc")  # right-looking Sentinel-1
    return df


def _xy_in(df, crs):
    from pyproj import Transformer

    if "easting" in df and "northing" in df:
        src, x, y = EGMS_XY_CRS, df["easting"].to_numpy(), df["northing"].to_numpy()
    else:
        src, x, y = "EPSG:4326", df["longitude"].to_numpy(), df["latitude"].to_numpy()
    if crs is None:
        return x, y
    t = Transformer.from_crs(src, crs, always_xy=True)
    return t.transform(x, y)


def _pixel_index(transform, x, y, shape):
    col = np.floor((x - transform.c) / transform.a).astype(int)
    row = np.floor((y - transform.f) / transform.e).astype(int)
    inside = (row >= 0) & (row < shape[0]) & (col >= 0) & (col < shape[1])
    return row, col, inside


def project_points(df, dem_path, polygons=None, id_col=None, smooth_px=0,
                   min_abs_c=0.2, min_slope=5.0):
    """Add slope, aspect, C, v_slope, v_slope_std and flag columns to an EGMS table.

    Without polygons, each point takes slope and aspect from the DEM pixel under it.
    With polygons (a GeoDataFrame), points inside a polygon take the polygon's mean
    slope and circular-mean aspect; points outside every polygon are dropped.
    flag: "ok", "blind" (|C| < min_abs_c), "flat" (slope < min_slope), "uphill"
    (projected motion points upslope), "no_dem".
    """
    from .geometry import sensitivity

    slope, aspect, transform, crs = _dem.read_dem(dem_path, smooth_px)
    out = df.copy()
    x, y = _xy_in(out, crs)

    if polygons is None:
        row, col, inside = _pixel_index(transform, x, y, slope.shape)
        out["slope"] = np.where(inside, slope[np.clip(row, 0, slope.shape[0] - 1), np.clip(col, 0, slope.shape[1] - 1)], np.nan)
        out["aspect"] = np.where(inside, aspect[np.clip(row, 0, slope.shape[0] - 1), np.clip(col, 0, slope.shape[1] - 1)], np.nan)
        out["aspect_R"] = np.nan
    else:
        import geopandas as gpd

        polys = polygons.reset_index(drop=True)
        labels = _dem.rasterize_polygons(polys, transform, slope.shape, crs)
        z = _dem.zonal_slope_aspect(slope, aspect, labels, n_labels=len(polys))
        # polygons smaller than a pixel: use the pixel under a point inside them
        empty = np.where(z["npix"][1:] == 0)[0]
        if len(empty):
            rp = polys.iloc[empty].to_crs(crs).representative_point()
            r, c, ins = _pixel_index(transform, rp.x.to_numpy(), rp.y.to_numpy(), slope.shape)
            for k, rr, cc, ii in zip(empty, r, c, ins):
                if ii:
                    z["slope"][k + 1], z["aspect"][k + 1] = slope[rr, cc], aspect[rr, cc]
        pts = gpd.GeoDataFrame(out, geometry=gpd.points_from_xy(x, y), crs=crs)
        pj = gpd.sjoin(pts, polys[[polys.geometry.name]].to_crs(crs).assign(_k=np.arange(len(polys))),
                       how="inner", predicate="within")
        pj = pj[~pj.index.duplicated()]
        k = pj["_k"].to_numpy() + 1
        out = pd.DataFrame(pj.drop(columns=[pj.geometry.name, "index_right", "_k"]))
        out["polygon"] = polys[id_col].to_numpy()[k - 1] if id_col else k - 1
        out["slope"], out["aspect"], out["aspect_R"] = z["slope"][k], z["aspect"][k], z["R"][k]
        out["npix"] = z["npix"][k]

    los = out[["los_east", "los_north", "los_up"]].to_numpy()
    out["C"] = sensitivity(los, out["aspect"].to_numpy(), out["slope"].to_numpy())
    std = out["mean_velocity_std"] if "mean_velocity_std" in out else None
    v, s = project(out["mean_velocity"].to_numpy(), out["C"].to_numpy(), std, min_abs_c)
    out["v_slope"] = v
    out["v_slope_std"] = s if s is not None else np.nan

    flag = np.full(len(out), "ok", dtype=object)
    flag[out["v_slope"].to_numpy() < 0] = "uphill"
    flag[np.abs(out["C"].to_numpy()) < min_abs_c] = "blind"
    flag[out["slope"].to_numpy() < min_slope] = "flat"
    flag[~np.isfinite(out["slope"].to_numpy()) | ~np.isfinite(out["aspect"].to_numpy())] = "no_dem"
    out["flag"] = flag
    out.loc[out["flag"] == "flat", ["v_slope", "v_slope_std"]] = np.nan
    return out


def summarize(points, sigma_floor=0.0, min_abs_c=0.2):
    """One row per landslide polygon from the output of project_points.

    points: a table with a "polygon" column, possibly stacking several geometries
    (column "source" tells them apart). Per geometry it reports the point count and
    the median C, LOS velocity and LOS sigma; then the weighted least-squares
    downslope velocity over the geometries whose median |C| >= min_abs_c, and, for
    exactly one ascending plus one descending geometry, the plunge test.

    sigma per geometry = max(median mean_velocity_std, sigma_floor). EGMS
    mean_velocity_std leaves out the atmospheric phase screen, so set sigma_floor
    from the scatter of stable points around your landslides.
    The combination is only valid if the geometries share a reference (EGMS L2b,
    or L2a re-referenced to the same stable ground).
    """
    pts = points[points["flag"] != "no_dem"]
    rows = []
    for pid, g in pts.groupby("polygon"):
        row = {"polygon": pid, "slope": g["slope"].iloc[0], "aspect": g["aspect"].iloc[0]}
        geo = []
        for src, h in g.groupby("source"):
            sig = h["mean_velocity_std"].median() if "mean_velocity_std" in h else np.nan
            if sigma_floor > 0:
                sig = sigma_floor if not np.isfinite(sig) else max(sig, sigma_floor)
            geo.append(dict(source=src, orbit=h["orbit"].iloc[0], n=len(h), C=h["C"].median(),
                            v_los=h["mean_velocity"].median(), sigma=sig,
                            los=h[["los_east", "los_north", "los_up"]].median().to_numpy()))
        for gi in geo:
            tag = gi["source"]
            row[f"n[{tag}]"] = gi["n"]
            row[f"C[{tag}]"] = round(gi["C"], 3)
            row[f"v_los[{tag}]"] = gi["v_los"]
        use = [gi for gi in geo if abs(gi["C"]) >= min_abs_c and np.isfinite(gi["sigma"]) and gi["sigma"] > 0]
        if row["slope"] < 5.0:
            row["status"] = "flat"
        elif not use:
            row["status"] = "blind"
        else:
            v, s = combine_wls([u["C"] for u in use], [u["v_los"] for u in use], [u["sigma"] for u in use])
            row.update(v_slope=v, v_slope_std=s, n_geometries=len(use),
                       status="uphill" if v < 0 else "ok")
        asc = [gi for gi in geo if gi["orbit"] == "asc"]
        dsc = [gi for gi in geo if gi["orbit"] == "desc"]
        if len(asc) == 1 and len(dsc) == 1:
            h_, u_, pl, det = plunge_test(asc[0]["v_los"], dsc[0]["v_los"], asc[0]["los"], dsc[0]["los"], row["aspect"])
            row.update(H=h_, U=u_, plunge=pl, det=det)
        rows.append(row)
    return pd.DataFrame(rows)
