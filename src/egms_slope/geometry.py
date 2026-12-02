"""Line-of-sight (LOS) geometry for downslope motion. Needs only numpy.

Conventions used everywhere in this package
-------------------------------------------
- Vectors are (east, north, up) components.
- The LOS unit vector ``l`` points FROM THE GROUND TO THE SATELLITE, as the EGMS
  ``los_east``, ``los_north``, ``los_up`` attributes do (EGMS Product Description v3).
- A positive LOS velocity is motion TOWARD the satellite. Checked on EGMS L2a files:
  L2a ``mean_velocity`` matches ``los_east*E + los_up*U`` from the L3 tiles.
- Aspect ``A`` is the direction the slope faces (the downslope direction), in degrees
  clockwise from north: 0 = north-facing, 90 = east-facing, 180 = south-facing.
- Slope ``b`` is the angle from horizontal, in degrees.
- The downslope velocity ``V_slope`` is positive downslope.

With these, the downslope unit vector is

    s = (sin A cos b, cos A cos b, -sin b)

and the share of downslope motion seen along the LOS is C = l . s
(the C coefficient of Notti et al., 2014, Eq. 4). V_LOS = C * V_slope.
"""
from __future__ import annotations

import numpy as np

__all__ = [
    "downslope_vector",
    "los_vector",
    "sensitivity",
    "sensitivity_grid",
    "blind_slope",
    "project",
    "combine_wls",
    "effective_c",
    "plunge_test",
    "EXAMPLE_LOS",
]

# Median LOS unit vectors of two EGMS L2a Sentinel-1 bursts over Emilia-Romagna
# (2019-2023 products). Used for the worked example and the figures.
EXAMPLE_LOS = {
    "ascending T015 IW3 (incidence 44 deg)": np.array([-0.682, -0.128, 0.720]),
    "descending T095 IW2 (incidence 40 deg)": np.array([0.624, -0.131, 0.770]),
}


def downslope_vector(aspect_deg, slope_deg):
    """Unit vector pointing down the slope, shape (..., 3) in (east, north, up).

    aspect_deg: direction the slope faces, degrees clockwise from north.
    slope_deg: slope angle from horizontal, degrees.
    """
    a = np.radians(np.asarray(aspect_deg, dtype=float))
    b = np.radians(np.asarray(slope_deg, dtype=float))
    a, b = np.broadcast_arrays(a, b)
    return np.stack([np.sin(a) * np.cos(b), np.cos(a) * np.cos(b), -np.sin(b)], axis=-1)


def los_vector(incidence_deg, heading_deg, look="right"):
    """LOS unit vector (ground to satellite) from incidence angle and heading.

    heading_deg: azimuth of the flight direction, clockwise from north (the EGMS
    ``track_angle`` attribute). look: "right" (Sentinel-1) or "left".
    For a right-looking sensor the satellite sits at azimuth heading - 90 deg as
    seen from the ground. On EGMS L2a tracks 015, 044 and 095 this formula
    reproduces los_east/north/up within 0.0006.
    """
    inc = np.radians(np.asarray(incidence_deg, dtype=float))
    if look == "right":
        az = np.radians(np.asarray(heading_deg, dtype=float) - 90.0)
    elif look == "left":
        az = np.radians(np.asarray(heading_deg, dtype=float) + 90.0)
    else:
        raise ValueError("look must be 'right' or 'left'")
    inc, az = np.broadcast_arrays(inc, az)
    return np.stack([np.sin(inc) * np.sin(az), np.sin(inc) * np.cos(az), np.cos(inc)], axis=-1)


def sensitivity(los, aspect_deg, slope_deg):
    """C = l . s, the signed share of downslope motion seen along the LOS.

    los: (..., 3) LOS unit vector(s), ground to satellite. Broadcasts against
    aspect and slope. C < 0: downslope motion reads as a negative LOS velocity
    (away from the satellite). |C| near 0: the geometry is blind to downslope motion.
    """
    s = downslope_vector(aspect_deg, slope_deg)
    return np.sum(np.asarray(los, dtype=float) * s, axis=-1)


def sensitivity_grid(los, aspects_deg=None, slopes_deg=None):
    """C on a grid. Returns (C, aspects, slopes) with C of shape (n_slopes, n_aspects)."""
    aspects = np.arange(0.0, 361.0, 1.0) if aspects_deg is None else np.asarray(aspects_deg, float)
    slopes = np.arange(0.0, 40.5, 0.5) if slopes_deg is None else np.asarray(slopes_deg, float)
    aa, bb = np.meshgrid(aspects, slopes)
    return sensitivity(np.asarray(los, float), aa, bb), aspects, slopes


def blind_slope(los, aspect_deg=180.0):
    """Slope angle (deg) at which C = 0 for a slope facing aspect_deg.

    C = h cos b - l_up sin b, with h the horizontal LOS component along the aspect,
    so C = 0 at tan b = h / l_up. Returns NaN when no slope in (0, 90) gives C = 0
    (h <= 0). For Sentinel-1 south-facing slopes, h = -los_north > 0.
    """
    los = np.asarray(los, dtype=float)
    a = np.radians(np.asarray(aspect_deg, dtype=float))
    h = los[..., 0] * np.sin(a) + los[..., 1] * np.cos(a)
    b0 = np.degrees(np.arctan2(h, los[..., 2]))
    return np.where(h > 0, b0, np.nan)


def project(v_los, c, sigma_los=None, min_abs_c=0.2):
    """Downslope velocity V_slope = V_LOS / C and its error sigma_LOS / |C|.

    Where |C| < min_abs_c (Notti et al., 2014 use 0.2) the result is NaN: the
    projection would multiply the velocity and its error by more than 1/min_abs_c.
    Returns (v_slope, sigma_slope); sigma_slope is None if sigma_los is None.
    """
    v_los = np.asarray(v_los, dtype=float)
    c = np.asarray(c, dtype=float)
    ok = np.abs(c) >= min_abs_c
    with np.errstate(divide="ignore", invalid="ignore"):
        v = np.where(ok, v_los / c, np.nan)
        s = None if sigma_los is None else np.where(ok, np.asarray(sigma_los, float) / np.abs(c), np.nan)
    return v, s


def combine_wls(c, v_los, sigma_los, axis=0):
    """Weighted least-squares downslope velocity from several geometries.

    V = sum(C V / s^2) / sum(C^2 / s^2), sigma = sum(C^2 / s^2) ** -0.5.
    The LOS velocities must share the same reference (EGMS L2b, or L2a referenced
    to the same stable ground); this function cannot check that.
    """
    c = np.asarray(c, float)
    v = np.asarray(v_los, float)
    w = 1.0 / np.asarray(sigma_los, float) ** 2
    num = np.sum(c * v * w, axis=axis)
    den = np.sum(c * c * w, axis=axis)
    with np.errstate(divide="ignore", invalid="ignore"):
        return num / den, den ** -0.5


def effective_c(c, axis=0):
    """Effective |C| of several geometries with equal noise: sqrt(sum C^2)."""
    return np.sqrt(np.sum(np.asarray(c, float) ** 2, axis=axis))


def plunge_test(v_a, v_b, los_a, los_b, aspect_deg):
    """Solve two LOS velocities for horizontal motion along the aspect (H) and vertical (U).

    Assumes no motion across the aspect direction. Returns (H, U, plunge_deg, det):
    plunge = atan2(-U, H) in degrees, to compare with the slope angle. Equal to the
    slope: translational. Steeper: lowering or rotation (head). Flatter or negative:
    toe or uplift. |det| near 0 (north- and south-facing slopes for Sentinel-1)
    means the system cannot separate H and U.
    """
    a = np.radians(np.asarray(aspect_deg, float))
    la, lb = np.asarray(los_a, float), np.asarray(los_b, float)
    ha = la[..., 0] * np.sin(a) + la[..., 1] * np.cos(a)
    hb = lb[..., 0] * np.sin(a) + lb[..., 1] * np.cos(a)
    ua, ub = la[..., 2], lb[..., 2]
    det = ha * ub - hb * ua
    with np.errstate(divide="ignore", invalid="ignore"):
        h = (np.asarray(v_a, float) * ub - np.asarray(v_b, float) * ua) / det
        u = (ha * np.asarray(v_b, float) - hb * np.asarray(v_a, float)) / det
    return h, u, np.degrees(np.arctan2(-u, h)), det
