import numpy as np
import pytest

from egms_slope import dem


def plane(slope_deg, aspect_deg, n=21, d=10.0):
    """North-up raster of a plane whose downslope direction is aspect_deg."""
    rows, cols = np.mgrid[0:n, 0:n]
    x, y = cols * d, -rows * d                     # east, north
    t = np.tan(np.radians(slope_deg))
    a = np.radians(aspect_deg)
    return -t * (x * np.sin(a) + y * np.cos(a))


@pytest.mark.parametrize("aspect", [0, 45, 90, 180, 270, 330])
def test_plane_slope_aspect(aspect):
    s, a = dem.slope_aspect(plane(15, aspect), 10.0, 10.0)
    inner = (slice(1, -1), slice(1, -1))
    np.testing.assert_allclose(s[inner], 15.0, atol=1e-9)
    diff = (a[inner] - aspect + 180) % 360 - 180
    np.testing.assert_allclose(diff, 0.0, atol=1e-9)
    assert np.isnan(s[0, 0])


def test_flat_has_no_aspect():
    s, a = dem.slope_aspect(np.zeros((5, 5)), 10.0, 10.0)
    assert s[2, 2] == 0 and np.isnan(a[2, 2])


def test_circular_mean_wraps_north():
    m, r = dem.circular_mean_deg([350, 10])
    assert min(m, 360 - m) < 1e-9 and r == pytest.approx(np.cos(np.radians(10)))
    m, r = dem.circular_mean_deg([0, 180])
    assert r < 1e-12


def test_zonal():
    s, a = dem.slope_aspect(plane(20, 90), 10.0, 10.0)
    labels = np.zeros(s.shape, int)
    labels[2:8, 2:8] = 1
    labels[10:15, 10:15] = 2
    z = dem.zonal_slope_aspect(s, a, labels)
    assert z["slope"][1] == pytest.approx(20) and z["aspect"][2] == pytest.approx(90)
    assert z["npix"][1] == 36 and z["R"][1] == pytest.approx(1)


def test_geographic_pixel_sizes():
    rasterio = pytest.importorskip("rasterio")
    from rasterio.transform import from_origin

    tr = from_origin(10.0, 45.0, 1 / 3600, 1 / 3600)
    dx, dy = dem.pixel_sizes(tr, rasterio.crs.CRS.from_epsg(4326), (3, 3))
    assert dy == pytest.approx(30.89, abs=0.05)
    assert dx[0] == pytest.approx(dy * np.cos(np.radians(45.0)), rel=1e-3)
