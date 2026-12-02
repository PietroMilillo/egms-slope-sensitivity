"""End to end on synthetic data: a DEM plane, EGMS-like points, one polygon."""
import numpy as np
import pandas as pd
import pytest

rasterio = pytest.importorskip("rasterio")
gpd = pytest.importorskip("geopandas")
from rasterio.transform import from_origin
from shapely.geometry import box

from egms_slope import geometry as g
from egms_slope.cli import main
from egms_slope.egms import project_points, read_egms_csv, summarize

ASC = g.EXAMPLE_LOS["ascending T015 IW3 (incidence 44 deg)"]
DSC = g.EXAMPLE_LOS["descending T095 IW2 (incidence 40 deg)"]
X0, Y0, D, N = 4356000.0, 2333000.0, 10.0, 100   # EPSG:3035, 1 km x 1 km


def write_dem(path, slope, aspect):
    rows, cols = np.mgrid[0:N, 0:N]
    x, y = cols * D, -rows * D
    a, t = np.radians(aspect), np.tan(np.radians(slope))
    z = (500 - t * (x * np.sin(a) + y * np.cos(a))).astype("float32")
    with rasterio.open(path, "w", driver="GTiff", height=N, width=N, count=1, dtype="float32",
                       crs="EPSG:3035", transform=from_origin(X0, Y0, D, D)) as dst:
        dst.write(z, 1)


def write_points(path, los, c, v_true, n=50, seed=0):
    rng = np.random.default_rng(seed)
    df = pd.DataFrame({
        "pid": [f"p{i}" for i in range(n)],
        "easting": X0 + rng.uniform(300, 700, n),
        "northing": Y0 - rng.uniform(300, 700, n),
        "los_east": los[0], "los_north": los[1], "los_up": los[2],
        "mean_velocity": c * v_true, "mean_velocity_std": 0.5,
    })
    df.to_csv(path, index=False)


def test_point_mode_and_polygons(tmp_path):
    write_dem(tmp_path / "dem.tif", 20, 90)
    v_true = 10.0
    ca, cd = g.sensitivity(ASC, 90, 20), g.sensitivity(DSC, 90, 20)
    write_points(tmp_path / "asc.csv", ASC, ca, v_true)
    write_points(tmp_path / "dsc.csv", DSC, cd, v_true, seed=1)

    pts = project_points(read_egms_csv(tmp_path / "asc.csv"), tmp_path / "dem.tif")
    np.testing.assert_allclose(pts["slope"], 20, atol=1e-3)
    np.testing.assert_allclose(pts["v_slope"], v_true, rtol=1e-4)
    assert set(pts["flag"]) == {"ok"}

    poly = gpd.GeoDataFrame({"OBJECTID": [7]}, geometry=[box(X0 + 250, Y0 - 750, X0 + 750, Y0 - 250)], crs="EPSG:3035")
    a = project_points(read_egms_csv(tmp_path / "asc.csv"), tmp_path / "dem.tif", poly, "OBJECTID")
    d = project_points(read_egms_csv(tmp_path / "dsc.csv"), tmp_path / "dem.tif", poly, "OBJECTID")
    assert set(a["polygon"]) == {7} and a["npix"].iloc[0] == 2500
    s = summarize(pd.concat([a, d], ignore_index=True))
    row = s.iloc[0]
    assert row["status"] == "ok" and row["n_geometries"] == 2
    assert row["v_slope"] == pytest.approx(v_true, rel=1e-4)
    assert row["plunge"] == pytest.approx(20, abs=1e-3)


def test_south_facing_is_flagged_blind(tmp_path):
    write_dem(tmp_path / "dem.tif", 10, 180)
    write_points(tmp_path / "asc.csv", ASC, g.sensitivity(ASC, 180, 10), 10.0)
    pts = project_points(read_egms_csv(tmp_path / "asc.csv"), tmp_path / "dem.tif")
    assert set(pts["flag"]) == {"blind"} and pts["v_slope"].isna().all()


def test_cli_project_and_summarize(tmp_path, capsys):
    write_dem(tmp_path / "dem.tif", 15, 270)
    write_points(tmp_path / "asc.csv", ASC, g.sensitivity(ASC, 270, 15), 4.0)
    gpd.GeoDataFrame({"id": [1]}, geometry=[box(X0 + 200, Y0 - 800, X0 + 800, Y0 - 200)],
                     crs="EPSG:3035").to_file(tmp_path / "inv.gpkg")
    main(["project", str(tmp_path / "asc.csv"), "--dem", str(tmp_path / "dem.tif"),
          "--polygons", str(tmp_path / "inv.gpkg"), "--id-col", "id", "-o", str(tmp_path / "p.csv")])
    main(["summarize", str(tmp_path / "p.csv"), "-o", str(tmp_path / "s.csv"), "--sigma-floor", "1"])
    s = pd.read_csv(tmp_path / "s.csv")
    assert s["v_slope"].iloc[0] == pytest.approx(4.0, rel=1e-4)
    assert s["v_slope_std"].iloc[0] == pytest.approx(1.0 / abs(g.sensitivity(ASC, 270, 15)), rel=1e-6)


def test_cli_tables(capsys, tmp_path):
    main(["table"])
    out = capsys.readouterr().out
    assert "-0.80" in out and "0.48" in out
    main(["blind"])
    assert "10.1 deg" in capsys.readouterr().out
    main(["los", "--incidence", "44", "--heading", "-10.59"])
    assert "-0.68" in capsys.readouterr().out
    pytest.importorskip("matplotlib")
    main(["figure", "-o", str(tmp_path / "f.png")])
    assert (tmp_path / "f.png").stat().st_size > 10000
