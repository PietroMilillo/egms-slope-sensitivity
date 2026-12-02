import numpy as np
import pytest

from egms_slope import geometry as g

ASC = g.EXAMPLE_LOS["ascending T015 IW3 (incidence 44 deg)"]
DSC = g.EXAMPLE_LOS["descending T095 IW2 (incidence 40 deg)"]
ASPECTS = [0, 45, 90, 135, 180, 225, 270, 315]

# Table 1 of the note (docs/), ascending / descending, rounded to 2 decimals.
TABLE1 = {
    5: ([-0.19, -0.63, -0.74, -0.45, 0.06, 0.51, 0.62, 0.33], [-0.20, 0.28, 0.55, 0.46, 0.06, -0.41, -0.69, -0.60]),
    10: ([-0.25, -0.69, -0.80, -0.51, 0.00, 0.44, 0.55, 0.26], [-0.26, 0.21, 0.48, 0.39, 0.00, -0.48, -0.75, -0.66]),
    15: ([-0.31, -0.74, -0.85, -0.56, -0.06, 0.37, 0.47, 0.19], [-0.33, 0.14, 0.40, 0.32, -0.07, -0.54, -0.80, -0.71]),
    20: ([-0.37, -0.78, -0.89, -0.61, -0.13, 0.29, 0.39, 0.12], [-0.39, 0.06, 0.32, 0.24, -0.14, -0.59, -0.85, -0.77]),
    30: ([-0.47, -0.86, -0.95, -0.70, -0.25, 0.14, 0.23, -0.02], [-0.50, -0.08, 0.16, 0.08, -0.27, -0.69, -0.93, -0.85]),
}


@pytest.mark.parametrize("slope", sorted(TABLE1))
def test_table1(slope):
    asc, dsc = TABLE1[slope]
    np.testing.assert_allclose(g.sensitivity(ASC, ASPECTS, slope), asc, atol=0.0051)
    np.testing.assert_allclose(g.sensitivity(DSC, ASPECTS, slope), dsc, atol=0.0051)


def test_downslope_vector():
    s = g.downslope_vector([0, 90, 180, 270], 10)
    np.testing.assert_allclose(np.linalg.norm(s, axis=-1), 1.0)
    c, sn = np.cos(np.radians(10)), np.sin(np.radians(10))
    np.testing.assert_allclose(s[1], [c, 0, -sn], atol=1e-12)      # east-facing goes east and down
    np.testing.assert_allclose(s[0], [0, c, -sn], atol=1e-12)      # north-facing goes north and down


def test_los_vector_matches_egms():
    np.testing.assert_allclose(g.los_vector(44.0, -10.59), ASC, atol=0.002)
    np.testing.assert_allclose(g.los_vector(39.6, 191.87), DSC, atol=0.002)
    np.testing.assert_allclose(np.linalg.norm(g.los_vector(30, 15)), 1.0)


def test_left_looking_flips_north_component():
    # geometry only: a left-looking sensor on the same orbit sees from the other side
    assert g.los_vector(44.0, -10.59, "right")[1] < 0
    assert g.los_vector(44.0, -10.59, "left")[1] > 0


def test_south_facing_blind_slope():
    assert g.blind_slope(ASC, 180) == pytest.approx(10.1, abs=0.1)
    assert g.blind_slope(DSC, 180) == pytest.approx(9.7, abs=0.1)
    # near range (IW1): about 6 deg
    assert g.blind_slope([-0.524, -0.086, 0.847], 180) == pytest.approx(5.8, abs=0.1)
    assert abs(g.sensitivity(ASC, 180, g.blind_slope(ASC, 180))) < 1e-12
    assert np.isnan(g.blind_slope(ASC, 0))          # north-facing never reaches C = 0
    assert np.all(np.abs(g.sensitivity([ASC, DSC], 180, 20)) < 0.15)


def test_north_facing_weak_not_blind():
    assert abs(g.sensitivity(ASC, 0, 10)) == pytest.approx(0.25, abs=0.01)
    assert abs(g.sensitivity(ASC, 0, 20)) == pytest.approx(0.37, abs=0.01)


def test_project_and_mask():
    v, s = g.project([-8.0, 0.1], [-0.8, 0.05], [1.0, 1.0])
    assert v[0] == pytest.approx(10.0) and s[0] == pytest.approx(1.25)
    assert np.isnan(v[1]) and np.isnan(s[1])
    v, s = g.project(1.0, 0.5)
    assert v == pytest.approx(2.0) and s is None


def test_combine_wls_equal_noise():
    c = [g.sensitivity(ASC, 0, 15), g.sensitivity(DSC, 0, 15)]
    v_true = 7.0
    v, s = g.combine_wls(c, [ci * v_true for ci in c], [1.0, 1.0])
    assert v == pytest.approx(v_true)
    assert 1.0 / s == pytest.approx(g.effective_c(c))
    assert g.effective_c(c) == pytest.approx(0.45, abs=0.01)


@pytest.mark.parametrize("aspect,slope", [(90, 20), (270, 12), (60, 25)])
def test_plunge_recovers_translational_slope(aspect, slope):
    v = 10.0
    ca, cd = g.sensitivity(ASC, aspect, slope), g.sensitivity(DSC, aspect, slope)
    h, u, plunge, det = g.plunge_test(ca * v, cd * v, ASC, DSC, aspect)
    assert plunge == pytest.approx(slope, abs=1e-6)
    assert h == pytest.approx(v * np.cos(np.radians(slope)))


def test_plunge_conditioning():
    assert abs(g.plunge_test(1, 1, ASC, DSC, 90)[3]) == pytest.approx(0.97, abs=0.01)
    assert abs(g.plunge_test(1, 1, ASC, DSC, 0)[3]) < 0.01


def test_grid_shape():
    c, a, b = g.sensitivity_grid(ASC)
    assert c.shape == (len(b), len(a))
