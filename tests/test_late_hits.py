"""Synthetic tests of spyral_inflector/tracking/late_hits.py (numpy only).

The module is loaded from its file, not through the package: importing spyral_inflector pulls in the field solvers
(and with them OpenCL / the GPU), which these tests must not touch.

    python -m pytest -q tests/test_late_hits.py
"""
import importlib.util
import os
import sys

import numpy as np
import pytest

_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "spyral_inflector", "tracking", "late_hits.py")
_spec = importlib.util.spec_from_file_location("late_hits_under_test", _PATH)
lh = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(lh)


def _arc(n=2001, radius=0.06):
    """A quarter circle in the x-y plane, entrance at angle 0: s / s_total of a point is its angle / 90 deg."""
    th = np.linspace(0.0, 0.5 * np.pi, n)
    return np.column_stack([radius * np.cos(th), radius * np.sin(th), np.zeros(n)])


def test_module_imports_numpy_only():
    import ast
    tree = ast.parse(open(_PATH, encoding="utf-8").read())
    imports = {al.name.split(".")[0] for nd in ast.walk(tree) if isinstance(nd, ast.Import) for al in nd.names}
    imports |= {(nd.module or ".").split(".")[0] if nd.level == 0 else "." for nd in ast.walk(tree) if isinstance(nd, ast.ImportFrom)}
    assert imports <= {"numpy", "pickle"}, imports


def test_points_on_and_beside_the_trajectory():
    trj = _arc()
    th0 = np.radians([0.0, 10.0, 45.0, 60.0, 89.0, 90.0])
    on = np.column_stack([0.06 * np.cos(th0), 0.06 * np.sin(th0), np.zeros(len(th0))])
    f, d = lh.path_fraction_on_trajectory(on, trj)
    assert np.allclose(f, th0 / (0.5 * np.pi), atol=1e-6)
    assert np.all(d < 1e-6)
    # off the trajectory in its own cross-section (radially and vertically): the same path coordinate (to the chord error
    # of the 2001-point polyline), the offset as distance
    for dr, dz in ((+0.009, 0.0), (-0.009, 0.0), (0.0, -0.012), (0.007, 0.005)):
        off = np.column_stack([(0.06 + dr) * np.cos(th0), (0.06 + dr) * np.sin(th0), np.full(len(th0), dz)])
        f2, d2 = lh.path_fraction_on_trajectory(off, trj)
        assert np.allclose(f2, th0 / (0.5 * np.pi), atol=1e-4)
        assert np.allclose(d2, np.hypot(dr, dz), atol=1e-6)


def test_clipping_and_nan():
    trj = _arc()
    pts = np.array([[0.06, -0.02, 0.0],      # before the entrance (angle < 0)
                    [-0.02, 0.06, 0.0],      # past the exit (angle > 90 deg)
                    [np.nan, 0.0, 0.0]])
    f, d = lh.path_fraction_on_trajectory(pts, trj)
    assert f[0] == pytest.approx(0.0, abs=1e-12)
    assert f[1] == pytest.approx(1.0, abs=1e-12)
    assert np.isnan(f[2]) and np.isnan(d[2])


def test_chunking_gives_the_same_answer():
    trj = _arc(301)
    rng = np.random.default_rng(1)
    th = rng.uniform(0.0, 0.5 * np.pi, 5000)
    r = 0.06 + rng.uniform(-0.01, 0.01, 5000)
    pts = np.column_stack([r * np.cos(th), r * np.sin(th), rng.uniform(-0.01, 0.01, 5000)])
    f1, d1 = lh.path_fraction_on_trajectory(pts, trj)
    f2, d2 = lh.path_fraction_on_trajectory(pts, trj, chunk=7)
    assert np.array_equal(f1, f2) and np.array_equal(d1, d2)


def test_bad_trajectory():
    with pytest.raises(ValueError):
        lh.path_fraction_on_trajectory(np.zeros((1, 3)), np.zeros((1, 3)))
    with pytest.raises(ValueError):
        lh.path_fraction_on_trajectory(np.zeros((1, 3)), np.zeros((5, 3)))


def test_height_formula_ideal_spiral():
    A = 0.09
    b = np.radians(np.linspace(0.0, 90.0, 19))
    z = -A * (1.0 - np.sin(b))                 # rising beam, entrance (top) at -A, exit at 0
    assert np.allclose(lh.path_fraction_by_height(z, -A, 0.0), b / (0.5 * np.pi), atol=1e-9)
    assert np.allclose(lh.path_fraction_by_height(-z, +A, 0.0), b / (0.5 * np.pi), atol=1e-9)     # falling beam
    assert np.allclose(lh.path_fraction_by_height(z + 0.004, -A + 0.004, 0.004), b / (0.5 * np.pi), atol=1e-9)   # shifted
    assert lh.path_fraction_by_height(0.002, -A, 0.0) == pytest.approx(1.0)       # past the exit height
    assert lh.path_fraction_by_height(-A - 0.01, -A, 0.0) == pytest.approx(0.0)   # beyond the entrance
    assert np.isnan(lh.path_fraction_by_height(np.nan, -A, 0.0))
    with pytest.raises(ValueError):
        lh.path_fraction_by_height(0.0, 0.01, 0.01)


def _bunch(trj):
    """Ten particles: cathode hits at known path fractions, an anode hit, a crossed one flagged on the cathode, misses."""
    names = np.array(["Housing", "SI_Anode", "SI_Cathode"])
    deg = np.array([5.0, 44.9, 45.05, 60.0, 60.1, 67.6, 89.0, 70.0, 80.0, 0.0])
    hit = np.array([2, 2, 2, 2, 2, 2, 2, 1, 2, -1])
    crossed = np.array([False] * 8 + [True, True])
    th = np.radians(deg)
    pts = np.column_stack([0.069 * np.cos(th), 0.069 * np.sin(th), -0.004 * np.ones(len(th))])
    pts[hit < 0] = np.nan
    return crossed, hit, pts, names


def test_late_hits_counts():
    trj = _arc()
    crossed, hit, pts, names = _bunch(trj)
    res = lh.late_hits(crossed, hit, pts, names, trj, extra_from=0.6)
    # cathode, not crossed: 5, 44.9, 45.05, 60, 60.1, 67.6, 89 deg = 7 (the anode hit and the crossed one do not count)
    assert res["n_hits"] == 7
    assert res["n_from"][0.5] == 5                 # 45.05 deg (0.5006) counts, 44.9 deg (0.4989) does not
    assert res["n_from"][0.667] == 3               # 60.1 deg (0.6678) counts, 60.0 deg (0.66667) does not
    assert res["n_from"][0.75] == 2                # 67.6 and 89 deg
    assert res["n_from"][0.6] == 4
    assert np.isnan(res["fraction"][7]) and np.isnan(res["fraction"][8]) and np.isnan(res["fraction"][9])
    assert np.allclose(res["distance_m"][:7], np.hypot(0.009, 0.004), atol=1e-6)
    # a threshold already in the list is not counted twice, and a missing electrode gives zeros
    assert set(lh.late_hits(crossed, hit, pts, names, trj, extra_from=0.5)["n_from"]) == set(lh.LATE_FRACTIONS)
    none = lh.late_hits(crossed, hit, pts, names[:2], trj)
    assert none["n_hits"] == 0 and all(v == 0 for v in none["n_from"].values())


def test_design_trajectory_and_keys():
    trj = _arc(11)
    t = lh.design_trajectory({"trj_design": trj}, shift_z_m=0.003)
    assert np.allclose(t[:, 2], 0.003) and np.allclose(t[:, :2], trj[:, :2])
    assert np.allclose(trj[:, 2], 0.0)                 # the state is not changed in place
    assert [lh.late_key(f) for f in lh.LATE_FRACTIONS] == ["p50", "p67", "p75"]
