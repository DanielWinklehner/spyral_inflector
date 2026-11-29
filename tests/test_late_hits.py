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


def _imports(nodes):
    import ast
    out = set()
    for nd in nodes:
        if isinstance(nd, ast.Import):
            out |= {al.name.split(".")[0] for al in nd.names}
        elif isinstance(nd, ast.ImportFrom):
            out.add((nd.module or ".").split(".")[0] if nd.level == 0 else ".")
    return out


def test_module_imports_numpy_only():
    """numpy at module level; pickle and scipy.spatial (the soft count's distance query) only inside functions."""
    import ast
    tree = ast.parse(open(_PATH, encoding="utf-8").read())
    assert _imports(tree.body) <= {"numpy"}, _imports(tree.body)
    assert _imports(ast.walk(tree)) <= {"numpy", "pickle", "scipy"}, _imports(ast.walk(tree))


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


# ------------------------------------------------------------------------------------------------ soft count (2026-11-23)
def _brute_distance(P, V, T):
    a, b, c = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    out = np.empty(len(P))
    for k, p in enumerate(P):
        pp = np.repeat(p[None, :], len(T), axis=0)
        out[k] = np.linalg.norm(pp - lh.closest_on_triangles(pp, a, b, c), axis=1).min()
    return out


def _bumpy_mesh(n=13, seed=3):
    """A wavy, irregularly triangulated sheet over [-0.02, 0.02]^2 (z ~ +-2 mm) with uneven triangles."""
    rng = np.random.default_rng(seed)
    g = np.linspace(-0.02, 0.02, n)
    X, Y = np.meshgrid(g, g, indexing="ij")
    X = X + rng.uniform(-0.4, 0.4, X.shape) * (g[1] - g[0])
    Y = Y + rng.uniform(-0.4, 0.4, Y.shape) * (g[1] - g[0])
    Z = 0.002 * np.sin(150 * X) * np.cos(110 * Y)
    V = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])
    T = []
    for i in range(n - 1):
        for j in range(n - 1):
            p, q, r, s = i * n + j, (i + 1) * n + j, (i + 1) * n + j + 1, i * n + j + 1
            T += [[p, q, r], [p, r, s]] if (i + j) % 2 else [[p, q, s], [q, r, s]]
    return V, np.array(T)


def test_closest_point_on_triangle_against_sampling():
    rng = np.random.default_rng(5)
    a, b, c = (rng.normal(size=(1, 3)) for _ in range(3))
    u, v = np.meshgrid(np.linspace(0, 1, 401), np.linspace(0, 1, 401))
    m = u + v <= 1.0
    S = a + u[m][:, None] * (b - a) + v[m][:, None] * (c - a)          # dense samples of the triangle
    P = rng.normal(scale=2.0, size=(60, 3))
    q = lh.closest_on_triangles(P, np.repeat(a, 60, 0), np.repeat(b, 60, 0), np.repeat(c, 60, 0))
    d = np.linalg.norm(P - q, axis=1)
    ds = np.array([np.linalg.norm(S - p, axis=1).min() for p in P])
    assert np.all(d <= ds + 1e-12)                       # never farther than the best sample
    assert np.allclose(d, ds, atol=1e-2)                 # and as close as the sampling resolves


def test_mesh_distance_is_exact_below_the_cap():
    V, T = _bumpy_mesh()
    rng = np.random.default_rng(7)
    P = np.column_stack([rng.uniform(-0.025, 0.025, 3000), rng.uniform(-0.025, 0.025, 3000), rng.uniform(-0.006, 0.006, 3000)])
    P[5] = np.nan
    ref = _brute_distance(np.nan_to_num(P), V, T)
    for cap in (0.001, 0.002, 0.005):
        d = lh.mesh_distance(P, V, T, cap)
        d7 = lh.mesh_distance(P, V, T, cap, chunk=7)
        assert np.array_equal(d, d7)
        inside = np.isfinite(d)
        assert np.isinf(d[5])
        ok = np.arange(len(P)) != 5
        assert np.array_equal(inside[ok], (ref < cap)[ok])
        assert np.allclose(d[inside], ref[inside], rtol=0, atol=1e-12)
    assert np.all(np.isinf(lh.mesh_distance(P, V, T, 0.0)))


def test_soft_weight():
    w = lh.soft_weight([0.0, 0.5e-3, 1e-3, 2e-3, np.inf, np.nan, -1e-4], 1e-3)
    assert np.allclose(w, [1.0, 0.25, 0.0, 0.0, 0.0, 0.0, 1.0])


def _plane_mesh(z0=-0.004):
    """The 'cathode': a flat plane z = z0 under the arc, two triangles; plus two 'anode' triangles far above."""
    V = np.array([[-0.02, -0.02, z0], [0.09, -0.02, z0], [0.09, 0.09, z0], [-0.02, 0.09, z0],
                  [0.0, 0.0, 0.05], [0.01, 0.0, 0.05], [0.0, 0.01, 0.05]])
    E = np.array([[0, 1, 2], [0, 2, 3], [4, 5, 6], [4, 6, 5]])
    return V, E, np.array([2, 2, 1, 1]), {1: "SI_Anode", 2: "SI_Cathode"}


def _soft_bunch():
    """Seven particles on the arc of _arc (z = 0 is the design height, the cathode plane at -4 mm), recorded every ~1 mm:
    0  clearance 0.5 mm all the way                         -> past 0.5: (1 - 0.5)^2 = 0.25 at a 1 mm margin
    1  clearance 0.5 mm up to 40 deg, 3 mm after          -> 0 past 0.5
    2  clearance 3 mm                                       -> 0
    3  cathode hit at 60 deg (positions NaN after)         -> 1 past 0.5 (and past 0.6667), 0 past 0.75
    4  cathode hit at 30 deg                                -> 0 (lost before the late part)
    5  clearance 0.2 mm from 50 to 65 deg, then lost on the anode at 80 deg -> (1 - 0.2)^2 = 0.64 past 0.5
    6  never injected (NaN)                                 -> 0"""
    deg = np.linspace(0.0, 90.0, 91)
    th = np.radians(deg)
    zc = -0.004
    clear = np.full((7, len(deg)), 0.003)
    clear[0] = 0.0005
    clear[1, deg <= 40.0] = 0.0005
    clear[5, (deg >= 50.0) & (deg <= 65.0)] = 0.0002
    traj = np.empty((len(deg), 7, 3))
    for j in range(7):
        traj[:, j, 0], traj[:, j, 1], traj[:, j, 2] = 0.06 * np.cos(th), 0.06 * np.sin(th), zc + clear[j]
    traj[deg > 60.0, 3] = np.nan
    traj[deg > 30.0, 4] = np.nan
    traj[deg > 80.0, 5] = np.nan
    traj[:, 6] = np.nan
    names = np.array(["Housing", "SI_Anode", "SI_Cathode"])
    hit = np.array([-1, -1, -1, 2, 2, 1, -1])
    crossed = np.array([True, True, True, False, False, False, False])
    hp = np.full((7, 3), np.nan)
    for j, dg in ((3, 60.0), (4, 30.0), (5, 80.0)):
        hp[j] = [0.06 * np.cos(np.radians(dg)), 0.06 * np.sin(np.radians(dg)), zc if j != 5 else 0.004]
    return crossed, hit, hp, names, traj.astype(np.float32)


def test_soft_late_count_synthetic():
    trj = _arc()
    V, E, dom, nm = _plane_mesh()
    T = E[dom == 2]
    crossed, hit, hp, names, traj = _soft_bunch()
    idx = np.arange(7)
    r = lh.soft_late_count(crossed, hit, hp, names, trj, traj, idx, V, T, 0.001, 0.5)
    assert r["exact"] and r["n_hits_from"] == 1
    assert np.allclose(r["weight"], [0.25, 0.0, 0.0, 1.0, 0.0, 0.64, 0.0], atol=1e-6)
    assert r["clearance_m"][0] == pytest.approx(0.0005, abs=1e-8) and r["clearance_m"][5] == pytest.approx(0.0002, abs=1e-8)
    assert r["n_near_rec"] == 2 and r["near_sum_rec"] == pytest.approx(0.89, abs=1e-6)
    assert r["soft"] == pytest.approx(1.89, abs=1e-6) and r["f_soft"] == pytest.approx(1.89 / 7, abs=1e-7)
    # past 0.75 (67.5 deg): particle 3's hit (60 deg) and particle 5's near miss (50-65 deg) are no longer late; 0 still is
    r75 = lh.soft_late_count(crossed, hit, hp, names, trj, traj, idx, V, T, 0.001, 0.75)
    assert r75["n_hits_from"] == 0 and r75["soft"] == pytest.approx(0.25, abs=1e-6)
    # a 2 mm margin: (1 - 0.25)^2 and (1 - 0.1)^2
    r2 = lh.soft_late_count(crossed, hit, hp, names, trj, traj, idx, V, T, 0.002, 0.5)
    assert r2["soft"] == pytest.approx(1.0 + 0.5625 + 0.81, abs=1e-6)
    # margin 0: the plain count, no distance query
    r0 = lh.soft_late_count(crossed, hit, hp, names, trj, traj, idx, V, T, 0.0, 0.5)
    assert r0["soft"] == r0["n_hits_from"] == lh.late_hits(crossed, hit, hp, names, trj, fractions=(0.5,))["n_from"][0.5]
    for rr in (r, r75, r2, r0):
        assert rr["soft"] >= rr["n_hits_from"]


def test_soft_late_count_scales_a_recorded_subsample():
    """Fourteen particles = the seven twice; only the first seven recorded: the hits are counted over all fourteen, the
    near-miss sum of the recorded non-hits scaled by (14 - 2) / (7 - 1)."""
    trj = _arc()
    V, E, dom, nm = _plane_mesh()
    T = E[dom == 2]
    crossed, hit, hp, names, traj = _soft_bunch()
    cr2, hit2, hp2 = np.r_[crossed, crossed], np.r_[hit, hit], np.r_[hp, hp]
    r = lh.soft_late_count(cr2, hit2, hp2, names, trj, traj, np.arange(7), V, T, 0.001, 0.5)
    assert not r["exact"] and r["n_hits_from"] == 2 and r["n_particles"] == 14
    assert r["soft"] == pytest.approx(2 + 0.89 * 12 / 6, abs=1e-6)


def test_cathode_mesh_frame():
    V, E, dom, nm = _plane_mesh()
    trj = _arc(21)
    R = 30.0
    c, s = np.cos(np.radians(R)), np.sin(np.radians(R))
    turn = lambda p: np.column_stack([c * p[:, 0] - s * p[:, 1], s * p[:, 0] + c * p[:, 1], p[:, 2]])   # noqa: E731
    geo = {"mesh": {"verts": V.T, "elems": (E + 1).T, "domns": dom, "names": nm}, "trj_design": trj}   # (3, n) and 1-based
    des = {"rotation_deg": R, "trj_design": turn(trj) + [0.0, 0.0, 0.002]}
    Vt, Tt, info = lh.cathode_mesh(geo, des, shift_z_m=0.001)
    assert np.array_equal(Tt, E[dom == 2])
    assert np.allclose(Vt, turn(V) + [0.0, 0.0, 0.003], atol=1e-15)
    assert info["trj_mismatch_m"] < 1e-15 and info["rotation_deg"] == R
    with pytest.raises(ValueError):
        lh.cathode_mesh(geo, des, electrode="SI_Other")
