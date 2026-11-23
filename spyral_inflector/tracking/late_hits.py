"""Where along the spiral inflector a lost particle hit an electrode, by GEOMETRY, and the late-hit counts built on it.

A slow particle takes longer to reach the same place, so the time of flight (or the hit step) does not say where a hit
is. The hit POINT does: it is mapped onto the design central trajectory of the run (the bem_reload design state
si_state_<tag>.pickle, already in the tracking frame, plus the bunch run's tracking-time shift_z), and its path coordinate
is s / s_total of the nearest point of that trajectory: 0 at the electrode entrance, 1 at the exit.
path_fraction_by_height is the ideal-spiral fallback when no design trajectory is at hand: the vertical velocity of the
ideal spiral is v cos(b), b = s / A running 0 -> 90 deg, so a point h below the exit height sits at
b = asin(1 - h / A), A = the height of the electrode entrance (top) above the exit.

The soft count (2026-11-23, soft_late_count) is the smooth variant of the late-hit count: every particle that passes the
part of the path at or past f within a margin m of the cathode surface counts (1 - d/m)^2, d = its smallest clearance
there (exact point-to-triangle distance to the cathode of the run's conductor mesh, cathode_mesh), and a hit at or past f
counts 1. It is computed after the run from the recorded trajectories (bunch.py --record).

numpy only (no field solver, no GPU, no package import), so it can be loaded and tested on its own; the soft count's
distance query imports scipy.spatial inside mesh_distance.
"""
import numpy as np

LATE_FRACTIONS = (0.5, 0.667, 0.75)        # the second half, the last third and the last quarter of the path
SOFT_MARGINS_MM = (1.0, 1.5, 2.0)          # the margins the soft count was looked at with (2026-11-23)


def path_fraction_on_trajectory(points, trj, chunk=20000):
    """s / s_total of the trajectory point nearest to each of `points` and the distance to it.

    points: (m, 3); trj: (n, 3) polyline, entrance first. The nearest point is the foot of the perpendicular on the
    nearest segment (clipped to the segment), so a point beside the trajectory gets the path coordinate of its own
    cross-section, and points before the entrance or past the exit clip to 0 or 1. Rows with a non-finite coordinate
    give NaN. Returns (fraction (m,), distance (m,)) in the units of the inputs."""
    p = np.atleast_2d(np.asarray(points, dtype=float))
    t = np.asarray(trj, dtype=float)
    if t.ndim != 2 or t.shape[1] != 3 or len(t) < 2:
        raise ValueError("trj must be an (n >= 2, 3) polyline, got shape {}".format(t.shape))
    a, d = t[:-1], np.diff(t, axis=0)                      # segment starts and vectors
    seg_len = np.linalg.norm(d, axis=1)
    s0 = np.concatenate([[0.0], np.cumsum(seg_len)])       # path length at each trajectory point
    s_tot = s0[-1]
    if not s_tot > 0.0:
        raise ValueError("trj has zero length")
    dd = np.where(seg_len > 0.0, seg_len ** 2, 1.0)
    frac = np.full(len(p), np.nan)
    dist = np.full(len(p), np.nan)
    good = np.all(np.isfinite(p), axis=1)
    idx = np.flatnonzero(good)
    for k in range(0, len(idx), chunk):
        sel = idx[k:k + chunk]
        q = p[sel]                                          # (c, 3)
        w = q[:, None, :] - a[None, :, :]                  # (c, n-1, 3)
        u = np.clip(np.einsum("cnk,nk->cn", w, d) / dd[None, :], 0.0, 1.0)
        r2 = np.sum((w - u[:, :, None] * d[None, :, :]) ** 2, axis=2)
        j = np.argmin(r2, axis=1)
        rows = np.arange(len(sel))
        frac[sel] = (s0[j] + u[rows, j] * seg_len[j]) / s_tot
        dist[sel] = np.sqrt(r2[rows, j])
    return frac, dist


def path_fraction_by_height(z, z_top, z_exit):
    """Ideal-spiral path fraction asin(1 - h / A) / 90 deg of points at height z: h = the distance from the exit height
    (the spiral's b = 90 deg) towards the entrance, A = |z_top - z_exit| (the electrode entrance). Take z_top and z_exit
    from the geometry (the design trajectory's first and last point), not from the hits. Works for a beam rising or
    falling; a point past the exit height gives 1, one beyond the entrance 0; NaN stays NaN."""
    A = abs(float(z_top) - float(z_exit))
    if not A > 0.0:
        raise ValueError("z_top and z_exit must differ")
    h = (np.asarray(z, dtype=float) - float(z_exit)) * np.sign(float(z_top) - float(z_exit))
    with np.errstate(invalid="ignore"):
        return np.degrees(np.arcsin(np.clip(1.0 - h / A, 0.0, 1.0))) / 90.0


def late_hits(crossed, hit_electrode, hit_point, electrode_names, trj, electrode="SI_Cathode", fractions=LATE_FRACTIONS,
              extra_from=None):
    """Particles lost on `electrode` (not crossed, hit_electrode == its index) and where along the path they hit.

    crossed, hit_electrode, hit_point (n, 3), electrode_names: as bunch.py saves them; trj: the design trajectory in the
    same frame (see design_trajectory). fractions: the path fractions to count from (a hit at or past f counts for f);
    extra_from: one more threshold (FullOpt's --cathode-late-from), counted under its own key. Returns a dict:
      n_hits         all particles lost on the electrode
      n_from         {f: number of those hitting at a path fraction >= f} for every f in fractions (+ extra_from)
      fraction       (n,) path fraction of every particle's hit on that electrode, NaN for the others
      distance_m     (n,) distance of those hits from the design trajectory, NaN for the others
    An electrode that is not in electrode_names gives zero counts."""
    names = [str(x) for x in electrode_names]
    n = len(crossed)
    fr = np.full(n, np.nan)
    di = np.full(n, np.nan)
    ths = list(fractions) + ([float(extra_from)] if extra_from is not None and float(extra_from) not in fractions else [])
    if electrode not in names:
        return {"n_hits": 0, "n_from": {float(f): 0 for f in ths}, "fraction": fr, "distance_m": di}
    on = (~np.asarray(crossed, dtype=bool)) & (np.asarray(hit_electrode) == names.index(electrode))
    if on.any():
        fr[on], di[on] = path_fraction_on_trajectory(np.asarray(hit_point, dtype=float)[on], trj)
    with np.errstate(invalid="ignore"):
        n_from = {float(f): int(np.sum(on & (fr >= f))) for f in ths}
    return {"n_hits": int(on.sum()), "n_from": n_from, "fraction": fr, "distance_m": di}


def design_trajectory(state, shift_z_m=0.0):
    """The design trajectory of a bunch run in its tracking frame: the design state's trj_design (bem_reload writes it
    already turned by the system rotation and shifted by shift_all) plus the run's tracking-time shift_z along z
    (bunch_<tag>.json 'shift_z_m'), as bunch.py places it. state: the dict or the path of si_state_<tag>.pickle."""
    if not isinstance(state, dict):
        import pickle
        with open(state, "rb") as fh:
            state = pickle.load(fh)
    t = np.array(state["trj_design"], dtype=float)
    t[:, 2] += float(shift_z_m or 0.0)
    return t


def late_key(f):
    """The json key of a path-fraction threshold: 0.5 -> 'p50', 0.667 -> 'p67', 0.75 -> 'p75'."""
    return "p{:02d}".format(int(round(100.0 * float(f))))


# ------------------------------------------------------------------------------------------------ soft count (2026-11-23)
def _load(state):
    if isinstance(state, dict):
        return state
    import pickle
    with open(state, "rb") as fh:
        return pickle.load(fh)


def _rows3(a, dtype):
    a = np.asarray(a, dtype=dtype)
    return a.T if a.ndim == 2 and a.shape[0] == 3 and a.shape[1] != 3 else a


def cathode_mesh(geometry_state, design_state, shift_z_m=0.0, electrode="SI_Cathode"):
    """The triangles of `electrode` of a run's conductor mesh, in the bunch run's tracking frame.

    geometry_state: the geometry's state.pickle (dict or path; its 'mesh' has verts, elems, domns, names and its
    trj_design is in the geometry frame); design_state: the bem_reload design state of the bunch run (si_state_<tag>.pickle,
    trj_design already turned by the system rotation R and shifted by shift_all); shift_z_m: the bunch run's tracking-time
    shift (bunch_<tag>.json 'shift_z_m'), applied to the conductors as bunch.py does. The mesh is turned by R
    (design_state['rotation_deg']) about z and translated by the mean of design trj - R(geometry trj), plus shift_z_m along z.
    Returns (V (nv, 3), T (nt, 3) int, info) with info = {rotation_deg, offset_m (3,), trj_mismatch_m}: trj_mismatch_m is
    the largest deviation of the two trajectories from that rigid motion (0 when they are the same trajectory)."""
    g, s = _load(geometry_state), _load(design_state)
    m = g["mesh"]
    V = _rows3(m["verts"], float)
    E = _rows3(m["elems"], int)
    names = {int(k): str(v) for k, v in dict(m["names"]).items()}
    codes = [k for k, v in names.items() if v == electrode]
    if not codes:
        raise ValueError("no {} in the mesh (names {})".format(electrode, sorted(set(names.values()))))
    if E.size and E.min() >= 1 and E.max() == len(V):    # a 1-based element table
        E = E - 1
    T = E[np.asarray(m["domns"]).astype(int) == codes[0]]
    R = float(s.get("rotation_deg", 0.0) or 0.0)
    c, sn = np.cos(np.radians(R)), np.sin(np.radians(R))

    def turn(p):
        return np.column_stack([c * p[:, 0] - sn * p[:, 1], sn * p[:, 0] + c * p[:, 1], p[:, 2]])

    tg, ts = np.asarray(g["trj_design"], float), np.asarray(s["trj_design"], float)
    if tg.shape != ts.shape:
        raise ValueError("geometry and design trajectories differ in shape ({} / {})".format(tg.shape, ts.shape))
    d = ts - turn(tg)
    off = d.mean(axis=0)
    mismatch = float(np.abs(d - off).max())
    off = off + np.array([0.0, 0.0, float(shift_z_m or 0.0)])
    return turn(V) + off, T, {"rotation_deg": R, "offset_m": off, "trj_mismatch_m": mismatch}


def closest_on_triangles(p, a, b, c):
    """Closest point to p on the triangle (a, b, c), row by row (all (k, 3)); Ericson, Real-Time Collision Detection 5.1.5."""
    ab, ac = b - a, c - a
    ap, bp, cp = p - a, p - b, p - c

    def dot(x, y):
        return np.einsum("ij,ij->i", x, y)

    d1, d2, d3, d4, d5, d6 = dot(ab, ap), dot(ac, ap), dot(ab, bp), dot(ac, bp), dot(ab, cp), dot(ac, cp)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    out = np.empty_like(p)
    done = np.zeros(len(p), dtype=bool)
    with np.errstate(divide="ignore", invalid="ignore"):
        cases = [((d1 <= 0) & (d2 <= 0), a),                                               # vertex a
                 ((d3 >= 0) & (d4 <= d3), b),                                              # vertex b
                 ((vc <= 0) & (d1 >= 0) & (d3 <= 0), a + (d1 / (d1 - d3))[:, None] * ab),  # edge ab
                 ((d6 >= 0) & (d5 <= d6), c),                                              # vertex c
                 ((vb <= 0) & (d2 >= 0) & (d6 <= 0), a + (d2 / (d2 - d6))[:, None] * ac),  # edge ac
                 ((va <= 0) & (d4 - d3 >= 0) & (d5 - d6 >= 0),                             # edge bc
                  b + ((d4 - d3) / ((d4 - d3) + (d5 - d6)))[:, None] * (c - b))]
        den = va + vb + vc
        face = a + (vb / den)[:, None] * ab + (vc / den)[:, None] * ac
    for msk, val in cases:
        msk = msk & ~done
        out[msk] = val[msk]
        done |= msk
    out[~done] = face[~done]
    return out


def mesh_distance(points, V, T, max_dist, chunk=20000):
    """Exact distance from each point to the triangle mesh (V, T) where it is below max_dist; inf elsewhere (and for
    non-finite rows). A point's nearest vertex lies within d + (longest edge) of it, and the centroid of the nearest
    triangle within min(nearest-vertex distance, max_dist) + (largest vertex-centroid distance): the k-d tree queries
    use those bounds, so no triangle closer than max_dist is missed."""
    from scipy.spatial import cKDTree                  # here, so the hit counts above need numpy only
    p = np.atleast_2d(np.asarray(points, dtype=float))
    out = np.full(len(p), np.inf)
    if len(p) == 0 or len(T) == 0 or not max_dist > 0.0:
        return out
    A, B, C = V[T[:, 0]], V[T[:, 1]], V[T[:, 2]]
    cen = (A + B + C) / 3.0
    e_max = float(max(np.linalg.norm(B - A, axis=1).max(), np.linalg.norm(C - B, axis=1).max(), np.linalg.norm(A - C, axis=1).max()))
    r_c = float(max(np.linalg.norm(X - cen, axis=1).max() for X in (A, B, C)))
    used = np.unique(T)
    tv, tc = cKDTree(V[used]), cKDTree(cen)
    good = np.flatnonzero(np.all(np.isfinite(p), axis=1))
    if len(good) == 0:
        return out
    dv, _ = tv.query(p[good], distance_upper_bound=max_dist + e_max)
    near = good[np.isfinite(dv)]
    dv = dv[np.isfinite(dv)]
    for k in range(0, len(near), chunk):
        sel, rad = near[k:k + chunk], np.minimum(dv[k:k + chunk], max_dist) + r_c
        lists = tc.query_ball_point(p[sel], rad)
        cnt = np.fromiter((len(x) for x in lists), dtype=int, count=len(lists))
        if cnt.sum() == 0:
            continue
        pi = np.repeat(np.arange(len(sel)), cnt)
        ti = np.fromiter((j for x in lists for j in x), dtype=int, count=int(cnt.sum()))
        q = closest_on_triangles(p[sel][pi], A[ti], B[ti], C[ti])
        dd = np.linalg.norm(p[sel][pi] - q, axis=1)
        best = np.full(len(sel), np.inf)
        np.minimum.at(best, pi, dd)
        out[sel] = best
    out[out >= max_dist] = np.inf
    return out


def soft_weight(d, margin):
    """The soft-count ramp: (1 - d/m)^2 for 0 <= d < m, 0 beyond; 1 at d = 0 (a hit), zero slope at d = m."""
    d = np.asarray(d, dtype=float)
    with np.errstate(invalid="ignore"):
        w = np.where(np.isfinite(d) & (d < margin), (1.0 - np.clip(d, 0.0, None) / margin) ** 2, 0.0)
    return w


def soft_late_count(crossed, hit_electrode, hit_point, electrode_names, trj, traj, traj_idx, V, T, margin_m, frm,
                    electrode="SI_Cathode"):
    """The soft late-cathode count of a bunch run: hits on `electrode` at or past the path fraction frm count 1 (every
    particle, exact, as late_hits); every RECORDED particle that is not such a hit counts soft_weight(d, margin_m), d = its
    smallest clearance to the electrode surface (V, T: cathode_mesh) over its recorded positions at or past frm (each
    sample mapped onto trj like a hit point). Particles lost on the electrode before frm count 0, as do particles that
    never reach frm (lost elsewhere first). A particle that passes the late part within the margin and is lost on another
    surface afterwards keeps its near-miss weight: the count only asks how close the late path came to the cathode.

    traj (rows, n_rec, 3) and traj_idx (n_rec,): bunch.py's recorded positions (NaN before injection and once a particle
    is gone) and which particles they are. If every particle is recorded the count is exact; otherwise the near-miss sum
    is scaled from the recorded non-hits to all non-hits (an estimate; n_near_rec says how many particles carry it).
    Returns a dict:
      margin_m, from, n_particles, n_recorded, exact (every particle recorded)
      n_hits_from   hits past frm (the plain count, every particle)
      near_sum_rec  sum of the weights of the recorded non-hits; n_near_rec how many of them have a weight > 0
      soft          n_hits_from + near_sum_rec * (non-hits / recorded non-hits): the count for every particle
      f_soft        soft / n_particles (the --w-cathode-late normalisation)
      clearance_m   (n_rec,) smallest clearance past frm (0 for a late hit, inf if never within the margin there)
      weight        (n_rec,) the weight of each recorded particle (1 for a late hit)
    margin_m = 0 gives the plain count (soft = n_hits_from) without any distance query."""
    n = len(crossed)
    frm = float(frm)
    lh = late_hits(crossed, hit_electrode, hit_point, electrode_names, trj, electrode=electrode, fractions=(frm,))
    on_hit = np.isfinite(lh["fraction"])                    # lost on the electrode (anywhere along the path)
    late = on_hit & (lh["fraction"] >= frm)
    n_late = int(late.sum())
    idx = np.asarray(traj_idx, dtype=int)
    tr = np.asarray(traj, dtype=float)
    n_rec = len(idx)
    clr = np.full(n_rec, np.inf)
    w = np.zeros(n_rec)
    res = {"margin_m": float(margin_m), "from": frm, "n_particles": int(n), "n_recorded": int(n_rec), "exact": bool(n_rec >= n),
           "n_hits_from": n_late, "near_sum_rec": 0.0, "n_near_rec": 0, "soft": float(n_late), "f_soft": n_late / max(n, 1),
           "clearance_m": clr, "weight": w}
    rec_late = late[idx]
    clr[rec_late] = 0.0
    w[rec_late] = 1.0
    if not margin_m > 0.0 or n_rec == 0:
        return res
    cand = ~on_hit[idx]                                     # recorded particles not lost on the electrode
    if tr.ndim != 3 or tr.shape[1] != n_rec:
        raise ValueError("traj must be (rows, {}, 3), got {}".format(n_rec, tr.shape))
    P = tr[:, cand, :].reshape(-1, 3)
    owner = np.tile(np.flatnonzero(cand), tr.shape[0])
    fin = np.all(np.isfinite(P), axis=1)
    P, owner = P[fin], owner[fin]
    dist = mesh_distance(P, V, T, margin_m)
    close = np.isfinite(dist)
    if close.any():
        fr, _ = path_fraction_on_trajectory(P[close], trj)
        keep = fr >= frm
        if keep.any():
            best = np.full(n_rec, np.inf)
            np.minimum.at(best, owner[close][keep], dist[close][keep])
            sel = np.isfinite(best) & cand
            clr[sel] = best[sel]
            w[sel] = soft_weight(best[sel], margin_m)
    nonhit_all = n - n_late
    nonhit_rec = n_rec - int(rec_late.sum())
    near = float(w[~rec_late].sum())
    scale = nonhit_all / nonhit_rec if nonhit_rec > 0 else 0.0
    soft = n_late + near * scale
    res.update(near_sum_rec=near, n_near_rec=int(np.sum(w[~rec_late] > 0)), soft=float(soft), f_soft=float(soft) / max(n, 1))
    return res
