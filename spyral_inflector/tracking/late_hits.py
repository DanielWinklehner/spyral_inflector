"""Where along the spiral inflector a lost particle hit an electrode, by GEOMETRY, and the late-hit counts built on it.

A slow particle takes longer to reach the same place, so the time of flight (or the hit step) does not say where a hit
is. The hit POINT does: it is mapped onto the design central trajectory of the run (the bem_reload design state
si_state_<tag>.pickle, already in the tracking frame, plus the bunch run's tracking-time shift_z), and its path coordinate
is s / s_total of the nearest point of that trajectory: 0 at the electrode entrance, 1 at the exit.
path_fraction_by_height is the ideal-spiral fallback when no design trajectory is at hand: the vertical velocity of the
ideal spiral is v cos(b), b = s / A running 0 -> 90 deg, so a point h below the exit height sits at
b = asin(1 - h / A), A = the height of the electrode entrance (top) above the exit.

numpy only (no field solver, no GPU, no package import), so it can be loaded and tested on its own.
"""
import numpy as np

LATE_FRACTIONS = (0.5, 0.667, 0.75)        # the second half, the last third and the last quarter of the path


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
