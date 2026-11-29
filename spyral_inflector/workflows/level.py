"""Space charge in the loop: level the BUNCH centroid -- its mean height and mean vertical
angle at the asymptotic state (55 mm past the exit) -- with the EXIT TRUNCATION and the AXIAL
SHIFT as knobs, the spiral voltage staying the gap-centering knob (the inner solve of every
rebuild), on a run whose basis fields exist.

Each evaluation is one space-charge bunch run of --n core particles at the quad setting of
--best-json. A truncation change rebuilds the geometry (design-orbit build with both
truncations and dz fixed: only the inner voltage/centering solve runs), re-solves the spiral
basis field of the new electrodes (the quad basis fields are reused) and tracks; a dz change
is an exact translation of the assembly's field, design orbit and collision geometry at
tracking time (bunch --shift-z), no solve. Newton iterations on a measured 2x2 Jacobian
(finite differences --dt [deg], --ddz [m]), damped to --max-dt / --max-ddz per step, until
|height| < --tol-z and |angle| < --tol-zp. With --final the levelled setting is run with every
RFQ particle (core + injected tail) with space charge at --final-h cells, with a hand-off file.
No run without space charge unless --with-nosc; at --current-ma 0 the zero-current run is the only one.

    python -m spyral_inflector.workflows.level --run <run> --base-run <run> --bfield <map> --particles <beam file>
        --current-ma <mA> --best-json <quads json> --quads <basis turns...> [--vscale <x>] [--final]

Writes <run>/sc_level/ (geometries, basis fields and bunch runs per evaluation, the full runs,
hand-offs) and <run>/sc_level.md.
"""
import argparse
import json
import os
import pickle
import shutil
import subprocess
import sys
import time

import numpy as np


def main(argv=None):
    """Space-charge levelling of a run (command line: see the module docstring)."""
    PY = sys.executable

    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--run", required=True, help="run folder with geometry/summary.json, exit_plane.json, basis/ and steps/")
    p.add_argument("--best-json", default=None, help="scan json with the quad setting (default: basis/scan2_scan.json, else scan2_fine.json)")
    p.add_argument("--quads", type=float, nargs="+", default=None, help="basis rotation of the quads [deg] (default: from the run's spiral state)")
    p.add_argument("--base-run", required=True, help="the rotated field the run's geometry was optimized in")
    p.add_argument("--n", type=int, default=5000)
    p.add_argument("--h", type=float, default=0.004)
    p.add_argument("--resolve-every", type=int, default=10)   # 10 since 2026-09-15 23:50 (was 16)
    p.add_argument("--current-ma", type=float, required=True, help="beam current [mA]")
    p.add_argument("--vscale", type=float, default=1.0, help="operating spiral voltage as a multiple of the gap-centering value (FullOpt _vscale)")
    p.add_argument("--dt", type=float, default=0.3, help="finite-difference step of the exit truncation [deg]")
    p.add_argument("--ddz", type=float, default=0.001, help="finite-difference step of the axial shift [m]")
    p.add_argument("--max-dt", type=float, default=1.0)
    p.add_argument("--max-ddz", type=float, default=0.003)
    p.add_argument("--iters", type=int, default=3)
    p.add_argument("--tol-z", type=float, default=0.3e-3, help="[m]")
    p.add_argument("--tol-zp", type=float, default=2.0e-3, help="[rad]")
    p.add_argument("--target-z-mm", type=float, default=0.0,
                   help="(2026-11-23) the height the core loop aims at [mm]: Newton and --tol-z act on (height - target). Use it to aim "
                        "out a loop-to-every-particle offset measured at the same geometry. 0 = as before")
    p.add_argument("--target-zp-mrad", type=float, default=0.0,
                   help="(2026-11-23) the angle the core loop aims at [mrad], as --target-z-mm. 0 = as before")
    p.add_argument("--start-shift-mm", type=float, default=0.0,
                   help="(2026-11-23) start at the run's design orbit with the assembly shifted by this much along z [mm] (the dz knob: "
                        "an exact field translation, no rebuild). With --iters 0 and --final: the every-particle run at that shift, the "
                        "dz-only correction of a pass whose every-particle run missed. 0 = as before")
    p.add_argument("--res", type=float, default=None, help="resolution of the re-solved spiral basis [m]; default: the run's basis grid (and its box)")
    p.add_argument("--geo-h", type=float, default=0.005)
    p.add_argument("--geo-res", type=float, default=0.005,
                   help="potential grid of the design-orbit solve in each geometry rebuild [m]. Must "
                        "match what the run's shape was optimized at: measured 2026-09-19, 5 mm and "
                        "2.5 mm put the design point 0.263 deg of exit truncation and 0.130 mm of dz "
                        "apart while both report residuals inside tolerance")
    p.add_argument("--keep-quad-poles", dest="drop_quad_poles", action="store_false",
                   help="leave the grounded quad POLES in the re-solved spiral basis. They are dropped "
                        "by default since 2026-09-19, to MATCH the quad bases: those are now solved in "
                        "isolation (QuadBases.py), so a spiral basis that keeps the poles is not the "
                        "combination that was validated. Measured effect on the spiral field of "
                        "dropping them, with the bounding plates kept: 0.003 %% of peak")
    p.add_argument("--bquads", default=None, metavar="JSON",
                   help="analytic MAGNETIC quads added to the B map in every bunch run (a quad set, tracking/magquads.py; it turns "
                        "with the run's R). A run without electrostatic quads (knob n_quads = 0) needs no --best-json")
    p.add_argument("--final", action="store_true")
    p.add_argument("--final-h", type=float, default=0.002)
    p.add_argument("--final-resolve-every", type=int, default=8)
    p.add_argument("--with-nosc", action="store_true", help="--final also runs every particle with no space charge (off by default)")
    p.add_argument("--cathode-late-margin-mm", type=float, default=0.0,
                   help="(2026-11-23) > 0: the every-particle table also shows the SOFT late-cathode count past 0.5 / 0.667 / 0.75 within "
                        "this clearance of the cathode (late_hits.soft_late_count: hits there count 1, near misses (1 - d/margin)^2, from "
                        "bunch.py's 1,000 recorded particles, scaled to every particle). 0 = as before")
    p.add_argument("--particles", required=True, help="the injected beam file (TraceWin .dst or the 10-column text file)")
    p.add_argument("--bfield", required=True, help="the UNROTATED B map")
    a = p.parse_args(argv)

    RUN = os.path.abspath(a.run)
    BASIS0, STEPS0 = os.path.join(RUN, "basis"), os.path.join(RUN, "steps")
    OUT = os.path.join(RUN, "sc_level")
    os.makedirs(OUT, exist_ok=True)
    LOG = open(os.path.join(OUT, "log.txt"), "a", encoding="utf-8")


    def stamp(msg):
        line = "[{}] {}".format(time.strftime("%H:%M:%S"), msg)
        print(line, flush=True)
        LOG.write(line + "\n")
        LOG.flush()


    def jload(fn):
        with open(fn) as fh:
            return json.load(fh)


    def run_cmd(cmd, log_path):
        with open(log_path, "w", encoding="utf-8") as fh:
            r = subprocess.run([PY, "-u"] + [str(c) for c in cmd], stdout=fh, stderr=subprocess.STDOUT)
        if r.returncode != 0:
            raise SystemExit("{} failed (exit {}), see {}".format(cmd[0], r.returncode, log_path))


    from spyral_inflector.tracking.deck import particle_rows  # noqa: E402
    from spyral_inflector.tracking.geometry_point import build_geometry  # noqa: E402
    from spyral_inflector.tracking.late_hits import (LATE_FRACTIONS, cathode_mesh, design_trajectory, late_hits, late_key,  # noqa: E402
                                                     soft_late_count)

    geo0 = jload(os.path.join(RUN, "geometry", "summary.json"))
    knobs = dict(geo0["knobs"])
    opt0 = geo0["optimizer"]
    t_ent, t_exit0 = (opt0.get("truncations_deg") or [0.34, 0.77])
    dz0 = 1e-3 * opt0["dz_mm"]
    R = jload(os.path.join(RUN, "exit_plane.json"))["rotation_deg"]
    PHI = 90.0 + R
    ROT_BF = os.path.join(a.base_run, "bfield_rotated.pickle")
    ENERGY = float(particle_rows(a.particles, core=True)[:, 8].mean())
    with open(os.path.join(BASIS0, "si_state_spiral.pickle"), "rb") as fh:
        st_spiral = pickle.load(fh)
    QROT = a.quads or [float(x) for x in (st_spiral.get("quad_rotation_deg") or [16.0, 24.0])]
    n_quads = 2 if knobs.get("n_quads") is None else int(knobs["n_quads"])   # 0: no electrostatic quads (magquad runs)
    QROT = (QROT + [0.0] * n_quads)[:n_quads]
    if n_quads == 0:
        bj, best = "no electrostatic quads", {}
    else:
        bj = a.best_json or next((f for f in ("scan2_scan.json", "scan2_fine.json") if os.path.exists(os.path.join(BASIS0, f))), None)
        if bj is None:
            raise SystemExit("no scan json with the quad setting found in " + BASIS0)
        best = jload(bj if os.path.isabs(bj) else os.path.join(RUN, bj) if os.path.exists(os.path.join(RUN, bj)) else os.path.join(BASIS0, bj))["best"]
    BQUADS = os.path.abspath(a.bquads) if a.bquads else None
    BQUADS_SET = jload(BQUADS) if BQUADS else None
    quads = []                                    # (voltage, skew angle) per quad, N from the run
    for _i in range(1, n_quads + 1):
        quads += [best["q{}".format(_i)], best.get("alpha{}".format(_i), 0.0)]
    if n_quads < 3 and best.get("q3") is not None:
        # the 2-quad runs with a third, scan-only quad (triplet2wide); a 3-quad run already has q3 from the loop
        quads += [best["q3"], best.get("alpha3", 0.0)]
    # the re-solved spiral basis must sit on the run's basis grid (superposition needs identical grids)
    from PyPATools.field import Field  # noqa: E402
    _g = Field.from_file(os.path.join(BASIS0, "ef_itp_spiral.pickle")).grid
    GRID_RES = a.res or float(np.asarray(_g["x"], dtype=float)[1] - np.asarray(_g["x"], dtype=float)[0])
    GRID_BOX = [float(np.asarray(_g[c], dtype=float)[i]) for c in "xyz" for i in (0, -1)]
    quad_basis_files = ["ef_itp_q{}.pickle".format(i + 1) for i in range(len(quads) // 2)] + \
                       ["ef_itp_q{}skew.pickle".format(i + 1) for i in range(len(quads) // 2) if quads[2 * i + 1] != 0.0]
    stamp("SC LEVEL of {}: quads {} (from {}), basis rotation {}, R {:+.3f} deg; start exit truncation {:.3f} deg, dz {:+.2f} mm; "
          "{} mA, {} particles, {:.0f} mm cells; basis grid {:.1f} mm".format(
              os.path.basename(RUN), " ".join("{:+.0f}@{:g}".format(quads[2 * i], quads[2 * i + 1]) for i in range(len(quads) // 2)),
              os.path.basename(bj), QROT, R, t_exit0, 1e3 * dz0, a.current_ma, a.n, 1e3 * a.h, 1e3 * GRID_RES))
    if BQUADS_SET:
        stamp("  magnetic quads from {}: G {} T/m, turns {} deg on top of R, gap centre b {:.2f} mm (Baseline)".format(
            BQUADS, BQUADS_SET.get("G_T_per_m"), BQUADS_SET.get("alpha_deg"), float(BQUADS_SET.get("b_mm", float("nan")))))


    def geometry_for(t_exit):
        """The run's geometry rebuilt with the exit truncation t_exit (entrance and dz as in the run,
        the voltage from the inner centering solve) and its spiral basis field; the quad basis
        fields of the run are reused. Returns the basis dir."""
        key = "t{:.3f}".format(t_exit)
        gdir, sdir, bdir = (os.path.join(OUT, key, d) for d in ("geometry", "steps", "basis"))
        if abs(t_exit - t_exit0) < 1e-9:
            gdir, sdir, bdir = os.path.join(RUN, "geometry"), STEPS0, BASIS0
            return bdir
        if not os.path.exists(os.path.join(gdir, "summary.json")):
            if os.path.isdir(gdir):
                shutil.rmtree(gdir)
            stamp("  geometry at exit truncation {:.3f} deg (dz {:+.2f} mm fixed, voltage from the centering solve)".format(t_exit, 1e3 * dz0))
            build_geometry(gdir, sdir, ROT_BF, ENERGY, knobs=knobs, fix_truncations=(t_ent, t_exit), fix_dz=dz0, maxiter=0,
                           res=a.geo_res, h=a.geo_h, log=stamp)
        os.makedirs(bdir, exist_ok=True)
        if not os.path.exists(os.path.join(bdir, "ef_itp_spiral.pickle")):
            stamp("  spiral basis field of that geometry")
            run_cmd(["-m", "spyral_inflector.tracking.bem_reload", "--tag", "spiral", "--step-dir", sdir, "--voltages", os.path.join(gdir, "voltages.csv"),
                     "--state", os.path.join(gdir, "state.pickle"), "--out-dir", bdir, "--res", GRID_RES, "--box"] + GRID_BOX +
                    ["--h", a.geo_h, "--bfield", a.bfield, "--rotate-all", R] +
                    ((["--rotate-quads"] + QROT + ["--quad-voltages"] + [0] * n_quads) if n_quads else []) +
                    ["--energy-mev", ENERGY] + (["--drop", "D*"] if a.drop_quad_poles and n_quads else []),
                    os.path.join(bdir, "log_basis_spiral.txt"))
        for fn in quad_basis_files:
            if not os.path.exists(os.path.join(bdir, fn)):
                shutil.copyfile(os.path.join(BASIS0, fn), os.path.join(bdir, fn))
        return bdir


    def bunch(bdir, sdir, tag, extra):
        cmd = ["-m", "spyral_inflector.tracking.bunch", "--tag", "spiral", "--reload-dir", bdir, "--step-dir", sdir,
               "--particles", a.particles, "--bfield", a.bfield, "--phi", PHI, "--out-dir", OUT, "--out-tag", tag,
               "--basis-dir", bdir, "--superpose"] + quads + ["--current-ma", a.current_ma, "--vscale", "{:.6f}".format(a.vscale), "--handoff-frame", "machine",
               "--handoff-distance", 0.0] + (["--bquads", BQUADS] if BQUADS else []) + list(extra)
        run_cmd(cmd, os.path.join(OUT, "log_{}.txt".format(tag)))


    def measure(tag):
        s = jload(os.path.join(OUT, "bunch_{}.json".format(tag)))
        d = np.load(os.path.join(OUT, "bunch_{}.npz".format(tag)), allow_pickle=True)
        st = d["asym_state"]
        ok = d["crossed"] & np.all(np.isfinite(st), axis=1)
        if "is_tail" in d.files:
            ok &= ~d["is_tail"]
        z = st[ok, 2]
        v = st[ok, 3:6]
        zp = v[:, 2] / np.hypot(v[:, 0], v[:, 1])
        return {"z": float(z.mean()), "zp": float(zp.mean()), "z_rms": float(z.std()), "zp_rms": float(zp.std()),
                "transmission": s["transmission"], "n": int(ok.sum()), "tail": s.get("tail"),
                "voltage_V": s.get("voltages", {}).get("SI_Anode")}


    def late_cathode(tag, bdir):
        """2026-11-23: the SI_Cathode hits of a run and how many lie past 0.5 / 0.667 / 0.75 of the path through the inflector
        (hit points mapped onto the run's design trajectory, tracking/late_hits.py; never the time of flight). None without
        hit points or design state."""
        s = jload(os.path.join(OUT, "bunch_{}.json".format(tag)))
        d = np.load(os.path.join(OUT, "bunch_{}.npz".format(tag)), allow_pickle=True)
        state = os.path.join(bdir, "si_state_spiral.pickle")
        if not os.path.exists(state) or "hit_point" not in d.files:
            return None
        try:                                  # a diagnostic: never let it cost the report of an every-particle run
            res = late_hits(d["crossed"], d["hit_electrode"], d["hit_point"], d["electrode_names"],
                            design_trajectory(state, s.get("shift_z_m", 0.0)))
        except Exception as exc:
            stamp("  WARNING: late cathode hits not counted ({}: {})".format(type(exc).__name__, exc))
            return None
        out = {"n_cathode": res["n_hits"], "n_cathode_from": {late_key(f): res["n_from"][float(f)] for f in LATE_FRACTIONS},
               "n_particles": int(len(d["crossed"]))}
        if a.cathode_late_margin_mm > 0:      # 2026-11-23: the soft count past each threshold, from the recorded trajectories
            geo = os.path.join(os.path.dirname(bdir), "geometry", "state.pickle")
            try:
                dz = s.get("shift_z_m", 0.0)
                V, T, _info = cathode_mesh(geo, state, dz)
                trj = design_trajectory(state, dz)
                soft = {late_key(f): soft_late_count(d["crossed"], d["hit_electrode"], d["hit_point"], d["electrode_names"], trj, d["traj"],
                                                     d["traj_idx"], V, T, 1e-3 * a.cathode_late_margin_mm, f) for f in LATE_FRACTIONS}
                out.update(margin_mm=a.cathode_late_margin_mm, soft={k: r["soft"] for k, r in soft.items()},
                           soft_near={k: r["n_near_rec"] for k, r in soft.items()}, n_recorded=soft[late_key(LATE_FRACTIONS[0])]["n_recorded"])
            except Exception as exc:
                stamp("  WARNING: soft late-cathode count not computed ({}: {})".format(type(exc).__name__, exc))
        return out


    def _late_txt(lc):
        if not lc:
            return "-"
        c = [lc["n_cathode_from"][late_key(f)] for f in LATE_FRACTIONS]
        txt = "{} | {} / {} / {} ({} mA)".format(lc["n_cathode"], *c, " / ".join(
            "{:.4f}".format(a.current_ma * x / lc["n_particles"]) for x in c))
        if lc.get("soft"):
            txt += "; soft within {:g} mm {} ({} near of {} recorded)".format(
                lc["margin_mm"], " / ".join("{:.1f}".format(lc["soft"][late_key(f)]) for f in LATE_FRACTIONS),
                " / ".join(str(lc["soft_near"][late_key(f)]) for f in LATE_FRACTIONS), lc["n_recorded"])
        return txt


    def evaluate(t_exit, dz, label):
        bdir = geometry_for(t_exit)
        sdir = STEPS0 if bdir == BASIS0 else os.path.join(os.path.dirname(bdir), "steps")
        tag = "lvl_{}".format(label)
        if not os.path.exists(os.path.join(OUT, "bunch_{}.json".format(tag))):
            t0 = time.time()
            bunch(bdir, sdir, tag, ["--n", a.n] + (["--sc", "--h", a.h, "--resolve-every", a.resolve_every] if a.current_ma > 0 else []) +
                  ["--shift-z", "{:.10f}".format(dz - dz0), "--no-plot"])
            stamp("  {}: {:.0f} s".format(tag, time.time() - t0))
        m = measure(tag)
        m.update(t_exit=t_exit, dz=dz, tag=tag, basis=bdir)
        stamp("  truncation {:.3f} deg, dz {:+.2f} mm -> height {:+.2f} mm, angle {:+.1f} mrad (rms {:.1f} mm / {:.1f} mrad), T {:.1f} %, V {}".format(
            t_exit, 1e3 * dz, 1e3 * m["z"], 1e3 * m["zp"], 1e3 * m["z_rms"], 1e3 * m["zp_rms"], 100 * m["transmission"],
            "-" if m["voltage_V"] is None else "{:.0f} V".format(m["voltage_V"])))
        return m


    # ---------------------------------------------------------------- Newton on the measured Jacobian
    TZ, TZP = 1e-3 * a.target_z_mm, 1e-3 * a.target_zp_mrad      # 0, 0 unless aimed (2026-11-23)


    def inside(m):
        return abs(m["z"] - TZ) < a.tol_z and abs(m["zp"] - TZP) < a.tol_zp


    if TZ or TZP or a.start_shift_mm:
        stamp("  aim: height {:+.3f} mm, angle {:+.3f} mrad (tolerance {:.2f} mm / {:.2f} mrad about it); start shift {:+.4f} mm, {} Newton "
              "iterations at most".format(a.target_z_mm, a.target_zp_mrad, 1e3 * a.tol_z, 1e3 * a.tol_zp, a.start_shift_mm, a.iters))
    history = []
    t_exit, dz = t_exit0, dz0 + 1e-3 * a.start_shift_mm
    cur = evaluate(t_exit, dz, "0")
    history.append(cur)
    converged = inside(cur)
    for it in range(1, a.iters + 1):
        if converged:
            break
        stamp("iteration {}: Jacobian".format(it))
        mt = evaluate(min(t_exit + a.dt, 15.0), dz, "{}t".format(it))
        mz = evaluate(t_exit, dz + a.ddz, "{}z".format(it))
        dt_eff = mt["t_exit"] - t_exit
        J = np.array([[(mt["z"] - cur["z"]) / dt_eff, (mz["z"] - cur["z"]) / a.ddz],
                      [(mt["zp"] - cur["zp"]) / dt_eff, (mz["zp"] - cur["zp"]) / a.ddz]])
        stamp("  J = [[dz/dt {:+.2e} m/deg, dz/ddz {:+.3f}], [dzp/dt {:+.2e} rad/deg, dzp/ddz {:+.3f} rad/m]]".format(J[0, 0], J[0, 1], J[1, 0], J[1, 1]))
        try:
            step = -np.linalg.solve(J, np.array([cur["z"] - TZ, cur["zp"] - TZP]))
        except np.linalg.LinAlgError:
            stamp("  singular Jacobian; stopping")
            break
        scale = min(1.0, a.max_dt / max(abs(step[0]), 1e-12), a.max_ddz / max(abs(step[1]), 1e-12))
        step *= scale
        t_exit = float(np.clip(t_exit + step[0], 0.0, 15.0))
        dz = dz + float(step[1])
        stamp("  step: dt {:+.3f} deg, ddz {:+.2f} mm (damping {:.2f}) -> truncation {:.3f} deg, dz {:+.2f} mm".format(step[0], 1e3 * step[1], scale, t_exit, 1e3 * dz))
        cur = evaluate(t_exit, dz, str(it))
        history.append(cur)
        converged = inside(cur)
    stamp("levelled: exit truncation {:.3f} deg, dz {:+.2f} mm -> height {:+.2f} mm, angle {:+.1f} mrad ({})".format(
        t_exit, 1e3 * dz, 1e3 * cur["z"], 1e3 * cur["zp"], "converged" if converged else "not converged"))
    aim = {"target_z_m": TZ, "target_zp_rad": TZP, "start_shift_m": 1e-3 * a.start_shift_mm} if (TZ or TZP or a.start_shift_mm) else {}
    with open(os.path.join(OUT, "sc_level.json"), "w") as fh:
        json.dump({"vscale": a.vscale, "current_ma": a.current_ma, "n": a.n, "h_m": a.h, "resolve_every": a.resolve_every, "bfield": a.bfield, "particles": a.particles, "quads": quads, "quad_rotation_deg": QROT, "history": history, "t_exit_deg": t_exit, "dz_m": dz, "dz0_m": dz0,
                   "shift_z_m": dz - dz0, "converged": converged, "basis": cur["basis"],
                   "bquads": BQUADS, "bquads_set": BQUADS_SET, **aim}, fh, indent=2)

    # ---------------------------------------------------------------- final runs at the levelled setting
    final = {}
    if a.final:
        bdir = cur["basis"]
        sdir = STEPS0 if bdir == BASIS0 else os.path.join(os.path.dirname(bdir), "steps")
        runs = []
        if a.current_ma > 0:
            runs.append(("sc_all_level", ["--sc", "--h", a.final_h, "--resolve-every", a.final_resolve_every,
                                          "--sc-min-particles", 200]))
        if a.current_ma <= 0 or a.with_nosc:      # at 0 mA the zero-current run is the only run
            runs.append(("vac_all_level", []))
        for tag, extra in runs:
            if not os.path.exists(os.path.join(OUT, "bunch_{}.json".format(tag))):
                stamp("final run {}: every particle (core + injected tail) at truncation {:.3f} deg, dz {:+.2f} mm".format(tag, t_exit, 1e3 * dz))
                t0 = time.time()
                bunch(bdir, sdir, tag, ["--n", 10 ** 7, "--stragglers", "--shift-z", "{:.10f}".format(dz - dz0),
                                        "--save-openpmd", os.path.join(OUT, "handoff_{}.h5".format(tag))] + extra)
                stamp("  done in {:.0f} min".format((time.time() - t0) / 60))
            final[tag] = measure(tag)
            final[tag]["cathode_late"] = late_cathode(tag, bdir)
            stamp("  {}: cathode hits | past 0.5 / 0.667 / 0.75 of the path: {}".format(tag, _late_txt(final[tag]["cathode_late"])))

    # ---------------------------------------------------------------- report
    L = ["# Space-charge levelling of {}".format(os.path.basename(RUN)), "",
         "Quads {} at basis rotation {} deg (from {}); {:g} mA, {} core particles per evaluation at {:.0f} mm cells. Knobs: exit "
         "truncation (geometry rebuilt, spiral voltage from the centering solve, spiral basis re-solved, quad bases reused) and axial "
         "shift of the whole assembly (exact field translation). Targets: centroid height and mean vertical angle vz/v_long of the "
         "transmitted core at 55 mm past the exit. Start: the run's design orbit (truncation {:.3f} deg, dz {:+.2f} mm).".format(
             " ".join("{:+.0f} V @ {:g} deg".format(quads[2 * i], quads[2 * i + 1]) for i in range(len(quads) // 2)), QROT, os.path.basename(bj),
             a.current_ma, a.n, 1e3 * a.h, t_exit0, 1e3 * dz0), "",
         ("Magnetic quads (analytic, added to the B map, turning with R): G {} T/m, turns {} deg on top of R, gap centre b = {:.2f} mm "
          "(Baseline), from `{}`.".format(BQUADS_SET.get("G_T_per_m"), BQUADS_SET.get("alpha_deg"), float(BQUADS_SET.get("b_mm", float("nan"))),
                                          BQUADS) if BQUADS_SET else "No magnetic quads."), "",
         "| evaluation | exit trunc [deg] | dz [mm] | V [V] | height [mm] | angle [mrad] | rms height | rms angle | transmission |",
         "|---|---|---|---|---|---|---|---|---|"]
    for m in history:
        L.append("| {} | {:.3f} | {:+.2f} | {} | {:+.2f} | {:+.1f} | {:.1f} | {:.1f} | {:.1f} % |".format(
            m["tag"], m["t_exit"], 1e3 * m["dz"], "-" if m["voltage_V"] is None else "{:.0f}".format(m["voltage_V"]), 1e3 * m["z"], 1e3 * m["zp"],
            1e3 * m["z_rms"], 1e3 * m["zp_rms"], 100 * m["transmission"]))
    L += ["", "**Levelled: exit truncation {:.3f} deg, dz {:+.2f} mm (shift {:+.2f} mm from the run); height {:+.2f} mm, angle {:+.1f} mrad ({}).**".format(
        t_exit, 1e3 * dz, 1e3 * (dz - dz0), 1e3 * cur["z"], 1e3 * cur["zp"], "converged" if converged else "not converged")]
    if aim:
        L += ["", "Aimed loop: height {:+.3f} mm, angle {:+.3f} mrad (the tolerances act about these); start shift {:+.4f} mm from the run's "
              "dz; at most {} Newton iterations. The every-particle row below is measured about zero.".format(
                  a.target_z_mm, a.target_zp_mrad, a.start_shift_mm, a.iters)]
    if final:
        L += ["", "## Every particle at the levelled setting", "", "| run | transmitted | core | tail | height [mm] | angle [mrad] | rms angle | "
              "cathode hits | cathode past 0.5 / 0.667 / 0.75 of the path [particles (mA)]{} |".format(
                  "; soft count within {:g} mm of the cathode past each".format(a.cathode_late_margin_mm) if a.cathode_late_margin_mm > 0 else ""),
              "|---|---|---|---|---|---|---|---|---|"]
        for tag, label in ([("vac_all_level", "no space charge")] +
                           ([("sc_all_level", "{:g} mA".format(a.current_ma))] if a.current_ma > 0 else [])):
            m = final.get(tag)
            if not m:
                continue
            t = m.get("tail") or {}
            L.append("| {} | {:.2f} % | {} | {} | {:+.2f} | {:+.1f} | {:.1f} | {} |".format(
                label, 100 * m["transmission"], "{:.2f} %".format(100 * t["core_transmission"]) if t else "-",
                "{:.2f} %".format(100 * t["tail_transmission"]) if t else "-", 1e3 * m["z"], 1e3 * m["zp"], 1e3 * m["zp_rms"],
                _late_txt(m.get("cathode_late")) if m.get("cathode_late") else "- | -"))
        L += ["", "Hand-off files: {} (machine frame, electrode exit).".format(
                  ", ".join("`sc_level/handoff_{}.h5`".format(t) for t in ("sc_all_level", "vac_all_level") if t in final)),
              "The levelled geometry: the STEP files of `sc_level/{}/steps` (exit truncation {:.3f} deg) shifted by {:+.2f} mm along z; "
              "the exit plate moves with it, so the plate-rule rotation should be re-solved before a Baseline export.".format(
                  "t{:.3f}".format(t_exit) if abs(t_exit - t_exit0) > 1e-9 else "..", t_exit, 1e3 * (dz - dz0))]
    with open(os.path.join(RUN, "sc_level.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    stamp("report -> {}".format(os.path.join(RUN, "sc_level.md")))


if __name__ == "__main__":
    main()
