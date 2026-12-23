#!/usr/bin/env python3
"""
Proxima P8A — Independent 3D Verification, Frame Cross-Check, Controls, and Quiet-Start Capture.

Addresses every requirement of P8A in Astra's Proxima-P8-Preface.md:
1. Full 3D (x, y, z, vx, vy, vz) independent verification of Astra's 24 h (P7) and 84 h (P8)
   baselines in BOTH the inertial laboratory frame and the translating carriage frame, with
   separate quadrature refinement (n_phi = 24, 48, 96) and integrator refinement (max_step =
   300, 120, 30 s; rtol = 1e-10, 1e-12), plus dense sub-period extrema sampling (every 10 s!).
2. Decisive physics controls isolating what alternating focusing actually buys:
   - Gravity OFF (zero-force control)
   - Three radii FROZEN at t=0 (R_c=12 cm, R_f=45 cm), at t=T/2 (R_c=45 cm, R_f=12 cm),
     and at midpoint (R=28.5 cm)
   - Equal-mass 50 kg single coaxial ring centered at X(t) (R=12 cm)
   - Equal-mass 50 kg 4-ring Maxwell carriage centered at X(t) (zero-tide neutral control)
   - Conventional open-loop gravitational tow (50 kg ring positioned ahead/behind to match
     exact A(t) — tested at zero initial velocity AND with small 0.15 um/s perturbation!)
   - Stationary working Paul trap (X(t) = 0 for 84 h)
3. Capture from an initially quiet source configuration (distinct from initial loading inside
   a working trap!):
   - (a) Naive amplitude ramp around R=28.5 cm (showing Earnshaw radial ejection because
         <T_xx> turns strongly negative when A_r -> 0!)
   - (b) Exact zero-DC quiet-start ramp from static zero-tide park (eta: 0 -> 1 over 6 drive
         periods keeping <T_xx> = 0 at every instant!) followed by the 60 cm / 60 h journey.
"""
import csv
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

from p8_core import (
    G, R_MIN, R_MAX, R_MID, A_STROKE, D_FLANK, M_TOT,
    M_CENTER, M_FLANK_EACH, OMEGA_BASE, T_DRIVE,
    R_C_QUIET, R_F_QUIET,
    zero_dc_ring_radii, ring_acc_3d, ring_acc_and_tide_3d,
    maxwell_4ring_params, quintic_track,
)

DATA_DIR = Path(__file__).resolve().parents[1] / "p8_data"
DATA_DIR.mkdir(exist_ok=True)


def run_3d_baseline(mode="P8", frame="lab", n_phi=48, max_step=120.0, rtol=1e-11, atol=1e-15):
    """Independent full 3D (x, y, z, vx, vy, vz) integration in lab or translating carriage frame."""
    end_s = (24.0 if mode == "P7" else 84.0) * 3600.0

    def track_fn(t):
        if mode == "P7":
            return 0.5e-10 * t * t, 1.0e-10 * t, 1.0e-10
        return quintic_track(t, D=0.60, T_travel=60.0 * 3600.0)

    def rhs(t, s):
        x, y, z, vx, vy, vz = s
        X, V, A = track_fn(t)
        amp = A_STROKE * math.cos(OMEGA_BASE * t)
        Rc = R_MID - amp
        Rf = R_MID + amp
        if frame == "lab":
            rings = [
                (X, 0.0, 0.0, Rc, M_CENTER),
                (X - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH),
                (X + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH),
            ]
            ax, ay, az = ring_acc_3d((x, y, z), rings, n_phi=n_phi)
            return [vx, vy, vz, ax, ay, az]
        else:
            rings = [
                (0.0, 0.0, 0.0, Rc, M_CENTER),
                (-D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH),
                (+D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH),
            ]
            ax, ay, az = ring_acc_3d((x, y, z), rings, n_phi=n_phi)
            return [vx, vy, vz, ax - A, ay, az]

    def spill(t, s):
        if frame == "lab":
            X, _, _ = track_fn(t)
            return 0.05 - math.sqrt((s[0] - X) ** 2 + s[1] ** 2 + s[2] ** 2)
        return 0.05 - math.sqrt(s[0] ** 2 + s[1] ** 2 + s[2] ** 2)

    spill.terminal = True
    spill.direction = -1
    y0 = [0.0, 0.002, 0.002, 0.0, 0.0, 0.0]
    sol = solve_ivp(rhs, [0.0, end_s], y0, method="DOP853", rtol=rtol, atol=atol,
                    max_step=max_step, events=spill, dense_output=True)
    assert sol.success and sol.status == 0

    # Sample densely every 10 s (702 samples per 1.95 h drive period!) for true sub-period extrema
    t_dense = np.arange(0.0, end_s + 1.0, 10.0)
    Y = sol.sol(t_dense)
    X_arr = np.array([track_fn(tt)[0] for tt in t_dense])
    V_arr = np.array([track_fn(tt)[1] for tt in t_dense])
    if frame == "lab":
        x_lab, y_lab, z_lab = Y[0], Y[1], Y[2]
        vx_lab, vy_lab, vz_lab = Y[3], Y[4], Y[5]
    else:
        x_lab, y_lab, z_lab = Y[0] + X_arr, Y[1], Y[2]
        vx_lab, vy_lab, vz_lab = Y[3] + V_arr, Y[4], Y[5]

    off_3d = np.sqrt((x_lab - X_arr) ** 2 + y_lab**2 + z_lab**2)
    spd_lab = np.sqrt(vx_lab**2 + vy_lab**2 + vz_lab**2)
    return {
        "t": t_dense,
        "X": X_arr,
        "x_lab": x_lab, "y_lab": y_lab, "z_lab": z_lab,
        "vx_lab": vx_lab, "vy_lab": vy_lab, "vz_lab": vz_lab,
        "off_3d": off_3d,
        "spd_lab": spd_lab,
    }


def run_control(ctrl_name, y0=(0.0, 0.002, 0.002, 0.0, 0.0, 0.0), end_hr=84.0, n_phi=48):
    """Run standardized 60 cm / 60 h + 24 h hold protocol under specified physical control."""
    end_s = end_hr * 3600.0
    d1_mw, d2_mw, m1_mw, m2_mw = maxwell_4ring_params(R_MIN, M_TOT)

    # For conventional far-field gravitational tow (50 kg coaxial ring at R=0.12 m):
    # To match exact axial acceleration A(t) on axis without close-range tidal ejection,
    # solve G*M_TOT*s / (s^2 + R_MIN^2)^(3/2) = |A(t)| for far branch s > R_MIN/sqrt(2)!
    # Note: for |A| <= 7.43e-11 m/s^2, s >= sqrt(G*M_TOT / |A|) ~ 6.70 m (at peak A), going -> inf as A -> 0!
    # Cap parking distance at 50 m when |A| < G*M_TOT/50^2 (smoothly matching A(t) everywhere else).
    def tow_ring_x(X, A):
        if abs(A) < 1e-16:
            return X + 100.0  # far away when A = 0
        # Exact far-branch distance s: for s >> 0.12 m, s ~ sqrt(G*M_TOT / |A|)
        # Refine with 3 Newton steps on f(s) = G*M_TOT*s/(s^2+R^2)^(3/2) - |A|
        a_abs = abs(A)
        s = max(math.sqrt(G * M_TOT / a_abs), 0.20)
        for _ in range(4):
            r2 = s * s + R_MIN * R_MIN
            f = G * M_TOT * s / (r2**1.5) - a_abs
            df = G * M_TOT * (R_MIN * R_MIN - 2.0 * s * s) / (r2**2.5)
            s = max(0.15, s - f / df)
        return X + (s if A > 0.0 else -s)

    def rings_at(t):
        X, _, A = quintic_track(t, D=0.60, T_travel=60.0 * 3600.0)
        if ctrl_name == "gravity_off":
            return []
        elif ctrl_name == "frozen_t0":
            return [
                (X, 0.0, 0.0, R_MIN, M_CENTER),
                (X - D_FLANK, 0.0, 0.0, R_MAX, M_FLANK_EACH),
                (X + D_FLANK, 0.0, 0.0, R_MAX, M_FLANK_EACH),
            ]
        elif ctrl_name == "frozen_t_half":
            return [
                (X, 0.0, 0.0, R_MAX, M_CENTER),
                (X - D_FLANK, 0.0, 0.0, R_MIN, M_FLANK_EACH),
                (X + D_FLANK, 0.0, 0.0, R_MIN, M_FLANK_EACH),
            ]
        elif ctrl_name == "frozen_mid":
            return [
                (X, 0.0, 0.0, R_MID, M_CENTER),
                (X - D_FLANK, 0.0, 0.0, R_MID, M_FLANK_EACH),
                (X + D_FLANK, 0.0, 0.0, R_MID, M_FLANK_EACH),
            ]
        elif ctrl_name == "single_ring_50kg":
            return [(X, 0.0, 0.0, R_MIN, M_TOT)]
        elif ctrl_name == "maxwell4_50kg":
            return [
                (X - d2_mw, 0.0, 0.0, R_MIN, m2_mw),
                (X - d1_mw, 0.0, 0.0, R_MIN, m1_mw),
                (X + d1_mw, 0.0, 0.0, R_MIN, m1_mw),
                (X + d2_mw, 0.0, 0.0, R_MIN, m2_mw),
            ]
        elif ctrl_name == "conv_grav_tow":
            if t >= 60.0 * 3600.0:
                return []  # tow switched off / withdrawn at 60 h
            xr = tow_ring_x(X, A)
            return [(xr, 0.0, 0.0, R_MIN, M_TOT)]
        elif ctrl_name == "stationary_paul":
            amp = A_STROKE * math.cos(OMEGA_BASE * t)
            return [
                (0.0, 0.0, 0.0, R_MID - amp, M_CENTER),
                (-D_FLANK, 0.0, 0.0, R_MID + amp, M_FLANK_EACH),
                (+D_FLANK, 0.0, 0.0, R_MID + amp, M_FLANK_EACH),
            ]
        raise ValueError(ctrl_name)

    def rhs(t, s):
        rings = rings_at(t)
        if not rings:
            return [s[3], s[4], s[5], 0.0, 0.0, 0.0]
        ax, ay, az = ring_acc_3d(s[:3], rings, n_phi=n_phi)
        return [s[3], s[4], s[5], ax, ay, az]

    def ev_spill(t, s):
        X = 0.0 if ctrl_name == "stationary_paul" else quintic_track(t)[0]
        return 0.05 - math.sqrt((s[0] - X) ** 2 + s[1] ** 2 + s[2] ** 2)

    ev_spill.terminal = True
    ev_spill.direction = -1

    sol = solve_ivp(rhs, [0.0, end_s], list(y0), method="DOP853", rtol=1e-10, atol=1e-14,
                    max_step=180.0, events=ev_spill)
    spilled = len(sol.t_events[0]) > 0
    t_end = float(sol.t[-1])
    s_end = sol.y[:, -1]
    X_end = 0.0 if ctrl_name == "stationary_paul" else quintic_track(t_end)[0]
    off_end_mm = math.sqrt((s_end[0] - X_end) ** 2 + s_end[1] ** 2 + s_end[2] ** 2) * 1e3
    spd_end_um = math.sqrt(s_end[3] ** 2 + s_end[4] ** 2 + s_end[5] ** 2) * 1e6

    # Compute max offset over trajectory
    X_traj = np.zeros_like(sol.t) if ctrl_name == "stationary_paul" else np.array([quintic_track(tt)[0] for tt in sol.t])
    max_off_mm = float(np.max(np.sqrt((sol.y[0] - X_traj) ** 2 + sol.y[1] ** 2 + sol.y[2] ** 2))) * 1e3
    return {
        "spilled": spilled,
        "t_end_hr": t_end / 3600.0,
        "x_end_cm": s_end[0] * 100.0,
        "off_end_mm": off_end_mm,
        "max_off_mm": max_off_mm,
        "spd_end_um": spd_end_um,
    }


def run_quiet_start_capture(mode="zero_dc_ramp", n_ramp_cycles=6.0):
    """
    Test capture from an INITIALLY QUIET static source configuration:
      - 'naive_mid_ramp': ramp stroke amplitude 0 -> 16.5 cm around R_MID = 28.5 cm
                          (demonstrates radial Earnshaw ejection because <T_xx> < 0 at small stroke!)
      - 'zero_dc_ramp'  : start from exact zero-tide static park (R_c=18.96 cm, R_f=16.00 cm, T(0)=0),
                          smoothly ramp eta: 0 -> 1 over n_ramp_cycles keeping <T_xx> == 0 identically,
                          then execute the 60 cm / 60 h quintic journey + 24 h hold!
    """
    T_ramp = n_ramp_cycles * T_DRIVE
    T_tot = T_ramp + 84.0 * 3600.0

    def ramp_eta(t):
        if t <= 0.0:
            return 0.0
        if t >= T_ramp:
            return 1.0
        u = t / T_ramp
        return u**3 * (10.0 - 15.0 * u + 6.0 * u**2)

    def rings_at(t):
        X = 0.0 if t <= T_ramp else quintic_track(t - T_ramp, D=0.60, T_travel=60.0 * 3600.0)[0]
        eta = ramp_eta(t)
        ph = OMEGA_BASE * (t - T_ramp)
        if mode == "naive_mid_ramp":
            amp = eta * A_STROKE * math.cos(ph)
            Rc = R_MID - amp
            Rf = R_MID + amp
        else:
            Rc, Rf = zero_dc_ring_radii(eta, ph)
        return [
            (X, 0.0, 0.0, Rc, M_CENTER),
            (X - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH),
            (X + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH),
        ]

    def rhs(t, s):
        ax, ay, az = ring_acc_3d(s[:3], rings_at(t), n_phi=48)
        return [s[3], s[4], s[5], ax, ay, az]

    def ev_spill(t, s):
        X = 0.0 if t <= T_ramp else quintic_track(t - T_ramp)[0]
        return 0.05 - math.sqrt((s[0] - X) ** 2 + s[1] ** 2 + s[2] ** 2)

    ev_spill.terminal = True
    ev_spill.direction = -1
    y0 = [0.0, 0.002, 0.002, 0.0, 0.0, 0.0]
    sol = solve_ivp(rhs, [0.0, T_tot], y0, method="DOP853", rtol=1e-10, atol=1e-14,
                    max_step=150.0, events=ev_spill, dense_output=True)
    spilled = len(sol.t_events[0]) > 0
    t_end = float(sol.t[-1])
    s_end = sol.y[:, -1]
    X_end = 0.0 if t_end <= T_ramp else quintic_track(t_end - T_ramp)[0]
    off_end = math.sqrt((s_end[0] - X_end) ** 2 + s_end[1] ** 2 + s_end[2] ** 2) * 1e3
    spd_end = math.sqrt(s_end[3] ** 2 + s_end[4] ** 2 + s_end[5] ** 2) * 1e6

    # Check initial static tide at t = 0
    _, _, lam0 = ring_acc_and_tide_3d((0.0, 0.002, 0.002), rings_at(0.0), n_phi=48)
    # Check state right at end of ramp and at 60 h arrival (if not spilled)
    off_arr, spd_arr, max_off = np.nan, np.nan, np.nan
    if not spilled:
        t_dense = np.arange(0.0, T_tot + 1.0, 60.0)
        Y = sol.sol(t_dense)
        X_d = np.array([0.0 if tt <= T_ramp else quintic_track(tt - T_ramp)[0] for tt in t_dense])
        max_off = float(np.max(np.sqrt((Y[0] - X_d) ** 2 + Y[1] ** 2 + Y[2] ** 2))) * 1e3
        s_arr = sol.sol(T_ramp + 60.0 * 3600.0)
        off_arr = math.sqrt((s_arr[0] - 0.60) ** 2 + s_arr[1] ** 2 + s_arr[2] ** 2) * 1e3
        spd_arr = math.sqrt(s_arr[3] ** 2 + s_arr[4] ** 2 + s_arr[5] ** 2) * 1e6
    else:
        max_off = 50.0

    return {
        "mode": mode,
        "T_ramp_hr": T_ramp / 3600.0,
        "init_tide_E": lam0 * 1e9,
        "spilled": spilled,
        "t_end_hr": t_end / 3600.0,
        "x_end_cm": s_end[0] * 100.0,
        "off_arr_mm": off_arr,
        "spd_arr_um": spd_arr,
        "off_end_mm": off_end,
        "spd_end_um": spd_end,
        "max_off_mm": max_off,
    }


def main():
    print("=" * 90)
    print("P8A — INDEPENDENT 3D VERIFICATION, CONVERGENCE, CONTROLS & QUIET-START CAPTURE")
    print("=" * 90)

    # 1. Independent 3D lab-frame vs carriage-frame vs Astra baseline
    print("\n[1] Full 3D Verification (Lab vs Carriage Frame, 10 s Sub-Period Extrema Sampling):")
    p7_lab = run_3d_baseline("P7", "lab", n_phi=48, max_step=120.0, rtol=1e-11)
    p7_car = run_3d_baseline("P7", "carriage", n_phi=48, max_step=120.0, rtol=1e-11)
    p8_lab = run_3d_baseline("P8", "lab", n_phi=48, max_step=120.0, rtol=1e-11)
    p8_car = run_3d_baseline("P8", "carriage", n_phi=48, max_step=120.0, rtol=1e-11)

    diff_p7_frames = float(np.max(np.abs(p7_lab["x_lab"] - p7_car["x_lab"])))
    diff_p8_frames = float(np.max(np.sqrt(
        (p8_lab["x_lab"] - p8_car["x_lab"]) ** 2
        + (p8_lab["y_lab"] - p8_car["y_lab"]) ** 2
        + (p8_lab["z_lab"] - p8_car["z_lab"]) ** 2
    )))

    idx_60 = 60 * 360  # 10 s step => 360 per hour
    idx_84 = 84 * 360
    print(f"  P7 24 h (3D lab): x={p7_lab['x_lab'][-1]*100:.6f} cm | off={p7_lab['off_3d'][-1]*1e3:.4f} mm | v={p7_lab['spd_lab'][-1]*1e6:.4f} um/s | max_off(10s)={np.max(p7_lab['off_3d'])*1e3:.4f} mm")
    print(f"    Astra summary : x=36.982654 cm | off=3.9822 mm | v=8.7222 um/s | max_off(60s)=10.0514 mm  (lab-vs-car max diff = {diff_p7_frames:.2e} m)")
    print(f"  P8 60 h (3D lab): x={p8_lab['x_lab'][idx_60]*100:.6f} cm | off={p8_lab['off_3d'][idx_60]*1e3:.4f} mm | v={p8_lab['spd_lab'][idx_60]*1e6:.4f} um/s")
    print(f"    Astra summary : x=59.923841 cm | off=2.0018 mm | v=0.3530 um/s")
    print(f"  P8 84 h (3D lab): x={p8_lab['x_lab'][idx_84]*100:.6f} cm | off={p8_lab['off_3d'][idx_84]*1e3:.4f} mm | v={p8_lab['spd_lab'][idx_84]*1e6:.4f} um/s | max_off(10s)={np.max(p8_lab['off_3d'])*1e3:.4f} mm")
    print(f"    Astra summary : x=59.839922 cm | off=3.2536 mm | v=0.1774 um/s | max_off(60s)=5.2696 mm  (lab-vs-car max diff = {diff_p8_frames:.2e} m)")

    # Separate quadrature refinement & integrator refinement on P8 84 h
    print("\n[2] Separate Quadrature & Integrator Convergence Audit (P8 84 h, 3D Lab Frame):")
    ref_high = run_3d_baseline("P8", "lab", n_phi=96, max_step=30.0, rtol=1e-12, atol=1e-15)
    conv_rows = []
    for label, nphi, mstep, rt in [
        ("Quadrature coarse (n_phi=24, step=120s)", 24, 120.0, 1e-11),
        ("Quadrature medium (n_phi=48, step=120s)", 48, 120.0, 1e-11),
        ("Quadrature fine   (n_phi=96, step=120s)", 96, 120.0, 1e-11),
        ("Step coarse       (n_phi=48, step=300s)", 48, 300.0, 1e-10),
        ("Step fine         (n_phi=48, step=30s) ", 48, 30.0, 1e-12),
    ]:
        r = run_3d_baseline("P8", "lab", n_phi=nphi, max_step=mstep, rtol=rt)
        err_3d = float(np.max(np.sqrt(
            (r["x_lab"] - ref_high["x_lab"]) ** 2
            + (r["y_lab"] - ref_high["y_lab"]) ** 2
            + (r["z_lab"] - ref_high["z_lab"]) ** 2
        )))
        print(f"  {label:42s}: max 3D err vs (n_phi=96, 30s, 1e-12) = {err_3d:.3e} m")
        conv_rows.append([label, nphi, mstep, rt, err_3d, r["x_lab"][idx_60], r["off_3d"][idx_60], r["x_lab"][idx_84], r["off_3d"][idx_84]])

    with open(DATA_DIR / "p8a_convergence.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "n_phi", "max_step_s", "rtol", "max_3d_err_m", "x_60h_m", "off_60h_m", "x_84h_m", "off_84h_m"])
        w.writerows(conv_rows)

    # 3. Decisive physics controls
    print("\n[3] Falsification Controls (Same 60 cm / 60 h + 24 h Protocol, M = 50 kg, R_bore = 8 cm):")
    print(f"  {'Control case':46s} | {'t_end(h)':>8s} | {'x_end(cm)':>9s} | {'off(mm)':>8s} | {'max_off':>8s} | {'v_end(um/s)':>11s} | {'Outcome':>10s}")
    ctrl_rows = []
    controls = [
        ("Working 3-ring Paul trap (Astra baseline)", "baseline", (0.0, 0.002, 0.002, 0.0, 0.0, 0.0)),
        ("Gravity OFF (zero-force control)", "gravity_off", (0.0, 0.002, 0.002, 0.0, 0.0, 0.0)),
        ("Radii FROZEN at t=0 (R_c=12, R_f=45 cm)", "frozen_t0", (0.0, 0.002, 0.002, 0.0, 0.0, 0.0)),
        ("Radii FROZEN at t=T/2 (R_c=45, R_f=12 cm)", "frozen_t_half", (0.0, 0.002, 0.002, 0.0, 0.0, 0.0)),
        ("Radii FROZEN at midpoint (R=28.5 cm)", "frozen_mid", (0.0, 0.002, 0.002, 0.0, 0.0, 0.0)),
        ("Equal-mass 50 kg single ring at X(t)", "single_ring_50kg", (0.0, 0.002, 0.002, 0.0, 0.0, 0.0)),
        ("Equal-mass 50 kg 4-ring Maxwell at X(t)", "maxwell4_50kg", (0.0, 0.002, 0.002, 0.0, 0.0, 0.0)),
        ("Conventional 50 kg far-field tow (exact v0=0)", "conv_grav_tow", (0.0, 0.002, 0.002, 0.0, 0.0, 0.0)),
        ("Conventional 50 kg tow (+0.15 um/s transverse)", "conv_grav_tow", (0.0, 0.002, 0.002, 0.0, 0.15e-6, 0.0)),
        ("Working Paul trap (+0.15 um/s transverse!)", "paul_pert", (0.0, 0.002, 0.002, 0.0, 0.15e-6, 0.0)),
        ("Working Paul trap HELD STATIONARY (X=0)", "stationary_paul", (0.0, 0.002, 0.002, 0.0, 0.0, 0.0)),
    ]
    for label, key, y0 in controls:
        if key == "baseline":
            res = {
                "spilled": False, "t_end_hr": 84.0, "x_end_cm": p8_lab["x_lab"][-1] * 100.0,
                "off_end_mm": p8_lab["off_3d"][-1] * 1e3, "max_off_mm": float(np.max(p8_lab["off_3d"])) * 1e3,
                "spd_end_um": p8_lab["spd_lab"][-1] * 1e6,
            }
        elif key == "paul_pert":
            # Run working Paul trap with 0.15 um/s transverse initial velocity!
            def rhs_p(t, s):
                X, _, _ = quintic_track(t)
                amp = A_STROKE * math.cos(OMEGA_BASE * t)
                rings = [(X, 0, 0, R_MID - amp, M_CENTER), (X - D_FLANK, 0, 0, R_MID + amp, M_FLANK_EACH), (X + D_FLANK, 0, 0, R_MID + amp, M_FLANK_EACH)]
                ax, ay, az = ring_acc_3d(s[:3], rings, n_phi=48)
                return [s[3], s[4], s[5], ax, ay, az]
            def ev_p(t, s):
                return 0.05 - math.sqrt((s[0] - quintic_track(t)[0])**2 + s[1]**2 + s[2]**2)
            ev_p.terminal = True; ev_p.direction = -1
            sol = solve_ivp(rhs_p, [0, 84*3600], list(y0), method="DOP853", rtol=1e-10, atol=1e-14, max_step=150.0, events=ev_p)
            sp = len(sol.t_events[0]) > 0
            se = sol.y[:, -1]
            Xe = quintic_track(sol.t[-1])[0]
            Xt = np.array([quintic_track(tt)[0] for tt in sol.t])
            res = {
                "spilled": sp, "t_end_hr": sol.t[-1]/3600, "x_end_cm": se[0]*100,
                "off_end_mm": math.sqrt((se[0]-Xe)**2+se[1]**2+se[2]**2)*1e3,
                "max_off_mm": float(np.max(np.sqrt((sol.y[0]-Xt)**2+sol.y[1]**2+sol.y[2]**2)))*1e3,
                "spd_end_um": math.sqrt(se[3]**2+se[4]**2+se[5]**2)*1e6,
            }
        else:
            res = run_control(key, y0=y0)

        out_str = "SPILLED" if res["spilled"] else ("HELD @0" if key == "stationary_paul" else "CARRIED")
        print(f"  {label:46s} | {res['t_end_hr']:8.2f} | {res['x_end_cm']:9.3f} | {res['off_end_mm']:8.3f} | {res['max_off_mm']:8.3f} | {res['spd_end_um']:11.4f} | {out_str:>10s}")
        ctrl_rows.append([label, key, res["t_end_hr"], res["x_end_cm"], res["off_end_mm"], res["max_off_mm"], res["spd_end_um"], out_str])

    with open(DATA_DIR / "p8a_controls.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["label", "key", "t_end_hr", "x_end_cm", "off_end_mm", "max_off_mm", "spd_end_um_s", "outcome"])
        w.writerows(ctrl_rows)

    # 4. Capture from an initially quiet source configuration
    print("\n[4] Capture from an INITIALLY QUIET Source Configuration (Distinct from Initial Loading):")
    q_rows = []
    for mode, ncyc in [("naive_mid_ramp", 6.0), ("zero_dc_ramp", 4.0), ("zero_dc_ramp", 8.0)]:
        qr = run_quiet_start_capture(mode=mode, n_ramp_cycles=ncyc)
        st = f"SPILLED at {qr['t_end_hr']:.1f}h" if qr["spilled"] else f"CAPTURED & CARRIED (arr off={qr['off_arr_mm']:.2f}mm, v={qr['spd_arr_um']:.3f}um/s, max={qr['max_off_mm']:.2f}mm)"
        print(f"  {mode:16s} ({ncyc:.0f} cyc = {qr['T_ramp_hr']:4.1f}h, init |T|={qr['init_tide_E']:6.2f} E): {st}")
        q_rows.append([mode, ncyc, qr["T_ramp_hr"], qr["init_tide_E"], qr["spilled"], qr["t_end_hr"], qr["x_end_cm"], qr["off_arr_mm"], qr["spd_arr_um"], qr["max_off_mm"]])

    with open(DATA_DIR / "p8a_quiet_capture.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mode", "n_ramp_cycles", "T_ramp_hr", "init_tide_E", "spilled", "t_end_hr", "x_end_cm", "off_arr_mm", "spd_arr_um_s", "max_off_mm"])
        w.writerows(q_rows)


if __name__ == "__main__":
    main()
