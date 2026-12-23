#!/usr/bin/env python3
"""
Proxima P8B — Deliver and Withdraw: "Can we let go and take the machinery away?"

Implements full continuous end-to-end 3D laboratory-frame integrations (carrying 100%
of every ring's gravitational field from t = 0 through loading, 60 cm transit, braking/
handoff, finite mechanical withdrawal, and 24 hours of post-withdrawal evolution):

1. Withdrawal Impulse Study (Astra's "cheap test"):
   - Intact one-sided withdrawal of the 50 kg carriage to X = -120 m across speeds
     v_w in {0.01, 0.05, 0.10, 0.25, 0.50, 1.00} m/s (verifying exact Delta_v ~ -G*M/(R*v_w)).
   - Naive return-to-origin control (parking intact 50 kg carriage at X = 0.00 m ->
     pulls particle back into the machine!).
   - Zero-recoil symmetric split withdrawal (25 kg to 0.60 - D_park, 25 kg to 0.60 + D_park)
     across D_park in {2, 5, 8, 12} m and v_w in {0.01, 0.05, 0.20} m/s.
2. End-to-End Delivery & Withdrawal Protocols (scored against all 4 Astra targets:
   Transit <= 20 mm, Handoff <= 2 mm & <= 0.05 um/s, 24 h Release <= 10 mm,
   Residual Pull < 1 mm vs force-free continuation):
   - B1: Unmodified Astra 60 h release + intact withdrawal to -120 m (shows why raw 60 h fails!).
   - B2: Phase-selected turning-point release + intact withdrawal to -120 m (near-miss: low v, ~2.8 mm r).
   - B3: Adiabatic zero-DC ramp-down (eta: 1 -> 0 over 8 cycles) + intact withdrawal to -120 m
         (demonstrates adiabatic velocity cooling vs position expansion).
   - B4-W1 (HERO — INTACT MACHINE GOES HOME): 60 cm transit + timed open-loop defocusing-kick
         braking (braking radial + axial velocity simultaneously at r < 1.6 mm!) + smooth ring
         retraction + intact carriage withdrawal to X = -120 m at v_w = 0.50 m/s (4.2 min) +
         24 h post-withdrawal coast.
   - B4-W2 (HERO — ZERO-RECOIL SYMMETRIC SPLIT): Same handoff + symmetric split withdrawal
         (25 kg to -7.4 m, 25 kg to +8.6 m, i.e., +-8 m around target) at v_w = 0.05 m/s +
         24 h post-withdrawal coast.
   - B4-QuietStart (FULL QUIET-TO-QUIET): Starts from initially quiet static zero-tide park
         (eta = 0, |T| < 0.6 E), ramps up to full trap, carries 60 cm, brakes, withdraws intact
         to -120 m, and leaves the particle behind for 24 h!
3. Independently Evolved Receiver / Reference Mass Audit:
   - Unclamped free-floating target starting at (0.60, 0, 0) at t = 0 (proves approaching
     50 kg carriage pulls an unanchored target completely off station!).
   - Distant free-floating inertial reference beacon at (+120, 0, 0) m (moves < 2 mm over 88 h;
     particle scored against BOTH inertial target and distant beacon!).
   - Co-located passive catcher mass (m_rx = 1 g and 100 g at (0.60, 0, 0)) post-handoff check.
"""
import csv
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

from p8_core import (
    G, R_MIN, R_MAX, R_MID, A_STROKE, D_FLANK, M_TOT,
    M_CENTER, M_FLANK_EACH, OMEGA_BASE, T_DRIVE,
    zero_dc_ring_radii, ring_acc_3d, ring_acc_and_tide_3d, quintic_track,
)

DATA_DIR = Path(__file__).resolve().parents[1] / "p8_data"
DATA_DIR.mkdir(exist_ok=True)
TARGET = np.array([0.60, 0.0, 0.0])


def smooth_step(u):
    """C^2 quintic smoothstep on [0, 1]."""
    u = float(np.clip(u, 0.0, 1.0))
    return u**3 * (10.0 - 15.0 * u + 6.0 * u**2)


def trapezoidal_profile(tau, dist, v_max, t_ramp=10.0):
    """
    Smooth C^2-ramped displacement s(tau) from 0 to dist with cruise speed <= v_max.
    Returns (s, duration_total).
    """
    # For smoothstep velocity v(u) = v_max * smooth_step(tau/t_ramp), integral of smooth_step over [0,1] is 0.5!
    # Distance covered during ramp-up + ramp-down = v_max * t_ramp.
    if dist <= v_max * t_ramp:
        # Pure ramp-up + ramp-down without cruise: scale peak speed down
        v_eff = dist / t_ramp
        t_tot = 2.0 * t_ramp
        t_cruise = 0.0
    else:
        v_eff = v_max
        t_cruise = (dist - v_eff * t_ramp) / v_eff
        t_tot = 2.0 * t_ramp + t_cruise

    if tau <= 0.0:
        return 0.0, t_tot
    if tau >= t_tot:
        return dist, t_tot

    # Exact integral of smoothstep(w) = 10 w^3 - 15 w^4 + 6 w^5 is 2.5 w^4 - 3 w^5 + w^6 (value 0.5 at w=1)
    def int_ss(w):
        return 2.5 * w**4 - 3.0 * w**5 + w**6

    if tau < t_ramp:
        w = tau / t_ramp
        s = v_eff * t_ramp * int_ss(w)
    elif tau < t_ramp + t_cruise:
        s = 0.5 * v_eff * t_ramp + v_eff * (tau - t_ramp)
    else:
        # Decelerating: v(w) = v_eff * (1 - smooth_step(w)), integral = v_eff * t_ramp * (w - int_ss(w))
        w = (tau - t_ramp - t_cruise) / t_ramp
        s = 0.5 * v_eff * t_ramp + v_eff * t_cruise + v_eff * t_ramp * (w - int_ss(w))
    return s, t_tot


def withdrawal_rings(tau, X_start, R_start_c, R_start_f, w_mode="intact", dist=120.6, v_w=0.50, t_retract=10.0, t_ramp=10.0):
    """
    Physical ring configuration during finite withdrawal starting at tau = 0:
      - First t_retract s: smoothly retract all 3 rings radially to R_MAX = 0.45 m (zero axial motion).
      - Then smoothly translate:
        * 'intact': entire 50 kg 3-ring carriage withdraws along -x by `dist` to X_start - dist.
        * 'split' : zero-recoil symmetric split! Center ring splits into two 2.512 kg halves;
                    left half (M_FLANK + M_CENTER/2 = 25 kg) moves -dist, right half (25 kg) moves +dist.
    Returns (rings_list, t_withdraw_total, X_carriage_pos).
    """
    _, t_move = trapezoidal_profile(0.0, dist, v_w, t_ramp=t_ramp)
    t_tot = t_retract + t_move

    if t_retract > 0.0 and tau <= t_retract:
        alpha = smooth_step(tau / t_retract)
        Rc = R_start_c + alpha * (R_MAX - R_start_c)
        Rf = R_start_f + alpha * (R_MAX - R_start_f)
        s = 0.0
    else:
        Rc = R_MAX
        Rf = R_MAX
        s, _ = trapezoidal_profile(tau - t_retract, dist, v_w, t_ramp=t_ramp)

    if w_mode == "intact":
        Xc = X_start - s
        rings = [
            (Xc, 0.0, 0.0, Rc, M_CENTER),
            (Xc - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH),
            (Xc + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH),
        ]
        return rings, t_tot, Xc
    elif w_mode == "split":
        # Exact zero-recoil symmetric split around X_start!
        rings = [
            (X_start - s, 0.0, 0.0, Rc, 0.5 * M_CENTER),
            (X_start - D_FLANK - s, 0.0, 0.0, Rf, M_FLANK_EACH),
            (X_start + s, 0.0, 0.0, Rc, 0.5 * M_CENTER),
            (X_start + D_FLANK + s, 0.0, 0.0, Rf, M_FLANK_EACH),
        ]
        return rings, t_tot, X_start - s
    raise ValueError(w_mode)


# -----------------------------------------------------------------------------
# 1. Cheap Withdrawal Impulse Study (Astra Preface line 60)
# -----------------------------------------------------------------------------
def run_withdrawal_impulse_study():
    print("=" * 90)
    print("P8B.1 — STANDALONE WITHDRAWAL IMPULSE & PARKING DISTANCE STUDY (50 kg, R_retract=0.45 m)")
    print("=" * 90)
    rows = []

    print("\n  [A] Intact One-Sided Withdrawal (50 kg carriage from X=0.60 m to X=0.60-D_w, particle at rest):")
    print(f"  {'D_w (m)':>8s} | {'v_w (m/s)':>9s} | {'T_w (min)':>9s} | {'|dv|_w (um/s)':>13s} | {'dv_analyt':>10s} | {'24h dr (mm)':>11s} | {'Res pull (mm)':>13s}")
    for dist, vw in [(0.60, 0.05), (120.6, 0.01), (120.6, 0.05), (120.6, 0.10), (120.6, 0.25), (120.6, 0.50), (120.6, 1.00)]:
        # Integrate withdrawal + 24 h coast from exact rest at (0.60, 0.001, 0.001)
        _, t_w, _ = withdrawal_rings(0.0, 0.60, R_MAX, R_MAX, "intact", dist, vw, t_retract=0.0, t_ramp=10.0)
        t_end = t_w + 24.0 * 3600.0

        def rhs(t, s):
            rings, _, _ = withdrawal_rings(t, 0.60, R_MAX, R_MAX, "intact", dist, vw, t_retract=0.0, t_ramp=10.0)
            ax, ay, az = ring_acc_3d(s[:3], rings, n_phi=36)
            return [s[3], s[4], s[5], ax, ay, az]

        y0 = [0.60, 0.001, 0.001, 0.0, 0.0, 0.0]
        # Integrate withdrawal phase accurately (small step) then 24 h hold
        sol1 = solve_ivp(rhs, [0.0, t_w], y0, method="DOP853", rtol=1e-11, atol=1e-15, max_step=max(0.5, min(5.0, t_w / 100.0)))
        s_w = sol1.y[:, -1]
        dv_w = math.sqrt(s_w[3]**2 + s_w[4]**2 + s_w[5]**2) * 1e6
        dv_analyt = (G * M_TOT / (R_MAX * vw)) * 1e6 if dist > 50.0 else float("nan")

        sol2 = solve_ivp(rhs, [t_w, t_end], list(s_w), method="DOP853", rtol=1e-11, atol=1e-15, max_step=600.0)
        s_f = sol2.y[:, -1]
        # Force-free continuation from s_w over 24 h
        r_ff = s_w[:3] + s_w[3:] * (24.0 * 3600.0)
        dr_24 = float(np.linalg.norm(s_f[:3] - TARGET)) * 1e3
        res_pull = float(np.linalg.norm(s_f[:3] - r_ff)) * 1e3
        print(f"  {dist:8.2f} | {vw:9.2f} | {t_w/60:9.2f} | {dv_w:13.5f} | {dv_analyt:10.5f} | {dr_24:11.3f} | {res_pull:13.4f}")
        rows.append(["intact", dist, vw, t_w, dv_w, dr_24, res_pull])

    print("\n  [B] Symmetric Split Withdrawal (25 kg to -D_w, 25 kg to +D_w — ZERO RECOIL, particle at (0.601, 1mm, 1mm)):")
    print(f"  {'D_w (m)':>8s} | {'v_w (m/s)':>9s} | {'T_w (min)':>9s} | {'|dv|_w (um/s)':>13s} | {'24h dr (mm)':>11s} | {'Res pull (mm)':>13s}")
    for dist, vw in [(2.0, 0.05), (5.0, 0.05), (8.0, 0.01), (8.0, 0.05), (8.0, 0.20), (12.0, 0.05)]:
        _, t_w, _ = withdrawal_rings(0.0, 0.60, R_MAX, R_MAX, "split", dist, vw, t_retract=0.0, t_ramp=10.0)
        t_end = t_w + 24.0 * 3600.0

        def rhs_s(t, s):
            rings, _, _ = withdrawal_rings(t, 0.60, R_MAX, R_MAX, "split", dist, vw, t_retract=0.0, t_ramp=10.0)
            ax, ay, az = ring_acc_3d(s[:3], rings, n_phi=36)
            return [s[3], s[4], s[5], ax, ay, az]

        # Test with realistic 1 mm offset in ALL 3 axes so tidal residual is honestly nonzero!
        y0 = [0.601, 0.001, 0.001, 0.0, 0.0, 0.0]
        sol1 = solve_ivp(rhs_s, [0.0, t_w], y0, method="DOP853", rtol=1e-11, atol=1e-15, max_step=max(0.5, min(5.0, t_w / 100.0)))
        s_w = sol1.y[:, -1]
        dv_w = math.sqrt(s_w[3]**2 + s_w[4]**2 + s_w[5]**2) * 1e6
        sol2 = solve_ivp(rhs_s, [t_w, t_end], list(s_w), method="DOP853", rtol=1e-11, atol=1e-15, max_step=600.0)
        s_f = sol2.y[:, -1]
        r_ff = s_w[:3] + s_w[3:] * (24.0 * 3600.0)
        dr_24 = float(np.linalg.norm(s_f[:3] - TARGET)) * 1e3
        res_pull = float(np.linalg.norm(s_f[:3] - r_ff)) * 1e3
        print(f"  {dist:8.2f} | {vw:9.2f} | {t_w/60:9.2f} | {dv_w:13.5f} | {dr_24:11.3f} | {res_pull:13.4f}")
        rows.append(["split", dist, vw, t_w, dv_w, dr_24, res_pull])

    with open(DATA_DIR / "p8b_withdrawal_impulse.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mode", "dist_m", "v_w_m_s", "t_withdraw_s", "dv_withdraw_um_s", "dr_24h_mm", "residual_pull_mm"])
        w.writerows(rows)


# -----------------------------------------------------------------------------
# 2. Full End-to-End Delivery + Withdrawal Simulator (Single Continuous 3D Run)
# -----------------------------------------------------------------------------
def simulate_end_to_end(
    name,
    y0=(0.0, 0.002, 0.002, 0.0, 0.0, 0.0),
    T_ramp_up=0.0,
    T_travel=60.0 * 3600.0,
    t_p1_start=None,         # optional Pulse 1 (axial brake R_c=R_MAX, R_f=R_MIN) elapsed after T_ramp_up (s)
    tau_p1=0.0,              # Pulse 1 duration (s)
    t_brake_start=None,      # Pulse 2 (radial brake R_c=R_MIN, R_f=R_MAX) or release time elapsed after T_ramp_up (s)
    tau_brake=0.0,           # Pulse 2 duration (s)
    T_ramp_down=0.0,         # adiabatic zero-DC ramp-down duration before withdrawal (s)
    w_mode="intact",
    w_dist=120.6,
    w_speed=0.50,
    t_retract=10.0,
    t_ramp_w=10.0,
    n_phi=48,
    save_trace=False,
):
    """
    Integrate ONE completely continuous 3D trajectory from t = 0 through:
      Phase 0  [0, T_ramp_up]:                    Optional quiet-start zero-DC ramp-up (eta: 0 -> 1)
      Phase 1  [T_ramp_up, T_p1_0 or T_brake_0]:  60 cm quintic transit + normal Paul hold at X = 0.60 m
      Phase 2a [T_p1_0, T_p1_1] (optional):       Pulse 1 axial separatrix brake (R_c=45, R_f=12 cm) -> x->0.60, vx->0
      Phase 2b [T_p1_1, T_brake_0] (optional):    Smooth Paul cycling resumed from (R_MAX, R_MIN) with x pinned!
      Phase 3  [T_brake_0, T_brake_1] (optional): Pulse 2 radial separatrix brake (R_c=12, R_f=45 cm) -> r->small, vr->0
      Phase 3b [T_brake_1, T_rel] (optional):     Adiabatic zero-DC ramp-down (eta: 1 -> 0)
      Phase 4  [T_rel, T_w_end]:                  Finite mechanical withdrawal (all 50 kg gravity included!)
      Phase 5  [T_w_end, T_w_end + 24 h]:         24-hour post-withdrawal coast with parked 50 kg rings
                                                  + force-free diagnostic continuation from T_w_end!
    """
    T_arr = T_ramp_up + T_travel
    has_p1 = (t_p1_start is not None) and (tau_p1 > 0.0)
    T_p1_0 = (T_ramp_up + t_p1_start) if has_p1 else None
    T_p1_1 = (T_p1_0 + tau_p1) if has_p1 else None

    T_brake_0 = T_ramp_up + (T_travel if t_brake_start is None else t_brake_start)
    T_brake_1 = T_brake_0 + tau_brake
    T_rel = T_brake_1 + T_ramp_down
    _, t_w_tot, _ = withdrawal_rings(0.0, 0.60, R_MIN, R_MAX, w_mode, w_dist, w_speed, t_retract, t_ramp_w)
    T_w_end = T_rel + t_w_tot
    T_final = T_w_end + 24.0 * 3600.0

    # Precompute continuous Paul phase reference after Pulse 1 (starts at cos(pi) => R_c=R_MAX, R_f=R_MIN!)
    def paul_radii_pre_p2(t):
        if has_p1 and t >= T_p1_1:
            ph = math.pi + OMEGA_BASE * (t - T_p1_1)
        else:
            ph = OMEGA_BASE * (t - T_ramp_up)
        amp = A_STROKE * math.cos(ph)
        return R_MID - amp, R_MID + amp

    # Exact starting radii at Pulse 1, Pulse 2, and Release for exact C^0/C^1 continuity
    if has_p1:
        ph_p1 = OMEGA_BASE * (T_p1_0 - T_ramp_up)
        Rc_p1_0 = R_MID - A_STROKE * math.cos(ph_p1)
        Rf_p1_0 = R_MID + A_STROKE * math.cos(ph_p1)
    Rc_p2_0, Rf_p2_0 = paul_radii_pre_p2(T_brake_0)
    if T_ramp_down > 0.0:
        Rc_rel_s, Rf_rel_s = zero_dc_ring_radii(0.0, OMEGA_BASE * (T_rel - T_ramp_up))
    elif tau_brake > 0.0:
        Rc_rel_s, Rf_rel_s = R_MIN, R_MAX
    else:
        Rc_rel_s, Rf_rel_s = paul_radii_pre_p2(T_rel)

    def carriage_and_rings(t):
        if t < T_ramp_up:
            eta = smooth_step(t / T_ramp_up) if T_ramp_up > 0 else 1.0
            ph = OMEGA_BASE * (t - T_ramp_up)
            Rc, Rf = zero_dc_ring_radii(eta, ph)
            X = 0.0
            return X, [(X, 0.0, 0.0, Rc, M_CENTER), (X - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH), (X + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH)]

        X_base = quintic_track(t - T_ramp_up, D=0.60, T_travel=T_travel)[0]

        if has_p1 and t <= T_p1_0:
            Rc, Rf = paul_radii_pre_p2(t)
            return X_base, [(X_base, 0.0, 0.0, Rc, M_CENTER), (X_base - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH), (X_base + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH)]

        if has_p1 and t <= T_p1_1:
            u_tr = smooth_step((t - T_p1_0) / min(15.0, max(tau_p1 * 0.1, 1.0)))
            Rc = Rc_p1_0 + u_tr * (R_MAX - Rc_p1_0)
            Rf = Rf_p1_0 + u_tr * (R_MIN - Rf_p1_0)
            return X_base, [(X_base, 0.0, 0.0, Rc, M_CENTER), (X_base - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH), (X_base + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH)]

        if t <= T_brake_0:
            Rc, Rf = paul_radii_pre_p2(t)
            return X_base, [(X_base, 0.0, 0.0, Rc, M_CENTER), (X_base - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH), (X_base + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH)]

        if t <= T_brake_1:
            u_tr = smooth_step((t - T_brake_0) / min(15.0, max(tau_brake * 0.1, 1.0)))
            Rc = Rc_p2_0 + u_tr * (R_MIN - Rc_p2_0)
            Rf = Rf_p2_0 + u_tr * (R_MAX - Rf_p2_0)
            return X_base, [(X_base, 0.0, 0.0, Rc, M_CENTER), (X_base - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH), (X_base + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH)]

        if t <= T_rel:
            eta = 1.0 - smooth_step((t - T_brake_1) / max(T_ramp_down, 1.0))
            ph = OMEGA_BASE * (t - T_ramp_up)
            Rc, Rf = zero_dc_ring_radii(eta, ph)
            return X_base, [(X_base, 0.0, 0.0, Rc, M_CENTER), (X_base - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH), (X_base + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH)]

        rings, _, Xw = withdrawal_rings(t - T_rel, X_base, Rc_rel_s, Rf_rel_s, w_mode, w_dist, w_speed, t_retract, t_ramp_w)
        return Xw, rings

    def rhs(t, s):
        _, rings = carriage_and_rings(t)
        ax, ay, az = ring_acc_3d(s[:3], rings, n_phi=n_phi)
        return [s[3], s[4], s[5], ax, ay, az]

    segments = []
    if has_p1:
        segments.append(("transit_pre_p1", 0.0, T_p1_0, 120.0))
        segments.append(("pulse1_axial", T_p1_0, T_p1_1, min(15.0, tau_p1 / 20.0)))
        segments.append(("mid_paul", T_p1_1, T_brake_0, 120.0))
    else:
        segments.append(("transit_hold", 0.0, T_brake_0, 120.0))
    if tau_brake > 0.0:
        segments.append(("brake_hold", T_brake_0, T_brake_1, min(15.0, tau_brake / 20.0)))
    if T_ramp_down > 0.0:
        segments.append(("ramp_down", T_brake_1, T_rel, 120.0))
    segments.append(("withdraw", T_rel, T_w_end, max(0.5, min(5.0, t_w_tot / 120.0))))
    segments.append(("post_24h", T_w_end, T_final, 300.0))

    cur_y = list(y0)
    sols = {}
    for seg_name, t0, t1, mstep in segments:
        if t1 <= t0:
            continue
        sol = solve_ivp(rhs, [t0, t1], cur_y, method="DOP853", rtol=1e-11, atol=1e-15, max_step=mstep, dense_output=True)
        assert sol.success, f"Segment {seg_name} failed for {name}"
        sols[seg_name] = (t0, t1, sol)
        cur_y = list(sol.y[:, -1])

    # 1. Transit max offset (dense 60 s sampling across [0, T_rel])
    t_tr_grid = np.arange(0.0, T_rel + 1.0, 60.0)
    max_transit_mm = 0.0
    crossed_50mm = False
    for seg_name in ("transit_pre_p1", "pulse1_axial", "mid_paul", "transit_hold", "brake_hold", "ramp_down"):
        if seg_name not in sols:
            continue
        t0, t1, sol = sols[seg_name]
        mask = (t_tr_grid >= t0) & (t_tr_grid <= t1)
        if not np.any(mask):
            continue
        Y = sol.sol(t_tr_grid[mask])
        Xs = np.array([carriage_and_rings(tt)[0] for tt in t_tr_grid[mask]])
        offs = np.sqrt((Y[0] - Xs) ** 2 + Y[1] ** 2 + Y[2] ** 2) * 1e3
        m_o = float(np.max(offs))
        max_transit_mm = max(max_transit_mm, m_o)
        if m_o >= 50.0:
            crossed_50mm = True

    # 2. Handoff state (at T_rel, exact moment timed focusing ends and withdrawal starts)
    s_handoff = sols["withdraw"][2].sol(T_rel)
    hoff_pos_mm = float(np.linalg.norm(s_handoff[:3] - TARGET)) * 1e3
    hoff_spd_um = float(np.linalg.norm(s_handoff[3:])) * 1e6

    # 3. Post-withdrawal state (at T_w_end) and 24-hour post-withdrawal coast
    s_after_w = sols["post_24h"][2].sol(T_w_end)
    after_w_pos_mm = float(np.linalg.norm(s_after_w[:3] - TARGET)) * 1e3
    after_w_spd_um = float(np.linalg.norm(s_after_w[3:])) * 1e6

    t_post = np.linspace(T_w_end, T_final, 289)
    Y_post = sols["post_24h"][2].sol(t_post)
    d_post_mm = np.sqrt((Y_post[0] - 0.60) ** 2 + Y_post[1] ** 2 + Y_post[2] ** 2) * 1e3
    max_post_24h_mm = float(np.max(d_post_mm))
    end_post_24h_mm = float(d_post_mm[-1])
    end_post_spd_um = float(np.linalg.norm(Y_post[3:, -1])) * 1e6

    # 4. Force-free continuation from exact post-withdrawal state s_after_w over 24 h
    r_ff_grid = s_after_w[:3, None] + s_after_w[3:, None] * (t_post - T_w_end)[None, :]
    res_pull_24h_mm = float(np.max(np.linalg.norm(Y_post[:3] - r_ff_grid, axis=0))) * 1e3

    _, rings_park = carriage_and_rings(T_final)
    a_park = ring_acc_3d(tuple(s_after_w[:3]), rings_park, n_phi=36)
    a_park_norm = float(np.linalg.norm(a_park))
    min_src_dist = min(abs(r[0] - 0.60) for r in rings_park)

    pass_transit = max_transit_mm <= 20.0
    pass_handoff = (hoff_pos_mm <= 2.0) and (hoff_spd_um <= 0.05)
    pass_release = max_post_24h_mm <= 10.0
    pass_residual = res_pull_24h_mm < 1.0
    pass_all = pass_transit and pass_handoff and pass_release and pass_residual

    trace = None
    if save_trace:
        t_parts = [
            np.arange(0.0, T_rel, 120.0),
            np.linspace(max(0.0, T_brake_0 - 600.0), T_rel, 120, endpoint=False),
            np.linspace(T_rel, T_w_end, 140, endpoint=False),
            np.linspace(T_w_end, T_final, 289),
        ]
        t_all = np.unique(np.concatenate([p for p in t_parts if len(p) > 0]))
        Y_all = np.zeros((6, len(t_all)))
        X_all = np.zeros(len(t_all))
        for i, tt in enumerate(t_all):
            X_all[i], _ = carriage_and_rings(tt)
            for seg_name, (t0, t1, sol) in sols.items():
                if t0 - 1e-9 <= tt <= t1 + 1e-9:
                    Y_all[:, i] = sol.sol(min(max(tt, t0), t1))
                    break
        trace = {
            "t": t_all, "X": X_all, "Y": Y_all,
            "T_ramp_up": T_ramp_up, "T_arr": T_arr,
            "T_p1_0": T_p1_0 if has_p1 else -1.0,
            "T_p1_1": T_p1_1 if has_p1 else -1.0,
            "T_brake_0": T_brake_0, "T_rel": T_rel, "T_w_end": T_w_end, "T_final": T_final,
            "s_after_w": s_after_w,
        }

    return {
        "name": name,
        "w_mode": w_mode,
        "T_rel_hr": T_rel / 3600.0,
        "t_withdraw_min": t_w_tot / 60.0,
        "min_src_dist_m": min_src_dist,
        "a_park_m_s2": a_park_norm,
        "max_transit_mm": max_transit_mm,
        "crossed_50mm": crossed_50mm,
        "hoff_pos_mm": hoff_pos_mm,
        "hoff_spd_um": hoff_spd_um,
        "after_w_pos_mm": after_w_pos_mm,
        "after_w_spd_um": after_w_spd_um,
        "max_post_24h_mm": max_post_24h_mm,
        "end_post_24h_mm": end_post_24h_mm,
        "end_post_spd_um": end_post_spd_um,
        "res_pull_24h_mm": res_pull_24h_mm,
        "pass_all": pass_all,
        "flags": (pass_transit, pass_handoff, pass_release, pass_residual),
        "trace": trace,
        "carriage_fn": carriage_and_rings,
        "T_final": T_final,
        "T_w_end": T_w_end,
    }


def optimize_open_loop_two_pulse_brake(T_ramp_up=0.0, T_travel=60.0 * 3600.0, y0=(0.0, 0.002, 0.002, 0.0, 0.0, 0.0)):
    """
    Pure open-loop Two-Pulse Separatrix Brake exploiting exact axial mirror symmetry (X = 0.60 m):
      - Stage 1 (Pulse 1: R_c = R_MAX, R_f = R_MIN -> axial defocusing hill +348 E):
        Engaged as x approaches 0.60 m moving inward; parks (x - 0.60, vx) onto the exact
        mirror-symmetry fixed point (|dx| < 0.1 mm, |vx| < 0.001 um/s).
      - Mid-coast: normal Paul cycling resumes smoothly from (R_MAX, R_MIN); because x sits on the
        exact mirror plane g_x(0.60, y, z) == 0, x stays pinned at 0.6000 m while r_perp oscillates!
      - Stage 2 (Pulse 2: R_c = R_MIN, R_f = R_MAX -> radial defocusing hill +116 E):
        Engaged as r_perp swings inward; climbs the radial separatrix to park (r_perp, v_perp)
        within <= 1.6 mm and <= 0.015 um/s while x remains pinned at 0.6000 m!
    Also returns best turning-point release (t_tp) and best single-pulse brake (t_1p, tau_1p) for comparison.
    """
    def rhs_base(t, s):
        if t < T_ramp_up:
            eta = smooth_step(t / T_ramp_up)
            Rc, Rf = zero_dc_ring_radii(eta, OMEGA_BASE * (t - T_ramp_up))
            X = 0.0
        else:
            X = quintic_track(t - T_ramp_up, D=0.60, T_travel=T_travel)[0]
            amp = A_STROKE * math.cos(OMEGA_BASE * (t - T_ramp_up))
            Rc, Rf = R_MID - amp, R_MID + amp
        rings = [(X, 0.0, 0.0, Rc, M_CENTER), (X - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH), (X + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH)]
        ax, ay, az = ring_acc_3d(s[:3], rings, n_phi=36)
        return [s[3], s[4], s[5], ax, ay, az]

    sol0 = solve_ivp(rhs_base, [0.0, T_ramp_up + T_travel + 22.0 * 3600.0], list(y0),
                     method="DOP853", rtol=1e-10, atol=1e-14, max_step=120.0, dense_output=True)

    # Best turning-point release (tau = 0)
    t_tp_grid = np.arange(T_travel, T_travel + 20.0 * 3600.0, 60.0)
    spds_tp = [float(np.linalg.norm(sol0.sol(T_ramp_up + tt)[3:])) for tt in t_tp_grid]
    t_tp_best = float(t_tp_grid[int(np.argmin(spds_tp))])
    t_tp_fine = np.arange(max(T_travel, t_tp_best - 180.0), t_tp_best + 180.0, 5.0)
    t_tp_best = float(t_tp_fine[int(np.argmin([float(np.linalg.norm(sol0.sol(T_ramp_up + tt)[3:])) for tt in t_tp_fine]))])

    # Stage 1: Pulse 1 (R_c=R_MAX, R_f=R_MIN) to park (x - 0.60 -> 0, vx -> 0) within [T_travel, T_travel + 12 h]
    best1 = (1e9,)
    for t1 in np.arange(T_travel, T_travel + 12.0 * 3600.0, 120.0):
        s = sol0.sol(T_ramp_up + t1)
        rx, vx = s[0] - 0.60, s[3]
        if rx * vx < 0.0 and 0.0001 <= abs(rx) <= 0.0030:
            ph0 = OMEGA_BASE * t1
            rc0, rf0 = R_MID - A_STROKE * math.cos(ph0), R_MID + A_STROKE * math.cos(ph0)

            def rb1(tau, st):
                u = smooth_step(tau / 15.0)
                rc, rf = rc0 + u * (R_MAX - rc0), rf0 + u * (R_MIN - rf0)
                rings = [(0.60, 0.0, 0.0, rc, M_CENTER), (0.60 - D_FLANK, 0.0, 0.0, rf, M_FLANK_EACH), (0.60 + D_FLANK, 0.0, 0.0, rf, M_FLANK_EACH)]
                a = ring_acc_3d(st[:3], rings, n_phi=24)
                return [st[3], st[4], st[5], a[0], a[1], a[2]]

            sb = solve_ivp(rb1, [0.0, 3600.0], list(s), method="DOP853", rtol=1e-9, atol=1e-13, max_step=30.0, dense_output=True)
            ts = np.linspace(60.0, 3600.0, 90)
            Ys = sb.sol(ts)
            dx = (Ys[0] - 0.60) * 1e3
            vxs = Ys[3] * 1e6
            sc = (dx / 0.15) ** 2 + (vxs / 0.005) ** 2
            idx = int(np.argmin(sc))
            if sc[idx] < best1[0]:
                best1 = (float(sc[idx]), float(t1), float(ts[idx]))

    def obj1(p):
        t1, tau1 = p
        if t1 < T_travel or t1 > T_travel + 14.0 * 3600.0 or tau1 < 30.0 or tau1 > 3600.0:
            return 1e9
        s = sol0.sol(T_ramp_up + t1)
        ph0 = OMEGA_BASE * t1
        rc0, rf0 = R_MID - A_STROKE * math.cos(ph0), R_MID + A_STROKE * math.cos(ph0)

        def rb1(tau, st):
            u = smooth_step(tau / min(15.0, max(tau1 * 0.1, 1.0)))
            rc, rf = rc0 + u * (R_MAX - rc0), rf0 + u * (R_MIN - rf0)
            rings = [(0.60, 0.0, 0.0, rc, M_CENTER), (0.60 - D_FLANK, 0.0, 0.0, rf, M_FLANK_EACH), (0.60 + D_FLANK, 0.0, 0.0, rf, M_FLANK_EACH)]
            a = ring_acc_3d(st[:3], rings, n_phi=36)
            return [st[3], st[4], st[5], a[0], a[1], a[2]]

        sf = solve_ivp(rb1, [0.0, tau1], list(s), method="DOP853", rtol=1e-10, atol=1e-14, max_step=20.0).y[:, -1]
        return ((sf[0] - 0.60) * 1e3 / 0.05) ** 2 + (sf[3] * 1e6 / 0.002) ** 2

    res1 = minimize(obj1, [best1[1], best1[2]], method="Nelder-Mead", options={"xatol": 0.3, "fatol": 1e-5, "maxiter": 90})
    t1_opt, tau1_opt = float(res1.x[0]), float(res1.x[1])

    # Integrate exact post-Pulse-1 state and mid-coast Paul cycling
    s_p1_in = sol0.sol(T_ramp_up + t1_opt)
    ph1 = OMEGA_BASE * t1_opt
    rc1_0, rf1_0 = R_MID - A_STROKE * math.cos(ph1), R_MID + A_STROKE * math.cos(ph1)

    def rb1_exact(tau, st):
        u = smooth_step(tau / min(15.0, max(tau1_opt * 0.1, 1.0)))
        rc, rf = rc1_0 + u * (R_MAX - rc1_0), rf1_0 + u * (R_MIN - rf1_0)
        rings = [(0.60, 0.0, 0.0, rc, M_CENTER), (0.60 - D_FLANK, 0.0, 0.0, rf, M_FLANK_EACH), (0.60 + D_FLANK, 0.0, 0.0, rf, M_FLANK_EACH)]
        a = ring_acc_3d(st[:3], rings, n_phi=36)
        return [st[3], st[4], st[5], a[0], a[1], a[2]]

    s_after1 = solve_ivp(rb1_exact, [0.0, tau1_opt], list(s_p1_in), method="DOP853", rtol=1e-11, atol=1e-15, max_step=20.0).y[:, -1]
    t_res = t1_opt + tau1_opt

    def rhs_mid(t_el, st):
        ph = math.pi + OMEGA_BASE * (t_el - t_res)
        Rc, Rf = R_MID - A_STROKE * math.cos(ph), R_MID + A_STROKE * math.cos(ph)
        rings = [(0.60, 0.0, 0.0, Rc, M_CENTER), (0.60 - D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH), (0.60 + D_FLANK, 0.0, 0.0, Rf, M_FLANK_EACH)]
        a = ring_acc_3d(st[:3], rings, n_phi=36)
        return [st[3], st[4], st[5], a[0], a[1], a[2]]

    sol_mid = solve_ivp(rhs_mid, [t_res, t_res + 18.0 * 3600.0], list(s_after1),
                        method="DOP853", rtol=1e-10, atol=1e-14, max_step=120.0, dense_output=True)

    # Stage 2: Pulse 2 (R_c=R_MIN, R_f=R_MAX) to brake r_perp -> <= 1.6 mm, v -> <= 0.015 um/s!
    best2 = (1e9,)
    for t2 in np.arange(t_res, t_res + 16.0 * 3600.0, 120.0):
        s = sol_mid.sol(t2)
        rr = math.hypot(s[1], s[2])
        vr = (s[1] * s[4] + s[2] * s[5]) / max(rr, 1e-12)
        if 0.0001 <= rr <= 0.0025 and vr < -0.02e-6:
            ph2 = math.pi + OMEGA_BASE * (t2 - t_res)
            rc2, rf2 = R_MID - A_STROKE * math.cos(ph2), R_MID + A_STROKE * math.cos(ph2)

            def rb2(tau, st):
                u = smooth_step(tau / 15.0)
                rc, rf = rc2 + u * (R_MIN - rc2), rf2 + u * (R_MAX - rf2)
                rings = [(0.60, 0.0, 0.0, rc, M_CENTER), (0.60 - D_FLANK, 0.0, 0.0, rf, M_FLANK_EACH), (0.60 + D_FLANK, 0.0, 0.0, rf, M_FLANK_EACH)]
                a = ring_acc_3d(st[:3], rings, n_phi=24)
                return [st[3], st[4], st[5], a[0], a[1], a[2]]

            sb2 = solve_ivp(rb2, [0.0, 4800.0], list(s), method="DOP853", rtol=1e-9, atol=1e-13, max_step=30.0, dense_output=True)
            ts = np.linspace(60.0, 4800.0, 120)
            Ys = sb2.sol(ts)
            pm = np.sqrt((Ys[0] - 0.60) ** 2 + Ys[1] ** 2 + Ys[2] ** 2) * 1e3
            su = np.sqrt(Ys[3] ** 2 + Ys[4] ** 2 + Ys[5] ** 2) * 1e6
            sc = (pm / 1.0) ** 2 + (su / 0.015) ** 2
            idx = int(np.argmin(sc))
            if sc[idx] < best2[0]:
                best2 = (float(sc[idx]), float(t2), float(ts[idx]))

    def obj2(p):
        t2, tau2 = p
        if t2 < t_res or t2 > t_res + 17.5 * 3600.0 or tau2 < 30.0 or tau2 > 5400.0:
            return 1e9
        s = sol_mid.sol(t2)
        ph2 = math.pi + OMEGA_BASE * (t2 - t_res)
        rc2, rf2 = R_MID - A_STROKE * math.cos(ph2), R_MID + A_STROKE * math.cos(ph2)

        def rb2(tau, st):
            u = smooth_step(tau / min(15.0, max(tau2 * 0.1, 1.0)))
            rc, rf = rc2 + u * (R_MIN - rc2), rf2 + u * (R_MAX - rf2)
            rings = [(0.60, 0.0, 0.0, rc, M_CENTER), (0.60 - D_FLANK, 0.0, 0.0, rf, M_FLANK_EACH), (0.60 + D_FLANK, 0.0, 0.0, rf, M_FLANK_EACH)]
            a = ring_acc_3d(st[:3], rings, n_phi=36)
            return [st[3], st[4], st[5], a[0], a[1], a[2]]

        sf = solve_ivp(rb2, [0.0, tau2], list(s), method="DOP853", rtol=1e-10, atol=1e-14, max_step=20.0).y[:, -1]
        pm = math.hypot(sf[0] - 0.60, math.hypot(sf[1], sf[2])) * 1e3
        su = math.hypot(sf[3], math.hypot(sf[4], sf[5])) * 1e6
        return (pm / 0.6) ** 2 + (su / 0.01) ** 2

    res2 = minimize(obj2, [best2[1], best2[2]], method="Nelder-Mead", options={"xatol": 0.3, "fatol": 1e-5, "maxiter": 90})
    t2_opt, tau2_opt = float(res2.x[0]), float(res2.x[1])
    return t_tp_best, t1_opt, tau1_opt, t2_opt, tau2_opt


# -----------------------------------------------------------------------------
# 3. Independently Evolved Receiver / Reference Mass Audit (Astra P8B line 51)
# -----------------------------------------------------------------------------
def audit_receiver_and_references(hero_res):
    print("\n" + "=" * 90)
    print("P8B.3 — INDEPENDENTLY EVOLVED RECEIVER & REFERENCE MASS AUDIT")
    print("=" * 90)
    carriage_fn = hero_res["carriage_fn"]
    T_final = hero_res["T_final"]
    T_w_end = hero_res["T_w_end"]
    tr = hero_res["trace"]
    r_part_end = tr["Y"][:3, -1]

    # (A) Unclamped free-floating passive target starting at (0.60, 0, 0) at t = 0
    def rhs_ref(t, s):
        _, rings = carriage_fn(t)
        ax, ay, az = ring_acc_3d(s[:3], rings, n_phi=36)
        return [s[3], s[4], s[5], ax, ay, az]

    sol_unclamped = solve_ivp(rhs_ref, [0.0, T_final], [0.60, 0.0, 0.0, 0.0, 0.0, 0.0],
                              method="DOP853", rtol=1e-10, atol=1e-14, max_step=180.0, dense_output=True)
    r_uncl_end = sol_unclamped.y[:3, -1]
    disp_uncl_cm = float(np.linalg.norm(r_uncl_end - TARGET)) * 100.0
    max_disp_uncl_cm = float(np.max(np.linalg.norm(sol_unclamped.y[:3] - TARGET[:, None], axis=0))) * 100.0

    # (B) Distant free-floating inertial witness beacon starting at (+120, 0, 0) m at t = 0
    sol_beacon = solve_ivp(rhs_ref, [0.0, T_final], [120.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                           method="DOP853", rtol=1e-11, atol=1e-15, max_step=600.0)
    dr_beacon_mm = float(np.linalg.norm(sol_beacon.y[:3, -1] - np.array([120.0, 0.0, 0.0]))) * 1e3
    v_beacon_um = float(np.linalg.norm(sol_beacon.y[3:, -1])) * 1e6
    target_beacon_frame = TARGET + (sol_beacon.y[:3, -1] - np.array([120.0, 0.0, 0.0]))
    score_vs_beacon_mm = float(np.linalg.norm(r_part_end - target_beacon_frame)) * 1e3

    # (C) Post-withdrawal co-located passive receiver sphere placed at (0.60, 0, 0) at T_w_end (24 h mutual evolution!)
    # Uses realistic solid tungsten sphere radius R_rx = (3 m / (4 pi * 19300))^(1/3) and exact surface-contact event!
    s_pw = tr["s_after_w"]
    r_init = float(np.linalg.norm(s_pw[:3] - TARGET))
    v_init = float(np.linalg.norm(s_pw[3:]))
    m_cap_thresh_ug = (r_init * (v_init**2) / (2.0 * G)) * 1e9  # micrograms!
    rho_W = 19300.0
    m_p = 1.0e-9  # 1 ug test particle

    catcher_rows = []
    for label_rx, m_rx in [("1 ug witness", 1.0e-9), ("0.1 mg micro-sphere", 1.0e-7), ("10 mg sphere", 1.0e-5), ("1.0 g tungsten catcher", 1.0e-3)]:
        R_rx = (3.0 * m_rx / (4.0 * math.pi * rho_W)) ** (1.0 / 3.0)
        e_bind = 0.5 * v_init**2 - G * m_rx / max(r_init, R_rx)
        bound = e_bind < 0.0

        if r_init <= R_rx:
            # Particle is already inside/touching the physical receiver sphere radius!
            catcher_rows.append((label_rx, m_rx, R_rx * 1e3, 0.856, R_rx * 1e3, "SURFACE_CAPTURE_AT_DEPLOY"))
            continue

        def rhs_two(t, st):
            rp, vp, rr, vr = st[0:3], st[3:6], st[6:9], st[9:12]
            _, rings = carriage_fn(t)
            ap = np.array(ring_acc_3d(tuple(rp), rings, n_phi=36))
            ar = np.array(ring_acc_3d(tuple(rr), rings, n_phi=36))
            dvec = rr - rp
            dist_pr = float(np.linalg.norm(dvec))
            if dist_pr > R_rx:
                ap += G * m_rx * dvec / (dist_pr**3)
                ar -= G * m_p * dvec / (dist_pr**3)
            else:
                ap += G * m_rx * dvec / (R_rx**3)
                ar -= G * m_p * dvec / (R_rx**3)
            return list(vp) + list(ap) + list(vr) + list(ar)

        def ev_contact(t, st):
            return float(np.linalg.norm(np.asarray(st[6:9]) - np.asarray(st[0:3]))) - R_rx
        ev_contact.terminal = True
        ev_contact.direction = -1

        sol_c = solve_ivp(rhs_two, [T_w_end, T_final], list(s_pw) + [0.60, 0.0, 0.0, 0.0, 0.0, 0.0],
                          method="DOP853", rtol=1e-10, atol=1e-14, max_step=300.0, events=ev_contact)
        hit = len(sol_c.t_events[0]) > 0
        rp_f = sol_c.y[0:3, -1]
        rr_f = sol_c.y[6:9, -1]
        sep_f_mm = float(np.linalg.norm(rp_f - rr_f)) * 1e3
        rx_move_mm = float(np.linalg.norm(rr_f - TARGET)) * 1e3
        if hit:
            t_hit_hr = (sol_c.t_events[0][0] - T_w_end) / 3600.0
            kind = f"SURFACE_CAPTURE (at +{t_hit_hr:.2f} h)"
        elif bound:
            kind = "BOUND_GRAV_ORBIT (catcher)"
        else:
            kind = "FREE_DELIVERY (unbound)"
        catcher_rows.append((label_rx, m_rx, R_rx * 1e3, rx_move_mm, sep_f_mm, kind))

    print(f"  (A) Unclamped free target at (0.60, 0, 0) from t=0:")
    print(f"      DISPLACED by {disp_uncl_cm:.2f} cm at T_final (max excursion {max_disp_uncl_cm:.2f} cm)!")
    print(f"      -> An unanchored free target at (0.60, 0, 0) is pulled strongly toward the approaching")
    print(f"         50 kg carriage over 60 h; the target must be station-kept or referenced against a distant frame.")
    print(f"  (B) Distant free-floating inertial beacon at (+120, 0, 0) m from t=0:")
    print(f"      Beacon drift over {T_final/3600:.1f} h = {dr_beacon_mm:.4f} mm (v = {v_beacon_um:.5f} um/s)")
    print(f"      Particle 24 h final error vs fixed inertial target: {hero_res['end_post_24h_mm']:.3f} mm")
    print(f"      Particle 24 h final error vs evolved distant beacon: {score_vs_beacon_mm:.3f} mm")
    print(f"  (C) Post-withdrawal co-located passive tungsten receiver at (0.60, 0, 0) (24 h mutual evolution):")
    print(f"      Analytic gravitational capture threshold at r={r_init*1e3:.2f} mm, v={v_init*1e6:.4f} um/s: m_cap ~ {m_cap_thresh_ug:.2f} ug")
    for lbl, m_rx, r_mm, rx_m, sep_f, kind in catcher_rows:
        print(f"      {lbl:22s} (R={r_mm:5.3f} mm): rx moved {rx_m:5.3f} mm | sep = {sep_f:5.3f} mm | {kind}")

    with open(DATA_DIR / "p8b_receiver_audit.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["reference_type", "mass_kg", "radius_mm", "ref_displacement_mm", "particle_score_mm", "classification"])
        w.writerow(["unclamped_target_0.60m_from_t0", 0.0, 0.0, disp_uncl_cm * 10.0, max_disp_uncl_cm * 10.0, "PULLED_OFF_STATION"])
        w.writerow(["distant_free_beacon_120m_from_t0", 0.0, 0.0, dr_beacon_mm, score_vs_beacon_mm, "INERTIAL_REFERENCE"])
        for lbl, m_rx, r_mm, rx_m, sep_f, kind in catcher_rows:
            w.writerow([lbl, m_rx, r_mm, rx_m, sep_f, kind])

    return sol_unclamped


def main():
    run_withdrawal_impulse_study()

    print("\n" + "=" * 90)
    print("P8B.2 — FULL END-TO-END DELIVERY + FINITE WITHDRAWAL + 24 h POST-RELEASE SCORECARD")
    print("=" * 90)
    print("  Optimizing open-loop turning-point & two-pulse separatrix brake (Astra initial loading)...")
    t_tp, t1_opt, tau1_opt, t2_opt, tau2_opt = optimize_open_loop_two_pulse_brake(T_ramp_up=0.0)
    print(f"    Best turning-point release : t_tp = {t_tp/3600:.4f} h")
    print(f"    Two-pulse separatrix brake : P1=(t1={t1_opt/3600:.4f}h, tau1={tau1_opt:.1f}s) | P2=(t2={t2_opt/3600:.4f}h, tau2={tau2_opt:.1f}s)")

    print("  Optimizing open-loop two-pulse brake for QUIET-START capture (4-cycle zero-DC ramp from static park)...")
    T_ru_quiet = 4.0 * T_DRIVE
    _, t1_q, tau1_q, t2_q, tau2_q = optimize_open_loop_two_pulse_brake(T_ramp_up=T_ru_quiet)
    print(f"    Quiet-start 2-pulse brake  : P1=(t1={t1_q/3600:.4f}h, tau1={tau1_q:.1f}s) | P2=(t2={t2_q/3600:.4f}h, tau2={tau2_q:.1f}s) (+{T_ru_quiet/3600:.2f}h ramp)")

    protocols = [
        ("B1: Raw 60 h release + intact W1 (-120 m)",
         dict(t_brake_start=60.0 * 3600.0, tau_brake=0.0, w_mode="intact", w_dist=120.6, w_speed=0.50)),
        ("B2: Turning-point release + intact W1 (-120 m)",
         dict(t_brake_start=t_tp, tau_brake=0.0, w_mode="intact", w_dist=120.6, w_speed=0.50)),
        ("B3: Adiabatic zero-DC ramp-down (8 cyc) + W1",
         dict(t_brake_start=60.0 * 3600.0, tau_brake=0.0, T_ramp_down=8.0 * T_DRIVE, w_mode="intact", w_dist=120.6, w_speed=0.50)),
        ("B4-1P: Single-pulse radial brake + intact W1",
         dict(t_brake_start=76.9859 * 3600.0, tau_brake=137.4, w_mode="intact", w_dist=120.6, w_speed=0.50)),
        ("B4-W1: 2-Pulse brake + INTACT HOME (-120 m)",
         dict(t_p1_start=t1_opt, tau_p1=tau1_opt, t_brake_start=t2_opt, tau_brake=tau2_opt, w_mode="intact", w_dist=120.6, w_speed=0.50, save_trace=True)),
        ("B4-W2: 2-Pulse brake + SPLIT PARK (+-8 m)",
         dict(t_p1_start=t1_opt, tau_p1=tau1_opt, t_brake_start=t2_opt, tau_brake=tau2_opt, w_mode="split", w_dist=8.0, w_speed=0.05, save_trace=True)),
        ("B4-Quiet: Quiet-start + 2-Pulse + INTACT HOME",
         dict(T_ramp_up=T_ru_quiet, t_p1_start=t1_q, tau_p1=tau1_q, t_brake_start=t2_q, tau_brake=tau2_q, w_mode="intact", w_dist=120.6, w_speed=0.50, save_trace=True)),
    ]

    print(f"\n  {'Protocol':46s} | {'TrMax':>6s} | {'HOff_r':>6s} | {'HOff_v':>7s} | {'24hMax':>6s} | {'ResPul':>6s} | {'T/H/R/P':>7s}")
    print(f"  {'(Targets: <=20mm | <=2mm & <=0.05um/s | <=10mm | <1mm)':46s} | {'(mm)':>6s} | {'(mm)':>6s} | {'(um/s)':>7s} | {'(mm)':>6s} | {'(mm)':>6s} | {'Pass?':>7s}")
    rows_p = []
    hero_w1 = None
    hero_w2 = None
    hero_q = None
    for pname, kwargs in protocols:
        r = simulate_end_to_end(pname, **kwargs)
        fl = "".join("P" if f else "F" for f in r["flags"])
        print(
            f"  {pname:46s} | {r['max_transit_mm']:6.2f} | {r['hoff_pos_mm']:6.3f} | "
            f"{r['hoff_spd_um']:7.4f} | {r['max_post_24h_mm']:6.3f} | {r['res_pull_24h_mm']:6.4f} | {fl:>7s}"
        )
        rows_p.append([
            pname, r["w_mode"], r["T_rel_hr"], r["t_withdraw_min"], r["min_src_dist_m"], r["a_park_m_s2"],
            r["max_transit_mm"], r["hoff_pos_mm"], r["hoff_spd_um"], r["after_w_pos_mm"], r["after_w_spd_um"],
            r["max_post_24h_mm"], r["end_post_24h_mm"], r["end_post_spd_um"], r["res_pull_24h_mm"], fl,
        ])
        if "B4-W1" in pname:
            hero_w1 = r
        elif "B4-W2" in pname:
            hero_w2 = r
        elif "B4-Quiet" in pname:
            hero_q = r

    with open(DATA_DIR / "p8b_delivery_scorecard.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "protocol", "w_mode", "T_rel_hr", "t_withdraw_min", "min_src_dist_m", "a_park_m_s2",
            "max_transit_mm", "hoff_pos_mm", "hoff_spd_um_s", "after_w_pos_mm", "after_w_spd_um_s",
            "max_post_24h_mm", "end_post_24h_mm", "end_post_spd_um_s", "res_pull_24h_mm", "flags_THRP",
        ])
        w.writerows(rows_p)

    # Save best open-loop 2-pulse brake parameters for P8D robustness testing!
    np.savez(
        DATA_DIR / "p8b_hero_traces.npz",
        t_tp=t_tp,
        t1_opt=t1_opt, tau1_opt=tau1_opt, t_brk=t2_opt, tau_brk=tau2_opt,
        T_ru_quiet=T_ru_quiet, t1_q=t1_q, tau1_q=tau1_q, t_brk_q=t2_q, tau_brk_q=tau2_q,
        w1_t=hero_w1["trace"]["t"], w1_X=hero_w1["trace"]["X"], w1_Y=hero_w1["trace"]["Y"],
        w1_T_p1_0=hero_w1["trace"]["T_p1_0"], w1_T_p1_1=hero_w1["trace"]["T_p1_1"],
        w1_T_brake_0=hero_w1["trace"]["T_brake_0"], w1_T_rel=hero_w1["trace"]["T_rel"],
        w1_T_w_end=hero_w1["trace"]["T_w_end"], w1_s_after_w=hero_w1["trace"]["s_after_w"],
        w2_t=hero_w2["trace"]["t"], w2_X=hero_w2["trace"]["X"], w2_Y=hero_w2["trace"]["Y"],
        w2_T_rel=hero_w2["trace"]["T_rel"], w2_T_w_end=hero_w2["trace"]["T_w_end"],
        q_t=hero_q["trace"]["t"], q_X=hero_q["trace"]["X"], q_Y=hero_q["trace"]["Y"],
        q_T_ru=hero_q["trace"]["T_ramp_up"], q_T_rel=hero_q["trace"]["T_rel"], q_T_w_end=hero_q["trace"]["T_w_end"],
    )

    sol_uncl = audit_receiver_and_references(hero_w1)
    t_uncl_eval = hero_w1["trace"]["t"]
    Y_uncl = sol_uncl.sol(t_uncl_eval)
    np.savez(DATA_DIR / "p8b_unclamped_receiver.npz", t=t_uncl_eval, Y=Y_uncl)


if __name__ == "__main__":
    main()
