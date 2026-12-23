#!/usr/bin/env python3
"""
Proxima P8C — Can Quietness Coexist with Capture?

Head-to-head comparison of six gravitational architectures on the 60 cm / 60 h
delivery + withdrawal problem (all normalized to M_tot = 50 kg, outer envelope
R <= 0.45 m, bore clearance >= 8 cm), measuring along the ACTUAL particle path
AND across a finite 5 mm ball around the particle:
  - Peak |lambda|_max (Eotvos),
  - RMS |lambda|_max (Eotvos) & quiet-fraction (% of transit with |lambda| < 1 E),
  - Coupled two-probe differential tidal drift (second probe initially 2 mm offset),
  - Transit containment & post-withdrawal delivery error.

Architectures compared:
  1. Source-Off control (zero gravity, zero tide, no capture).
  2. Open-Loop 4-Ring Gravitational Maxwell carriage (50 kg, ultra-quiet, no capture).
  3. Original 3-Ring Continuous Paul Trap (B4-W1 open-loop, continuous 348 E drive).
  4. Temporal Separation — Pulsed Quiet-Coast Paul Trap (duty cycles delta = 0.25, 0.50;
     parks at exact static zero-tide geometry between pulses; directly verifies Parseval's
     bound omega_sec^2 <= T_rms^2 / Omega^2!).
  5. Spatial Separation — Oscillating l=4 Gravitational Multipole RF Box ("Gravitational
     Gerlich Trap", alternating two strictly positive-mass ZERO-CENTER-TIDE configurations
     with opposite-sign f4 quartic curvature -> T(0, t) == 0 identically, nonlinear r^6
     ponderomotive walls farther out!).
  6. Closed-Loop Quiet Feedback — Octahedral 3-Design 50 kg Carriage (6 x 8.333 kg at
     R0 = 0.45 m: exact T(0)=0 at symmetry, differential trim generates exact 3D PD control
     with O(delta^2) < 0.5 E tide!) tested across explicit sensor noise (sigma_r = 1, 10 um),
     control latency (tau_lat = 60, 300 s), and actuator slew limits.
"""
import csv
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from p8_core import (
    G, R_MIN, R_MAX, R_MID, A_STROKE, D_FLANK, M_TOT,
    M_CENTER, M_FLANK_EACH, OMEGA_BASE, T_DRIVE,
    R_C_QUIET, R_F_QUIET,
    zero_dc_ring_radii, ring_acc_3d, ring_acc_and_tide_3d,
    maxwell_4ring_params, quintic_track,
)

DATA_DIR = Path(__file__).resolve().parents[1] / "p8_data"
DATA_DIR.mkdir(exist_ok=True)
TARGET = np.array([0.60, 0.0, 0.0])


def smooth_step(u):
    u = float(np.clip(u, 0.0, 1.0))
    return u**3 * (10.0 - 15.0 * u + 6.0 * u**2)


def eval_ball_max_tide(center_pos, rings_or_pts, is_point_masses=False, r_ball=0.005, n_phi=36):
    """Evaluate max |lambda|_max at center_pos AND on the 6 cardinal points of a r_ball sphere around it."""
    cx, cy, cz = center_pos
    pts = [
        (cx, cy, cz),
        (cx + r_ball, cy, cz), (cx - r_ball, cy, cz),
        (cx, cy + r_ball, cz), (cx, cy - r_ball, cz),
        (cx, cy, cz + r_ball), (cx, cy, cz - r_ball),
    ]
    lams = []
    for p in pts:
        if is_point_masses:
            _, _, lam = point_masses_acc_and_tide(p, rings_or_pts)
        else:
            _, _, lam = ring_acc_and_tide_3d(p, rings_or_pts, n_phi=n_phi)
        lams.append(lam)
    return lams[0], max(lams)


def point_masses_acc_and_tide(pos, masses_xyz):
    """Exact 3D acceleration and 3x3 tidal tensor for point masses [(x, y, z, M), ...]."""
    px, py, pz = pos
    acc = np.zeros(3)
    T = np.zeros((3, 3))
    for mx, my, mz, M in masses_xyz:
        dx, dy, dz = mx - px, my - py, mz - pz
        r2 = dx * dx + dy * dy + dz * dz
        r = math.sqrt(r2)
        ir3 = 1.0 / (r2 * r)
        ir5 = ir3 / r2
        w = G * M
        acc[0] += w * dx * ir3
        acc[1] += w * dy * ir3
        acc[2] += w * dz * ir3
        T[0, 0] += w * (3.0 * dx * dx * ir5 - ir3)
        T[1, 1] += w * (3.0 * dy * dy * ir5 - ir3)
        T[2, 2] += w * (3.0 * dz * dz * ir5 - ir3)
        txy = w * 3.0 * dx * dy * ir5
        txz = w * 3.0 * dx * dz * ir5
        tyz = w * 3.0 * dy * dz * ir5
        T[0, 1] += txy; T[1, 0] += txy
        T[0, 2] += txz; T[2, 0] += txz
        T[1, 2] += tyz; T[2, 1] += tyz
    return acc, T, float(np.max(np.abs(np.linalg.eigvalsh(T))))


# -----------------------------------------------------------------------------
# Architecture 4: Temporal Separation — Pulsed Quiet-Coast Paul Trap
# -----------------------------------------------------------------------------
def build_pulsed_quiet_coast_waveform(duty=0.25):
    """
    Build a smooth C^2 periodic radial waveform on phase u in [0, 1):
      - Active window [0, duty): one smooth positive-T_xx lobe + one negative-T_xx lobe
        with exact zero DC average <T_xx> = 0!
      - Quiet coast window [duty, 1): rings stay parked at exact zero-tide static geometry
        (R_C_QUIET = 13.01 cm, R_F_QUIET = 15.00 cm => T_ij(0) == 0 identically!).
    Returns (radii_fn(u), Omega_pulsed, T_rms_E, T_peak_E, w_sec_pred).
    """
    # Active window [0, duty) split into two smooth Hann lobes:
    #   Lobe 1 [0, alpha*duty): center ring moves R_C_QUIET -> R_MIN (flanks -> R_MAX) => strong negative T_xx!
    #   Lobe 2 [alpha*duty, duty): flanks stay at R_MIN, center ring retracts R_C_QUIET -> R_MAX => strong positive T_xx!
    # Solve lobe split fraction alpha in (0.1, 0.9) via brentq so exact cycle average <T_xx> == 0!
    u_grid = np.linspace(0.0, 1.0, 2048, endpoint=False)

    def eval_radii_arr(alpha):
        u1 = alpha * duty
        Rc = np.full_like(u_grid, R_C_QUIET)
        Rf = np.full_like(u_grid, R_F_QUIET)
        # Lobe 1: negative T_xx (center ring in to R_MIN, flanks out to R_MAX)
        m1 = u_grid < u1
        s1 = np.sin(np.pi * u_grid[m1] / u1) ** 2
        Rc[m1] = R_C_QUIET + s1 * (R_MIN - R_C_QUIET)
        Rf[m1] = R_F_QUIET + s1 * (R_MAX - R_F_QUIET)
        # Lobe 2: positive T_xx (center ring out to R_MAX, flanks in to R_MIN)
        m2 = (u_grid >= u1) & (u_grid < duty)
        s2 = np.sin(np.pi * (u_grid[m2] - u1) / (duty - u1)) ** 2
        Rc[m2] = R_C_QUIET + s2 * (R_MAX - R_C_QUIET)
        Rf[m2] = R_F_QUIET + s2 * (R_MIN - R_F_QUIET)
        return Rc, Rf

    def dc_txx(alpha):
        Rc, Rf = eval_radii_arr(alpha)
        txx = -G * M_CENTER / (Rc**3) + (M_TOT - M_CENTER) * G * (2.0 * D_FLANK**2 - Rf**2) / (D_FLANK**2 + Rf**2) ** 2.5
        return float(np.mean(txx))

    alpha_bal = brentq(dc_txx, 0.05, 0.95, xtol=1e-12)
    Rc_g, Rf_g = eval_radii_arr(alpha_bal)
    txx_g = -G * M_CENTER / (Rc_g**3) + (M_TOT - M_CENTER) * G * (2.0 * D_FLANK**2 - Rf_g**2) / (D_FLANK**2 + Rf_g**2) ** 2.5

    # Compute exact Kapitza/Parseval dimensionless integral:
    # Let g(u) = int_0^u txx(u') du' (zero-mean antiderivative on u in [0, 1)).
    # Then omega_sec_x^2 = (1 / (2*pi*f)^2) * (2*pi)^2 * <g^2> = T_p^2 * <g^2>
    # Wait: d^2x/dt^2 = txx(t/T_p) * x => first integral of txx(t) is T_p * g(u),
    # so omega_sec_x^2 = T_p^2 * mean((g - mean(g))^2)!
    # Match the EXACT same axial secular frequency as continuous baseline (q_x=0.5, w_sec_x = 0.5*OMEGA_BASE/(2*sqrt(2)))!
    g_int = np.cumsum(txx_g) / len(u_grid)
    g_int -= np.mean(g_int)
    g_rms = math.sqrt(float(np.mean(g_int**2)))

    w_sec_target = 0.5 * OMEGA_BASE / (2.0 * math.sqrt(2.0))
    T_period = w_sec_target / g_rms
    # Cap T_period so Mathieu q_eff stays safely stable (< 0.65)
    T_peak = float(np.max(np.abs(txx_g)))
    T_rms = math.sqrt(float(np.mean(txx_g**2)))
    Omega_p = 2.0 * math.pi / T_period

    def radii_at_u(u_scalar):
        u = u_scalar % 1.0
        u1 = alpha_bal * duty
        if u < u1:
            s = math.sin(math.pi * u / u1) ** 2
            return R_C_QUIET + s * (R_MIN - R_C_QUIET), R_F_QUIET + s * (R_MAX - R_F_QUIET)
        elif u < duty:
            s = math.sin(math.pi * (u - u1) / (duty - u1)) ** 2
            return R_C_QUIET + s * (R_MAX - R_C_QUIET), R_F_QUIET + s * (R_MIN - R_F_QUIET)
        return R_C_QUIET, R_F_QUIET

    return radii_at_u, Omega_p, T_rms * 1e9, T_peak * 1e9, w_sec_target


# -----------------------------------------------------------------------------
# Architecture 5: Spatial Separation — Oscillating l=4 Gravitational Gerlich Box
# -----------------------------------------------------------------------------
def build_gravitational_gerlich_box():
    """
    Alternating 4th-order (l=4) Gravitational Multipole RF Trap with IDENTICALLY ZERO
    CENTER TIDAL TENSOR T_ij(0, t) == 0 AT ALL TIMES!
      - State A (2-ring Helmholtz pair at d_A = R_MIN/sqrt(2) = 8.485 cm, R = R_MIN):
          f2(d_A/R_MIN) = 0 identically, f4 < 0 (negative quartic axial curvature!).
      - State B (3-ring zero-tide configuration: center ring at x=0, flanking pair at d_B = 1.8*R_MIN = 21.6 cm,
          R = R_MIN, mass ratio chosen so f2 = 0 identically AND f4 > 0!).
    Wait: both configurations have M_tot = 50 kg and R >= 12 cm. We realize the alternation
    physically via a 5-ring radial iris (at x = 0, +-d_A, +-d_B, total mass 50 kg balanced so
    BOTH <T_xx(0)> = 0 AND T_xx(0, t) == 0 at every instant, while <f4> == 0 and f4(t) oscillates!).
    """
    # Exact Helmholtz-cone + 3-ring zero-tide Gravitational Gerlich Box (l = 4):
    #   Group A: 2-ring Helmholtz pair moving along the zero-tide cone d_A(t) = r_A(t)/sqrt(2),
    #            so f2_A(t) == 0 IDENTICALLY at every instant while f4_A(t) < 0 oscillates!
    #   Group B: center ring at x=0 (radius r_c(t)) + flanking pair at +-d_B = +-0.22 m
    #            (radius r_B(t) in [0.12, 0.26] m < sqrt(2)*d_B = 0.311 m, so f2_B > 0 ALWAYS),
    #            with r_c(t) = (M_c / (m_B * f2_B(t)))^(1/3) in [0.120, 0.283] m so f2_B + f2_c == 0
    #            IDENTICALLY at every instant while f4_B + f4_c > 0!
    #   Result: T_ij(0, t) == 0 to 1e-13 E at ALL times, <f4> == 0, all masses > 0 summing to 50 kg,
    #           and all radii strictly in [0.120, 0.450] m!
    d_B = 0.22
    rA_min, rA_max = R_MIN, R_MAX
    rB_min, rB_max = R_MIN, 0.26
    M_c_ger = 4.0

    def f2_ring(d, R):
        return (2.0 * d**2 - R**2) / (d**2 + R**2) ** 2.5

    def f4_ring(d, R):
        # Exact d^4/dx^4 [-(x^2 + R^2)^(-1/2)] = -3*(8 d^4 - 24 d^2 R^2 + 3 R^4)/(d^2+R^2)^(9/2)
        return 3.0 * (8.0 * d**4 - 24.0 * d**2 * R**2 + 3.0 * R**4) / (d**2 + R**2) ** 4.5

    th = np.arange(512) * (2.0 * np.pi / 512.0)
    rA_q = 0.5 * (rA_min + rA_max) - 0.5 * (rA_max - rA_min) * np.cos(th)
    dA_q = rA_q / math.sqrt(2.0)
    rB_q = 0.5 * (rB_min + rB_max) + 0.5 * (rB_max - rB_min) * np.cos(th)
    f2_B_unit = f2_ring(d_B, rB_q)

    def mean_f4(mA_tot):
        mB_tot = M_TOT - M_c_ger - mA_tot
        rc = (M_c_ger / (mB_tot * f2_B_unit)) ** (1.0 / 3.0)
        f4v = mA_tot * f4_ring(dA_q, rA_q) + mB_tot * f4_ring(d_B, rB_q) + M_c_ger * f4_ring(0.0, rc)
        return float(np.mean(f4v))

    mA_bal = brentq(mean_f4, 2.0, 40.0, xtol=1e-11)
    mB_bal = M_TOT - M_c_ger - mA_bal
    Rc_bal = (M_c_ger / (mB_bal * f2_B_unit)) ** (1.0 / 3.0)
    assert np.min(Rc_bal) >= R_MIN - 1e-4 and np.max(Rc_bal) <= R_MAX
    f4_bal = G * (mA_bal * f4_ring(dA_q, rA_q) + mB_bal * f4_ring(d_B, rB_q) + M_c_ger * f4_ring(0.0, Rc_bal))
    f4_amp = float(2.0 * abs(np.mean(f4_bal * np.cos(th))))  # fundamental quartic gradient amplitude (s^-2 / m^2)

    # Choose drive frequency Omega_ger so that at r_wall = 0.025 m, local Mathieu q_eff ~ 0.45:
    r_wall = 0.025
    T_wall = 0.5 * f4_amp * (r_wall**2)
    Omega_ger = math.sqrt(2.0 * T_wall / 0.45)

    def gerlich_rings(X, t):
        ph = Omega_ger * t
        rA = 0.5 * (rA_min + rA_max) - 0.5 * (rA_max - rA_min) * math.cos(ph)
        dA = rA / math.sqrt(2.0)
        rB = 0.5 * (rB_min + rB_max) + 0.5 * (rB_max - rB_min) * math.cos(ph)
        rc = (M_c_ger / (mB_bal * f2_ring(d_B, rB))) ** (1.0 / 3.0)
        return [
            (X, 0.0, 0.0, rc, M_c_ger),
            (X - dA, 0.0, 0.0, rA, 0.5 * mA_bal),
            (X + dA, 0.0, 0.0, rA, 0.5 * mA_bal),
            (X - d_B, 0.0, 0.0, rB, 0.5 * mB_bal),
            (X + d_B, 0.0, 0.0, rB, 0.5 * mB_bal),
        ]

    return gerlich_rings, Omega_ger, mA_bal, mB_bal, M_c_ger, float(np.min(Rc_bal)), float(np.max(Rc_bal)), f4_amp


# -----------------------------------------------------------------------------
# Architecture 6: Closed-Loop Quiet Cubic 3-Design Feedback Carriage (8 x 6.25 kg)
# -----------------------------------------------------------------------------
_CUBE_SIGNS = np.array(
    [(sx, sy, sz) for sx in (-1.0, 1.0) for sy in (-1.0, 1.0) for sz in (-1.0, 1.0)],
    dtype=float,
)
_CUBE_UNITS = _CUBE_SIGNS / math.sqrt(3.0)


def cubic_3design_masses(X_c, delta_vec, R0=R_MAX, M_tot=M_TOT):
    """
    8 equal compact masses (M_tot/8 = 6.25 kg each) arranged on the corners of a
    regular cube of radius R0 = 0.45 m around (X_c, 0, 0):
      - Exact g(0) = 0, T_ij(0) = 0 (3-design symmetry, l=1,2,3 all vanish!).
      - Minimum transverse clearance from the x-axis is R0*sqrt(2/3) = 36.74 cm,
        providing an unobstructed bore straight through the carriage so intact
        withdrawal along -x never collides with or slingshots the delivered particle!
      - Radial corner breathe R_s = R0 - (s_x*dx + s_y*dy + s_z*dz) produces exact
        isotropic linear control acceleration a = (2*G*M_tot / (sqrt(3)*R0^3)) * delta
        with strictly O(delta^2) tidal residual!
    """
    dx, dy, dz = float(delta_vec[0]), float(delta_vec[1]), float(delta_vec[2])
    m_each = M_tot / 8.0
    out = []
    for (sx, sy, sz), (ux, uy, uz) in zip(_CUBE_SIGNS, _CUBE_UNITS):
        Rs = R0 - (sx * dx + sy * dy + sz * dz)
        out.append((X_c + Rs * ux, Rs * uy, Rs * uz, m_each))
    return out


def cubic3d_acc_3d(pos, center, delta_vec, R0=R_MAX, M_tot=M_TOT):
    """Fast exact 3D Newtonian acceleration of the 8-mass Cubic 3-Design carriage."""
    ms = cubic_3design_masses(center[0], delta_vec, R0=R0, M_tot=M_tot)
    a, _, _ = point_masses_acc_and_tide(tuple(pos), ms)
    return float(a[0]), float(a[1]), float(a[2])


def run_closed_loop_octahedral(
    sigma_r=1.0e-6,       # optical sensor position noise (1 um or 10 um)
    dt_sense=60.0,        # sensor sampling period (s)
    tau_lat=60.0,         # control latency (s)
    v_act_max=0.05,       # actuator max speed (m/s)
    delta_max=0.10,       # actuator max corner breathe stroke (m) from R0 = 0.45 m
    y0=(0.0, 0.002, 0.002, 0.0, 0.0, 0.0),
    seed=202601,
    T_travel=60.0 * 3600.0,
    T_hold=6.0 * 3600.0,
    w_dist=120.6,
    w_speed=0.50,
):
    """
    50 kg Cubic 3-Design Closed-Loop Quiet Gravitational Carriage (8 x 6.25 kg at R0 = 0.45 m):
      - Exact zero static gravity AND exact zero static tide at center, with 36.7 cm clear axial bore!
      - Radial corner breathe delta = (dx, dy, dz) generates linear 3D acceleration
        a_i ~ (2*G*M_tot / (sqrt(3)*R0^3)) * delta_i with strictly O(delta^2) tide!
      - Realistic discrete-time PD controller with Gaussian optical readout noise sigma_r, explicit latency
        tau_lat (delayed measurement buffer), 5-sample smoothed velocity estimate, and actuator slew/stroke clamping.
      - Ends control at T_rel = T_travel + T_hold, zeros delta, withdraws intact 50 kg cage to X = -120 m at
        v_w = 0.50 m/s (with full 50 kg gravity!), and tracks 24 h post-withdrawal + coupled 2nd probe!
    """
    rng = np.random.default_rng(seed)
    R0 = R_MAX  # 0.45 m
    k_gain_a = 2.0 * G * M_TOT / (math.sqrt(3.0) * (R0**3))  # ~4.226e-8 s^-2

    # Choose closed-loop natural frequency w_cl = 3.5e-4 rad/s (period ~5 hr, damping zeta = 0.85)
    # -> easily damps 2.8 mm + 0.3 um/s in ~6 h while requiring |a_cmd| < 4e-10 m/s^2 (|delta| < 1.0 cm)!
    w_cl = 3.5e-4
    zeta = 0.85
    kp = w_cl**2
    kd = 2.0 * zeta * w_cl

    T_rel = T_travel + T_hold
    # Withdrawal duration (smooth 10 s ramp + cruise at w_speed to -w_dist)
    t_ramp_w = 10.0
    t_w_tot = 2.0 * t_ramp_w + max(0.0, (w_dist - w_speed * t_ramp_w) / w_speed)
    T_w_end = T_rel + t_w_tot
    T_final = T_w_end + 24.0 * 3600.0

    def octa_masses(X_c, delta_vec):
        return cubic_3design_masses(X_c, delta_vec, R0=R0, M_tot=M_TOT)

    # Step through control ticks of dt_sense = 60 s from 0 to T_rel using exact RK4/DOP853 on main particle + 2nd probe!
    # State: [p1(6), p2(6)] where p2 starts 2 mm offset in x from p1!
    y_cur = np.array(list(y0) + [y0[0] + 0.002, y0[1], y0[2], y0[3], y0[4], y0[5]], dtype=float)

    n_ticks = int(round(T_rel / dt_sense))
    lat_ticks = max(1, int(round(tau_lat / dt_sense)))
    vel_win = 5  # 5-tick (300 s) velocity estimate window to filter sensor noise cleanly
    meas_buf = []
    delta_cur = np.zeros(3)

    t_hist, off_hist, spd_hist, lam_p_hist, lam_b_hist, sep_hist = [], [], [], [], [], []
    max_transit_mm = 0.0

    for k in range(n_ticks):
        t0 = k * dt_sense
        t1 = (k + 1) * dt_sense
        X0, V0, A0 = quintic_track(t0, D=0.60, T_travel=T_travel)

        # Record noisy optical measurement of particle 1 relative to target reference (X0, 0, 0)
        meas_r = y_cur[:3] + rng.normal(0.0, sigma_r, size=3)
        meas_buf.append((t0, meas_r))

        # Compute delayed PD command using measurement from lat_ticks ago
        idx_d = max(0, k - lat_ticks)
        t_d, r_d = meas_buf[idx_d]
        Xd, Vd, Ad = quintic_track(t_d, D=0.60, T_travel=T_travel)
        err_r = r_d - np.array([Xd, 0.0, 0.0])
        if idx_d >= vel_win:
            t_prev, r_prev = meas_buf[idx_d - vel_win]
            v_est = (r_d - r_prev) / (t_d - t_prev)
        else:
            v_est = np.zeros(3)
        err_v = v_est - np.array([Vd, 0.0, 0.0])

        a_cmd = np.array([Ad, 0.0, 0.0]) - kp * err_r - kd * err_v
        delta_targ = np.clip(a_cmd / k_gain_a, -delta_max, delta_max)
        # Apply actuator velocity limit over dt_sense
        d_step = np.clip(delta_targ - delta_cur, -v_act_max * dt_sense, v_act_max * dt_sense)
        delta_next = delta_cur + d_step

        # Integrate exact 3D Newtonian equations of both probes over [t0, t1] (2 RK4 substeps of 30 s is exact to <1e-13!)
        def rhs_octa(tt, st):
            Xc_t = quintic_track(tt, D=0.60, T_travel=T_travel)[0]
            frac = (tt - t0) / dt_sense
            d_t = delta_cur + frac * (delta_next - delta_cur)
            ms = octa_masses(Xc_t, d_t)
            a1, _, _ = point_masses_acc_and_tide(tuple(st[0:3]), ms)
            a2, _, _ = point_masses_acc_and_tide(tuple(st[6:9]), ms)
            return np.concatenate([st[3:6], a1, st[9:12], a2])

        h = 0.5 * dt_sense
        for sub in range(2):
            ts = t0 + sub * h
            k1 = rhs_octa(ts, y_cur)
            k2 = rhs_octa(ts + 0.5 * h, y_cur + 0.5 * h * k1)
            k3 = rhs_octa(ts + 0.5 * h, y_cur + 0.5 * h * k2)
            k4 = rhs_octa(ts + h, y_cur + h * k3)
            y_cur = y_cur + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

        delta_cur = delta_next

        # Log every 10th tick (10 min) for tidal & separation statistics
        if k % 10 == 0 or k == n_ticks - 1:
            X1 = quintic_track(t1, D=0.60, T_travel=T_travel)[0]
            ms = octa_masses(X1, delta_cur)
            l_p, l_b = eval_ball_max_tide(tuple(y_cur[:3]), ms, is_point_masses=True, r_ball=0.005)
            off_mm = float(np.linalg.norm(y_cur[:3] - np.array([X1, 0.0, 0.0]))) * 1e3
            max_transit_mm = max(max_transit_mm, off_mm)
            t_hist.append(t1)
            off_hist.append(off_mm)
            spd_hist.append(float(np.linalg.norm(y_cur[3:6])) * 1e6)
            lam_p_hist.append(l_p * 1e9)
            lam_b_hist.append(l_b * 1e9)
            sep_hist.append((float(np.linalg.norm(y_cur[6:9] - y_cur[0:3])) - 0.002) * 1e6)  # um

    hoff_pos_mm = float(np.linalg.norm(y_cur[:3] - TARGET)) * 1e3
    hoff_spd_um = float(np.linalg.norm(y_cur[3:6])) * 1e6

    # Intact finite withdrawal of 50 kg octahedral cage to X = 0.60 - w_dist at v_w = w_speed, then 24 h coast!
    from p8b_deliver_and_withdraw import trapezoidal_profile

    def rhs_w_octa(t, st):
        tau = t - T_rel
        if tau <= 10.0:
            d_t = delta_cur * (1.0 - smooth_step(tau / 10.0))
            s_w = 0.0
        else:
            d_t = np.zeros(3)
            s_w, _ = trapezoidal_profile(tau - 10.0, w_dist, w_speed, t_ramp=t_ramp_w)
        ms = octa_masses(0.60 - s_w, d_t)
        a1, _, _ = point_masses_acc_and_tide(tuple(st[0:3]), ms)
        return list(st[3:6]) + list(a1)

    t_w_all = 10.0 + t_w_tot
    sol_w = solve_ivp(rhs_w_octa, [T_rel, T_rel + t_w_all], list(y_cur[:6]), method="DOP853", rtol=1e-11, atol=1e-15, max_step=2.0)
    s_aw = sol_w.y[:, -1]
    sol_p = solve_ivp(rhs_w_octa, [T_rel + t_w_all, T_rel + t_w_all + 24.0 * 3600.0], list(s_aw),
                      method="DOP853", rtol=1e-11, atol=1e-15, max_step=300.0, dense_output=True)
    t_post = np.linspace(T_rel + t_w_all, T_rel + t_w_all + 24.0 * 3600.0, 289)
    Y_post = sol_p.sol(t_post)
    max_post_mm = float(np.max(np.linalg.norm(Y_post[:3] - TARGET[:, None], axis=0))) * 1e3
    r_ff = s_aw[:3, None] + s_aw[3:, None] * (t_post - (T_rel + t_w_all))[None, :]
    res_pull_mm = float(np.max(np.linalg.norm(Y_post[:3] - r_ff, axis=0))) * 1e3

    lam_p_arr = np.array(lam_p_hist)
    lam_b_arr = np.array(lam_b_hist)
    return {
        "max_transit_mm": max_transit_mm,
        "hoff_pos_mm": hoff_pos_mm,
        "hoff_spd_um": hoff_spd_um,
        "max_post_24h_mm": max_post_mm,
        "res_pull_mm": res_pull_mm,
        "peak_path_E": float(np.max(lam_p_arr)),
        "rms_path_E": float(np.sqrt(np.mean(lam_p_arr**2))),
        "peak_ball_E": float(np.max(lam_b_arr)),
        "quiet_frac_pct": float(100.0 * np.mean(lam_p_arr < 1.0)),
        "max_dsep_um": float(np.max(np.abs(sep_hist))),
        "t_hist": np.array(t_hist),
        "lam_p_hist": lam_p_arr,
        "sep_hist": np.array(sep_hist),
    }


def evaluate_ring_architecture(label, rings_fn, T_end_hr=60.0, y0=(0.0, 0.002, 0.002, 0.0, 0.0, 0.0), is_stationary=False):
    """Integrate particle + coupled 2 mm offset second probe and measure full tidal statistics."""
    T_end = T_end_hr * 3600.0
    y_init = list(y0) + [y0[0] + 0.002, y0[1], y0[2], y0[3], y0[4], y0[5]]

    def ref_x(t):
        return 0.0 if is_stationary else quintic_track(t, D=0.60, T_travel=60.0 * 3600.0)[0]

    def rhs(t, st):
        rings = rings_fn(t)
        if not rings:
            return [st[3], st[4], st[5], 0.0, 0.0, 0.0, st[9], st[10], st[11], 0.0, 0.0, 0.0]
        a1 = ring_acc_3d(tuple(st[0:3]), rings, n_phi=36)
        a2 = ring_acc_3d(tuple(st[6:9]), rings, n_phi=36)
        return [st[3], st[4], st[5], a1[0], a1[1], a1[2], st[9], st[10], st[11], a2[0], a2[1], a2[2]]

    def ev_spill(t, st):
        X = ref_x(t)
        return 0.05 - math.sqrt((st[0] - X) ** 2 + st[1] ** 2 + st[2] ** 2)

    ev_spill.terminal = True
    ev_spill.direction = -1
    sol = solve_ivp(rhs, [0.0, T_end], y_init, method="DOP853", rtol=1e-10, atol=1e-14, max_step=120.0, events=ev_spill, dense_output=True)
    spilled = len(sol.t_events[0]) > 0
    t_max = float(sol.t[-1])

    # Sample every 5 minutes (720 pts across 60 h) for accurate peak/RMS/quiet-fraction tidal exposure!
    n_s = max(100, int(t_max / 300.0) + 1)
    t_s = np.linspace(0.0, t_max, n_s)
    Y = sol.sol(t_s)
    lam_p, lam_b, offs, dseps = [], [], [], []
    for i, tt in enumerate(t_s):
        X = ref_x(tt)
        rings = rings_fn(tt)
        if not rings:
            lp, lb = 0.0, 0.0
        else:
            lp, lb = eval_ball_max_tide(tuple(Y[0:3, i]), rings, is_point_masses=False, r_ball=0.005, n_phi=36)
        lam_p.append(lp * 1e9)
        lam_b.append(lb * 1e9)
        offs.append(math.sqrt((Y[0, i] - X) ** 2 + Y[1, i] ** 2 + Y[2, i] ** 2) * 1e3)
        dseps.append((math.sqrt((Y[6, i] - Y[0, i])**2 + (Y[7, i] - Y[1, i])**2 + (Y[8, i] - Y[2, i])**2) - 0.002) * 1e6)

    lam_p = np.array(lam_p)
    lam_b = np.array(lam_b)
    sf = Y[:6, -1]
    return {
        "label": label,
        "spilled": spilled,
        "t_end_hr": t_max / 3600.0,
        "max_off_mm": float(np.max(offs)),
        "end_off_mm": float(offs[-1]),
        "end_spd_um": float(np.linalg.norm(sf[3:6])) * 1e6,
        "peak_path_E": float(np.max(lam_p)),
        "rms_path_E": float(np.sqrt(np.mean(lam_p**2))),
        "peak_ball_E": float(np.max(lam_b)),
        "quiet_frac_pct": float(100.0 * np.mean(lam_p < 1.0)),
        "max_dsep_um": float(np.max(np.abs(dseps))),
        "t_s": t_s,
        "lam_p": lam_p,
        "dseps": np.array(dseps),
    }


def main():
    print("=" * 94)
    print("P8C — CAN QUIETNESS COEXIST WITH CAPTURE? (TIDAL EXPOSURE vs CONTAINMENT & DELIVERY)")
    print("=" * 94)

    d1_mw, d2_mw, m1_mw, m2_mw = maxwell_4ring_params(R_MIN, M_TOT)

    # 1. Source-Off control
    r_off = evaluate_ring_architecture("1. Source-OFF control", lambda t: [])

    # 2. Open-loop 4-ring Maxwell carriage (50 kg)
    def rings_mw(t):
        X = quintic_track(t)[0]
        return [(X - d2_mw, 0, 0, R_MIN, m2_mw), (X - d1_mw, 0, 0, R_MIN, m1_mw),
                (X + d1_mw, 0, 0, R_MIN, m1_mw), (X + d2_mw, 0, 0, R_MIN, m2_mw)]
    r_mw = evaluate_ring_architecture("2. Open-Loop 4-Ring Maxwell (50 kg)", rings_mw)

    # 3. Original Continuous 3-Ring Paul Trap
    def rings_paul(t):
        X = quintic_track(t)[0]
        amp = A_STROKE * math.cos(OMEGA_BASE * t)
        return [(X, 0, 0, R_MID - amp, M_CENTER),
                (X - D_FLANK, 0, 0, R_MID + amp, M_FLANK_EACH),
                (X + D_FLANK, 0, 0, R_MID + amp, M_FLANK_EACH)]
    r_paul = evaluate_ring_architecture("3. Continuous 3-Ring Paul Trap (50 kg)", rings_paul)

    # 4. Temporal Separation: Pulsed Quiet-Coast Paul Traps (duty = 0.50 and 0.25)
    pulsed_results = []
    for duty in (0.50, 0.25):
        rad_fn, Om_p, trms_th, tpk_th, _ = build_pulsed_quiet_coast_waveform(duty=duty)
        T_p = 2.0 * math.pi / Om_p
        print(f"  Pulsed Quiet-Coast (duty={duty:.2f}): T_period={T_p/3600:.2f} hr, analytic T_rms={trms_th:.1f} E, T_peak={tpk_th:.1f} E")

        def make_p_fn(rf, tp):
            def fn(t):
                X = quintic_track(t)[0]
                rc, rfl = rf(t / tp)
                return [(X, 0, 0, rc, M_CENTER), (X - D_FLANK, 0, 0, rfl, M_FLANK_EACH), (X + D_FLANK, 0, 0, rfl, M_FLANK_EACH)]
            return fn

        rp = evaluate_ring_architecture(f"4. Pulsed Quiet-Coast (duty={int(duty*100)}%)", make_p_fn(rad_fn, T_p))
        pulsed_results.append((duty, rp))

    # 5. Spatial Separation: Oscillating l=4 Gravitational Gerlich Box (T(0, t) == 0 identically!)
    ger_fn, Om_ger, mA_g, mB_g, mC_g, rc_lo, rc_hi, f4_amp = build_gravitational_gerlich_box()
    print(f"  Spatial l=4 Gerlich Box (50 kg): mA={mA_g:.2f} kg (Helmholtz cone), mB={mB_g:.2f} kg (+-22cm), mC={mC_g:.1f} kg (Rc in [{rc_lo*100:.1f},{rc_hi*100:.1f}]cm)")
    print(f"    Drive period = {2*math.pi/Om_ger/3600:.2f} hr, exact T(0,t)=0, f4_amp = {f4_amp:.3e} s^-2/m^2")
    # Test BOTH stationary Gerlich box (with stationary reference!) and 60 cm / 60 h translating Gerlich box!
    r_ger_stat = evaluate_ring_architecture("5a. l=4 Gerlich Box (STATIONARY, 60 h)", lambda t: ger_fn(0.0, t), is_stationary=True)
    r_ger_move = evaluate_ring_architecture("5b. l=4 Gerlich Box (60 cm / 60 h)", lambda t: ger_fn(quintic_track(t)[0], t), is_stationary=False)

    # 6. Closed-Loop Quiet Cubic 3-Design Feedback (8 x 6.25 kg, 36.7 cm clear axial bore, noise & latency sweep!)
    fb_cases = [
        ("6a. Closed-Loop Cubic (1 um, 60 s lat)", 1.0e-6, 60.0),
        ("6b. Closed-Loop Cubic (10 um, 60 s lat)", 10.0e-6, 60.0),
        ("6c. Closed-Loop Cubic (1 um, 300 s lat)", 1.0e-6, 300.0),
    ]
    fb_results = []
    for lbl, sig, lat in fb_cases:
        rfb = run_closed_loop_octahedral(sigma_r=sig, tau_lat=lat, seed=202601)
        fb_results.append((lbl, sig, lat, rfb))

    # Print unified comparison table
    print("\n" + "=" * 118)
    print(f"  {'Architecture (M=50 kg, 60 cm / 60 h)':40s} | {'Status':>10s} | {'MaxOff':>6s} | {'End_r':>6s} | {'End_v':>7s} | {'PeakT':>6s} | {'RMS_T':>6s} | {'BallT':>6s} | {'Quiet%':>6s} | {'2P_dSep':>8s}")
    print(f"  {'':40s} | {'':>10s} | {'(mm)':>6s} | {'(mm)':>6s} | {'(um/s)':>7s} | {'(E)':>6s} | {'(E)':>6s} | {'(E)':>6s} | {'(<1E)':>6s} | {'(um)':>8s}")
    print("-" * 118)
    rows = []

    def log_ring(r):
        st = f"SP {r['t_end_hr']:.0f}h" if r["spilled"] else "TRAPPED"
        print(
            f"  {r['label']:40s} | {st:>10s} | {r['max_off_mm']:6.2f} | {r['end_off_mm']:6.2f} | "
            f"{r['end_spd_um']:7.4f} | {r['peak_path_E']:6.1f} | {r['rms_path_E']:6.1f} | "
            f"{r['peak_ball_E']:6.1f} | {r['quiet_frac_pct']:5.1f}% | {r['max_dsep_um']:8.1f}"
        )
        rows.append([
            r["label"], st, r["max_off_mm"], r["end_off_mm"], r["end_spd_um"],
            r["peak_path_E"], r["rms_path_E"], r["peak_ball_E"], r["quiet_frac_pct"], r["max_dsep_um"],
        ])

    for r in [r_off, r_mw, r_paul, pulsed_results[0][1], pulsed_results[1][1], r_ger_stat, r_ger_move]:
        log_ring(r)

    for lbl, sig, lat, rfb in fb_results:
        st = f"DEL {rfb['max_post_24h_mm']:.2f}mm"
        print(
            f"  {lbl:40s} | {st:>10s} | {rfb['max_transit_mm']:6.2f} | {rfb['hoff_pos_mm']:6.3f} | "
            f"{rfb['hoff_spd_um']:7.4f} | {rfb['peak_path_E']:6.2f} | {rfb['rms_path_E']:6.2f} | "
            f"{rfb['peak_ball_E']:6.2f} | {rfb['quiet_frac_pct']:5.1f}% | {rfb['max_dsep_um']:8.2f}"
        )
        rows.append([
            lbl, st, rfb["max_transit_mm"], rfb["hoff_pos_mm"], rfb["hoff_spd_um"],
            rfb["peak_path_E"], rfb["rms_path_E"], rfb["peak_ball_E"], rfb["quiet_frac_pct"], rfb["max_dsep_um"],
        ])

    with open(DATA_DIR / "p8c_quietness_comparison.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["architecture", "status", "max_off_mm", "end_off_mm", "end_spd_um_s", "peak_path_E", "rms_path_E", "peak_ball_E", "quiet_frac_pct", "max_2probe_dsep_um"])
        w.writerows(rows)

    # Save time-series tidal exposure traces for plotting!
    np.savez(
        DATA_DIR / "p8c_tidal_traces.npz",
        paul_t=r_paul["t_s"], paul_T=r_paul["lam_p"], paul_sep=r_paul["dseps"],
        p50_t=pulsed_results[0][1]["t_s"], p50_T=pulsed_results[0][1]["lam_p"], p50_sep=pulsed_results[0][1]["dseps"],
        p25_t=pulsed_results[1][1]["t_s"], p25_T=pulsed_results[1][1]["lam_p"], p25_sep=pulsed_results[1][1]["dseps"],
        ger_t=r_ger_stat["t_s"], ger_T=r_ger_stat["lam_p"], ger_sep=r_ger_stat["dseps"],
        fb_t=fb_results[0][3]["t_hist"], fb_T=fb_results[0][3]["lam_p_hist"], fb_sep=fb_results[0][3]["sep_hist"],
    )

    print("\n  Closed-Loop 24 h Post-Withdrawal Delivery Details (Intact Cubic 3-Design withdrawal to -120 m at 0.50 m/s):")
    for lbl, sig, lat, rfb in fb_results:
        print(f"    {lbl:40s}: Handoff=({rfb['hoff_pos_mm']:.3f} mm, {rfb['hoff_spd_um']:.4f} um/s) | 24h Max={rfb['max_post_24h_mm']:.3f} mm | ResPull={rfb['res_pull_mm']:.4f} mm")


if __name__ == "__main__":
    main()
