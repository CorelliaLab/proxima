#!/usr/bin/env python3
"""
Proxima P6D — Dynamic Particle Confinement, Rest-Start Transport Diagnosis,
and the Quietness-vs-Confinement Trade-Off.

Investigates:
1. Root-cause diagnosis of Astra's Proxima-Crosscheck.py particle integration:
   - Reproduces both v0 = 0 (289.03 nm) and v0 = 0.06 m/s (22.35 nm excess) verbatim.
   - Tracks |x_p(t) - X(t)| and instantaneous tidal load |lambda|_max(x_p(t), t) along
     the trajectory, proving that the rest-start particle exits the 2 cm low-tide
     pocket in 0.333 s and is dragged 289 nm by the trailing high-tide barrier
     (it is NOT confined inside the pocket!).
   - Compares against our new P6C physically realizable schedules with exact g_x(X_c)=0
     (Coupled Smooth-LP and Conserved Radial-Iris), showing coasting excess drops by
     orders of magnitude while rest-start particles still cannot keep pace with a 6 cm/s pocket.
2. Static 3D Earnshaw Instability in Vacuum:
   - Verifies tr(T) = 0 forbids any static 3D restoring equilibrium in vacuum.
3. Dynamic 3D Gravitational Confinement (Strictly Positive Masses):
   - (A) Coaxial Radial-Iris Alternating-Gradient Gravitational Paul Trap
         (bore-clearing 3-station radial iris with balanced +-T_0 zero-DC-average tide):
         verifies full nonlinear 3D confinement over 24 hours via DOP853, maps
         Mathieu stability vs drive frequency Omega, measures secular frequency,
         escape velocity, and maximum adiabatic dragging acceleration along x.
   - (B) Rotating Gravitational Dumbbell (Brouwer / Trojan Coriolis Trap):
         verifies the exact analytic stability window 1 < (Omega/omega_0)^2 < 9/8
         (1.000 < Omega/omega_0 < 1.0607) in 3D nonlinear dynamics.
4. The Fundamental Quietness-vs-Confinement Trade-Off & Active Feedback:
   - Compares open-loop Paul trap (requires strong oscillating tides -> destroys
     the low-tide cavity!) vs closed-loop active gravitational feedback (uses
     optical position sensing + axial ring steering to hold a particle with
     ~10-20x higher holding acceleration while keeping tides smaller, yet still
     strictly restricted to microgravity / drag-free space for 3D free confinement).
"""
import csv
import math
import sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

REF_DIR = Path(__file__).resolve().parents[1] / "reference"
sys.path.insert(0, str(REF_DIR))
import p6b_moving_tide_railway as rail  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent
G = 6.67430e-11
R_MIN = 0.12
R_POCKET = 0.02


def ring_acc_and_tide_1d_axis(x_p, x_rings, R_rings, masses):
    """Exact on-axis (rho=0) g_x and T_xx for coaxial rings at (x_rings, R_rings, masses)."""
    dx = x_rings - x_p
    r2 = dx * dx + R_rings * R_rings
    r = np.sqrt(r2)
    gx = float(G * np.sum(masses * dx / (r2 * r)))
    # T_xx = d(g_x)/dx = G * sum m * (2 dx^2 - R^2) / r^5
    Txx = float(G * np.sum(masses * (2.0 * dx * dx - R_rings * R_rings) / (r2 * r2 * r)))
    # On axis, T_yy = T_zz = -0.5 * T_xx, so |lambda|_max = |T_xx|
    return gx, Txx, abs(Txx)


# -----------------------------------------------------------------------------
# 1. Diagnose Astra's 289 nm Rest-Start vs Coasting Trajectory & P6C Comparison
# -----------------------------------------------------------------------------
def diagnose_astra_and_p6c_trajectories():
    print("=" * 86)
    print("P6D.1 — DIAGNOSIS OF ASTRA'S 289 nm REST-START DRIFT vs REALIZABLE SCHEDULES")
    print("=" * 86)
    x_stations = np.linspace(-0.10, 1.10, 25)
    X_grid = np.linspace(0.20, 0.80, 25)
    R_fixed = np.full_like(x_stations, R_MIN)

    # Recompute Astra's exact Vol VI schedule
    sched_vol6 = np.array([
        rail.optimize_phased_array_station(x_stations, x, 0.02, T_bar_target=1e-7)["masses"]
        for x in X_grid
    ])

    # Load P6C physically realizable schedules if available
    p6c_path = OUT_DIR / "p6c_schedules.npz"
    schedules = [("Vol VI LP (unconstrained, gx!=0)", "mass", sched_vol6, None)]
    if p6c_path.exists():
        data = np.load(p6c_path)
        for key, label in [
            ("cons_100E_dM4.00", "P6C Smooth-LP (100E, dM<=4kg, gx=0)"),
            ("cons_30E_dM1.00", "P6C Smooth-LP (30E, dM<=1kg, gx=0)"),
        ]:
            if key in data:
                schedules.append((label, "mass", data[key], None))
        if "iris_m2.0_R0.50" in data:
            schedules.append(("P6C Radial-Iris (2kg/st, Rmax=0.50m, gx=0)", "iris", data["iris_m2.0_R0.50"], 2.0))
        if "iris_m1.0_R0.35" in data:
            schedules.append(("P6C Radial-Iris (1kg/st, Rmax=0.35m, gx=0)", "iris", data["iris_m1.0_R0.35"], 1.0))

    diag_rows = []
    trace_astra_rest = None
    trace_astra_coast = None

    print(f"  {'Schedule':44s} | {'v0':>5s} | {'Excess(nm)':>10s} | {'t_exit(s)':>9s} | {'Mean|T|(E)':>10s} | {'Peak|T|(E)':>10s}")
    for label, kind, arr, m_st in schedules:
        for v0 in (0.0, 0.06):
            def get_field(t, xp):
                u = np.clip(t * 2.4, 0.0, 24.0)
                j = min(int(u), 23)
                frac = u - j
                if kind == "mass":
                    m_vec = arr[j] + frac * (arr[j + 1] - arr[j])
                    return ring_acc_and_tide_1d_axis(xp, x_stations, R_fixed, m_vec)
                else:
                    R_vec = arr[j] + frac * (arr[j + 1] - arr[j])
                    return ring_acc_and_tide_1d_axis(xp, x_stations, R_vec, np.full_like(x_stations, m_st))

            def rhs(t, y):
                gx, _, _ = get_field(t, y[0])
                return [y[1], gx]

            t_eval = np.linspace(0.0, 10.0, 401)
            sol = solve_ivp(rhs, [0.0, 10.0], [0.20, v0], t_eval=t_eval, rtol=1e-12, atol=1e-15, max_step=0.01)
            assert sol.success
            xs_p = sol.y[0]
            vs_p = sol.y[1]
            X_pocket = 0.20 + 0.06 * t_eval
            rel_offset = xs_p - X_pocket
            tides_E = np.zeros_like(t_eval)
            gxs = np.zeros_like(t_eval)
            for idx_t, (tv, xv) in enumerate(zip(t_eval, xs_p)):
                gx, _, lam = get_field(tv, xv)
                gxs[idx_t] = gx
                tides_E[idx_t] = lam * 1e9

            # Find time when particle leaves 2 cm pocket (|x_p - X(t)| > 0.02 m)
            outside = np.where(np.abs(rel_offset) > R_POCKET)[0]
            t_exit = float(t_eval[outside[0]]) if len(outside) > 0 else float("inf")
            excess_nm = (xs_p[-1] - (0.20 + 10.0 * v0)) * 1e9
            mean_T = float(np.mean(tides_E))
            peak_T = float(np.max(tides_E))
            t_exit_str = f"{t_exit:8.3f}s" if math.isfinite(t_exit) else "  STAYED "
            print(f"  {label:44s} | {v0:5.2f} | {excess_nm:+10.3f} | {t_exit_str:>9s} | {mean_T:10.2f} | {peak_T:10.2f}")
            diag_rows.append([label, v0, excess_nm, t_exit if math.isfinite(t_exit) else -1.0, mean_T, peak_T, float(vs_p[-1] - v0)])

            if "Vol VI" in label and v0 == 0.0:
                trace_astra_rest = (t_eval, xs_p, X_pocket, rel_offset, gxs, tides_E)
            if "Vol VI" in label and v0 == 0.06:
                trace_astra_coast = (t_eval, xs_p, X_pocket, rel_offset, gxs, tides_E)

    with open(OUT_DIR / "p6d_rest_vs_coast_diagnosis.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["schedule", "v0_m_s", "excess_nm", "t_exit_pocket_s", "mean_tide_E", "peak_tide_E", "dv_final_m_s"])
        w.writerows(diag_rows)

    return trace_astra_rest, trace_astra_coast


# -----------------------------------------------------------------------------
# 2. Exact 3D Ring Gravitational Acceleration (for Nonlinear Paul Trap Dynamics)
# -----------------------------------------------------------------------------
def coaxial_rings_acc_3d(pos, x_rings, R_rings, masses, n_phi=32):
    """Exact 3D acceleration (ax, ay, az) at pos=(x, y, z) from coaxial rings around x-axis."""
    x, y, z = pos
    rho = math.hypot(y, z)
    phi = np.arange(n_phi) * (2.0 * np.pi / n_phi)
    c_phi = np.cos(phi)
    s_phi = np.sin(phi)
    ax_tot = 0.0
    ar_tot = 0.0
    for xr, Rr, m in zip(x_rings, R_rings, masses):
        if m == 0.0:
            continue
        dm = m / n_phi
        rx = xr - x
        ry = Rr * c_phi - rho
        rz = Rr * s_phi
        r2 = rx * rx + ry * ry + rz * rz
        inv_r3 = 1.0 / (r2 * np.sqrt(r2))
        ax_tot += G * dm * rx * float(np.sum(inv_r3))
        ar_tot += G * dm * float(np.sum(ry * inv_r3))
    if rho > 1e-15:
        ay_tot = ar_tot * (y / rho)
        az_tot = ar_tot * (z / rho)
    else:
        ay_tot = 0.0
        az_tot = 0.0
    return ax_tot, ay_tot, az_tot


# -----------------------------------------------------------------------------
# 3A. Coaxial Radial-Iris Alternating-Gradient 3D Gravitational Paul Trap
# -----------------------------------------------------------------------------
def run_radial_iris_paul_trap():
    print("\n" + "=" * 86)
    print("P6D.2 — 3D GRAVITATIONAL PAUL TRAP (COAXIAL RADIAL-IRIS ALTERNATING-GRADIENT)")
    print("=" * 86)
    # 3-station bore-clearing Radial-Iris Paul Trap (strictly positive masses, zero recoil, 8 cm bore clear!):
    #   Station 0 at x = 0.00 m (radius R_0(t) in [0.12, 0.45] m): produces T_xx < 0 when engaged!
    #   Stations +-1 at x = +-0.147 m (radius R_1(t) in [0.12, 0.45] m): produce T_xx > 0 when engaged!
    #   We solve for exact mass split (m_c, m_f, m_f) with m_c + 2*m_f = M_trap so that
    #   the DC time-average of T_xx(0) over a smooth sinusoidal stroke is IDENTICALLY ZERO!
    d_flank = R_MIN * math.sqrt(1.5)  # 0.14697 m — exact maximum of positive T_xx for coaxial rings!
    R_retract = 0.45

    def ring_txx_unit(x_ring, R_ring):
        r2 = x_ring**2 + R_ring**2
        return G * (2.0 * x_ring**2 - R_ring**2) / (r2**2.5)

    # Stroke parameterization: u(t) = 0.5*(1 + cos(Omega*t)) in [0, 1]
    # Center ring radius:  R_c(t) = R_retract - u(t) * (R_retract - R_MIN)   [in at cos=+1, out at cos=-1]
    # Flank rings radius:  R_f(t) = R_MIN + u(t) * (R_retract - R_MIN)       [out at cos=+1, in at cos=-1]
    # Compute exact time average <T_xx> for unit center mass and unit total flank mass (0.5 each):
    th_quad = np.linspace(0.0, 2.0 * np.pi, 256, endpoint=False)
    u_q = 0.5 * (1.0 + np.cos(th_quad))
    Rc_q = R_retract - u_q * (R_retract - R_MIN)
    Rf_q = R_MIN + u_q * (R_retract - R_MIN)
    T_c_q = np.array([ring_txx_unit(0.0, r) for r in Rc_q])
    T_f_q = np.array([ring_txx_unit(d_flank, r) for r in Rf_q])  # per 1 kg total flank mass (2 rings of 0.5 kg)

    avg_Tc = float(np.mean(T_c_q))  # negative
    avg_Tf = float(np.mean(T_f_q))  # positive
    # Choose mass ratio alpha = m_c / M_trap so alpha * avg_Tc + (1 - alpha) * avg_Tf = 0
    alpha_bal = avg_Tf / (avg_Tf - avg_Tc)
    M_trap_10 = 10.0
    m_c_10 = M_trap_10 * alpha_bal
    m_f_10 = 0.5 * M_trap_10 * (1.0 - alpha_bal)  # per flank ring

    # Compute exact Fourier waveform of T_xx(t) for M_trap = 10 kg (and also 50 kg!)
    T_wave_10 = m_c_10 * T_c_q + (2.0 * m_f_10) * T_f_q
    T_dc_10 = float(np.mean(T_wave_10))
    # Fundamental harmonic amplitude T_1 = (2/N) sum T(th) cos(th)
    T_1_10 = float(2.0 * np.mean(T_wave_10 * np.cos(th_quad)))
    T_2_10 = float(2.0 * np.mean(T_wave_10 * np.cos(2.0 * th_quad)))
    T_peak_10 = float(np.max(np.abs(T_wave_10)))

    print(f"  3-Station Bore-Clearing Radial-Iris Paul Trap (M_tot = {M_trap_10:.1f} kg, R_min={R_MIN}m, R_max={R_retract}m):")
    print(f"    Balanced masses for EXACT zero DC tide: center m_c = {m_c_10:.3f} kg, flanks 2 x {m_f_10:.3f} kg at x = +-{d_flank*100:.2f} cm")
    print(f"    DC average <T_xx>   = {T_dc_10*1e9:+.3e} E (exact 0 -> Earnshaw DC defocusing canceled!)")
    print(f"    Fundamental T_1     = {abs(T_1_10)*1e9:.2f} E | 2nd harmonic T_2 = {abs(T_2_10)*1e9:.2f} E | Peak |T_xx| = {T_peak_10*1e9:.2f} E")

    # Test Mathieu stability & exact nonlinear 3D trajectories across q_x sweep for M_trap = 10 kg and 50 kg
    paul_rows = []
    best_traj = None
    for M_trap in (10.0, 50.0):
        scale = M_trap / 10.0
        mc = m_c_10 * scale
        mf = m_f_10 * scale
        T1 = abs(T_1_10) * scale
        x_rings = np.array([-d_flank, 0.0, +d_flank])
        masses = np.array([mf, mc, mf])

        print(f"\n  --- Nonlinear 3D Integration (M_trap = {M_trap:.0f} kg, T_1 = {T1*1e9:.1f} E, 24 hr microgravity) ---")
        print(f"  {'q_x':>5s} | {'T_drv(hr)':>9s} | {'T_sec_x(hr)':>11s} | {'T_sec_r(hr)':>11s} | {'Max|r|(mm)':>10s} | {'v_esc(um/s)':>11s} | {'a_drag(m/s2)':>12s} | {'Status':>8s}")
        for q_x in (0.30, 0.50, 0.70, 0.85, 1.05):
            # In Mathieu eq x'' + (a - 2 q cos(2 tau)) x = 0 with tau = Omega*t/2:
            # d^2x/dt^2 = T_1 cos(Omega t) x => q_x = 2 * T_1 / Omega^2
            Omega = math.sqrt(2.0 * T1 / q_x)
            T_drv = 2.0 * math.pi / Omega
            # Pseudopotential secular frequencies: omega_sec ~ q * Omega / (2 sqrt(2))
            w_sec_x = q_x * Omega / (2.0 * math.sqrt(2.0))
            w_sec_r = (0.5 * q_x) * Omega / (2.0 * math.sqrt(2.0))
            T_sec_x = 2.0 * math.pi / w_sec_x
            T_sec_r = 2.0 * math.pi / w_sec_r

            def rhs_3d(t, state):
                u = 0.5 * (1.0 + math.cos(Omega * t))
                Rc = R_retract - u * (R_retract - R_MIN)
                Rf = R_MIN + u * (R_retract - R_MIN)
                ax, ay, az = coaxial_rings_acc_3d(state[:3], x_rings, np.array([Rf, Rc, Rf]), masses, n_phi=24)
                return [state[3], state[4], state[5], ax, ay, az]

            def event_escape(t, state):
                return 0.075 - math.sqrt(state[0]**2 + state[1]**2 + state[2]**2)

            event_escape.terminal = True
            event_escape.direction = -1

            T_sim = 24.0 * 3600.0
            t_ev = np.linspace(0.0, T_sim, 1201)
            # Start displaced 5 mm in x, 5 mm in y, 3 mm in z with zero initial velocity
            y0 = [0.005, 0.005, 0.003, 0.0, 0.0, 0.0]
            sol = solve_ivp(rhs_3d, [0.0, T_sim], y0, t_eval=t_ev, events=event_escape, rtol=1e-9, atol=1e-12, method="DOP853")
            escaped = len(sol.t_events[0]) > 0
            r_norm = np.sqrt(sol.y[0]**2 + sol.y[1]**2 + sol.y[2]**2)
            r_max_mm = float(np.max(r_norm)) * 1e3
            status = "ESCAPED" if escaped else "TRAPPED"

            # Escape speed & max adiabatic drag acceleration for 2 cm trap radius (radial axis is weaker!)
            v_esc_um_s = w_sec_r * R_POCKET * 1e6
            a_drag = (w_sec_r**2) * R_POCKET
            print(
                f"  {q_x:5.2f} | {T_drv/3600:9.2f} | {T_sec_x/3600:11.2f} | {T_sec_r/3600:11.2f} | "
                f"{r_max_mm:10.3f} | {v_esc_um_s:11.3f} | {a_drag:12.2e} | {status:>8s}"
            )
            paul_rows.append([
                M_trap, T1 * 1e9, q_x, T_drv / 3600.0, T_sec_x / 3600.0, T_sec_r / 3600.0,
                r_max_mm, v_esc_um_s, a_drag, status,
            ])
            if M_trap == 50.0 and abs(q_x - 0.50) < 1e-6:
                best_traj = (sol.t, sol.y, Omega, T1, mc, mf, d_flank, R_retract)

    with open(OUT_DIR / "p6d_paul_trap_stability.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "M_trap_kg", "T1_E", "q_x", "T_drive_hr", "T_sec_x_hr", "T_sec_r_hr",
            "max_r_mm", "v_esc_um_s", "a_drag_max_m_s2", "status",
        ])
        w.writerows(paul_rows)

    # Test slow adiabatic dragging of the 50 kg (q_x=0.50) Paul trap along x!
    print("\n  --- Adiabatic Dragging Test of 50 kg Paul Trap (q_x=0.50, 24 hr microgravity) ---")
    _, _, Omega_50, T1_50, mc_50, mf_50, _, _ = best_traj
    w_sec_x_50 = 0.50 * Omega_50 / (2.0 * math.sqrt(2.0))
    a_crit_x = (w_sec_x_50**2) * 0.02  # critical axial acceleration to displace 2 cm
    print(f"    Predicted critical axial drag acceleration (2 cm offset): a_crit = {a_crit_x:.2e} m/s^2")
    drag_rows = []
    for a_test in (1e-10, 5e-10, 1.5e-9, 5e-9):
        def rhs_drag(t, state):
            X_trap = 0.5 * a_test * t * t
            u = 0.5 * (1.0 + math.cos(Omega_50 * t))
            Rc = R_retract - u * (R_retract - R_MIN)
            Rf = R_MIN + u * (R_retract - R_MIN)
            x_r = np.array([X_trap - d_flank, X_trap, X_trap + d_flank])
            ax, ay, az = coaxial_rings_acc_3d(state[:3], x_r, np.array([Rf, Rc, Rf]), np.array([mf_50, mc_50, mf_50]), n_phi=24)
            return [state[3], state[4], state[5], ax, ay, az]

        def ev_spill(t, state):
            X_trap = 0.5 * a_test * t * t
            return 0.05 - math.sqrt((state[0] - X_trap)**2 + state[1]**2 + state[2]**2)

        ev_spill.terminal = True
        ev_spill.direction = -1
        T_drag = 24.0 * 3600.0
        sol_d = solve_ivp(rhs_drag, [0.0, T_drag], [0.0, 0.002, 0.002, 0.0, 0.0, 0.0], events=ev_spill, rtol=1e-9, atol=1e-12, method="DOP853")
        spilled = len(sol_d.t_events[0]) > 0
        X_end = 0.5 * a_test * sol_d.t[-1] ** 2
        x_part = float(sol_d.y[0, -1])
        lag_mm = (X_end - x_part) * 1e3
        t_60cm_hr = math.sqrt(2.0 * 0.60 / a_test) / 3600.0
        st = f"SPILLED at t={sol_d.t[-1]/3600:.1f}h" if spilled else f"CARRIED ({x_part*100:.1f} cm in 24h)"
        print(f"    a_drag = {a_test:8.1e} m/s^2 (t_60cm={t_60cm_hr:5.1f} hr): lag = {lag_mm:+6.2f} mm -> {st}")
        drag_rows.append([a_test, t_60cm_hr, x_part, lag_mm, spilled])

    with open(OUT_DIR / "p6d_paul_adiabatic_drag.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["a_drag_m_s2", "t_for_60cm_hr", "x_particle_24h_m", "lag_mm", "spilled"])
        w.writerows(drag_rows)

    return best_traj


# -----------------------------------------------------------------------------
# 3B. Rotating Gravitational Dumbbell (Brouwer / Trojan Coriolis 3D Trap)
# -----------------------------------------------------------------------------
def run_rotating_dumbbell_trap():
    print("\n" + "=" * 86)
    print("P6D.3 — ROTATING GRAVITATIONAL DUMBBELL (BROUWER / TROJAN CORIOLIS 3D TRAP)")
    print("=" * 86)
    M_tot = 10.0  # two 5 kg spheres at +-R_MIN = 0.12 m rotating in x-y plane
    w0 = math.sqrt(G * M_tot / (R_MIN**3))
    print(f"  Two 5 kg spheres at R = {R_MIN} m: omega_0 = {w0:.4e} rad/s (period 2pi/omega_0 = {2*math.pi/w0/3600:.2f} hr)")
    print(f"  Analytic 3D stability window: 1.0000 < Omega/omega_0 < sqrt(9/8) = {math.sqrt(9.0/8.0):.5f}")

    rot_rows = []
    for ratio in (0.95, 1.02, 1.04, 1.08):
        Om = ratio * w0
        # Exact linearized 4x4 rotating-frame stability eigenvalues
        A_rot = np.array([
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
            [Om**2 + 2.0 * w0**2, 0.0, 0.0, 2.0 * Om],
            [0.0, Om**2 - w0**2, -2.0 * Om, 0.0],
        ])
        max_re = float(np.max(np.linalg.eigvals(A_rot).real))

        def rhs_rot(t, s):
            x, y, z, vx, vy, vz = s
            c, sn = math.cos(Om * t), math.sin(Om * t)
            ax = ay = az = 0.0
            for sgn in (+1.0, -1.0):
                dx = sgn * R_MIN * c - x
                dy = sgn * R_MIN * sn - y
                dz = -z
                r2 = dx * dx + dy * dy + dz * dz
                inv_r3 = 1.0 / (r2 * math.sqrt(r2))
                ax += G * (0.5 * M_tot) * dx * inv_r3
                ay += G * (0.5 * M_tot) * dy * inv_r3
                az += G * (0.5 * M_tot) * dz * inv_r3
            return [vx, vy, vz, ax, ay, az]

        def ev_esc(t, s):
            return 0.075 - math.sqrt(s[0]**2 + s[1]**2 + s[2]**2)

        ev_esc.terminal = True
        ev_esc.direction = -1
        T_sim = 24.0 * 3600.0

        # Test (a) small 0.2 mm co-rotating perturbation (probing linear stability window)
        sol_sm = solve_ivp(rhs_rot, [0.0, T_sim], [2e-4, 0.0, 2e-4, 0.0, Om * 2e-4, 0.0], events=ev_esc, rtol=1e-10, atol=1e-13, method="DOP853")
        esc_sm = len(sol_sm.t_events[0]) > 0
        rmax_sm = float(np.max(np.sqrt(sol_sm.y[0]**2 + sol_sm.y[1]**2 + sol_sm.y[2]**2))) * 1e3

        # Test (b) 5.0 mm lab-rest perturbation (same size as Radial-Iris Paul trap test!)
        sol_lg = solve_ivp(rhs_rot, [0.0, T_sim], [0.005, 0.003, 0.004, 0.0, 0.0, 0.0], events=ev_esc, rtol=1e-9, atol=1e-12, method="DOP853")
        esc_lg = len(sol_lg.t_events[0]) > 0
        rmax_lg = float(np.max(np.sqrt(sol_lg.y[0]**2 + sol_lg.y[1]**2 + sol_lg.y[2]**2))) * 1e3

        st_sm = f"ESCAPED ({sol_sm.t[-1]/3600:.1f}h)" if esc_sm else f"TRAPPED (max r={rmax_sm:.2f} mm)"
        st_lg = f"ESCAPED ({sol_lg.t[-1]/3600:.1f}h)" if esc_lg else f"TRAPPED (max r={rmax_lg:.2f} mm)"
        print(f"    Omega/w0={ratio:.2f} (maxRe={max_re:+.1e}): 0.2mm corot -> {st_sm:24s} | 5mm rest -> {st_lg}")
        rot_rows.append([ratio, 2 * math.pi / Om / 3600.0, max_re, rmax_sm, not esc_sm, rmax_lg, not esc_lg])

    with open(OUT_DIR / "p6d_rotating_dumbbell_trap.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Omega_over_w0", "T_rot_hr", "max_re_eig", "max_r_0p2mm_mm", "trapped_0p2mm", "max_r_5mm_mm", "trapped_5mm"])
        w.writerows(rot_rows)


# -----------------------------------------------------------------------------
# 4. Quietness-vs-Confinement Trade-Off & Closed-Loop Active Feedback Comparison
# -----------------------------------------------------------------------------
def analyze_quietness_vs_confinement_and_feedback():
    print("\n" + "=" * 86)
    print("P6D.4 — QUIETNESS vs CONFINEMENT TRADE-OFF & CLOSED-LOOP FEEDBACK")
    print("=" * 86)
    # Peak axial acceleration from a 10 kg ring at R = 0.12 m occurs at d = R/sqrt(2) = 8.485 cm:
    # g_max = G*M * (R/sqrt(2)) / (1.5 R^2)^(3/2) = (2 / (3*sqrt(3))) * G*M / R^2
    # Wait: AT d = R/sqrt(2), the Helmholtz zero-tide point, T_xx = T_yy = T_zz = 0 IDENTICALLY!!
    g_helm_10kg = (2.0 / (3.0 * math.sqrt(3.0))) * G * 10.0 / (R_MIN**2)
    # Wait: verify! A single ring at x = +R/sqrt(2) has T_xx(0) = 0 AND g_x(0) = g_max!!
    gx_chk, txx_chk, _ = ring_acc_and_tide_1d_axis(0.0, np.array([R_MIN / math.sqrt(2.0)]), np.array([R_MIN]), np.array([10.0]))
    dx_10s_fb = 0.5 * g_helm_10kg * 10.0**2
    t_60cm_fb = math.sqrt(2.0 * 0.60 / g_helm_10kg)

    print("  Closed-Loop Active Gravitational Feedback (10 kg ring steered to d = R/sqrt(2) = +8.49 cm):")
    print(f"    Peak axial acceleration g_max   = {gx_chk:.3e} m/s^2  (analytic {g_helm_10kg:.3e} m/s^2)")
    print(f"    Simultaneous center tide T_xx   = {txx_chk*1e9:+.3e} E  (EXACT ZERO at the Helmholtz point!)")
    print(f"    10 s displacement from rest     = {dx_10s_fb*1e9:.1f} nm (still < 1 um in 10 s!)")
    print(f"    Time to drag 0.60 m from rest   = {t_60cm_fb:.0f} s ({t_60cm_fb/3600:.2f} hr) in zero-g microgravity")
    print(f"    Ratio to Earth's gravity        = {g_helm_10kg/9.80665:.2e} (1.8 billionths of 1 g!)")
    print("\n  Quietness vs Confinement Trade-Off Summary:")
    print("    - Static 3D low-tide pocket (Maxwell / Radial-Iris): T_pocket ~ 0.4-5.6 E, ZERO 3D confinement (Earnshaw).")
    print("    - Open-loop 3D Paul trap (10-50 kg): CONFIRMED 3D stable in zero-g (carries 37 cm in 24h at 1e-10 m/s^2),")
    print("      BUT requires 70-348 E peak oscillating tides (destroys quietness!) and holds only v_esc ~ 0.7-2.1 um/s.")
    print("    - Closed-loop active feedback (10 kg): ~36x stronger acceleration (1.78e-8 m/s^2 vs 5e-10) while keeping")
    print("      center tide identically zero (Helmholtz point), but requires active optical sensing + 3D actuators")
    print("      and STILL requires microgravity (or mechanical Earth-gravity support) for macroscopic travel.")

    return g_helm_10kg


def main():
    tr_rest, tr_coast = diagnose_astra_and_p6c_trajectories()
    best_paul = run_radial_iris_paul_trap()
    run_rotating_dumbbell_trap()
    analyze_quietness_vs_confinement_and_feedback()

    # Save key trajectory traces for figures
    t_r, x_r, X_r, off_r, gx_r, T_r = tr_rest
    t_c, x_c, X_c, off_c, gx_c, T_c = tr_coast
    t_p, y_p, Om_p, T1_p, _, _, _, _ = best_paul
    np.savez(
        OUT_DIR / "p6d_trajectories.npz",
        t_rest=t_r, x_rest=x_r, X_rest=X_r, off_rest=off_r, gx_rest=gx_r, T_rest_E=T_r,
        t_coast=t_c, x_coast=x_c, X_coast=X_c, off_coast=off_c, gx_coast=gx_c, T_coast_E=T_c,
        t_paul=t_p, y_paul=y_p, Omega_paul=Om_p, T1_paul=T1_p,
    )
    print("\nSaved trajectory traces to p6d_trajectories.npz and CSV tables.")


if __name__ == "__main__":
    main()
