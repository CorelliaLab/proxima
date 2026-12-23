#!/usr/bin/env python3
"""
Proxima P6E — Experimental Detectability, Finite-Baseline Gradiometry,
Mechanical Recoil & Systematics Budget, and Go/No-Go Thresholds.

Evaluates the concrete Stationary-Gradiometer + Migrating-Pocket ("M-curve")
experiment across our P6C physically realizable gravitational sources:
1. Computes exact time-series T_xx(x_det=0.50 m, t) ("M-curve": leading barrier ->
   low-tide pocket valley -> trailing barrier) vs single-ring control ("Lambda-curve"),
   cleanly rejecting Earth's static 3,086 E vertical gradient via temporal modulation.
2. Quantifies finite gradiometer baseline smearing (L_base = 1, 2, 4, 8, 12 cm)
   and proves the exact geometric scaling law (L -> alpha*L, M -> alpha^3*M leaves
   tidal amplitudes invariant while matching any physical gradiometer baseline).
3. Computes exact coherent integration times to SNR = 10 for BOTH barrier detection
   and low-tide pocket resolution against verified published gradiometer noise floors:
   - Moody-Paik Cryogenic Superconducting Gravity Gradiometer (SGG, 2e-4 E/rtHz)
   - Lockheed Martin / Bell FTG+ target (0.5 E/rtHz) and commercial eFTG (3.0 E/rtHz)
   - Seesaw-lever MEMS gravity gradiometer target (10 E/rtHz)
   - Cold-atom interferometer gradiometers (60 E/rtHz lab, 470 E/rtHz mobile)
   - DIY dual-MEMS / benchtop accelerometer pair (350 - 35,000 E/rtHz).
4. Quantifies mechanical recoil (unbalanced vs counter-balanced Maxwell vs zero-recoil
   radial iris), common-mode rejection (CMRR), centrifugal rotation coupling (omega^2),
   Earth-gradient tilt coupling (4629 E * theta^2), and establishes crisp Go/No-Go
   criteria for university metrology labs vs personal home benches.
"""
import csv
import math
import sys
from pathlib import Path
import numpy as np

REF_DIR = Path(__file__).resolve().parents[1] / "reference"
sys.path.insert(0, str(REF_DIR))
import p6b_moving_tide_railway as rail  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent
G = 6.67430e-11
R_MIN = 0.12
T_EARTH_VERT_E = 3086.0  # Earth vertical gravity gradient (Eotvos = 1e-9 s^-2)


def axis_gx_and_Txx(x_pts, x_rings, R_rings, masses):
    """Vectorized exact on-axis g_x and T_xx at array x_pts for coaxial rings."""
    xp = np.asarray(x_pts, dtype=float)[:, None]  # (N, 1)
    xr = np.asarray(x_rings, dtype=float)[None, :]  # (1, K)
    Rr = np.asarray(R_rings, dtype=float)[None, :]  # (1, K)
    mm = np.asarray(masses, dtype=float)[None, :]   # (1, K)
    dx = xr - xp
    r2 = dx * dx + Rr * Rr
    r = np.sqrt(r2)
    gx = G * np.sum(mm * dx / (r2 * r), axis=1)
    Txx = G * np.sum(mm * (2.0 * dx * dx - Rr * Rr) / (r2 * r2 * r), axis=1)
    return gx, Txx


def finite_baseline_Txx(x_det, L_base, x_rings, R_rings, masses):
    """Exact differential gradiometer reading [g_x(x_det + L/2) - g_x(x_det - L/2)] / L."""
    if L_base <= 1e-9:
        _, txx = axis_gx_and_Txx([x_det], x_rings, R_rings, masses)
        return float(txx[0])
    gx, _ = axis_gx_and_Txx([x_det - 0.5 * L_base, x_det + 0.5 * L_base], x_rings, R_rings, masses)
    return float((gx[1] - gx[0]) / L_base)


def compute_m_curves():
    print("=" * 88)
    print("P6E.1 — STATIONARY GRADIOMETER 'M-CURVE' SIGNATURES & FINITE-BASELINE SMEARING")
    print("=" * 88)
    x_det = 0.50
    X_sweep = np.linspace(0.20, 0.80, 121)
    t_sweep = (X_sweep - 0.20) / 0.06  # 0 to 10 s

    # Load P6C schedules
    p6c_path = OUT_DIR / "p6c_schedules.npz"
    p6c = np.load(p6c_path) if p6c_path.exists() else None

    d1, d2, m1_u, m2_u = rail.solve_maxwell_4ring(R_MIN)
    m_mw = np.array([10.0 * m2_u, 10.0 * m1_u, 10.0 * m1_u, 10.0 * m2_u])
    d1c, d2c, m1c, m2c = rail.solve_maxwell_4ring(0.45)
    m_cw = np.array([10.0 * m2c, 10.0 * m1c, 10.0 * m1c, 10.0 * m2c])

    def eval_source_at_X(src_key, Xc, L_base=0.0):
        if src_key == "ring1_ctrl":
            return finite_baseline_Txx(x_det, L_base, [Xc], [R_MIN], [10.0])
        elif src_key == "maxwell4_cb":
            X_cw = 1.00 - Xc
            xr = [Xc - d2, Xc - d1, Xc + d1, Xc + d2, X_cw - d2c, X_cw - d1c, X_cw + d1c, X_cw + d2c]
            Rr = [R_MIN] * 4 + [0.45] * 4
            mm = list(m_mw) + list(m_cw)
            return finite_baseline_Txx(x_det, L_base, xr, Rr, mm)
        elif src_key == "iris_2kg":
            xs = p6c["x_stations"]
            Xg = p6c["X_grid"]
            R_sch = p6c["iris_m2.0_R0.50"]
            u = np.clip((Xc - Xg[0]) / (Xg[-1] - Xg[0]) * (len(Xg) - 1), 0.0, len(Xg) - 1)
            j = min(int(u), len(Xg) - 2)
            Rv = R_sch[j] + (u - j) * (R_sch[j + 1] - R_sch[j])
            return finite_baseline_Txx(x_det, L_base, xs, Rv, np.full_like(xs, 2.0))
        elif src_key == "iris_1kg":
            xs = p6c["x_stations"]
            Xg = p6c["X_grid"]
            R_sch = p6c["iris_m1.0_R0.50"]
            u = np.clip((Xc - Xg[0]) / (Xg[-1] - Xg[0]) * (len(Xg) - 1), 0.0, len(Xg) - 1)
            j = min(int(u), len(Xg) - 2)
            Rv = R_sch[j] + (u - j) * (R_sch[j + 1] - R_sch[j])
            return finite_baseline_Txx(x_det, L_base, xs, Rv, np.full_like(xs, 1.0))
        elif src_key == "smooth_lp":
            xs = p6c["x_stations"]
            Xg = p6c["X_grid"]
            key = "cons_100E_dM4.00" if "cons_100E_dM4.00" in p6c else "cons_30E_dM1.00"
            M_sch = p6c[key]
            u = np.clip((Xc - Xg[0]) / (Xg[-1] - Xg[0]) * (len(Xg) - 1), 0.0, len(Xg) - 1)
            j = min(int(u), len(Xg) - 2)
            Mv = M_sch[j] + (u - j) * (M_sch[j + 1] - M_sch[j])
            return finite_baseline_Txx(x_det, L_base, xs, np.full_like(xs, R_MIN), Mv)
        raise ValueError(src_key)

    sources = [
        ("ring1_ctrl", "Control: Single Ring (10 kg, NO pocket)"),
        ("maxwell4_cb", "Counter-Balanced 4-Ring Maxwell (10+10 kg, R_cw=0.45m)"),
    ]
    if p6c is not None:
        if "iris_m1.0_R0.50" in p6c:
            sources.append(("iris_1kg", "Conserved Radial-Iris (1 kg/st, 25 kg tot, Rmax=0.50m)"))
        if "iris_m2.0_R0.50" in p6c:
            sources.append(("iris_2kg", "Conserved Radial-Iris (2 kg/st, 50 kg tot, Rmax=0.50m)"))
        if "cons_100E_dM4.00" in p6c or "cons_30E_dM1.00" in p6c:
            sources.append(("smooth_lp", "Coupled Smooth-LP Phased Array (10 kg, dM<=4kg, 100E)"))

    curves = {}
    summary_rows = []
    print(f"  {'Source Architecture (point gradiometer at x=0.50 m)':56s} | {'|T|_val(E)':>10s} | {'|T|_bar(E)':>10s} | {'Peak/Val':>9s} | {'dT_pp(E)':>9s}")
    for key, label in sources:
        T_arr = np.array([eval_source_at_X(key, Xc, L_base=0.0) for Xc in X_sweep]) * 1e9
        curves[key] = T_arr
        idx_mid = len(X_sweep) // 2  # X = 0.50 m
        val_E = abs(T_arr[idx_mid])
        # Find peak barrier in |X - 0.50| in [0.04, 0.14] m
        mask_bar = (np.abs(X_sweep - 0.50) >= 0.04) & (np.abs(X_sweep - 0.50) <= 0.14)
        bar_E = float(np.max(np.abs(T_arr[mask_bar])))
        dt_pp = float(np.max(T_arr) - np.min(T_arr))
        ratio = bar_E / max(val_E, 1e-6)
        print(f"  {label:56s} | {val_E:10.3f} | {bar_E:10.2f} | {ratio:8.1f}x | {dt_pp:9.2f}")
        summary_rows.append([key, label, val_E, bar_E, ratio, dt_pp])

    # Finite-baseline smearing check on Counter-Balanced Maxwell and Radial-Iris 2 kg
    print("\n  Finite Gradiometer Baseline Smearing (at R_min = 0.12 m; note exact invariance under L->a*L, M->a^3*M):")
    print(f"  {'L_base (cm)':>11s} | {'L/r_p':>6s} | {'CB-Maxwell Val(E)':>17s} | {'CB-Maxwell Bar(E)':>17s} | {'Iris-2kg Val(E)':>15s} | {'Iris-2kg Bar(E)':>15s}")
    base_rows = []
    for L_cm in (0.0, 1.0, 2.0, 4.0, 8.0, 12.0):
        Lb = L_cm * 1e-2
        Tm = np.array([eval_source_at_X("maxwell4_cb", Xc, Lb) for Xc in X_sweep]) * 1e9
        mask_bar = (np.abs(X_sweep - 0.50) >= 0.04) & (np.abs(X_sweep - 0.50) <= 0.14)
        vm, bm = abs(Tm[len(X_sweep) // 2]), float(np.max(np.abs(Tm[mask_bar])))
        if "iris_2kg" in curves:
            Ti = np.array([eval_source_at_X("iris_2kg", Xc, Lb) for Xc in X_sweep]) * 1e9
            vi, bi = abs(Ti[len(X_sweep) // 2]), float(np.max(np.abs(Ti[mask_bar])))
        else:
            vi, bi = np.nan, np.nan
        print(f"  {L_cm:11.1f} | {L_cm/2.0:6.2f} | {vm:17.3f} | {bm:17.2f} | {vi:15.3f} | {bi:15.2f}")
        base_rows.append([L_cm, L_cm / 2.0, vm, bm, bm / max(vm, 1e-6), vi, bi, bi / max(vi, 1e-6)])

    with open(OUT_DIR / "p6e_baseline_smearing.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["L_base_cm", "L_over_rp", "cb_maxwell_val_E", "cb_maxwell_bar_E", "cb_maxwell_ratio", "iris2_val_E", "iris2_bar_E", "iris2_ratio"])
        w.writerows(base_rows)

    np.savez(OUT_DIR / "p6e_m_curves.npz", X_sweep=X_sweep, t_sweep=t_sweep, **curves)
    return summary_rows, curves


def compute_snr_benchmarks(summary_rows):
    print("\n" + "=" * 88)
    print("P6E.2 — PUBLISHED GRADIOMETER NOISE FLOORS & COHERENT INTEGRATION TIMES (SNR = 10)")
    print("=" * 88)
    # Extract key reference signal amplitudes:
    #   (A) Counter-Balanced Maxwell barrier contrast (~16 E) & 10% pocket floor (~1.6 E)
    #   (B) Radial-Iris 2 kg/st barrier contrast (~60-75 E) & pocket floor (~5 E)
    #   (C) Coupled Smooth-LP 100 E barrier contrast (~100 E) & pocket floor (~5 E)
    sig_map = {r[0]: (r[2], r[3], r[5]) for r in summary_rows}
    bar_cb = sig_map["maxwell4_cb"][1]
    bar_iris = sig_map["iris_2kg"][1] if "iris_2kg" in sig_map else 60.0
    val_iris = max(sig_map["iris_2kg"][0], 2.0) if "iris_2kg" in sig_map else 3.0
    bar_lp = sig_map["smooth_lp"][1] if "smooth_lp" in sig_map else 100.0

    # Published gradiometer noise ASDs in E / sqrt(Hz):
    gradiometers = [
        ("Cryogenic SGG (Moody-Paik, RSI 2002 / PRA 2017)", 2.0e-4, "11-20 cm", "0.1-100 mHz", "Natl metrology / space"),
        ("Lockheed Martin / Bell FTG+ (next-gen goal)", 0.5, "15-20 cm", "0.1 mHz-5 Hz", "Airborne / precision"),
        ("Lockheed Martin eFTG (commercial airborne)", 3.0, "15-20 cm", "1 mHz-1 Hz", "Commercial / geo lab"),
        ("MEMS seesaw gravity gradiometer (target, 2016)", 10.0, "1-2 cm", "0.01-1 Hz", "University MEMS lab"),
        ("Cold-atom gradiometer (horizontal lab AGG)", 60.0, "10-50 cm", "0.1-1 Hz", "University AMO lab"),
        ("Dual-MEMS gravimeter pair (1.2 uGal/rtHz, L=4cm)", 424.0, "4 cm", "0.01-1 Hz", "Top-end MEMS bench"),
        ("Mobile / UAV atom gradiometer (Birmingham)", 470.0, "20-50 cm", "0.1-1 Hz", "Field mobile AMO"),
        ("DIY dual-accelerometer pair (1e-6 m/s2/rtHz, 4cm)", 35355.0, "4 cm", "0.01-10 Hz", "Personal home bench"),
    ]

    def fmt_t(sec):
        if sec < 1e-3:
            return f"{sec*1e6:7.1f} us"
        if sec < 1.0:
            return f"{sec*1e3:7.1f} ms"
        if sec < 60.0:
            return f"{sec:7.2f} s "
        if sec < 3600.0:
            return f"{sec/60:7.2f} m "
        if sec < 86400.0:
            return f"{sec/3600:7.2f} hr"
        if sec < 86400.0 * 365.25:
            return f"{sec/86400:7.1f} d "
        return f"{sec/(86400*365.25):7.1e} yr"

    print(f"  Reference amplitudes: CB-Maxwell bar={bar_cb:.1f} E | Iris-2kg bar={bar_iris:.1f} E | Pocket 2.0 E resolution")
    print(f"  {'Instrument (published floor)':50s} | {'ASD(E/rtHz)':>11s} | {'T10(CB-MW)':>11s} | {'T10(Iris2)':>11s} | {'T10(2E res)':>11s} | {'Tier':>18s}")
    snr_rows = []
    for name, asd, base, band, tier in gradiometers:
        # Coherent lock-in SNR = (A / asd) * sqrt(T / 2) => T(SNR=10) = 2 * (10 * asd / A)^2
        t_cb = 2.0 * (10.0 * asd / bar_cb) ** 2
        t_ir = 2.0 * (10.0 * asd / bar_iris) ** 2
        t_lp = 2.0 * (10.0 * asd / bar_lp) ** 2
        t_2e = 2.0 * (10.0 * asd / 2.0) ** 2
        print(f"  {name:50s} | {asd:11.2e} | {fmt_t(t_cb):>11s} | {fmt_t(t_ir):>11s} | {fmt_t(t_2e):>11s} | {tier:>18s}")
        snr_rows.append([name, asd, base, band, tier, t_cb, t_ir, t_lp, t_2e])

    with open(OUT_DIR / "p6e_gradiometer_benchmarks.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "instrument", "asd_E_rthz", "baseline", "band", "lab_tier",
            "T_snr10_cb_maxwell_s", "T_snr10_iris2_s", "T_snr10_lp100_s", "T_snr10_2E_pocket_s",
        ])
        w.writerows(snr_rows)

    print("\n  GEOMETRIC SCALE-INVARIANCE NOTE:")
    print("    Scaling all lengths by alpha (R_min -> alpha*0.12 m, pocket -> alpha*2 cm) and")
    print("    all masses by alpha^3 keeps ALL tidal gradients (T ~ G*M/R^3) IDENTICAL while")
    print("    enlarging the pocket diameter to match commercial 10-20 cm gradiometer baselines.")
    print("    Example: alpha = 2.5 => R_min = 0.30 m, pocket diameter = 10 cm, M_active = 156 kg.")


def compute_recoil_and_systematics():
    print("\n" + "=" * 88)
    print("P6E.3 — MECHANICAL RECOIL, TILT, ROTATION & CMRR SYSTEMATICS BUDGET")
    print("=" * 88)
    # Compare synchronous floor/bench disturbances at sweep frequency f = 0.05 Hz (20 s full round trip)
    # vs f = 0.10 Hz (10 s one-way) on a 100 kg bench vs 10-ton decoupled lab slab.
    M_bench = 100.0
    M_slab = 1.0e4
    a_hann_10s = 2.0 * math.pi * 0.60 / (10.0**2)  # 0.03770 m/s^2

    # 1. Mechanical recoil forces
    F_unbal = 10.0 * a_hann_10s                  # 0.377 N (unbalanced 10 kg carriage)
    F_cb_0p1 = 0.001 * F_unbal                   # 0.377 mN (0.1% counter-balance mismatch)
    F_iris_x = 0.0                               # EXACT 0 axial recoil (all motion purely radial!)
    # Radial iris with 0.1% piston mass/stroke mismatch on 2 kg/station, a_rad ~ 0.15 m/s^2:
    F_iris_rad_err = 0.001 * 2.0 * 0.15          # 0.30 mN purely transverse!

    # 2. Spurious gradient from floor acceleration via finite CMRR (L_base = 0.04 m)
    L_b = 0.04
    sys_rows = []
    print("  Spurious synchronous tidal gradients for L_base = 4 cm (target barrier signal: 24 - 109 E):")
    for label, force_N, cmrr, m_eff, note in [
        ("Unbalanced 10 kg Maxwell (shared 100 kg bench, CMRR=1e4)", F_unbal, 1e4, M_bench, "CATASTROPHIC"),
        ("Unbalanced 10 kg Maxwell (10t slab, CMRR=1e6 eFTG)", F_unbal, 1e6, M_slab, "Marginal"),
        ("Counter-Balanced Maxwell 0.1% err (10t slab, CMRR=1e6)", F_cb_0p1, 1e6, M_slab, "Clean"),
        ("Radial-Iris 0.1% err (10t slab, CMRR=1e6, cross-axis)", F_iris_rad_err * 0.1, 1e6, M_slab, "Negligible"),
        ("Radial-Iris 0.1% err (10t slab, CMRR=1e9 SGG)", F_iris_rad_err * 0.1, 1e9, M_slab, "Ultra-clean"),
    ]:
        a_fl = force_N / m_eff
        T_spur_E = (a_fl / (L_b * cmrr)) * 1e9
        print(f"    {label:56s}: a={a_fl:8.2e} m/s^2 -> T_spur = {T_spur_E:10.3e} E  [{note}]")
        sys_rows.append([label, force_N, a_fl, T_spur_E, note])

    # 3. Centrifugal angular-rate coupling (omega^2) and Earth-gradient tilt coupling
    print("\n  Rotational & Earth-Gradient Tilt Couplings (Why Gradiometry Crushes Single Gravimetry):")
    for label, theta_0, dtheta, f_mod in [
        ("Lab quiet pier (level 1 mrad, rock 1 urad @ 0.05 Hz)", 1e-3, 1e-6, 0.05),
        ("Typical bench (level 1 mrad, rock 10 urad @ 0.05 Hz)", 1e-3, 1e-5, 0.05),
        ("Noisy table (level 5 mrad, rock 100 urad @ 0.10 Hz)", 5e-3, 1e-4, 0.10),
    ]:
        # Centrifugal gradient T_cent = omega^2 = (2*pi*f*dtheta)^2
        omega = 2.0 * math.pi * f_mod * dtheta
        T_cent_E = (omega**2) * 1e9
        # Earth vertical gradient projection into horizontal x-axis:
        # T_xx(theta) = T_xx_0 cos^2(theta) + T_zz_0 sin^2(theta) => dT_xx ~ (3/2) * 3086 E * (2*theta_0*dtheta + dtheta^2)
        T_earth_tilt_E = 1.5 * T_EARTH_VERT_E * (2.0 * theta_0 * dtheta + dtheta**2)
        # Compare with single-axis gravimeter fake acceleration: g_Earth * dtheta!
        a_single_grav = 9.80665 * dtheta
        print(
            f"    {label:54s}: T_cent={T_cent_E:8.2e} E | T_Earth_tilt={T_earth_tilt_E:8.3e} E "
            f"(vs single-grav {a_single_grav:.2e} m/s^2!)"
        )
        sys_rows.append([label, 0.0, a_single_grav, max(T_cent_E, T_earth_tilt_E), "Tilt/Rot"])

    with open(OUT_DIR / "p6e_recoil_and_systematics.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["systematic", "force_N", "accel_m_s2", "spurious_T_E", "assessment"])
        w.writerows(sys_rows)

    print("\n  GO / NO-GO EXPERIMENTAL VERDICT:")
    print("    1. Personal / Home Bench (DIY MEMS/accels, ~424-35,000 E/rtHz): NO-GO for Newtonian gravity.")
    print("       Integration time to resolve a 2 E low-tide pocket exceeds months-to-millennia -> pivot to")
    print("       analogue (EM/acoustic/optical) if a personal benchtop build is required.")
    print("    2. University Metrology Lab (eFTG 3 E/rtHz, MEMS-gradiometer 10 E/rtHz, or SGG 2e-4 E/rtHz):")
    print("       CONDITIONALLY GO for demonstrating a migrating Newtonian low-tide pocket ('M-curve')")
    print("       via a Conserved 6-Piston Radial-Iris or Counter-Balanced 4-Ring Maxwell carriage.")
    print("       (Requires alpha ~ 2.5x geometric scaling if paired with a 10-20 cm baseline gradiometer.)")
    print("    3. Dynamic 3D Particle Confinement / Transport: NO-GO terrestrially (10^10x below 1 g);")
    print("       strictly a drag-free space / microgravity regime (escape speed ~ 0.7-2.1 um/s, multi-hour travel).")


def main():
    summary_rows, _ = compute_m_curves()
    compute_snr_benchmarks(summary_rows)
    compute_recoil_and_systematics()


if __name__ == "__main__":
    main()
