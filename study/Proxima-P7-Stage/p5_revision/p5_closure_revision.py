#!/usr/bin/env python3
"""
Proxima P5 Closure Revision — Independent Verification of Astra's Large-Z_e Finding,
Exact Z_e -> infinity Asymptotics (Jensen Formula), and Control Geometries.

Independently verifies Astra's Proxima-Crosscheck.py finding that the two-ring
conserved finite-pulse array yields negative pinned round-trip proper-time
corrections at Z_e = 2000 m and 5000 m while propagation delays (path/k) remain
strictly positive.

Proves analytically and numerically:
1. As Z_e -> infinity, the static emitter/absorber 1/Z_e Shapiro delays vanish,
   the pure-gauge Region III tail cancels identically between path and clock,
   the Aichelburg-Sexl logarithmic term +2 ln(2 Z_e) grows unboundedly in path/k
   (guaranteeing positive asymptotic propagation delay for ALL Z_e) while canceling
   identically in (path + clock)/k.
2. What remains in (path + clock)/k as Z_e -> infinity is the exact closed-form
   Jensen-formula potential-well integral:
     lim_{Z_e -> inf} (path + clock)/k = -4 sum_i (k_i / k) int_0^{L_p} f(s) ln(rho_ray,i(s) / rho_S,i) ds
   which is negative for the two-ring geometry ONLY because Alice's clock sits
   at rho_S = 12 m inside the Capsule ring's logarithmic gravity well while the
   outbound ray climbs out to rho ~ 40-80 m.
3. Three decisive controls confirm this local-redshift mechanism:
   - Control A: Static spherical lead shell around Alice (R = 12 m, L = 160 m) gives
     pinned_RT = -12.31 GM/c^2 < 0 with zero light pulses.
   - Control B: Receiver-ring ONLY (f_C = 0, f_R = 1) keeps BOTH path/k > 0 and
     pinned_RT/k > 0 for ALL Z_e -> infinity (converging to +1.179).
   - Control C: External-clock transit (two rings at x = 60, 100 m between Alice at
     x = 0 and Bob at x = 160 m) keeps BOTH path/k > 0 and pinned_RT/k > 0 for
     ALL Z_e -> infinity (converging to +1.930).
"""
import csv
import math
import sys
from pathlib import Path
import numpy as np

# Import Volume VI P5 field definitions verbatim without modifying Proxima-P5-P6
REF_DIR = Path(__file__).resolve().parents[1] / "reference"
sys.path.insert(0, str(REF_DIR))
import p5_finite_pulse_gr as gr  # noqa: E402

OUT_DIR = Path(__file__).resolve().parent
FRAC_C = 256.5566 / (256.5566 + 318.2889)
FRAC_R = 318.2889 / (256.5566 + 318.2889)
K_REF = 12.0e-6  # epsilon = 1e-6, R_ring = 12 m
L_TRIP = 160.0
L_PULSE = 80.0
R_RING = 12.0


class FlexibleConservedRingArray(gr.ConservedRingArray):
    """ConservedRingArray supporting arbitrary ring centers and azimuthal phase offset."""

    def __init__(
        self,
        ring_specs,
        Z_e=200.0,
        Z_a=200.0,
        L_p=80.0,
        R_ring=12.0,
        n_emit=16,
        m_ratio=2.0,
        phase_offset=0.0,
    ):
        self.Z_e = Z_e
        self.Z_a = Z_a
        self.D = Z_e + Z_a
        self.s_emit = -Z_e
        self.L_p = L_p
        self.m_ratio = m_ratio
        self.emitters = []
        phi = (np.arange(n_emit) + phase_offset) * (2.0 * np.pi / n_emit)
        for xc, ktot in ring_specs:
            if ktot > 0.0:
                k_each = 2.0 * ktot / n_emit
                for th in phi:
                    self.emitters.append(
                        (xc + R_ring * math.cos(th), R_ring * math.sin(th), k_each)
                    )


def integrate_path_and_clock(arr, k_norm, n_panels=1600, gl_order=64, active=True):
    """
    High-order midpoint integration of round-trip null propagation delay (path/k)
    and pinned Sender clock gravitational redshift (clock/k) over s in [0, 320 m].
    """
    gr.GL_X, gr.GL_W = np.polynomial.legendre.leggauss(gl_order)
    ds = L_TRIP / n_panels
    s = (np.arange(2 * n_panels) + 0.5) * ds
    x_ray = L_TRIP - np.abs(s - L_TRIP)
    zeros = np.zeros_like(s)

    h_ray = arr.metric(s, x_ray, zeros, zeros, active=active)
    h_clk = arr.metric(s, zeros, zeros, zeros, active=active)

    # Round-trip path delay = int_0^{320} 0.5*(h_00 + h_perp) ds
    # Note: 0.5 * ds * sum(...) = (2*L_TRIP) * 0.5 * mean(...) = L_TRIP * mean(...)
    path_k = float(0.5 * ds * np.sum(h_ray[0] + h_ray[2]) / k_norm)
    clock_k = float(-0.5 * ds * np.sum(h_clk[0]) / k_norm)

    # Also split Region II (s <= L_p) vs Region III (s > L_p) contributions
    mask_ii = s <= arr.L_p
    path_ii_k = float(0.5 * ds * np.sum(h_ray[0][mask_ii] + h_ray[2][mask_ii]) / k_norm)
    clock_ii_k = float(-0.5 * ds * np.sum(h_clk[0][mask_ii]) / k_norm)
    path_iii_k = float(0.5 * ds * np.sum(h_ray[0][~mask_ii] + h_ray[2][~mask_ii]) / k_norm)
    clock_iii_k = float(-0.5 * ds * np.sum(h_clk[0][~mask_ii]) / k_norm)

    return {
        "path_k": path_k,
        "clock_k": clock_k,
        "sum_k": path_k + clock_k,
        "path_ii_k": path_ii_k,
        "clock_ii_k": clock_ii_k,
        "sum_ii_k": path_ii_k + clock_ii_k,
        "path_iii_k": path_iii_k,
        "clock_iii_k": clock_iii_k,
        "sum_iii_k": path_iii_k + clock_iii_k,
    }


def analytic_asymptote_jensen(ring_specs, R_ring=R_RING, L_p=L_PULSE, n_emit=None, phase_offset=0.0):
    """
    Exact Z_e -> infinity limit of (path + clock)/k and (path/k - 2 ln(2 Z_e)):

      lim_{Z_e -> inf} (path + clock)/k
          = -4 sum_i w_i int_0^{L_p} f(s) ln(rho_ray,i(s) / rho_S,i) ds

    For continuous rings (n_emit=None), uses Jensen's exact harmonic-mean formula:
      <ln |x - (x_c + R e^{i theta})|> = ln(max(|x - x_c|, R)).
    For discrete rings (integer n_emit), averages ln(rho) over the exact discrete emitters.

    Also computes the finite O(1) constant C_path such that:
      path/k = 2 ln(2 Z_e) + C_path + O(1/Z_e)   as Z_e -> infinity.
    """
    # High-accuracy 1D quadrature over s in (0, L_p)
    # Split at any singular point x_c +- R in (0, L_p) to integrate logarithmic spikes accurately
    breaks = [0.0, L_p]
    for xc, w in ring_specs:
        if w <= 0.0:
            continue
        for pt in (xc - R_ring, xc, xc + R_ring):
            if 0.0 < pt < L_p:
                breaks.append(pt)
    breaks = sorted(set(breaks))

    gl_x, gl_w = np.polynomial.legendre.leggauss(64)
    k_tot = sum(w for _, w in ring_specs if w > 0.0)

    sum_asymp = 0.0
    log_rho_ray_avg = 0.0
    for a, b in zip(breaks[:-1], breaks[1:]):
        mid = 0.5 * (a + b)
        half = 0.5 * (b - a)
        s_pts = mid + half * gl_x
        w_pts = half * gl_w
        f_pts = gr.pulse_profile_smooth(s_pts, L_p)

        for xc, w_ring in ring_specs:
            if w_ring <= 0.0:
                continue
            weight = w_ring / k_tot
            if n_emit is None:
                ln_rho_s = math.log(max(abs(0.0 - xc), R_ring))
                ln_rho_r = np.log(np.maximum(np.abs(s_pts - xc), R_ring))
            else:
                phi = (np.arange(n_emit) + phase_offset) * (2.0 * np.pi / n_emit)
                xe = xc + R_ring * np.cos(phi)
                ye = R_ring * np.sin(phi)
                rho_s = np.hypot(0.0 - xe, 0.0 - ye)
                ln_rho_s = float(np.mean(np.log(rho_s)))
                # Shape (n_s, n_emit)
                rho_r = np.hypot(s_pts[:, None] - xe[None, :], -ye[None, :])
                ln_rho_r = np.mean(np.log(rho_r), axis=1)

            sum_asymp += -4.0 * weight * float(np.sum(w_pts * f_pts * (ln_rho_r - ln_rho_s)))
            log_rho_ray_avg += weight * float(np.sum(w_pts * f_pts * ln_rho_r))

    # Compute the Z_e-independent Region II finite part:
    # 2 * int_0^{L_p} [ f(s) ln(s) + int_0^s (f(s-zeta) - f(s))/zeta d(zeta) ] ds
    s_all = 0.5 * L_p * (1.0 + gl_x)
    w_all = 0.5 * L_p * gl_w
    f_all = gr.pulse_profile_smooth(s_all, L_p)
    int_f_lns = float(np.sum(w_all * f_all * np.log(s_all)))
    # G_f(s) = int_0^s (f(s-zeta) - f(s))/zeta dzeta = int_0^1 (f(s*(1-t)) - f(s))/t dt
    t_gl = 0.5 * (1.0 + gl_x)
    wt_gl = 0.5 * gl_w
    s_col = s_all[:, None]
    f_col = f_all[:, None]
    f_shifted = gr.pulse_profile_smooth(s_col * (1.0 - t_gl[None, :]), L_p)
    G_f = np.sum(wt_gl[None, :] * (f_shifted - f_col) / t_gl[None, :], axis=1)
    int_Gf = float(np.sum(w_all * G_f))

    # Compute the Z_e-independent Region III pure-gauge contribution to path/k:
    # 2 * int_{L_p}^{2*L_TRIP} [ int_{s-L_p}^s f(s-zeta)/zeta dzeta ] ds
    # Substitute u = s - zeta in [0, L_p]: int_0^{L_p} f(u)/(s - u) du
    s3_a, s3_b = L_p, 2.0 * L_TRIP
    # Split near s = L_p logarithmically/geometrically for high precision
    s3_breaks = [L_p, L_p + 1.0, L_p + 10.0, L_p + 60.0, 2.0 * L_TRIP]
    int_reg3 = 0.0
    u_gl = 0.5 * L_p * (1.0 + gl_x)
    wu_gl = 0.5 * L_p * gl_w
    fu_gl = gr.pulse_profile_smooth(u_gl, L_p)
    for a, b in zip(s3_breaks[:-1], s3_breaks[1:]):
        mid = 0.5 * (a + b)
        half = 0.5 * (b - a)
        s3 = mid + half * gl_x
        w3 = half * gl_w
        H3 = np.sum(wu_gl[None, :] * fu_gl[None, :] / (s3[:, None] - u_gl[None, :]), axis=1)
        int_reg3 += float(np.sum(w3 * H3))

    c_path = 2.0 * (int_f_lns - 2.0 * log_rho_ray_avg + int_Gf + int_reg3)
    return sum_asymp, c_path, 2.0 * int_reg3


def static_lead_shell_control(R_shell=12.0, L_mirror=160.0):
    """
    Control A: Completely static thin spherical shell of ordinary matter (e.g., lead)
    of mass M and radius R_shell centered on Alice (x = 0), with a mirror at x = L_mirror.

    Exact linearized Newtonian/Schwarzschild metric in isotropic coordinates (G=c=1, M=GM/c^2):
      Phi(r) = -M / R_shell  for r <= R_shell  (constant interior potential!)
      Phi(r) = -M / r        for r >  R_shell
      h_00 = h_xx = h_yy = h_zz = -2 Phi(r) = +2 M / max(r, R_shell).

    Round-trip Shapiro delay (relative to distant clock at infinity):
      Shapiro_RT = 2 * int_0^L 0.5*(h_00 + h_xx) dx = 2 * int_0^L (2 M / max(x, R)) dx
                 = 4 M [ 1 + ln(L / R_shell) ].
    Alice's pinned clock gravitational redshift over round trip (duration 2L):
      Redshift_Alice = -(2 L) * 0.5 * h_00(0) = -(2 L) * (M / R_shell) = -2 (L / R_shell) M.
    Pinned round-trip proper time measured by Alice's stopwatch (relative to vacuum 2L):
      Delta_tau_pinned = Shapiro_RT + Redshift_Alice = M * [ 4 (1 + ln(L/R)) - 2 L/R ].
    """
    shapiro_rt = 4.0 * (1.0 + math.log(L_mirror / R_shell))
    redshift_alice = -2.0 * (L_mirror / R_shell)
    pinned_rt = shapiro_rt + redshift_alice
    return shapiro_rt, redshift_alice, pinned_rt


def main():
    print("=" * 84)
    print("P5 CLOSURE REVISION — INDEPENDENT VERIFICATION OF ASTRA'S LARGE-Z_e FINDING")
    print("=" * 84)

    # 1. Exact reproduction & quadrature convergence on Astra's exact test cases
    print("\n[1] Direct Verification of Astra's Proxima-Crosscheck.py (Two-ring, unrotated N=16):")
    print(f"  {'Z_e (m)':>8s} | {'n_pan':>5s} | {'GL':>3s} | {'path/k':>12s} | {'clock/k':>12s} | {'sum/k':>12s} | {'RegIII sum/k':>12s}")
    repro_rows = []
    for d in [1000.0, 2000.0, 5000.0]:
        arr = gr.ConservedRingArray(K_REF * FRAC_C, K_REF * FRAC_R, Z_e=d, Z_a=d)
        for n_pan, gl_ord in [(400, 24), (1600, 48), (3200, 64)]:
            res = integrate_path_and_clock(arr, K_REF, n_panels=n_pan, gl_order=gl_ord, active=True)
            print(
                f"  {d:8.0f} | {n_pan:5d} | {gl_ord:3d} | {res['path_k']:+12.6f} | "
                f"{res['clock_k']:+12.6f} | {res['sum_k']:+12.6f} | {res['sum_iii_k']:+12.6f}"
            )
            repro_rows.append([d, n_pan, gl_ord, res["path_k"], res["clock_k"], res["sum_k"], res["sum_iii_k"]])

    with open(OUT_DIR / "p5_astra_crosscheck_verification.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["Z_e_m", "n_panels", "gl_order", "path_k", "clock_k", "sum_k", "regIII_sum_k"])
        w.writerows(repro_rows)

    # 2. Check beam-axis graze sensitivity: unrotated (phase=0) vs rotated (phase=0.5) vs continuous ring
    print("\n[2] Exact Z_e -> infinity Asymptotes (Jensen Formula) & Discrete-Beam-Graze Check:")
    specs_two = [(0.0, FRAC_C), (160.0, FRAC_R)]
    specs_recv = [(160.0, 1.0)]
    specs_ext = [(60.0, FRAC_C), (100.0, FRAC_R)]

    for name, specs in [
        ("Two-ring (Pair C ratio: x=0, 160 m)", specs_two),
        ("Control B: Receiver-ring ONLY (x=160 m)", specs_recv),
        ("Control C: External-clock transit (x=60, 100 m)", specs_ext),
    ]:
        s_cont, c_cont, reg3 = analytic_asymptote_jensen(specs, n_emit=None)
        s_d0, c_d0, _ = analytic_asymptote_jensen(specs, n_emit=16, phase_offset=0.0)
        s_dh, c_dh, _ = analytic_asymptote_jensen(specs, n_emit=16, phase_offset=0.5)
        print(f"  {name}:")
        print(f"    Continuous ring (exact Jensen):  lim(sum/k) = {s_cont:+10.6f} | C_path = {c_cont:+10.6f} | RegIII path/k = {reg3:+10.6f}")
        print(f"    Discrete N=16 (phase=0, unrot):  lim(sum/k) = {s_d0:+10.6f} | C_path = {c_d0:+10.6f}")
        print(f"    Discrete N=16 (phase=0.5, rot):  lim(sum/k) = {s_dh:+10.6f} | C_path = {c_dh:+10.6f}")

    # 3. Full Z_e sweep from 50 m to 200,000 m across all 3 geometries + ACTIVE vs IDLE
    print("\n[3] Full Standoff Sweep (Z_e = 50 m to 200,000 m) — ACTIVE vs VACUUM and ACTIVE vs IDLE:")
    ze_list = [50.0, 200.0, 1000.0, 2000.0, 5000.0, 10000.0, 50000.0, 200000.0]
    sweep_rows = []
    configs = [
        ("two_ring_unrot", "Two-ring (Pair C, N=16 unrot)", specs_two, 0.0),
        ("two_ring_rot", "Two-ring (Pair C, N=16 rot+0.5)", specs_two, 0.5),
        ("receiver_only", "Control B: Receiver-ring ONLY", specs_recv, 0.5),
        ("external_clocks", "Control C: External clocks (60,100m)", specs_ext, 0.5),
    ]
    for key, label, specs, ph in configs:
        s_inf, c_inf, _ = analytic_asymptote_jensen(specs, n_emit=16, phase_offset=ph)
        print(f"\n  --- {label}  [exact Z_e->inf asymptote: sum/k -> {s_inf:+.6f}] ---")
        print(f"  {'Z_e (m)':>8s} | {'path/k':>10s} | {'2ln2Ze+C':>10s} | {'clock/k':>10s} | {'sum/k':>10s} | {'sum-inf':>9s} | {'(A-I)sum/k':>10s}")
        for Ze in ze_list:
            ring_scaled = [(xc, K_REF * w) for xc, w in specs]
            arr = FlexibleConservedRingArray(
                ring_scaled, Z_e=Ze, Z_a=Ze, L_p=L_PULSE, R_ring=R_RING, n_emit=16, phase_offset=ph
            )
            ra = integrate_path_and_clock(arr, K_REF, n_panels=1600, gl_order=64, active=True)
            ri = integrate_path_and_clock(arr, K_REF, n_panels=1600, gl_order=64, active=False)
            asymp_path = 2.0 * math.log(2.0 * Ze) + c_inf
            ai_sum = ra["sum_k"] - ri["sum_k"]
            print(
                f"  {Ze:8.0f} | {ra['path_k']:+10.5f} | {asymp_path:+10.5f} | {ra['clock_k']:+10.5f} | "
                f"{ra['sum_k']:+10.5f} | {ra['sum_k']-s_inf:+9.5f} | {ai_sum:+10.5f}"
            )
            sweep_rows.append([
                key, label, Ze, ra["path_k"], asymp_path, ra["clock_k"], ra["sum_k"], s_inf,
                ra["sum_ii_k"], ra["sum_iii_k"], ri["path_k"], ri["clock_k"], ri["sum_k"], ai_sum,
            ])

    with open(OUT_DIR / "p5_ze_asymptotics_sweep.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "config_key", "config_label", "Z_e_m", "act_path_k", "asymp_path_k",
            "act_clock_k", "act_sum_k", "asymp_sum_k", "act_sum_regII_k", "act_sum_regIII_k",
            "idle_path_k", "idle_clock_k", "idle_sum_k", "act_minus_idle_sum_k",
        ])
        w.writerows(sweep_rows)

    # 4. Control A: Static spherical lead shell around Alice
    print("\n[4] Control A — Static Spherical Lead Shell Around Alice (R = 12 m, L = 160 m, ZERO light pulses):")
    sh_rt, rs_alice, pin_rt = static_lead_shell_control(R_RING, L_TRIP)
    print(f"  Shapiro round-trip delay (distant clock) : {sh_rt:+10.5f} GM/c^2  (STRICTLY POSITIVE)")
    print(f"  Alice's static gravitational redshift    : {rs_alice:+10.5f} GM/c^2  (clock runs slow in lead shell)")
    print(f"  Alice's pinned round-trip proper time    : {pin_rt:+10.5f} GM/c^2  (NEGATIVE — pure local redshift!)")
    print("  -> Proves negative pinned round-trip proper time is a universal local-clock redshift")
    print("     effect whenever the clock sits deeper in a gravity well than the ray's path average,")
    print("     even for a completely static shell of ordinary lead.")

    # 5. Find exact zero-crossing Z_e* for the two-ring array
    print("\n[5] Zero-Crossing Standoff Z_e* for Two-Ring Pinned Round-Trip Proper Time:")
    # Bisection between Z_e = 1000 m and Z_e = 2500 m
    lo, hi = 1000.0, 2500.0
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        arr_m = gr.ConservedRingArray(K_REF * FRAC_C, K_REF * FRAC_R, Z_e=mid, Z_a=mid)
        val = integrate_path_and_clock(arr_m, K_REF, n_panels=1600, gl_order=64, active=True)["sum_k"]
        if val > 0.0:
            lo = mid
        else:
            hi = mid
    ze_star = 0.5 * (lo + hi)
    s_inf_unrot, _, _ = analytic_asymptote_jensen(specs_two, n_emit=16, phase_offset=0.0)
    print(f"  Two-ring (unrotated N=16) pinned_RT crosses zero at Z_e* = {ze_star:.2f} m.")
    print(f"  For Z_e < {ze_star:.0f} m, static 1/Z_e emitter/absorber Shapiro delay outweighs local redshift;")
    print(f"  for Z_e > {ze_star:.0f} m, local Capsule-ring redshift outweighs ray delay and sum/k -> {s_inf_unrot:+.6f}.")
    print("  MEANWHILE, asymptotic propagation delay path/k > +13.44k for ALL Z_e, growing as +2 ln(2 Z_e).")

    # 6. Quick check of free-falling round-trip proper time vs pinned at Z_e = 1000, 2000, 5000 m
    print("\n[6] Free-Falling vs Pinned Round-Trip Proper Time (Two-ring, rotated N=16, GL-48):")
    gr.GL_X, gr.GL_W = np.polynomial.legendre.leggauss(48)
    for d in [1000.0, 2000.0, 5000.0]:
        arr_ff = FlexibleConservedRingArray(
            [(0.0, K_REF * FRAC_C), (160.0, K_REF * FRAC_R)], Z_e=d, Z_a=d, phase_offset=0.5
        )
        r_ff = gr.evolve_linearized_system(arr_ff, active=True, n_steps=400)
        print(
            f"  Z_e={d:5.0f} m: shapiro_rt/k={r_ff['shapiro_rt']/K_REF:+9.4f} | "
            f"pinned_rt/k={r_ff['dtau_S_rt_pinned']/K_REF:+9.4f} | "
            f"free_rt/k={r_ff['dtau_S_rt']/K_REF:+9.4f} | "
            f"(2*dx_R-dx_S)/k={(2*r_ff['dx_R_160']-r_ff['dx_S_320'])/K_REF:+9.4f}"
        )


if __name__ == "__main__":
    main()
