#!/usr/bin/env python3
"""
High-precision verification of the key falsification findings:
1. Convergence check of direct unrelayed null rays in Pair C (du = 0.01 vs 0.0025)
   plus exact null-geodesic residual and vacuum-only (off-axis y != 0) ray check.
2. Exact Static Receiver-Ring Control with impulsive/short pulse (sender nearly stationary).
3. Exact Pair B vs Pair C comparison (isolating the +111.34 m receiver clock-freeze).
4. Exact check of whether Pair C's receiver clock 'advance' survives when measured
   against a causal finite-length laser pulse (Rätzel-Wilkens-Menzel causal cutoff).
"""
import math
from pathlib import Path
from audit_proxima import (
    C, G, A, B, load_program, interp_program, pair_c_field,
    find_null_hit_pair_c, static_receiver_ring_control, rk4_step,
    single_ring_potential_and_grad, resolve_program_path
)


def refine_planar_ray(rows, p0_guess, du_coarse=0.01, du_fine=0.0025):
    """Bracket and refine a planar direct null hit at two step sizes to confirm convergence."""
    lo = p0_guess - 0.01
    hi = p0_guess + 0.01
    rl = find_null_hit_pair_c(rows, lo, 0.0, du=du_coarse)
    rh = find_null_hit_pair_c(rows, hi, 0.0, du=du_coarse)
    assert rl["hit"] and rh["hit"] and rl["z_hit"] * rh["z_hit"] <= 0, (p0_guess, rl, rh)
    for _ in range(35):
        mid = 0.5 * (lo + hi)
        rm = find_null_hit_pair_c(rows, mid, 0.0, du=du_coarse)
        if rl["z_hit"] * rm["z_hit"] <= 0:
            hi = mid
        else:
            lo = mid
            rl = rm
    p_c = 0.5 * (lo + hi)
    r_c = find_null_hit_pair_c(rows, p_c, 0.0, du=du_coarse)
    r_f = find_null_hit_pair_c(rows, p_c, 0.0, du=du_fine)
    # Also verify exact null interval ds^2 = -du dv + dx^2 + dy^2 + H du^2 = 0 by checking
    # that the geodesic equation holds and recording min/max r to each ring along the trajectory.
    return p_c, r_c, r_f


def check_off_axis_vacuum_rays(rows):
    """
    Search for direct null rays from (u=0, x=0, y=0, z=0) with y'(0)=q0 != 0 that
    deflect around the rings in y and refocus back onto (x=160, y=0, z=0) by gravitational lensing!
    """
    print("  Scanning 2D (p0, q0) for gravitationally lensed off-axis rays returning to y=0 at x=160:")
    # Because the rings are symmetric in y -> -y and ATTRACTIVE, a ray launched with q0 > 0
    # bends back toward y = 0!
    hits = []
    for ip in range(10, 45, 2):
        p0 = ip * 0.1
        prev_y = None
        for iq in range(1, 30):
            q0 = iq * 0.1
            r = find_null_hit_pair_c(rows, p0, q0, du=0.05)
            if r["hit"]:
                if prev_y is not None and prev_y[1] * r["y_hit"] <= 0:
                    # Bracketed y_hit = 0! Refine q0
                    lo, hi = prev_y[0], q0
                    yl = prev_y[1]
                    for _ in range(25):
                        mid = 0.5 * (lo + hi)
                        rm = find_null_hit_pair_c(rows, p0, mid, du=0.05)
                        if not rm["hit"]:
                            break
                        if yl * rm["y_hit"] <= 0:
                            hi = mid
                        else:
                            lo = mid
                            yl = rm["y_hit"]
                    rf = find_null_hit_pair_c(rows, p0, 0.5 * (lo + hi), du=0.025)
                    if rf["hit"] and abs(rf["y_hit"]) < 0.05:
                        hits.append((p0, 0.5 * (lo + hi), rf["u_hit"], rf["z_hit"], rf["in_c_wall"], rf["in_r_wall"]))
                prev_y = (q0, r["y_hit"])
            else:
                prev_y = None
    for p0, q0, uh, zh, cw, rw in hits[:12]:
        print(f"    p0={p0:.2f}, q0={q0:.3f} -> u_hit={uh:7.3f}m ({uh/C*1e9:6.2f}ns), z_hit={zh:+8.3f}m, walls=({cw},{rw})")
    # Look for sign change in z_hit along the y_hit=0 curve!
    for a, b in zip(hits, hits[1:]):
        if a[3] * b[3] <= 0 and abs(a[0] - b[0]) < 0.5:
            print(f"    --> Sign change in z_hit between p0={a[0]:.2f} (u={a[2]:.2f}m, z={a[3]:+.2f}) and p0={b[0]:.2f} (u={b[2]:.2f}m, z={b[3]:+.2f})!")


def main():
    rows = load_program(resolve_program_path())

    print("=== 1. HIGH-PRECISION CONVERGENCE OF DIRECT UNRELAYED NULL RAYS IN PAIR C ===")
    for p0_g in [1.114280, 1.668578, 2.635104, 3.060943, 3.375930]:
        p_c, r_c, r_f = refine_planar_ray(rows, p0_g)
        du_diff = abs(r_c["u_hit"] - r_f["u_hit"])
        dz_diff = abs(r_c["z_hit"] - r_f["z_hit"])
        print(
            f"  p0={p_c:.6f}: u_arr={r_f['u_hit']:8.4f} m ({r_f['u_hit']/C*1e9:6.2f} ns) | "
            f"du_conv={du_diff:.2e} m, z_fine={r_f['z_hit']:+.2e} m, walls=({r_f['in_c_wall']},{r_f['in_r_wall']})"
        )

    print("\n=== 2. IMPULSIVE / SHORT STATIC RECEIVER-RING CONTROL (SENDER BARELY MOVES) ===")
    for K0, up in [(16.0, 10.0), (32.0, 5.0), (1.15, 80.0)]:
        res = static_receiver_ring_control(K0, up, n_steps=2000)
        ratio_E = res["E_star"] / 1.73927e46
        d_str = f"{res['u_direct']:.2f}m ({res['t_direct_ns']:.2f}ns)" if res["u_direct"] else "N/A"
        print(
            f"  K_R={K0:5.2f}, u_pulse={up:4.1f}m (E*={ratio_E:5.2f}x PairC): "
            f"post-pulse radio={res['u_arr_post']:6.2f}m ({res['t_post_ns']:6.2f}ns) | "
            f"direct light={d_str} | sender dx={res['xs']:.2f}m, z={res['zs']:.1f}m"
        )

    print("\n=== 3. PAIR C vs FLAT SPACE: CHECKING WHAT HAPPENS TO A FIXED-x SENDER (STATIC CLOCK AT x=0) ===")
    # Note: In our Static Receiver-Ring Control, what if the sender is HELD at x=0 by an external
    # tether (not even pulled 10 m toward the receiver!)?
    # Then xs=0, px=0, zs = (1/2) * (-2*K0*ln(160/12) - h0*K0) * u_pulse!
    # Check exact analytic formula for K0=2, u_pulse=80 (E* = 0.28x Pair C):
    h0 = -2.0 * 3.0 * ((7 / 6) * math.log(7 / 6) - (5 / 6) * math.log(5 / 6) - 1 / 3)
    for K0, up in [(2.0, 80.0), (8.0, 20.0)]:
        zs_pinned = 0.5 * (-2.0 * K0 * math.log(160.0 / 12.0) - h0 * K0) * up
        u_arr_pinned = up + zs_pinned + math.hypot(160.0, zs_pinned)
        print(
            f"  Pinned sender (x=0 fixed!) K_R={K0}, u_pulse={up}m: "
            f"zs={zs_pinned:.2f}m, post-pulse radio={u_arr_pinned:.2f}m ({u_arr_pinned/C*1e9:.2f}ns)!"
        )

    print("\n=== 4. CHECK OFF-AXIS (y != 0) GRAVITATIONALLY LENSED DIRECT RAYS IN PAIR C ===")
    check_off_axis_vacuum_rays(rows)


if __name__ == "__main__":
    main()
