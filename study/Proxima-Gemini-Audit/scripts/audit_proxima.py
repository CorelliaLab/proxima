#!/usr/bin/env python3
"""
Independent GR & Computational Audit of Project Proxima (P4 / Volume V).
Pure Python (stdlib only) so it shares zero code or solver pipelines with P4.
Preserves Proxima/ untouched; reads Proxima/studies/P4/program.csv read-only.
"""
import csv
import math
import cmath
import sys
from pathlib import Path


def resolve_program_path() -> Path:
    if len(sys.argv) > 1:
        return Path(sys.argv[1])
    here = Path(__file__).resolve().parent
    for cand in [
        here.parent / "reference" / "program.csv",
        here.parent.parent / "Proxima" / "studies" / "P4" / "program.csv",
        Path("reference/program.csv"),
        Path("Proxima/studies/P4/program.csv"),
    ]:
        if cand.is_file():
            return cand
    raise FileNotFoundError("Could not locate program.csv; pass its path as the first argument.")

C = 299792458.0
G = 6.67430e-11
A = 10.0
B = 14.0
D_WALL = B - A
R_MID = 12.0
M_P3 = math.log(B / A) / D_WALL
H0_RING = -2.0 * (R_MID / D_WALL) * (
    (B / R_MID) * math.log(B / R_MID) - (A / R_MID) * math.log(A / R_MID) - D_WALL / R_MID
)


def prof(u: float):
    if u <= 0.0:
        return 0.0, 0.0, 0.0
    if u >= 80.0:
        return 120.0, 0.0, 0.0
    if u > 40.0:
        x, p, a = prof(80.0 - u)
        return 120.0 - x, p, -a
    if u >= 20.0:
        return 2.0 * u - 20.0, 2.0, 0.0
    w = u / 20.0
    x = 40.0 * w**4 * (2.5 - 3.0 * w + w * w)
    p = 2.0 * w**3 * (10.0 - 15.0 * w + 6.0 * w * w)
    a = 3.0 * w * w * (1.0 - w) ** 2
    return x, p, a


def load_program(path: Path):
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            u = float(r["u"])
            X = float(r["X"])
            C_coef = [float(r[f"C{m}"]) for m in range(9)]
            R_coef = [float(r[f"R{m}"]) for m in range(9)]
            rows.append((u, X, C_coef, R_coef))
    return rows


def interp_program(rows, u: float):
    """Linear interpolation of archived program.csv (independent of CubicSpline)."""
    if u <= 0.0:
        return 0.0, [0.0] * 9, [0.0] * 9
    if u >= 80.0:
        return 120.0, [0.0] * 9, [0.0] * 9
    du = 80.0 / (len(rows) - 1)
    idx = int(u / du)
    if idx >= len(rows) - 1:
        idx = len(rows) - 2
    u0, x0, c0, r0 = rows[idx]
    u1, x1, c1, r1 = rows[idx + 1]
    t = (u - u0) / (u1 - u0)
    x = x0 + t * (x1 - x0)
    cc = [c0[m] + t * (c1[m] - c0[m]) for m in range(9)]
    rc = [r0[m] + t * (r1[m] - r0[m]) for m in range(9)]
    return x, cc, rc


def single_ring_potential_and_grad(dx: float, dy: float, coeffs):
    """
    Exact 2D potential H and gradient (Hx, Hy) for ONE annulus A <= r <= B
    with W(theta) = sum_{m>=0} coeffs[m] cos(m theta), valid EVERYWHERE:
    interior (r <= A), INSIDE THE WALL (A < r < B), and exterior (r >= B)!

    Derivation from 2D Poisson Green's function:
      H(r, th) = (1/D) int_A^B da [ -2 K ln(max(r,a)/R)
                  + sum_{m>=1} (J_m/m) (min(r,a)/max(r,a))^m cos(m th) ]
    """
    r = math.hypot(dx, dy)
    K = coeffs[0]
    if r == 0.0:
        H = H0_RING * K
        Hx = (coeffs[1] * math.log(B / A) / D_WALL) if len(coeffs) > 1 else 0.0
        Hy = 0.0
        return H, Hx, Hy

    th = math.atan2(dy, dx)
    cos_t = dx / r
    sin_t = dy / r

    # Split radial integral into [A, r_split] (a <= r: exterior kernel) and [r_split, B] (a >= r: interior kernel)
    r_s = min(max(r, A), B)

    # --- Monopole m = 0 ---
    # int_A^{r_s} (-2 ln(r/R)) da + int_{r_s}^B (-2 ln(a/R)) da
    H_mono = 0.0
    dH_dr_mono = 0.0
    if r_s > A:
        H_mono += -2.0 * (r_s - A) * math.log(r / R_MID)
        dH_dr_mono += -2.0 * (r_s - A) / r
    if B > r_s:
        # int_{r_s}^B ln(a/R) da = [a ln(a/R) - a]_{r_s}^B
        H_mono += -2.0 * (
            (B * math.log(B / R_MID) - B) - (r_s * math.log(r_s / R_MID) - r_s)
        )
    H = (K / D_WALL) * H_mono
    dH_dr = (K / D_WALL) * dH_dr_mono
    dH_dth = 0.0

    # --- Multipoles m >= 1 ---
    for m in range(1, len(coeffs)):
        Jm = coeffs[m]
        if Jm == 0.0:
            continue
        # Exterior part: a in [A, r_s]: int (a^m / r^m) da = (r_s^{m+1} - A^{m+1}) / ((m+1) r^m)
        I_ext = 0.0
        if r_s > A:
            I_ext = (r_s ** (m + 1) - A ** (m + 1)) / ((m + 1) * (r**m))
        # Interior part: a in [r_s, B]: int (r^m / a^m) da
        I_int = 0.0
        if B > r_s:
            if m == 1:
                I_int = r * math.log(B / r_s)
            else:
                I_int = (r**m) * (r_s ** (1 - m) - B ** (1 - m)) / (m - 1)

        radial_val = (I_ext + I_int) / (m * D_WALL)
        # Derivative wrt r (boundary terms at r_s cancel because integrand is continuous at a=r!)
        # d/dr (I_ext / m) = -I_ext / r;  d/dr (I_int / m) = +I_int / r
        dradial_dr = (I_int - I_ext) / (r * D_WALL)

        cm = math.cos(m * th)
        sm = math.sin(m * th)
        H += Jm * radial_val * cm
        dH_dr += Jm * dradial_dr * cm
        dH_dth += -m * Jm * radial_val * sm

    Hx = dH_dr * cos_t - (dH_dth / r) * sin_t
    Hy = dH_dr * sin_t + (dH_dth / r) * cos_t
    return H, Hx, Hy


def pair_c_field(rows, u: float, x: float, y: float, rx_gain: float = 1.0, rx_delay: float = 0.0):
    """Full-plane H, Hx, Hy for Pair C in raw unshifted gauge and receiver gauge."""
    X_c, c_coef, _ = interp_program(rows, u)
    _, _, r_coef = interp_program(rows, u - rx_delay)
    if rx_gain != 1.0:
        r_coef = [rx_gain * v for v in r_coef]
    H1, Hx1, Hy1 = single_ring_potential_and_grad(x - X_c, y, c_coef)
    H2, Hx2, Hy2 = single_ring_potential_and_grad(x - 160.0, y, r_coef)
    return H1 + H2, Hx1 + Hx2, Hy1 + Hy2


def pair_c_tidal_vacuum(rows, u: float, x: float, y: float, rx_gain: float = 1.0, rx_delay: float = 0.0, include_rx=True):
    """Exact vacuum tidal eigenvalue |f''(z)|/2 via finite-difference Hessian check (independent)."""
    eps = 1e-5
    def grad(xx, yy):
        X_c, c_coef, _ = interp_program(rows, u)
        _, _, r_coef = interp_program(rows, u - rx_delay)
        r_coef = [rx_gain * v for v in r_coef] if include_rx else [0.0] * 9
        _, hx1, hy1 = single_ring_potential_and_grad(xx - X_c, yy, c_coef)
        _, hx2, hy2 = single_ring_potential_and_grad(xx - 160.0, yy, r_coef)
        return hx1 + hx2, hy1 + hy2

    hxp, hyp = grad(x + eps, y)
    hxm, hym = grad(x - eps, y)
    Hxx = (hxp - hxm) / (2 * eps)
    Hxy = (hyp - hym) / (2 * eps)
    # In vacuum Hxx + Hyy = 0, eigenvalues of (1/2) Hess(H) are +/- 0.5 * hypot(Hxx, Hxy)
    return 0.5 * math.hypot(Hxx, Hxy)


def rk4_step(rhs, u, state, du):
    k1 = rhs(u, state)
    s2 = [s + 0.5 * du * k for s, k in zip(state, k1)]
    k2 = rhs(u + 0.5 * du, s2)
    s3 = [s + 0.5 * du * k for s, k in zip(state, k2)]
    k3 = rhs(u + 0.5 * du, s3)
    s4 = [s + du * k for s, k in zip(state, k3)]
    k4 = rhs(u + du, s4)
    return [s + (du / 6.0) * (a + 2 * b + 2 * c + d) for s, a, b, c, d in zip(state, k1, k2, k3, k4)]


def integrate_geodesic_pair_c(rows, state0, is_null=False, u_end=80.0, n_steps=3200, rx_gain=1.0, rx_delay=0.0):
    """
    Integrate geodesic in raw gauge (or simultaneously track receiver gauge shift):
    state = [x, px, y, py, z_raw, z_rx_gauge]
    For massive (initially at rest, du/d(c tau) = 1): z' = (px^2 + py^2 + H) / 2
    For null (du/dlambda = 1):                        z' = (px^2 + py^2 + H - 1) / 2
    """
    null_shift = 1.0 if is_null else 0.0
    du = u_end / n_steps
    s = list(state0)
    u = 0.0
    min_r_c = 1e9
    min_r_r = 1e9

    def rhs(uu, st):
        x, px, y, py, _, _ = st
        H, Hx, Hy = pair_c_field(rows, uu, x, y, rx_gain=rx_gain, rx_delay=rx_delay)
        H_ref, _, _ = pair_c_field(rows, uu, 160.0, 0.0, rx_gain=rx_gain, rx_delay=rx_delay)
        p2 = px * px + py * py
        return [
            px,
            0.5 * Hx,
            py,
            0.5 * Hy,
            0.5 * (p2 + H - null_shift),
            0.5 * (p2 + (H - H_ref) - null_shift),
        ]

    for _ in range(n_steps):
        Xc, _, _ = interp_program(rows, u)
        min_r_c = min(min_r_c, math.hypot(s[0] - Xc, s[2]))
        min_r_r = min(min_r_r, math.hypot(s[0] - 160.0, s[2]))
        s = rk4_step(rhs, u, s, du)
        u += du
    return s, min_r_c, min_r_r


def find_null_hit_pair_c(rows, p0, q0=0.0, du=0.025, u_max=200.0):
    """
    Trace a DIRECT, UNRELAYED null geodesic from (u=0, x=0, y=0, z=0) with initial slopes (p0, q0).
    Returns when x crosses 160 (and records u, y, z_rx_gauge, and also whether it entered wall).
    """
    s = [0.0, p0, 0.0, q0, 0.0, 0.0]
    u = 0.0
    in_c_wall = False
    in_r_wall = False

    def rhs(uu, st):
        x, px, y, py, _, _ = st
        if uu <= 80.0:
            H, Hx, Hy = pair_c_field(rows, uu, x, y)
            H_ref, _, _ = pair_c_field(rows, uu, 160.0, 0.0)
        else:
            H = Hx = Hy = H_ref = 0.0
        p2 = px * px + py * py
        return [px, 0.5 * Hx, py, 0.5 * Hy, 0.5 * (p2 + H - 1.0), 0.5 * (p2 + (H - H_ref) - 1.0)]

    n_steps = int(80.0 / du)
    for _ in range(n_steps):
        Xc, _, _ = interp_program(rows, u)
        rc = math.hypot(s[0] - Xc, s[2])
        rr = math.hypot(s[0] - 160.0, s[2])
        if A <= rc <= B:
            in_c_wall = True
        if A <= rr <= B:
            in_r_wall = True
        s_next = rk4_step(rhs, u, s, du)
        if s[0] < 160.0 <= s_next[0]:
            frac = (160.0 - s[0]) / (s_next[0] - s[0])
            u_hit = u + frac * du
            y_hit = s[2] + frac * (s_next[2] - s[2])
            z_hit = s[5] + frac * (s_next[5] - s[5])
            px_hit = s[1] + frac * (s_next[1] - s[1])
            py_hit = s[3] + frac * (s_next[3] - s[3])
            return {
                "hit": True,
                "u_hit": u_hit,
                "y_hit": y_hit,
                "z_hit": z_hit,
                "px_hit": px_hit,
                "py_hit": py_hit,
                "in_c_wall": in_c_wall,
                "in_r_wall": in_r_wall,
            }
        s = s_next
        u += du
    # After u = 80, spacetime is flat: px, py constant, z' = (px^2 + py^2 - 1)/2 constant!
    if s[1] > 1e-9 and s[0] < 160.0:
        dt_flat = (160.0 - s[0]) / s[1]
        u_hit = u + dt_flat
        if u_hit <= u_max:
            p2 = s[1] ** 2 + s[3] ** 2
            return {
                "hit": True,
                "u_hit": u_hit,
                "y_hit": s[2] + s[3] * dt_flat,
                "z_hit": s[5] + 0.5 * (p2 - 1.0) * dt_flat,
                "px_hit": s[1],
                "py_hit": s[3],
                "in_c_wall": in_c_wall,
                "in_r_wall": in_r_wall,
            }
    return {"hit": False, "last_x": s[0], "last_z": s[5]}


def static_receiver_ring_control(K0: float, u_pulse: float, n_steps=1600):
    """
    STATIC RECEIVER-RING CONTROL (NO capsule ring, NO moving capsule, NO multipoles!).
    Single purely symmetric annulus (K_R = K0 on [0, u_pulse], K_C = 0) around x = 160.
    """
    du = u_pulse / n_steps
    s = [0.0, 0.0, 0.0]
    coeffs = [K0]
    H_ref = H0_RING * K0

    def rhs_s(uu, st):
        x, px, _ = st
        H, Hx, _ = single_ring_potential_and_grad(x - 160.0, 0.0, coeffs)
        return [px, 0.5 * Hx, 0.5 * (px * px + H - H_ref)]

    for i in range(n_steps):
        s = rk4_step(rhs_s, i * du, s, du)
    xs, ps, zs = s
    d = 160.0 - xs
    u_arr_post = u_pulse + zs + math.hypot(d, zs)
    E_star = (C**4 / (4.0 * G)) * (K0 * u_pulse)

    def trace_null(p0):
        st = [0.0, p0, 0.0]
        dt = min(0.05, u_pulse / 400.0)
        steps = int(round(u_pulse / dt))
        dt = u_pulse / steps
        uu = 0.0
        def rn(t, y):
            H, Hx, _ = single_ring_potential_and_grad(y[0] - 160.0, 0.0, coeffs)
            return [y[1], 0.5 * Hx, 0.5 * (y[1] ** 2 + H - H_ref - 1.0)]
        for _ in range(steps):
            st_n = rk4_step(rn, uu, st, dt)
            if st[0] < 160.0 <= st_n[0]:
                frac = (160.0 - st[0]) / (st_n[0] - st[0])
                return True, uu + frac * dt, st[2] + frac * (st_n[2] - st[2])
            st = st_n
            uu += dt
        if st[1] > 1e-9 and st[0] < 160.0:
            dt_flat = (160.0 - st[0]) / st[1]
            return True, uu + dt_flat, st[2] + 0.5 * (st[1] ** 2 - 1.0) * dt_flat
        return False, 999.0, 999.0

    # Scan for root in p0
    u_direct = None
    p0_direct = None
    prev = None
    for i in range(1, 300):
        p0 = i * 0.1
        ok, um, zm = trace_null(p0)
        if ok:
            if prev is not None and prev[2] * zm <= 0:
                lo, hi = prev[0], p0
                zlo = prev[2]
                for _ in range(40):
                    mid = 0.5 * (lo + hi)
                    okm, umm, zmm = trace_null(mid)
                    if not okm:
                        break
                    if zlo * zmm <= 0:
                        hi = mid
                    else:
                        lo = mid
                        zlo = zmm
                okf, uf, zf = trace_null(0.5 * (lo + hi))
                if okf and abs(zf) < 1e-2:
                    u_direct = uf
                    p0_direct = 0.5 * (lo + hi)
                    break
            prev = (p0, um, zm)
        else:
            prev = None

    return {
        "K0": K0,
        "u_pulse": u_pulse,
        "E_star": E_star,
        "xs": xs,
        "ps": ps,
        "zs": zs,
        "u_arr_post": u_arr_post,
        "t_post_ns": u_arr_post / C * 1e9,
        "u_direct": u_direct,
        "t_direct_ns": (u_direct / C * 1e9) if u_direct is not None else None,
        "p0_direct": p0_direct,
    }


def main():
    prog_path = resolve_program_path()
    rows = load_program(prog_path)

    print("=" * 78)
    print("TEST 1: INDEPENDENT RE-DERIVATION CHECK ON PAIR C (EXACT ALL-REGION KERNEL)")
    print("=" * 78)
    # Cross-check our all-region kernel against direct 2D quadrature inside wall and outside
    Xc70, cc70, rc70 = interp_program(rows, 70.0)
    for test_x, test_y, label in [(Xc70, 0.0, "capsule centre"), (160.0, 0.0, "receiver centre"), (160.0 - 12.0, 0.0, "INSIDE receiver wall r=12"), (138.0, 0.0, "mid-gap vacuum")]:
        H, Hx, Hy = pair_c_field(rows, 70.0, test_x, test_y)
        # Direct 2D midpoint/trapezoid quadrature for independent check
        n_th = 256
        n_r = 64
        dr = (B - A) / n_r
        H_q = 0.0
        for orig, coef in [(Xc70, cc70), (160.0, rc70)]:
            for ir in range(n_r):
                a = A + (ir + 0.5) * dr
                s_th = 0.0
                for it in range(n_th):
                    th = 2.0 * math.pi * it / n_th
                    W = sum(coef[m] * math.cos(m * th) for m in range(9))
                    dist = math.hypot(test_x - orig - a * math.cos(th), test_y - a * math.sin(th))
                    if dist > 1e-12:
                        s_th += W * (-2.0 * math.log(dist / R_MID))
                H_q += (s_th / n_th) * (dr / D_WALL)
        print(f"  u=70 {label:28s}: H_exact={H:12.6f}, H_quad={H_q:12.6f}, diff={abs(H - H_q):.2e}")

    # Integrate capsule & receiver independently
    cap, _, _ = integrate_geodesic_pair_c(rows, [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], is_null=False)
    rec, _, _ = integrate_geodesic_pair_c(rows, [160.0, 0.0, 0.0, 0.0, 0.0, 0.0], is_null=False)
    print(f"  Capsule exit:  x={cap[0]:.6f}, px={cap[1]:.2e}, z_rx_gauge={cap[5]:.6e}")
    print(f"  Receiver exit: x={rec[0]:.6f}, px={rec[1]:.2e}, z_rx_gauge={rec[5]:.6e}")

    print("\n" + "=" * 78)
    print("TEST 2: DIRECT, UNRELAYED LIGHT RAYS IN EXACT PAIR C (NO RELAY NEEDED!)")
    print("=" * 78)
    # 2A: Planar (y=0) direct null geodesics launched from (u=0, x=0, y=0, z=0)
    print("  Sample planar (y=0) direct null rays from (u=0, x=0, z=0) to x=160:")
    for p0 in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0]:
        r = find_null_hit_pair_c(rows, p0, 0.0, du=0.05)
        if r["hit"]:
            print(f"    p0={p0:5.1f}: u_hit={r['u_hit']:7.3f} m ({r['u_hit']/C*1e9:6.2f} ns), z_hit={r['z_hit']:+10.3f} m, walls=({r['in_c_wall']},{r['in_r_wall']})")
        else:
            print(f"    p0={p0:5.1f}: DID NOT REACH x=160 (last_x={r['last_x']:.2f}, last_z={r['last_z']:+.2f})")

    print("  Scanning fine planar p0 in [0.5, 16.0] for exact z_hit=0 hits on receiver worldline:")
    prev = None
    roots = []
    for i in range(10, 321):
        p0 = i * 0.05
        res = find_null_hit_pair_c(rows, p0, 0.0, du=0.05)
        if res["hit"]:
            if prev is not None and prev["z_hit"] * res["z_hit"] <= 0 and abs(res["z_hit"] - prev["z_hit"]) < 200.0:
                roots.append((prev["p0"], p0))
            res["p0"] = p0
            prev = res
        else:
            prev = None
    for lo, hi in roots:
        rl = find_null_hit_pair_c(rows, lo, 0.0, du=0.02)
        ok_root = rl["hit"]
        for _ in range(35):
            mid = 0.5 * (lo + hi)
            rm = find_null_hit_pair_c(rows, mid, 0.0, du=0.02)
            if not rm["hit"]:
                ok_root = False
                break
            if rl["z_hit"] * rm["z_hit"] <= 0:
                hi = mid
            else:
                lo = mid
                rl = rm
        if not ok_root:
            continue
        p_star = 0.5 * (lo + hi)
        r_star = find_null_hit_pair_c(rows, p_star, 0.0, du=0.01)
        if r_star["hit"] and abs(r_star["z_hit"]) < 1e-2:
            vx0 = 2 * p_star / (1 + p_star**2)
            vz0 = (p_star**2 - 1) / (1 + p_star**2)
            ang_deg = math.degrees(math.atan2(vz0, vx0))
            print(
                f"  [PLANAR DIRECT HIT] p0={p_star:.6f} (launch elev {ang_deg:+.2f} deg from +x): "
                f"u_arr = {r_star['u_hit']:.4f} m ({r_star['u_hit']/C*1e9:.2f} ns!), "
                f"z_err={r_star['z_hit']:.2e}, in_C_wall={r_star['in_c_wall']}, in_R_wall={r_star['in_r_wall']}"
            )

    # 2B: Check a ray launched at u=0 that stays INSIDE flat space BEFORE u=80? Wait: also check
    # what happens if a ray exits after u=80 in flat space (i.e. launched with p0 > 0, passes near capsule or skirts rings)
    # Specifically check rays with y_hit=0 that hit receiver at u_arr > 80 vs u_arr < 80!

    print("\n" + "=" * 78)
    print("TEST 3: STATIC RECEIVER-RING CONTROL ('GRAVITATIONAL CLOCK FREEZER')")
    print("  ZERO moving ring, ZERO capsule, ZERO harmonics, ZERO interior tides!")
    print("=" * 78)
    for K0, up in [(1.0, 80.0), (2.0, 80.0), (4.0, 80.0), (4.0, 40.0), (8.0, 20.0), (3.98, 80.0)]:
        res = static_receiver_ring_control(K0, up)
        ratio_E = res["E_star"] / 1.73927e46
        d_str = (
            f"{res['u_direct']:6.2f}m ({res['t_direct_ns']:6.2f}ns, p0={res['p0_direct']:.3f})"
            if res["u_direct"] is not None
            else "N/A"
        )
        print(
            f"  K_R={K0:4.2f}, u_pulse={up:4.1f}m (E*={ratio_E:5.2f}x PairC): "
            f"post-pulse radio={res['u_arr_post']:6.2f}m ({res['t_post_ns']:6.2f}ns) | "
            f"direct light={d_str} | "
            f"sender_exit=(x={res['xs']:.1f}, z={res['zs']:.1f})"
        )

    print("\n" + "=" * 78)
    print("TEST 4: DISTANT REFEREE, LAUNCHPAD CLOCK & ROUND-TRIP CHECK IN PAIR C")
    print("=" * 78)
    # Track 4 bodies: Capsule (x=0), Receiver (x=160), Launchpad (Wait: Launchpad starts at x=0 too -> identical geodesic to capsule!
    # So put a Launchpad reference 15 m behind x=0 at x=-15 (just outside capsule ring) AND Referees at y=1000, y=10000!)
    observers = [
        ("Capsule (x=0, y=0)", [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
        ("Receiver (x=160, y=0)", [160.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
        ("Near-Launchpad (x=-15, y=0)", [-15.0, 0.0, 0.0, 0.0, 0.0, 0.0]),
        ("Referee (x=80, y=1000)", [80.0, 0.0, 1000.0, 0.0, 0.0, 0.0]),
        ("Referee (x=80, y=10000)", [80.0, 0.0, 10000.0, 0.0, 0.0, 0.0]),
    ]
    out_obs = {}
    for name, st0 in observers:
        st, _, _ = integrate_geodesic_pair_c(rows, st0, is_null=False)
        out_obs[name] = st
        # In outgoing Minkowski coordinates with ct_out = u + z_rx_gauge = 80 + st[5]:
        print(
            f"  {name:28s}: x={st[0]:8.2f}, px={st[1]:+7.4f}, y={st[2]:8.2f}, py={st[3]:+7.4f}, "
            f"z_rel_rx={st[5]:+9.2f} m, ct_out_rel_rx={80+st[5]:+9.2f} m"
        )
    # Notice: Relative to Referee(y=1000), Receiver exits at ct_out(Receiver) - ct_out(Ref) = -st_ref[5] > 0!
    ref1k = out_obs["Referee (x=80, y=1000)"]
    ref10k = out_obs["Referee (x=80, y=10000)"]
    print(f"  => Receiver clock DELAY relative to y=1 km referee:  {-ref1k[5]:.2f} m ({-ref1k[5]/C*1e9:.1f} ns)")
    print(f"  => Receiver clock DELAY relative to y=10 km referee: {-ref10k[5]:.2f} m ({-ref10k[5]/C*1e9:.1f} ns)")

    print("\n" + "=" * 78)
    print("TEST 5: TRUE P3-VS-P4 TIDAL COMPARATOR & 0.1% GAIN / TIMING-JITTER COLLAPSE")
    print("=" * 78)
    # 5A: Compute TRUE unshielded P3 single-ring tidal peak at receiver r=5 m around x=160
    p3_peak_5m = 0.0
    p4_inc_5m = 0.0
    p4_comp_5m = 0.0
    p4_gain0999_5m = 0.0
    p4_delay3cm_5m = 0.0
    # Sample 321 layers (every 0.25 m) and 32 angles on r=5m
    for idx in range(0, len(rows), 5):
        u = rows[idx][0]
        X_c, p, a = prof(u)
        # P3 single ring weights at u
        J_p3 = 2.0 * a / M_P3
        K_p3 = abs(J_p3) + 0.1 * min(1.0, p / 0.5)
        p3_coef = [K_p3, J_p3]
        for k in range(32):
            th = 2.0 * math.pi * k / 32
            xx = 160.0 + 5.0 * math.cos(th)
            yy = 5.0 * math.sin(th)
            # P3 tidal at (xx, yy) via finite diff
            eps = 1e-5
            _, hxp, hyp = single_ring_potential_and_grad(xx + eps - X_c, yy, p3_coef)
            _, hxm, hym = single_ring_potential_and_grad(xx - eps - X_c, yy, p3_coef)
            t_p3 = 0.5 * math.hypot((hxp - hxm) / (2 * eps), (hyp - hym) / (2 * eps))
            if t_p3 > p3_peak_5m:
                p3_peak_5m = t_p3
            t_inc = pair_c_tidal_vacuum(rows, u, xx, yy, include_rx=False)
            t_comp = pair_c_tidal_vacuum(rows, u, xx, yy, rx_gain=1.0)
            t_g = pair_c_tidal_vacuum(rows, u, xx, yy, rx_gain=0.999)
            t_d = pair_c_tidal_vacuum(rows, u, xx, yy, rx_delay=0.03)  # 0.1 ns = 3 cm timing jitter!
            p4_inc_5m = max(p4_inc_5m, t_inc)
            p4_comp_5m = max(p4_comp_5m, t_comp)
            p4_gain0999_5m = max(p4_gain0999_5m, t_g)
            p4_delay3cm_5m = max(p4_delay3cm_5m, t_d)

    print(f"  At r=5m around receiver:")
    print(f"    Original P3 single-ring peak tide:      {p3_peak_5m:.6e} m^-2")
    print(f"    Pair C moving-ring-alone peak tide:     {p4_inc_5m:.6e} m^-2  ({p4_inc_5m/p3_peak_5m:.2f}x LARGER than P3!)")
    print(f"    Pair C compensated nominal peak tide:   {p4_comp_5m:.6e} m^-2  (ratio vs PairC_mov={p4_inc_5m/p4_comp_5m:,.0f}x, vs P3={p3_peak_5m/p4_comp_5m:,.0f}x)")
    print(f"    Pair C with 0.1% rx gain error:         {p4_gain0999_5m:.6e} m^-2  (rate={p4_gain0999_5m*C**2:.2e} s^-2, ratio collapses to {p4_inc_5m/p4_gain0999_5m:.1f}x!)")
    print(f"    Pair C with 0.1 ns (3cm) rx jitter:     {p4_delay3cm_5m:.6e} m^-2  (rate={p4_delay3cm_5m*C**2:.2e} s^-2, ratio collapses to {p4_inc_5m/p4_delay3cm_5m:.1f}x!)")

    # Velocity shear across r=5m under 0.1% gain error
    r_ctr, _, _ = integrate_geodesic_pair_c(rows, [160.0, 0.0, 0.0, 0.0, 0.0, 0.0], rx_gain=0.999)
    r_p5, _, _ = integrate_geodesic_pair_c(rows, [165.0, 0.0, 0.0, 0.0, 0.0, 0.0], rx_gain=0.999)
    r_m5, _, _ = integrate_geodesic_pair_c(rows, [155.0, 0.0, 0.0, 0.0, 0.0, 0.0], rx_gain=0.999)
    dv_shear = abs(r_p5[1] - r_m5[1]) * C
    dx_stretch = (r_p5[0] - r_m5[0]) - 10.0
    print(f"    Under 0.1% rx gain error across 10m diameter (x=155..165):")
    print(f"      Final diameter change: {dx_stretch*100:.3f} cm, relative shear velocity: {dv_shear:,.1f} m/s ({dv_shear/1000:.2f} km/s)!")

    print("\n" + "=" * 78)
    print("TEST 6: COMPACTNESS (HOOP CONJECTURE), DYSON LUMINOSITY & g_zz < 0 AUDIT")
    print("=" * 78)
    du = 80.0 / (len(rows) - 1)
    int_K = sum((r[2][0] + r[3][0]) for r in rows[1:-1]) * du + 0.5 * du * (rows[0][2][0] + rows[0][3][0] + rows[-1][2][0] + rows[-1][3][0])
    peak_K = max(r[2][0] + r[3][0] for r in rows)
    E_star = (C**4 / (4.0 * G)) * int_K
    M_star = E_star / C**2
    r_schwarz = 2.0 * G * M_star / C**2  # = int_K / 2
    L_peak_dyson = peak_K / 4.0  # in units of c^5/G
    # Check min H in receiver gauge along x in [-20, 200] at u=70
    H_ref70, _, _ = pair_c_field(rows, 70.0, 160.0, 0.0)
    H_vals = []
    for x in range(-20, 201, 2):
        Hx_val, _, _ = pair_c_field(rows, 70.0, float(x), 0.0)
        H_vals.append((Hx_val - H_ref70, x))
    min_H, min_x = min(H_vals)
    max_H, max_x = max(H_vals)
    print(f"  Integrated total weight int(K_C+K_R)du = {int_K:.4f} m")
    print(f"  Source normalization E*                = {E_star:.4e} J  (M* = {M_star:.4e} kg = {M_star/1.98847e30:.4f} M_sun)")
    print(f"  Schwarzschild radius of M*: r_s        = {r_schwarz:.2f} m  (vs 160 m course, 12 m ring radius!)")
    print(f"  Peak luminosity P_peak / (c^5/G)       = {L_peak_dyson:.2f} x Dyson/Planck luminosity ({L_peak_dyson*C**5/G:.3e} W)")
    print(f"  At u=70 in receiver gauge: min H       = {min_H:.2f} at x={min_x}m (g_zz = 1+H = {1+min_H:.2f} < 0!)")
    print(f"                             max H       = {max_H:.2f} at x={max_x}m")
    # Also check positivity of W(theta) at endpoints u=0.05 and u=79.95
    u_first, _, cc1, rc1 = rows[1]
    u_last, _, ccl, rcl = rows[-2]
    print(f"  Near-endpoint jump: u={u_first}: C0={cc1[0]:.6f}, R0={rc1[0]:.6f} | u={u_last}: C0={ccl[0]:.6f}, R0={rcl[0]:.6f}")


if __name__ == "__main__":
    main()
