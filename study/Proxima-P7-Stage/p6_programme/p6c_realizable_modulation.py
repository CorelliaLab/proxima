#!/usr/bin/env python3
"""
Proxima P6C — Physically Realizable Gravitational Source Modulation.

Addresses Astra's key engineering finding from Proxima-Crosscheck.py: the
independent-snapshot Volume VI phased-array schedule required teleporting up to
7.53 kg between adjacent stations in 0.417 s and deleted inactive mass from the
gravitational field.

Evaluates four physically conserved source-modulation architectures on equal
footing (bore radius R_bore = 0.08 m, inner station radius R_min = 0.12 m,
pocket radius r_p = 0.02 m, barrier radius r_b = 0.065 m, travel X: 0.20 -> 0.80 m
in T = 10 s, explicitly enforcing g_x(X_c) = 0 where applicable and honestly
including the gravity of ALL retracted or counter-moving masses):

1. Globally Coupled Smooth-LP Phased Array (Rate-Limited Fluid/Ballast):
   Maps the exact Smoothness (max mass transfer per step dM_max) vs Contrast
   Pareto curve under BOTH sum(M_k) <= 10 kg and strictly conserved sum(M_k) = 10 kg,
   and computes Galinstan/mercury volumetric pumping flow rates.
2. Conserved Radial-Iris / Symmetric 6-Piston Fixed-Station Array:
   Zero mass ever leaves its station; 6 symmetric radial tungsten pistons per
   station move purely radially between R_min = 0.12 m and R_max in {0.25, 0.35, 0.50} m
   (EXACT zero net linear and angular recoil; retracted-mass gravity fully included;
   exact 3D discrete 6-piston ripple verified).
3. Fixed-Radius Rotary & Bore-Clearing Tilted-Ring Modulation:
   Proves analytically and numerically that coaxial azimuthal rotation at fixed
   (x_k, R_s) cannot modulate the on-axis axial tide T_xx(x,0) at all, and evaluates
   orthogonal counter-tilted ring pairs constrained to clear the 8 cm bore (alpha <= 48.2 deg).
4. Counter-Balanced Translating 4-Ring Maxwell Carriage:
   10 kg 4-ring Maxwell carriage translating X: 0.20 -> 0.80 m with an equal 10 kg
   counterweight counter-translating X_cw = 1.00 - X at R_cw in {0.30, 0.45, 0.60} m
   (EXACT zero net linear momentum recoil; full counterweight gravity included).
"""
import csv
import math
import sys
from pathlib import Path
import numpy as np
from scipy import sparse
from scipy.interpolate import CubicSpline
from scipy.optimize import linprog, minimize

REF_DIR = Path(__file__).resolve().parents[1] / "reference"
sys.path.insert(0, str(REF_DIR))
import p6b_moving_tide_railway as rail  # noqa: E402

G = 6.67430e-11
R_MIN = 0.12
R_BORE = 0.08
R_POCKET = 0.02
R_BARRIER = 0.065
M_BUDGET = 10.0
T_TRAVEL = 10.0
OUT_DIR = Path(__file__).resolve().parent


def ring_unit_tensor_fast(x_ring, R_ring, pts_xrho, n_phi=64):
    """Vectorized 3D Newtonian gx, gr, Txx, Tyy, Tzz, Txy per 1 kg ring mass at pts_xrho."""
    pts = np.asarray(pts_xrho, dtype=float)
    px = pts[:, 0:1]  # (N, 1)
    pr = pts[:, 1:2]  # (N, 1)
    phi = np.arange(n_phi) * (2.0 * np.pi / n_phi)
    dm = 1.0 / n_phi

    rx = x_ring - px  # (N, 1)
    ry = R_ring * np.cos(phi)[None, :] - pr  # (N, n_phi)
    rz = R_ring * np.sin(phi)[None, :]       # (N, n_phi)
    r2 = rx * rx + ry * ry + rz * rz
    inv_r = 1.0 / np.sqrt(r2)
    inv_r3 = inv_r / r2
    inv_r5 = inv_r3 / r2

    s3 = np.sum(inv_r3, axis=1)
    gx = G * dm * np.sum(rx * inv_r3, axis=1)
    gr = G * dm * np.sum(ry * inv_r3, axis=1)
    Txx = G * dm * (3.0 * np.sum(rx * rx * inv_r5, axis=1) - s3)
    Tyy = G * dm * (3.0 * np.sum(ry * ry * inv_r5, axis=1) - s3)
    Tzz = G * dm * (3.0 * np.sum(rz * rz * inv_r5, axis=1) - s3)
    Txy = G * dm * np.sum(rx * ry * inv_r5, axis=1)
    return gx, gr, Txx, Tyy, Tzz, Txy


def eval_multi_ring_array(x_rings, R_rings, masses, pts_xrho):
    """Evaluate field & max tidal eigenvalue for coaxial rings with arbitrary individual radii."""
    n = len(pts_xrho)
    gx = np.zeros(n)
    gr = np.zeros(n)
    T_all = np.zeros((n, 3, 3))
    for xr, Rr, m in zip(x_rings, R_rings, masses):
        if m == 0.0:
            continue
        gxi, gri, txx, tyy, tzz, txy = ring_unit_tensor_fast(xr, Rr, pts_xrho)
        gx += m * gxi
        gr += m * gri
        T_all[:, 0, 0] += m * txx
        T_all[:, 1, 1] += m * tyy
        T_all[:, 2, 2] += m * tzz
        T_all[:, 0, 1] += m * txy
        T_all[:, 1, 0] += m * txy
    lam_max = np.array([np.max(np.abs(np.linalg.eigvalsh(T))) for T in T_all])
    return gx, gr, T_all, lam_max


def pocket_and_barrier_pts(X_c, r_p=R_POCKET, r_b=R_BARRIER):
    th = np.linspace(0.0, np.pi, 13)
    p_pts = [(X_c + r_p * math.cos(a), r_p * math.sin(a)) for a in th]
    p_pts.extend([
        (X_c, 0.0),
        (X_c + 0.5 * r_p, 0.5 * r_p),
        (X_c - 0.5 * r_p, 0.5 * r_p),
    ])
    b_pts = [(X_c + r_b * math.cos(a), r_b * math.sin(a)) for a in np.linspace(0.0, np.pi, 19)]
    return p_pts, b_pts


# -----------------------------------------------------------------------------
# 1. Globally Coupled Smooth-LP Phased Array (Fluid/Ballast Rate-Limited)
# -----------------------------------------------------------------------------
def solve_coupled_smooth_lp(
    x_stations,
    X_grid,
    dM_max,
    M_budget=M_BUDGET,
    T_bar_target=1.0e-7,
    exact_mass_conservation=False,
    enforce_gx_zero=True,
    bar_sign=-1.0,
):
    """
    Single globally coupled sparse LP across all J migration steps and K stations:
      Variables: [M_{0,0..K-1}, ..., M_{J-1,0..K-1}, d^+_{0,0..K-1}, ..., d^+_{J-2,0..K-1}, t_max]
      Minimize: t_max (worst-case pocket tide component over all J steps)
      Subject to:
        - |T_comp(p, j)| <= t_max for all pocket points p, all steps j
        - bar_sign * 0.5*(T_xx(X_j + r_b) + T_xx(X_j - r_b)) >= T_bar_target
        - sum_k M_{j,k} <= M_budget  (or == M_budget if exact_mass_conservation)
        - g_x(X_j, 0) == 0           (if enforce_gx_zero)
        - M_{j+1,k} - M_{j,k} <= d^+_{j,k},  d^+_{j,k} >= 0,  sum_k d^+_{j,k} <= dM_max
    """
    J = len(X_grid)
    K = len(x_stations)
    n_M = J * K
    n_d = (J - 1) * K
    idx_t = n_M + n_d
    n_var = n_M + n_d + 1
    S = 1e9

    c = np.zeros(n_var)
    c[idx_t] = 1.0

    rows_ub, cols_ub, vals_ub, b_ub = [], [], [], []
    rows_eq, cols_eq, vals_eq, b_eq = [], [], [], []
    r_ub = 0
    r_eq = 0

    for j, Xc in enumerate(X_grid):
        p_pts, _ = pocket_and_barrier_pts(Xc)
        n_p = len(p_pts)
        # Precompute unit matrices for step j
        A_Txx = np.zeros((n_p, K))
        A_Tyy = np.zeros((n_p, K))
        A_Tzz = np.zeros((n_p, K))
        A_Txy = np.zeros((n_p, K))
        A_gx = np.zeros(K)
        A_bar = np.zeros(K)
        bar_ends = [(Xc + R_BARRIER, 0.0), (Xc - R_BARRIER, 0.0)]
        for k, xs in enumerate(x_stations):
            _, _, txx, tyy, tzz, txy = ring_unit_tensor_fast(xs, R_MIN, p_pts)
            A_Txx[:, k] = txx
            A_Tyy[:, k] = tyy
            A_Tzz[:, k] = tzz
            A_Txy[:, k] = txy
            gxc, _, _, _, _, _ = ring_unit_tensor_fast(xs, R_MIN, [(Xc, 0.0)])
            A_gx[k] = gxc[0]
            _, _, bxx, _, _, _ = ring_unit_tensor_fast(xs, R_MIN, bar_ends)
            A_bar[k] = 0.5 * (bxx[0] + bxx[1])

        base_m = j * K
        # Pocket tide inequalities
        for M_mat in (A_Txx, A_Tyy, A_Tzz, A_Txy):
            for i_p in range(n_p):
                # +S*M_mat*m - t <= 0
                for k in range(K):
                    rows_ub.append(r_ub)
                    cols_ub.append(base_m + k)
                    vals_ub.append(S * M_mat[i_p, k])
                rows_ub.append(r_ub)
                cols_ub.append(idx_t)
                vals_ub.append(-1.0)
                b_ub.append(0.0)
                r_ub += 1
                # -S*M_mat*m - t <= 0
                for k in range(K):
                    rows_ub.append(r_ub)
                    cols_ub.append(base_m + k)
                    vals_ub.append(-S * M_mat[i_p, k])
                rows_ub.append(r_ub)
                cols_ub.append(idx_t)
                vals_ub.append(-1.0)
                b_ub.append(0.0)
                r_ub += 1

        # Barrier constraint: -bar_sign * S * A_bar @ m <= -S * T_bar_target
        for k in range(K):
            rows_ub.append(r_ub)
            cols_ub.append(base_m + k)
            vals_ub.append(-bar_sign * S * A_bar[k])
        b_ub.append(-S * T_bar_target)
        r_ub += 1

        # Mass budget constraint
        if exact_mass_conservation:
            for k in range(K):
                rows_eq.append(r_eq)
                cols_eq.append(base_m + k)
                vals_eq.append(1.0)
            b_eq.append(M_budget)
            r_eq += 1
        else:
            for k in range(K):
                rows_ub.append(r_ub)
                cols_ub.append(base_m + k)
                vals_ub.append(1.0)
            b_ub.append(M_budget)
            r_ub += 1

        # Exact g_x(X_c, 0) == 0 constraint
        if enforce_gx_zero:
            for k in range(K):
                rows_eq.append(r_eq)
                cols_eq.append(base_m + k)
                vals_eq.append(S * A_gx[k])
            b_eq.append(0.0)
            r_eq += 1

    # Smoothness / rate-limit constraints between adjacent steps
    for j in range(J - 1):
        b0 = j * K
        b1 = (j + 1) * K
        bd = n_M + j * K
        for k in range(K):
            # M_{j+1,k} - M_{j,k} - d^+_{j,k} <= 0
            rows_ub.extend([r_ub, r_ub, r_ub])
            cols_ub.extend([b1 + k, b0 + k, bd + k])
            vals_ub.extend([1.0, -1.0, -1.0])
            b_ub.append(0.0)
            r_ub += 1
        # sum_k d^+_{j,k} <= dM_max
        for k in range(K):
            rows_ub.append(r_ub)
            cols_ub.append(bd + k)
            vals_ub.append(1.0)
        b_ub.append(dM_max)
        r_ub += 1

    A_ub = sparse.csc_matrix((vals_ub, (rows_ub, cols_ub)), shape=(r_ub, n_var))
    b_ub_arr = np.array(b_ub)
    A_eq = sparse.csc_matrix((vals_eq, (rows_eq, cols_eq)), shape=(r_eq, n_var)) if r_eq > 0 else None
    b_eq_arr = np.array(b_eq) if r_eq > 0 else None
    bounds = [(0.0, M_budget)] * n_M + [(0.0, M_budget)] * n_d + [(0.0, None)]

    res = linprog(c, A_ub=A_ub, b_ub=b_ub_arr, A_eq=A_eq, b_eq=b_eq_arr, bounds=bounds, method="highs")
    if not res.success:
        return None

    M_sched = res.x[:n_M].reshape(J, K)
    # Evaluate exact worst-case pocket tide, barrier tide, contrast, gx, and actual max positive jump
    p_max_list, b_max_list, b_min_list, c_list, gx_list = [], [], [], [], []
    for j, Xc in enumerate(X_grid):
        p_pts, b_pts = pocket_and_barrier_pts(Xc)
        gx_c, _, _, _ = eval_multi_ring_array(x_stations, np.full(K, R_MIN), M_sched[j], [(Xc, 0.0)])
        _, _, _, lam_p = eval_multi_ring_array(x_stations, np.full(K, R_MIN), M_sched[j], p_pts)
        _, _, _, lam_b = eval_multi_ring_array(x_stations, np.full(K, R_MIN), M_sched[j], b_pts)
        pm = float(np.max(lam_p))
        bm = float(np.max(lam_b))
        bmin = float(np.min(lam_b))
        p_max_list.append(pm)
        b_max_list.append(bm)
        b_min_list.append(bmin)
        c_list.append(bm / max(pm, 1e-30))
        gx_list.append(float(gx_c[0]))

    pos_jumps = np.maximum(0.0, np.diff(M_sched, axis=0)).sum(axis=1)
    return {
        "masses": M_sched,
        "max_pos_jump_kg": float(np.max(pos_jumps)),
        "mean_pos_jump_kg": float(np.mean(pos_jumps)),
        "min_contrast": float(np.min(c_list)),
        "mean_contrast": float(np.mean(c_list)),
        "max_pocket_E": float(np.max(p_max_list)) * 1e9,
        "min_barrier_max_E": float(np.min(b_max_list)) * 1e9,
        "max_abs_gx": float(np.max(np.abs(gx_list))),
        "M_used_max": float(np.max(M_sched.sum(axis=1))),
        "M_used_min": float(np.min(M_sched.sum(axis=1))),
    }


# -----------------------------------------------------------------------------
# 2. Conserved Radial-Iris / Symmetric Piston Fixed-Station Array
# -----------------------------------------------------------------------------
_IRIS_BANK_CACHE = {}


def get_cached_iris_splines(R_max, n_r=17):
    """
    Precompute translation-invariant CubicSplines over u = (R - R_MIN)/(R_max - R_MIN)
    for all relative offsets dx = x_station - X_c on the 0.025 m grid [-0.90, +0.90] m.
    Computed ONCE per R_max (~0.2 s) and reused across all 25 migration steps and m_station runs!
    """
    key = (round(R_max, 6), n_r)
    if key in _IRIS_BANK_CACHE:
        return _IRIS_BANK_CACHE[key]

    dx_grid = np.round(np.arange(-0.90, 0.9001, 0.025), 6)  # 73 offsets
    r_nodes = np.linspace(R_MIN, R_max, n_r)
    u_nodes = (r_nodes - R_MIN) / (R_max - R_MIN)
    p_pts0, _ = pocket_and_barrier_pts(0.0)
    bar_ends0 = [(+R_BARRIER, 0.0), (-R_BARRIER, 0.0)]
    n_p = len(p_pts0)
    n_dx = len(dx_grid)

    Txx = np.zeros((n_dx, n_r, n_p))
    Tyy = np.zeros((n_dx, n_r, n_p))
    Tzz = np.zeros((n_dx, n_r, n_p))
    Txy = np.zeros((n_dx, n_r, n_p))
    gx0 = np.zeros((n_dx, n_r))
    bxx = np.zeros((n_dx, n_r))

    for idx_d, dx in enumerate(dx_grid):
        for ir, Rr in enumerate(r_nodes):
            _, _, txx, tyy, tzz, txy = ring_unit_tensor_fast(dx, Rr, p_pts0, n_phi=48)
            Txx[idx_d, ir] = txx
            Tyy[idx_d, ir] = tyy
            Tzz[idx_d, ir] = tzz
            Txy[idx_d, ir] = txy
            gxc, _, _, _, _, _ = ring_unit_tensor_fast(dx, Rr, [(0.0, 0.0)], n_phi=48)
            gx0[idx_d, ir] = gxc[0]
            _, _, bx, _, _, _ = ring_unit_tensor_fast(dx, Rr, bar_ends0, n_phi=48)
            bxx[idx_d, ir] = 0.5 * (bx[0] + bx[1])

    bank = {
        "dx_grid": dx_grid,
        "u_nodes": u_nodes,
        "Txx_raw": Txx,
        "Tyy_raw": Tyy,
        "Tzz_raw": Tzz,
        "Txy_raw": Txy,
        "gx0_raw": gx0,
        "bxx_raw": bxx,
        "sp_Txx": CubicSpline(u_nodes, Txx, axis=1),
        "sp_Tyy": CubicSpline(u_nodes, Tyy, axis=1),
        "sp_Tzz": CubicSpline(u_nodes, Tzz, axis=1),
        "sp_Txy": CubicSpline(u_nodes, Txy, axis=1),
        "sp_gx0": CubicSpline(u_nodes, gx0, axis=1),
        "sp_bxx": CubicSpline(u_nodes, bxx, axis=1),
    }
    _IRIS_BANK_CACHE[key] = bank
    return bank


def optimize_radial_iris_track(x_stations, X_grid, m_station, R_max, T_bar_target, dr_max_step=0.12):
    """
    Optimize continuous conserved radial positions R_k(X_j) in [R_MIN, R_max] for K fixed
    stations, each holding FIXED conserved mass m_station (ZERO mass transfer between stations,
    ZERO net linear/angular recoil, retracted-mass gravity at R_max FULLY INCLUDED!).
    """
    K = len(x_stations)
    J = len(X_grid)
    bank = get_cached_iris_splines(R_max)
    dx_grid = bank["dx_grid"]
    u_nodes = bank["u_nodes"]
    n_seg = len(u_nodes) - 1

    def offset_indices(Xc):
        dxs = np.round(x_stations - Xc, 6)
        idx = np.searchsorted(dx_grid, dxs)
        idx = np.clip(idx, 0, len(dx_grid) - 1)
        assert np.max(np.abs(dx_grid[idx] - dxs)) < 1e-5
        return idx

    def lp_warm_start(Xc, forced_sign=None):
        oi = offset_indices(Xc)
        Txx_b = bank["Txx_raw"][oi]
        Tyy_b = bank["Tyy_raw"][oi]
        Tzz_b = bank["Tzz_raw"][oi]
        Txy_b = bank["Txy_raw"][oi]
        gx0_b = bank["gx0_raw"][oi]
        bxx_b = bank["bxx_raw"][oi]

        dTxx = m_station * (Txx_b[:, 0, :] - Txx_b[:, -1, :]).T
        dTyy = m_station * (Tyy_b[:, 0, :] - Tyy_b[:, -1, :]).T
        dTzz = m_station * (Tzz_b[:, 0, :] - Tzz_b[:, -1, :]).T
        dTxy = m_station * (Txy_b[:, 0, :] - Txy_b[:, -1, :]).T
        bTxx = m_station * np.sum(Txx_b[:, -1, :], axis=0)
        bTyy = m_station * np.sum(Tyy_b[:, -1, :], axis=0)
        bTzz = m_station * np.sum(Tzz_b[:, -1, :], axis=0)
        bTxy = m_station * np.sum(Txy_b[:, -1, :], axis=0)
        dgx = m_station * (gx0_b[:, 0] - gx0_b[:, -1])
        bgx = m_station * np.sum(gx0_b[:, -1])
        dbar = m_station * (bxx_b[:, 0] - bxx_b[:, -1])
        bbar = m_station * np.sum(bxx_b[:, -1])

        S = 1e9
        n_p = dTxx.shape[0]
        c_lp = np.zeros(K + 1)
        c_lp[K] = 1.0
        A_list, b_list = [], []
        for dM, b0 in [(dTxx, bTxx), (dTyy, bTyy), (dTzz, bTzz), (dTxy, bTxy)]:
            A_list.append(np.hstack([S * dM, -np.ones((n_p, 1))]))
            b_list.append(-S * b0)
            A_list.append(np.hstack([-S * dM, -np.ones((n_p, 1))]))
            b_list.append(S * b0)
        signs = [forced_sign] if forced_sign is not None else (+1.0, -1.0)
        best_w, best_val, best_sign = np.zeros(K), 1e30, signs[0]
        for bsgn in signs:
            row_b = np.zeros((1, K + 1))
            row_b[0, :K] = -bsgn * S * dbar
            A_ub = np.vstack(A_list + [row_b])
            b_ub = np.concatenate(b_list + [np.array([-S * T_bar_target + bsgn * S * bbar])])
            A_eq = np.zeros((1, K + 1))
            A_eq[0, :K] = S * dgx
            b_eq = np.array([-S * bgx])
            res_lp = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, 1.0)] * K + [(0.0, None)], method="highs")
            if res_lp.success and res_lp.x[K] < best_val:
                best_val = res_lp.x[K]
                best_w = res_lp.x[:K]
                best_sign = bsgn
        inv3 = (1.0 - best_w) / (R_max**3) + best_w / (R_MIN**3)
        return np.clip(inv3 ** (-1.0 / 3.0), R_MIN, R_max), best_sign

    # Pick consistent barrier sign from mid-track X_c = 0.50 m
    _, locked_bar_sign = lp_warm_start(0.50, forced_sign=None)

    def solve_step(Xc, R_init, R_prev=None):
        oi = offset_indices(Xc)
        S_E = 1e9  # convert s^-2 (and m/s^2) to Eotvos-scaled units
        c_Txx = bank["sp_Txx"].c[:, :, oi, :] * (m_station * S_E)  # (4, n_seg, K, n_p)
        c_Tyy = bank["sp_Tyy"].c[:, :, oi, :] * (m_station * S_E)
        c_Tzz = bank["sp_Tzz"].c[:, :, oi, :] * (m_station * S_E)
        c_Txy = bank["sp_Txy"].c[:, :, oi, :] * (m_station * S_E)
        c_gx0 = bank["sp_gx0"].c[:, :, oi] * (m_station * S_E)     # (4, n_seg, K)
        c_bxx = bank["sp_bxx"].c[:, :, oi] * (m_station * S_E)
        k_idx = np.arange(K)
        T_bar_E = T_bar_target * S_E
        u_prev = (R_prev - R_MIN) / (R_max - R_MIN) if R_prev is not None else None

        def obj_and_grad(u):
            idx = np.clip(np.searchsorted(u_nodes, u, side="right") - 1, 0, n_seg - 1)
            du = u - u_nodes[idx]
            du2 = du * du
            du3 = du2 * du

            def eval1(c_arr):
                cc = c_arr[:, idx, k_idx]  # (4, K)
                val = float(np.sum(cc[0] * du3 + cc[1] * du2 + cc[2] * du + cc[3]))
                der = 3.0 * cc[0] * du2 + 2.0 * cc[1] * du + cc[2]  # (K,)
                return val, der

            def eval2(c_arr):
                cc = c_arr[:, idx, k_idx, :]  # (4, K, n_p)
                val = np.sum(cc[0] * du3[:, None] + cc[1] * du2[:, None] + cc[2] * du[:, None] + cc[3], axis=0)
                der = 3.0 * cc[0] * du2[:, None] + 2.0 * cc[1] * du[:, None] + cc[2]  # (K, n_p)
                return val, der

            txx, dtxx = eval2(c_Txx)
            tyy, dtyy = eval2(c_Tyy)
            tzz, dtzz = eval2(c_Tzz)
            txy, dtxy = eval2(c_Txy)
            gx_E, dgx_E = eval1(c_gx0)
            bar_E, dbar_E = eval1(c_bxx)

            # C^infty Frobenius soft-max across pocket sample points (beta = 2.0)
            f2 = txx * txx + tyy * tyy + tzz * tzz + 2.0 * txy * txy
            v = np.sqrt(f2 + 1e-8)
            vmax = float(np.max(v))
            ex = np.exp(2.0 * (v - vmax))
            ex_sum = float(np.sum(ex))
            smax = vmax + 0.5 * math.log(ex_sum / len(v))
            w = ex / ex_sum  # softmax weights (n_p,)

            wv = w / v  # (n_p,)
            grad = (
                dtxx @ (wv * txx)
                + dtyy @ (wv * tyy)
                + dtzz @ (wv * tzz)
                + 2.0 * (dtxy @ (wv * txy))
            )

            loss = smax
            shortfall = T_bar_E - locked_bar_sign * bar_E
            if shortfall > 0.0:
                loss += 60.0 * shortfall * shortfall
                grad += (-120.0 * shortfall * locked_bar_sign) * dbar_E

            loss += 800.0 * gx_E * gx_E
            grad += (1600.0 * gx_E) * dgx_E

            # Mild retraction preference far from pocket + mild temporal smoothness
            loss += 0.005 * float(np.mean((1.0 - u) ** 2))
            grad += (-0.01 / K) * (1.0 - u)
            if u_prev is not None:
                loss += 0.08 * float(np.mean((u - u_prev) ** 2))
                grad += (0.16 / K) * (u - u_prev)

            return loss, grad

        u0 = np.clip((R_init - R_MIN) / (R_max - R_MIN), 0.0, 1.0)
        if u_prev is not None:
            du_lim = dr_max_step / (R_max - R_MIN)
            bnds = [(max(0.0, u_prev[k] - du_lim), min(1.0, u_prev[k] + du_lim)) for k in range(K)]
            u0 = np.clip(u0, [b[0] for b in bnds], [b[1] for b in bnds])
        else:
            bnds = [(0.0, 1.0)] * K

        res = minimize(obj_and_grad, u0, jac=True, method="L-BFGS-B", bounds=bnds, options={"maxiter": 250, "ftol": 1e-12, "gtol": 1e-8})
        return R_MIN + res.x * (R_max - R_MIN)

    R_sched = np.full((J, K), R_max)
    for j, Xc in enumerate(X_grid):
        if j == 0:
            R0, _ = lp_warm_start(Xc, forced_sign=locked_bar_sign)
            R_sched[j] = solve_step(Xc, R0, None)
        else:
            R_shift = np.interp(x_stations - (X_grid[j] - X_grid[j - 1]), x_stations, R_sched[j - 1], left=R_max, right=R_max)
            R_sched[j] = solve_step(Xc, R_shift, R_sched[j - 1])

    # Exact direct evaluation (zero spline approximation error!) across all 25 migration steps
    masses = np.full(K, m_station)
    p_maxs, b_maxs, b_mins, contrasts, gxs = [], [], [], [], []
    for j, Xc in enumerate(X_grid):
        p_pts, b_pts = pocket_and_barrier_pts(Xc)
        gx_c, _, _, _ = eval_multi_ring_array(x_stations, R_sched[j], masses, [(Xc, 0.0)])
        _, _, _, lam_p = eval_multi_ring_array(x_stations, R_sched[j], masses, p_pts)
        _, _, _, lam_b = eval_multi_ring_array(x_stations, R_sched[j], masses, b_pts)
        pm = float(np.max(lam_p))
        bm = float(np.max(lam_b))
        bmin = float(np.min(lam_b))
        p_maxs.append(pm)
        b_maxs.append(bm)
        b_mins.append(bmin)
        contrasts.append(bm / max(pm, 1e-30))
        gxs.append(float(gx_c[0]))

    dt = T_TRAVEL / (J - 1)
    dR_dt = np.diff(R_sched, axis=0) / dt
    d2R_dt2 = np.diff(R_sched, n=2, axis=0) / (dt**2)
    v_max = float(np.max(np.abs(dR_dt)))
    a_max = float(np.max(np.abs(d2R_dt2)))
    F_max_station = m_station * a_max
    P_max_station = float(np.max(np.abs(m_station * d2R_dt2 * 0.5 * (dR_dt[:-1] + dR_dt[1:]))))

    return {
        "R_sched": R_sched,
        "m_station": m_station,
        "M_installed": K * m_station,
        "R_max": R_max,
        "min_contrast": float(np.min(contrasts)),
        "mean_contrast": float(np.mean(contrasts)),
        "max_pocket_E": float(np.max(p_maxs)) * 1e9,
        "min_barrier_E": float(np.min(b_maxs)) * 1e9,
        "mean_barrier_E": float(np.mean(b_maxs)) * 1e9,
        "max_abs_gx": float(np.max(np.abs(gxs))),
        "v_max_m_s": v_max,
        "a_max_m_s2": a_max,
        "F_max_N": F_max_station,
        "P_max_W": P_max_station,
        "contrasts": np.array(contrasts),
        "p_maxs_E": np.array(p_maxs) * 1e9,
        "b_maxs_E": np.array(b_maxs) * 1e9,
    }


def verify_discrete_6_piston_ripple(x_stations, R_vec, m_station, Xc=0.50, n_pistons=6):
    """Compare continuous coaxial rings vs N discrete radial tungsten blocks at theta_m = 2*pi*m/N."""
    # Sample 3D points on pocket sphere surface (including azimuthal angles phi = 0 and pi/N)
    pts_3d = []
    for theta in np.linspace(0.0, np.pi, 7):
        for phi in np.linspace(0.0, 2.0 * np.pi, 12, endpoint=False):
            pts_3d.append((
                Xc + R_POCKET * math.cos(theta),
                R_POCKET * math.sin(theta) * math.cos(phi),
                R_POCKET * math.sin(theta) * math.sin(phi),
            ))
    pts_3d = np.array(pts_3d)
    # Continuous rings (n_phi=64) vs discrete pistons (n_phi=n_pistons)
    def eval_3d(n_seg):
        seg_phi = np.arange(n_seg) * (2.0 * np.pi / n_seg)
        T_all = np.zeros((len(pts_3d), 3, 3))
        for xs, Rr in zip(x_stations, R_vec):
            dm = m_station / n_seg
            rx = xs - pts_3d[:, 0:1]
            ry = Rr * np.cos(seg_phi)[None, :] - pts_3d[:, 1:2]
            rz = Rr * np.sin(seg_phi)[None, :] - pts_3d[:, 2:3]
            r2 = rx * rx + ry * ry + rz * rz
            inv_r3 = 1.0 / (r2 * np.sqrt(r2))
            inv_r5 = inv_r3 / r2
            s3 = np.sum(inv_r3, axis=1)
            T_all[:, 0, 0] += G * dm * (3.0 * np.sum(rx * rx * inv_r5, axis=1) - s3)
            T_all[:, 1, 1] += G * dm * (3.0 * np.sum(ry * ry * inv_r5, axis=1) - s3)
            T_all[:, 2, 2] += G * dm * (3.0 * np.sum(rz * rz * inv_r5, axis=1) - s3)
            T_all[:, 0, 1] += G * dm * (3.0 * np.sum(rx * ry * inv_r5, axis=1))
            T_all[:, 0, 2] += G * dm * (3.0 * np.sum(rx * rz * inv_r5, axis=1))
            T_all[:, 1, 2] += G * dm * (3.0 * np.sum(ry * rz * inv_r5, axis=1))
        T_all[:, 1, 0] = T_all[:, 0, 1]
        T_all[:, 2, 0] = T_all[:, 0, 2]
        T_all[:, 2, 1] = T_all[:, 1, 2]
        return np.array([np.max(np.abs(np.linalg.eigvalsh(T))) for T in T_all])

    lam_cont = eval_3d(64)
    lam_disc = eval_3d(n_pistons)
    max_cont = float(np.max(lam_cont))
    max_disc = float(np.max(lam_disc))
    rel_diff = float(np.max(np.abs(lam_disc - lam_cont)) / max(max_cont, 1e-30))
    return max_cont * 1e9, max_disc * 1e9, rel_diff


# -----------------------------------------------------------------------------
# 3. Fixed-Radius Rotary & Bore-Clearing Tilted-Ring Modulation (Honest Bounds)
# -----------------------------------------------------------------------------
def evaluate_rotary_and_tilted_rings(x_stations, Xc=0.50, m_station=1.0):
    """
    Tests:
    (3A) Coaxial azimuthal rotation of quadrupole/eccentric mass rings at fixed (x_k, R_MIN):
         Analytically verifies on-axis T_xx(x, 0) invariance (exact zero modulation of T_xx!).
    (3B) Orthogonal counter-tilted ring pairs at fixed (x_k, R_MIN), tilt angle alpha_k
         bounded by bore clearance R_MIN * cos(alpha_max) = R_BORE => alpha_max = 48.19 deg.
         Each station has half mass tilted by +alpha_k in x-y and half by +alpha_k in x-z
         (preserving axisymmetry of T_yy = T_zz on axis while axially spreading the ring!).
    """
    # 3A: Direct numerical verification of azimuthal-rotation invariance on the x-axis
    # Put 2 point masses m/2 at (x_s, R_MIN cos(phi0), R_MIN sin(phi0)) and opposite, vary phi0
    xs_t = 0.45
    txx_vals = []
    tyy_vals = []
    for phi0 in np.linspace(0.0, np.pi, 9):
        T = np.zeros((3, 3))
        for ang in (phi0, phi0 + np.pi):
            dr = np.array([xs_t - Xc, R_MIN * math.cos(ang), R_MIN * math.sin(ang)])
            r = float(np.linalg.norm(dr))
            T += G * (m_station / 2.0) * (3.0 * np.outer(dr, dr) / r**5 - np.eye(3) / r**3)
        txx_vals.append(T[0, 0])
        tyy_vals.append(T[1, 1])
    txx_span = float(np.max(txx_vals) - np.min(txx_vals))
    tyy_span = float(np.max(tyy_vals) - np.min(tyy_vals))

    # 3B: Bore-clearing vs collision-free orthogonal counter-tilted ring pairs at each station
    alpha_bore = math.acos(R_BORE / R_MIN)    # 48.1897 deg (clears 8 cm bore, but sweeps +-8.94 cm axially -> collides across 3.5 stations!)
    pitch = float(x_stations[1] - x_stations[0])  # 0.05 m
    alpha_coll = math.asin(0.5 * pitch / R_MIN)   # 12.0247 deg (strictly collision-free for 5 cm station pitch!)
    K = len(x_stations)
    p_pts, b_pts = pocket_and_barrier_pts(Xc)

    def tilted_pair_T(xs, alpha, pts_xrho, n_phi=48):
        """Orthogonal pair of rings tilted by alpha in (x,y) and (x,z) planes (mass 0.5 each)."""
        phi = np.arange(n_phi) * (2.0 * np.pi / n_phi)
        pts = np.asarray(pts_xrho)
        T_all = np.zeros((len(pts), 3, 3))
        gx = np.zeros(len(pts))
        ca, sa = math.cos(alpha), math.sin(alpha)
        configs_ring = [
            (R_MIN * sa * np.cos(phi), R_MIN * ca * np.cos(phi), R_MIN * np.sin(phi)),
            (R_MIN * sa * np.cos(phi), R_MIN * np.sin(phi), R_MIN * ca * np.cos(phi)),
        ]
        dm = 0.5 / n_phi
        for dxr, dyr, dzr in configs_ring:
            rx = (xs + dxr[None, :]) - pts[:, 0:1]
            ry = dyr[None, :] - pts[:, 1:2]
            rz = dzr[None, :] - 0.0
            r2 = rx * rx + ry * ry + rz * rz
            inv_r3 = 1.0 / (r2 * np.sqrt(r2))
            inv_r5 = inv_r3 / r2
            s3 = np.sum(inv_r3, axis=1)
            gx += G * dm * np.sum(rx * inv_r3, axis=1)
            T_all[:, 0, 0] += G * dm * (3.0 * np.sum(rx * rx * inv_r5, axis=1) - s3)
            T_all[:, 1, 1] += G * dm * (3.0 * np.sum(ry * ry * inv_r5, axis=1) - s3)
            T_all[:, 2, 2] += G * dm * (3.0 * np.sum(rz * rz * inv_r5, axis=1) - s3)
            T_all[:, 0, 1] += G * dm * (3.0 * np.sum(rx * ry * inv_r5, axis=1))
        T_all[:, 1, 0] = T_all[:, 0, 1]
        return gx, T_all

    _, T0_ref = tilted_pair_T(0.50, 0.0, [(0.50, 0.0)])
    _, Tc_ref = tilted_pair_T(0.50, alpha_coll, [(0.50, 0.0)])
    _, Tb_ref = tilted_pair_T(0.50, alpha_bore, [(0.50, 0.0)])
    ratio_coll = float(Tc_ref[0, 0, 0] / T0_ref[0, 0, 0])
    ratio_bore = float(Tb_ref[0, 0, 0] / T0_ref[0, 0, 0])

    # Optimize collision-free tilt alpha_k in [0, alpha_coll] using fast CubicSpline
    n_p = len(p_pts)
    n_b = len(b_pts)
    u_a_nodes = np.linspace(0.0, 1.0, 11)
    Tp_bank = np.zeros((K, len(u_a_nodes), n_p, 4))
    Tb_bank = np.zeros((K, len(u_a_nodes), n_b, 4))
    for k, xs in enumerate(x_stations):
        for ia, ua in enumerate(u_a_nodes):
            al = ua * alpha_coll
            _, tp = tilted_pair_T(xs, al, p_pts, n_phi=36)
            _, tb = tilted_pair_T(xs, al, b_pts, n_phi=36)
            Tp_bank[k, ia, :, 0] = tp[:, 0, 0]
            Tp_bank[k, ia, :, 1] = tp[:, 1, 1]
            Tp_bank[k, ia, :, 2] = tp[:, 2, 2]
            Tp_bank[k, ia, :, 3] = tp[:, 0, 1]
            Tb_bank[k, ia, :, 0] = tb[:, 0, 0]
            Tb_bank[k, ia, :, 1] = tb[:, 1, 1]
            Tb_bank[k, ia, :, 2] = tb[:, 2, 2]
            Tb_bank[k, ia, :, 3] = tb[:, 0, 1]

    sp_Tp = CubicSpline(u_a_nodes, m_station * Tp_bank, axis=1)
    sp_Tb = CubicSpline(u_a_nodes, m_station * Tb_bank, axis=1)
    k_idx = np.arange(K)

    def eval_tilts_fast(u):
        idx = np.clip(np.searchsorted(u_a_nodes, u, side="right") - 1, 0, len(u_a_nodes) - 2)
        du = u - u_a_nodes[idx]
        du2, du3 = du * du, du * du * du
        cp = sp_Tp.c[:, idx, k_idx, :, :]
        tp = np.sum(cp[0] * du3[:, None, None] + cp[1] * du2[:, None, None] + cp[2] * du[:, None, None] + cp[3], axis=0)
        cb = sp_Tb.c[:, idx, k_idx, :, :]
        tb = np.sum(cb[0] * du3[:, None, None] + cb[1] * du2[:, None, None] + cb[2] * du[:, None, None] + cb[3], axis=0)

        def max_lam(arr):
            tr = 0.5 * (arr[:, 0] + arr[:, 1])
            rad = np.hypot(0.5 * (arr[:, 0] - arr[:, 1]), arr[:, 3])
            return np.maximum(np.maximum(np.abs(tr + rad), np.abs(tr - rad)), np.abs(arr[:, 2]))

        return max_lam(tp), max_lam(tb)

    def eval_tilts_exact(u, amax):
        alphas = u * amax
        Tp = np.zeros((n_p, 3, 3))
        Tb = np.zeros((n_b, 3, 3))
        for xs, al in zip(x_stations, alphas):
            _, tpi = tilted_pair_T(xs, al, p_pts, n_phi=36)
            _, tbi = tilted_pair_T(xs, al, b_pts, n_phi=36)
            Tp += m_station * tpi
            Tb += m_station * tbi
        lp = np.array([np.max(np.abs(np.linalg.eigvalsh(T))) for T in Tp])
        lb = np.array([np.max(np.abs(np.linalg.eigvalsh(T))) for T in Tb])
        return lp, lb

    def obj_tilt(u):
        lp, lb = eval_tilts_fast(u)
        bm = float(np.max(lb)) * 1e9
        pm = float(np.max(lp)) * 1e9
        pen = 50.0 * max(0.0, 5.0 - bm) ** 2
        return -(bm / max(pm, 1e-6)) + pen

    best_res = None
    for init_mode in ("near_flat", "near_tilted"):
        dist = np.abs(x_stations - Xc)
        u0 = np.where(dist < 0.08, 0.0 if init_mode == "near_flat" else 1.0, 1.0 if init_mode == "near_flat" else 0.0)
        res = minimize(obj_tilt, u0, method="L-BFGS-B", bounds=[(0.0, 1.0)] * K, options={"maxiter": 100})
        if best_res is None or res.fun < best_res.fun:
            best_res = res

    lp_t, lb_t = eval_tilts_exact(best_res.x, alpha_coll)
    tilt_p_E = float(np.max(lp_t)) * 1e9
    tilt_b_max_E = float(np.max(lb_t)) * 1e9
    tilt_b_min_E = float(np.min(lb_t)) * 1e9
    tilt_contrast = tilt_b_max_E / max(tilt_p_E, 1e-12)
    tilt_cmin = tilt_b_min_E / max(tilt_p_E, 1e-12)

    return {
        "txx_rot_span": txx_span,
        "tyy_rot_span_E": tyy_span * 1e9,
        "alpha_coll_deg": math.degrees(alpha_coll),
        "alpha_bore_deg": math.degrees(alpha_bore),
        "ratio_coll": ratio_coll,
        "ratio_bore": ratio_bore,
        "tilted_pocket_max_E": tilt_p_E,
        "tilted_barrier_max_E": tilt_b_max_E,
        "tilted_barrier_min_E": tilt_b_min_E,
        "tilted_contrast": tilt_contrast,
        "tilted_cmin": tilt_cmin,
    }


# -----------------------------------------------------------------------------
# 4. Counter-Balanced Translating 4-Ring Maxwell Carriage (ZERO Linear Recoil)
# -----------------------------------------------------------------------------
def evaluate_counterbalanced_maxwell(X_grid, R_cw_list=(0.30, 0.45, 0.60)):
    """
    Translating 4-ring Maxwell carriage (M_active = 10 kg at R_s = 0.12 m, X in [0.20, 0.80] m)
    paired with an equal-mass M_cw = 10 kg counterweight moving oppositely along X_cw = 1.00 - X
    (EXACT zero net linear momentum recoil at every instant!).

    Compares:
      (a) Single outer counterweight ring of 10 kg at R_cw,
      (b) Matched outer 4-ring Maxwell counterweight of 10 kg at R_cw (scaled d1, d2 to R_cw).
    Also computes peak force, power, and reaction torque for a smooth Hann-profile 10 s transit.
    """
    d1, d2, m1_u, m2_u = rail.solve_maxwell_4ring(R_MIN)
    m_act = np.array([M_BUDGET * m2_u, M_BUDGET * m1_u, M_BUDGET * m1_u, M_BUDGET * m2_u])

    # Hann-profile transit X(t) = 0.20 + 0.60 * [t/T - sin(2*pi*t/T)/(2*pi)]
    # v(t) = (0.60/T)*(1 - cos(2*pi*t/T)) -> v_max = 1.20/T = 0.12 m/s
    # a(t) = (0.60*2*pi/T^2)*sin(2*pi*t/T) -> a_max = 1.20*pi/T^2 = 0.0377 m/s^2
    v_max = 2.0 * 0.60 / T_TRAVEL
    a_max = 2.0 * math.pi * 0.60 / (T_TRAVEL**2)
    F_each = M_BUDGET * a_max
    # Max mechanical power P(t) = M * v(t) * a(t), peak of (1-cos u)*sin u is 3*sqrt(3)/4 = 1.2990
    P_each = M_BUDGET * (0.60 / T_TRAVEL) * a_max * (3.0 * math.sqrt(3.0) / 4.0)

    results = []
    for cw_type in ("single_ring", "maxwell4_cw"):
        for R_cw in R_cw_list:
            p_maxs, b_maxs, contrasts, gxs = [], [], [], []
            for Xc in X_grid:
                X_cw = 1.00 - Xc
                p_pts, b_pts = pocket_and_barrier_pts(Xc)
                x_a = [Xc - d2, Xc - d1, Xc + d1, Xc + d2]
                R_a = [R_MIN] * 4
                if cw_type == "single_ring":
                    x_c = [X_cw]
                    R_c = [R_cw]
                    m_c = [M_BUDGET]
                else:
                    d1c, d2c, m1c, m2c = rail.solve_maxwell_4ring(R_cw)
                    x_c = [X_cw - d2c, X_cw - d1c, X_cw + d1c, X_cw + d2c]
                    R_c = [R_cw] * 4
                    m_c = [M_BUDGET * m2c, M_BUDGET * m1c, M_BUDGET * m1c, M_BUDGET * m2c]

                x_all = x_a + x_c
                R_all = R_a + R_c
                m_all = list(m_act) + m_c

                gx_c, _, _, _ = eval_multi_ring_array(x_all, R_all, m_all, [(Xc, 0.0)])
                _, _, _, lam_p = eval_multi_ring_array(x_all, R_all, m_all, p_pts)
                _, _, _, lam_b = eval_multi_ring_array(x_all, R_all, m_all, b_pts)
                pm = float(np.max(lam_p))
                bm = float(np.max(lam_b))
                p_maxs.append(pm * 1e9)
                b_maxs.append(bm * 1e9)
                contrasts.append(bm / max(pm, 1e-30))
                gxs.append(float(gx_c[0]))

            results.append({
                "cw_type": cw_type,
                "R_cw_m": R_cw,
                "min_contrast": float(np.min(contrasts)),
                "mean_contrast": float(np.mean(contrasts)),
                "max_contrast": float(np.max(contrasts)),
                "max_pocket_E": float(np.max(p_maxs)),
                "min_barrier_E": float(np.min(b_maxs)),
                "max_abs_gx": float(np.max(np.abs(gxs))),
                "v_max_m_s": v_max,
                "a_max_m_s2": a_max,
                "F_each_N": F_each,
                "P_each_W": P_each,
                "contrasts": np.array(contrasts),
            })
    return results


def main():
    x_stations = np.linspace(-0.10, 1.10, 25)
    X_grid = np.linspace(0.20, 0.80, 25)
    dt_step = T_TRAVEL / (len(X_grid) - 1)  # 0.41667 s

    print("=" * 88)
    print("P6C — PHYSICALLY REALIZABLE GRAVITATIONAL SOURCE MODULATION")
    print("=" * 88)

    # -------------------------------------------------------------------------
    # Architecture 1: Coupled Smooth-LP Phased Array
    # -------------------------------------------------------------------------
    print("\n[1] ARCHITECTURE 1 — GLOBALLY COUPLED SMOOTH-LP PHASED ARRAY (RATE-LIMITED FLUID/BALLAST)")
    print("    (25 fixed stations at R_s=0.12 m, X: 0.20->0.80 m in 10 s, exact g_x(X_c) = 0 enforced)")
    print(f"  {'Mode':24s} | {'Tbar':>5s} | {'dM_lim':>6s} | {'dM_act':>6s} | {'C_min':>7s} | {'Pock_E':>7s} | {'Galinstan':>10s} | {'|gx|max':>9s}")
    lp_rows = []
    saved_lp_scheds = {}

    for mode_label, exact_cons, T_bar in [
        ("Flexible (sum M<=10)", False, 1.0e-7),
        ("Conserved (sum M=10)", True, 1.0e-7),
        ("Conserved (sum M=10)", True, 3.0e-8),
    ]:
        for dM_lim in [0.25, 0.50, 1.0, 2.0, 4.0, 10.0]:
            best = None
            for bsgn in (-1.0, +1.0):
                sol = solve_coupled_smooth_lp(
                    x_stations, X_grid, dM_lim, M_BUDGET, T_bar,
                    exact_mass_conservation=exact_cons, enforce_gx_zero=True, bar_sign=bsgn,
                )
                if sol is not None and (best is None or sol["min_contrast"] > best["min_contrast"]):
                    best = sol
            if best is None:
                print(f"  {mode_label:24s} | {T_bar*1e9:4.0f}E | {dM_lim:6.2f} | INFEASIBLE")
                lp_rows.append([mode_label, T_bar * 1e9, dM_lim, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan])
            else:
                # Galinstan density = 6440 kg/m^3 -> flow rate in mL/s
                flow_gal_mLs = (best["max_pos_jump_kg"] / 6440.0) / dt_step * 1e6
                print(
                    f"  {mode_label:24s} | {T_bar*1e9:4.0f}E | {dM_lim:6.2f} | {best['max_pos_jump_kg']:6.2f} | "
                    f"{best['min_contrast']:6.2f}x | {best['max_pocket_E']:7.2f} | {flow_gal_mLs:7.1f} mL/s | {best['max_abs_gx']:9.2e}"
                )
                lp_rows.append([
                    mode_label, T_bar * 1e9, dM_lim, best["max_pos_jump_kg"],
                    best["min_contrast"], best["mean_contrast"], best["max_pocket_E"],
                    flow_gal_mLs, best["max_abs_gx"],
                ])
                if exact_cons and abs(T_bar - 1.0e-7) < 1e-12 and dM_lim in (4.0, 10.0):
                    saved_lp_scheds[f"cons_100E_dM{dM_lim:.2f}"] = best["masses"]
                if exact_cons and abs(T_bar - 3.0e-8) < 1e-12 and dM_lim in (1.0, 2.0, 4.0):
                    saved_lp_scheds[f"cons_30E_dM{dM_lim:.2f}"] = best["masses"]

    with open(OUT_DIR / "p6c_smooth_lp_pareto.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mode", "T_bar_E", "dM_limit_kg", "dM_actual_kg", "contrast_min", "contrast_mean", "pocket_max_E", "galinstan_mL_s", "max_abs_gx"])
        w.writerows(lp_rows)

    # -------------------------------------------------------------------------
    # Architecture 2: Conserved Radial-Iris / 6-Piston Fixed-Station Array
    # -------------------------------------------------------------------------
    print("\n[2] ARCHITECTURE 2 — CONSERVED RADIAL-IRIS / SYMMETRIC 6-PISTON ARRAY")
    print("    (Zero mass transfer between stations, ZERO linear/angular recoil, retracted-mass gravity INCLUDED)")
    print(f"  {'m_st(kg)':>8s} | {'M_tot':>6s} | {'R_max':>5s} | {'Tbar':>5s} | {'C_min':>7s} | {'C_mean':>7s} | {'Pock_E':>7s} | {'Bar_E':>7s} | {'v_max':>6s} | {'F_max':>6s} | {'|gx|max':>9s}")
    iris_rows = []
    saved_iris = {}
    for m_st, R_max, T_bar, dr_lim in [
        (0.4, 0.35, 8.0e-9, 0.20),   # 10 kg total installed mass (same total mass as Maxwell!)
        (1.0, 0.25, 2.0e-8, 0.13),   # 25 kg installed, compact 13 cm stroke
        (1.0, 0.35, 2.0e-8, 0.20),   # 25 kg installed, 23 cm stroke
        (1.0, 0.50, 2.0e-8, 0.25),   # 25 kg installed, 38 cm stroke
        (2.0, 0.25, 4.0e-8, 0.13),   # 50 kg installed, compact 13 cm stroke, 40 E
        (2.0, 0.50, 6.0e-8, 0.25),   # 50 kg installed, 38 cm stroke, 60 E
    ]:
        res_i = optimize_radial_iris_track(x_stations, X_grid, m_st, R_max, T_bar, dr_max_step=dr_lim)
        print(
            f"  {m_st:8.1f} | {res_i['M_installed']:5.1f}k | {R_max:5.2f} | {T_bar*1e9:4.0f}E | "
            f"{res_i['min_contrast']:6.2f}x | {res_i['mean_contrast']:6.2f}x | {res_i['max_pocket_E']:7.2f} | "
            f"{res_i['mean_barrier_E']:7.2f} | {res_i['v_max_m_s']:6.3f} | {res_i['F_max_N']:6.3f} | {res_i['max_abs_gx']:9.2e}"
        )
        iris_rows.append([
            m_st, res_i["M_installed"], R_max, T_bar * 1e9, res_i["min_contrast"], res_i["mean_contrast"],
            res_i["max_pocket_E"], res_i["min_barrier_E"], res_i["mean_barrier_E"],
            res_i["v_max_m_s"], res_i["a_max_m_s2"], res_i["F_max_N"], res_i["P_max_W"], res_i["max_abs_gx"],
        ])
        key = f"iris_m{m_st:.1f}_R{R_max:.2f}"
        saved_iris[key] = res_i["R_sched"]

    with open(OUT_DIR / "p6c_radial_iris_summary.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "m_station_kg", "M_installed_kg", "R_max_m", "T_bar_target_E", "contrast_min", "contrast_mean",
            "pocket_max_E", "barrier_min_E", "barrier_mean_E", "v_max_m_s", "a_max_m_s2", "F_max_N", "P_max_W", "max_abs_gx",
        ])
        w.writerows(iris_rows)

    # Verify discrete 6-piston vs continuous ring 3D ripple on benchmark iris (m=2.0 kg, R_max=0.50 m, X=0.50 m)
    p_cont, p_6p, rel_6p = verify_discrete_6_piston_ripple(x_stations, saved_iris["iris_m2.0_R0.50"][12], 2.0, Xc=0.50, n_pistons=6)
    _, p_4p, rel_4p = verify_discrete_6_piston_ripple(x_stations, saved_iris["iris_m2.0_R0.50"][12], 2.0, Xc=0.50, n_pistons=4)
    print(f"  3D Discrete Piston Verification (m=2 kg/st, R_max=0.50 m, X=0.50 m, full pocket sphere):")
    print(f"    Continuous ring pocket max: {p_cont:.4f} E")
    print(f"    4-piston square iris max  : {p_4p:.4f} E  (max 3D relative ripple = {rel_4p:.2e})")
    print(f"    6-piston hex iris max     : {p_6p:.4f} E  (max 3D relative ripple = {rel_6p:.2e})")

    # -------------------------------------------------------------------------
    # Architecture 3: Fixed-Radius Rotary & Collision-Free Tilted Rings
    # -------------------------------------------------------------------------
    print("\n[3] ARCHITECTURE 3 — FIXED-RADIUS ROTARY & COLLISION-FREE TILTED RINGS (HONEST BOUNDS)")
    rot = evaluate_rotary_and_tilted_rings(x_stations, Xc=0.50, m_station=1.0)
    print(f"  3A Coaxial azimuthal rotation at fixed (x_k, R=0.12 m):")
    print(f"     On-axis T_xx modulation span = {rot['txx_rot_span']:.3e} s^-2 (EXACT ZERO theorem!)")
    print(f"     Transverse T_yy modulation   = {rot['tyy_rot_span_E']:.3f} E (adds transverse tide; cannot null T_xx)")
    print(f"  3B Collision-free orthogonal counter-tilted rings (pitch=5 cm => alpha_coll={rot['alpha_coll_deg']:.2f} deg; bore limit {rot['alpha_bore_deg']:.2f} deg collides across 3.5 stations!):")
    print(f"     Single-station T_xx(alpha_coll)/T_xx(0) = {rot['ratio_coll']:+.4f} (only {(1-rot['ratio_coll'])*100:.1f}% modulation without inter-station collision)")
    print(f"     Best collision-free 25-station contrast = {rot['tilted_contrast']:.2f}x (C_min={rot['tilted_cmin']:.2f}x, pocket={rot['tilted_pocket_max_E']:.2f} E, barrier={rot['tilted_barrier_max_E']:.2f} E)")

    # -------------------------------------------------------------------------
    # Architecture 4: Counter-Balanced Translating 4-Ring Maxwell Carriage
    # -------------------------------------------------------------------------
    print("\n[4] ARCHITECTURE 4 — COUNTER-BALANCED TRANSLATING 4-RING MAXWELL CARRIAGE (ZERO LINEAR RECOIL)")
    print("    (10 kg 4-ring Maxwell X: 0.20->0.80 m + 10 kg counterweight X_cw: 0.80->0.20 m, Hann profile 10 s)")
    cw_res = evaluate_counterbalanced_maxwell(X_grid, R_cw_list=(0.30, 0.45, 0.60))
    print(f"  {'CW Type':14s} | {'R_cw':>5s} | {'C_min':>7s} | {'C_mean':>7s} | {'C_max':>7s} | {'Pock_E':>7s} | {'Bar_E':>7s} | {'|gx|max':>9s} | {'F_each':>6s} | {'P_each':>6s}")
    cw_rows = []
    for r in cw_res:
        print(
            f"  {r['cw_type']:14s} | {r['R_cw_m']:5.2f} | {r['min_contrast']:6.2f}x | {r['mean_contrast']:6.2f}x | "
            f"{r['max_contrast']:6.2f}x | {r['max_pocket_E']:7.2f} | {r['min_barrier_E']:7.2f} | "
            f"{r['max_abs_gx']:9.2e} | {r['F_each_N']:5.3f}N | {r['P_each_W']:5.3f}W"
        )
        cw_rows.append([
            r["cw_type"], r["R_cw_m"], r["min_contrast"], r["mean_contrast"], r["max_contrast"],
            r["max_pocket_E"], r["min_barrier_E"], r["max_abs_gx"], r["v_max_m_s"], r["a_max_m_s2"],
            r["F_each_N"], r["P_each_W"],
        ])
    with open(OUT_DIR / "p6c_counterbalanced_maxwell.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "cw_type", "R_cw_m", "contrast_min", "contrast_mean", "contrast_max",
            "pocket_max_E", "barrier_min_E", "max_abs_gx", "v_max_m_s", "a_max_m_s2", "F_each_N", "P_each_W",
        ])
        w.writerows(cw_rows)

    # Save schedules for downstream Step 4 (confinement) & Step 5 (detectability) & Figures!
    np.savez(
        OUT_DIR / "p6c_schedules.npz",
        x_stations=x_stations,
        X_grid=X_grid,
        **saved_lp_scheds,
        **saved_iris,
    )
    print("\nSaved all schedules to p6c_schedules.npz and CSV summaries.")


if __name__ == "__main__":
    main()
