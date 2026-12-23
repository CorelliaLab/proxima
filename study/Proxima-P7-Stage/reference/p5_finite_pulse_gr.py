#!/usr/bin/env python3
"""
Proxima P5 — Conserved Finite-Pulse Linearized General Relativity Benchmark.

Reproduces Rätzel, Wilkens & Menzel (2016, New J. Phys. 18, 023009; 2017, Phys. Rev. D 95, 084008),
explicitly verifies covariant conservation / Lorenz gauge (d_mu hbar^{mu nu} = 0) including
emission and absorption endpoints, then constructs a conserved finite-source two-ring array
(P4 analogue with finite emitters, remnant mass, compensating counter-pulses for zero emitter
recoil, and finite recoiling absorbers) and compares VACUUM, IDLE (matched initial masses),
and ACTIVE histories across four weak-field scales epsilon in {1e-12, 1e-9, 1e-6, 1e-4}.

Units inside calculations: geometric length units s = c*t (metres), so c = 1, and
dimensionless metric perturbation scale kappa_E = G*E / c^4 (metres).
Signature: (-, +, +, +).
"""
import csv
import math
from pathlib import Path
import numpy as np

C = 299792458.0
G = 6.67430e-11
OUT_DIR = Path(__file__).resolve().parent


# -----------------------------------------------------------------------------
# Smooth C^2 pulse temporal profile: support on u in [0, L_p], integral = 1
# -----------------------------------------------------------------------------
def pulse_profile_smooth(u, L_p):
    """Normalized C^2 bump P(u) = (30/L_p) w^2 (1-w)^2 on w = u/L_p in [0,1]."""
    w = np.clip(u / L_p, 0.0, 1.0)
    val = (30.0 / L_p) * (w**2) * ((1.0 - w) ** 2)
    return np.where((u > 0.0) & (u < L_p), val, 0.0)


def pulse_cdf_smooth(u, L_p):
    """Exact integral int_0^u P(u') du' = 10 w^3 - 15 w^4 + 6 w^5 on [0,1]."""
    w = np.clip(u / L_p, 0.0, 1.0)
    return w**3 * (10.0 - 15.0 * w + 6.0 * w**2)


def pulse_profile_tophat(u, L_p):
    return np.where((u > 0.0) & (u < L_p), 1.0 / L_p, 0.0)


def pulse_cdf_tophat(u, L_p):
    return np.clip(u / L_p, 0.0, 1.0)


# -----------------------------------------------------------------------------
# Exact Retarded Linearized GR Metric for ONE Conserved Counter-Propagating
# Emitter + (+z and -z) Finite Pulses + Absorbers at z_e +- D
# -----------------------------------------------------------------------------
# Let a single emitter sit at (xe, ye, ze).
# Initial rest mass M_0 = m_ratio * (E_tot / c^2) (default m_ratio = 2.0, so remnant mass = E_tot/c^2 > 0).
# Starting at s_emit = ct_emit, it emits two symmetric pulses along +z and -z, each carrying energy E_half = E_tot / 2,
# with normalized temporal power profile f(tau) on tau in [0, L_p] (integral f(tau) dtau = 1).
# +z pulse travels from ze to za+ = ze + D and is absorbed by an absorber of initial mass M_a at za+.
# -z pulse travels from ze to za- = ze - D and is absorbed by an absorber of initial mass M_a at za-.
# Because emission is symmetric (+z and -z), emitter recoil is IDENTICALLY ZERO (no external support force!).
# At each absorber, absorbed energy dE(s) = E_half * F(s - s_emit - D) and absorbed momentum dp_z = +- dE / c
# enter bar{h}_{00} and bar{h}_{0z} (exact O(E) linearized conservation d_mu T^{mu nu} = 0 everywhere!).
#
# In geometric units (kappa_half = G * E_half / c^4, length in metres):
#   1) Retarded pulse integral (trace-free: h_{00}=h_{zz}=-h_{0z}=hp for +z; h_{00}=h_{zz}=+h_{0z}=hm for -z):
#      For +z pulse along z' in [ze, ze + D]:
#        hp(s, x, y, z) = 4 * kappa_half * int_{ze}^{ze+D} f(s - s_emit - (z' - ze) - sqrt(rho^2 + (z - z')^2)) / sqrt(rho^2 + (z - z')^2) dz'
#      Using Rätzel's exact substitution zeta = (z' - z) + sqrt(rho^2 + (z - z')^2), dz'/sqrt(...) = d(ln zeta):
#        Argument of f is: tau = (s - s_emit - (z - ze)) - zeta  = u_rel - zeta !
#        Wait: CHECK SIGN!
#          (z' - ze) + sqrt(rho^2 + (z - z')^2) = (z - ze) + (z' - z + sqrt(rho^2 + (z - z')^2)) = (z - ze) + zeta!
#        YES!! So tau = u_rel - zeta where u_rel = (s - s_emit) - (z - ze)!!
#        Integration limits in zeta:
#          zeta_0 = (ze - z) + sqrt(rho^2 + (z - ze)^2)
#          zeta_D = (ze + D - z) + sqrt(rho^2 + (z - ze - D)^2)
#        And f(u_rel - zeta) is nonzero ONLY for zeta in [u_rel - L_p, u_rel]!
#        So the exact integration interval is [z_lo, z_hi] = [max(zeta_0, u_rel - L_p), min(zeta_D, u_rel)]!
#        For TOP-HAT f = 1/L_p:
#          hp = (4 * kappa_half / L_p) * ln(z_hi / z_lo)   (EXACT CLOSED FORM — Rätzel 2016 Eq. (18)!!)
#        For SMOOTH C^2 f(tau): exact 24-pt Gauss-Legendre on [ln(z_lo), ln(z_hi)] (machine precision < 1e-14!!).

GL_X, GL_W = np.polynomial.legendre.leggauss(24)


def pulse_h_exact_one_way(s, rho, z, ze, D, s_emit, L_p, kappa_half, direction=+1, smooth=True):
    """
    Exact retarded metric scalar h_p for a single finite light pulse of energy kappa_half = G*E_half/c^4
    travelling along +z (direction=+1) from ze to ze+D, or along -z (direction=-1) from ze to ze-D.
    Works for scalar or numpy array inputs (s, rho, z).
    """
    # Map direction=-1 to direction=+1 via z_eff = direction * (z - ze)
    dz = direction * (z - ze)
    u_rel = (s - s_emit) - dz
    r0 = np.sqrt(rho * rho + dz * dz)
    rD = np.sqrt(rho * rho + (dz - D) ** 2)
    # Numerically stable zeta_0 = -dz + sqrt(rho^2 + dz^2) (avoid cancellation when dz > 0!)
    zeta_0 = np.where(dz >= 0.0, (rho * rho) / np.maximum(dz + r0, 1e-30), -dz + r0)
    dzD = dz - D
    zeta_D = np.where(dzD >= 0.0, (rho * rho) / np.maximum(dzD + rD, 1e-30), -dzD + rD)

    z_lo = np.maximum(zeta_0, u_rel - L_p)
    z_hi = np.minimum(zeta_D, u_rel)
    active = (z_hi > z_lo) & (z_lo > 0.0)

    if not smooth:
        out = np.zeros_like(np.broadcast_to(z_lo, np.broadcast(s, rho, z).shape), dtype=float)
        if np.any(active):
            out = np.where(active, (4.0 * kappa_half / L_p) * np.log(np.where(active, z_hi / np.maximum(z_lo, 1e-300), 1.0)), 0.0)
        return out

    # Smooth C^2 profile integrated via 24-pt Gauss-Legendre in xi = ln(zeta)
    shape = np.broadcast(s, rho, z).shape
    z_lo_b = np.broadcast_to(z_lo, shape)
    z_hi_b = np.broadcast_to(z_hi, shape)
    u_b = np.broadcast_to(u_rel, shape)
    act_b = np.broadcast_to(active, shape)
    out = np.zeros(shape, dtype=float)
    if not np.any(act_b):
        return out

    lo_a = np.log(z_lo_b[act_b])
    hi_a = np.log(z_hi_b[act_b])
    u_a = u_b[act_b]
    mid = 0.5 * (lo_a + hi_a)
    half = 0.5 * (hi_a - lo_a)
    # Shape: (n_active, 24)
    xi = mid[:, None] + half[:, None] * GL_X[None, :]
    zeta = np.exp(xi)
    tau = u_a[:, None] - zeta
    f_vals = pulse_profile_smooth(tau, L_p)
    integral = half * (f_vals @ GL_W)
    out[act_b] = 4.0 * kappa_half * integral
    return out


def pulse_icdf_smooth(u, L_p):
    """Exact integral int_0^u cdf(u') du' for the smooth C^2 profile (length units)."""
    w = np.clip(u / L_p, 0.0, 1.0)
    # int_0^w (10 t^3 - 15 t^4 + 6 t^5) dt = 2.5 w^4 - 3 w^5 + w^6; at w=1 equals 0.5!
    # For u > L_p, cdf = 1 so integral grows linearly as 0.5*L_p + (u - L_p) = u - 0.5*L_p
    in_part = L_p * (2.5 * w**4 - 3.0 * w**5 + w**6)
    return np.where(u <= 0.0, 0.0, np.where(u < L_p, in_part, u - 0.5 * L_p))


def pulse_icdf_tophat(u, L_p):
    return np.where(u <= 0.0, 0.0, np.where(u < L_p, 0.5 * u**2 / L_p, u - 0.5 * L_p))


def conserved_emitter_hbar(s, x, y, z, xe, ye, ze, D, s_emit, L_p, kappa_tot, m_ratio=2.0, m_abs_ratio=2.0, active=True, smooth=True):
    """
    Compute trace-reversed metric perturbation bar{h}_{mu nu} (components: 00, 0z, zz; all other bar{h}=0)
    for ONE fully conserved emitter + symmetric (+z, -z) pulses + two freely recoiling absorbers at ze +- D.

    Includes the exact O(kappa) linearized Liénard-Wiechert recoil dipole of each absorber:
      d/dt(M_a xi_+-) = +- E_half * F(t - s_a)  =>  M_a xi_+-(u) = +- E_half * I(u)
      bar{h}_{00}^{recoil,+-} = +- 4 * kappa_half * ((z - z_{a+-}) / r_{a+-}^3) * (I(u_ret) + r_{a+-} * F(u_ret))
    which guarantees exact Lorenz gauge d_mu bar{h}^{mu nu} = 0 EVERYWHERE, including inside and after
    the absorption shells, with absorber mass M_a canceling identically at O(kappa)!

    When active=False (IDLE control), E_pulse = 0 while initial rest masses M_0 = m_ratio * kappa_tot
    at ze and M_a = m_abs_ratio * kappa_tot at ze +- D remain IDENTICAL!
    """
    rho = np.hypot(x - xe, y - ye)
    r_e = np.sqrt(rho * rho + (z - ze) ** 2)
    dz_ap = z - (ze + D)
    dz_am = z - (ze - D)
    r_ap = np.sqrt(rho * rho + dz_ap * dz_ap)
    r_am = np.sqrt(rho * rho + dz_am * dz_am)

    kappa_half = 0.5 * kappa_tot
    cdf = pulse_cdf_smooth if smooth else pulse_cdf_tophat
    icdf = pulse_icdf_smooth if smooth else pulse_icdf_tophat

    if active:
        u_e = s - r_e - s_emit
        u_ap = s - r_ap - (s_emit + D)
        u_am = s - r_am - (s_emit + D)
        e_emit = (m_ratio * kappa_tot) - kappa_tot * cdf(u_e, L_p)
        F_ap = cdf(u_ap, L_p)
        F_am = cdf(u_am, L_p)
        I_ap = icdf(u_ap, L_p)
        I_am = icdf(u_am, L_p)
        de_ap = kappa_half * F_ap
        de_am = kappa_half * F_am
        e_ap = m_abs_ratio * kappa_tot + de_ap
        e_am = m_abs_ratio * kappa_tot + de_am
        # Exact linearized absorber recoil displacement + retarded velocity dipole in bar{h}_{00}:
        recoil_ap = +4.0 * kappa_half * (dz_ap / (r_ap**3)) * (I_ap + r_ap * F_ap)
        recoil_am = -4.0 * kappa_half * (dz_am / (r_am**3)) * (I_am + r_am * F_am)
        hp = pulse_h_exact_one_way(s, rho, z, ze, D, s_emit, L_p, kappa_half, direction=+1, smooth=smooth)
        hm = pulse_h_exact_one_way(s, rho, z, ze, D, s_emit, L_p, kappa_half, direction=-1, smooth=smooth)
    else:
        e_emit = m_ratio * kappa_tot
        de_ap = 0.0
        de_am = 0.0
        e_ap = m_abs_ratio * kappa_tot
        e_am = m_abs_ratio * kappa_tot
        recoil_ap = 0.0
        recoil_am = 0.0
        hp = 0.0
        hm = 0.0

    hbar_00 = 4.0 * (e_emit / r_e + e_ap / r_ap + e_am / r_am) + recoil_ap + recoil_am + hp + hm
    hbar_0z = -hp + hm - 4.0 * de_ap / r_ap + 4.0 * de_am / r_am
    hbar_zz = hp + hm
    return hbar_00, hbar_0z, hbar_zz


def hbar_to_h(hbar_00, hbar_0z, hbar_zz):
    """
    Convert trace-reversed bar{h}_{mu nu} to physical metric perturbation h_{mu nu}
    for signature (-,+,+,+):
      bar{h} = eta^{mu nu} bar{h}_{mu nu} = -bar{h}_{00} + bar{h}_{zz}
      h_{mu nu} = bar{h}_{mu nu} - (1/2) eta_{mu nu} bar{h}
    Gives:
      h_00 = (bar{h}_00 + bar{h}_zz) / 2
      h_xx = h_yy = (bar{h}_00 - bar{h}_zz) / 2
      h_zz = (bar{h}_00 + bar{h}_zz) / 2
      h_0z = bar{h}_0z
    """
    h_00 = 0.5 * (hbar_00 + hbar_zz)
    h_perp = 0.5 * (hbar_00 - hbar_zz)
    h_zz = h_00
    h_0z = hbar_0z
    return h_00, h_0z, h_perp, h_zz


def verify_ratzel_and_lorenz_gauge():
    print("=" * 78)
    print("P5.1: REPRODUCING RÄTZEL-WILKENS-MENZEL (2016/2017) & LORENZ GAUGE CHECK")
    print("=" * 78)
    # 1. Exact reproduction of Rätzel 2016 Eq. (18) in Region III: h^p = kappa * ln(1 + L / (ct - z - L))
    #    where kappa = 4*G*E_half / (c^4 * L_p) = 4 * kappa_half / L_p
    L_p = 10.0
    D = 100.0
    kappa_half = 1e-6
    kappa_lin = 4.0 * kappa_half / L_p
    # Test point in Region III: z = 50, rho = 5, s = 70 (check: t1=sqrt(25+2500)=50.25, t2=60.25, t3=100+sqrt(25+2500)=150.25)
    for z_t, rho_t, s_t in [(50.0, 5.0, 70.0), (40.0, 2.0, 80.0), (60.0, 8.0, 95.0)]:
        hp_num = float(pulse_h_exact_one_way(s_t, rho_t, z_t, 0.0, D, 0.0, L_p, kappa_half, +1, smooth=False))
        hp_ratzel = kappa_lin * math.log(1.0 + L_p / (s_t - z_t - L_p))
        print(f"  Region III (s={s_t}, z={z_t}, rho={rho_t}): h_num={hp_num:.12e}, Rätzel={hp_ratzel:.12e}, rel_err={abs(hp_num-hp_ratzel)/hp_ratzel:.2e}")

    # 2. Verify Riemann curvature R_{0x0x} = -0.5*(h_{00,xx} + h_{xx,00} - 2 h_{0x,0x}) = -0.5*h_{p,xx} vanishes in Region III
    #    (while being strongly NONZERO in Region II emission shell and Region IV absorption shell!)
    eps = 1e-3
    for label, s_t, z_t, rho_t in [
        ("Region II (emission shell)", 55.0, 50.0, 5.0),
        ("Region III (between shells, pure gauge)", 75.0, 50.0, 5.0),
        ("Region IV (absorption shell)", 155.0, 50.0, 5.0),
    ]:
        h0 = float(pulse_h_exact_one_way(s_t, rho_t, z_t, 0.0, D, 0.0, L_p, kappa_half, +1, smooth=True))
        hp = float(pulse_h_exact_one_way(s_t, rho_t + eps, z_t, 0.0, D, 0.0, L_p, kappa_half, +1, smooth=True))
        hm = float(pulse_h_exact_one_way(s_t, rho_t - eps, z_t, 0.0, D, 0.0, L_p, kappa_half, +1, smooth=True))
        R_0r0r = -0.5 * (hp + hm - 2.0 * h0) / eps**2
        print(f"  Curvature R_0r0r in {label:40s}: {R_0r0r:+.6e} m^-2")

    # 3. Verify EXACT Lorenz gauge condition d_mu bar{h}^{mu nu} = 0 (equivalent to d_mu T^{mu nu} = 0!)
    #    With signature (-,+,+,+):
    #      bar{h}^{00} = +bar{h}_{00}, bar{h}^{0z} = -bar{h}_{0z}, bar{h}^{zz} = +bar{h}_{zz}
    #      nu = 0: d_0 bar{h}^{00} + d_z bar{h}^{z0} = d_s(hbar_00) - d_z(hbar_0z) = 0
    #      nu = z: d_0 bar{h}^{0z} + d_z bar{h}^{zz} = -d_s(hbar_0z) + d_z(hbar_zz) = 0
    print("\n  Lorenz gauge / stress-energy conservation check (d_mu bar{h}^{mu nu} = 0) across all regions:")
    dh = 1e-4
    for label, s_t, x_t, z_t in [
        ("Pre-emission (static)", -10.0, 12.0, 0.0),
        ("Inside emission shell (near emitter)", 25.0, 12.0, 15.0),
        ("Inside Region III (mid-flight)", 70.0, 12.0, 40.0),
        ("Inside absorption shell (near absorber)", 125.0, 12.0, 85.0),
        ("Post-absorption (final static)", 260.0, 12.0, 40.0),
    ]:
        def hb(ss, zz):
            return conserved_emitter_hbar(ss, x_t, 0.0, zz, 0.0, 0.0, 0.0, D, 0.0, L_p, 2.0 * kappa_half, active=True, smooth=True)
        h_sp = hb(s_t + dh, z_t)
        h_sm = hb(s_t - dh, z_t)
        h_zp = hb(s_t, z_t + dh)
        h_zm = hb(s_t, z_t - dh)
        d_s_00 = (h_sp[0] - h_sm[0]) / (2 * dh)
        d_s_0z = (h_sp[1] - h_sm[1]) / (2 * dh)
        d_z_0z = (h_zp[1] - h_zm[1]) / (2 * dh)
        d_z_zz = (h_zp[2] - h_zm[2]) / (2 * dh)
        div_0 = d_s_00 - d_z_0z
        div_z = -d_s_0z + d_z_zz
        scale_0 = max(abs(d_s_00), abs(d_z_0z), 1e-20)
        scale_z = max(abs(d_s_0z), abs(d_z_zz), 1e-20)
        print(f"    {label:40s}: |div0|/scale = {abs(div_0)/scale_0:.2e}, |divz|/scale = {abs(div_z)/scale_z:.2e}")


# -----------------------------------------------------------------------------
# Conserved Finite-Source Ring Array (P4 Analogue) & Linearized Geodesic Solver
# -----------------------------------------------------------------------------
class ConservedRingArray:
    """
    A finite array of conserved counter-propagating emitters arranged in two rings:
      - Capsule ring centered at (0, 0) of radius R_ring = 12 m (total pulse energy E_C)
      - Receiver ring centered at (160, 0) of radius R_ring = 12 m (total pulse energy E_R)
    Each ring has N_emit discrete emitters at z = -Z_e (firing at s_emit = -Z_e so pulse reaches
    z = 0 at s = 0!) and absorbers at z = -Z_e + D (with D = Z_e + Z_a) and z = -Z_e - D.
    """
    def __init__(self, kappa_C, kappa_R, Z_e=200.0, Z_a=200.0, L_p=80.0, R_ring=12.0, n_emit=16, m_ratio=2.0):
        self.Z_e = Z_e
        self.Z_a = Z_a
        self.D = Z_e + Z_a
        self.s_emit = -Z_e
        self.L_p = L_p
        self.m_ratio = m_ratio
        self.emitters = []
        phi = np.arange(n_emit) * (2.0 * np.pi / n_emit)
        for xc, ktot in [(0.0, kappa_C), (160.0, kappa_R)]:
            if ktot > 0.0:
                # Note: each emitter emits E_tot = 2*E_half (half in +z toward z=0, half in -z for zero recoil)
                # So to deliver +z pulse energy kappa_ring across z=0, each emitter has kappa_tot = 2 * kappa_ring / n_emit!
                k_each = 2.0 * ktot / n_emit
                for th in phi:
                    self.emitters.append((xc + R_ring * math.cos(th), R_ring * math.sin(th), k_each))

    def metric(self, s, x, y, z, active=True):
        """Return (h_00, h_0z, h_perp, h_zz) at (s, x, y, z) summed over all conserved emitters."""
        hb00 = 0.0
        hb0z = 0.0
        hbzz = 0.0
        for xe, ye, ke in self.emitters:
            a, b, c = conserved_emitter_hbar(
                s, x, y, z, xe, ye, -self.Z_e, self.D, self.s_emit, self.L_p, ke,
                m_ratio=self.m_ratio, m_abs_ratio=self.m_ratio, active=active, smooth=True
            )
            hb00 = hb00 + a
            hb0z = hb0z + b
            hbzz = hbzz + c
        return hbar_to_h(hb00, hb0z, hbzz)

    def metric_and_derivs(self, s, x, y, z, active=True, eps=1e-3):
        """Evaluate h components and central-difference derivatives wrt (s, x, z) vectorized."""
        h0 = self.metric(s, x, y, z, active=active)
        hs_p = self.metric(s + eps, x, y, z, active=active)
        hs_m = self.metric(s - eps, x, y, z, active=active)
        hx_p = self.metric(s, x + eps, y, z, active=active)
        hx_m = self.metric(s, x - eps, y, z, active=active)
        hz_p = self.metric(s, x, y, z + eps, active=active)
        hz_m = self.metric(s, x, y, z - eps, active=active)
        ds = tuple((p - m) / (2 * eps) for p, m in zip(hs_p, hs_m))
        dx = tuple((p - m) / (2 * eps) for p, m in zip(hx_p, hx_m))
        dz = tuple((p - m) / (2 * eps) for p, m in zip(hz_p, hz_m))
        return h0, ds, dx, dz


def evolve_linearized_system(arr: ConservedRingArray, active: bool, n_steps=400):
    """Vectorized exact O(epsilon) linearized GR geodesic and clock integrator."""
    S_end = 320.0
    s_grid = np.linspace(0.0, S_end, n_steps + 1)
    ds_step = s_grid[1] - s_grid[0]
    zeros = np.zeros_like(s_grid)

    hS, dsS, dxS, dzS = arr.metric_and_derivs(s_grid, zeros, zeros, zeros, active=active)
    hR, dsR, dxR, dzR = arr.metric_and_derivs(s_grid, np.full_like(s_grid, 160.0), zeros, zeros, active=active)

    h00_S = hS[0]
    h00_R = hR[0]
    ax_S = 0.5 * dxS[0]
    az_S = 0.5 * dzS[0] - dsS[1]
    ax_R = 0.5 * dxR[0]
    az_R = 0.5 * dzR[0] - dsR[1]

    def integrate_twice(acc):
        v = np.concatenate([[0.0], np.cumsum(0.5 * (acc[:-1] + acc[1:]) * ds_step)])
        x = np.concatenate([[0.0], np.cumsum(0.5 * (v[:-1] + v[1:]) * ds_step)])
        return x, v

    dx_S, _ = integrate_twice(ax_S)
    dz_S, _ = integrate_twice(az_S)
    dx_R, _ = integrate_twice(ax_R)
    dz_R, _ = integrate_twice(az_R)

    idx_160 = n_steps // 2

    l_grid = np.linspace(0.0, 160.0, 401)
    zl = np.zeros_like(l_grid)
    ho = arr.metric(l_grid, l_grid, zl, zl, active=active)
    hr = arr.metric(160.0 + l_grid, 160.0 - l_grid, zl, zl, active=active)

    shapiro_out = float(np.trapezoid(0.5 * (ho[0] + ho[2]), l_grid))
    shapiro_ret = float(np.trapezoid(0.5 * (hr[0] + hr[2]), l_grid))
    shapiro_rt = shapiro_out + shapiro_ret
    redshift_R_160 = -0.5 * float(np.trapezoid(h00_R[: idx_160 + 1], s_grid[: idx_160 + 1]))
    redshift_S_320 = -0.5 * float(np.trapezoid(h00_S, s_grid))

    h_max = float(max(
        np.max(np.abs(hS[0])), np.max(np.abs(hR[0])), np.max(np.abs(hS[1])), np.max(np.abs(hR[1])),
        np.max(np.abs(ho[0])), np.max(np.abs(ho[2])), np.max(np.abs(hr[0])), np.max(np.abs(hr[2])),
    ))

    dt_coord_out = shapiro_out + float(dx_R[idx_160])
    dt_coord_ret = shapiro_ret + float(dx_R[idx_160] - dx_S[-1])
    dt_coord_rt = dt_coord_out + dt_coord_ret

    dtau_R_1way = dt_coord_out + redshift_R_160
    dtau_S_rt_free = dt_coord_rt + redshift_S_320
    dtau_S_rt_pinned = shapiro_rt + redshift_S_320

    return {
        "h_max": h_max,
        "shapiro_out": shapiro_out,
        "shapiro_ret": shapiro_ret,
        "shapiro_rt": shapiro_rt,
        "dx_S_80": float(dx_S[n_steps // 4]),
        "dx_S_160": float(dx_S[idx_160]),
        "dx_S_320": float(dx_S[-1]),
        "dx_R_160": float(dx_R[idx_160]),
        "dz_R_160": float(dz_R[idx_160]),
        "redshift_R_160": redshift_R_160,
        "redshift_S_320": redshift_S_320,
        "dt_coord_out": dt_coord_out,
        "dt_coord_rt": dt_coord_rt,
        "dtau_R_1way": dtau_R_1way,
        "dtau_S_rt": dtau_S_rt_free,
        "dtau_S_rt_pinned": dtau_S_rt_pinned,
    }


def main():
    verify_ratzel_and_lorenz_gauge()

    print("\n" + "=" * 78)
    print("P5.2: CONSERVED FINITE-SOURCE TWO-RING ARRAY — ACTIVE vs IDLE vs VACUUM")
    print("  Pair-C-ratio two rings (E_R/E_C = 318.29/256.56 = 1.2406), Z_e = Z_a = 200 m, L_p = 80 m")
    print("=" * 78)
    frac_C = 256.5566 / (256.5566 + 318.2889)
    frac_R = 318.2889 / (256.5566 + 318.2889)
    scale_rows = []
    for eps_val in [1e-12, 1e-9, 1e-6, 1e-4]:
        k_sum = eps_val * 12.0
        M_pulse_tot = (2.0 * k_sum) * C**2 / G
        M_init_tot = 2.0 * M_pulse_tot
        arr = ConservedRingArray(k_sum * frac_C, k_sum * frac_R, Z_e=200.0, Z_a=200.0, L_p=80.0, R_ring=12.0, n_emit=16)
        res_idle = evolve_linearized_system(arr, active=False, n_steps=400)
        res_act = evolve_linearized_system(arr, active=True, n_steps=400)

        diff_coord_out = res_act["dt_coord_out"] - res_idle["dt_coord_out"]
        diff_tau_R = res_act["dtau_R_1way"] - res_idle["dtau_R_1way"]
        diff_tau_RT = res_act["dtau_S_rt"] - res_idle["dtau_S_rt"]
        diff_tau_RT_pin = res_act["dtau_S_rt_pinned"] - res_idle["dtau_S_rt_pinned"]

        print(f"\n  Scale epsilon = {eps_val:.0e}  (M_pulse={M_pulse_tot:.2e} kg, M_init_emit={M_init_tot:.2e} kg, |h|_max={res_act['h_max']:.2e}):")
        print(f"    VACUUM -> IDLE   : shapiro_out={res_idle['shapiro_out']:+.4e} m, redshift_R={res_idle['redshift_R_160']:+.4e} m, dx_R={res_idle['dx_R_160']:+.4e} m")
        print(f"                       dt_coord_out={res_idle['dt_coord_out']:+.4e} m | dtau_R={res_idle['dtau_R_1way']:+.4e} m | dtau_RT(free)={res_idle['dtau_S_rt']:+.4e} m | dtau_RT(pin)={res_idle['dtau_S_rt_pinned']:+.4e} m")
        print(f"    VACUUM -> ACTIVE : shapiro_out={res_act['shapiro_out']:+.4e} m, redshift_R={res_act['redshift_R_160']:+.4e} m, dx_R={res_act['dx_R_160']:+.4e} m")
        print(f"                       dt_coord_out={res_act['dt_coord_out']:+.4e} m | dtau_R={res_act['dtau_R_1way']:+.4e} m | dtau_RT(free)={res_act['dtau_S_rt']:+.4e} m | dtau_RT(pin)={res_act['dtau_S_rt_pinned']:+.4e} m")
        print(f"    ACTIVE - IDLE    : d(t_coord_out)={diff_coord_out:+.4e} m | d(tau_R)={diff_tau_R:+.4e} m | d(tau_RT free)={diff_tau_RT:+.4e} m | d(tau_RT pin)={diff_tau_RT_pin:+.4e} m")
        print(f"    Dynamic capsule drift dx_S(80m)={res_act['dx_S_80']:+.4e} m, dx_S(160m)={res_act['dx_S_160']:+.4e} m  (NOT 120 m!)")
        scale_rows.append([
            eps_val, M_pulse_tot, res_act["h_max"],
            res_idle["shapiro_out"], res_idle["redshift_R_160"], res_idle["dx_R_160"], res_idle["dt_coord_out"], res_idle["dtau_R_1way"], res_idle["dtau_S_rt"], res_idle["dtau_S_rt_pinned"],
            res_act["shapiro_out"], res_act["redshift_R_160"], res_act["dx_R_160"], res_act["dt_coord_out"], res_act["dtau_R_1way"], res_act["dtau_S_rt"], res_act["dtau_S_rt_pinned"],
            diff_coord_out, diff_tau_R, diff_tau_RT, diff_tau_RT_pin, res_act["dx_S_160"],
        ])

    with open(OUT_DIR / "p5_scale_sweep.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "epsilon", "M_pulse_kg", "h_max",
            "idle_shapiro_out_m", "idle_redshift_R_m", "idle_dx_R_m", "idle_dt_coord_out_m", "idle_dtau_R_m", "idle_dtau_RT_free_m", "idle_dtau_RT_pin_m",
            "act_shapiro_out_m", "act_redshift_R_m", "act_dx_R_m", "act_dt_coord_out_m", "act_dtau_R_m", "act_dtau_RT_free_m", "act_dtau_RT_pin_m",
            "diff_dt_coord_out_m", "diff_dtau_R_m", "diff_dtau_RT_free_m", "diff_dtau_RT_pin_m", "act_dx_S_160_m",
        ])
        w.writerows(scale_rows)

    print("\n" + "=" * 78)
    print("P5.3: GEOMETRY & STAND-OFF SWEEP (Z_e = 50, 200, 1000 m; TWO-RING vs RECEIVER-ONLY)")
    print("  Testing Visser-Bassett-Liberati (ACTIVE vs VACUUM) & Clock-Redshift Sign (ACTIVE vs IDLE)")
    print("=" * 78)
    geom_rows = []
    eps_ref = 1e-6
    k_sum = eps_ref * 12.0
    for label, fC, fR, Ze, Za in [
        ("Two-ring (Pair C ratio), Z_e=50 m", frac_C, frac_R, 50.0, 50.0),
        ("Two-ring (Pair C ratio), Z_e=200 m", frac_C, frac_R, 200.0, 200.0),
        ("Two-ring (Pair C ratio), Z_e=1000 m", frac_C, frac_R, 1000.0, 1000.0),
        ("Receiver-ring ONLY (clock-freezer), Z_e=50 m", 0.0, 1.0, 50.0, 50.0),
        ("Receiver-ring ONLY (clock-freezer), Z_e=200 m", 0.0, 1.0, 200.0, 200.0),
        ("Receiver-ring ONLY (clock-freezer), Z_e=1000 m", 0.0, 1.0, 1000.0, 1000.0),
    ]:
        arr = ConservedRingArray(k_sum * fC, k_sum * fR, Z_e=Ze, Z_a=Za, L_p=80.0, R_ring=12.0, n_emit=16)
        ri = evolve_linearized_system(arr, active=False, n_steps=400)
        ra = evolve_linearized_system(arr, active=True, n_steps=400)
        print(f"  {label:48s}:")
        print(f"    ACTIVE vs VACUUM : Shapiro_out={ra['shapiro_out']/k_sum:+7.3f}k | Shapiro_RT={ra['shapiro_rt']/k_sum:+7.3f}k | Redshift_R={ra['redshift_R_160']/k_sum:+7.3f}k | Redshift_S={ra['redshift_S_320']/k_sum:+7.3f}k")
        print(f"                       d(tau_R)={ra['dtau_R_1way']/k_sum:+7.3f}k | d(tau_RT free)={ra['dtau_S_rt']/k_sum:+7.3f}k | d(tau_RT pin)={ra['dtau_S_rt_pinned']/k_sum:+7.3f}k | dx_S(320)={ra['dx_S_320']/k_sum:+7.3f}k")
        print(f"    ACTIVE vs IDLE   : dShapiro_out={(ra['shapiro_out']-ri['shapiro_out'])/k_sum:+6.3f}k | dRedshift_R={(ra['redshift_R_160']-ri['redshift_R_160'])/k_sum:+6.3f}k | d(tau_R)={(ra['dtau_R_1way']-ri['dtau_R_1way'])/k_sum:+6.3f}k | d(tau_RT pin)={(ra['dtau_S_rt_pinned']-ri['dtau_S_rt_pinned'])/k_sum:+6.3f}k")
        geom_rows.append([
            label, Ze, fC, fR,
            ra["shapiro_out"] / k_sum, ra["shapiro_rt"] / k_sum,
            ra["redshift_R_160"] / k_sum, ra["redshift_S_320"] / k_sum,
            ra["dx_R_160"] / k_sum, ra["dx_S_320"] / k_sum,
            ra["dt_coord_out"] / k_sum, ra["dtau_R_1way"] / k_sum,
            ra["dtau_S_rt"] / k_sum, ra["dtau_S_rt_pinned"] / k_sum,
            (ra["shapiro_out"] - ri["shapiro_out"]) / k_sum,
            (ra["redshift_R_160"] - ri["redshift_R_160"]) / k_sum,
            (ra["dt_coord_out"] - ri["dt_coord_out"]) / k_sum,
            (ra["dtau_R_1way"] - ri["dtau_R_1way"]) / k_sum,
            (ra["dtau_S_rt"] - ri["dtau_S_rt"]) / k_sum,
            (ra["dtau_S_rt_pinned"] - ri["dtau_S_rt_pinned"]) / k_sum,
        ])

    with open(OUT_DIR / "p5_geometry_sweep.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow([
            "geometry", "Z_e_m", "frac_C", "frac_R",
            "act_shapiro_out_k", "act_shapiro_rt_k", "act_redshift_R_k", "act_redshift_S_k",
            "act_dx_R_k", "act_dx_S_320_k", "act_dt_coord_out_k", "act_dtau_R_k",
            "act_dtau_RT_free_k", "act_dtau_RT_pin_k",
            "diff_shapiro_out_k", "diff_redshift_R_k", "diff_dt_coord_out_k",
            "diff_dtau_R_k", "diff_dtau_RT_free_k", "diff_dtau_RT_pin_k",
        ])
        w.writerows(geom_rows)

    print("\n  CONVERGENCE CHECK (n_steps = 200 vs 400 vs 800 on Two-ring Z_e=200 m, eps=1e-6):")
    arr_c = ConservedRingArray(k_sum * frac_C, k_sum * frac_R, Z_e=200.0, Z_a=200.0, L_p=80.0, R_ring=12.0, n_emit=16)
    for ns in [200, 400, 800]:
        rc = evolve_linearized_system(arr_c, active=True, n_steps=ns)
        print(f"    n_steps={ns:3d}: shapiro_out={rc['shapiro_out']:.10e}, dtau_R={rc['dtau_R_1way']:.10e}, dtau_RT_pin={rc['dtau_S_rt_pinned']:.10e}")


if __name__ == "__main__":
    main()
