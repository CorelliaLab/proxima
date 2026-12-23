#!/usr/bin/env python3
"""
Generate all reproducible figures for Proxima Volume VI (P6 & P5) and DECISION.md
directly from the CSV and NPZ outputs produced by p6/ and p5/ scripts.
"""
import csv
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.size": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 200,
})

TEAL = "#00776a"
RUST = "#b4512c"
NAVY = "#223956"
GOLD = "#c78d20"
SLATE = "#5c6b73"


def read_csv_dicts(path: Path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def make_fig1_decision():
    """Three-panel executive decision diagram summarizing P6A, P6B railway, and P5 GR closure."""
    fig, axes = plt.subplots(1, 3, figsize=(12.2, 3.6))

    # Panel A: P6A smooth ramp transient collapse
    ax = axes[0]
    Ns = np.array([2, 3, 5, 10, 20])
    # Analytic & simulated Hann decay: N/(2(N^2-1)) * 15.4911 nm
    dy_hann = 15.491114 * Ns / (2.0 * (Ns**2 - 1.0))
    ax.axhline(15.491, color=RUST, ls="--", lw=1.6, label="Step release (15.49 nm)")
    ax.plot(Ns, dy_hann, "o-", color=TEAL, lw=2.0, ms=6, label="Smooth Hann ramp")
    ax.set(xlabel="Ramp duration N (periods)", ylabel="Net drift |Δr| at v=0 (nm)",
           title="P6A: Step Artifact vs Smooth Ramp", xlim=(1, 21), ylim=(0, 20.5))
    ax.annotate("Adiabatic limit → 0", xy=(15, 0.55), xytext=(8.5, 6.5),
                arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.1), fontsize=8.5, color=NAVY)
    ax.legend(frameon=False, fontsize=8, loc="upper right")

    # Panel B: P6B.3 3D moving low-tide contrast vs pocket size
    ax = axes[1]
    pr = read_csv_dicts(ROOT / "p6" / "p6b_railway_pareto.csv")
    rr = np.array([float(r["r_over_R"]) for r in pr])
    c_h = np.array([float(r["contrast_helmholtz"]) for r in pr])
    c_m = np.array([float(r["contrast_maxwell4"]) for r in pr])
    c_pa15 = np.array([float(r["contrast_pa_15E"]) for r in pr])
    c_pa100 = np.array([float(r["contrast_pa_100E"]) for r in pr])
    ax.semilogy(rr, c_pa15, "s-", color=TEAL, lw=2.0, ms=5, label="Phased-array (15E)")
    ax.semilogy(rr, c_m, "o--", color=NAVY, lw=1.8, ms=5, label="4-ring Maxwell")
    ax.semilogy(rr, c_pa100, "^-", color=GOLD, lw=1.6, ms=5, label="Phased-array (100E)")
    ax.semilogy(rr, c_h, "d:", color=RUST, lw=1.6, ms=5, label="2-ring Helmholtz")
    ax.set(xlabel="Pocket radius / station radius (r_p / R_s)", ylabel="Tidal contrast C_max (barrier / pocket)",
           title="P6B: Moving Low-Tide Pocket Contrast")
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")

    # Panel C: P5 conserved finite-pulse GR timing breakdown (Z_e = 200 m & 1000 m)
    ax = axes[2]
    gr = read_csv_dicts(ROOT / "p5" / "p5_geometry_sweep.csv")
    sel = [gr[1], gr[2], gr[5]]
    labels = ["2-ring\nZ=200m", "2-ring\nZ=1000m", "Rx-only\nZ=1000m"]
    x = np.arange(len(sel))
    w = 0.24
    sh = [float(r["act_shapiro_out_k"]) for r in sel]
    rt_pin = [float(r["act_dtau_RT_pin_k"]) for r in sel]
    tau_r = [float(r["act_dtau_R_k"]) for r in sel]
    ax.axhline(0.0, color="black", lw=0.9)
    ax.bar(x - w, sh, width=w, color=NAVY, label="Shapiro delay (>0)")
    ax.bar(x, rt_pin, width=w, color=TEAL, label="Pinned round-trip (>0)")
    ax.bar(x + w, tau_r, width=w, color=RUST, label="1-way Rx clock (redshift)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set(ylabel="Shift / κ_sum (dimensionless)", title="P5: Conserved GR (Active vs Vacuum)")
    ax.legend(frameon=False, fontsize=7.5, loc="upper right")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_decision_overview.png", dpi=220)
    plt.close(fig)


def make_fig2_p6a():
    """P6A imperfection leakage, bearing shake, and discrete-mass convergence."""
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 3.8))

    ax = axes[0]
    dr = read_csv_dicts(ROOT / "p6" / "p6a_discrete_masses.csv")
    Ns = np.array([int(r["N_per_shell"]) for r in dr])
    ext_r = np.array([float(r["ext_ac_over_g"]) for r in dr])
    t5 = np.array([float(r["tide_5cm_s_2"]) for r in dr])
    ax.loglog(Ns, ext_r, "o-", color=TEAL, lw=2.0, label="Ext. AC leakage / g₀ (r=0.35 m)")
    ax.loglog(Ns, t5 / 1e-7, "s--", color=RUST, lw=1.8, label="Interior tide(5 cm) / 100 E")
    for n_i, e_i, lab in zip(Ns[:4], ext_r[:4], ["Oct(6)", "Cube(8)", "Ico(12)", "Dod(20)"]):
        ax.annotate(lab, xy=(n_i, e_i), xytext=(0, 7), textcoords="offset points", ha="center", fontsize=7.5, color=NAVY)
    ax.set(xlabel="Point masses per shell (N)", ylabel="Dimensionless leakage / normalized tide",
           title="P6A: Discrete Mass Approximations")
    ax.legend(frameon=False, fontsize=8, loc="lower left")

    ax = axes[1]
    ir = read_csv_dicts(ROOT / "p6" / "p6a_imperfections.csv")
    picks = [ir[1], ir[2], ir[3], ir[5], ir[6], ir[9], ir[10]]
    names = ["Mass +0.1%", "Mass +1%", "Phase 0.1°", "Offset 0.1mm", "Offset 1mm", "Ports 15°", "Ports+Win 10°"]
    ext_vals = [float(r["ext_ac_over_g"]) for r in picks]
    f_shake = [float(r["F_shake_N"]) * 1e6 for r in picks]
    y = np.arange(len(picks))
    base_x = -6.0
    widths = [max(0.05, math.log10(max(ev, 1e-12)) - base_x) for ev in ext_vals]
    bar_cols = [RUST if fs > 10 else (GOLD if fs > 0 else TEAL) for fs in f_shake]
    ax.barh(y, widths, left=base_x, color=bar_cols, alpha=0.88, height=0.55)
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8.5)
    ax.invert_yaxis()
    ax.set(xlabel="log₁₀(Exterior AC gravity / interior g₀)", title="P6A: Machining & Port Leakage (with 1ω Shake)")
    for yi, ev, fs in zip(y, ext_vals, f_shake):
        txt = f" {fs:.1f} µN" if fs > 0 else " 0 µN (bal.)"
        ax.text(math.log10(ev) + 0.06, yi, txt, va="center", fontsize=8.0, fontweight="bold", color=NAVY)
    ax.set_xlim(-6.0, -1.2)

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_p6a_transients_and_errors.png", dpi=220)
    plt.close(fig)


def make_fig3_p6b_detectors():
    """Published detector noise floors vs P6A signal levels and Earth microseism/systematics."""
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.0))

    ax = axes[0]
    dr = read_csv_dicts(ROOT / "p6" / "p6b_detector_benchmarks.csv")
    names = [
        "MEMS (Middlemiss '16)",
        "Mobile Atom (Freier '16)",
        "Lab Atom (Hu '13)",
        "Modern MEMS ('24)",
        "Westphal Torsion ('21)",
        "Supercond. iGrav",
        "Cryo Magnet (Fuchs '24)",
        "LISA Pathfinder ('18)",
    ]
    order = [0, 2, 3, 1, 4, 6, 5, 7]
    asds = [float(dr[i]["asd_m_s2_rthz"]) for i in order]
    y = np.arange(len(order))
    base_x = -16.0
    widths = [math.log10(a) - base_x for a in asds]
    colors = [SLATE, SLATE, SLATE, GOLD, TEAL, TEAL, TEAL, NAVY]
    ax.barh(y, widths, left=base_x, color=colors, height=0.58)
    ax.axvline(math.log10(9.733e-10), color=RUST, ls="--", lw=1.9, label="P6A base (0.97 nm/s²)")
    ax.axvline(math.log10(1.557e-8), color=GOLD, ls=":", lw=2.0, label="15 kg W shell (15.6 nm/s²)")
    ax.set_yticks(y)
    ax.set_yticklabels(names, fontsize=8.2)
    ax.invert_yaxis()
    ax.set(xlabel="log₁₀[Acceleration ASD (m s⁻² Hz⁻¹/²)]", title="Published Detector Noise Floors vs Signal", xlim=(-16.0, -5.5))
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=7.6, loc="lower right")

    # Right: Systematics vs drive frequency (0.0127 Hz vs 0.10 Hz vs 2.0 Hz)
    ax = axes[1]
    sr = read_csv_dicts(ROOT / "p6" / "p6b_systematics.csv")
    bands = ["12.7 mHz\n(Westphal)", "0.10 Hz\n(Microseism!)", "2.0 Hz\n(Above f_iso)"]
    b_idx = [1, 0, 2]
    x = np.arange(3)
    w = 0.18
    shake_sh = [float(sr[i]["bearing_shared_10um"]) for i in b_idx]
    shake_fl = [float(sr[i]["bearing_10t_floor_10um"]) for i in b_idx]
    tilt = [float(sr[i]["tilt_1nrad"]) for i in b_idx]
    elec = [float(sr[i]["elec_10fC_unshield"]) for i in b_idx]
    ax.semilogy(x, shake_sh, "o-", color=RUST, lw=2, label="10 µm bearing (shared bench)")
    ax.semilogy(x, shake_fl, "s--", color=GOLD, lw=1.8, label="10 µm bearing (10t floor)")
    ax.semilogy(x, tilt, "^:", color=NAVY, lw=1.8, label="1 nrad synchronous tilt")
    ax.semilogy(x, elec, "d-.", color=SLATE, lw=1.5, label="Unshielded 10 pC patch")
    ax.axhline(9.733e-10, color=TEAL, lw=2.2, label="P6A gravity signal")
    ax.set_xticks(x)
    ax.set_xticklabels(bands, fontsize=8.5)
    ax.set(ylabel="Parasitic acceleration (m/s²)", title="Systematic False Positives by Drive Band", ylim=(1e-14, 1e-4))
    ax.legend(frameon=False, fontsize=7.4, loc="lower right")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_p6b_detectors_and_systematics.png", dpi=220)
    plt.close(fig)


def make_fig4_p6b_railway():
    """2D tidal maps (1-ring vs 4-ring Maxwell vs 25-station phased-array) and migration weights."""
    data = np.load(ROOT / "p6" / "p6b_tidal_maps.npz")
    xs = data["xs"]
    rs = data["rs"]
    lam_1r = data["lam_1r"]
    lam_mw = data["lam_mw"]
    lam_pa = data["lam_pa"]
    x_st = data["x_stations"]
    sched = data["schedule"]
    X_grid = data["X_grid"]

    fig, axes = plt.subplots(2, 2, figsize=(11.5, 6.2))
    extent = [xs[0], xs[-1], -rs[-1] * 100, rs[-1] * 100]

    def sym(arr):
        return np.vstack([arr[::-1], arr[1:]])

    vmin, vmax = -10.5, -5.8
    for ax, arr, title in [
        (axes[0, 0], lam_1r, "Control: Single 10 kg Ring (No Tidal Null)"),
        (axes[0, 1], lam_mw, "Translating 4-Ring Maxwell (C_max = 80.2×)"),
        (axes[1, 0], lam_pa, "Stationary 25-Station Phased-Array (100E, C = 14.3×)"),
    ]:
        img = np.log10(np.maximum(sym(arr), 1e-12))
        im = ax.imshow(img, extent=extent, origin="lower", aspect="auto", cmap="magma", vmin=vmin, vmax=vmax)
        # Draw 2 cm pocket circle and 6.5 cm barrier circle
        th = np.linspace(0, 2 * np.pi, 100)
        ax.plot(0.50 + 0.02 * np.cos(th), 2.0 * np.sin(th), color="#5ce1e6", lw=1.4, ls="-", label="2 cm pocket")
        ax.plot(0.50 + 0.065 * np.cos(th), 6.5 * np.sin(th), color="white", lw=1.0, ls="--", alpha=0.8, label="6.5 cm barrier")
        ax.set(xlabel="Bore axial coordinate x (m)", ylabel="Radius ρ (cm)", title=title)
        fig.colorbar(im, ax=ax, label="log₁₀ |λ|_max (s⁻²)")

    # Bottom-right: Phased-array station mass migration heatmap (no moving rails!)
    ax = axes[1, 1]
    im2 = ax.imshow(sched, extent=[x_st[0], x_st[-1], X_grid[0], X_grid[-1]], origin="lower", aspect="auto", cmap="viridis")
    ax.plot(X_grid, X_grid, color="white", ls="--", lw=1.3, label="Pocket center X(t)")
    ax.set(xlabel="Fixed station position x_k (m)", ylabel="Migrating pocket center X (m)",
           title="Phased-Array Station Mass Schedule (kg, Zero Moving Rails)")
    ax.legend(frameon=False, fontsize=8, loc="upper left", labelcolor="white")
    fig.colorbar(im2, ax=ax, label="Station mass M_k (kg)")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_p6b_moving_tide_railway.png", dpi=220)
    plt.close(fig)


def make_fig5_p5_gr():
    """P5 conserved finite-pulse GR: Rätzel pulse fronts + active/idle/vacuum comparison."""
    # Import pulse function from p5 script for clean snapshot plot
    import sys
    sys.path.insert(0, str(ROOT / "p5"))
    from p5_finite_pulse_gr import pulse_h_exact_one_way

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.0))

    # Left: Rätzel finite laser pulse spatial profile h_p(z, rho) at s = 70 m (emitted at z=0, L_p=10 m, D=100 m)
    ax = axes[0]
    zs = np.linspace(-30, 100, 261)
    rhos = np.linspace(1.0, 70.0, 140)
    Z, R = np.meshgrid(zs, rhos)
    hp = pulse_h_exact_one_way(70.0, R, Z, 0.0, 100.0, 0.0, 10.0, 1e-6, direction=+1, smooth=True)
    im = ax.imshow(np.log10(np.maximum(hp / 1e-6, 1e-6)), extent=[zs[0], zs[-1], rhos[0], rhos[-1]],
                   origin="lower", aspect="auto", cmap="inferno", vmin=-4.5, vmax=0.0)
    # Mark causal emission sphere r = s = 70 m and trailing emission sphere r = s - L_p = 60 m
    th = np.linspace(0, np.pi, 200)
    ax.plot(70 * np.cos(th), 70 * np.sin(th), color="#5ce1e6", ls="--", lw=1.2, label="Emission front (r=ct)")
    ax.plot(60 * np.cos(th), 60 * np.sin(th), color="white", ls=":", lw=1.2, label="Trailing front (r=ct−L)")
    ax.set(xlabel="z (m)", ylabel="Transverse radius ρ (m)", xlim=(-30, 100), ylim=(1, 70),
           title="P5: Finite Laser Pulse Fronts (s=70 m, Rätzel Benchmark)")
    ax.legend(frameon=False, fontsize=7.8, loc="upper left", labelcolor="white")
    fig.colorbar(im, ax=ax, label="log₁₀(h_p / κ_half)")

    # Right: Stand-off Z_e sweep showing Shapiro > 0 & Pinned RT > 0 vs Local Rx Redshift < 0
    ax = axes[1]
    gr = read_csv_dicts(ROOT / "p5" / "p5_geometry_sweep.csv")
    two = gr[:3]
    rxo = gr[3:]
    Ze = np.array([float(r["Z_e_m"]) for r in two])
    ax.axhline(0.0, color="black", lw=0.9)
    ax.semilogx(Ze, [float(r["act_shapiro_out_k"]) for r in two], "o-", color=NAVY, lw=2.0, label="2-ring Shapiro delay (Act−Vac)")
    ax.semilogx(Ze, [float(r["act_dtau_RT_pin_k"]) for r in two], "s-", color=TEAL, lw=2.0, label="2-ring Pinned RT proper time (Act−Vac)")
    ax.semilogx(Ze, [float(r["act_dtau_R_k"]) for r in two], "^--", color=RUST, lw=1.8, label="2-ring 1-way Rx clock (Act−Vac)")
    ax.semilogx(Ze, [float(r["act_dtau_R_k"]) for r in rxo], "d:", color=GOLD, lw=2.0, label="Rx-only 1-way Rx clock (Act−Vac)")
    ax.set(xlabel="Emitter/absorber stand-off Z_e (m)", ylabel="Timing shift / κ_sum (dimensionless)",
           title="P5: Conserved Finite-Source Shifts vs Stand-Off")
    ax.legend(frameon=False, fontsize=7.6, loc="upper right")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig5_p5_conserved_finite_gr.png", dpi=220)
    plt.close(fig)


if __name__ == "__main__":
    make_fig1_decision()
    make_fig2_p6a()
    make_fig3_p6b_detectors()
    make_fig4_p6b_railway()
    make_fig5_p5_gr()
    print("Generated all 5 figures in", FIG_DIR)
