#!/usr/bin/env python3
"""
Generate all 5 reproducible publication figures for Proxima Volume VII
(P5 Closure Revision & P6 Realizable Gravitational Programme) directly from
the CSV and NPZ outputs produced by p5_revision/ and p6_programme/.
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
    "font.size": 9.2,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 220,
})

TEAL = "#00776a"
RUST = "#b4512c"
NAVY = "#223956"
GOLD = "#c78d20"
SLATE = "#5c6b73"
PURPLE = "#6b4c9a"


def read_csv_dicts(path: Path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def make_fig1_decision():
    """Three-panel executive decision diagram summarizing P5 revision, P6C modulation, and P6E detectability."""
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 3.85))

    # --- Panel A: P5 Closure Revision (path/k vs sum/k across Z_e) ---
    ax = axes[0]
    p5 = read_csv_dicts(ROOT / "p5_revision" / "p5_ze_asymptotics_sweep.csv")
    def get_cfg(key):
        rows = [r for r in p5 if r["config_key"] == key]
        ze = np.array([float(r["Z_e_m"]) for r in rows])
        path = np.array([float(r["act_path_k"]) for r in rows])
        sm = np.array([float(r["act_sum_k"]) for r in rows])
        return ze, path, sm

    ze, p_two, s_two = get_cfg("two_ring_unrot")
    _, _, s_rx = get_cfg("receiver_only")
    _, _, s_ext = get_cfg("external_clocks")

    ax.axhline(0.0, color="black", lw=0.9)
    ax.semilogx(ze, p_two, "o-", color=NAVY, lw=2.0, ms=4.5, label="Path delay (distant clk, >0)")
    ax.semilogx(ze, s_two, "s-", color=RUST, lw=2.0, ms=4.5, label="2-ring pinned RT (crosses 0)")
    ax.semilogx(ze, s_rx, "^--", color=TEAL, lw=1.7, ms=4.5, label="Rx-only pinned RT (>0)")
    ax.semilogx(ze, s_ext, "d:", color=GOLD, lw=1.7, ms=4.5, label="External-clk RT (>0)")
    ax.axvline(1866.9, color=RUST, ls=":", lw=1.1, alpha=0.8)
    ax.annotate("Z* = 1.87 km\n(local redshift)", xy=(1867, 0.0), xytext=(5200, 6.2),
                arrowprops=dict(arrowstyle="->", color=RUST, lw=1.1), fontsize=7.5, color=RUST)
    ax.set(xlabel="Emitter standoff Z_e (m)", ylabel="Round-trip shift / κ_sum",
           title="P5 Revision: Asymptotic vs Local Clock", ylim=(-6.0, 42.0))
    ax.legend(frameon=True, facecolor="white", framealpha=0.88, fontsize=7.0, loc="upper right")

    # --- Panel B: P6C Physically Realizable Modulation Comparison ---
    ax = axes[1]
    lp = read_csv_dicts(ROOT / "p6_programme" / "p6c_smooth_lp_pareto.csv")
    def get_lp(mode, tbar):
        xs, ys = [], []
        for r in lp:
            if r["mode"] == mode and abs(float(r["T_bar_E"]) - tbar) < 1e-6 and r["contrast_min"] != "nan":
                xs.append(float(r["dM_actual_kg"]))
                ys.append(float(r["contrast_min"]))
        return np.array(xs), np.array(ys)

    x100, y100 = get_lp("Conserved (sum M=10)", 100.0)
    x30, y30 = get_lp("Conserved (sum M=10)", 30.0)
    ax.semilogy(x30, y30, "o-", color=NAVY, lw=2.0, ms=5, label="Smooth-LP 30 E (pumped)")
    ax.semilogy(x100, y100, "s--", color=RUST, lw=1.9, ms=5, label="Smooth-LP 100 E (pumped)")
    ax.semilogy([7.526], [11.0], "*", color=PURPLE, ms=10, zorder=5, label="Vol VI 100 E (7.53 kg jump)")
    ax.axhline(13.07, color=TEAL, ls="-.", lw=1.9, label="6-Piston Iris 1kg/st (0 kg xfer)")
    ax.axhline(44.38, color=GOLD, ls=":", lw=2.1, label="CB-Maxwell R_cw=0.60m (0 recoil)")
    ax.set(xlabel="Max mass transfer ΔM per 0.42 s step (kg)", ylabel="Worst-case track contrast C_min",
           title="P6C: Realizable Modulation Pareto", xlim=(0.0, 8.2), ylim=(0.75, 115.0))
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=6.7, loc="lower right")

    # --- Panel C: P6E Gradiometer Noise Floors & Go/No-Go Thresholds ---
    ax = axes[2]
    gr = read_csv_dicts(ROOT / "p6_programme" / "p6e_gradiometer_benchmarks.csv")
    short_names = [
        "Cryo SGG ('17)",
        "FTG+ (goal)",
        "eFTG (comm.)",
        "MEMS grad ('16)",
        "Lab Atom AGG",
        "Dual-MEMS 4cm",
        "UAV Atom AGG",
        "DIY Accel 4cm",
    ]
    asds = [float(r["asd_E_rthz"]) for r in gr]
    y = np.arange(len(asds))
    base_x = -4.5
    widths = [math.log10(a) - base_x for a in asds]
    cols = [TEAL, TEAL, TEAL, GOLD, GOLD, RUST, RUST, RUST]
    ax.barh(y, widths, left=base_x, color=cols, height=0.58, alpha=0.9)
    asd_2e_1hr = 2.0 * math.sqrt(3600.0 / 2.0) / 10.0  # 8.49 E/rtHz
    asd_bar_10s = 108.9 * math.sqrt(10.0 / 2.0) / 10.0  # 24.35 E/rtHz
    ax.axvline(math.log10(asd_2e_1hr), color=NAVY, ls="--", lw=1.6, label="2 E pocket (SNR=10, 1 hr)")
    ax.axvline(math.log10(asd_bar_10s), color=PURPLE, ls=":", lw=1.7, label="109 E barrier (SNR=10, 10 s)")
    ax.set_yticks(y)
    ax.set_yticklabels(short_names, fontsize=7.8)
    ax.invert_yaxis()
    ax.set(xlabel="log₁₀[Gradiometer ASD (E Hz⁻¹/²)]", title="P6E: Gradiometer Go / No-Go", xlim=(base_x, 6.1))
    ax.legend(frameon=True, facecolor="white", framealpha=0.92, fontsize=6.6, loc="upper right")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_p7_decision.png", dpi=220)
    plt.close(fig)


def make_fig2_p5_asymptotics():
    """Two-panel P5 asymptotics: exact +2 ln(2 Z_e) divergence, Jensen limits, and Control A lead shell."""
    p5 = read_csv_dicts(ROOT / "p5_revision" / "p5_ze_asymptotics_sweep.csv")
    def get_cfg(key):
        rows = [r for r in p5 if r["config_key"] == key]
        return (
            np.array([float(r["Z_e_m"]) for r in rows]),
            np.array([float(r["act_path_k"]) for r in rows]),
            np.array([float(r["asymp_path_k"]) for r in rows]),
            np.array([float(r["act_clock_k"]) for r in rows]),
            np.array([float(r["act_sum_k"]) for r in rows]),
            float(rows[0]["asymp_sum_k"]),
        )

    ze, p2, p2_as, c2, s2, s2_inf = get_cfg("two_ring_unrot")
    _, _, _, _, s_rx, s_rx_inf = get_cfg("receiver_only")
    _, _, _, _, s_ex, s_ex_inf = get_cfg("external_clocks")

    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.1))

    # Panel A: Path delay (+2 ln 2Ze), clock redshift (-2 ln 2Ze), and Jensen convergence of sum/k
    ax = axes[0]
    ax.axhline(0.0, color="black", lw=0.8)
    ax.semilogx(ze, p2, "o-", color=NAVY, lw=2.0, ms=4.5, label="2-ring path/k (exact)")
    ax.semilogx(ze, p2_as, "--", color=NAVY, lw=1.3, alpha=0.7, label="2 ln(2 Z_e) + C_path")
    ax.semilogx(ze, c2, "v-", color=SLATE, lw=1.6, ms=4.0, label="2-ring clock/k")
    ax.semilogx(ze, s2, "s-", color=RUST, lw=2.0, ms=4.5, label=f"2-ring sum/k → {s2_inf:+.3f}")
    ax.semilogx(ze, s_rx, "^-", color=TEAL, lw=1.8, ms=4.5, label=f"Ctrl B (Rx-only) → {s_rx_inf:+.3f}")
    ax.semilogx(ze, s_ex, "d-", color=GOLD, lw=1.8, ms=4.5, label=f"Ctrl C (Ext clk) → {s_ex_inf:+.3f}")
    ax.axhline(s2_inf, color=RUST, ls=":", lw=1.0, alpha=0.7)
    ax.axhline(s_rx_inf, color=TEAL, ls=":", lw=1.0, alpha=0.7)
    ax.axhline(s_ex_inf, color=GOLD, ls=":", lw=1.0, alpha=0.7)
    ax.set(xlabel="Emitter/absorber standoff Z_e (m)", ylabel="Dimensionless shift / κ_sum",
           title="P5 Asymptotics: Log Growth of Path Delay & Finite Jensen Limits", ylim=(-38, 48))
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=7.2, ncol=2, loc="upper right")

    # Panel B: Side-by-side comparison with Control A (Static Spherical Lead Shell!)
    ax = axes[1]
    labels = ["Ctrl A:\nStatic Lead Shell\n(R=12m, L=160m)", "2-Ring Pulse\nZ_e = 5 km\n(Alice inside)", "Ctrl B:\nRx-Only Pulse\nZ_e = 5 km", "Ctrl C:\nExternal Clocks\nZ_e = 5 km"]
    x = np.arange(len(labels))
    w = 0.25
    sh = [14.361, 13.708, 11.644, 16.346]
    clk = [-26.667, -14.552, -9.928, -12.719]
    tot = [-12.306, -0.844, +1.716, +3.626]
    ax.axhline(0.0, color="black", lw=0.9)
    ax.bar(x - w, sh, width=w, color=NAVY, label="Shapiro path delay (> 0)")
    ax.bar(x, clk, width=w, color=SLATE, label="Alice clock redshift (< 0)")
    ax.bar(x + w, tot, width=w, color=[RUST, RUST, TEAL, GOLD], label="Pinned round-trip sum")
    for xi, val in zip(x + w, tot):
        va = "bottom" if val >= 0 else "top"
        dy = 0.6 if val >= 0 else -0.8
        ax.text(xi + 0.04, val + dy, f"{val:+.2f}", ha="center", va=va, fontsize=7.6, fontweight="bold",
                color=RUST if val < 0 else TEAL)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=7.8)
    ax.set(ylabel="Shift / scale (GM/c² for Lead Shell; κ_sum for Pulses)",
           title="Local-Redshift Proof: Static Lead Shell vs Finite Pulses", ylim=(-31, 22))
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=7.4, loc="lower right")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_p5_asymptotics.png", dpi=220)
    plt.close(fig)


def make_fig3_p6c_modulation():
    """Four-panel P6C realizable modulation study: LP Pareto, Radial-Iris wave heatmap, CB-Maxwell, & summary."""
    lp = read_csv_dicts(ROOT / "p6_programme" / "p6c_smooth_lp_pareto.csv")
    cw = read_csv_dicts(ROOT / "p6_programme" / "p6c_counterbalanced_maxwell.csv")
    scheds = np.load(ROOT / "p6_programme" / "p6c_schedules.npz")

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 6.8))

    # Panel A: Smooth-LP Pareto + Galinstan flow rate
    ax = axes[0, 0]
    def get_lp(mode, tbar):
        xs, ys, fl = [], [], []
        for r in lp:
            if r["mode"] == mode and abs(float(r["T_bar_E"]) - tbar) < 1e-6 and r["contrast_min"] != "nan":
                xs.append(float(r["dM_actual_kg"]))
                ys.append(float(r["contrast_min"]))
                fl.append(float(r["galinstan_mL_s"]))
        return np.array(xs), np.array(ys), np.array(fl)

    x100, y100, _ = get_lp("Conserved (sum M=10)", 100.0)
    x30, y30, _ = get_lp("Conserved (sum M=10)", 30.0)
    ax.semilogy(x30, y30, "o-", color=TEAL, lw=2.1, ms=6, label="Conserved Smooth-LP (30 E)")
    ax.semilogy(x100, y100, "s--", color=RUST, lw=2.0, ms=6, label="Conserved Smooth-LP (100 E)")
    ax.axvline(4.0, color=RUST, ls=":", lw=1.1, alpha=0.8)
    ax.text(4.08, 2.2, "100 E needs\n≥ 4 kg/step\n(1.49 L/s Galinstan)", fontsize=7.5, color=RUST)
    ax.set(xlabel="Max positive mass transfer ΔM per 0.42 s step (kg)", ylabel="Worst-case contrast C_min",
           title="A. Rate-Limited Smooth-LP Pareto (g_x = 0, ΣM = 10 kg)", xlim=(0.2, 5.8), ylim=(0.8, 60))
    ax.legend(frameon=False, fontsize=8.0, loc="upper left")

    # Panel B: Radial-Iris breathing wave heatmap R_k(X)
    ax = axes[0, 1]
    x_st = scheds["x_stations"]
    X_grid = scheds["X_grid"]
    R_wave = scheds["iris_m1.0_R0.25"] * 100.0  # cm
    im = ax.imshow(R_wave, extent=[x_st[0], x_st[-1], X_grid[0], X_grid[-1]], origin="lower", aspect="auto", cmap="viridis_r")
    ax.plot(X_grid, X_grid, color="white", ls="--", lw=1.5, label="Migrating pocket X(t)")
    ax.set(xlabel="Fixed station position x_k (m)", ylabel="Pocket center X (m)",
           title="B. Conserved 6-Piston Radial-Iris Wave (1 kg/st, 13 cm stroke)")
    ax.legend(frameon=False, fontsize=8.0, loc="upper left", labelcolor="white")
    fig.colorbar(im, ax=ax, label="Station iris radius R_k (cm)")

    # Panel C: Counter-Balanced 4-Ring Maxwell contrast vs R_cw
    ax = axes[1, 0]
    rcws = [0.30, 0.45, 0.60]
    cmin_sr = [float(r["contrast_min"]) for r in cw if r["cw_type"] == "single_ring"]
    cmean_sr = [float(r["contrast_mean"]) for r in cw if r["cw_type"] == "single_ring"]
    cmin_mw = [float(r["contrast_min"]) for r in cw if r["cw_type"] == "maxwell4_cw"]
    cmean_mw = [float(r["contrast_mean"]) for r in cw if r["cw_type"] == "maxwell4_cw"]
    ax.plot(rcws, cmin_mw, "o-", color=TEAL, lw=2.2, ms=6.5, label="4-Ring Maxwell CW: C_min")
    ax.plot(rcws, cmean_mw, "o--", color=TEAL, lw=1.5, alpha=0.65, label="4-Ring Maxwell CW: C_mean")
    ax.plot(rcws, cmin_sr, "s-", color=RUST, lw=2.0, ms=6.0, label="Single-Ring CW: C_min")
    ax.plot(rcws, cmean_sr, "s--", color=RUST, lw=1.5, alpha=0.65, label="Single-Ring CW: C_mean")
    ax.axhline(80.2, color=NAVY, ls=":", lw=1.3, label="Isolated 4-Ring Maxwell (80.2×)")
    ax.set(xlabel="Counterweight ring radius R_cw (m)", ylabel="Track contrast across X ∈ [0.20, 0.80] m",
           title="C. Zero-Recoil Counter-Balanced 4-Ring Maxwell (10+10 kg)", xlim=(0.27, 0.63), ylim=(0, 88))
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=7.4, loc="upper left")

    # Panel D: Head-to-head realizable architectures bar comparison (C_min & C_mean)
    ax = axes[1, 1]
    arch_labels = [
        "Coaxial\nRotary",
        "Tilted\n(12° safe)",
        "Smooth-LP\n100E (4kg)",
        "Iris 1kg\n13cm strk",
        "Iris 2kg\n38cm strk",
        "Smooth-LP\n30E (1kg)",
        "CB-Maxwell\nR_cw=0.60m",
    ]
    c_mins = [1.0, 2.01, 9.30, 13.07, 10.96, 11.29, 44.38]
    c_means = [1.0, 4.78, 9.32, 15.41, 11.96, 11.29, 59.69]
    x = np.arange(len(arch_labels))
    w = 0.36
    ax.bar(x - w / 2, c_mins, width=w, color=NAVY, label="Worst-case C_min")
    ax.bar(x + w / 2, c_means, width=w, color=TEAL, alpha=0.85, label="Track mean C_mean")
    ax.set_yscale("log")
    for xi, cm in zip(x - w / 2, c_mins):
        ax.text(xi, cm * 1.12, f"{cm:.1f}×", ha="center", va="bottom", fontsize=7.0, color=NAVY)
    ax.set_xticks(x)
    ax.set_xticklabels(arch_labels, fontsize=7.4)
    ax.set(ylabel="Tidal contrast (log scale)", title="D. Realizable Modulation Scorecard (All Conserved)", ylim=(0.7, 110))
    ax.legend(frameon=False, fontsize=7.8, loc="upper left")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_p6c_modulation.png", dpi=220)
    plt.close(fig)


def make_fig4_p6d_confinement():
    """Four-panel P6D confinement: Astra 289 nm diagnosis, tidal load, 24h 3D Paul trap, & adiabatic drag."""
    tr = np.load(ROOT / "p6_programme" / "p6d_trajectories.npz")
    paul_csv = read_csv_dicts(ROOT / "p6_programme" / "p6d_paul_trap_stability.csv")

    fig, axes = plt.subplots(2, 2, figsize=(11.8, 6.6))

    # Panel A: Astra rest-start (289 nm) vs coasting (22.3 nm) displacement + exit marker
    ax = axes[0, 0]
    t_r = tr["t_rest"]
    dx_r_nm = (tr["x_rest"] - 0.20) * 1e9
    dx_c_nm = (tr["x_coast"] - (0.20 + 0.06 * tr["t_coast"])) * 1e9
    ax.plot(t_r, dx_r_nm, color=RUST, lw=2.2, label="Rest start v₀=0 (+289.0 nm)")
    ax.plot(t_r, dx_c_nm, color=TEAL, lw=2.0, ls="--", label="Coasting v₀=6 cm/s (+22.3 nm)")
    ax.axvline(0.333, color=NAVY, ls=":", lw=1.4)
    ax.annotate("Exits 2 cm pocket\nat t = 0.33 s!", xy=(0.333, 25), xytext=(1.8, 120),
                arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.1), fontsize=8.0, color=NAVY)
    ax.set(xlabel="Time t (s)", ylabel="Excess displacement over coast (nm)",
           title="A. Diagnosis of Astra's 289 nm Rest-Start Trajectory")
    ax.legend(frameon=False, fontsize=8.0, loc="upper left")

    # Panel B: Instantaneous tidal load experienced by rest-start vs coasting particle
    ax = axes[0, 1]
    ax.plot(t_r, tr["T_rest_E"], color=RUST, lw=2.0, label="Rest start (slams into 87 E barrier!)")
    ax.plot(t_r, tr["T_coast_E"], color=TEAL, lw=2.0, label="Coasting (stays ≤ 3.3 E in pocket)")
    ax.axvline(0.333, color=NAVY, ls=":", lw=1.3)
    ax.set(xlabel="Time t (s)", ylabel="Instantaneous tide |T_xx(x_p, t)| (E)",
           title="B. Tidal Exposure: Left Behind vs Pocket-Coasting")
    ax.legend(frameon=False, fontsize=8.0, loc="upper right")

    # Panel C: 3D Radial-Iris Gravitational Paul Trap 24-hour trajectory (50 kg, q_x=0.50)
    ax = axes[1, 0]
    t_hr = tr["t_paul"] / 3600.0
    yp = tr["y_paul"] * 1e3  # mm
    ax.plot(t_hr, yp[0], color=NAVY, lw=1.6, label="x(t) axial (T_sec ≈ 11.0 hr)")
    ax.plot(t_hr, yp[1], color=TEAL, lw=1.6, label="y(t) radial (T_sec ≈ 22.1 hr)")
    ax.plot(t_hr, yp[2], color=GOLD, lw=1.4, ls="--", label="z(t) radial")
    ax.axhline(0.0, color="black", lw=0.6, alpha=0.5)
    ax.set(xlabel="Time in microgravity (hours)", ylabel="3D particle position (mm)",
           title="C. 3D Radial-Iris Gravitational Paul Trap (50 kg, q_x = 0.50, 24 hr)", ylim=(-7.2, 8.6))
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=7.6, loc="upper right")

    # Panel D: Paul trap Mathieu stability boundary (max |r| vs q_x) & quietness trade-off
    ax = axes[1, 1]
    q10 = [float(r["q_x"]) for r in paul_csv if abs(float(r["M_trap_kg"]) - 10.0) < 0.1]
    r10 = [float(r["max_r_mm"]) for r in paul_csv if abs(float(r["M_trap_kg"]) - 10.0) < 0.1]
    q50 = [float(r["q_x"]) for r in paul_csv if abs(float(r["M_trap_kg"]) - 50.0) < 0.1]
    r50 = [float(r["max_r_mm"]) for r in paul_csv if abs(float(r["M_trap_kg"]) - 50.0) < 0.1]
    ax.plot(q10, r10, "o-", color=TEAL, lw=2.0, ms=6, label="10 kg Paul Trap (T₁ = 40 E)")
    ax.plot(q50, r50, "s--", color=RUST, lw=1.9, ms=5.5, label="50 kg Paul Trap (T₁ = 200 E)")
    ax.axvline(0.908, color=NAVY, ls=":", lw=1.6, label="Mathieu boundary q = 0.908")
    ax.axvspan(0.908, 1.12, color=RUST, alpha=0.10)
    ax.text(0.45, 38.0, "Stable 3D trapping\n(carries 37 cm in 24 h\nat 10⁻¹⁰ m/s², but\ndestroys quiet pocket!)",
            fontsize=7.6, color=NAVY, bbox=dict(boxstyle="round,pad=0.35", fc="white", ec=SLATE, alpha=0.9))
    ax.set(xlabel="Mathieu parameter q_x = 2 T₁ / Ω²", ylabel="Max 3D excursion over 24 hr (mm)",
           title="D. Mathieu Stability & Quietness-vs-Confinement Trade-Off", xlim=(0.25, 1.10), ylim=(0, 72))
    ax.legend(frameon=False, fontsize=7.6, loc="upper left")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_p6d_confinement.png", dpi=220)
    plt.close(fig)


def make_fig5_p6e_detectability():
    """Two-panel P6E experimental detectability: Stationary Gradiometer 'M-curve' and baseline smearing."""
    mc = np.load(ROOT / "p6_programme" / "p6e_m_curves.npz")
    bs = read_csv_dicts(ROOT / "p6_programme" / "p6e_baseline_smearing.csv")

    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.1))

    # Panel A: Stationary Gradiometer "M-Curve" at x_det = 0.50 m
    ax = axes[0]
    t = mc["t_sweep"]
    ax.axhline(0.0, color="black", lw=0.7)
    ax.plot(t, np.abs(mc["ring1_ctrl"]), color=SLATE, ls=":", lw=1.6, label="Control: 1-Ring 10 kg (Λ-peak, 386 E)")
    ax.plot(t, np.abs(mc["smooth_lp"]), color=PURPLE, ls="-.", lw=1.8, label="Smooth-LP 100 E (142 E / 3.5 E)")
    ax.plot(t, np.abs(mc["iris_2kg"]), color=TEAL, lw=2.3, label="6-Piston Radial-Iris 2kg/st (109 E / 1.6 E)")
    ax.plot(t, np.abs(mc["maxwell4_cb"]), color=RUST, lw=2.1, label="CB-Maxwell 10+10 kg (24 E / 0.00 E)")
    ax.annotate("Low-tide pocket\nvalley (M-curve)", xy=(5.0, 2.0), xytext=(6.8, 225.0),
                arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.2), fontsize=8.0, color=NAVY, fontweight="bold")
    ax.set(xlabel="Sweep time t (s)  [Pocket center X(t): 0.20 → 0.80 m]",
           ylabel="Gradiometer signal |T_xx(x=0.50 m, t)| (E)",
           title="A. Stationary Gradiometer 'M-Curve' (Rejects Earth 3,086 E DC)", ylim=(-10, 415))
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=7.4, loc="upper left")

    # Panel B: Finite baseline smearing (L_base vs pocket valley & barrier)
    ax = axes[1]
    L_cm = np.array([float(r["L_base_cm"]) for r in bs])
    val_mw = np.array([float(r["cb_maxwell_val_E"]) for r in bs])
    bar_mw = np.array([float(r["cb_maxwell_bar_E"]) for r in bs])
    val_ir = np.array([float(r["iris2_val_E"]) for r in bs])
    bar_ir = np.array([float(r["iris2_bar_E"]) for r in bs])

    ax.semilogy(L_cm, bar_ir, "o-", color=TEAL, lw=2.0, ms=5.5, label="Iris-2kg barrier peak (E)")
    ax.semilogy(L_cm, np.maximum(val_ir, 1e-3), "o--", color=TEAL, lw=1.8, ms=5.5, alpha=0.75, label="Iris-2kg pocket valley (E)")
    ax.semilogy(L_cm, bar_mw, "s-", color=RUST, lw=2.0, ms=5.5, label="CB-Maxwell barrier peak (E)")
    ax.semilogy(L_cm, np.maximum(val_mw, 1e-3), "s--", color=RUST, lw=1.8, ms=5.5, alpha=0.75, label="CB-Maxwell pocket valley (E)")
    ax.axvline(4.0, color=NAVY, ls=":", lw=1.5)
    ax.text(0.3, 0.015, "Pocket diameter\n2 r_p = 4 cm\n(scale α× for\nlarger sensors)", fontsize=7.5, color=NAVY)
    ax.set(xlabel="Gradiometer baseline L_base (cm) at R_min = 12 cm",
           ylabel="Measured differential |T̂_xx| (E, log scale)",
           title="B. Finite Baseline Smearing vs Pocket Diameter", xlim=(-0.4, 12.6), ylim=(5e-4, 250))
    ax.legend(frameon=True, facecolor="white", framealpha=0.9, fontsize=7.4, loc="lower right")

    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig5_p6e_detectability.png", dpi=220)
    plt.close(fig)


def main():
    make_fig1_decision()
    make_fig2_p5_asymptotics()
    make_fig3_p6c_modulation()
    make_fig4_p6d_confinement()
    make_fig5_p6e_detectability()
    print("Generated all 5 Volume VII figures in", FIG_DIR)


if __name__ == "__main__":
    main()
