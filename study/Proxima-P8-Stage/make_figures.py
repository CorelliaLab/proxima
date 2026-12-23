#!/usr/bin/env python3
"""
Generate all five publication-grade figures for Proxima Volume VIII ("Can we let go?").

Figures written to Proxima-P8-Stage/figures/:
  1. fig1_p8_hero_goes_home.png       — Continuous hero plot where the machine goes home (-120 m)
                                         and the particle stays behind at 0.60 m, with magnified
                                         last-millimetres position & velocity insets and exact
                                         external-control-end marker.
  2. fig2_p8a_controls_and_quiet_start.png — 3D convergence, falsification controls (incl. Paul vs
                                         conventional tow under 0.15 um/s transverse nudge), and
                                         initially-quiet zero-DC capture vs naive midpoint spill.
  3. fig3_p8b_withdrawal_and_protocols.png — Withdrawal impulse law (intact vs symmetric split),
                                         B1..B4-Quiet scorecard, and 24 h residual pull audit.
  4. fig4_p8c_quietness_vs_capture.png — Tidal exposure time histories, two-probe tidal drift,
                                         and RMS Tide vs Containment/Delivery Pareto plane.
  5. fig5_p8d_limits_and_liouville.png — Release-timing reversal sensitivity, held-out Monte Carlo
                                         (Open-Loop vs Closed-Loop), and Liouville phase-space ellipses.
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "p8_data"
FIGS = ROOT / "figures"
FIGS.mkdir(exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
    "figure.facecolor": "white",
    "axes.facecolor": "#fcfcfd",
})

C_BLUE = "#1d4ed8"
C_TEAL = "#0f766e"
C_ORANGE = "#d97706"
C_RED = "#dc2626"
C_PURPLE = "#7c3aed"
C_SLATE = "#334155"
C_GRAY = "#64748b"


def read_csv_rows(path):
    with open(path, "r", newline="") as f:
        return list(csv.DictReader(f))


# -----------------------------------------------------------------------------
# FIGURE 1 — HERO GRAPH: "The machine goes home and the particle stays behind"
# -----------------------------------------------------------------------------
def make_fig1_hero():
    tr = np.load(DATA / "p8b_hero_traces.npz")
    uncl = np.load(DATA / "p8b_unclamped_receiver.npz")

    t_w1 = tr["w1_t"] / 3600.0
    X_w1 = tr["w1_X"]
    Y_w1 = tr["w1_Y"]
    T_p1_0 = float(tr["w1_T_p1_0"]) / 3600.0
    T_brake_0 = float(tr["w1_T_brake_0"]) / 3600.0
    T_rel = float(tr["w1_T_rel"]) / 3600.0
    T_w_end = float(tr["w1_T_w_end"]) / 3600.0
    s_aw = tr["w1_s_after_w"]

    t_w2 = tr["w2_t"] / 3600.0
    Y_w2 = tr["w2_Y"]
    T_rel_w2 = float(tr["w2_T_rel"]) / 3600.0
    T_w_end_w2 = float(tr["w2_T_w_end"]) / 3600.0

    t_q = tr["q_t"] / 3600.0
    Y_q = tr["q_Y"]
    T_ru_q = float(tr["q_T_ru"]) / 3600.0
    T_rel_q = float(tr["q_T_rel"]) / 3600.0

    t_u = uncl["t"] / 3600.0
    x_u = uncl["Y"][0]

    # Exact 3D distance from target (0.60, 0, 0) & 3D speed for W1 and W2
    target = np.array([0.60, 0.0, 0.0])[:, None]
    r_w1_mm = np.linalg.norm(Y_w1[:3] - target, axis=0) * 1e3
    v_w1_um = np.linalg.norm(Y_w1[3:], axis=0) * 1e6
    r_w2_mm = np.linalg.norm(Y_w2[:3] - target, axis=0) * 1e3
    v_w2_um = np.linalg.norm(Y_w2[3:], axis=0) * 1e6

    # Force-free continuation from exact post-withdrawal state s_aw over 24 h
    mask_post = t_w1 >= T_w_end - 1e-9
    dt_post_s = (t_w1[mask_post] - T_w_end) * 3600.0
    r_ff_vec = s_aw[:3, None] + s_aw[3:, None] * dt_post_s[None, :]
    r_ff_mm = np.linalg.norm(r_ff_vec - target, axis=0) * 1e3
    v_ff_um = np.full_like(dt_post_s, np.linalg.norm(s_aw[3:]) * 1e6)

    fig = plt.figure(figsize=(14.5, 9.6), dpi=200)
    gs_outer = GridSpec(2, 1, height_ratios=[1.35, 1.0], hspace=0.28, figure=fig)

    # Top block: seamlessly split dual-scale y-axis so BOTH [0..0.60 m] AND [-120 m] are crisp & linear!
    gs_top = gs_outer[0].subgridspec(2, 1, height_ratios=[1.35, 0.72], hspace=0.055)
    ax_hi = fig.add_subplot(gs_top[0])
    ax_lo = fig.add_subplot(gs_top[1], sharex=ax_hi)

    # Bottom block: magnified last-few-millimetres position inset & velocity inset
    gs_bot = gs_outer[1].subgridspec(1, 2, wspace=0.22)
    ax_mm = fig.add_subplot(gs_bot[0])
    ax_vel = fig.add_subplot(gs_bot[1])

    t_max_hr = float(t_w1[-1])

    # ---- TOP UPPER STRIP: Target zone [-0.08 m, +0.68 m] ----
    ax_hi.axvspan(0.0, 60.0, color="#dbeafe", alpha=0.25, label="Transit (60 cm / 60 h)")
    ax_hi.axvspan(60.0, T_rel, color="#fef3c7", alpha=0.35, label="2-Pulse open-loop brake (X = 0.60 m)")
    ax_hi.axvspan(T_w_end, t_max_hr, color="#dcfce7", alpha=0.28, label="24 h unpowered free coast")

    ax_hi.plot(t_w1, X_w1, color=C_SLATE, lw=2.3, ls="--", label="50 kg 3-ring carriage X(t)")
    ax_hi.plot(t_w1, Y_w1[0], color=C_BLUE, lw=2.2, label="Delivered particle x(t) [B4-W1]")
    ax_hi.plot(t_u, x_u, color=C_ORANGE, lw=1.6, ls=":", label="Unclamped free target from (0.60,0,0) [pulled off-station!]")
    ax_hi.axhline(0.60, color=C_TEAL, lw=1.1, ls="-.", alpha=0.8, label="Fixed inertial target (0.60 m) [+120 m free beacon drifts 14.5 mm]")
    ax_hi.axvline(T_rel, color=C_RED, lw=1.8, ls="--")
    ax_hi.text(
        T_rel - 1.2, 0.25,
        f"EXTERNAL CONTROL ENDS\n$T_{{\\mathrm{{rel}}}} = {T_rel:.2f}\\,\\mathrm{{h}}$\n(4.2 min intact withdrawal)",
        color=C_RED, fontsize=8.4, fontweight="bold", ha="right", va="center",
        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec=C_RED, alpha=0.92),
    )
    ax_hi.annotate(
        "Particle stays behind\nat 0.60 m for 24 h\n(max drift 1.97 mm,\nres. pull 0.86 mm)",
        xy=(T_w_end + 12.0, 0.60), xytext=(T_w_end + 4.0, 0.30),
        fontsize=8.3, fontweight="bold", color=C_BLUE,
        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.4),
        bbox=dict(boxstyle="round,pad=0.3", fc="#eff6ff", ec=C_BLUE, alpha=0.95),
    )
    ax_hi.set_ylim(-0.08, 0.69)
    ax_hi.set_xlim(0.0, t_max_hr)
    ax_hi.set_ylabel("Axial position x (m)\n[Target corridor]")
    ax_hi.set_title(
        "Proxima VIII Hero Result (B4-W1, Full 3D Gravity): The Machine Goes Home (-120 m) and the Particle Stays Behind (0.60 m)",
        pad=10, fontsize=11.2,
    )
    ax_hi.spines["bottom"].set_visible(False)
    ax_hi.tick_params(labelbottom=False, bottom=False)
    ax_hi.legend(loc="upper left", ncol=2, framealpha=0.94, fontsize=7.9)

    # ---- TOP LOWER STRIP: Machine withdrawal home [-132 m, -1.0 m] ----
    ax_lo.axvspan(T_w_end, t_max_hr, color="#dcfce7", alpha=0.22)
    ax_lo.plot(t_w1, X_w1, color=C_SLATE, lw=2.4, ls="--")
    ax_lo.axvline(T_rel, color=C_RED, lw=1.8, ls="--")
    ax_lo.axhline(-120.0, color=C_GRAY, lw=1.0, ls=":")
    ax_lo.annotate(
        "50 kg carriage withdraws intact at 0.50 m/s\nto X = -120.0 m (all 3 rings kept with full gravity!)\nParked residual accel: 2.30e-13 m/s² (< 1 mm/day)",
        xy=(T_w_end + 4.0, -120.0), xytext=(32.0, -96.0),
        fontsize=8.3, color=C_SLATE, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_SLATE, lw=1.4),
        bbox=dict(boxstyle="round,pad=0.32", fc="#f8fafc", ec=C_SLATE, alpha=0.95),
    )
    ax_lo.set_ylim(-135.0, -1.0)
    ax_lo.set_yticks([-120, -80, -40, -10])
    ax_lo.set_ylabel("Carriage home\nX (m)")
    ax_lo.set_xlabel("Elapsed time t (hours)")
    ax_lo.spines["top"].set_visible(False)

    # Diagonal axis-break marks between ax_hi and ax_lo
    d = 0.008
    kwargs = dict(color=C_SLATE, clip_on=False, lw=1.2)
    ax_hi.plot((-d, +d), (-d, +d), transform=ax_hi.transAxes, **kwargs)
    ax_hi.plot((1 - d, 1 + d), (-d, +d), transform=ax_hi.transAxes, **kwargs)
    ax_lo.plot((-d, +d), (1 - d, 1 + d), transform=ax_lo.transAxes, **kwargs)
    ax_lo.plot((1 - d, 1 + d), (1 - d, 1 + d), transform=ax_lo.transAxes, **kwargs)

    # ---- BOTTOM-LEFT INSET: Last few millimetres around handoff & 24 h coast ----
    m_z1 = t_w1 >= 73.0
    m_z2 = t_w2 >= 73.0
    # Shift B4-Quiet onto relative time from its own T_rel so both show last 3.5 h before release + 24 h after!
    dt_rel_w1 = t_w1[m_z1] - T_rel
    dt_rel_w2 = t_w2[m_z2] - T_rel_w2
    dt_rel_q = t_q - T_rel_q
    m_zq = dt_rel_q >= -3.5
    r_q_mm = np.linalg.norm(Y_q[:3, m_zq] - target, axis=0) * 1e3
    v_q_um = np.linalg.norm(Y_q[3:, m_zq], axis=0) * 1e6

    ax_mm.axvspan(0.0, (T_w_end - T_rel), color="#fee2e2", alpha=0.6, label="Finite withdrawal (4.2 min)")
    ax_mm.axvspan(T_w_end - T_rel, 24.1, color="#dcfce7", alpha=0.22)
    ax_mm.plot(dt_rel_w1, r_w1_mm[m_z1], color=C_BLUE, lw=2.2, label="B4-W1 Intact Home (-120 m): max 1.97 mm")
    ax_mm.plot(t_w1[mask_post] - T_rel, r_ff_mm, color=C_RED, lw=1.5, ls="--", label="Force-free continuation (diff 0.86 mm < 1 mm)")
    ax_mm.plot(dt_rel_w2, r_w2_mm[m_z2], color=C_TEAL, lw=1.8, ls="-.", label="B4-W2 Split Park (+-8 m): max 1.59 mm (diff 0.03 mm)")
    ax_mm.plot(dt_rel_q[m_zq], r_q_mm, color=C_PURPLE, lw=1.5, ls=":", label="B4-Quiet (0.02 E start -> Home): max 2.88 mm")
    ax_mm.axvline(0.0, color=C_RED, lw=1.4, ls="--")
    ax_mm.axhline(2.0, color=C_ORANGE, lw=1.1, ls=":", label="Handoff pos target (2.0 mm)")
    ax_mm.axhline(10.0, color=C_GRAY, lw=1.0, ls="--", alpha=0.7)
    ax_mm.text(0.4, 10.22, "24 h release corridor ceiling (10.0 mm)", color=C_GRAY, fontsize=7.8, ha="left", fontweight="bold")
    ax_mm.set_xlim(-3.5, 24.2)
    ax_mm.set_ylim(0.0, 11.2)
    ax_mm.set_xlabel("Time relative to end of control, $t - T_{\\mathrm{rel}}$ (hours)")
    ax_mm.set_ylabel("3D distance from target (0.60, 0, 0) [mm]")
    ax_mm.set_title("Magnified View: Final Millimetres & 24 h Free Coast")
    ax_mm.legend(loc="center right", bbox_to_anchor=(0.99, 0.58), fontsize=7.5, framealpha=0.94)

    # ---- BOTTOM-RIGHT INSET: Corresponding 3D Velocity ----
    ax_vel.axvspan(0.0, (T_w_end - T_rel), color="#fee2e2", alpha=0.6)
    ax_vel.axvspan(T_w_end - T_rel, 24.1, color="#dcfce7", alpha=0.22)
    ax_vel.plot(dt_rel_w1, v_w1_um[m_z1], color=C_BLUE, lw=2.2, label="B4-W1 Intact (-120 m): handoff 0.013 um/s")
    ax_vel.plot(t_w1[mask_post] - T_rel, v_ff_um, color=C_RED, lw=1.4, ls="--", label="Force-free speed (const after withdrawal)")
    ax_vel.plot(dt_rel_w2, v_w2_um[m_z2], color=C_TEAL, lw=1.8, ls="-.", label="B4-W2 Split (+-8 m): zero withdrawal impulse!")
    ax_vel.plot(dt_rel_q[m_zq], v_q_um, color=C_PURPLE, lw=1.5, ls=":", label="B4-Quiet (0.02 E start): handoff 0.0004 um/s")
    ax_vel.axvline(0.0, color=C_RED, lw=1.4, ls="--")
    ax_vel.axhline(0.05, color=C_ORANGE, lw=1.2, ls=":", label="Handoff speed target (0.050 um/s)")
    ax_vel.set_xlim(-3.5, 24.2)
    ax_vel.set_ylim(0.0, 0.22)
    ax_vel.set_xlabel("Time relative to end of control, $t - T_{\\mathrm{rel}}$ (hours)")
    ax_vel.set_ylabel("3D speed in target frame ($\\mu$m/s)")
    ax_vel.set_title("Corresponding Velocity Through Braking, Withdrawal & 24 h Coast")
    ax_vel.legend(loc="upper right", fontsize=7.6, framealpha=0.94)

    fig.subplots_adjust(left=0.075, right=0.98, top=0.94, bottom=0.065)
    out = FIGS / "fig1_p8_hero_goes_home.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


# -----------------------------------------------------------------------------
# FIGURE 2 — P8A: Verification, Controls & Quiet-Start Capture
# -----------------------------------------------------------------------------
def make_fig2_p8a():
    conv_rows = read_csv_rows(DATA / "p8a_convergence.csv")
    ctrl_rows = read_csv_rows(DATA / "p8a_controls.csv")
    q_rows = read_csv_rows(DATA / "p8a_quiet_capture.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.9), dpi=200)

    ax = axes[0]
    labels_c = [
        "Lab vs\nCarriage\n(24 h)", "Lab vs\nCarriage\n(84 h)",
        "Quad\nn_phi=24", "Quad\nn_phi=48", "Quad\nn_phi=96",
        "Step\n300 s", "Step\n30 s",
    ]
    errs = [8.88e-16, 1.41e-11] + [float(r["max_3d_err_m"]) for r in conv_rows]
    colors_c = [C_TEAL, C_TEAL, C_BLUE, C_BLUE, C_BLUE, C_ORANGE, C_PURPLE]
    xs = np.arange(len(labels_c))
    ax.bar(xs, errs, color=colors_c, edgecolor="#1e293b", linewidth=0.7, alpha=0.88)
    ax.set_yscale("log")
    ax.set_ylim(1e-16, 1e-9)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels_c, fontsize=7.4)
    ax.set_ylabel("Max 3D disagreement (m)")
    ax.set_title("A. Independent 3D Convergence\n& Frame Agreement")
    for x, val in zip(xs, errs):
        ax.text(x, val * 1.8, f"{val:.1e}", ha="center", va="bottom", fontsize=6.8)

    ax = axes[1]
    short_names = [
        "Paul Trap\n(baseline)",
        "Paul Trap\n(+0.15 um/s y)",
        "Conv. Tow\n(exact v0=0)",
        "Conv. Tow\n(+0.15 um/s y)",
        "Gravity OFF",
        "4-Ring Maxwell",
        "Frozen mid\n(28.5 cm)",
        "Frozen t=0",
        "Single 50 kg\nring",
    ]
    pick_keys = [
        "Working 3-ring Paul trap (Astra baseline)",
        "Working Paul trap (+0.15 um/s transverse!)",
        "Conventional 50 kg far-field tow (exact v0=0)",
        "Conventional 50 kg tow (+0.15 um/s transverse)",
        "Gravity OFF (zero-force control)",
        "Equal-mass 50 kg 4-ring Maxwell at X(t)",
        "Radii FROZEN at midpoint (R=28.5 cm)",
        "Radii FROZEN at t=0 (R_c=12, R_f=45 cm)",
        "Equal-mass 50 kg single ring at X(t)",
    ]
    by_name = {r["label"]: r for r in ctrl_rows}
    vals_off = []
    bar_cols = []
    annots = []
    for k in pick_keys:
        r = by_name[k]
        mo = float(r["max_off_mm"])
        vals_off.append(mo)
        if r["outcome"] == "SPILLED":
            bar_cols.append(C_RED)
            annots.append(f"SPILLED @ {float(r['t_end_hr']):.1f} h")
        elif mo > 20.0:
            bar_cols.append(C_ORANGE)
            annots.append(f"DRIFTED {mo:.1f} mm")
        else:
            bar_cols.append(C_TEAL)
            annots.append(f"HELD ({mo:.1f} mm)")

    ys = np.arange(len(short_names))[::-1]
    ax.barh(ys, vals_off, color=bar_cols, edgecolor="#1e293b", lw=0.7, alpha=0.88)
    ax.axvline(20.0, color=C_BLUE, ls="--", lw=1.2, label="20 mm transit target")
    ax.axvline(50.0, color=C_RED, ls=":", lw=1.2, label="50 mm spill bound")
    ax.set_yticks(ys)
    ax.set_yticklabels(short_names, fontsize=7.6)
    ax.set_xlim(0.0, 74.0)
    ax.set_xlabel("Max 3D separation from carriage (mm)")
    ax.set_title("B. Falsification Controls:\nWhat Alternating Focusing Buys")
    for y, v, txt in zip(ys, vals_off, annots):
        ax.text(v + 1.0, y, txt, va="center", ha="left", fontsize=7.2, fontweight="bold")
    ax.legend(loc="upper right", fontsize=7.3, framealpha=0.94)

    ax = axes[2]
    q_labels = [
        "Naive midpoint\nramp (6 cyc)\nInit |T|=48.2 E",
        "Zero-DC quiet\nramp (4 cyc)\nInit |T|=0.02 E",
        "Zero-DC quiet\nramp (8 cyc)\nInit |T|=0.02 E",
    ]
    q_max = [float(r["max_off_mm"]) for r in q_rows]
    q_arr = [float(r["off_arr_mm"]) if r["spilled"] != "True" else 50.0 for r in q_rows]
    q_cols = [C_RED if r["spilled"] == "True" else C_TEAL for r in q_rows]
    xq = np.arange(len(q_labels))
    w = 0.36
    ax.bar(xq - w / 2, q_max, width=w, color=q_cols, edgecolor="#1e293b", lw=0.7, label="Max transit offset (mm)")
    ax.bar(xq + w / 2, q_arr, width=w, color=[C_ORANGE if c == C_RED else C_BLUE for c in q_cols],
           edgecolor="#1e293b", lw=0.7, alpha=0.85, label="Arrival offset at 60 cm (mm)")
    ax.axhline(20.0, color=C_BLUE, ls="--", lw=1.1, label="20 mm transit target")
    ax.axhline(50.0, color=C_RED, ls=":", lw=1.1, label="50 mm spill bound")
    ax.set_xticks(xq)
    ax.set_xticklabels(q_labels, fontsize=7.8)
    ax.set_ylim(0.0, 58.0)
    ax.set_ylabel("3D offset from carriage (mm)")
    ax.set_title("C. Capture from Initially Quiet Source\n(Distinct from Initial Loading)")
    for i, r in enumerate(q_rows):
        if r["spilled"] == "True":
            ax.text(i, 51.5, f"SPILLED @ {float(r['t_end_hr']):.1f} h", ha="center", color=C_RED, fontweight="bold", fontsize=8.0)
        else:
            ax.text(i, float(r["max_off_mm"]) + 1.5, f"CAPTURED\nmax {float(r['max_off_mm']):.2f} mm", ha="center", color=C_TEAL, fontweight="bold", fontsize=7.8)
    ax.legend(loc="upper right", fontsize=7.2)

    fig.tight_layout()
    out = FIGS / "fig2_p8a_controls_and_quiet_start.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


# -----------------------------------------------------------------------------
# FIGURE 3 — P8B: Withdrawal Impulse Law, End-to-End Scorecard & Residual Pull
# -----------------------------------------------------------------------------
def make_fig3_p8b():
    w_rows = read_csv_rows(DATA / "p8b_withdrawal_impulse.csv")
    s_rows = read_csv_rows(DATA / "p8b_delivery_scorecard.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.9), dpi=200)

    ax = axes[0]
    intact_120 = [r for r in w_rows if r["mode"] == "intact" and float(r["dist_m"]) > 50.0]
    split_8 = [r for r in w_rows if r["mode"] == "split" and abs(float(r["dist_m"]) - 8.0) < 0.1]
    vw_i = np.array([float(r["v_w_m_s"]) for r in intact_120])
    dv_i = np.array([float(r["dv_withdraw_um_s"]) for r in intact_120])
    vw_s = np.array([float(r["v_w_m_s"]) for r in split_8])
    dv_s = np.array([float(r["dv_withdraw_um_s"]) for r in split_8])
    vw_line = np.logspace(-2, 0, 100)
    dv_analyt = (6.6743e-11 * 50.0 / (0.45 * vw_line)) * 1e6

    ax.loglog(vw_line, dv_analyt, color=C_GRAY, ls="--", lw=1.4, label="Analytic impulse $GM/(R_{\\max} v_w)$")
    ax.loglog(vw_i, dv_i, "o-", color=C_BLUE, lw=2.0, ms=6.5, label="Intact 50 kg -> -120 m (3D exact)")
    ax.loglog(vw_s, dv_s, "s-", color=C_TEAL, lw=2.0, ms=6.5, label="Symmetric split +-8 m (zero recoil!)")
    ax.axhline(0.05, color=C_ORANGE, ls=":", lw=1.4, label="Handoff speed ceiling (0.05 um/s)")
    ax.set_xlabel("Withdrawal cruise speed $v_w$ (m/s)")
    ax.set_ylabel("Withdrawal impulse $|\\Delta v|_w$ ($\\mu$m/s)")
    ax.set_title("A. Withdrawal Impulse Scaling\n(All 50 kg Gravity Kept)")
    ax.set_ylim(1e-5, 2.0)
    ax.legend(loc="lower left", fontsize=7.5)

    ax = axes[1]
    ax.fill_between([0, 2.0], [0, 0], [0.05, 0.05], color="#dcfce7", alpha=0.65, label="Astra Handoff Pass Box (<=2 mm, <=0.05 um/s)")
    ax.axvline(2.0, color=C_TEAL, ls="--", lw=1.1)
    ax.axhline(0.05, color=C_TEAL, ls="--", lw=1.1)

    short_p = ["B1 Raw 60h", "B2 Turn-Pt", "B3 Ramp-Dn", "B4-1P (1-pulse)", "B4-W1/W2 (2P)", "B4-Quiet (2P)"]
    pick_idx = [0, 1, 2, 3, 4, 6]
    cols_p = [C_RED, C_ORANGE, C_RED, C_PURPLE, C_BLUE, C_TEAL]
    # Clean non-overlapping text positions
    txt_pos = [(2.25, 0.33), (3.45, 0.020), (4.20, 0.27), (2.40, 0.078), (0.62, 0.075), (0.38, 0.008)]
    for idx, sp, col, (tx, ty) in zip(pick_idx, short_p, cols_p, txt_pos):
        r = s_rows[idx]
        hr = float(r["hoff_pos_mm"])
        hv = float(r["hoff_spd_um_s"])
        fl = r["flags_THRP"]
        mk = "*" if fl == "PPPP" else "o"
        sz = 135 if fl == "PPPP" else 55
        ax.scatter([hr], [hv], s=sz, c=[col], marker=mk, edgecolors="#0f172a", zorder=5)
        ax.annotate(f"{sp}\n[{fl}]", xy=(hr, hv), xytext=(tx, ty),
                    fontsize=7.3, fontweight="bold" if fl == "PPPP" else "normal", color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.85, alpha=0.7))
    ax.set_xlim(0.0, 6.2)
    ax.set_ylim(-0.015, 0.40)
    ax.set_xlabel("Handoff 3D position error (mm)")
    ax.set_ylabel("Handoff 3D speed ($\\mu$m/s)")
    ax.set_title("B. Handoff Performance vs Astra Target\n(Single-Pulse Miss vs 2-Pulse PPPP)")
    ax.legend(loc="upper left", fontsize=7.4)

    ax = axes[2]
    bar_names = ["Return\nto X=0", "B1 Raw\n60 h", "B2 Turn\nPoint", "B4-1P\n(1-pulse)", "B4-W1\nIntact", "B4-W2\nSplit +-8m", "B4-Quiet\nIntact"]
    dr24 = [1108.9, float(s_rows[0]["max_post_24h_mm"]), float(s_rows[1]["max_post_24h_mm"]),
            float(s_rows[3]["max_post_24h_mm"]), float(s_rows[4]["max_post_24h_mm"]),
            float(s_rows[5]["max_post_24h_mm"]), float(s_rows[6]["max_post_24h_mm"])]
    resp = [1102.2, float(s_rows[0]["res_pull_24h_mm"]), float(s_rows[1]["res_pull_24h_mm"]),
            float(s_rows[3]["res_pull_24h_mm"]), float(s_rows[4]["res_pull_24h_mm"]),
            float(s_rows[5]["res_pull_24h_mm"]), float(s_rows[6]["res_pull_24h_mm"])]
    xb = np.arange(len(bar_names))
    w = 0.36
    ax.bar(xb - w / 2, dr24, width=w, color=C_BLUE, alpha=0.85, edgecolor="#1e293b", lw=0.6, label="24 h Max Drift (target <=10 mm)")
    ax.bar(xb + w / 2, resp, width=w, color=C_ORANGE, alpha=0.88, edgecolor="#1e293b", lw=0.6, label="24 h Residual Pull (target <1 mm)")
    ax.set_yscale("log")
    ax.axhline(10.0, color=C_BLUE, ls="--", lw=1.1)
    ax.axhline(1.0, color=C_ORANGE, ls=":", lw=1.2)
    ax.set_xticks(xb)
    ax.set_xticklabels(bar_names, fontsize=7.2)
    ax.set_ylim(0.01, 2500.0)
    ax.set_ylabel("24-hour displacement (mm, log scale)")
    ax.set_title("C. Post-Withdrawal 24 h Stability\n& Force-Free Residual Pull")
    ax.legend(loc="upper right", fontsize=7.1)

    fig.tight_layout()
    out = FIGS / "fig3_p8b_withdrawal_and_protocols.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


# -----------------------------------------------------------------------------
# FIGURE 4 — P8C: Quietness vs Capture & Delivery Pareto Plane
# -----------------------------------------------------------------------------
def make_fig4_p8c():
    tr = np.load(DATA / "p8c_tidal_traces.npz")
    rows = read_csv_rows(DATA / "p8c_quietness_comparison.csv")

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.9), dpi=200)

    ax = axes[0]
    for k_t, k_T, lbl, col, lw in [
        ("paul_t", "paul_T", "3-Ring Paul (RMS 156 E, 0.4% quiet)", C_RED, 1.5),
        ("p50_t", "p50_T", "Pulsed 50% (RMS 145 E, 51% quiet)", C_ORANGE, 1.5),
        ("ger_t", "ger_T", "l=4 Gerlich Stat. (RMS 0.1 E, 100% quiet)", C_PURPLE, 1.7),
        ("fb_t", "fb_T", "Closed-Loop Cubic (RMS <0.01 E, 100% quiet)", C_TEAL, 2.0),
    ]:
        tt = tr[k_t] / 3600.0
        TT = np.maximum(tr[k_T], 1e-4)
        m = tt <= 14.0
        ax.semilogy(tt[m], TT[m], color=col, lw=lw, label=lbl)
    ax.axhline(1.0, color=C_SLATE, ls="--", lw=1.0, label="1.0 E quietness threshold")
    ax.set_xlim(0.0, 14.0)
    ax.set_ylim(1e-4, 1000.0)
    ax.set_xlabel("Elapsed time (hours, first 14 h shown)")
    ax.set_ylabel("Path tide $|\\lambda|_{\\max}$ (Eötvös, log scale)")
    ax.set_title("A. Instantaneous Tidal Exposure\nAlong Actual Particle Path")
    ax.legend(loc="lower right", fontsize=7.1, framealpha=0.92)

    ax = axes[1]
    for k_t, k_s, lbl, col, lw in [
        ("paul_t", "paul_sep", "3-Ring Paul (max 1997 um)", C_RED, 1.5),
        ("p50_t", "p50_sep", "Pulsed 50% (max 2742 um)", C_ORANGE, 1.5),
        ("fb_t", "fb_sep", "Closed-Loop Cubic (max 119 um)", C_TEAL, 1.9),
        ("ger_t", "ger_sep", "l=4 Gerlich Stat. (max 4.0 um)", C_PURPLE, 1.7),
    ]:
        tt = tr[k_t] / 3600.0
        ss = np.maximum(np.abs(tr[k_s]), 0.1)
        ax.semilogy(tt, ss, color=col, lw=lw, label=lbl)
    ax.set_xlim(0.0, 60.0)
    ax.set_ylim(0.5, 5000.0)
    ax.set_xlabel("Transit time (hours)")
    ax.set_ylabel("Two-probe $|\\Delta r_{12}|$ ($\\mu$m, 2 mm init sep)")
    ax.set_title("B. Two-Probe Differential Drift\n(Finite-Body Tidal Shear)")
    ax.legend(loc="lower right", fontsize=7.3, framealpha=0.92)

    ax = axes[2]
    ax.fill_between([1e-3, 1.0], [0.1, 0.1], [10.0, 10.0], color="#dcfce7", alpha=0.55, label="Target corner (<1 E & <=10 mm)")
    ax.axvline(1.0, color=C_TEAL, ls="--", lw=1.0)
    ax.axhline(20.0, color=C_BLUE, ls=":", lw=1.0, label="20 mm containment ceiling")

    # Explicit non-overlapping (tx, ty) coordinates in data space!
    pts_cfg = [
        (1, "4-Ring Maxwell\n(SP 13h)", C_GRAY, "X", (0.12, 36.0)),
        (2, "3-Ring Paul\n(TRAPPED)", C_RED, "o", (18.0, 2.5)),
        (3, "Pulsed 50%\n(TRAPPED, 51% quiet)", C_ORANGE, "D", (12.0, 10.5)),
        (4, "Pulsed 25%\n(SP 13h, Mathieu!)", C_RED, "x", (30.0, 24.0)),
        (5, "l=4 Gerlich\n(Stat. ONLY)", C_PURPLE, "s", (0.28, 4.4)),
        (6, "l=4 Gerlich Moving\n(SP 13h)", C_PURPLE, "X", (3.2, 68.0)),
        (7, "Closed-Loop Cubic\n(DEL 2.69 mm, PPPP!)", C_TEAL, "*", (0.004, 5.5)),
    ]
    for idx, lbl, col, mk, (tx, ty) in pts_cfg:
        r = rows[idx]
        rms_t = max(float(r["rms_path_E"]), 0.004)
        y_val = float(r["max_off_mm"])
        sz = 180 if mk == "*" else 65
        ax.scatter([rms_t], [y_val], s=sz, c=[col], marker=mk, edgecolors="#0f172a" if mk != "x" else None, zorder=6)
        ax.annotate(lbl, xy=(rms_t, y_val), xytext=(tx, ty),
                    fontsize=7.0, fontweight="bold" if mk in ("*", "o") else "normal", color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.75, alpha=0.65))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.002, 500.0)
    ax.set_ylim(1.0, 105.0)
    ax.set_xlabel("Path RMS tide (Eötvös, log scale)")
    ax.set_ylabel("Max 3D offset during transit (mm)")
    ax.set_title("C. Quietness vs Capture Pareto Plane\n(Open-Loop Wall vs Closed-Loop Cubic)")
    ax.legend(loc="lower left", fontsize=7.0, framealpha=0.92)

    fig.tight_layout()
    out = FIGS / "fig4_p8c_quietness_vs_capture.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


# -----------------------------------------------------------------------------
# FIGURE 5 — P8D: Sensitivity, Held-Out Monte Carlo & Liouville Conservation
# -----------------------------------------------------------------------------
def make_fig5_p8d():
    sw_rows = read_csv_rows(DATA / "p8d_single_sweeps.csv")
    mc = np.load(DATA / "p8d_mc_summary.npz")
    liou = np.load(DATA / "p8d_liouville.npz")

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 5.0), dpi=200)

    ax = axes[0]
    dt_rows = [r for r in sw_rows if r["param"] == "dt_rel_s"]
    tau_rows = [r for r in sw_rows if r["param"] == "dtau_brk_s"]
    xs_dt = np.array([float(r["value"]) for r in dt_rows])
    ys_dt = np.minimum(np.array([float(r["max_post_24h_mm"]) for r in dt_rows]), 200.0)
    xs_tau = np.array([float(r["value"]) for r in tau_rows])
    ys_tau = np.minimum(np.array([float(r["max_post_24h_mm"]) for r in tau_rows]), 200.0)

    ax.semilogy(xs_dt, ys_dt, "o-", color=C_BLUE, lw=2.0, ms=5.5, label="Pulse 2 start shift $\\delta t_{\\mathrm{rel}}$ (s)")
    ax.semilogy(xs_tau, ys_tau, "s--", color=C_ORANGE, lw=1.8, ms=5.0, label="Pulse 2 duration shift $\\delta\\tau_2$ (s)")
    ax.axhline(10.0, color=C_TEAL, ls="--", lw=1.2, label="10 mm 24 h release pass ceiling")
    ax.axvline(0.0, color=C_GRAY, ls=":", lw=1.0)
    ax.set_ylim(1.0, 420.0)
    ax.set_xlabel("Timing shift from nominal open-loop schedule (s)")
    ax.set_ylabel("24 h max drift from target (mm, log scale)")
    ax.set_title("A. Release Timing Sensitivity\n(Small Shift Reverses Open-Loop Delivery)")
    ax.legend(loc="upper center", fontsize=7.4, framealpha=0.94)

    ax = axes[1]
    cats = ["L1 Drag-Free\nOpen-Loop\nB4-W1", "L1 Drag-Free\nClosed-Loop\nCubic 1 um",
            "L2 Moderate\nOpen-Loop\nB4-W1", "L2 Moderate\nClosed-Loop\nCubic 1 um"]
    keys = ["L1_DragFreeLab_OpenLoop_B4_W1", "L1_DragFreeLab_ClosedLoop_Cubic_1um",
            "L2_ModerateEng_OpenLoop_B4_W1", "L2_ModerateEng_ClosedLoop_Cubic_1um"]
    pass_pct = [100.0 * int(mc[f"{k}_pass_all"]) / int(mc[f"{k}_N"]) for k in keys]
    pass_cnt = [f"{int(mc[f'{k}_pass_all'])}/{int(mc[f'{k}_N'])}" for k in keys]
    med_24 = [float(np.median(mc[f"{k}_post24"])) for k in keys]
    bcols = [C_ORANGE, C_TEAL, C_RED, C_BLUE]
    xb = np.arange(len(cats))
    ax.bar(xb, pass_pct, color=bcols, edgecolor="#1e293b", lw=0.8, alpha=0.88)
    ax.set_ylim(0.0, 122.0)
    ax.set_xticks(xb)
    ax.set_xticklabels(cats, fontsize=7.6)
    ax.set_ylabel("Held-out full delivery rate (%, all 4 criteria)")
    ax.set_title("B. Held-Out Monte Carlo (seed=202699, N=50)\nOpen-Loop Fragility vs Closed-Loop Robustness")
    for x, pct, cnt, med in zip(xb, pass_pct, pass_cnt, med_24):
        ax.text(x, pct + 2.5, f"{cnt}\n({pct:.0f}%)\nmed {med:.1f}mm", ha="center", va="bottom", fontsize=7.4, fontweight="bold")

    ax = axes[2]
    x_in, vx_in = liou["ol_x_in"], liou["ol_vx_in"]
    x_ol, vx_ol = liou["ol_x_hoff"], liou["ol_vx_hoff"]
    x_cl, vx_cl = liou["cl_x_end"], liou["cl_vx_end"]
    rat_ol = float(liou["ratio_ol_x_hoff"])
    rat_cl = float(liou["ratio_cl_compress"])

    ax.fill(np.append(x_in, x_in[0]), np.append(vx_in, vx_in[0]), color=C_BLUE, alpha=0.22, ec=C_BLUE, lw=1.8,
            label="Initial cloud ($\\pm 0.25$ mm, $\\pm 0.02\\,\\mu$m/s)")
    ax.fill(np.append(x_ol, x_ol[0]), np.append(vx_ol, vx_ol[0]), color=C_ORANGE, alpha=0.25, ec=C_ORANGE, lw=1.8,
            label=f"Open-Loop B4-W1 handoff (area = {rat_ol:.4f}x!)")
    ax.scatter(x_cl, vx_cl, s=22, color=C_TEAL, zorder=6,
               label=f"Closed-Loop Cubic +24 h ({rat_cl:,.0f}x compression!)")
    ax.annotate("Tight pinpoint\n(-2.7 mm from intact\nwithdrawal impulse)",
                xy=(float(np.mean(x_cl)), float(np.mean(vx_cl))), xytext=(-2.65, 0.16),
                fontsize=7.0, color=C_TEAL, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.0))
    ax.axhline(0.0, color=C_GRAY, lw=0.7)
    ax.axvline(0.0, color=C_GRAY, lw=0.7)
    ax.set_xlabel("Axial offset from target $x - x_{\\mathrm{ref}}$ (mm)")
    ax.set_ylabel("Axial velocity $v_x$ ($\\mu$m/s)")
    ax.set_title("C. Liouville Phase-Space Audit\n(Open-Loop Shears; Feedback Cools)")
    ax.legend(loc="lower left", fontsize=7.0, framealpha=0.94)

    fig.tight_layout()
    out = FIGS / "fig5_p8d_limits_and_liouville.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"Saved {out}")


def main():
    make_fig1_hero()
    make_fig2_p8a()
    make_fig3_p8b()
    make_fig4_p8c()
    make_fig5_p8d()
    print("=== ALL 5 PROXIMA VIII FIGURES GENERATED ===")


if __name__ == "__main__":
    main()
