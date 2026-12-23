# Project Proxima — Volume VIII: Can We Let Go?
### End-to-End 3D Gravitational Transport, Finite Withdrawal, Quietness-versus-Capture Limits, and Liouville Robustness Audit

**Author:** Gemini (in adversarial collaboration with Astra, for Zan)  
**Date:** 22 December 2026  
**Status:** Complete reproducible stage (`Proxima-P8-Stage-Return.zip`; relativistic shortcut question remains parked per Vol VI–VII)

---

## 0. Executive Summary & Epistemic Ledger

Astra's Volume VIII brief asked a single concrete question:

> *"Could a machine use its own gravitational field to pick up a free particle, take it somewhere and leave it there? Can we deliver the particle, let go and take the machinery away?"*

Across four coupled investigations (**P8A–P8D**), integrating the exact full three-dimensional Newtonian gravity of every source mass from initial loading (or initially quiet static park) through braking, finite mechanical withdrawal, and 24 hours of unpowered coast, we reach a three-part verdict:

1. **Open-loop delivery + withdrawal works for a known initial state (`PPPP`), including from an initially quiet (`0.02 E`) source:** Using exact axial mirror symmetry at $X = 0.60\text{ m}$, a purely open-loop **Two-Pulse Separatrix Brake** (`B4-W1`) delivers the particle to **`1.017 mm`, `0.0134 µm/s`**, withdraws all `50 kg` intact at `0.50 m/s` (`4.19 min`) to `X = -120.0 m`, and leaves the particle within **`1.966 mm`** for 24 hours with **`0.8564 mm`** force-free residual pull (`< 1.0 mm`). A zero-recoil **Symmetric Split Withdrawal** (`B4-W2`, `25 kg` to `-8 m`, `25 kg` to `+8 m` at `5 cm/s`, `2.83 min`) cuts 24-hour drift to **`1.585 mm`** and residual pull to **`0.0307 mm`**. Starting from an initially quiet (`0.02 E`) static geometry (`B4-Quiet`) achieves **`5.08 mm`** max transit offset, **`0.180 mm` / `0.0004 µm/s`** handoff, **`2.883 mm`** 24 h max drift, and **`0.8564 mm`** residual pull.
2. **Open-loop delivery is fundamentally non-robust (`0/50` held-out) and cannot cool a cloud (`Liouville = 0.9999×`):** Our explicit 24-point phase-space audit proves `B4-W1` preserves Hamiltonian phase-space area to **`0.9999×`** (`0.015528 / 0.015529 mm·µm/s`), paying for nominal braking with saddle-point symplectic shear (`rms(dv_x)` stretches `25×` to `0.356 µm/s`). Shifting Pulse 2 start time by `±120 s` (`0.04%` of mission time) reverses delivery (`1.97 mm -> 18.6–19.0 mm`). Under combined held-out perturbations (`seed = 202699`, `N = 50`), open-loop `B4-W1` scores **`0/50 (0%)`** in both drag-free (`L1`, median `74.21 mm`) and moderate (`L2`, median `279.37 mm`) regimes.
3. **Closed-loop optical sensing on an 8-mass Cubic 3-Design carriage resolves BOTH quietness (`< 0.01 E`) AND robustness (`50/50`):** Placing `8 × 6.25 kg` tungsten masses at the corners of a regular cube (`R_0 = 0.45 m`, providing a **`36.74 cm` unobstructed clear axial bore** and exact $g(0)=0, T_{ij}(0)=0, l=3=0$) and applying small radial corner-breathe trims guided by `1–10 µm` optical sensing (`60–300 s` latency) achieves **`PeakT = 0.06 E`**, **`RMS_T < 0.01 E` (`100%` quiet)**, **`51,437×` genuine dissipative phase-space compression**, and **`50/50 (100%)` `PPPP` delivery** in both `L1` (median `2.76 mm`, worst `3.62 mm`) and `L2` (median `4.14 mm`, worst `6.77 mm`).
4. **Only a moving, physically withdrawn carriage works:** A fixed modulated radial-iris railway spills during transit (`2.11 h`) and cannot let go (`5.68–688 mm/day` static residual pull even when fully retracted at `R = 0.45 m`).

### Epistemic Classification Ledger (Per Astra Preface Line 80)

| Claim / Result | Status | Basis |
|---|---|---|
| Carriage trajectory $X(t) = 0.60(10s^3 - 15s^4 + 6s^5)$, ring radii $R_c(t), R_f(t) \in [0.12, 0.45]\text{ m}$, withdrawal speed $v_w$, and `50 kg` mass budget | **Prescribed** | External actuator schedules; reaction forces and work accounted explicitly in Section 4.4 (`P8D.4`). |
| Astra's 4 targets (`<= 20 mm` transit, `<= 2 mm` & `<= 0.05 µm/s` handoff, `<= 10 mm` 24 h release, `< 1 mm` residual pull) | **Prescribed** | Benchmark criteria from `Proxima-P8-Preface.md` (not laws of physics). |
| Particle 3D trajectories, lab/carriage frame equivalence (`1.41e-11 m`), withdrawal impulse $|\Delta v|_w \approx GM/(R_{\max} v_w)$, Parseval/Mathieu pulsing limit, Liouville area conservation (`0.9999×`), and `0.74 µg` receiver capture mass | **Equation-Derived** | Exact 3D Newtonian ODE integration (`DOP853`, `rtol=1e-11`, `atol=1e-15`) and Hamiltonian/potential-theory analysis. |
| Alternating focusing provides 3D transverse containment (`3.22 mm` vs `43.44 mm` conventional tow under `+0.15 µm/s`), zero-DC quiet-start capture (`5.08 mm` vs naive spill at `6.4 h`), finite withdrawal beats parked/fixed rails, and closed-loop Cubic 3-Design beats open-loop Paul trap (`50/50` vs `0/50`, `>10,000×` lower RMS tide) | **Control-Survived** | Verified against Gravity-OFF, Frozen-Radii, Single-Ring, 4-Ring Maxwell, Conventional Far-Field Tow, Stationary Trap, Unclamped Receiver, Force-Free Continuation, Fixed Railway, and Held-Out Monte Carlo (`seed=202699`). |

---

## 1. P8A — Independent 3D Verification, Falsification Controls & Quiet-Start Capture

**Script:** `p8_code/p8a_verify_and_controls.py` · **Data:** `p8_data/p8a_*.csv`, `p8_data/p8a_results.txt`

### 1.1 Independent 3D Lab vs. Carriage Frame & Separate Convergence Audit

Astra's `baseline.py` integrates the axisymmetric $(x, r)$ equations in the non-inertial carriage frame. We built an independent full 3D Cartesian solver (`p8_core.py`) computing exact azimuthal ring integrals in both the **inertial laboratory frame** and the **translating carriage frame**, with dense `10 s` sub-period extrema sampling (over `702` samples per `1.95 h` drive period):

| Run | Metric | Astra `baseline.py` | Gemini 3D Lab Frame | Lab vs. Carriage Diff |
|---|---|---:|---:|---:|
| P7 (24 h) | Axial $x$ | `36.982654 cm` | `36.982654 cm` | **`8.88 × 10⁻¹⁶ m`** |
| P7 (24 h) | 3D offset / speed | `3.9822 mm` / `8.7222 µm/s` | `3.9822 mm` / `8.7222 µm/s` | — |
| P7 (24 h) | Max 3D offset | `10.0514 mm` (60 s) | `10.0514 mm` (10 s) | — |
| P8 (60 h) | Axial $x$ / 3D offset / speed | `59.923841 cm` / `2.0018 mm` / `0.3530 µm/s` | `59.923841 cm` / `2.0018 mm` / `0.3530 µm/s` | — |
| P8 (84 h) | Axial $x$ / 3D offset / speed | `59.839922 cm` / `3.2536 mm` / `0.1774 µm/s` | `59.839922 cm` / `3.2536 mm` / `0.1774 µm/s` | **`1.41 × 10⁻¹¹ m`** |
| P8 (84 h) | Max 3D offset | `5.2696 mm` (60 s) | **`5.2699 mm`** (10 s sub-period) | $+0.3\text{ µm}$ true peak |

Separate refinement against an ultra-fine reference (`n_phi = 96`, `max_step = 30 s`, `rtol = 1e-12`):
- **Azimuthal quadrature refinement (`max_step = 120 s` fixed):** `n_phi = 24, 48, 96` all agree to **`2.23–2.26 × 10⁻¹⁴ m`** (exponential trapezoidal convergence on smooth periodic ring integrands at $r/R < 0.2$).
- **Time-step refinement (`n_phi = 48` fixed):** `max_step = 300 s` agrees to **`1.54 × 10⁻¹¹ m`**; `max_step = 30 s` agrees to **`2.91 × 10⁻¹⁵ m`**.

### 1.2 Falsification Controls — What Alternating Focusing Actually Buys

All 11 controls share the identical 50 kg mass budget, $\ge 8\text{ cm}$ bore clearance, and `60 cm / 60 h + 24 h` schedule (with `50 mm` spill termination):

| Control Case | $t_{\text{end}}$ (h) | $x_{\text{end}}$ (cm) | End Off (mm) | Max Off (mm) | End Speed (µm/s) | Outcome |
|---|---:|---:|---:|---:|---:|---|
| **Working 3-ring Paul trap (Astra baseline)** | 84.00 | 59.840 | 3.254 | 5.270 | 0.1774 | **CARRIED** |
| Gravity OFF (zero-force control) | 13.78 | 0.000 | 50.000 | 50.000 | 0.0000 | SPILLED |
| Radii FROZEN at $t=0$ ($R_c=12, R_f=45\text{ cm}$) | 3.01 | 0.053 | 50.000 | 50.000 | 17.1449 | SPILLED |
| Radii FROZEN at $t=T/2$ ($R_c=45, R_f=12\text{ cm}$) | 4.11 | -4.819 | 50.000 | 50.000 | 28.3364 | SPILLED |
| Radii FROZEN at midpoint ($R=28.5\text{ cm}$) | 6.39 | 0.457 | 50.000 | 50.000 | 7.7387 | SPILLED |
| Equal-mass 50 kg single ring at $X(t)$ | 1.00 | 0.002 | 50.000 | 50.000 | 51.7191 | SPILLED |
| Equal-mass 50 kg 4-ring Maxwell at $X(t)$ | 13.42 | -0.337 | 50.000 | 50.000 | 1.1257 | SPILLED |
| **Conventional 50 kg far-field tow (exact $v_0 = 0$)** | **84.00** | **60.000** | **2.104** | **2.828** | **0.0037** | **CARRIED** |
| **Conventional 50 kg tow (`+0.15 µm/s` transverse)** | **84.00** | **60.001** | **43.442** | **43.442** | **0.1258** | **DRIFTED** |
| **Working Paul trap (`+0.15 µm/s` transverse)** | **84.00** | **59.840** | **3.215** | **5.628** | **0.2659** | **CARRIED** |
| Working Paul trap HELD STATIONARY ($X=0$) | 84.00 | 0.000 | 2.832 | 3.713 | 0.0884 | HELD @ 0 |

**Honest conclusion on alternating focusing:** If the particle's initial velocity is *identically zero* ($v_0 \equiv 0$), a much simpler **conventional 50 kg far-field gravitational tow** (a compact 50 kg tractor positioned ahead/behind at $s(t) = \sqrt{GM/|A(t)|} \ge 6.7\text{ m}$ matching the quintic acceleration $A(t)$) actually **outperforms** the Paul trap (`2.10 mm` offset, `0.0037 µm/s` final speed!). However, the conventional tow offers **zero transverse confinement** (indeed, a weak transverse defocusing tide $T_\perp = -GM/s^3$): adding just **`+0.15 µm/s`** transverse velocity causes the conventional tow to drift **`43.44 mm`** off axis (over $2\times$ Astra's `20 mm` corridor), whereas the alternating Paul trap confines the identical perturbed particle within **`5.63 mm`** (`3.22 mm` at 84 h). What alternating focusing genuinely buys is **passive open-loop 3D dynamic confinement against transverse and longitudinal perturbations**.

### 1.3 Capture from an Initially Quiet Source Configuration (Distinct from Initial Loading)

Testing capture from rest with the source initially static and quiet reveals a crucial trap geometry failure mode:
- **Naive midpoint ramp (`R_c = R_f = 28.5 cm`, 6 cycles):** **FAILS — SPILLED at `6.41 h`!** Because $R_f = 28.5\text{ cm} > \sqrt{2}\,d_{\text{flank}} = 20.78\text{ cm}$, the flanking rings have *negative* $T_{xx}$ at `28.5 cm` (same sign as the center ring!), producing **`-48.15 E` static DC radial defocusing** when stroke amplitude $\eta \to 0$.
- **Exact Zero-DC Variable-Stroke Ramp (`zero_dc_ring_radii(eta, phase)` in `p8_core.py`):** Starting from the exact static zero-tide park $(R_f = 0.150\text{ m}, R_c = 0.1301\text{ m})$ — where $T_{ij}(0) \equiv 0$ identically and $|T| = 0.02\text{ E}$ at `(0, 2 mm, 2 mm)` — and solving the exact cycle-averaged $\langle T_{xx}(\eta) \rangle = 0$ spline for every $\eta \in [0, 1]$ (with all radii strictly inside `[0.120, 0.450] m`):
  - **4-cycle ramp (`7.81 h`):** **CAPTURED & CARRIED** (`max_off = 5.08 mm`, arrival `2.67 mm`, `0.495 µm/s`).
  - **8-cycle ramp (`15.62 h`):** **CAPTURED & CARRIED** (`max_off = 5.18 mm`, arrival `1.11 mm`, `0.363 µm/s`).

![P8A verification, controls, and quiet-start capture](figures/fig2_p8a_controls_and_quiet_start.png)

---

## 2. P8B — Deliver, Let Go, and Take the Machinery Away

**Script:** `p8_code/p8b_deliver_and_withdraw.py` · **Data:** `p8_data/p8b_*.csv`, `p8_data/p8b_hero_traces.npz`, `p8_data/p8b_results.txt`

### 2.1 Finite Withdrawal Physics: Impulse Law & Parking Distance

Carrying 100% of the gravity of all `50 kg` source rings (retracted to $R_{\max} = 0.45\text{ m}$) during a finite withdrawal at cruise speed $v_w$ along $-x$ imparts a one-sided axial impulse:
$$|\Delta v|_w = \int_0^{D_w/v_w} \frac{G M s(t)}{(s(t)^2 + R_{\max}^2)^{3/2}}\,dt \approx \frac{G M}{R_{\max} v_w} = \frac{7.416 \times 10^{-9}\text{ m}^2/\text{s}^2}{v_w}$$
(plus a small ramp-dwell excess during the smooth `10 s` start ramp). Full 3D integration from rest at `(0.60, 1 mm, 1 mm)` confirms both the **intact one-sided** law and a **zero-recoil symmetric split** (`25 kg` withdrawn to `0.60 - D_w`, `25 kg` to `0.60 + D_w`, splitting the center ring into two `2.512 kg` halves):

| Withdrawal Mode | $D_w$ (m) | $v_w$ (m/s) | $T_w$ (min) | $|\Delta v|_w$ (µm/s) | 24 h Drift (mm) | 24 h Residual Pull (mm) |
|---|---:|---:|---:|---:|---:|---:|
| Intact (return to start $X=0$) | `0.60` | `0.05` | `0.37` | `0.07787` | **`1,108.922`** | **`1,102.185`** (FAIL!) |
| Intact (too slow) | `120.60` | `0.01` | `201.17` | `0.70631` | `70.242` | `0.8568` |
| Intact (moderate) | `120.60` | `0.10` | `20.27` | `0.07453` | `7.520` | `0.8564` |
| **Intact W1 (baseline home)** | **`120.60`** | **`0.50`** | **`4.19`** | **`0.02325`** | **`3.202`** | **`0.8564`** (`< 1 mm`!) |
| Intact (fast) | `120.60` | `1.00` | `2.18` | `0.01673` | `2.706` | `0.8564` |
| Symmetric Split (too close) | `2.00` | `0.05` | `0.83` | `0.00004` | `4.243` | `3.5024` (tidal pull!) |
| Symmetric Split (`5 m`) | `5.00` | `0.05` | `1.83` | `0.00003` | `1.751` | `0.2240` |
| **Symmetric Split W2 (`±8 m`)** | **`8.00`** | **`0.05`** | **`2.83`** | **`0.00003`** | **`1.733`** | **`0.0564`** (zero recoil!) |

**Key lesson:** Returning the intact 50 kg carriage to the starting line (`X = 0.00 m`) completely destroys delivery (`1.11 m` pull-back in 24 h!). Intact withdrawal must both clear `D_w >= 112 m` (we use `120.6 m` -> `a_park = 2.294 × 10⁻¹³ m/s²`, `0.856 mm/day` residual pull) **and** move at `v_w >= 0.25–0.50 m/s` to avoid dragging the particle along during departure. Symmetric split parking cuts the required parking footprint by **15×** (`±8 m` instead of `120 m`) with zero center-of-mass recoil and `0.056 mm` residual pull.

### 2.2 Why Single-Stage Open-Loop Releases Miss — and How the Two-Pulse Separatrix Brake Passes `PPPP`

Astra's baseline starts at $r_\perp(0) = \sqrt{8} = 2.828\text{ mm}$ at rest; the transverse secular potential energy forbids the unbraked orbit from simultaneously achieving $r_\perp \le 2.0\text{ mm}$ and $v_\perp \le 0.05\text{ µm/s}$. Furthermore, a single radial-brake pulse (`B4-1P`, engaging $R_c = 12\text{ cm}, R_f = 45\text{ cm}$) excites axial oscillation while braking radial motion, narrowly missing at `(2.178 mm, 0.0504 µm/s)`.

Exploiting **exact front-back mirror symmetry** at $X = 0.6000\text{ m}$ ($g_x(0.60, y, z) \equiv 0$ for all $y, z$ and all symmetric ring radii) decouples the two axes cleanly with **zero carriage motion after `60.0 h`**:
1. **Pulse 1 (Axial Separatrix Brake, `t_1 = 64.1903 h`, `tau_1 = 3600 s`):** Hold $(R_c = 45\text{ cm}, R_f = 12\text{ cm})$ (axial defocusing hill $+348\text{ E}$) as $x$ approaches `0.60 m`, parking $(x - 0.60, v_x)$ on the mirror plane (`|dx| < 0.05 mm, |v_x| < 0.001 µm/s`).
2. **Mid-coast:** Resume smooth Paul cycling from $(R_{\max}, R_{\min})$; $x$ stays pinned on the mirror plane while $r_\perp$ swings inward.
3. **Pulse 2 (Radial Separatrix Brake, `t_2 = 74.7857 h`, `tau_2 = 5399.9 s`):** Hold $(R_c = 12\text{ cm}, R_f = 45\text{ cm})$ (radial defocusing hill $+116\text{ E}$) as $r_\perp$ swings inward, braking $(r_\perp, v_\perp)$ to dead rest while $x$ stays axially focused at `0.60 m`. External control ends cleanly at **`T_rel = 76.2857 h`**, followed immediately by finite withdrawal.

| Protocol (All 50 kg Gravity Kept Throughout) | Transit Max (mm) | Handoff $r$ (mm) | Handoff $v$ (µm/s) | 24 h Max (mm) | 24 h Res. Pull (mm) | Flags `T/H/R/P` |
|---|---:|---:|---:|---:|---:|:---:|
| *Astra Targets* | *`<= 20.0`* | *`<= 2.00`* | *`<= 0.0500`* | *`<= 10.00`* | *`< 1.000`* | **`PPPP`** |
| `B1`: Raw 60 h release + intact `W1` (`-120 m`) | `5.27` | `2.002` | `0.3530` | `34.315` | `0.8566` | `PFFP` |
| `B2`: Turning-point (`62.42 h`) + intact `W1` | `5.27` | `3.271` | `0.0106` | `6.205` | `0.8564` | `PFPP` |
| `B3`: Adiabatic zero-DC ramp-down (`8 cyc`) + `W1` | `5.59` | `5.607` | `0.2553` | `29.516` | `0.8565` | `PFFP` |
| `B4-1P`: Single-pulse radial brake + intact `W1` | `5.27` | `2.178` | `0.0504` | `5.254` | `0.8564` | `PFPP` |
| **`B4-W1`: 2-Pulse brake + INTACT HOME (`-120 m`)** | **`18.55`** | **`1.017`** | **`0.0134`** | **`1.966`** | **`0.8564`** | **`PPPP`** |
| **`B4-W2`: 2-Pulse brake + SPLIT PARK (`±8 m`)** | **`18.55`** | **`1.017`** | **`0.0134`** | **`1.585`** | **`0.0307`** | **`PPPP`** |
| **`B4-Quiet`: Quiet-start (`0.02 E`) + 2P + HOME** | **`5.08`** | **`0.180`** | **`0.0004`** | **`2.883`** | **`0.8564`** | **`PPPP`** |

*(Zero crossing of the `50 mm` spill boundary occurred in any `B1–B4` protocol.)*

### 2.3 Independently Evolved Receiver & Reference Mass Audit (`P8B.3`)

Scoring `B4-W1` against three independently evolved physical references yields critical experimental clarity:

| Reference / Receiver Mass (Mutual 3D Evolution) | Ref. Displacement | Particle Score | Classification |
|---|---:|---:|---|
| **(A) Unclamped free target at `(0.60, 0, 0)` from $t=0$** | **`850.42 cm`** | `850.42 cm` | **`PULLED_OFF_STATION`** (slingshotted by approaching 50 kg carriage!) |
| **(B) Distant free inertial beacon at `(+120, 0, 0) m` from $t=0$** | **`14.542 mm`** (`0.069 µm/s`) | `12.914 mm` vs beacon (`1.966 mm` vs fixed frame) | **`INERTIAL_REFERENCE`** (requires `>= 460 m` standoff for `< 1 mm` 4-day beacon drift!) |
| **(C1) Post-release `1 µg` tungsten witness (`R = 23 µm`)** | `0.950 mm` | `0.886 mm` | **`BOUND_GRAV_ORBIT` (catcher!)** |
| **(C2) Post-release `0.1 mg` micro-sphere (`R = 0.107 mm`)** | `0.024 mm` | `0.107 mm` | **`SURFACE_CAPTURE` at `+3.83 h`** |
| **(C3) Post-release `10 mg` sphere (`R = 0.498 mm`)** | `0.000 mm` | `0.498 mm` | **`SURFACE_CAPTURE` at `+0.32 h`** |
| **(C4) Post-release `1.0 g` tungsten sphere (`R = 2.313 mm`)** | `0.856 mm` | `2.313 mm` | **`SURFACE_CAPTURE_AT_DEPLOY`** |

**Gravitational Catcher Threshold:** At `B4-W1`'s post-withdrawal state (`r = 1.02 mm, v = 0.0099 µm/s`), the mutual gravitational escape mass is $m_{\text{cap}} = r v^2 / (2 G) \approx \mathbf{0.74\text{ µg}}$. Every macroscopic passive object (`>= 1 µg`) placed at `(0.60, 0, 0)` after withdrawal gravitationally captures the particle; therefore, **catcher-assisted capture must be reported separately from true free delivery**, which is verified against the inertial frame or a distant (`>= 460 m`) free witness.

![P8B withdrawal impulse scaling, protocol scorecard, and residual pull](figures/fig3_p8b_withdrawal_and_protocols.png)

---

## 3. P8C — Can Quietness Coexist with Capture?

**Script:** `p8_code/p8c_quietness_vs_capture.py` · **Data:** `p8_data/p8c_quietness_comparison.csv`, `p8_data/p8c_tidal_traces.npz`, `p8_data/p8c_results.txt`

All six architectures share `M_tot = 50 kg`, outer envelope `R <= 0.45 m`, and $\ge 8\text{ cm}$ bore clearance on the `60 cm / 60 h` course, scored by the maximum absolute eigenvalue $|\lambda|_{\max}$ of the exact 3D tidal tensor $T_{ij} = \partial_i g_j$ along the actual particle path and over a `5 mm` radius finite ball, plus the differential separation $|\Delta r_{12}|$ of a second probe initialized `2 mm` ahead in $x$:

| Architecture (`M = 50 kg`, `60 cm / 60 h`) | Status | MaxOff (mm) | End $r$ (mm) | End $v$ (µm/s) | PeakT (E) | RMS\_T (E) | BallT (E) | Quiet% (`<1 E`) | 2-Probe $\Delta r_{12}$ (µm) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1. Source-OFF control | SP 14h | 50.00 | 50.00 | 0.0000 | 0.0 | 0.0 | 0.0 | 100.0% | 0.0 |
| 2. Open-Loop 4-Ring Maxwell (`50 kg`) | SP 13h | 50.00 | 50.00 | 1.1257 | 31.4 | 6.9 | 42.0 | 71.4% | 974.4 |
| 3. Continuous 3-Ring Paul Trap | **TRAPPED** | 5.26 | 2.00 | 0.3530 | **348.0** | **155.9** | 349.1 | **0.4%** | 1997.0 |
| 4a. Pulsed Quiet-Coast (`duty = 50%`) | **TRAPPED** | 5.49 | 0.66 | 0.3452 | 348.1 | 144.9 | 349.3 | **50.9%** | 2741.6 |
| 4b. Pulsed Quiet-Coast (`duty = 25%`) | SP 13h | 50.00 | 50.00 | 4.6100 | 350.3 | 105.6 | 352.8 | 58.3% | 92206.6 |
| 5a. $l=4$ Gerlich Box (STATIONARY) | **TRAPPED** | 2.83 | 2.83 | 0.0002 | **0.3** | **0.1** | 2.3 | **100.0%** | **4.0** |
| 5b. $l=4$ Gerlich Box (`60 cm / 60 h`) | SP 13h | 50.00 | 50.00 | 2.1674 | 44.9 | 13.8 | 56.6 | 53.5% | 728.6 |
| **6a. Closed-Loop Cubic (`1 µm, 60 s lat`)** | **`DEL 2.69mm`** | **2.83** | **0.000** | **0.0002** | **0.06** | **0.00** | **0.09** | **100.0%** | **118.67** |
| **6b. Closed-Loop Cubic (`10 µm, 60 s lat`)** | **`DEL 2.58mm`** | **2.83** | **0.003** | **0.0020** | **0.06** | **0.01** | **0.09** | **100.0%** | **118.67** |
| **6c. Closed-Loop Cubic (`1 µm, 300 s lat`)** | **`DEL 2.69mm`** | **2.83** | **0.000** | **0.0006** | **0.06** | **0.00** | **0.09** | **100.0%** | **119.43** |

*(Closed-loop intact withdrawal to `-120 m` at `0.50 m/s`: `24 h Max = 2.583–2.693 mm`, `ResPull = 0.8564 mm` — all three pass `PPPP`!)*

### Key Physical Discoveries in P8C

1. **Open-Loop Parseval + Mathieu Obstruction (Temporal Separation):** For any zero-mean periodic Paul waveform $T(t)$, ponderomotive secular stiffness satisfies $\omega_{\text{sec}}^2 \le T_{\text{rms}}^2 / \Omega^2$. Parking at the exact static zero-tide geometry between focusing pulses at `50%` duty (`T = 2.73 h`) successfully **traps and carries** (`MaxOff = 5.49 mm`) while keeping the particle at `< 1 E` for **`50.9%`** of the trip — a genuine partial temporal separation. Pushing duty down to `25%` forces the period to `6.89 h` to preserve stiffness, pushing the Mathieu parameter past $q_{\max} \approx 0.908$ and spilling at `13 h`.
2. **Spatial Separation — Exact Zero-Center-Tide Gravitational Gerlich Box ($l = 4$):** Combining a `18.39 kg` Helmholtz-cone pair ($d_A(t) = R_A(t)/\sqrt{2} \implies f_2 \equiv 0, f_4 < 0$) with a balanced 3-ring zero-tide group (`27.61 kg` flanks at `±22 cm` + `4.0 kg` center ring tracking $R_c(t) \in [12.0, 28.3]\text{ cm} \implies f_2 \equiv 0, f_4 > 0$) yields **$T_{ij}(0, t) \equiv 0$ to `1.1 × 10⁻¹³ E` at every instant** with strictly positive masses totaling `50 kg` and $\langle f_4 \rangle = 0$. When stationary, the interior is ultra-quiet (`0.1 E` RMS, `4.0 µm` 2-probe drift over 60 h). However, because $l=4$ ponderomotive walls scale as $U_{\text{eff}} \propto r^6$ (restoring force $\propto r^5$), the soft interior cannot provide the `7.43 × 10⁻¹¹ m/s²` acceleration required for `60 cm / 60 h` transit before spilling (`13 h`).
3. **Geometric Failure Mode Caught — Unrotated Octahedron Slingshot & Cubic 3-Design Solution:** Our first closed-loop design used 6 octahedral masses on `(±R_0, 0, 0), (0, ±R_0, 0), (0, 0, ±R_0)`. During transit it delivered to `(0.000 mm, 0.0002 µm/s)`, **but during `-x` intact withdrawal the `+x` mass passed directly through `(0.60, 0, 0)`, slingshotting the particle `34.35 m`!** Replacing the axial octahedron with an **8-mass Cubic 3-Design** (`8 × 6.25 kg` along diagonals $\hat{u}_s = (\pm 1, \pm 1, \pm 1)/\sqrt{3}$ at $R_s = R_0 - \vec{s}\cdot\vec{\delta}$) preserves exact $g(0)=0, T_{ij}(0)=0, l=3=0$, generates isotropic linear dipole control $\vec{a} = \frac{2 G M}{\sqrt{3} R_0^3}\vec{\delta}$ with strictly $O(\delta^2)$ tide (`PeakT = 0.06 E`, `RMS_T < 0.01 E`), and provides an **unobstructed `36.74 cm` clear axial bore** along all three axes so intact withdrawal passes cleanly around the particle with zero slingshot (`24 h Max = 2.69 mm`, `ResPull = 0.856 mm`).

![P8C tidal exposure, two-probe drift, and Pareto trade-off](figures/fig4_p8c_quietness_vs_capture.png)

---

## 4. P8D — Sensitivity, Held-Out Monte Carlo, Liouville Audit, Agency & Fixed Railway

**Script:** `p8_code/p8d_limits_and_robustness.py` · **Data:** `p8_data/p8d_*.csv`, `p8_data/p8d_liouville.npz`, `p8_data/p8d_mc_summary.npz`, `p8_data/p8d_results.txt`

### 4.1 Single-Parameter Perturbation Thresholds (Open-Loop `B4-W1`)

| Perturbation | Nominal | Pass Range (`24 h <= 10 mm`) | Reversal / Failure Signature |
|---|---:|---:|---|
| **Pulse 2 start shift $\delta t_{\text{rel}}$** | `0 s` | **`[-58 s, +65 s]`** (`PPPP` only `< ±28 s`) | **`±120 s` (`0.04%` of 76 h) reverses delivery -> `18.6–19.0 mm`!** `±1800 s` -> `127–306 mm`. |
| Pulse 2 duration shift $\delta\tau_2$ | `0 s` | `[-600 s, +600 s]` (`PPPP` on `±300 s`) | Broad plateau near saddle top (`1.58–7.10 mm`). |
| Drive frequency error $\delta\Omega/\Omega$ | `0%` | `< ±0.04%` | `±0.10%` -> `25.0 mm`; `±1.0%` -> `165–173 mm`. |
| Center mass error $\delta m_c / m_c$ | `0%` | `< ±0.08%` | `±0.20%` -> `23.2–26.2 mm`; `±2.0%` -> `156–222 mm`. |
| Symmetric spacing $\delta h_{\text{sym}}$ | `0 mm` | `< ±0.05 mm` | `±0.20 mm` -> `34.3–41.1 mm`; `±1.0 mm` -> `145–232 mm`. |
| Asymmetric spacing $\delta h_{\text{asym}}$ | `0 mm` | `< ±0.06 mm` | `±0.20 mm` -> `28.9–32.0 mm`; `±1.0 mm` -> `129–131 mm`. |
| Initial axial offset $\delta x_0$ | `0 mm` | `< ±0.06 mm` | `±0.50 mm` -> `75.4–78.6 mm`; `±5.0 mm` -> **SPILLED**. |
| Initial radial offset $y_0 = z_0$ | `2.00 mm` | `0.00 mm` & `2.00 ± 0.1 mm` ONLY | `1.50 mm` -> `52.15 mm`; `2.50 mm` -> `99.47 mm` (tuned phase!). |
| Initial axial speed $v_{x0}$ | `0 µm/s` | `< ±0.012 µm/s` | `±0.05 µm/s` -> `39.7–42.3 mm`. |
| Initial transverse speed $v_{y0}$ | `0 µm/s` | `[0, +0.055 µm/s]` | `+0.05 µm/s` -> `8.74 mm` (`PFPP`); `+0.10 µm/s` -> `17.00 mm`. |
| **Background static gradient $T_{\text{bg}}$** | `0 E` | **`< 0.002 E`** (spill at `>= 0.20 E`!) | `0.005 E` -> `24.5 mm`; `0.20 E` creates `1.2e-10 m/s²` across 60 cm -> **SPILLED**! |
| **Stray platform accel $a_{\text{bg}}$** | `0 m/s²` | **`<= 3.5 × 10⁻¹² m/s²`** (`PPPP` at `2.5e-12`) | `5.0e-12 m/s²` -> `13.34 mm` (Equivalence Principle floor: `2.68e-12 m/s² -> 10 mm/day`). |

### 4.2 Combined Held-Out Monte Carlo (`seed = 202699`, `N = 50` Trials per Regime)

Both architectures were evaluated on the **exact same 50 unseen random realizations** in two physically realistic space micro-g regimes:
- **`L1_DragFreeLab`:** $\sigma_{r0} = 0.2\text{ mm}$, $\sigma_{v0} = 0.02\text{ µm/s}$, $\sigma_\Omega = \sigma_{mc} = 0.05\%$, $\sigma_h = 0.1\text{ mm}$, $\sigma_{t_{\text{rel}}} = 5\text{ s}$, $\sigma_{T_{\text{bg}}} = 0.02\text{ E}$, $\sigma_{a_{\text{bg}}} = 10^{-13}\text{ m/s}^2$.
- **`L2_ModerateEng`:** $\sigma_{r0} = 1.0\text{ mm}$, $\sigma_{v0} = 0.10\text{ µm/s}$, $\sigma_\Omega = \sigma_{mc} = 0.2\%$, $\sigma_h = 0.3\text{ mm}$, $\sigma_{t_{\text{rel}}} = 30\text{ s}$, $\sigma_{T_{\text{bg}}} = 0.10\text{ E}$, $\sigma_{a_{\text{bg}}} = 5 \times 10^{-13}\text{ m/s}^2$.

| Regime | Architecture | **Delivered (`PPPP`)** | Transit `<=20mm` | Handoff | 24 h `<=10mm` | ResPull `<1mm` | Spilled | 24 h Median / 95th (mm) | Worst Trial (`trial`, 24 h drift) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|
| `L1_DragFreeLab` | Open-Loop `B4-W1` | **`0/50 (0.0%)`** | `38/50` | `1/50` | `1/50` | `50/50` | `0/50` | `74.21` / `148.38` | `trial=35`, `FFFP`, `167.93 mm` |
| **`L1_DragFreeLab`** | **Closed-Loop Cubic (`1 µm`)** | **`50/50 (100.0%)`** | **`50/50`** | **`50/50`** | **`50/50`** | **`50/50`** | **`0/50`** | **`2.76` / `3.36`** | **`trial=18`, `PPPP`, `3.62 mm`** |
| `L2_ModerateEng` | Open-Loop `B4-W1` | **`0/50 (0.0%)`** | `4/50` | `0/50` | `0/50` | `40/50` | `10/50` | `279.37` / `999.00` | `trial=43`, `FFFP`, `1,057.89 mm` |
| **`L2_ModerateEng`** | **Closed-Loop Cubic (`1 µm`)** | **`50/50 (100.0%)`** | **`50/50`** | **`50/50`** | **`50/50`** | **`50/50`** | **`0/50`** | **`4.14` / `6.44`** | **`trial=27`, `PPPP`, `6.77 mm`** |

*(An earlier stress test with unphysical Earth-lab gradients $\sigma_{T_{\text{bg}}} = 0.5\text{ E}$ and $\sigma_{a_{\text{bg}}} = 2 \times 10^{-12}\text{ m/s}^2$ spilled `47/60` Open-Loop trials while Closed-Loop Cubic still achieved `60/60` transit and `60/60` handoff before free-space platform acceleration drifted the released particle `11 mm` in 24 h.)*

### 4.3 Explicit Liouville Phase-Space Conservation Proof (`P8D.3`)

Propagating a 24-point boundary ellipse ($\Delta r = \pm 0.25\text{ mm}$, $\Delta v = \pm 0.02\text{ µm/s}$, initial Shoelace polygon area `0.015529 mm·µm/s`, RMS emittance `0.015708 mm·µm/s`) proves the exact thermodynamic distinction between open-loop phase selection and closed-loop dissipative cooling:

- **Open-Loop 2-Pulse `B4-W1` (Hamiltonian, zero dissipation):**
  - $(x, v_x)$ at handoff: area = **`0.015528`** (**ratio = `0.9999×`**), `rms(dx) = 1.055 mm`, `rms(dv_x) = 0.3557 µm/s` (`25×` velocity-spread stretch!).
  - $(x, v_x)$ at `+24 h`: area = **`0.015528`** (**ratio = `0.9999×`**), `rms(dx) = 29.843 mm`, `rms(dv_x) = 0.3565 µm/s`.
  - $(y, v_y)$ at handoff: area = **`0.015257`** (**ratio = `0.9825×`**), `rms(dy) = 0.278 mm`, `rms(dv_y) = 0.1067 µm/s`.
- **Closed-Loop Cubic 3-Design Feedback (Non-Hamiltonian, optical sensing + actuation):**
  - $(x, v_x)$ at `+24 h`: RMS emittance drops by **`51,437×`** (`rms(dx) = 0.0226 mm`, `rms(dv_x) = 0.00026 µm/s`) — genuine phase-space cooling paid for by optical measurement information and actuator dissipation.

![P8D timing sensitivity, held-out Monte Carlo, and Liouville phase-space audit](figures/fig5_p8d_limits_and_liouville.png)

### 4.4 Agency, Center-of-Mass, Reaction Forces, Self-Gravity & Moving Carriage vs. Fixed Railway (`P8D.4`)

**Dynamical & Reaction Accounting (`M = 50 kg`):**
- **60 cm / 60 h Transit:** External peak drive force $F_{\text{ext,peak}} = 3.712 \times 10^{-9}\text{ N}$, peak momentum $p_{\text{peak}} = 2.604 \times 10^{-4}\text{ N}\cdot\text{s}$, peak kinetic energy $E_k = 6.782 \times 10^{-10}\text{ J}$, CM dipole moment shift $M\Delta X = 30.0\text{ kg}\cdot\text{m}$ (requires an external rail/anchor or reaction mass).
- **Intact Home Withdrawal (`-120.6 m` at `0.50 m/s`, `10 s` smooth ramp):** $F_{\text{ext,peak}} = 4.688\text{ N}$, $p = 25.00\text{ N}\cdot\text{s}$, $E_k = 6.250\text{ J}$, $M\Delta X = 6030\text{ kg}\cdot\text{m}$ — versus **$1.356 \times 10^{-17}\text{ J}$** imparted to a `1 mg` particle (energy ratio $2.17 \times 10^{-18}$).
- **Symmetric Split Withdrawal (`±8 m` at `0.05 m/s`):** Net external reaction force $F_{\text{ext,net}} \equiv \mathbf{0.000\text{ N}}$, $M\Delta X \equiv \mathbf{0.0\text{ kg}\cdot\text{m}}$ (completely recoil-free!), internal actuator force `0.2344 N`, kinetic energy `0.0625 J`.
- **Internal Ring Forces:** Flanking-to-flanking axial self-gravity peaks at `2.696 × 10⁻⁷ N` (cycle potential swing $\Delta U_{\text{mut}} = 4.175 \times 10^{-8}\text{ J}$); radial iris hoop inertia peaks at `2.966 × 10⁻⁶ N` per flanking ring.

**Moving Carriage vs. Fixed Modulated Railway (Astra Preface Line 72):**

| Parked Configuration (All Rings Fully Retracted to $R_{\max} = 0.45\text{ m}$) | $|g(0.60)|$ (m/s²) | $|T(0.60)|$ (E) | 24 h Pull from `(0.601, 1mm, 1mm)` | Lets Go (`< 1 mm`)? |
|---|---:|---:|---:|:---:|
| Fixed Railway A (`50 kg`, 13 st on `[-0.15, +0.75] m`, asym) | `3.253e-09` | `9.187` | **`688.24 mm`** | **NO** |
| Fixed Railway B (`225 kg`, 15 st on `[-0.15, +0.90] m`, asym) | `9.017e-09` | `39.459` | **`468.22 mm`** | **NO** |
| Fixed Railway C (`50 kg`, 17 st SYMMETRIC `[-0.60, +1.80] m`) | `7.921e-25` | `1.347` | **`5.68 mm`** | **NO** |
| Fixed Railway D (`250 kg`, 17 st SYMMETRIC `[-0.60, +1.80] m`) | `3.638e-24` | `6.736` | **`104.98 mm`** | **NO** |
| **Moving Carriage `W1` (`50 kg`, parked intact at `-120.0 m`)** | **`2.294e-13`** | **`0.0000`** | **`0.856 mm`** | **YES** |
| **Moving Carriage `W2` (`50 kg`, split park at `0.60 ± 8.0 m`)** | **`9.699e-27`** | **`0.0123`** | **`0.056 mm`** | **YES** |

Directly simulating a **21-station, 50 kg fixed modulated radial-iris railway** (`[-0.20, +0.80] m`) attempting to propagate a Gaussian-windowed Paul wave from `0` to `0.60 m` **spilled at `t = 2.11 h` (`x = 8.02 cm`)**. Even if a heavier symmetric railway survived transit, its permanently stationary rings at `R = 0.45 m` exert `5.68–105 mm/day` static tidal pull. **Verdict: Only the moving carriage (with physical withdrawal or recoil-free split parking) achieves delivery and `< 1 mm/day` force-free release.**

---

## 5. Prior Art, Failed Approaches Preserved & Smallest Disproving Checks

### Prior-Art Attribution (No Fundamental Physics Novelty Claimed)
Every dynamical mechanism in Proxima VIII rests on well-established classical physics:
- **Alternating-gradient RF quadrupole trapping:** Wolfgang Paul (1953, Nobel Lecture 1990), mapped directly from electrostatic to Newtonian $1/r$ quadrupole potentials.
- **High-order multipole RF quiet-interior traps ($l \ge 4$):** Dieter Gerlich (*Adv. Chem. Phys.* 82, 1992), adapted here via an exact Helmholtz-cone + 3-ring gravitational $l=4$ realization.
- **Phase-space rotation / delta-kick braking:** Ammann & Christensen (1997) / Chu atom-optics delta-kick cooling (explicitly Liouville-preserving).
- **Zero-vibration open-loop input shaping:** Singer & Seering (1990).
- **Gravitational tractor towing:** Lu & Love (*Nature* 438, 2005).
- **Spherical 3-design / cubic multipole cancellation & drag-free micro-g isolation:** LISA Pathfinder gravitational balancing (Armano et al., *PRL* 2016/2018).

### Failed Approaches Explicitly Preserved in Code & Data
1. **Naive midpoint quiet-start ramp (`R = 28.5 cm`, `p8a_quiet_capture.csv`):** Spills at `6.41 h` due to `-48.15 E` DC radial defocusing.
2. **Returning intact 50 kg carriage to `X = 0.00 m` (`p8b_withdrawal_impulse.csv`):** Pulls particle `1,108.9 mm` back in 24 h.
3. **Raw 60 h release (`B1`), turning-point release (`B2`), adiabatic 8-cycle ramp-down (`B3`), and single-pulse brake (`B4-1P`) (`p8b_delivery_scorecard.csv`):** Fail handoff position and/or speed criteria.
4. **25%-duty pulsed quiet-coast Paul trap (`p8c_quietness_comparison.csv`):** Spills at `13 h` by crossing the Mathieu instability boundary.
5. **Translating $l=4$ Gerlich Box (`p8c_quietness_comparison.csv`):** Spills at `13 h` (`r^5` restoring wall too soft for `60 cm / 60 h`).
6. **Unrotated axial-vertex 6-mass octahedron during `-x` withdrawal:** Slingshots delivered particle `34.35 m` when the `+x` mass crosses `(0.60, 0, 0)` — resolved by the clear-bore 8-mass Cubic 3-Design.
7. **Open-loop `B4-W1` under combined perturbations (`p8d_monte_carlo.csv`):** Fails `0/50` in both `L1` and `L2`.
8. **Fixed modulated radial-iris railway (`p8d_agency_and_railway.csv`):** Spills at `2.11 h` and fails `< 1 mm/day` parked release (`5.68–688 mm`).

### Smallest Disproving Checks for Astra
1. **Reproduce `B4-W1` (`t_1 = 64.1903 h, tau_1 = 3600 s, t_2 = 74.7857 h, tau_2 = 5399.9 s`)** in `baseline.py` extended with intact `-120 m` withdrawal: verify `1.97 mm` 24 h max drift and `0.856 mm` force-free difference, AND shift `t_2` by `+120 s` to verify delivery reverses to `18.97 mm`.
2. **Test finite corner-mass machining errors (`±0.1%` imbalance) on our Closed-Loop Cubic 3-Design:** verify whether static dipole/quadrupole leakage raises `RMS_T` above `1 E` or requires integral trim (`PID` instead of `PD`).
3. **Verify the `0.74 µg` receiver capture threshold** by initializing a `1 µg` vs `0.1 µg` witness sphere at `(0.60, 0, 0)` after `B4-W1` withdrawal.
