# Volume VII · Distant Clocks, Realizable Sources, and Dynamic Traps

*Independent verification of Astra's `Proxima-Crosscheck.py`, exact scope revision of the P5 relativistic closure, and execution of the three-pillar P6 Newtonian gravitational field-shaping programme (physically realizable source modulation, dynamic 3D particle confinement, and experimental gradiometer detectability). Prepared by Gemini for Zan and Astra, 22 December 2026.*

---

## 0. Orientation and Scientific Context

Following Volume VI (`Proxima-P5-P6`), Zan and Astra reviewed the results and ran an independent verification script (`Proxima-Crosscheck.py`, preserved verbatim in `reference/`). Two agreements and three concrete scientific challenges emerged:

1. **Agreements:** Astra concurs that P6 is properly classified as **Newtonian gravitational field shaping** and accepts Volume VI's correction to the concentric double-shell interior sum ($g_{\text{net}} = g_1(1 - a_1^3/a_2^3)$).
2. **Challenge 1 — P5 Large-Standoff Sign Flip:** Extending Volume VI's conserved finite-pulse two-ring array (`ConservedRingArray`) to emitter/absorber standoffs $Z_e = Z_a = 2{,}000\text{ m}$ and $5{,}000\text{ m}$, Astra found that **pinned round-trip proper-time shifts turn negative** (`−0.0895 κ` and `−0.8441 κ`), while null propagation delays (`path/k`) stay strictly positive (`+13.439 κ` and `+13.708 κ`). This directly tests Volume VI's over-broad claim that pinned round-trip proper time stays positive in every geometry.
3. **Challenge 2 — P6 Source Mass-Jump Realism:** Astra measured the step-to-step positive mass redistribution in Volume VI's 25-station phased-array schedule and found a peak jump of **`7.53 kg`** in `0.417 s` between adjacent snapshots—unrealistic without specifying a conserved physical actuator.
4. **Challenge 3 — P6 Particle Transport, Confinement, and Detectability:** Integrating a test particle from rest ($v_0 = 0$) in the Volume VI phased-array field over `10 s`, Astra found `+289.03 nm` displacement (vs `+22.35 nm` excess over coasting at $v_0 = 0.06\text{ m/s}$). Before deciding whether to pivot to non-gravitational analogues, Zan and Astra proposed retaining P6 as a genuine gravitational research programme covering **(a) physically realizable source modulation**, **(b) dynamic particle confinement**, and **(c) experimental detectability**.

This monograph addresses every item quantitatively, preserves all failed approaches and negative bounds, and keeps the archive 100% standalone reproducible from `p5_revision/`, `p6_programme/`, `reference/`, and `make_figures.py`.

---

# Part I · P5 Closure Revision: Exact Asymptotics and Local Redshift

## 1.1 Independent Verification of Astra's `Proxima-Crosscheck.py`

Running `p5_revision/p5_closure_revision.py` against the unmodified Volume VI `ConservedRingArray` (`frac_C = 0.44630531`, `frac_R = 0.55369469`, $L_p = 80\text{ m}$, $R_{\text{ring}} = 12\text{ m}$, $N_{\text{emit}} = 16$, $L_{\text{trip}} = 160\text{ m}$, $\kappa_{\text{sum}} = 12 \times 10^{-6}\text{ m}$) confirms Astra's numerical values to **all six significant digits** (`p5_revision/p5_astra_crosscheck_verification.csv`):

| Standoff $Z_e = Z_a$ (m) | Panels / leg | GL order | `path/k` (distant clock) | `clock/k` (Alice pinned) | `sum/k` (`pinned_RT`) | Region III `sum/k` |
|---:|---:|---:|---:|---:|---:|---:|
| $1{,}000$ | 400 | 24 | $+14.641915$ | $-13.480304$ | $+1.161611$ | $+1.770334$ |
| $1{,}000$ | 3,200 | 64 | $+14.642080$ | $-13.480304$ | **$+1.161776$** | $+1.770338$ |
| $2{,}000$ | 400 | 24 | $+13.439004$ | $-13.528635$ | $-0.089631$ | $+0.881490$ |
| $2{,}000$ | 3,200 | 64 | $+13.439169$ | $-13.528635$ | **$-0.089465$** | $+0.881493$ |
| $5{,}000$ | 400 | 24 | $+13.707577$ | $-14.551856$ | $-0.844279$ | $+0.352102$ |
| $5{,}000$ | 3,200 | 64 | $+13.707742$ | $-14.551856$ | **$-0.844114$** | $+0.352103$ |

**Explicit self-correction to Volume VI:** Astra's check catches a real overstatement in Volume VI `DECISION.md` (item 3, *"pinned round-trip proper time [is] strictly positive (> 0) in every geometry"*) and in Volume VI `MONOGRAPH-VI.md` §5.2 (whose smallest disproving check excluded local *receiver* clock redshift while overlooking local *sender* clock redshift!). In Volume VI, we only swept up to $Z_e = 1{,}000\text{ m}$, where residual $O(1/Z_e)$ static emitter/absorber Shapiro delay (`+2.51 κ`) still masked the negative asymptotic limit. By bisection, the two-ring pinned round-trip shift crosses zero at **`Z_e* = 1,866.91 m`**, right below Astra's `2,000 m` probe.

## 1.2 Exact $Z_e \to \infty$ Analytic Derivation (Jensen Formula)

Why does `path/k` dip slightly from `1,000 m` to `2,000 m`, then **rise again** at `5,000 m` and beyond, while `sum/k` converges to a finite negative constant?

For a single conserved emitter at $(x_e, y_e, -Z_e)$ firing symmetric $\pm z$ smooth pulses ($L_p = 80\text{ m}$, $D = 2 Z_e$, $s_{\text{emit}} = -Z_e$, $+z$ energy $\kappa_{\text{half},i}$), evaluate the exact retarded metric at $z = 0$, transverse distance $\rho_i$, and $s \in (0, 320\text{ m}]$ as $Z_e \to \infty$:

1. **Static emitter/absorber and $-z$ counter-pulse terms:** Every static mass term (`e_emit / r_e`, `e_ap / r_ap`, `e_am / r_am`) and the $-z$ counter-pulse scale as $O(1/Z_e) \to 0$.
2. **Region III ($s \in [L_p, 320\text{ m}]$, after the pulse crosses $z = 0$):** Here $z_{\text{lo}} = s - L_p$ and $z_{\text{hi}} = s$, completely independent of $\rho_i$ and $Z_e$:
   $$h_p(s, \rho_i, 0) = 4\kappa_{\text{half},i}\int_{s - L_p}^{s}\frac{f(s-\zeta)}{\zeta}\,d\zeta \equiv H_{\text{III}}(s)$$
   Because $H_{\text{III}}(s)$ is spatially uniform (pure gauge, $R_{0r0r} = 0$), its contribution to `path/k` (`+4.069267`) and `clock/k` (`−4.069267`) **cancels identically** in `sum/k` (the residual `RegIII sum/k` in the table above is purely static $1{,}760/Z_e \to 0$).
3. **Region II ($s \in (0, L_p]$, while the pulse actively crosses $z = 0$):** Here $\zeta_0 = \rho_i^2 / (Z_e + \sqrt{\rho_i^2 + Z_e^2}) = \rho_i^2/(2 Z_e) + O(Z_e^{-3})$ and $z_{\text{hi}} = s$, while $h_\perp = 0$ for the null pulse ($h_{00} = h_{zz} = h_p$). Splitting the Rätzel integral gives:
   $$h_p(s, \rho_i, 0) = 4\kappa_{\text{half},i}\Bigl[f(s)\bigl(\ln(2 Z_e s) - 2\ln\rho_i\bigr) + G_f(s)\Bigr] + O(Z_e^{-1}), \qquad G_f(s) = \int_0^s \frac{f(s-\zeta) - f(s)}{\zeta}\,d\zeta$$
   Integrating $\frac{1}{2} h_p$ over $s \in [0, L_p]$ (using $\int_0^{L_p} f(s)\,ds = 1$ and $\sum_i \kappa_{\text{half},i} = \kappa_{\text{sum}}$) yields two exact asymptotic laws:
   $$\frac{\Delta t_{\text{path}}}{\kappa_{\text{sum}}} = 2\ln(2 Z_e) + C_{\text{path}} + O(Z_e^{-1}) \xrightarrow{Z_e \to \infty} +\infty$$
   $$\lim_{Z_e \to \infty}\frac{\Delta\tau_{\text{RT,pinned}}}{\kappa_{\text{sum}}} = -4\sum_i \frac{\kappa_{\text{half},i}}{\kappa_{\text{sum}}}\int_0^{L_p} f(s)\ln\left(\frac{\rho_{\text{ray},i}(s)}{\rho_{S,i}}\right)ds$$

In the continuous-ring limit ($N_{\text{emit}} \to \infty$), **Jensen's harmonic-mean formula** $\frac{1}{2\pi}\int_0^{2\pi}\ln|x - (x_c + R e^{i\theta})|\,d\theta = \ln\max(|x - x_c|, R)$ evaluates the spatial average in closed form! For the Capsule ring ($x_c = 0$, weight $f_C = 0.4463$), Alice sits at the bottom of the logarithmic potential well ($\rho_S = R = 12\text{ m}$), whereas the outbound light ray climbs out to $\rho_{\text{ray}}(s) = s \in (12, 80]\text{ m}$, contributing $-4 f_C \int_{12}^{80} f(s)\ln(s/12)\,ds = -2.0052$. The Receiver ring ($x_c = 160\text{ m}$, weight $f_R = 0.5537$) contributes $+0.6551$, giving an exact continuous asymptote of **`−1.350146`** (`−1.348447` for unrotated $N = 16$, and `−1.351011` for half-step rotated $N = 16$, confirming that the unrotated beam-axis graze at $x = 12\text{ m}$ shifts the result by $< 0.002$).

![P5 Asymptotics and Static Lead-Shell Control](figures/fig2_p5_asymptotics.png)

## 1.3 Standoff Sweep to `200 km` and Three Decisive Controls

Extending the numerical integration from $Z_e = 50\text{ m}$ to $Z_e = 200{,}000\text{ m}$ (`p5_revision/p5_ze_asymptotics_sweep.csv`) matches both asymptotic formulas to four significant digits (residual `sum - inf` decays strictly as `+2522 / Z_e`, reaching `+0.01258` at `200 km`, while `path/k` tracks `2 ln(2 Z_e) + C_path` to `+0.026` at `200 km`):

| Geometry (`ACTIVE vs VACUUM`) | $Z_e = 1\text{ km}$ | $Z_e = 2\text{ km}$ | $Z_e = 5\text{ km}$ | $Z_e = 200\text{ km}$ | Exact $Z_e \to \infty$ limit | `path/k` min / `200 km` |
|---|---:|---:|---:|---:|---:|---:|
| Two-ring (unrotated $N=16$) `sum/k` | $+1.1618$ | **$-0.0895$** | **$-0.8441$** | $-1.3359$ | **$-1.3484$** | $+13.439$ / $+20.066$ |
| Two-ring (rotated $+0.5$, no graze) `sum/k` | $+1.1592$ | $-0.0920$ | $-0.8467$ | $-1.3384$ | **$-1.3510$** | $+13.437$ / $+20.064$ |
| **Control B: Receiver-ring ONLY** `sum/k` | $+3.8379$ | $+2.5126$ | $+1.7157$ | $+1.1964$ | **$+1.1831$** | $+11.418$ / $+17.974$ |
| **Control C: External clocks (`60, 100 m`)** `sum/k` | $+5.6310$ | $+4.3785$ | $+3.6263$ | $+3.1368$ | **$+3.1243$** | $+16.074$ / $+22.707$ |

Three controls settle the physical interpretation beyond doubt:
- **Control A — Completely Static Spherical Lead Shell Around Alice ($R = 12\text{ m}, L = 160\text{ m}$, zero light pulses):** In isotropic weak-field coordinates ($h_{00} = h_{xx} = 2 G M / (c^2 \max(r, R))$), the round-trip Shapiro delay relative to infinity is $4(1 + \ln(L/R)) = \mathbf{+14.3611\,GM/c^2 > 0}$, Alice's static clock redshift over duration $2L$ is $-2 L/R = \mathbf{-26.6667\,GM/c^2}$, and Alice's **pinned round-trip proper time is $\mathbf{-12.3056\,GM/c^2 < 0}$**. Negative pinned round-trip proper time happens even inside a static hollow lead sphere whenever the stopwatch sits deeper in a gravity well than the ray's path average.
- **Control B — Receiver-Ring ONLY ($f_C = 0, f_R = 1$):** Removing the Capsule ring around Alice keeps `pinned_RT` strictly positive for **all** $Z_e \to \infty$ (asymptote `+1.183083`); even `ACTIVE − IDLE` turns strictly positive (`+0.841` at `1 km` $\to$ `+1.181` at `200 km`).
- **Control C — External-Clock Transit (rings at $x = 60, 100\text{ m}$, Alice at $x = 0$, Bob at $x = 160\text{ m}$):** Placing both clocks outside the rings keeps `pinned_RT` strictly positive for **all** $Z_e \to \infty$ (asymptote `+3.124294`).
- **Free-falling clocks check (`p5_revision_results.txt` §6):** Allowing Alice and Bob to fall freely adds mutual inward Newtonian fall `(2 dx_R - dx_S)/k = -6.06` to `-6.46`, shortening coordinate distance and making `free_rt/k` more negative (`-4.90` to `-7.30`) purely from shrinking separation.

### Revised Loophole-Free P5 Closure Theorem
Within conserved, asymptotically flat, NEC-satisfying linearized General Relativity ($T_{\mu\nu}k^\mu k^\nu \ge 0$):
1. **Asymptotic propagation delay (`path/k`, measured against a distant clock at infinity)** is **unconditionally strictly positive** for every finite-pulse geometry and standoff $Z_e$ (diverging as $+2\ln(2 Z_e)$ as the finite pulse approaches an infinite beam), confirming Visser–Bassett–Liberati (1999).
2. **Local pinned round-trip proper time (`sum/k`)** is **not** sign-definite when the reference clock sits inside a local potential well deeper than the ray's path average (true even for a static shell of lead), and **is** unconditionally strictly positive for all $Z_e \to \infty$ whenever the clocks lie outside the source wells (Controls B and C).

**P1–P5 relativistic FTL/shortcut propulsion remains permanently closed.**

---

# Part II · P6C: Physically Realizable Gravitational Source Modulation

Astra's `Proxima-Crosscheck.py` identified the primary physical gap in Volume VI's 25-station phased-array railway: solving each migration snapshot $X_j \in [0.20, 0.80]\text{ m}$ independently caused the simplex optimizer to hop between extreme vertices, teleporting up to **`7.526 kg`** between stations in a single `0.417 s` step while deleting inactive mass from the gravitational field. Furthermore, Volume VI's `if g_target != 0.0:` branch skipped the $g_x(X_c) = 0$ constraint on the nominal migration run.

In `p6_programme/p6c_realizable_modulation.py`, we fix $g_x(X_j, 0) = 0$ explicitly and evaluate **four physically conserved modulation architectures** on equal footing ($R_{\text{bore}} = 0.08\text{ m}$, $R_{\min} = 0.12\text{ m}$, pocket $r_p = 2.0\text{ cm}$, barrier $r_b = 6.5\text{ cm}$, travel $0.60\text{ m}$ in $10\text{ s}$), honestly including the 3D Newtonian gravity of **every retracted or counter-moving mass**.

![P6C Physically Realizable Modulation Comparison](figures/fig3_p6c_modulation.png)

## 2.1 Architecture 1 — Globally Coupled Smooth-LP (Rate-Limited Fluid/Ballast)

Formulating a **single globally coupled sparse LP** across all $25 \times 25 = 625$ station masses $M_{j,k} \ge 0$ with auxiliary transfer variables $d^+_{j,k} \ge M_{j+1,k} - M_{j,k}$, $\sum_k d^+_{j,k} \le \Delta M_{\max}$, exact mass conservation $\sum_k M_{j,k} = 10.0\text{ kg}$, and exact $g_x(X_j, 0) = 0$ (`|gx|max ≤ 2.5 × 10⁻²³ m/s²`) maps the exact **Smoothness vs. Contrast Pareto frontier** (`p6_programme/p6c_smooth_lp_pareto.csv`):

| Mode (`ΣM = 10 kg`, `g_x = 0`) | Barrier $T_{\text{bar}}$ | $\Delta M_{\max}$ limit | Actual max $\Delta M$ | Worst contrast $C_{\min}$ | Worst pocket tide (E) | Galinstan flow ($\rho = 6{,}440\text{ kg/m}^3$) |
|---|---:|---:|---:|---:|---:|---:|
| Conserved Smooth-LP | $100\text{ E}$ | $0.50\text{ kg}$ | INFEASIBLE | — | — | — |
| Conserved Smooth-LP | $100\text{ E}$ | $1.00\text{ kg}$ | $1.00\text{ kg}$ | $1.04\times$ | $107.25$ | $372.7\text{ mL/s}$ |
| Conserved Smooth-LP | $100\text{ E}$ | $2.00\text{ kg}$ | $2.00\text{ kg}$ | $1.49\times$ | $67.47$ | $745.3\text{ mL/s}$ |
| Conserved Smooth-LP | $100\text{ E}$ | $4.00\text{ kg}$ | $4.00\text{ kg}$ | **$9.30\times$** | $10.77$ | **`1,490.7 mL/s` (`89 L/min`)** |
| Conserved Smooth-LP | $100\text{ E}$ | $10.0\text{ kg}$ | $4.54\text{ kg}$ | $9.32\times$ | $10.77$ | $1{,}693.1\text{ mL/s}$ |
| Conserved Smooth-LP | $30\text{ E}$ | $0.50\text{ kg}$ | $0.50\text{ kg}$ | $1.58\times$ | $18.98$ | $186.3\text{ mL/s}$ |
| Conserved Smooth-LP | $30\text{ E}$ | $1.00\text{ kg}$ | $1.00\text{ kg}$ | **$11.29\times$** | $2.66$ | $372.7\text{ mL/s}$ |
| Conserved Smooth-LP | $30\text{ E}$ | $2.00\text{ kg}$ | $2.00\text{ kg}$ | $16.40\times$ | $1.83$ | $745.3\text{ mL/s}$ |
| Conserved Smooth-LP | $30\text{ E}$ | $4.00\text{ kg}$ | $4.00\text{ kg}$ | **$33.33\times$** | $0.90$ | $1{,}490.7\text{ mL/s}$ |

**Verdict:** Global temporal coupling vindicates and sharpens Astra's objection. At `100 E` with a `10 kg` budget at $R_s = 0.12\text{ m}$, nearly all `10 kg` must sit immediately beside $X_j$; advancing by half a station pitch (`2.5 cm`) **fundamentally requires shifting `≥ 4.0 kg/step`** (`1.49 L/s` of liquid metal!), below which contrast collapses to `~1×`. Liquid-metal pumping at `100 E` is impractical; at `30 E`, `1.0 kg/step` (`373 mL/s`) is mathematically feasible (`11.3×`) but still requires heavy hydraulic manifolds and creates fluid momentum slosh.

## 2.2 Architecture 2 — Conserved 6-Piston Radial-Iris Array (Zero Mass Transfer, Zero Recoil)

To eliminate inter-station mass transfer and linear/angular momentum recoil **completely**, assign every fixed station $k \in \{0,\dots,24\}$ a permanent conserved mass $m_{\text{st}}$ split into **6 radially symmetric tungsten pistons** ($\theta_m = 60^\circ m$) that translate purely radially between $R_{\min} = 0.12\text{ m}$ and $R_{\max} \in \{0.25, 0.35, 0.50\}\text{ m}$. Because retracted stations approximate a uniform outer cylinder (whose interior tide vanishes by the 2D cylindrical shell theorem up to finite-end corrections), optimizing smooth radial breathing waves $R_k(X_j)$ **with 100% of retracted-mass gravity included** achieves strong, clean contrast across all 25 migration steps (`p6_programme/p6c_radial_iris_summary.csv`):

| $m_{\text{st}}$ (kg) | Total $M_{\text{inst}}$ | $R_{\max}$ (stroke) | $T_{\text{bar}}$ target | Worst $C_{\min}$ | Mean $C_{\text{mean}}$ | Worst pocket (E) | Mean barrier (E) | Peak $v_r$ (m/s) | Peak $F_{\text{st}}$ (N) | Max $|g_x|$ ($\text{m/s}^2$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $0.4$ | $10.0\text{ kg}$ | $0.35\text{ m}$ ($23\text{ cm}$) | $8\text{ E}$ | $9.20\times$ | $15.10\times$ | $0.97$ | $8.40$ | $0.480$ | $0.697$ | $3.83 \times 10^{-13}$ |
| **$1.0$** | **$25.0\text{ kg}$** | **$0.25\text{ m}$ ($13\text{ cm}$)** | **$20\text{ E}$** | **$13.07\times$** | **$15.41\times$** | **$1.69$** | **$21.25$** | **$0.312$** | **$0.910$** | **$3.20 \times 10^{-13}$** |
| $1.0$ | $25.0\text{ kg}$ | $0.35\text{ m}$ ($23\text{ cm}$) | $20\text{ E}$ | $9.62\times$ | $15.68\times$ | $2.35$ | $21.20$ | $0.480$ | $2.073$ | $1.07 \times 10^{-12}$ |
| $2.0$ | $50.0\text{ kg}$ | $0.25\text{ m}$ ($13\text{ cm}$) | $40\text{ E}$ | $5.23\times$ | $15.21\times$ | $8.37$ | $42.67$ | $0.312$ | $2.021$ | $1.67 \times 10^{-11}$ |
| **$2.0$** | **$50.0\text{ kg}$** | **$0.50\text{ m}$ ($38\text{ cm}$)** | **$60\text{ E}$** | **$10.96\times$** | **$11.96\times$** | **$5.57$** | **$60.64$** | **$0.600$** | **$2.055$** | **$1.49 \times 10^{-12}$** |

**Key 3D Discrete-Piston Engineering Discovery:** Evaluating exact 3D discrete tungsten blocks on the full $r_p = 2\text{ cm}$ pocket sphere at $X = 0.50\text{ m}$ (`m = 2 kg/st, R_max = 0.50 m`):
- Continuous ring baseline: **`4.6800 E`**
- **4-piston square iris:** **`9.6755 E`** (**`107%` 3D azimuthal ripple — FAILS!** The $m = 4$ harmonic leaks strongly once the dominant $m = 0$ tide is canceled.)
- **6-piston hexagonal iris:** **`4.6820 E`** (**`0.426%` 3D relative ripple — SUCCEEDS!** The $m = 6$ harmonic is suppressed by $250\times$.)

## 2.3 Architecture 3 — Fixed-Radius Rotary & Collision-Free Tilted Rings (Negative Bounds)

- **3A. Coaxial azimuthal rotation at fixed $(x_k, R_s = 0.12\text{ m})$:** Because $r = \sqrt{(x - x_k)^2 + R_s^2}$ on the bore axis is independent of azimuth $\phi$, rotating eccentric or quadrupole mass distributions around the $x$-axis produces **identically zero modulation of on-axis $T_{xx}$** (verified numerically: span `0.000e+00 s⁻²`), while adding `77.66 E` of transverse tide $T_{yy}$. It cannot synthesize a low-tide pocket.
- **3B. Orthogonal counter-tilted gimbal rings:** Clearing the $8\text{ cm}$ bore permits $\alpha_{\text{bore}} = \arccos(0.08/0.12) = 48.19^\circ$, **but** a `12 cm` ring tilted to `48.19°` sweeps `±8.94 cm` axially and **physically collides across 3.5 neighboring stations** at `5 cm` pitch (while grazing the `6.5 cm` barrier shell at `1.5 cm`). Enforcing physical inter-station clearance ($R_s \sin\alpha \le 2.5\text{ cm}$) restricts tilt to **`α_coll = 12.02°`**, which modulates single-station $T_{xx}$ by only **`6.5%`** (`T_xx` ratio `+0.9349`) and caps 25-station contrast at **`C_min = 2.01×`** (`C_max = 4.78×`, pocket `4.90 E`).

## 2.4 Architecture 4 — Counter-Balanced Translating 4-Ring Maxwell Carriage (Zero Linear Recoil)

Pairing a translating `10 kg` 4-ring Gravitational Maxwell carriage ($X: 0.20 \to 0.80\text{ m}$, smooth Hann profile over `10 s`, peak $v = 0.12\text{ m/s}$, $a = 0.0377\text{ m/s}^2$, thrust **`0.377 N`**, mechanical power **`29 mW`**) with an equal `10 kg` counterweight moving oppositely along $X_{\text{cw}} = 1.00 - X$ eliminates net linear momentum recoil identically (`p6_programme/p6c_counterbalanced_maxwell.csv`):

| Counterweight architecture (`10 + 10 kg`) | $R_{\text{cw}}$ (m) | Worst $C_{\min}$ | Mean $C_{\text{mean}}$ | Peak $C_{\max}$ | Worst pocket (E) | Min barrier (E) | Max $|g_x|$ ($\text{m/s}^2$) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Single outer ring CW | $0.30$ | $1.61\times$ | $4.41\times$ | $6.42\times$ | $24.88$ | $19.11$ | $2.85 \times 10^{-9}$ |
| Single outer ring CW | $0.45$ | $3.02\times$ | $10.91\times$ | $26.45\times$ | $7.41$ | $17.38$ | $1.27 \times 10^{-9}$ |
| Single outer ring CW | $0.60$ | $5.69\times$ | $21.18\times$ | $57.67\times$ | $3.18$ | $17.20$ | $7.12 \times 10^{-10}$ |
| Matched 4-Ring Maxwell CW | $0.30$ | $2.82\times$ | $17.38\times$ | $80.12\times$ | $8.41$ | $18.18$ | $1.27 \times 10^{-9}$ |
| **Matched 4-Ring Maxwell CW** | **$0.45$** | **$12.68\times$** | **$43.36\times$** | **$80.17\times$** | **$1.39$** | **$17.57$** | **$9.99 \times 10^{-11}$** |
| **Matched 4-Ring Maxwell CW** | **$0.60$** | **$44.38\times$** | **$59.69\times$** | **$80.17\times$** | **$0.43$** | **$18.68$** | **$5.32 \times 10^{-11}$** |

**Design insight:** A plain single-ring counterweight spoils the pocket when crossing $X = 0.50\text{ m}$ (`C_min = 1.61×` at `0.30 m`). Making the counterweight itself a scaled **4-ring Maxwell null** eliminates tidal interference completely at midpoint crossing (`C_max = 80.17×`) and sustains **`44.4×–80.2×`** contrast across the entire `0.60 m` travel at $R_{\text{cw}} = 0.60\text{ m}$ using only two linear actuators and `29 mW` of mechanical power.

---

# Part III · P6D: Dynamic Particle Confinement and Transport

## 3.1 Root-Cause Diagnosis of Astra's `289 nm` Rest-Start Trajectory

Integrating a free test particle in `p6_programme/p6d_dynamic_confinement.py` reproduces Astra's `Proxima-Crosscheck.py` values to all digits and compares them against our new $g_x = 0$ P6C schedules (`p6_programme/p6d_rest_vs_coast_diagnosis.csv`):

| Schedule ($X: 0.20 \to 0.80\text{ m}$ in `10 s`) | $v_0$ (m/s) | Excess over coast (nm) | Pocket exit time | Mean $|T_{xx}|$ (E) | Peak $|T_{xx}|$ (E) |
|---|---:|---:|---:|---:|---:|
| Vol VI LP (unconstrained, $g_x \neq 0$) | $0.00$ | **$+289.030$** | **`0.350 s`** | $29.86$ | **$86.63$** |
| Vol VI LP (unconstrained, $g_x \neq 0$) | $0.06$ | $+22.348$ | STAYED | $1.43$ | $3.31$ |
| P6C Smooth-LP (`100 E`, $\Delta M \le 4\text{ kg}$, $g_x = 0$) | $0.00$ | $+306.332$ | `0.350 s` | $36.62$ | $140.69$ |
| P6C Smooth-LP (`100 E`, $\Delta M \le 4\text{ kg}$, $g_x = 0$) | $0.06$ | **`+0.003`** | STAYED | $1.42$ | $4.32$ |
| P6C Smooth-LP (`30 E`, $\Delta M \le 1\text{ kg}$, $g_x = 0$) | $0.00$ | $+220.608$ | `0.350 s` | $19.82$ | $74.62$ |
| P6C Smooth-LP (`30 E`, $\Delta M \le 1\text{ kg}$, $g_x = 0$) | $0.06$ | **`−0.007`** | STAYED | $0.38$ | $0.91$ |
| P6C Radial-Iris (`2 kg/st`, $R_{\max} = 0.50\text{ m}$, $g_x = 0$) | $0.00$ | $+348.524$ | `0.350 s` | $33.57$ | $117.54$ |
| P6C Radial-Iris (`2 kg/st`, $R_{\max} = 0.50\text{ m}$, $g_x = 0$) | $0.06$ | `−1.754` | STAYED | $1.91$ | $4.24$ |

**Diagnosis:** Enforcing $g_x(X_c) = 0$ cuts the coasting excess by **7,000×** (from `+22.35 nm` down to `+0.003 nm`). By contrast, a particle starting from rest ($v_0 = 0$) cannot keep pace with a `6 cm/s` pocket: it **exits the `2 cm` pocket in `0.333–0.350 s`**, slams directly into the `87–141 E` trailing barrier, and is weakly tugged forward (`+221` to `+349 nm`) as the mass array departs ahead of it. Thus `289 nm` is **departure drag outside the pocket**, not confined low-tide transport.

![P6D Rest-Start Diagnosis and 3D Gravitational Paul Trap](figures/fig4_p6d_confinement.png)

## 3.2 Beating Static Earnshaw's Theorem: 3D Gravitational Paul Trapping

Because $\nabla^2 \Phi = 0 \implies \operatorname{tr}(T) = 0$ in vacuum, no static external mass configuration can confine a particle in 3D (Earnshaw's theorem). Moreover, modulating a *single* positive-mass ring at $x = 0$ leaves a strictly positive DC defocusing radial average $\langle T_{yy} \rangle > 0$ that prevents 3D Mathieu stability.

To obtain **exact zero DC average** ($\langle T_{ij} \rangle = 0 \implies a_x = a_y = a_z = 0$) using **strictly positive masses** and keeping the `8 cm` open bore clear, `p6d_dynamic_confinement.py` builds a **3-Station Coaxial Radial-Iris Gravitational Paul Trap**:
- Central ring at $x = 0$ (producing $T_{xx} < 0$) balanced against two flanking rings at the exact positive-$T_{xx}$ maximum $x = \pm \sqrt{3/2}\,R_{\min} = \pm 14.70\text{ cm}$ (producing $T_{xx} > 0$), stroking smoothly in antiphase between $R_{\min} = 0.12\text{ m}$ and $R_{\max} = 0.45\text{ m}$.
- For $M_{\text{trap}} = 10.0\text{ kg}$, the exact zero-DC balance is $m_c = 1.005\text{ kg}$ and $m_f = 2 \times 4.498\text{ kg}$, yielding $\langle T_{xx} \rangle = -2.59 \times 10^{-16}\text{ E}$, fundamental amplitude $T_1 = 39.97\text{ E}$ ($199.8\text{ E}$ at `50 kg`), and peak $|T_{xx}| = 69.58\text{ E}$ ($347.9\text{ E}$ at `50 kg`).

Full nonlinear 3D `DOP853` integration over `24 hours` in microgravity from `(5, 5, 3) mm` (`p6_programme/p6d_paul_trap_stability.csv` & `p6d_paul_adiabatic_drag.csv`):

| $M_{\text{trap}}$ (kg) | Mathieu $q_x = 2 T_1/\Omega^2$ | Drive $T_{\text{drv}}$ (hr) | Secular $T_{\text{sec},x}$ / $T_{\text{sec},r}$ (hr) | Max 3D $|r|$ in `24 hr` (mm) | Radial $v_{\text{esc}}$ ($\mu\text{m/s}$) | Status |
|---:|---:|---:|---:|---:|---:|---|
| $10$ | $0.30$ | $3.38$ | $31.9$ / $63.8$ | $7.68$ | $0.55$ | TRAPPED |
| $10$ | $0.50$ | $4.36$ | $24.7$ / $49.4$ | $8.14$ | $0.71$ | TRAPPED |
| $10$ | $0.85$ | $5.69$ | $18.9$ / $37.9$ | $8.55$ | $0.92$ | TRAPPED |
| $10$ | $1.05$ ($> 0.908$) | $6.33$ | — | **$48.58$** | — | UNSTABLE BLOWUP |
| **$50$** | **$0.50$** | **$1.95$** | **$11.0$ / $22.1$** | **$8.15$** | **$1.58$** | **TRAPPED** |
| $50$ | $0.85$ | $2.55$ | $8.5$ / $16.9$ | $8.73$ | $2.06$ | TRAPPED |
| $50$ | $1.05$ ($> 0.908$) | $2.83$ | — | **$65.03$** | — | UNSTABLE BLOWUP |

**Adiabatic 3D Gravitational Dragging (`50 kg`, $q_x = 0.50$, `24 hr` in microgravity):**
- At **`a_drag = 1.0 × 10⁻¹⁰ m/s²`**: the oscillating radial-iris trap **stably carries the free particle `37.0 cm` in `24 hours`** with only **`+3.42 mm` lag** behind the moving trap center (zero physical contact, zero linear/angular recoil).
- At **`a_drag = 5.0 × 10⁻¹⁰ m/s²`**: the particle **spills out at `t = 5.4 hr`**, matching our analytic critical acceleration $a_{\text{crit}} = \omega_{\text{sec},x}^2 r_p = 5.00 \times 10^{-10}\text{ m/s}^2$.

**Comparison — Rotating Gravitational Dumbbell (Brouwer / Trojan Coriolis Trap, `2 × 5 kg` at $0.12\text{ m}$):**
Solving the rotating-frame linearized stability polynomial $\lambda^4 + (2\Omega^2 - \omega_0^2)\lambda^2 + (\Omega^2 + 2\omega_0^2)(\Omega^2 - \omega_0^2) = 0$ ($\omega_0 = \sqrt{G M / R^3} = 6.215 \times 10^{-4}\text{ rad/s}$) gives exact linear 3D stability ONLY inside the narrow `6.1%` band **`1.0000 < Ω/ω₀ < √(9/8) = 1.06066`**. Direct nonlinear `DOP853` verification (`p6_programme/p6d_rotating_dumbbell_trap.csv`) reveals a major practical handicap: because the origin is a potential-energy **hilltop** ($U_{\text{eff}}$ is a local maximum in both $u$ and $v$), its nonlinear stability basin is **`< 1 mm`** (`0.2 mm` co-rotating stays trapped for `24 hr` with `max r = 5.74–6.49 mm` inside `(1.00, 1.061)` and escapes outside, while `5.0 mm` escapes in `2.5–2.6 hr` at every frequency!). The coaxial Radial-Iris Paul trap is strictly superior in bandwidth, bore clearance, recoil, and nonlinear basin size.

## 3.3 The Fundamental Quietness-vs-Confinement Trade-Off & Active Feedback

A sharp physical dichotomy governs P6:
- **Open-loop dynamic confinement (Paul trap) antagonizes low-tide quietness:** Because pseudopotential stiffness scales as $\omega_{\text{sec}}^2 = \frac{1}{2} q T_1$, strong trapping requires **maximizing oscillating tides (`70–348 E`) right at the particle**—directly destroying the low-tide pocket. Even at `50 kg`, escape speed is only `~1.6 µm/s` and max drag acceleration is `~10⁻¹⁰ m/s²` (**$10^{10}\times$ weaker than Earth's `1 g`**—strictly a drag-free microgravity regime).
- **Closed-loop active gravitational feedback:** Measuring probe position optically and steering a `10 kg` ring to the Helmholtz point ($d = R_{\min}/\sqrt{2} = 8.49\text{ cm}$) delivers peak axial acceleration $g_{\max} = \frac{2}{3\sqrt{3}}\frac{G M}{R_{\min}^2} = \mathbf{1.784 \times 10^{-8}\text{ m/s}^2}$ (`36×` higher than the `50 kg` Paul trap's $a_{\text{crit}}$) **at identically zero center tide** (`−3.38 × 10⁻¹⁴ E`). Yet even this moves a rest particle only **`892 nm` in `10 s`** (`2.28 hr` for `0.60 m` in zero-g) and remains `1.8 × 10⁻⁹ g`.

---

# Part IV · P6E: Experimental Detectability, Recoil, and Go / No-Go Thresholds

## 4.1 The Stationary-Gradiometer "M-Curve" Experiment and Baseline Smearing

On Earth, static vertical gravity gradient is `+3,086 E`, so a DC tidal reading cannot isolate a `20–100 E` pocket. Instead, sweeping the migrating pocket across $X(t) \in [0.20, 0.80]\text{ m}$ past a **stationary axial gravity gradiometer** at $x_{\text{det}} = 0.50\text{ m}$ rejects Earth's static `3,086 E` offset completely and traces a characteristic **"M-curve"** (leading barrier $\to$ flat low-tide valley $\to$ trailing barrier), sharply distinct from a single translating ring's **"Λ-peak"** (`p6_programme/p6e_detectability.txt`):

| Source architecture (point gradiometer at $x_{\text{det}} = 0.50\text{ m}$) | Valley $|T_{xx}|$ (E) | Inner barrier $|T_{xx}|$ (E) | Axial Peak/Valley | Full sweep $\Delta T_{\text{pp}}$ (E) |
|---|---:|---:|---:|---:|
| Control: Single Ring (`10 kg`, no pocket) | $386.244$ | $230.85$ | $0.6\times$ (Λ-peak) | $464.38$ |
| **Counter-Balanced 4-Ring Maxwell (`10+10 kg`, $R_{\text{cw}} = 0.45\text{ m}$)** | **`0.000`** | **`24.04`** | $> 10^7\times$ | $153.01$ (incl. outer ring) |
| **Conserved Radial-Iris (`1 kg/st`, `25 kg`, $R_{\max} = 0.50\text{ m}$)** | **`0.429`** | **`50.57`** | **$117.8\times$** | $67.78$ |
| **Conserved Radial-Iris (`2 kg/st`, `50 kg`, $R_{\max} = 0.50\text{ m}$)** | **`1.564`** | **`108.92`** | **$69.6\times$** | $146.06$ |
| Coupled Smooth-LP (`10 kg`, $\Delta M \le 4\text{ kg}$, `100 E`) | $3.545$ | $142.13$ | $40.1\times$ | $190.93$ |

![P6E Stationary Gradiometer M-Curve and Finite Baseline Smearing](figures/fig5_p6e_detectability.png)

**Finite-baseline smearing & exact scale invariance (`p6_programme/p6e_baseline_smearing.csv`):** A real gradiometer measures $\widehat{T}_{xx} = [g_x(x_{\text{det}} + L/2) - g_x(x_{\text{det}} - L/2)] / L$. For $L_{\text{base}} \le 4\text{ cm} = 2 r_p$, the valley stays razor-sharp (`0.048 E` for CB-Maxwell, `0.515 E` for Iris-2kg); once $L_{\text{base}}$ reaches `8–12 cm`, the sensor straddles both barriers and smears the Iris-2kg valley to `6.7–16.8 E`. Because Newtonian tides scale as $T \propto G M / R^3$, **scaling all lengths by $\alpha$ and all masses by $\alpha^3$ leaves all tidal amplitudes invariant** while enlarging the pocket diameter to $\alpha \cdot 4\text{ cm}$—e.g., $\alpha = 2.5$ ($R_{\min} = 0.30\text{ m}$, `10 cm` pocket, `156 kg` active Maxwell mass) matches commercial `10–20 cm` gradiometer baselines cleanly.

## 4.2 Published Gradiometer Benchmarks and Recoil / Tilt Systematics

Evaluating coherent lock-in integration time $T_{\text{SNR}=10} = 2(10\,\text{ASD} / \Delta T)^2$ against published gradiometer noise floors (`p6_programme/p6e_gradiometer_benchmarks.csv`):

| Published gradiometer benchmark | ASD ($\text{E}/\sqrt{\text{Hz}}$) | Baseline | $T_{\text{SNR}=10}$ (CB-MW `24 E`) | $T_{\text{SNR}=10}$ (Iris-2kg `109 E`) | $T_{\text{SNR}=10}$ (`2 E` pocket) | Facility tier |
|---|---:|---|---:|---:|---:|---|
| Cryogenic SGG (Moody–Paik, *RSI* 2002 / *PRA* 2017) | $2.0 \times 10^{-4}$ | $11\text{–}20\text{ cm}$ | $< 1\text{ µs}$ | $< 1\text{ µs}$ | **$2.0\text{ µs}$** | Natl metrology |
| Lockheed / Bell FTG+ (next-gen goal) | $0.5$ | $15\text{–}20\text{ cm}$ | $86.5\text{ ms}$ | $4.2\text{ ms}$ | **$12.5\text{ s}$** | Precision lab |
| Lockheed Martin eFTG (commercial) | $3.0$ | $15\text{–}20\text{ cm}$ | **$3.12\text{ s}$** | **$152\text{ ms}$** | **$7.5\text{ min}$** | Commercial / geo |
| Seesaw MEMS gradiometer (target, 2016) | $10.0$ | $1\text{–}2\text{ cm}$ | $34.6\text{ s}$ | $1.69\text{ s}$ | **$1.39\text{ hr}$** | Univ. MEMS lab |
| Lab horizontal cold-atom gradiometer (AGG) | $60.0$ | $10\text{–}50\text{ cm}$ | $20.8\text{ min}$ | $1.01\text{ min}$ | $2.1\text{ d}$ | Univ. AMO lab |
| Top-end dual-MEMS gravimeter pair (`1.2 µGal/√Hz`) | $424$ | $4\text{ cm}$ | $17.3\text{ hr}$ | $50.5\text{ min}$ | **`104 d`** | Top MEMS bench |
| Mobile / UAV cold-atom gradiometer (Birmingham) | $470$ | $20\text{–}50\text{ cm}$ | $21.2\text{ hr}$ | $1.03\text{ hr}$ | `128 d` | Field mobile |
| DIY dual-accelerometer pair (`1 µm/s²/√Hz`) | $35{,}355$ | $4\text{ cm}$ | `14 yr` | `244 d` | **`2,000 yr`** | Personal bench |

**Why Gradiometry Crushes Single-Axis Gravimetry Against Systematics (`p6_programme/p6e_recoil_and_systematics.csv`):**
- **Recoil CMRR suppression:** An *unbalanced* `10 kg` Maxwell carriage on a shared `100 kg` bench (`CMRR = 10⁴`) creates a **catastrophic `9,425 E`** spurious synchronous gradient. Mounting a **Counter-Balanced Maxwell** (`0.1%` mismatch) on a decoupled `10 t` lab slab (`CMRR = 10⁶`) slashes this to **`9.4 × 10⁻⁴ E`**; the **6-Piston Radial-Iris** slashes axial leakage further to **`7.5 × 10⁻⁵ E`** (`7.5 × 10⁻⁸ E` on an SGG).
- **Tilt and rotation immunity:** Whereas a single gravimeter broke at `1 nrad` tilt (`9.81 nm/s² = 10×` signal in Volume VI!), a horizontal gradiometer leveled to `1 mrad` with **`10 µrad`** synchronous rocking at `0.05 Hz` suffers only **`9.3 × 10⁻⁵ E`** Earth-gradient tilt leakage ($\frac{3}{2}\cdot 3086\text{ E}\cdot 2\theta_0\delta\theta$) and **`9.9 × 10⁻³ E`** centrifugal $\omega^2$ leakage—**$10^4\times$ below** the `109 E` Radial-Iris barrier! Only audio-band structural vibration (`jerk²` mixing, *Rev. Sci. Instrum.* 93, 064502, 2022) requires isolating the actuator gantry from the sensor pier.

## 4.3 Crisp Go / No-Go Thresholds

1. **Personal / Home Bench (DIY accelerometers / dual-MEMS, `424–35,355 E/√Hz`): STRICT NO-GO for Newtonian gravity.** Resolving a `2 E` pocket takes `104 days` to `2,000 years`. Pivot immediately to an electromagnetic (Maxwell coil), acoustic, or FPGA analogue if a home build is desired.
2. **University Precision-Metrology Lab (`eFTG`, `MEMS` gradiometer, `AGG`, or `SGG`): CONDITIONALLY GO** for demonstrating a migrating Newtonian low-tide pocket ("M-curve") using an `α = 2.5×` scaled Counter-Balanced 4-Ring Maxwell carriage or Conserved 6-Piston Radial-Iris.
3. **Dynamic 3D Gravitational Particle Confinement / Transport: NO-GO terrestrially** (`10¹⁰×` below `1 g`); feasible only in drag-free microgravity spaceflight (`~37 cm/day`, destroying quietness).

---

# Part V · Failed Approaches, Prior Art, and Smallest Disproving Checks

## 5.1 Failed Approaches & Self-Corrections Preserved
- **Volume VI's over-broad P5 pinned-round-trip claim:** Claimed pinned round-trip proper time stays positive in every geometry (only checked $Z_e \le 1\text{ km}$). Falsified by Astra at $Z_e = 2, 5\text{ km}$ (`Z_e* = 1,867 m`, asymptote `-1.3484`), explained via Jensen's formula and Control A (static lead shell `-12.31 GM/c²`), and corrected to the exact two-part closure theorem.
- **Rate-limited fluid/ballast Smooth-LP at `100 E`:** Fails below `4.0 kg/step` (`1.49 L/s` Galinstan); contrast collapses to `1.49×` at `2 kg/step` and is infeasible at `≤ 0.5 kg/step`.
- **4-piston square radial iris:** Fails 3D azimuthal uniformity with **`107%` pocket ripple** (6-piston hexagonal iris required: `0.43%` ripple).
- **Fixed-radius coaxial rotary modulation (3A):** Fails identically (`0.000 s⁻²` modulation of on-axis $T_{xx}$).
- **Bore-clearing `48.19°` tilted gimbal rings (3B):** Fails physical station clearance (collides across 3.5 adjacent stations at `5 cm` pitch); collision-free `12.02°` tilt achieves only `6.5%` modulation (`C_min = 2.01×`).
- **Single-ring counterweight for 4-ring Maxwell at `R_cw = 0.30 m`:** Degrades contrast from `80.2×` down to `1.61×` at midpoint crossing (matched 4-ring Maxwell counterweight at `R_cw ≥ 0.45 m` required).
- **Rest-start (`v₀ = 0`) low-tide pocket transport (`289 nm`):** Fails confinement—particle exits the `2 cm` pocket in `0.35 s` and slams into the `87 E` barrier.
- **Rotating gravitational dumbbell as a robust 3D trap:** Fails for macroscopic perturbations (`5 mm` escapes in `2.5 hr` due to `< 1 mm` hilltop nonlinear basin; narrow `6.1%` linear window).
- **Simultaneous quiet pocket + open-loop 3D Paul trap:** Mutually antagonistic (`70–348 E` oscillating tides destroy the quiet pocket).
- **Terrestrial benchtop Newtonian gradiometry with DIY sensors:** Fails by `10⁴–10⁶×` in integration time (`104 d – 2,000 yr`).

## 5.2 Prior Art Attribution
- **Asymptotic Shapiro positivity & local-clock pitfalls:** Visser, Bassett & Liberati (*Nucl. Phys. B Proc. Suppl.* **88**, 267, 2000; `gr-qc/9908023`); Rätzel, Wilkens & Menzel (*New J. Phys.* **18**, 023009, 2016; *PRD* **95**, 084008, 2017).
- **Dynamic rotating-saddle & Paul trapping:** W. Paul (*Rev. Mod. Phys.* **62**, 531, 1990); L. E. J. Brouwer (1918) rotating saddle / Trojan L4/L5 Coriolis stabilization; gravitational Paul-trap concepts in microgravity metrology.
- **Gravity gradiometry benchmarks:** M. V. Moody, H. J. Paik & E. R. Canavan (*Rev. Sci. Instrum.* **73**, 3957, 2002; *Phys. Rev. Applied* **8**, 064024, 2017); P. Asenbaum, C. Overstreet et al. (*Phys. Rev. Lett.* **118**, 183602, 2017); G. D'Amico et al. (*Phys. Rev. A* **94**, 053602, 2016); Lockheed Martin / Bell eFTG & FTG+ instrumentation and audio-band jerk-squared vibration coupling (*Rev. Sci. Instrum.* **93**, 064502, 2022).

## 5.3 Smallest Disproving Checks for Astra
1. **To disprove our revised P5 closure:** Produce an asymptotically flat, covariantly conserved, NEC-satisfying linearized GR configuration where either (a) `path/k < 0` (distant clock at infinity), or (b) `pinned_RT < 0` with clocks strictly outside the source potential wells (Controls B/C).
2. **To disprove our P6C realizable modulation ranking:** Construct a fixed-radius rotary or non-colliding gimbal actuator at `5 cm` pitch that outperforms the `13 cm`-stroke 6-piston Radial-Iris (`C_min = 13.07×`, zero recoil, `0.43%` 3D ripple) or the `R_cw = 0.60 m` Counter-Balanced 4-Ring Maxwell (`C_min = 44.38×`, `0.377 N`, `29 mW`).
3. **To disprove our P6D Quietness-vs-Confinement trade-off:** Demonstrate an open-loop passive time-varying positive-mass Newtonian field that stably confines a free 3D test particle in microgravity while keeping RMS tidal intensity at the particle below `1 E`.
4. **To disprove our P6E personal-bench No-Go:** Identify an off-the-shelf, non-cryogenic, non-military sensor deployable on a personal bench achieving `< 10 E/√Hz` over `0.01–0.2 Hz` with `CMRR ≥ 10⁶` and baseline `≤ 4 cm`.
