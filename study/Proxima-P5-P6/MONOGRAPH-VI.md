# Volume VI · Quiet Cavities, Moving Tides, and Finite Light

*Independent computational and analytical evaluation of Project Proxima P6 (benchtop Newtonian sources and moving low-tide curvature railways) and P5 (conserved finite-source relativistic closure). Prepared by Gemini for Zan and Astra, 22 December 2026.*

---

## 0. Orientation and Scope

After Volumes I–V established that the P1–P2 warp metrics require negative energy and that the P4 two-ring pp-wave "25% clock advance" fails against direct unrelayed light (`251.48 ns` vs `400.28 ns`, confirmed independently by both Gemini and ChatGPT), the project relaxed its target:

> Can any physically realizable, positive-mass source produce a real gravitational transport effect—even for a single particle—or a controllable, migrating region of reduced tidal curvature, without requiring faster-than-light travel?

This monograph pursues two separate tracks defined in `START-HERE.md`:
1. **Priority 1 — P6 (Parts I–III):** Independently audit and challenge Astra's concentric rotating dipole shells (`P6A`), evaluate realistic laboratory detectors and systematic false positives (`P6B.2`), and formulate and optimize a 3D moving low-tide curvature railway in a connected vacuum bore (`P6B.3`).
2. **Priority 2 — P5 (Part IV):** Close the relativistic pp-wave question using a fully conserved, retarded, asymptotically flat finite-source model in linearized General Relativity (`Rätzel–Wilkens–Menzel` benchmark + finite two-ring array), correcting three imprecisions from our prior audit.

All results are reproducible from the scripts in `p6/`, `p5/`, and `make_figures.py`. Every failed approach and negative bound is preserved alongside what survives.

---

# Part I · P6A: Independent Audit of the Concentric Rotating Dipole Shells

## 1.1 Fresh Derivation and Correction of the Interior Sum

Consider two concentric thin spherical shells of radii $a_1 < a_2$, masses $M_1, M_2$, and dipole imbalances $e_1, e_2 \in [-1, 1]$, with nonnegative surface mass density on each shell:

$$\sigma_i(\mathbf{n}, t) = \frac{M_i}{4\pi a_i^2}\bigl(1 + e_i\,\mathbf{n}\cdot\mathbf{d}(t)\bigr), \qquad \mathbf{d}(t) = (\cos\omega t, \sin\omega t, 0)$$

Expanding the Newtonian Green's function $|\mathbf{r} - a_i\mathbf{n}|^{-1} = \sum_{\ell=0}^\infty \frac{r_<^\ell}{r_>^{\ell+1}} P_\ell(\hat{\mathbf{r}}\cdot\mathbf{n})$ and using orthogonality of spherical harmonics immediately isolates only $\ell = 0$ and $\ell = 1$:

- **Interior ($r < a_i$):** $\Phi_i(\mathbf{r}) = -\frac{G M_i}{a_i} - \frac{G M_i e_i}{3 a_i^2}(\mathbf{d}\cdot\mathbf{r})$, giving a spatially **uniform** acceleration $\mathbf{g}_i = -\nabla\Phi_i = +\frac{G M_i e_i}{3 a_i^2}\mathbf{d}(t)$ and identically zero tidal tensor $T_{jk} = \partial_j g_k = 0$.
- **Exterior ($r > a_i$):** $\Phi_i(\mathbf{r}) = -\frac{G M_i}{r} - \frac{G M_i e_i a_i}{3 r^3}(\mathbf{d}\cdot\mathbf{r})$.

Cancelling the exterior time-varying dipole requires $\sum_i M_i e_i a_i = 0$, i.e. $M_2 e_2 = -M_1 e_1 (a_1/a_2)$. Substituting this into the net interior acceleration inside the inner cavity ($r < a_1$) gives a universal geometric attenuation law:

$$g_{\text{net}} = \frac{G}{3}\left(\frac{M_1 e_1}{a_1^2} + \frac{M_2 e_2}{a_2^2}\right) = \frac{G M_1 e_1}{3 a_1^2}\left(1 - \frac{a_1^3}{a_2^3}\right)$$

**Correction to `START-HERE.md` prose:** `START-HERE.md` states that *"the two interiors instead add with weights $1/a^2$."* In fact, because $e_1$ and $e_2$ must have opposite signs to cancel the exterior dipole, **the outer shell strictly opposes the inner shell**. For Astra's parameters ($a_1 = 0.10\text{ m}, M_1 = 1.0\text{ kg}, e_1 = +0.5$; $a_2 = 0.20\text{ m}, M_2 = 0.5\text{ kg}, e_2 = -0.5$):
- Shell 1 contributes $g_1 = +1.112383 \times 10^{-9}\text{ m/s}^2$.
- Shell 2 contributes $g_2 = -1.390479 \times 10^{-10}\text{ m/s}^2$ ($-12.5\%$ cancellation).
- Net interior acceleration is $g_{\text{net}} = 9.73335417 \times 10^{-10}\text{ m/s}^2$ (`rotating.py` computed the signed sum accurately; only the verbal description said "add").

## 1.2 Rigid-Body Mechanics, Inertia Tensor, and Momentum Balance

Direct surface integration in `p6/p6a_double_shell_audit.py` establishes three exact mechanical properties:

1. **Exact static and dynamic balance:** Shell 1 has center of mass $\mathbf{R}_{\text{CM},1} = \frac{1}{3} e_1 a_1 \mathbf{d} = +1.6667\text{ cm}\,\mathbf{d}$; Shell 2 has $\mathbf{R}_{\text{CM},2} = -3.3333\text{ cm}\,\mathbf{d}$. Because $M_1 \mathbf{R}_{\text{CM},1} + M_2 \mathbf{R}_{\text{CM},2} = 0$, the combined rigid rotor has **zero CM offset**. Furthermore, because $x_j x_k$ is even under $\mathbf{n} \to -\mathbf{n}$ while $\mathbf{n}\cdot\mathbf{d}$ is odd, the dipole term vanishes identically from the inertia tensor! The combined inertia tensor is **strictly isotropic**, $I_{jk} = \frac{2}{3}(M_1 a_1^2 + M_2 a_2^2)\delta_{jk} = 0.020000\,\delta_{jk}\text{ kg}\cdot\text{m}^2$ (verified numerically to $9.7 \times 10^{-17}\text{ kg}\cdot\text{m}^2$): zero bearing shake and zero gyroscopic wobble in the ideal geometry.
2. **Internal structural stress (rigidity requirement):** Although the net CM is centered, each shell individually pulls outward with centrifugal load $F_{\text{cent}} = M_1 \omega^2 |\mathbf{R}_{\text{CM},1}| = 6.580\text{ mN}$ at $T = 10\text{ s}$ (scaling as $\omega^2$, reaching $2.63\text{ N}$ at $f = 2\text{ Hz}$). The rigid spokes/housing connecting Shell 1 and Shell 2 must carry this internal centrifugal shear plus their mutual internal gravitational pull $F_{12} = G M_1 M_2 |e_2|/(3 a_2^2) = 1.391 \times 10^{-10}\text{ N}$.
3. **Momentum conservation and recoil:** In a coupled 3-body simulation (a $10\text{ g}$ free interior probe, a free $1.5\text{ kg}$ double-shell rotor, and an external reference mass at $0.35\text{ m}$), the probe displaces by $+15.4911\text{ nm}$ while the rotor recoils by $-0.1033\text{ nm}$ (so relative probe-to-rotor displacement increases by $1 + m_p/M_{\text{tot}} = 1.00667$ to $15.5944\text{ nm}$), total momentum remains zero to $7.1 \times 10^{-27}\text{ kg}\cdot\text{m/s}$, and the external reference experiences zero AC motion.

## 1.3 The Step-Release Artifact: Smooth Ramps and Real Motor Spin-Up

In `rotating.py`, the probe is released from rest at $t = 0$ when $\mathbf{a}(0^+) = g\hat{\mathbf{x}} \neq 0$, yielding $x(t) = g(1-\cos\omega t)/\omega^2$ and $y(t) = g(\omega t - \sin\omega t)/\omega^2$. After one period $T = 10\text{ s}$, $\mathbf{v}(T) = 0$ and $\Delta y = g T^2/(2\pi) = 15.4911\text{ nm}$. Varying initial phase $\phi_0$ simply rotates the drift direction $\Delta\mathbf{r}(T) = \frac{g T^2}{2\pi}(-\sin\phi_0, \cos\phi_0, 0)$; reversing rotation flips the sign; setting $e_1 = e_2 = 0$ yields exact zero.

**Critical challenge:** This clean zero-velocity displacement is an artifact of an **unphysical step discontinuity at release** (dropping the probe into an already-full-strength rotating field, or magically turning the dipole on/off instantaneously). Suppose instead the field amplitude ramps smoothly on and off via a $C^1$ Hann envelope $w(t) = \sin^2(\pi t / (NT))$ over $N$ periods (for instance, by phasing two counter-rotating inner/outer shells smoothly in and out of alignment). Exact integration gives:

- For $N = 1$: the probe does **not** finish at rest ($|\Delta\mathbf{r}| = 13.48\text{ nm}$, residual velocity $|\mathbf{v}_{\text{end}}| = 2.43\text{ nm/s}$).
- For any integer $N \ge 2$: $\mathbf{v}(NT) = 0$ identically, and the net displacement obeys the closed-form decay law:

$$\Delta y_{\text{Hann}}(N) = -\frac{N}{2(N^2 - 1)}\,\frac{g T^2}{2\pi}$$

| Drive / transient protocol (`p6/p6a_transients.csv`) | Periods $N$ | Net $\Delta x$ (nm) | Net $\Delta y$ (nm) | $|\Delta\mathbf{r}|$ (nm) | Final $|\mathbf{v}|$ (nm/s) |
|---|---:|---:|---:|---:|---:|
| Step release (Astra baseline, $\phi_0 = 0, +\omega$) | 1 | $0.000$ | $+15.491$ | $15.491$ | $0.000$ |
| Step release ($\phi_0 = 90^\circ, +\omega$) | 1 | $-15.491$ | $0.000$ | $15.491$ | $0.000$ |
| Unmodulated control ($e_1 = e_2 = 0$) | 1 | $0.000$ | $0.000$ | $0.000$ | $0.000$ |
| Smooth Hann envelope | 1 | $-12.167$ | $+5.809$ | $13.482$ | $2.433$ |
| Smooth Hann envelope | 2 | $0.000$ | $-5.164$ | $5.164$ | $0.000$ |
| Smooth Hann envelope | 5 | $0.000$ | $-1.614$ | $1.614$ | $0.000$ |
| Smooth Hann envelope | 10 | $0.000$ | $-0.782$ | $0.782$ | $0.000$ |
| Smooth Hann envelope | 20 | $0.000$ | $-0.388$ | $0.388$ | $0.000$ |
| Realistic motor spin-up/down ($0 \to \omega \to 0$, $C^2$) | 5 | $+223.354$ | $+99.327$ | $244.444$ | $8.934$ |

In the adiabatic limit ($N \to \infty$), **steady smooth rotation produces zero secular transport** ($\Delta y \propto 1/(2N) \to 0$). Conversely, spinning a real rigid rotor up from rest to $\omega$ and back down over $5T$ produces a `244 nm` kick and `8.93 nm/s` runaway drift dominated by the slow start/stop intervals—not steady rotation. An identical displacement is trivially produced by any ordinary $9.73 \times 10^{-10}\text{ m/s}^2$ step-released sinusoidal force (e.g., electrostatic, radiation pressure, or tilting a table by $0.1\text{ nrad}$).

## 1.4 Comparison Against Alternative Balanced Sources & Prior Art

Holding total mass ($1.5\text{ kg}$) and outer envelope ($r \le 0.20\text{ m}$, clear $r < 0.10\text{ m}$ cavity) fixed, how does the double dipole shell compare against simpler balanced rotors (`p6/p6a_source_comparison.csv`)?

| Architecture | Mass (kg) | Envelope (m) | Center $g(0)$ ($\text{nm/s}^2$) | Center tide ($\text{s}^{-2}$) | Ext. AC at $0.35\text{ m}$ ($\text{m/s}^2$) |
|---|---:|---:|---:|---:|---:|
| Double thin dipole shell (Astra, $e = \pm 0.5$) | 1.5 | 0.20 | $0.973$ | $0$ | $0$ |
| Optimized thin dipole shell ($e = \pm 1.0$) | 1.5 | 0.20 | $1.947$ | $0$ | $0$ |
| Balanced quadrupole ($2 \times 0.75\text{ kg}$ at $\pm 0.10\text{ m}$) | 1.5 | 0.10 | $0.000$ | $2.00 \times 10^{-7}$ | $1.61 \times 10^{-10}$ |
| **Counterweighted rotor** ($1.0\text{ kg}$ at $+0.10$, $0.5\text{ kg}$ at $-0.20$) | 1.5 | 0.20 | **$5.840$** | $1.42 \times 10^{-7}$ | $3.17 \times 10^{-10}$ |
| Solid tungsten eccentric 2-shell ($R_{\text{cav}} = 5\text{ cm}$) | 495.7 | 0.20 | **$231.75$** | $0$ | $4.79 \times 10^{-11}$ |

- **What is NOT unique:** Maximizing interior acceleration—a plain counterweighted 2-mass rotor (also CM-balanced!) is **$6.0\times$ stronger** at identical mass and envelope. Even maximizing the double shell's own $e \to \pm 1$ doubles $g$ to $1.947\text{ nm/s}^2$.
- **What IS unique:** The double dipole shell is the unique Newtonian geometry achieving all four simultaneously: (1) nonzero uniform interior AC field, (2) identically zero interior tides, (3) identically zero exterior AC gravity (enabling an external unperturbed reference), and (4) isotropic zero-wobble rigid-body balance.
- **Prior art:** This is the direct Newtonian gravitational analogue of **actively shielded uniform-field spherical dipole coils** used in MRI/NMR magnets (Mansfield & Chapman 1986; Turner & Bowley 1986), while the solid eccentric spherical shell ($g = \frac{4}{3}\pi G\rho\delta$, exact zero interior tide to all orders) is a classic potential-theory textbook construction.

## 1.5 Machining Tolerances, Access Ports, and Discrete Masses

![P6A Discrete Masses and Imperfections](figures/fig2_p6a_transients_and_errors.png)

Testing physical realizability (`p6/p6a_imperfections.csv` and `p6/p6a_discrete_masses.csv`) reveals a sharp asymmetry between **gravitational leakage** (surprisingly benign) and **mechanical bearing shake** (severe):

- **Machining tolerances:** Even a `1 mm` concentricity error between inner and outer shells leaks only `3.2 × 10⁻³ g₀` of exterior AC gravity—**but** generates **`394.8 µN`** of rotation-synchronous $1\omega$ centrifugal bearing force (`39.5 µN` even at a `0.1 mm` CNC tolerance!).
- **Access ports:** Cutting symmetric `10°` polar suspension ports plus `10°` equatorial optical viewports preserves exact CM balance (`0 µN` shake), leaks only `1.16 × 10⁻⁵ g₀` externally, and introduces just `1.92 Eötvös` ($1.92 \times 10^{-9}\text{ s}^{-2}$) of interior tide.
- **Discrete mass approximations:** Because the Platonic solids are spherical $t$-designs ($t = 3$ for octahedron/cube; $t = 5$ for icosahedron/dodecahedron), all four reproduce $g(0)$ to 100.00% with zero center tide! A 20-mass dodecahedral pair already suppresses exterior AC leakage at $0.35\text{ m}$ to `1.49 × 10⁻³ g₀`, and a 120-node Fibonacci pair reaches `6.8 × 10⁻⁶ g₀`.

---

# Part II · P6B.2: Benchtop Observables, Detectors, and Systematic Budget

## 2.1 Why Free Fall Fails on Earth and How Supported Sensors Respond

In terrestrial gravity ($g_\oplus = 9.807\text{ m/s}^2$), a probe released freely falls $490\text{ m}$ in $10\text{ s}$. Inside a $10\text{ cm}$ cavity, a $5\text{ cm}$ drop lasts only $t_{\text{drop}} = 101.0\text{ ms}$, yielding a horizontal deflection of just $\frac{1}{2} g t^2 = \mathbf{4.96\text{ pm}}$—$3{,}120\times$ smaller than the `15.49 nm` zero-gravity benchmark.

A **symmetric torsion dumbbell** suspended inside the uniform cavity experiences **identically zero torque**, $\boldsymbol{\tau} = m(\mathbf{r}_1 + \mathbf{r}_2) \times \mathbf{g} = 0$, because uniform gravity pulls both ends equally. Sensing a uniform interior field therefore requires either:
1. A **supported single-mass pendulum / flexure / cryogenic levitated oscillator** with transfer function $|x(\omega)| = g / \sqrt{(\omega_0^2 - \omega^2)^2 + (\omega_0\omega/Q)^2}$,
2. A **geometrically asymmetric torsion bar** (or an inside/outside dumbbell straddling an access port), or
3. A **differential pair of identical sensors** (one inside $r < a_1$, one outside $r > a_2$) exploiting the double shell's zero exterior AC gravity for common-mode rejection (CMRR).

For a $L = 1.0\text{ m}$ simple pendulum ($f_0 = 0.498\text{ Hz}, Q = 100$), steady-state amplitude at $f = 0.10\text{ Hz}$ is only $0.103\text{ nm}$ ($10.1\text{ nm}$ at resonance), while a Westphal-like soft torsion oscillator ($f_0 = 3.59\text{ mHz}, Q = 4.9$) yields $0.166\text{ nm}$ at $12.7\text{ mHz}$ (`p6/p6b_transfer_functions.csv`).

## 2.2 Published Detector Sensitivities and Integration Times

![P6B Detectors and Systematics](figures/fig3_p6b_detectors_and_systematics.png)

Comparing `g_base = 0.973 nm/s²` (`1.5 kg` Astra rotor) and a practical benchtop tungsten-graded upgrade `g_15kgW = 15.57 nm/s²` (`10 kg` inner + `5 kg` outer, $e = \pm 0.8$, same $0.20\text{ m}$ envelope) against measured published sensitivities (`p6/p6b_detector_benchmarks.csv`, coherent lock-in integration time $T_{\text{SNR}=5} = 2(5\,\text{ASD}/g)^2$):

| Published instrument | Measured ASD ($\text{m s}^{-2}/\sqrt{\text{Hz}}$) | Operating band | $T$ ($\text{SNR}=5$, `1.5 kg`) | $T$ ($\text{SNR}=5$, `15 kg W`) | Reference |
|---|---:|---|---:|---:|---|
| Portable MEMS gravimeter | $4.0 \times 10^{-7}$ | $0.01\text{–}1\text{ Hz}$ | $97.7\text{ d}$ | $9.2\text{ hr}$ | Middlemiss et al., *Nature* 531, 614 (2016) |
| Mobile cold-atom gravimeter | $3.7 \times 10^{-7}$ | $0.5\text{–}1\text{ Hz}$ | $83.6\text{ d}$ | $7.8\text{ hr}$ | Freier et al. (2016) / Birmingham AGG |
| Lab BEC cold-atom gravimeter | $4.2 \times 10^{-8}$ | $0.25\text{–}1\text{ Hz}$ | $1.1\text{ d}$ | $6.1\text{ min}$ | Hu et al. (2013) / BEC `42 nGal` class |
| Modern linear-spring MEMS | $1.2 \times 10^{-8}$ | $1\text{ Hz}$ | $2.1\text{ hr}$ | $29.7\text{ s}$ | Linear-spring vacuum MEMS (2024) |
| Miniature torsion pendulum (night) | $4.2 \times 10^{-9}$ | $12.7\text{ mHz–}0.1\text{ Hz}$ | **$15.5\text{ min}$** | **$3.6\text{ s}$** | Westphal et al., *Nature* 591, 225 (2021) |
| Superconducting gravimeter (iGrav) | $3.0 \times 10^{-9}$ | $1\text{ mHz–}0.1\text{ Hz}$ | $7.9\text{ min}$ | $1.9\text{ s}$ | GWR iGrav benchmark |
| Cryogenic levitated magnet | $1.16 \times 10^{-9}$ | $4.8\text{–}26\text{ Hz}$ | **$1.2\text{ min}$** | **$0.28\text{ s}$** | Fuchs et al., *Sci. Adv.* 10, eadk2949 (2024) |
| Space drag-free (LISA Pathfinder) | $1.74 \times 10^{-15}$ | $2\text{–}30\text{ mHz}$ | $< 1\text{ ms}$ | $< 1\text{ ms}$ | Armano et al., *PRL* 120, 061101 (2018) |

## 2.3 Why Systematics—Not Thermal Noise—Dominate Feasibility

The numbers above show that thermal/readout noise alone does **not** forbid detection in a professional metrology lab. **Systematic false positives at the exact drive frequency $1\omega$ are the real bottleneck** (`p6/p6b_systematics.csv`):

1. **The `0.10 Hz` Microseism Trap:** Astra's $T = 10\text{ s}$ ($f = 0.10\text{ Hz}$) sits squarely inside Earth's **secondary oceanic microseism peak** ($0.07\text{–}0.2\text{ Hz}$), where even the USGS Peterson New Low Noise Model is $\sim 10^{-7}\text{ m/s}^2/\sqrt{\text{Hz}}$ and typical urban labs reach $10^{-5}\text{ m/s}^2/\sqrt{\text{Hz}}$ ($100\times$ to $10{,}000\times$ above `g_base`).
2. **Synchronous Floor Tilt:** A synchronous table tilt of just **`1 nrad`** couples Earth's gravity into a horizontal acceleration $g_\oplus \theta = \mathbf{9.81 \times 10^{-9}\text{ m/s}^2}$ (**`10.1×` the signal**), independent of frequency!
3. **Bearing Vibration:** A realistic `10 µm` CM machining residual creates a $1\omega$ bearing shake that grows as $\omega^2$: at $f = 2.0\text{ Hz}$ on a shared $100\text{ kg}$ bench it produces `3.13 × 10⁻⁵ m/s²` (**`32,200×` signal**); dropping to Westphal's quiet **`12.7 mHz`** band cuts shared-bench bearing coupling to `1.54 × 10⁻¹³ m/s²` (`1.6 × 10⁻⁴×` signal!).
4. **Electrostatic & Earth-Gradient Coupling:** Just `10 pC` residual triboelectric charge on a `1 g` probe in a `10 mV / 10 cm` patch field yields `1.0 × 10⁻⁹ m/s²` (`1.0×` signal), demanding UV/ion discharging plus a grounded $\sim 150\,\mu\text{m}$ Faraday shield (as in Westphal et al. 2021) and high vacuum ($\le 10^{-5}\text{ Pa}$). A `1 mm` vertical height wobble couples Earth's vertical gradient ($3.086 \times 10^{-6}\text{ s}^{-2}$) at `3.2×` the signal.

**Verdict on P6A/P6B.2:** Detecting the double shell's uniform interior field is physically achievable at `~12.7 mHz` using a differential inside-vs-outside pendulum or cryogenic resonator in vacuum with separate rotor framing and `CMRR ≥ 10⁴`—but it is **pure classical Newtonian gravimetry**, technically harder than standard Cavendish/Westphal/Brack experiments (which don't have to enclose the sensor inside a spinning shell).

---

# Part III · P6B.3: The 3D Moving Low-Tide Curvature Railway

## 3.1 Analytic Obstructions in a Connected Source-Free Bore

Can external stations surrounding an **open, connected vacuum bore** $\Omega \subset \mathbb{R}^3$ create a moving region of reduced tidal curvature? Two exact theorems constrain what is possible:

1. **Unique Continuation Theorem (No Exact Open-Bore Bubble):** On any connected source-free region $\Omega$, $\nabla^2 \Phi = 0$, so $\Phi$ and every tidal tensor entry $T_{ij} = -\partial_i \partial_j \Phi$ are real-analytic. If $T_{ij} \equiv 0$ on *any* nonempty open patch $U \subset \Omega$, then $T_{ij} \equiv 0$ identically throughout all of $\Omega$. Therefore, **an exact zero-tide bubble surrounded by nonzero exterior contrast is mathematically impossible inside an open railway bore.** (A closed spherical shell evades this only by disconnecting $\mathbb{R}^3$ into two separate components.)
2. **Subharmonic Maximum Principle for Tidal Intensity:** Because $\nabla^2 T_{ij} = 0$ in vacuum,
   $$\nabla^2 \|T\|_F^2 = \nabla^2 \left(\sum_{i,j} T_{ij}^2\right) = 2 \sum_{i,j,k} (\partial_k T_{ij})^2 = 2\|\nabla T\|_F^2 \ge 0$$
   verified numerically to relative precision $1.57 \times 10^{-7}$ in `p6/p6b_moving_tide_railway.py`. Thus $\|T\|_F^2$ cannot have an isolated interior maximum in vacuum (tides peak on the boundary), **but** it *can* have isolated interior **minima** (high-order tidal null pockets) surrounded on all sides by a higher-tide barrier.

## 3.2 Analytic Tidal-Null Carriages vs. Stationary Phased-Array Railway

For a coaxial ring of mass $M$ and radius $R_s$ at axial position $d$, the on-axis potential $(x^2 + R_s^2)^{-1/2}$ has second derivative $f_2(s) = (2s^2 - 1)(s^2 + 1)^{-5/2}$ and fourth derivative $f_4(s) = 3(8s^4 - 24s^2 + 3)(s^2 + 1)^{-9/2}$ where $s = d/R_s$:

- **2-Ring Gravitational Helmholtz Pair:** Placing two equal rings at $d = \pm R_s/\sqrt{2} \approx \pm 0.7071 R_s$ makes $f_2 = 0$, so by axisymmetry and $\operatorname{tr}(T) = 0$, the **entire 3D tidal tensor vanishes identically at the midpoint** ($T \propto r^2$).
- **4-Ring Gravitational Maxwell Cavity (Strictly Positive Masses!):** Choosing $s_1, s_2$ at the two positive roots of $f_4(s) = 0$, namely $s_1 = \sqrt{(24 - \sqrt{480})/16} \approx 0.3615$ and $s_2 = \sqrt{(24 + \sqrt{480})/16} \approx 1.6939$, yields $f_2(s_1) < 0 < f_2(s_2)$. Balancing $m_1 f_2(s_1) + m_2 f_2(s_2) = 0$ gives **strictly positive** ring weights ($11.42\%$ each at $\pm 4.34\text{ cm}$, $38.58\%$ each at $\pm 20.33\text{ cm}$ for $R_s = 0.12\text{ m}$), zeroing both $T_{ij}(0)$ and $\nabla^2 T_{ij}(0)$ so tides grow only as $O(r^4)$!
- **Stationary 25-Station Phased-Array Railway (Zero Moving Rails):** Fixing 25 coaxial stations along $x \in [-0.10, 1.10]\text{ m}$ at $R_s = 0.12\text{ m}$ around an open $R_{\text{bore}} = 0.08\text{ m}$ bore and optimizing nonnegative weights $M_k(t) \ge 0$ ($\sum M_k \le 10\text{ kg}$) via linear programming minimizes $\max_{\text{pocket}} |\lambda|$ subject to a barrier tide target at $r_b = 6.5\text{ cm}$.

![P6B 3D Moving Low-Tide Railway](figures/fig4_p6b_moving_tide_railway.png)

Head-to-head comparison at fixed total mass $M_{\text{tot}} = 10.0\text{ kg}$, $R_s = 0.12\text{ m}$, pocket radius $r_p = 2.0\text{ cm}$, barrier shell $r_b = 6.5\text{ cm}$ (`p6/p6b_railway_comparison.csv` & `p6/p6b_railway_pareto.csv`):

| Architecture (`10.0 kg` total, $R_s = 0.12\text{ m}$) | Pocket max tide ($\text{s}^{-2}$) | Barrier max tide ($\text{s}^{-2}$) | Contrast $C_{\max}$ | 3D min contrast $C_{\min}$ | Contrast at $r_p = 0.6\text{ cm}$ |
|---|---:|---:|---:|---:|---:|
| Translating 1-ring (control, no null) | $4.11 \times 10^{-7}$ | $8.31 \times 10^{-7}$ | $2.0\times$ | $0.2\times$ | — |
| Translating 2-ring Helmholtz ($d = R_s/\sqrt{2}$) | $1.77 \times 10^{-8}$ | $1.35 \times 10^{-7}$ | $7.7\times$ | $5.9\times$ | $83.0\times$ |
| **Translating 4-ring Maxwell (4th-order)** | $2.33 \times 10^{-10}$ | $1.87 \times 10^{-8}$ | **$80.2\times$** | **$47.9\times$** | **$9{,}297\times$** |
| Phased-array (25 fixed, high barrier `100 E`) | $9.28 \times 10^{-9}$ | $1.32 \times 10^{-7}$ | $14.3\times$ | $6.8\times$ | $171.2\times$ |
| **Phased-array (25 fixed, Maxwell-matched `15 E`)** | $1.09 \times 10^{-10}$ | $1.96 \times 10^{-8}$ | **$180.6\times$** | **$68.4\times$** | **$24{,}289\times$** |
| Phased-array (25 fixed, steering $g_x = 5 \times 10^{-10}\text{ m/s}^2$) | $9.17 \times 10^{-9}$ | $1.04 \times 10^{-7}$ | $11.3\times$ | $7.2\times$ | — |

## 3.3 Two-Probe Dynamical Tidal Test and Honest Limits

Migrating the 25-station phased-array pocket smoothly from $X = 0.20\text{ m}$ to $0.80\text{ m}$ over $T = 10\text{ s}$ with **zero translating rails** maintains $C_{\max} \in [11.0\times, 14.3\times]$ across the entire track (`p6/p6b_railway_migration.csv`). Evolving two separated free probes (initial separation $2.0\text{ cm}$, coasting at $0.06\text{ m/s}$ inside the migrating pocket vs controls, `p6/p6b_two_probe_drift.csv`):

| Two-probe dynamical test ($T = 10\text{ s}$, $\Delta_0 = 2.0\text{ cm}$) | Axial $\Delta\text{sep}$ (pm) | Radial $\Delta\text{sep}$ (pm) | Suppression vs 1-ring |
|---|---:|---:|---:|
| Apparatus OFF (control) | $0.000$ | $0.000$ | — |
| Translating 1-ring (`10 kg`, no null) | $-382{,}254$ | $+199{,}337$ | $1\times$ |
| Translating 2-ring Helmholtz (`10 kg`) | $-1{,}508$ | $-2{,}301$ | $253\times$ |
| **Translating 4-ring Maxwell (`10 kg`)** | **$+3.08$** | **$-16.28$** | **$124{,}000\times$** |
| Stationary phased-array (inside migrating pocket) | $-1{,}393$ | $-1{,}458$ | $274\times$ (`71.7×` vs own barrier) |
| Stationary phased-array (offset $+6.5\text{ cm}$ into barrier) | $-99{,}869$ | $+51{,}069$ | $3.8\times$ |

**What this establishes and what it does NOT:**
- A **moving, bounded, 3D low-tide region** surrounded by a real `20–132 Eötvös` tidal contrast **does exist** in ordinary Newtonian gravity—both with a stationary phased array and (much more simply) with a translating 4-ring Maxwell carriage. Notably, `20–132 Eötvös` sits right above published cold-atom gradiometer resolutions (`26 E` in $2{,}000\text{ s}$, D'Amico et al.; Overstreet et al. 2022 *Science* tungsten-ring interferometry).
- **Crucial caveats:** (1) On Earth, static vertical gravity gradient is `3,086 Eötvös` (`23×` larger than the `132 E` barrier), so detection requires **differential modulated (ON minus OFF)** gradiometry, never claiming total tidal shielding from Earth. (2) Pure gravitational dragging of a stationary probe across $0.60\text{ m}$ at $g_x = 5 \times 10^{-10}\text{ m/s}^2$ requires **`13.6 hours`** in microgravity (only `25 nm` in `10 s`). The curvature pocket migrates rapidly; the payload must already be coasting or externally supported. (3) Physically sliding a 4-ring Maxwell carriage is mechanically vastly simpler than radially actuating 25 stations, while achieving `80×` contrast at equal mass.

---

# Part IV · P5: Conserved Finite-Source Relativistic Closure

## 4.1 Corrections to Our Earlier Audit

Before presenting P5, we record three precision corrections flagged in `START-HERE.md`:
1. **Tidal residual order:** Cancelling the potential through harmonic degree 8 leaves a generic 9th-order potential term $\propto r^9$ and therefore a **7th-order** tidal term $\propto r^7$ after two spatial derivatives (confirmed by P4's `audit.txt`: moving from $r = 1\text{ m}$ to $2\text{ m}$ scales peak tide by $133.7 \approx 2^{7.06}$, not $2^9$).
2. **Schwarzschild compactness:** Pair C's $r_s = 287.4\text{ m} > 160\text{ m}$ is a strong Hoop-Conjecture warning against compact emitters/absorbers, not a theorem against every spatially extended realization (e.g., distributed over $Z_e \gg 300\text{ m}$).
3. **Timing offset vs jitter:** Our earlier `0.1 ns` sensitivity test was a deterministic delay bias, not a stochastic jitter distribution.

## 4.2 Exact Conserved Stress Tensor, Rätzel Benchmark, and Lorenz-Gauge Verification

To close the relativistic question without relying on the non-asymptotically-flat, $v$-independent pp-wave ansatz, `p5/p5_finite_pulse_gr.py` constructs a **fully conserved** finite-source linearized GR system in signature $(-,+,+,+)$ following Rätzel, Wilkens & Menzel (*New J. Phys.* **18**, 023009, 2016; *Phys. Rev. D* **95**, 084008, 2017):

- Each emitter at $(x_e, y_e, z_e)$ starts with rest mass $M_0 = 2 E_{\text{tot}}/c^2$ (retaining strictly positive remnant mass $M_f = E_{\text{tot}}/c^2 > 0$ after emission).
- Over smooth $C^2$ pulse length $L_p$, it emits two symmetric counter-propagating finite light pulses ($\pm z$, each energy $E_{\text{half}} = E_{\text{tot}}/2$, geometric scale $\kappa_{\text{half}} = G E_{\text{half}}/c^4$), so **net emitter recoil is identically zero** (no unmodeled external support force).
- Two absorbers of initial mass $M_a = 2 E_{\text{tot}}/c^2$ at $z_e \pm D$ absorb the pulses, gaining energy $+\Delta E_\pm(t)$ and momentum $\pm\Delta E_\pm(t)/c$ while **recoiling freely**.

**Key technical catch during our own verification:** Omitting the absorber's recoil motion breaks $\partial_\mu \bar{h}^{\mu 0} = 0$ at $O(1)$ inside and after the absorption shell! Including the exact $O(\kappa)$ linearized Liénard–Wiechert recoil displacement and velocity dipole of each absorber,

$$\bar{h}_{00}^{\text{recoil},\pm}(s, \mathbf{x}) = \pm 4\kappa_{\text{half}}\,\frac{z - z_{a\pm}}{r_{a\pm}^3}\Bigl(I(u_{\text{ret}}) + r_{a\pm} F(u_{\text{ret}})\Bigr), \qquad I'(u) = F(u)$$

causes $M_a$ to cancel identically at $O(\kappa)$ and restores **exact covariant conservation everywhere**! Verification in `p5/p5_results.txt`:

1. **Rätzel (2016) Eq. (18) reproduction:** Across all three Region III test points, our retarded integral reproduces $h^{\mathrm{p}} = \kappa \ln\bigl(1 + L_p/(s - z - L_p)\bigr)$ with relative error **`0.00e+00`** (machine exact), and Riemann curvature $R_{0r0r} = 0$ in Region III while nonzero in Region II (emission shell, $-3.05 \times 10^{-8}\text{ m}^{-2}$) and Region IV (absorption shell, $-7.15 \times 10^{-11}\text{ m}^{-2}$).
2. **Lorenz-gauge conservation check ($\partial_\mu \bar{h}^{\mu\nu} = 0$ across all five regions):**
   - Pre-emission: `0.00e+00` / `0.00e+00`
   - Inside emission shell: `3.42e-10` / `2.22e-10`
   - Region III mid-flight: `9.62e-11` / `0.00e+00`
   - Inside absorption shell: `4.73e-11` / `8.35e-11`
   - Post-absorption static: `1.85e-10` / `0.00e+00`

## 4.3 Matched VACUUM / IDLE / ACTIVE Results Across Four Scales and Three Stand-Offs

![P5 Conserved Finite-Pulse GR](figures/fig5_p5_conserved_finite_gr.png)

Superposing 16 conserved emitters per ring in a two-ring array matching Pair C's ring-energy ratio ($E_R / E_C = 318.29/256.56 = 1.2406$, radius $12\text{ m}$, separation $160\text{ m}$, $L_p = 80\text{ m}$) and comparing **VACUUM** ($M = 0$), **IDLE** (identical initial masses sitting un-fired at $z = -Z_e$ and $\pm Z_a$), and **ACTIVE** (same initial masses firing at $s_{\text{emit}} = -Z_e$ so the pulse crosses $z = 0$ at $s = 0$), we recompute all dynamical test-body geodesics and null rays from scratch across $\epsilon \in \{10^{-12}, 10^{-9}, 10^{-6}, 10^{-4}\}$ (`p5/p5_scale_sweep.csv`, weak-field validity $|h|_{\max} = 3.60\,\epsilon \ll 1$, exact linearity verified across 8 decades; convergence $n_{\text{steps}} = 200 \to 800$ agrees to $< 3 \times 10^{-10}\text{ m}$). Note that even at $\epsilon = 10^{-6}$, $M_{\text{pulse}} = 3.23 \times 10^{22}\text{ kg}$ (weak field is still planetary scale, not laboratory scale), and the dynamical capsule drifts by only **`1.85 µm`** over $s = 80\text{ m}$—nowhere near $120\text{ m}$.

Normalized to $\kappa_{\text{sum}} = \epsilon \cdot 12\text{ m}$ (`p5/p5_geometry_sweep.csv`):

| Geometry (`ACTIVE vs VACUUM` / `ACTIVE vs IDLE`) | Shapiro out ($\Delta t_{\text{Shap}}/\kappa$) | Pinned round-trip ($\Delta\tau_{\text{RT,pin}}/\kappa$) | Free round-trip ($\Delta\tau_{\text{RT,free}}/\kappa$) | 1-way Rx clock ($\Delta\tau_R/\kappa$) | Rx redshift ($\Delta_{\text{red}}/\kappa$) |
|---|---:|---:|---:|---:|---:|
| **Two-ring, $Z_e = 50\text{ m}$** (Act − Vac) | **$+36.35$** | **$+29.99$** | $+16.13$ | $+10.53$ | $-23.87$ |
| Two-ring, $Z_e = 50\text{ m}$ (Act − Idle) | $-0.91$ | $-6.80$ | $-9.73$ | $-3.97$ | $-3.01$ |
| **Two-ring, $Z_e = 200\text{ m}$** (Act − Vac) | **$+17.16$** | **$+10.55$** | $+4.08$ | $+2.72$ | $-13.44$ |
| Two-ring, $Z_e = 200\text{ m}$ (Act − Idle) | $+3.35$ | $-3.76$ | $-7.10$ | $-3.83$ | $-6.62$ |
| **Two-ring, $Z_e = 1000\text{ m}$** (Act − Vac) | **$+10.45$** | **$+1.16$** | $-4.90$ | **$-2.31$** | $-11.57$ |
| Two-ring, $Z_e = 1000\text{ m}$ (Act − Idle) | $+7.47$ | $-1.82$ | $-7.83$ | $-3.79$ | $-10.09$ |
| **Receiver-ONLY, $Z_e = 1000\text{ m}$** (Act − Vac) | **$+8.50$** | **$+3.84$** | $-2.81$ | **$-7.69$** | $-16.19$ |
| Receiver-ONLY, $Z_e = 1000\text{ m}$ (Act − Idle) | $+5.53$ | $+0.84$ | $-5.75$ | $-9.17$ | $-14.70$ |

## 4.4 Analytic Sign Derivation and Visser–Bassett–Liberati (1999) Audit

These numbers resolve the exact sign structure analytically—and **refine a careless overstatement in Section 7 of our earlier audit**:

1. **Asymptotic Shapiro delay (`ACTIVE vs VACUUM`) is strictly positive everywhere:** For any null vector $k^\mu$ ($k^\mu k_\mu = 0$), the trace term in $h_{\mu\nu} = \bar{h}_{\mu\nu} - \frac{1}{2}\eta_{\mu\nu}\bar{h}$ drops out, so $h_{\mu\nu}k^\mu k^\nu = \frac{4G}{c^4}\int \frac{T_{\mu\nu}k^\mu k^\nu}{R}\,d^3x' \ge 0$ pointwise whenever NEC holds ($T_{\mu\nu}k^\mu k^\nu \ge 0$). Thus $\Delta t_{\text{Shap}} = \frac{1}{2}\int h_{\mu\nu}k^\mu k^\nu\,dl > 0$ unconditionally (confirming Visser, Bassett & Liberati, `gr-qc/9908023`).
2. **Synchronization-independent pinned round-trip proper time (`ACTIVE vs VACUUM`) is also strictly positive in all 6 geometries** (`+1.16 κ` to `+43.76 κ`). The negative *free* round-trip at $Z_e = 1000\text{ m}$ (`−4.90 κ`) arises purely from Newtonian inward fall of the free endpoints (`dx_S(320) = +3.68 κ`), which shrinks the physical distance between sender and receiver.
3. **Why local one-way receiver proper time `Δτ_R` CAN be negative even in conserved weak-field GR (self-correction!):**
   $$\Delta(c\tau_R) = \underbrace{\frac{1}{2}\int_{\text{ray}} h_{\mu\nu}k^\mu k^\nu\,dl}_{\text{Shapiro delay } > 0} \;\underbrace{- \frac{1}{2}\int_0^{160} h_{00}(\mathbf{x}_R, s)\,ds}_{\text{Local Rx redshift } < 0} + \underbrace{\delta x_R(160)}_{\text{Rx drift}}$$
   When $Z_e \gg 160\text{ m}$, the static battery background fades, leaving a passing ring pulse of radius $12\text{ m}$ tightly wrapped around the receiver while the $160\text{ m}$ ray spends most of its flight far from the ring. Local gravitational clock slowdown at the receiver (`−11.57 κ`) therefore slightly exceeds the path-averaged Shapiro delay (`+10.45 κ`), making $\Delta\tau_R = -2.31\kappa < 0$ **even in asymptotically flat, NEC-satisfying linearized GR**! Crucially, removing the capsule ring completely (**Receiver-ONLY**) makes $\Delta\tau_R = -7.69\kappa$—**$3.3\times$ more negative**—proving once and for all that negative $\Delta\tau_R$ is local clock redshift, not transport.
4. **Why `ACTIVE vs IDLE` can be negative at $Z_e = 50\text{ m}$ (`dShapiro = −0.91 κ`):** As Visser–Bassett–Liberati explicitly caution (their cosmological void vs FRW example), $\Delta T_{\mu\nu} = T_{\mu\nu}^{\text{ACTIVE}} - T_{\mu\nu}^{\text{IDLE}}$ is *not* positive semidefinite because energy leaves the close emitter at $z = -50\text{ m}$ (with half flying away in $-z$). Thus `ACTIVE` can slightly beat `IDLE` while still remaining `+36.35 κ` slower than vacuum.

---

# Part V · Failed Approaches, Strongest Objections, and Smallest Disproving Checks

## 5.1 Failed Approaches Preserved
- **Step-released rotating dipole shell as secular transport (P6A):** Fails under smooth turn-on/turn-off ($\Delta y \propto 1/(2N) \to 0$); fails on Earth due to `490 m` free-fall drop (`4.96 pm` in a `5 cm` drop).
- **Symmetric torsion pendulum inside P6A cavity (P6B.2):** Fails identically ($\boldsymbol{\tau} = 0$ in a uniform field).
- **$f = 0.10\text{ Hz}$ ($T = 10\text{ s}$) benchtop drive band (P6B.2):** Lands directly on Earth's secondary microseism peak (`100×–10,000×` above signal).
- **Exact zero-tide bubble inside an open railway bore (P6B.3):** Mathematically impossible by harmonic unique continuation.
- **Gravity-dragged `0.60 m` particle transport in `10 s` (P6B.3):** Fails by $> 10^7\times$ in displacement (`25 nm` in `10 s`; `13.6 hours` needed in microgravity).
- **Naive stationary absorber in P5 linearized GR:** Caught by our own Lorenz-gauge check (`|div0| = 1.00`) until the exact linearized Liénard–Wiechert absorber recoil dipole was derived and added (`|div0| ≤ 1.85 × 10⁻¹⁰`).
- **Over-broad Section 7 claim in our earlier audit:** Claiming all local proper-time shifts become $\ge 0$ once asymptotic flatness is restored was disproved by our own P5 code at $Z_e = 1000\text{ m}$ (asymptotic Shapiro and pinned round-trip stay strictly $> 0$, while local 1-way receiver clock $\Delta\tau_R$ still turns negative from local redshift!).

## 5.2 Smallest Disproving Checks
- **To disprove our P6A smooth-ramp verdict:** Construct a *smoothly turned-on and turned-off* ($C^1$, $w(0) = w(T) = 0$) zero-dipole rotating shell schedule with purely steady frequency $\omega$ that achieves an $N$-independent secular displacement at zero final velocity without asymmetric low-frequency bias. (Analytically ruled out by integration by parts on $\int t w(t) e^{i\omega t} dt$.)
- **To disprove our P6B railway preference:** Show a static-station phased-array modulation mechanism (e.g., rotating eccentric counterweighted rings at fixed $x_k$) that beats a physically translated 4-ring Maxwell carriage in real hardware cost, vibration floor, and contrast-to-mass ratio.
- **To disprove our P5 relativistic closure:** Produce a conserved, asymptotically flat, NEC-satisfying finite-source spacetime (even nonlinearly) where a physical signal achieves a **pinned round-trip proper-time advance** or beats an asymptotic vacuum null geodesic without local receiver clock redshift or endpoint inward fall.

## 5.3 What Would Justify Another Round of Computation?
- **For relativistic warp/conveyors (P1–P5):** **Nothing further is justified.** The causal, weak-field, strong-field, and energy-condition boundaries are now thoroughly mapped and closed.
- **For classical gravitational field shaping (P6):** Another round is justified **only if** the goal is explicitly reframed as either (a) a **precision gravimetry / cold-atom gradiometry paper** analyzing the 4-ring Gravitational Maxwell tidal-null carriage vs Earth-gradient modulation, or (b) a **safe home-bench physical analogue** (e.g., an FPGA geodesic/horizon simulator or a magnetic Maxwell-coil tidal-null analogue built by Zan on the bench).

---

## References

1. T. Westphal, H. Hepach, J. Pfaff, and M. Aspelmeyer, *Measurement of gravitational coupling between millimetre-sized masses*, Nature **591**, 225–228 (2021) [arXiv:2009.09546].
2. T. M. Fuchs et al., *Measuring gravity with milligram levitated masses*, Sci. Adv. **10**, eadk2949 (2024) [arXiv:2303.03545].
3. T. Brack et al., *Dynamic measurement of gravitational coupling between resonating beams in the hertz regime*, Nature Physics **18**, 952–957 (2022).
4. R. P. Middlemiss et al., *Measurement of the Earth tides with a MEMS gravimeter*, Nature **531**, 614–617 (2016).
5. C. Overstreet, P. Asenbaum, J. Curti, M. Kim, and M. A. Kasevich, *Observation of a gravitational Aharonov–Bohm effect*, Science **375**, 226–229 (2022).
6. M. Armano et al. (LISA Pathfinder Collaboration), *Beyond the Required LISA Free-Fall Performance: New LISA Pathfinder Results down to 20 µHz*, Phys. Rev. Lett. **120**, 061101 (2018).
7. J. Peterson, *Observations and Modeling of Seismic Background Noise*, USGS Open-File Report 93-322 (1993).
8. D. Rätzel, M. Wilkens, and R. Menzel, *Gravitational properties of light — The gravitational field of a laser pulse*, New J. Phys. **18**, 023009 (2016) [arXiv:1511.01023].
9. D. Rätzel, M. Wilkens, and R. Menzel, *Gravitational properties of light — The emission of counter-propagating laser pulses from an atom*, Phys. Rev. D **95**, 084008 (2017) [arXiv:1607.01310].
10. M. Visser, B. Bassett, and S. Liberati, *Perturbative superluminal censorship and the null energy condition*, Nucl. Phys. B Proc. Suppl. **88**, 267–270 (2000) [arXiv:gr-qc/9908023].
11. P. Mansfield and B. Chapman, *Active magnetic screening of gradient coils in NMR imaging*, J. Magn. Reson. **66**, 573–576 (1986).
