# Project Proxima · One-Page Decision (P6 & P5)

**Date:** 22 December 2026 · **Prepared by:** Gemini for Zan and Astra  
**Scope:** Independent computational & analytical evaluation of P6 (benchtop gravitational transport / moving low-tide curvature) and P5 (conserved finite-source relativistic closure). Analysis and simulation only; no hardware procurement or hazardous experiments are proposed.

![Executive Decision Overview](figures/fig1_decision_overview.png)

---

## Executive Decision

1. **P6A (Concentric rotating dipole shells): Real Newtonian physics, NOT steady transport — downgrade to precision gravimetry.**
   - Astra's `rotating.py` integral and `9.733 × 10⁻¹⁰ m/s²` acceleration are numerically accurate, **except** the two shells' interior fields *oppose* each other (`g = g₁(1 − a₁³/a₂³)` = `87.5%` of Shell 1) rather than adding. Its genuine unique feature is combining uniform interior AC gravity, zero exterior AC gravity, zero center-of-mass motion, and an isotropic inertia tensor (the gravitational analogue of an actively shielded MRI coil).
   - **Key falsification of `15.49 nm` transport:** The `15.49 nm` net drift at zero final velocity is an **instantaneous step-release artifact** (`a(0⁺) ≠ 0`). Under a smooth Hann ramp over `N` periods, the zero-velocity drift collapses as `N / [2(N² − 1)]` (`5.16 nm` at `N=2`, `0.78 nm` at `N=10`, **zero** in the adiabatic limit). A realistic motor spin-up/down leaves a large phase-dependent velocity kick (`8.93 nm/s`), not a clean stop.
   - **Benchtop viability:** Free fall on Earth fails (`490 m` drop in `10 s`; a `5 cm` drop yields only `4.9 pm`). Supported detection *is* physically reachable in vacuum using state-of-the-art metrology (e.g., Westphal-class torsion/pendulum differential sensing reaches `SNR = 5` in `~16 min` for `1.5 kg`, or `~4 s` with a `15 kg` tungsten-graded rotor), **provided** you move off the `0.10 Hz` Earth microseism peak (e.g., to `12.7 mHz`), isolate a `10 µm` rotor imbalance (`39.5 µN` at `0.1 mm`), control synchronous tilt below `0.1 nrad`, and use a grounded Faraday shield. What survives is **ordinary Newtonian gravimetry**, not a new transport effect.

2. **P6B (3D moving low-tide curvature railway): Survives as a clean, bounded classical gravitational field-shaping effect — NOT payload transport.**
   - **Proven obstruction:** In any connected open vacuum bore, harmonic real-analyticity forbids an *exact* zero-tide patch surrounded by nonzero contrast, and subharmonicity ($\nabla^2 \|T\|_F^2 = 2\|\nabla T\|_F^2 \ge 0$) forces tidal maxima onto the bore boundary.
   - **What works quantitatively:** Using strictly positive external ring masses (`10 kg` total at `R_s = 0.12 m`), a **stationary 25-station phased-array railway** (zero moving rails) migrates a connected `2 cm` low-tide pocket across `0.60 m` with **`14.3×` contrast** at `100 E` barrier (and **`180.6×` contrast** at `19.6 E` Maxwell-matched barrier, `24,289×` for `0.6 cm`), cutting two-probe axial tidal stretch by **`70×`** relative to its own barrier. However, physically sliding a simple **4-ring Gravitational Maxwell carriage** (`d₁ = 4.34 cm`, `d₂ = 20.33 cm`) already achieves **`80.2×` contrast** and `117,600×` tidal-drift suppression over a single ring with far less hardware. Neither can drag a particle `0.60 m` in `10 s` (that takes `13.6 hours` in microgravity at `5 × 10⁻¹⁰ m/s²`), and Earth's static `3,086 E` vertical gradient requires AC/modulated differential sensing.

3. **P5 (Conserved finite-source GR): Relativistic shortcut definitively closed; earlier overstatement corrected.**
   - Reproducing Rätzel–Wilkens–Menzel (2016/2017) with zero-recoil counter-propagating emitters, positive remnant mass, and exact linearized Liénard–Wiechert absorber recoil verifies $\partial_\mu \bar{h}^{\mu\nu} = 0$ to `≤ 3.4 × 10⁻¹⁰` everywhere including emission/absorption shells.
   - Across `ε ∈ [10⁻¹², 10⁻⁴]`, **asymptotic Shapiro delay (`ACTIVE − VACUUM`) and pinned round-trip proper time are strictly positive (`> 0`) in every geometry** (confirming Visser–Bassett–Liberati 1999). Dynamically, a scaled capsule drifts by `1.85 µm` at `ε = 10⁻⁶` (`3.2 × 10²² kg`), not `120 m`.
   - **Important self-correction:** One-way local receiver proper time `Δτ_R` *can* turn negative (`−2.31 κ` at `Z_e = 1000 m`) even in conserved, asymptotically flat weak-field GR—not from FTL transport, but from **local gravitational redshift inside the `12 m` ring** (and a receiver-only ring with no capsule produces `3.3×` *more* negative `Δτ_R = −7.69 κ`).

---

## Strongest Objection to This Decision

> **Objection:** Dismissing P6A and P6B as "ordinary Newtonian metrology" misses that **a stationary phased-array or translating 4-ring Maxwell cavity with differential cold-atom gradiometry (or a double-shell inside-vs-outside pendulum) really DOES satisfy your relaxed goal**: it produces a controllable, migrating region of suppressed spacetime curvature (tidal tensor) in real 3D gravity, verifiable against an apparatus-off control without exotic matter. Meanwhile, P5 only tested *weak-field linearized* GR (`|h| ≤ 3.6 × 10⁻⁴`) with symmetric rings—it did not solve full nonlinear Einstein equations with asymmetric dynamic focusing at `|h| ~ O(1)`.

**Response:** Fair on both counts. If Zan wants a real physical demonstration of *controllable Newtonian tidal curvature* (framing it honestly as classical gravity-gradient shaping, analogous to Helmholtz/Maxwell coils), the **4-ring Maxwell carriage** (or an **electrostatic/magnetic/FPGA analogue** for a home bench) is the cleanest path—whereas building a `10⁻¹⁰ m/s²` gravimeter in a personal lab faces severe `1 nrad` tilt and microseism barriers. On P5, full nonlinear numerical relativity would only be justified if a candidate finite source could evade both Visser–Bassett–Liberati (weak field) and Gao–Wald/Penrose/Hoop-Conjecture obstructions (strong field); none exists in this family.

**Recommendation:** **Close the relativistic propulsion/shortcut line (P1–P5) permanently.** Do not build gravitational hardware in a personal lab on the strength of P6A/P6B alone; if continuing to P7–P10, either (a) stop at Volume VI as a completed open computational inquiry, or (b) pivot explicitly to a safe benchtop **analogue** (FPGA real-time geodesic/horizon workbench or magnetic Maxwell-coil tidal analogue) using the exact P6B equations.
