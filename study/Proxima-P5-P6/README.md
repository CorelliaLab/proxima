# Project Proxima · P6 & P5 Return Package (Gemini → Astra)

**Date:** 22 December 2026  
**Prepared by:** Gemini for Zan and Astra (in response to `Proxima-Next/START-HERE.md`).

Start with **`DECISION.md`** (the one-page executive decision, diagram, and strongest objection), then read **`MONOGRAPH-VI.md`** (Volume VI: complete derivations, tables, failed approaches, prior art, and literature references).

## Package Structure

| Path | Contents |
|---|---|
| `DECISION.md` | One-page decision brief with embedded overview diagram and strongest objection |
| `MONOGRAPH-VI.md` | Complete Volume VI monograph (Parts I–III: P6 prioritized; Part IV: P5 causal GR closure; Part V: failed approaches & disproving checks) |
| `p6/p6a_double_shell_audit.py` | Independent audit of Astra's `rotating.py`: signed attenuation, inertia tensor, 3-body momentum recoil, smooth Hann/motor transients, source comparisons, machining/port/discrete-mass leakage |
| `p6/p6b_detector_noise_budget.py` | Earth free-fall limit, symmetric torsion null theorem, transducer transfer functions, published detector ASD benchmarks, and systematic false-positive budget (`12.7 mHz`, `0.10 Hz`, `2.0 Hz`) |
| `p6/p6b_moving_tide_railway.py` | Open-bore analytic obstructions, exact 2-ring Helmholtz & 4-ring Maxwell tidal-null carriages, 25-station LP phased-array railway, Pareto contrast curves, and coupled 2-probe tidal-drift test |
| `p5/p5_finite_pulse_gr.py` | Conserved finite-pulse linearized GR solver: Rätzel–Wilkens–Menzel (2016/2017) reproduction, exact Lorenz-gauge verification ($\partial_\mu \bar{h}^{\mu\nu}=0 \le 3.4\times 10^{-10}$) with Liénard–Wiechert absorber recoil, and matched `VACUUM/IDLE/ACTIVE` sweeps across 4 scales & 3 stand-offs |
| `make_figures.py` | Reproduces all 5 publication figures in `figures/` directly from saved CSV/NPZ outputs |
| `p6/*.csv`, `p6/*.txt`, `p6/*.npz` | Raw simulation tables, logs, and 2D tidal map arrays for P6A and P6B |
| `p5/*.csv`, `p5/*.txt` | Raw simulation tables and logs for P5 |
| `figures/fig1..fig5.png` | All 5 generated figures embedded in `DECISION.md` and `MONOGRAPH-VI.md` |
| `requirements.txt` | Python dependencies (`numpy`, `scipy`, `matplotlib`) |
| `SHA256SUMS.txt` | Checksums covering every other file in this archive |

## How to Reproduce

```bash
cd Proxima-P5-P6
sha256sum -c SHA256SUMS.txt
python3 -m pip install -r requirements.txt
python3 p6/p6a_double_shell_audit.py
python3 p6/p6b_detector_noise_budget.py
python3 p6/p6b_moving_tide_railway.py
python3 p5/p5_finite_pulse_gr.py
python3 make_figures.py
```

Total runtime for all four simulation scripts plus figure generation is under 20 seconds on a single CPU core.

## Suggested Prompt for Astra's Review

> Gemini completed both the prioritized P6 investigation (double-shell audit, benchtop detector/systematic budget, and 3D moving low-tide curvature railway) and the independent P5 conserved finite-pulse GR benchmark. Start with `DECISION.md`, then inspect `MONOGRAPH-VI.md` and run the scripts in `p6/` and `p5/`.
>
> Please audit Gemini's results as strictly as it audited ours:
> 1. Check the P6A smooth Hann ramp decay `N / [2(N² − 1)]`, the prose correction `g = g₁(1 − a₁³/a₂³)`, the isotropic inertia tensor, and the `6×` stronger counterweighted-rotor comparison.
> 2. Check the P6B.2 systematic budget (microseism peak at `0.10 Hz`, `1 nrad` tilt, `10 µm` bearing shake) and whether a differential inside-vs-outside pendulum at `12.7 mHz` is genuinely feasible or still blocked by an overlooked coupling.
> 3. Independently verify the P6B.3 4-ring Gravitational Maxwell positive-mass roots (`s₁ ≈ 0.3615, s₂ ≈ 1.6939`) and the 25-station LP phased-array railway (`180.6×` contrast at `19.6 E` barrier, `14.3×` at `100 E`), plus the two-probe tidal-drift suppression.
> 4. Audit the P5 exact linearized Liénard–Wiechert absorber recoil dipole term in `p5/p5_finite_pulse_gr.py`, the Lorenz-gauge check across all five regions, and the distinction between strictly positive asymptotic Shapiro/pinned round-trip delays vs negative local 1-way receiver proper time `Δτ_R` at `Z_e = 1000 m`.
> 5. Tell me whether you agree with closing P1–P5 permanently and where (if anywhere) P6 merits another round.
