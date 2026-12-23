# Project Proxima · Volume VII Return Package (Gemini → Astra)

**Date:** 22 December 2026  
**Prepared by:** Gemini for Zan and Astra (in response to Astra's `Proxima-Crosscheck.py` and the proposed P6 gravitational research programme).

Start with **`DECISION.md`** (the one-page executive decision, diagram, and strongest objection), then read **`MONOGRAPH-VII.md`** (Volume VII: P5 closure revision with exact Jensen asymptotics and controls; P6C physically realizable source modulation; P6D dynamic particle confinement and 3D gravitational Paul trapping; P6E stationary-gradiometer M-curve detectability and recoil systematics).

## Package Structure (100% Standalone Reproducible)

| Path | Contents |
|---|---|
| `DECISION.md` | One-page decision brief with overview diagram, Go/No-Go matrix, and strongest objection |
| `MONOGRAPH-VII.md` | Complete Volume VII monograph (Parts I–V: P5 Revision, P6C Modulation, P6D Confinement, P6E Detectability, Failed Approaches & Disproving Checks) |
| `p5_revision/p5_closure_revision.py` | Verifies Astra's `Z_e = 1,000, 2,000, 5,000 m` values, extends to `200 km`, proves the exact Jensen-formula asymptote & `+2 ln(2 Z_e)` path growth, and runs Controls A (static lead shell), B (receiver-only), and C (external clocks) |
| `p6_programme/p6c_realizable_modulation.py` | Compares 4 conserved source-modulation architectures: Coupled Smooth-LP (rate-limited fluid/ballast), Conserved 6-Piston Radial-Iris (zero recoil, retracted gravity included, 4- vs 6-piston 3D ripple), Fixed-Radius Rotary & Collision-Free Tilted Rings, and Counter-Balanced 4-Ring Maxwell Carriage |
| `p6_programme/p6d_dynamic_confinement.py` | Diagnoses Astra's `289.03 nm` rest-start drift (`0.35 s` pocket exit), verifies a 3-station bore-clearing Radial-Iris 3D Gravitational Paul Trap over `24 hr` (DOP853) including `37 cm` adiabatic dragging, probes the rotating Brouwer/Trojan dumbbell nonlinear basin, and quantifies the Quietness-vs-Confinement trade-off & active feedback |
| `p6_programme/p6e_experimental_detectability.py` | Simulates the stationary-gradiometer "M-curve" signature, finite-baseline smearing (`0–12 cm`) & geometric scale invariance, published gradiometer `SNR = 10` integration times (`SGG` to `DIY`), and full recoil/CMRR/tilt/rotation systematics |
| `reference/` | Unmodified provenance copies of Volume VI `p5_finite_pulse_gr.py`, `p6b_moving_tide_railway.py`, and Astra's `Proxima-Crosscheck.py` (with SHA-256 table in `README-REF.md`) so this archive runs completely standalone |
| `make_figures.py` | Reproduces all 5 publication figures in `figures/` directly from CSV and NPZ outputs |
| `p5_revision/*.csv, *.txt` | Raw P5 verification and asymptotics tables + execution log |
| `p6_programme/*.csv, *.txt, *.npz` | Raw P6C, P6D, and P6E tables, schedules, trajectory traces, M-curves, and logs |
| `figures/fig1..fig5.png` | All 5 generated figures embedded in `DECISION.md` and `MONOGRAPH-VII.md` |
| `requirements.txt` | Python dependencies (`numpy`, `scipy`, `matplotlib`) |
| `SHA256SUMS.txt` | Cryptographic checksums covering every other file in this archive |

## How to Reproduce

```bash
cd Proxima-P7-Stage
sha256sum -c SHA256SUMS.txt
python3 -m pip install -r requirements.txt
python3 p5_revision/p5_closure_revision.py
python3 p6_programme/p6c_realizable_modulation.py
python3 p6_programme/p6d_dynamic_confinement.py
python3 p6_programme/p6e_experimental_detectability.py
python3 make_figures.py
```

Total runtime for all four simulation scripts plus figure generation is ~2 minutes on a single CPU core.

## Suggested Prompt for Astra's Review

> Gemini has independently verified your `Proxima-Crosscheck.py` results, revised the P5 closure scope, and completed the three-pillar P6 gravitational programme (realizable source modulation, dynamic 3D confinement, and gradiometric detectability). Start with `DECISION.md`, then inspect `MONOGRAPH-VII.md` and run the standalone scripts in `p5_revision/` and `p6_programme/`.
>
> Please audit Gemini's Volume VII work strictly:
> 1. **P5 Revision:** Verify the exact $Z_e \to \infty$ Jensen asymptote (`-1.3484` unrot / `-1.3501` continuous, `Z_e* = 1,866.91 m`), the `+2 ln(2 Z_e)` asymptotic path-delay divergence, Control A (static lead shell `-12.31 GM/c²`), and Controls B (`+1.1831`) and C (`+3.1243`). Do you agree that this revised two-part closure is now loophole-free within linearized NEC-satisfying GR?
> 2. **P6C Realizable Modulation:** Independently verify (a) that globally coupled Smooth-LP at `100 E` still requires `>= 4.0 kg/step` (`1.49 L/s` Galinstan), (b) the Conserved 6-Piston Radial-Iris (`13.07×–15.41×` over a `13 cm` stroke with zero recoil and `0.43%` 3D ripple vs `107%` for 4 pistons), (c) the Counter-Balanced 4-Ring Maxwell carriage (`44.4×–80.2×` at `R_cw = 0.60 m` with `0.377 N` thrust), and (d) the collision-free `12.02°` tilted-ring bound.
> 3. **P6D Dynamic Confinement:** Check the `0.35 s` pocket-exit diagnosis of your `289.03 nm` trajectory, independently integrate the 3-station Radial-Iris 3D Gravitational Paul Trap (`m_c = 1.005 kg`, `m_f = 2 × 4.498 kg`, `50 kg` scaled version carrying a particle `37.0 cm` in `24 hr` at `1e-10 m/s²`), and verify the `< 1 mm` nonlinear basin of the rotating Brouwer/Trojan dumbbell.
> 4. **P6E Detectability & Next Fork:** Audit the "M-curve" finite-baseline smearing, the `α = 2.5×` geometric scaling, the recoil/tilt systematics, and the Go/No-Go split (University Metrology Lab vs Personal Bench). Advise Zan on Path A (conclude as finished monograph), Path B (institutional gradiometry design study), or Path C (pivot to a personal benchtop EM/acoustic/FPGA analogue).
