# From paper sections to Python

53 curated links · 29 files · 24 individual definitions

Choose the left link for the paper and the right link for its implementation. These are reading recommendations. Following one does not establish that a claim is correct. Papers without direct code links are omitted.

[How the links work](PAPERS_TO_CODE.md) · [Open X-Ray](https://corellialab.github.io/proxima/)

## II · The unreachable bow

| Section | Python source |
| --- | --- |
| [The bill from Einstein’s equation](../study/Proxima/monographs/II.md?plain=1#L37) | [`run.py · energy`](../study/Proxima/studies/P1/run.py#L12) |
| [Can the flash take a detour?](../study/Proxima/monographs/II.md?plain=1#L83) | [`run.py · trace`](../study/Proxima/studies/P1/run.py#L19) |
| [The shutdown experiment](../study/Proxima/monographs/II.md?plain=1#L103) | [`run.py`](../study/Proxima/studies/P1/run.py#L1) |
| [A survey of 44 configurations](../study/Proxima/monographs/II.md?plain=1#L115) | [`run.py · trace`](../study/Proxima/studies/P1/run.py#L19) |

## III · The last bit to arrive

| Section | Python source |
| --- | --- |
| [The experiment](../study/Proxima/monographs/III.md?plain=1#L17) | [`pigeon.py`](../study/Proxima/studies/P2/pigeon.py#L1) |
| [Invert the wave equation](../study/Proxima/monographs/III.md?plain=1#L65) | [`pigeon.py · evolve`](../study/Proxima/studies/P2/pigeon.py#L13) |
| [Give the courier a road](../study/Proxima/monographs/III.md?plain=1#L103) | [`pigeon.py · geodesic`](../study/Proxima/studies/P2/pigeon.py#L48) |

## IV · The receiver moved

| Section | Python source |
| --- | --- |
| [Steering without a motor aboard](../study/Proxima/monographs/IV.md?plain=1#L53) | [`conveyor.py`](../study/Proxima/studies/P3/conveyor.py#L1) |
| [Solving the transverse equation](../study/Proxima/monographs/IV.md?plain=1#L55) | [`conveyor.py · integrate`](../study/Proxima/studies/P3/conveyor.py#L33) |
| [The delivery calculation](../study/Proxima/monographs/IV.md?plain=1#L91) | [`check.py · evaluate`](../study/Proxima/studies/P3/check.py#L5) |
| [Compare at a common time](../study/Proxima/monographs/IV.md?plain=1#L93) | [`check.py`](../study/Proxima/studies/P3/check.py#L1) |

## V · A quiet receiver

| Section | Python source |
| --- | --- |
| [The course and the controls](../study/Proxima/monographs/V.md?plain=1#L17) | [`trajectory.py`](../study/Proxima/studies/P4/trajectory.py#L1) |
| [Programming two rings](../study/Proxima/monographs/V.md?plain=1#L49) | [`rings.py · design`](../study/Proxima/studies/P4/rings.py#L12) |
| [Programming two rings](../study/Proxima/monographs/V.md?plain=1#L49) | [`rings.py`](../study/Proxima/studies/P4/rings.py#L1) |
| [How positive intensity makes opposite corrections](../study/Proxima/monographs/V.md?plain=1#L51) | [`rings.py · design`](../study/Proxima/studies/P4/rings.py#L12) |
| [What the receiver actually learns](../study/Proxima/monographs/V.md?plain=1#L105) | [`audit.py`](../study/Proxima/studies/P4/audit.py#L1) |
| [Three schedules and two controls](../study/Proxima/monographs/V.md?plain=1#L107) | [`single.py`](../study/Proxima/studies/P4/single.py#L1) |
| [How to reproduce the test](../study/Proxima/monographs/V.md?plain=1#L137) | [`test.py`](../study/Proxima/studies/P4/test.py#L1) |
| [Verification](../study/Proxima/monographs/V.md?plain=1#L145) | [`audit_proxima.py`](../study/Proxima-Gemini-Audit/scripts/audit_proxima.py#L1) |
| [Verification](../study/Proxima/monographs/V.md?plain=1#L145) | [`verify_edge_cases.py`](../study/Proxima-Gemini-Audit/scripts/verify_edge_cases.py#L1) |

## VI · Finite sources

| Section | Python source |
| --- | --- |
| [0. Orientation and Scope](../study/Proxima-P5-P6/MONOGRAPH-VI.md?plain=1#L7) | [`make_figures.py`](../study/Proxima-P5-P6/make_figures.py#L1) |
| [Part I · P6A: Independent Audit of the Concentric Rotating Dipole Shells](../study/Proxima-P5-P6/MONOGRAPH-VI.md?plain=1#L21) | [`p6a_double_shell_audit.py`](../study/Proxima-P5-P6/p6/p6a_double_shell_audit.py#L1) |
| [1.1 Fresh Derivation and Correction of the Interior Sum](../study/Proxima-P5-P6/MONOGRAPH-VI.md?plain=1#L23) | [`p6a_double_shell_audit.py · shell_field_and_tide`](../study/Proxima-P5-P6/p6/p6a_double_shell_audit.py#L43) |
| [Part II · P6B.2: Benchtop Observables, Detectors, and Systematic Budget](../study/Proxima-P5-P6/MONOGRAPH-VI.md?plain=1#L104) | [`p6b_detector_noise_budget.py`](../study/Proxima-P5-P6/p6/p6b_detector_noise_budget.py#L1) |
| [Part III · P6B.3: The 3D Moving Low-Tide Curvature Railway](../study/Proxima-P5-P6/MONOGRAPH-VI.md?plain=1#L147) | [`p6b_moving_tide_railway.py`](../study/Proxima-P5-P6/p6/p6b_moving_tide_railway.py#L1) |
| [3.2 Analytic Tidal-Null Carriages vs. Stationary Phased-Array Railway](../study/Proxima-P5-P6/MONOGRAPH-VI.md?plain=1#L158) | [`p6b_moving_tide_railway.py · solve_maxwell_4ring`](../study/Proxima-P5-P6/p6/p6b_moving_tide_railway.py#L108) |
| [Part IV · P5: Conserved Finite-Source Relativistic Closure](../study/Proxima-P5-P6/MONOGRAPH-VI.md?plain=1#L198) | [`p5_finite_pulse_gr.py`](../study/Proxima-P5-P6/p5/p5_finite_pulse_gr.py#L1) |
| [4.3 Matched VACUUM / IDLE / ACTIVE Results Across Four Scales and Three Stand-Offs](../study/Proxima-P5-P6/MONOGRAPH-VI.md?plain=1#L229) | [`p5_finite_pulse_gr.py · evolve_linearized_system`](../study/Proxima-P5-P6/p5/p5_finite_pulse_gr.py#L347) |

## VII · Distant clocks

| Section | Python source |
| --- | --- |
| [0. Orientation and Scientific Context](../study/Proxima-P7-Stage/MONOGRAPH-VII.md?plain=1#L7) | [`make_figures.py`](../study/Proxima-P7-Stage/make_figures.py#L1) |
| [Part I · P5 Closure Revision: Exact Asymptotics and Local Redshift](../study/Proxima-P7-Stage/MONOGRAPH-VII.md?plain=1#L20) | [`p5_closure_revision.py`](../study/Proxima-P7-Stage/p5_revision/p5_closure_revision.py#L1) |
| [1.1 Independent Verification of Astra's Proxima-Crosscheck.py](../study/Proxima-P7-Stage/MONOGRAPH-VII.md?plain=1#L22) | [`Proxima-Crosscheck.py`](../study/Proxima-P7-Stage/reference/Proxima-Crosscheck.py#L1) |
| [1.2 Exact Z_e → ∞ Analytic Derivation (Jensen Formula)](../study/Proxima-P7-Stage/MONOGRAPH-VII.md?plain=1#L37) | [`p5_closure_revision.py · analytic_asymptote_jensen`](../study/Proxima-P7-Stage/p5_revision/p5_closure_revision.py#L122) |
| [1.3 Standoff Sweep to 200 km and Three Decisive Controls](../study/Proxima-P7-Stage/MONOGRAPH-VII.md?plain=1#L57) | [`p5_closure_revision.py · integrate_path_and_clock`](../study/Proxima-P7-Stage/p5_revision/p5_closure_revision.py#L83) |
| [Part II · P6C: Physically Realizable Gravitational Source Modulation](../study/Proxima-P7-Stage/MONOGRAPH-VII.md?plain=1#L83) | [`p6c_realizable_modulation.py`](../study/Proxima-P7-Stage/p6_programme/p6c_realizable_modulation.py#L1) |
| [Part III · P6D: Dynamic Particle Confinement and Transport](../study/Proxima-P7-Stage/MONOGRAPH-VII.md?plain=1#L148) | [`p6d_dynamic_confinement.py`](../study/Proxima-P7-Stage/p6_programme/p6d_dynamic_confinement.py#L1) |
| [3.1 Root-Cause Diagnosis of Astra's 289 nm Rest-Start Trajectory](../study/Proxima-P7-Stage/MONOGRAPH-VII.md?plain=1#L150) | [`p6d_dynamic_confinement.py · diagnose_astra_and_p6c_trajectories`](../study/Proxima-P7-Stage/p6_programme/p6d_dynamic_confinement.py#L66) |
| [3.2 Beating Static Earnshaw's Theorem: 3D Gravitational Paul Trapping](../study/Proxima-P7-Stage/MONOGRAPH-VII.md?plain=1#L169) | [`p6d_dynamic_confinement.py · run_radial_iris_paul_trap`](../study/Proxima-P7-Stage/p6_programme/p6d_dynamic_confinement.py#L190) |
| [Part IV · P6E: Experimental Detectability, Recoil, and Go / No-Go Thresholds](../study/Proxima-P7-Stage/MONOGRAPH-VII.md?plain=1#L204) | [`p6e_experimental_detectability.py`](../study/Proxima-P7-Stage/p6_programme/p6e_experimental_detectability.py#L1) |

## VIII · Can we let go?

| Section | Python source |
| --- | --- |
| [0. Executive Summary & Epistemic Ledger](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L10) | [`make_figures.py`](../study/Proxima-P8-Stage/make_figures.py#L1) |
| [1. P8A — Independent 3D Verification, Falsification Controls & Quiet-Start Capture](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L34) | [`p8_core.py`](../study/Proxima-P8-Stage/p8_code/p8_core.py#L1) |
| [1. P8A — Independent 3D Verification, Falsification Controls & Quiet-Start Capture](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L34) | [`p8a_verify_and_controls.py`](../study/Proxima-P8-Stage/p8_code/p8a_verify_and_controls.py#L1) |
| [1.1 Independent 3D Lab vs. Carriage Frame & Separate Convergence Audit](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L38) | [`baseline.py`](../study/Proxima-P8-Stage/reference/baseline.py#L1) |
| [1.1 Independent 3D Lab vs. Carriage Frame & Separate Convergence Audit](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L38) | [`p8a_verify_and_controls.py · run_3d_baseline`](../study/Proxima-P8-Stage/p8_code/p8a_verify_and_controls.py#L44) |
| [2. P8B — Deliver, Let Go, and Take the Machinery Away](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L87) | [`p8b_deliver_and_withdraw.py`](../study/Proxima-P8-Stage/p8_code/p8b_deliver_and_withdraw.py#L1) |
| [2.1 Finite Withdrawal Physics: Impulse Law & Parking Distance](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L91) | [`p8b_deliver_and_withdraw.py · run_withdrawal_impulse_study`](../study/Proxima-P8-Stage/p8_code/p8b_deliver_and_withdraw.py#L148) |
| [2.2 Why Single-Stage Open-Loop Releases Miss — and How the Two-Pulse Separatrix Brake Passes PPPP](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L110) | [`p8b_deliver_and_withdraw.py · optimize_open_loop_two_pulse_brake`](../study/Proxima-P8-Stage/p8_code/p8b_deliver_and_withdraw.py#L450) |
| [2.3 Independently Evolved Receiver & Reference Mass Audit (P8B.3)](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L132) | [`p8b_deliver_and_withdraw.py · audit_receiver_and_references`](../study/Proxima-P8-Stage/p8_code/p8b_deliver_and_withdraw.py#L613) |
| [3. P8C — Can Quietness Coexist with Capture?](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L151) | [`p8c_quietness_vs_capture.py`](../study/Proxima-P8-Stage/p8_code/p8c_quietness_vs_capture.py#L1) |
| [Key Physical Discoveries in P8C](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L172) | [`p8c_quietness_vs_capture.py · run_closed_loop_octahedral`](../study/Proxima-P8-Stage/p8_code/p8c_quietness_vs_capture.py#L290) |
| [4. P8D — Sensitivity, Held-Out Monte Carlo, Liouville Audit, Agency & Fixed Railway](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L182) | [`p8d_limits_and_robustness.py`](../study/Proxima-P8-Stage/p8_code/p8d_limits_and_robustness.py#L1) |
| [4.2 Combined Held-Out Monte Carlo (seed = 202699, N = 50 Trials per Regime)](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L203) | [`p8d_limits_and_robustness.py · run_held_out_monte_carlo`](../study/Proxima-P8-Stage/p8_code/p8d_limits_and_robustness.py#L466) |
| [4.3 Explicit Liouville Phase-Space Conservation Proof (P8D.3)](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L218) | [`p8d_limits_and_robustness.py · run_liouville_check`](../study/Proxima-P8-Stage/p8_code/p8d_limits_and_robustness.py#L584) |
| [4.4 Agency, Center-of-Mass, Reaction Forces, Self-Gravity & Moving Carriage vs. Fixed Railway (P8D.4)](../study/Proxima-P8-Stage/MONOGRAPH-VIII.md?plain=1#L231) | [`p8d_limits_and_robustness.py · run_agency_and_fixed_railway_audit`](../study/Proxima-P8-Stage/p8_code/p8d_limits_and_robustness.py#L669) |
