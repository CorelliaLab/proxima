# Proxima results and corrections

**Status at handoff — paused after P4.** Five monographs document four computational studies. There is no experimental observation, independent physics review, confirmed discovery, physical generator or validated faster-than-light device. The proposed P5 was never run.

The question changed from “Can the pilot stop?” to “Can a receiver learn a new bit sooner?” A scheduled route can avoid an onboard shutdown command. It leaves the origin of the schedule and the physical field unresolved. The clearest reason to revisit the work is the distinction between a clock comparison with the system off and the fastest causal path with the system on.

## What the literature survey covered

[Volume I](monographs/I.md) is a narrative review of 44 selected records. Eight had targeted PDF checks. Other coverage includes abstracts and indexed summaries. The catalogue is a research starting point. This handoff did not recheck the literature or establish novelty. The bibliography numbers change after Volume II.

| Thread | Working conclusion in the survey | Volume I references |
|---|---|---|
| Geometry and control | A timelike centre is easy to prescribe. A source and a way to change its trajectory are separate requirements. Zero expansion can leave shear. | 1–5, 11, 30, 33, 36 |
| Shortcut criteria and chronology | The observer, reference path, route preparation and available return trips matter. Theorems have hypotheses. | 4–7, 40 |
| Quantum negative energy and scale | Local deficits can occur in quantum models. Sampling bounds and geometry matter. A signed integral does not specify realizable matter. | 8–12 |
| Optical and dynamical hazards | Blueshift, matter capture and semiclassical growth require different calculations. Higher-dimensional escape is a significant caveat. | 13–17, 25, 34 |
| Positive energy and shells | One observer’s energy reading cannot establish positivity for every observer. Some proposals address sublight shells or photon recoil. | 18–24, 28–32, 35 |
| Changed gravity, backgrounds or boundaries | Recheck assumptions about spatial curvature, asymptotics, junctions and material support. | 26–27, 37–39, 42 |
| Laboratory work | Analogues can reproduce propagation equations. Similar density plots alone do not measure a warp geometry. | 41, 43–44 |

## P1 · The pilot and the wall

[Volume II](monographs/II.md) · [Code and tables](studies/P1/) · [Interactive lab](originals/Proxima-Lab.html)

We specified a spherical 10 m core and 4 m transition. Let s = ct and let S rise from zero to one across the wall as 10w³ − 15w⁴ + 6w⁵, with w clipped to [0,1]. The dimensionless trajectory speed β is an input. An axial light ray in bubble coordinates has slope ±1 − βS. Off-axis motion cannot exceed the corresponding forward axial bound for this monotone profile.

- The sweep contains 11 speeds and four thicknesses. With the 4 m wall, forward exit takes 14 m of ct in flat space, 15.7025 at 0.5c, 23.7854 at 0.9c and 64.7942 at 0.99c.
- At c the forward pulse approaches the outer edge asymptotically. Above c a root lies inside the wall. At 2c it is 12 m from the centre, leaving the last 2 m out of reach during steady cruise. The aft pulse exits at ct = 12.3563 m, about 41.22 ns.
- Presetting a slowdown between ct = 40 and 60 m releases the pulse at 53.52364 m, about 178.54 ns. The slowdown begins before the flash could deliver the order. A timer carried at the centre cannot by itself change that.
- The normal-frame density is negative wherever the profile has a transverse gradient at nonzero speed. Its 2c equatorial peak is −1.058 × 10⁴² J/m³. The signed slice integral is −2.080 × 10⁴⁵ J. This is neither fuel nor ADM energy. The selected slice is spatially flat.
- The radial integral I is (10/7)[(R+D/2)²+D²/44]/D. At fixed R = 10 and D = 4, I ≈ 51.56 m. The Cauchy–Schwarz lower bound is 35 m, so profile shaping within this family retains at least about 68% of the magnitude. The quintic optimum if D is free is about 19.15 m. With fixed proportions the magnitude scales linearly in radius and quadratically in β.
- The illustrative 1 ns quantum sampling comparison in Volume II uses a flat, free-field bound against a local peak. It is not a proof about admissible quantum states in this curved geometry.

Evidence is in [sweep.csv](studies/P1/sweep.csv), [signals.csv](studies/P1/signals.csv) and [the run log](verification/P1-run.py.txt). The steady barrier follows from the equation, independent of the simulation timeout. Five JavaScript checks exercised a mock display. Browser rendering was not verified.

## P2 · A late choice between two messages

[Volume III](monographs/III.md) · [Code and tables](studies/P2/)

The instrument selects P2 in ASCII or its inverse after preparation. The 16 symbols encode **one new binary choice**. This distinction prevents a scheduled peak from counting as information.

| Calculation over 160 m | Observed or derived result | What was assumed |
|---|---|---|
| Weak plane gravitational wave | All slots decode in ideal conditions. Front at ct = 160 m and local silence after 176 m. | A linear vacuum mode, prescribed boundary and ideal short-arm detector |
| Translated waveform at 2c | Opens at 80 m. The residual is 0.75 times the waveform’s second derivative. Finest fit 0.749882. | Changing the entire forcing with the message supplies the choice downrange. A locked recording carries no fresh choice early. |
| Passive loss | No early arrival. Half-distances 10 and 20 m erase every slot at a 1% threshold. At 40, 80 and 160 m all pass. | Phenomenological attenuation with no noise. Minimum half-distance about 24.08 m. |
| Stored bit in scheduled P1 geometry | After 20 m ramps on each side of cruise duration T, contact occurs at ct = 160 − T. T = 40 gives 400.28 ns. | Geometry supplied for free. Memory waits until release and sends light. |
| Preloaded four-metre ray train | At T = 40 the front arrives at ct = 100.242 m. Width extrapolates to 1.725 × 10⁻²² m of ct, about 5.76 × 10⁻³¹ s. | The initial train already occupies space. No actual waveform or detector response was recovered. |

The wave calculation used three grids. The speed residual used five speeds and five resolutions. The ray calculation used ten schedules and a log-Jacobian to avoid catastrophic loss of precision in arrival differences. Even T = 0 includes the ramps. The compression severely challenges the physical interpretation of test rays. See [receiver](studies/P2/receiver.csv), [forcing](studies/P2/forcing.csv), [fading](studies/P2/fading.csv) and [shortcut](studies/P2/shortcut.csv).

## P3 · One positive radiation ring

[Volume IV](monographs/IV.md) · [Code and tables](studies/P3/)

The project changed spacetime families here. Ordinary positive radiation cannot supply the P1 wall. P3 assumes an incoming annular distribution of parallel null dust. It solves a transverse field equation and evolves point bodies in that field. It does not construct finite emitters or reproduce the spherical P1 metric.

Use u = ct − z. For the reference initially resting probes u equals c times elapsed proper time. A transverse slope dx/du of two does not imply a locally measured speed of 2c. The symmetric ring supplies no lateral push inside. Once it overtakes the capsule, the latter ends at x ≈ 24.81 m. A dipole chosen from the desired acceleration brings the nominal centre to x = 120 m at rest transversely. There is no restoring force in the ideal flat interior.

- The receiver initially at x = 120 m exits at x ≈ 116.35 m. Compare simultaneous events after both have exited. Separation is 125.435 m and increasing, with relative speed ≈ 0.97174c. The near coincidence on the exit sheet was misleading.
- A release flash reaches that receiver at 1.537 µs, versus 0.400 µs with the apparatus off. Across eight symmetric floor settings, the best uniform time stretch gave about 1.138 µs. The analytic lower bound excludes improvement over direct light for these rescaled profiles.
- A 1% dipole reduction gives 1.2 m transverse error. A 5% reduction gives 6 m. At 10% the body enters the wall.
- Positive radiation with local shutdown is mathematically possible in this family. The baseline incoming source integral E* is 3.09 × 10⁴⁵ J with a lower limit of 2.88 × 10⁴⁵ J for the chosen trajectory and angular prescription. Its physical interpretation differs from P1’s signed integral.

See [tracking](studies/P3/track.csv), [gain](studies/P3/gain.csv), [floor](studies/P3/floor.csv), [readout](studies/P3/readout.csv) and [timing](studies/P3/timing.csv). Do not use this 120 m baseline for comparisons with P4.

## P4 · Two rings and the clock comparison

[Volume V](monographs/V.md) · [Code and tables](studies/P4/)

The receiver was moved to 160 m so that the two rings stay disjoint. The capsule travels 120 m and sends data over the remaining 40 m. This is not docking. The code solves both annular profiles jointly, up to eight angular harmonics. It enforces the specified acceleration and suppresses higher local derivatives in both cores. The source intensity is nonnegative by a sufficient coefficient bound at the solved layers.

| Same 160 m starting range | Receiver clock, ns | Evidence |
|---|---:|---|
| Direct light with apparatus off | 533.70 | 160 m divided by c |
| P3 single ring rerun here | 2,018.15 | P4 audit, moving target |
| Pair A, equal mean weights | 1,066.74 | Longitudinal offset 116.56 m |
| Pair B, equal centre potentials | 1,032.88 | Longitudinal offset 111.34 m |
| Pair C, matched longitudinal motion | 400.28 | Zero offset by design |
| Light in the operating field with ideal relay | 322.12 | Analytic path with extra infrastructure |

**The 25% advance needs context.** In pair C the programmed difference between receiver and capsule potentials equals the squared prescribed transverse slope. It cancels relative longitudinal drift by construction. With the pulse ending at u = 80 m, a 40 m flat leg gives 120 m of receiver clock distance. P2 produced the same duration with a different imposed geometry. Agreement of the numbers is not independent confirmation. The relay comparison assumes ideal redirection at the exit of the null trajectory. It gives one possible path rather than a proven fastest path. Its timing is calculated analytically, not by evolving an emitter or relay.

**Local versus global.** At 5 m radius, the finer sweep gives a peak coefficient of 0.009196 m⁻² for the moving-ring contribution and 1.659 × 10⁻⁸ m⁻² for the compensated profile, a ratio of 554,311. The comparison holds the moving ring’s programmed weights fixed and compares two sampled maxima. It does not compare to the original P3 design. The 161-layer sweep gives 554,125. Both use 96 angles. The remaining local scale multiplied by c² is roughly 1.49 × 10⁹ s⁻². Survival is untested.

| Radius around receiver | Compensated peak, m⁻² | Ratio of sampled peaks |
|---:|---:|---:|
| 1 m | 1.77 × 10⁻¹³ | 4.41 × 10¹⁰ |
| 2 m | 2.36 × 10⁻¹¹ | 3.44 × 10⁸ |
| 5 m | 1.66 × 10⁻⁸ | 5.54 × 10⁵ |
| 8 m | 5.21 × 10⁻⁷ | 2.01 × 10⁴ |

The flux integral of the transverse gradient on an enclosing circle is −4π times the positive total weight. Consequently the field cannot be affine throughout the exterior. This obstruction to perfect exterior tidal cancellation belongs to the chosen parallel-beam family. At x = 200 m and u = 70 m the example retains about 0.015 m⁻².

Pair C has E* ≈ 1.7393 × 10⁴⁶ J, about 5.6 times P3’s reference. A 0.1% receiver-ring gain deficit yields roughly 6.5 cm transverse receiver error, 8.9 cm capsule error and 0.54 m relative longitudinal error. See [source programme](studies/P4/program.csv), [angular orders](studies/P4/order.csv), [gain and offsets](studies/P4/sensitivity.csv), [timing output](verification/P4-test.py.txt) and [fine audit](verification/P4-audit.py.txt).

## What the evidence supports

We computed consequences of selected idealized fields and repeated the same code. We did not independently derive or validate every model, account for a finite apparatus, measure a gravitational effect, show material survival or establish a publishable discovery. The electromagnetic hardware, initial data, recoil, absorption, backreaction, energy accounting and causal preparation are unresolved. No experiment is authorized or proposed in this archive.

The earlier forecast assigned percentages without an empirical basis. Those percentages are withdrawn. The feasibility essay also corrects the approximate Jupiter-mass conversion. Both are editorial corrections to the discussion. All original deliverables are preserved unchanged.
