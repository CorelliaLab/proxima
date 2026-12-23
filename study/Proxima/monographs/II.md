# Volume II · The unreachable bow

## The abort command

### A flight review for Proxima P1

Imagine that the pilot sees a reason to stop and presses a switch. A flash races toward the front of the craft. In the cabin it passes the ten-metre mark exactly on time. It enters a wall four metres thick, travels another two metres in the limit of a very long wait, and never reaches the outer face. In the same calculation a flash sent aft escapes in about 41 nanoseconds.

The switch has failed a test that a conventional spacecraft designer might never think to specify. This monograph asks why. It also examines an even earlier problem. What could be installed at that front face to produce the spacetime the pilot is meant to control?

P1 is a proposed mathematical test system based on Alcubierre [1]. I chose a finite wall with a twice continuously differentiable profile so that the cabin and exterior are exactly flat and every energy integral has a simple independent check. I chose twice light speed as a stress test because its limiting surface falls exactly halfway through that wall. No target star distance or astronomical ephemeris enters the results.

The decision is to reject P1 as a buildable vehicle. One rejection follows from the causal structure of a sustained cruise. A separate rejection follows from the required source under ordinary classical matter assumptions. Either survives removal of the other. Quantum stability, impact hazards and the price of a launch system add unresolved questions. None is needed to reach the decision.

### Reading the evidence

The figures and tables here are generated from the accompanying model. Numbers in brackets refer to the shared research catalogue. The closing selected references identify the most relevant sources independently of Volume I.

## The system boundary

### What is installed in the model

P1 consists of an ideal test passenger at the centre, an empty comoving ball of radius R = 10 m, a spherical transition layer of thickness D = 4 m and a flat exterior. A transmitter emits simultaneous axial flashes in opposite directions at s = ct = 0. A hypothetical receiver occupies the leading outer boundary in bubble coordinates. We record crossing events. No assumption that a physical receiver can ride that boundary is required for the calculation.

Write ξ = x − X(s), r² = ξ² + y² + z² and β = dX/ds. Define u by clipping (r − R)/D to the interval [0,1]. Let S rise smoothly from zero to one. The shift profile f is its complement.

`S(u) = 10u³ − 15u⁴ + 6u⁵      •      f = 1 − S`

`dL² = −ds² + (dξ + β S ds)² + dy² + dz²`

In the cabin S vanishes, so an observer at fixed ξ, y and z follows an inertial path there. In the exterior S equals one. Substituting dx = dξ + β ds recovers the flat exterior metric. In particular a fixed point on the outer face at β = 2 has dL² = 3 ds². That path is spacelike. A row of ordinary material receivers cannot simply ride the prescribed pattern.

### Two control modes

In steady cruise β is constant. In the shutdown trial it is 2 until s = 40 m, then 2[1 − S((s − 40)/20)] until s = 60 m, then zero, using the same clipping. The schedule acts globally by definition. The simulation grants that intervention for free to test its consequences.

## The bill from Einstein’s equation

### Derivation on the laboratory slice

Adopt general relativity with zero cosmological constant. The shift in the original x coordinate is −βf in the x direction. The spatial metric is Euclidean and the lapse unity. Up to an overall sign convention, the extrinsic curvature has Kxx = −β f,x, Kxy = −β f,y / 2 and Kxz = −β f,z / 2, together with the symmetric entries. Everything else vanishes. Commas denote spatial derivatives at fixed s.

In the scalar constraint the axial square cancels between the squared trace and the sum of squared entries. Both off-diagonal pairs remain. Let θ be the polar angle from the flight axis. The slice-normal observer therefore measures the energy per proper volume

`ρ = −[c⁴ β² / (32πG)] sin²θ (df/dr)²`

Any nonzero speed and any open region of nonzero transverse gradient give a direct counterexample to the weak energy condition. The sign already decides the ordinary-source question. Computing the complete pressure tensor would be needed to characterize the source, but cannot reverse this counterexample [1,11,20].

Integrating sin²θ over solid angle gives 8π/3. The Euclidean volume element supplies the factor r². The result is a signed integral over the entire slice.

`E = −[c⁴ β² / (12G)] I       •       I = ∫ r² (df/dr)² dr`

The integral I has units of length. Multiplying by c⁴/G, a force, yields joules. Since only spatial derivatives entered this constraint, changing β in time changes this density through β². Other components of the tensor can depend on its time derivative. The braking calculation leaves them unaudited.

## Where the source must be

![Negative energy magnitude](../studies/P1/density.png)

A meridional cut through P1 at cruise. Brighter colours mean more negative normal-frame density. Rotating the two bright arcs around the horizontal flight axis produces a belt. The black line along the axis is a consequence of the angular factor. A sensor looking only along the flight path could miss the entire density problem.

The derivative dS/du = 30u²(1 − u)² reaches 1.875 at u = 1/2. At the equator and r = 12 m the required density is −1.058 × 10⁴² J/m³. The forward ray stalls at the same radius on the axis, where this density vanishes. Causal control and negative energy have different spatial signatures.

The central cavity is exactly flat. A real ship has mass, which would modify the imposed geometry. This idealization deliberately gives the passenger the simplest possible environment. Carrying cargo cannot be represented by adding its rest energy to a spreadsheet while leaving the same metric in place.

## Can a better wall save it?

### A closed form and a lower bound

The squared derivative of S integrates to 10/7 over the unit interval. Normalizing that weight gives mean 1/2 and variance 1/44. Substituting r = R + Du in the radial integral gives an exact result for our profile.

`I = (10/7) [(R + D/2)² + D²/44] / D`

At 2c this yields −2.080 × 10⁴⁵ J, equivalent in magnitude to 2.314 × 10²⁸ kg times c². This is a signed integral for specified observers. The ADM energy, a surface quantity at spatial infinity, is zero here because the slice is exactly Euclidean outside the bubble. There is no contradiction. No fuel tank, conversion efficiency or power draw has been computed.

Can a cleverer profile remove the cost? For every differentiable radial transition from one to zero between R and R+D, the magnitude of the integrated derivative is one. Apply Cauchy–Schwarz to r f′ and 1/r on that interval.

`1 ≤ I [1/R − 1/(R + D)]      ⇒      I ≥ R(R + D)/D`

The bound gives 35 m against P1’s 51.56 m. Even an ideal approach to this lower limit would leave about 68 percent of the magnitude. Exact equality requires a derivative proportional to 1/r², incompatible with smooth matching to both constant regions. The bound covers the single-direction radial shift in this metric. A change to the intrinsic spatial geometry falls outside it.

Even letting D grow without bound leaves I at least R. For the quintic family the optimum is finite. Expanding the bracket gives R²/D + R + 3D/11, minimized at D = R√(11/3), about 19.15 m.

## Can the flash take a detour?

### The fastest permissible route

Along the axis set the interval to zero and solve for the two slopes. A plus sign selects the pulse emitted toward the front.

`dξ/ds = ±1 − β S`

At β below one the forward slope stays positive. At unity it tends to zero at the outer edge. The remaining speed there scales as the cube of the remaining distance, so reaching that edge takes infinite coordinate time. Above unity a unique root occurs inside the wall where S = 1/β. At β = 2 symmetry puts it at 12 m.

A ray cannot cross that stationary root from inside. The right side is smooth enough for uniqueness, and a trajectory at the root already solves the same equation. Near it the gap decays exponentially with inverse length β S′(1/2)/D = 0.9375 per metre. The e-folding time is 3.56 ns. The plotted trace appears to touch the line because a display cannot resolve the increasingly small gap.

Now allow a relay network moving in all three dimensions. Any future causal path satisfies

`(dξ/ds + β S)² + (dy/ds)² + (dz/ds)² ≤ 1`

Time s increases along these paths. At any positive ξ we have r ≥ ξ, so monotonicity makes S at least as large as its axial value there. Sideways motion also consumes part of the allowed unit speed. Thus the forward component cannot exceed the axial upper bound. Neither a detour nor a chain of causal relays crosses the limiting plane from behind in steady cruise.

This proof concerns new signals from inside. A device placed ahead before departure can follow an earlier schedule. That distinction is the purpose of the second trial [3,4,36].

## The shutdown experiment

![Axial light paths](../studies/P1/rays.png)

The horizontal blue band is the wall from 10 to 14 m. The vertical sand band marks the imposed braking interval. The two 2c traces coincide until braking. Time runs to the right. Multiply horizontal distances by 3.33564 to obtain nanoseconds.

The steady ray approaches 12 m. The dashed ray escapes at s = 53.52364 m, about 178.54 ns after emission. The schedule began at 133.43 ns and finishes at 200.14 ns. The ray leaves before shutdown completes, after the prescribed speed has dropped below c.

The distinction matters for causality. A temporary obstruction during cruise is not necessarily a global event horizon. In the finite run the original pulse eventually reaches the exterior. It cannot be the message that initiated the globally prescribed slowdown at the front. The code changed the metric first and observed the pulse respond.

For a useful control, compare a speed of 0.5c. The forward flash exits after about 52.38 ns. A flat-space flash takes 46.70 ns. Ordinary communication is restored, while the source retains its negative sign.

## A survey of 44 configurations

### The approach to the threshold

The numerical sweep combines eleven speed settings with four thicknesses. These rows hold the thickness at 4 m. Both time columns give ct in metres. “Limit” is the radius approached by a forward pulse in sustained cruise. A dash means the corresponding event or limit does not exist.

| β | Front exit | Rear exit | Limit (m) | E (J) |
| --- | --- | --- | --- | --- |
| 0 | 14.000 | 14.000 | — | 0 |
| 0.10 | 14.217 | 13.815 | — | −5.20 × 10⁴² |
| 0.50 | 15.702 | 13.275 | — | −1.30 × 10⁴⁴ |
| 0.90 | 23.785 | 12.922 | — | −4.21 × 10⁴⁴ |
| 0.99 | 64.794 | 12.858 | — | −5.10 × 10⁴⁴ |
| 1.00 | — | 12.851 | 14.000 | −5.20 × 10⁴⁴ |
| 1.10 | — | 12.786 | 13.049 | −6.29 × 10⁴⁴ |
| 2.00 | — | 12.356 | 12.000 | −2.08 × 10⁴⁵ |
| 4.00 | — | 11.867 | 11.438 | −8.32 × 10⁴⁵ |

For steady sublight motion the front crossing time is R plus the integral of D/(1 − βS) over the unit interval. At the rear use a plus sign in the denominator. Near the front edge put z = 1 − u. The denominator behaves as (1 − β) + 10βz³. Rescaling z by (1 − β) to the one-third power shows the leading delay grows as (1 − β) to the minus two-thirds power. The exponent depends on how the profile joins the exterior.

The energy curve has no comparable discontinuity. Doubling speed quadruples its magnitude throughout the sweep. The control problem appears at a sharply defined threshold even though the source was already unacceptable at the lowest nonzero speed.

## Could quantum fields do it?

### A deliberately optimistic comparison

Suppose the source were a free massless scalar field in flat space. A familiar Lorentzian sampling bound for an inertial observer in four dimensions has magnitude 3ℏ/(32π²c³τ⁴) [8]. For τ = 1 ns the scale is about 3.7 × 10⁻²⁶ J/m³. The peak wall magnitude exceeds that illustrative scale by roughly 67 orders of magnitude.

That ratio is a diagnostic, not a formal exclusion. The peak is a local number. The inequality constrains a weighted history. The geometry is curved, the field content is unspecified and the clock sampling a wall has to follow an actual timelike trajectory. Applying a flat inequality without checking those conditions would give an impressive number with no theorem behind it.

A serious test would construct the trajectory and its orthonormal frame, evaluate local curvature radii and derivatives, specify a quantum state and sampling function, and compare the weighted density with a bound valid for that field and geometry [8,12]. It would then have to recover the momentum flux and pressure as well. The semiclassical Einstein equation relates curvature to the whole renormalized expectation value.

A Casimir analogy [43] cannot fill those blanks. Boundaries change which state and which energy comparison are relevant. The material supporting them contributes stress and inertia. Even a precisely patterned static deficit would still have to execute the moving three-dimensional distribution and exchange momentum consistently. No quantum source meeting those requirements has been supplied here.

## Why a perfect timetable still fails

### A controller needs a plant

P1 allows the schedule to set β everywhere simultaneously in the selected coordinates. A practical controller needs a physical system whose local states respond to signals. In the exterior a fixed marker of this pattern would need to move along a spacelike path. A sequence of independently timed devices could imitate a moving pattern, as a row of lights can. Such a proposal must account for deployment, the support of each device and how a revised command reaches it.

Einstein’s equation automatically gives a covariantly conserved inferred tensor through the contracted Bianchi identity. This is weaker than finding a material with causal equations of motion, stable perturbations and a realizable initial state. Inferring the tensor after choosing a schedule builds in whatever stresses that schedule needs. A conservation check alone cannot identify the material.

### A failure tree

Remove the control objection by granting external infrastructure. The local negative density and lack of a source remain. Grant exotic matter instead. The forward control barrier persists during indefinite superluminal cruise. Slow to 0.02c and the barrier disappears, but the same geometry still calls for −2.08 × 10⁴¹ J on the slice. Give up flat spatial slices and adopt a massive shell [22,23]. That is a new model, with a new constraint equation and a new propulsion problem.

One can keep the cabin idea. A radiation-driven shell with a protected interior [32] has an explicit momentum channel. It should be evaluated against carrying the same payload on a conventional photon rocket. Measure mass loss for a fixed rapidity change, tidal acceleration, stability and heat load. Success on those terms would answer a valuable sublight question while leaving the shortcut problem open.

## What the computer established

### Verification and limits

The Python calculation integrates the radial cost by adaptive quadrature and checks it against the polynomial identity. It solves the axial ray equations with adaptive Runge–Kutta integration and locates edge crossings by event detection. The maximum step was reduced from 0.10 to 0.025 m in s. Over 801 shared sample times the largest absolute position difference across six traces was below 1.4 × 10⁻⁹ m. Agreement measures numerical consistency for these equations.

The flat, half-speed and rearward crossing cases also agree with direct time quadrature to within 10⁻⁷ m in ct. The steady 2c limit is verified against the analytic root. Infinite travel time is established by the differential equation, never by failure to observe a crossing before a timeout. The interactive version uses fixed-step fourth-order Runge–Kutta and interpolation. Five JavaScript cases were checked against the expected displayed results.

No Einstein–matter initial data were evolved. The calculation excludes payload gravity, quantum backreaction, off-axis ray tracing, radiation spectra, particle capture and actuator dynamics. The off-axis argument bounds reachability only. Reports of growing horizon stress [15] and possible transverse dilution [17] therefore remain independent issues. A collapse calculation such as [25] requires a dynamical prescription absent here.

### Reproduction

Run python run.py from the extracted study directory with NumPy, SciPy and Matplotlib installed. The program rewrites sweep.csv, signals.csv and the two plots. In the sweep, nan indicates an absent steady limit or crossing. In the signal file the first column is ct and all other columns are signed metres relative to the centre. The last column is the rear pulse. The browser lab runs offline and independently of Python.

## Decision record

### What would change the answer?

Reject P1 as a self-contained faster-than-light vehicle. Its ideal passenger is timelike, its centre is locally inertial and its imposed trajectory advances as requested. Those are genuine mathematical successes. Its scalar constraint requires negative energy in an open region for any nonzero cruise speed. Its forward light cones prohibit a newly issued cabin command from reaching the outer bow during sustained superluminal travel. Both results follow directly from the chosen metric.

A credible successor would have to pass four tests. First, specify material degrees of freedom, equations of motion and initial data. Recover the full source and its dynamics, with justified quantum bounds where applicable. Second, demonstrate a timing advantage between identified clocks against an agreed background, including construction of the route. Third, inject an unpredictable command after departure and trace its causal influence to the components needed for a safe abort. Fourth, perturb the solution and evolve it through shutdown with a converged energy and momentum account.

A source that passes the first test would be worth studying even without a shortcut. A protected cavity that accelerates through radiation recoil could be scientifically useful even if its mass makes it impractical. These are separable achievements. They should receive separate names, separate controls and separate claims.

The decisive observation in this exercise is the order of events. A flash gets out when the wall slows. The flash did not slow the wall. The most powerful component in the simulation was the line of code allowed to change spacetime everywhere at once. A real vehicle would have to replace that line with physics.

## References

[1] Miguel Alcubierre. [The warp drive: hyper-fast travel within general relativity](https://arxiv.org/abs/gr-qc/0009013)

[3] Miguel Alcubierre, Francisco S. N. Lobo. [Warp drive basics](https://arxiv.org/abs/2103.05610)

[4] S. V. Krasnikov. [Hyperfast Interstellar Travel in General Relativity](https://arxiv.org/abs/gr-qc/9511068)

[8] Michael J. Pfenning, L.H. Ford. [The unphysical nature of "Warp Drive"](https://arxiv.org/abs/gr-qc/9702026)

[11] Francisco S. N. Lobo, Matt Visser. [Fundamental limitations on "warp drive" spacetimes](https://arxiv.org/abs/gr-qc/0406083)

[12] Eleni-Alexandra Kontou, Ken D. Olum. [Quantum inequality in spacetimes with small curvature](https://arxiv.org/abs/1410.0665)

[15] Stefano Finazzi, Stefano Liberati, Carlos Barceló. [Semiclassical instability of dynamical warp drives](https://arxiv.org/abs/0904.0141)

[17] Carlos Barceló, Valentin Boyanov, Luis J. Garay, Eduardo Martín-Martínez, Jose M. Sánchez Velázquez. [Warp Drive Aerodynamics](https://arxiv.org/abs/2207.06458)

[20] Jessica Santiago, Sebastian Schuster, Matt Visser. [Generic warp drives violate the null energy condition](https://arxiv.org/abs/2105.03079)

[22] Alexey Bobrick, Gianni Martire. [Introducing Physical Warp Drives](https://arxiv.org/abs/2102.06824)

[23] Jared Fuchs, Christopher Helmerich, Alexey Bobrick, Luke Sellers, Brandon Melcher, Gianni Martire. [Constant Velocity Physical Warp Drive Solution](https://arxiv.org/abs/2405.02709)

[25] Katy Clough, Tim Dietrich, Sebastian Khan. [What no one has seen before: gravitational waveforms from warp drive collapse](https://arxiv.org/abs/2406.02466)

[32] An T. Le. [Steering a warp drive without exotic matter](https://arxiv.org/abs/2606.22531)

[36] F. Loup, R. Held, D. Waite, E. Halerewicz Jr., M. Stabno, M. Kuntzman, R. Sims. [A causally connected superluminal Warp Drive spacetime](https://arxiv.org/abs/gr-qc/0202021)

[43] H. White et al.. [Worldline numerics applied to custom Casimir geometry generates unanticipated intersection with Alcubierre warp metric](https://doi.org/10.1140/epjc/s10052-021-09484-z)
