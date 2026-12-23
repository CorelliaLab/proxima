# Volume V · A quiet receiver

## A quiet receiver

### Can a second field protect the destination?

P3 exposed a flaw in the bubble conveyor. The same radiation pulse that moved the capsule also swept the receiver away. This study keeps the passive capsule and asks what happens if a second, independently shaped ring of radiation surrounds the destination.

There are two answers. In the ideal model the second ring can hold a freely falling receiver on its intended track and greatly reduce differential acceleration across a small region. Outside those protected regions the field remains strong. In fact, for this family of positive sources we can prove that complete exterior cancellation is impossible.

The numerical result is striking enough to warrant caution. On a five-metre test circle the peak tidal coefficient falls by a factor of roughly 554,000 compared with the incoming contribution from the moving ring alone. Even that residual can produce a large instantaneous tidal rate. The quietest place is a mathematical point at the centre. Nothing here establishes that a finite hard drive or receiving station survives.

### The clock test

With a further constraint on the source, release followed by radio reaches the receiver in 400.28 ns on its own clock. Light takes 533.70 ns across the same initial distance with the apparatus off. This conditional advance depends on granting an already prepared, spatially extended radiation pulse. A light signal using that very same field and an ideal relay can get there sooner still. The result cannot establish a working faster-than-light machine.

## The course and the controls

### One change to the test range

The capsule still travels 120 m along x. I placed the receiver at x = 160 m, the range used in P2, leaving a final 40 m radio leg. The P3 receiver was at 120 m. A second ring there would overlap the moving ring at the end and invalidate this separated-ring calculation. The remaining clearance between outer surfaces is 12 m. This is a data delivery test. It does not demonstrate physical docking.

To compare like with like I reran P3 with its single ring and the receiver at 160 m. By the time the pulse has passed, that receiver has a large residual velocity and an adverse displacement along the beam. A radio flash emitted on release arrives at a receiver clock reading of 2.018 microseconds.

### How the clocks work

Use u = ct − z and v = ct + z, expressed in metres. Radiation travels along positive z. Before the pulse the two bodies are at rest at z = 0 with synchronized clocks. For these freely falling test bodies in the chosen geometry, u equals c times elapsed proper time. Compare different runs at the event where a new bit reaches the receiving worldline. No coordinate speed is used as a performance measure.

The source schedule is fixed before selecting the bit. The capsule stores the choice from u = 0 until u = 80 m. Then it emits a flash representing that choice in the flat region after the pulse. The measured time is first contact. Detector bandwidth, decoding and preparation time have been omitted. Both bodies are transparent point probes with negligible self-gravity.

## Why a shield can only be local

### A restriction from Einstein’s equation

Use the exact family of plane-fronted waves with parallel rays [1,2]. A null dust source describes radiation moving in one direction without spreading. Set the free incoming gravitational wave to zero. In our convention the metric and its transverse equation are

`dL² = −du dv + dx² + dy² + H du²`

`∇²H = −16πG Tᵤᵤ / c⁴`

The Laplacian acts on x and y at fixed u. Integrate over a disk enclosing both rings. If K is the sum of their weights, defined as 4G/c⁴ times the integral of Tᵤᵤ over area, the outward flux of the gradient is −4πK. The angular mean radial derivative on a surrounding circle of radius r is therefore −2K/r.

Every illuminated layer has K positive. Angular redistribution cannot erase this flux. The logarithmic exterior term has a nonzero Hessian. A field with zero tidal curvature everywhere outside would be affine there, and an affine function has zero flux through a closed circle. This contradiction rules out complete exterior shielding in this source family. It does not depend on the numerical optimizer.

### Why a hollow region is different

Inside an empty disk the potential is harmonic. Sources outside can cancel each other’s spatial variations there. By adjusting angular structure one can reduce gradients and tides near a particular receiver, at the price of additional positive radiation and a stronger far-field monopole. Local cancellation and exterior confinement are distinct design goals. Neither this argument nor the experiment rules on arbitrary geometries of general relativity [4,5].

## Programming two rings

### How positive intensity makes opposite corrections

Each annulus has inner radius 10 m and outer radius 14 m. The first is centred at X(u). The other is centred at 160 m. Within each annulus the source is proportional to an angular weight divided by radius, giving equal weight per radial interval. In local polar coordinates,

`Tᵤᵤ = [c⁴/(4G)] W(θ)/(2π × 4 m × r)`

`W(θ) = K + J₁ cos θ + … + J₈ cos(8θ)`

The coefficients may have either sign. A sufficient condition for nonnegative radiation at every angle is K at least the sum of the absolute J values. Both rings satisfy this condition at every programmed sample. The signed harmonics shift intensity from one side to another.

The capsule target has slope X′ rising smoothly from zero to two over 20 m of u. It holds that slope for 40 m, then returns to zero over 20 m. The ramp is S(w) = 10w³ − 15w⁴ + 6w⁵ for fractional progress w. A slope of two with respect to u does not specify a local speed of 2c.

At each step the two source profiles are solved together. The desired gradient at the capsule is twice X″. At the receiver the gradient vanishes. In each hollow region the quadratic through eighth-order harmonics of H vanish at the expansion centre. This suppresses tides in both cores. The second ring also acts back on the capsule, so designing it independently would generally spoil the original trajectory.

## Where the curvature went

![Tidal field](../studies/P4/map.png)

Cross-section at u = 70 m during braking. The left hollow region travels with the capsule. The right one surrounds the destination. Pale bands mark the sources, where the vacuum plotting formula is deliberately omitted. The logarithmic colour scale spans twelve powers of ten. Darker regions have less differential acceleration.

The plotted quantity is the magnitude of the largest eigenvalue of half the transverse Hessian of H in vacuum. It measures how the transverse acceleration changes between neighbouring test particles per unit separation, using u as the path parameter. An arbitrary additive function of u cannot affect it.

At x = 200 m on the horizontal axis the coefficient is approximately 0.015 per square metre in this snapshot. The pronounced dark cores are local minima surrounded by an intense exterior. Calling the whole device shielded would miss the main physical consequence of adding the second ring.

## How large is the quiet region?

![Harmonic order sweep](../studies/P4/order.png)

Each point is a separately solved profile. Orange is the moving ring’s contribution evaluated before adding the receiver ring’s field, with the moving ring’s weights held fixed for that comparison. Green includes both. The sweep samples 161 pulse layers and 96 angles on a circle of radius 5 m. Adding only a dipole controls acceleration at the centre while barely addressing the tidal field.

A finer time grid with 1,601 layers gives a peak coefficient of 0.009196 per square metre from the moving ring and 1.659 × 10⁻⁸ after compensation. Their ratio is about 554,000. This is a ratio of sampled maxima. It is not a uniform attenuation guarantee at every event or a comparison against the original P3 feed.

The compensated peak is about 1.77 × 10⁻¹³ at a radius of 1 m and 5.21 × 10⁻⁷ at 8 m, in inverse square metres. At 5 m multiplying by c² gives about 1.49 × 10⁹ per second squared. Pulse duration matters to damage. We did not model material response, heating or whether the station survives.

## The missing direction

### Two ways to keep the receiver still

Cancel the gradient at the receiver and the transverse motion stops. The remaining problem is longitudinal. On the symmetry axis a particle initially at rest obeys the following equations, with primes denoting derivatives with respect to u.

`x″ = Hₓ/2       z′ = [(x′)² + H]/2`

Let Hᴄ and Hʀ denote the values at the capsule and receiver. A common shift in H changes the longitudinal coordinate convention. Their difference has consequences for the relative displacement. If H is equal at both centres, the capsule still accumulates half the integral of its squared slope, a 111.34 m offset along z. Both objects finish transversely at rest yet the radio link is poor.

### The third constraint

Choose the relative monopole weights to enforce Hʀ − Hᴄ = (X′)². This cancels the longitudinal difference at each layer. In the gauge where the receiver potential is zero, both tracked centres then remain at z = 0. The extra condition is an explicit inverse-design target. The timing advantage comes from engineering this potential difference in the ideal model. It is not a spontaneous prediction of local tidal cancellation.

After shutdown let L be the capsule’s z coordinate minus the receiver’s. If both finish at rest, the receiver clock distance at contact is

`C = 80 + L + √(40² + L²)       in metres`

Matching makes L zero, giving C = 120 m. The calculation uses the trailing flat region and both exit times. Equating transverse coordinates alone would not suffice.

## What the receiver actually learns

### Three schedules and two controls

All clock readings below use the same 160 m initial separation. In the two-ring runs both transverse tracks are held to the same targets. The final constraint changes the longitudinal offset and the result.

| Run | Rule | Offset L | Clock ct | Time (ns) |
| --- | --- | --- | --- | --- |
| Off | Direct light | — | 160.00 | 533.70 |
| Single | P3 rerun | 260.88 m | 605.03 | 2018.15 |
| Pair A | Equal K | 116.56 m | 319.80 | 1066.74 |
| Pair B | Equal H | 111.34 m | 309.65 | 1032.88 |
| Pair C | Match z | 0.00 m | 120.00 | 400.28 |

The single-ring receiver is moving after the pulse, so its row uses a moving-target light cone. The apparent advantage of pair C relative to the off run is 133.43 ns. All scheduled inputs are assumed to exist on the incoming radiation sheets. Neither the resources nor the synchronization needed to prepare those sheets have been solved.

### A stronger comparison

Launch light from the same event with zero initial transverse slope. Its transverse equation is identical to the capsule’s. The null normalization subtracts 1/2 from z′. At u = 80 the ray therefore exits at x = 120 m and z = −40 m in the matched gauge, with ct = 40 m. An ideal relay there can redirect it to the destination over a flat distance of 56.57 m. Contact occurs at ct = 96.57 m, about 322.12 ns.

The relay is extra infrastructure. This is a possible causal path, not an optimized optical link. It shows why beating the apparatus-off time cannot establish that a capsule outruns light in its own spacetime.

## The cost of a second ring

![Ring weights](../studies/P4/power.png)

The receiver ring is an active component of the conveyor. Its largest demand occurs near braking, when the hollow regions approach one another. Small shapes on the graph matter because both fields must meet the tracking constraints simultaneously.

For comparison with P3 use the source normalization E* = [c⁴/(4G)] times the integral of the combined K over u. Pair C gives 1.74 × 10⁴⁶ joules, about 5.6 times P3’s baseline. The pair with equal monopole weights gives 1.24 × 10⁴⁶ joules. These are profile integrals in chosen null coordinates. A logarithmic exterior precludes treating them as ordinary isolated-system energies. No electrical demand or realizable generator efficiency follows.

A 0.1 percent shortfall in the receiver ring’s overall gain produces about 6.5 cm transverse receiver error at exit. The capsule ends about 8.9 cm short and acquires about 0.54 m of longitudinal displacement relative to that receiver. The simulations omit delay jitter, independent emitter errors and radiation absorption. There is no demonstrated feedback system to correct any of them.

## How to reproduce the test

### Computing the source

Use the two-dimensional kernel −2 ln(distance/12 m) per unit weight. For a circular layer of radius a the mth cosine term contributes its coefficient divided by m, times the smaller radius divided by the larger raised to power m, times cos(mθ). The monopole gives −2K times the logarithm of the larger radius divided by 12 m. Average uniformly over a from 10 to 14 m. These harmonic expansions follow from the logarithm series and Fourier orthogonality [3].

Expand both rings about both centres in units of 12 m. The 18 unknowns are two sets of nine coefficients. Sixteen constraints fix the nonconstant terms through order eight. One fixes a relative value or relative weight. The last sets the common mean weight. Increase that mean by bisection until the sufficient positivity test holds, then add a five percent margin and a small symmetric floor during flight. This is a feasible recipe, without a global optimality claim.

### Verification

Direct radial and angular quadrature independently checked potential and derivatives at representative points. The geodesic integration uses interpolated profiles, with the field evaluated analytically inside each hollow region. The 801- and 1,601-layer nominal runs both reached the transverse targets within a micrometre. The energy normalizations differed by about 1.5 parts per million. Separate trajectories initially five metres either side of the receiver remained close to those offsets at exit.

The positivity certificate applies to the solved profiles. Cubic interpolation in the diagnostic integration is solely a numerical approximation. The reported grid maxima are samples. No rigorous enclosure of numerical error or experimental verification is claimed.

## What the result permits

### Keep the local idea. Reject the global claim.

In this model a moving capsule and a receiver can each occupy a region of weak tidal variation, while the region between and beyond them has appreciable curvature. The correction can use exclusively positive incoming radiation in the ideal null-dust description. It does not produce an isolated compact warp bubble. The flux argument rules out that interpretation for this entire family.

The timing calculation is conditional on a pre-existing source extending along parallel null generators. Those generators do not start at finite emitters or terminate in absorbers in the solution. An emitter would carry energy before discharge and recoil during it. An absorber would take that energy afterward. All would contribute to the gravity seen by both clocks. Finite optical pulses also diffract. Research on finite laser sources gives useful context for those omissions [6].

### A physical generation test

The first condition for claiming a working device is a finite conserved source. Specify a source, supports and absorber on ordinary initial data. Propagate their fields causally, include the receiver’s motion, and determine whether the cancellation and clock advantage survive without prescribing the desired potential difference as an external input. At the enormous normalization used here a weak-field treatment cannot certify the full design.

The second condition is a meaningful comparison. Use the same initial clocks and message-choice event. Report both the apparatus-off light time and a light path using the operating apparatus. Include preparation, survival and repeatability. This study passes a mathematical test of local cancellation. It leaves the engineering problem of generating that environment unsolved.

## References

[1] W. B. Bonnor (1969). [The Gravitational Field of Light](https://inspirehep.net/literature/2735320)

[2] V. Faraoni and R. M. Dumse. [The gravitational interaction of light: from weak to strong fields](https://arxiv.org/abs/gr-qc/9811052)

[3] University of California, Berkeley. [The Poisson integral formula](https://math.berkeley.edu/~avizeff/complex_analysis_S26/lecture_7.html)

[4] Miguel Alcubierre. [The warp drive: hyper-fast travel within general relativity](https://arxiv.org/abs/gr-qc/0009013)

[5] Francisco S. N. Lobo, Matt Visser. [Fundamental limitations on "warp drive" spacetimes](https://arxiv.org/abs/gr-qc/0406083)

[6] Dennis Rätzel, Martin Wilkens and Ralf Menzel. [Gravitational properties of light — The gravitational field of a laser pulse](https://arxiv.org/abs/1511.01023)
