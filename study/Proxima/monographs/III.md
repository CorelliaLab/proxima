# Volume III · The last bit to arrive

## The last bit

### A courier has one job

Two distant stations agree on every detail of a transmission except what it will say. The receiving station knows when to listen, the shape of each pulse and the two possible messages. At the last moment the sender chooses one of them. How soon could a listener at the other end tell which choice was made?

The question grew out of a proposed autonomous carrier pigeon. Removing the human occupant eliminates a long list of engineering demands. Removing the craft as well leaves only a field, a receiver and the requirement that a fresh choice reach it. A finite signal may simply pass the detector and leave silence behind. Why would it ever need a command to stop?

It need not. In these calculations a finite train of weak gravitational pulses carries the message and ends locally without a shutdown command. A second model allows the carrier to fade as it travels. Both transmit at light speed. The difficulty appears when we demand twice that speed. Then the source required by our proposed wave already has to know the chosen message in places the sender cannot yet reach.

One surprising exception deserves attention. If we grant a separately prepared, finite-lived warp geometry, a passenger carrying memory can bring a new bit through it. That experiment works on paper. Its field schedule can be identical for both possible messages. Where the shortcut comes from is a separate and much harder question.

This volume tests those distinctions in three models. Only the last one assumes a warp bubble. None supplies a buildable faster-than-light transmitter.

## The experiment

### Make two histories

The test range is 160 metres. Set s = ct, so a vacuum flash crosses the flat course at s = 160 m, about 533.70 ns. The two ends are at rest in the initial flat coordinates. Times are measured from a common initial slice. This small range lets us compare waveforms and trajectories directly. It is a numerical benchmark, not a proposed detector facility.

The sender at x = 0 selects either the two ASCII characters P2 or their bitwise complement. The selection is the new information. Although the waveform has sixteen symbols, a choice between two known alternatives conveys only one independent bit. That is sufficient to test a claim of faster communication. The simulation evaluates both histories deterministically.

`P2       01010000   00110010`

`Inverse  10101111   11001101`

Each symbol lasts one metre of ct, about 3.336 ns. Within slot n, let u be the fraction elapsed. Transmit the sign of the bit, positive for one and negative for zero, times sin⁴(πu). Join the slots to zero outside the train. The amplitude and its first two derivatives vanish at each join. An ideal reader samples the sign at slot centre.

### What counts as success

Hold the apparatus, clocks and any advance instructions fixed. Look for the earliest difference between the two receiver histories. An early peak common to both histories cannot tell the listener which message was selected. This approach is related to the distinction between group speed and signal speed in fast-light experiments [3]. We test ideal distinguishability first, then add a simple amplitude threshold. Neither test is a realistic noise budget.

## Let the field carry the message

### A gravitational signal without a vehicle

Use a weak plane gravitational wave moving along x. In transverse traceless coordinates let the fractional metric perturbations in the y and z directions be h and −h. Two transverse arms respond oppositely. An ideal short-arm differential measurement can recover the sign of the plus polarization given a shared orientation and timing reference [1]. The plotted amplitude is divided by a small constant strain. A plotted value of one never means order-unity distortion.

In the vacuum region the linearized field equation for this mode on a Minkowski background reduces to

`∂²h/∂s² − ∂²h/∂x² = 0`

The outgoing solution is the boundary history F evaluated at s − x. Each point sees sixteen slots and then zero. The signal still exists farther away. Local silence and global extinction are physically different. The calculation ignores nonlinear memory, transverse spreading, generation efficiency, diffraction, sources at the transmitter and detector response. A plane extending indefinitely sideways is an idealization. The decision is applied at an ideal boundary, with propagation tested along its normal.

This is a useful counterexample to the idea that all information-carrying curvature needs a switch at its leading edge. The sender finishes writing the packet. Its trailing edge propagates according to the same local equation as its leading edge. No later part has to overtake an earlier one.

The observed gravitational-wave and gamma-ray signals from GW170817 are consistent with very similar propagation speeds given source timing assumptions [2]. That observation gives context for the free-wave calculation. It does not constrain every spacetime one might invent or establish a practical gravitational-wave modem.

## The early arrival

![Receiver traces](../studies/P2/signal.png)

The upper trace is what we asked for. The lower trace is what the vacuum equation evolved. The dotted line marks the arrival of a reference light front. Both traces carry the same normalized 16-symbol word. The horizontal axis gives time multiplied by c.

For an imposed speed of 2c the first slot opens at 80 m and the last closes at 96 m. For the free field the corresponding times are 160 and 176 m. The ordinary wave decodes without symbol errors at the slot centres. It returns to baseline at about 587.07 ns, with no intervention by the receiver.

A pulse is exactly zero at the opening of its slot. The first distinguishable time in the continuum is therefore an infimum. On grids with 8, 16 and 32 samples per metre, the first observed differences occur at 160.125, 160.0625 and 160.03125 m. The sequence converges toward the light front.

The upper trace looks just as convincing. One has to inspect the equation away from the receiver to see what produced it.

## Where the message was hiding

### Invert the wave equation

Write a candidate travelling pattern h = F(s − x/b), where b is the requested speed divided by c. Apply the same differential operator that vanished for the free wave. Primes denote derivatives with respect to the argument of F.

`hₛₛ − hₓₓ = (1 − 1/b²) F″`

For b = 2 the residual is three quarters of F″. This is a coefficient multiplying a signed curvature of the waveform. It is neither an energy fraction nor a probability of failure. In linearized gravity a nonzero residual requires a source term in the corresponding tensor equation [1]. This calculation alone does not establish a physically admissible, conserved stress tensor for that source.

Consider a point 100 m downrange at s = 50.5 m. The prescribed pulse is at the centre of its first slot. Switching the data flips the sign of its second derivative, and therefore the sign of the required local forcing. A light signal launched when the sender chose the bit has reached only 50.5 m. The proposed source has already acted on the choice another 49.5 m ahead.

### Two ways to program the array

Allow the complete distributed forcing to change between messages. The early trace then carries the data because we supplied the answer downrange. Freeze the prearranged pattern for both histories. It still arrives early, but the two early traces coincide. The accompanying data file includes both controls. The frozen trace is copied deliberately, representing the same prerecorded output under either choice.

With fixed external forcing the difference of two solutions obeys the homogeneous wave equation in the interior. A later boundary change must still propagate from the sender. That argument is stronger than inspecting one early waveform.

## Can a signal expire on its own?

### A passive loss model

To grant the expiration idea a fair test, add a loss law to an outgoing amplitude A. Choose a distance H over which the amplitude halves. No remote device receives a stop command.

`∂A/∂s + ∂A/∂x = −(ln 2/H) A`

The characteristic travels at c. Its amplitude at x is the launch amplitude times 2 raised to the power −x/H. The simulation propagates one grid cell at a time and applies the corresponding loss at each step. This is a phenomenological transport model. Vacuum Einstein gravity supplies no such absorber here.

| H (m) | Peak | Slots read | End (ct) | Early bit |
| --- | --- | --- | --- | --- |
| 10 | 0.0000153 | 0 / 16 | 176 m | No |
| 20 | 0.003906 | 0 / 16 | 176 m | No |
| 40 | 0.06250 | 16 / 16 | 176 m | No |
| 80 | 0.25000 | 16 / 16 | 176 m | No |
| 160 | 0.50000 | 16 / 16 | 176 m | No |

The threshold is one percent of the launch peak. Below threshold the decoder declares an erasure. With no noise and identical slot envelopes all slots pass or fail together. In this toy receiver the minimum H for delivery is 160/log₂(100), about 24.08 m. An exponential tail never reaches mathematical zero through loss alone. The exact end comes from the finite duration of the input.

Changing the right-hand side changes how long a packet is detectable. The derivatives on the left determine where new information can go. Replacing their transport speed with 2c would assume the very mechanism under investigation.

## Give the courier a road

### A different experiment with a real distinction

Suppose we can somehow supply a warp geometry before the message is chosen. Can fresh data travel through it even if the drive schedule cannot be changed? Here we explicitly grant geometry as an external input, identical in both histories. This is a stronger assumption than preloading a row of ordinary transmitters in flat space.

Use the P1 metric [4,5]. Let X be the bubble centre, ξ = x − X and r the distance from that centre. Define S(u) = 10u³ − 15u⁴ + 6u⁵ after clipping u to [0,1]. Set W = S((r − 10)/4). All lengths are metres. The cabin radius is 10 m and the wall extends to 14 m.

`dL² = −ds² + (dξ + βW ds)² + dy² + dz²`

Both experiments start flat. Prescribe β = dX/ds to rise from zero to two over 20 m of ct, remain at two for T metres, then fall smoothly to zero over 20 m. Both ramps use S. The stopping time is 40 + T and the centre stops at 40 + 2T. The receiver at x = 160 stays outside the wall for every run. Its clock agrees with the original coordinate time.

Store one newly selected bit at the centre just as the schedule begins. Once the geometry is flat again, send the bit forward by ordinary light. The receiver sees it at

`s = (40 + T) + [160 − (40 + 2T)] = 160 − T`

At T = 40 the bit arrives at 120 m, or 400.28 ns, a full 133.43 ns ahead of the flat reference. No message-dependent shutdown was required. We assumed ideal memory and instantaneous readout. The geometry did the extraordinary work.

## Try light instead of memory

### An unprotected optical packet

Could the prepared road carry the information as light alone? At s = 0 place a four-metre train of forward rays between ξ = −4 and 0. This is a separate geometric-optics probe, already loaded across the initial slice. Its front starts at the sender. The full train is not a single new decision made there at that instant. We calculate arrival times and separations without claiming to have decoded a wave.

The axial null condition gives dξ/ds = 1 − βW. Inside the cabin the rays advance normally. In the wall during 2c cruise the forward slope vanishes at ξ = 12 m. Rays approaching from behind bunch up there. The prescribed slowdown releases them into flat space [5,6].

Record the final offset ξ at shutdown. The detector arrival coordinate is 160 − T − ξ. Even for the largest T the rays are still short of the detector at shutdown. For T = 40 the front reaches the detector at s = 100.242 m, about 334.37 ns. This is earlier than the memory courier, which waits for shutdown before sending.

### How to resolve a very thin packet

Two nearby trajectories become indistinguishable in ordinary floating-point coordinates. Instead of subtracting two almost equal arrival times, follow J, the derivative of current offset with respect to starting offset. The variation equation along each ray is

`d ln J / ds = −β ∂W/∂ξ       with J initially 1`

Integrating J over the four metres of initial labels yields the received duration in ct. Working with its logarithm keeps the compression measurable long after a direct subtraction rounds to zero. The resulting numbers test the ray model, not the survival of an actual electromagnetic pulse.

## The cost of riding the front

![Ray compression](../studies/P2/squeeze.png)

A value of six means that a four-metre packet has shrunk in arrival duration by a factor of one million. Zero cruise still includes two twenty-metre ramps and reaches 2c momentarily. It is not the flat control.

Near the limiting surface the compression rate is 2 × 1.875/4 = 0.9375 per metre of ct. Each extra 2.46 m of cruise adds approximately a factor of ten. At T = 40 the extrapolated width is 1.73 × 10⁻²² m of ct, about 5.76 × 10⁻³¹ seconds. The calculation describes around 22 orders of magnitude of compression.

Those digits are not a prediction of a measurable pulse. The calculation carries no energy or detector model. Extreme frequency shifts would force us to examine backreaction, finite bandwidth and the validity of treating rays as harmless probes. A duration this small is a warning that we have outrun the assumptions of the model.

A memory travelling at the centre avoids this specific effect. It can emit a fresh, comfortably spaced waveform after release. If a prearranged shortcut were available, an inert data carrier would have a clear operational advantage over a pulse riding the front.

## Which obstacle remains?

### A schedule is a physical claim

The difference between the experiments is where the new information resides. The forced 2c pattern needs a message-dependent intervention outside the sender’s flat-space reach. The prepared bubble needs a message-independent intervention that changes what the sender can reach. The second model passes the information test precisely because the physical causal geometry has changed.

Can a launcher make that bubble decay autonomously? The schedule specifies a value of β everywhere and at every time. Nothing in the calculation evolves the matter that produces it. Even choosing the same schedule for both histories does not show that it follows from a localized initial state. One must explain how the front gets there before a signal sent from the launch site, including during bubble formation [5,7].

The P1 scalar constraint also survives unchanged. If f = 1 − W, the energy density measured by observers normal to the flat spatial slices is proportional to minus β² times the squared transverse gradient of f. Changing the contents of the cabin from a human to one bit does nothing to that wall for a fixed metric. A nonzero gradient away from the axis still requires locally negative energy [4,8].

### What a timer can do

An onboard clock can wait until predicted release and initiate readout. No pulse from the cabin needs to trigger the end of this already specified trip. A timer cannot give an ordinary material actuator a spacelike worldline along the bow. Distributed hardware prepared in advance would be a different system, with deployment costs and its own field equations. This leaves room for a scheduled route as a mathematical possibility without establishing a practical source.

## Numerical audit

### Three independent checks

The vacuum wave uses the centred second-order wave update with equal time and space steps in length units. The left boundary supplies the waveform. The right endpoint copies the previous adjacent value for an outgoing wave. At this Courant number the one-dimensional outgoing solution shifts exactly one cell per step. Peak absolute error against the delayed input was below 2 × 10⁻¹⁶ on all three grids. This favourable property will not automatically survive higher dimensions or curved backgrounds.

For the imposed waveform I also evaluated the wave operator by centred differences throughout the interior of one symbol. Projecting the result onto the analytic second derivative provides a scalar estimate of the missing forcing. Five trial speeds and five resolutions give 25 checks.

| Grid¹ | 16 | 32 | 128 | 256 |
| --- | --- | --- | --- | --- |
| Fit 2c | 0.72043 | 0.74250 | 0.74953 | 0.74988 |
| Exact | 0.75000 | 0.75000 | 0.75000 | 0.75000 |

¹ Grid points per metre. The nonzero residual persists with refinement. At c it vanishes. The loss simulation separately checks each attenuation against its analytic value on three grids.

The shortcut calculation uses adaptive eighth-order integration on ten cruise schedules. Tightening the front-ray step cap from 0.10 to 0.04 m changed its arrival coordinate and base-ten log Jacobian by less than 10⁻⁷ in their respective units. Eight- and sixteen-point Gauss–Legendre integration of the label Jacobian agreed within 0.01 percent. For T up to 10 the code also checks endpoint differences to an absolute tolerance of 10⁻⁷ m. This last tolerance cannot validate very small widths. The variation equation and quadrature checks carry that burden.

## The verdict

### Keep the pigeon

The field-only design solved one real problem. A finite disturbance can deliver its last symbol and leave the receiver quiet without any remote shutdown. The free tensor mode did exactly that. It moved at c. Adding passive decay limited the range and did nothing to advance the first fresh bit.

The attempted 2c version failed a more revealing test. Asking what would change along the route if the first symbol flipped exposed an early dependence on the message. The fast waveform was being written into the calculation wherever it needed to appear. That finding applies to this translated weak plane wave in flat background. It is not a theorem excluding all nonlinear geometries.

The autonomous courier did better once granted a prepared shortcut. Its timetable can be settled before anyone knows what it will carry. The receiver can learn a new bit early, and the centre provides somewhere to store a clocked message without the severe compression suffered by forward rays. The autonomous craft need not steer, alter the field or send any command beyond its cabin. Its unresolved dependency is the entire physical mechanism behind the route.

### The next decisive experiment

Supply a candidate matter theory and complete initial data before choosing the message. Hold those data fixed except for a localized transmitter or test memory. Evolve matter and geometry together, recording the earliest difference in receiver observables and checking whether the field returns to a quiet state without an imposed schedule. Include the time required to prepare any infrastructure separately from the time per message.

Until such a source exists, the defensible result is conditional. You can remove the shutdown command from the mission. You cannot remove the need to explain why the field shuts down.

## References

[1] Sean M. Carroll. [Lecture Notes on General Relativity • Chapter 6](https://arxiv.org/abs/gr-qc/9712019)

[2] LIGO Scientific Collaboration. [Gravitational waves and gamma-rays from a binary neutron star merger](https://ligo.org/science-summaries/gw170817grb/)

[3] M. D. Stenner, D. J. Gauthier, M. A. Neifeld. [The speed of information in a fast-light optical medium](https://www.nature.com/articles/nature02016)

[4] Miguel Alcubierre. [The warp drive: hyper-fast travel within general relativity](https://arxiv.org/abs/gr-qc/0009013)

[5] Miguel Alcubierre, Francisco S. N. Lobo. [Warp drive basics](https://arxiv.org/abs/2103.05610)

[6] Brendan McMonigal, Geraint F. Lewis, Philip O'Byrne. [The Alcubierre Warp Drive: On the Matter of Matter](https://arxiv.org/abs/1202.5708)

[7] S. V. Krasnikov. [Hyperfast Interstellar Travel in General Relativity](https://arxiv.org/abs/gr-qc/9511068)

[8] Francisco S. N. Lobo, Matt Visser. [Fundamental limitations on "warp drive" spacetimes](https://arxiv.org/abs/gr-qc/0406083)
