# Proxima VIII — Plain-Language Decision for Zan

**Question (Astra, 22 Dec 2026):** *Could a machine use its own gravitational field to pick up a free particle, take it somewhere, let go, and take the machinery away?*

---

## Executive Answer: **Yes in principle — and YES robustly, *if and only if* the machine watches the particle and moves away physically.**

The answer splits cleanly into three findings that survived full three-dimensional Newtonian integration, independent controls, and held-out stress testing (carrying 100% of the gravity of every source mass from loading through 24 hours after release):

1. **Can an open-loop gravitational trap deliver a particle, let go, and go home?**
   - **Yes, for a single known initial state (`PPPP` across all four Astra targets).** Using Astra's exact 50 kg three-ring carriage on the 60 cm / 60 h course — and also starting from an *initially quiet* (`0.02 E`) static park (`B4-Quiet`) — a strictly open-loop **Two-Pulse Separatrix Brake** (first parking the axial coordinate on the mirror symmetry plane, then braking the radial swing, with zero carriage motion after 60 h) drops the particle to **`1.02 mm` and `0.013 µm/s`** (`0.18 mm` and `0.0004 µm/s` from a quiet start).
   - **Taking the machine home matters as much as braking.** Returning the intact 50 kg carriage to the starting line (`X = 0.00 m`, `0.60 m` away) pulls the delivered particle **`1,109 mm` back** over 24 hours. Withdrawing the intact 50 kg carriage cleanly to **`X = -120.0 m`** at `0.50 m/s` (`4.2 min`) leaves the particle within **`1.97 mm` for 24 hours**, differing from a force-free straight-line coast by only **`0.856 mm < 1.0 mm`**. A zero-recoil **Symmetric Split Withdrawal** (`25 kg` to `-8 m`, `25 kg` to `+8 m` at `5 cm/s`, `2.8 min`) cuts the 24-hour drift to **`1.59 mm`** and residual pull to **`0.031 mm`**.
   - **Crucial honesty caveat — Open-loop delivery is razor-thin fragile (`0/50` held-out).** Our explicit Liouville audit proves the open-loop trap preserves phase-space area to **`0.9999×`**: it cannot cool a cloud of trajectories. Shifting Pulse 2 timing by just **`±120 s`** (`0.04%` of the 76-hour trip), drive frequency by `±0.1%`, or initial position by `±0.5 mm` reverses delivery from `1.97 mm` to `19–79 mm`. Under combined drag-free perturbations (`seed = 202699`, `N = 50`), open-loop `B4-W1` passes all four targets **`0/50` times** (median 24 h drift `74.2 mm`).

2. **Can quietness and robust delivery coexist?**
   - **Not in open-loop linear trapping** (Parseval's theorem forces `156 E` RMS tide for continuous Paul capture; `50%` pulsed coasting buys `51%` quiet time `< 1 E`, while `25%` pulsing crosses the Mathieu instability boundary and spills; a zero-center-tide $l=4$ Gravitational Gerlich box is `0.1 E` quiet when stationary but too soft to accelerate across 60 cm).
   - **YES — dramatically — with closed-loop sensing on an 8-mass Cubic 3-Design carriage (`8 × 6.25 kg` at `R = 0.45 m`, `36.7 cm` clear axial bore).** By canceling static dipole, quadrupole, and octupole fields at the center and applying small radial corner-breathe trims guided by `1–10 µm` optical position readout (`60–300 s` latency), the machine simultaneously achieves:
     - **`< 0.01 E` RMS tide (`0.06 E` peak, `100%` of transit below `1 E`)** — over **10,000× quieter** than the 3-ring Paul trap;
     - **`51,437×` genuine phase-space compression** (dissipative entropy export via sensing + actuation);
     - **`50/50 (100%)` full `PPPP` delivery** on held-out Monte Carlo trials in **both** drag-free space (`L1`, median `2.76 mm`, worst `3.62 mm`) and moderate engineering (`L2`, median `4.14 mm`, worst `6.77 mm`) regimes — withdrawing intact to `-120 m` with `0.856 mm` residual pull.

3. **Moving carriage vs. fixed modulated railway & receiver honesty:**
   - **Only the moving carriage works.** A 50 kg 21-station fixed radial-iris railway spills at `2.11 h`, and even a symmetric 17-station fixed railway parked fully retracted at `R = 0.45 m` exerts `5.7–105 mm/day` static tidal pull at `0.60 m`. The hardware must physically withdraw.
   - **An unanchored receiver at `(0.60, 0, 0)` does not stay put:** it is pulled **`8.50 m`** off station by the approaching 50 kg carriage. Even a distant free-floating witness beacon at `+120 m` drifts **`14.54 mm`** over 100.4 h (requiring `>= 460 m` standoff for `< 1 mm` inertial drift). After withdrawal, because the particle is left moving at only `0.010 µm/s`, any co-located passive receiver heavier than **`0.74 µg`** acts as a **gravitational catcher** (bound orbit or surface impact) rather than a passive observer of free delivery.

---

![Hero continuous delivery and withdrawal plot](figures/fig1_p8_hero_goes_home.png)

*Figure 1 (B4-W1, full 3D gravity): Continuous trajectory from loading (`t = 0`), through the 60 cm / 60 h transit and two-pulse open-loop braking at `X = 0.60 m`, to the exact moment external control ends (`T_rel = 76.29 h`), finite intact withdrawal of all 50 kg to `X = -120.0 m` (`4.2 min` at `0.50 m/s`), and 24 hours of unpowered free coast (`max 1.97 mm`, force-free difference `0.856 mm`).*

---

## Recommendation for Project Proxima

- **Keep the relativistic shortcut question parked** (Volume VI–VII closure stands).
- **Close the open-loop gravitational Paul-trap handoff branch** as a verified proof-of-existence that is fundamentally limited by Liouville conservation (`0.9999×`), saddle-point fragility (`0/50` held-out), and `156 E` RMS tidal heating.
- **If Zan and Astra wish to take one further step (Proxima IX),** the genuinely promising physics frontier is the **Closed-Loop Quiet Cubic 3-Design Gravitational Manipulator** (a drag-free / space-grade non-contact gravitational tweezers achieving `< 0.01 E` tidal exposure and `100%` held-out delivery, with real spacecraft/laboratory gravity-gradient and readout noise budgets). No hardware build is recommended yet; the physics threshold is environmental isolation (`|a_bg| < 2.7 × 10⁻¹² m/s²`, `|T_bg| ≲ 0.1 E`), matching drag-free orbital platforms such as LISA Pathfinder rather than Earth-surface labs (`~3,080 E` vertical gradient).
