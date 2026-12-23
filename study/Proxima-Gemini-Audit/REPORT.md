# Independent General Relativity & Computational Audit of Project Proxima (P1–P4)

This audit responds directly to the independent-critic brief in `Proxima/README.md`, after examining `Proxima/03-Results.md`, `Proxima/monographs/I.md` through `V.md`, and the P3/P4 code and verification logs. Every quantitative claim below was verified with a clean-room, zero-dependency Python 3 implementation in `scripts/audit_proxima.py` and `scripts/verify_edge_cases.py` that shares no code or solver pipeline with `Proxima/studies/P4/`. The original `Proxima` archive passed `sha256sum -c SHA256SUMS.txt` untouched, and `reference/program.csv` is byte-identical to `Proxima/studies/P4/program.csv` (SHA-256 `759a7cb2db61bd34233ded87d1443816c49a8f54a563302219a46ed1f198c09e`).

---

## 1. Plain-English Triage of Proxima's Claims

| Category | Specific claims in Proxima | Assessment |
|---|---|---|
| **Known physics** | P1 Alcubierre forward horizon during superluminal cruise & WEC violation on flat slices (`monographs/II.md`); P2 linear GW speed $c$ & distributed superluminal forcing (`monographs/III.md`); P3/P4 Bonnor parallel-beam pp-wave metric $\nabla_\perp^2 H = -16\pi G T_{uu}/c^4$ (`monographs/IV.md`, `monographs/V.md`); Gauss-flux obstruction to exterior tidal cancellation (`monographs/V.md`, lines 33–43). | Standard GR and 2D potential theory. The Gauss-flux obstruction ($\oint \nabla_\perp H \cdot \hat{n}\,ds = -4\pi K < 0$) is a clean, exact consequence of the 2D Poisson equation with positive source. |
| **Checked numerically & algebraically consistent** | The 18-equation harmonic solver in `studies/P4/rings.py` accurately solves the 2D Poisson problem for two disjoint annuli; the sufficient nonnegativity condition $K_i \ge \sum_{m=1}^8 |J_{i,m}|$ holds at all solved layers; forward geodesic integration in `studies/P4/test.py` reproduces the prescribed tracks. | Independently confirmed in Test 1 of `scripts/audit_proxima.py` against direct 2D quadrature (agreement $\le 4 \times 10^{-5}$ in vacuum, $1.6 \times 10^{-3}$ inside the wall) and independent RK4 geodesic integration. |
| **Follows directly from assumptions / inverse design** | Capsule reaching $x=120\text{ m}$ at rest; receiver remaining at $x=160\text{ m}$ at rest; $L = z_C - z_R = 0$ and the resulting $C = 120\text{ m}$ ($400.28\text{ ns}$) readout; 8th-order Taylor tidal suppression $\propto (r/D)^9$ near both centres. | Every one of these outputs is **explicitly forced as a linear constraint** in `M @ b = rhs` (`studies/P4/rings.py`, lines 20–27). Recovering them numerically verifies solver self-consistency, not physical emergence. |
| **Unsupported or falsified** | Framing Pair C's $400.28\text{ ns}$ vs $533.70\text{ ns}$ as a conveyor timing advantage; implying a relay is needed for light to beat the capsule; treating the `554,311x` ratio as P3-to-P4 shielding; assuming any finite laboratory hardware could generate the $v$-independent pulse without gravitational collapse. | **Falsified below.** Direct unrelayed light beats the capsule at **$251.48\text{ ns}$**; a stationary symmetric ring with **no capsule or conveyor** beats it at **$113\text{–}392\text{ ns}$** with 16–28% of the energy; the required mass has a Schwarzschild radius of **$287.4\text{ m}$** (larger than the entire $160\text{ m}$ course). |

---

## 2. Falsification of the P4 Receiver-Clock Comparison

**Headline result:** The $400.28\text{ ns}$ vs $533.70\text{ ns}$ comparison in `monographs/V.md` (lines 111–119) is **not** a transport shortcut. It is a **gravitational clock-freezing (Shapiro-delay) effect** produced by surrounding the receiver with a heavier positive-energy ring ($K_R > K_C$) inside a non-asymptotically-flat logarithmic potential.

### 2.1 Falsification A — Direct, Unrelayed Light Rays Beat Both the Capsule and the Relay

In `monographs/V.md` (lines 121–125) and `studies/P4/audit.py` (lines 11–12), P4 tested a null ray launched with initial slope $x'(0) = 0$ (aimed purely along $-z$, perpendicular to the receiver) and then invoked an "ideal relay" to redirect it at $u = 80$, obtaining $96.57\text{ m}$ ($322.12\text{ ns}$).

In the exact Pair C spacetime—using the exact $C^1$ all-region potential $H(x,y,u)$ valid inside the cores, inside both walls ($10 \le r \le 14\text{ m}$), and in the exterior—a **single, direct, unrelayed null geodesic** emitted from $(u=0, x=0, y=0, z=0)$ obeys:

$$x'' = \frac{1}{2}H_x, \qquad y'' = \frac{1}{2}H_y, \qquad z'_{\text{rx-gauge}} = \frac{(x')^2 + (y')^2 + (H - H_R) - 1}{2}$$

Because $H - H_R$ becomes strongly negative outside the receiver ring (dropping to $-6.88$ in the mid-gap at $u=70$ and $-133.9$ at $x=-20\text{ m}$), rays launched with $p_0 = x'(0) > 1$ cancel $(x')^2 - 1 > 0$ against $H - H_R < 0$ and hit the receiver worldline $(x=160, y=0, z_{\text{rx-gauge}}=0)$ directly with **no relay and no capsule** (see `outputs/audit_proxima.txt` and `outputs/verify_edge_cases.txt`):

| Signal path in exact Pair C spacetime | Launch $p_0$ (elev. from $+x$) | Receiver clock $u_{\text{arr}}$ | Time (ns) | Convergence ($\Delta u$, $du=0.01\to 0.0025$) | Touches active walls? $(C, R)$ |
|---|---:|---:|---:|---:|---|
| Apparatus OFF (flat light) | $1.000$ ($0^\circ$) | $160.00\text{ m}$ | $533.70$ | exact | — |
| **Pair C Capsule + radio** (`monographs/V.md`, line 117) | $0$ (massive) | $120.00\text{ m}$ | $400.28$ | exact | No (stays in core) |
| Direct light ray #1 (unrelayed) | $1.114280$ ($+6.19^\circ$) | $97.97\text{ m}$ | **$326.80$** | $3.7 \times 10^{-5}\text{ m}$ | `(True, False)` |
| Relayed null ray (`studies/P4/audit.py`, line 12) | $0$ + mirror at $u=80$ | $96.57\text{ m}$ | $322.12$ | analytic | Needs ideal relay |
| **Direct light ray #4 (unrelayed, misses R wall)** | $3.060943$ ($+53.82^\circ$) | $90.89\text{ m}$ | **$303.16$** | $1.3 \times 10^{-5}\text{ m}$ | `(True, False)` |
| **Direct light ray #5 (unrelayed, arrives during pulse)** | $3.375930$ ($+57.00^\circ$) | $75.39\text{ m}$ | **$251.48$** | $2.8 \times 10^{-5}\text{ m}$ | `(True, True)` |

In general relativity, vacuum test photons pass through null dust without classical scattering (the same transparency granted to the capsule and receiver in P4). Ray #4 arrives at **$303.16\text{ ns}$** without even entering the active receiver wall, and Ray #5 arrives at **$251.48\text{ ns}$**—before the $80\text{ m}$ pulse even turns off. Off-axis gravitationally lensed rays ($y'(0) = q_0 \neq 0$) also refocus onto $(x=160, y=0, z=0)$ near $73\text{–}80\text{ m}$ (`outputs/verify_edge_cases.txt`, Section 4).

### 2.2 Falsification B — The Static Receiver-Ring Control ("Gravitational Clock Freezer")

Pair B (`monographs/V.md`, line 116) executes the **exact same $120\text{ m}$ capsule trajectory** and **exact same 8th-order tidal cancellation** as Pair C, yet its receiver clock reads **$1,032.88\text{ ns}$** (nearly $2\times$ *slower* than flat light) because the capsule's subluminal speed ($v = \frac{\sqrt{8}}{3}c = 0.943c$ on the plateau) creates a $+111.34\text{ m}$ relativistic longitudinal lag. Pair C removes that lag **solely** by forcing $H_R - H_C = (X')^2 > 0$ (`studies/P4/rings.py`, line 26), which makes the receiver ring heavier than the capsule ring ($\int R_0\,du = 318.29\text{ m}$ vs $\int C_0\,du = 256.56\text{ m}$ in `studies/P4/program.csv`).

To isolate what that extra $K_R$ is actually doing, Test 3 of `scripts/audit_proxima.py` **deletes the moving capsule ring ($K_C \equiv 0$), deletes the capsule trajectory, and deletes all angular harmonics ($J_1 = \dots = J_8 = 0$)**, leaving only a single static, purely symmetric ring of positive null dust ($K_R = K_0$) around the receiver at $x = 160\text{ m}$ (inside which tidal curvature is **identically zero** everywhere in $r < 10\text{ m}$):

| Static receiver-ring control ($K_C \equiv 0$, $N=0$) | $E^*$ vs Pair C | Sender $x$-shift | Sender $z_{\text{rx-gauge}}$ | Post-pulse radio clock | Direct $u=0$ light clock |
|---|---:|---:|---:|---:|---:|
| $K_R = 1.15$, $u_{\text{pulse}} = 80\text{ m}$ (free sender) | **$0.16\times$** | $+23.6\text{ m}$ | $-229.4\text{ m}$ | **$391.93\text{ ns}$** | **$239.12\text{ ns}$** |
| $K_R = 2.00$, $u_{\text{pulse}} = 80\text{ m}$ (free sender) | **$0.28\times$** | $+41.9\text{ m}$ | $-385.3\text{ m}$ | **$325.86\text{ ns}$** | **$189.36\text{ ns}$** |
| $K_R = 2.00$, $u_{\text{pulse}} = 80\text{ m}$ (**pinned sender, $\Delta x = 0$!**) | **$0.28\times$** | $0.0\text{ m}$ | $-415.2\text{ m}$ | **$366.13\text{ ns}$** | — |
| $K_R = 8.00$, $u_{\text{pulse}} = 20\text{ m}$ (free sender) | **$0.28\times$** | $+10.1\text{ m}$ | $-408.3\text{ m}$ | **$155.58\text{ ns}$** | **$113.50\text{ ns}$** |
| $K_R = 32.0$, $u_{\text{pulse}} = 5\text{ m}$ (free sender) | **$0.28\times$** | $+2.5\text{ m}$ | $-413.5\text{ m}$ | **$113.33\text{ ns}$** | **$102.24\text{ ns}$** |

**Physical explanation:** Inside the symmetric receiver ring, the potential is $H_R = h_0 K_0$, whereas at the sender $160\text{ m}$ away it is $H_S = -2 K_0 \ln(160/12) < 0$. In the outgoing flat Minkowski frame synchronized to the sender's exit event ($ct_{\text{out}} = u_{\text{pulse}}, z_{\text{out}} = 0$), the receiver exits at $ct_{\text{out}} = u_{\text{pulse}} + \Delta$ and $z_{\text{out}} = +\Delta$ (with $\Delta = -z_S \approx +413\text{ m}$), while its wristwatch still reads only $u_{\text{pulse}}$. The radio pulse actually travels **$\sqrt{157.5^2 + 413.5^2} = 442.5\text{ m}$ ($1,476\text{ ns}$)** in outgoing Minkowski time—almost $3\times$ *longer* than $533.7\text{ ns}$—and only looks "early" ($113.3\text{ ns}$) because the receiver's wristwatch lost $413.5\text{ m}$ ($1,379\text{ ns}$) inside its own gravitational Shapiro well. This is the exact pp-wave analogue of putting Bob's wristwatch inside a massive spherical shell so Alice's ordinary radio message reads a smaller proper time on Bob's clock.

### 2.3 Falsification C — The Distant-Referee Clock Check (Why Olum / Gao–Wald Is Not Violated)

In Test 4 of `scripts/audit_proxima.py`, we evolved distant inertial referees initially at rest and synchronized at $u = 0$ alongside the Pair C capsule and receiver:

| Observer (all synchronized at $u=0, z=0$) | Final $(x, y)$ at $u=80$ | Final speed | Receiver delay relative to observer at $u=80$ |
|---|---|---|---|
| Receiver $(160, 0)$ | $(160.00, 0.00)\text{ m}$ | $0$ | $0\text{ m}$ ($0\text{ ns}$) |
| Capsule $(0, 0)$ | $(120.00, 0.00)\text{ m}$ | $0$ | $0\text{ m}$ ($0\text{ ns}$) |
| Distant Referee $(80, 1\text{ km})$ | $(80.46, 986.33)\text{ m}$ | $0.494c$ inward | **$+2,112.34\text{ m}$ ($+7,046\text{ ns}$ DELAY)** |
| Distant Referee $(80, 10\text{ km})$ | $(80.00, 9998.63)\text{ m}$ | $0.057c$ inward | **$+3,440.50\text{ m}$ ($+11,476\text{ ns}$ DELAY)** |

Because $H(r, u) \sim -2(K_C + K_R)\ln(r/12) \to -\infty$ as $r \to \infty$, the spacetime is **not asymptotically flat**. Relative to any distant inertial observer at radius $R_{\text{ref}}$, both the capsule and receiver experience a **logarithmically diverging Shapiro delay** $\Delta(ct_{\text{out}}) \approx +\ln(R_{\text{ref}}/12)\int(K_C+K_R)\,du > 0$. Consequently, P4 never violates positive-energy shortcut theorems (Olum 1998, Gao–Wald 2000): asymptotically it is a giant delay, and locally direct light still beats the capsule ($251.5\text{ ns} < 400.3\text{ ns}$).

---

## 3. Independent Derivations: Metric, Synchronization, Boundaries & Conservation

1. **Metric & Einstein tensor (`monographs/V.md`, lines 37–39):**
   With $ds^2 = -du\,dv + dx^2 + dy^2 + H(x,y,u)\,du^2$, the only nonzero Christoffel symbols are $\Gamma^v_{uu} = -H_u$, $\Gamma^v_{ui} = -H_i$, and $\Gamma^i_{uu} = -\frac{1}{2}H_i$ ($i \in \{x,y\}$). All quadratic $\Gamma\Gamma$ terms in the Riemann tensor cancel identically; the only nonzero Ricci component is $R_{uu} = -\frac{1}{2}\nabla_\perp^2 H$, and $R = 0$. Einstein's equation $G_{\mu\nu} = \frac{8\pi G}{c^4} T_{\mu\nu}$ yields $\nabla_\perp^2 H = -\frac{16\pi G}{c^4} T_{uu}$, confirming the sign in `monographs/V.md` line 39 (positive $T_{uu}$ gives attractive gravity $r'' = -K/r < 0$).
2. **Clocks & gauge freedom (`studies/P4/test.py`, lines 32–33):**
   Because $v$ is cyclic, $p_v = -\frac{1}{2}\dot{u}$ is constant along every geodesic. For any body initially at rest in the pre-pulse flat region ($u < 0$, where $H \equiv 0$), $\dot{u} = 1$, so $u = c\tau$ exactly everywhere. Shifting $H(x,y,u) \to H(x,y,u) - f(u)$ corresponds to the exact coordinate transformation $\tilde{v} = v - \int_0^u f(u')\,du'$, which leaves $u$ and all differences $v_1(80) - v_2(80)$ strictly invariant. Subtracting `ref = local(c, x, 0., 1)[0]` in `studies/P4/test.py` line 32 is therefore gauge-valid—**what it hides** is that $H_R$ is not asymptotically zero at $r \to \infty$, so setting $H_R = 0$ pushes the rest of the universe to $H \to -\infty$.
3. **Source conservation ($\nabla_\mu T^{\mu\nu} = 0$) & boundary conditions:**
   Raising indices of $T_{\mu\nu} = T_{uu}\,\delta_\mu^u\delta_\nu^u$ gives $T^{\mu\nu} = 4 T_{uu}\,\delta^\mu_v\delta^\nu_v$. Since $\det(g_{\mu\nu}) = -\frac{1}{4}$ is constant and $\Gamma^\nu_{vv} = 0$:
   $$\nabla_\mu T^{\mu\nu} = 4\,\partial_v T_{uu}\,\delta^\nu_v = 0 \iff \partial_v T_{uu} = 0$$
   Covariant conservation holds **if and only if** the beam is independent of $v = ct + z$—meaning the radiation slug extends unchanged along null generators from $(z=-\infty, t=-\infty)$ to $(z=+\infty, t=+\infty)$, with **no emission event, no emitter mass/recoil, and no absorber**. Any finite emitter/absorber introduces $\partial_v T_{uu} \neq 0$, which forces additional stress-energy components (emitter inertia, recoil, and spherical emission/absorption gravitational fronts as in Rätzel–Wilkens–Menzel 2016) and breaks the Brinkmann pp-wave ansatz completely.
4. **Spacelike-slice breakdown ($g_{zz} < 0$):**
   In $(ct, x, y, z)$ coordinates, $ds^2 = -(1-H)(c\,dt)^2 - 2H\,c\,dt\,dz + (1+H)\,dz^2 + dx^2 + dy^2$. Whenever $H < -1$, $g_{zz} = 1 + H < 0$, so constant-$t$ hypersurfaces become **timelike**, not spacelike. In receiver gauge, $H_C = -4$ on the capsule throughout the plateau ($u \in [20,60]$) and $H$ reaches $-133.94$ at $(u=70, x=-20\text{ m})$ (Test 6 of `scripts/audit_proxima.py`).

---

## 4. What Was Fixed in Advance by the Inverse Design

In `studies/P4/rings.py` (lines 18–27), the solver constructs an $18 \times 18$ linear system `M @ b = rhs` at each $u$:

- **Row 1 (`rhs[1,0] = 2*a*R`)**: Explicitly sets $H_x(X(u),0,u) = 2 X''(u)$, forcing $x_C'' \equiv X''(u)$ and guaranteeing $x_C(80) = 120.000\text{ m}$, $x_C'(80) = 0$.
- **Row 10 (`rhs[k+1,0] = 0`)**: Explicitly sets $H_x(160,0,u) = 0$, guaranteeing $x_R(80) = 160.000\text{ m}$, $x_R'(80) = 0$.
- **Rows 2–8 and 11–17 (`rhs = 0`)**: Explicitly zeros the 2nd through 8th complex harmonic derivatives at both centres, guaranteeing tidal residuals scale as $(r/D)^9$ for $r \ll 12\text{ m}$.
- **Row 9 (`M[k] = L[k] - L[0]`, `rhs[k,0] = p*p`)**: Explicitly enforces $H_R(u) - H_C(u) \equiv (X'(u))^2$ pointwise. This makes $z_C'(u) - z_R'(u) \equiv 0$ an algebraic identity, forcing $L = 0$ and $C = 80 + 0 + 40 = 120.00\text{ m}$ ($400.28\text{ ns}$) by construction.

The **only** non-prescribed numerical finding of `studies/P4/rings.py` is feasibility: that increasing the free mean weight $C = (K_C + K_R)/2$ (Row 0) succeeds in making the conservative $\ell_1$ positivity margin $K_i - \sum_{m=1}^8 |J_{i,m}|$ nonnegative at every layer.

---

## 5. Physical Meaning of $E^*$ and the Tidal Ratio Comparator

### 5.1 What $E^* = 1.74 \times 10^{46}\text{ J}$ Actually Means (Black-Hole Collapse & Super-Planckian Power)

Because the pulse has finite duration $u \in [0, 80\text{ m}]$ and $T_{(ct)(ct)} = T_{uu}$, the flat-coordinate volume integral of the 80 m radiation slug equals $E^* = \frac{c^4}{4G}\int_0^{80}(K_C + K_R)\,du = 1.7393 \times 10^{46}\text{ J}$ ($M^* = E^*/c^2 = 1.935 \times 10^{29}\text{ kg} \approx 0.097\,M_\odot \approx 102\,M_{\text{Jup}}$). As `monographs/V.md` (line 133) correctly cautions, this is not an ADM mass because the spacetime is not asymptotically flat.

However, Test 6 of `scripts/audit_proxima.py` exposes two decisive physical obstructions beyond "large energy":
- **Hoop Conjecture / Black-Hole Collapse:** The Schwarzschild radius of $M^*$ is $r_s = \frac{2GM^*}{c^2} = \frac{1}{2}\int(K_C + K_R)\,du = \mathbf{287.42\text{ m}}$—nearly **$2\times$ larger than the entire $160\text{ m}$ course and $24\times$ larger than each $12\text{ m}$ ring**.
- **Super-Dyson / Super-Planckian Luminosity:** Peak power at $u = 70\text{ m}$ ($K_C + K_R = 35.99$) is $P_{\text{peak}} = \frac{K_{\text{peak}}}{4}\frac{c^5}{G} = \mathbf{9.00 \times L_{\text{Planck}}}$ ($3.265 \times 10^{53}\text{ W}$).

Pair C avoids forming a black hole **only** because strictly parallel null rays do not gravitate against one another. Any finite emitter storing $M^*$ within a $\sim 160\text{ m}$ footprint before firing—or any slight focusing convergence or finite absorber—lies deep inside its own event horizon ($R/r_s \approx 0.28 < 1$).

### 5.2 The Tidal Ratio Comparator (`554,311x`) and Control Fragility

In `studies/P4/test.py` (line 78) and `studies/P4/audit.py` (line 36), the `554,311x` ratio at $r=5\text{ m}$ divides the peak tidal eigenvalue of **Pair C's own moving ring** (`bi[0]`) by the compensated residual. Test 5 of `scripts/audit_proxima.py` reveals two hidden issues:

1. **Inflated comparator ($4.16\times$):** Because Pair C's moving ring had to fight back against the massive receiver ring, its weight at $u=70$ is $K_C = 17.22$ vs $4.56$ in P3 (`studies/P4/single.py`, lines 30–31). Its incident tidal peak at $r=5\text{ m}$ (`9.193e-3 m^-2`) is **$4.16\times$ larger** than the actual unshielded P3 single-ring peak (`2.209e-3 m^-2`). Against the true P3 baseline, the nominal ratio is `133,183x`, not `554,311x`.
2. **Catastrophic fragility under tiny hardware errors (untested by P4):** P4's sensitivity check (`studies/P4/test.py`, lines 85–91) only tested centre displacement at $0.1\%$ receiver gain error, missing what happens to the tidal cavity itself:

| Condition at $r=5\text{ m}$ around receiver | Peak tidal coeff ($\text{m}^{-2}$) | Instantaneous rate $c^2|\lambda|$ ($\text{s}^{-2}$) | Suppression ratio (vs Pair C `bi[0]`) |
|---|---:|---:|---:|
| Nominal Pair C (`rx_gain = 1.000`, zero jitter) | $1.659 \times 10^{-8}$ | $1.49 \times 10^{9}$ | $554{,}164\times$ |
| **$0.1\%$ receiver-ring gain error (`rx_gain = 0.999`)** | **$9.180 \times 10^{-6}$** | **$8.25 \times 10^{11}$** | **$1{,}001\times$** |
| **$0.1\text{ ns}$ ($3\text{ cm}$) timing jitter between rings** | **$5.096 \times 10^{-5}$** | **$4.58 \times 10^{12}$** | **$180\times$** |

Under a $0.1\%$ gain error, opposite sides of a $10\text{ m}$ receiver ($x = 155$ vs $165\text{ m}$) acquire a relative transverse **shear velocity of $241.9\text{ km/s}$** (instant structural destruction).

---

## 6. Strongest Counterargument to This Assessment

1. **Pair C is not *merely* a static clock-freezer.** Unlike our Static Receiver-Ring Control (where the sender ends up $413\text{ m}$ behind in $z$ and stays near $x=0$), Pair C delivers the capsule and receiver **simultaneously at rest at the exact same $z = 0$** in outgoing flat space, with **both** clocks reading $80\text{ m}$ ($266.9\text{ ns}$) and only $40\text{ m}$ apart. That genuinely combines two physical mechanisms in GR: gravitational steering with special-relativistic proper-time contraction of the moving capsule ($120\text{ m}$ crossed in $80\text{ m}$ of proper time at $v = 0.943c$) *plus* receiver Shapiro clock-matching ($K_R > K_C$).
2. **As a mathematical exercise in exact GR, P4 is clean.** Constructing two disjoint positive-energy ($T_{uu} \ge 0$, satisfying WEC/NEC/DEC/SEC) null-dust annuli whose mutual 2D harmonic fields cancel through 8th order inside both cavities while proving global exterior shielding is impossible by Gauss's theorem is a valid, self-consistent pedagogical result in Brinkmann pp-wave spacetimes.

**Why the overall verdict still holds:** Even granting both points, (a) direct unrelayed light still beats the capsule inside the same spacetime ($251.5\text{ ns}$ vs $400.3\text{ ns}$), (b) distant observers see a multi-microsecond **delay** rather than a shortcut, and (c) $r_s = 287\text{ m} > 160\text{ m}$ and $9\,L_{\text{Planck}}$ rule out any finite causal generator without black-hole collapse.

---

## 7. Cheapest Decisive Computational Check (Proposed P5 Gate)

Before spending time on nonlinear numerical relativity or hardware concepts, the **cheapest decisive computational check** (~150 lines of linearized GR Python, ~1 s runtime) is a **Weak-Field Finite-Pulse Causal Test** based on Rätzel, Wilkens & Menzel (2016, Ref. [6] in Volume V):

1. Scale the P4 ring weights down by $\epsilon = 10^{-6}$ (so $r_s \sim 0.3\text{ mm} \ll 12\text{ m}$, linearized GR is exact to $10^{-6}$, and black-hole collapse is avoided).
2. Replace the infinite $v$-independent pp-wave with a **causally emitted and absorbed finite pulse** launched from a stationary battery/emitter array of mass $M = E^*/c^2$ at $z = -Z_e$ at $t = -Z_e/c$, absorbed at $z = +Z_a$, retaining (i) the pre-launch static $1/r$ Newtonian/Schwarzschild potential of the stored energy, (ii) the expanding spherical emission/absorption gravitational fronts, and (iii) emitter recoil.
3. Compute the exact $O(\epsilon)$ difference between the receiver clock arrival time and the apparatus-off light time from a genuinely asymptotically flat initial slice.

**Falsification prediction:** Once the pre-launch battery potential and spherical emission fronts restore asymptotic flatness, the logarithmic $H \to -\infty$ artifact vanishes and the net arrival time becomes strictly $\ge 160\text{ m}/c$ (pure Shapiro delay, zero advance).

---

## 8. Roadmap Assessment: P5–P10 Options

Pushing the P4 pp-wave conveyor unchanged toward gravitational propulsion is dead on arrival, but pushing forward 2–6 structured phases can produce genuine value along three honest tracks:

| Track | Phases | Concrete Deliverable | Honest Scientific Scope |
|---|---|---|---|
| **A. Physics Closure** | **P5–P6** | Weak-Field Finite-Pulse Causal Test (P5) + exact convex-optimization ($\min_\theta W(\theta) \ge 0$) & scaling lower bounds (P6); compile Volume VI closing the gravitational-conveyor thread. | Proves quantitatively *where* the pp-wave shortcut breaks when finite causal sources are restored. |
| **B. Bench Analogue Track** | **P7–P10** | Pivot from gravity to a safe, \$100–\$500 **analogue spacetime** project suited to FPGA/PCB/circuits hardware (FPGA real-time horizon/geodesic ray-tracer, tunable LC transmission-line analogue horizon, or acoustic metamaterial wave-steering rig). | Real buildable hardware demonstrating horizons, lensing, and local cancellation equations (explicitly an *analogue*, not gravity control). |
| **C. Open Research Repo** | **Repo + P5** | Preserve `Proxima/` untouched alongside this independent audit and the P5 epilogue in `CorelliaLab/warp_inquiry` as an open, falsifiable record of AI-mediated inquiry. | High-integrity public record ready for external GR critique. |
