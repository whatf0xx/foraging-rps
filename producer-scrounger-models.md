# Producer–scrounger foraging: dynamical models

Companion write-up to [[note]]. Three nested models of a foraging society split into *producers* (who find food) and *scroungers* (who share in others' finds), coupled to the resource they consume. The through-line is a single claim:

> **The scrounger class is a buffer.** It absorbs population growth and population fluctuations without converting them into pressure on the resource, so a scrounging society can be larger *and* leave more of the resource standing than an all-producer society can.

The models are, in order of increasing structure:

| | Model | State | File | Verdict |
|---|---|---|---|---|
| **A** | Note's original system, no mortality | $(\varphi, P, S)$ | `dpa.py` §1–5 | Degenerate; integrable; no coexistence |
| **B** | Separate mortality rates | $(\varphi, P, S)$ | `dpa.py` §6–8 | Isolated stable coexistence focus |
| **C** | Fast-switching "blob" limit | $(N, \varphi)$ | `blob.py` §1–5 | 2-D; the buffer argument in closed form |
| **C′** | C with a logistic resource | $(N, \varphi)$ | `blob.py` §6 | Depletion measurable; two optima disagree |

Everything below is reproducible with `sympy` alone (numerics are hand-rolled RK4 in pure Python — no `numpy`/`scipy` needed). Run `.env/bin/python dpa.py` and `.env/bin/python blob.py`.

## 0. Shared setup and notation

| Symbol | Meaning |
|---|---|
| $\varphi$ | standing stock of the resource |
| $P, S$ | numbers of producers and scroungers |
| $N = P + S$ | total population |
| $q = S/N$ | scrounger fraction |
| $\lambda$ | intrinsic resource growth rate |
| $f$ | per-capita finding frequency |
| $a \in (0,1)$ | finder's share — the fraction of a find the producer keeps |
| $\mu, \mu_P, \mu_S$ | per-capita death rates |
| $K$ | resource carrying capacity (Model C′ only) |

The intake functions come straight from [[@vickeryProducersScroungersGroup1991]], with the abundance $F$ replaced by the dynamical resource $\varphi$, and with $Nq \to S$, $N(1-q) \to P$:

$$
i_p = f\varphi\left(a + \frac{1-a}{1+S}\right) = f\varphi\,\frac{aS+1}{1+S},
\qquad
i_s = f P \varphi\,\frac{1-a}{1+S}.
$$

A producer eats the first $a$ of its own find and shares the rest across the $1+S$ individuals with a claim on it. A scrounger eats only from the shared pool, which is fed by all $P$ producers. Setting $i_p = i_s$ gives Vickery's indifference point $q^\ast = 1 - a - 1/N$ — the fact that everything below is measured against.

**Resource equation, common to all models.** The society harvests at a rate proportional to the number of *producers* (scroungers find nothing themselves; they redistribute):

$$
\frac{\mathrm{d}\varphi}{\mathrm{d}t} = \big(\lambda - f P\big)\varphi .
$$

This is the pivot of the whole write-up: **the resource only ever sees $P$, never $N$.**

## 1. Model A — the note's system

### 1.1 Equations

$$
\frac{\mathrm{d}\varphi}{\mathrm{d}t} = (\lambda - fP)\varphi, \qquad
\frac{\mathrm{d}P}{\mathrm{d}t} = P\, i_p, \qquad
\frac{\mathrm{d}S}{\mathrm{d}t} = S\, i_s .
$$

*Reading note.* The note writes $\mathrm{d}S/\mathrm{d}t = i_s$ but then gives the expression $fPS\varphi(1-a)/(1+S)$, which is $i_s \cdot S$. I take the latter — per-capita intake times population, symmetric with the $P$ equation.

### 1.2 Fixed points: a degenerate plane

$\mathrm{d}P/\mathrm{d}t = 0$ requires $\varphi = 0$ or $P = 0$, since $(aS+1)/(1+S) > 0$ always. But if $\varphi > 0$ and $P = 0$ then $\mathrm{d}\varphi/\mathrm{d}t = \lambda\varphi > 0$ — contradiction. Therefore **every** equilibrium has $\varphi = 0$, with $P, S$ free:

$$
E(P_0, S_0) = (0,\, P_0,\, S_0), \qquad P_0, S_0 \ge 0 .
$$

The equilibrium set is the entire two-dimensional plane $\varphi = 0$ — a degenerate continuum, not isolated points. **There is no coexistence equilibrium.** With no death term, $\mathrm{d}P/\mathrm{d}t, \mathrm{d}S/\mathrm{d}t \ge 0$ always: both populations are monotonically non-decreasing, so nothing can balance them.

### 1.3 Eigenstability on the plane

The Jacobian at $E(P_0,S_0)$ has only its first column non-zero, $J_0 = c\, e_\varphi^{\mathsf T}$ with

$$
c = \left(\lambda - fP_0,\; \frac{fP_0(aS_0+1)}{1+S_0},\; \frac{fP_0S_0(1-a)}{1+S_0}\right)^{\mathsf T},
$$

so the spectrum is $\{\lambda - fP_0,\, 0,\, 0\}$.

- **The two zero eigenvalues are geometric artefacts.** Any direction tangent to a set of equilibria is a zero mode. They carry no stability information — the linearisation is blind to the drift *along* the plane, which is the only thing that actually happens.
- **The one real eigenvalue $\lambda - fP_0$** splits the plane:
  - $P_0 > \lambda/f$: $\mu < 0$, **attracting** — over-harvesting, the resource cannot recover, the population freezes at finite size. This is the true $\omega$-limit.
  - $P_0 < \lambda/f$: $\mu > 0$, **repelling** — any seed of resource grows and the trajectory leaves along $c$.
  - $P_0 = \lambda/f$: fully degenerate boundary.
- The eigenvector is $c$ itself, with non-zero $P$ and $S$ components: perturbing $\varphi$ off zero necessarily drags the populations with it. It is not a "vertical" mode.

The spectrum is real throughout — nothing oscillates.

### 1.4 The system is integrable

Since $\varphi > 0$ is invariant, rescale time by $\mathrm{d}\tau = \varphi\,\mathrm{d}t$. The population equations then lose $\varphi$ entirely:

$$
\frac{\mathrm{d}P}{\mathrm{d}\tau} = \frac{fP(aS+1)}{1+S}, \qquad
\frac{\mathrm{d}S}{\mathrm{d}\tau} = \frac{fPS(1-a)}{1+S},
$$

a closed planar system driving the resource but not driven by it. The orbit equation is separable, giving a **first integral**

$$
H(P,S) = (1-a)P - aS - \ln S, \qquad \frac{\mathrm{d}H}{\mathrm{d}t} = \frac{\mathrm{d}H}{\mathrm{d}\tau} = 0 .
$$

So the 3-D flow is confined to cylinders $H = \text{const}$, i.e. $P = (aS + \ln S)/(1-a) + C$, traversed monotonically outward. The "dynamics" is a one-way slide along a fixed orbit, halted by whatever resource is left.

### 1.5 Vickery recovered as a ratio, but never reached

Along an orbit, as $S \to \infty$ we have $P \approx aS/(1-a)$, hence

$$
q = \frac{S}{P+S} \longrightarrow 1 - a ,
$$

exactly Vickery's $q^\ast$ in the limit of large $N$. The composition equilibrates while the populations run away — the indifference point is an attractor **of the ratio**, not an equilibrium of the populations.

But it is never reached. Once $P > \lambda/f$ the resource decays super-exponentially, $\int \varphi\,\mathrm{d}t$ converges, so $\tau$ has a finite horizon and $(P,S)$ freeze. **The realised $q$ therefore stops short of $1-a$**, by an amount set by how much resource-time the society had before it ate its own resource.

Numerically ($f=1, a=0.4, \lambda=1$, from $\varphi=1, P=0.1, S=0.05$): $P \to 4.637$, $S \to 0.609$, $q = 0.116$ against $1-a = 0.6$, with $H = 3.03573$ conserved to integration error throughout. Sweeping $\lambda$:

| $\lambda$ | $P_\infty$ | $S_\infty$ | $q_\infty$ | $1-a$ |
|---|---|---|---|---|
| 0.5 | 2.649 | 0.216 | 0.075 | 0.6 |
| 1 | 4.637 | 0.609 | 0.116 | 0.6 |
| 2 | 8.491 | 2.681 | 0.240 | 0.6 |
| 4 | 15.875 | 10.375 | 0.395 | 0.6 |
| 8 | 32.320 | 32.210 | 0.499 | 0.6 |

More resource-time, closer to $1-a$.

## 2. Model B — separate mortality rates

### 2.1 Equations

$$
\frac{\mathrm{d}\varphi}{\mathrm{d}t} = (\lambda - fP)\varphi, \qquad
\frac{\mathrm{d}P}{\mathrm{d}t} = P\left(f\varphi\frac{aS+1}{1+S} - \mu_P\right), \qquad
\frac{\mathrm{d}S}{\mathrm{d}t} = S\left(\frac{fP\varphi(1-a)}{1+S} - \mu_S\right).
$$

$\mu_P > \mu_S$ is the natural reading — producing is the strategy that costs effort — but nothing below assumes an ordering. Write $r = \mu_P/\mu_S$.

### 2.2 Equilibria

Three, exactly as many as with a single $\mu$ — **separate rates create and destroy nothing structurally**:

1. $(0,0,0)$ — extinction. Unstable ($\lambda > 0$).
2. $(\mu_P/f,\ \lambda/f,\ 0)$ — the all-producer world.
3. Coexistence:

$$
P^\ast = \frac{\lambda}{f}, \qquad
S^\ast = \frac{1}{a}\left(\frac{(1-a)\,r\,\lambda}{f} - 1\right), \qquad
\varphi^\ast = \frac{\lambda\mu_P - f\mu_S}{a\lambda f}.
$$

**$P^\ast$ is pinned by the resource's own turnover alone** — untouched by either mortality. This is the consumer–resource inversion: the consumer's stock is set by the resource's parameters and vice versa.

### 2.3 It stops being an indifference condition

Dividing the two per-capita balance conditions, the $\varphi$ and $(1+S)$ factors cancel and leave

$$
\boxed{\ \frac{i_p}{i_s} = \frac{\mu_P}{\mu_S} \quad\Longleftrightarrow\quad aS^\ast + 1 = (1-a)P^\ast r\ }
$$

The equilibrium is no longer Vickery's *indifference* point. It is where the intake **ratio** offsets the mortality ratio: a strategy that dies faster must earn proportionally more to hold its share. In composition terms, with $N = P+S$,

$$
q^\ast = \frac{r(1-a) - 1/N}{a + r(1-a)} \;\xrightarrow[N\to\infty]{}\; \frac{r(1-a)}{a + r(1-a)} .
$$

At $r = 1$ this collapses **identically** (verified symbolically, residual exactly 0) to $q^\ast = 1 - a - 1/N$ — Vickery's result at finite $N$, not merely its limit at large $N$, with $N$ now determined self-consistently rather than imposed.

### 2.4 Only the ratio matters for composition

$S^\ast$ depends on $\mu_P, \mu_S$ **only through $r$**, and $P^\ast$ on neither. So $N^\ast$ and $q^\ast$ are functions of $r$ alone; the absolute mortality scale enters only $\varphi^\ast$, linearly. Doubling both rates doubles the standing resource and leaves the society's size and composition untouched. Keeping the rates separate is therefore worth it, but it is one meaningful knob ($r$) plus an overall scale — not two independent parameters.

### 2.5 Feasibility, and a counter-intuitive sign

Coexistence requires

$$
(1-a)\,\lambda\,\mu_P > f\,\mu_S .
$$

**Raising producer mortality widens the scrounging niche.** $\mu_P$ sets the standing resource level ($\varphi^\ast$ rises with it) while $P^\ast$ stays pinned, so each surviving producer finds more and has more surplus to share.

⚠️ *Treat this as the result most likely to be an artefact.* It follows from $P^\ast$ being donor-controlled by the resource equation. It would change if producers also depressed the resource through handling time, or if $\lambda\varphi$ were logistic (see §4).

### 2.6 Stability

The trace at the interior point is **exactly**

$$
\operatorname{tr} J^\ast = -\frac{S^\ast\mu_S}{1+S^\ast} < 0
$$

(verified symbolically), so the equilibrium can never be a pure repeller. Full stability needs Routh–Hurwitz on $m^3 + c_1m^2 + c_2m + c_3$: $c_1, c_3 > 0$ and $c_1c_2 > c_3$. A scan of **1687 feasible parameter sets found 0 violations**.

**The coexistence point is asymptotically stable wherever it exists: no Hopf, no limit cycle, no bistability.** Spectra are always one negative real eigenvalue plus a weakly damped complex pair — a stable focus.

$f=1$, $a=0.4$, $\lambda=4$:

| $\mu_P$ | $\mu_S$ | $r$ | $\varphi^\ast$ | $P^\ast$ | $S^\ast$ | $q^\ast$ | eigenvalues |
|---|---|---|---|---|---|---|---|
| 0.2 | 0.2 | 1.00 | 0.3750 | 4 | 3.5 | 0.4667 | $-0.0197 \pm 0.8960i$, $-0.1162$ |
| 0.4 | 0.2 | 2.00 | 0.8750 | 4 | 9.5 | 0.7037 | $-0.0116 \pm 1.2670i$, $-0.1578$ |
| 0.2 | 0.4 | 0.50 | 0.2500 | 4 | 0.5 | 0.1111 | $-0.0337 \pm 0.8988i$, $-0.0659$ |
| 0.6 | 0.1 | 6.00 | 1.4375 | 4 | 33.5 | 0.8933 | $-0.0021 \pm 1.5499i$, $-0.0930$ |
| 0.1 | 0.6 | 0.17 | — | — | — | — | infeasible |

### 2.7 What happened to the first integral

$H$ is no longer conserved, but it fails in a structured way:

$$
\frac{\mathrm{d}H}{\mathrm{d}t} = \mu_S(aS+1) - \mu_P(1-a)P ,
$$

a *linear* function of $(P,S)$ that vanishes precisely on the equilibrium condition of §2.3. Mortality does not perturb Model A's conservative orbits randomly — it adds a drift transverse to the level curves of $H$, inward on one side of that line and outward on the other. **This is the mechanism that turns Model A's one-way slide into a spiral**, and the sign of $\mathrm{d}H/\mathrm{d}t$ decides which way it winds.

### 2.8 Invading an all-producer world: average over the cycle

On the face $S=0$ the system is exactly Lotka–Volterra,

$$
\frac{\mathrm{d}\varphi}{\mathrm{d}t} = (\lambda - fP)\varphi, \qquad
\frac{\mathrm{d}P}{\mathrm{d}t} = P(f\varphi - \mu_P),
$$

a neutral centre at $(\mu_P/f, \lambda/f)$ surrounded by closed orbits. **An all-producer society does not sit still — it cycles.** So the invasion criterion must be a time-average over a cycle, not a local eigenvalue.

Per-capita scrounger growth on the face is $fP\varphi(1-a) - \mu_S$, so we need $\langle \varphi P\rangle$. On any closed orbit $\langle \mathrm{d}\varphi/\mathrm{d}t\rangle = 0$ gives $\langle\varphi P\rangle = \lambda\langle\varphi\rangle/f$, and $\langle \mathrm{d}\ln P/\mathrm{d}t\rangle = 0$ gives $\langle\varphi\rangle = \mu_P/f$. Hence

$$
\langle \varphi P \rangle = \frac{\lambda\mu_P}{f^2}, \qquad
\langle s \rangle = \frac{(1-a)\lambda\mu_P}{f} - \mu_S ,
$$

which is **exactly** the feasibility condition of §2.5 and exactly the local eigenvalue at the centre. It holds on *every* cycle: the amplitude of the producer–resource oscillation does not affect whether scroungers can get in. Confirmed numerically on a large-amplitude cycle ($\lambda=4,\mu_P=0.2$): $\langle\varphi P\rangle = 0.80033$ against a predicted $0.8$; invasion exponent $-0.41980$ against $-0.42$.

The transition at $(1-a)\lambda\mu_P = f\mu_S$ is a **transcritical exchange of stability** — the dynamical version of the note's opening claim that all-producer populations are invadable, but now made conditional on resource renewal rather than automatic.

## 3. Model C — the fast-switching "blob"

The limit of interest: the population is a single mass $N$, and every individual can re-choose its strategy at any instant, for free.

### 3.1 The reduction

Free instantaneous switching means the composition is always at indifference, so $q$ ceases to be a state variable and becomes a function of $N$:

$$
q^\ast(N) = 1 - a - \frac{1}{N} .
$$

Substituting back, $1 + S = N(1-a)$ and everything simplifies hard:

$$
\boxed{\ P(N) = aN + 1, \qquad i(N,\varphi) = f\varphi\left(a + \frac{1}{N}\right)\ }
$$

(verified symbolically: at $q^\ast(N)$ the two intakes are equal, $i_p = i_s = i$).

**Validity.** $q^\ast \ge 0$ needs $N \ge N_c := 1/(1-a)$. Below $N_c$ the group is too small for pooling to beat self-feeding — $i_p > i_s$ for every $q$ — and everyone produces. The two branches meet continuously (with a kink) at $N_c$:

$$
P(N) = \min\big(N,\; aN + 1\big).
$$

### 3.2 The 2-D system

The group's total intake is just its producers' total find rate $f\varphi P$ — sharing moves food around inside the group but does not create any. So the whole model is

$$
\frac{\mathrm{d}N}{\mathrm{d}t} = f\varphi\, P(N) - \mu N, \qquad
\frac{\mathrm{d}\varphi}{\mathrm{d}t} = \big(\lambda - f P(N)\big)\varphi ,
$$

and **the entire difference between a scrounging society and an all-producer one is the function $P(N)$**:

| world | $P(N)$ | $\mathrm{d}P/\mathrm{d}N$ |
|---|---|---|
| all-producer | $N$ | $1$ |
| scrounging blob | $aN + 1$ | $a < 1$ |

The resource cannot tell the difference between a society of 4 producers and a society of 7.5 people of whom 4 produce.

### 3.3 Equilibria and stability

| | all-producer | scrounging blob |
|---|---|---|
| $N^\ast$ | $\lambda/f$ | $(\lambda - f)/(af)$ |
| $\varphi^\ast$ | $\mu/f$ | $\mu(\lambda-f)/(af\lambda)$ |
| $\operatorname{tr}$ | $0$ | $-\mu f/\lambda$ |
| $\det$ | $\lambda\mu$ | $\mu(\lambda - f)$ |
| eigenvalues | $\pm i\sqrt{\lambda\mu}$ | complex pair, $\operatorname{Re} < 0$ |
| character | **neutral centre** | **stable focus** |

Two consistency checks worth noting: the blob equilibrium coincides *exactly* with Model B's coexistence point at $\mu_P = \mu_S$; and the blob equilibrium sits above $N_c$ precisely when $(1-a)\lambda > f$, Model B's feasibility condition.

Both ratios are the **same factor**:

$$
\frac{N^\ast_{\text{scr}}}{N^\ast_{\text{prod}}} = \frac{\varphi^\ast_{\text{scr}}}{\varphi^\ast_{\text{prod}}} = \frac{1 - f/\lambda}{a} \;>\; 1 \iff (1-a)\lambda > f .
$$

At $f=1, a=0.4, \lambda=4, \mu=0.2$: $N^\ast$ goes $4 \to 7.5$ and $\varphi^\ast$ goes $0.2 \to 0.375$, a factor $1.875$ in both. Per-capita footprint $fP/N$ falls from $f = 1$ to $f(a + 1/N) = 0.533$; per-capita standing resource $\varphi^\ast/N^\ast = \mu/\lambda$ is *identical* in both worlds.

## 4. Model C′ — logistic resource, where depletion means something

With exponential resource growth, $\varphi$ has no ceiling and "depletion" has no scale — only ratios are meaningful. Give the resource a carrying capacity:

$$
\frac{\mathrm{d}\varphi}{\mathrm{d}t} = \lambda\varphi\left(1 - \frac{\varphi}{K}\right) - fP(N)\varphi ,
$$

and $\varphi^\ast/K$ — the fraction of the pristine stock left standing — becomes an honest depletion measure.

**All-producer.** $\varphi^\ast = \mu/f$ (unchanged by $K$), $N^\ast = \dfrac{\lambda(Kf-\mu)}{Kf^2}$.

**Blob.** With $u = aN+1$, the equilibrium conditions $f\varphi u = \mu N$ and $\varphi = K(1 - fu/\lambda)$ give a quadratic

$$
\frac{af^2K}{\lambda}u^2 - (afK - \mu)u - \mu = 0,
\qquad
N^\ast = \frac{u^\ast-1}{a},
\qquad
\varphi^\ast = K\left(1 - \frac{fu^\ast}{\lambda}\right),
$$

taking the positive root. (`sympy` returns an equivalent but much uglier closed form; the quadratic in $u$ is the reproducible version.)

At $f=1, a=0.4, \lambda=4, \mu=0.2, K=1$:

| world | $N^\ast$ | $\varphi^\ast$ | $\varphi^\ast/K$ | $q^\ast$ | $fP/N$ | eigenvalues |
|---|---|---|---|---|---|---|
| all-producer | 3.200 | 0.200 | **20.0%** | 0 | 1.000 | $-0.400 \pm 0.693i$ (spiral) |
| scrounging | 4.330 | 0.317 | **31.7%** | 0.369 | 0.631 | $-0.568, -0.773$ (node) |

**1.35× the population on 1.59× the standing resource.** And note the qualitative change in stability: with a logistic resource the all-producer world is *already* self-damping (a stable spiral), and scrounging damps it enough to kill the oscillation outright — the spiral becomes a node.

## 5. The buffer mechanism

This is the conceptual core, and it is worth stating precisely because the obvious phrasings of it are wrong.

**Scrounging does not reduce the harvest.** At equilibrium the resource pins total harvest pressure at $fP^\ast = \lambda$ (exponential) or $\lambda(1 - \varphi^\ast/K)$ (logistic), in *both* worlds. A scrounging society harvests just as hard as an all-producer one — harder in absolute terms, in fact, because it does so from a larger standing stock.

**What scrounging changes is the exchange rate between population and harvest pressure.** Because $P(N) = aN + 1$,

$$
\frac{\partial(\text{harvest pressure})}{\partial(\text{population})} = f\frac{\mathrm{d}P}{\mathrm{d}N} = fa \quad\text{instead of}\quad f .
$$

A fraction $(1-a)$ of every additional person is absorbed into the scrounger class and costs the resource **nothing**. Equivalently, the same harvest supports

$$
N^\ast = \frac{P^\ast - 1}{a} \quad\text{instead of}\quad N^\ast = P^\ast .
$$

The buffer's standing size is $S^\ast = N^\ast(1-a) - 1$.

**The dynamic version is the stronger claim.** When $N$ overshoots, the surplus population goes into *scrounging* rather than producing, so harvest pressure does not overshoot with it. The scrounger class absorbs population fluctuations without transmitting them to the resource. Quantitatively:

- Exponential resource: the all-producer world is a **neutral oscillator** — it never settles, and returns to the *same* resource minimum every cycle, forever. In simulation the all-producer minimum is $\varphi = 0.000629$ in *every* window from $t=0$ to $t=4000$, while the scrounging world hits $0.000740$ once during its initial overshoot and thereafter never drops below $0.3655$, settling at $0.375$. Scrounging supplies damping at rate $\mu f/(2\lambda)$.
- Logistic resource: scrounging removes the oscillation entirely (spiral → node).

### What this does *not* show

⚠️ **Scrounging does not make the first crash shallower.** From the same initial condition both worlds draw the resource down comparably during the initial overshoot ($0.000629$ vs $0.000740$) — the scrounging world overshoots to $N \approx 15.7$ before settling, and that overshoot costs a comparable dip. Peak populations are $7.43$ (all-producer) vs $15.74$ (scrounging).

**The conservation argument is about recurrence and steady state, not about the worst case.** If you want a worst-case claim you need a stochastic version where the recurring minimum is what generates extinction risk — which is exactly where the recurrence argument bites, since an all-producer society revisits its minimum indefinitely while a scrounging one passes through once.

## 6. The two optima disagree

Scan $a$ in Model C′ ($f=1,\lambda=4,\mu=0.2,K=1$):

| $a$ | $N^\ast$ | $\varphi^\ast/K$ | $q^\ast$ |
|---|---|---|---|
| $\to 0$ | 3.750 | 0.750 | → 0.733 |
| 0.02 | 3.939 | 0.730 | 0.726 |
| 0.05 | 4.222 | 0.697 | 0.713 |
| 0.10 | 4.641 | 0.634 | 0.685 |
| 0.14 | 4.874 | 0.579 | 0.655 |
| 0.17 | 4.970 | 0.539 | 0.629 |
| **0.20** | **5.000** | 0.500 | 0.600 |
| 0.25 | 4.932 | 0.442 | 0.547 |
| 0.30 | 4.768 | 0.392 | 0.490 |
| 0.40 | 4.330 | 0.317 | 0.369 |
| 0.50 | 3.887 | 0.264 | 0.243 |
| 0.60 | 3.495 | 0.226 | 0.114 |
| 0.6875 | 3.200 | — | 0 (boundary, $N^\ast = N_c$) |

Two things fall out.

**(i) Population has an interior optimum at $a = 0.2$ exactly.** Writing the equilibrium relation as $F(a,N)=0$, the maximum needs $F_a = 0$, i.e. $N = (\lambda/2 - f)/(af)$; substituting back gives the closed form

$$
a_\text{opt} = \frac{2\mu(\lambda-2f)}{f\lambda K},
\qquad
N^\ast_\text{max} = \frac{\lambda K}{4\mu},
\qquad
\varphi^\ast = \frac{K}{2}.
$$

At the optimum $aN^\ast+1 = \lambda/(2f)$, so $fP^\ast = \lambda/2$ and the stock sits at exactly half of carrying capacity: **the population-maximising finder's share is precisely the one that holds the resource at maximum sustainable yield**, harvest $\lambda K/4$. At the baseline parameters $a_\text{opt} = 0.2$, $N^\ast = 5$, $\varphi^\ast/K = 0.5$. (An earlier golden-section search reported $a \approx 0.195$, $N^\ast = 4.9992$; the maximum is quadratic and flat enough that a double-precision search wanders — use the closed form.) The finder's share is a genuine trade-off, not something to minimise. Too large and pooling stops paying — at $a = 0.6875$ the scrounger class vanishes entirely and the blob merges back into the all-producer world at $N^\ast = N_c = 3.2$. Too small and the finder cannot retain enough to keep producing worthwhile, so the producer core — and with it the whole group's intake — shrinks toward $N^\ast \to fK(1-f/\lambda)/\mu = 3.75$.

**(ii) $\varphi^\ast/K$ falls monotonically in $a$ across the entire feasible range.** The resource-sparing optimum is $a \to 0$, giving $\varphi^\ast/K \to 1 - f/\lambda = 0.75$.

$$
\underbrace{a = 0.2}_{\text{max population: } N^\ast=5.00,\ \varphi^\ast/K=0.50}
\qquad\ne\qquad
\underbrace{a \to 0}_{\text{max conservation: } N^\ast=3.75,\ \varphi^\ast/K=0.75}
$$

**Both still beat the all-producer world on both counts** ($N^\ast = 3.2$, $\varphi^\ast/K = 0.20$) — so the case for *some* scrounging is unambiguous. The disagreement is about *how much*. A society tuned to maximise its own numbers leaves exactly half the resource standing; one tuned to spare the resource carries 25% fewer people. There is no $a$ that does both, and the gap between them is the interesting object: this is a genuine, endogenous conflict between group size and resource conservation, generated purely by the sharing rule, with no external ecological cost imposed anywhere in the model.

Note also that this conflict is invisible in the exponential model, where $N^\ast$ and $\varphi^\ast$ move by the *same* factor $(1-f/\lambda)/a$ and both are maximised by $a \to 0$. **A carrying capacity is required for the two objectives to separate**, which is the main reason Model C′ earns its place.

## 7. Simulations needed to validate the properties

Each entry: what to run, what to measure, what it should show, and how it can mislead you.

### 7.1 Model A — first integral and collapse

- **Run.** RK4, $\mathrm{d}t = 10^{-3}$, $T = 400$, from $(\varphi,P,S) = (1, 0.1, 0.05)$, $f=1,a=0.4,\lambda=1$.
- **Measure.** $H = (1-a)P - aS - \ln S$ along the trajectory; final $(P,S)$; $q_\infty$.
- **Expect.** $H$ constant to integration error ($3.03573$ throughout); $\varphi \to 0$ super-exponentially once $P > \lambda/f$; $P, S$ converging to finite limits; $q_\infty < 1-a$ strictly.
- **Also run.** A $\lambda$ sweep ($0.5 \to 8$) to show $q_\infty \to 1-a$ from below as resource-time grows.
- **Pitfall.** $\varphi$ underflows to denormals of order $10^{-322}$ by $t \approx 200$. Harmless here — the populations have already frozen — but do not read the underflow as a numerical failure, and do not use $\varphi$ in a relative-error convergence test.

### 7.2 Model B — Routh–Hurwitz over the feasible region

- **Run.** No integration. Symbolically form $c_1, c_2, c_3$ of the characteristic polynomial at the interior equilibrium, then evaluate over a grid: $\lambda \in \{0.5,1,2,4,8,20,50\}$, $a \in \{0.05,\dots,0.95\}$, $\mu_P, \mu_S \in \{0.02,\dots,3\}$, $f \in \{0.5,1,3\}$, skipping sets that violate $(1-a)\lambda\mu_P > f\mu_S$.
- **Expect.** $c_1, c_3 > 0$ and $c_1c_2 > c_3$ everywhere — 1687 feasible sets, 0 violations.
- **Pitfall.** `Matrix.charpoly()` defaults to a generator named `lambda`, which **silently collides** with a symbol called `lambda`, producing a degree-0 polynomial and one coefficient instead of four. Always pass an explicit generator: `J.charpoly(m)`.

### 7.3 Model B — invasion averaged over Lotka–Volterra cycles

- **Run.** Integrate the $S = 0$ face only ($\varphi, P$), from a strongly off-equilibrium start (e.g. $(0.5, 2.0)$ with $\lambda=4,\mu_P=0.2$), $T = 4000$, $\mathrm{d}t = 2\times10^{-3}$, accumulating $\int \varphi P\,\mathrm{d}t$.
- **Measure.** $\langle\varphi P\rangle = \frac{1}{T}\int \varphi P\,\mathrm{d}t$, and the implied invasion exponent $(1-a)\langle\varphi P\rangle - \mu_S$.
- **Expect.** $\langle\varphi P\rangle \to \lambda\mu_P/f^2$ *regardless of cycle amplitude* — got $0.80033$ vs $0.8$; exponent $-0.41980$ vs $-0.42$.
- **Pitfall.** Integrate the face with $S$ held at exactly 0, not a small seed. A seed grows or decays and contaminates the average with its own feedback. Averaging error falls only as $1/T$ (one cycle's worth), so use many periods.

### 7.4 Model C — validating the fast-switching limit ⚠️

This is the one that is easy to get wrong. Add imitation at finite rate $\kappa$ to Model B:

$$
\frac{\mathrm{d}P}{\mathrm{d}t} = P(i_p - \mu) + \kappa\frac{PS}{N}(i_p - i_s), \qquad
\frac{\mathrm{d}S}{\mathrm{d}t} = S(i_s - \mu) - \kappa\frac{PS}{N}(i_p - i_s),
$$

which conserves $N$ under switching, and check $\kappa \to \infty$ recovers the blob.

- **The right measure: the slaving gap.** $\sup_t |q(t) - q^\ast(N(t))|$, started *on* the slow manifold ($q(0) = q^\ast(N(0))$ exactly, e.g. $N_0 = 6$, $\varphi_0 = 0.375$), measured over $t \in [5, 120]$ so no initial layer contaminates it.
- **Expect.** Asymptotic $1/\kappa$ decay:

  | $\kappa$ | 1 | 3 | 10 | 30 | 100 | 300 |
  |---|---|---|---|---|---|---|
  | $\sup\lvert q-q^\ast\rvert$ | 1.41e-2 | 1.44e-2 | 1.08e-2 | 5.49e-3 | 1.97e-3 | 6.91e-4 |
  | ratio to previous | — | 0.98 | 1.34 | 1.96 | 2.79 | 2.85 |

  The ratio approaches the $\kappa$ ratio ($\approx 3$) only for $\kappa \gtrsim 30$. Below that it **saturates**: switching is no faster than birth and death, there is no timescale separation, and the blob is simply not the right reduction. Report the limit with that condition attached.
- **Two ways this test fails silently.**
  1. **Comparing endpoints proves nothing.** The equilibrium is identical for *every* $\kappa > 0$, because indifference is exactly where the switching flow vanishes. Any $\kappa$, even 0.3, gives agreement to $10^{-8}$ at $t = 300$.
  2. **Comparing whole trajectories is misleading.** Damping is weak ($\mu f/2\lambda = 0.025$), so tiny path differences appear as phase drift growing over hundreds of time units — $\sup|N - N_{\text{blob}}|$ stays at $O(1)$ and does *not* decrease cleanly with $\kappa$. That is a property of the system, not an error in the reduction.
- **Numerical note.** Use $\mathrm{d}t \le \min(2\times10^{-4},\ 0.02/\kappa)$; the switching term stiffens with $\kappa$.

### 7.5 Model C — the buffer claim

- **Run.** Both worlds from the *same* initial condition ($N=2, \varphi=0.6$), $T = 4000$, $\mathrm{d}t = 10^{-3}$, with $P(N) = \min(N, aN+1)$ vs $P(N) = N$ as the only difference.
- **Measure.** $\min \varphi$ **windowed** — $[0,200], [200,1000], [1000,2000], [2000,4000]$ — not globally. Also peak $N$ and the settled $(N^\ast, \varphi^\ast)$.
- **Expect.** All-producer: the same minimum $0.000629$ in every window (a conservative cycle recurs exactly). Scrounging: $0.000740$ in the first window, then $\ge 0.3655$, settling at $0.375$.
- **Pitfall.** A *global* $\min\varphi$ over the whole run shows $0.000629$ vs $0.000740$ and appears to refute the thesis. The windowing is what carries the argument; report it that way or the claim is overstated.

### 7.6 Model C′ — the two optima

- **Run.** No integration needed: solve the equilibrium quadratic for a grid of $a$. Solve it in $N$, not in $u = aN+1$: $u \to 1$ as $a \to 0$, so recovering $N = (u-1)/a$ cancels catastrophically in exactly the limit that matters.
- **Measure.** $N^\ast(a)$ and $\varphi^\ast(a)/K$ on the same grid, plus the feasibility boundary where $q^\ast = 0$.
- **Expect.** $N^\ast$ peaked at $a = 0.2$ with $N^\ast = 5$; $\varphi^\ast/K$ monotone decreasing; boundary at $a = 0.6875$ where $N^\ast = N_c = 3.2$ meets the all-producer solution.
- **Pitfall.** Two of them. The quadratic has two roots; select the one with $N^\ast > 0$, $\varphi^\ast > 0$ **and** $q^\ast(N^\ast) \ge 0$. Points failing the last condition are not "infeasible" — they are in the all-producer regime and must be evaluated with $P(N) = N$ instead. And **do not locate the optimum numerically**: $N^\ast(a_\text{opt} \pm 10^{-4})$ differs from $N^\ast_\text{max}$ by $\sim 10^{-9}$, so a golden-section search in double precision returns a spurious answer. Use the closed form and treat the search as a sanity check only.

### 7.7 Cross-model consistency checks

Cheap, and they caught real errors:

- Model B at $\mu_P = \mu_S = \mu$ must reproduce Model C's equilibrium exactly: $N^\ast = (\lambda-f)/(af)$, $\varphi^\ast = \mu(\lambda-f)/(af\lambda)$. ✔
- Model B's coexistence condition must be *identically* Vickery's $q^\ast = 1-a-1/N$ at finite $N$ (symbolic residual exactly 0). ✔
- Model C's regime boundary $N^\ast > N_c$ must coincide with Model B's feasibility $(1-a)\lambda > f$. ✔
- Model A's $\varphi = 0$ plane must be invariant and pointwise stationary. ✔

## 8. Caveats and open threads

1. **No strategy switching in Models A/B.** $S = 0$ is invariant there, so composition changes only through differential births and deaths. Model C is the opposite extreme (instantaneous switching). The imitation dynamic at finite $\kappa$ in §7.4 interpolates and is the natural place to look for anything the two extremes miss.
2. **Donor-controlled resource.** $P^\ast = \lambda/f$ is pinned by the resource equation alone, which drives the counter-intuitive sign in §2.5. Handling time (a Holling type-II functional response) would break the pinning and is the first thing to test if that result matters.
3. **The exponential resource hides the interesting conflict.** §6 exists only because of $K$. Any claim about "preventing depletion" needs a carrying capacity to be meaningful at all.
4. **The buffer argument is about recurrence, not worst case** (§5). Making it a survival claim requires demographic stochasticity.
5. **$1 + S$ vs $1 + Nq$.** The sharing denominator is inherited from [[@vickeryProducersScroungersGroup1991]] as a headcount with a claim on the find. In continuous population terms this is an approximation; a mechanistic derivation of the share denominator would be worth doing before pushing the behaviour at small $N$, where the $+1$ dominates, too hard.
6. **Not tested:** spatial structure, group-size effects on $f$, resource heterogeneity, or any cost of scrounging beyond $\mu_S$.

## Appendix: reference results for regression testing

Baseline $f = 1$, $a = 0.4$, $\lambda = 4$, $\mu = \mu_P = \mu_S = 0.2$, $K = 1$.

| Quantity | Value |
|---|---|
| Model A, $H$ along trajectory ($\lambda=1$) | 3.03573 (constant) |
| Model A, $q_\infty$ ($\lambda = 1$) | 0.11600 |
| Model B, coexistence | $(\varphi,P,S) = (0.375, 4, 3.5)$, $q^\ast = 0.4667$ |
| Model B, eigenvalues there | $-0.0197 \pm 0.8960i$, $-0.1162$ |
| Model B, Routh–Hurwitz scan | 1687 feasible, 0 violations |
| Model B, $\langle\varphi P\rangle$ on LV cycle | 0.80033 (predicted 0.8) |
| Model C, all-producer | $N^\ast = 4$, $\varphi^\ast = 0.2$, $\pm 0.8944i$ |
| Model C, blob | $N^\ast = 7.5$, $\varphi^\ast = 0.375$, trace $-0.05$ |
| Model C′, all-producer | $N^\ast = 3.2$, $\varphi^\ast/K = 0.200$ |
| Model C′, blob | $N^\ast = 4.3301$, $\varphi^\ast/K = 0.3170$, $q^\ast = 0.3691$ |
| Model C′, population optimum | $a = 0.2$, $N^\ast = 5$ (both exact) |
| Model C′, feasibility boundary | $a = 0.6875$ |
