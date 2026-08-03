# Extensions: many goods, and heterogeneous endowments

Design note for the next two models, ahead of the enforcement work. Companion to
[[producer-scrounger-models]]. Everything marked ✔ below has been checked
symbolically already (scratch `sympy`, results quoted inline); everything else is
a claim to be established.

Two proposed extensions:

- **D — many goods.** Each agent is a producer or a scrounger *per channel*, so
  strategy is a vector, and specialisation ("produce good 1, scrounge 2…M")
  becomes available.
- **E — heterogeneous $f$.** The finding rate is an individual endowment
  $f_i \sim G$ rather than a population constant, so who produces is
  endogenous.

## 0. The two headline results, up front

**D on its own does almost nothing.** ✔ With additive fitness (goods as perfect
substitutes) and independent resources, the $M$-good model is *exactly* $M$
decoupled copies of Model C. Verified: each channel's equilibrium size is
$n_k^\ast = (\lambda_k - f_k)/(a_k f_k)$, its stock is
$\varphi_k^\ast = \mu n_k^\ast/\lambda_k$, and $N^\ast = \sum_k n_k^\ast$ — no
cross terms, even with a logistic resource. There is nothing to specialise
*about*, because sharing provably creates nothing: total intake $\equiv$ total
production, channel by channel (✔ symbolically).

That is worth knowing rather than discouraging: it identifies precisely what has
to be added to get an economy, namely **complementarity in consumption**. Under a
Cobb–Douglas or CES aggregator, a specialist in autarky has *zero* fitness
(Cobb–Douglas with all $\beta_k > 0$), so the sharing pool is not a convenience —
it is the only thing that makes specialisation survivable. Sharing then genuinely
creates fitness rather than merely moving food, which is the formal version of the
note's claim that scroungers "function as a form of currency". §2.

**E reverses the population half of the buffer result.** ✔ Heterogeneity produces
the sorting the note anticipated — high-$f$ agents produce, low-$f$ agents
scrounge, as a *theorem* (§3.1) — and inflates the scrounger class: with a Pareto
endowment distribution at fixed mean, $q^\ast$ rises from $0.55$ (near-homogeneous)
to $0.78$ as the tail heavies. But equilibrium population *falls*, $17.5 \to 13.3$,
because the resource pins total producing capacity $\Phi^\ast = \lambda$, and a
society whose producers are drawn from the top tail needs fewer bodies to exert
that same pressure. Under a donor-controlled resource, efficiency is bad for
population size.

This is the same suspect mechanism as caveat §8.2 of the report (raising $\mu_P$
widens the scrounging niche), arrived at independently. **E is therefore the
cheapest available stress test of the model's most questionable feature**, and the
first thing to do once E exists is re-run it with a Holling type-II response and
see which of the two signs survives.

## 1. Model D — the formalism

### 1.1 Effort budgets, and a mechanistic share denominator

Vickery's producer/scrounger dichotomy is really about *attention*: you cannot
scan the ground for food and scan your neighbours for finds at the same time. With
$M$ goods that generalises to a time budget over $2M$ activities. Agent $i$
chooses $t^p_{ik}, t^s_{ik} \ge 0$ with

$$\sum_{k=1}^{M}\left(t^p_{ik} + t^s_{ik}\right) = 1 ,$$

and the population aggregates are $T^p_k = \sum_i t^p_{ik}$ (with capacity
$\Phi^p_k = \sum_i f_{ik} t^p_{ik}$) and $T^s_k = \sum_i t^s_{ik}$.

This forces a cleaner derivation of the sharing denominator than the inherited
$1+S$ — which is open thread §8.5 of the report, now closed rather than deferred.
Take a find in channel $k$: the finder claims it, and each other agent claims it
with probability proportional to its scanning effort in $k$, so the expected
number of claimants is $1 + T^s_k$. Hence

$$
w^p_k(f_i) = f_{ik}\varphi_k\left(a_k + \frac{1-a_k}{1+T^s_k}\right),
\qquad
w^s_k = \varphi_k\,\frac{(1-a_k)\,\Phi^p_k}{1+T^s_k},
$$

per unit of effort. At $M=1$ with pure strategies ($t^p=1$ or $t^s=1$) and
$f_i \equiv f$ these are exactly $i_p$ and $i_s$. ✔

**Note the asymmetry, because everything in §3 comes from it:** $w^p$ is
proportional to the agent's *own* endowment; $w^s$ is independent of it, depending
only on the aggregate capacity of the producers.

### 1.2 What reduces, and how

Two structural results, both verified:

**Within a channel, Model C reappears with $N \to n_k$.** ✔ Setting
$w^p_k = w^s_k$ with $n_k = T^p_k + T^s_k$ gives
$T^p_k = a_k n_k + 1$, $T^s_k = (1-a_k)n_k - 1$, and a common per-effort payoff

$$w_k = f_k\varphi_k\left(a_k + \frac{1}{n_k}\right),$$

which is Model C's $i(N,\varphi)$ with $N$ replaced by the effort mass in that
channel. So channel $k$ has its own critical size $n_k \ge 1/(1-a_k)$ below which
it is all-producer, its own $q^\ast_k = 1 - a_k - 1/n_k$, and its own kink.

**Across channels, the equilibrium is a wage.** All active channels equalise,
$w_k = w$ for every $k$, and the total is
$\dot N = N(w - \mu)$ ✔ — so at demographic equilibrium $w^\ast = \mu$ exactly.
The equalised wage is pinned by subsistence, and the allocation is a
Fretwell–Lucas ideal free distribution over channels with a Vickery game running
inside each one. Since $w_k$ is decreasing in $n_k$, the distribution is stable.

The reason D collapses to $M$ copies is now visible: the budget constraint
$\sum_k n_k = N$ never *binds*, because $N$ is free to grow. The multi-good
structure is real on the behavioural timescale and erased by demography. So:

| regime | is D interesting? |
|---|---|
| $N$ fixed (short run, allocation only) | **yes** — genuine IFD-over-channels problem |
| demographic equilibrium, additive fitness | no — $M$ decoupled copies ✔ |
| demographic equilibrium, complementary fitness | **yes** — §2 |
| demographic equilibrium, heterogeneous endowments | **yes** — §4 |

## 2. Complementarity: the part that makes it an economy

Replace "fitness = total food" with a consumption aggregator over the bundle
$c_{i} = (c_{i1},\dots,c_{iM})$, CES with substitution parameter $\rho$:

$$u_i = \Big(\textstyle\sum_k \beta_k c_{ik}^{\rho}\Big)^{1/\rho},
\qquad \rho \to 0 \text{ = Cobb–Douglas},\quad \rho<0 \text{ = complements}.$$

Two results make this tractable rather than a mess:

**Lemma (mode/allocation separability).** ✔ Own consumption in channel $k$ is
$c_{ik} = w^p_k(f_i)\,t^p_{ik} + w^s_k\,t^s_{ik}$ — *linear* in the split, with
slope $w^p_k(f_i) - w^s_k$. So for **any** monotone aggregator, all of channel
$k$'s effort goes to whichever mode pays more, and the mode choice is
$f_{ik} \gtrless f^\dagger_k$ against a per-channel threshold. The aggregator only
influences *how much* effort goes to channel $k$, never *which mode*.

**CES allocation.** ✔ With $\theta_{ik} = \max(w^p_k(f_i), w^s_k)$, the optimal
channel shares are

$$t_{ik} \;\propto\; \big(\beta_k\,\theta_{ik}^{\rho}\big)^{1/(1-\rho)} ,$$

verified against the first-order condition to machine precision for
$\rho \in \{-3,-1,-0.3,0.01,0.5,0.9\}$. Cobb–Douglas is the knife-edge where
$\theta$ drops out and $t_{ik} = \beta_k$ — effort shares equal taste shares,
regardless of ability. Either side of it:

| $\rho$ | goods are | effort goes | specialisation |
|---|---|---|---|
| $\rho > 0$ | substitutes | to your strong channels | amplified by ability spread |
| $\rho = 0$ | Cobb–Douglas | by taste shares only | ability-neutral |
| $\rho < 0$ | complements | *toward your weak channels* | damped; hedging |

So $\rho$ is a single interpretable knob for "does ability heterogeneity translate
into division of labour or into hedging" — worth a figure on its own.

The important consequence: with $\rho \ne 1$ the group's aggregate fitness is no
longer total food, so **redistribution creates fitness**. Under Cobb–Douglas a
specialist in autarky scores zero. The scrounging pool is what converts
specialised production into diversified consumption, and the size of that gain
(measure it as $\sum_i u_i$ against the autarky benchmark and against an
all-producer generalist world) is the quantity that makes the whole extension
worth doing. Expect an interior optimum in $M$: more goods means more gains from
trade, but a fixed attention budget spread thinner over channels, each of which
needs $n_k \ge 1/(1-a_k)$ to pool at all. **That is a bound on the size of economy
a bounded-attention agent can participate in** — the most interesting thing this
model could plausibly produce.

## 3. Model E — heterogeneous endowments

### 3.1 Sorting is a theorem, not an assumption

From the asymmetry in §1.1: producer payoff rises in own $f$, scrounger payoff
does not. Single crossing, therefore a **threshold** $f^\dagger$ with everyone
above producing and everyone below scrounging. The note's intuition
("higher-frequency agents choose to produce") does not need to be assumed or
observed in simulation; it is forced.

Two things follow that are better than the homogeneous case:

- The equilibrium is **strict** for every agent except the marginal one, so it is
  a genuine sorting equilibrium rather than Vickery's knife-edge mixed ESS.
  Heterogeneity *regularises* the model.
- The feedback is negative and hence stable: too many producers $\Rightarrow$
  $\Phi_P\!\uparrow$, $S\!\downarrow$ $\Rightarrow$ $i_s\!\uparrow$ $\Rightarrow$
  $f^\dagger\!\uparrow$ $\Rightarrow$ fewer producers.

### 3.2 The dynamical-systems approach survives

This was the stated worry, and the answer is that it survives intact. The
dynamics only ever need two truncated moments of $G$:

$$S = N\,G(f^\dagger), \qquad \Phi_P = N\!\!\int_{f^\dagger}^{\infty}\! f\,\mathrm{d}G(f) ,$$

so the threshold condition $i_p(f^\dagger) = i_s$ becomes one scalar equation

$$f^\dagger\Big(a\big(1 + N G(f^\dagger)\big) + (1-a)\Big) = (1-a)\,N\!\!\int_{f^\dagger}^{\infty}\! f\,\mathrm{d}G ,$$

and the model is

$$\frac{\mathrm{d}N}{\mathrm{d}t} = \varphi\,\Phi_P(N) - \mu N,
\qquad
\frac{\mathrm{d}\varphi}{\mathrm{d}t} = \big(\lambda - \Phi_P(N)\big)\varphi .$$

**Identical in form to Model C with $fP(N) \to \Phi_P(N)$.** The whole of the
heterogeneity enters through one scalar function, and the buffer argument
generalises verbatim: the exchange rate between population and harvest pressure is
$\mathrm{d}\Phi_P/\mathrm{d}N$, which was $fa$ in the homogeneous blob. State stays
$(N,\varphi)$ with $f^\dagger$ slaved; only if switching is *slow* does $f^\dagger$
become a third state variable (the analogue of the $\kappa$ study in §7.4).

With $G$ uniform on $[0,1]$ the threshold is closed-form ✔:

$$f^\dagger(N) = \frac{\sqrt{N^2(1-a^2)+1}-1}{N(1+a)}
\;\xrightarrow[N\to\infty]{}\;\sqrt{\frac{1-a}{1+a}},$$

and since $q = G(f^\dagger) = f^\dagger$ here, the large-group scrounger fraction is
$\sqrt{(1-a)/(1+a)}$ against the homogeneous $1-a$ — at $a=0.4$, $0.655$ vs
$0.600$. Use uniform for the closed forms and Pareto (shape $\alpha$, mean fixed)
for the inequality sweep.

### 3.3 Numbers already in hand

$a = 0.4$, $\bar f = 0.5$, $\lambda = 4$, exponential resource. Homogeneous
reference: $N^\ast = 17.5$, $q^\ast = 0.543$.

| $\alpha$ (Pareto) | $f^\dagger$ | $q^\ast$ | $N^\ast$ | $\mathbb{E}[f \mid \text{produce}]$ |
|---|---|---|---|---|
| 1.5 | 0.463 | **0.784** | **13.34** | 1.389 |
| 2 | 0.463 | 0.708 | 14.80 | 0.925 |
| 3 | 0.470 | 0.644 | 15.93 | 0.706 |
| 5 | 0.480 | 0.600 | 16.65 | 0.601 |
| 10 | 0.490 | 0.570 | 17.11 | 0.544 |
| 50 | 0.498 | 0.548 | 17.43 | 0.508 |

$\alpha \to \infty$ recovers the homogeneous limit ($17.43 \to 17.5$,
$0.548 \to 0.543$) — that is the validation test, and it passes. ✔ Also
$\mathrm{d}\Phi_P/\mathrm{d}N \approx 0.286$ at $a = 0.4$ under uniform $G$ against
$\bar f a = 0.2$ homogeneous: the exchange rate *worsens* by the same selection
effect that shrinks $N^\ast$.

**Inequality of endowments expands the scrounger class and shrinks the
population.** Composition-wise the buffer thesis strengthens; population-wise it
inverts. Whether that inversion is real or is donor-control artefact is the
question E exists to answer.

### 3.4 One decision required

Is $f$ heritable? If births draw a fresh endowment from a fixed $G$ (an "endowment
lottery"), $G$ is a parameter and everything above holds. If $f$ is inherited,
high-$f$ agents out-reproduce, $G$ itself becomes a state (a transport equation in
$f$), and the population evolves toward the upper tail unless high $f$ carries a
cost. **Recommendation: non-heritable for D/E/F**, since it isolates the sorting
mechanism, with heritable $f$ as a separate eco-evolutionary model where the
interesting question is co-evolution of $G$ with the sharing norm $a$. Say if you
want that reversed — it changes what the model *is*, not just its parameters.

## 4. Model F — both at once: comparative advantage

Endowment *vectors* $\mathbf f_i = (f_{i1},\dots,f_{iM}) \sim G_M$, where the
correlation structure of $G_M$ is the generalist-vs-specialist knob (positively
correlated endowments = some agents just better at everything; negatively
correlated = everyone has a niche).

With additive fitness the structure is fully explicit: agent $i$ produces in
channel $\arg\max_k f_{ik}\beta_k$ where $\beta_k$ is the channel's producing
price, provided that beats the common scrounging wage $\bar w$; otherwise it
scrounges. **Endowment space partitions into $M$ cones plus a scrounging
region**, and the equilibrium is characterised by $M$ prices and one wage. Under
CES the cones become smooth regions and each agent produces in every channel where
$f_{ik} > f^\dagger_k$ — a *vector* of thresholds, one per good — while consuming
a diversified bundle.

That is exactly the target picture: **specialisation in production, diversification
in consumption, with the scrounging pool as the exchange mechanism.** It is also,
recognisably, a Roy model in which the outside-option sector's wage is a transfer
from the productive sectors set by a sharing norm $a$ — which is a framing worth
keeping, because it makes $a$ the redistribution parameter and puts the eventual
enforcement work in an obvious place.

## 5. Where this sits in the literature

Existing anchors: Vickery et al. (1991); Barnard & Sibly (1981) for the original
producer–scrounger game; Giraldeau & Caraco, *Social Foraging Theory* (2000) for
the canonical treatment of both PS games and patch allocation.

New connections the extensions buy:

- **Ideal free distribution** (Fretwell & Lucas 1969). D's cross-channel
  equalisation is an IFD, with a PS game inside each patch. The composite —
  IFD over channels × Vickery within channel — is the natural framing; worth a
  literature check on whether it has been done as such.
- **Phenotype-limited PS games.** E is the "unequal competitors" branch of the PS
  literature; the term to search is *phenotype-limited producer–scrounger*
  (Barta & Giraldeau, late 1990s, on dominance and tactic use — *verify the exact
  reference before citing*). The contribution here would be the sorting threshold
  in *closed form* plus its coupling to a dynamical resource, which the
  fixed-group-size literature cannot address.
- **The Roy model** (Roy 1951) and Ricardian comparative advantage for F. Sorting
  into occupations by comparative advantage, with the novelty that the outside
  option is endogenously funded by the productive sectors.
- **Gains from trade / division of labour.** Complementarity in §2 is Smith and
  Kremer's O-ring (1993) in a foraging setting; the autarky-scores-zero result is
  the sharpest version.
- **Hunter-gatherer food sharing** is the empirical anchor: tolerated theft
  (Blurton Jones 1987), Kaplan & Hill on sharing and specialisation, Gurven (2004)
  on the reciprocity/tolerated-theft debate. The multi-good version speaks to why
  sharing norms differ *by resource type* (widely shared big game vs privately
  held gathered plants) — that is a real, well-documented pattern and D predicts
  it via channel-specific $a_k$. Strongest available external validation target.
- **Risk pooling** (Winterhalder) is the obvious third extension: with
  complementary goods and stochastic finds, scrounging pools variance as well as
  bundling goods. Out of scope here; note it.

*Citations above are from memory; verify before they go in a document. Happy to
run a proper search.*

## 6. Plan

Staged so each stage is independently useful and validates against the last.

### Stage 1 — `goods.py`, Model D, additive (½ day)

1. Derive $w^p_k, w^s_k$ from the expected-claimants argument; assert reduction to
   $i_p, i_s$ at $M=1$. Closes report §8.5.
2. Within-channel reduction $T^p_k = a_k n_k + 1$, $w_k = f_k\varphi_k(a_k+1/n_k)$;
   assert against Model C. ✔ done in scratch, needs porting
3. $M$-channel equilibrium, exponential and logistic; assert decoupling and
   $N^\ast = \sum n_k^\ast$; assert $M=1$ reproduces C and C′ exactly. ✔
4. Jacobian: is the block structure block-diagonal (it should be, given
   decoupling), and does each block inherit C′'s spiral→node transition?
5. **Fixed-$N$ short-run allocation**, where the budget does bind: given $N$ and
   $\varphi_k$, solve the IFD $\sum_k n_k = N$, $w_k = w$. Show $n_k$ ordering
   tracks $f_k\varphi_k$, and find where channels go extinct ($n_k < 1/(1-a_k)$,
   i.e. a channel too small to pool → all-producer or abandoned).

Deliverable: the decoupling result plus the honest statement that additive D adds
nothing at demographic equilibrium. Do not skip this — it is what justifies §2.

### Stage 2 — `goods.py` §2, Model D′, CES (1 day)

6. Port the separability lemma and the CES allocation formula, with the
   FOC-residual assertions.
7. Aggregate fitness $\sum_i u_i$ for: autarky, all-producer generalists, and the
   sharing equilibrium. The gain from trade is the headline number.
8. Sweep $\rho$ through Cobb–Douglas, showing specialisation amplify/damp
   crossover. Figure.
9. Sweep $M$ at fixed attention budget for the interior optimum in number of
   goods, and locate the attention bound.
10. Channel-specific $a_k$: does the model reproduce "high-variance/high-value
    channels are shared more widely"?

### Stage 3 — `sort.py`, Model E (1 day)

11. Threshold equation; closed form for uniform $G$; assert the $\alpha\to\infty$
    Pareto limit returns $q^\ast = 1-a-1/N$. ✔ (passes in scratch)
12. $\Phi_P(N)$ and $\mathrm{d}\Phi_P/\mathrm{d}N$; equilibria under exponential
    *and* logistic resource. Under logistic the two optima in $a$ (report §6) must
    be recomputed — does the population optimum still sit exactly at MSY, or does
    heterogeneity break that coincidence? **This is the single most interesting
    open question in the plan**, since the MSY coincidence is the report's
    prettiest result and there is no obvious reason it should survive.
13. Inequality sweep (Pareto $\alpha$ at fixed mean, plus a Gini-style summary):
    $q^\ast$, $N^\ast$, $\varphi^\ast/K$, $\mathbb{E}[f\mid\text{produce}]$.
14. **Holling type-II stress test.** Re-run 12–13 with
    $\dot\varphi = \lambda\varphi(1-\varphi/K) - \Phi_P\varphi/(h+\varphi)$ and
    report which signs flip. Settles §8.2 as well as §3.3 above.
15. Slow switching: let $f^\dagger$ relax at rate $\kappa$ toward its indifference
    value, and check the $1/\kappa$ slaving gap as in report §7.4 — including the
    saturation caveat, which will recur.

### Stage 4 — Model F (1–2 days, numerical)

16. Bivariate endowments with a correlation parameter; solve the fixed point in
    $(\beta_k, \bar w)$ by iteration; verify the cone partition of endowment space.
    Figure: endowment plane coloured by realised role — this is the money figure
    for the specialisation story.
17. Correlation sweep: does negative endowment correlation (everyone has a niche)
    raise aggregate fitness relative to positive (a general elite)?
18. Consistency: $M=1$ must return Model E; $G_M$ degenerate must return Model D.

### Stage 5 — write-up

19. Extend `producer-scrounger-models.typ` with D/D′/E/F; extend the model table;
    extend the regression appendix. New figures into `figs.py` following existing
    conventions.

### Validation and pitfalls to plan for

- **Every stage needs its degenerate-limit assertion** ($M=1$; $G \to \delta$;
  $\rho \to 1$), in the style of report §7.7. Those checks caught real errors last
  time; they will again.
- **Root selection**, exactly as in report §7.6. The threshold quadratic has two
  roots and only one lies in $(f_{\min}, f_{\max})$; channels can be in the
  all-producer regime ($n_k < 1/(1-a_k)$) and must then be evaluated with
  $T^p_k = n_k$, not treated as infeasible.
- **Cancellation.** Recovering $n_k$ from $u_k = a_kn_k+1$ cancels catastrophically
  as $a_k \to 0$ — solve in $n_k$ directly (report §7.6 again).
- **`charpoly` generator collision** with a symbol named `lambda` (report §7.2);
  now with $\lambda_k$ subscripted there are more chances to trip it.
- **Truncated moments numerically.** For Pareto with $\alpha \le 1$ the mean
  diverges; keep $\alpha > 1$ and fix the mean when sweeping, or the "inequality"
  sweep silently becomes a "mean" sweep.
- **Don't over-read the fixed-$N$ results** as equilibrium claims — Stage 1.5 is a
  short-run object by construction.

## 7. Open decisions

1. **Heritable $f$?** Recommendation: no, for now (§3.4).
2. **$\rho$, or just Cobb–Douglas?** Recommendation: CES, since $\rho$ is the knob
   that makes the specialisation result non-trivial, and Cobb–Douglas is one line
   of it.
3. **How many goods?** Recommendation: general $M$ symbolically where it is free,
   $M = 2$ for closed forms and figures, $M$ up to ~10 numerically for the
   attention bound.
4. **Does the fitness aggregator also apply to the resource side?** Currently each
   good has its own independent logistic resource. Shared resource bases (channels
   competing for the same underlying productivity) is a further coupling that
   would break the decoupling of §0 by a different route. Recommendation: keep
   independent; note as a thread.

## 8. Model D″ — sketch: communal sharing instead of scrounging (unchecked)

A variant raised in discussion, not yet formalised or tested. Everything in §1-§2
models sharing as *earned by effort*: a scrounger only gets a claim on a find by
spending scanning time $t^s_{ik}$, and that effort competes with everyone else's
for the same channel's pool (the $1+T^s_k$ claimant-dilution term). That is the
right model of Vickery's game — "watch your productive peers" — but it is a
specific behavioural assumption, not the only way sharing could work. The
alternative is a **passive redistribution norm**: a fixed fraction $1-a_k$ of
every channel's output is pooled and split equally across the whole population,
no watching required, alongside everyone's private production.

**Setup.** Drop $t^s_{ik}$ entirely. Agent $i$ only chooses production effort
$t_{ik} \ge 0$, $\sum_k t_{ik} = 1$. Consumption of good $k$ is

$$c_{ik} = a_k f_{ik}\varphi_k t_{ik} + \frac{(1-a_k)\Phi_k\varphi_k}{N},
\qquad \Phi_k = \sum_i f_{ik} t_{ik},$$

i.e. a private finder's-fee top-up on top of an equal, unconditional baseline
share of the whole population's output in that channel. $u_i$ is still the CES
aggregate over $\mathbf c_i$.

**Why the gold-mine doesn't get crowded — but not for the Vickery reason.** The
private marginal return to $t_{ik}$ is $\big(a_k + (1-a_k)/N\big)f_{ik}\varphi_k
\approx a_k f_{ik}\varphi_k$ for large $N$: *independent of how many other agents
are also producing in channel $k$*, because the pooled share is diluted over the
fixed population $N$, not over however many people happen to be working channel
$k$ (there is no analogue of the $1+T^s_k$ claimant-dilution term — nobody has to
invest effort to receive their cut). So nothing here stops everyone piling into
the single best channel *on the effort side*. What stops them is that $\varphi_k$
itself falls as $\Phi_k$ rises — ordinary resource depletion. The mechanism is a
tragedy-of-the-commons / common-pool-resource equilibration, not a payoff-sharing
one: agents crowd a good until its *standing stock* has been driven down enough
that $a_kf_{ik}\varphi_k$ no longer dominates the next-best option, not until a
claimant count has been driven up enough.

**The occupational-choice problem is not automatically bang-bang.** With no
scrounging margin, the mode/allocation separability lemma of §2 has nothing left
to say — there is only the across-channel allocation $t_{ik}$. Because $c_{ik}$ is
*linear* in $t_{ik}$ (constant private return $a_kf_{ik}\varphi_k$, taking
$\varphi_k$ as given) while CES marginal utility in $c_{ik}$ is *decreasing*, this
is formally the same portfolio problem as §2's CES allocation formula, with
$\theta_{ik}$ redefined as the private return $a_kf_{ik}\varphi_k$ instead of
$\max(w^p_k,w^s_k)$:

$$t_{ik} \;\propto\; \big(\beta_k\,\theta_{ik}^{\rho}\big)^{1/(1-\rho)}.$$

Full specialisation into the single highest-$\theta_{ik}$ channel is the
$\rho\to1$ (near-substitutes) limit, not the generic case: for $\rho\le0$ agents
generally keep producing a *blend*, partly because the free baseline already
supplies a taste of every good and softens the incentive to concentrate
production anywhere in particular.

**What would actually need checking, if this gets built out:** (i) whether the
population-level fixed point in $(N,\{\varphi_k\})$ still decouples the way
additive-D did, given that consumption (via CES) now genuinely couples the
channels even though production and resource dynamics per channel do not; (ii)
whether an interior-allocation equilibrium exists and is stable, versus a corner
where low-$f_{ik}$ agents free-ride entirely on the baseline and contribute
nothing; (iii) whether the resource-depletion congestion is strong enough on its
own to reproduce anything like the report's donor-control result, since there is
no scrounger class left to act as a buffer; (iv) what, if anything, bounds group
size $N$ in this variant, given that the attention-bound argument of §2 (which
relied on $n_k \ge 1/(1-a_k)$ for scrounging to be viable) no longer applies —
there is no scrounging viability wall when nobody needs to invest effort to
receive a share.

**How $a_k$ would be chosen to maximise $N$, or to hit per-channel MSY, is
developed further in [[pigou]].** Headline of that note: with scrounging effort
gone, $a_k$ stops being a sharing-norm/tactic-choice parameter (its Vickery role)
and becomes a resource-rent tax rate on a channel's own harvest — $a_k\to1$
reproduces Gordon's open-access overexploitation, $a_k\to0$ is public-goods
under-provision, and the population/MSY-optimal $a_k^\ast$ in between is a
Pigouvian correction landing harvest pressure exactly on $\Phi_k=\lambda_k/2$,
channel by channel — *provided* the shared attention budget can stretch to cover
every channel's target simultaneously (§7 of that note works through when it
can't).
