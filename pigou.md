# Pigou: $a$ as a resource-rent tax, not a sharing norm

Companion to [[extensions]] §8 (Model D″, communal sharing). Everything here is a
sketch from discussion, not yet checked symbolically or numerically — think of it
as the design note for a Model D‴/§9 that would need building out the same way
D/D′/E were.

The question: once scrounging-as-effort is replaced by unconditional pooling
(§8), what does the per-channel split parameter $a_k$ actually *do*, and how
would you choose it to maximise population $N$, or to hit maximum sustainable
yield (MSY), per channel?

## 1. What $a$ meant before

In Vickery's game and in Models A–E, $a$ is a **sharing norm that mediates a
tactic choice.** A find is claimed by $1+S$ agents (or $1+T^s_k$, §1.1); $a$ sets
how much of it the finder keeps *before* the rest is split among however many
scroungers showed up. Its effects all run through that claimant-counting
mechanism:

- it sets the indifference threshold between producing and scrounging
  ($q^\ast = 1-a-1/N$, or the sorting threshold $f^\dagger$ under heterogeneity);
- it sets the exchange rate between population and harvest pressure,
  $\mathrm d\Phi_P/\mathrm dN = fa$ (homogeneous case) — the quantity behind the
  whole population-vs-MSY story in the base report;
- raising it is *good for producers, bad for the scrounging niche*, because it
  literally reduces what's left in the pool.

None of that has anything to do with $a$ as a tax rate on extraction — it's a
parameter of a two-tactic game, and its economic content is entirely about who
plays which tactic.

## 2. What $a_k$ means after

In D″ there is no tactic choice left. Every agent gets the pooled baseline from
every channel *for free*, and separately chooses how much production effort
$t_{ik}$ to put into each channel. Consumption of good $k$ is

$$c_{ik} = a_k f_{ik}\varphi_k t_{ik} + \frac{(1-a_k)\Phi_k\varphi_k}{N}.$$

Total consumption of good $k$ across the population is $\sum_i c_{ik} =
\Phi_k\varphi_k$, **independent of $a_k$** — the split only ever moves food
between people, never creates or destroys it (§8). So $a_k$ has no direct
consumption effect at all; its entire effect runs through the *incentive* it
creates to supply effort $t_{ik}$, i.e. through the private return
$\partial c_{ik}/\partial t_{ik} = \big(a_k + (1-a_k)/N\big)f_{ik}\varphi_k
\approx a_k f_{ik}\varphi_k$ for large $N$.

That is a completely different kind of object: **$a_k$ is a resource-rent tax
rate.** $(1-a_k)$ is the portion of your own harvest that gets requisitioned and
redistributed as a lump-sum dividend to everyone, including you, in proportion
to population share rather than effort. $a_k=1$ is laissez-faire private
property in your own catch; $a_k=0$ is full common ownership with an
unconditional dividend. This is the standard design space of a **fishery
rent-tax / individual-quota scheme**, not a foraging tactic-choice parameter.

## 3. The channel's own yield curve doesn't know $a_k$ exists

Per-channel resource equilibrium ($\dot\varphi_k=0$) gives $\varphi_k^\ast =
K_k(1-\Phi_k/\lambda_k)$, so sustainable yield is

$$x_k(\Phi_k) \;=\; \Phi_k\varphi_k^\ast \;=\; K_k\Phi_k\Big(1-\frac{\Phi_k}{\lambda_k}\Big),$$

a downward parabola in harvest pressure $\Phi_k$ alone, maximised at
$\Phi_k=\lambda_k/2$, $x_k^{\max}=K_k\lambda_k/4$. This is a fact about channel
$k$'s own logistic growth; $a_k$, $N$, $\beta_k$, $\rho$ never enter it. It's the
same object as the report's yield curve and sort.py's general theorem
(§5a there), just relabelled per channel.

**"Least impactful yield" is a distinct notion from MSY, worth keeping separate.**
For any target yield $x < x_k^{\max}$ there are *two* roots $\Phi_k$: a low-pressure
one with $\varphi_k^\ast > K_k/2$ and a high-pressure one with $\varphi_k^\ast <
K_k/2$, delivering the *same* yield at very different standing stocks. Only at
the single point $\Phi_k=\lambda_k/2$ do "maximise yield" and "minimise stock
impact for the yield you need" coincide. Below that point, on the way up, more
pressure gets you strictly more yield *and* leaves less standing stock — no
trade-off yet. Past it, on the "back side" of the curve, more pressure costs you
yield *as well as* stock — pure loss, no upside (the base report's stability
discussion of the two branches of the yield curve is the same shape).

## 4. If $a_k$ could freely dial $\Phi_k$: population-max decomposes into $M$ independent MSY problems

Population equilibrium needs $\bar u(c_1,\dots,c_M)=\mu$, with $c_k = x_k/N$
(homogeneous-population shorthand) and $\bar u$ increasing in every $c_k$. Fixing
all other channels, $N$ rises monotonically with each $x_k$. So maximising $N$
wants every $x_k$ maximised — i.e. every channel pushed independently to its own
$\Phi_k=\lambda_k/2$ — **regardless of $\beta_k$ or $\rho$.** This is exactly
sort.py's Sec. 5a theorem, applied channel by channel: the CES aggregator only
ever decides how the $x_k$'s trade off against each other in utility, and since
it's monotone in each argument, it never wants *less* of any one channel's yield,
so it can't disagree with each channel's own MSY point taken separately.

If that decomposition held cleanly, the answer to "how should $a_k$ vary across
channels to maximise $N$" would be: **whatever value of $a_k$ lands $\Phi_k$ on
$\lambda_k/2$, independently per channel** — richer channels ($\lambda_k$ large)
would simply run at higher absolute $\Phi_k$, not at a systematically different
$a_k$ per se.

## 5. The catch: attention is the one thing that actually couples the channels

$a_k$ doesn't control $\Phi_k$ directly. It reweights the occupational-choice
problem over a **fixed, shared** budget $\sum_k t_{ik}=1$ (§8's CES allocation
formula, $t_{ik}\propto(\beta_k\theta_{ik}^\rho)^{1/(1-\rho)}$ with
$\theta_{ik}=a_kf_{ik}\varphi_k$). Pulling channel $k$'s harvest pressure up by
raising $a_k$ necessarily pulls effort, and therefore pressure, *out* of every
other channel. So "put every channel at $\lambda_k/2$ simultaneously" is a
feasibility question, not a free lunch:

$$\text{feasible only if} \quad \sum_{k=1}^M \frac{\lambda_k}{2} \;\lesssim\;
\underbrace{N \cdot \bar f}_{\text{aggregate foraging capacity}}.$$

In the regime where population is free to grow to meet demand (the same regime
that makes additive Model D degenerate into $M$ copies of C, §0/§1.2), this is
self-resolving — $N$ grows until capacity matches demand, and you get $M$
decoupled MSY points with population settling wherever that's jointly
consistent. Once channels are numerous or lopsided enough that attention is
genuinely scarce (the same wall as the attention bound in §2/§8, $M_{\max} =
\lfloor N(1-a)\rfloor$, now biting on harvest pressure instead of gains from
trade), some channels get pushed past $\lambda_k/2$ and others left short of it,
and the population optimum has to weigh which channels are worth over- or
under-shooting rather than hitting every target.

## 6. The shape of $a_k^\ast$ itself: free-riding at one end, open access at the other

- **$a_k \to 0$.** Private return $\to f_{ik}\varphi_k/N \to 0$ for large $N$: a
  standard public-goods under-provision problem. Nobody has much reason to work
  channel $k$ beyond what taste share $\beta_k$ forces; $\Phi_k$ sits *below*
  $\lambda_k/2$. Stock is healthy, yield is left on the table.
- **$a_k \to 1$.** Full private capture, zero pooling. This is precisely Gordon's
  open-access fishery: atomistic entrants keep piling into channel $k$ as long as
  $f_{ik}\varphi_k$ beats their next-best alternative, driving $\varphi_k$ down
  *past* $K_k/2$ toward the zero-rent point — not merely to the yield-maximising
  point, but through it, exactly the classical tragedy-of-the-commons
  overshoot.
- **$a_k^\ast$** sits strictly inside $(0,1)$, at whatever rate makes the
  after-tax private return curve cross indifference exactly at $\Phi_k=\lambda_k/2$
  — a **Pigouvian tax/dividend rate**, correcting the standard open-access
  externality (an extra unit of your own harvest effort imposes a cost on
  everyone else's future yield that you don't privately feel) so that the
  competitive equilibrium lands on the collectively optimal point instead of past
  it. This is the sense in which the title of this note is literal: $a_k$'s
  optimal value is a textbook Pigouvian correction, not a foraging parameter.

This also reframes what "the eventual enforcement work" (extensions.md §4) would
actually be enforcing in D″: not a sharing norm against defection, but a
harvest-rights/tax scheme against overexploitation — a different enforcement
problem with a much larger applied-economics literature (ITQs, landing taxes,
commons governance) to borrow from.

## 7. What would actually need to be built to check any of this

1. Solve the joint fixed point in $(N, \{t_{ik}\}, \{\varphi_k\})$ for a given
   $\mathbf a=(a_1,\dots,a_M)$, homogeneous population first — confirm the
   "$a_k$ doesn't matter at a symmetric equilibrium's *realised* consumption,
   only through the allocation it induces" claim in §2 actually holds under the
   CES allocation formula once $\varphi_k$ is endogenous (currently $\theta_k$ was
   treated as exogenous in §2/§8; here it depends on $t_k$ through the resource
   equilibrium, so the allocation formula becomes a fixed point, not a
   closed form).
2. Check whether $\Phi_k^\ast(a_k)$ is even monotone in $a_k$ — §6's story assumes
   it is, but with a shared budget, raising $a_k$ could in principle pull enough
   effort from a close substitute channel $j$ that $\varphi_j$ recovers and feeds
   back. Worth a numerical sweep before trusting the monotone story.
3. Find $a_k^\ast$ numerically (bisect $\Phi_k(a_k)=\lambda_k/2$) for a
   two-channel example, and check whether the *same* $\mathbf a^\ast$ also
   maximises $N$ jointly, the way sort.py's Sec. 5b confirmed the single-channel
   case to 10 decimal places.
4. Deliberately construct a case where $\sum_k \lambda_k/2$ exceeds aggregate
   capacity (§5) and see which channels get sacrificed, and whether that
   sacrifice is efficient (weighted by $\beta_k,\rho$) or arbitrary.
5. Re-derive §4's decomposition argument properly for **heterogeneous** ability
   ($f_{ik}$ varying across agents) rather than the symmetric case assumed
   throughout this note — heterogeneity is exactly where $a_k$ started to matter
   for *realised* consumption in §2, not just allocation, so the tax-rate story
   may need a per-type correction rather than one $a_k^\ast$ per channel.

## 8. $a$ is not set by anything in these models

Every model in this whole sequence — A through D″, this note included — treats
$a$ (or $a_k$) as an exogenous constant. We, the outside analyst, sweep over it
to find the population- or MSY-optimal value; nothing *inside* any model has an
agent, a population, or a selection process that sets it. That's fine for a
comparative-statics question ("if society could dial the norm to any value,
what's best"), but it says nothing about whether that value is *reachable* or
*stable* once $a$ is exposed to ordinary individual incentives to defect from
it — which, per §2 and §6, it now explicitly is: $(1-a_k)$ is a transfer, and
every agent privately prefers a higher personal $a_k$ than the tax rate assigns.

The obvious next model is an evolutionary/social-learning one: $a$ as a
group-level cultural trait with some individual-level variance, plus a
meta-parameter for how much individuals are permitted to deviate from the group
norm before being corrected (ostracism, conformist transmission — however
enforcement is modelled) or for how fast the norm itself can drift, and groups
competing on some fitness measure (comparative population size; imitation
driven by "envy" of larger/richer neighbours; outright conflict). Discussed
without building it, with one important reservation:

**The plain version is close to a tautology.** If group-level fitness *is* $N$,
and $N$ is maximised at $a^\ast_{\text{Pigou}}$ by construction (§4-§6), then
whichever group's culture drifts nearest $a^\ast_{\text{Pigou}}$ wins — trivially,
by the same logic already used to derive $a^\ast_{\text{Pigou}}$ in the first
place. Simulating that just re-derives a closed-form number the long way round
and would not be worth the cost of building it.

Two variations would *not* be redundant, because they answer a question the
static optimisation is silent on:

1. **The conformity/ostracism meta-parameter is a threshold question, not a
   speed-of-convergence question.** The standard result in multi-level/cultural
   selection theory is that between-group selection can only hold a norm against
   individual defection if within-group conformity is strong enough relative to
   the private payoff from defecting; too weak, and defectors (higher personal
   $a$) win locally faster than group selection can prune them. The interesting
   output of this version isn't "$a$ converges to $a^\ast_{\text{Pigou}}$,
   slowly" — it's the *critical* conformity value below which it doesn't, and the
   population instead collapses toward the open-access extreme ($a\to1$,
   $\Phi_k$ past $\lambda_k/2$) despite every group notionally "knowing" the
   efficient rate. That bifurcation doesn't exist anywhere in the static model,
   since nothing in it can defect.
2. **Conflict-mediated selection need not select on the same quantity as
   peacetime efficiency, so it need not land on $a^\ast_{\text{Pigou}}$ at all.**
   If groups compete on population size, you get $a^\ast_{\text{Pigou}}$ back,
   trivially, as above. If instead conflict rewards something else — standing
   surplus available to mobilise, rate of growth rather than steady-state size,
   whatever actually wins a fight — there's no reason that quantity peaks at the
   same $a$ as the MSY/population optimum does. The genuinely interesting
   version of this note's question is whether conflict-mediated selection
   systematically drags the emergent norm toward a *more* extractive $a$ than
   what's efficient in peacetime — a real hypothesis in the state-formation /
   cultural-evolution literature (large-scale conflict selecting for more
   hierarchical, higher-extraction institutions) that would be worth checking
   against the literature properly before citing specific sources, in the same
   spirit as extensions.md §5's caution box.

Net assessment: not worth building as a straightforward "does culture find the
optimum" demonstration, since it doesn't. Worth building only as a threshold/
bifurcation result (item 1) or as a claim that conflict and efficiency actively
diverge (item 2) — both closed threads for now, pending a decision to pursue
either.
