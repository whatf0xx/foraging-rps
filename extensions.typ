// extensions.typ
//   Two-column write-up of the multi-good and heterogeneous-endowment
//   extensions to the producer-scrounger models. Companion to
//   producer-scrounger-models.typ; figures come from figs.py, tests from
//   goods.py (Models D, D') and sort.py (Model E).   Compile: typst compile <this>

#set document(title: "Producer-scrounger foraging: goods and endowments")

#set page(
  paper: "a4",
  margin: (x: 1.7cm, top: 1.9cm, bottom: 1.9cm),
  columns: 2,
  numbering: "1",
  number-align: center,
)
#set text(font: "Latin Modern Roman", size: 9.5pt, lang: "en")
#show math.equation: set text(font: "Latin Modern Math")
#set par(justify: true, leading: 0.56em, spacing: 0.72em)
#set heading(numbering: "1.1")
#set math.equation(numbering: "(1)")

#let hnum(it, gap) = if it.numbering != none {
  [#counter(heading).display(it.numbering)#h(gap)]
}
#show heading.where(level: 1): it => block(above: 1.25em, below: 0.62em)[
  #set text(size: 10.5pt, weight: "bold")
  #hnum(it, 0.6em)#it.body
]
#show heading.where(level: 2): it => block(above: 0.95em, below: 0.45em)[
  #set text(size: 9.8pt, weight: "regular", style: "italic")
  #hnum(it, 0.5em)#it.body
]

#show figure.caption: set text(size: 8.2pt)
#set figure(gap: 0.7em)
#show figure: set block(above: 1.1em, below: 1.1em)

#set table(
  stroke: (x, y) => (
    top: if y == 0 { 0.7pt } else if y == 1 { 0.45pt } else { 0pt },
    bottom: 0pt,
  ),
  inset: (x: 4pt, y: 2.6pt),
)
#show table: set text(size: 8.3pt)
#show table.cell.where(y: 0): strong

#let caution(body) = block(
  width: 100%,
  inset: (x: 6pt, y: 5pt),
  radius: 1.5pt,
  breakable: false,
  fill: rgb("#faf3ef"),
  stroke: (left: 1.6pt + rgb("#b03a2e")),
  text(size: 8.8pt, body),
)

#let claim(body) = block(
  width: 100%,
  inset: (x: 7pt, y: 6pt),
  radius: 1.5pt,
  breakable: false,
  fill: rgb("#eef2f6"),
  text(size: 9.2pt, body),
)

// ---------------------------------------------------------------- title -----

#place(top + center, scope: "parent", float: true, clearance: 1.4em)[
  #set align(center)
  #text(size: 16pt, weight: "bold")[
    Producer--scrounger foraging: goods and endowments
  ]
  #v(0.5em)
  #text(size: 9.5pt)[3 August 2026]
  #v(0.9em)
  #block(width: 88%)[
    #set align(left)
    #set text(size: 9pt)
    #set par(justify: true)
    *Summary.* Two extensions to the base report (Models A--C$'$): a set of
    $M$ goods, each channel its own producer--scrounger game (Model D), and a
    finding rate $f$ drawn per-agent from a distribution $G$ rather than fixed
    (Model E). Two findings carry the write-up. *Multiple goods alone buy
    nothing:* with additive fitness the $M$-good model is exactly $M$
    decoupled copies of Model C$'$, because the attention budget never binds
    while population is free to grow; what turns it into an economy is a CES
    consumption aggregator, under which a specialist scores exactly zero
    fitness in autarky and sharing genuinely creates fitness rather than
    moving it around. *Heterogeneous endowments reverse the population half of
    the buffer result, but not the resource's prettiest result:* sorting into
    producers and scroungers becomes a theorem rather than an assumption, the
    scrounger fraction rises with inequality while the population the resource
    can support falls -- yet the population-maximising finder's share still
    holds the resource at exactly half its carrying capacity, because that
    coincidence turns out to be a property of the resource equation alone,
    true for *any* mechanism generating the harvest flux, not a special
    feature of the fast-switching blob.
  ]
]

= Two extensions, and how they relate to Models A--C$'$

The base report treats a single good and a single population-wide $f$.
Two natural generalisations, motivated by @vickeryProducersScroungersGroup1991's
original framing and by the note's remark that scroungers act "as a form of
currency" pooling a collective resource:

#table(
  columns: (auto, 1fr),
  align: (left, left),
  table.header([Model], [Extension]),
  [*D*], [$M$ goods, each with its own producer/scrounger split; effort is a
    time budget over $2M$ activities rather than a single binary choice],
  [*D$'$*], [D, with consumption aggregated over a CES bundle rather than
    summed -- complementarity between goods],
  [*E*], [Finding rate $f_i tilde G$ drawn per agent; producer/scrounger is
    now a threshold decision rather than population-wide],
)

Both are tested in new scripts, `goods.py` (D, D$'$) and `sort.py` (E),
following `blob.py`'s conventions: every claim below carries an explicit
`assert` in the source, and degenerate limits ($M=1$; $G$ a point mass) are
checked against Models C and C$'$ directly.

= Model D --- many goods, additive fitness
<sec:modelD>

== A mechanistic sharing denominator

Vickery's producer/scrounger choice generalises to a time budget over $2M$
activities: agent $i$ picks $t^p_(i k), t^s_(i k) >= 0$ with
$sum_k (t^p_(i k) + t^s_(i k)) = 1$. A find in channel $k$ is claimed by its
finder, and each other agent claims it with probability proportional to its
*own* scanning effort there, so the expected number of claimants is
$1 + T^s_k$ (population aggregate scanning effort), giving

$
w^p_k (f_i) = f_(i k) thin phi.alt_k (a_k + (1-a_k)/(1+T^s_k)), quad
w^s_k = phi.alt_k (1-a_k) Phi^p_k / (1+T^s_k),
$ <wpk>

per unit of effort, with $Phi^p_k = sum_i f_(i k) t^p_(i k)$ the channel's
producing capacity. At $M=1$ with pure strategies and common $f$, @wpk reduces
*identically* to Vickery's $i_p, i_s$ (`goods.py` Sec.1) -- this is a
mechanistic derivation of the report's inherited $1+S$ denominator (closing
report caveat 8.5), rather than an assumption.

== Within a channel, Model C reappears

Setting $w^p_k = w^s_k$ with $n_k = T^p_k + T^s_k$ gives
$T^p_k = a_k n_k + 1$ and a common per-effort payoff

$ w_k (n_k, phi.alt_k) = f_k thin phi.alt_k (a_k + 1/n_k), $ <wk>

*identical in form to Model C's* $i(N,phi.alt)$ *with* $N -> n_k$. Each
channel therefore has its own critical size, its own $q^*_k = 1-a_k-1/n_k$,
and its own kink at $n_k = 1/(1-a_k)$.

== Channels decouple completely at demographic equilibrium

Across channels, wages equalise ($w_k = w$ for every active channel) and the
total obeys $dot(N) = N(w-mu)$, so at demographic equilibrium $w^* = mu$
exactly. But channel $k$'s own equilibrium never mentions channel $j$:

$
lambda_k = f_k (a_k n_k + 1), quad f_k phi.alt_k (a_k + 1/n_k) = mu \
quad ==> quad
n^*_k = (lambda_k - f_k)/(a_k f_k), quad phi.alt^*_k = mu n^*_k / lambda_k .
$ <nkstar>

$M=1$ reproduces Model C's $N^*, phi.alt^*$ exactly (`goods.py` Sec.3). Under a
*logistic* resource the same is true numerically: two channels at the report's
baseline give $n_1^* = n_2^* = 4.3301$, the single-channel Model C$'$ value,
and changing channel 2's $f, a, lambda, K$ arbitrarily leaves channel 1's
number *unchanged to machine precision* (`goods.py` Sec.4). The $M=2$
Jacobian's off-diagonal blocks are exactly zero, by construction --- channel
$k$'s right-hand side simply never contains a channel-$j$ variable
(`goods.py` Sec.5) --- so each channel inherits Model C$'$'s own
spiral-to-node transition independently.

#figure(
  image("figs/decouple.svg", width: 100%),
  caption: [
    The decoupling is exact, not approximate. *(a)* Channel 1's trajectory
    (solid) is bit-for-bit identical whether channel 2 runs at the same
    parameters or wildly different ones (dashed, invisible underneath). *(b)*
    Channel 2, meanwhile, does whatever its own parameters dictate. Both from
    the full 4-D logistic system, not two separate runs.
  ],
) <fig:decouple>

#claim[
  *Additive-fitness D is exactly $M$ decoupled copies of Model C.* The
  attention budget $sum_k n_k = N$ never binds, because $N$ is free to grow to
  fill it. There is nothing to specialise *about* here: total intake equals
  total production, channel by channel, with no cross terms whatsoever.
]

== The budget only binds in the short run

Freeze $N$ (fast reallocation against slow demography) and the budget binds
immediately: agents reshuffle until $w_k(n_k) = w$ holds across every active
channel with $sum_k n_k = N$ exhausted --- a genuine ideal free distribution
over channels, with a Vickery game running inside each one. Solving three
channels of differing ability ($f_k = 1, 0.6, 0.3$; $a=0.4$, $phi.alt=1$
throughout) at three population sizes:

#table(
  columns: (auto, auto, auto, auto, auto),
  align: (center + horizon,) * 5,
  table.header([$N$], [$n_1$], [$n_2$], [$n_3$], [$w^*$]),
  [2], [1.216], [0.551], [0.233], [0.893],
  [6], [4.359], [1.210], [0.431], [0.538],
  [20], [17.573], [1.854], [0.573], [0.434],
)

$n_k$ tracks $f_k$ at every $N$, as an IFD requires. At $N=2$ the two weaker
channels are already below their own $n_min = 1/(1-a) = 1.667$: they specialise
fully into producing (or would be abandoned entirely) rather than support a
scrounging class. *Do not read this table as an equilibrium claim* --- it is a
short-run object by construction, and Sec.5 is where the multi-good structure
actually survives to demographic equilibrium.

= Model D$'$ --- CES complementarity makes it an economy
<sec:modelDprime>

Replace summed fitness with a CES bundle,
$u_i = (sum_k beta_k c_(i k)^rho)^(1/rho)$, $rho < 1$ (the well-behaved,
concave range: $rho -> 1^-$ is perfect substitutes, $rho -> 0$ Cobb--Douglas,
$rho -> -infinity$ Leontief complements).

== Mode choice stays bang-bang; allocation does not

Own consumption in channel $k$ is $c_(i k) = w^p_k (f_i) t^p_(i k) + w^s_k
t^s_(i k)$ --- *linear* in the split, with slope $w^p_k (f_i) - w^s_k$
independent of the split itself (`goods.py` Sec.7). So for *any* monotone
aggregator, all of channel $k$'s effort goes to whichever mode pays more: mode
choice is a threshold on $f_(i k)$ against $f^dagger_k$, regardless of $rho$. The
aggregator only ever decides *how much* effort channel $k$ gets, via

$ t_(i k) prop (beta_k thin theta_(i k)^rho)^(1/(1-rho)), quad
theta_(i k) = max(w^p_k (f_i), w^s_k), $ <cesalloc>

verified against the first-order condition to machine precision for
$rho in {-3,-1,-0.3,0.01,0.5,0.9}$ (`goods.py` Sec.8; `solve()` cannot handle
the mixed powers directly, so the check substitutes the conjectured closed
form and confirms the residual vanishes). Cobb--Douglas ($rho=0$) is the
knife-edge where $theta$ drops out entirely and $t_(i k) = beta_k$: effort
shares equal taste shares, regardless of ability.

#table(
  columns: (auto, 1fr, 1fr),
  align: (center, left, left),
  table.header([$rho$], [goods are], [effort goes]),
  [$rho > 0$], [substitutes], [to your strong channels: ability spread *amplifies* specialisation],
  [$rho = 0$], [Cobb--Douglas], [by taste shares only: ability-neutral],
  [$rho < 0$], [complements], [*toward your weak channels*: hedging, specialisation damped],
)

== A specialist scores zero in autarky

With $rho <= 0$ a missing good has no substitute: $u -> 0$ as $c_k -> 0$ for
any Cobb--Douglas or complement aggregator (verified by symbolic limit,
`goods.py` Sec.9b). Under substitutes ($rho>0$) it does not --- the strong
channel alone still carries finite utility. *Sharing is not a convenience for
the complements case; it is the only thing that makes specialisation
survivable at all*, which is the formal version of the note's claim that
scroungers function as a currency pooling the group's production.

== The gain from trade, quantified

Two types with crossing endowments, $f_A = (2, 0.5)$, $f_B = (0.5, 2)$, equal
taste weights: autarky utility (own split, no sharing) against the
utilitarian-efficient outcome of full sharing ($a -> 0$: because CES is
concave for $rho<1$ and preferences are identical, the efficient split of
pooled, fully-specialised output is an *equal per-capita bundle* for every
agent, of either type):

#figure(
  image("figs/ces_gains.svg", width: 100%),
  caption: [
    Gains from trade at every $rho$ tested, $u_"shared"/u_"autarky"$ against
    $rho$ for the crossing-endowment pair above. Substitutes let an autarkic
    agent compensate for a weak channel with its strong one, so trade adds
    less as $rho -> 1$; complements cannot, so the gain grows without bound as
    $rho -> -infinity$. At $rho=0.9$ the gain is still $2.16 times$; at
    $rho=-3$ it is $4.75 times$.
  ],
) <fig:cesgains>

== The attention bound

Symmetric $M$-good illustration: one agent-type per good with ability $r=4$ in
its own good and $1$ elsewhere, population $N=20$ split evenly, $a=0.4$.
Autarky utility falls as $M$ grows (one strong channel diluted across more
taste shares), so the sharing gain *rises monotonically with $M$* --- there is
more to diversify into, with no interior maximum of its own. The real
ceiling is elsewhere: each channel needs $n_k = N slash M >= 1/(1-a) =: n_min$
to support scrounging at all, giving a hard cap
$M_max = floor(N(1-a)) = 12$ at these numbers.

#figure(
  image("figs/attention.svg", width: 100%),
  caption: [
    Sharing gain keeps climbing with $M$ (complements gain more than
    Cobb--Douglas, consistent with @fig:cesgains), right up to and past
    $M_max = floor(N(1-a))$ (dashed), where individual channels can no longer
    sustain a scrounging class at all. *The interior optimum in economy size
    is not in the gains-from-trade curve; it is the viability wall* -- a
    bounded-attention agent can only usefully participate in $M_max$ goods,
    however favourable the complementarity.
  ],
) <fig:attention>

#claim[
  *Complementarity is what an economy needs, and attention is what bounds
  it.* Multiplicity of goods alone (@sec:modelD) decouples into independent
  copies; CES complementarity (@sec:modelDprime) makes redistribution create
  fitness rather than merely move it, and the size of that gain is capped not
  by the aggregator but by how many viable channels a fixed attention budget
  can support.
]

= Model E --- heterogeneous endowments
<sec:modelE>

== Sorting is a theorem, not an assumption

From @wpk: producer payoff $w^p(f_i)$ rises linearly in the agent's *own*
$f_i$; scrounger payoff $w^s$ does not depend on it at all. Single crossing,
therefore a threshold $f^dagger$: everyone above produces, everyone below
scrounges. With $G$ uniform on $[0,1]$ the threshold is closed-form
(`sort.py` Sec.1):

$
f^dagger (N) = (sqrt(N^2 (1-a^2) + 1) - 1)/(N(1+a))
quad -->_(N -> infinity) quad
sqrt((1-a)/(1+a)) ,
$ <fdag>

verified as a root of the indifference condition symbolically. At $a=0.4$
this large-group limit is $q^* -> 0.6547$ against the homogeneous $1-a=0.6$
--- heterogeneity *inflates* the scrounger fraction even before any resource
dynamics are added.

#figure(
  image("figs/sorting.svg", width: 100%),
  caption: [
    The heterogeneous threshold $f^dagger(N) = q^*(N)$ (uniform $G$, $a=0.4$)
    against the homogeneous $q^*=1-a$ asymptote. Heterogeneity's large-group
    limit, $sqrt((1-a)/(1+a)) = 0.6547$, sits strictly above it.
  ],
) <fig:sorting>

== The dynamical-systems approach survives completely

This was the stated worry when proposing the extension, and the answer is
that it does not bite. The dynamics only ever need two truncated moments of
$G$: $S = N thin G(f^dagger)$ and
$Phi_P = N integral_(f^dagger)^infinity f thin dif G$, so the threshold
condition collapses to one scalar equation in $f^dagger(N)$, and the model is

$
dot(N) = phi.alt thin Phi_P (N) - mu N, quad
dot(phi.alt) = (lambda - Phi_P (N)) phi.alt ,
$ <modelE>

*Model C with $f P(N) -> Phi_P (N)$*, state still $(N, phi.alt)$ with
$f^dagger$ slaved to $N$. The Pareto limit $alpha -> infinity$ at fixed mean
degenerates $G$ onto a point mass and recovers Model C's $q^* = 1-a-1/N$ to
numerical precision (`sort.py` Sec.2: $0.475063$ against $0.475000$ at
$N=8$, $a=0.4$).

== The exchange rate worsens, and the population falls

The generalised exchange rate $dif Phi_P slash dif N$ (uniform $G$, $a=0.4$)
climbs from $0.309$ at $N=4$ to $0.286$ as $N -> infinity$ --- *above* the
homogeneous rate $overline(f) a = 0.2$ throughout (`sort.py` Sec.3), because the
marginal entrant is more able than $overline(f)$ once the pool has already sorted
out its least able as scroungers. At $overline(f)=0.5$, $a=0.4$, $lambda=4$
(exponential resource, `sort.py` Sec.4):

#table(
  columns: (auto, auto, auto),
  align: (left, center, center),
  table.header([], [heterogeneous], [homogeneous]),
  [$N^*$], [12.500], [17.500],
  [$q^*$], [0.600], [0.543],
)

Population *falls* by 29% while the scrounger fraction *rises* --- the
inequality sweep (Pareto shape $alpha$ at fixed mean, `sort.py` Sec.6)
confirms this is monotone, not a special case at one parameter point:

#figure(
  image("figs/inequality.svg", width: 100%),
  caption: [
    Pareto endowments at fixed mean $overline(f)=0.5$, $a=0.4$, $lambda=4$
    (exponential resource). As the shape $alpha$ falls (heavier tail, same
    mean), $q^*$ (orange, right axis) rises monotonically and $N^*$ (purple,
    left axis) falls monotonically, both approaching the homogeneous
    reference (dotted, $N^*=17.5$, $q^*=0.543$) as $alpha -> infinity$.
  ],
) <fig:inequality>

#claim[
  *Under a donor-controlled resource, efficiency is bad for population
  size.* The resource pins total producing capacity, not headcount; a society
  whose producers are drawn from further up the ability distribution needs
  *fewer* bodies to exert the same harvest pressure. This is the same
  mechanism as report caveat 8.2 (raising $mu_P$ widens the scrounging
  niche), reached independently via a completely different route.
]

== Does the report's prettiest result survive?

Report Sec.6 (Model C$'$): the population-maximising finder's share holds the
resource at *exactly* half its carrying capacity --- the population optimum
coincides with maximum sustainable yield. That was derived from the
homogeneous blob's closed form; it is not obvious it survives once the
harvest flux is generated by a threshold mechanism instead.

#caution[
  *A first numeric pass got this wrong.* A golden-section search restricted to
  a narrow bracket in $a$ found an interior "optimum" that was not the true
  maximum, and reported the resource at 72% of $K$ rather than 50% ---
  apparently breaking the coincidence badly. It doesn't. The search was
  caught by exactly the flat-optimum pitfall the base report already warns
  about (Sec.7.6 there, re: golden-section on Model C$'$): the maximum is
  extremely flat, so a naive numerical search is the wrong tool regardless of
  which model is being searched. Deriving the optimality condition
  analytically, below, resolves it cleanly.
]

Write $x = Phi_P (N)$ for whatever the harvest flux actually is, and treat
equilibrium as two balance conditions in $(N,x)$ with $a$ acting only through
$x$: $F(N,x) := K(1 - x/lambda) - mu N/x = 0$. At a population optimum over
$a$, implicit differentiation forces $F_x = 0$ as well (given
$dif x slash dif a != 0$, i.e. $a$ genuinely moves the flux) --- *regardless
of what $x(N,a)$ is*:

$
F_x = -K/lambda + (mu N)/x^2 = 0, quad F = 0 \
quad ==> quad
x^* = lambda/2, quad N^* = (K lambda)/(4 mu) ,
$ <msytheorem>

solved jointly and confirmed symbolically (`sort.py` Sec.5a). *This is a
theorem of the resource equation alone*, true for any mechanism funnelling
through a scalar flux $Phi_P (N,a)$ tunable by $a$ --- Model C$'$'s
homogeneous $x = f(a N+1)$ and Model E's heterogeneous $Phi_P$ are both
special cases the algebra never distinguishes. Solving directly for the $a$
that puts the heterogeneous model at $(N,x) = (K lambda slash 4mu,
lambda slash 2) = (5, 2)$ at the baseline parameters gives $a^* = 0.5176$,
and the self-consistent equilibrium there is $N^* = 5.0000000000$,
$phi.alt^*\/K = 0.5000000000$ to bisection precision (`sort.py` Sec.5b) --- not
approximately half of $K$, exactly half.

#figure(
  image("figs/msy_het.svg", width: 100%),
  caption: [
    Both models peak at the *same* $(N^*, phi.alt^*) = (K lambda slash 4 mu,
    K slash 2)$ (dotted lines) --- an algebraic identity independent of how
    the harvest flux is generated --- but at *different* $a^*$: $0.600$
    homogeneous, $0.518$ heterogeneous. Heterogeneity moves *where* the
    optimum sits, not *what* it is.
  ],
) <fig:msyhet>

#claim[
  *The MSY coincidence is not a property of the fast-switching blob; it is a
  property of the resource equation.* Any producer-selection mechanism that
  funnels into a single tunable harvest flux inherits it. Heterogeneity
  changes which finder's share achieves the optimum and by how much
  population and composition move to get there, but not the fact that
  population-maximisation and resource half-depletion coincide exactly.
]

== Robustness to a saturating (Holling type-II) resource

Report caveat 8.2 flags $P^* = lambda/f$ as donor-controlled, and names
handling time as the first thing to test if that pinning matters. Replacing
linear uptake with
$dot(phi.alt) = lambda phi.alt (1-phi.alt/K) - Phi_P (N) phi.alt/(h+phi.alt)$ and
resolving the inequality sweep at $mu=0.1$ (moved off the logistic population
ceiling so there is room to see an effect), $h=0.5$:

#table(
  columns: (auto, auto, auto),
  align: (center + horizon,) * 3,
  table.header([$alpha$], [$N^*$], [$phi.alt^*\/K$]),
  [1.5], [8.004], [0.277],
  [2], [9.012], [0.343],
  [5], [9.892], [0.448],
  [200], [9.990], [0.484],
)

The sign is unchanged: $N^*$ still falls monotonically as the tail heavies at
fixed mean. Handling time changes levels, not the direction of the
inequality effect, because the mechanism is about *selection* (who ends up
producing) rather than about how the resource processes a given flux. Donor
control's magnitude is model-dependent; the qualitative reversal in
@sec:modelE is not.

= Where this sits in the literature

New connections these two extensions buy, beyond
@vickeryProducersScroungersGroup1991 and @gargUtilizingSocialForaging2026:

- *Ideal free distribution* (Fretwell & Lucas, 1969). Model D's cross-channel
  wage equalisation is exactly an IFD, with a Vickery game running inside
  each patch --- IFD over channels $times$ producer--scrounger within
  channel.
- *Phenotype-limited producer--scrounger games.* Model E is the "unequal
  competitors" branch of the literature (the search term is
  *phenotype-limited producer-scrounger*); the contribution here is the
  sorting threshold in closed form, coupled to a dynamical resource, which
  fixed-group-size treatments cannot address.
- *Comparative advantage and gains from trade.* Model D$'$'s
  autarky-scores-zero result under Cobb--Douglas is the sharpest version of
  Smith/Kremer-style division-of-labour arguments transplanted into a
  foraging setting; Model F (endowment vectors, sketched below) is
  recognisably a Roy (1951) model with an outside option funded by the
  productive sectors.
- *Hunter-gatherer food sharing* is the natural external check: channel-
  specific $a_k$ (Model D) predicts sharing norms that differ by resource
  type, which is a well-documented empirical pattern (widely shared big game
  against privately held gathered plants).

#caution[
  These citations, beyond the two already in `refs.bib`, are noted from
  memory and not yet independently verified against source. Treat the named
  literature connections as pointers for a follow-up search, not as citations
  ready to stand in a bibliography.
]

= Model F, sketched: comparative advantage on both axes

Combining D$'$ and E --- endowment *vectors* $bold(f)_i = (f_(i 1),...,f_(i
M)) tilde G_M$ --- was scoped but not built out numerically here. With
additive fitness the structure is fully explicit: agent $i$ produces in
$op("argmax")_k f_(i k) beta_k$ if that beats the common scrounging wage,
else scrounges, so endowment space partitions into $M$ cones plus a
scrounging region. Under CES the cones smooth into a *vector* of thresholds,
one per good, with diversified consumption on top of specialised production
--- exactly the target picture from the original request, and recognisably a
Roy model in which the outside option's wage is a transfer set by the sharing
norm $a$, which is where the planned enforcement work would attach. Left for
a follow-up pass: the fixed-point solve for $(beta_k, overline(w))$, the cone
partition figure, and the correlation sweep (does a negative correlation
between abilities across goods -- "everyone has a niche" -- raise aggregate
fitness relative to a positive one, "a general elite"?).

= Caveats and open threads

+ *Non-heritable $f$ throughout.* Model E treats $G$ as a fixed parameter,
  not a state. If $f$ is inherited, high-$f$ agents out-reproduce and $G$
  itself becomes a transport equation, with the interesting question shifting
  to co-evolution of $G$ with the sharing norm $a$ --- a distinct
  eco-evolutionary model, not attempted here.
+ *Model D$'$'s gains-from-trade figure is a partial-equilibrium bound.* The
  "full sharing" benchmark (@fig:cesgains) uses the frictionless $a->0$
  efficient allocation directly, rather than solving the noisy pooling
  mechanism (finite $a$, finite $T^s_k$) as a fixed point. The $a_k -> 0$
  limit is the right benchmark for a bound but not a claim about any
  particular finite $a$.
+ *Model F is analytical, not numerical, in this pass.* The cone-partition
  figure and correlation sweep proposed in the original plan remain open
  work.
+ *Independent resources per good, still.* Coupling channels through a shared
  underlying resource base would reopen the decoupling result of
  @sec:modelD by a different route; noted, not explored.
+ *The MSY theorem's scope.* @msytheorem needs only a scalar tunable flux and
  the specific logistic-plus-linear-uptake resource pair; it is not yet
  checked against the Holling type-II resource of Sec.4.5, where the
  algebra has an extra term.

#bibliography("refs.bib", style: "chicago-author-date", title: "References")
