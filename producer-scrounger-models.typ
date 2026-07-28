// producer-scrounger-models.typ
//   Two-column write-up of the producer-scrounger dynamical models.
//   Figures come from figs.py (see figures.md).   Compile:  typst compile <this>

#set document(title: "Producer-scrounger foraging: dynamical models")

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

// coloured aside for the "this is the bit that is easy to get wrong" remarks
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
    Producer--scrounger foraging: dynamical models
  ]
  #v(0.5em)
  #text(size: 9.5pt)[28 July 2026]
  #v(0.9em)
  #block(width: 88%)[
    #set align(left)
    #set text(size: 9pt)
    #set par(justify: true)
    *Summary.* Four nested consumer--resource models of a foraging society split
    into _producers_, who find food, and _scroungers_, who share in others'
    finds. Composition follows @vickeryProducersScroungersGroup1991; the novelty
    here is that the food supply is a dynamical variable rather than a fixed
    abundance, so group size and group composition are determined together with
    the standing stock rather than imposed. The through-line is a single claim:
    #box(inset: (top: 0.35em))[]
    #emph[the scrounger class is a buffer.] It absorbs population growth and
    population fluctuations without converting them into pressure on the
    resource, so a scrounging society can be larger #emph[and] leave more of the
    resource standing than an all-producer society can. Two consequences are
    worth the trouble: the buffer argument turns out to be about #emph[recurrence]
    rather than worst case, and once the resource has a carrying capacity the
    population-maximising and resource-sparing values of the finder's share
    #emph[disagree] --- an endogenous conflict generated purely by the sharing
    rule, with no external ecological cost imposed anywhere in the model.
  ]
]

= The models, and what is shared between them

The four models are nested, in order of increasing structure:

#table(
  columns: (auto, auto, 1fr),
  align: (left, center, left),
  table.header([Model], [State], [Verdict]),
  [*A*. No mortality], [$(phi.alt, P, S)$], [degenerate; integrable],
  [*B*. Separate $mu_P, mu_S$], [$(phi.alt, P, S)$], [stable coexistence focus],
  [*C*. Fast-switching blob], [$(N, phi.alt)$], [2-D; the buffer in closed form],
  [*C$'$*. C, logistic resource], [$(N, phi.alt)$], [depletion measurable],
)

Notation is shared throughout:

#table(
  columns: (auto, 1fr),
  align: (center, left),
  table.header([Symbol], [Meaning]),
  [$phi.alt$], [standing stock of the resource],
  [$P, S$], [numbers of producers and scroungers],
  [$N = P + S$], [total population],
  [$q = S \/ N$], [scrounger fraction],
  [$lambda$], [intrinsic resource growth rate],
  [$f$], [per-capita finding frequency],
  [$a in (0,1)$], [finder's share: fraction of a find the producer keeps],
  [$mu, mu_P, mu_S$], [per-capita death rates],
  [$K$], [resource carrying capacity (Model C$'$ only)],
)

== Intake functions

These come straight from @vickeryProducersScroungersGroup1991, with the fixed
abundance $F$ replaced by the dynamical resource $phi.alt$, and with
$N q -> S$, $N(1-q) -> P$:

$
i_p = f phi.alt (a + (1-a)/(1+S)) = f phi.alt (a S + 1)/(1 + S), \
i_s = f P phi.alt (1-a)/(1+S).
$ <intake>

A producer eats the first $a$ of its own find and shares the rest across the
$1+S$ individuals with a claim on it --- itself plus every scrounger. A
scrounger eats only from that shared pool, which is fed by all $P$ producers.
Setting $i_p = i_s$ and clearing the common $f phi.alt \/ (1+S)$ gives
$a S + 1 = (1-a) P$, i.e. Vickery's indifference point

$ q^* = 1 - a - 1/N, $ <vickery>

the fact against which everything below is measured.

== The resource equation

The society harvests at a rate proportional to the number of _producers_.
Scroungers find nothing themselves; they only redistribute. So

$ (dif phi.alt)/(dif t) = (lambda - f P) phi.alt . $ <resource>

This is the pivot of the whole write-up, and it is worth stating on its own
before any analysis:

#claim[
  *The resource only ever sees $P$, never $N$.* Every result below is some
  consequence of the gap that the sharing rule opens between the population that
  eats and the population that harvests.
]

= Model A --- the bare system

== Equations

$
(dif phi.alt)/(dif t) = (lambda - f P) phi.alt, quad
(dif P)/(dif t) = P i_p, quad
(dif S)/(dif t) = S i_s .
$ <modelA>

A note on reading the source system: it is written with $dif S \/ dif t = i_s$
but then given the expression $f P S phi.alt (1-a)\/(1+S)$, which is $i_s dot S$.
I take the latter --- per-capita intake times population, symmetric with the $P$
equation.

== Fixed points: a degenerate plane

$dif P \/ dif t = 0$ requires $phi.alt = 0$ or $P = 0$, since
$(a S+1)\/(1+S) > 0$ always. But if $phi.alt > 0$ and $P = 0$ then
$dif phi.alt \/ dif t = lambda phi.alt > 0$, a contradiction. Therefore _every_
equilibrium has $phi.alt = 0$, with $P, S$ free:

$ E(P_0, S_0) = (0, P_0, S_0), quad P_0, S_0 >= 0 . $ <planeA>

The equilibrium set is the entire two-dimensional plane $phi.alt = 0$ --- a
degenerate continuum, not isolated points. *There is no coexistence
equilibrium.* With no death term, $dif P\/dif t, dif S\/dif t >= 0$ always:
both populations are monotonically non-decreasing, so nothing can balance them.

== Eigenstability on the plane

The Jacobian at $E(P_0, S_0)$ has only its first column non-zero,
$J_0 = bold(c) thin bold(e)_phi.alt^sans(T)$, with

$
bold(c) = (lambda - f P_0, thin (f P_0 (a S_0+1))/(1+S_0), thin
  (f P_0 S_0 (1-a))/(1+S_0))^sans(T),
$ <cvec>

so the spectrum is ${lambda - f P_0, 0, 0}$. Three things follow.

The *two zero eigenvalues are geometric artefacts*. Any direction tangent to a
set of equilibria is a zero mode. They carry no stability information: the
linearisation is blind to drift _along_ the plane, which is the only thing that
actually happens.

The *one real eigenvalue $lambda - f P_0$* splits the plane. For
$P_0 > lambda\/f$ it is negative and the point is attracting --- over-harvesting,
the resource cannot recover, the population freezes at finite size; this is the
true $omega$-limit. For $P_0 < lambda\/f$ it is positive and repelling: any seed
of resource grows and the trajectory leaves along $bold(c)$. At
$P_0 = lambda\/f$ the point is fully degenerate.

The eigenvector is $bold(c)$ itself, with non-zero $P$ and $S$ components:
perturbing $phi.alt$ off zero necessarily drags the populations with it. It is
not a "vertical" mode. The spectrum is real throughout --- nothing oscillates.

#figure(
  image("figs/modelA.svg", width: 100%),
  caption: [
    Model A at $f=1$, $a=0.4$, $lambda=1$, from $(phi.alt, P, S) = (1, 0.1,
    0.05)$. *(a)* Once $P$ crosses $lambda\/f$ the resource decays and
    $integral phi.alt dif t$ converges, so the rescaled time $tau$ of
    @rescale has a finite horizon and the populations freeze --- here at
    $P_infinity = 4.637$, $S_infinity = 0.609$. *(b)* The same orbit in the
    $(P,S)$ plane, on top of level curves of the first integral $H$ (grey). The
    trajectory slides one way along a single level set and stops; it never
    reaches the $q -> 1-a$ asymptote.
  ],
) <fig:modelA>

== The system is integrable

Since $phi.alt > 0$ is invariant, rescale time by $dif tau = phi.alt dif t$. The
population equations then lose $phi.alt$ entirely:

$
(dif P)/(dif tau) = (f P (a S + 1))/(1+S), quad
(dif S)/(dif tau) = (f P S (1-a))/(1+S),
$ <rescale>

a closed planar system that drives the resource but is not driven by it.
Dividing the two and separating,

$
(dif P)/(dif S) = (a S + 1)/(S(1-a))
quad => quad
(1-a) dif P = (a + 1/S) dif S,
$ <separate>

which integrates immediately to $(1-a)P = a S + ln S + "const"$. So there is a
*first integral*

$
H(P,S) = (1-a)P - a S - ln S,
quad (dif H)/(dif t) = (dif H)/(dif tau) = 0 .
$ <firstint>

The 3-D flow is confined to cylinders $H = "const"$, traversed monotonically
outward. The "dynamics" is a one-way slide along a fixed orbit, halted by
whatever resource is left. @fig:modelA(b) shows the orbit sitting on one such
level curve; numerically $H$ holds to $4 times 10^(-13)$ over $T = 400$.

== Vickery recovered as a ratio, but never reached

Along an orbit, as $S -> infinity$ the $ln S$ term in @firstint is dominated and
$P approx a S \/(1-a)$, hence

$ q = S/(P+S) --> 1 - a, $ <qlimit>

exactly Vickery's $q^*$ in the large-$N$ limit. The composition equilibrates
while the populations run away: the indifference point is an attractor _of the
ratio_, not an equilibrium of the populations.

But it is never reached. Once $P > lambda\/f$ the resource decays, so
$integral phi.alt dif t$ converges, $tau$ has a finite horizon, and $(P,S)$
freeze. *The realised $q$ therefore stops short of $1-a$*, by an amount set by
how much resource-time the society had before it ate its own resource
(@fig:modelAsweep).

#figure(
  image("figs/modelA_sweep.svg", width: 100%),
  caption: [
    More resource-time, closer to indifference. Final scrounger fraction after
    $T = 400$ against $lambda$, all else as in @fig:modelA. The approach to
    $1-a$ is from below and is never completed at any finite $lambda$.
  ],
) <fig:modelAsweep>

= Model B --- separate mortality rates

== Equations

$
(dif phi.alt)/(dif t) &= (lambda - f P) phi.alt, \
(dif P)/(dif t) &= P (f phi.alt (a S+1)/(1+S) - mu_P), \
(dif S)/(dif t) &= S ((f P phi.alt (1-a))/(1+S) - mu_S) .
$ <modelB>

$mu_P > mu_S$ is the natural reading --- producing is the strategy that costs
effort --- but nothing below assumes an ordering. Write $r = mu_P \/ mu_S$.

== Equilibria

There are three, exactly as many as with a single $mu$: *separate rates create
and destroy nothing structurally.* They are extinction $(0,0,0)$, unstable since
$lambda > 0$; the all-producer world $(mu_P\/f, thin lambda\/f, thin 0)$; and
coexistence,

$
P^* = lambda/f, quad
phi.alt^* = (lambda mu_P - f mu_S)/(a lambda f), \
S^* = 1/a (((1-a) r lambda)/f - 1) .
$ <eqB>

$P^*$ is *pinned by the resource's own turnover alone*, untouched by either
mortality. This is the standard consumer--resource inversion: the consumer's
standing stock is set by the resource's parameters, and vice versa.

== It stops being an indifference condition

Divide the two per-capita balance conditions of @modelB. The common factors
$phi.alt$ and $1\/(1+S)$ cancel:

$
(i_p)/(i_s) = (a S^* + 1)/((1-a) P^*) = (mu_P)/(mu_S), \
"equivalently" quad a S^* + 1 = (1-a) r P^* .
$ <ratioB>

The equilibrium is no longer Vickery's _indifference_ point. It is where the
intake *ratio* offsets the mortality ratio: a strategy that dies faster must
earn proportionally more to hold its share. In composition terms, with
$N = P + S$,

$
q^* = (r(1-a) - 1\/N)/(a + r(1-a))
quad -->_(N -> infinity) quad
(r(1-a))/(a + r(1-a)) .
$ <qB>

At $r = 1$ this collapses *identically* --- verified symbolically, residual
exactly $0$ --- to $q^* = 1 - a - 1\/N$, which is Vickery's finite-$N$ result,
not merely its large-$N$ limit, with $N$ now determined self-consistently rather
than imposed.

== Only the ratio matters for composition

$S^*$ depends on $mu_P, mu_S$ *only through $r$*, and $P^*$ on neither. So $N^*$
and $q^*$ are functions of $r$ alone; the absolute mortality scale enters only
$phi.alt^*$, and linearly. Doubling both rates doubles the standing resource and
leaves the society's size and composition untouched. Keeping the rates separate
is therefore worth it, but it is one meaningful knob ($r$) plus an overall
scale --- not two independent parameters.

#figure(
  image("figs/modelB.svg", width: 100%),
  caption: [
    Model B at $f=1$, $a=0.4$, $lambda=4$, $mu_P = mu_S = 0.2$, from
    $(phi.alt,P,S) = (0.5, 2, 1)$. *(a)* All three variables ring down to the
    coexistence values $(0.375, 4, 3.5)$; damping is weak, at rate $0.0197$
    against an oscillation frequency of $0.896$. *(b)* The full $T=600$ orbit
    projected onto $(P,S)$, spiralling in about the equilibrium ratio line
    @ratioB.
  ],
) <fig:modelB>

== Feasibility, and a counter-intuitive sign

Requiring $S^* > 0$ in @eqB gives

$ (1-a) lambda mu_P > f mu_S . $ <feasB>

*Raising producer mortality widens the scrounging niche* (@fig:mortality).
$mu_P$ sets the standing resource level, so $phi.alt^*$ rises with it, while
$P^*$ stays pinned; each surviving producer therefore finds more and has more
surplus to share.

#caution[
  *Treat this as the result most likely to be an artefact.* It follows directly
  from $P^*$ being donor-controlled by @resource. It would change if producers
  also depressed the resource through handling time, or if the resource growth
  were logistic rather than exponential (@sec:Cprime).
]

#figure(
  image("figs/mortality.svg", width: 100%),
  caption: [
    The counter-intuitive sign of §3.5. As producer mortality rises at fixed
    $mu_S$, the producer stock $P^* = lambda\/f$ does not move at all, while both
    the standing resource and the scrounger population increase without bound.
    Killing producers is good for scroungers because it is good for the
    resource.
  ],
) <fig:mortality>

== Stability

The trace at the interior point is *exactly*

$ op("tr") J^* = - (S^* mu_S)/(1 + S^*) < 0 $ <traceB>

(verified symbolically), so the equilibrium can never be a pure repeller. Full
stability needs the Routh--Hurwitz conditions on the characteristic polynomial
$m^3 + c_1 m^2 + c_2 m + c_3$, namely $c_1, c_3 > 0$ and $c_1 c_2 > c_3$. A scan
of 1687 feasible parameter sets found 0 violations.

#claim[
  *The coexistence point is asymptotically stable wherever it exists*: no Hopf
  bifurcation, no limit cycle, no bistability. Spectra are always one negative
  real eigenvalue plus a weakly damped complex pair --- a stable focus.
]

At $f=1$, $a=0.4$, $lambda=4$:

#table(
  columns: (auto, auto, auto, auto, auto, auto),
  align: (center + horizon,) * 6,
  table.header([$mu_P$], [$mu_S$], [$r$], [$phi.alt^*$], [$S^*$], [$q^*$]),
  [0.2], [0.2], [1.00], [0.3750], [3.5], [0.4667],
  [0.4], [0.2], [2.00], [0.8750], [9.5], [0.7037],
  [0.2], [0.4], [0.50], [0.2500], [0.5], [0.1111],
  [0.6], [0.1], [6.00], [1.4375], [33.5], [0.8933],
  [0.1], [0.6], [0.17], [---], [---], [infeasible],
)

$P^* = 4$ in every feasible row. Eigenvalues in the first row are
$-0.0197 plus.minus 0.8960 i$ and $-0.1162$.

== What happened to the first integral

$H$ is no longer conserved, but it fails in a structured way. Differentiating
@firstint along @modelB, the intake terms cancel exactly as they did in
@separate and only the mortality terms survive:

$ (dif H)/(dif t) = mu_S (a S + 1) - mu_P (1-a) P, $ <dHB>

a _linear_ function of $(P,S)$ that vanishes precisely on the equilibrium
condition @ratioB. Mortality does not perturb Model A's conservative orbits
randomly: it adds a drift transverse to the level curves of $H$, inward on one
side of that line and outward on the other. *This is the mechanism that turns
Model A's one-way slide into a spiral*, and the sign of $dif H\/dif t$ decides
which way it winds.

== Invading an all-producer world

On the face $S = 0$ the system is exactly Lotka--Volterra,

$
(dif phi.alt)/(dif t) = (lambda - f P) phi.alt, quad
(dif P)/(dif t) = P(f phi.alt - mu_P),
$ <lv>

a neutral centre at $(mu_P\/f, thin lambda\/f)$ surrounded by closed orbits.
*An all-producer society does not sit still --- it cycles.* So the invasion
criterion has to be a time-average over a cycle, not a local eigenvalue.

Per-capita scrounger growth on the face is $f P phi.alt (1-a) - mu_S$, so we
need $chevron.l phi.alt P chevron.r$. On any closed orbit the average of a time
derivative of a bounded periodic quantity vanishes, so from @lv,

$
chevron.l (dif phi.alt)/(dif t) chevron.r = 0
&quad => quad chevron.l phi.alt P chevron.r = lambda chevron.l phi.alt chevron.r \/ f, \
chevron.l (dif ln P)/(dif t) chevron.r = 0
&quad => quad chevron.l phi.alt chevron.r = mu_P \/ f,
$ <averages>

and combining the two,

$
chevron.l phi.alt P chevron.r = (lambda mu_P)/(f^2), quad
chevron.l s chevron.r = ((1-a) lambda mu_P)/f - mu_S .
$ <invasion>

This is *exactly* the feasibility condition @feasB, and exactly the local
eigenvalue at the centre. It holds on _every_ cycle: the amplitude of the
producer--resource oscillation does not affect whether scroungers can get in
(@fig:invasion). The transition at $(1-a)lambda mu_P = f mu_S$ is a
*transcritical exchange of stability* --- the dynamical version of the claim
that all-producer populations are invadable, but now made conditional on
resource renewal rather than automatic.

#figure(
  image("figs/invasion.svg", width: 100%),
  caption: [
    The cycle average of @invasion, measured on a large-amplitude
    Lotka--Volterra orbit (inset) from $(phi.alt,P) = (0.5, 2)$ with $lambda=4$,
    $mu_P=0.2$. The running mean rings once per cycle and converges as $1\/T$ to
    the predicted $lambda mu_P \/ f^2 = 0.8$, reaching $0.80033$ at $T=4000$.
    The implied invasion exponent is $+0.28020$ at $mu_S = 0.2$; it changes sign
    at $mu_S = 0.48$.
  ],
) <fig:invasion>

= Model C --- the fast-switching "blob"

The limit of interest: the population is a single mass $N$, and every individual
can re-choose its strategy at any instant, for free.

== The reduction

Free instantaneous switching means composition is always at indifference, so $q$
stops being a state variable and becomes a function of $N$:

$ q^*(N) = 1 - a - 1/N . $ <qstarC>

Substituting back, $S = N q^* = N(1-a) - 1$, so the sharing denominator
collapses to $1 + S = N(1-a)$ and everything simplifies hard. The producer count
is $P = N - S$, and the common intake follows from @intake:

$
P(N) = a N + 1, quad
i(N, phi.alt) = f phi.alt (a + 1/N)
$ <PofN>

(verified symbolically: $i_p = i_s = i$ at $q^*(N)$).

*Validity.* $q^* >= 0$ needs $N >= N_c := 1\/(1-a)$. Below $N_c$ the group is
too small for pooling to beat self-feeding --- $i_p > i_s$ for every $q$ --- and
everyone produces. The two branches meet continuously, with a kink, at $N_c$,
since $a N_c + 1 = N_c$ there:

$ P(N) = min(N, thin a N + 1). $ <Pmin>

#figure(
  image("figs/PofN.svg", width: 100%),
  caption: [
    The entire mechanism, in one line. Harvest pressure is $f P$, and in a
    scrounging society $P$ grows with $N$ at slope $a < 1$ rather than slope 1.
    The shaded wedge is the scrounger class: population that eats but does not
    harvest. Below $N_c = 1\/(1-a)$ the wedge is empty and the two worlds
    coincide. Here $a = 0.4$.
  ],
) <fig:PofN>

== The 2-D system

The group's total intake is just its producers' total find rate $f phi.alt P$;
sharing moves food around inside the group but does not create any. So with a
per-capita death rate $mu$ the whole model is

$
(dif N)/(dif t) = f phi.alt P(N) - mu N, quad
(dif phi.alt)/(dif t) = (lambda - f P(N)) phi.alt,
$ <modelC>

and *the entire difference between a scrounging society and an all-producer one
is the function $P(N)$*: $P = N$ with $dif P\/dif N = 1$ in the all-producer
world, against $P = a N + 1$ with $dif P \/ dif N = a < 1$ in the blob. The
resource cannot tell the difference between a society of 4 producers and a
society of 7.5 people of whom 4 produce.

== Equilibria and stability

Setting @modelC to zero on each branch:

#table(
  columns: (auto, auto, auto),
  align: (left, center, center),
  table.header([], [all-producer], [scrounging blob]),
  [$N^*$], [$lambda\/f$], [$(lambda - f)\/(a f)$],
  [$phi.alt^*$], [$mu\/f$], [$mu(lambda-f)\/(a f lambda)$],
  [$op("tr")$], [$0$], [$-mu f\/lambda$],
  [$det$], [$lambda mu$], [$mu(lambda - f)$],
  [eigenvalues], [$plus.minus i sqrt(lambda mu)$], [complex, $op("Re") < 0$],
  [character], [*neutral centre*], [*stable focus*],
)

Two consistency checks are worth noting. The blob equilibrium coincides
_exactly_ with Model B's coexistence point at $mu_P = mu_S$; and it sits above
$N_c$ precisely when $(1-a)lambda > f$, which is Model B's feasibility condition
@feasB at $r = 1$.

Both improvements are the *same factor*:

$
(N^*_"scr")/(N^*_"prod") = (phi.alt^*_"scr")/(phi.alt^*_"prod")
= (1 - f\/lambda)/a, \
"which exceeds 1" quad <==> quad (1-a) lambda > f .
$ <ratioC>

At $f=1$, $a=0.4$, $lambda=4$, $mu=0.2$ this is a factor $1.875$ in both: $N^*$
goes $4 -> 7.5$ and $phi.alt^*$ goes $0.2 -> 0.375$. The per-capita footprint
$f P\/N$ falls from $f = 1$ to $f(a + 1\/N) = 0.533$, while the per-capita
standing resource $phi.alt^*\/N^* = mu\/lambda$ is *identical* in the two
worlds. The qualitative change is in the trace (@fig:portrait): scrounging
supplies damping at rate $mu f\/(2 lambda)$ to a system that had none.

#figure(
  image("figs/portrait.svg", width: 100%),
  caption: [
    Model C phase portraits at $f=1$, $a=0.4$, $lambda=4$, $mu=0.2$. *(a)* The
    all-producer world is a neutral centre: three initial conditions, three
    closed orbits, no decay. *(b)* Scrounging makes the trace negative and the
    same system spirals in. Stars mark the equilibria.
  ],
) <fig:portrait>

== The fast-switching limit is a real limit

Model C is an idealisation, and it needs checking against a finite switching
rate. Add imitation at rate $kappa$ to Model B with $mu_P = mu_S = mu$:

$
(dif P)/(dif t) &= P(i_p - mu) + kappa (P S)/N (i_p - i_s), \
(dif S)/(dif t) &= S(i_s - mu) - kappa (P S)/N (i_p - i_s),
$ <switch>

where the switching terms are equal and opposite, so switching conserves $N$ and
only births and deaths change it. As $kappa -> infinity$ the composition should
be slaved to the slow manifold $q = q^*(N)$ and @switch should reduce to
@modelC. It does, but only above a threshold (@fig:kappa) --- and the obvious
ways of testing it do not work at all, which is discussed in @sec:kappa-test.

#figure(
  image("figs/kappa.svg", width: 100%),
  caption: [
    Validating the reduction. The slaving gap $sup_t |q(t) - q^*(N(t))|$,
    measured over $t in [5, 120]$ from a start exactly on the slow manifold,
    decays like $1\/kappa$ --- but only for $kappa gt.tilde 30$. Below that
    (shaded) switching is no faster than birth and death, there is no timescale
    separation, and the blob is simply not the right reduction.
  ],
) <fig:kappa>

= Model C$'$ --- logistic resource, where depletion means something
<sec:Cprime>

With exponential resource growth $phi.alt$ has no ceiling and "depletion" has no
scale; only ratios are meaningful. Give the resource a carrying capacity,

$
(dif phi.alt)/(dif t) = lambda phi.alt (1 - phi.alt/K) - f P(N) phi.alt,
$ <logres>

and $phi.alt^*\/K$ --- the fraction of the pristine stock left standing ---
becomes an honest depletion measure.

*All-producer.* $phi.alt^* = mu\/f$, unchanged by $K$, and
$N^* = lambda(K f - mu)\/(K f^2)$.

*Blob.* The two equilibrium conditions are $f phi.alt (a N+1) = mu N$ and
$phi.alt = K(1 - f(a N+1)\/lambda)$. Eliminating $phi.alt$, expanding, and
dividing through by the common factor $a$ gives a quadratic in $N$ directly:

$
A N^2 + B N + C = 0, quad A = (a^2 f^2 K)/lambda, \
B = (2 a f^2 K)/lambda - a f K + mu, quad C = -f K (1 - f/lambda).
$ <quadC>

taking the positive root, which exists since $C < 0$. It is worth doing the
elimination in $N$ rather than in $u = a N + 1$: the $u$-quadratic is tidier to
write down but $u -> 1$ as $a -> 0$, so recovering $N = (u-1)\/a$ cancels
catastrophically in exactly the limit that matters below. In @quadC the same
limit is benign --- $A -> 0$ and the root degenerates smoothly to the linear one
$N^* = -C\/B = f K(1 - f\/lambda)\/mu$.

At $f=1$, $a=0.4$, $lambda=4$, $mu=0.2$, $K=1$:

#table(
  columns: (auto, auto, auto, auto, auto),
  align: (left, center, center, center, center),
  table.header([world], [$N^*$], [$phi.alt^*\/K$], [$q^*$], [$f P\/N$]),
  [all-producer], [3.200], [*20.0%*], [0], [1.000],
  [scrounging], [4.330], [*31.7%*], [0.369], [0.631],
)

That is *1.35$times$ the population on 1.59$times$ the standing resource*. Note
also the qualitative change in stability (@fig:logistic): with a logistic
resource the all-producer world is _already_ self-damping, a stable spiral with
eigenvalues $-0.400 plus.minus 0.693 i$, and scrounging damps it enough to kill
the oscillation outright --- the spiral becomes a node, $-0.568$ and $-0.773$.

#figure(
  image("figs/logistic.svg", width: 100%),
  caption: [
    Model C$'$ at the baseline parameters. Both worlds are now stable, but
    scrounging changes the character of the approach: the all-producer world
    spirals, the scrounging world comes in as a node. Stars mark the equilibria;
    two initial conditions each.
  ],
) <fig:logistic>

= The buffer mechanism

This is the conceptual core, and it is worth stating precisely, because the
obvious phrasings of it are wrong.

*Scrounging does not reduce the harvest.* At equilibrium the resource equation
pins total harvest pressure at $f P^* = lambda$ in the exponential model, and at
$f P^* = lambda(1 - phi.alt^*\/K)$ in the logistic one --- in *both* worlds. A
scrounging society harvests just as hard as an all-producer one. In absolute
terms it harvests harder, because it does so from a larger standing stock: at
the baseline parameters the total flow $f P^* phi.alt^*$ is $0.8$ in the
all-producer world against $1.5$ in the blob.

*What scrounging changes is the exchange rate between population and harvest
pressure.* Because $P(N) = a N + 1$,

$
(partial "harvest pressure")/(partial "population") = f (dif P)/(dif N) = f a
quad "instead of" quad f .
$ <exchange>

A fraction $(1-a)$ of every additional person is absorbed into the scrounger
class and costs the resource *nothing*. Equivalently, whatever harvest the
resource will tolerate, that harvest now supports

$ N^* = (P^* - 1)/a quad "instead of" quad N^* = P^*, $ <buffersize>

with the buffer itself standing at $S^* = N^*(1-a) - 1$.

*The dynamic version is the stronger claim.* When $N$ overshoots, the surplus
population goes into _scrounging_ rather than producing, so harvest pressure
does not overshoot with it. The scrounger class absorbs population fluctuations
without transmitting them to the resource. Quantitatively, with an exponential
resource the all-producer world is a neutral oscillator: it never settles, and
returns to the _same_ resource minimum every cycle, forever. In simulation
(@fig:buffer) the all-producer minimum is $phi.alt = 0.000629$ in _every_ window
from $t=0$ to $t=4000$, while the scrounging world hits $0.000740$ once during
its initial overshoot and thereafter never drops below $0.3655$, settling at
$0.375$. With a logistic resource, scrounging removes the oscillation entirely.

#place(top, scope: "parent", float: true, clearance: 1.2em)[
  #figure(
    image("figs/buffer.svg", width: 100%),
    caption: [
      The buffer, and the honest version of the claim. Both worlds run from the
      _same_ initial condition $(N, phi.alt) = (2, 0.6)$ with $f=1$, $a=0.4$,
      $lambda=4$, $mu=0.2$, and differ only in whether $P(N) = N$ or
      $P(N) = min(N, a N+1)$. *(a)* The scrounging world overshoots to
      $N approx 15.7$ --- much higher than the all-producer peak of $7.43$ ---
      and then damps to $N^* = 7.5$, while the all-producer world oscillates
      about $N^* = 4$ forever. *(b)* The resource, log scale. Both crash
      comparably on the first overshoot; the difference is that the all-producer
      world crashes _again, every cycle_. *(c)* Minimum $phi.alt$ within four
      successive time windows. The all-producer world returns to $6.29 times
      10^(-4)$ in every window; the scrounging world does so once and never
      again. A _global_ minimum over the whole run would report $0.000629$
      against $0.000740$ and appear to refute the thesis --- the windowing is
      what carries the argument.
    ],
  ) <fig:buffer>
]

#caution[
  *What this does not show.* Scrounging does not make the first crash shallower.
  From the same initial condition both worlds draw the resource down comparably
  during the initial overshoot ($0.000629$ against $0.000740$); the scrounging
  world overshoots to $N approx 15.7$ against $7.43$, and that larger overshoot
  costs a comparable dip. *The conservation argument is about recurrence and
  steady state, not about the worst case.* Turning it into a survival claim
  requires a stochastic version in which the recurring minimum is what generates
  extinction risk --- which is precisely where the recurrence argument bites,
  since an all-producer society revisits its minimum indefinitely while a
  scrounging one passes through once.
]

= The two optima disagree

Everything so far says scrounging is good for both the population and the
resource. That is an artefact of the exponential resource, where @ratioC scales
$N^*$ and $phi.alt^*$ by the *same* factor and both are therefore maximised by
$a -> 0$. Once the resource has a carrying capacity the two objectives come
apart. Scan $a$ in Model C$'$ at $f=1$, $lambda=4$, $mu=0.2$, $K=1$:

#table(
  columns: (auto, auto, auto, auto),
  align: (center + horizon,) * 4,
  table.header([$a$], [$N^*$], [$phi.alt^*\/K$], [$q^*$]),
  [$-> 0$], [3.750], [0.750], [$-> 0.733$],
  [0.05], [4.222], [0.697], [0.713],
  [0.10], [4.641], [0.634], [0.685],
  [*0.20*], [*5.000*], [0.500], [0.600],
  [0.30], [4.768], [0.392], [0.490],
  [0.40], [4.330], [0.317], [0.369],
  [0.60], [3.495], [0.226], [0.114],
  [0.6875], [3.200], [0.200], [0 (boundary)],
)

== Population has an interior optimum

$N^*(a)$ is maximised in the interior (@fig:optima(a)), and the optimum is
available in closed form. Write @quadC as $F(a, N) = 0$; then
$dif N^*\/dif a = -F_a \/ F_N$, so the maximum needs $F_a = 0$:

$
F_a = (2 a f^2 K)/lambda N^2 + ((2 f^2 K)/lambda - f K) N = 0, \
"so" quad N = (lambda\/2 - f)/(a f) .
$ <Fa>

Substituting back into $F = 0$ and solving for $a$ gives, remarkably cleanly,

$
a_"opt" = (2 mu (lambda - 2f))/(f lambda K), quad
N^*_max = (lambda K)/(4 mu), quad
phi.alt^* = K/2 .
$ <optimum>

The middle result is worth staring at. At the optimum $a N^* + 1 = lambda\/(2f)$,
so $f P^* = lambda\/2$ and the standing stock sits at exactly half of carrying
capacity --- *the population-maximising finder's share is precisely the one that
holds the resource at maximum sustainable yield*, with harvest $lambda K \/ 4$.
This is not built in anywhere; it falls out of the sharing rule. At the baseline
parameters $a_"opt" = 0.2$ exactly, giving $N^* = 5$ and $phi.alt^*\/K = 0.5$.

The finder's share is thus a genuine trade-off, not something to minimise. Too
large and pooling stops paying: at $a = 1 - f^2 K\/(lambda(f K - mu)) = 0.6875$
the scrounger class vanishes and the blob merges back into the all-producer
world at $N^* = N_c = 3.2$. Too small and the finder cannot retain enough for
producing to be worth it, so the producer core --- and with it the whole group's
intake --- shrinks toward $N^* -> f K(1 - f\/lambda)\/mu = 3.75$.

== But conservation has no interior optimum

$phi.alt^*\/K$ falls monotonically in $a$ across the entire feasible range
(@fig:optima(a)). The resource-sparing optimum is the corner $a -> 0$, giving
$phi.alt^*\/K -> 1 - f\/lambda = 0.75$. So

#[
  #set math.equation(numbering: none)
  $
  "max population:" & quad a = 0.2, & N^* = 5.00, & phi.alt^*\/K = 0.50, \
  "max conservation:" & quad a -> 0, & N^* = 3.75, & phi.alt^*\/K = 0.75.
  $
]

#place(top, scope: "parent", float: true, clearance: 1.2em)[
  #figure(
    image("figs/optima.svg", width: 100%),
    caption: [
      The two objectives disagree. Model C$'$ at $f=1$, $lambda=4$, $mu=0.2$,
      $K=1$, scanning the finder's share $a$. *(a)* Population $N^*$ (purple,
      left axis) peaks in the interior at the closed-form optimum @optimum,
      $a = 0.2$; the standing resource $phi.alt^*\/K$ (green, right axis) falls
      monotonically, so its optimum is the corner $a -> 0$. Past $a = 0.6875$
      the scrounger class is empty and both curves sit at the all-producer
      values. *(b)* The same information as a trade-off curve, parameterised by
      $a$: no value of $a$ reaches both corners, and the all-producer world is
      strictly dominated --- it is inside the frontier on both axes at once. The
      population optimum is exactly the point where the resource sits at
      maximum sustainable yield, $phi.alt^* = K\/2$.
    ],
  ) <fig:optima>
]

*Both still beat the all-producer world on both counts* --- $N^* = 3.2$ and
$phi.alt^*\/K = 0.20$ --- so the case for _some_ scrounging is unambiguous. In
@fig:optima(b) the all-producer point sits strictly inside the frontier: it is
dominated on both axes simultaneously, which is the cleanest statement of the
buffer argument available anywhere in this write-up. The disagreement is about
_how much_. A society tuned to maximise its own numbers leaves half the resource
standing; one tuned to spare the resource carries 25% fewer people. There is no
$a$ that does both, and the gap between them is the interesting object: a
genuine, endogenous conflict between group size and resource conservation,
generated purely by the sharing rule, with no external ecological cost imposed
anywhere in the model.

Note finally that this conflict is invisible in the exponential model. *A
carrying capacity is required for the two objectives to separate at all*, which
is the main reason Model C$'$ earns its place.

= Simulations needed to validate the properties

Each entry gives what to run, what to measure, what it should show, and how it
can mislead you. All numerics are fixed-step RK4 in pure Python (see
`figures.md`); no adaptive stepping is needed anywhere except §8.4.

== Model A --- first integral and collapse

*Run.* RK4, $dif t = 10^(-3)$, $T = 400$, from $(phi.alt,P,S) = (1, 0.1, 0.05)$,
$f=1$, $a=0.4$, $lambda=1$.
*Measure.* $H = (1-a)P - a S - ln S$ along the trajectory; final $(P,S)$;
$q_infinity$.
*Expect.* $H$ constant to integration error, here $3.03573$ with a total drift of
$4 times 10^(-13)$; $phi.alt -> 0$ once $P > lambda\/f$; $P, S$ converging to
finite limits $4.637$ and $0.609$; $q_infinity = 0.116 < 1 - a$ strictly. Also
run a $lambda$ sweep to show $q_infinity -> 1-a$ from below.
*Pitfall.* $phi.alt$ underflows to denormals ($tilde 10^(-322)$) by $t approx
200$. Harmless here, since the populations have long frozen, but do not read the
underflow as a numerical failure and do not use $phi.alt$ in a relative-error
convergence test.

== Model B --- Routh--Hurwitz over the feasible region

*Run.* No integration. Symbolically form $c_1, c_2, c_3$ of the characteristic
polynomial at the interior equilibrium, then evaluate over a grid: $lambda in
{0.5, 1, 2, 4, 8, 20, 50}$, $a in {0.05, ..., 0.95}$, $mu_P, mu_S in
{0.02, ..., 3}$, $f in {0.5, 1, 3}$, skipping sets that violate @feasB.
*Expect.* $c_1, c_3 > 0$ and $c_1 c_2 > c_3$ everywhere: 1687 feasible sets,
0 violations.
*Pitfall.* `Matrix.charpoly()` in `sympy` defaults to a generator named
`lambda`, which *silently collides* with a symbol called `lambda`, producing a
degree-0 polynomial and one coefficient instead of four. Always pass an explicit
generator: `J.charpoly(m)`.

== Model B --- invasion averaged over cycles

*Run.* Integrate the $S = 0$ face only, from a strongly off-equilibrium start,
e.g. $(phi.alt, P) = (0.5, 2.0)$ with $lambda=4$, $mu_P=0.2$; $T = 4000$,
$dif t = 2 times 10^(-3)$, accumulating $integral phi.alt P dif t$.
*Measure.* $chevron.l phi.alt P chevron.r$ and the implied invasion exponent
$(1-a) chevron.l phi.alt P chevron.r - mu_S$.
*Expect.* $chevron.l phi.alt P chevron.r -> lambda mu_P \/ f^2$ _regardless of cycle
amplitude_: $0.80033$ against $0.8$.
*Pitfall.* Integrate the face with $S$ held at exactly 0, not with a small seed;
a seed grows or decays and contaminates the average with its own feedback. The
averaging error falls only as $1\/T$ --- one cycle's worth --- so use many
periods, and plot against $log T$ or the ringing hides the convergence
(@fig:invasion).

== Model C --- validating the fast-switching limit
<sec:kappa-test>

This is the one that is easy to get wrong. Integrate @switch and check that
$kappa -> infinity$ recovers @modelC.

*The right measure is the slaving gap*, $sup_t |q(t) - q^*(N(t))|$, started
_on_ the slow manifold ($q(0) = q^*(N(0))$ exactly, e.g. $N_0 = 6$,
$phi.alt_0 = 0.375$) and measured over $t in [5, 120]$ so that no initial layer
contaminates it.
*Expect* asymptotic $1\/kappa$ decay:

#table(
  columns: (auto,) * 7,
  align: (center + horizon,) * 7,
  table.header([$kappa$], [1], [3], [10], [30], [100], [300]),
  [gap $times 10^3$], [14.1], [14.4], [10.8], [5.49], [1.97], [0.691],
  [ratio], [---], [0.98], [1.34], [1.96], [2.79], [2.85],
)

The ratio approaches the $kappa$ ratio of $approx 3$ only for $kappa gt.tilde
30$. Below that it *saturates*: switching is no faster than birth and death,
there is no timescale separation, and the blob is not the right reduction.
Report the limit with that condition attached.

#caution[
  *Two ways this test fails silently.* (i) *Comparing endpoints proves nothing.*
  The equilibrium is identical for _every_ $kappa > 0$, because indifference is
  exactly where the switching flow in @switch vanishes. Any $kappa$, even $0.3$,
  gives agreement to $10^(-8)$ at $t = 300$. (ii) *Comparing whole trajectories
  is misleading.* Damping is weak ($mu f \/ 2 lambda = 0.025$), so tiny path
  differences show up as phase drift growing over hundreds of time units;
  $sup|N - N_"blob"|$ stays at $O(1)$ and does _not_ decrease cleanly with
  $kappa$. That is a property of the system, not an error in the reduction.
]

*Numerical note.* Use $dif t <= min(2 times 10^(-4), 0.02\/kappa)$; the
switching term stiffens with $kappa$.

== Model C --- the buffer claim

*Run.* Both worlds from the _same_ initial condition ($N = 2$, $phi.alt = 0.6$),
$T = 4000$, $dif t = 10^(-3)$, with $P(N) = min(N, a N+1)$ against $P(N) = N$ as
the only difference.
*Measure.* $min phi.alt$ *windowed* --- over $[0,200]$, $[200,1000]$,
$[1000,2000]$, $[2000,4000]$ --- not globally. Also peak $N$, and the settled
$(N^*, phi.alt^*)$.
*Expect.* All-producer: the same minimum $0.000629$ in every window, since a
conservative cycle recurs exactly. Scrounging: $0.000740$ in the first window,
then $>= 0.3655$, settling at $0.375$.
*Pitfall.* A _global_ $min phi.alt$ over the whole run shows $0.000629$ against
$0.000740$ and appears to refute the thesis. The windowing is what carries the
argument; report it that way or the claim is overstated. A second trap is the
plotting: the oscillation period is $2 pi\/sqrt(lambda mu) approx 7$, so
plotting all of $t < 4000$ renders as a solid block --- @fig:buffer shows the
first 17 cycles and delegates the long run to panel (c).

== Model C$'$ --- the two optima

*Run.* No integration needed: solve @quadC for a grid of $a$.
*Measure.* $N^*(a)$ and $phi.alt^*(a)\/K$ on the same grid, plus the feasibility
boundary where $q^* = 0$.
*Expect.* $N^*$ peaked at $a = 0.2$ with $N^* = 5$; $phi.alt^*\/K$ monotone
decreasing; boundary at $a = 0.6875$, where $N^* = N_c = 3.2$ meets the
all-producer solution.
*Pitfall.* Two of them. First, the quadratic has two roots: select the one with
$N^* > 0$, $phi.alt^* > 0$ *and* $q^*(N^*) >= 0$. Points failing the last
condition are not "infeasible" --- they are in the all-producer regime and must
be evaluated with $P(N) = N$ instead. Second, *do not locate the optimum
numerically.* The maximum is quadratic and extremely flat: $N^*(a_"opt" plus.minus
10^(-4))$ differs from $N^*_max$ by $tilde 10^(-9)$, so a golden-section search
in double precision wanders on rounding noise and can return a spurious optimum
a few percent away from the true one. Use the closed form @optimum, and treat
the search only as a sanity check on it.

== Cross-model consistency checks

Cheap, and they caught real errors.

- Model B at $mu_P = mu_S = mu$ must reproduce Model C's equilibrium exactly:
  $N^* = (lambda-f)\/(a f)$, $phi.alt^* = mu(lambda-f)\/(a f lambda)$.
- Model B's coexistence condition must be _identically_ Vickery's
  $q^* = 1-a-1\/N$ at finite $N$ (symbolic residual exactly 0).
- Model C's regime boundary $N^* > N_c$ must coincide with Model B's feasibility
  $(1-a)lambda > f$.
- Model A's $phi.alt = 0$ plane must be invariant and pointwise stationary.

All four pass.

= Caveats and open threads

+ *No strategy switching in Models A and B.* $S = 0$ is invariant there, so
  composition changes only through differential births and deaths. Model C is
  the opposite extreme, instantaneous switching. The finite-$kappa$ imitation
  dynamic @switch interpolates and is the natural place to look for anything the
  two extremes miss.

+ *Donor-controlled resource.* $P^* = lambda\/f$ is pinned by @resource alone,
  which is what drives the counter-intuitive sign of §3.5. Handling time --- a
  Holling type-II functional response --- would break the pinning, and is the
  first thing to test if that result matters.

+ *The exponential resource hides the interesting conflict.* §7 exists only
  because of $K$. Any claim about "preventing depletion" needs a carrying
  capacity to be meaningful at all.

+ *The buffer argument is about recurrence, not worst case.* Making it a
  survival claim requires demographic stochasticity.

+ *$1 + S$ against $1 + N q$.* The sharing denominator is inherited from
  @vickeryProducersScroungersGroup1991 as a headcount with a claim on the find.
  In continuous population terms this is an approximation; a mechanistic
  derivation of the share denominator would be worth doing before pushing the
  small-$N$ behaviour, where the $+1$ dominates, too hard.

+ *Not tested:* spatial structure, group-size effects on $f$, resource
  heterogeneity, or any cost of scrounging beyond $mu_S$. Broader framings of
  social foraging as a decision problem are surveyed in
  @gargUtilizingSocialForaging2026.

#set heading(numbering: "A.1")
#counter(heading).update(0)

= Reference results for regression testing

Baseline $f = 1$, $a = 0.4$, $lambda = 4$, $mu = mu_P = mu_S = 0.2$, $K = 1$.
Every value below is printed by `figs.py` on each run.

#table(
  columns: (1fr, auto),
  align: (left, right),
  table.header([Quantity], [Value]),
  [Model A, $H$ along trajectory ($lambda=1$)], [3.03573],
  [Model A, $H$ drift over $T=400$], [$4.07 times 10^(-13)$],
  [Model A, $q_infinity$ ($lambda = 1$)], [0.11600],
  [Model B, coexistence $(phi.alt, P, S)$], [(0.375, 4, 3.5)],
  [Model B, $q^*$ there], [0.46667],
  [Model B, eigenvalues there], [$-0.0197 plus.minus 0.8960 i$, $-0.1162$],
  [Model B, Routh--Hurwitz scan], [1687 feasible, 0 bad],
  [Model B, $chevron.l phi.alt P chevron.r$ on LV cycle], [0.80033 (pred. 0.8)],
  [Model C, all-producer $N^*$, $phi.alt^*$], [4, 0.2],
  [Model C, all-producer eigenvalues], [$plus.minus 0.8944 i$],
  [Model C, blob $N^*$, $phi.alt^*$], [7.5, 0.375],
  [Model C, blob trace], [$-0.05$],
  [Model C, windowed $min phi.alt$, all-prod.], [$6.2948 times 10^(-4)$],
  [Model C, windowed $min phi.alt$, blob], [$7.403 times 10^(-4)$, 0.3655],
  [Model C, peak $N$, all-prod. / blob], [7.4295 / 15.706],
  [Model C, slaving gap at $kappa = 300$], [$6.91 times 10^(-4)$],
  [Model C$'$, all-producer $N^*$, $phi.alt^*\/K$], [3.2, 0.200],
  [Model C$'$, all-producer eigenvalues], [$-0.400 plus.minus 0.693 i$],
  [Model C$'$, blob $N^*$, $phi.alt^*\/K$, $q^*$], [4.3301, 0.3170, 0.3691],
  [Model C$'$, blob eigenvalues], [$-0.5684$, $-0.7728$],
  [Model C$'$, population optimum], [$a=0.2$, $N^*=5$ exactly],
  [Model C$'$, feasibility boundary $a$], [0.6875 exactly],
)

#bibliography("refs.bib", style: "chicago-author-date", title: "References")
