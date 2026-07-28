# Producer–scrounger foraging as societal dynamics

Dynamical models of a foraging society split into **producers**, who find food,
and **scroungers**, who share in others' finds — coupled to the resource they
consume. Composition follows Vickery et al. (1991); what is added here is that
the food supply is a *dynamical variable* rather than a fixed abundance, so
group size and group composition come out of the model together with the
standing stock instead of being imposed on it.

## The question

Vickery et al. treat group size $N$ as given and ask what fraction $q$ should
scrounge; the answer is the indifference point $q^\ast = 1 - a - 1/N$, where $a$ is
the finder's share. Once the resource is dynamical, $N$ stops being a parameter,
and a different question becomes available:

> Does a non-zero scrounger population let a *larger* population persist on a
> *less depleted* resource — and if so, how much scrounging is best?

## The finding

**Scrounging does not reduce the harvest.** At equilibrium the resource pins
total harvest pressure at $fP^\ast = \lambda$ regardless of how the society is
organised. A scrounging society harvests just as hard; in absolute terms harder,
because it does so from a larger standing stock.

**What scrounging changes is the exchange rate.** Because the resource only ever
sees the *producers*, and free strategy switching makes $P(N) = aN + 1$ rather
than $P(N) = N$, an extra person costs the resource $fa$ instead of $f$. A
fraction $(1-a)$ of every additional person is absorbed into the scrounger class
and costs the resource nothing. That is the buffer.

The dynamic version is the stronger claim: when the population overshoots, the
surplus goes into *scrounging* rather than producing, so harvest pressure does
not overshoot with it.

![The buffer](figs/buffer.png)

Both worlds above start from the same state and differ only in whether
$P(N) = N$ or $P(N) = \min(N, aN+1)$. The scrounging world settles at a
population of 7.5 on a standing stock of 0.375; the all-producer world
oscillates about 4 forever and returns to a resource minimum of
$6.3\times10^{-4}$ *in every time window, indefinitely*. Note panel (c)
carefully — **the argument is about recurrence, not worst case.** Scrounging
does not make the first crash shallower; both worlds crash comparably on the
initial overshoot. What changes is that only one of them does it again.

**Give the resource a carrying capacity and the two objectives come apart.**
This is the part that is invisible without $K$: with exponential growth,
population and standing stock scale by the *same* factor, so both are maximised
by $a \to 0$ and there is no conflict to find.

![The two optima](figs/optima.png)

Population $N^\ast$ has an interior optimum; conservation $\varphi^\ast/K$ does not.
The optimum is exact:

$$
a_\text{opt} = \frac{2\mu(\lambda - 2f)}{f\lambda K},
\qquad
N^\ast_\text{max} = \frac{\lambda K}{4\mu},
\qquad
\varphi^\ast = \frac{K}{2}.
$$

At that point $fP^\ast = \lambda/2$, so **the population-maximising finder's share
is precisely the one that holds the resource at maximum sustainable yield.**
This is not built in anywhere; it falls out of the sharing rule.

So the two optima disagree — $a = 0.2$ for maximum population, $a \to 0$ for
maximum conservation — but *both dominate the all-producer world on both axes at
once*, which is the cleanest statement of the buffer argument available. The
case for *some* scrounging is unambiguous; the disagreement is about how much.

## What is in here

| File | Contents |
|---|---|
| `producer-scrounger-models.typ` | **The report.** Two-column, all equations, 11 figures, validation protocols |
| `producer-scrounger-models.pdf` | Built output (9 pp.) |
| `producer-scrounger-models.md` | The same material as plain markdown, for the notes vault |
| `figures.md` | Which script makes which figure, and the numerical choices behind them |
| `dpa.py` | Models A and B: symbolic fixed points, Jacobians, Routh–Hurwitz scan, first integral, invasion averages |
| `blob.py` | Models C and C′: the fast-switching reduction, the logistic extension, the $a$ scan |
| `figs.py` | Every figure, plus all the numbers in the report's regression table |
| `refs.bib` | Two entries; deliberately local rather than the vault bib |
| `note.md`, `vickery`, `garg` | Symlinks to the source note and papers |

The four models are nested:

| | Model | State | Verdict |
|---|---|---|---|
| **A** | No mortality | $(\varphi, P, S)$ | degenerate; integrable; resource always collapses |
| **B** | Separate $\mu_P, \mu_S$ | $(\varphi, P, S)$ | isolated, always-stable coexistence focus |
| **C** | Fast-switching "blob" | $(N, \varphi)$ | 2-D; the buffer argument in closed form |
| **C′** | C + logistic resource | $(N, \varphi)$ | depletion measurable; the two optima disagree |

## Building

Everything runs from the project venv. `sympy` alone is enough for the analysis;
`matplotlib` is needed only to draw figures.

```sh
.env/bin/python -m pip install sympy matplotlib
```

Then:

```sh
.env/bin/python figs.py                          # ~95 s -> figs/*.svg and *.png
typst compile producer-scrounger-models.typ      # -> producer-scrounger-models.pdf
```

`figs.py` must run before `typst`, since the document references `figs/*.svg`
directly. Both steps are idempotent — rerun either alone after an edit. To
iterate on one figure without paying for the rest:

```sh
.env/bin/python -c "import figs; figs.fig_buffer()"
```

## Reproducing the analysis

The symbolic work is independent of the figures and prints its own results:

```sh
.env/bin/python dpa.py     # Models A, B
.env/bin/python blob.py    # Models C, C'
```

All three scripts assert their own key results, so a silent failure is unlikely:
`dpa.py` checks that $H$ is conserved and that the coexistence condition reduces
*identically* to Vickery's $q^\ast$ at $\mu_P = \mu_S$; `blob.py` checks that
$i_p = i_s$ at $q^\ast(N)$; `figs.py` checks the closed-form optimum against a
golden-section search.

Numerics are hand-rolled fixed-step RK4 in pure Python throughout, so the models
themselves have no third-party dependencies. Appendix A of the report is a
regression table of every quantity the scripts print.

## Caveats

Stated in full in §9 of the report; the two worth knowing before quoting
anything:

- **The buffer argument is about recurrence and steady state, not worst case.**
  Turning it into a survival claim needs demographic stochasticity, where the
  recurring minimum is what generates extinction risk.
- **$P^\ast = \lambda/f$ is donor-controlled** — pinned by the resource equation
  alone. This drives the counter-intuitive result that raising producer
  mortality *widens* the scrounging niche, and it is the first thing that would
  change under a Holling type-II functional response.

## Reference

Vickery, W. L., Giraldeau, L.-A., Templeton, J. J., Kramer, D. L., & Chapman,
C. A. (1991). Producers, scroungers, and group foraging. *The American
Naturalist*, 137(6), 847–863.
