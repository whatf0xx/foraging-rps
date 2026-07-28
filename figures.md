# How the figures were generated

Every figure in `producer-scrounger-models.typ` is produced by a single script,
`figs.py`. There is no manual editing step and no notebook: the `.typ` file
references `figs/*.svg` directly, so regenerating the figures and recompiling
the document is enough to propagate any change.

```sh
.env/bin/python figs.py          # ~95 s, writes figs/*.svg and figs/*.png
typst compile producer-scrounger-models.typ
```

## Which script does what

| Script | Role |
|---|---|
| `dpa.py` | Models A and B: symbolic fixed points, Jacobians, Routh–Hurwitz scan, first integral, invasion averages |
| `blob.py` | Models C and C′: the fast-switching reduction, the 2-D system, the logistic extension, the `a` scan |
| `figs.py` | **all figures**, plus the numerical values quoted in the document |

`figs.py` deliberately **re-states the vector fields** rather than importing
them from `dpa.py`/`blob.py`. Importing either would also execute their symbolic
analysis and printing, and the point of `figs.py` is to be a standalone,
readable record of exactly what was integrated to make each panel. The
duplication is checked by the cross-model consistency tests in §8.7 of the
document and by the regression table in Appendix A — every number in that table
is printed by `figs.py` on each run.

## Dependencies

- **The models need only the standard library.** All integration is fixed-step
  RK4 written out in `rk4()`, on plain Python tuples. This is deliberate: the
  project was set up to be reproducible with `sympy` alone.
- **`matplotlib` (and its `numpy` dependency) are used only for rendering** —
  drawing axes, the contour grid in Figure 1(b), and the eigenvalues in
  `jac_logistic()`. Removing them would cost the figures, not the results.

Installed into the project venv with `.env/bin/python -m pip install matplotlib`
(matplotlib 3.11.1, numpy 2.5.1).

## Rendering conventions

Set once at the top of `figs.py`:

- `svg.fonttype: "path"` — text is converted to outlines. Typst cannot resolve
  matplotlib's fonts, and silent glyph fallback would change every label's
  metrics.
- `font.serif: ["cmr10"]`, `mathtext.fontset: "cm"` — Computer Modern, to match
  the document's Latin Modern Roman body font.
- `axes.unicode_minus: False` — `cmr10` has no U+2212, and leaving this on emits
  a warning per tick label.
- `COL = 3.27 in` and `FULL = 6.85 in` are the one-column and two-column widths
  of the A4 layout in the `.typ` file. Figures are authored at final size and
  placed with `width: 100%`, so nothing is scaled after the fact and font sizes
  in figures match the document.

Colours are consistent throughout: green for the resource, blue for
producers/the scrounging world, orange for scroungers, red for the all-producer
world, purple for aggregates (total population, running averages).

## Figure index

| Fig. | File | Function | What it runs |
|---|---|---|---|
| 1 | `modelA.svg` | `fig_modelA()` | Model A, RK4 $T=400$, $\mathrm{d}t=10^{-3}$ from $(1, 0.1, 0.05)$; panel (b) overlays a `numpy` contour grid of $H$ |
| 2 | `modelA_sweep.svg` | `fig_modelA_sweep()` | Seven Model A runs, $\lambda \in [0.25, 16]$, reporting only $q_\infty$ |
| 3 | `modelB.svg` | `fig_modelB()` | Model B, $T=600$; panel (a) plots only $t \le 150$ |
| 4 | `invasion.svg` | `fig_invasion()` | Lotka–Volterra face $S=0$, $T=4000$, $\mathrm{d}t=2\times10^{-3}$, accumulating $\int\varphi P\,\mathrm{d}t$ inline |
| 5 | `mortality.svg` | `fig_mortality()` | No integration — closed-form $S^\ast(\mu_P)$, $\varphi^\ast(\mu_P)$ |
| 6 | `PofN.svg` | `fig_PofN()` | No integration — just $P(N) = \min(N, aN+1)$ |
| 7 | `buffer.svg` | `fig_buffer()` | **Both worlds**, Model C, $T=4000$, $\mathrm{d}t=10^{-3}$; windowed minima computed on the full trace |
| 8 | `portrait.svg` | `fig_portrait()` | Model C phase portraits, 3 orbits + 1 spiral |
| 9 | `kappa.svg` | `fig_kappa()` | Six runs of the imitation model at finite $\kappa$, with $\mathrm{d}t = \min(2\times10^{-4}, 0.02/\kappa)$ |
| 10 | `optima.svg` | `fig_optima()` | 800-point `a` scan of Model C′ via `eq_logistic()`, plus the closed-form optimum |
| 11 | `logistic.svg` | `fig_logistic()` | Model C′ phase portraits, 2 initial conditions per world |

Figures 7 and 10 are the two full-width floats in the document; they are drawn
at `FULL` width and placed with `#place(top, scope: "parent", float: true)`.
All the others are one column wide.

Each figure is written as both `.svg` (used by the document) and `.png` (for
quick eyeballing during iteration). Only the `.svg` files are referenced by
`producer-scrounger-models.typ`.

## Numerical choices worth knowing about

These bit the figures during development and are the reason several panels look
the way they do.

**Time windows are chosen for legibility, not for the physics.** The oscillation
period in Model C is $2\pi/\sqrt{\lambda\mu} \approx 7$, so plotting all of
$t < 4000$ renders as a solid block of ink. Figure 7(a,b) therefore show the
first ~17 cycles and delegate the long-run claim to the windowed-minimum bars in
panel (c). Figure 3(a) is truncated to $t \le 150$ for the same reason, though
its phase-plane panel uses the full $T = 600$.

**Figure 4 uses a log $T$ axis.** The running mean rings once per cycle, so on a
linear axis the first few hundred time units fill solid and the $1/T$
convergence is invisible.

**Figure 10 does not locate the optimum numerically.** `optimum()` returns the
closed form derived in §7.1 of the document,

$$
a_{\mathrm{opt}} = \frac{2\mu(\lambda - 2f)}{f\lambda K},
\qquad
N^\ast_{\max} = \frac{\lambda K}{4\mu},
\qquad
\varphi^\ast = \frac{K}{2},
$$

and the golden-section search in `fig_optima()` runs only as an assertion
against it. This matters: the maximum is quadratic and extremely flat, so
$N^\ast(a_{\mathrm{opt}} \pm 10^{-4})$ differs from $N^\ast_{\max}$ by $\sim 10^{-9}$
and a search in double precision wanders on rounding noise. An earlier pass that
trusted the search reported a spurious optimum at $a = 0.195$, $N^\ast = 4.9992$;
the correct values at the baseline parameters are exactly $a = 0.2$ and
$N^\ast = 5$. The assertion tolerance is $10^{-4}$ for exactly this reason — a
tighter one fails on noise, not on error.

**`eq_logistic()` solves a quadratic in $N$, not in $u = aN+1$.** The
$u$-quadratic is tidier to write down, but $u \to 1$ as $a \to 0$, so recovering
$N = (u-1)/a$ cancels catastrophically in precisely the limit Figure 10 needs.
The $N$-quadratic degenerates gracefully instead: its leading coefficient
$\to 0$ and the root becomes the linear one, $N^\ast = fK(1-f/\lambda)/\mu$.

**Regime selection.** `eq_logistic()` returns the blob branch only if
$N^\ast \ge N_c = 1/(1-a)$, and otherwise falls back to the all-producer branch.
Points failing that test are not infeasible — they are in the all-producer
regime and must be evaluated with $P(N) = N$. This is what produces the flat
right-hand tail of both curves in Figure 10(a) beyond $a = 0.6875$.

**Denormals in Model A.** $\varphi$ underflows to denormals of order
$10^{-322}$ by $t \approx 200$. Figure 1(a) clips the plotted values at
$10^{-30}$ and shows only $t \le 18$; the underflow is harmless because the populations have long since
frozen, but do not use $\varphi$ in a relative-error test after that point.

## Runtime

About 95 s single-threaded, dominated by three things: the two $T = 4000$ runs
in `fig_buffer()`, the $T = 4000$ Lotka–Volterra run in `fig_invasion()`, and
the six stiff runs in `fig_kappa()` (the $\kappa = 300$ case alone is 1.8 M
steps). Pure-Python RK4 is the cost; nothing here needs an adaptive stepper.

To iterate on a single figure without paying for the rest:

```sh
.env/bin/python -c "import figs; figs.fig_buffer()"
```
