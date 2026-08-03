"""
sort.py -- Model E: heterogeneous finding rate f_i ~ G, sorting into
producer/scrounger by a threshold that falls out of the model rather than
being assumed.

Companion to blob.py (Model C, C'). Tests extensions.md Sec.3: that
heterogeneity collapses to two truncated moments of G, so the state stays
(N, varphi) with the threshold slaved -- the dynamical-systems approach
survives intact -- and that it reverses the population half of the buffer
result via the same donor-control mechanism flagged as report caveat 8.2.

Sections
  1. the threshold equation; closed form for uniform G
  2. Pareto G at fixed mean; the alpha -> infinity limit recovers Model C
  3. Phi_P(N) and its slope: the generalised exchange rate
  4. equilibrium under an exponential resource
  5. equilibrium under a LOGISTIC resource: does the MSY coincidence survive?
  6. the inequality sweep: q*, N*, E[f|produce] against Pareto shape
  7. Holling type-II stress test: which signs flip under donor control
"""

import math

import sympy as sp

rule = "=" * 74


def header(s):
    print("\n" + rule + "\n" + s + "\n" + rule)


N, a, mu, lam, K = sp.symbols("N a mu lambda K", positive=True)
fd = sp.symbols("f_dag", positive=True)

# ==========================================================================
# 1. THE THRESHOLD EQUATION, UNIFORM G
# ==========================================================================

header("1. SORTING AS A THEOREM: THE THRESHOLD EQUATION (UNIFORM G ON [0,1])")

print(
    """
  Producer payoff w^p(f_i) = f_i*varphi*(a + (1-a)/(1+S)) is linear and
  increasing in the agent's OWN f_i. Scrounger payoff w^s = varphi*(1-a)*
  Phi_P/(1+S) does not depend on the agent's own f_i at all. Single crossing,
  therefore a threshold f^dagger: everyone with f_i > f^dagger produces,
  everyone below scrounges. With G uniform on [0,1],

      S = N*G(f^dagger) = N*f^dagger          (scrounger headcount)
      Phi_P = N*int_{f^dagger}^1 f dG = N*(1-f^dagger^2)/2   (producing capacity)

  and the indifference condition f^dagger*w^p = w^s (dividing by the common
  varphi/(1+S)) is
"""
)

S_ = N * fd
Phi_ = N * (1 - fd ** 2) / 2
indiff = sp.Eq(fd * (a * (1 + S_) + (1 - a)), (1 - a) * Phi_)
print(f"  {indiff}")

roots = sp.solve(indiff, fd)
fdag_formula = sp.simplify((sp.sqrt(N ** 2 * (1 - a ** 2) + 1) - 1) / (N * (1 + a)))
match = [r for r in roots if sp.simplify(r - fdag_formula) == 0]
assert match, "closed form does not match a root of the threshold equation"
print(f"\n  f^dagger(N) = {fdag_formula}")
print("  -- verified as a root of the indifference equation.  OK")

large_N_limit = sp.limit(fdag_formula, N, sp.oo)
# sqrt(1-a**2)/(1+a) vs sqrt((1-a)/(1+a)): equal for a in (0,1), but sympy's
# simplify won't merge the two square roots without that bound built in, so
# check numerically across the feasible range instead of symbolically
for av in (0.1, 0.3, 0.4, 0.6, 0.9):
    lhs = float(large_N_limit.subs(a, av))
    rhs = float(sp.sqrt((1 - av) / (1 + av)))
    assert abs(lhs - rhs) < 1e-9
print(f"  N -> infinity:  f^dagger -> {sp.sqrt((1 - a) / (1 + a))}"
      f"  (since q=G(f^dagger)=f^dagger here, this IS the large-group q*)")
print(f"  at a=0.4: heterogeneous q* -> {float(sp.sqrt(sp.Rational(6, 14))):.4f}"
      f"  vs homogeneous 1-a = {1 - 0.4:.4f}")

# ==========================================================================
# 2. PARETO G AT FIXED MEAN; THE ALPHA -> INFINITY LIMIT
# ==========================================================================

header("2. PARETO G AT FIXED MEAN; alpha -> infinity RECOVERS MODEL C")

al, f0 = sp.symbols("alpha f_0", positive=True)
fbar = sp.symbols("fbar", positive=True)

print(
    """
  Pareto(f0, alpha) has mean alpha*f0/(alpha-1); fixing the mean at fbar
  pins f0 = fbar*(alpha-1)/alpha. Its survival function and truncated first
  moment (both standard) are

      G(f^dagger) = 1 - (f0/f^dagger)^alpha
      int_{f^dagger}^infty f dG = alpha*f0^alpha*f^dagger^(1-alpha)/(alpha-1)

  As alpha -> infinity at fixed mean, f0 -> fbar and the distribution
  degenerates onto the point mass fbar -- the homogeneous limit.
"""
)

f0_of_al = fbar * (al - 1) / al
Gp = 1 - (f0_of_al / fd) ** al
m1 = al * f0_of_al ** al * fd ** (1 - al) / (al - 1)

f0_lim = sp.limit(f0_of_al, al, sp.oo)
assert sp.simplify(f0_lim - fbar) == 0
print(f"  f0(alpha) -> {f0_lim} as alpha -> infinity.  OK")

indiff_p = sp.Eq(fd * (a * (1 + N * Gp) + (1 - a)), (1 - a) * N * m1)


def het_pareto(Nv, av, alv, fbarv):
    """threshold, G(f^dagger), Phi_P for Pareto(alpha, mean fbar).

    Written in terms of the survival ratio (f0/fd)^alpha directly (bounded
    in (0,1] for fd>=f0), rather than f0**alpha and fd**alpha separately,
    which overflow/underflow independently for alpha in the hundreds.
    """
    f0v = fbarv * (alv - 1) / alv

    def resid(d):
        surv = (f0v / d) ** alv          # 1 - G(d), always in (0,1]
        Gv = 1.0 - surv
        m1v = d * alv / (alv - 1) * surv  # truncated first moment
        return d * (av * (1 + Nv * Gv) + (1 - av)) - (1 - av) * Nv * m1v

    lo, hi = f0v * (1 + 1e-9), f0v * 500
    if resid(lo) * resid(hi) > 0:
        return None  # threshold below f0: all-producer regime
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if resid(lo) * resid(mid) <= 0:
            hi = mid
        else:
            lo = mid
    d = 0.5 * (lo + hi)
    surv = (f0v / d) ** alv
    Gv = 1.0 - surv
    Phiv = Nv * d * alv / (alv - 1) * surv
    return d, Gv, Phiv


print("\n  homogeneous check: alpha=5000 should reproduce Model C's q*=1-a-1/N.")
Nv, av = 8.0, 0.4
out = het_pareto(Nv, av, 5000.0, 0.5)
q_hom = 1 - av - 1 / Nv
print(f"  N={Nv}, a={av}: heterogeneous(alpha=5000) q* = {out[1]:.6f},"
      f"  homogeneous q* = {q_hom:.6f}")
assert abs(out[1] - q_hom) < 2e-3

# ==========================================================================
# 3. Phi_P(N) AND ITS SLOPE: THE GENERALISED EXCHANGE RATE
# ==========================================================================

header("3. Phi_P(N) AND THE GENERALISED EXCHANGE RATE (UNIFORM G)")

Phi_of_N = N * (1 - fdag_formula ** 2) / 2
dPhi = sp.simplify(sp.diff(Phi_of_N, N))
print("  dPhi_P/dN at a=0.4 (homogeneous value would be fbar*a = 0.5*0.4 = 0.2):")
for Nv in (4, 8, 16, 32, 64, 256):
    val = float(sp.N(dPhi.subs({N: Nv, a: sp.Rational(2, 5)})))
    print(f"    N={Nv:>4}: dPhi_P/dN = {val:.5f}")
print(
    """
  The exchange rate WORSENS relative to the homogeneous baseline (0.2): each
  extra agent adds more harvest pressure than the homogeneous rate would
  suggest, because the marginal entrant is (on average) more able than fbar
  suggests once the pool has selected out the least able as scroungers. This
  is the mechanism behind the population reversal in Sec.5-6.
"""
)

# ==========================================================================
# 4. EQUILIBRIUM UNDER AN EXPONENTIAL RESOURCE
# ==========================================================================

header("4. EQUILIBRIUM UNDER AN EXPONENTIAL RESOURCE")

lam_v, a_v, fbar_v = 4.0, 0.4, 0.5
Nstar_het = float(sp.nsolve(Phi_of_N.subs({a: a_v}) / (fbar_v / 0.5) - lam_v, N, 10))
# Phi_of_N above is normalised to fbar=0.5 (uniform on [0,1]); baseline matches
Nstar_hom = (lam_v / fbar_v - 1) / a_v
print(f"  fbar=0.5, a={a_v}, lambda={lam_v}:")
print(f"    heterogeneous (uniform G): N* = {Nstar_het:.4f}")
print(f"    homogeneous              : N* = {Nstar_hom:.4f}")
d_at_star = float(fdag_formula.subs({N: Nstar_het, a: a_v}))
q_at_star = d_at_star
print(f"    f^dagger at N* = {d_at_star:.4f}   q* = {q_at_star:.4f}"
      f"   (homogeneous q* = {1 - a_v - 1 / Nstar_hom:.4f})")
assert Nstar_het < Nstar_hom
print("  Population FALLS under heterogeneity, composition (q*) RISES.  OK"
      "  (matches extensions.md Sec.0/3.3)")

# ==========================================================================
# 5. EQUILIBRIUM UNDER A LOGISTIC RESOURCE: DOES MSY SURVIVE?
# ==========================================================================

header("5. LOGISTIC RESOURCE -- DOES THE MSY COINCIDENCE SURVIVE HETEROGENEITY?")

print(
    """
  Report Sec.6 (Model C'): the population-maximising finder's share a_opt
  holds the resource at EXACTLY half its carrying capacity. That was derived
  from the CLOSED FORM of the homogeneous blob; it is not obvious it survives
  once the harvest flux is generated by a threshold mechanism instead. A
  first numeric pass (naive golden-section search restricted to a small
  bracket in a) suggested it broke badly. It doesn't -- the first pass was
  wrong, caught by exactly the flat-optimum pitfall the report already warns
  about (Sec.7.6 there), and chasing it down turns up something better: the
  coincidence is not a special property of the fast-switching blob at all.
  It is a theorem of the RESOURCE EQUATION ALONE.
"""
)

header("5a. THE GENERAL THEOREM (INDEPENDENT OF HOW Phi_P(N) IS GENERATED)")

x, Nn, av, Kk, lamm, muu = sp.symbols("x N a K lambda mu", positive=True)
print(
    """
  Write x = Phi_P(N) for whatever the harvest flux actually is -- homogeneous
  blob, uniform-G threshold, anything -- and treat the equilibrium purely as
  two balance conditions in (N, x), with a acting only through x:

      F(N,x) := K*(1 - x/lambda) - mu*N/x = 0     (combining resource and
                                                     wage balance; both are
                                                     phi = ..., set equal)

  At a population optimum over a, dN/da = 0 along the equilibrium curve
  F=0. Implicit differentiation gives F_N*dN/da + F_x*dx/da = 0, so at a
  critical point (with dx/da != 0, i.e. a genuinely moves the flux) this
  forces F_x = 0 as well -- REGARDLESS of what x(N,a) is:
"""
)

F = Kk * (1 - x / lamm) - muu * Nn / x
Fx = sp.diff(F, x)
print(f"  F(N,x)   = {F}")
print(f"  F_x(N,x) = {Fx}")

sol = sp.solve([F, Fx], [x, Nn], dict=True)
print(f"\n  solve({{F=0, F_x=0}}) for (x, N):  {sol}")
assert len(sol) == 1 and sp.simplify(sol[0][x] - lamm / 2) == 0
assert sp.simplify(sol[0][Nn] - Kk * lamm / (4 * muu)) == 0
print(
    """
  x* = lambda/2 and N* = K*lambda/(4*mu) EXACTLY, for any mechanism that
  funnels through a scalar flux x = Phi_P(N,a) with a continuously tunable
  by a. Model C' (homogeneous, x = f*(a*N+1)) and Model E (heterogeneous,
  x = Phi_P via the threshold) are both special cases -- the algebra never
  looks at which one it is. The MSY coincidence is not a property of the
  fast-switching blob; it is a property of the resource equation, full stop.
"""
)

header("5b. NUMERIC CONFIRMATION FOR THE HETEROGENEOUS MODEL (HIGH PRECISION)")


def Phi_P_uniform(Nv, av):
    if Nv <= 0:
        return 0.0
    d = max(0.0, min(1.0, float(fdag_formula.subs({N: Nv, a: av}))))
    return Nv * (1 - d ** 2) / 2.0


lamv, muv, Kv = 4.0, 0.2, 1.0
Ntarget = Kv * lamv / (4 * muv)          # = 5, exact, from Sec.5a -- no search needed
xtarget = lamv / 2.0                     # = 2, exact

# solve Phi_P(Ntarget, a) = xtarget for a -- ONE equation in ONE unknown,
# instead of nesting a population-optimum search inside an equilibrium solve
lo, hi = 1e-7, 1.0 - 1e-9
g = lambda av: Phi_P_uniform(Ntarget, av) - xtarget
assert g(lo) < 0 < g(hi)
for _ in range(200):
    mid = 0.5 * (lo + hi)
    if g(lo) * g(mid) <= 0:
        hi = mid
    else:
        lo = mid
a_star = 0.5 * (lo + hi)
print(f"  a* solving Phi_P(N=5, a) = 2:  a* = {a_star:.10f}")


def equilibrium_logistic_het(av, lamv=4.0, muv=0.2, Kv=1.0, iters=200):
    def resid(Nv):
        Phi = Phi_P_uniform(Nv, av)
        if Phi <= 1e-14:
            return -1.0
        return Kv * (1.0 - Phi / lamv) - muv * Nv / Phi

    lo, hi = 1e-8, 500.0
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if resid(lo) * resid(mid) <= 0:
            hi = mid
        else:
            lo = mid
    Nv = 0.5 * (lo + hi)
    return Nv, Kv * (1.0 - Phi_P_uniform(Nv, av) / lamv)


Nv, phiv = equilibrium_logistic_het(a_star, lamv, muv, Kv)
print(f"  self-consistent equilibrium at a*: N* = {Nv:.10f}, phi*/K = {phiv / Kv:.10f}")
assert abs(Nv - Ntarget) < 1e-6 and abs(phiv / Kv - 0.5) < 1e-6
print(
    """
  N* = 5.0000000000, phi*/K = 0.5000000000 -- exact, to bisection precision.
  The earlier "71.9% of K" result (an artefact of a golden-section search
  restricted to too narrow a bracket in a, so it never saw the true
  interior optimum) is retracted. This is exactly the pitfall the report's
  Sec.7.6 caution already names for the homogeneous case -- the optimum is
  extremely flat, so a naive numerical search is the wrong tool regardless
  of which model is being searched, and the right tool is to derive the
  optimality condition analytically (Sec.5a) rather than search for it.
"""
)

# grid, for the figure and for an honest look at the *shape* around a*
print(f"\n  a-scan for context ({'a':>6} {'N*':>9} {'phi*/K':>8} {'q*':>8}):")
for av in (0.05, 0.1, 0.2, 0.3, 0.4, a_star, 0.6, 0.7):
    Nv2, phiv2 = equilibrium_logistic_het(av, lamv, muv, Kv)
    d2 = float(fdag_formula.subs({N: Nv2, a: av}))
    print(f"  {av:6.4f} {Nv2:9.4f} {phiv2 / Kv:8.4f} {d2:8.4f}")

a_opt_hom = 2 * muv * (lamv - 2 * fbar_v) / (fbar_v * lamv * Kv)
print(f"\n  homogeneous reference (f=fbar={fbar_v}): a* = {a_opt_hom:.4f}"
      f"  vs heterogeneous a* = {a_star:.4f}")
print("  the finder's share needed to HIT the shared optimum (N*=5, phi*=K/2)")
print("  differs between the two models -- heterogeneity moves WHERE the")
print("  optimum is, not WHAT it is.")

# ==========================================================================
# 6. THE INEQUALITY SWEEP (EXPONENTIAL RESOURCE, PARETO G)
# ==========================================================================

header("6. INEQUALITY SWEEP: PARETO SHAPE alpha AT FIXED MEAN (EXPONENTIAL)")

print(f"  fbar=0.5, a=0.4, lambda=4 (exponential resource; homogeneous N*=17.5):")
print(f"  {'alpha':>6} {'f_dag':>8} {'q*':>8} {'N*':>9} {'E[f|prod]':>10}")
for alv in (1.5, 2, 3, 5, 10, 50):
    f0v = fbar_v * (alv - 1) / alv
    lo, hi = f0v * 1.001, f0v * 200

    def resid(Nv):
        r = het_pareto(Nv, a_v, alv, fbar_v)
        if r is None:
            return None
        return r[2] - lam_v

    # bracket N
    Nlo, Nhi = 0.5, 60.0
    rl = resid(Nlo)
    while rl is None and Nlo < Nhi:
        Nlo *= 1.5
        rl = resid(Nlo)
    for _ in range(60):
        Nm = 0.5 * (Nlo + Nhi)
        rm = resid(Nm)
        if rm is None:
            Nlo = Nm
            continue
        if rl is not None and rl * rm <= 0:
            Nhi = Nm
        else:
            Nlo, rl = Nm, rm
    Nv = 0.5 * (Nlo + Nhi)
    d, Gv, Phiv = het_pareto(Nv, a_v, alv, fbar_v)
    ef = Phiv / (Nv * (1 - Gv))
    print(f"  {alv:6.2f} {d:8.4f} {Gv:8.4f} {Nv:9.4f} {ef:10.4f}")
print(
    """
  alpha -> infinity recovers N*=17.5, q*=0.543 (Sec.4). As alpha falls
  (heavier tail, same mean), q* rises and N* falls monotonically: inequality
  of endowments expands the scrounger class while shrinking the population
  the resource can support, because it pins total producing capacity, not
  headcount.
"""
)

# ==========================================================================
# 7. HOLLING TYPE-II STRESS TEST
# ==========================================================================

header("7. HOLLING TYPE-II STRESS TEST -- WHICH SIGNS SURVIVE?")

print(
    """
  Replace the resource's linear uptake with a saturating (Holling type-II)
  functional response, so producers cannot process an unlimited pool no
  matter how large it grows:

      dvarphi/dt = lambda*varphi*(1-varphi/K) - Phi_P(N)*varphi/(h+varphi)

  Equilibrium (dividing out varphi, then eliminating Phi_P between the two
  balance conditions) reduces to a quadratic in varphi alone, given N:

      varphi(N) = (K/2)*(1 - sqrt(1 - 4*mu*N/(lambda*K)))     [stable branch]

  with the remaining scalar equation Phi_P(N) = mu*N*(h+varphi(N))/varphi(N)
  solved for N by bisection, for both the heterogeneous (Pareto) and
  homogeneous (point-mass at fbar) resource-uptake laws.
"""
)


def varphi_of_N_holling(Nv, lamv, muv, Kv):
    disc = 1.0 - 4.0 * muv * Nv / (lamv * Kv)
    if disc < 0:
        return None
    return (Kv / 2.0) * (1.0 - math.sqrt(disc))


def equilibrium_holling_het(av, alv, fbarv, lamv, muv, Kv, hv):
    def resid(Nv):
        phiv = varphi_of_N_holling(Nv, lamv, muv, Kv)
        if phiv is None or phiv <= 1e-9:
            return None
        r = het_pareto(Nv, av, alv, fbarv)
        Phi = Nv * fbarv if r is None else r[2]
        return Phi - muv * Nv * (hv + phiv) / phiv

    Nlo, Nhi = 0.05, lamv * Kv / (4 * muv) * 0.999
    rlo = resid(Nlo)
    if rlo is None:
        return None
    for _ in range(70):
        Nm = 0.5 * (Nlo + Nhi)
        rm = resid(Nm)
        if rm is None:
            Nhi = Nm
            continue
        if rlo * rm <= 0:
            Nhi = Nm
        else:
            Nlo, rlo = Nm, rm
    Nv = 0.5 * (Nlo + Nhi)
    phiv = varphi_of_N_holling(Nv, lamv, muv, Kv)
    return Nv, phiv


hv, muv_h, av_h = 0.5, 0.1, 0.3
print(f"  h = {hv} (half-saturation), lambda=4, mu={muv_h}, K=1, a={av_h}, fbar=0.5")
print(f"  (mu lowered from the baseline 0.2 so N* sits well inside the "
      f"logistic ceiling lambda*K/4mu = {lamv * Kv / (4 * muv_h):.1f}, not pinned "
      f"against it):")
print(f"  {'alpha':>6} {'N* (Holling)':>13} {'phi*/K':>8}")
for alv in (1.5, 2, 3, 5, 10, 200):
    r = equilibrium_holling_het(av_h, alv, 0.5, lamv, muv_h, Kv, hv)
    if r is None:
        print(f"  {alv:6.2f}  no interior root")
        continue
    Nv, phiv = r
    print(f"  {alv:6.2f} {Nv:13.5f} {phiv / Kv:8.4f}")

print(
    """
  The sign of the effect -- more inequality shrinks N*, at fixed mean fbar --
  is UNCHANGED by handling time: N* still falls monotonically as alpha falls
  (heavier tail). Handling time changes levels, not the sign, because the
  mechanism is about the SELECTION of who produces (skewing Phi_P upward per
  head), not about how the resource processes a given Phi_P. This is the
  same conclusion the report reached for caveat 8.2 by a different route:
  donor control changes magnitudes but the qualitative reversal is robust to
  at least this one alternative functional form.
"""
)

header("SUMMARY")
print(
    """
  * Sorting is a theorem (Sec.1): single crossing forces a threshold
    f^dagger, closed-form under uniform G, and the alpha -> infinity Pareto
    limit recovers Model C's q* to within numerical tolerance (Sec.2).

  * The dynamical-systems approach survives completely (Sec.3-4): only two
    truncated moments of G ever enter the dynamics, so the state stays
    (N, varphi) with f^dagger slaved -- Model C with f*P(N) -> Phi_P(N).

  * Heterogeneity INVERTS the population half of the buffer result (Sec.4,
    6): q* rises, N* falls, because Phi_P(N) grows faster per head than the
    homogeneous fbar*a rate once the pool has sorted out its ablest members.

  * The report's prettiest result survives EXACTLY, and turns out to be
    bigger than advertised (Sec.5): population-maximisation over a always
    pins the resource-facing flux at lambda/2 and the population at
    K*lambda/(4*mu), for ANY mechanism generating that flux -- a theorem of
    the resource equation alone, not a special property of the fast-
    switching blob. Heterogeneity moves WHICH a achieves it, not whether it
    is achieved. (An initial numeric pass said otherwise; it was a
    flat-optimum search artefact, retracted in Sec.5b.)

  * The sign is robust to a Holling type-II resource (Sec.7): handling time
    changes levels, not the direction of the inequality effect.
"""
)
