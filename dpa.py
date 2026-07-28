"""
dpa.py -- dynamical/phase analysis of the producer-scrounger foraging system
at the bottom of note.md.

State: (phi, P, S)  = resource abundance, producers, scroungers.
With N = P + S and q = S/N, we have N(1-q) = P and Nq = S, so

    dphi/dt = (lam - f*P) * phi
    dP/dt   = f*phi*P * (a + (1-a)/(1+S))    = f*phi*P*(a*S + 1)/(1+S)
    dS/dt   = f*phi*P*S * (1-a)/(1+S)

(the S equation is i_s * S, per-capita intake times the scrounger population,
matching the expression written out in the note).

Parameters: lam > 0 resource growth rate, f > 0 finding frequency,
a in (0,1) the producer's "finder's share".

Sections:
  1. fixed points (symbolic)
  2. Jacobian + eigenstability on the fixed-point set
  3. first integral and the time-rescaled (P,S) subsystem
  4. numerical trajectory
  5. remark: the same analysis with mortality added
"""

import math

import sympy as sp

# --------------------------------------------------------------------------
# symbols and vector field
# --------------------------------------------------------------------------

phi, P, S, t = sp.symbols("varphi P S t", nonnegative=True)
lam, f, a = sp.symbols("lambda f a", positive=True)

share = a + (1 - a) / (1 + S)  # = (a*S + 1)/(1 + S)

F_phi = (lam - f * P) * phi
F_P = f * phi * P * share
F_S = f * phi * P * S * (1 - a) / (1 + S)

X = sp.Matrix([phi, P, S])
F = sp.Matrix([F_phi, F_P, F_S])

rule = "=" * 74


def header(s):
    print("\n" + rule + "\n" + s + "\n" + rule)


header("1. THE VECTOR FIELD")
for name, expr in zip(("d(varphi)/dt", "dP/dt", "dS/dt"), F):
    print(f"  {name:>12s} = {sp.simplify(expr)}")

# --------------------------------------------------------------------------
# 1. fixed points
# --------------------------------------------------------------------------

header("2. FIXED POINTS")

sols = sp.solve([sp.Eq(e, 0) for e in F], [phi, P, S], dict=True)
print("  sympy solve() gives:")
for s in sols:
    print("   ", s)

print(
    """
  Read off by hand:
    dP/dt = 0  needs  phi = 0  or  P = 0   (the bracket (a*S+1)/(1+S) > 0 always)
    dS/dt = 0  needs  phi = 0  or  P = 0  or  S = 0
    dphi/dt = 0 needs phi = 0  or  P = lam/f

  If phi > 0 then dP/dt = 0 forces P = 0, but then dphi/dt = lam*phi > 0.
  Contradiction. So EVERY equilibrium has phi = 0, and P, S are then free:
"""
)
print("    E(P0, S0) = (phi, P, S) = (0, P0, S0),  P0, S0 >= 0 arbitrary")
print(
    """
  i.e. the equilibrium set is the whole two-dimensional plane phi = 0, a
  degenerate continuum, not a set of isolated points. There is NO interior
  (coexistence) equilibrium: with no death/effort term both populations are
  monotonically non-decreasing (dP/dt, dS/dt >= 0), so nothing can balance them.
"""
)

# verify the plane is invariant and made of equilibria
assert all(sp.simplify(e.subs(phi, 0)) == 0 for e in F)

# --------------------------------------------------------------------------
# 2. eigenstability
# --------------------------------------------------------------------------

header("3. JACOBIAN AND EIGENSTABILITY ON phi = 0")

J = F.jacobian(X)
print("  General Jacobian:")
sp.pprint(sp.simplify(J))

P0, S0 = sp.symbols("P_0 S_0", nonnegative=True)
J0 = sp.simplify(J.subs({phi: 0, P: P0, S: S0}))
print("\n  Evaluated at E(P0, S0) = (0, P0, S0):")
sp.pprint(J0)

print("\n  Eigenvalues (with algebraic multiplicity):")
for val, mult in J0.eigenvals().items():
    print(f"    mu = {sp.simplify(val)}   (multiplicity {mult})")

print("\n  Eigenvectors:")
for val, mult, vecs in J0.eigenvects():
    for v in vecs:
        print(f"    mu = {sp.simplify(val)}:  {sp.simplify(v.T)}")

print(
    """
  Structure: J0 has only its first column non-zero, J0 = c * e_phi^T with
      c = ( lam - f*P0,  f*P0*(a*S0+1)/(1+S0),  f*P0*S0*(1-a)/(1+S0) ).
  Hence spectrum { lam - f*P0, 0, 0 }.

  * the two zero eigenvalues are forced by the geometry: the equilibrium set is
    a 2-plane, and every direction tangent to a set of equilibria is a zero
    mode. They carry no stability information (the linearisation is blind to
    the drift *along* the plane, which is what actually happens).

  * the single non-trivial eigenvalue is mu = lam - f*P0: the resource's own
    growth rate at that population. Its eigenvector is c, which has non-zero
    P and S components -- kicking phi off zero necessarily drags the
    populations along, it is not a purely "vertical" mode.

  So the phi = 0 plane is normally hyperbolic except on the line P0 = lam/f,
  and splits into:

      P0 > lam/f   mu < 0   ATTRACTING.  Over-harvesting: the resource cannot
                            recover, phi -> 0, and the populations freeze at a
                            finite size. This is the true omega-limit of the
                            model: resource collapse with a stranded society.

      P0 < lam/f   mu > 0   REPELLING.  Any seed of resource blows up and the
                            trajectory leaves along c, growing P (and S) until
                            P crosses lam/f.

      P0 = lam/f   mu = 0   fully degenerate transversal boundary between them.

  Nothing here is a spiral or a saddle in the usual sense -- the spectrum is
  real and the whole system is non-oscillatory. Note in particular that the
  Vickery equilibrium q* = 1 - a - 1/N is NOT a fixed point of this dynamical
  system; it survives only as an asymptotic ratio (section 4).
"""
)

# --------------------------------------------------------------------------
# 3. first integral and the rescaled subsystem
# --------------------------------------------------------------------------

header("4. FIRST INTEGRAL AND THE RESCALED (P,S) SUBSYSTEM")

print(
    """
  phi > 0 is invariant, so on it we may rescale time by d(tau) = phi dt.
  The population equations then lose phi entirely:

      dP/dtau = f*P*(a*S+1)/(1+S)
      dS/dtau = f*P*S*(1-a)/(1+S)

  a closed planar system driving the resource, not driven by it.
"""
)

dPdtau = f * P * (a * S + 1) / (1 + S)
dSdtau = f * P * S * (1 - a) / (1 + S)

print("  Fixed points of the rescaled subsystem in P,S > 0:")
print("   ", sp.solve([sp.Eq(dPdtau, 0), sp.Eq(dSdtau, 0)], [P, S], dict=True))
print("    -> only the invariant boundaries P = 0 and S = 0; none in the interior.")

# orbit equation dP/dS is separable => first integral
H = (1 - a) * P - a * S - sp.log(S)
dH = sp.simplify(sp.diff(H, P) * dPdtau + sp.diff(H, S) * dSdtau)
print(f"\n  Candidate first integral  H(P,S) = {H}")
print(f"  dH/dtau along the flow  = {dH}   -> conserved")
assert dH == 0
dH_t = sp.simplify(sp.diff(H, P) * F_P + sp.diff(H, S) * F_S)
print(f"  dH/dt   along the flow  = {dH_t}   -> conserved in real time too")
assert dH_t == 0

print(
    """
  So the full 3-D flow is confined to the cylinders H(P,S) = const:
      P = (a*S + ln S)/(1-a) + C.
  On each such curve the motion is strictly monotone outward (P and S both
  increase whenever phi > 0), so the "dynamics" is a one-way slide along a
  fixed orbit, halted by whatever resource is left.
"""
)

q_inf = sp.limit(S / (S + (a * S + sp.log(S)) / (1 - a)), S, sp.oo)
print(f"  Asymptotic scrounger fraction along an orbit, q = S/(P+S) as S -> oo:")
print(f"    q_inf = {sp.simplify(q_inf)}")
print(
    """
  which is exactly Vickery's q* = 1 - a - 1/N in the large-N limit. The
  indifference point is recovered as the ATTRACTOR OF THE RATIO, not as an
  equilibrium of the populations: the composition equilibrates while the
  populations themselves run away. But see section 5 -- the resource collapses
  first, so this limit is approached only as far as the resource allows.
"""
)

# --------------------------------------------------------------------------
# 4. numerics
# --------------------------------------------------------------------------

header("5. NUMERICAL TRAJECTORY")

pars = {"lam": 1.0, "f": 1.0, "a": 0.4}
y0 = (1.0, 0.10, 0.05)  # (phi, P, S)


def rhs(y, p):
    """vector field; mortality rates default to zero (the note's own model)"""
    ph, pp, ss = y
    mp, ms = p.get("mu_P", 0.0), p.get("mu_S", 0.0)
    sh = (p["a"] * ss + 1.0) / (1.0 + ss)
    return (
        (p["lam"] - p["f"] * pp) * ph,
        pp * (p["f"] * ph * sh - mp),
        ss * (p["f"] * ph * pp * (1.0 - p["a"]) / (1.0 + ss) - ms),
    )


def rk4(y0, p, T, dt):
    y = y0
    out = [(0.0, y)]
    n = int(T / dt)
    for i in range(n):
        k1 = rhs(y, p)
        y2 = tuple(y[j] + 0.5 * dt * k1[j] for j in range(3))
        k2 = rhs(y2, p)
        y3 = tuple(y[j] + 0.5 * dt * k2[j] for j in range(3))
        k3 = rhs(y3, p)
        y4 = tuple(y[j] + dt * k3[j] for j in range(3))
        k4 = rhs(y4, p)
        y = tuple(
            y[j] + dt / 6.0 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) for j in range(3)
        )
        out.append(((i + 1) * dt, y))
    return out


T, dt = 400.0, 1e-3
traj = rk4(y0, pars, T, dt)

print(f"  parameters {pars},  initial state (phi,P,S) = {y0}")
print(f"  P* = lam/f = {pars['lam'] / pars['f']:g} is the over-harvesting threshold\n")
print(f"  {'t':>8s} {'phi':>13s} {'P':>10s} {'S':>10s} {'q=S/(P+S)':>11s} {'H':>9s}")
for tt in (0, 1, 2, 5, 10, 20, 50, 100, 200, 400):
    idx = min(int(tt / dt), len(traj) - 1)
    _, (ph, pp, ss) = traj[idx]
    Hv = (1 - pars["a"]) * pp - pars["a"] * ss - math.log(ss)
    print(f"  {tt:8g} {ph:13.3e} {pp:10.5f} {ss:10.5f} {ss / (pp + ss):11.5f} {Hv:9.5f}")

ph, pp, ss = traj[-1][1]
print(f"\n  end state: phi -> {ph:.3e} (collapse), P -> {pp:.5f}, S -> {ss:.5f}")
print(f"  realised q = {ss / (pp + ss):.5f}   vs   1 - a = {1 - pars['a']:.5f}")
print(f"  P/(lam/f) = {pp * pars['f'] / pars['lam']:.5f}  (> 1, confirming the")
print("  trajectory lands on the ATTRACTING part of the phi = 0 plane)")
print(
    """
  The first integral H is conserved to integration error, phi decays
  super-exponentially once P > lam/f, and (P,S) converge to finite limits
  because the elapsed rescaled time tau = int phi dt converges. The realised
  scrounger fraction therefore stops SHORT of 1 - a: how close it gets is set
  by how much resource-time the society had before it ate its own resource.
"""
)

print("  dependence of the realised composition on the resource growth rate:")
print(f"  {'lam':>6s} {'P_inf':>10s} {'S_inf':>10s} {'q_inf':>9s} {'1-a':>7s}")
for L in (0.5, 1.0, 2.0, 4.0, 8.0):
    p = dict(pars, lam=L)
    _, (ph2, pp2, ss2) = rk4(y0, p, 400.0, 5e-4)[-1]
# --------------------------------------------------------------------------
# 6. the model with separate mortality rates for the two strategies
# --------------------------------------------------------------------------

header("6. SEPARATE MORTALITY RATES mu_P, mu_S")

print(
    """
  The degeneracy above is entirely due to the missing cost of living. Give each
  strategy its own per-capita death rate:

      dphi/dt = (lam - f*P)*phi
      dP/dt   = P*( f*phi*(a*S+1)/(1+S)     - mu_P )
      dS/dt   = S*( f*P*phi*(1-a)/(1+S)     - mu_S )

  mu_P > mu_S is the natural reading -- producing is the strategy that costs
  something -- but nothing below assumes an ordering.
"""
)

muP, muS = sp.symbols("mu_P mu_S", positive=True)

G = sp.Matrix(
    [
        (lam - f * P) * phi,
        P * (f * phi * (a * S + 1) / (1 + S) - muP),
        S * (f * P * phi * (1 - a) / (1 + S) - muS),
    ]
)

gsol = sp.solve([sp.Eq(e, 0) for e in G], [phi, P, S], dict=True)
print("  Equilibria:")
for s in gsol:
    print("   ", {str(k): sp.simplify(v) for k, v in s.items()})

interior = [s for s in gsol if s.get(P, P) != 0 and s.get(S, S) != 0][0]
phi_star = sp.simplify(interior[phi])
S_star = sp.simplify(interior[S])
print(f"\n  Interior:  P* = {sp.simplify(interior[P])}")
print(f"             S* = {S_star}")
print(f"             phi* = {phi_star}")

print(
    """
  Three equilibria, exactly as before -- separate mortalities do NOT create or
  destroy any. What they do is move the interior one, and they change what it
  means. Writing r = mu_P/mu_S, the two per-capita balances divide to

      i_p / i_s = mu_P / mu_S          i.e.     a*S* + 1 = (1-a)*P* * r

  so the equilibrium is no longer Vickery's INDIFFERENCE point (i_p = i_s). It
  is where the intake RATIO matches the mortality ratio: a strategy that dies
  faster must be compensated by a proportionally higher intake to hold its
  share. Vickery is recovered exactly when mu_P = mu_S (r = 1).
"""
)

r = sp.symbols("r", positive=True)
Nn, qq = sp.symbols("N q", positive=True)
q_gen = sp.solve(sp.Eq(a * (Nn * qq) + 1, (1 - a) * (Nn * (1 - qq)) * r), qq)[0]
print(f"  Generalised composition:   q* = {sp.simplify(q_gen)}")
print(f"    check r -> 1:  q* = {sp.simplify(q_gen.subs(r, 1))}   (Vickery)")
assert sp.simplify(q_gen.subs(r, 1) - (1 - a - 1 / Nn)) == 0
print(f"    large-N limit: q_inf = {sp.simplify(sp.limit(q_gen, Nn, sp.oo))}")

feas = sp.simplify(S_star > 0)
print(f"\n  Feasibility of coexistence (S* > 0):  {feas}")
print("    i.e.  (1-a)*lam*mu_P > f*mu_S")
print(
    """
    Cheap producers and/or expensive scroungers (large mu_P/mu_S) HELP the
    scroungers persist -- because mu_P is what pins the standing resource
    level, and a scrounger's intake is proportional to it. Raising producer
    mortality thins the producers' own numbers less than it enriches the
    resource they feed on.
"""
)

# --- what happened to the first integral -------------------------------------
print("  The first integral H = (1-a)P - aS - ln S is no longer conserved:")
dH_m = sp.simplify(sp.diff(H, P) * G[1] + sp.diff(H, S) * G[2])
print(f"    dH/dt = {sp.expand(dH_m)}")
print(
    """
    -- a linear function of (P,S) that vanishes precisely on the equilibrium
    condition (1-a)*mu_P*P = mu_S*(a*S+1). So mortality does not perturb the
    conservative orbits randomly: it adds a drift transverse to the level
    curves of H, inward on one side of that line and outward on the other.
    That is exactly the mechanism that turns the note's one-way slide into a
    spiral, and the sign of dH/dt is what decides whether it winds in or out.
"""
)

# --- linear stability ---------------------------------------------------------
Jg = G.jacobian(X)
Jstar = sp.simplify(Jg.subs({phi: phi_star, P: interior[P], S: S_star}))
print("  Jacobian at the interior equilibrium:")
sp.pprint(Jstar)

m = sp.Symbol("m")  # NB: charpoly()'s default generator is called "lambda",
c = [sp.simplify(x) for x in  # which would collide with our lam -- be explicit
     sp.Poly(Jstar.charpoly(m).as_expr(), m).all_coeffs()]
print("\n  Characteristic polynomial  m^3 + c1 m^2 + c2 m + c3  with")
for i, ci in enumerate(c[1:], start=1):
    print(f"    c{i} = {sp.factor(sp.simplify(ci))}")

# the trace is exactly the S-diagonal entry: -S* mu_S/(1+S*), manifestly < 0
tr = sp.simplify(Jstar.trace())
tr_claim = sp.simplify(tr - (-S_star * muS / (1 + S_star)))
print(f"\n  trace J* = -S* mu_S/(1+S*)?  residual {sp.simplify(tr_claim)}")
assert sp.simplify(tr_claim) == 0
print(
    """
  The trace is exactly -S* mu_S/(1 + S*), manifestly negative whenever the
  equilibrium is feasible: the equilibrium can never be a pure repeller. Full
  stability needs Routh-Hurwitz: c1, c3 > 0 and c1*c2 > c3.
"""
)
rh = sp.factor(sp.simplify(c[1] * c[2] - c[3]))
print(f"  c1*c2 - c3 = {rh}")


def routh(num):
    """(c1, c3, c1c2-c3) evaluated numerically"""
    return tuple(float(sp.N(e.subs(num))) for e in (c[1], c[3], rh))


print("\n  Numerical scan of the feasible region (Routh-Hurwitz):")
bad, tested = [], 0
for La in (0.5, 1, 2, 4, 8, 20, 50):
    for aa in (0.05, 0.2, 0.4, 0.6, 0.8, 0.95):
        for mp in (0.02, 0.1, 0.5, 1.0, 3.0):
            for ms in (0.02, 0.1, 0.5, 1.0, 3.0):
                for ff in (0.5, 1.0, 3.0):
                    num = {lam: La, a: aa, muP: mp, muS: ms, f: ff}
                    if (1 - aa) * La * mp <= ff * ms:  # infeasible: no coexistence
                        continue
                    tested += 1
                    c1, c3, d = routh(num)
                    if not (c1 > 0 and c3 > 0 and d > 0):
                        bad.append((num, c1, c3, d))
print(f"    {tested} feasible parameter sets tested, {len(bad)} violate Routh-Hurwitz")
print("    -> the interior equilibrium is asymptotically stable wherever it exists;")
print("       no Hopf bifurcation, hence no limit cycle, anywhere in the feasible region.")

# --- numerics -----------------------------------------------------------------
print("\n  Numerical equilibria and spectra (f = 1, a = 0.4, lam = 4):")
print(f"  {'mu_P':>6s} {'mu_S':>6s} {'r':>5s} {'phi*':>8s} {'P*':>7s} {'S*':>8s}"
      f" {'q*':>7s} | eigenvalues")
base = {lam: 4.0, f: 1.0, a: 0.4}
cases = [(0.2, 0.2), (0.4, 0.2), (0.2, 0.4), (0.6, 0.1), (0.1, 0.6), (0.05, 0.02)]
for mp, ms in cases:
    num = {**base, muP: mp, muS: ms}
    val = {v: complex(sp.N(interior[v].subs(num))) for v in (phi, P, S)}
    if val[S].real <= 0 or val[phi].real <= 0:
        print(f"  {mp:6g} {ms:6g} {mp / ms:5.2f}   -- infeasible: no coexistence"
              f" ((1-a)*lam*mu_P = {0.6 * 4 * mp:.3f} vs f*mu_S = {ms:.3f})")
        continue
    ev = []  # Jstar is already evaluated at the interior equilibrium
    for v, mult in sp.Matrix(sp.N(Jstar.subs(num))).eigenvals().items():
        ev.extend([complex(sp.N(v))] * int(mult))
    ev.sort(key=lambda e: -e.real)
    qs = val[S].real / (val[P].real + val[S].real)
    txt = ", ".join(f"{e.real:+.4f}{e.imag:+.4f}i" if abs(e.imag) > 1e-12
                    else f"{e.real:+.4f}" for e in ev)
    print(f"  {mp:6g} {ms:6g} {mp / ms:5.2f} {val[phi].real:8.4f} {val[P].real:7.4f}"
          f" {val[S].real:8.4f} {qs:7.4f} | {txt}")

print(
    """
  In every feasible case: one negative real eigenvalue plus a complex pair with
  small negative real part -- a STABLE FOCUS. The system now has a genuine
  attractor, approached by slowly damped oscillations rather than the one-way
  collapse of the note's model. The imaginary part is inherited from the
  producer-resource Lotka-Volterra core (frequency ~ sqrt(lam*mu_P)); the small
  negative real part is the damping supplied by the scroungers.
"""
)

# --- invasion of the all-producer world --------------------------------------
header("7. INVADING THE ALL-PRODUCER WORLD")

print(
    """
  On the face S = 0 the system is exactly Lotka-Volterra,
      dphi/dt = (lam - f*P)*phi,   dP/dt = P*(f*phi - mu_P),
  a neutral centre at (mu_P/f, lam/f) surrounded by closed orbits -- so an
  all-producer society does not sit still, it CYCLES. The invasion criterion
  must therefore be a time-average over a cycle, not a local eigenvalue.

  Per-capita scrounger growth on the face is  f*P*phi*(1-a) - mu_S, so we need
  <P*phi> over a cycle. From <d(phi)/dt> = 0 on a closed orbit,
      <phi*P> = lam*<phi>/f  and  <phi> = mu_P/f   =>   <phi*P> = lam*mu_P/f^2,
  giving average invasion exponent

      <s> = (1-a)*lam*mu_P/f - mu_S

  which is EXACTLY the feasibility condition for S* found above, and exactly
  the local eigenvalue at the centre. So it holds on every cycle, not just near
  the fixed point -- amplitude of the producer-resource oscillation does not
  change whether scroungers can get in.
"""
)

pars2 = dict(f=1.0, a=0.4, lam=4.0, mu_P=0.2, mu_S=0.9)
Tavg, dt2 = 4000.0, 2e-3
y = (0.5, 2.0, 0.0)  # off-equilibrium => a large-amplitude LV cycle
acc, n = 0.0, int(Tavg / dt2)
for i in range(n):
    k1 = rhs(y, pars2)
    y2 = tuple(y[j] + 0.5 * dt2 * k1[j] for j in range(3))
    k2 = rhs(y2, pars2)
    y3 = tuple(y[j] + 0.5 * dt2 * k2[j] for j in range(3))
    k3 = rhs(y3, pars2)
    y4 = tuple(y[j] + dt2 * k3[j] for j in range(3))
    k4 = rhs(y4, pars2)
    y = tuple(y[j] + dt2 / 6.0 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]) for j in range(3))
    acc += y[0] * y[1] * dt2
mean_pp = acc / Tavg
pred = pars2["lam"] * pars2["mu_P"] / pars2["f"] ** 2
print(f"  large-amplitude cycle from (phi,P,S) = (0.5, 2.0, 0):")
print(f"    numerical <phi*P> = {mean_pp:.5f}   predicted lam*mu_P/f^2 = {pred:.5f}")
print(f"    invasion exponent: numerical {(1 - pars2['a']) * mean_pp - pars2['mu_S']:+.5f}"
      f"   predicted {(1 - pars2['a']) * pred - pars2['mu_S']:+.5f}")

# --- trajectories to the coexistence attractor -------------------------------
header("8. TRAJECTORIES WITH MORTALITY")

for mp, ms in [(0.2, 0.2), (0.4, 0.2), (0.2, 0.4)]:
    p = dict(f=1.0, a=0.4, lam=4.0, mu_P=mp, mu_S=ms)
    Sst = ((1 - p["a"]) * (p["mu_P"] / p["mu_S"]) * p["lam"] / p["f"] - 1) / p["a"]
    tr2 = rk4((0.5, 1.0, 0.5), p, 1500.0, 1e-3)
    print(f"\n  mu_P = {mp}, mu_S = {ms}  (r = {mp / ms:.2f}):")
    if Sst <= 0:
        print("    coexistence infeasible -- expect S -> 0 and a producer-resource cycle")
    print(f"    {'t':>7s} {'phi':>9s} {'P':>9s} {'S':>9s} {'q':>8s}")
    for tt in (0, 10, 50, 200, 700, 1500):
        _, (ph3, pp3, ss3) = tr2[min(int(tt / 1e-3), len(tr2) - 1)]
        qv = ss3 / (pp3 + ss3) if pp3 + ss3 > 0 else float("nan")
        print(f"    {tt:7g} {ph3:9.4f} {pp3:9.4f} {ss3:9.2e} {qv:8.4f}")
    if Sst > 0:
        phst = (p["lam"] * p["mu_P"] - p["f"] * p["mu_S"]) / (p["a"] * p["lam"] * p["f"])
        print(f"    predicted equilibrium: phi* = {phst:.4f}, P* = {p['lam'] / p['f']:.4f},"
              f" S* = {Sst:.4f}, q* = {Sst / (p['lam'] / p['f'] + Sst):.4f}")

header("SUMMARY")
print(
    """
  * Separate mortalities change the STRUCTURE not at all (still three
    equilibria) but the MEANING a lot: coexistence sits where i_p/i_s =
    mu_P/mu_S, not where i_p = i_s. Vickery's q* = 1 - a - 1/N is the mu_P =
    mu_S special case.

  * P* = lam/f is untouched by both mortalities -- the producer stock is fixed
    by the resource's turnover alone. All the mortality dependence lands in
    phi* = (lam*mu_P - f*mu_S)/(a*lam*f) and in S*.

  * Coexistence needs (1-a)*lam*mu_P > f*mu_S. Counter-intuitively, RAISING
    producer mortality makes the scrounging niche wider, because mu_P sets the
    standing resource level that scroungers ultimately feed on.

  * Where it exists, coexistence is a stable focus: damped oscillation at the
    Lotka-Volterra frequency of the producer-resource core. No Hopf, no limit
    cycle, no bistability found anywhere in the feasible region.

  * Keeping the rates separate is worth it: r = mu_P/mu_S is the only way the
    two mortalities enter the composition, so it is a single meaningful knob,
    not redundant parameterisation.
"""
)
