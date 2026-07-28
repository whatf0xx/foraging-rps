"""
blob.py -- the fast-switching ("blob") limit of the producer-scrounger model.

The population is a single mass N. Every individual can re-choose its strategy
at any instant and for free, so the composition is always at the Vickery
indifference point i_p = i_s (whenever that point exists). q is then not a state
variable but a function of N, and the system collapses to two dimensions.

Thesis under test: a non-zero scrounger fraction lets a LARGER population live
on a LESS depleted resource, by decoupling population size from harvest
pressure.

Sections
  1. the fast-switching reduction, verified symbolically
  2. the reduced 2-D system and the one structural change it makes
  3. equilibria and stability: scrounging world vs all-producer world
  4. validation: finite switching rate kappa -> the blob limit
  5. the payoff, quantified (exponential resource)
  6. logistic resource, where "depletion" actually means something
"""

import math

import sympy as sp

N, phi, q = sp.symbols("N varphi q", positive=True)
lam, f, a, mu, K = sp.symbols("lambda f a mu K", positive=True)

rule = "=" * 74


def header(s):
    print("\n" + rule + "\n" + s + "\n" + rule)


# --------------------------------------------------------------------------
# 1. the reduction
# --------------------------------------------------------------------------

header("1. THE FAST-SWITCHING REDUCTION")

P_, S_ = N * (1 - q), N * q
i_p = f * phi * (a + (1 - a) / (1 + S_))
i_s = f * P_ * phi * (1 - a) / (1 + S_)

print("  With P = N(1-q), S = Nq:")
print(f"    i_p = {sp.simplify(i_p)}")
print(f"    i_s = {sp.simplify(i_s)}")

qstar = sp.solve(sp.Eq(i_p, i_s), q)
print(f"\n  Indifference i_p = i_s  =>  q*(N) = {sp.simplify(qstar[0])}")
assert sp.simplify(qstar[0] - (1 - a - 1 / N)) == 0
print("    -- Vickery's q*, now read as an instantaneous function of N rather")
print("       than as an equilibrium the population has to converge to.")

sub = {q: 1 - a - 1 / N}
i_common = sp.simplify(i_p.subs(sub))
print(f"\n  Common intake at indifference:  i = {i_common}")
assert sp.simplify(i_s.subs(sub) - i_common) == 0
print(f"  Producers at indifference:      P = {sp.simplify(P_.subs(sub))}")
print(f"  Scroungers at indifference:     S = {sp.simplify(S_.subs(sub))}")

print(
    """
  So in the blob limit

      P(N) = a*N + 1          i(N,phi) = f*phi*(a + 1/N)

  The producer count grows with slope a < 1, NOT slope 1. This is the whole
  story: the population can grow without the number of producers -- and hence
  the drain on the resource -- growing with it.

  Validity: q* >= 0 needs N >= 1/(1-a) =: N_c. Below N_c the group is too small
  for pooling to beat self-feeding, i_p > i_s for every q, and everyone
  produces. So

      P(N) = min( N , a*N + 1 )       (continuous at N_c, kinked)
"""
)
Nc = 1 / (1 - a)
print(f"  Continuity check at N_c = 1/(1-a): a*N_c + 1 = {sp.simplify((a * N + 1).subs(N, Nc))}"
      f"  == N_c = {sp.simplify(Nc)}")
assert sp.simplify((a * N + 1).subs(N, Nc) - Nc) == 0

# --------------------------------------------------------------------------
# 2. the reduced system
# --------------------------------------------------------------------------

header("2. THE REDUCED 2-D SYSTEM")

print(
    """
  The group's total intake is just its producers' total find rate, f*phi*P --
  sharing moves food around inside the group but does not create it. With a
  per-capita death rate mu the whole model is

      dN/dt   = f*phi*P(N) - mu*N
      dphi/dt = (lam - f*P(N)) * phi

  and the ONLY difference between a scrounging society and an all-producer one
  is the function P(N):

      all-producer world :  P(N) = N          (harvest pressure ~ population)
      blob with scrounging: P(N) = a*N + 1    (harvest pressure decoupled)

  Note both dynamics see phi only through P: the resource cannot tell the
  difference between a society of 4 producers and a society of 7.5 people of
  whom 4 produce. That is exactly the lever.
"""
)

# --------------------------------------------------------------------------
# 3. equilibria and stability
# --------------------------------------------------------------------------

header("3. EQUILIBRIA AND STABILITY")

results = {}
for name, Pn in (("all-producer", N), ("scrounging (blob)", a * N + 1)):
    G = sp.Matrix([f * phi * Pn - mu * N, (lam - f * Pn) * phi])
    sol = sp.solve([sp.Eq(e, 0) for e in G], [N, phi], dict=True)
    sol = [s for s in sol if s.get(N, 1) != 0 and s.get(phi, 1) != 0]
    st = sol[0]
    J = G.jacobian(sp.Matrix([N, phi])).subs(st)
    tr, det = sp.simplify(J.trace()), sp.simplify(J.det())
    results[name] = (sp.simplify(st[N]), sp.simplify(st[phi]), tr, det)
    print(f"\n  {name}:  P(N) = {Pn}")
    print(f"    N*    = {sp.simplify(st[N])}")
    print(f"    phi*  = {sp.simplify(st[phi])}")
    print(f"    trace = {sp.factor(tr)}      det = {sp.factor(det)}")
    ev = [sp.simplify(e) for e in J.eigenvals()]
    print(f"    eigenvalues: {ev}")

print(
    """
  The all-producer world is a NEUTRAL CENTRE: trace = 0, eigenvalues +-i*sqrt(lam*mu).
  It never settles. Any perturbation becomes a permanent boom-bust cycle, and
  large cycles take the resource exponentially close to zero -- in any
  stochastic version, that is where the resource (and the society) dies.

  The scrounging world has trace = -mu*f/lam < 0: a STABLE FOCUS. Same
  oscillation, now damped at rate mu*f/(2*lam).

  Mechanistically: when N overshoots, the surplus population goes into
  SCROUNGING rather than producing, so harvest pressure does not overshoot with
  it. The scrounger class is a buffer that absorbs population fluctuations
  without transmitting them to the resource. That is the damping.
"""
)
N_A, phi_A, _, _ = results["all-producer"]
N_B, phi_B, _, _ = results["scrounging (blob)"]
ratio = sp.simplify(N_B / N_A)
print(f"  N*_scrounge / N*_producer   = {sp.simplify(sp.factor(ratio))}")
print(f"  phi*_scrounge / phi*_producer = {sp.simplify(sp.factor(phi_B / phi_A))}")
assert sp.simplify(ratio - phi_B / phi_A) == 0
print(
    """
  The SAME factor (1 - f/lam)/a for both: scrounging buys a bigger population
  AND a less depleted resource, in the same proportion. It exceeds 1 exactly
  when (1-a)*lam > f -- the same feasibility condition as the two-population
  model, i.e. exactly when the equilibrium sits above N_c and scroungers exist
  at all.
"""
)
print(f"  Per-capita harvest footprint f*P/N:  all-producer {f}, "
      f"blob {sp.simplify((f * (a * N + 1) / N))} -> {f * a} for large N")
print(f"  Per-capita standing resource phi*/N*: all-producer "
      f"{sp.simplify(phi_A / N_A)}, blob {sp.simplify(phi_B / N_B)}  (identical)")

# --------------------------------------------------------------------------
# 4. numerics: integrator + validation of the limit
# --------------------------------------------------------------------------


def rk4(rhs, y0, T, dt, p):
    y, out = y0, [(0.0, y0)]
    for i in range(int(T / dt)):
        k1 = rhs(y, p)
        y2 = tuple(y[j] + 0.5 * dt * k1[j] for j in range(len(y)))
        k2 = rhs(y2, p)
        y3 = tuple(y[j] + 0.5 * dt * k2[j] for j in range(len(y)))
        k3 = rhs(y3, p)
        y4 = tuple(y[j] + dt * k3[j] for j in range(len(y)))
        k4 = rhs(y4, p)
        y = tuple(y[j] + dt / 6 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j])
                  for j in range(len(y)))
        out.append(((i + 1) * dt, y))
    return out


def P_of(n, p, scrounge=True):
    return min(n, p["a"] * n + 1.0) if scrounge else n


def blob_rhs(y, p):
    n, ph = y
    Pn = P_of(n, p, p.get("scrounge", True))
    return (p["f"] * ph * Pn - p["mu"] * n, (p["lam"] - p["f"] * Pn) * ph)


def switch_rhs(y, p):
    """finite switching rate kappa: imitation dynamics on top of birth/death"""
    ph, pp, ss = y
    n = pp + ss
    ip = p["f"] * ph * (p["a"] + (1 - p["a"]) / (1 + ss))
    isc = p["f"] * pp * ph * (1 - p["a"]) / (1 + ss)
    flow = p["kappa"] * pp * ss / n * (ip - isc)  # P -> S when i_s > i_p
    return (
        (p["lam"] - p["f"] * pp) * ph,
        pp * (ip - p["mu"]) + flow,
        ss * (isc - p["mu"]) - flow,
    )


header("4. VALIDATION: FINITE SWITCHING RATE -> THE BLOB LIMIT")

base = dict(f=1.0, a=0.4, lam=4.0, mu=0.2)
print(
    """
  Add imitation at finite rate kappa to the two-population model,
      dP/dt = P(i_p - mu) + kappa*P*S/N*(i_p - i_s)
      dS/dt = S(i_s - mu) - kappa*P*S/N*(i_p - i_s)
  (switching conserves N), and check that kappa -> infinity reproduces the blob.

  The quantity that tests the reduction is the SLAVING GAP: how far the
  composition departs from its slaved value q*(N) while the slow variables
  move. Measured as sup over t in [5,120] of |q - q*(N)|, starting on the slow
  manifold so that no initial layer contaminates it. See the caveat below for
  why the obvious alternatives do not test anything.
"""
)
N0, phi0 = 6.0, 0.375  # modest perturbation from N* = 7.5, started ON the
P0 = base["a"] * N0 + 1  # slow manifold q = q*(N0), so what we measure is the
S0 = N0 - P0  # DEPARTURE from slaving, not an initial-layer artefact
print(f"  start (phi,P,S) = ({phi0}, {P0:.2f}, {S0:.2f}), i.e. q = q*(N0) exactly.")
print(f"  {'kappa':>8s} {'sup|q-q*(N)|':>14s} {'ratio':>7s} {'expected':>9s}")
prev = prevk = None
for kap in (1.0, 3.0, 10.0, 30.0, 100.0, 300.0):
    p = dict(base, kappa=kap)
    dtv = min(2e-4, 0.02 / kap)
    tr = rk4(switch_rhs, (phi0, P0, S0), 120.0, dtv, p)
    stride, burn = max(1, int(0.05 / dtv)), int(5.0 / dtv)
    gap = max(abs(tr[i][1][2] / (tr[i][1][1] + tr[i][1][2])
                  - (1 - p["a"] - 1 / (tr[i][1][1] + tr[i][1][2])))
              for i in range(burn, len(tr), stride))
    extra = "" if prev is None else f" {prev / gap:7.2f} {kap / prevk:9.2f}"
    print(f"  {kap:8g} {gap:14.3e}{extra}")
    prev, prevk = gap, kap

print(
    """
  The indifference gap settles onto the 1/kappa law (ratio -> the kappa
  ratio) once kappa is large compared with the demographic rates mu and lam.
  Below that it saturates: switching is then no faster than birth and death, so
  there is no separation of timescales to exploit and the blob is simply not
  the right reduction. The limit is clean, but it is a genuine limit -- roughly
  kappa >~ 30 here.

  A caveat on how NOT to test this. Comparing endpoints proves nothing: the
  equilibrium is identical for every kappa > 0, since indifference is exactly
  where the switching flow vanishes. Comparing whole trajectories is also
  misleading -- the damping is weak (rate mu*f/(2*lam) = 0.025 here), so tiny
  differences in path show up as phase drift that grows for hundreds of time
  units without indicating any error in the reduction. The slaving gap above is
  the quantity the singular-perturbation claim is actually about.
"""
)

# --------------------------------------------------------------------------
# 5. the payoff, exponential resource
# --------------------------------------------------------------------------

header("5. THE PAYOFF (EXPONENTIAL RESOURCE)")

p = dict(base)
T, dt = 4000.0, 1e-3
y0 = (2.0, 0.6)  # start off-equilibrium, identical for both worlds
tb = rk4(blob_rhs, y0, T, dt, dict(p, scrounge=True))
ta = rk4(blob_rhs, y0, T, dt, dict(p, scrounge=False))

print(f"  f={p['f']}, a={p['a']}, lam={p['lam']}, mu={p['mu']}; "
      f"both worlds from (N,phi) = {y0}\n")
print(f"  {'t':>7s} | {'N (prod)':>9s} {'phi (prod)':>10s} | "
      f"{'N (scr)':>9s} {'phi (scr)':>9s} {'q':>7s}")
for tt in (0, 50, 200, 1000, 4000):
    i = min(int(tt / dt), len(tb) - 1)
    na, pa = ta[i][1]
    nbv, pbv = tb[i][1]
    qv = max(0.0, 1 - p["a"] - 1 / nbv)
    print(f"  {tt:7g} | {na:9.4f} {pa:10.4f} | {nbv:9.4f} {pbv:9.4f} {qv:7.4f}")

def window_min(tr, t0, t1):
    return min(s[1][1] for s in tr if t0 <= s[0] <= t1)


print(f"\n  minimum resource reached, by window:")
print(f"  {'window':>18s} {'all-producer':>14s} {'scrounging':>12s}")
for w in ((0, 200), (200, 1000), (1000, 2000), (2000, 4000)):
    print(f"  {f't in [{w[0]},{w[1]}]':>18s} {window_min(ta, *w):14.6f}"
          f" {window_min(tb, *w):12.6f}")
print(
    """
  Read this honestly: over the EARLY transient the two worlds crash the
  resource about equally hard (the scrounging world overshoots to N ~ 15 before
  settling, and that overshoot costs a comparable dip). The difference is not
  the depth of the first crash -- it is that the all-producer world returns to
  that depth every cycle, forever, while the scrounging world does it once.
  The conservation argument is about RECURRENCE, not about the worst case.
"""
)
maxN_a = max(s[1][0] for s in ta)
maxN_b = max(s[1][0] for s in tb)
print(f"  peak population: all-producer {maxN_a:.4f}, scrounging {maxN_b:.4f}")
print(f"  equilibrium: N* {float(sp.N(N_A.subs({lam: 4, f: 1, a: 0.4, mu: 0.2}))):.4f}"
      f" -> {float(sp.N(N_B.subs({lam: 4, f: 1, a: 0.4, mu: 0.2}))):.4f},"
      f"  phi* {float(sp.N(phi_A.subs({lam: 4, f: 1, a: 0.4, mu: 0.2}))):.4f}"
      f" -> {float(sp.N(phi_B.subs({lam: 4, f: 1, a: 0.4, mu: 0.2}))):.4f}")

# --------------------------------------------------------------------------
# 6. logistic resource -- where depletion is well defined
# --------------------------------------------------------------------------

header("6. LOGISTIC RESOURCE: DEPLETION AGAINST A CARRYING CAPACITY")

print(
    """
  With exponential resource growth "depletion" has no scale: phi has no
  ceiling, so only ratios are meaningful. Give the resource a carrying
  capacity instead,

      dphi/dt = lam*phi*(1 - phi/K) - f*P(N)*phi,

  and phi*/K is an honest depletion measure -- the fraction of the pristine
  stock left standing.
"""
)

log_res = {}
for name, Pn in (("all-producer", N), ("scrounging (blob)", a * N + 1)):
    G = sp.Matrix([f * phi * Pn - mu * N, lam * phi * (1 - phi / K) - f * Pn * phi])
    sol = [s for s in sp.solve([sp.Eq(e, 0) for e in G], [N, phi], dict=True)
           if s.get(N, 1) != 0 and s.get(phi, 1) != 0]
    log_res[name] = (sol, G)
    print(f"  {name}: {len(sol)} interior root(s)")
    for s in sol:
        print(f"    N* = {sp.simplify(s[N])}")
        print(f"    phi* = {sp.simplify(s[phi])}")

nums = {f: 1.0, a: 0.4, lam: 4.0, mu: 0.2, K: 1.0}
print(f"\n  numbers at {[(str(k), v) for k, v in nums.items()]}:")
print(f"  {'world':>20s} {'N*':>9s} {'phi*':>9s} {'phi*/K':>8s} {'q*':>8s} "
      f"{'f*P/N':>8s} {'eigenvalues':>28s}")
summary = {}
for name, (sol, G) in log_res.items():
    best = None
    for s in sol:
        nv = complex(sp.N(s[N].subs(nums)))
        pv = complex(sp.N(s[phi].subs(nums)))
        if abs(nv.imag) < 1e-9 and abs(pv.imag) < 1e-9 and nv.real > 0 and pv.real > 0:
            if best is None or nv.real > best[0]:
                best = (nv.real, pv.real, s)
    if best is None:
        print(f"  {name:>20s}   no viable interior equilibrium")
        continue
    nv, pv, s = best
    J = sp.N(G.jacobian(sp.Matrix([N, phi])).subs(s).subs(nums))
    ev = []
    for e, m in sp.Matrix(J).eigenvals().items():
        ev.extend([complex(sp.N(e))] * int(m))
    scr = name.startswith("scr")
    Pv = nums[a] * nv + 1 if scr else nv
    qv = max(0.0, 1 - nums[a] - 1 / nv) if scr else 0.0
    summary[name] = (nv, pv)
    txt = ", ".join(f"{e.real:+.4f}{e.imag:+.4f}i" if abs(e.imag) > 1e-12
                    else f"{e.real:+.4f}" for e in ev)
    print(f"  {name:>20s} {nv:9.4f} {pv:9.4f} {pv / nums[K]:8.4f} {qv:8.4f} "
          f"{nums[f] * Pv / nv:8.4f} {txt:>28s}")

if len(summary) == 2:
    (na, pa), (nb2, pb2) = summary["all-producer"], summary["scrounging (blob)"]
    print(f"\n  scrounging supports {nb2 / na:.3f}x the population while leaving"
          f" {pb2 / pa:.3f}x the standing resource")
    print(f"  ({pa / nums[K]:.1%} of pristine stock left -> {pb2 / nums[K]:.1%})")

print("\n  Population vs the finder's share a (logistic, other params as above):")
print(f"  {'a':>6s} {'N*':>9s} {'phi*/K':>8s} {'q*':>8s}")
best_a, scan = None, []
sol_b = log_res["scrounging (blob)"][0]
grid = [0.02, 0.05, 0.1, 0.14, 0.17, 0.2, 0.22, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.74]
for av in grid:
    nn = {**nums, a: av}
    cand = []
    for s in sol_b:
        nv = complex(sp.N(s[N].subs(nn)))
        pv = complex(sp.N(s[phi].subs(nn)))
        if abs(nv.imag) < 1e-9 and nv.real > 0 and pv.real > 0:
            cand.append((nv.real, pv.real))
    if not cand:
        continue
    nv, pv = max(cand)
    qv = 1 - av - 1 / nv
    if qv < 0:
        continue
    print(f"  {av:6g} {nv:9.4f} {pv / nums[K]:8.4f} {qv:8.4f}")
    scan.append((av, nv, pv))
    if best_a is None or nv > best_a[1]:
        best_a = (av, nv)

# golden-section refine on the interior maximum
lo, hi = grid[max(0, grid.index(best_a[0]) - 1)], grid[min(len(grid) - 1, grid.index(best_a[0]) + 1)]


def N_of_a(av):
    nn = {**nums, a: av}
    cand = [complex(sp.N(s[N].subs(nn))).real for s in sol_b
            if abs(complex(sp.N(s[N].subs(nn))).imag) < 1e-9
            and complex(sp.N(s[N].subs(nn))).real > 0]
    return max(cand) if cand else -1.0


gr = (math.sqrt(5) - 1) / 2
x1, x2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
for _ in range(40):
    if N_of_a(x1) < N_of_a(x2):
        lo, x1, x2 = x1, x2, lo + gr * (hi - x1)
    else:
        hi, x2, x1 = x2, x1, hi - gr * (x2 - lo)
a_opt = (lo + hi) / 2
print(f"  -> population is maximised at a = {a_opt:.4f} (N* = {N_of_a(a_opt):.4f}),")
print("     an interior optimum: a is a genuine trade-off, not something to")
print("     minimise. Too large and pooling stops paying; too small and the")
print("     finder cannot retain enough to keep producing worthwhile, so the")
print("     producer core -- and with it the whole group's intake -- shrinks.")
print("  NOTE the two objectives disagree: phi*/K falls monotonically in a over")
print("     this range, so the resource-sparing optimum is a -> 0, not a_opt.")

header("SUMMARY")
print(
    """
  * Fast switching collapses the model to 2-D with P(N) = min(N, a*N + 1).
    Everything follows from the producer count growing with slope a, not 1.

  * Harvest pressure is capped by the resource itself (f*P* = lam at
    equilibrium) in BOTH worlds. Scrounging does not reduce the harvest -- it
    changes how many people that harvest can support: N* = (P* - 1)/a instead
    of N* = P*.

  * Exponential resource: population and standing stock BOTH rise by
    (1 - f/lam)/a. Per-capita footprint falls from f to f*(a + 1/N).

  * Logistic resource: the same comparison with an honest depletion measure --
    more people, and a larger fraction of the pristine stock left standing.

  * The dynamic argument, stated carefully. With an EXPONENTIAL resource the
    all-producer society is a neutral oscillator: it cycles forever and returns
    arbitrarily close to zero resource every cycle. Scrounging damps this at
    rate mu*f/(2*lam). With a LOGISTIC resource the all-producer world is
    already self-damping (a stable spiral), and scrounging damps it further --
    enough to kill the oscillation outright, turning the spiral into a node.
    Either way the mechanism is the same: surplus population is absorbed into
    scrounging instead of being converted into harvest pressure.

  * What this does NOT show: scrounging does not make the first crash shallower.
    From the same start, both worlds draw the resource down comparably during
    the initial overshoot. The claim that survives is about recurrence and
    steady state, not about the worst case.
"""
)
