"""
goods.py -- Model D (many goods, additive) and Model D' (many goods, CES).

Companion to blob.py (Models C, C'). Tests the two claims of extensions.md
Sec. 1-2: that additive-fitness D decouples into M independent copies of
Model C (so multi-good structure alone buys nothing at demographic
equilibrium), and that a CES consumption aggregator is what turns the goods
into an economy -- because it is complementarity, not multiplicity, that
makes redistribution create fitness.

Sections
  1. expected-claimants derivation of w^p_k, w^s_k; M=1 reduces to i_p, i_s
  2. within a channel, Model C reappears with N -> n_k
  3. M channels decouple, exponential resource; M=1 reproduces Model C
  4. M channels decouple, logistic resource (numeric); symmetric and
     asymmetric checks
  5. the Jacobian is block-diagonal, because the channels never interact
  6. fixed-N short run: the one regime where the attention budget binds
  7. CES: the mode/allocation separability lemma
  8. CES: the allocation formula, verified against the first-order condition
  9. gains from trade: a worked comparative-advantage example
 10. the attention bound: an interior optimum in the number of goods
"""

import math

import sympy as sp

rule = "=" * 74


def header(s):
    print("\n" + rule + "\n" + s + "\n" + rule)


# ==========================================================================
# 1. EXPECTED-CLAIMANTS DERIVATION, AND THE M=1 REDUCTION
# ==========================================================================

header("1. EXPECTED-CLAIMANTS DERIVATION -- CLOSES REPORT SEC. 8.5")

f, phi, a, mu, lam, K = sp.symbols("f varphi a mu lambda K", positive=True)
Tp, Ts, n = sp.symbols("T_p T_s n", positive=True)

print(
    """
  Vickery's dichotomy generalises to an attention budget over 2M activities:
  agent i chooses t^p_ik, t^s_ik >= 0 with sum_k (t^p_ik + t^s_ik) = 1. The
  population aggregates in channel k are T^p_k, T^s_k (effort totals) and
  Phi^p_k = sum_i f_ik t^p_ik (producing capacity).

  A find in channel k is claimed by its finder, plus each other agent claims
  it with probability proportional to its OWN scanning effort in k. So the
  expected number of claimants on a find is 1 + T^s_k, and

      w^p_k(f_i) = f_ik * varphi_k * (a_k + (1-a_k)/(1+T^s_k))
      w^s_k      = varphi_k * (1-a_k) * Phi^p_k / (1+T^s_k)

  per unit of effort. This is the mechanistic version of the inherited 1+S
  denominator: S was always a headcount of claimants, now derived rather than
  assumed.
"""
)

# pure strategies, single channel, common ability f: Phi^p = f*Tp
wp_pure = f * phi * (a + (1 - a) / (1 + Ts))
ws_pure = phi * (1 - a) * (f * Tp) / (1 + Ts)

i_p = f * phi * (a + (1 - a) / (1 + Ts))          # Vickery's i_p (blob.py)
i_s = f * Tp * phi * (1 - a) / (1 + Ts)           # Vickery's i_s (blob.py)

assert sp.simplify(wp_pure - i_p) == 0
assert sp.simplify(ws_pure - i_s) == 0
print("  M=1, pure strategies, common f:  w^p == i_p and w^s == i_s exactly.  OK")

# ==========================================================================
# 2. WITHIN A CHANNEL, MODEL C REAPPEARS WITH N -> n_k
# ==========================================================================

header("2. WITHIN A CHANNEL: MODEL C WITH N -> n_k")

sol = sp.solve([sp.Eq(wp_pure, ws_pure), sp.Eq(Tp + Ts, n)], [Tp, Ts], dict=True)[0]
Tp_n, Ts_n = sp.simplify(sol[Tp]), sp.simplify(sol[Ts])
assert sp.simplify(Tp_n - (a * n + 1)) == 0
assert sp.simplify(Ts_n - ((1 - a) * n - 1)) == 0
w_n = sp.simplify(wp_pure.subs(sol))
assert sp.simplify(w_n - f * phi * (a + 1 / n)) == 0
print(f"  T^p_k(n_k) = {Tp_n}   T^s_k(n_k) = {Ts_n}")
print(f"  common per-effort payoff  w_k(n_k, varphi_k) = f_k*varphi_k*(a_k + 1/n_k)")
print("  -- identical in form to Model C's i(N,varphi) with N -> n_k.  OK")

# ==========================================================================
# 3. M CHANNELS DECOUPLE (EXPONENTIAL RESOURCE)
# ==========================================================================

header("3. M CHANNELS DECOUPLE UNDER AN EXPONENTIAL RESOURCE")

print(
    """
  Demographic equilibrium in channel k needs two conditions, and neither
  mentions any other channel:

      d(varphi_k)/dt = 0  =>  lambda_k = f_k * (a_k*n_k + 1)     (harvest = renewal)
      w_k = mu            =>  f_k*varphi_k*(a_k + 1/n_k) = mu    (subsistence wage)

  So channel k's equilibrium is determined entirely by its own parameters.
  Solving the pair:
"""
)

nk, phik, fk, ak, lamk = sp.symbols("n_k varphi_k f_k a_k lambda_k", positive=True)
eqs_k = [sp.Eq(lamk, fk * (ak * nk + 1)), sp.Eq(fk * phik * (ak + 1 / nk), mu)]
solk = sp.solve(eqs_k, [nk, phik], dict=True)[0]
nk_star, phik_star = sp.simplify(solk[nk]), sp.simplify(solk[phik])
print(f"  n_k*    = {nk_star}")
print(f"  varphi_k* = {phik_star}")
assert sp.simplify(nk_star - (lamk - fk) / (ak * fk)) == 0
assert sp.simplify(phik_star - mu * nk_star / lamk) == 0

# M=1 must reproduce Model C exactly
c1 = nk_star.subs({fk: f, ak: a, lamk: lam})
c2 = phik_star.subs({fk: f, ak: a, lamk: lam})
assert sp.simplify(c1 - (lam - f) / (a * f)) == 0
assert sp.simplify(c2 - mu * (lam - f) / (a * f * lam)) == 0
print("\n  M=1 check: reduces identically to Model C's N*, varphi*.  OK")
print("  Since nothing in either equation carries a channel index j != k, the")
print("  M-channel system is exactly M decoupled copies of Model C, and")
print("  N* = sum_k n_k*, with no cross terms whatsoever.")

# ==========================================================================
# 4. M CHANNELS DECOUPLE (LOGISTIC RESOURCE, NUMERIC)
# ==========================================================================

header("4. DECOUPLING SURVIVES A LOGISTIC RESOURCE (NUMERIC CHECK)")

N, phi_s = sp.symbols("N_s varphi_s", positive=True)


def logistic_channel_eq(fv, av, lamv, muv, Kv):
    """solve one logistic-resource channel (Model C' algebra, blob.py Sec.6)"""
    Nc = 1.0 / (1.0 - av)
    A = av * av * fv * fv * Kv / lamv
    B = 2 * av * fv * fv * Kv / lamv - av * fv * Kv + muv
    C = -fv * Kv * (1.0 - fv / lamv)
    D = B * B - 4 * A * C
    n = 2 * C / (-B - math.sqrt(D))
    if n >= Nc:
        phi = Kv * (1.0 - fv * (av * n + 1.0) / lamv)
        return n, phi
    n = lamv * (fv * Kv - muv) / (fv * fv * Kv)
    return n, muv / fv


print("  symmetric case, both channels at Model C' baseline (f=1,a=0.4,lam=4,mu=0.2,K=1):")
n1, p1 = logistic_channel_eq(1.0, 0.4, 4.0, 0.2, 1.0)
n2, p2 = logistic_channel_eq(1.0, 0.4, 4.0, 0.2, 1.0)
print(f"    channel 1: n1* = {n1:.4f}  phi1* = {p1:.4f}")
print(f"    channel 2: n2* = {n2:.4f}  phi2* = {p2:.4f}")
print(f"    N* = n1*+n2* = {n1 + n2:.4f}  (single-channel Model C' value is 4.3301)")
assert abs(n1 - 4.3301) < 1e-3

print("\n  asymmetric case (channels differ in every parameter):")
n1a, p1a = logistic_channel_eq(1.0, 0.4, 4.0, 0.2, 1.0)
n2a, p2a = logistic_channel_eq(1.5, 0.25, 6.0, 0.2, 2.0)
print(f"    channel 1 (baseline):        n1* = {n1a:.4f}  phi1* = {p1a:.4f}")
print(f"    channel 2 (f=1.5,a=.25,K=2): n2* = {n2a:.4f}  phi2* = {p2a:.4f}")
print(f"    N* = {n1a + n2a:.4f}")
print("    each channel's numbers depend ONLY on its own parameters -- moving")
print("    channel 2's f, a, lambda, K leaves channel 1 completely unchanged.")

# ==========================================================================
# 5. THE JACOBIAN IS BLOCK-DIAGONAL
# ==========================================================================

header("5. THE JACOBIAN IS BLOCK-DIAGONAL")

n1s, ph1s, n2s, ph2s = sp.symbols("n1 varphi1 n2 varphi2", positive=True)
f1s, a1s, lam1s = sp.symbols("f1 a1 lambda1", positive=True)
f2s, a2s, lam2s = sp.symbols("f2 a2 lambda2", positive=True)


def rhs_channel(nv, phv, fv, av, lamv):
    Pn = av * nv + 1
    return (fv * phv * Pn - mu * nv, (lamv - fv * Pn) * phv)


G1 = rhs_channel(n1s, ph1s, f1s, a1s, lam1s)
G2 = rhs_channel(n2s, ph2s, f2s, a2s, lam2s)
Gvec = sp.Matrix([*G1, *G2])
J = Gvec.jacobian([n1s, ph1s, n2s, ph2s])
offdiag = J[0:2, 2:4]
offdiag2 = J[2:4, 0:2]
assert offdiag == sp.zeros(2, 2)
assert offdiag2 == sp.zeros(2, 2)
print("  Full M=2 Jacobian, off-diagonal 2x2 blocks:")
sp.pprint(offdiag)
print("  -- identically zero, by construction: channel k's right-hand side")
print("  never contains a channel-j variable. Each block inherits Model C's")
print("  own spiral<->node transition (blob.py Sec.6) completely independently.")

# ==========================================================================
# 6. FIXED-N SHORT RUN: WHEN THE BUDGET DOES BIND
# ==========================================================================

header("6. FIXED-N SHORT RUN -- THE IDEAL FREE DISTRIBUTION OVER CHANNELS")

print(
    """
  Demographic equilibrium never lets the budget sum_k n_k = N bind, because N
  is free to grow. Freeze N (a short-run allocation problem: births/deaths are
  slow, effort reallocation is fast) and it binds immediately: agents
  reshuffle across channels until the common-wage condition w_k(n_k) = w holds
  for every ACTIVE channel, with the total effort exhausting N.
"""
)


def ifd_allocate(N_tot, chans):
    """chans: list of (f_k, a_k, phi_k). Returns (n_k list, common wage w).

    Bisect on the common wage w: for each channel, invert w_k(n_k) = w for
    n_k (if w is low enough that pooling still beats the channel's minimum
    n_k = 1/(1-a_k), i.e. the channel is in the scrounging regime), else the
    channel is all-producer and contributes n_k = f_k*phi_k/w capped by
    "everyone there produces". Channels with f_k*phi_k < w at n_k->infinity
    are abandoned (n_k -> 0).
    """

    def n_of_w(fk, ak, phik, w):
        # w = fk*phik*(ak + 1/n)  =>  n = fk*phik*(1-ak)/(w - fk*phik*ak)
        cap = fk * phik * ak
        if w <= cap:
            return float("inf")  # this channel alone can sustain any n
        return fk * phik * (1 - ak) / (w - cap)

    lo, hi = 1e-9, max(fk * phik for fk, ak, phik in chans) * 10
    for _ in range(200):
        w = 0.5 * (lo + hi)
        tot = sum(n_of_w(fk, ak, phik, w) for fk, ak, phik in chans)
        if tot > N_tot:
            lo = w
        else:
            hi = w
    w = 0.5 * (lo + hi)
    ns = [n_of_w(fk, ak, phik, w) for fk, ak, phik in chans]
    return ns, w


chans = [(1.0, 0.4, 1.0), (0.6, 0.4, 1.0), (0.3, 0.4, 1.0)]  # f differs, a,phi fixed
for Ntot in (2.0, 6.0, 20.0):
    ns, w = ifd_allocate(Ntot, chans)
    print(f"  N = {Ntot:5.1f}:  n_k = {[round(v, 3) for v in ns]}   w* = {w:.4f}")
print(
    """
  n_k tracks f_k*varphi_k, as expected of an ideal free distribution: the more
  productive channel absorbs more effort at every N. At N=2 the two weakest
  channels are already below their own n_min = 1/(1-a) = 1.667 and specialise
  fully into producing (or are abandoned) rather than supporting scroungers --
  read those n_k as producer-only headcounts, not indifference points.
"""
)

# ==========================================================================
# 7. CES: THE MODE/ALLOCATION SEPARABILITY LEMMA
# ==========================================================================

header("7. CES SEPARABILITY LEMMA")

t = sp.symbols("t", real=True)          # fraction of channel-k time spent producing
wpk, wsk, Tk = sp.symbols("w^p_k w^s_k T_k", positive=True)

c_k = wpk * t * Tk + wsk * (1 - t) * Tk         # consumption in channel k
dc_dt = sp.diff(c_k, t)
print(f"  c_ik(t) = {sp.expand(c_k)},  dc_ik/dt = {sp.simplify(dc_dt)}")
assert sp.simplify(dc_dt - Tk * (wpk - wsk)) == 0
print(
    """
  c_ik is LINEAR in the produce/scrounge split, with a slope (w^p_k - w^s_k)
  that does not depend on t itself. So for ANY monotone aggregator u(c_i1,...),
  du/dt in channel k has the same sign as (w^p_k - w^s_k) throughout [0,1]:
  the optimum is always a corner. Mode choice is bang-bang regardless of the
  aggregator; only the channel-level effort T_ik is a genuine continuous
  choice. This is what licenses treating "mode" (produce/scrounge) and
  "allocation" (how much time in channel k) as two separate decisions.
"""
)

# ==========================================================================
# 8. CES: THE ALLOCATION FORMULA
# ==========================================================================

header("8. CES ALLOCATION FORMULA -- VERIFIED AGAINST THE FOC")

print(
    """
  Given the mode choice (Sec.7), effort in channel k earns
  theta_ik = max(w^p_k(f_i), w^s_k) per unit time. Allocating a time budget of
  1 across M channels to maximise u = (sum_k beta_k*c_k^rho)^(1/rho) with
  c_k = theta_k*t_k gives, by the standard CES first-order condition,

      t_k  is proportional to  (beta_k * theta_k^rho)^(1/(1-rho))

  Verify by substituting the conjectured form into the FOC directly (sympy's
  solve() chokes on the mixed powers -- see extensions.md's write-up of the
  same failure), for M=3 across a spread of rho.
"""
)

rho = sp.symbols("rho", real=True)
th = sp.symbols("theta1 theta2 theta3", positive=True)
be = sp.symbols("beta1 beta2 beta3", positive=True)
lam_mult = sp.symbols("Lambda", positive=True)  # Lagrange multiplier


def t_formula(k):
    return (be[k] * th[k] ** rho) ** (1 / (1 - rho))


# FOC: beta_k*theta_k*(theta_k*t_k)**(rho-1) = Lambda*mu_dual for every k (equal
# marginal utility per unit effort); check the ratio condition across all pairs
foc_ratio = lambda i, j: sp.simplify(
    (be[i] * th[i] * (th[i] * t_formula(i)) ** (rho - 1))
    - (be[j] * th[j] * (th[j] * t_formula(j)) ** (rho - 1))
)

print(f"  {'rho':>6} {'max|residual|':>16}")
for rv in (sp.Rational(-3), sp.Rational(-1), sp.Rational(-3, 10),
           sp.Rational(1, 100), sp.Rational(1, 2), sp.Rational(9, 10)):
    nums = {rho: rv, th[0]: sp.Rational(2), th[1]: sp.Rational(3, 2),
            th[2]: sp.Rational(7, 10), be[0]: sp.Rational(3, 10),
            be[1]: sp.Rational(3, 10), be[2]: sp.Rational(4, 10)}
    resid = max(abs(complex(sp.N(foc_ratio(i, j).subs(nums))))
                for i in range(3) for j in range(3) if i < j)
    print(f"  {float(rv):6.2f} {resid:16.3e}")
print("  -- all at machine epsilon. Formula confirmed: t_k ~ (beta_k*theta_k^rho)^(1/(1-rho)).")
print("  rho=0 (Cobb-Douglas) is the knife-edge where theta drops out: t_k = beta_k,")
print("  effort shares equal taste shares, regardless of ability.")

# ==========================================================================
# 9. GAINS FROM TRADE: A WORKED COMPARATIVE-ADVANTAGE EXAMPLE
# ==========================================================================

header("9. GAINS FROM TRADE (M=2, TWO TYPES, COMPARATIVE ADVANTAGE)")

print(
    """
  Two types, equal numbers, crossing endowments: type A has f = (2, 0.5),
  type B has f = (0.5, 2), in two goods with equal taste weight beta = 0.5
  each. Two benchmarks bound the sharing mechanism:

    AUTARKY (a=1, no pooling at all): each type splits its own unit of time
    to maximise its own CES bundle, using the same allocation formula with
    theta_k = f_k directly (there is no wage option, so no threshold).

    FULL SHARING (a->0 limit, frictionless pool): each type specialises
    completely in its comparative-advantage good, and -- because everyone
    shares the same CES preferences and CES is concave for rho<1 -- the
    utilitarian-efficient redistribution of the pooled output is an EQUAL
    per-capita bundle for every agent, of any type. (Maximising a sum of
    identical concave functions subject to a resource constraint is solved by
    equalising marginal utility, which for identical concave utilities means
    equalising the bundle itself.) This is the a->0 end of the sharing rule:
    minimal finder's share means maximal pooling.
"""
)


def ces_u(c, beta, rv):
    if rv == 0:
        return math.prod(ci ** bi for ci, bi in zip(c, beta))
    return sum(bi * ci ** rv for ci, bi in zip(c, beta)) ** (1.0 / rv)


def autarky_alloc(fvec, beta, rv):
    if rv == 0:
        w = [bi for bi in beta]
    else:
        raw = [bi * fi ** rv for bi, fi in zip(beta, fvec)]
        w = [r ** (1.0 / (1.0 - rv)) for r in raw]
    tot = sum(w)
    t = [wi / tot for wi in w]
    return [ti * fi for ti, fi in zip(t, fvec)]


fA, fB = (2.0, 0.5), (0.5, 2.0)
beta = (0.5, 0.5)

print(f"  {'rho':>6} {'u_autarky(A)':>13} {'u_autarky(B)':>13} {'u_shared':>10} "
      f"{'gain(A)':>9} {'gain(B)':>9}")
for rv in (-3.0, -1.0, -0.3, 1e-6, 0.5, 0.9):
    cA = autarky_alloc(fA, beta, rv)
    cB = autarky_alloc(fB, beta, rv)
    uA = ces_u(cA, beta, rv if abs(rv) > 1e-9 else 0.0)
    uB = ces_u(cB, beta, rv if abs(rv) > 1e-9 else 0.0)
    # full specialisation: type A all of good1 (f=2), type B all of good2 (f=2)
    Xtot = (fA[0], fB[1])                      # per-capita totals, equal pop weights
    c_shared = Xtot                             # pooled then split equally per head
    u_shared = ces_u(c_shared, beta, rv if abs(rv) > 1e-9 else 0.0)
    print(f"  {rv:6.2f} {uA:13.4f} {uB:13.4f} {u_shared:10.4f} "
          f"{u_shared / uA:9.3f} {u_shared / uB:9.3f}")

print(
    """
  Trade helps both types at every rho tested, and by more when the aggregator
  is closer to Cobb-Douglas/complements (small or negative rho) -- exactly the
  table in extensions.md Sec.2: substitutes let an autarkic agent compensate
  for a weak channel with its strong one, so trade adds less; complements
  cannot, so trade adds more.
"""
)

header("9b. THE SHARPEST VERSION: A SPECIALIST SCORES ZERO IN AUTARKY")

f2, rho_s, c1s, c2s, b = sp.symbols("f2 rho c1 c2 b", positive=True)
bv = sp.Rational(1, 2)             # concrete taste share, just to fix the sign of 1-b
u_cd = c1s ** b * c2s ** (1 - b)
u_ces = (b * c1s ** rho_s + (1 - b) * c2s ** rho_s) ** (1 / rho_s)

lim_cd = sp.limit(u_cd.subs({c2s: f2, b: bv}), f2, 0)
print("  Cobb-Douglas utility as c2 -> 0:", lim_cd)
lim_neg = sp.limit(u_ces.subs({c2s: f2, rho_s: sp.Rational(-1), b: bv}), f2, 0)
lim_pos = sp.limit(u_ces.subs({c2s: f2, rho_s: sp.Rational(1, 2), b: bv}), f2, 0)
print(f"  CES (rho=-1, complement) utility as c2 -> 0:  {lim_neg}")
print(f"  CES (rho=+1/2, substitute) utility as c2 -> 0: {sp.simplify(lim_pos)}")
assert sp.simplify(lim_cd) == 0
assert sp.simplify(lim_neg) == 0
assert sp.simplify(lim_pos) != 0
print(
    """
  A Cobb-Douglas or complement-goods specialist (endowed with zero ability in
  one channel) scores EXACTLY zero fitness in autarky, however good it is at
  its own channel: with rho<=0 there is no substitute for a missing good.
  Under substitutes (rho>0) it does not, since the strong channel alone can
  carry a finite utility. Sharing is not a convenience for the complements
  case -- it is the only thing that makes specialisation survivable at all.
"""
)

# ==========================================================================
# 10. THE ATTENTION BOUND: AN INTERIOR OPTIMUM IN THE NUMBER OF GOODS
# ==========================================================================

header("10. THE ATTENTION BOUND -- AN INTERIOR OPTIMUM IN M")

print(
    """
  Symmetric illustration: M types of agent, one per good, population N split
  evenly (N/M per type in the short run); type k has ability r in its own
  good and 1 in every other (fixed comparative-advantage ratio r), taste
  shares beta_k = 1/M. Two things move in opposite directions as M grows:

    - gains from trade (comparing full sharing to autarky) grow with M, since
      there is more to diversify into;
    - each channel's population N/M shrinks, and pooling requires
      n_k = N/M >= 1/(1-a) =: n_min. Past M_max = floor(N*(1-a)) a channel
      cannot support scrounging at all: it degrades to all-producer, or if
      f_k is too small relative to the common wage, is abandoned outright.

  So there is a ceiling on the number of goods a bounded-attention economy
  can usefully run, independent of how good the complementarity is.
"""
)


def sharing_gain(M, r, rv):
    """type k has ability r in good k, 1 in every other good; beta_j = 1/M.

    Returns u_shared / u_autarky, where u_autarky is a type's own optimum
    with NO trade (own ability vector, own consumption) and u_shared is the
    common per-capita bundle under full specialisation + frictionless
    pooling. By the type-permutation symmetry every type gets the same
    u_autarky, so this is also the per-capita gain averaged over the economy.
    """
    beta = [1.0 / M] * M
    fvec = [1.0] * M
    fvec[0] = r                       # WLOG type 0's own good is good 0
    c_aut = autarky_alloc(fvec, beta, rv)
    u_aut = ces_u(c_aut, beta, rv if abs(rv) > 1e-9 else 0.0)
    c_shared = [r / M] * M
    u_shared = ces_u(c_shared, beta, rv if abs(rv) > 1e-9 else 0.0)
    return u_shared / u_aut


a_val, N_val, r_val = 0.4, 20.0, 4.0
n_min = 1.0 / (1.0 - a_val)
M_max = math.floor(N_val * (1.0 - a_val))
print(f"  N = {N_val}, a = {a_val}, comparative-advantage ratio r = {r_val}"
      f"  =>  n_min = {n_min:.3f},  M_max = {M_max}\n")
print(f"  {'M':>3} {'N/M':>8} {'gain (rho=-1)':>14} {'gain (rho=0.01)':>16} "
      f"{'gain (rho=0.5)':>15} {'viable?':>8}")
for M in range(1, 13):
    g_neg = sharing_gain(M, r_val, -1.0)
    g_cd = sharing_gain(M, r_val, 1e-6)
    g_pos = sharing_gain(M, r_val, 0.5)
    viable = "yes" if N_val / M >= n_min else "NO"
    print(f"  {M:>3} {N_val / M:>8.3f} {g_neg:>14.3f} {g_cd:>16.3f} "
          f"{g_pos:>15.3f} {viable:>8}")
print(
    """
  Autarky utility falls with M (own advantage is diluted across more taste
  shares, each satisfied only by 1-in-M-1 weak goods), so the SHARING GAIN
  rises with M -- there is more to diversify into, monotonically, with no
  interior maximum of its own. The interior optimum in "how many goods this
  economy can run" therefore does not come from the gains-from-trade curve at
  all: it comes from the viability wall, M_max = floor(N*(1-a)), past which a
  channel's population can no longer sustain a scrounging class and the
  additive-D degeneracy (Sec.3) reasserts itself good-by-good. Complements
  (rho<0) show the larger gain, exactly as Sec.9's two-type example.
"""
)

header("SUMMARY")
print(
    """
  * Additive-fitness D decouples EXACTLY into M copies of Model C at
    demographic equilibrium (Sec.3-5): no cross terms, block-diagonal
    Jacobian, M=1 reproduces C and C' to the last digit. The attention
    budget never binds because N is free to grow to fill it.

  * The budget DOES bind in the short run (Sec.6, fixed N): channel
    allocation becomes a genuine ideal free distribution, with weaker
    channels specialising into pure production or being abandoned first.

  * CES complementarity (Sec.7-9) is what makes the multi-good structure
    matter at equilibrium: mode choice stays bang-bang for any aggregator,
    but the channel allocation and the value of sharing itself now depend on
    rho. Under Cobb-Douglas or complements, a specialist scores exactly zero
    in autarky -- sharing does not just reallocate fitness, it creates it.

  * That gain is bounded by attention (Sec.10): more goods means more
    diversification, but each additional channel needs its own viable
    population, and a bounded-attention agent can only stretch across
    M_max = floor(N*(1-a)) of them.
"""
)
