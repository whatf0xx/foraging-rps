"""
figs.py -- generate every figure in producer-scrounger-models.typ

Companion to dpa.py (Models A, B) and blob.py (Models C, C'). The vector fields
here are re-stated rather than imported, so that this script is a standalone,
readable record of exactly what was integrated to make each panel: importing
dpa/blob would also execute their symbolic analysis and printing.

Numerics are pure-Python RK4 (stdlib only) for the same reason as in dpa.py --
the models must stay reproducible without numpy. numpy/matplotlib are used only
for rendering.

Output: figs/*.svg (+ .png for eyeballing), one file per figure. Text is
converted to paths so typst renders labels identically without needing the
fonts, and the figure font is Computer Modern to match the document body.

Run:  .env/bin/python figs.py
"""

import math
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# text as paths: typst has no access to matplotlib's fonts, and glyph fallback
# silently changes the metrics of every label
matplotlib.rcParams.update({
    "svg.fonttype": "path",
    "font.family": "serif",
    "font.serif": ["cmr10"],          # matches Latin Modern Roman in the .typ
    "mathtext.fontset": "cm",
    "axes.formatter.use_mathtext": True,
    "axes.unicode_minus": False,      # cmr10 has no U+2212; would warn on every tick
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 8.5,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.5,
    "ytick.major.size": 2.5,
    "lines.linewidth": 1.1,
    "legend.frameon": False,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 200,
})

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figs")
os.makedirs(OUT, exist_ok=True)

# column widths of the two-column A4 layout in producer-scrounger-models.typ
COL = 3.27      # inches, one column
FULL = 6.85     # inches, spanning both columns

C_RES = "#2a7f62"    # resource
C_PROD = "#1f4e79"   # producers
C_SCR = "#d1701c"    # scroungers
C_POP = "#5b2c83"    # total population
C_AP = "#b03a2e"     # the all-producer world
C_BLOB = "#1f4e79"   # the scrounging world
GREY = "#888888"

BASE = dict(f=1.0, a=0.4, lam=4.0, mu=0.2, K=1.0)


def save(fig, name):
    for ext in ("svg", "png"):     # svg for typst, png only for quick eyeballing
        fig.savefig(os.path.join(OUT, "%s.%s" % (name, ext)),
                    bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print("  wrote figs/%s.svg" % name)


# ---------------------------------------------------------------------------
# integrator
# ---------------------------------------------------------------------------

def rk4(rhs, y0, p, T, dt, every=1):
    """fixed-step RK4; returns (times, states) subsampled every `every` steps"""
    y = tuple(y0)
    n = int(round(T / dt))
    ts, ys = [0.0], [y]
    for k in range(n):
        t = k * dt
        k1 = rhs(y, p)
        k2 = rhs(tuple(yi + 0.5 * dt * ki for yi, ki in zip(y, k1)), p)
        k3 = rhs(tuple(yi + 0.5 * dt * ki for yi, ki in zip(y, k2)), p)
        k4 = rhs(tuple(yi + dt * ki for yi, ki in zip(y, k3)), p)
        y = tuple(yi + dt / 6.0 * (a1 + 2 * a2 + 2 * a3 + a4)
                  for yi, a1, a2, a3, a4 in zip(y, k1, k2, k3, k4))
        if (k + 1) % every == 0:
            ts.append(t + dt)
            ys.append(y)
    return ts, ys


# ---------------------------------------------------------------------------
# vector fields
# ---------------------------------------------------------------------------

def rhs_ps(y, p):
    """Models A and B: (phi, P, S). mu_P, mu_S default to 0 -> Model A."""
    ph, P, S = y
    mp, ms = p.get("muP", 0.0), p.get("muS", 0.0)
    f, a = p["f"], p["a"]
    ip = f * ph * (a * S + 1.0) / (1.0 + S)
    isc = f * P * ph * (1.0 - a) / (1.0 + S)
    return ((p["lam"] - f * P) * ph, P * (ip - mp), S * (isc - ms))


def rhs_lv(y, p):
    """Model B restricted to the invariant face S = 0: pure Lotka-Volterra"""
    ph, P = y
    return ((p["lam"] - p["f"] * P) * ph, P * (p["f"] * ph - p["muP"]))


def P_of(N, p):
    """the one function that distinguishes the two worlds"""
    return min(N, p["a"] * N + 1.0) if p.get("scrounge", True) else N


def rhs_blob(y, p):
    """Model C: (N, phi), exponential resource"""
    N, ph = y
    Pn = P_of(N, p)
    return (p["f"] * ph * Pn - p["mu"] * N, (p["lam"] - p["f"] * Pn) * ph)


def rhs_blob_log(y, p):
    """Model C': (N, phi), logistic resource"""
    N, ph = y
    Pn = P_of(N, p)
    return (p["f"] * ph * Pn - p["mu"] * N,
            p["lam"] * ph * (1.0 - ph / p["K"]) - p["f"] * Pn * ph)


def rhs_switch(y, p):
    """finite imitation rate kappa on top of Model B (mu_P = mu_S = mu)"""
    ph, P, S = y
    N = P + S
    f, a = p["f"], p["a"]
    ip = f * ph * (a * S + 1.0) / (1.0 + S)
    isc = f * P * ph * (1.0 - a) / (1.0 + S)
    flow = p["kappa"] * P * S / N * (ip - isc)      # P -> S when i_s > i_p
    return ((p["lam"] - f * P) * ph,
            P * (ip - p["mu"]) + flow,
            S * (isc - p["mu"]) - flow)


# ---------------------------------------------------------------------------
# closed-form equilibria
# ---------------------------------------------------------------------------

def eq_logistic(a, p):
    """Model C' equilibrium, choosing the correct regime.

    Substituting u = aN+1 into f*phi*u = mu*N and phi = K(1 - f*u/lam) and
    clearing one factor of a gives a quadratic in N directly:

        A N^2 + B N + C = 0,   A = a^2 f^2 K / lam
                               B = 2 a f^2 K / lam - a f K + mu
                               C = -f K (1 - f/lam)

    which (unlike the quadratic in u) stays well conditioned as a -> 0, where
    A -> 0 and the root degenerates to the linear one N* = fK(1-f/lam)/mu.
    Returns (N*, phi*, q*, regime).
    """
    f, lam, mu, K = p["f"], p["lam"], p["mu"], p["K"]
    Nc = 1.0 / (1.0 - a)
    A = a * a * f * f * K / lam
    B = 2 * a * f * f * K / lam - a * f * K + mu
    C = -f * K * (1.0 - f / lam)
    D = B * B - 4 * A * C
    # stable form of the positive root: 2C / (-B - sqrt(D)), valid as A -> 0
    N = 2 * C / (-B - math.sqrt(D))
    if N >= Nc:
        phi = K * (1.0 - f * (a * N + 1.0) / lam)
        return N, phi, 1.0 - a - 1.0 / N, "blob"
    N = lam * (f * K - mu) / (f * f * K)            # all-producer branch
    return N, mu / f, 0.0, "all-producer"


def optimum(p):
    """Exact population optimum of Model C'.

    Implicit differentiation of the quadratic above at dN*/da = 0 needs
    F_a = 0, i.e. N = (lam/2 - f)/(af); substituting back into F = 0 gives a
    closed form.  The striking part is u* = aN*+1 = lam/(2f), i.e. f P* =
    lam/2 exactly -- the population-maximising finder's share is precisely the
    one that holds the resource at maximum sustainable yield, phi* = K/2.
    """
    f, lam, mu, K = p["f"], p["lam"], p["mu"], p["K"]
    return (2 * mu * (lam - 2 * f) / (f * lam * K),   # a_opt
            lam * K / (4 * mu),                       # N*_max
            K / 2.0)                                  # phi* at the optimum


def boundary(p):
    """exact a at which q* = 0 and the blob merges into the all-producer world"""
    f, lam, mu, K = p["f"], p["lam"], p["mu"], p["K"]
    return 1.0 - f * f * K / (lam * (f * K - mu))


def jac_logistic(N, phi, a, p, scrounge=True):
    """Jacobian of Model C' at an equilibrium (2x2, evaluated numerically)"""
    f, lam, mu, K = p["f"], p["lam"], p["mu"], p["K"]
    dP = a if scrounge else 1.0
    Pn = a * N + 1.0 if scrounge else N
    return np.array([[f * phi * dP - mu, f * Pn],
                     [-f * dP * phi, lam * (1 - 2 * phi / K) - f * Pn]])


# ===========================================================================
# FIGURE 1 -- Model A: conservative collapse
# ===========================================================================

def fig_modelA():
    p = dict(f=1.0, a=0.4, lam=1.0)
    ts, ys = rk4(rhs_ps, (1.0, 0.1, 0.05), p, T=400, dt=1e-3, every=50)
    phi = [y[0] for y in ys]
    P = [y[1] for y in ys]
    S = [y[2] for y in ys]
    H = [(1 - p["a"]) * y[1] - p["a"] * y[2] - math.log(y[2]) for y in ys]
    print("  Model A: P_inf=%.4f S_inf=%.4f q_inf=%.4f  H=%.6f (drift %.2e)"
          % (P[-1], S[-1], S[-1] / (P[-1] + S[-1]), H[0], max(H) - min(H)))

    fig, ax = plt.subplots(2, 1, figsize=(COL, 3.5))

    # (a) collapse of phi and the frozen populations
    a0 = ax[0]
    m = [i for i, t in enumerate(ts) if t <= 18]
    a0.semilogy([ts[i] for i in m], [max(phi[i], 1e-30) for i in m], color=C_RES)
    a0.set_ylim(1e-18, 3)
    a0.set_xlim(0, 21)
    a0.set_xticks([0, 5, 10, 15])
    a0.set_ylabel(r"$\varphi$", color=C_RES)
    a0.tick_params(axis="y", colors=C_RES)
    a0.set_xlabel("$t$")
    a0.axvline(next(ts[i] for i in m if P[i] > p["lam"] / p["f"]),
               color=GREY, lw=0.6, ls=":")
    a0.text(1.4, 2e-16, r"$P>\lambda/f$" "\n" "from here", fontsize=6.2, color=GREY)
    a1 = a0.twinx()
    a1.plot([ts[i] for i in m], [P[i] for i in m], color=C_PROD, lw=1.0)
    a1.plot([ts[i] for i in m], [S[i] for i in m], color=C_SCR, lw=1.0)
    a1.set_ylabel("$P$, $S$")
    a1.set_ylim(0, 5.6)
    a1.spines["top"].set_visible(False)
    a1.text(18.6, P[-1], "$P$", color=C_PROD, fontsize=7.5, va="center")
    a1.text(18.6, S[-1], "$S$", color=C_SCR, fontsize=7.5, va="center")
    a0.set_title("(a) populations freeze as the resource is spent", loc="left")

    # (b) orbit sits on a level curve of H
    a2 = ax[1]
    Pg, Sg = np.meshgrid(np.linspace(0.01, 6.0, 300), np.linspace(0.01, 1.6, 300))
    Hg = (1 - p["a"]) * Pg - p["a"] * Sg - np.log(Sg)
    a2.contour(Pg, Sg, Hg, levels=np.arange(1.0, 7.0, 0.5),
               colors=GREY, linewidths=0.4, linestyles="-")
    a2.plot(P, S, color=C_POP, lw=1.6)
    a2.plot(P[0], S[0], "o", color=C_POP, ms=3)
    a2.plot(P[-1], S[-1], "s", color=C_POP, ms=3.5)
    a2.text(P[-1] - 0.15, S[-1] + 0.12, "frozen", fontsize=6.5, color=C_POP, ha="right")
    sg = np.linspace(0.01, 1.6, 200)
    a2.plot(p["a"] * sg / (1 - p["a"]), sg, ls="--", color="k", lw=0.7)
    a2.text(1.15, 1.38, r"$q\to1-a$ asymptote" "\n" r"(never reached)",
            fontsize=6.5, ha="left")
    a2.set_xlim(0, 6)
    a2.set_ylim(0, 1.6)
    a2.set_xlabel("$P$")
    a2.set_ylabel("$S$")
    a2.set_title(r"(b) the orbit is a level set of $H$", loc="left")

    fig.tight_layout(pad=0.3)
    save(fig, "modelA")


# ===========================================================================
# FIGURE 2 -- Model A: q_inf vs resource-time
# ===========================================================================

def fig_modelA_sweep():
    a = 0.4
    lams = [0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]
    qs = []
    for lam in lams:
        _, ys = rk4(rhs_ps, (1.0, 0.1, 0.05), dict(f=1.0, a=a, lam=lam),
                    T=400, dt=1e-3, every=2000)
        P, S = ys[-1][1], ys[-1][2]
        qs.append(S / (P + S))
    print("  Model A sweep: " + ", ".join("lam=%g q=%.3f" % z for z in zip(lams, qs)))

    fig, ax = plt.subplots(figsize=(COL, 1.75))
    ax.semilogx(lams, qs, "o-", color=C_POP, ms=3)
    ax.axhline(1 - a, color="k", ls="--", lw=0.7)
    ax.text(0.3, 1 - a - 0.045, r"$1-a$ (Vickery, $N\to\infty$)", fontsize=6.5)
    ax.set_xlabel(r"$\lambda$   (resource renewal, i.e. resource-time available)")
    ax.set_ylabel(r"$q_\infty$")
    ax.set_ylim(0, 0.68)
    fig.tight_layout(pad=0.3)
    save(fig, "modelA_sweep")


# ===========================================================================
# FIGURE 3 -- Model B: spiral to coexistence
# ===========================================================================

def fig_modelB():
    p = dict(f=1.0, a=0.4, lam=4.0, muP=0.2, muS=0.2)
    Ps, Ss = p["lam"] / p["f"], (((1 - p["a"]) * p["muP"] / p["muS"] * p["lam"]
                                  / p["f"]) - 1) / p["a"]
    phis = (p["lam"] * p["muP"] - p["f"] * p["muS"]) / (p["a"] * p["lam"] * p["f"])
    print("  Model B: phi*=%.4f P*=%.4f S*=%.4f" % (phis, Ps, Ss))

    ts, ys = rk4(rhs_ps, (0.5, 2.0, 1.0), p, T=600, dt=1e-3, every=100)
    fig, ax = plt.subplots(2, 1, figsize=(COL, 3.4))

    ax[0].plot(ts, [y[1] for y in ys], color=C_PROD, label="$P$")
    ax[0].plot(ts, [y[2] for y in ys], color=C_SCR, label="$S$")
    ax[0].plot(ts, [y[0] for y in ys], color=C_RES, label=r"$\varphi$")
    for v, c in ((Ps, C_PROD), (Ss, C_SCR), (phis, C_RES)):
        ax[0].axhline(v, color=c, ls=":", lw=0.6)
    ax[0].set_xlabel("$t$")
    ax[0].set_ylabel("state")
    ax[0].set_xlim(0, 150)          # ~21 cycles; the full T=600 run renders solid
    ax[0].set_ylim(0, 7.6)
    ax[0].legend(ncol=3, loc="upper right", handlelength=1.2, columnspacing=1.0)
    ax[0].set_title("(a) weakly damped approach to coexistence", loc="left")

    ax[1].plot([y[1] for y in ys], [y[2] for y in ys], color=C_POP, lw=0.8)
    ax[1].plot(Ps, Ss, "*", color="k", ms=7)
    ax[1].plot(2.0, 1.0, "o", color=C_POP, ms=3)
    sg = np.linspace(0.05, 5.0, 200)
    ax[1].plot((p["a"] * sg + 1) / (1 - p["a"]), sg, ls="--", color="k", lw=0.7)
    ax[1].text(0.25, 5.15, r"$aS+1=(1-a)P$" "\n" r"(equilibrium ratio)", fontsize=6.5)
    ax[1].set_xlabel("$P$")
    ax[1].set_ylabel("$S$")
    ax[1].set_xlim(0, 8)
    ax[1].set_ylim(0, 6)
    ax[1].set_title("(b) the same orbit, projected", loc="left")

    fig.tight_layout(pad=0.3)
    save(fig, "modelB")


# ===========================================================================
# FIGURE 4 -- Model B: cycle-averaged invasion
# ===========================================================================

def fig_invasion():
    p = dict(f=1.0, a=0.4, lam=4.0, muP=0.2)
    T, dt = 4000.0, 2e-3
    y = (0.5, 2.0)
    acc = 0.0
    ts, run, cyc_t, cyc = [], [], [], []
    n = int(T / dt)
    for k in range(n):
        acc += y[0] * y[1] * dt
        k1 = rhs_lv(y, p)
        k2 = rhs_lv(tuple(v + 0.5 * dt * d for v, d in zip(y, k1)), p)
        k3 = rhs_lv(tuple(v + 0.5 * dt * d for v, d in zip(y, k2)), p)
        k4 = rhs_lv(tuple(v + dt * d for v, d in zip(y, k3)), p)
        y = tuple(v + dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
                  for v, a1, a2, a3, a4 in zip(y, k1, k2, k3, k4))
        t = (k + 1) * dt
        if (k + 1) % 200 == 0 and t > 5:
            ts.append(t)
            run.append(acc / t)
        if (k + 1) % 20 == 0 and t < 40:
            cyc_t.append(y[1])
            cyc.append(y[0])
    pred = p["lam"] * p["muP"] / p["f"] ** 2
    muS_crit = (1 - p["a"]) * pred
    print("  Model B invasion: <phi P>=%.5f (predicted %.4f); exponent %+.5f at "
          "mu_S=0.2, %+.5f at mu_S=0.9; sign flips at mu_S=%.4f"
          % (run[-1], pred, (1 - p["a"]) * run[-1] - 0.2,
             (1 - p["a"]) * run[-1] - 0.9, muS_crit))

    fig, ax = plt.subplots(figsize=(COL, 1.9))
    # log T: on a linear axis the per-cycle wobble of the running mean fills
    # the first few hundred units solid and the convergence is invisible
    ax.semilogx(ts, run, color=C_POP, lw=0.9)
    ax.axhline(pred, color="k", ls="--", lw=0.7)
    ax.text(60, 0.665, r"$\lambda\mu_P/f^2=0.8$", fontsize=6.8)
    ax.set_xlabel("$T$   (length of the averaging window)")
    ax.set_ylabel(r"$\frac{1}{T}\int_0^T\!\varphi P\,\mathrm{d}t$")
    ax.set_ylim(0.45, 1.15)
    ax.set_xlim(8, 4000)

    ins = ax.inset_axes([0.60, 0.60, 0.38, 0.40])
    ins.plot(cyc_t, cyc, color=C_AP, lw=0.7)
    ins.plot(p["lam"] / p["f"], p["muP"] / p["f"], "*", color="k", ms=5)
    ins.set_xlabel("$P$", fontsize=6, labelpad=1)
    ins.set_ylabel(r"$\varphi$", fontsize=6, labelpad=1)
    ins.tick_params(labelsize=5.5, pad=1)
    ins.set_title("the LV cycle", fontsize=6, pad=1.5)
    for sp in ("top", "right"):
        ins.spines[sp].set_visible(False)
    fig.tight_layout(pad=0.3)
    save(fig, "invasion")


# ===========================================================================
# FIGURE 5 -- Model B: raising producer mortality widens the niche
# ===========================================================================

def fig_mortality():
    f, a, lam, muS = 1.0, 0.4, 4.0, 0.2
    mps = np.linspace(f * muS / ((1 - a) * lam) * 1.001, 0.9, 300)
    S = ((1 - a) * (mps / muS) * lam / f - 1) / a
    phi = (lam * mps - f * muS) / (a * lam * f)
    fig, ax = plt.subplots(figsize=(COL, 1.85))
    ax.plot(mps, S, color=C_SCR, label="$S^*$")
    ax.plot(mps, phi, color=C_RES, label=r"$\varphi^*$")
    ax.axhline(lam / f, color=C_PROD, ls="-", lw=1.1)
    ax.text(0.62, lam / f + 0.6, r"$P^*=\lambda/f$ (pinned)", color=C_PROD, fontsize=7)
    ax.axvline(f * muS / ((1 - a) * lam), color=GREY, ls=":", lw=0.7)
    ax.text(0.145, 12.0, "coexistence\nboundary", fontsize=6.5, color=GREY)
    ax.text(0.50, 13.1, "$S^*$", color=C_SCR, fontsize=8)
    ax.text(0.845, 2.55, r"$\varphi^*$", color=C_RES, fontsize=8)
    ax.set_xlabel(r"$\mu_P$   (producer mortality, $\mu_S=0.2$ fixed)")
    ax.set_ylabel("equilibrium value")
    ax.set_ylim(0, 16)
    ax.set_xlim(0.05, 0.95)
    fig.tight_layout(pad=0.3)
    save(fig, "mortality")


# ===========================================================================
# FIGURE 6 -- the mechanism in one line: P(N)
# ===========================================================================

def fig_PofN():
    a = 0.4
    Nc = 1.0 / (1 - a)
    N = np.linspace(0, 12, 400)
    fig, ax = plt.subplots(figsize=(COL, 1.95))
    ax.plot(N, N, color=C_AP, label="all-producer:  $P=N$")
    ax.plot(N, np.minimum(N, a * N + 1), color=C_BLOB,
            label=r"scrounging:  $P=\min(N,\,aN+1)$")
    ax.fill_between(N, np.minimum(N, a * N + 1), N, color=C_SCR, alpha=0.16)
    ax.text(7.0, 8.0, "scroungers\n$S=N-P$", fontsize=7, color="#9c5310", ha="center")
    ax.plot(Nc, Nc, "o", color="k", ms=3)
    ax.annotate(r"$N_c=\frac{1}{1-a}$", xy=(Nc, Nc), xytext=(2.6, 8.4),
                fontsize=7, arrowprops=dict(arrowstyle="-", lw=0.5, color="k"))
    ax.annotate("", xy=(11.4, a * 11.4 + 1), xytext=(11.4, 11.4),
                arrowprops=dict(arrowstyle="<->", lw=0.6, color="k"))
    ax.set_xlabel("$N$   (population)")
    ax.set_ylabel("$P$   (harvest pressure $fP$)")
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 12.6)
    ax.legend(loc="lower right", handlelength=1.4)
    fig.tight_layout(pad=0.3)
    save(fig, "PofN")


# ===========================================================================
# FIGURE 7 -- the buffer (full width)
# ===========================================================================

def fig_buffer():
    T, dt, every = 4000.0, 1e-3, 200
    out = {}
    for scr in (False, True):
        p = dict(BASE, scrounge=scr)
        ts, ys = rk4(rhs_blob, (2.0, 0.6), p, T=T, dt=dt, every=every)
        out[scr] = (ts, [y[0] for y in ys], [y[1] for y in ys])

    wins = [(0, 200), (200, 1000), (1000, 2000), (2000, 4000)]
    mins = {}
    for scr in (False, True):
        ts, _, ph = out[scr]
        mins[scr] = [min(v for t, v in zip(ts, ph) if lo <= t < hi) for lo, hi in wins]
    print("  buffer, windowed min phi:")
    for scr in (False, True):
        print("    %-13s %s" % ("scrounging" if scr else "all-producer",
                                "  ".join("%.6g" % v for v in mins[scr])))
    print("    peak N: all-producer %.4f, scrounging %.4f"
          % (max(out[False][1]), max(out[True][1])))

    # panels (a),(b) show only the first ~17 cycles: the period is
    # 2*pi/sqrt(lam*mu) ~ 7, so plotting all of t<4000 renders as a solid block
    TS = 120.0
    fig, ax = plt.subplots(1, 3, figsize=(FULL, 2.15))

    a0 = ax[0]
    for scr, c, lab in ((False, C_AP, "all-producer"), (True, C_BLOB, "scrounging")):
        ts, N, _ = out[scr]
        m = [i for i, t in enumerate(ts) if t <= TS]
        a0.plot([ts[i] for i in m], [N[i] for i in m], color=c, label=lab, lw=0.9)
    a0.axhline(4.0, color=C_AP, ls=":", lw=0.7)
    a0.axhline(7.5, color=C_BLOB, ls=":", lw=0.7)
    a0.text(TS * 1.03, 4.0, "$N^*=4$", color=C_AP, fontsize=6.3, va="center")
    a0.text(TS * 1.03, 7.5, "$N^*=7.5$", color=C_BLOB, fontsize=6.3, va="center")
    a0.set_xlabel("$t$")
    a0.set_ylabel("$N$")
    a0.set_xlim(0, TS * 1.22)
    a0.set_ylim(0, 17.5)
    a0.set_xticks([0, 50, 100])
    a0.legend(loc="upper right", handlelength=1.3, ncol=2, columnspacing=0.9)
    a0.set_title("(a) population", loc="left")

    a1 = ax[1]
    for scr, c in ((False, C_AP), (True, C_BLOB)):
        ts, _, ph = out[scr]
        m = [i for i, t in enumerate(ts) if t <= TS]
        a1.semilogy([ts[i] for i in m], [max(ph[i], 1e-6) for i in m], color=c, lw=0.9)
    a1.axhline(0.3655, color=C_BLOB, ls="--", lw=0.7)
    a1.set_xlabel("$t$")
    a1.set_ylabel(r"$\varphi$")
    a1.set_xlim(0, TS)
    a1.set_ylim(3e-4, 20)
    a1.text(TS * 0.5, 1.6, "scrounging settles above 0.3655", fontsize=6.2,
            color=C_BLOB)
    a1.text(TS * 0.30, 4.0e-4, "all-producer crashes again every cycle",
            fontsize=6.2, color=C_AP)
    a1.set_title("(b) resource (log scale)", loc="left")

    a2 = ax[2]
    x = np.arange(len(wins))
    a2.bar(x - 0.19, mins[False], 0.36, color=C_AP, label="all-producer")
    a2.bar(x + 0.19, mins[True], 0.36, color=C_BLOB, label="scrounging")
    a2.set_yscale("log")
    a2.set_xticks(x)
    a2.set_xticklabels(["0-200", "200-1k", "1k-2k", "2k-4k"], fontsize=6.3)
    a2.set_xlabel("time window")
    a2.set_ylabel(r"$\min\varphi$ within window")
    a2.set_ylim(3e-4, 8)
    a2.legend(loc="upper left", handlelength=1.1, ncol=2, columnspacing=0.9)
    a2.set_title("(c) recurrence, not worst case", loc="left")

    fig.tight_layout(pad=0.3, w_pad=1.6)
    save(fig, "buffer")


# ===========================================================================
# FIGURE 8 -- Model C phase portraits: centre vs focus
# ===========================================================================

def fig_portrait():
    fig, ax = plt.subplots(1, 2, figsize=(COL, 1.95), sharey=True)
    p0 = dict(BASE, scrounge=False)
    p1 = dict(BASE, scrounge=True)

    for axi, p, c, ttl, Ns, phs, ics, T in (
            (ax[0], p0, C_AP, "(a) all-producer", 4.0, 0.2,
             ((2.5, 0.05), (3.2, 0.05), (4.0, 0.05)), 200),
            (ax[1], p1, C_BLOB, "(b) scrounging", 7.5, 0.375,
             ((7.5, 0.045),), 150)):
        for ic in ics:
            _, ys = rk4(rhs_blob, ic, p, T=T, dt=1e-3, every=40)
            axi.plot([y[0] for y in ys], [y[1] for y in ys], color=c, lw=0.5)
            axi.plot(ic[0], ic[1], "o", color=c, ms=2.2)
        axi.plot(Ns, phs, "*", color="k", ms=6)
        axi.set_xlabel("$N$")
        axi.set_title(ttl, loc="left")
        axi.set_xlim(0, 17)
        axi.set_ylim(0, 1.35)
    ax[0].set_ylabel(r"$\varphi$")
    ax[0].text(0.40, 0.90, "closed orbits\n(neutral centre)", fontsize=6.5,
               transform=ax[0].transAxes, color=C_AP, va="top")
    ax[1].text(0.04, 0.90, "spirals in\n(stable focus)", fontsize=6.5,
               transform=ax[1].transAxes, color=C_BLOB, va="top")
    fig.tight_layout(pad=0.3)
    save(fig, "portrait")


# ===========================================================================
# FIGURE 9 -- the fast-switching limit: slaving gap ~ 1/kappa
# ===========================================================================

def fig_kappa():
    kappas = [1, 3, 10, 30, 100, 300]
    gaps = []
    for kap in kappas:
        p = dict(BASE, kappa=float(kap))
        N0, phi0 = 6.0, 0.375
        q0 = 1 - p["a"] - 1.0 / N0                 # start ON the slow manifold
        dt = min(2e-4, 0.02 / kap)
        ts, ys = rk4(rhs_switch, (phi0, N0 * (1 - q0), N0 * q0), p,
                     T=120.0, dt=dt, every=max(1, int(0.02 / dt)))
        g = 0.0
        for t, (ph, P, S) in zip(ts, ys):
            if t < 5:                               # skip the initial layer
                continue
            N = P + S
            g = max(g, abs(S / N - (1 - p["a"] - 1.0 / N)))
        gaps.append(g)
    print("  kappa study: " + ", ".join("%g:%.2e" % z for z in zip(kappas, gaps)))

    fig, ax = plt.subplots(figsize=(COL, 1.85))
    ax.loglog(kappas, gaps, "o-", color=C_POP, ms=3.5, label=r"$\sup_t|q-q^*(N)|$")
    ref = [gaps[-1] * kappas[-1] / k for k in kappas]
    ax.loglog(kappas, ref, ls="--", color="k", lw=0.7, label=r"$\propto 1/\kappa$")
    ax.axvspan(0.8, 30, color=GREY, alpha=0.13, lw=0)
    ax.text(1.15, 1.6e-3, "no timescale\nseparation:\ngap saturates",
            fontsize=6.3, color="#555555")
    ax.set_xlabel(r"$\kappa$   (imitation rate)")
    ax.set_ylabel("slaving gap")
    ax.legend(loc="upper right", handlelength=1.4)
    fig.tight_layout(pad=0.3)
    save(fig, "kappa")


# ===========================================================================
# FIGURE 10 -- the two optima disagree (full width)
# ===========================================================================

def fig_optima():
    p = BASE
    A = np.linspace(1e-4, 0.98, 800)
    N, PH, Q = [], [], []
    for a in A:
        n, ph, q, _ = eq_logistic(a, p)
        N.append(n)
        PH.append(ph / p["K"])
        Q.append(q)
    N, PH, Q = np.array(N), np.array(PH), np.array(Q)

    a_opt, N_exact, ph_exact = optimum(p)
    a_bnd = boundary(p)
    N_opt, ph_opt, q_opt, _ = eq_logistic(a_opt, p)
    assert abs(N_opt - N_exact) < 1e-12 and abs(ph_opt - ph_exact) < 1e-12, \
        "closed-form optimum disagrees with the quadratic"
    # Golden section as an independent check. NB it can only ever confirm the
    # closed form to ~sqrt(eps) in a: the maximum is quadratic and flat, so
    # N*(a_opt +- 1e-4) differs from N*_max by ~1e-9 and the bracket then
    # wanders on rounding noise. Chasing this numerically is what produced the
    # spurious "a = 0.195, N* = 4.9992" in an earlier pass.
    gr = (math.sqrt(5) - 1) / 2
    lo, hi = 0.02, 0.5
    for _ in range(60):
        c, d = hi - gr * (hi - lo), lo + gr * (hi - lo)
        if eq_logistic(c, p)[0] > eq_logistic(d, p)[0]:
            hi = d
        else:
            lo = c
    a_gold = 0.5 * (lo + hi)
    print("  golden section: a=%.6f (N*=%.9f) vs exact a=%.6f (N*=%.9f)"
          % (a_gold, eq_logistic(a_gold, p)[0], a_opt, N_exact))
    assert abs(a_gold - a_opt) < 1e-4, "golden section disagrees with closed form"
    N_ap = p["lam"] * (p["f"] * p["K"] - p["mu"]) / (p["f"] ** 2 * p["K"])
    ph_ap = p["mu"] / p["f"] / p["K"]
    N_0, ph_0, _, _ = eq_logistic(1e-6, p)
    print("  optima: a*=%.4f N*=%.4f phi*/K=%.4f q*=%.4f | boundary a=%.4f"
          % (a_opt, N_opt, ph_opt / p["K"], q_opt, a_bnd))
    print("          a->0: N*=%.4f phi*/K=%.4f | all-producer: N*=%.4f phi*/K=%.4f"
          % (N_0, ph_0, N_ap, ph_ap))

    fig, ax = plt.subplots(1, 2, figsize=(FULL, 2.5))

    a0 = ax[0]
    a0.plot(A, N, color=C_POP)
    a0.set_xlabel("$a$   (finder's share)")
    a0.set_ylabel(r"$N^*$", color=C_POP)
    a0.tick_params(axis="y", colors=C_POP)
    a0.set_ylim(2.8, 5.4)
    a0.axhline(N_ap, color=C_AP, ls=":", lw=0.8)
    a0.text(0.75, N_ap + 0.07, "all-producer $N^*$", color=C_AP, fontsize=6.5)
    a0.plot(a_opt, N_opt, "o", color=C_POP, ms=4)
    # both optima are named in panel (b); panel (a) only marks them, because
    # two multi-line annotations in the top-left corner collide
    a0.annotate("max population, $a=%.1f$" % a_opt, xy=(a_opt, N_opt),
                xytext=(0.30, 5.22), fontsize=6.8, color=C_POP,
                arrowprops=dict(arrowstyle="->", lw=0.6, color=C_POP))
    a0.axvline(a_bnd, color=GREY, ls="--", lw=0.7)
    a0.text(a_bnd + 0.02, 4.72, "$q^*=0$:\nscroungers\nvanish", fontsize=6.3,
            color="#555555")
    a1 = a0.twinx()
    a1.plot(A, PH, color=C_RES)
    a1.set_ylabel(r"$\varphi^*/K$", color=C_RES)
    a1.tick_params(axis="y", colors=C_RES)
    a1.set_ylim(0.0, 0.90)
    a1.spines["top"].set_visible(False)
    a1.plot(1e-4, PH[0], "o", color=C_RES, ms=4)
    a0.set_title(r"(a) $N^*$ has an interior optimum; $\varphi^*/K$ does not",
                 loc="left")

    a2 = ax[1]
    m = A <= a_bnd
    a2.plot(PH[m], N[m], color="k", lw=1.2)
    sc = a2.scatter(PH[m][::14], N[m][::14], c=A[m][::14], cmap="viridis",
                    s=9, zorder=3, linewidths=0)
    cb = fig.colorbar(sc, ax=a2, pad=0.02, aspect=26)
    cb.set_label("$a$", fontsize=7.5)
    cb.ax.tick_params(labelsize=6.5)
    a2.plot(ph_ap, N_ap, "s", color=C_AP, ms=5, zorder=4)
    a2.annotate("all-producer\n(dominated)", xy=(ph_ap, N_ap), xytext=(0.28, 3.15),
                fontsize=6.8, color=C_AP,
                arrowprops=dict(arrowstyle="->", lw=0.6, color=C_AP))
    a2.plot([ph_opt, ph_0], [N_opt, N_0], ls="none")
    a2.plot(ph_opt, N_opt, "o", color=C_POP, ms=4.5, zorder=4)
    a2.plot(ph_0, N_0, "o", color=C_RES, ms=4.5, zorder=4)
    a2.annotate("max population", xy=(ph_opt, N_opt), xytext=(0.40, 5.2),
                fontsize=6.8, color=C_POP,
                arrowprops=dict(arrowstyle="->", lw=0.6, color=C_POP))
    a2.annotate("max conservation", xy=(ph_0, N_0), xytext=(0.50, 3.55),
                fontsize=6.8, color=C_RES,
                arrowprops=dict(arrowstyle="->", lw=0.6, color=C_RES))
    a2.axvline(0.5, color=GREY, ls=":", lw=0.7)
    a2.text(0.505, 2.90, r"MSY: $\varphi^*=K/2$", fontsize=6.3, color="#555555")
    a2.set_xlabel(r"$\varphi^*/K$   (fraction of pristine stock left standing)")
    a2.set_ylabel("$N^*$")
    a2.set_xlim(0.13, 0.82)
    a2.set_ylim(2.8, 5.5)
    a2.set_title("(b) the trade-off curve: no $a$ reaches both corners", loc="left")

    fig.tight_layout(pad=0.3, w_pad=2.0)
    save(fig, "optima")
    return a_opt


# ===========================================================================
# FIGURE 11 -- Model C': spiral becomes node
# ===========================================================================

def fig_logistic():
    p = BASE
    fig, ax = plt.subplots(figsize=(COL, 1.95))
    for scr, c, lab in ((False, C_AP, "all-producer"), (True, C_BLOB, "scrounging")):
        pp = dict(p, scrounge=scr)
        n, ph, _, _ = eq_logistic(p["a"], pp) if scr else (
            p["lam"] * (p["f"] * p["K"] - p["mu"]) / (p["f"] ** 2 * p["K"]),
            p["mu"] / p["f"], 0.0, "all-producer")
        ev = np.linalg.eigvals(jac_logistic(n, ph, p["a"], p, scrounge=scr))
        print("  C' %-13s N*=%.4f phi*=%.4f eig=%s"
              % (lab, n, ph, ", ".join("%.4f%+.4fi" % (v.real, v.imag) for v in ev)))
        for N0, ph0 in ((1.2, 0.9), (6.5, 0.15)):
            _, ys = rk4(rhs_blob_log, (N0, ph0), pp, T=120, dt=1e-3, every=25)
            ax.plot([y[0] for y in ys], [y[1] for y in ys], color=c, lw=0.7,
                    label=lab if (N0, ph0) == (1.2, 0.9) else None)
        ax.plot(n, ph, "*", color=c, ms=7, zorder=4)
    ax.set_xlabel("$N$")
    ax.set_ylabel(r"$\varphi$")
    ax.set_xlim(0, 7.5)
    ax.set_ylim(0, 1.0)
    ax.legend(loc="upper right", handlelength=1.3)
    ax.text(0.28, 0.40, "spiral", color=C_AP, fontsize=6.8, transform=ax.transAxes)
    ax.text(0.60, 0.62, "node", color=C_BLOB, fontsize=6.8, transform=ax.transAxes)
    fig.tight_layout(pad=0.3)
    save(fig, "logistic")


# ===========================================================================
# FIGURE 12 -- Model D: channels decouple, even numerically
# ===========================================================================

def rhs_channel_log(y, p):
    """one channel of Model D, logistic resource -- literally Model C'"""
    n, ph = y
    Pn = p["a"] * n + 1.0
    return (p["f"] * ph * Pn - p["mu"] * n,
            p["lam"] * ph * (1.0 - ph / p["K"]) - p["f"] * Pn * ph)


def fig_decouple():
    p1 = dict(BASE)
    p2_same = dict(BASE)
    p2_diff = dict(f=1.8, a=0.15, lam=7.0, mu=0.2, K=2.5)

    def rhs2(y, ps):
        pa, pb = ps
        n1, ph1, n2, ph2 = y
        d1 = rhs_channel_log((n1, ph1), pa)
        d2 = rhs_channel_log((n2, ph2), pb)
        return (*d1, *d2)

    y0 = (2.0, 0.6, 1.0, 0.5)
    ts, ys_same = rk4(rhs2, y0, (p1, p2_same), T=150, dt=1e-3, every=200)
    _, ys_diff = rk4(rhs2, y0, (p1, p2_diff), T=150, dt=1e-3, every=200)
    n1_same = [y[0] for y in ys_same]
    n1_diff = [y[0] for y in ys_diff]
    n2_same = [y[2] for y in ys_same]
    n2_diff = [y[2] for y in ys_diff]
    maxdiff = max(abs(a - b) for a, b in zip(n1_same, n1_diff))
    print(f"  Model D decoupling: max|n1(same channel-2) - n1(different "
          f"channel-2)| = {maxdiff:.3e} over t in [0,150]")

    fig, ax = plt.subplots(1, 2, figsize=(FULL, 2.1))
    ax[0].plot(ts, n1_same, color=C_PROD, lw=1.4, label="channel 1")
    ax[0].plot(ts, n1_diff, color=C_PROD, lw=0.8, ls="--",
               label="channel 1 (channel-2 params changed)")
    ax[0].set_xlabel("$t$")
    ax[0].set_ylabel("$n_1$")
    ax[0].legend(loc="lower right", handlelength=1.6)
    ax[0].set_title("(a) channel 1 is blind to channel 2", loc="left")

    ax[1].plot(ts, n2_same, color=C_SCR, lw=1.2, label=r"channel 2 (= channel 1's params)")
    ax[1].plot(ts, n2_diff, color=C_SCR, lw=1.2, ls="--", label="channel 2 (different params)")
    ax[1].set_xlabel("$t$")
    ax[1].set_ylabel("$n_2$")
    ax[1].legend(loc="right", handlelength=1.6)
    ax[1].set_title("(b) channel 2 does whatever its own parameters say", loc="left")
    fig.tight_layout(pad=0.3, w_pad=1.8)
    save(fig, "decouple")


# ===========================================================================
# FIGURE 13 -- Model D': gains from trade across rho
# ===========================================================================

def ces_u(c, beta, rv):
    if abs(rv) < 1e-9:
        return math.prod(ci ** bi for ci, bi in zip(c, beta))
    return sum(bi * ci ** rv for ci, bi in zip(c, beta)) ** (1.0 / rv)


def autarky_alloc(fvec, beta, rv):
    if abs(rv) < 1e-9:
        w = list(beta)
    else:
        w = [(bi * fi ** rv) ** (1.0 / (1.0 - rv)) for bi, fi in zip(beta, fvec)]
    tot = sum(w)
    return [(wi / tot) * fi for wi, fi in zip(w, fvec)]


def fig_ces_gains():
    fA, fB, beta = (2.0, 0.5), (0.5, 2.0), (0.5, 0.5)
    rhos = np.linspace(-4.0, 0.95, 200)
    gA, gB = [], []
    for rv in rhos:
        cA, cB = autarky_alloc(fA, beta, rv), autarky_alloc(fB, beta, rv)
        uA, uB = ces_u(cA, beta, rv), ces_u(cB, beta, rv)
        u_shared = ces_u((fA[0], fB[1]), beta, rv)
        gA.append(u_shared / uA)
        gB.append(u_shared / uB)
    print(f"  CES gains from trade: at rho=-1, gain={np.interp(-1, rhos, gA):.3f}; "
          f"at rho=0.9, gain={np.interp(0.9, rhos, gA):.3f}")

    fig, ax = plt.subplots(figsize=(COL, 1.95))
    ax.plot(rhos, gA, color=C_PROD, label="type A / type B (symmetric)")
    ax.axvline(0.0, color=GREY, ls=":", lw=0.7)
    ax.text(-0.18, 1.3, "Cobb-Douglas", fontsize=6.5, color="#555555", rotation=90,
            va="bottom", ha="right")
    ax.axhline(1.0, color="k", ls="--", lw=0.6)
    ax.set_xlabel(r"$\rho$   (substitutes $\to$ 0 $\to$ complements)")
    ax.set_ylabel(r"$u_\mathrm{shared}/u_\mathrm{autarky}$")
    ax.set_xlim(-4, 1)
    ax.set_ylim(1, 5)
    ax.legend(loc="lower left", handlelength=1.4)
    fig.tight_layout(pad=0.3)
    save(fig, "ces_gains")


# ===========================================================================
# FIGURE 14 -- the attention bound
# ===========================================================================

def sharing_gain(M, r, rv):
    beta = [1.0 / M] * M
    fvec = [1.0] * M
    fvec[0] = r
    c_aut = autarky_alloc(fvec, beta, rv)
    u_aut = ces_u(c_aut, beta, rv)
    u_shared = ces_u([r / M] * M, beta, rv)
    return u_shared / u_aut


def fig_attention():
    a_val, N_val, r_val = 0.4, 20.0, 4.0
    n_min = 1.0 / (1.0 - a_val)
    M_max = math.floor(N_val * (1.0 - a_val))
    Ms = np.arange(1, 16)
    g_cd = [sharing_gain(int(M), r_val, 1e-6) for M in Ms]
    g_neg = [sharing_gain(int(M), r_val, -1.0) for M in Ms]
    print(f"  attention bound: N={N_val}, a={a_val} -> M_max={M_max}; "
          f"gain(M_max, Cobb-Douglas)={g_cd[M_max - 1]:.3f}")

    fig, ax = plt.subplots(figsize=(COL, 1.95))
    ax.plot(Ms, g_neg, "o-", color=C_PROD, ms=3, label=r"$\rho=-1$ (complements)")
    ax.plot(Ms, g_cd, "o-", color=C_SCR, ms=3, label="Cobb--Douglas")
    ax.axvline(M_max, color=GREY, ls="--", lw=0.8)
    ax.text(M_max + 0.2, 1.15, r"$M_\mathrm{max}=\lfloor N(1-a)\rfloor$",
            fontsize=6.8, color="#555555", rotation=90, va="bottom")
    ax.set_xlabel("$M$   (number of goods)")
    ax.set_ylabel(r"$u_\mathrm{shared}/u_\mathrm{autarky}$")
    ax.set_xlim(1, 15)
    ax.legend(loc="upper left", handlelength=1.4)
    fig.tight_layout(pad=0.3)
    save(fig, "attention")


# ===========================================================================
# FIGURE 15 -- Model E: the sorting threshold
# ===========================================================================

def fdag_uniform(Nv, av):
    return (math.sqrt(Nv ** 2 * (1 - av ** 2) + 1) - 1) / (Nv * (1 + av))


def fig_sorting():
    a_val = 0.4
    Ns = np.linspace(1.0, 60, 400)
    fdag = np.array([fdag_uniform(n, a_val) for n in Ns])
    asym = math.sqrt((1 - a_val) / (1 + a_val))
    print(f"  Model E sorting: f_dag(N=60)={fdag[-1]:.4f}, asymptote={asym:.4f}; "
          f"homogeneous 1-a={1 - a_val:.4f}")

    fig, ax = plt.subplots(figsize=(COL, 1.95))
    ax.plot(Ns, fdag, color=C_SCR, label=r"$f^\dagger(N)=q^*(N)$ (heterogeneous)")
    ax.axhline(asym, color=C_SCR, ls=":", lw=0.8)
    ax.axhline(1 - a_val, color=C_AP, ls="--", lw=0.8,
               label=r"$1-a$ (homogeneous, $N\to\infty$)")
    ax.text(3, asym + 0.012, r"$\sqrt{(1-a)/(1+a)}$", fontsize=6.8, color=C_SCR)
    ax.set_xlabel("$N$")
    ax.set_ylabel(r"$f^\dagger,\ q^*$")
    ax.set_ylim(0.3, 0.72)
    ax.legend(loc="lower right", handlelength=1.4)
    fig.tight_layout(pad=0.3)
    save(fig, "sorting")


# ===========================================================================
# FIGURE 16 -- Model E: the inequality sweep
# ===========================================================================

def het_pareto_root(Nv, av, alv, fbarv):
    f0v = fbarv * (alv - 1) / alv

    def resid(d):
        surv = (f0v / d) ** alv
        Gv = 1.0 - surv
        m1v = d * alv / (alv - 1) * surv
        return d * (av * (1 + Nv * Gv) + (1 - av)) - (1 - av) * Nv * m1v

    lo, hi = f0v * (1 + 1e-9), f0v * 500
    if resid(lo) * resid(hi) > 0:
        return None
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


def equilibrium_exp_het(av, alv, fbarv, lamv):
    def resid(Nv):
        r = het_pareto_root(Nv, av, alv, fbarv)
        Phi = Nv * fbarv if r is None else r[2]
        return Phi - lamv

    lo, hi = 0.5, 80.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if resid(lo) * resid(mid) <= 0:
            hi = mid
        else:
            lo = mid
    Nv = 0.5 * (lo + hi)
    r = het_pareto_root(Nv, av, alv, fbarv)
    return Nv, (r[1] if r else 0.0)


def fig_inequality():
    a_val, fbar_val, lam_val = 0.4, 0.5, 4.0
    alphas = np.array([1.3, 1.5, 2, 3, 5, 8, 15, 30, 60, 150])
    Ns, Qs = [], []
    for al in alphas:
        n, q = equilibrium_exp_het(a_val, float(al), fbar_val, lam_val)
        Ns.append(n)
        Qs.append(q)
    Ns, Qs = np.array(Ns), np.array(Qs)
    print(f"  inequality sweep: alpha=1.3 -> N*={Ns[0]:.3f}, q*={Qs[0]:.3f}; "
          f"alpha=150 -> N*={Ns[-1]:.3f}, q*={Qs[-1]:.3f} (homogeneous N*=17.5)")

    fig, ax = plt.subplots(figsize=(COL, 1.95))
    ax.semilogx(alphas, Ns, "o-", color=C_POP, ms=3.5)
    ax.axhline(17.5, color=C_POP, ls=":", lw=0.7)
    ax.set_xlabel(r"$\alpha$   (Pareto shape; smaller = heavier tail, mean fixed)")
    ax.set_ylabel("$N^*$", color=C_POP)
    ax.tick_params(axis="y", colors=C_POP)
    ax1 = ax.twinx()
    ax1.semilogx(alphas, Qs, "s-", color=C_SCR, ms=3.2)
    ax1.axhline(0.543, color=C_SCR, ls=":", lw=0.7)
    ax1.set_ylabel("$q^*$", color=C_SCR)
    ax1.tick_params(axis="y", colors=C_SCR)
    ax1.spines["top"].set_visible(False)
    fig.tight_layout(pad=0.3)
    save(fig, "inequality")


# ===========================================================================
# FIGURE 17 -- Model E, logistic resource: MSY coincidence does not survive
# ===========================================================================

def Phi_P_uniform(Nv, av):
    if Nv <= 0:
        return 0.0
    d = max(0.0, min(1.0, fdag_uniform(Nv, av)))
    return Nv * (1 - d ** 2) / 2.0


def equilibrium_logistic_het(av, lamv, muv, Kv):
    def resid(Nv):
        Phi = Phi_P_uniform(Nv, av)
        if Phi <= 1e-12:
            return -1.0
        return Kv * (1.0 - Phi / lamv) - muv * Nv / Phi

    lo, hi = 1e-6, 200.0
    if resid(lo) * resid(hi) > 0:
        return None
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if resid(lo) * resid(mid) <= 0:
            hi = mid
        else:
            lo = mid
    Nv = 0.5 * (lo + hi)
    Phi = Phi_P_uniform(Nv, av)
    return Nv, Kv * (1.0 - Phi / lamv)


def fig_msy_het():
    """Both curves peak at the SAME (N*, varphi*) = (K*lam/4mu, K/2) -- an
    exact algebraic identity (sort.py Sec.5a) independent of how the harvest
    flux Phi_P(N,a) is generated. Locate each curve's a* by solving
    Phi_P(N_target, a) = lambda/2 directly (one equation, one unknown)
    rather than searching for the argmax of N(a), which is so flat near the
    optimum that a naive search is the wrong tool (report Sec.7.6; the same
    pitfall produced a wrong "71.9%" result on the first pass at this, see
    sort.py Sec.5).
    """
    lamv, muv, Kv, fbar_val = 4.0, 0.2, 1.0, 0.5
    Ntarget, xtarget = Kv * lamv / (4 * muv), lamv / 2.0

    def solve_a_star(Phi_fn):
        lo, hi = 1e-7, 1.0 - 1e-9
        g = lambda av: Phi_fn(Ntarget, av) - xtarget
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if g(lo) * g(mid) <= 0:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)

    Phi_hom = lambda Nv, av: fbar_val * (av * Nv + 1.0)   # Model C''s P(N), times f
    a_star_hom = solve_a_star(Phi_hom)
    a_star_het = solve_a_star(Phi_P_uniform)
    print(f"  MSY-under-heterogeneity: both curves peak at exactly "
          f"N*={Ntarget}, phi*/K=0.5 (sort.py Sec.5a theorem); homogeneous "
          f"a*={a_star_hom:.4f}, heterogeneous a*={a_star_het:.4f}")

    A = np.linspace(0.01, 0.72, 300)
    N_h, PH_h, N_a, PH_a = [], [], [], []
    for av in A:
        n, ph, q, _ = eq_logistic(av, dict(f=fbar_val, a=av, lam=lamv, mu=muv, K=Kv))
        N_h.append(n)
        PH_h.append(ph / Kv)
        r = equilibrium_logistic_het(av, lamv, muv, Kv)
        N_a.append(r[0] if r else np.nan)
        PH_a.append((r[1] / Kv) if r else np.nan)
    N_h, PH_h = np.array(N_h), np.array(PH_h)
    N_a, PH_a = np.array(N_a), np.array(PH_a)

    fig, ax = plt.subplots(1, 2, figsize=(FULL, 2.3))
    ax[0].plot(A, N_h, color=C_AP, label="homogeneous ($f=\\bar f$)")
    ax[0].plot(A, N_a, color=C_BLOB, label="heterogeneous (uniform $G$)")
    ax[0].plot(a_star_hom, Ntarget, "o", color=C_AP, ms=4.5, zorder=4)
    ax[0].plot(a_star_het, Ntarget, "o", color=C_BLOB, ms=4.5, zorder=4)
    ax[0].axhline(Ntarget, color=GREY, ls=":", lw=0.7)
    ax[0].set_xlabel("$a$")
    ax[0].set_ylabel("$N^*$")
    ax[0].legend(loc="lower right", handlelength=1.3)
    ax[0].set_title(r"(a) same peak $N^*=K\lambda/4\mu$, different $a^*$", loc="left")

    ax[1].plot(A, PH_h, color=C_AP)
    ax[1].plot(A, PH_a, color=C_BLOB)
    ax[1].axhline(0.5, color=GREY, ls=":", lw=0.7)
    ax[1].text(0.05, 0.51, "MSY: $\\varphi^*/K=1/2$", fontsize=6.5, color="#555555")
    ax[1].plot(a_star_hom, 0.5, "o", color=C_AP, ms=4.5, zorder=4)
    ax[1].plot(a_star_het, 0.5, "o", color=C_BLOB, ms=4.5, zorder=4)
    ax[1].set_xlabel("$a$")
    ax[1].set_ylabel(r"$\varphi^*/K$")
    ax[1].set_title("(b) both optima sit exactly at MSY", loc="left")
    fig.tight_layout(pad=0.3, w_pad=2.0)
    save(fig, "msy_het")


if __name__ == "__main__":
    print("figures ->", OUT)
    fig_modelA()
    fig_modelA_sweep()
    fig_modelB()
    fig_invasion()
    fig_mortality()
    fig_PofN()
    fig_buffer()
    fig_portrait()
    fig_kappa()
    fig_optima()
    fig_logistic()
    fig_decouple()
    fig_ces_gains()
    fig_attention()
    fig_sorting()
    fig_inequality()
    fig_msy_het()
    print("done")
