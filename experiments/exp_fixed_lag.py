"""ROADMAP item H: the fixed-lag smoother -- the online filter the Kalman
framing promises.

The offline smoother needs the whole orbit.  A lag-``L`` sliding window gives
an *online* filter with bounded memory: at current time ``n`` it holds only the
window ``[n-L, n]``, runs the forward pass from a fresh ``k``-digit ball at
``n-L`` and the backward pass from a fresh ``k``-digit ball at ``n``, and
intersects.

PREDICTIONS, stated before running (both follow from Theorem A + Theorem B',
applied to each window separately -- each window is an orbit segment, hence an
``s``-admissible sequence, and no proof step cares where the window sits):

  P1 (per window).  With the per-window budget ``k >= (3s+2m)(L-1)`` honoured,
     every window's smoothed profile is exactly the skewed tent
     ``d1 = k + min((s+m) q, s (L-q))`` in window position ``q``; in particular
     the trailing edge ``q = 0`` reports exactly ``k`` digits, at bounded
     memory and a working precision of ``(3s+2m)(L-1)`` instead of
     ``(3s+2m)(T-1)``.

  P2 (accumulated), AS FIRST PREDICTED.  A time ``t`` is covered by the
     ``L+1`` windows ending at ``n = t .. t+L``, at every position
     ``q = 0 .. L``; intersecting their cosets was predicted to give the best
     single position's tent value, ``d1_acc = k + max_q min((s+m)q, s(L-q))``
     (the peak of the length-``L`` tent).

  P2 was FALSIFIED -- upward.  Measured, in all three regimes:

        d1_acc(t) = k + s L        exactly,

     which exceeds the single-window peak ``k + s(s+m)L/(2s+m)``.  The
     best-single-position heuristic undercounts because the windows are sharp
     in *different directions*: in the common (u, w)-frame at ``t``, the
     window ending at ``t`` contributes exponent ``k + sL`` in the unstable
     direction (its backward arm) and the window starting at ``t``
     contributes ``k + (s+m)L`` in the stable one (its forward arm), so the
     pairwise intersection alone reaches ``d1 = k + sL`` -- it reconstructs
     the CENTRE of the length-``2L`` offline tent from balls at ``t-L``, ``t``
     and ``t+L``.  The lower bound ``d1_acc >= k + sL`` is therefore *proved*
     (Theorem A on the window ``[t-L, t+L]`` plus monotonicity of
     intersection); the equality -- the ``L-1`` interior windows add nothing
     -- is measured only.

Asserted below over m = 0, 1, 2 regimes; a failure is a finding, not noise.
"""

from __future__ import annotations

import random
from fractions import Fraction as F

from _common import EXTRA, INK_MUTED, report, save, style, write_json  # noqa: I001
from padic_filtering.henon import (Henon, fixed_point_c, periodic_orbit,
                                   truth_orbit, truth_precision)
from padic_filtering.lattice import Lattice, intersect_cosets
from padic_filtering.precision import (certify, perturb, run_backward,
                                       run_forward, run_smoother)

SEED = 20260726
REGIMES = [
    (3, F(1, 3), 1),    # s=1, m=0
    (3, F(1, 3), 3),    # s=1, m=1
    (3, F(1, 3), 9),    # s=1, m=2
]
L = 8           # the lag
T = 40          # total orbit length the windows slide along
ITINERARY = "++-+--+-"


def run_regime(p, alpha, delta):
    hen = Henon.from_c(p, fixed_point_c(p, delta, alpha), delta)
    hen.check_regime()
    s, m = hen.s, hen.m
    k = (3 * s + 2 * m) * (L - 1)            # the per-WINDOW budget
    prec = 6 * (k + T * (s + m)) + 300
    X = periodic_orbit(hen, ITINERARY, prec)
    truth = truth_orbit(hen, X, T, prec)
    tp = truth_precision(hen, prec)
    tent = [k + min((s + m) * q, s * (L - q)) for q in range(L + 1)]
    peak = max(min((s + m) * q, s * (L - q)) for q in range(L + 1))

    # P1: each window separately ------------------------------------------
    per_window_ok = True
    cosets = {}     # (t, n) -> smoothed coset of window ending at n, at time t
    for n in range(L, T + 1):
        t0 = n - L
        window = truth[t0:n + 1]
        H0 = Lattice.ball(p, k)
        fwd = run_forward(hen, perturb(window[0], H0, random.Random(SEED + n)),
                          H0, window, L, tp)
        bwd = run_backward(hen, perturb(window[L], H0, random.Random(SEED - n)),
                           H0, window, L, tp)
        assert fwd.first_inflation is None and bwd.first_inflation is None, \
            "per-window budget violated: P1's hypothesis is broken"
        sm = run_smoother(fwd, bwd, window, tp)
        assert sm.d1() == tent, (
            f"P1 broken: window at n={n} has d1={sm.d1()}, tent={tent}")
        for q, rec in enumerate(sm.records):
            v, H = sm.states[q]
            cosets[(t0 + q, n)] = (v, H)

    # P2: accumulate the overlapping windows ------------------------------
    acc_d1 = {}
    for t in range(L, T - L + 1):        # times covered at every position
        v, H = cosets[(t, t)]            # window ending at t (position L)
        for n in range(t + 1, t + L + 1):
            got = intersect_cosets(v, H, *cosets[(t, n)])
            assert got is not None, "certified cosets cannot be disjoint"
            v, H = got
        assert certify(v, H, truth[t], tp), "accumulated coset lost the truth"
        acc_d1[t] = H.d1
    expected = k + s * L                     # the revised (measured) law
    first_prediction = k + peak              # falsified: too pessimistic
    p2_ok = all(d == expected for d in acc_d1.values())
    return (hen, k, tent, peak, acc_d1, expected, first_prediction,
            per_window_ok, p2_ok)


def main() -> None:
    style()
    import matplotlib.pyplot as plt

    out = {"seed": SEED, "L": L, "T": T, "itinerary": ITINERARY, "regimes": []}
    fig, ax = plt.subplots(figsize=(7.2, 4.2), layout="constrained")
    for i, (p, alpha, delta) in enumerate(REGIMES):
        (hen, k, tent, peak, acc_d1, expected, first_prediction,
         p1, p2) = run_regime(p, alpha, delta)
        s, m = hen.s, hen.m
        assert p1 and p2, f"prediction broken at s={s}, m={m}"
        out["regimes"].append({
            "p": p, "s": s, "m": m, "k_window_budget": k,
            "per_window_tent": tent,
            "P1_trailing_edge_d1": tent[0], "P1_ok": p1,
            "P2_accumulated_d1": expected, "P2_ok": p2,
            "P2_first_prediction_falsified": first_prediction,
            "single_window_peak_gain": peak,
        })
        colour = EXTRA[i]
        ts = sorted(acc_d1)
        ax.plot(ts, [acc_d1[t] - k for t in ts], color=colour, marker="o",
                markevery=4, label=f"s={s}, m={m}: accumulated $d_1 - k = sL$")
        ax.axhline(peak, color=colour, ls=":", lw=1, alpha=0.7)
    ax.axhline(0, color=INK_MUTED, lw=0.8, ls="--")
    ax.annotate("trailing edge reports $k$ exactly", xy=(L, 0),
                xytext=(0, -12), textcoords="offset points", fontsize=8,
                color=INK_MUTED)
    ax.set_xlabel("orbit time $t$")
    ax.set_ylabel("digits above $k$")
    ax.set_title(f"Fixed-lag smoother, lag $L$={L}: report with delay $L$ and\n"
                 "hold $k + sL$, forever, at bounded memory\n"
                 "(dotted: the single-window peak first predicted)",
                 loc="left", fontsize=11)
    ax.legend(loc="center right", fontsize=8, labelcolor=INK_MUTED)
    path = save(fig, "exp_fixed_lag")

    out["verdict"] = (
        "P1 holds exactly in all three regimes (m = 0, 1, 2): every length-L "
        "window reproduces the skewed tent, so the trailing edge of a lag-L "
        "filter reports exactly k digits at bounded memory and per-window "
        "working precision (3s+2m)(L-1) -- this is Theorems A and B' applied "
        "per window, confirmed rather than carried by the experiment.  P2 as "
        "first predicted (the best single position's tent value, k + "
        "s(s+m)L/(2s+m)) was FALSIFIED upward: the measured law is d1_acc = "
        "k + sL exactly, because the windows ending and starting at t are "
        "sharp in different directions and together reconstruct the centre "
        "of the length-2L offline tent.  The bound d1_acc >= k + sL is "
        "proved (Theorem A on [t-L, t+L] plus intersection monotonicity); "
        "the equality -- interior windows add nothing -- is measured only.")
    write_json("exp_fixed_lag", out)
    report("fixed-lag smoother", [
        *(f"s={r['s']}, m={r['m']}: trailing d1 = {r['P1_trailing_edge_d1']}"
          f" = k = {r['k_window_budget']}; accumulated d1 = "
          f"{r['P2_accumulated_d1']} = k + sL (first prediction "
          f"{r['P2_first_prediction_falsified']} was too low)"
          for r in out["regimes"]),
        f"figure: {path}"])


if __name__ == "__main__":
    main()
