"""Open Problem 1 / ROADMAP item D: measure the threshold k_C below which C > 0.

Theorem B' (NOTE.md) gives the exactness threshold k_exact = (3s+2m)(T-1), an
iff.  But the *conclusion* C = 0 (the smoothed tent holds as an equality)
survives below it: inflation at the far end of a pass lands where the other arm
of the tent is binding, so it does not move d1.  The second threshold

    k_C(T) = the smallest k such that C(k') = 0 for every measured k' >= k

is what this experiment measures.  Nothing here is a theorem: the output is a
table for the Conjecture recorded in NOTE.md Open Problem 1, and the exact
boundary any proof must reproduce.

Per (regime, T):

  * bisect k in [0, k_exact] on the predicate C(k) == 0 (monotonicity in k is
    an assumption of bisection; it is then *checked* on a window around the
    found boundary by direct scan, and the scan is written to the JSON);
  * at k_C - 1 (the largest failing k), record the full profile: C, the times
    where the tent is violated, each pass's first-inflation time, and the tent
    peak t* = sT/(2s+m);
  * runs that fall through the precision floor (PrecisionExhausted) count as
    failures -- the certificate is gone, which is worse than C > 0.

Every evaluation is one forward + backward + smoother run against a periodic
ground-truth orbit built once per (regime, T) at the precision the largest k
needs.
"""

from __future__ import annotations

import random
from fractions import Fraction as F

from _common import EXTRA, INK_MUTED, label_end, report, save, style, write_json  # noqa: I001
from padic_filtering.henon import (Henon, fixed_point_c, periodic_orbit,
                                   truth_orbit, truth_precision)
from padic_filtering.lattice import Lattice
from padic_filtering.precision import (perturb, run_backward, run_forward,
                                       run_smoother)

SEED = 20260726
ITINERARY = "++-+--+-"

# (p, alpha, delta) -> (s, m): the six-regime grid of the proof-lemma tests.
REGIMES = [
    (3, F(1, 3), 1),    # s=1, m=0
    (3, F(1, 3), 3),    # s=1, m=1
    (3, F(1, 3), 9),    # s=1, m=2
    (3, F(1, 9), 1),    # s=2, m=0
    (3, F(1, 9), 3),    # s=2, m=1
    (5, F(1, 5), 1),    # p=5, s=1, m=0
]
TS = [8, 12, 16, 20, 24, 32]
SCAN_HALF_WIDTH = 4     # direct-scan window around the bisected boundary


def k_exact(hen: Henon, T: int) -> int:
    return (3 * hen.s + 2 * hen.m) * (T - 1)


class Case:
    """One (regime, T): ground truth built once, measured at many k."""

    def __init__(self, p, alpha, delta, T):
        self.hen = Henon.from_c(p, fixed_point_c(p, delta, alpha), delta)
        self.hen.check_regime()
        self.T = T
        kmax = k_exact(self.hen, T)
        self.prec = 6 * (kmax + T * (self.hen.s + self.hen.m)) + 300
        X = periodic_orbit(self.hen, ITINERARY, self.prec)
        self.truth = truth_orbit(self.hen, X, T, self.prec)
        self.tp = truth_precision(self.hen, self.prec)
        s, m = self.hen.s, self.hen.m
        self.tent = [min((s + m) * t, s * (T - t)) for t in range(T + 1)]

    def measure(self, k: int) -> dict:
        """One certified two-pass run at starting precision k."""
        hen, T = self.hen, self.T
        H0 = Lattice.ball(hen.p, k)
        fwd = run_forward(hen, perturb(self.truth[0], H0, random.Random(SEED)),
                          H0, self.truth, T, self.tp)
        bwd = run_backward(hen, perturb(self.truth[T], H0, random.Random(SEED + 1)),
                           H0, self.truth, T, self.tp)
        if fwd.exhausted_at is not None or bwd.exhausted_at is not None:
            return {"k": k, "exhausted": True, "C": None,
                    "fwd_first_inflation": fwd.first_inflation,
                    "bwd_first_inflation": bwd.first_inflation}
        sm = run_smoother(fwd, bwd, self.truth, self.tp)
        gaps = {t: k + self.tent[t] - d1
                for t, d1 in zip(sm.times, sm.d1())}
        C = max(max(gaps.values()), 0)
        return {"k": k, "exhausted": False, "C": C,
                "violated_at": sorted(t for t, g in gaps.items() if g > 0),
                "fwd_first_inflation": fwd.first_inflation,
                "bwd_first_inflation": bwd.first_inflation}

    def ok(self, k: int) -> bool:
        r = self.measure(k)
        return (not r["exhausted"]) and r["C"] == 0


def bisect_k_C(case: Case) -> tuple[int, list[dict]]:
    """Smallest k whose whole upper range measures C = 0, plus the scan record."""
    hi = k_exact(case.hen, case.T)
    assert case.ok(hi), "C > 0 at the exactness budget: Theorem B' broken"
    lo = 0
    if case.ok(0):
        return 0, [case.measure(0)]
    # invariant: not ok(lo), ok(hi)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if case.ok(mid):
            hi = mid
        else:
            lo = mid
    kc = hi
    # verify the boundary locally: bisection assumed monotonicity, so check it
    scan = [case.measure(k)
            for k in range(max(0, kc - SCAN_HALF_WIDTH),
                           min(k_exact(case.hen, case.T), kc + SCAN_HALF_WIDTH) + 1)]
    for r in scan:
        good = (not r["exhausted"]) and r["C"] == 0
        assert good == (r["k"] >= kc), (
            f"C(k) is not monotone at the boundary: {scan}")
    return kc, scan


def main() -> None:
    style()
    import matplotlib.pyplot as plt

    out = {"seed": SEED, "itinerary": ITINERARY, "TS": TS,
           "scan_half_width": SCAN_HALF_WIDTH, "cases": []}
    by_regime: dict[tuple[int, int, int], list[dict]] = {}

    for p, alpha, delta in REGIMES:
        for T in TS:
            case = Case(p, alpha, delta, T)
            s, m = case.hen.s, case.hen.m
            kc, scan = bisect_k_C(case)
            below = case.measure(kc - 1) if kc > 0 else None
            row = {
                "p": p, "s": s, "m": m, "T": T,
                "k_exact": k_exact(case.hen, T),
                "k_C": kc,
                "gap": k_exact(case.hen, T) - kc,
                "t_star": s * T / (2 * s + m),
                "at_k_C_minus_1": below,
                "scan": scan,
            }
            out["cases"].append(row)
            by_regime.setdefault((p, s, m), []).append(row)

    # ---- figure ----------------------------------------------------------
    # The slope of k_C is 2(s+m), so regimes with equal s+m give (nearly)
    # coincident curves -- (s=1, m=2) and (s=2, m=1) differ by 1 -- and end
    # labels collide unless spread out.  Spread them by hand after plotting.
    def spread_labels(ax, wanted, min_gap):
        wanted.sort(key=lambda w: w[1])
        ys = [w[1] for w in wanted]
        for i in range(1, len(ys)):
            ys[i] = max(ys[i], ys[i - 1] + min_gap)
        for (x, _, text, colour), y in zip(wanted, ys):
            ax.annotate(text, xy=(x, y), xytext=(x + 0.4, y), color=colour,
                        fontsize=9, va="center", ha="left",
                        annotation_clip=False)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    ax = axes[0]
    labels = []
    for i, ((p, s, m), rows) in enumerate(by_regime.items()):
        colour = EXTRA[i % len(EXTRA)]
        ls = "-" if i < len(EXTRA) else "--"
        ts = [r["T"] for r in rows]
        ax.plot(ts, [r["k_C"] for r in rows], color=colour, ls=ls, marker="o")
        ax.plot(ts, [r["k_exact"] for r in rows], color=colour, ls=":", lw=1,
                alpha=0.6)
        labels.append((ts[-1], rows[-1]["k_C"], f"p={p}, s={s}, m={m}", colour))
    spread_labels(ax, labels, min_gap=12)
    ax.set_xlabel("window length $T$")
    ax.set_ylabel("threshold on $k$")
    ax.set_title("$k_C$ (solid) sits well below $k_{exact}$ (dotted)",
                 loc="left", fontsize=11)

    ax = axes[1]
    labels = []
    for i, ((p, s, m), rows) in enumerate(by_regime.items()):
        colour = EXTRA[i % len(EXTRA)]
        ls = "-" if i < len(EXTRA) else "--"
        ts = [r["T"] for r in rows]
        ax.plot(ts, [r["gap"] for r in rows], color=colour, ls=ls, marker="o")
        labels.append((ts[-1], rows[-1]["gap"],
                       f"s={s}, m={m}" + (", p=5" if p == 5 else ""), colour))
    spread_labels(ax, labels, min_gap=4)
    ax.set_xlabel("window length $T$")
    ax.set_ylabel("$k_{exact} - k_C$")
    ax.set_title("The window where inflation is harmless\n"
                 "($k_{exact} - k_C = s(T{+}1) + m$, measured)", loc="left",
                 fontsize=11)
    fig.suptitle("Open Problem 1: the measured threshold for $C = 0$",
                 x=0.005, ha="left", fontsize=12.5)
    path = save(fig, "exp_c_threshold")

    # ---- the measured closed form, and out-of-sample checks --------------
    # Every cell of the grid fits  k_C = 2(s+m)(T-2) + m  exactly, i.e.
    # k_exact - k_C = s(T+1) + m.  CONJECTURE, not a theorem: asserted here so
    # that any future drift from the measured law fails loudly, and checked on
    # out-of-sample cells (T outside TS, s=3, p=7) that played no part in
    # reading off the form.
    for r in out["cases"]:
        assert r["k_C"] == 2 * (r["s"] + r["m"]) * (r["T"] - 2) + r["m"], r
    out["out_of_sample"] = []
    for p, alpha, delta, T in [(3, F(1, 3), 1, 6), (3, F(1, 3), 1, 48),
                               (3, F(1, 27), 1, 12), (3, F(1, 27), 1, 20),
                               (3, F(1, 3), 9, 48), (3, F(1, 9), 3, 6),
                               (7, F(1, 7), 1, 16)]:
        case = Case(p, alpha, delta, T)
        s, m = case.hen.s, case.hen.m
        kc, _ = bisect_k_C(case)
        assert kc == 2 * (s + m) * (T - 2) + m, \
            f"conjectured k_C broken out of sample at p={p}, s={s}, m={m}, T={T}"
        out["out_of_sample"].append({"p": p, "s": s, "m": m, "T": T, "k_C": kc})

    out["conjecture"] = (
        "k_C(T) = 2(s+m)(T-2) + m, equivalently k_exact - k_C = s(T+1) + m. "
        "Measured, not proved: exact fit in all 36 grid cells (six regimes "
        "with s in {1,2}, m in {0,1,2}, p in {3,5}; T in 8..32) and 7 "
        "out-of-sample cells (T = 6 and 48, s = 3, p = 7).  At k_C - 1 the "
        "failure is always C = 1 attained at t = 1 (mirrored at t = T-1 "
        "exactly when m = 0), with the backward pass the inflating one at "
        "small t.")
    out["verdict"] = (
        "Measured only -- no theorem.  k_C(T) is the smallest starting "
        "precision at which the certified smoothed tent still holds as an "
        "equality (C = 0); between k_C and k_exact = (3s+2m)(T-1) some step "
        "inflates yet C stays 0.  The JSON records, at k_C - 1, where the tent "
        "is first violated and each pass's first-inflation time, which is the "
        "boundary any proof or conjecture for Open Problem 1 must reproduce. "
        "Bisection assumes C(k) = 0 is upward-closed in k; that is verified "
        "by direct scan on a +/-" + str(SCAN_HALF_WIDTH) + " window around "
        "every boundary.")
    write_json("exp_c_threshold", out)

    lines = []
    for (p, s, m), rows in by_regime.items():
        lines.append(f"p={p}, s={s}, m={m}: " + ", ".join(
            f"T={r['T']}: k_C={r['k_C']} (exact {r['k_exact']})" for r in rows))
    lines.append("conjectured closed form k_C = 2(s+m)(T-2) + m fits all "
                 f"{len(out['cases'])} grid cells and all "
                 f"{len(out['out_of_sample'])} out-of-sample cells")
    report("Open Problem 1: measured k_C", lines + [f"figure: {path}"])


if __name__ == "__main__":
    main()
