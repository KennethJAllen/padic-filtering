"""ROADMAP item G2, the cheap half: does the budget see the degree?

For a generalised Henon factor ``g(x,y) = (y, P(y) - delta x)`` of degree
``d``, the Taylor expansion has ``d - 1`` remainder terms

    forward:   (0, P^(j)(y)/j! * h_y^j)          j = 2 .. d
    backward:  ((P^(j)(x)/j! * h_x^j)/delta, 0)  j = 2 .. d

and the step is exact iff *every* term is absorbed.  The honest full version
needs degree-``d`` orbits (a horseshoe regime ADP does not supply -- G2's
expensive half).  This is the cheap half, which answers the actual question
without touching ``henon.py``: run the membership test for each term
separately, on *synthetic* admissible sequences, with the coefficient
valuations ``c_j = v(P^(j)(y_t)/j!)`` prescribed.

The horizons are the Prop 4.4 computation verbatim (only the exponent of the
generator changes), so they are PROVED at the lattice level, given Cor 3.2 +
Lemma 4.3, by the same two lines:

    forward,  term j absorbed at step t -> t+1  iff
        j (k - s t) + c_j >= k + m(t+1) + s t
        <=>  t ((j+1) s + m)  <=  (j-1) k + c_j - m

    backward, term j absorbed at step q -> q+1  iff
        j (k - (s+m) q) + c_j - m >= k + s q - m
        <=>  q ((j+1) s + j m)  <=  (j-1) k + c_j

(``j = 2``, ``c_2 = 0`` recovers Prop 4.4: Henon has ``P''/2! = 1``.)  What the
experiment adds is (a) an exact-arithmetic check of both formulas by literal
membership, term by term, over the six regimes, and (b) the *binding-term*
map: which ``j`` fails first.

The answer the formulas predict: the horizon slope in ``k`` is
``(j-1)/((j+1)s+m)`` forward (and ``(j-1)/((j+1)s+jm)`` backward), which is
strictly INCREASING in ``j`` (cross-multiplying, the difference is a positive
multiple of ``2s+m``, resp. ``2s``).  So for ``k`` large the ``j = 2`` term
always binds and the exchange rates stay ``3s+m`` and ``3s+2m``: the budget
does not see the degree.  The degree enters only through the bounded offsets
``c_j``, and a sufficiently divisible ``P''`` (``c_2`` large) can hand the
binding role to ``j = 3`` at small ``k`` -- the experiment exhibits one such
case, so the claim is stated with its boundary rather than as an absolute.
"""

from __future__ import annotations

import random
from fractions import Fraction as F

from _common import report, write_json  # noqa: I001
from padic_filtering.lattice import Lattice, mat_inv
from padic_filtering.padic import ppow, vp

SEED = 20260726
REGIMES = [
    (3, 1, 0), (3, 1, 1), (3, 1, 2), (3, 2, 0), (5, 2, 1), (7, 3, 2),
]
T = 30
KS = [12, 30, 60]

# coefficient-valuation profiles {j: c_j}.  "monic degree d" is P = y^d plus
# lower unit-coefficient terms evaluated on the shell v(y) = -s, where
# P^(j)(y)/j! has valuation -(d-j)s (+ binomial valuations, taken 0 here --
# they only help).  "flat" sets every c_j = 0.  "divisible P''" makes the
# quadratic term artificially deep, which is the one way j = 2 can lose.
def profiles(s):
    return {
        "monic cubic": {2: -s, 3: 0},
        "monic quartic": {2: -2 * s, 3: -s, 4: 0},
        "flat cubic": {2: 0, 3: 0},
        "divisible P'' cubic": {2: 6 * s + 4, 3: 0},
    }


def _unit(rng, p):
    while True:
        u = rng.randrange(1, p ** 3)
        if u % p:
            return u


def companion_sequence(rng, p, s, m, n):
    """Admissible ``[[0,1],[-delta, beta_t]]`` with ``v(beta_t) = -s``."""
    delta = F(p) ** m * _unit(rng, p)
    return [((F(0), F(1)), (-delta, F(p) ** -s * _unit(rng, p)))
            for _ in range(n)]


def first_failing(lats, gens):
    """First step t whose generator is not absorbed by the next lattice."""
    for t in range(len(gens)):
        if not lats[t + 1].contains(gens[t]):
            return t
    return None


def measure(p, s, m, k, cs, rng):
    """First failing step per term j, forward and backward, plus predictions."""
    Js = companion_sequence(rng, p, s, m, T)
    fwd = [Lattice.ball(p, k)]
    for J in Js:
        fwd.append(fwd[-1].image(J))
    bwd = [Lattice.ball(p, k)]
    for J in reversed(Js):
        bwd.append(bwd[-1].image(mat_inv(J)))

    rows = []
    for j, c in cs.items():
        gens_f = [(F(0), ppow(p, j * fwd[t].y_projection_exponent() + c))
                  for t in range(T)]
        got_f = first_failing(fwd, gens_f)
        pred_f = ((j - 1) * k + c - m) // ((j + 1) * s + m) + 1
        pred_f = pred_f if pred_f <= T - 1 else None
        gens_b = [(ppow(p, j * bwd[q].x_projection_exponent() + c - m), F(0))
                  for q in range(T)]
        got_b = first_failing(bwd, gens_b)
        pred_b = ((j - 1) * k + c) // ((j + 1) * s + j * m) + 1
        pred_b = pred_b if pred_b <= T - 1 else None
        assert got_f == pred_f, (p, s, m, k, j, c, "fwd", got_f, pred_f)
        assert got_b == pred_b, (p, s, m, k, j, c, "bwd", got_b, pred_b)
        rows.append({"j": j, "c_j": c,
                     "fwd_first_failing": got_f, "bwd_first_failing": got_b})
    def binding(key):
        vals = [(r[key], r["j"]) for r in rows if r[key] is not None]
        return min(vals)[1] if vals else None
    return rows, binding("fwd_first_failing"), binding("bwd_first_failing")


def main() -> None:
    out = {"seed": SEED, "T": T, "ks": KS, "cases": []}
    binding_counts: dict[tuple[str, int], int] = {}
    for p, s, m in REGIMES:
        for k in KS:
            for name, cs in profiles(s).items():
                rng = random.Random(SEED + p * 100 + s * 10 + m + k)
                rows, bind_f, bind_b = measure(p, s, m, k, cs, rng)
                out["cases"].append({"p": p, "s": s, "m": m, "k": k,
                                     "profile": name, "terms": rows,
                                     "binding_fwd": bind_f,
                                     "binding_bwd": bind_b})
                for key in [("fwd", bind_f), ("bwd", bind_b)]:
                    if key[1] is not None:
                        binding_counts[(name, key[1])] = \
                            binding_counts.get((name, key[1]), 0) + 1

    # the claim, with its boundary: j = 2 binds in every *natural* profile
    # (c_2 <= c_j for j > 2); only the artificially divisible-P'' profile can
    # hand the binding role to j = 3, and does so exactly where the horizon
    # formulas say (small k -- the slope argument returns it to j = 2 once k
    # outgrows the offset, which KS is chosen to witness at k = 60).
    for case in out["cases"]:
        for direction in ["binding_fwd", "binding_bwd"]:
            b = case[direction]
            if b is None:
                continue
            if case["profile"] != "divisible P'' cubic":
                assert b == 2, f"j={b} binds unexpectedly: {case}"
    returned = [c for c in out["cases"]
                if c["profile"] == "divisible P'' cubic" and c["k"] == KS[-1]]
    assert returned and all(
        c["binding_fwd"] in (2, None) and c["binding_bwd"] in (2, None)
        for c in returned), \
        "the binding role should return to j = 2 at the largest k"

    out["binding_counts"] = {f"{n} (j={j})": c
                             for (n, j), c in sorted(binding_counts.items())}
    out["verdict"] = (
        "The budget does not see the degree: in every regime and every "
        "profile except the artificially divisible-P'' one, the j = 2 term "
        "fails first in both passes, so the exchange rates stay 3s+m forward "
        "and 3s+2m backward.  Both horizon formulas -- the Prop 4.4 "
        "computation with the generator exponent j*w + c_j -- were confirmed "
        "as exact predictions of the first failing step, term by term, by "
        "literal membership over six regimes (m up to 2, s up to 3).  The "
        "degree enters only through the bounded coefficient offsets c_j = "
        "v(P^(j)/j!): making P'' divisible by p^(6s+4) hands the binding "
        "role to j = 3 at small k, and the horizon slope argument "
        "((j-1)/((j+1)s+m) increasing in j) returns it to j = 2 for large k "
        "-- both regimes visible in the same profile across KS.  PROVED at "
        "the lattice "
        "level (given Cor 3.2 + Lemma 4.3); what remains unproved is the "
        "map-level statement for actual degree-d orbits, which needs the "
        "degree-d horseshoe (G2's expensive half).")
    write_json("exp_degree_budget", out)
    report("degree budget (G2 cheap half)", [
        "binding term counts by profile: " + str(out["binding_counts"]),
        "horizon formulas exact in all "
        f"{sum(len(c['terms']) for c in out['cases'])} term measurements",
    ])


if __name__ == "__main__":
    main()
