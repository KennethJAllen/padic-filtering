# Validation record — external review pass, 2026-07-27

What was checked before this repository was sent out, how, what was found,
what was changed, and what could **not** be verified. This is the document
that says how much weight the audit carries; the mathematics is in `NOTE.md`
and the motivation in `OVERVIEW.md`.

The pass was carried out by Claude (Fable 5), working adversarially against
the proofs and the quoted numbers, on branch `review-pass`. Everything below
is reproducible from the commands in `docs/DEVELOPMENT.md`.

---

## 1. Environment and reproducibility

* `uv run python -m pytest`: **215/215 tests passed** at the start of the
  pass (237/237 after the additions below).
* `uv run python experiments/run_all.py`: all ten original experiments green
  under `ulimit -v 6000000`.
* **Zero drift**: every regenerated `results/*.json` was byte-identical to
  the committed record except the `written` timestamp. The committed results
  are exactly what the code produces today.

## 2. Quoted numbers vs. the record

Every number quoted in `NOTE.md` §5 and `OVERVIEW.md` §4 was traced to the
JSON that carries it:

* 247,325 certified steps / 0 violations / 2,976 mutation-control detections
  — `exp_5_4_certification.json`, exact match.
* Headline 80 → 56 forward, smoothed floor 80 and peak 92 —
  `headline.json`, exact match (including the naive-equals-lattice claim).
* The `C`-table (`k = 40`: 0, 0, 3, 14, 24, 46; `k = 60`: 0, 0, 0, 0, 11, 32)
  — `exp_theorem.json` block C, exact match.
* Sweep ranges `p ∈ {3,5,7,11}`, `s ∈ {1,2,3}`, `m ∈ {0,1,2}`, `T = 4…100`,
  `k = 0…194`, periods 1–20: correct as the **union** of `exp_theorem`
  blocks A and B with `exp_5_3` (block A alone tops out at period 19 and
  `k = 40`; block B carries `T = 4` and `k = 194`; period 20 lives in
  `exp_5_3`). Not drift, but worth knowing when checking.
* 15 aperiodic windows, `T ∈ {24, 48}`, minimal cyclic period 200 —
  `exp_aperiodic_window.json`, exact match. Slack 0 — `exp_5_5_slack.json`.
  Horizon formulas — `exp_5_2_horizon.json`.

## 3. Proof check, line by line

### §3 (Theorem A) — **confirmed**

Lemma 3.1 (both inductions, both base cases, including the `m > 0`
asymmetry), Corollary 3.2, Lemma 3.3, Lemma 3.4 (including the integer-margin
arguments `g ≥ s+1` and `g ≥ s+m+1`, which hold for `s ≥ 1`), Lemma 3.5,
Lemma 3.6, and the tent case analysis with its `t = 0`, `t = T` ball cases.
No gaps found.

### §4 (Theorem B′) — **confirmed**, one wording repair

The Taylor expansions, the necessity direction of Definition 4.1(a),
Lemma 4.2 (including the fixed-point contraction and its `w_y > m`
hypothesis, which the budget supplies), Lemma 4.3, both Prop 4.4 thresholds
(re-derived by hand, including the `−m` forward offset), §4.4 Steps 1–3
(the shell-preservation inequalities are strict for `T ≥ 2` as claimed), and
the §4.5 counterexample arithmetic (`4s + m(3−T)`; 53 vs 63; first backward
inflation at `j = 8`). One imprecision repaired in place: the forward and
backward passes hold *different* perturbed representatives, so the computed
lattices are Definition 1.2 objects over two different admissible sequences;
Theorem A applies to the pair because no proof step relates the two passes'
base points. §4.4 now says this explicitly.

### §6 (Theorem C) — statement **confirmed**; Lemma 6.4's proof had a gap

The one genuine find of the proof check. Lemma 6.4's base cases cited
"Lemma 6.2's shape", but the shape as then stated (`v(J₀₀) > −s`) is too
weak: the top row of `M₁` has valuation `min(v(J₀₀), 0)` (needs
`v(J₀₀) ≥ 0`; the gap opens at `s ≥ 2`) and the bottom row of `N₁` needs
`v(J₀₀) ≥ m` (gap opens at `m ≥ 1`). The lemma is **true**: (H2) forces
`v(J₀₀) ≥ s + m`, since `v(J₀₁J₁₀) = m` exactly, so `v(J₀₀) < s+m` would
drop `v(det)` below `m`. `NOTE.md` Lemma 6.2 now states the sharp bound and
proves it; Lemma 6.4's base cases now cite it. Pinned in
`tests/test_cone_axioms.py` over the six regimes: the sharp bound on every
rejection-sampled admissible matrix; the constructive emptiness of
`−s < v(J₀₀) < s+m`; and the full law with all four projection exponents on
boundary sequences with `v(J₀₀) = s + m` exactly — the case Hénon
(`J₀₀ = 0`) never exercises, which is why the numerics had not caught it.

Nothing in the audit found a **wrong** statement. No test assertion was
loosened; no statement was patched to match numerics.

## 4. New results (each tagged)

* **Prop 4.6 (proved).** The `s = 0` thresholds, formerly "measured, not
  proved" (`DEVELOPMENT.md`), now proved for `0`-admissible tangency-free
  sequences with `m ≥ 1`; `exp_5_2` rests on it legitimately. New coverage at
  `m = 2, 3` (history was `m = 1` only). New trap recorded: at `s = 0` the
  floor makes the backward threshold *unobservable* for `k ≲ 4m`.
* **Conjecture 2.2 (measured only).** `k_C = 2(s+m)(T−2) + m`, from 36
  bisected grid cells (boundaries verified by direct scan — monotonicity
  checked, not assumed) plus 7 out-of-sample cells (`T = 6, 48`, `s = 3`,
  `p = 7`). Failure profile completely systematic: `C = 1` at `t = 1`
  (mirrored at `t = T−1` iff `m = 0`). No proof; labelled a conjecture
  everywhere it appears.
* **Cor 4.7 (proved / measured split stated in place).** Fixed-lag: trailing
  edge `k` and delayed-report `≥ k + sL` proved; the equality `= k + sL`
  measured. The first prediction for the accumulated law was **falsified
  upward** and the record kept.
* **Prop 4.8 (proved at the lattice level).** Per-term degree-`d` horizons;
  `j = 2` binds asymptotically; 162 exact term measurements. The map-level
  degree-`d` statement remains open (needs the missing horseshoe theorem).
* **§7 item 4 (proof inspection).** Theorem C transfers to any complete
  discretely valued field, Theorems A/B′ under residue characteristic `≠ 2`
  — by inspection of the proofs, with **no numerics** (the package is
  `Q_p`-only) and no non-vacuity input off `Q_p`. Stated with those caveats.

## 5. What was changed

* `tests/test_cone_axioms.py`: +3 tests (Lemma 6.2 sharp bound and boundary).
* `tests/test_proof_lemmas.py`: +2 tests (`s = 0` at `m = 2, 3`; the `k_C`
  boundary profile), one docstring updated from measured to proved.
* `experiments/`: three new experiments (`exp_c_threshold.py`,
  `exp_fixed_lag.py`, `exp_degree_budget.py`), registered in `run_all.py`.
* `docs/NOTE.md`: Lemma 6.2 sharpened and Lemma 6.4 repaired; §4.4
  clarification; new §4.6–§4.8; Conjecture 2.2; §5, §7, §8 updated.
* `docs/OVERVIEW.md`, `docs/ROADMAP.md`, `docs/DEVELOPMENT.md`: brought in
  line. `docs/THEOREM.md` untouched (historical record, by convention).

## 6. What was NOT verified

* **The SageMath baseline** (roadmap item I): Sage is not installed here and
  was deliberately not installed. `results/exp_5_6_baseline.json` records
  exactly what to run. This remains the one missing independent cross-check
  of the prediction-only pass.
* **ADP's theorems themselves.** ADP Thm 1/Thm 2 are taken on trust as the
  non-vacuity input; nothing here re-proves them, and the note is structured
  so that nothing depends on them beyond instance-supply.
* **The `F_p((T))` transfer numerically** — proof inspection only, as stated.
* **Conjecture 2.2 beyond its measured range** (`T ≤ 48`, `s ≤ 3`,
  `m ≤ 2`-ish grid plus spot checks; itinerary `++-+--+-` for the grid). The
  aperiodic-window experiment covers Theorem A off short periods, but the
  `k_C` grid itself was not swept over itineraries.
* **Prop 4.8 at the map level** — synthetic sequences only, by design.

## 7. Assessment

The two headline theorems (A, B′) and the §6 core survived an adversarial
line-by-line check with one proof gap found and repaired (Lemma 6.4 via
Lemma 6.2's sharpening) — the statement itself was correct. The repo's
methodology (pin every identity as an exact assertion before relying on it)
held up in practice: both of this pass's wrong guesses (the fixed-lag
accumulated law; where the divisible-`P″` profile hands binding to `j = 3`)
were caught by measurement within minutes, and both records are kept in the
experiments. The numerics are exactly reproducible and match every quoted
claim. The main open exposure for a referee: Open Problem 1 is genuinely
open (now with a precise conjectured boundary), and the CRV/Sage cross-check
has still never been run.
