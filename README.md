# Fixed divisors on unions of p-adic hyperplanes

**Sumit Kumar Jha** — Independent Researcher, Greater Noida, Uttar Pradesh, India
(sumitkumarjha75@gmail.com)

Manuscript prepared for *Monatshefte für Mathematik*.
MSC 2020: 11C08 (primary), 13F20, 11S05.

## The question

Let `U` be a union of `r` affine hyperplanes in `Z_p^n`, and let `P` be a
polynomial over `Z_p` of total degree `d < r` with at least one unit
coefficient. If every value of `P` on `U` is divisible by `p^m`, how large can
`m` be? The largest possible `m` is the **precision loss** `Δ_d(U)`. It is the
exact number of powers of `p` lost when one passes from "values on `U` divisible
by `p^M`" to "coefficients divisible by `p^(M−Δ)`".

## Results

* **Below degree p (Theorem 3.1, Corollary 3.5).** A greedy ordering of the
  hyperplanes by their pairwise *contact orders* (how p-adically close two
  hyperplanes are) gives numbers `ν_0 ≤ ν_1 ≤ …` with
  `ν_d ≤ Δ_d ≤ ν_d + v_p(d!)`. In particular `Δ_d = ν_d` when `d < p`.
* **Paired hyperplanes, p ≤ d < 2p (Theorem 4.2).** For `d+1` hyperplanes
  whose reductions mod `p` coincide only in pairs, `Δ_d` is either `S` (the
  largest contact depth) or `S+1`. It is `S+1` exactly when some nonzero
  polynomial over `F_p` of degree `≤ q−1` vanishes on an explicit finite set
  `W` of residual points. The same linear algebra describes the reductions of
  all optimal polynomials and gives integral lifts.
* **Examples (Section 5).** Arrangements with identical contact data and
  reductions but different losses, and six lines over `Z_5` for which every
  optimal polynomial must contain the absolutely irreducible conic
  `x² + xy + y² − x − y + 3`. So no product of linear polynomials is optimal.
* **Scaled Taylor polynomials (Section 6).** Sharp coefficient bounds for
  polynomials of the form `F(px)`.

## Repository layout

| Path | Contents |
|---|---|
| `paper/hyperplane_fixed_divisors.tex` / `.pdf` | Revised manuscript |
| `paper/original/hyperplane_monatshefte_submitted.pdf` | Earlier version, kept for reference |
| `verification/` | Independent computer checks (pure Python 3, no dependencies) |
| `AUDIT.md` | Audit report: what was checked and what was changed |

## Verification

```bash
cd verification
python3 run_all.py            # full suite, about 1 minute
python3 run_all.py --quick    # a few seconds
```

The scripts compute `Δ_d(U)` **by brute force**. They form the matrix of
values of all monomials of degree `≤ d` at every point of `U` modulo `p^N`,
then compute its Smith normal form over `Z_p`. The largest elementary-divisor
valuation is `Δ_d(U)`. The number of elementary divisors of valuation `≥ M`
is the dimension of the space of reductions mod `p` of the polynomials whose
values on `U` are divisible by `p^M`. None of this uses the paper's theorems,
and the Smith-form routine is itself checked against exhaustive enumeration
of all coefficient vectors in small cases.

* `padic.py`: p-adic Smith normal form, hyperplane points, restrictions, contact orders, the greedy sequence `ν_j`.
* `paired.py`: the prediction of Theorem 4.2 (residual sets `W_i`, the evaluation map `E_W`, the product `T`).
* `check_examples.py`: every claim in Section 5 (both one-pair families for p = 2, 3, 5, 7; Proposition 5.2 for p = 3, 5, 7, including the claim that no product of defining equations is optimal; the conic theorem for s = 1, 2).
* `check_general.py`: randomized tests of Theorem 3.1, formula (3.3), Proposition 3.4, Corollary 3.5, Theorem 4.2 (value, classification dimension, and lifts), Remark 4.4(1), and Theorem 6.1. Arrangements are in dimensions 2 and 3, with p = 2, 3, 5, 7.

## Building the paper

```bash
cd paper && latexmk -pdf hyperplane_fixed_divisors.tex
```
