# Audit report

This report covers the submitted version (`paper/original/hyperplane_monatshefte_submitted.pdf`)
and the revised manuscript (`paper/hyperplane_fixed_divisors.tex`).
Numbering below refers to the **revised** version; the old numbers appear in brackets.

## Verdict

**No mathematical errors found.** Every proof was checked line by line, and
every theorem and example was checked by an independent computation (see
`verification/`). Almost all changes are expository. A few steps that the old
version only asserted now have proofs.

## Mathematical checks (by hand)

| Statement | Status | Notes |
|---|---|---|
| Lemma 3.2 [2.2], chart | ✔ | Counting argument `rQ^(n-1) < Q^n` correct. The claim that the minor ideal equals the ideal of coefficients of `A_i − A_j` was asserted without proof; a one-line identity is now given. |
| Theorem 3.1 [2.1], Newton formula | ✔ | Both inequalities in (3.5) [(9)] are correct; the inductive step needs `w(N_j(A_{i_j})) = ν_j` *exactly*, which holds by the greedy choice. Monotonicity of `ν_j` is used in the proof and is proved there. Lagrange argument for (3.3) [(6)] is correct. |
| Lemma 3.3 [2.3] | ✔ | `α_1!⋯α_m!` divides `|α|!`, which divides `d!`. |
| Proposition 3.4 [2.4], Corollary 3.5 [2.5] | ✔ | |
| Lemma 4.1 (new) | ✔ | The old version asserted that a pair has contact exactly `s_i`; a proof is now included. |
| Lemma 4.3 [3.2] | ✔ | Terms with `m ≥ 2` are divisible by `p^{s(m−1)} ⊇ p`; `u ≡ 1 mod p`. |
| Theorem 4.2 [3.1] | ✔ | `ν_d = S` from (3.3). Necessity: content `≥ S ≥ 1` gives divisibility by each reduced form; shallow pairs give squares via Lemma 4.3(a) with `B = S > s_i`; deepest pairs give `R|_{W_i} = 0` via Lemma 4.3(b). Sufficiency is correct. `q ≤ p` follows from `2k ≤ d+1 ≤ 2p`. |
| Remark 4.4 [3.3] | ✔ | The sufficiency proof does not use `d ≥ p`, so `E_W` is injective for `d < p`; confirmed numerically. |
| §5.1 one pair, Example 5.1 | ✔ | Covering argument correct, including the case of a constant factor. |
| §5.2, Proposition 5.2 [4.1] | ✔ | `W_1 = {(0,p−1)}`, `W_2 = {(p−1,0)}`; flat variant `W` not collinear; product claim correct. |
| Theorem 5.3 [4.2], conic | ✔ | `(y−2)(y−4) ≡ y² − y + 3 (mod 5)`; kernel is `F_5·Q`; `det = 16 ≡ 1`; `P*(1,1) = 4`. The flat variant needs the three base lines to meet in three distinct points; this is now stated. |
| Theorem 6.1 [5.1], Corollaries 6.2–6.3 [5.2–5.3] | ✔ | `𝒯_d` is stable under integral affine changes; `C_j` lies in the span of `A_m` with `m ≥ j`. |
| References | ✔ | All seven checked (authors, journal, volume, pages). DOI added for Rajkumar–Reddy–Semwal (10.4134/JKMS.j170684). |

## Expository changes

1. **Structure.** A new Section 2 collects all definitions: content, primitive, reduction, polynomial versus function over `F_p`, fixed divisor, precision loss, optimal polynomial, contact order, and restriction content. The introduction now explains the question in plain terms and states three headline results (Theorems A–C).
2. **Terminology.** The undefined word "loss" is now the defined term *precision loss* `Δ_d(U)`. *Extremizer* is defined, with the synonym *optimal polynomial*, and the *residual points* `W` and the *evaluation map* `E_W` are named and explained in words. The Gauss valuation and "unramified extension" are explained where they are used.
3. **Clarified statements.**
   * The definition of `W_i` now writes the reduced displacement as `\bar D_i` (the old text wrote `D_i(z)` for `z ∈ F_p^n`).
   * §5.1 now derives the coordinates of the pair from Lemma 4.3. The old text wrote `x = p^s h(y)` and dropped the unit `u` and the sign.
   * Example 5.1 now names the line to which `xG(y)` is restricted. The old text said "the final lines", but on the line `x = 0` the restriction is zero.
   * Corollary 6.2 renames the approximating polynomial to `P` and states the evaluation convention explicitly.
   * The paper now says explicitly that the "classification" concerns reductions mod `p` only.
4. **Author information.** Name, affiliation, address, e-mail, MSC codes and keywords are included in the `amsart` front matter.
5. **Declarations.** A code-availability statement now points to this repository. The AI-use statement now also mentions Claude, used for the exposition and the scripts. **The author should confirm this wording before submission.**

## Computational verification

Run `python3 verification/run_all.py` (about 1 minute; pure Python, no dependencies). Results with seeds 1, 2, 3:

* Smith-form brute force agrees with exhaustive enumeration over all coefficient vectors (36 tiny cases).
* Theorem 3.1: brute-force max-min restriction content equals greedy `ν_d`, for every start and random tie-breaks (300 arrangements, n = 2, 3).
* Proposition 3.4 bounds and Corollary 3.5 (`Δ_d = ν_d` for `d < p`): about 290 and 235 cases.
* Theorem 4.2: 300 random paired arrangements with `p ∈ {2,3,5}`, `p ≤ d < 2p`, `n ∈ {2,3}`, both outcomes `ε = 0, 1`. In every case the brute-force `Δ_d` equals `S + ε`. The dimension of the space of reductions of solutions mod `p^{S+1}` equals `dim ker E_W`, and every lift `T·R̃` attains `S+1`.
* Remark 4.4(1): `E_W` is injective in all 240 cases with `d < p`.
* Theorem 6.1: the exact minimum content over the solution lattice in `𝒯_d` equals `β_d(M)` (240 cases).
* Section 5: all stated values, residual sets, kernels, unit values and the "no product of defining equations" claim (exhaustively, for p = 3, 5).
