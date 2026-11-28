"""Brute-force checks of the explicit examples in Section 4.

For every arrangement, Delta_d is computed directly from the values of all
polynomials of degree <= d at all points of U modulo p^N (N = s + 2), by
p-adic Smith normal form.  This is independent of Theorem 3.1.  We then
compare with the theorem's prediction and with each specific claim of the
paper (residual sets, kernels, unit values, product obstructions).
"""

import sys
from itertools import combinations_with_replacement

from padic import (Delta, elementary_valuations, value_matrix, monomials,
                   hyperplane_points, peval, pmul, product_of_forms, vp,
                   contact_order, linear_poly)
from paired import hyperplanes_of, predict, lifted_extremizer

FAIL = []


def check(cond, msg):
    print(("  ok   " if cond else "  FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


def min_value_valuation(f, hyps, p, N):
    mod = p ** N
    best = N
    for h in hyps:
        for z in hyperplane_points(h, p, N):
            best = min(best, vp(peval(f, z, mod), p, N))
    return best


def reduction_space_dim(hyps, n, d, p, M, N):
    rows, mons = value_matrix(hyps, n, d, p, N)
    vals = elementary_valuations(rows, len(mons), p, N)
    return sum(1 for v in vals if v >= M)


# ---------------------------------------------------------------------------
# 4.1  one pair: A_s versus B_s   (n = 2, d = p, coordinates (x, y))
# forms are (b, a_x, a_y)
# ---------------------------------------------------------------------------

def section_41(p, s):
    print(f"[4.1] p={p}, s={s}")
    singles = [(-j, 0, 1) for j in range(p - 1)]          # y = j, j=0..p-2
    # pair base x = 0; partner x = p^s (y - (p-1))  <=>  x + p^s(-(y-(p-1))) = 0
    A_pairs = [((0, 1, 0), (p - 1, 0, -1), s)]
    # partner x = p^s  <=>  x + p^s(-1) = 0
    B_pairs = [((0, 1, 0), (-1, 0, 0), s)]
    hA = hyperplanes_of(A_pairs, singles, p)
    hB = hyperplanes_of(B_pairs, singles, p)
    N = s + 2
    dA, _ = Delta(hA, 2, p, p, N)
    dB, _ = Delta(hB, 2, p, p, N)
    check(dA == s + 1, f"Delta_p(A_s) = s+1 = {s+1}  (brute force {dA})")
    check(dB == s, f"Delta_p(B_s) = s = {s}  (brute force {dB})")
    check(predict(A_pairs, singles, p)["Delta"] == s + 1, "Theorem 3.1 prediction for A_s")
    check(predict(B_pairs, singles, p)["Delta"] == s, "Theorem 3.1 prediction for B_s")
    # identical labeled contact matrices and reductions
    cA = [[contact_order(a, b, p) if a is not b else 0 for b in hA] for a in hA]
    cB = [[contact_order(a, b, p) if a is not b else 0 for b in hB] for a in hB]
    check(cA == cB, "A_s and B_s have identical labeled contact matrices")
    check([[c % p for c in h] for h in hA] == [[c % p for c in h] for h in hB],
          "A_s and B_s have identical reductions mod p")
    # x G(y): values on A_s divisible by p^{s+1}, on B_s exactly p^s somewhere
    G = product_of_forms([(-j, 0, 1) for j in range(p - 1)], 2)
    xG = pmul({(1, 0): 1}, G)
    check(min_value_valuation(xG, hA, p, N) == s + 1, "x G(y) attains s+1 on A_s")
    check(min_value_valuation(xG, hB, p, N) == s, "x G(y) attains exactly s on B_s")
    check(peval(xG, (1, p - 1), p ** 3) % p != 0, "x G(y) is a unit at (1, p-1)")


# ---------------------------------------------------------------------------
# 4.2  Proposition 4.1  (p odd, d = p, two maximal pairs)
# ---------------------------------------------------------------------------

def section_42(p, s, check_products):
    print(f"[4.2] p={p}, s={s}")
    singles = [(-j, 1, 1) for j in range(1, p - 2)]       # x + y = j, 1<=j<=p-3
    # x = p^s (y-(p-2))  <=> x + p^s(-(y-(p-2))) = 0 ; similarly with x<->y
    tilt = [((0, 1, 0), (p - 2, 0, -1), s), ((0, 0, 1), (p - 2, -1, 0), s)]
    flat = [((0, 1, 0), (-1, 0, 0), s), ((0, 0, 1), (-1, 0, 0), s)]
    ht = hyperplanes_of(tilt, singles, p)
    hf = hyperplanes_of(flat, singles, p)
    check(len(ht) == p + 1, "p + 1 lines")
    N = s + 2
    dt, _ = Delta(ht, 2, p, p, N)
    df, _ = Delta(hf, 2, p, p, N)
    check(dt == s + 1, f"tilted: Delta_p = s+1 (brute force {dt})")
    check(df == s, f"flat: Delta_p = s (brute force {df})")
    pr = predict(tilt, singles, p)
    check(pr["W"] == [[(0, p - 1)], [(p - 1, 0)]], f"W_1, W_2 = {pr['W']}")
    check(len(pr["kernel"]) == 1, "ker E_W is one-dimensional")
    prf = predict(flat, singles, p)
    check(prf["W"] == [[(0, p - 2), (0, p - 1)], [(p - 2, 0), (p - 1, 0)]],
          f"flat W = {prf['W']}")
    check(prf["eps"] == 0, "flat: E_W injective")
    # classification: reductions of extremizers form a 1-dim space
    dim = reduction_space_dim(ht, 2, p, p, s + 1, N)
    check(dim == 1, f"reductions of extremizers: F_p-dimension {dim} (expected 1)")
    forms = [(0, 1, 0), (0, 0, 1)] + [(-j, 1, 1) for j in range(1, p - 2)] + [(-(p - 1), 1, 1)]
    Pstar = product_of_forms(forms, 2)
    check(min_value_valuation(Pstar, ht, p, N) == s + 1, "P* of (19) is an extremizer")
    check(peval(Pstar, (1, -1 % p ** 3), p ** 3) % p != 0, "P* is a unit at (1,-1)")
    if check_products:
        eqs = [tuple(h) for h in ht]
        best = 0
        for combo in combinations_with_replacement(range(len(eqs)), p):
            f = product_of_forms([eqs[i] for i in combo], 2)
            best = max(best, min_value_valuation(f, ht, p, N))
        check(best == s, f"no product of p defining equations reaches s+1 (best {best})")


# ---------------------------------------------------------------------------
# 4.3  Theorem 4.2  (p = 5, six lines, conic)
# ---------------------------------------------------------------------------

def section_43(s):
    p = 5
    print(f"[4.3] p=5, s={s}")
    # pairs: base L, displacement D
    pairs = [((0, 1, 0), (-3, 0, 1), s),        # x + 5^s (y-3)
             ((0, 0, 1), (-3, 1, 0), s),        # y + 5^s (x-3)
             ((-1, 1, 1), (-3, 1, 0), s)]       # x+y-1 + 5^s (x-3)
    flat = [(L, (1, 0, 0), s) for L, _, _ in pairs]
    h = hyperplanes_of(pairs, [], p)
    hf = hyperplanes_of(flat, [], p)
    N = s + 2
    d, _ = Delta(h, 2, 5, p, N)
    df, _ = Delta(hf, 2, 5, p, N)
    check(d == s + 1, f"Delta_5(C_s) = s+1 (brute force {d})")
    check(df == s, f"flat comparison: Delta_5 = s (brute force {df})")
    pr = predict(pairs, [], p)
    check(pr["W"] == [[(0, 2), (0, 4)], [(2, 0), (4, 0)], [(2, 4), (4, 2)]],
          f"W sets {pr['W']}")
    # kernel should be spanned by Q = x^2 + xy + y^2 - x - y + 3
    Q = {(2, 0): 1, (1, 1): 1, (0, 2): 1, (1, 0): -1, (0, 1): -1, (0, 0): 3}
    check(len(pr["kernel"]) == 1, "ker E_W one-dimensional")
    kv = dict(zip(pr["kernel_mons"], pr["kernel"][0]))
    lead = kv[(2, 0)]
    scaled = {e: c * pow(lead, -1, 5) % 5 for e, c in kv.items()}
    check(all(scaled.get(e, 0) == c % 5 for e, c in Q.items()) and
          all(e in Q or c == 0 for e, c in scaled.items()),
          "ker E_W = F_5 * Q")
    Pstar = pmul(product_of_forms([(0, 1, 0), (0, 0, 1), (-1, 1, 1)], 2), Q)
    check(min_value_valuation(Pstar, h, p, N) == s + 1, "P* = xy(x+y-1)Q is an extremizer")
    check(peval(Pstar, (1, 1), 5 ** 3) == 4, "P*(1,1) = 4, a 5-adic unit")
    check(reduction_space_dim(h, 2, 5, p, s + 1, N) == 1,
          "reductions of extremizers form F_5 * P*")
    # nonsingular conic: det of twice the symmetric matrix
    M = [[2, 1, -1], [1, 2, -1], [-1, -1, 6]]
    det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
           - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
           + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    check(det == 16 and det % 5 == 1, f"det = {det} = 1 mod 5")
    # independent check: Q has no linear factor over F_25 (i.e. projective
    # conic has no line component): count F_5-points of the projective conic
    pts = 0
    for X in range(5):
        for Y in range(5):
            for Z in range(5):
                if (X, Y, Z) == (0, 0, 0):
                    continue
                if (X * X + X * Y + Y * Y - X * Z - Y * Z + 3 * Z * Z) % 5 == 0:
                    pts += 1
    check(pts // 4 == 6, f"projective conic has {pts//4} = q+1 = 6 points over F_5 (smooth)")


if __name__ == "__main__":
    quick = "--quick" in sys.argv
    for p in ([2, 3, 5] if quick else [2, 3, 5, 7]):
        for s in ([1] if (quick or p == 7) else [1, 2]):
            section_41(p, s)
    for p in ([3, 5] if quick else [3, 5, 7]):
        for s in ([1] if (quick or p == 7) else [1, 2]):
            section_42(p, s, check_products=(p <= 5))
    for s in ([1] if quick else [1, 2]):
        section_43(s)
    print()
    print("ALL EXAMPLE CHECKS PASSED" if not FAIL else f"{len(FAIL)} FAILURES")
    sys.exit(1 if FAIL else 0)
