"""Prediction of Delta_d from the paired-hyperplane criterion (Theorem 3.1).

An arrangement is described by
    pairs   : list of (L, D, s) with L, D integer affine forms, s >= 1;
              the two hyperplanes are L = 0 and L + p^s D = 0;
    singles : list of integer affine forms B (hyperplanes B = 0).
"""

from itertools import product
from math import comb

from padic import (monomials, rank_mod_p, kernel_mod_p, affine_eval_mod,
                   product_of_forms, pmul, padd, peval)


def hyperplanes_of(pairs, singles, p):
    hyps = []
    for L, D, s in pairs:
        hyps.append(list(L))
        hyps.append([a + p ** s * b for a, b in zip(L, D)])
    hyps.extend(list(B) for B in singles)
    return hyps


def residual_sets(pairs, singles, p):
    """S, J, q and the sets W_i of (13), all over F_p."""
    n = len(pairs[0][0]) - 1
    S = max(s for _, _, s in pairs)
    J = [i for i, (_, _, s) in enumerate(pairs) if s == S]
    W = []
    for i in J:
        L, D, _ = pairs[i]
        Wi = []
        for z in product(range(p), repeat=n):
            if affine_eval_mod(L, z, p):
                continue
            if affine_eval_mod(D, z, p) == 0:
                continue
            if any(affine_eval_mod(pairs[a][0], z, p) == 0 for a in range(len(pairs)) if a != i):
                continue
            if any(affine_eval_mod(B, z, p) == 0 for B in singles):
                continue
            Wi.append(z)
        W.append(Wi)
    return S, J, len(J), W


def evaluation_kernel(W, n, q, p):
    """Basis of ker E_W inside V_{q-1}, and dim V_{q-1}."""
    mons = monomials(n, q - 1)
    pts = [z for Wi in W for z in Wi]
    rows = []
    for z in pts:
        row = []
        for e in mons:
            t = 1
            for zi, ei in zip(z, e):
                t = t * pow(zi, ei, p) % p
            row.append(t)
        rows.append(row)
    dimV = len(mons)
    assert dimV == comb(n + q - 1, n)
    if not rows:
        basis = [[1 if i == j else 0 for j in range(dimV)] for i in range(dimV)]
    else:
        basis = kernel_mod_p(rows, dimV, p)
    return basis, mons


def T_integral(pairs, singles, J, p):
    """The integral product T of (11)."""
    n = len(pairs[0][0]) - 1
    forms = []
    for i, (L, D, s) in enumerate(pairs):
        forms.append(L)
        if i not in J:
            forms.append([a + p ** s * b for a, b in zip(L, D)])
    forms.extend(singles)
    return product_of_forms(forms, n)


def predict(pairs, singles, p):
    n = len(pairs[0][0]) - 1
    S, J, q, W = residual_sets(pairs, singles, p)
    basis, mons = evaluation_kernel(W, n, q, p)
    eps = 1 if basis else 0
    return dict(S=S, J=J, q=q, W=W, kernel=basis, kernel_mons=mons, eps=eps,
                Delta=S + eps)


def lifted_extremizer(pairs, singles, p, kernel_vector, mons):
    J = residual_sets(pairs, singles, p)[1]
    T = T_integral(pairs, singles, J, p)
    R = {e: c for e, c in zip(mons, kernel_vector) if c}
    return pmul(T, R)
