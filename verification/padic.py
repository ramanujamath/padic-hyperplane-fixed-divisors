"""Exact p-adic linear algebra for fixed divisors on unions of hyperplanes.

Everything here is pure Python with integer arithmetic; no third-party
packages are needed.

Conventions
-----------
* A hyperplane in Z_p^n is given by an integer vector (b, a_1, ..., a_n),
  meaning the equation  b + a_1 x_1 + ... + a_n x_n = 0.  At least one a_j
  must be a p-adic unit.
* A polynomial is a dict {exponent tuple: integer coefficient}.
* Modular computations are done modulo p^K for a chosen precision K; a
  valuation reported as K means "at least K".

The central routine is `elementary_valuations`, which computes the
p-adic valuations of the elementary divisors (Smith normal form over Z_p)
of an integer matrix.  If E is the matrix of a family of linear conditions
on the coefficient vector c of a polynomial, then

    max { M : there is a primitive c with E c = 0 (mod p^M) }

equals the largest elementary-divisor valuation of E (a column that is
annihilated, i.e. of rank deficiency, counts as valuation >= K).  The
number of elementary divisors of valuation >= M is the F_p-dimension of the
space of reductions mod p of solutions of E c = 0 (mod p^M).
"""

from itertools import product


# ---------------------------------------------------------------------------
# basic p-adic helpers
# ---------------------------------------------------------------------------

def vp(x, p, cap=10**9):
    """p-adic valuation of an integer (cap for 0)."""
    if x == 0:
        return cap
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def monomials(n, d):
    """All exponent tuples in n variables of total degree <= d."""
    out = []
    for e in product(range(d + 1), repeat=n):
        if sum(e) <= d:
            out.append(e)
    out.sort(key=lambda e: (sum(e), e))
    return out


# ---------------------------------------------------------------------------
# polynomial arithmetic (dict representation, exact integers)
# ---------------------------------------------------------------------------

def pmul(f, g, mod=None):
    h = {}
    for a, x in f.items():
        for b, y in g.items():
            e = tuple(i + j for i, j in zip(a, b))
            h[e] = h.get(e, 0) + x * y
    if mod is not None:
        h = {e: c % mod for e, c in h.items()}
    return {e: c for e, c in h.items() if c != 0}


def padd(f, g, mod=None):
    h = dict(f)
    for e, c in g.items():
        h[e] = h.get(e, 0) + c
    if mod is not None:
        h = {e: c % mod for e, c in h.items()}
    return {e: c for e, c in h.items() if c != 0}


def pscale(f, s, mod=None):
    h = {e: c * s for e, c in f.items()}
    if mod is not None:
        h = {e: c % mod for e, c in h.items()}
    return {e: c for e, c in h.items() if c != 0}


def linear_poly(h):
    """Polynomial of the affine form (b, a_1, ..., a_n)."""
    n = len(h) - 1
    f = {}
    if h[0]:
        f[(0,) * n] = h[0]
    for j in range(n):
        if h[j + 1]:
            e = [0] * n
            e[j] = 1
            f[tuple(e)] = h[j + 1]
    return f


def product_of_forms(forms, n, mod=None):
    f = {(0,) * n: 1}
    for h in forms:
        f = pmul(f, linear_poly(h), mod)
    return f


def peval(f, z, mod):
    s = 0
    for e, c in f.items():
        t = c
        for zi, ei in zip(z, e):
            t = t * pow(zi, ei, mod) % mod
        s = (s + t) % mod
    return s


def content(f, p, cap):
    if not f:
        return cap
    return min(vp(c, p, cap) for c in f.values())


# ---------------------------------------------------------------------------
# hyperplanes
# ---------------------------------------------------------------------------

def unit_index(h, p):
    for j in range(1, len(h)):
        if h[j] % p:
            return j - 1
    raise ValueError("hyperplane has no unit normal coefficient")


def hyperplane_points(h, p, N):
    """All points of the hyperplane modulo p^N (as tuples of residues)."""
    n = len(h) - 1
    mod = p ** N
    k = unit_index(h, p)
    inv = pow(h[k + 1], -1, mod)
    others = [j for j in range(n) if j != k]
    pts = []
    for free in product(range(mod), repeat=n - 1):
        z = [0] * n
        s = h[0]
        for j, v in zip(others, free):
            z[j] = v
            s += h[j + 1] * v
        z[k] = (-s * inv) % mod
        pts.append(tuple(z))
    return pts


def contact_order(h1, h2, p, cap=10**6):
    """Minimum valuation of the 2x2 minors of the coefficient rows."""
    m = len(h1)
    best = cap
    for u in range(m):
        for v in range(u + 1, m):
            best = min(best, vp(h1[u] * h2[v] - h1[v] * h2[u], p, cap))
    return best


def restriction(f, h, p, K):
    """Restriction of f to the hyperplane h, in the free coordinates.

    The coordinate with a unit coefficient is solved for (mod p^K); the
    result is a polynomial in the remaining n-1 variables, coefficients
    mod p^K.
    """
    n = len(h) - 1
    mod = p ** K
    k = unit_index(h, p)
    inv = pow(h[k + 1], -1, mod)
    others = [j for j in range(n) if j != k]
    # x_k = -(b + sum_{j != k} a_j x_j) / a_k  as a polynomial in n-1 vars
    sub = {}
    c0 = (-h[0] * inv) % mod
    if c0:
        sub[(0,) * (n - 1)] = c0
    for idx, j in enumerate(others):
        c = (-h[j + 1] * inv) % mod
        if c:
            e = [0] * (n - 1)
            e[idx] = 1
            sub[tuple(e)] = c
    out = {}
    power_cache = {0: {(0,) * (n - 1): 1}}
    for e, c in f.items():
        ek = e[k]
        if ek not in power_cache:
            g = {(0,) * (n - 1): 1}
            for _ in range(ek):
                g = pmul(g, sub, mod)
            power_cache[ek] = g
        mono = tuple(e[j] for j in others)
        term = {mono: c % mod}
        out = padd(out, pmul(term, power_cache[ek], mod), mod)
    return out


# ---------------------------------------------------------------------------
# Smith normal form valuations over Z_p, optionally with column transform
# ---------------------------------------------------------------------------

def elementary_valuations(rows, ncols, p, K, track_columns=False):
    """Valuations of the elementary divisors of an integer matrix over Z_p.

    rows: list of integer lists (each of length ncols).  Arithmetic is mod
    p^K.  Returns a list `vals` of length ncols (valuation K means >= K).
    If track_columns is True, also returns a list of column vectors
    (unimodular transform) `cols` with: the i-th returned valuation belongs
    to the i-th returned column vector b_i, i.e. E b_i has content vals[i]
    and the vectors E b_i are 'independent' in the Smith sense.
    """
    mod = p ** K
    A = [[x % mod for x in r] for r in rows]
    A = [r for r in A if any(r)]
    active_cols = list(range(ncols))
    B = None
    if track_columns:
        B = [[1 if i == j else 0 for j in range(ncols)] for i in range(ncols)]  # B[col] = vector
    vals = []
    order = []
    while active_cols:
        best = None
        for ri, r in enumerate(A):
            for c in active_cols:
                x = r[c]
                if x:
                    v = vp(x, p)
                    if best is None or v < best[0]:
                        best = (v, ri, c)
                        if v == 0:
                            break
            if best is not None and best[0] == 0:
                break
        if best is None:
            for c in active_cols:
                vals.append(K)
                order.append(c)
            break
        v, ri, c = best
        piv = A[ri][c]
        u = piv // p ** v
        uinv = pow(u, -1, mod)
        prow = A[ri]
        # row-eliminate column c
        newA = []
        for rj, r in enumerate(A):
            if rj == ri:
                continue
            x = r[c]
            if x:
                f = (x // p ** v) * uinv % mod
                r = [(r[j] - f * prow[j]) % mod for j in range(ncols)]
            if any(r[j] for j in active_cols if j != c):
                newA.append(r)
        if track_columns:
            # column-eliminate the pivot row: col_j -= f * col_c
            for j in active_cols:
                if j == c:
                    continue
                x = prow[j]
                if x:
                    f = (x // p ** v) * uinv % mod
                    B[j] = [(B[j][t] - f * B[c][t]) % mod for t in range(ncols)]
                    for r in newA:
                        r[j] = (r[j] - f * r[c]) % mod
        A = newA
        vals.append(v)
        order.append(c)
        active_cols.remove(c)
    if track_columns:
        return vals, [B[c] for c in order]
    return vals


# ---------------------------------------------------------------------------
# fixed-divisor invariants
# ---------------------------------------------------------------------------

def value_matrix(hyps, n, d, p, N):
    mons = monomials(n, d)
    mod = p ** N
    rows = []
    seen = set()
    for h in hyps:
        for z in hyperplane_points(h, p, N):
            if z in seen:
                continue
            seen.add(z)
            row = []
            for e in mons:
                t = 1
                for zi, ei in zip(z, e):
                    t = t * pow(zi, ei, mod) % mod
                row.append(t)
            rows.append(row)
    return rows, mons


def Delta(hyps, n, d, p, N):
    """Brute-force Delta_d(U), computed from all points of U mod p^N.

    Exact when the answer is < N; otherwise returns N (meaning >= N).
    Also returns the sorted list of elementary-divisor valuations.
    """
    rows, mons = value_matrix(hyps, n, d, p, N)
    vals = elementary_valuations(rows, len(mons), p, N)
    return max(vals), sorted(vals)


def max_min_restriction_content(hyps, n, d, p, K):
    """Brute-force  max over primitive P of  min_i lambda_i(P)."""
    mons = monomials(n, d)
    rows = []
    for h in hyps:
        # restriction is linear in the coefficients: build its matrix
        images = [restriction({e: 1}, h, p, K) for e in mons]
        keys = sorted({k for im in images for k in im})
        for key in keys:
            rows.append([im.get(key, 0) for im in images])
    vals = elementary_valuations(rows, len(mons), p, K)
    return max(vals)


def greedy_nu(hyps, d, p, start=0, tie_break=None):
    """The greedy sequence nu_0, ..., nu_d of the paper (eq. (4))."""
    r = len(hyps)
    c = [[0 if i == j else contact_order(hyps[i], hyps[j], p) for j in range(r)] for i in range(r)]
    used = [start]
    nus = [0]
    for j in range(1, d + 1):
        scores = {i: sum(c[i][k] for k in used) for i in range(r) if i not in used}
        m = min(scores.values())
        cands = [i for i in scores if scores[i] == m]
        pick = cands[0] if tie_break is None else tie_break.choice(cands)
        used.append(pick)
        nus.append(m)
    return nus, used, c


# ---------------------------------------------------------------------------
# finite-field helpers
# ---------------------------------------------------------------------------

def rank_mod_p(rows, p):
    A = [[x % p for x in r] for r in rows]
    rank = 0
    ncols = len(A[0]) if A else 0
    col = 0
    for col in range(ncols):
        piv = None
        for i in range(rank, len(A)):
            if A[i][col]:
                piv = i
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, p)
        A[rank] = [x * inv % p for x in A[rank]]
        for i in range(len(A)):
            if i != rank and A[i][col]:
                f = A[i][col]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[rank])]
        rank += 1
    return rank


def kernel_mod_p(rows, ncols, p):
    """Basis of the right kernel of a matrix over F_p."""
    A = [[x % p for x in r] for r in rows]
    pivots = []
    rank = 0
    for col in range(ncols):
        piv = None
        for i in range(rank, len(A)):
            if A[i][col]:
                piv = i
                break
        if piv is None:
            continue
        A[rank], A[piv] = A[piv], A[rank]
        inv = pow(A[rank][col], -1, p)
        A[rank] = [x * inv % p for x in A[rank]]
        for i in range(len(A)):
            if i != rank and A[i][col]:
                f = A[i][col]
                A[i] = [(x - f * y) % p for x, y in zip(A[i], A[rank])]
        pivots.append(col)
        rank += 1
    free = [c for c in range(ncols) if c not in pivots]
    basis = []
    for fcol in free:
        v = [0] * ncols
        v[fcol] = 1
        for i, pc in enumerate(pivots):
            v[pc] = (-A[i][fcol]) % p
        basis.append(v)
    return basis


def affine_eval_mod(h, z, p):
    return (h[0] + sum(a * x for a, x in zip(h[1:], z))) % p
