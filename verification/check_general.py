"""Randomized brute-force tests of the general statements.

  * Theorem 2.1: max over primitive P of min_i lambda_i(P) equals the greedy
    nu_d, independently of the start and tie-breaks; formula (6) when r=d+1.
  * Proposition 2.4: max(nu_d, v_p(d!)) <= Delta_d <= nu_d + v_p(d!).
  * Corollary 2.5: Delta_d = nu_d when d < p.
  * Theorem 3.1: Delta_d = S + eps for paired arrangements, p <= d < 2p;
    the F_p-space of reductions of solutions mod p^{S+1} has dimension
    dim ker E_W; the lifts T*R are extremizers.
  * Remark 3.3: for 1 <= d < p the map E_W is injective.
  * Theorem 5.1: the sharp content bound beta_d(M) on the lattice T_d.

Brute force means: all points of U modulo p^N, all monomials of degree
<= d, p-adic Smith normal form.  Usage:  python3 check_general.py [seed] [--quick]
"""

import random
import sys
from math import factorial

from padic import (Delta, max_min_restriction_content, greedy_nu, vp,
                   monomials, value_matrix, elementary_valuations,
                   hyperplane_points, peval, contact_order, product_of_forms)
from paired import hyperplanes_of, predict, lifted_extremizer

FAIL = []
COUNT = {}


def check(cond, msg, verbose=False):
    key = msg.split(":")[0]
    COUNT[key] = COUNT.get(key, 0) + 1
    if verbose or not cond:
        print(("  ok   " if cond else "  FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


# ---------------------------------------------------------------------------
# random arrangements
# ---------------------------------------------------------------------------

def rand_form(rng, n, p, mod):
    while True:
        h = [rng.randrange(mod) for _ in range(n + 1)]
        if any(a % p for a in h[1:]):
            return h


def proportional_mod_p(h1, h2, p):
    return all((h1[u] * h2[v] - h1[v] * h2[u]) % p == 0
               for u in range(len(h1)) for v in range(u + 1, len(h1)))


def distinct_over_Q(hyps, p):
    for i in range(len(hyps)):
        for j in range(i):
            if contact_order(hyps[i], hyps[j], p, cap=10 ** 6) >= 10 ** 6:
                return False
    return True


def random_clustered(rng, n, p, r, depth=3):
    """r hyperplanes in clusters with varied p-adic contacts."""
    mod = p ** (depth + 2)
    hyps = []
    while len(hyps) < r:
        base = rand_form(rng, n, p, mod)
        size = rng.randint(1, min(3, r - len(hyps)))
        for _ in range(size):
            e = rng.randint(0, depth)
            pert = [rng.randrange(mod) for _ in range(n + 1)]
            h = [(b + p ** e * c) % mod for b, c in zip(base, pert)]
            if any(a % p for a in h[1:]):
                hyps.append(h)
    return hyps if distinct_over_Q(hyps, p) else random_clustered(rng, n, p, r, depth)


def random_paired(rng, n, p, d, smax):
    """Random arrangement of the shape required by Theorem 3.1."""
    k = rng.randint(1, (d + 1) // 2)
    t = d + 1 - 2 * k
    mod = p ** (smax + 2)
    reduced = []
    forms = []
    tries = 0
    while len(forms) < k + t:
        tries += 1
        if tries > 5000:
            return None
        h = rand_form(rng, n, p, mod)
        if any(proportional_mod_p(h, g, p) for g in reduced):
            continue
        reduced.append(h)
        forms.append(h)
    pairs = []
    for i in range(k):
        L = forms[i]
        while True:
            # bias D toward degenerate choices so both cases of eps occur
            mode = rng.random()
            if mode < 0.3:
                D = [rng.randrange(mod)] + [0] * n                   # constant
            elif mode < 0.6:
                g = rng.choice(forms)                                 # another reduced form
                D = [(c + p * rng.randrange(mod)) for c in g]
            else:
                D = [rng.randrange(mod) for _ in range(n + 1)]
            # condition (10): D restricted to L = 0 is nonzero mod p, i.e. the
            # reduction of D is not a multiple of the reduction of L (this
            # also excludes D = 0 mod p, which is proportional to everything)
            if not proportional_mod_p(L, D, p):
                break
        s = rng.randint(1, smax)
        pairs.append((L, D, s))
    singles = forms[k:]
    return pairs, singles


# ---------------------------------------------------------------------------
# tests
# ---------------------------------------------------------------------------

def test_theorem21(rng, trials):
    print("Theorem 2.1 / Proposition 2.4 / Corollary 2.5")
    K = 14
    for _ in range(trials):
        p = rng.choice([2, 3, 5])
        n = rng.choice([2, 2, 3]) if p <= 3 else 2
        r = rng.randint(2, 6 if n == 2 else 4)
        d = rng.randint(0, r - 1)
        if n == 3 and d > 3:
            d = 3
        hyps = random_clustered(rng, n, p, r)
        brute = max_min_restriction_content(hyps, n, d, p, K)
        nus = set()
        for start in range(r):
            for _ in range(3):
                nu, _, c = greedy_nu(hyps, d, p, start, rng)
                nus.add(nu[d])
                check(all(nu[j] <= nu[j + 1] for j in range(d)), "nu nondecreasing")
        check(len(nus) == 1, f"greedy nu_d independent of choices: {nus}")
        nud = nus.pop()
        check(brute == nud, f"Thm 2.1: brute {brute} vs nu_d {nud} (p={p},n={n},r={r},d={d})")
        if r == d + 1:
            f6 = max(sum(c[i][j] for j in range(r) if j != i) for i in range(r))
            check(f6 == nud, f"formula (6): {f6} vs {nud}")
        # Proposition 2.4 / Corollary 2.5 (keep point counts small)
        vf = vp(factorial(d), p)
        N = nud + vf + 1
        if (p ** N) ** (n - 1) * r <= 4000:
            D, _ = Delta(hyps, n, d, p, N)
            check(max(nud, vf) <= D <= nud + vf,
                  f"Prop 2.4: {max(nud, vf)} <= {D} <= {nud + vf}")
            if d < p:
                check(D == nud, f"Cor 2.5: Delta {D} = nu_d {nud}")


def test_theorem31(rng, trials, in_range=True):
    label = "Theorem 3.1" if in_range else "Remark 3.3 (d < p)"
    print(label)
    stats = {0: 0, 1: 0}
    done = 0
    while done < trials:
        p = rng.choice([2, 3, 5]) if in_range else rng.choice([3, 5, 7])
        n = rng.choice([2, 2, 2, 3]) if p <= 3 else 2
        if in_range:
            d = rng.randint(p, 2 * p - 1)
        else:
            d = rng.randint(1, p - 1)
        if n == 3 and d > 4:
            continue
        smax = 2 if p <= 3 else 1
        arr = random_paired(rng, n, p, d, smax)
        if arr is None:
            continue
        pairs, singles = arr
        hyps = hyperplanes_of(pairs, singles, p)
        pr = predict(pairs, singles, p)
        S = pr["S"]
        N = S + 2
        if (p ** N) ** (n - 1) * len(hyps) > 30000:
            continue
        done += 1
        rows, mons = value_matrix(hyps, n, d, p, N)
        vals = elementary_valuations(rows, len(mons), p, N)
        brute = max(vals)
        if in_range:
            stats[pr["eps"]] += 1
            check(brute == pr["Delta"],
                  f"Thm 3.1: brute {brute} vs S+eps {pr['Delta']} (p={p},n={n},d={d},S={S},q={pr['q']})")
            dimred = sum(1 for v in vals if v >= S + 1)
            check(dimred == len(pr["kernel"]),
                  f"Thm 3.1 classification: dim {dimred} vs dim ker E_W {len(pr['kernel'])}")
            for kv in pr["kernel"]:
                P = lifted_extremizer(pairs, singles, p, kv, pr["kernel_mons"])
                mod = p ** N
                mv = min(vp(peval(P, z, mod), p, N) for h in hyps for z in hyperplane_points(h, p, N))
                check(mv >= S + 1, f"Thm 3.1 lift: T*R has value valuation {mv} >= {S+1}")
        else:
            check(pr["eps"] == 0, f"Remark 3.3: E_W injective for d={d}<p={p}")
            check(brute == S, f"Remark 3.3: Delta = S ({brute} vs {S})")
    if in_range:
        print(f"  cases with eps=0: {stats[0]}, eps=1: {stats[1]}")


def test_snf_crosscheck(rng, trials):
    """Check the Smith-form computation of Delta_d against exhaustive search
    over all coefficient vectors modulo p^N (tiny cases only)."""
    from itertools import product as iproduct
    print("Smith form vs exhaustive enumeration")
    for _ in range(trials):
        p, d, N = rng.choice([(2, 1, 3), (2, 2, 2), (3, 1, 2), (2, 2, 3)])
        r = rng.randint(d + 1, d + 3)
        hyps = random_clustered(rng, 2, p, r, depth=2)
        D, _ = Delta(hyps, 2, d, p, N)
        rows, mons = value_matrix(hyps, 2, d, p, N)
        mod = p ** N
        best = 0
        for c in iproduct(range(mod), repeat=len(mons)):
            if all(x % p == 0 for x in c):
                continue  # not primitive
            m = N
            for row in rows:
                val = sum(a * b for a, b in zip(row, c)) % mod
                m = min(m, vp(val, p, N))
                if m <= best:
                    break
            best = max(best, m)
            if best == N:
                break
        check(best == D, f"SNF crosscheck: exhaustive {best} vs SNF {D} (p={p},d={d},N={N})")


def beta(nus, M):
    return min(max(j, M - nus[j]) for j in range(len(nus)))


def test_theorem51(rng, trials):
    print("Theorem 5.1")
    for _ in range(trials):
        p = rng.choice([3, 5, 7])
        n = 2
        r = rng.randint(2, 5)
        d = rng.randint(0, min(p - 1, r - 1, 3))
        hyps = random_clustered(rng, n, p, r, depth=2)
        nus, used, _ = greedy_nu(hyps, d, p)
        M = rng.randint(1, 4)
        if p ** M * r > 6000:
            M = 2
        K = 4 * (M + d) + 6
        rows, mons = value_matrix(hyps, n, d, p, M)
        # scale columns: c_alpha = p^{|alpha|} c'_alpha  (lattice T_d)
        scaled = [[x * p ** sum(e) for x, e in zip(row, mons)] for row in rows]
        vals, cols = elementary_valuations(scaled, len(mons), p, K, track_columns=True)
        best = None
        for v, b in zip(vals, cols):
            y = p ** max(0, M - v)
            vec = [y * bi * p ** sum(e) for bi, e in zip(b, mons)]
            c = min(vp(x % p ** K, p, K) for x in vec)
            best = c if best is None else min(best, c)
        bd = beta(nus, M)
        check(best == bd, f"Thm 5.1: min content {best} vs beta_d(M) {bd} (p={p},r={r},d={d},M={M})")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    seed = int(args[0]) if args else 2026
    quick = "--quick" in sys.argv
    rng = random.Random(seed)
    scale = 1 if quick else 4
    test_snf_crosscheck(rng, 3 * scale)
    test_theorem21(rng, 25 * scale)
    test_theorem31(rng, 25 * scale, in_range=True)
    test_theorem31(rng, 10 * scale, in_range=False)
    test_theorem51(rng, 20 * scale)
    print()
    for k, v in sorted(COUNT.items()):
        print(f"  {v:5d} checks  {k}")
    print("ALL GENERAL CHECKS PASSED" if not FAIL else f"{len(FAIL)} FAILURES")
    sys.exit(1 if FAIL else 0)
