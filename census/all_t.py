"""Every positive t at which two same-size dual fullerenes are cospectral for A + tD, through C_60 (plan02.md,
section 5; evaluation01.md option 1). Written independently of evaluation01's check_positive_ratios.py.

Shift: M(t) = A + t(D - 6I) = A - t*P (P = indicator of the 12 pentagons); shifting by -6tI moves every eigenvalue by
the same amount, so cospectrality for A + tD and for M(t) agree. For N x N matrices, cospectral <=> tr M^k equal
for k = 1..N (Newton's identities). Let tau_k(t) = tr M(t)^k, an integer polynomial of degree <= k, and for a pair
(G, H) let p_k = tau_k^G - tau_k^H. The pair is cospectral for A + tD at t > 0 iff t is a common root of p_1..p_N.

For each pair, g_k = gcd(p_1, ..., p_k) is accumulated; the pair is EXCLUDED at the first k where g_k has no
positive real root (Descartes' rule first, an exact Sturm count when Descartes is inconclusive). Pairs never
excluded up to k = N are cospectral at the positive roots of g_N; they are reported with g_N.

tau_k for k <= 12 come from int64 matrix powers at t = 0..12 (entries bounded by (6 + 12)^12 < 2^63, asserted) and
exact interpolation; higher k (only for survivors) from exact Python integer powers.
Usage: python3 all_t.py N_ATOMS [N_ATOMS ...]   (reads isomers_C<n>.txt from spiral_gen.py, or isomers_C<n>.txt.gz)
"""
import gzip
import os
import sys
from fractions import Fraction as Fr
from itertools import combinations
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KFAST = 12


def load(n):
    out = []
    path = os.path.join(HERE, f"isomers_C{n}.txt")
    fh = open(path) if os.path.exists(path) else gzip.open(path + ".gz", "rt")
    for line in fh:
        tris = [tuple(map(int, t.split(","))) for t in line.split()]
        N = 1 + max(max(t) for t in tris)
        A = np.zeros((N, N), dtype=np.int64)
        for a, b, c in tris:
            for u, v in ((a, b), (b, c), (c, a)):
                A[u, v] = A[v, u] = 1
        out.append(A)
    return out


def interpolate_int(xs, ys):
    m = len(xs)
    coeffs = [Fr(0)] * m
    for i in range(m):
        basis, denom = [Fr(1)], Fr(1)
        for j in range(m):
            if j == i:
                continue
            basis = [Fr(0)] + basis
            for k in range(len(basis) - 1):
                basis[k] -= xs[j] * basis[k + 1]
            denom *= xs[i] - xs[j]
        for k in range(m):
            coeffs[k] += ys[i] * basis[k] / denom
    assert all(c.denominator == 1 for c in coeffs)
    return [int(c) for c in coeffs]


def tau_fast(A):
    """[tau_1, ..., tau_KFAST] as integer coefficient lists (low to high)."""
    N = A.shape[0]
    P = np.diag((A.sum(axis=1) == 5).astype(np.int64))
    vals = np.zeros((KFAST + 1, KFAST + 1), dtype=object)  # vals[t][k]
    for t in range(KFAST + 1):
        M = A - t * P
        Pw = np.identity(N, dtype=np.int64)
        for k in range(1, KFAST + 1):
            Pw = Pw @ M
            assert np.abs(Pw).max() < 2 ** 62
            vals[t][k] = int(np.trace(Pw))
    return [interpolate_int(list(range(k + 1)), [vals[t][k] for t in range(k + 1)]) for k in range(1, KFAST + 1)]


def tau_exact(A, k):
    """tau_k exactly with Python integers (for k > KFAST)."""
    N = A.shape[0]
    P = [int(A[i].sum() == 5) for i in range(N)]
    Al = A.tolist()
    vals = []
    for t in range(k + 1):
        M = [[Al[i][j] - (t * P[i] if i == j else 0) for j in range(N)] for i in range(N)]
        Pw = [[int(i == j) for j in range(N)] for i in range(N)]
        for _ in range(k):
            Pw = [[sum(Pw[i][l] * M[l][j] for l in range(N) if Pw[i][l]) for j in range(N)] for i in range(N)]
        vals.append(sum(Pw[i][i] for i in range(N)))
    return interpolate_int(list(range(k + 1)), vals)


# ---- exact polynomial arithmetic over Z / Q (coefficient lists, low to high) ----

def trim(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p


def pgcd(a, b):
    a, b = trim([Fr(x) for x in a]), trim([Fr(x) for x in b])
    while b:
        while len(a) >= len(b) and a:
            f = a[-1] / b[-1]
            s = len(a) - len(b)
            for i in range(len(b)):
                a[s + i] -= f * b[i]
            a = trim(a)
        a, b = b, a
    if not a:
        return []
    lead = a[-1]
    a = [x / lead for x in a]
    # clear denominators to an integer primitive polynomial
    from math import lcm, gcd
    L = 1
    for x in a:
        L = lcm(L, x.denominator)
    ints = [int(x * L) for x in a]
    G = 0
    for x in ints:
        G = gcd(G, x)
    return [x // G for x in ints]


def descartes(p):
    s = [x for x in p if x != 0]
    return sum(1 for i in range(len(s) - 1) if (s[i] > 0) != (s[i + 1] > 0))


def positive_roots(p):
    """Number of distinct positive real roots of p (exact Sturm count on (0, inf))."""
    p = trim(p)
    if len(p) <= 1:
        return 0
    if descartes(p) == 0:
        return 0
    seq = [[Fr(x) for x in p], [Fr(i * p[i]) for i in range(1, len(p))]]
    while len(trim(seq[-1])) > 1 or (len(trim(seq[-1])) == 1 and False):
        a, b = trim(seq[-2]), trim(seq[-1])
        if not b:
            break
        r = list(a)
        while len(r) >= len(b) and r:
            f = r[-1] / b[-1]
            s = len(r) - len(b)
            for i in range(len(b)):
                r[s + i] -= f * b[i]
            r = trim(r)
        if not r:
            break
        seq.append([-x for x in r])
        if len(r) == 1:
            break

    def changes(vals):
        v = [x for x in vals if x != 0]
        return sum(1 for i in range(len(v) - 1) if (v[i] > 0) != (v[i + 1] > 0))
    at0 = []
    for q in seq:
        q = trim(q)
        # value at 0+: first nonzero coefficient sign (low order)
        nz = next((x for x in q if x != 0), 0)
        at0.append(nz)
    at_inf = [trim(q)[-1] if trim(q) else 0 for q in seq]
    return changes(at0) - changes(at_inf)


def classify_size(n):
    graphs = load(n)
    N = graphs[0].shape[0]
    taus = [tau_fast(A) for A in graphs]
    excluded_at = {}
    survivors = []
    for i, j in combinations(range(len(graphs)), 2):
        g = None
        done = False
        for k in range(1, KFAST + 1):
            p = trim([a - b for a, b in zip(taus[i][k - 1], taus[j][k - 1])])
            if not p:
                continue
            g = p if g is None else pgcd(g, p)
            if positive_roots(g) == 0:
                excluded_at[k] = excluded_at.get(k, 0) + 1
                done = True
                break
        if not done:
            survivors.append((i, j, g))
    final = []
    for i, j, g in survivors:  # continue to k = N exactly
        excluded = False
        for k in range(KFAST + 1, N + 1):
            p = trim([a - b for a, b in zip(tau_exact(graphs[i], k), tau_exact(graphs[j], k))])
            if not p:
                continue
            g = p if g is None else pgcd(g, p)
            if positive_roots(g) == 0:
                excluded_at[k] = excluded_at.get(k, 0) + 1
                excluded = True
                break
        if not excluded:
            final.append((i, j, g))
    pairs = len(graphs) * (len(graphs) - 1) // 2
    return n, len(graphs), pairs, excluded_at, final


def main():
    sizes = [int(a) for a in sys.argv[1:]]
    tot_pairs, tot_excl, all_final = 0, {}, []
    with Pool() as pool:
        for n, m, pairs, excl, final in pool.imap(classify_size, sizes):
            tot_pairs += pairs
            for k, c in excl.items():
                tot_excl[k] = tot_excl.get(k, 0) + c
            all_final += [(n, i, j, g) for i, j, g in final]
            print(f"C{n}: {m} isomers, {pairs} pairs, excluded {sum(excl.values())} "
                  f"(by order: {dict(sorted(excl.items()))}), surviving {len(final)}"
                  + (f": {[(i, j, g) for i, j, g in final]}" if final else ""), flush=True)
    print(f"\nTotal: {tot_pairs} same-size pairs; excluded {sum(tot_excl.values())}; by the order k that first "
          f"excludes: {dict(sorted(tot_excl.items()))}")
    print(f"Surviving pairs (cospectral at the positive roots of g): {all_final}")


if __name__ == "__main__":
    main()
