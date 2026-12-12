"""Cospectrality census for dual fullerenes (the papersection 5; Question D).

For each isomer of C_n (from spiral_gen.py) build the dual's adjacency matrix A and degree matrix D. For each t = p/q
in T, A + tD is cospectral for two duals iff the integer matrices qA + pD are, so fingerprint each dual by the
characteristic polynomial of qA + pD modulo a large prime (Hessenberg reduction, O(N^3)). Duals with equal
fingerprints are candidates; each candidate group is confirmed with exact integer characteristic polynomials
(Bareiss determinants at N+1 points and interpolation).

For every confirmed cospectral pair at some t, also test whether the pair is cospectral for A + tD for ALL t
(generalized cospectral): P(x, t) = det(xI - A - tD) has degree <= N in t, so equality at 40 random t modulo two
primes means equal polynomials up to a negligible chance of an accidental collision; such pairs are then confirmed
exactly at N+1 integer values of t.

By Theorem B (independent/RESULTS.md), a pair cospectral for A + tD with t = beta/alpha refutes Conjecture 3 at
every algebraic parameter pair on that ray; t = 1/2 is the authors' preferred (1/2, 1/4).
Usage: python3 cospectral.py N_ATOMS [N_ATOMS ...]
"""
import os
import random
import sys
from fractions import Fraction as Fr
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
P1, P2 = 2_147_483_647, 2_305_843_009_213_693_951  # primes 2^31 - 1 and 2^61 - 1
T = [Fr(0), Fr(1, 2), Fr(1), Fr(1, 4), Fr(2), Fr(1, 3), Fr(3)]


def load(n):
    graphs = []
    for line in open(os.path.join(HERE, f"isomers_C{n}.txt")):
        tris = [tuple(map(int, t.split(","))) for t in line.split()]
        N = 1 + max(max(t) for t in tris)
        A = [[0] * N for _ in range(N)]
        for a, b, c in tris:
            for u, v in ((a, b), (b, c), (c, a)):
                A[u][v] = A[v][u] = 1
        graphs.append((A, [sum(r) for r in A]))
    return graphs


def int_matrix(A, D, t):
    p, q = t.numerator, t.denominator
    N = len(A)
    return [[q * A[i][j] + (p * D[i] if i == j else 0) for j in range(N)] for i in range(N)]


def charpoly_mod(M, P):
    """Characteristic polynomial of M modulo prime P (Hessenberg reduction), coefficients low to high."""
    N = len(M)
    H = [[x % P for x in row] for row in M]
    for m in range(1, N - 1):
        piv = next((i for i in range(m, N) if H[i][m - 1]), None)
        if piv is None:
            continue
        if piv != m:
            H[m], H[piv] = H[piv], H[m]
            for r in range(N):
                H[r][m], H[r][piv] = H[r][piv], H[r][m]
        inv = pow(H[m][m - 1], P - 2, P)
        for i in range(m + 1, N):
            u = H[i][m - 1] * inv % P
            if u:
                for j in range(N):
                    H[i][j] = (H[i][j] - u * H[m][j]) % P
                for r in range(N):
                    H[r][m] = (H[r][m] + u * H[r][i]) % P
    # characteristic polynomial of upper Hessenberg H
    polys = [[1]]  # p_0 = 1
    for k in range(1, N + 1):
        # p_k = (x - h_kk) p_{k-1} - sum_{i<k} h_ik * prod_{j=i+1..k} h_{j,j-1} * p_{i-1}
        prev = polys[k - 1]
        pk = [0] + prev[:]  # x * p_{k-1}
        hkk = H[k - 1][k - 1]
        for i in range(len(prev)):
            pk[i] = (pk[i] - hkk * prev[i]) % P
        prod = 1
        for i in range(k - 1, 0, -1):
            prod = prod * H[i][i - 1] % P
            c = H[i - 1][k - 1] * prod % P
            if c:
                q = polys[i - 1]
                for j in range(len(q)):
                    pk[j] = (pk[j] - c * q[j]) % P
        polys.append(pk)
    return tuple(polys[N])


def det(M):
    M = [list(r) for r in M]
    m, sign, prev = len(M), 1, 1
    for c in range(m):
        p = next((r for r in range(c, m) if M[r][c] != 0), None)
        if p is None:
            return 0
        if p != c:
            M[c], M[p] = M[p], M[c]
            sign = -sign
        for r in range(c + 1, m):
            for j in range(c + 1, m):
                M[r][j] = (M[r][j] * M[c][c] - M[r][c] * M[c][j]) // prev
        prev = M[c][c]
    return sign * M[-1][-1]


def charpoly_exact_values(M):
    """det(xI - M) at x = 0..N (exact); equal value lists <=> equal characteristic polynomials."""
    N = len(M)
    return tuple(det([[(x if i == j else 0) - M[i][j] for j in range(N)] for i in range(N)]) for x in range(N + 1))


def generalized_cospectral(g, h, trials=40):
    (A1, D1), (A2, D2) = g, h
    rng = random.Random(1)
    for P in (P1, P2):
        for _ in range(trials):
            t = rng.randrange(P)
            m1 = [[(A1[i][j] + (t * D1[i] if i == j else 0)) % P for j in range(len(A1))] for i in range(len(A1))]
            m2 = [[(A2[i][j] + (t * D2[i] if i == j else 0)) % P for j in range(len(A2))] for i in range(len(A2))]
            if charpoly_mod(m1, P) != charpoly_mod(m2, P):
                return False
    return True


def generalized_exact(g, h):
    (A1, D1), (A2, D2) = g, h
    N = len(A1)
    for t in range(N + 1):
        if charpoly_exact_values(int_matrix(A1, D1, Fr(t))) != charpoly_exact_values(int_matrix(A2, D2, Fr(t))):
            return False
    return True


def census(n):
    graphs = load(n)
    print(f"C{n}: {len(graphs)} isomers (dual on {len(graphs[0][0])} vertices)", flush=True)
    pairs_by_t = {}
    for t in T:
        groups = {}
        for idx, (A, D) in enumerate(graphs):
            groups.setdefault(charpoly_mod(int_matrix(A, D, t), P1), []).append(idx)
        confirmed = []
        for members in groups.values():
            if len(members) < 2:
                continue
            exact = {}
            for idx in members:
                A, D = graphs[idx]
                exact.setdefault(charpoly_exact_values(int_matrix(A, D, t)), []).append(idx)
            for cls in exact.values():
                confirmed += list(combinations(cls, 2))
        pairs_by_t[t] = confirmed
        print(f"  t = {t}: {len(confirmed)} cospectral pairs" + (f", e.g. isomers {confirmed[:4]}" if confirmed else ""),
              flush=True)
    candidates = sorted({p for ps in pairs_by_t.values() for p in ps})
    general = [p for p in candidates if generalized_cospectral(graphs[p[0]], graphs[p[1]])]
    general = [p for p in general if generalized_exact(graphs[p[0]], graphs[p[1]])]
    print(f"  cospectral for A + tD for every t (confirmed exactly): {len(general)}"
          + (f" {general[:6]}" if general else ""), flush=True)
    return pairs_by_t, general


def main():
    for arg in sys.argv[1:]:
        census(int(arg))


if __name__ == "__main__":
    main()
