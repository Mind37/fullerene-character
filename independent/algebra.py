"""Exact algebra for the C60 pair G, H (see the paper). Standard library only; reads graphs.json from
reconstruct.py and shares no code with the pilot.

1. Characteristic polynomials of B = 18A + bD (b = 6, 7) by exact integer determinants det(xI - B) at x = 0..32
   (Bareiss) and Lagrange interpolation; power sums p_k = tr B^k by Newton's identities; cross-checked against
   tr B^k from dense integer matrix powers. Then the character difference at alpha = 9/10, beta = b/20:
       S_N = sum_{k<=N} p_k / (20^k k!),  0 <= tr e^M - S_N <= 32 R^{N+1} / (N+1)! / (1 - R/(N+2)),  R = 6(18+b)/20,
   and the signs of the two intervals (exact rationals).
2. Theorem B / Corollary C: the bivariate polynomial P(x, t) = det(xI - A - tD) for G and H, exactly (interpolation
   in x and t), the difference Q = P_G - P_H = sum_j c_j(t) x^j, and the gcd over Q of the c_j. If the gcd is a
   nonzero constant, no complex t makes A + tD cospectral for G and H; by Lindemann-Weierstrass, at every
   parameter pair where ch_{alpha,beta}(G) = ch_{alpha,beta}(H), alpha or beta is transcendental.
3. The first trace moments: tr((aA + bD)^k) as homogeneous polynomials in (a, b), and the lowest k at which G and H
   differ.
Usage: python3 algebra.py
"""
import json
import os
from fractions import Fraction as Fr
from math import factorial

HERE = os.path.dirname(os.path.abspath(__file__))
n = 32


def load():
    data = json.load(open(os.path.join(HERE, "graphs.json")))
    out = {}
    for name in ("G", "H"):
        A = [[0] * n for _ in range(n)]
        for i, j in data[name]["edges"]:
            A[i][j] = A[j][i] = 1
        D = [sum(r) for r in A]
        out[name] = (A, D)
    return out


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


def interpolate(xs, ys):
    """Coefficients (low to high) of the polynomial through (xs, ys), exact."""
    m = len(xs)
    coeffs = [Fr(0)] * m
    for i in range(m):
        basis = [Fr(1)]
        denom = Fr(1)
        for j in range(m):
            if j == i:
                continue
            basis = [Fr(0)] + basis  # multiply by x
            for k in range(len(basis) - 1):
                basis[k] -= xs[j] * basis[k + 1]
            denom *= xs[i] - xs[j]
        for k in range(m):
            coeffs[k] += ys[i] * basis[k] / denom
    return coeffs


def charpoly(B):
    """det(xI - B), coefficients low to high, exact integers."""
    xs = list(range(n + 1))
    ys = [det([[(x if i == j else 0) - B[i][j] for j in range(n)] for i in range(n)]) for x in xs]
    c = interpolate(xs, ys)
    assert all(v.denominator == 1 for v in c) and c[n] == 1
    return [int(v) for v in c]


def newton_power_sums(c, K):
    """p_k = sum of k-th powers of the roots of x^n + c_{n-1} x^{n-1} + ... + c_0, for k = 0..K."""
    e = [Fr(1)] + [Fr((-1) ** k * c[n - k]) for k in range(1, n + 1)]  # elementary symmetric functions
    p = [Fr(n)]
    for k in range(1, K + 1):
        s = Fr(0)
        for i in range(1, min(k, n) + 1):
            s += (-1) ** (i - 1) * e[i] * (p[k - i] if k - i > 0 else 0)
        if k <= n:
            s += (-1) ** (k - 1) * k * e[k]
        else:
            s = sum((-1) ** (i - 1) * e[i] * p[k - i] for i in range(1, n + 1))
        p.append(s)
    return [int(x) for x in p]


def matmul(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(n) if X[i][k]) for j in range(n)] for i in range(n)]


def traces_by_powers(B, K):
    P = [[int(i == j) for j in range(n)] for i in range(n)]
    out = [n]
    for _ in range(K):
        P = matmul(P, B)
        out.append(sum(P[i][i] for i in range(n)))
    return out


def part1(graphs):
    print("Part 1: character difference at alpha = 9/10 from characteristic polynomials")
    N = 32
    signs = {}
    for b in (6, 7):
        S, E = {}, None
        for name, (A, D) in graphs.items():
            B = [[18 * A[i][j] + (b * D[i] if i == j else 0) for j in range(n)] for i in range(n)]
            p = newton_power_sums(charpoly(B), N)
            assert p == traces_by_powers(B, N), "Newton power sums disagree with matrix powers"
            S[name] = sum(Fr(p[k], 20 ** k * factorial(k)) for k in range(N + 1))
            R = Fr(6 * (18 + b), 20)
            E = 32 * R ** (N + 1) / factorial(N + 1) / (1 - R / (N + 2))
        lo, hi = S["G"] - S["H"] - E, S["G"] - S["H"] + E
        sign = -1 if hi < 0 else (1 if lo > 0 else 0)
        signs[b] = sign
        print(f"  beta = {b}/20: difference in [{float(lo):.10f}, {float(hi):.10f}], sign {sign:+d} "
              f"(traces through k = {N} from char. polynomials agree with matrix powers)")
    assert signs == {6: -1, 7: 1}
    print("  opposite strict signs: equality for some beta in (3/10, 7/20) at alpha = 9/10")


def poly_trim(p):
    while p and p[-1] == 0:
        p = p[:-1]
    return p


def poly_divmod(a, b):
    a = [Fr(x) for x in a]
    q = [Fr(0)] * max(len(a) - len(b) + 1, 1)
    while len(poly_trim(a)) >= len(b):
        a = poly_trim(a)
        k = len(a) - len(b)
        f = a[-1] / b[-1]
        q[k] = f
        for i in range(len(b)):
            a[k + i] -= f * b[i]
    return q, poly_trim(a)


def poly_gcd(a, b):
    a, b = poly_trim([Fr(x) for x in a]), poly_trim([Fr(x) for x in b])
    while b:
        _, r = poly_divmod(a, b)
        a, b = b, r
    return [x / a[-1] for x in a] if a else a


def part2(graphs):
    print("Part 2: P(x, t) = det(xI - A - tD) for G and H")
    ts = list(range(n + 1))
    P = {}
    for name, (A, D) in graphs.items():
        # for integer t, A + tD is an integer matrix
        rows = []
        for t in ts:
            B = [[A[i][j] + (t * D[i] if i == j else 0) for j in range(n)] for i in range(n)]
            rows.append(charpoly(B))  # coefficients in x for this t
        # interpolate each x-coefficient in t
        P[name] = [interpolate(ts, [rows[k][j] for k in range(len(ts))]) for j in range(n + 1)]
    Q = [[P["G"][j][k] - P["H"][j][k] for k in range(n + 1)] for j in range(n + 1)]
    nonzero = [poly_trim(c) for c in Q if poly_trim(c)]
    print(f"  P_G - P_H has {len(nonzero)} nonzero coefficients c_j(t) (of x^j); degrees "
          f"{sorted(set(len(c) - 1 for c in nonzero))}")
    g = nonzero[0]
    for c in nonzero[1:]:
        g = poly_gcd(g, c)
        if len(g) == 1:
            break
    print(f"  gcd of the c_j(t) over Q: degree {len(g) - 1} {'(constant)' if len(g) == 1 else g}")
    # also at t = 0 (adjacency only)
    adj_same = all(c[0] == 0 for c in Q)
    print(f"  adjacency-cospectral (t = 0): {adj_same}")
    return len(g) == 1


def part3(graphs):
    print("Part 3: trace moments tr((aA + bD)^k) as polynomials in a, b")
    K = 10
    first = None
    for k in range(1, K + 1):
        coeffs = {}
        for name, (A, D) in graphs.items():
            # coefficient of a^i b^(k-i): sum over words; compute via polynomial-matrix powers in s = b/a:
            # tr((A + sD)^k) for s = 0..k, then interpolate in s
            vals = []
            for s in range(k + 1):
                B = [[A[i][j] + (s * D[i] if i == j else 0) for j in range(n)] for i in range(n)]
                vals.append(traces_by_powers(B, k)[k])
            coeffs[name] = [int(c) for c in interpolate(list(range(k + 1)), vals)]  # coeff of s^m = a^(k-m) b^m
        diff = [g - h for g, h in zip(coeffs["G"], coeffs["H"])]
        if any(diff) and first is None:
            first = (k, diff)
        print(f"  k = {k}: G - H coefficients of a^(k-m) b^m, m = 0..k: {diff}")
    return first


def main():
    graphs = load()
    part1(graphs)
    coprime = part2(graphs)
    first = part3(graphs)
    print()
    print("Corollary C holds for this pair" if coprime else "Corollary C fails: there is a common t")
    if first:
        k, d = first
        print(f"lowest differing moment: k = {k}, G - H = {d} (coefficients of a^(k-m) b^m)")


if __name__ == "__main__":
    main()
