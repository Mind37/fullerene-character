"""Verify a cospectral pair of dual fullerenes found by cospectral.py (see the paper).
Checks, independently of the census code paths:
1. each dual is a simple sphere triangulation with degrees 5 (x12) and 6, and its dual is a 3-connected cubic graph
   (a fullerene);
2. non-isomorphism, certified by a walk count tr(A^k) that differs;
3. exact equality of det(xI - (qA + pD)) as integer polynomials (interpolated exactly), t = p/q;
4. numerically: ch_{alpha,beta} for both at points on the ray beta = t*alpha and off it (eigenvalues by numpy).
Usage: python3 verify_pair.py N_ATOMS I J P Q"""
import sys, os, json
from fractions import Fraction as Fr
from itertools import combinations
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "independent"))
from algebra import interpolate, det
import numpy as np

n_atoms, i, j, p, q = map(int, sys.argv[1:6])
lines = open(f"isomers_C{n_atoms}.txt").read().splitlines()

def graph(line):
    tris = [tuple(map(int, t.split(","))) for t in line.split()]
    N = 1 + max(max(t) for t in tris)
    A = [[0] * N for _ in range(N)]
    for a, b, c in tris:
        for u, v in ((a, b), (b, c), (c, a)):
            A[u][v] = A[v][u] = 1
    return tris, A

def check_fullerene_dual(tris, A):
    N = len(A)
    E = {frozenset((u, v)) for u in range(N) for v in range(N) if A[u][v]}
    F = [frozenset(t) for t in tris]
    assert len(set(F)) == len(F) == 2 * N - 4 and len(E) == 3 * N - 6
    assert all(sum(1 for f in F if e <= f) == 2 for e in E)
    assert sorted(sum(r) for r in A) == [5] * 12 + [6] * (N - 12)
    # dual: cubic, 3-connected
    adj = {a: [b for b in range(len(F)) if b != a and len(F[a] & F[b]) == 2] for a in range(len(F))}
    assert all(len(v) == 3 for v in adj.values())
    def conn(removed):
        vs = [v for v in adj if v not in removed]
        seen, st = {vs[0]}, [vs[0]]
        while st:
            u = st.pop()
            for w in adj[u]:
                if w not in removed and w not in seen:
                    seen.add(w); st.append(w)
        return len(seen) == len(vs)
    assert all(conn({x, y}) for x, y in combinations(adj, 2))
    pent = sum(1 for e in E if all(sum(A[v]) == 5 for v in e))
    return pent

def tr_powers(A, K):
    M = np.array(A, dtype=object); P = np.identity(len(A), dtype=object); out = []
    for _ in range(K):
        P = P.dot(M); out.append(int(sum(P[k][k] for k in range(len(A)))))
    return out

(t1, A1), (t2, A2) = graph(lines[i]), graph(lines[j])
N = len(A1)
print(f"C{n_atoms}, isomers {i} and {j}: dual on {N} vertices")
print("  fullerene duals; pentagon-pentagon adjacencies:", check_fullerene_dual(t1, A1), check_fullerene_dual(t2, A2))
w1, w2 = tr_powers(A1, 12), tr_powers(A2, 12)
k = next((k for k in range(12) if w1[k] != w2[k]), None)
print(f"  non-isomorphic: tr(A^{k+1}) = {w1[k]} vs {w2[k]}" if k is not None else "  tr(A^k) equal for k <= 12")
def poly(A, p, q):
    D = [sum(r) for r in A]
    M = [[q * A[a][b] + (p * D[a] if a == b else 0) for b in range(N)] for a in range(N)]
    vals = [det([[(x if a == b else 0) - M[a][b] for b in range(N)] for a in range(N)]) for x in range(N + 1)]
    c = interpolate(list(range(N + 1)), vals)
    assert all(v.denominator == 1 for v in c)
    return [int(v) for v in c]
P1_, P2_ = poly(A1, p, q), poly(A2, p, q)
print(f"  det(xI - ({q}A + {p}D)) equal as integer polynomials: {P1_ == P2_}")
print("   coefficients (low to high):", P1_)
def ch(A, al, be):
    D = np.diag([sum(r) for r in A]); M = al * np.array(A, float) + be * D
    return float(np.sum(np.exp(np.linalg.eigvalsh(M))))
for al in (0.5, 0.3, 0.9):
    be = al * p / q
    if 0 < be < 1:
        print(f"  on the ray: alpha={al}, beta={be:.4f}: ch = {ch(A1, al, be):.12f} vs {ch(A2, al, be):.12f}")
for al, be in ((0.5, 0.25), (0.5, 0.4), (0.9, 0.3)):
    print(f"  off the ray: alpha={al}, beta={be}: ch = {ch(A1, al, be):.12f} vs {ch(A2, al, be):.12f}")
json.dump({"n": n_atoms, "isomers": [i, j], "t": f"{p}/{q}", "triangles": [lines[i], lines[j]]},
          open(f"pair_C{n_atoms}_{i}_{j}_t{p}-{q}.json", "w"), indent=1)
