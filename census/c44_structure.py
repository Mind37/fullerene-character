"""Why are the C44 duals 71 and 79 cospectral for Q = A + D? (paper, Section 4)

1. Automorphism groups (from the planar rotation system: an automorphism maps a directed edge and orientation to
   another with the same BFS code), and the shapes of the pentagon clusters.
2. Walk-matrix test: for a vector v, W(Q, v) = [v, Qv, ..., Q^{N-1}v]. If v1^T Q1^k v1 = v2^T Q2^k v2 for all k and
   W1 = W(Q1, v1), W2 = W(Q2, v2) are invertible, then S = W1 W2^{-1} is rational, orthogonal, and Q1 S = S Q2,
   S v2 = v1 (Wang-Xu style). Tried with v = all-ones, v = pentagon indicator, v = hexagon indicator.
3. The structure of S: denominators (level), zero pattern, and whether it is a direct sum of a permutation and a
   small block (a switching).
Usage: python3 c44_structure.py
"""
import json
import os
import sys
from fractions import Fraction as Fr
from math import lcm

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from spiral_gen import orient, rotation, bfs_code


def load():
    d = json.load(open(os.path.join(HERE, "pair_C44_71_79_t1-1.json")))
    out = []
    for line in d["triangles"]:
        tris = [tuple(map(int, t.split(","))) for t in line.split()]
        N = 1 + max(max(t) for t in tris)
        A = [[0] * N for _ in range(N)]
        for a, b, c in tris:
            for u, v in ((a, b), (b, c), (c, a)):
                A[u][v] = A[v][u] = 1
        out.append((tris, A))
    return out


def automorphisms(tris, N):
    rot = rotation(orient(tris), N)
    ref = bfs_code(rot, 0, rot[0][0], False)
    count, orientation_preserving = 0, 0
    for u in range(N):
        for v in rot[u]:
            for mirror in (False, True):
                if bfs_code(rot, u, v, mirror) == ref:
                    count += 1
                    orientation_preserving += not mirror
    return count, orientation_preserving


def cluster_shapes(A):
    N = len(A)
    P = [v for v in range(N) if sum(A[v]) == 5]
    comp = {v: v for v in P}

    def f(x):
        while comp[x] != x:
            x = comp[x]
        return x
    for u in P:
        for v in P:
            if u < v and A[u][v]:
                comp[f(u)] = f(v)
    groups = {}
    for v in P:
        groups.setdefault(f(v), []).append(v)
    shapes = []
    for g in groups.values():
        degs = sorted(sum(A[u][w] for w in g) for u in g)
        e = sum(degs) // 2
        name = {(1, 0): "K1", (2, 1): "K2", (3, 3): "C3", (3, 2): "P3"}.get((len(g), e))
        if len(g) == 4 and e == 3:
            name = "P4" if degs == [1, 1, 2, 2] else "K1,3"
        shapes.append(name or f"{len(g)}v{e}e")
    return sorted(shapes)


def matvec(M, v):
    return [sum(M[i][j] * v[j] for j in range(len(v))) for i in range(len(M))]


def krylov(Q, v):
    cols = [v]
    for _ in range(len(Q) - 1):
        cols.append(matvec(Q, cols[-1]))
    return [[cols[j][i] for j in range(len(Q))] for i in range(len(Q))]  # columns = Q^j v


def inverse(M):
    n = len(M)
    A = [[Fr(x) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next((r for r in range(c, n) if A[r][c] != 0), None)
        if p is None:
            return None
        A[c], A[p] = A[p], A[c]
        piv = A[c][c]
        A[c] = [x / piv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]
                A[r] = [a - f * b for a, b in zip(A[r], A[c])]
    return [row[n:] for row in A]


def mul(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(len(Y))) for j in range(len(Y[0]))] for i in range(len(X))]


def main():
    (t1, A1), (t2, A2) = load()
    N = len(A1)
    Q1 = [[A1[i][j] + (sum(A1[i]) if i == j else 0) for j in range(N)] for i in range(N)]
    Q2 = [[A2[i][j] + (sum(A2[i]) if i == j else 0) for j in range(N)] for i in range(N)]
    for name, t, A in (("71", t1, A1), ("79", t2, A2)):
        aut, rot_aut = automorphisms(t, N)
        print(f"isomer {name}: |Aut| = {aut} (orientation-preserving {rot_aut}); pentagon clusters {cluster_shapes(A)}")

    vectors = {
        "all-ones": lambda A: [1] * N,
        "pentagon indicator": lambda A: [int(sum(A[i]) == 5) for i in range(N)],
        "hexagon indicator": lambda A: [int(sum(A[i]) == 6) for i in range(N)],
    }
    for vname, vf in vectors.items():
        v1, v2 = vf(A1), vf(A2)
        W1, W2 = krylov(Q1, v1), krylov(Q2, v2)
        walks1 = [sum(a * b for a, b in zip(v1, col)) for col in zip(*W1)]
        walks2 = [sum(a * b for a, b in zip(v2, col)) for col in zip(*W2)]
        same = walks1 == walks2
        W2inv = inverse(W2)
        print(f"\nv = {vname}: walk counts v^T Q^k v equal for k < {N}: {same}; "
              f"W2 invertible: {W2inv is not None}")
        if not same:
            k = next(i for i in range(N) if walks1[i] != walks2[i])
            print(f"  first difference at k = {k}: {walks1[k]} vs {walks2[k]}")
            continue
        if W2inv is None:
            continue
        S = mul(W1, W2inv)
        St = [list(r) for r in zip(*S)]
        orth = mul(St, S) == [[Fr(int(i == j)) for j in range(N)] for i in range(N)]
        inter = mul(Q1, S) == mul(S, Q2)
        level = 1
        for row in S:
            for x in row:
                level = lcm(level, x.denominator)
        nonzero_rows = [sum(1 for x in row if x != 0) for row in S]
        perm_rows = [i for i in range(N) if nonzero_rows[i] == 1 and max(abs(x) for x in S[i]) == 1]
        print(f"  S = W1 W2^-1: orthogonal {orth}, Q1 S = S Q2 {inter}, level (lcm of denominators) {level}")
        print(f"  rows that are permutation rows: {len(perm_rows)}; nonzeros per row: {sorted(nonzero_rows)}")
        block = [i for i in range(N) if i not in perm_rows]
        cols = sorted({j for i in block for j in range(N) if S[i][j] != 0})
        print(f"  non-permutation block: rows {block}, columns {cols}")
        if len(block) <= 12:
            for i in block:
                print("   ", [str(S[i][j]) for j in cols])
        json.dump({"vector": vname, "level": level,
                   "S": [[str(x) for x in row] for row in S]},
                  open(os.path.join(HERE, f"c44_S_{vname.replace(' ', '_')}.json"), "w"))


if __name__ == "__main__":
    main()
