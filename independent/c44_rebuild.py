"""Independent reconstruction of the C44 counterexample from its written specification (the paper, Section 7).

Specification: the canonical face spirals (positions of the 12 pentagons among the 24 faces, 1-based),
    isomer 71: 1 2 3 10 11 13 14 16 17 20 22 24
    isomer 79: 1 2 4 7 9 13 17 18 19 21 22 23
Shares no code with census/ (written separately):
- dual windup with adjacency only (each new face joins the previous face and the oldest open face, then closes the
  angles of saturated boundary faces);
- faces recovered as 3-cliques (a fullerene dual has no separating triangles), then: 44 triangles, every edge in two,
  every vertex link a single cycle, degrees 5 (x12) and 6 (x12); the fullerene (the dual) cubic and 3-connected;
- non-isomorphism from the pentagon clusters (components of the subgraph on degree-5 vertices);
- det(xI - (A + D)) by the Faddeev-LeVerrier recursion in exact rationals, compared between the two.
Usage: python3 c44_rebuild.py
"""
from fractions import Fraction as Fr
from itertools import combinations

SPIRALS = {71: [1, 2, 3, 10, 11, 13, 14, 16, 17, 20, 22, 24], 79: [1, 2, 4, 7, 9, 13, 17, 18, 19, 21, 22, 23]}
N = 24


def windup(pentagons):
    want = [5 if (i + 1) in pentagons else 6 for i in range(N)]
    nbr = [set() for _ in range(N)]

    def join(u, v):
        assert u != v and v not in nbr[u], "repeated edge"
        nbr[u].add(v)
        nbr[v].add(u)

    def full(v):
        return len(nbr[v]) == want[v]

    boundary = []
    for k in range(N):
        if k == 0:
            boundary = [0]
            continue
        if k == 1:
            join(0, 1)
            boundary = [0, 1]
            continue
        join(k, boundary[-1])
        if boundary[0] not in nbr[k]:
            join(k, boundary[0])
        changed = True
        while changed and len(boundary) >= 2:
            changed = False
            if full(boundary[0]):
                nxt = boundary[1]
                if nxt not in nbr[k]:
                    join(k, nxt)
                boundary.pop(0)
                changed = True
            elif full(boundary[-1]):
                prv = boundary[-2]
                if prv not in nbr[k]:
                    join(k, prv)
                boundary.pop()
                changed = True
        assert all(len(nbr[v]) <= want[v] for v in range(N)), "degree overflow"
        boundary.append(k)
    assert all(len(nbr[v]) == want[v] for v in range(N)), "did not close"
    return nbr


def check(nbr):
    E = {frozenset((u, v)) for u in range(N) for v in nbr[u]}
    T = {frozenset((a, b, c)) for a, b, c in combinations(range(N), 3) if b in nbr[a] and c in nbr[a] and c in nbr[b]}
    assert len(E) == 3 * N - 6 and len(T) == 2 * N - 4, (len(E), len(T))
    assert all(sum(1 for t in T if e <= t) == 2 for e in E)
    for v in range(N):  # link is one cycle
        link = {u: [w for w in nbr[v] if w in nbr[u]] for u in nbr[v]}
        assert all(len(x) == 2 for x in link.values())
        start = next(iter(link))
        seen, prev, cur = {start}, None, start
        while True:
            nxt = link[cur][0] if link[cur][0] != prev else link[cur][1]
            if nxt == start:
                break
            seen.add(nxt)
            prev, cur = cur, nxt
        assert len(seen) == len(nbr[v])
    assert sorted(len(x) for x in nbr) == [5] * 12 + [6] * 12
    faces = sorted(T, key=sorted)
    dual = {i: [j for j in range(len(faces)) if j != i and len(faces[i] & faces[j]) == 2] for i in range(len(faces))}
    assert all(len(x) == 3 for x in dual.values())

    def connected_without(rm):
        vs = [v for v in dual if v not in rm]
        seen, st = {vs[0]}, [vs[0]]
        while st:
            u = st.pop()
            for w in dual[u]:
                if w not in rm and w not in seen:
                    seen.add(w)
                    st.append(w)
        return len(seen) == len(vs)
    assert all(connected_without({a, b}) for a, b in combinations(dual, 2))
    return len(faces)


def clusters(nbr):
    P = [v for v in range(N) if len(nbr[v]) == 5]
    comps, seen = [], set()
    for v in P:
        if v in seen:
            continue
        comp, st = {v}, [v]
        while st:
            u = st.pop()
            for w in nbr[u]:
                if len(nbr[w]) == 5 and w not in comp:
                    comp.add(w)
                    st.append(w)
        seen |= comp
        e = sum(1 for a, b in combinations(comp, 2) if b in nbr[a])
        degs = sorted(sum(1 for b in comp if b in nbr[a]) for a in comp)
        comps.append((len(comp), e, tuple(degs)))
    return sorted(comps)


def faddeev_leverrier(M):
    """Coefficients c_0..c_n of det(xI - M) = sum c_k x^k, exact."""
    n = len(M)
    M = [[Fr(x) for x in r] for r in M]
    c = [Fr(0)] * (n + 1)
    c[n] = Fr(1)
    Mk = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]  # M_0 = I (accumulator)
    AM = None
    for k in range(1, n + 1):
        AM = [[sum(M[i][l] * Mk[l][j] for l in range(n)) for j in range(n)] for i in range(n)]
        ck = -sum(AM[i][i] for i in range(n)) / k
        c[n - k] = ck
        Mk = [[AM[i][j] + (ck if i == j else 0) for j in range(n)] for i in range(n)]
    return c


def main():
    graphs = {k: windup(v) for k, v in SPIRALS.items()}
    polys = {}
    for k, nbr in graphs.items():
        nf = check(nbr)
        Q = [[(1 if j in nbr[i] else 0) + (len(nbr[i]) if i == j else 0) for j in range(N)] for i in range(N)]
        polys[k] = faddeev_leverrier(Q)
        print(f"isomer {k}: valid fullerene dual ({nf} triangles, fullerene cubic and 3-connected); "
              f"pentagon clusters (vertices, edges, degrees) {clusters(nbr)}")
    print("pentagon clusters differ (so the graphs are not isomorphic):", clusters(graphs[71]) != clusters(graphs[79]))
    same = polys[71] == polys[79]
    print("det(xI - A - D) equal (Faddeev-LeVerrier, exact):", same)
    print("  constant term", polys[71][0], "; coefficients integral:", all(c.denominator == 1 for c in polys[71]))
    A = {k: [[1 if j in g[i] else 0 for j in range(N)] for i in range(N)] for k, g in graphs.items()}
    pa = {k: faddeev_leverrier(a) for k, a in A.items()}
    print("det(xI - A) equal:", pa[71] == pa[79], "(adjacency spectra differ, as expected)")


if __name__ == "__main__":
    main()
