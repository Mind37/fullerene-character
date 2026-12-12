"""The C44 duals 71 and 79 as D3 voltage graphs (c44_symmetry.py: D3 acts freely, 4 orbits of 6 vertices).
For each dual: orbit representatives r_0..r_3, the group as permutations, and for every edge class the base edge
(orbit i -> orbit j) with its voltage g (the edge r_i -- g(r_j)), plus which base vertices are pentagons.
Also checks the abstract group isomorphism with S3 so voltages can be named. Usage: python3 c44_voltage.py"""
import sys, os
from itertools import permutations
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from c44_structure import load
from c44_symmetry import rotations, order

(t1, A1), (t2, A2) = load()
N = len(A1)

def compose(p, q):  # (p o q)(x) = p(q(x))
    return tuple(p[q[x]] for x in range(len(q)))

def analyze(name, t, A):
    G = rotations(t, N)
    ident = tuple(range(N))
    # name the group elements as S3: pick r of order 3 and s of order 2
    r = next(p for p in G if order(p) == 3)
    s = next(p for p in G if order(p) == 2)
    names = {ident: "e", r: "r", compose(r, r): "r2", s: "s", compose(r, s): "rs", compose(compose(r, r), s): "r2s"}
    assert len(names) == 6 and set(names) == set(G)
    # orbits
    orbit_of, reps = {}, []
    for v in range(N):
        if v in orbit_of:
            continue
        reps.append(v)
        for g in G:
            orbit_of[g[v]] = len(reps) - 1
    # base edges with voltages: edge r_i -- g(r_j)
    edges = []
    for i, ri in enumerate(reps):
        for w in range(N):
            if A[ri][w]:
                j = orbit_of[w]
                g = next(g for g in G if g[reps[j]] == w)
                edges.append((i, j, names[g]))
    pent = [int(sum(A[ri]) == 5) for ri in reps]
    deg = [sum(A[ri]) for ri in reps]
    print(f"isomer {name}: base vertices (orbits) degree {deg}, pentagon orbits {pent}")
    # list each undirected base edge once (i <= j); voltage from i to j
    seen = set()
    for i, j, g in sorted(edges):
        key = (min(i, j), max(i, j), g if i <= j else {'e':'e','r':'r2','r2':'r','s':'s','rs':'rs','r2s':'r2s'}[g])
        if key not in seen:
            seen.add(key)
    print("  base edges (orbit i, orbit j, voltage):", sorted(seen))
    return deg, sorted(seen)

analyze("71", t1, A1)
analyze("79", t2, A2)
