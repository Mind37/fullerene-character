"""Independent reconstruction of the two C60 dual fullerenes G and H (see the paper).

Built from the written specification in the pilot specification, using FACE LISTS. Nothing is imported from the pilot
(fullerene_certificate.py) until the final comparison.

Specification:
- Icosahedron on labels 0..11, poles 10 and 11. For i = 0..4, j = (i+1) mod 5, the four triangles
  (10, i, j), (11, i+5, j+5), (i, j, i+5), (j, i+5, j+5), in that order, get labels 12+4i .. 15+4i.
- The starting triangulation T0 (dual of the truncated icosahedron) has the 12 icosahedron vertices and the 20
  face labels as vertices. For every icosahedron edge uv with incident faces f, g, it has the two triangles
  (f, g, u) and (f, g, v): 60 triangles. (Equivalently: join each face label to its three vertices and to the three
  adjacent face labels, with no edges between icosahedron vertices.)
- A flip of edge ab replaces the two triangles abc, abd by cda, cdb. Required: cd not already an edge, and degrees
  (6, 6, 5, 5) for (a, b, c, d) before the flip. In the fullerene this is a Stone-Wales transformation.
- H: flips (30,31), (13,29). G: the same, then (18,19), (0,9).

Checks: simple sphere triangulation (32 vertices, 90 edges, 60 faces, two faces per edge, every vertex link one
cycle, Euler characteristic 2); the dual is a cubic graph on 60 vertices with 12 pentagons and 20 hexagons and is
3-connected (checked by deleting every pair of vertices); pentagon-pentagon adjacencies counted.
Writes graphs.json (sorted edge and face lists, flip log). Usage: python3 reconstruct.py
"""
import json
import os
import sys
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))


def icosahedron_faces():
    faces = []
    for i in range(5):
        j = (i + 1) % 5
        faces += [(10, i, j), (11, i + 5, j + 5), (i, j, i + 5), (j, i + 5, j + 5)]
    return faces


def start_triangulation():
    ico = icosahedron_faces()
    edge_faces = {}
    for f, tri in enumerate(ico):
        for u, v in combinations(sorted(tri), 2):
            edge_faces.setdefault((u, v), []).append(12 + f)
    assert len(edge_faces) == 30 and all(len(x) == 2 for x in edge_faces.values())
    faces = set()
    for (u, v), (f, g) in edge_faces.items():
        faces.add(frozenset((f, g, u)))
        faces.add(frozenset((f, g, v)))
    return faces


def edges_of(faces):
    return {frozenset(e) for f in faces for e in combinations(sorted(f), 2)}


def degree(faces, v):
    return sum(1 for e in edges_of(faces) if v in e)


def flip(faces, a, b, log):
    two = [f for f in faces if a in f and b in f]
    assert len(two) == 2, (a, b, two)
    (c,) = two[0] - {a, b}
    (d,) = two[1] - {a, b}
    assert frozenset((c, d)) not in edges_of(faces), "cd already an edge"
    degs = [degree(faces, v) for v in (a, b, c, d)]
    assert degs == [6, 6, 5, 5], degs
    faces = (faces - set(two)) | {frozenset((c, d, a)), frozenset((c, d, b))}
    log.append({"removed": [a, b], "inserted": sorted((c, d)), "degrees_before": degs})
    return faces


def check_triangulation(faces):
    V = sorted({v for f in faces for v in f})
    E = edges_of(faces)
    assert len(V) == 32 and len(E) == 90 and len(faces) == 60
    assert len(V) - len(E) + len(faces) == 2
    for e in E:
        assert sum(1 for f in faces if e <= f) == 2
    for v in V:  # link of v is a single cycle
        link = [tuple(f - {v}) for f in faces if v in f]
        adj = {}
        for x, y in link:
            adj.setdefault(x, []).append(y)
            adj.setdefault(y, []).append(x)
        assert all(len(n) == 2 for n in adj.values())
        start = next(iter(adj))
        prev, cur, seen = None, start, {start}
        while True:
            nxt = adj[cur][0] if adj[cur][0] != prev else adj[cur][1]
            if nxt == start:
                break
            seen.add(nxt)
            prev, cur = cur, nxt
        assert len(seen) == len(adj)
    degs = sorted(sum(1 for e in E if v in e) for v in V)
    assert degs == [5] * 12 + [6] * 20
    return V, E


def dual_checks(faces):
    """The fullerene: one vertex per triangle, edges between triangles sharing an edge."""
    F = sorted(faces, key=sorted)
    idx = {f: i for i, f in enumerate(F)}
    adj = {i: set() for i in range(len(F))}
    for f, g in combinations(F, 2):
        if len(f & g) == 2:
            adj[idx[f]].add(idx[g])
            adj[idx[g]].add(idx[f])
    assert len(adj) == 60 and all(len(n) == 3 for n in adj.values())
    assert sum(len(n) for n in adj.values()) // 2 == 90

    def connected(removed):
        verts = [v for v in adj if v not in removed]
        seen, stack = {verts[0]}, [verts[0]]
        while stack:
            u = stack.pop()
            for w in adj[u]:
                if w not in removed and w not in seen:
                    seen.add(w)
                    stack.append(w)
        return len(seen) == len(verts)

    assert connected(set())
    assert all(connected({x, y}) for x, y in combinations(adj, 2)), "not 3-connected"
    return True


def build():
    T0 = start_triangulation()
    check_triangulation(T0)
    logs = {"H": [], "G": []}
    H = T0
    for a, b in [(30, 31), (13, 29)]:
        H = flip(H, a, b, logs["H"])
    G = H
    logs["G"] = list(logs["H"])
    for a, b in [(18, 19), (0, 9)]:
        G = flip(G, a, b, logs["G"])
    return G, H, logs


def main():
    G, H, logs = build()
    out = {}
    for name, faces in (("G", G), ("H", H)):
        V, E = check_triangulation(faces)
        dual_checks(faces)
        deg = {v: sum(1 for e in E if v in e) for v in V}
        pp = sum(1 for e in E if all(deg[v] == 5 for v in e))
        out[name] = {"edges": sorted(sorted(e) for e in E), "faces": sorted(sorted(f) for f in faces),
                     "flips": logs[name], "pentagon_adjacencies": pp}
        print(f"{name}: simple sphere triangulation (32, 90, 60), dual cubic 3-connected with 12 pentagons and "
              f"20 hexagons; pentagon-pentagon adjacencies {pp}; flips {[f['removed'] for f in logs[name]]}")
    json.dump(out, open(os.path.join(HERE, "graphs.json"), "w"), indent=1)
    # comparison with the pilot, only now
    sys.path.insert(0, os.path.dirname(HERE))
    from fullerene_certificate import cage
    base = [(30, 31), (13, 29)]
    for name, steps in (("G", base + [(18, 19), (0, 9)]), ("H", base)):
        g = cage(steps)
        pilot = sorted(sorted((i, j)) for i in range(32) for j in g[i] if i < j)
        same = pilot == out[name]["edges"]
        print(f"{name}: edge set equal to the pilot's: {same}")
        assert same


if __name__ == "__main__":
    main()
