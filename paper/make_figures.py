"""Figure for the fullerene-character paper: Schlegel diagrams of the C44 isomers 71 and 79 (0-based census
order; canonical spirals in the paper), pentagons shaded by cluster. Writes figure_c44.tex.

The fullerene graph is the dual of the triangulation stored in ../census/isomers_C44.txt: one vertex per triangle,
one face per triangulation vertex. A Tutte (barycentric) embedding with a hexagon as the outer face gives a planar
straight-line drawing. Checks: every shaded face has 5 vertices, every unshaded face 6, and the face clusters agree
with the pentagon-adjacency clusters of the paper (2 C3 + 3 K2 for 71, 3 P4 for 79).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "census"))
from spiral_gen import orient  # noqa: E402

COLORS = ["orange!70", "teal!55", "violet!45", "red!45", "olive!55"]


def load(idx):
    line = open(os.path.join(HERE, "..", "census", "isomers_C44.txt")).read().splitlines()[idx]
    return orient([tuple(map(int, t.split(","))) for t in line.split()])


def fullerene(tris):
    """Faces of the fullerene (one per triangulation vertex) as cyclic lists of triangle indices."""
    N = 1 + max(max(t) for t in tris)
    nxt = [dict() for _ in range(N)]  # around vertex v: triangle containing (v, a, b) oriented -> next
    at = [[] for _ in range(N)]
    for i, (a, b, c) in enumerate(tris):
        for v, x, y in ((a, b, c), (b, c, a), (c, a, b)):
            at[v].append((x, y, i))
    faces = []
    for v in range(N):
        by_first = {x: (y, i) for x, y, i in at[v]}
        start = at[v][0][0]
        cyc, x = [], start
        while True:
            y, i = by_first[x]
            cyc.append(i)
            x = y
            if x == start:
                break
        faces.append(cyc)
    edges = set()
    for cyc in faces:
        for k in range(len(cyc)):
            edges.add(frozenset((cyc[k], cyc[(k + 1) % len(cyc)])))
    return faces, edges


def tutte(n, edges, outer):
    pos = np.zeros((n, 2))
    m = len(outer)
    for k, v in enumerate(outer):
        ang = 2 * np.pi * k / m + np.pi / 2
        pos[v] = [np.cos(ang), np.sin(ang)]
    nbr = [[] for _ in range(n)]
    for e in edges:
        a, b = tuple(e)
        nbr[a].append(b)
        nbr[b].append(a)
    inner = [v for v in range(n) if v not in outer]
    idx = {v: i for i, v in enumerate(inner)}
    L = np.zeros((len(inner), len(inner)))
    rhs = np.zeros((len(inner), 2))
    for v in inner:
        i = idx[v]
        L[i, i] = len(nbr[v])
        for w in nbr[v]:
            if w in idx:
                L[i, idx[w]] -= 1
            else:
                rhs[i] += pos[w]
    sol = np.linalg.solve(L, rhs)
    for v in inner:
        pos[v] = sol[idx[v]]
    return pos


def clusters(faces, tris):
    N = len(faces)
    pent = [v for v in range(N) if len(faces[v]) == 5]
    adj = {v: set() for v in pent}
    for a in pent:
        for b in pent:
            if a < b and len(set(faces[a]) & set(faces[b])) == 2:  # share an edge
                adj[a].add(b)
                adj[b].add(a)
    comp, out = {}, []
    for v in pent:
        if v in comp:
            continue
        st, group = [v], {v}
        while st:
            u = st.pop()
            for w in adj[u]:
                if w not in group:
                    group.add(w)
                    st.append(w)
        for u in group:
            comp[u] = len(out)
        out.append(sorted(group))
    return out


def draw(idx, label, size=5.6, xshift=0.0):
    tris = load(idx)
    faces, edges = fullerene(tris)
    n = len(tris)
    assert n == 44 and len(edges) == 66 and sorted(len(f) for f in faces) == [5] * 12 + [6] * 12
    outer_face = next(f for f in faces if len(f) == 6)
    pos = tutte(n, edges, outer_face) * size / 2
    groups = clusters(faces, tris)
    shapes = sorted((len(g), sum(1 for a in g for b in g if a < b and len(set(faces[a]) & set(faces[b])) == 2))
                    for g in groups)
    out = [rf"\begin{{scope}}[xshift={xshift}cm]"]
    for ci, g in enumerate(sorted(groups, key=len)):
        for v in g:
            pts = " -- ".join(f"({pos[t][0]:.3f},{pos[t][1]:.3f})" for t in faces[v])
            out.append(rf"\fill[{COLORS[ci % len(COLORS)]}] {pts} -- cycle;")
    for e in edges:
        a, b = tuple(e)
        out.append(rf"\draw[line width=0.5pt] ({pos[a][0]:.3f},{pos[a][1]:.3f}) -- ({pos[b][0]:.3f},{pos[b][1]:.3f});")
    for v in range(n):
        out.append(rf"\fill ({pos[v][0]:.3f},{pos[v][1]:.3f}) circle (0.9pt);")
    out.append(rf"\node[font=\small] at (0,{-size / 2 - 0.45:.3f}) {{{label}}};")
    out.append(r"\end{scope}")
    return out, shapes


def main():
    body = [r"\begin{tikzpicture}"]
    a, s71 = draw(71, "isomer 72: clusters $C_3, C_3, K_2, K_2, K_2$", xshift=0.0)
    b, s79 = draw(79, "isomer 80: clusters $P_4, P_4, P_4$", xshift=6.8)
    assert s71 == [(2, 1), (2, 1), (2, 1), (3, 3), (3, 3)], s71
    assert s79 == [(4, 3), (4, 3), (4, 3)], s79
    body += a + b + [r"\end{tikzpicture}"]
    open(os.path.join(HERE, "figure_c44.tex"), "w").write("\n".join(body) + "\n")
    print("figure_c44.tex written; clusters", s71, s79)


if __name__ == "__main__":
    main()
