"""Fullerene generator by the face-spiral (windup) algorithm, written from scratch (plan02.md, section 5).

Works with the dual: a sphere triangulation with 12 vertices of degree 5 (pentagons) and N - 12 of degree 6
(hexagons), N = n/2 + 2 for C_n. Vertices are added in spiral order. The boundary of the current patch is kept as a
list O from oldest to newest; vertex k is attached across the boundary edge (O[-1], O[0]), and whenever the front or
back boundary vertex has reached its target degree, its last open angle is closed by a triangle. A partial spiral is
abandoned as soon as some degree exceeds its target or a saturated vertex is stranded inside the boundary. Every
fullerene with fewer than 380 atoms has a face spiral (Manolopoulos and Fowler), so the search is complete here; the
isomer counts are checked against OEIS A007894.

Isomers are identified by a canonical planar code: the triangles are oriented consistently, giving a rotation
system, and the code is the lexicographically least BFS numbering over all directed edges and both orientations.
For 3-connected planar graphs (all fullerene duals) equal codes mean isomorphic graphs.
Usage: python3 spiral_gen.py N_ATOMS [N_ATOMS ...]    writes isomers_C<n>.txt (one face list per line)
"""
import sys
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def windup(N, targets_iter, prefix=None):
    """Depth-first search over spirals of length N with exactly 12 fives. Yields triangle lists of closed
    triangulations (each spiral that winds up). With prefix (a tuple of 5s and 6s), only spirals whose first faces
    have exactly those degrees are searched (used by spiral_par.py to split the search)."""
    adj = [0] * N          # bitmask adjacency
    deg = [0] * N
    tgt = [0] * N
    tris = []

    def add_edge(u, v):
        adj[u] |= 1 << v
        adj[v] |= 1 << u
        deg[u] += 1
        deg[v] += 1

    def rec(k, O, fives):
        if k == N:
            if all(deg[v] == tgt[v] for v in range(N)) and len(tris) == 2 * N - 4:
                yield list(tris)
            return
        remaining = N - k
        for d in ((prefix[k],) if prefix is not None and k < len(prefix) else (5, 6)):
            if d == 5 and fives == 12:
                continue
            if d == 6 and 12 - fives > remaining - 1:
                continue
            # save state
            s_adj, s_deg, s_ntris = adj[:], deg[:], len(tris)
            tgt[k] = d
            ok, O2 = step(k, O)
            if ok:
                yield from rec(k + 1, O2, fives + (d == 5))
            adj[:], deg[:] = s_adj, s_deg
            del tris[s_ntris:]

    def step(k, O):
        O = list(O)
        if k == 0:
            return True, [0]
        if k == 1:
            add_edge(0, 1)
            return True, [0, 1]
        a, b = O[-1], O[0]
        add_edge(k, a)
        add_edge(k, b)
        tris.append((a, b, k))
        if deg[a] > tgt[a] or deg[b] > tgt[b]:
            return False, O
        while len(O) >= 2:
            f = O[0]
            if deg[f] == tgt[f]:
                nb = O[1]
                if not adj[k] >> nb & 1:
                    add_edge(k, nb)
                elif nb != O[-1]:
                    return False, O
                tris.append((k, f, nb))
                O.pop(0)
                if deg[nb] > tgt[nb] or deg[k] > tgt[k]:
                    return False, O
                continue
            l = O[-1]
            if deg[l] == tgt[l] and len(O) >= 2:
                pb = O[-2]
                if not adj[k] >> pb & 1:
                    add_edge(k, pb)
                elif pb != O[0]:
                    return False, O
                tris.append((pb, l, k))
                O.pop()
                if deg[pb] > tgt[pb] or deg[k] > tgt[k]:
                    return False, O
                continue
            break
        if deg[k] > tgt[k]:
            return False, O
        # a saturated vertex strictly inside the boundary can never be closed
        for v in O[1:-1]:
            if deg[v] >= tgt[v]:
                return False, O
        O.append(k)
        if k < N - 1 and len(O) < 3:
            return False, O
        return True, O

    yield from rec(0, [], 0)


def orient(tris):
    """Orient the triangles of a sphere triangulation consistently (each directed edge used once)."""
    tris = [tuple(t) for t in tris]
    edge_to = {}
    for i, t in enumerate(tris):
        for j in range(3):
            e = frozenset((t[j], t[(j + 1) % 3]))
            edge_to.setdefault(e, []).append(i)
    out = [None] * len(tris)
    out[0] = tris[0]
    stack = [0]
    while stack:
        i = stack.pop()
        t = out[i]
        for j in range(3):
            u, v = t[j], t[(j + 1) % 3]
            for o in edge_to[frozenset((u, v))]:
                if o != i and out[o] is None:
                    s = tris[o]
                    # neighbour must contain the edge as (v, u)
                    for r in range(3):
                        if (s[r], s[(r + 1) % 3]) == (v, u):
                            out[o] = s
                            break
                    else:
                        out[o] = (s[0], s[2], s[1])
                    stack.append(o)
    return out


def rotation(tris, N):
    """Clockwise-or-counter neighbour order around each vertex from consistently oriented triangles."""
    nxt = [dict() for _ in range(N)]
    for a, b, c in tris:
        nxt[a][b] = c
        nxt[b][c] = a
        nxt[c][a] = b
    rot = []
    for v in range(N):
        start = next(iter(nxt[v]))
        order, x = [start], nxt[v][start]
        while x != start:
            order.append(x)
            x = nxt[v][x]
        rot.append(order)
    return rot


def bfs_code(rot, u, v, mirror):
    N = len(rot)
    num = {u: 0}
    queue = [u]
    code = []
    first = {u: v}
    qi = 0
    while qi < len(queue):
        w = queue[qi]
        qi += 1
        r = rot[w][::-1] if mirror else rot[w]
        s = r.index(first[w])
        for x in r[s:] + r[:s]:
            if x not in num:
                num[x] = len(num)
                first[x] = w
                queue.append(x)
            code.append(num[x])
        code.append(N)  # separator
    return tuple(code)


def all_codes(rot):
    out = set()
    for u in range(len(rot)):
        for v in rot[u]:
            out.add(bfs_code(rot, u, v, False))
            out.add(bfs_code(rot, u, v, True))
    return out


def generate(n_atoms):
    N = n_atoms // 2 + 2
    seen = {}       # code -> isomer index
    isomers = []    # oriented triangle lists
    spirals = 0
    for tris in windup(N, None):
        spirals += 1
        t = orient(tris)
        rot = rotation(t, N)
        c = bfs_code(rot, 0, rot[0][0], False)
        if c in seen:
            continue
        for code in all_codes(rot):
            seen[code] = len(isomers)
        isomers.append(t)
    return isomers, spirals


def main():
    for arg in sys.argv[1:]:
        n = int(arg)
        isomers, spirals = generate(n)
        with open(os.path.join(HERE, f"isomers_C{n}.txt"), "w") as fh:
            for t in isomers:
                fh.write(" ".join(f"{a},{b},{c}" for a, b, c in t) + "\n")
        print(f"C{n}: {len(isomers)} isomers from {spirals} spirals", flush=True)


if __name__ == "__main__":
    main()
