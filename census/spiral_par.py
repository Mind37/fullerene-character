"""Parallel driver for spiral_gen.py: the same windup search, split by the degrees of the first PREFIX faces.

Chunks are the 5/6 prefixes in the search's own order (5 before 6), so concatenating them reproduces the serial
spiral order exactly. Each worker removes duplicates inside its chunk and returns, for every isomer, its first
spiral's triangles and a canonical code: the least BFS code, in both orientations, over the directed edges leaving
the pentagons whose local invariant (pentagon neighbours, and their pentagon neighbours) is least. That root set is
defined invariantly, so equal codes <=> isomorphic, and it is usually one or two vertices, which keeps the per-spiral
cost low. The parent keeps the first occurrence over
chunks in order, so isomer numbering and the written triangle lists are identical to the serial spiral_gen.py.
Usage: python3 spiral_par.py N_ATOMS [N_ATOMS ...]    writes isomers_C<n>.txt, as spiral_gen.py does
"""
import itertools
import os
import sys
import time
from multiprocessing import Pool

from spiral_gen import HERE, bfs_code, orient, rotation, windup

PREFIX = 10


def canon(rot):
    pent = [len(r) == 5 for r in rot]
    pn = [sum(pent[w] for w in r) for r in rot]
    inv = {u: (pn[u], tuple(sorted(pn[w] for w in rot[u]))) for u in range(len(rot)) if pent[u]}
    best = min(inv.values())
    return min(bfs_code(rot, u, v, m) for u in inv if inv[u] == best for v in rot[u] for m in (False, True))


def run_chunk(args):
    N, prefix = args
    seen, found, spirals = set(), [], 0
    for tris in windup(N, None, prefix):
        spirals += 1
        t = orient(tris)
        rot = rotation(t, N)
        code = canon(rot)
        if code in seen:
            continue
        seen.add(code)
        found.append((code, t))
    return found, spirals


def generate(n_atoms, pool):
    N = n_atoms // 2 + 2
    m = min(PREFIX, N - 2)
    prefixes = [p for p in itertools.product((5, 6), repeat=m) if p.count(5) <= 12]
    seen, isomers, spirals = set(), [], 0
    for found, s in pool.imap(run_chunk, [(N, p) for p in prefixes], chunksize=1):
        spirals += s
        for code, t in found:
            if code not in seen:
                seen.add(code)
                isomers.append(t)
    return isomers, spirals


def main():
    with Pool(10) as pool:
        for arg in sys.argv[1:]:
            n, t0 = int(arg), time.time()
            isomers, spirals = generate(n, pool)
            with open(os.path.join(HERE, f"isomers_C{n}.txt"), "w") as fh:
                for t in isomers:
                    fh.write(" ".join(f"{a},{b},{c}" for a, b, c in t) + "\n")
            print(f"C{n}: {len(isomers)} isomers from {spirals} spirals ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
