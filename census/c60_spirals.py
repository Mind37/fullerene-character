"""Canonical spirals (lexicographically first in the generator's DFS) and census indices of the C60 pilot pair
G, H (independent/graphs.json). Usage: python3 c60_spirals.py"""
import json, os
import spiral_gen as S
N = 32
d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "independent", "graphs.json")))
targets = {}
for name in ("G", "H"):
    tris = [tuple(f) for f in d[name]["faces"]]
    targets[name] = S.all_codes(S.rotation(S.orient(tris), N))
lines = open("isomers_C60.txt").read().splitlines()
for i, line in enumerate(lines):
    t = [tuple(map(int, x.split(","))) for x in line.split()]
    rot = S.rotation(t, N)
    c = S.bfs_code(rot, 0, rot[0][0], False)
    for name, cs in targets.items():
        if c in cs:
            print(f"{name} is census isomer {i} (0-based) of C60", flush=True)
found = {}
for tris in S.windup(N, None):
    rot = S.rotation(S.orient(tris), N)
    c = S.bfs_code(rot, 0, rot[0][0], False)
    for name, cs in targets.items():
        if name not in found and c in cs:
            deg = [0] * N
            for t in tris:
                for u in t:
                    deg[u] += 1
            found[name] = [i + 1 for i, x in enumerate(deg) if x == 5]
            print(f"{name}: canonical pentagon spiral {found[name]}", flush=True)
    if len(found) == 2:
        break
