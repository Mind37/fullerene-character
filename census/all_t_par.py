"""all_t.py for large sizes: the same classification, with the k = 4 step vectorised and the pairs spread over cores.

For same-size duals tau_1, tau_2, tau_3 agree identically (they count vertices, edges, triangles and pentagon
degrees), so g_4 = p_4. all_t.py excludes a pair at k = 4 when p_4 != 0 has no positive root, which it decides by
Descartes' rule first. Here the Descartes case (all nonzero coefficients of p_4 of one sign) is done for a whole row
of pairs at once with NumPy; every other pair goes through all_t.py's own exact routine from k = 4 on (Sturm, gcds,
k <= 12 from tau_fast), and survivors past k = 12 through tau_exact, exactly as in all_t.py. The output has the same
form as all_t.py, and on C20-C60 it is identical (checked).
Usage: python3 all_t_par.py N_ATOMS [N_ATOMS ...]
"""
import sys
import time
from multiprocessing import Pool

import numpy as np

from all_t import KFAST, load, pgcd, positive_roots, tau_exact, tau_fast, trim

_T = None   # taus of the current size (worker global)
_T4 = None


def _init(taus):
    global _T, _T4
    _T = taus
    _T4 = np.array([t[3] + [0] * (5 - len(t[3])) for t in taus], dtype=np.int64)


def _same_low(i, j):
    return all(_T[i][k] == _T[j][k] for k in range(3))


def row(i):
    """Classify the pairs (i, j), j > i, through k = KFAST."""
    excl, surv = {}, []
    if i + 1 >= len(_T):
        return excl, surv
    D = _T4[i] - _T4[i + 1:]
    nonzero = (D != 0).any(axis=1)
    onesign = ~((D > 0).any(axis=1) & (D < 0).any(axis=1))
    fast = nonzero & onesign
    excl[4] = int(fast.sum())
    for off in np.nonzero(~fast)[0]:
        j = i + 1 + int(off)
        assert _same_low(i, j)
        g, done = None, False
        for k in range(4, KFAST + 1):
            p = trim([a - b for a, b in zip(_T[i][k - 1], _T[j][k - 1])])
            if not p:
                continue
            g = p if g is None else pgcd(g, p)
            if positive_roots(g) == 0:
                excl[k] = excl.get(k, 0) + 1
                done = True
                break
        if not done:
            surv.append((i, j, g))
    return excl, surv


def classify_size(n, pool_size=10):
    graphs = load(n)
    N = graphs[0].shape[0]
    with Pool(pool_size) as pool:
        taus = pool.map(tau_fast, graphs, chunksize=64)
    for t in taus:  # same-size duals: tau_1..tau_3 identical
        assert t[:3] == taus[0][:3]
    excluded_at, survivors = {}, []
    with Pool(pool_size, initializer=_init, initargs=(taus,)) as pool:
        for excl, surv in pool.imap_unordered(row, range(len(graphs)), chunksize=16):
            for k, c in excl.items():
                if c:
                    excluded_at[k] = excluded_at.get(k, 0) + c
            survivors += surv
    final = []
    for i, j, g in sorted(survivors):  # continue to k = N exactly, as all_t.py
        excluded = False
        for k in range(KFAST + 1, N + 1):
            p = trim([a - b for a, b in zip(tau_exact(graphs[i], k), tau_exact(graphs[j], k))])
            if not p:
                continue
            g = p if g is None else pgcd(g, p)
            if positive_roots(g) == 0:
                excluded_at[k] = excluded_at.get(k, 0) + 1
                excluded = True
                break
        if not excluded:
            final.append((i, j, g))
    pairs = len(graphs) * (len(graphs) - 1) // 2
    return n, len(graphs), pairs, excluded_at, final


def main():
    tot_pairs, tot_excl, all_final = 0, {}, []
    for n in [int(a) for a in sys.argv[1:]]:
        t0 = time.time()
        n, m, pairs, excl, final = classify_size(n)
        tot_pairs += pairs
        for k, c in excl.items():
            tot_excl[k] = tot_excl.get(k, 0) + c
        all_final += [(n, i, j, g) for i, j, g in final]
        print(f"C{n}: {m} isomers, {pairs} pairs, excluded {sum(excl.values())} "
              f"(by order: {dict(sorted(excl.items()))}), surviving {len(final)}"
              + (f": {[(i, j, g) for i, j, g in final]}" if final else "") + f"  [{time.time() - t0:.0f} s]", flush=True)
    print(f"\nTotal: {tot_pairs} same-size pairs; excluded {sum(tot_excl.values())}; by the order k that first "
          f"excludes: {dict(sorted(tot_excl.items()))}")
    print(f"Surviving pairs (cospectral at the positive roots of g): {all_final}")


if __name__ == "__main__":
    main()
