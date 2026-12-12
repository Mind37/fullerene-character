"""Supplementary checks for the pilot specification. Shares the original constructor."""
from fullerene_certificate import cage, trace_bounds, verify


def eighth_moment(graph):
    # Row i of A^4 counts length-four walks starting at i.
    total = 0
    for i in range(len(graph)):
        row = [int(j == i) for j in range(len(graph))]
        for _ in range(4):
            row = [sum(row[j] for j in neighbors) for neighbors in graph]
        total += sum(x*x for x in row)
    return total


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    base = [(30, 31), (13, 29)]
    G, H = cage(base + [(18, 19), (0, 9)]), cage(base)
    assert verify(G) == verify(H) == 3
    moments = eighth_moment(G), eighth_moment(H)
    assert moments == (1475172, 1475156)
    print('Eighth moments G, H:', moments)
    for b in (6, 7):
        g0, g1 = trace_bounds(G, b, 32)
        h0, h1 = trace_bounds(H, b, 32)
        lo, hi = g0 - h1, g1 - h0
        assert hi < 0 if b == 6 else lo > 0
        print('beta', b, '/ 20, bounds in units of 10^-10:',
              lo * 10**10 // 1, -((-hi * 10**10) // 1))
