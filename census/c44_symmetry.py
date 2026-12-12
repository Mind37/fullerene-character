"""Isotypic decomposition of Q = A + D for the C44 pair under its rotation group (c44_structure.py found |Rot| = 6
for both). Builds the rotation automorphisms as vertex permutations, identifies the group (C6 or D3), projects
onto the isotypic components of D3 (A1 trivial, A2 sign, E two-dimensional), and compares the exact characteristic
polynomial of Q restricted to each component between the two duals. The A1 component is the orbit quotient.
Usage: python3 c44_symmetry.py"""
import sys, os
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from spiral_gen import orient, rotation
from c44_structure import load, inverse, mul
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "independent"))
from algebra import interpolate, det

def numbering(rot, u, v, mirror):
    num, first, queue, qi = {u: 0}, {u: v}, [u], 0
    while qi < len(queue):
        w = queue[qi]; qi += 1
        r = rot[w][::-1] if mirror else rot[w]
        s = r.index(first[w])
        for x in r[s:] + r[:s]:
            if x not in num:
                num[x] = len(num); first[x] = w; queue.append(x)
    return num

def rotations(tris, N):
    rot = rotation(orient(tris), N)
    ref = numbering(rot, 0, rot[0][0], False)
    inv_ref = {i: x for x, i in ref.items()}
    perms = []
    for u in range(N):
        for v in rot[u]:
            num = numbering(rot, u, v, False)
            perm = [inv_ref[num[x]] for x in range(N)]  # candidate automorphism x -> perm[x]
            if all((perm[b] in rot[perm[a]]) for a in range(N) for b in rot[a]):
                perms.append(tuple(perm))
    return sorted(set(perms))

def order(p):
    k, q = 1, p
    ident = tuple(range(len(p)))
    while q != ident:
        q = tuple(p[x] for x in q); k += 1
    return k

def charpoly_restricted(Q, basis):
    # matrix of Q on span(basis) (columns), basis rational and independent
    B = [list(r) for r in zip(*basis)]  # N x d
    d = len(basis)
    # solve B X = Q B in least-squares sense exactly: X = (B^T B)^{-1} B^T Q B
    Bt = [list(r) for r in zip(*B)]
    G = mul(Bt, B)
    X = mul(mul(inverse(G), Bt), mul(Q, B))
    assert mul(B, X) == mul(Q, B), "not invariant"
    vals = [det([[ (x if i == j else 0) - X[i][j] for j in range(d)] for i in range(d)]) for x in range(d + 1)] \
        if False else None
    # exact charpoly with fractions: interpolate det(xI - X) at d+1 points
    from fractions import Fraction
    def fdet(M):
        M = [list(r) for r in M]; n = len(M); D = Fraction(1)
        for c in range(n):
            p = next((r for r in range(c, n) if M[r][c] != 0), None)
            if p is None: return Fraction(0)
            if p != c: M[c], M[p] = M[p], M[c]; D = -D
            D *= M[c][c]
            for r in range(c + 1, n):
                f = M[r][c] / M[c][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
        return D
    ys = [fdet([[Fr(x if i == j else 0) - X[i][j] for j in range(d)] for i in range(d)]) for x in range(d + 1)]
    return interpolate(list(range(d + 1)), ys)

def column_basis(P):
    # independent columns of projection matrix P (rational), by elimination
    N = len(P); cols = [[P[i][j] for i in range(N)] for j in range(N)]
    basis, red = [], []
    for c in cols:
        v = list(c)
        for b, piv in red:
            if v[piv] != 0:
                f = v[piv] / b[piv]; v = [x - f * y for x, y in zip(v, b)]
        if any(x != 0 for x in v):
            piv = next(i for i, x in enumerate(v) if x != 0)
            red.append((v, piv)); basis.append(c)
    return basis

(t1, A1), (t2, A2) = load()
N = len(A1)
results = {}
for name, t, A in (("71", t1, A1), ("79", t2, A2)):
    G = rotations(t, N)
    orders = sorted(order(p) for p in G)
    print(f"isomer {name}: rotation group of order {len(G)}, element orders {orders}")
    # D3 characters: identity 1 / order-3 / order-2
    def chi(irrep, p):
        o = order(p)
        return {"A1": {1: 1, 3: 1, 2: 1}, "A2": {1: 1, 3: 1, 2: -1}, "E": {1: 2, 3: -1, 2: 0}}[irrep][o]
    Q = [[Fr(A[i][j] + (sum(A[i]) if i == j else 0)) for j in range(N)] for i in range(N)]
    for irrep, dim in (("A1", 1), ("A2", 1), ("E", 2)):
        P = [[Fr(0)] * N for _ in range(N)]
        for p in G:
            c = Fr(dim * chi(irrep, p), len(G))
            for x in range(N):
                P[p[x]][x] += c   # matrix of the permutation x -> p[x]
        basis = column_basis(P)
        cp = charpoly_restricted(Q, basis) if basis else []
        results[(name, irrep)] = cp
        print(f"  {irrep}: dimension {len(basis)}; char. poly of Q on it (low to high): {[str(c) for c in cp]}")
print()
for irrep in ("A1", "A2", "E"):
    print(f"{irrep}: equal characteristic polynomials for 71 and 79: {results[('71', irrep)] == results[('79', irrep)]}")
