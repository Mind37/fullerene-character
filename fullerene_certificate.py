from itertools import combinations
def cage(steps):
    # Icosahedron with poles 10,11 and staggered five-cycles.
    faces=[]
    for i in range(5):
        j=(i+1)%5
        faces.extend([(10,i,j),(11,i+5,j+5),(i,j,i+5),(j,i+5,j+5)])
    # Dual of the truncated icosahedron. An old face becomes a hexagon.
    g=[set() for _ in range(32)]
    def edge(i,j):
        g[i].add(j)
        g[j].add(i)
    for i,f in enumerate(faces):
        for j in f: edge(i+12,j)
        for j,h in enumerate(faces[:i]):
            if len(set(f)&set(h))==2: edge(i+12,j+12)
    for a,b in steps:
        c,d=g[a]&g[b]
        assert b in g[a] and d not in g[c]
        assert [len(g[v]) for v in (a,b,c,d)]==[6,6,5,5]
        g[a].remove(b)
        g[b].remove(a)
        edge(c,d)
    return g

# Candidate counterexample to Conjecture 3 of arXiv:2410.19322.
# Run with Python 3, assertions enabled. No external libraries.
# For each graph, all triangles form a connected closed surface with
# Euler characteristic 2. The link of every vertex is a single cycle.
# Thus this is a simple sphere triangulation. Its dual is a cubic
# polyhedral graph on 60 vertices with 12 pentagons and 20 hexagons.
from fractions import Fraction as Q
from math import factorial

def connected(g,vertices):
    reached={min(vertices)}
    while True:
        s=reached.union(*(g[i]&vertices for i in reached))
        if s==reached: return s==vertices
        reached=s

def verify(g):
    assert connected(g,set(range(32)))
    assert sorted(map(len,g))==[5]*12+[6]*20
    for i,r in enumerate(g):
        assert i not in r and connected(g,r)
        assert all(i in g[j] and len(g[j]&r)==2 for j in r)
    triangles=[(i,j,k) for i,j,k in combinations(range(32),3)
               if j in g[i] and k in g[i] and k in g[j]]
    assert len(triangles)==60 and sum(map(len,g))==180
    return sum(len(g[v])==5 for r in g if len(r)==5 for v in r)//2

def trace_bounds(g,b,n=64):
    # M=(18A+bD)/20. Compute powers of 20M by sparse multiplication.
    h=[[int(i==j) for j in range(32)] for i in range(32)]
    total=Q(32)
    for k in range(1,n+1):
        h=[[18*sum(h[v][j] for v in r)+b*len(r)*h[i][j]
            for j in range(32)] for i,r in enumerate(g)]
        total+=Q(sum(h[i][i] for i in range(32)),20**k*factorial(k))
    # Entries nonnegative. Infinity norm <= R. Each omitted trace is
    # at most 32 R^k. Bound the exponential tail by a geometric series.
    R=Q(6*(18+b),20)
    assert R<n+2
    return total,total+32*R**(n+1)/factorial(n+1)/(1-R/(n+2))

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    base=[(30,31),(13,29)]
    G=cage(base+[(18,19),(0,9)])
    H=cage(base)
    print('Pentagon adjacency counts:',verify(G),verify(H))
    for b,sign in [(1,-1),(18,1)]:
        l,u=trace_bounds(G,b)
        a,c=trace_bounds(H,b)
        low,high=l-c,u-a
        assert (high<0 if sign==-1 else low>0)
        scale=10**10
        print('beta',Q(b,20),'difference enclosed by',
              low*scale//1,-((-high*scale)//1),'in units of 10^-10')
    # A strict difference at either endpoint precludes isomorphism.
    # Continuity gives equality for some beta strictly between them.
