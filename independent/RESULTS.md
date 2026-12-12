# The C₆₀ pair and the algebraic reduction — results (December 12, 2026)

Programs in this folder share no code with the pilot (`../fullerene_certificate.py`, `../check_crossing.py`); the
pilot is imported only at the end of `reconstruct.py`, to compare edge sets.

```
python3 reconstruct.py   # builds G and H from face lists, checks them, writes graphs.json   (< 1 s)
python3 algebra.py       # exact characteristic polynomials, the certificate, P(x,t), moments (~8 s; log: algebra.log)
```

## Section 3: Theorem A made independent

**Construction.** From the written specification (the pilot specification), with face lists: the starting triangulation has, for
each of the 30 icosahedron edges uv with incident faces f, g, the triangles fgu and fgv; each flip replaces two
faces. H = flips (30,31), (13,29); G = the same and then (18,19), (0,9). Every flip had degrees (6,6,5,5) and a new
diagonal. In the fullerene each flip is a Stone–Wales transformation.

**Checks (both graphs).** Simple sphere triangulation: 32 vertices, 90 edges, 60 triangles, two triangles per edge,
every vertex link a single cycle, Euler characteristic 2, degrees 5 (×12) and 6 (×20). Dual: cubic on 60 vertices,
90 edges, 12 pentagons and 20 hexagons, 3-connected (connected after deleting every pair of vertices). Three
pentagon–pentagon adjacencies each (non-IPR, allowed by the source's definition). **Edge sets identical to the
pilot's.**

**Traces by a second method.** Characteristic polynomials of B = 18A + bD (b = 6, 7) from exact integer determinants
det(xI − B) at x = 0..32 (Bareiss) and Lagrange interpolation; power sums by Newton's identities. They agree with
tr Bᵏ from dense integer matrix powers for every k ≤ 32.

**The certificate, recomputed** (α = 9/10, N = 32, the tail bound of the paper, Section 6):

| β | ch(G) − ch(H) lies in | sign |
|---:|---|---:|
| 3/10 | [−0.0002171076, −0.0002169244] | − |
| 7/20 | [0.0027471603, 0.0027478728] | + |

Same intervals as the pilot. Opposite strict signs, so ch_{9/10,β}(G) = ch_{9/10,β}(H) for some β ∈ (3/10, 7/20),
while G ≄ H (also by tr A⁸: 1,475,172 vs 1,475,156). **Theorem A holds.**

**The local alternative does not apply.** The first trace moment at which G and H differ is k = 6:
tr((αA + βD)⁶)_G − tr((αA + βD)⁶)_H = 12 α⁴β². It is positive on the whole open quadrant, so near the origin
ch(G) > ch(H) in every direction, and no crossing can be read off the lowest-order term. (The next differences:
k = 7: 476 α⁴β³; k = 8: 16 α⁸ + 224 α⁶β² + 10,800 α⁴β⁴.) The Taylor-interval certificate stays. It also shows that
the zero set of ch(G) − ch(H) separates a neighbourhood of the origin, where G is larger, from the region around
α = 9/10, β ≤ 3/10, where H is larger.

## Section 4: Theorem B and Corollary C

**Theorem B.** Let α, β be algebraic, α ≠ 0, and t = β/α. For dual fullerenes T, T′ (of any sizes),
ch_{α,β}(T) = ch_{α,β}(T′) if and only if αA_T + βD_T and αA_{T′} + βD_{T′} have the same eigenvalues with
multiplicities, that is, if and only if T and T′ are cospectral for A + tD.

*Proof.* The matrices have algebraic entries, so their characteristic polynomials have algebraic coefficients and
their eigenvalues λ₁, …, λ_m (for T) and μ₁, …, μ_{m′} (for T′) are algebraic. Then
ch_{α,β}(T) − ch_{α,β}(T′) = Σᵢ e^{λᵢ} − Σⱼ e^{μⱼ} = Σ_ν c_ν e^{ν}, where ν runs over the distinct numbers among the
λᵢ and μⱼ and c_ν ∈ ℤ is the multiplicity of ν among the λ minus its multiplicity among the μ. By the
Lindemann–Weierstrass theorem in Baker's form (for distinct algebraic ν₁, …, ν_r and algebraic c₁, …, c_r not all
zero, Σ c_k e^{ν_k} ≠ 0; A. Baker, *Transcendental Number Theory*, Cambridge, 1975, Theorem 1.4 — to be checked
against the book before publication), equality forces every c_ν = 0, so the two eigenvalue multisets coincide
(in particular m = m′). Dividing by α gives cospectrality for A + tD. The converse is immediate, since the character
is a function of the spectrum. ∎

Consequences:
- At algebraic parameters, Conjecture 3 is exactly the statement that no two non-isomorphic dual fullerenes are
  cospectral for A + tD. Cages of different sizes never have equal characters at algebraic parameters.
- At the authors' preferred pair (1/2, 1/4), t = 1/2: Conjecture 3 holds there if and only if no two non-isomorphic
  dual fullerenes are cospectral for 2A + D (see the census).

**Corollary C for G and H.** P(x, t) = det(xI − A − tD) was computed exactly for both graphs (determinants at
x, t = 0..32, interpolation in both variables). P_G − P_H = Σⱼ cⱼ(t) xʲ has 27 nonzero coefficients, of degrees
2 to 28 in t, and **their gcd over ℚ is constant**. So for no complex t are G and H cospectral for A + tD (and not for
t = 0 either). By Theorem B, at every parameter pair (α, β) ∈ (0,1)² with ch_{α,β}(G) = ch_{α,β}(H), α or β is
transcendental. In particular the crossing at α = 9/10 occurs at a transcendental β.
