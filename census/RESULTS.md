# Section 5 of plan02 — the cospectrality census (December 12, 2026)

```
python3 spiral_gen.py 20 24 ... 60       # our own face-spiral generator; writes isomers_C<n>.txt   (~27 min to C60)
python3 cospectral.py 28 30 ... 60      # fingerprints and exact confirmation                      (~2 min)
python3 verify_pair.py 44 71 79 1 1     # independent verification of the C44 pair
python3 all_t.py                         # every positive t through C60                             (31 s)
python3 spiral_par.py 62 64 ... 80       # parallel generator (10 cores), same output format         (~4 h to C80)
python3 all_t_par.py 62 64 ... 80        # parallel all-t classification                            (~21 min)
```
Logs: `generation.log`, `census.log`, `all_t.log`; C62-C80: `generation_62_80.log`, `all_t_62_80.log`. The pair is saved in `pair_C44_71_79_t1-1.json`.

## The generator

Written from scratch (no third-party fullerene software): spiral windup on the dual triangulation, depth-first over
the degree sequence with pruning, isomers identified by a canonical planar code (least BFS numbering over all
directed edges and both orientations of the rotation system). Every fullerene below 380 atoms has a spiral, so the
search is complete in this range.

**Isomer counts equal OEIS A007894 for every size from C₂₀ to C₆₀:** 1, 0, 1, 1, 2, 3, 6, 6, 15, 17, 40, 45, 89,
116, 199, 271, 437, 580, 924, 1,205, 1,812; 5,770 isomers in all.

## The census

For each dual and each t ∈ {0, 1/2, 1, 1/4, 2, 1/3, 3}: the characteristic polynomial of qA + pD (t = p/q) modulo
2³¹ − 1 as a fingerprint, each collision confirmed with exact integer characteristic polynomials, and every
confirmed pair tested for cospectrality at all t (40 random t modulo two primes, then exact at 0..N).

| Size | t = 0 (adjacency) | t = 1/2 (authors' choice) | t = 1 (A + D) | other t tested | all t |
|---|---:|---:|---:|---:|---:|
| C₂₈ – C₄₀ | 0 | 0 | 0 | 0 | 0 |
| C₄₂ | 1 | 0 | 0 | 0 | 0 |
| C₄₄ | 1 | 0 | **1** | 0 | 0 |
| C₄₆ – C₄₈ | 0 | 0 | 0 | 0 | 0 |
| C₅₀ | 1 | 0 | 0 | 0 | 0 |
| C₅₂ | 0 | 0 | 0 | 0 | 0 |
| C₅₄ | 3 | 0 | 0 | 0 | 0 |
| C₅₆ – C₅₈ | 0 | 0 | 0 | 0 | 0 |
| C₆₀ | 2 | 0 | 0 | 0 | 0 |

Adjacency-cospectral duals (t = 0) occur, as Fowler and Duncan and Bille et al. reported; t = 0 lies outside the
conjecture's range. Our C₄₄ adjacency pair is isomers 36 and 37 in generation order (0-based); Bille et al. name
"C₄₄,37 and C₄₄,38" for a related matrix. If our order matches the Atlas spiral numbering these are the same cages
(not checked).

## The C₄₄ pair: Conjecture 3 fails on the whole diagonal α = β

Isomers 71 and 79 of C₄₄ (0-based generation order; face lists in `pair_C44_71_79_t1-1.json`), verified by
`verify_pair.py`, which shares only the determinant and interpolation routines with the census:
- both are simple sphere triangulations with 12 vertices of degree 5 and 12 of degree 6, whose duals are
  3-connected cubic graphs: fullerenes C₄₄, each with 9 pentagon–pentagon adjacencies (non-IPR);
- they are not isomorphic: tr A⁶ = 40,386 versus 40,362;
- **det(xI − A − D) is the same integer polynomial for both** (all 25 coefficients; constant term
  71,700,225,443,187,200);
- numerically, ch_{α,α} agrees to 12–15 significant digits at α = 0.3, 0.5, 0.9, and the characters differ off the
  diagonal (for example 216.63595 vs 216.63359 at (1/2, 1/4)).

Since the character is a function of the spectrum of αA + βD = α(A + D) when α = β,
**ch_{α,α}(T₇₁) = ch_{α,α}(T₇₉) for every α**, in particular for every α ∈ (0,1) and at rational points such as
(1/2, 1/2). This refutes Conjecture 3 on an entire segment of parameters, without continuity arguments or
transcendental parameters, and with a smaller cage (C₄₄) than the pilot (C₆₀). They are not cospectral for every t
(not generalized cospectral), and they are not adjacency-cospectral.

A + D is the signless Laplacian of the dual. So the result can be stated purely in graph-theoretic terms: **there are
non-isomorphic dual fullerenes (C₄₄) with the same signless Laplacian spectrum.** Whether this is already known
should be checked (novelty-log item).

## Question D at the authors' parameters

At t = 1/2, that is (α, β) = (1/2, 1/4), no two non-isomorphic dual fullerenes up to C₆₀ are cospectral for 2A + D.
By Theorem B, **Conjecture 3 holds at (1/2, 1/4) for all fullerenes with at most 60 atoms.** The same holds at
t = 1/4, 1/3, 2, 3 in this range; t = 1 fails at C₄₄.

## Every positive t, through C₆₀ (`all_t.py`, log `all_t.log`)

Independent of evaluation01's `check_positive_ratios.py` (not used or read). With M(t) = A + t(D − 6I) = A − tP
(P the pentagon indicator; the shift preserves cospectrality), two duals on N vertices are cospectral for A + tD iff
τₖ(t) = tr M(t)ᵏ agree for k = 1..N (Newton). For each same-size pair the gcd of pₖ = τₖ(G) − τₖ(H) is accumulated
over k; the pair is excluded at the first k where the gcd has no positive real root (Descartes, then an exact Sturm
count). τₖ for k ≤ 12 from int64 matrix powers at t = 0..12 with exact interpolation (entry bound asserted); higher
k exactly for survivors. Root counting and gcds unit-tested on known polynomials.

**Result: of the 3,124,695 same-size pairs of dual fullerenes C₂₀–C₆₀, 3,124,694 are cospectral for A + tD at no
t > 0. The single exception is C₄₄ isomers 71 and 79, whose gcd is t − 1: cospectral exactly at t = 1.** (31 s.)

| first excluding order k | 4 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|
| pairs (this program) | 2,629,640 | 214,692 | 268,176 | 10,745 | 1,424 | 17 |
| pairs (evaluation01) | 2,629,640 | 214,687 | 268,103 | 10,085 | 2,158 | 19 (and 2 at k = 11) |

Same pair total, same single survivor, same counts at k = 4. From k = 6 on, evaluation01 excludes some pairs later;
that is consistent with a stricter stopping rule there (for example also requiring no root at t = 0, or a constant
gcd). It affects only the order at which pairs are excluded, not the classification.

With Theorem B: **for every algebraic α, β ∈ (0,1), the (α, β)-character separates all fullerenes with at most 60
atoms, except the C₄₄ pair 71, 79 when α = β.** (Different sizes are always separated at algebraic parameters.)
The qualification "algebraic" is necessary: the C₆₀ pilot pair has equal characters at a transcendental β.

For the C₄₄ pair itself: with M(t), the trace differences vanish for k ≤ 5 and p₆(t) = 24(1 − t³) =
24(1 − t)(1 + t + t²), p₇(t) = 84t(t − 1)(t² + t − 1), so t = 1 is the only positive candidate, as found. Its
pentagon-adjacency graphs differ (isomer 71: two triangles and three edges; isomer 79: three 4-vertex trees, no
triangle), a computation-free proof of non-isomorphism.

## Next

1. Novelty: search for signless Laplacian (Q-) cospectral fullerene duals or triangulations, and whether the C₄₄ pair
   is known.
2. Done (all_t.py, above): through C₆₀ the only positive t is t = 1, for the C₄₄ pair.
3. Done (below): extended through C₈₀; still only the C₄₄ pair.
4. Structure: done in [C44_STRUCTURE.md](C44_STRUCTURE.md). Both duals have rotation group D₃ acting freely (4 orbits
   of 6); Q splits into A₁, A₂ (4 × 4 each) and E blocks, and the two duals are cospectral block by block, on
   different base graphs. Family: open.

## Through C₈₀ (December 12, 2026: `spiral_par.py`, `all_t_par.py`)

`spiral_par.py` runs the same spiral windup split across 10 processes by the first 10 spiral faces (5/6 prefixes),
deduplicates with a faster canonical code (least BFS code rooted only at pentagons with the minimal local invariant,
which is still an isomorphism invariant choice), and merges chunks in prefix order, so the output is in the same
order as `spiral_gen.py`. On C₂₀–C₆₀ its isomer files are byte-identical to `spiral_gen.py`'s.
`all_t_par.py` is `all_t.py` with the order-4 test vectorised and the pairs split across processes; on C₂₀–C₆₀ its
output is identical to `all_t.log`.

**Isomer counts equal OEIS A007894 for every size from C₆₂ to C₈₀:** 2,385, 3,465, 4,478, 6,332, 8,149, 11,190,
14,246, 19,151, 24,109, 31,924 (125,429 isomers; 11.6 million spirals at C₈₀).

**Result: of the 1,219,716,502 same-size pairs C₆₂–C₈₀, none is cospectral for A + tD at any t > 0.** Every pair is
excluded by order 13 (one C₈₀ pair needs k = 13, eleven need 12).

| first excluding order k | 4 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| pairs C₆₂–C₈₀ | 1,021,397,959 | 115,681,303 | 76,151,559 | 5,231,209 | 1,245,856 | 7,886 | 698 | 31 | 1 |

Together with C₂₀–C₆₀: **of all 1,222,841,197 same-size pairs of fullerenes with at most 80 atoms, the C₄₄ pair at
t = 1 is the only one cospectral for A + tD at some t > 0.** So for every algebraic α, β ∈ (0,1) the character
separates all fullerenes with at most 80 atoms except that pair when α = β; in particular (1/2, 1/4) works through
C₈₀.
