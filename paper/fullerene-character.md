---
title: "Counterexamples to the fullerene character conjecture and a spectral classification through C$_{80}$"
author: '`Bill Parker\\[2pt]\small Mind37`{=latex}'
date: "December 12, 2026"
documentclass: article
classoption: [11pt]
geometry: margin=1in
numbersections: true
colorlinks: true
linkcolor: blue
urlcolor: blue
header-includes: |
  \usepackage{amsmath,amssymb,amsthm}
  \usepackage{booktabs}
  \usepackage{needspace}
  \usepackage{tikz}
  \newtheorem{theorem}{Theorem}
  \newtheorem{proposition}[theorem]{Proposition}
  \newtheorem{lemma}[theorem]{Lemma}
  \newtheorem{corollary}[theorem]{Corollary}
  \theoremstyle{definition}
  \newtheorem{definition}[theorem]{Definition}
  \theoremstyle{remark}
  \newtheorem{remark}[theorem]{Remark}
abstract: |
  Bille, Buchstaber and Spodarev introduced the $(\alpha, \beta)$-character
  $\operatorname{ch}_{\alpha,\beta}(T) = \operatorname{tr}\exp(\alpha A + \beta D)$ of a dual fullerene graph $T$,
  with adjacency matrix $A$ and degree matrix $D$, and conjectured that for all $\alpha, \beta \in (0,1)$ it
  distinguishes every pair of non-isomorphic fullerenes (their Conjecture 3 and Open Problem 4; also Open Problem 6 of Bille's dissertation). We show that the
  conjecture is false. Two isomers of C$_{44}$ have dual graphs with the same signless Laplacian spectrum, so their
  characters coincide for every $\alpha = \beta$, including rational values such as $(1/2, 1/2)$. Both duals carry
  a free action of the dihedral group $D_3$, and the coincidence splits into two $4 \times 4$ and one degree-8
  identity. Conversely, by the Lindemann–Weierstrass theorem, at algebraic parameters two characters are equal if
  and only if the dual graphs are cospectral for $A + (\beta/\alpha) D$. Using our own fullerene generator and exact
  polynomial arithmetic we determine every positive ratio $t$ at which two isomers with at most 80 carbon atoms are
  cospectral for $A + tD$: among all 1,222,841,197 pairs, the C$_{44}$ pair at $t = 1$ is the only one. Hence for
  algebraic parameters the character separates all fullerenes up to C$_{80}$ except that pair on the diagonal,
  and in particular the parameters $(1/2, 1/4)$ recommended by the authors work through C$_{80}$. Finally, two
  C$_{60}$ isomers related by Stone–Wales transformations have equal characters at $\alpha = 9/10$ and some
  $\beta \in (3/10, 7/20)$, which must be transcendental; so the restriction to algebraic parameters cannot be
  dropped.
---

# Introduction

A fullerene is a convex polyhedron with only pentagonal and hexagonal faces in which every vertex has degree
three; by Euler's formula it has exactly twelve pentagons. Fullerenes model the closed carbon cages C$_n$, and the
number of isomers grows quickly with $n$: 1,812 for C$_{60}$ alone (OEIS A007894 [9]). Distinguishing and
ordering isomers by cheap numerical invariants has long been a theme of mathematical chemistry. Spectra are the
classical tool: the adjacency spectrum carries the Hückel molecular orbital energies, and since the work of Fowler
and Manolopoulos [8] spectral data have been used to classify isomers and predict their stability. Spectra are not
complete invariants, however. Fowler reported in 2005 that no two fullerene graphs were known to be cospectral, but
that many pairs of fullerenes have cospectral *dual* graphs [7], and Bille, Buchstaber and Spodarev found that such
pairs are common [3].

In a recent survey of open problems on fullerenes [4], Bille, Buchstaber and Spodarev proposed a new invariant. For
the dual graph $T$ of a fullerene (the triangulation with one vertex per face), with adjacency matrix $A$ and
diagonal degree matrix $D$, the *$(\alpha,\beta)$-character* is
$$
\operatorname{ch}_{\alpha,\beta}(T) = \operatorname{tr} \exp(\alpha A + \beta D)
= \sum_{k \ge 0} \frac{\operatorname{tr}(\alpha A + \beta D)^k}{k!} .
$$
It combines the closed-walk counts of all lengths, weighted by the degrees, into one real number. On the strength of
extensive numerical experiments the authors stated:

> **Conjecture 3 of [4].** For $\alpha, \beta \in (0, 1)$ and feasible $n_1, n_2$, let $T_{n_1}, T_{n_2}$ be two
> dual fullerenes. It holds that $T_{n_1} \simeq T_{n_2} \Leftrightarrow
> \operatorname{ch}_{\alpha,\beta}(T_{n_1}) = \operatorname{ch}_{\alpha,\beta}(T_{n_2})$.

and asked, as Open Problem 4, to prove or falsify it. The same conjecture appears as Conjecture 4.9 and Open Problem 6 of Bille's dissertation [2], which also leaves it open. They recommended the parameters $\alpha = 2\beta = 1/2$ for
dual graphs. The character was also proposed as the basis of a linear ordering of all fullerenes.

**Results.** We falsify the conjecture and describe precisely where it holds through C$_{80}$.

\begin{theorem}\label{thm:c44}
The dual graphs $T_{72}$ and $T_{80}$ of the C$_{44}$ isomers with canonical spirals
$$
1\,2\,3\,10\,11\,13\,14\,16\,17\,20\,22\,24 \quad\text{and}\quad 1\,2\,4\,7\,9\,13\,17\,18\,19\,21\,22\,23
$$
(the 72nd and 80th isomers in the spiral order) are not isomorphic, and
$\det(xI - A - D)$ is the same polynomial for both. Consequently
$\operatorname{ch}_{\alpha,\alpha}(T_{72}) = \operatorname{ch}_{\alpha,\alpha}(T_{80})$ for every real $\alpha$, and
Conjecture 3 fails at every pair $(\alpha, \alpha)$ with $\alpha \in (0,1)$.
\end{theorem}

The matrix $A + D$ is the *signless Laplacian* of the dual graph [6], so Theorem \ref{thm:c44} exhibits two
non-isomorphic dual fullerenes with the same signless Laplacian spectrum. Section \ref{sec:c44} explains the
coincidence by a common symmetry.

\begin{theorem}\label{thm:alg}
Let $\alpha \ne 0$ and $\beta$ be algebraic numbers and $t = \beta/\alpha$. For any two dual fullerenes $T, T'$,
$\operatorname{ch}_{\alpha,\beta}(T) = \operatorname{ch}_{\alpha,\beta}(T')$ if and only if $A_T + tD_T$ and
$A_{T'} + tD_{T'}$ have the same eigenvalues with multiplicities. In particular, cages of different sizes never
have equal characters at algebraic parameters.
\end{theorem}

\begin{theorem}\label{thm:census}
Let $T, T'$ be dual graphs of non-isomorphic fullerenes with the same number $n \le 80$ of carbon atoms. If $A_T + tD_T$
and $A_{T'} + tD_{T'}$ are cospectral for some real $t > 0$, then $\{T, T'\} = \{T_{72}, T_{80}\}$ (C$_{44}$) and
$t = 1$. (Computer-assisted.)
\end{theorem}

\begin{corollary}\label{cor:separate}
For all algebraic $\alpha, \beta \in (0, 1)$, the character $\operatorname{ch}_{\alpha,\beta}$ separates all
fullerenes with at most $80$ carbon atoms, except $T_{72}$ and $T_{80}$ when $\alpha = \beta$. In particular,
Conjecture 3 holds at the recommended parameters $(1/2, 1/4)$ for all fullerenes up to C$_{80}$.
\end{corollary}

\begin{proof}
Combine Theorems \ref{thm:alg} and \ref{thm:census}: different sizes are separated by Theorem \ref{thm:alg}, equal
sizes by Theorem \ref{thm:census} with $t = \beta/\alpha$.
\end{proof}

The word *algebraic* cannot be removed.

\begin{proposition}\label{prop:c60}
There are two non-isomorphic C$_{60}$ isomers $G, H$, obtained from icosahedral C$_{60}$ by four, respectively two,
Stone–Wales transformations, and a number $\beta \in (3/10, 7/20)$ with
$\operatorname{ch}_{9/10,\beta}(G) = \operatorname{ch}_{9/10,\beta}(H)$. Every such $\beta$ is transcendental.
\end{proposition}

So the conjecture fails in two different ways: robustly, along a whole segment of rational parameters, by an exact
spectral coincidence (Theorem \ref{thm:c44}); and generically, at transcendental parameters, by continuity
(Proposition \ref{prop:c60}). The second mechanism is available whenever the characters of two cages are ordered
differently at two parameter pairs, which the authors' own data show happens even across sizes [4, Fig. 9].

**Organisation.** Section 2 fixes notation. Section 3 proves Theorem \ref{thm:alg}. Section \ref{sec:c44} proves
Theorem \ref{thm:c44} and explains it. Section \ref{sec:census} describes the computation behind Theorem
\ref{thm:census}, Section \ref{sec:c60} proves Proposition \ref{prop:c60}, and Section \ref{sec:open} lists open
problems.

# Dual fullerenes and spirals

The dual $T$ of a fullerene C$_n$ is a triangulation of the sphere with $N = n/2 + 2$ vertices, twelve of degree
five (the pentagons) and $N - 12$ of degree six (the hexagons). Isomorphisms of fullerenes and of their duals
correspond, so we work with duals throughout, as [4] does.

A *face spiral* lists the faces of a fullerene so that each face after the first two is adjacent to its predecessor
and to the earliest face that still has a free edge; it is determined by the positions of the twelve pentagons.
Every fullerene with fewer than 380 atoms has a face spiral [5]. The *canonical spiral* is the lexicographically
least list of pentagon positions over all spirals of the cage, and ordering the isomers of C$_n$ by their canonical
spirals gives the numbering of the *Atlas of Fullerenes* [8]. A *Stone–Wales transformation* [10] rotates the edge
shared by two hexagons that are each adjacent to two pentagons; in the dual it is the flip of an edge $ab$ with
$\deg a = \deg b = 6$ whose opposite vertices $c, d$ have degree five.

For a dual $T$ and a real $t$ we write $Q_t = A + tD$. Two duals are *cospectral for $Q_t$* if these matrices have
the same characteristic polynomial; for $t = 1$, $Q_1$ is the signless Laplacian.

# Algebraic parameters

\begin{proof}[Proof of Theorem \ref{thm:alg}]
The entries of $\alpha A + \beta D$ are algebraic, so its characteristic polynomial has algebraic coefficients and
its eigenvalues $\lambda_1, \dots, \lambda_m$ are algebraic numbers; likewise $\mu_1, \dots, \mu_{m'}$ for $T'$.
Then
$$
\operatorname{ch}_{\alpha,\beta}(T) - \operatorname{ch}_{\alpha,\beta}(T')
= \sum_i e^{\lambda_i} - \sum_j e^{\mu_j} = \sum_{\nu} c_\nu e^{\nu},
$$
where $\nu$ runs over the distinct numbers among the $\lambda_i$ and $\mu_j$, and $c_\nu \in \mathbb{Z}$ is the
multiplicity of $\nu$ among the $\lambda_i$ minus its multiplicity among the $\mu_j$. By the Lindemann–Weierstrass
theorem in Baker's form (if $\nu_1, \dots, \nu_r$ are distinct algebraic numbers and $c_1, \dots, c_r$ algebraic
numbers not all zero, then $\sum c_k e^{\nu_k} \ne 0$ [1, Theorem 1.4, p. 6]), equality forces every $c_\nu = 0$. So the
eigenvalue multisets of $\alpha A_T + \beta D_T$ and $\alpha A_{T'} + \beta D_{T'}$ agree, in particular $m = m'$,
and dividing by $\alpha$ gives cospectrality for $A + tD$. The converse holds because the character is a function of
the spectrum.
\end{proof}

\begin{remark}
The theorem turns Conjecture 3 at algebraic parameters into the purely algebraic statement that no two
non-isomorphic dual fullerenes are cospectral for $A + tD$. Moreover, if two duals have different bivariate
polynomials $\det(xI - A - tD)$, they are cospectral for only finitely many $t$, all algebraic; then every pair
$(\alpha, \beta)$ at which their characters coincide has $\alpha$ or $\beta$ transcendental.
\end{remark}

# The C$_{44}$ pair {#sec:c44}

\begin{figure}[ht]
\centering
\input{figure_c44.tex}
\caption{Schlegel diagrams of the C$_{44}$ isomers 72 and 80 (Tutte embeddings with a hexagon as the outer face).
Pentagons are shaded by cluster: two triangles of pentagons and three adjacent pairs (isomer 72), three paths of four
pentagons (isomer 80).}
\label{fig:c44}
\end{figure}

**Non-isomorphism.** Call two pentagons adjacent if they share an edge; in the dual this is the subgraph induced by
the degree-five vertices. Both isomers have nine pairs of adjacent pentagons, but they are arranged differently
(Figure \ref{fig:c44}): in isomer 72 they form two triangles and three disjoint edges, $2C_3 \sqcup 3K_2$; in isomer
80 three paths, $3P_4$. An isomorphism of duals preserves degrees, hence these subgraphs, so $T_{72} \not\simeq
T_{80}$. (Their adjacency spectra also differ; for instance $\operatorname{tr} A^6$ is $40{,}386$ and $40{,}362$.)

**Cospectrality.** The characteristic polynomial $\det(xI - A - D)$ of both duals is
\begin{align*}
& x^{24} - 132x^{23} + 8280x^{22} - 328488x^{21} + \cdots \\
&\qquad + 907359322107042432x^2 - 369599465091815040x + 71700225443187200,
\end{align*}
and all 25 coefficients agree (Section \ref{sec:verify}). This proves Theorem \ref{thm:c44}, since
$\alpha A + \alpha D = \alpha(A + D)$.

**Why: a common symmetry.** Both duals are invariant under a group of rotations isomorphic to the dihedral group
$D_3$ of order 6 (isomer 72 also has six reflections; isomer 80 is chiral), and in both cases $D_3$ acts freely on
the 24 dual vertices, with four orbits of six. Each dual is therefore a six-fold regular cover of a four-vertex
quotient, and $Q_1 = A + D$ commutes with the action, so it decomposes along the irreducible representations of
$D_3$: the trivial one $A_1$, the sign $A_2$, and the two-dimensional $E$, with isotypic components of dimensions
4, 4 and 16. With respect to orbit representatives, the restrictions to the $A_1$ and $A_2$ components are

\begin{center}
\begin{tabular}{lcc}
\toprule
& isomer 72 & isomer 80 \\
\midrule
$A_1$ & $\begin{pmatrix} 7&2&1&0\\ 2&6&2&2\\ 1&2&7&2\\ 0&2&2&6 \end{pmatrix}$ &
$\begin{pmatrix} 6&2&1&1\\ 2&7&2&1\\ 1&2&5&2\\ 1&1&2&8 \end{pmatrix}$ \\[16pt]
$A_2$ & $\begin{pmatrix} 7&2&1&0\\ 2&6&2&0\\ 1&2&5&0\\ 0&0&0&4 \end{pmatrix}$ &
$\begin{pmatrix} 4&0&1&1\\ 0&5&0&-1\\ 1&0&5&2\\ 1&-1&2&8 \end{pmatrix}$ \\
\bottomrule
\end{tabular}
\end{center}

and a direct computation gives the characteristic polynomials $x^4 - 26x^3 + 236x^2 - 892x + 1192$ for both $A_1$
blocks and $x^4 - 22x^3 + 170x^2 - 556x + 656$ for both $A_2$ blocks. On the $E$ components (dimension 16, each
eigenvalue twice) the characteristic polynomial is $f(x)^2$ for both, with
$$
f(x) = x^8 - 42x^7 + 753x^6 - 7532x^5 + 46009x^4 - 175902x^3 + 411439x^2 - 538836x + 302810 .
$$
So the 24-dimensional coincidence consists of three smaller ones. The two quotient graphs are different (that of
isomer 80 joins its two pentagon orbits; that of isomer 72 has a loop of order three at a pentagon orbit, which lifts
to its two pentagon triangles), so the pair is not obtained from one base graph by two related voltage assignments.

**Only $t = 1$.** Shifting by $-6tI$ does not change cospectrality, and $A + t(D - 6I) = A - tP$ with $P$ the
diagonal indicator of the pentagons. For the two duals the traces $\operatorname{tr}(A - tP)^k$ agree for
$k \le 5$, and
$$
\operatorname{tr}(A - tP)^6\big|_{T_{72}} - \operatorname{tr}(A - tP)^6\big|_{T_{80}} = 24(1 - t^3) = 24(1-t)(1+t+t^2),
$$
whose only positive root is $t = 1$. At $t = 0$ this is the difference $40{,}386 - 40{,}362$ of the sixth adjacency
moments.

# Every positive ratio through C$_{80}$ {#sec:census}

**Generation.** We generated all fullerenes C$_{20}$ to C$_{80}$ with our own program: a depth-first search over face
spirals in the dual (each new vertex attached to the previous one and to the oldest open boundary vertex, with
pruning as soon as a degree is exceeded or a saturated vertex is stranded inside the boundary), with isomers
identified by a canonical code of the planar embedding (the least breadth-first numbering over all directed edges
and both orientations). Since every fullerene below 380 atoms has a spiral [5], the search is complete. The numbers
of isomers agree with OEIS A007894 [9] for every $n$ from 20 to 80: 131,199 isomers in all, 31,924 of them C$_{80}$.
Beyond C$_{60}$ the same search was split into independent pieces by the first ten faces of the spiral and run in
parallel; on C$_{20}$ to C$_{60}$ this parallel version reproduces the output of the serial one exactly.

**Reduction to polynomials.** For a dual on $N$ vertices let $\tau_k(t) = \operatorname{tr}(A - tP)^k$, an integer
polynomial of degree at most $k$. Two duals on $N$ vertices are cospectral for $A + tD$ exactly when their
$\tau_1, \dots, \tau_N$ agree at $t$ (Newton's identities). For a pair, let $p_k$ be the difference of the $\tau_k$
and $g_k = \gcd(p_1, \dots, p_k)$ over $\mathbb{Q}$. The pair is cospectral at some $t > 0$ if and only if $g_N$ has a
positive real root, and we may stop at the first $k$ where $g_k$ has none.

**Computation.** The $\tau_k$ for $k \le 12$ were obtained from integer matrix powers at $t = 0, \dots, 12$ and exact
interpolation (the entries stay below $2^{62}$, which the program checks), and higher $\tau_k$ exactly when needed.
Positive real roots were counted exactly, by Descartes' rule of signs and, when that is inconclusive, by Sturm
sequences over $\mathbb{Q}$. The result:

\begin{center}
\begin{tabular}{lrrrr}
\toprule
first excluding order $k$ & C$_{28}$--C$_{60}$ & C$_{62}$--C$_{80}$ & total \\
\midrule
4 & 2,629,640 & 1,021,397,959 & 1,024,027,599 \\
6 & 214,692 & 115,681,303 & 115,895,995 \\
7 & 268,176 & 76,151,559 & 76,419,735 \\
8 & 10,745 & 5,231,209 & 5,241,954 \\
9 & 1,424 & 1,245,856 & 1,247,280 \\
10 & 17 & 7,886 & 7,903 \\
11 & & 698 & 698 \\
12 & & 31 & 31 \\
13 & & 1 & 1 \\
\midrule
excluded & 3,124,694 & 1,219,716,502 & 1,222,841,196 \\
\bottomrule
\end{tabular}
\end{center}

All 1,222,841,197 same-size pairs from C$_{28}$ to C$_{80}$ except one are excluded by order 13; the exception is the
C$_{44}$ pair of Theorem \ref{thm:c44}, with $g_N = t - 1$. This proves Theorem \ref{thm:census}. Through C$_{60}$,
an independent program written by a reviewer, using the same reduction, found the same pair total and the same
unique survivor. Beyond C$_{60}$ the pairs were distributed over parallel processes by a version of the program that
reproduces its C$_{20}$--C$_{60}$ output exactly; no pair from C$_{62}$ to C$_{80}$ survives.

**A census at fixed ratios.** As a separate check we fingerprinted every dual by the characteristic polynomial of
$qA + pD$ modulo $2^{31} - 1$ for $t = p/q \in \{0, 1/4, 1/3, 1/2, 1, 2, 3\}$ and confirmed every collision exactly.
At $t = 0$ (adjacency spectra, outside the range of the conjecture) there are cospectral pairs in C$_{42}$, C$_{44}$,
C$_{50}$ (one each), C$_{54}$ (three) and C$_{60}$ (two), in line with [3, 7]. For $t > 0$ the only collision is the
C$_{44}$ pair at $t = 1$, and no pair up to C$_{60}$ is cospectral for every $t$.

# A crossing at a transcendental parameter {#sec:c60}

Let $H$ be obtained from the dual of icosahedral C$_{60}$ by two dual Stone–Wales flips and $G$ from $H$ by two more
(the flips are listed in the archive, Section \ref{sec:verify}). In the spiral order they are isomers 1789 ($H$,
canonical spiral $1\,2\,9\,11\,12\,15\,17\,23\,25\,27\,29\,30$) and 1804 ($G$, canonical spiral
$1\,2\,9\,12\,14\,17\,20\,21\,23\,25\,27\,32$) of C$_{60}$. Both are C$_{60}$ isomers with three pairs of
adjacent pentagons. They are not isomorphic: $\operatorname{tr} A^8$ is 1,475,172 for $G$ and 1,475,156 for $H$.

\begin{proof}[Proof of Proposition \ref{prop:c60}]
Put $\alpha = 9/10$ and $\beta = b/20$, so $\alpha A + \beta D = M/20$ with $M = 18A + bD$, a nonnegative integer
matrix with row sums at most $6(18 + b)$. With $R = 6(18 + b)/20$ and $S_K = \sum_{k \le K}
\operatorname{tr}(M^k)/(20^k k!)$ we have $0 \le \operatorname{ch} - S_K \le 32 R^{K+1}/((K+1)!\,(1 - R/(K+2)))$.
With $K = 32$ and exact rational arithmetic this gives
\begin{align*}
\operatorname{ch}(G) - \operatorname{ch}(H) &\in [-0.0002171076,\ -0.0002169244] && \text{at } \beta = 3/10,\\
\operatorname{ch}(G) - \operatorname{ch}(H) &\in [\phantom{-}0.0027471603,\ \phantom{-}0.0027478728] && \text{at } \beta = 7/20
\end{align*}
(bounds rounded outward). By continuity the difference vanishes at some $\beta$ in between. For the transcendence,
the coefficients of $\det(xI - A - tD)$ as polynomials in $t$ were computed exactly for $G$ and $H$; their
differences have greatest common divisor $1$ over $\mathbb{Q}$, so $G$ and $H$ are cospectral for $A + tD$ at no
complex $t$, and by Theorem \ref{thm:alg} the parameter $\beta$ (with $\alpha = 9/10$ algebraic) is transcendental.
\end{proof}

Near the origin the two characters are ordered the other way: the first trace moment at which $G$ and $H$ differ is
$\operatorname{tr}(\alpha A + \beta D)^6$, with difference $12\alpha^4\beta^2 > 0$. So the set where the characters agree separates a neighbourhood of the origin from the region around $(9/10, 3/10)$.

# Verification and code {#sec:verify}

The main claims were each checked by two programs sharing no code. The C$_{44}$ pair was rebuilt from its canonical
spirals by a separate implementation, which recovers the faces, checks that both graphs are duals of 3-connected
cubic polyhedra with twelve pentagons, confirms the pentagon clusters, and computes $\det(xI - A - D)$ by the
Faddeev–LeVerrier recursion in exact rational arithmetic; the census found the pair through characteristic
polynomials modulo a prime confirmed by exact determinants. The classification of Section \ref{sec:census} through C$_{60}$ was reproduced by an independent program written by a reviewer (same pair total, same survivor); the isomer counts through C$_{80}$ agree with OEIS A007894. The $D_3$ decomposition was computed exactly, by one program, from the automorphisms of the planar embeddings; it explains Theorem \ref{thm:c44} but is not needed for its proof. The C$_{60}$ pair was rebuilt from face lists by a program independent of
the one that found it, and the certificate recomputed from exact characteristic polynomials via Newton's identities,
cross-checked against matrix powers. All programs use exact integer or rational arithmetic for every claim; floating
point appears only in the drawings.

The programs, their outputs and the source of this paper are archived at Zenodo, `\url{https://doi.org/10.5281/zenodo.25110921}`{=latex} (the DOI resolves to the latest version), and maintained on GitHub, `\url{https://github.com/Mind37/fullerene-character}`{=latex}, under the MIT license; the
classification of Section \ref{sec:census} runs in under a minute through C$_{60}$, the generation of all isomers up to
C$_{60}$ in about half an hour; through C$_{80}$, on ten cores, generation takes about four hours and the
classification about twenty minutes.

# Open problems {#sec:open}

1. **The recommended parameters.** Is the character at $(1/2, 1/4)$, equivalently the spectrum of $2A + D$, a complete
   invariant of dual fullerenes? It is up to C$_{80}$.
2. **Families.** Is the C$_{44}$ pair the first of an infinite family of signless-Laplacian-cospectral dual fullerenes,
   for example among cages with a free $D_3$ action, or obtained by inserting hexagonal belts?
3. **Generalized spectra.** Are dual fullerenes determined by the bivariate polynomial $\det(xI - A - tD)$? If so,
   for every transcendental $t$ the spectrum of $A + tD$ separates all fullerenes.
4. **Ordering.** The C$_{60}$ crossing shows that the order induced by the character depends on the parameters.
   Describe the curves along which characters of two given cages agree.

# Acknowledgments {.unnumbered}

The conjecture is Artur Bille's, Victor Buchstaber's and Evgeny Spodarev's. The software, computations and drafting of
this paper were carried out with some assistance from Anthropic Claude Opus 5.5, and an independent check of the
classification and the pentagon-cluster argument came from a review of the work with a second AI system. The author
reviewed the work and takes full responsibility for it.

# References {.unnumbered}

\small

[1] A. Baker, *Transcendental Number Theory*, Cambridge University Press, 1975.

[2] A. Bille, *Spectral Properties of Fullerenes, Graphene and Nanotubes*, Dissertation, Universität Ulm, 2025.

[3] A. Bille, V. Buchstaber and E. Spodarev, Spectral clustering of combinatorial fullerene isomers based on their
facet graph structure, *J. Math. Chem.* 59 (2021), 264--288. arXiv:1910.00846.

[4] A. Bille, V. Buchstaber and E. Spodarev, Some open mathematical problems on fullerenes, *J. Chem. Inf. Model.*
65 (2025), 2911--2923. arXiv:2410.19322.

[5] G. Brinkmann, J. Goedgebeur and B. D. McKay, The generation of fullerenes, *J. Chem. Inf. Model.* 52 (2012),
2910--2918. arXiv:1207.7010.

[6] D. Cvetković, P. Rowlinson and S. K. Simić, Signless Laplacians of finite graphs, *Linear Algebra Appl.* 423
(2007), 155--171.

[7] P. W. Fowler, Cospectrality and the fullerenes, abstract, Canadian Mathematical Society Winter Meeting, 2005.

[8] P. W. Fowler and D. E. Manolopoulos, *An Atlas of Fullerenes*, Clarendon Press, Oxford, 1995.

[9] OEIS Foundation Inc., *The On-Line Encyclopedia of Integer Sequences*, <https://oeis.org>: A007894 (number of
fullerenes with $n$ carbon atoms).

[10] A. J. Stone and D. J. Wales, Theoretical studies of icosahedral C$_{60}$ and some related species, *Chem. Phys.
Lett.* 128 (1986), 501--503.

\normalsize
