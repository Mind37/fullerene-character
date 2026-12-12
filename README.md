# Counterexamples to the fullerene character conjecture and a spectral classification through C₈₀

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25110921.svg)](https://doi.org/10.5281/zenodo.25110921)

Archived at Zenodo: [10.5281/zenodo.25110921](https://doi.org/10.5281/zenodo.25110921) always resolves to the latest
version.
- **Version 1.0.2** extends the classification (Theorem 3) from C₆₀ to C₈₀: parallel generator and classifier,
  isomer lists C₆₂–C₈₀ (gzipped), logs, and the revised paper: [10.5281/zenodo.25129830](https://doi.org/10.5281/zenodo.25129830).
- **Version 1.0.1** adds this DOI to the paper; the code is unchanged.
- **Version 1.0.0** is [10.5281/zenodo.25110922](https://doi.org/10.5281/zenodo.25110922).

Bille, Buchstaber and Spodarev ([J. Chem. Inf. Model. 65 (2025), 2911–2923](https://doi.org/10.1021/acs.jcim.4c01997),
[arXiv:2410.19322](https://arxiv.org/abs/2410.19322)) defined the (α, β)-character
ch_{α,β}(T) = tr exp(αA + βD) of a dual fullerene graph T (A adjacency, D degrees) and conjectured that for all
α, β ∈ (0, 1) it distinguishes every pair of non-isomorphic fullerenes (Conjecture 3, Open Problem 4; also Open
Problem 6 of Bille's dissertation).

This repository holds the paper [`paper/fullerene-character.pdf`](paper/fullerene-character.pdf) and every program
behind it. The results:

- **Theorem 1.** The C₄₄ isomers 72 and 80 (canonical spirals `1 2 3 10 11 13 14 16 17 20 22 24` and
  `1 2 4 7 9 13 17 18 19 21 22 23`) have non-isomorphic duals with the same signless Laplacian polynomial
  det(xI − A − D). So their characters agree for every α = β, and the conjecture fails along the whole diagonal,
  including rational points such as (1/2, 1/2). Both duals carry a free D₃ action; the coincidence splits into two
  4 × 4 and one degree-8 identity.
- **Theorem 2.** At algebraic α ≠ 0, β, two characters are equal iff the duals are cospectral for A + (β/α)D
  (Lindemann–Weierstrass).
- **Theorem 3.** Among all 1,222,841,197 same-size pairs of fullerenes C₂₀–C₈₀, the C₄₄ pair at t = 1 is the only
  one cospectral for A + tD at any t > 0. Hence, at algebraic parameters, the character separates every fullerene up
  to C₈₀ except that pair on the diagonal; in particular the recommended (1/2, 1/4) works through C₈₀.
- **Proposition 5.** Two C₆₀ isomers (1789 and 1804) related by Stone–Wales transformations have equal characters at
  α = 9/10 and some β ∈ (3/10, 7/20), which is transcendental.

**Numbering.** The paper numbers isomers from 1 in the order of their canonical spirals (the *Atlas of Fullerenes*
convention). The programs and data files number them from 0 in the same order: C₄₄ isomers 71 and 79 here are 72 and
80 in the paper; C₆₀ isomers 1788 and 1803 are 1789 and 1804.

## Check the main counterexample in two seconds

```
python3 independent/c44_rebuild.py
```

Standard library only. From the two spirals alone it rebuilds both duals, checks that they are fullerene duals
(3-connected cubic duals with twelve pentagons), proves non-isomorphism from the pentagon clusters, and compares
det(xI − A − D) computed exactly by the Faddeev–LeVerrier recursion.

## Everything else

| Command | What it does | Time |
|---|---|---|
| `python3 census/all_t.py 60 58 56 54 52 50 48 46 44 42 40 38 36 34 32 30 28 26 24 20` | Theorem 3 through C₆₀: every t > 0 for every same-size pair (needs NumPy) | ~30 s |
| `python3 census/all_t_par.py 62 64 66 68 70 72 74 76 78 80` | Theorem 3, C₆₂–C₈₀ (10 processes; reads the gzipped lists) | ~21 min |
| `python3 census/cospectral.py 28 30 … 60` | census at seven fixed t (modular fingerprints, exact confirmation) | ~2 min |
| `python3 census/verify_pair.py 44 71 79 1 1` | the C₄₄ pair once more, with numerical characters on and off the diagonal (NumPy) | ~2 s |
| `python3 census/c44_symmetry.py` | the D₃ isotypic decomposition of A + D for both duals | ~1 s |
| `python3 census/spiral_gen.py 20 24 26 … 60` | regenerate all isomers C₂₀–C₆₀ by face spirals; counts equal OEIS A007894 | ~27 min |
| `python3 census/spiral_par.py 62 64 … 80` | the same search split over 10 processes (identical output on C₂₀–C₆₀); C₆₂–C₈₀ counts equal OEIS A007894. Writes uncompressed `isomers_C<n>.txt` | ~4.5 h |
| `python3 independent/reconstruct.py && python3 independent/algebra.py` | Proposition 5: the C₆₀ pair from face lists, the certificate, and gcd 1 of det(xI − A − tD) differences | ~10 s |
| `paper/build.sh` | the figure (checked), then pandoc and tectonic | |

## Contents

| Path | What it is |
|---|---|
| `paper/` | The paper: Markdown source, generated LaTeX and PDF, the figure script and its output. |
| `census/` | Our own fullerene generator (`spiral_gen.py`, parallel driver `spiral_par.py`), the isomer lists `isomers_C<n>.txt` (C₆₂–C₈₀ as `.txt.gz`; oriented triangle lists of the duals, spiral order), the fixed-t census, the all-t classification (`all_t.py`, parallel `all_t_par.py`), the C₄₄ structure scripts, logs and notes (`RESULTS.md`, `C44_STRUCTURE.md`). |
| `independent/` | Programs that share no code with `census/`: the C₄₄ rebuild from spirals, the C₆₀ pair from face lists, exact characteristic polynomials and the transcendence step; logs and `RESULTS.md`. |
| `fullerene_certificate.py`, `check_crossing.py` | The original pilot certificate for the C₆₀ crossing (reproduced independently in `independent/`). |

## License and citation

Code: MIT License (see `LICENSE`). The paper in `paper/` is © 2026 Bill Parker. It is included so the archive is
self-contained.

If you use this, please cite the paper and this archive (see `CITATION.cff`).
