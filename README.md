# Bi-unitary connections for *New hyperfinite subfactors with infinite depth*

Companion files for

> D. Bisch and J. Cáceres, *New hyperfinite subfactors with infinite depth*,
> [arXiv:2509.00227](https://arxiv.org/abs/2509.00227).

The paper builds several nondegenerate commuting squares by hand by writing
down bi-unitary connections. This repository gives each connection in
machine-readable form, along with a script that checks it independently with
exact arithmetic.

## Connections

| file | paper | index |
|------|-------|-------|
| `connections/small_double_broom` | §4.2, Figures 9–10 | 5 |
| `connections/medium_double_broom` | §4.3 | 3 + √3 |
| `connections/large_double_broom` | §4.4, Appendix A | (5 + √17)/2 |
| `connections/quipu` | §4.5 | ≈ 4.37720 |

Each connection comes in two equivalent formats: a commented plain-text file
(`.txt`) and a JSON file (`.json`) generated from it. See [FORMAT.md](FORMAT.md).

## Quick start

Requires Python ≥ 3.9 and [SymPy](https://www.sympy.org).

```
pip install -r requirements.txt
python biunitary.py check connections/*.txt connections/*.json
```

To look at a single summand of `u` or `v`, with rows and columns labelled by
vertices:

```
$ python biunitary.py show connections/small_double_broom.txt u A a0
u^(A,a0)   rows (q,i), columns (r,j)
       A.1  A.2         A.3          B
  a3 |   0    0   sqrt(2)/2  sqrt(2)/2
  a2 |   0    0  -sqrt(2)/2  sqrt(2)/2
a0.1 |   1    0           0          0
a0.2 |   0    1           0          0
```

(`A.3` is the third of the three edges `A–A` of `H`.) `v` summands are shown
the same way, e.g. `python biunitary.py show connections/small_double_broom.txt v a0 B`.

## What is checked

For each file, `biunitary.py check` reads the graphs `G`, `H`, `K`, the
Perron–Frobenius vector `λ` and the entries of `u`, and verifies:

1. **Data integrity.** Every label is a vertex of the right type, and every value
   parses.
2. **Commuting square.** `GK = HG`, and `GᵗH = KGᵗ` (nondegeneracy). `G`, `H`
   and `K` are connected, and `‖H‖ = ‖K‖`. The index `‖G‖²` is computed exactly and
   compared with the stated one. Irreducibility follows from Wenzl's criterion
   (a vertex of degree 1 in `G`).
3. **Perron–Frobenius vector.** `λ > 0`, `λ(even) = G λ(odd)` and
   `GᵗG λ(odd) = ‖G‖² λ(odd)`.
4. **Block structure.** The block structure of `u` is derived from the graphs.
   The file must give every entry, and nothing else.
5. **Bi-unitarity.** Every summand `u^(p,s)` is unitary. `v` is *computed* from
   `u` by `v^(q,r)_(p,s) = w(p,q,r,s)·(u^(p,s)_(q,r))*` with
   `w = sqrt(λ(p)λ(s)/(λ(q)λ(r)))`, and every summand `v^(q,r)` is unitary.

Every identity is proved with exact arithmetic. When all numbers involved are
square roots of elements of `K = Q` or of `K = Q(θ)` with θ given by
`realroot(...)` (as for the quipu), the difference is written as `Σ c_k √r_k` with
`c_k, r_k ∈ K`; terms whose radicands differ by a square of `K` are combined
(the square root is verified exactly in `K`), and the identity holds when every
group cancels in `K`, which is a computation with polynomials modulo the
minimal polynomial of θ. Otherwise the script falls back to exact
simplification, or to showing that the minimal polynomial of the difference
is `z`. Floating point is used only to reject quickly a value that is
visibly nonzero, and to guess a square root in `K` that is then verified
exactly. It is never enough to pass a check, so an identity that cannot be
proved exactly is a failure.

The script exits with status 0 only if every check passes.

## Repository layout

```
biunitary.py      reader/writer for both formats, checker, and `show`
FORMAT.md         specification of the connection files
connections/      one .txt and one .json file per connection
```

## Citation

If you use these files, please cite the paper above. Citation metadata for the
repository itself is in [CITATION.cff](CITATION.cff).
