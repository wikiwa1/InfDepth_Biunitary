# Connection file format (version 1)

Each connection is stored twice, with the same content:

* `connections/NAME.txt`: the human-readable source, with comments.
* `connections/NAME.json`: generated from the `.txt` file with
  `python biunitary.py convert connections/NAME.txt connections/NAME.json`.

`biunitary.py` reads both formats and runs the same checks on them.

## Conventions

The files describe a commuting square of finite-dimensional C\*-algebras

```
        A10  --K-->  A11
         ^            ^
         G            G
         |            |
        A00  --H-->  A01
```

as in Section 4 of the paper (equation (4.1)). Both vertical inclusions are
described by the same bipartite graph `G`.

* **even** vertices (black in the paper, `V+`) label the minimal central
  projections of `A00` and `A01`;
* **odd** vertices (white in the paper, `V-`) label those of `A10` and `A11`.

| graph | inclusion            | edges go from | to   |
|-------|----------------------|---------------|------|
| `G`   | `A00 ⊂ A10`, `A01 ⊂ A11` | even      | odd  |
| `H`   | `A00 ⊂ A01`          | even          | even |
| `K`   | `A10 ⊂ A11`          | odd           | odd  |

`H` and `K` may have multiple edges. `G` is listed with multiplicities too,
although in the paper it is always simple.

**The unitary `u`.** For `p` in `A00`, `q` in `A10`, `r` in `A01` and `s` in `A11`
such that `p - r - s - q - p` is a cycle (`p-r` in `H`, `r-s` in `G`,
`s-q` in `K`, `q-p` in `G`), the sub-block `u^(p,s)_(q,r)` is a
`K(q,s) × H(p,r)` matrix. Its `(i,j)` entry is attached to the `i`-th edge `q-s`
of `K` and the `j`-th edge `p-r` of `H`. The summand `u^(p,s)` collects these
sub-blocks: rows `(q,i)` and columns `(r,j)`, in the order the vertices are
listed.

**The unitary `v`** is *not* stored. It is computed from the bi-unitary
condition (4.3):

```
v^(q,r)_(p,s) = w(p,q,r,s) · (u^(p,s)_(q,r))^*,
w(p,q,r,s)    = sqrt( lambda(p) lambda(s) / (lambda(q) lambda(r)) ),
```

where `lambda` is the Perron–Frobenius vector in the file. Storing only `u`
means `u` and `v` cannot disagree. The connection is bi-unitary when every
summand of `u` and every summand of `v` is unitary.

**The Perron–Frobenius vector** is normalized as in the paper:
`lambda(odd)` is an eigenvector of `G^t G` and `lambda(even) = G lambda(odd)`.
Only ratios enter `w`, so any positive multiple works.

## Values

Entries of `u`, values of `lambda` and constants are exact expressions built
from:

* non-negative integers (no decimals);
* `+  -  *  /`, powers `^` (or `**`), and parentheses;
* `sqrt(x)`;
* `realroot(k, c_n, ..., c_1, c_0)`: the `k`-th smallest real root of
  `c_n x^n + ... + c_1 x + c_0` (rational coefficients), e.g.
  `realroot(3, 1, -8, 17, -5)` is the largest root of `x^3 - 8x^2 + 17x - 5`;
* `I` (the imaginary unit), and any constant defined with `const`.

Multiplication must be written explicitly (`3*d`, not `3d`). Examples:
`-1/sqrt(2)`, `sqrt((1+d)/8)`, `(-3+d)/2`, `sqrt(t*(t-3)/2)`.

The parser is a small grammar, not `eval`, so reading a file never runs code.

## The `.txt` format

The file is read line by line. Everything after `#` is a comment, and blank lines
are ignored. Each remaining line starts with a keyword:

| line                                  | meaning |
|---------------------------------------|---------|
| `format 1`                            | format version (required) |
| `name NAME`                           | identifier of the connection |
| `meta KEY VALUE...`                   | free-form metadata. `meta index EXPR` is checked against `‖G‖²` |
| `even V1 V2 ...`                      | even vertices, in order |
| `odd W1 W2 ...`                       | odd vertices, in order |
| `const NAME = EXPR`                   | named constant, e.g. `const d = sqrt(17)`; may use earlier constants |
| `G FROM TO MULT`                      | edge of `G` (even → odd) with multiplicity |
| `H FROM TO MULT`                      | edge of `H` (even → even) |
| `K FROM TO MULT`                      | edge of `K` (odd → odd) |
| `lambda VERTEX EXPR`                  | Perron–Frobenius value |
| `u P S Q R I J EXPR`                  | entry `(I,J)` of `u^(P,S)_(Q,R)`, 1-based |

Edges that are absent have multiplicity 0. Every entry of `u`, including zeros,
must be listed. The checker rejects missing entries, entries outside the block
structure, and duplicates.

## The `.json` format

```json
{
  "format": 1,
  "name": "small_double_broom",
  "meta": {"paper": "...", "section": "...", "index": "5"},
  "vertices": {"even": ["A", "B"], "odd": ["a3", "..."]},
  "constants": {"d": "sqrt(17)"},
  "graphs": {
    "G": [{"from": "A", "to": "a3", "multiplicity": 1}, "..."],
    "H": ["..."],
    "K": ["..."]
  },
  "lambda": {"A": "5", "...": "..."},
  "u": [
    {"p": "A", "s": "a0", "q": "a0", "r": "A", "entries": [["1", "0", "0"], ["0", "1", "0"]]},
    "..."
  ]
}
```

Each item of `"u"` is one sub-block `u^(p,s)_(q,r)`, given as a list of rows.
Values are strings in the expression syntax above, so they stay exact.
