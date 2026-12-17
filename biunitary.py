#!/usr/bin/env python3
"""Verify bi-unitary connections on nondegenerate commuting squares.

Companion code for D. Bisch and J. Caceres, "New hyperfinite subfactors with
infinite depth" (arXiv:2509.00227).

A connection file (plain text, see FORMAT.md, or the equivalent JSON) records
the inclusion graphs G, H, K of a commuting square

        A10  --K-->  A11
         ^            ^
         G            G
         |            |
        A00  --H-->  A01

a Perron-Frobenius vector lambda, and the entries of the unitary u.  This
script derives everything else (block structure, the matrix v) and checks the
bi-unitary condition with exact arithmetic.

Usage
    python biunitary.py check   FILE [FILE ...]
    python biunitary.py show    FILE u P S      # print the summand u^(P,S)
    python biunitary.py show    FILE v Q R      # print the summand v^(Q,R)
    python biunitary.py convert IN OUT          # .txt <-> .json
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import sympy as sp

FORMAT_VERSION = 1
NUMERIC_DIGITS = 60          # precision used only to reject visibly nonzero values
NUMERIC_TOL = sp.Float("1e-45")


# --------------------------------------------------------------------------
# A small, safe expression parser (no eval): integers, + - * / ^, parentheses,
# named constants and the functions listed in FUNCTIONS.
# --------------------------------------------------------------------------

def _realroot(k, *coeffs):
    """realroot(k, c_n, ..., c_1, c_0): the k-th smallest real root of c_n x^n + ... + c_0."""
    if not (k.is_Integer and k >= 1) or not all(c.is_Rational for c in coeffs):
        raise ParseError("realroot(k, c_n, ..., c_0) needs an integer k >= 1 and rational coefficients")
    x = sp.Symbol("x")
    roots = sorted(set(sp.real_roots(sp.Poly(list(coeffs), x))), key=lambda r: sp.N(r, 50))
    if k > len(roots):
        raise ParseError(f"realroot: the polynomial has only {len(roots)} real roots")
    return roots[int(k) - 1]


FUNCTIONS = {                       # name: (number of arguments or None if variable, function)
    "sqrt": (1, lambda x: sp.sqrt(x)),
    "realroot": (None, _realroot),
}
BUILTIN_CONSTANTS = {"I": sp.I}

_TOKEN = re.compile(r"\s*(?:(\d+)|([A-Za-z_][A-Za-z0-9_]*)|(\*\*|[-+*/^(),]))")


class ParseError(ValueError):
    pass


def _tokenize(text: str):
    pos, out = 0, []
    text = text.strip()
    while pos < len(text):
        m = _TOKEN.match(text, pos)
        if not m:
            raise ParseError(f"unexpected character {text[pos]!r} in {text!r}")
        num, name, op = m.groups()
        out.append(("num", num) if num else ("name", name) if name else ("op", "^" if op == "**" else op))
        pos = m.end()
    return out


def parse_value(text: str, constants: dict[str, sp.Expr]) -> sp.Expr:
    """Parse an exact expression such as '-sqrt((1+d)/8)' into a SymPy number."""
    toks = _tokenize(text)
    pos = 0

    def peek():
        return toks[pos] if pos < len(toks) else (None, None)

    def take(kind=None, val=None):
        nonlocal pos
        tok = peek()
        if tok[0] is None or (kind and tok[0] != kind) or (val and tok[1] != val):
            raise ParseError(f"expected {val or kind} in {text!r}")
        pos += 1
        return tok

    def expr():
        v = term()
        while peek() in (("op", "+"), ("op", "-")):
            op = take()[1]
            v = v + term() if op == "+" else v - term()
        return v

    def term():
        v = unary()
        while peek() in (("op", "*"), ("op", "/")):
            op = take()[1]
            rhs = unary()
            v = v * rhs if op == "*" else v / rhs
        return v

    def unary():
        if peek() in (("op", "+"), ("op", "-")):
            op = take()[1]
            v = unary()
            return v if op == "+" else -v
        return power()

    def power():
        base = atom()
        if peek() == ("op", "^"):
            take()
            return base ** unary()
        return base

    def atom():
        kind, val = peek()
        if kind == "num":
            take()
            return sp.Integer(val)
        if kind == "op" and val == "(":
            take()
            v = expr()
            take("op", ")")
            return v
        if kind == "name":
            take()
            if peek() == ("op", "("):
                if val not in FUNCTIONS:
                    raise ParseError(f"unknown function {val!r} in {text!r}")
                arity, fn = FUNCTIONS[val]
                take()
                args = [expr()]
                while peek() == ("op", ","):
                    take()
                    args.append(expr())
                take("op", ")")
                if arity is not None and len(args) != arity:
                    raise ParseError(f"{val} takes {arity} argument(s) in {text!r}")
                return fn(*args)
            if val in constants:
                return constants[val]
            if val in BUILTIN_CONSTANTS:
                return BUILTIN_CONSTANTS[val]
            raise ParseError(f"unknown name {val!r} in {text!r}")
        raise ParseError(f"cannot parse {text!r}")

    result = expr()
    if pos != len(toks):
        raise ParseError(f"trailing input in {text!r}")
    return result


# --------------------------------------------------------------------------
# Data model
# --------------------------------------------------------------------------

@dataclass
class Connection:
    name: str = ""
    meta: dict[str, str] = field(default_factory=dict)       # paper, index, ...
    even: list[str] = field(default_factory=list)           # V+ (black vertices)
    odd: list[str] = field(default_factory=list)            # V- (white vertices)
    const_src: list[tuple[str, str]] = field(default_factory=list)
    G: dict[tuple[str, str], int] = field(default_factory=dict)   # even -> odd
    H: dict[tuple[str, str], int] = field(default_factory=dict)   # even -> even
    K: dict[tuple[str, str], int] = field(default_factory=dict)   # odd  -> odd
    lam_src: dict[str, str] = field(default_factory=dict)
    # u entries: (p, s, q, r, i, j) -> source string, 1-based multiplicity indices
    u_src: dict[tuple[str, str, str, str, int, int], str] = field(default_factory=dict)

    # ---- derived -----------------------------------------------------------
    def constants(self) -> dict[str, sp.Expr]:
        out: dict[str, sp.Expr] = {}
        for nm, src in self.const_src:
            out[nm] = parse_value(src, out)
        return out

    def lam(self) -> dict[str, sp.Expr]:
        c = self.constants()
        return {v: parse_value(s, c) for v, s in self.lam_src.items()}

    def u(self) -> dict[tuple, sp.Expr]:
        c = self.constants()
        return {k: parse_value(s, c) for k, s in self.u_src.items()}

    def matrix(self, which: str) -> sp.Matrix:
        rows, cols, data = {
            "G": (self.even, self.odd, self.G),
            "H": (self.even, self.even, self.H),
            "K": (self.odd, self.odd, self.K),
        }[which]
        return sp.Matrix(len(rows), len(cols), lambda i, j: data.get((rows[i], cols[j]), 0))


# --------------------------------------------------------------------------
# Reading and writing
# --------------------------------------------------------------------------

def _int(tok: str, where: str) -> int:
    if not re.fullmatch(r"\d+", tok):
        raise ValueError(f"{where}: expected a non-negative integer, got {tok!r}")
    return int(tok)


def read_txt(path: Path) -> Connection:
    con = Connection()
    for lineno, raw in enumerate(path.read_text(encoding="utf8").splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        where = f"{path.name}:{lineno}"
        key, _, rest = line.partition(" ")
        rest = rest.strip()
        f = rest.split()
        if key == "format":
            if rest != str(FORMAT_VERSION):
                raise ValueError(f"{where}: unsupported format version {rest}")
        elif key == "name":
            con.name = rest
        elif key == "meta":
            k, _, v = rest.partition(" ")
            con.meta[k] = v.strip()
        elif key == "even":
            con.even = f
        elif key == "odd":
            con.odd = f
        elif key == "const":
            m = re.fullmatch(r"([A-Za-z_]\w*)\s*=\s*(.+)", rest)
            if not m:
                raise ValueError(f"{where}: expected 'const NAME = expression'")
            con.const_src.append((m.group(1), m.group(2).strip()))
        elif key in ("G", "H", "K"):
            if len(f) != 3:
                raise ValueError(f"{where}: expected '{key} FROM TO MULTIPLICITY'")
            store = getattr(con, key)
            if (f[0], f[1]) in store:
                raise ValueError(f"{where}: edge {f[0]}-{f[1]} of {key} listed twice")
            store[(f[0], f[1])] = _int(f[2], where)
        elif key == "lambda":
            if len(f) < 2:
                raise ValueError(f"{where}: expected 'lambda VERTEX VALUE'")
            con.lam_src[f[0]] = " ".join(f[1:])
        elif key == "u":
            if len(f) < 7:
                raise ValueError(f"{where}: expected 'u P S Q R I J VALUE'")
            k = (f[0], f[1], f[2], f[3], _int(f[4], where), _int(f[5], where))
            if k in con.u_src:
                raise ValueError(f"{where}: entry {k} listed twice")
            con.u_src[k] = " ".join(f[6:])
        else:
            raise ValueError(f"{where}: unknown keyword {key!r}")
    return con


def read_json(path: Path) -> Connection:
    d = json.loads(path.read_text(encoding="utf8"))
    if d.get("format") != FORMAT_VERSION:
        raise ValueError(f"{path.name}: unsupported format version {d.get('format')}")
    con = Connection(name=d["name"], meta=dict(d.get("meta", {})),
                     even=list(d["vertices"]["even"]), odd=list(d["vertices"]["odd"]),
                     const_src=[(k, v) for k, v in d.get("constants", {}).items()],
                     lam_src=dict(d["lambda"]))
    for g in ("G", "H", "K"):
        for e in d["graphs"][g]:
            con.__dict__[g][(e["from"], e["to"])] = int(e["multiplicity"])
    for blk in d["u"]:
        for i, row in enumerate(blk["entries"], 1):
            for j, val in enumerate(row, 1):
                con.u_src[(blk["p"], blk["s"], blk["q"], blk["r"], i, j)] = val
    return con


def read(path: str | Path) -> Connection:
    path = Path(path)
    return read_json(path) if path.suffix.lower() == ".json" else read_txt(path)


def _u_blocks(con: Connection) -> dict[tuple[str, str, str, str], list[list[str]]]:
    """Group the u entries into sub-blocks, ordered as in the vertex lists."""
    order = {v: n for n, v in enumerate(con.even + con.odd)}
    blocks: dict[tuple, dict[tuple[int, int], str]] = {}
    for (p, s, q, r, i, j), val in con.u_src.items():
        blocks.setdefault((p, s, q, r), {})[(i, j)] = val
    out = {}
    for key in sorted(blocks, key=lambda k: tuple(order.get(x, 99) for x in k)):
        ent = blocks[key]
        m = max(i for i, _ in ent)
        n = max(j for _, j in ent)
        out[key] = [[ent.get((i, j), "?") for j in range(1, n + 1)] for i in range(1, m + 1)]
    return out


def write_json(con: Connection, path: Path) -> None:
    """Write JSON with one edge / one lambda value / one sub-block of u per line."""
    def j(x):
        return json.dumps(x, ensure_ascii=False)

    def lines(items, indent):
        pad = " " * indent
        return ",\n".join(pad + x for x in items)

    def obj(pairs, indent):
        return "{\n" + lines([f"{j(k)}: {v}" for k, v in pairs], indent + 2) + "\n" + " " * indent + "}"

    def arr(items, indent):
        if not items:
            return "[]"
        return "[\n" + lines(items, indent + 2) + "\n" + " " * indent + "]"

    graphs = obj([(g, arr([j({"from": a, "to": b, "multiplicity": m})
                             for (a, b), m in getattr(con, g).items()], 4))
                  for g in ("G", "H", "K")], 2)
    u = arr([j({"p": p, "s": s, "q": q, "r": r, "entries": rows})
             for (p, s, q, r), rows in _u_blocks(con).items()], 2)
    top = [("format", j(FORMAT_VERSION)), ("name", j(con.name)),
           ("meta", obj([(k, j(v)) for k, v in con.meta.items()], 2) if con.meta else "{}"),
           ("vertices", obj([("even", j(con.even)), ("odd", j(con.odd))], 2)),
           ("constants", obj([(k, j(v)) for k, v in con.const_src], 2) if con.const_src else "{}"),
           ("graphs", graphs),
           ("lambda", obj([(k, j(v)) for k, v in con.lam_src.items()], 2)),
           ("u", u)]
    with open(path, "w", encoding="utf8", newline="\n") as f:
        f.write(obj(top, 0) + "\n")


def write_txt(con: Connection, path: Path) -> None:
    L = [f"format {FORMAT_VERSION}", f"name {con.name}"]
    L += [f"meta {k} {v}" for k, v in con.meta.items()]
    L += ["", "even " + " ".join(con.even), "odd " + " ".join(con.odd)]
    if con.const_src:
        L += [""] + [f"const {k} = {v}" for k, v in con.const_src]
    for g in ("G", "H", "K"):
        L += [""] + [f"{g} {a} {b} {m}" for (a, b), m in getattr(con, g).items()]
    L += [""] + [f"lambda {v} {s}" for v, s in con.lam_src.items()]
    L += [""]
    for (p, s, q, r), rows in _u_blocks(con).items():
        for i, row in enumerate(rows, 1):
            for j, val in enumerate(row, 1):
                L.append(f"u {p} {s} {q} {r} {i} {j} {val}")
    with open(path, "w", encoding="utf8", newline="\n") as f:
        f.write("\n".join(L) + "\n")


# --------------------------------------------------------------------------
# Structure of u and v
# --------------------------------------------------------------------------

def u_summand_labels(con: Connection, p: str, s: str):
    """Row labels (q, i) and column labels (r, j) of the summand u^(p,s)."""
    rows = [(q, i) for q in con.odd if con.G.get((p, q), 0)
            for i in range(1, con.K.get((q, s), 0) + 1)]
    cols = [(r, j) for r in con.even if con.G.get((r, s), 0)
            for j in range(1, con.H.get((p, r), 0) + 1)]
    return rows, cols


def v_summand_labels(con: Connection, q: str, r: str):
    """Row labels (p, j) and column labels (s, i) of the summand v^(q,r)."""
    rows = [(p, j) for p in con.even if con.G.get((p, q), 0)
            for j in range(1, con.H.get((p, r), 0) + 1)]
    cols = [(s, i) for s in con.odd if con.G.get((r, s), 0)
            for i in range(1, con.K.get((q, s), 0) + 1)]
    return rows, cols


def u_summand(con: Connection, u: dict, p: str, s: str) -> sp.Matrix:
    rows, cols = u_summand_labels(con, p, s)
    return sp.Matrix(len(rows), len(cols),
                     lambda a, b: u[(p, s, rows[a][0], cols[b][0], rows[a][1], cols[b][1])])


def v_summand(con: Connection, u: dict, lam: dict, q: str, r: str) -> sp.Matrix:
    """v^(q,r)_(p,s) = w(p,q,r,s) * (u^(p,s)_(q,r))^*,  w = sqrt(l(p) l(s) / (l(q) l(r)))."""
    rows, cols = v_summand_labels(con, q, r)

    def entry(a, b):
        (p, j), (s, i) = rows[a], cols[b]
        w = sp.sqrt(lam[p] * lam[s] / (lam[q] * lam[r]))
        return w * sp.conjugate(u[(p, s, q, r, i, j)])
    return sp.Matrix(len(rows), len(cols), entry)


# --------------------------------------------------------------------------
# Checks
# --------------------------------------------------------------------------

class Report:
    def __init__(self):
        self.failures = 0
        self.warnings = 0

    def ok(self, msg):
        print(f"  [PASS] {msg}")

    def fail(self, msg):
        self.failures += 1
        print(f"  [FAIL] {msg}")

    def warn(self, msg):
        self.warnings += 1
        print(f"  [WARN] {msg}")

    def check(self, cond, msg, detail=""):
        if cond:
            self.ok(msg)
        else:
            self.fail(msg + (f"\n         {detail}" if detail else ""))
        return cond


class _NumberField:
    """Exact arithmetic in K = Q(theta), theta a real algebraic number (or K = Q).

    Elements are polynomials in _T of degree < [K:Q] with rational coefficients,
    reduced modulo the minimal polynomial of theta.
    """

    def __init__(self, theta):
        self.T = sp.Symbol("_T")
        self.theta = theta
        if theta is None:
            self.m = sp.Poly(self.T, self.T, domain=sp.QQ)
            self.roots = [sp.Integer(0)]
        else:
            self.m = sp.Poly(sp.minimal_polynomial(theta, self.T), self.T, domain=sp.QQ).monic()
            self.roots = None                       # complex embeddings, computed on demand
        self.n = self.m.degree()
        self._sqrt_cache: dict = {}

    def elem(self, e: sp.Expr):
        """e (rational in theta, no radicals) as a reduced polynomial, or None."""
        if self.theta is not None:
            e = e.subs(self.theta, self.T)
        if e.has(sp.I) or any(not (a.is_Rational or a == self.T) for a in e.atoms(sp.Atom)):
            return None
        if any(isinstance(a, sp.Pow) and not a.exp.is_Integer for a in sp.preorder_traversal(e)):
            return None
        num, den = sp.fraction(sp.together(e))
        num, den = sp.Poly(num, self.T, domain=sp.QQ), sp.Poly(den, self.T, domain=sp.QQ)
        if den.rem(self.m).is_zero:
            return None
        return (num * den.invert(self.m)).rem(self.m)

    def value(self, f, digits=60):
        x = f.as_expr()
        return sp.N(x.subs(self.T, self.theta) if self.theta is not None else x, digits)

    def sqrt(self, q):
        """The square root of q in K that is positive at theta, if q is a square in K."""
        key = tuple(q.all_coeffs())
        if key in self._sqrt_cache:
            return self._sqrt_cache[key]
        res = None
        if self.n == 1:
            r = sp.sqrt(q.as_expr())
            if r.is_Rational:
                res = sp.Poly(abs(r), self.T, domain=sp.QQ)
        else:
            res = self._sqrt_by_embeddings(q)
        self._sqrt_cache[key] = res
        return res

    def _sqrt_by_embeddings(self, q):
        # Interpolate a candidate square root from its values at all embeddings,
        # then keep it only if s^2 = q holds exactly in K.
        import itertools
        import mpmath
        from fractions import Fraction
        mpmath.mp.dps = 80
        if self.roots is None:
            self.roots = self.m.nroots(n=80, maxsteps=200)
        roots = [mpmath.mpc(sp.re(r), sp.im(r)) for r in self.roots]
        th = mpmath.mpf(sp.N(self.theta, 80))
        k0 = min(range(self.n), key=lambda i: abs(roots[i] - th))
        coeffs = [mpmath.mpf(sp.Rational(c).p) / sp.Rational(c).q for c in q.all_coeffs()]
        vals = [mpmath.sqrt(mpmath.polyval(coeffs, r)) for r in roots]
        # one sign per real embedding and per conjugate pair; the sign at theta is +
        free = [i for i in range(self.n) if i != k0 and (abs(roots[i].imag) < 1e-40 or roots[i].imag > 0)]
        V = mpmath.matrix([[r ** (self.n - 1 - j) for j in range(self.n)] for r in roots])
        for signs in itertools.product((1, -1), repeat=len(free)):
            s = list(vals)
            for i, e in zip(free, signs):
                s[i] = e * vals[i]
                for j in range(self.n):        # conjugate embedding gets the conjugate value
                    if abs(roots[j] - mpmath.conj(roots[i])) < 1e-40 and j != i:
                        s[j] = mpmath.conj(s[i])
            try:
                c = mpmath.lu_solve(V, mpmath.matrix(s))
            except ZeroDivisionError:
                continue
            if any(abs(mpmath.im(ci)) > mpmath.mpf(10) ** -40 for ci in c):
                continue
            cand = [Fraction(mpmath.nstr(mpmath.re(ci), 70)).limit_denominator(10 ** 30) for ci in c]
            S = sp.Poly([sp.Rational(f.numerator, f.denominator) for f in cand], self.T, domain=sp.QQ)
            if (S * S - q).rem(self.m).is_zero:
                return S if self.value(S) > 0 else -S
        return None


class _NotRadical(Exception):
    pass


def _radical_normal_form(x: sp.Expr, K: "_NumberField") -> dict:
    """Write x as sum_k c_k sqrt(r_k) with c_k, r_k in K and every r_k > 0.

    Returns {radicand coefficients: [r_k, c_k]} (equal radicands merged), computed
    by recursion over the expression tree, so no expansion can split a square
    root into other square roots.  Raises _NotRadical if x is not of this form.
    """
    one = sp.Poly(1, K.T, domain=sp.QQ)
    memo: dict = {}

    def single(c, r):
        return {tuple(r.all_coeffs()): [r, c]}

    def add(A, B):
        out = {k: [v[0], v[1]] for k, v in A.items()}
        for k, (r, c) in B.items():
            if k in out:
                out[k][1] = (out[k][1] + c).rem(K.m)
            else:
                out[k] = [r, c]
        return {k: v for k, v in out.items() if not v[1].is_zero}

    def mul(A, B):
        out: dict = {}
        for ra, ca in A.values():
            for rb, cb in B.values():
                out = add(out, single((ca * cb).rem(K.m), (ra * rb).rem(K.m)))
        return out

    def inv(A):
        if len(A) != 1:
            raise _NotRadical
        r, c = next(iter(A.values()))       # 1/(c sqrt(r)) = sqrt(r) / (c r)
        return single((c * r).invert(K.m), r)

    def nf(e):
        if e in memo:
            return memo[e]
        if e.is_Rational:
            out = {} if e == 0 else single(sp.Poly(e, K.T, domain=sp.QQ), one)
        elif K.theta is not None and e == K.theta:
            out = single(sp.Poly(K.T, K.T, domain=sp.QQ), one)
        elif isinstance(e, sp.conjugate):
            out = nf(e.args[0])             # every value built here is real
        elif e.is_Add:
            out = {}
            for a in e.args:
                out = add(out, nf(a))
        elif e.is_Mul:
            out = single(one, one)
            for a in e.args:
                out = mul(out, nf(a))
        elif e.is_Pow and e.exp.is_Integer:
            n = int(e.exp)
            base = nf(e.base) if n >= 0 else inv(nf(e.base))
            out = single(one, one)
            for _ in range(abs(n)):
                out = mul(out, base)
        elif e.is_Pow and e.exp.is_Rational and e.exp.q == 2:
            B = nf(e.base)
            if len(B) != 1:
                raise _NotRadical
            r, c = next(iter(B.values()))
            if r != one or c.is_zero or not K.value(c) > 0:
                raise _NotRadical
            k = (int(e.exp.p) - 1) // 2      # c^(p/2) = c^k sqrt(c)
            out = single((c ** k if k >= 0 else c.invert(K.m) ** (-k)).rem(K.m), c)
        else:
            raise _NotRadical
        memo[e] = out
        return out

    return nf(x)


def _zero_in_radical_field(x: sp.Expr):
    """Exact test for sums of products of square roots of elements of K = Q(theta).

    Writes x = sum_k c_k sqrt(r_k) with c_k, r_k in K and r_k > 0, groups the terms
    whose radicands differ by a square in K (the square root is found and then
    verified exactly), and returns True when every group cancels exactly.
    Returns None when x is not of this form or no proof was found.
    """
    if x.has(sp.I):
        return None
    gens = x.atoms(sp.CRootOf)
    if len(gens) > 1 or any(not g.is_real for g in gens):
        return None
    K = _NumberField(next(iter(gens)) if gens else None)
    try:
        terms = list(_radical_normal_form(x, K).values())
    except _NotRadical:
        return None
    classes: list = []                       # [radicand representative, total coefficient]
    for rad, coef in terms:
        for cls in classes:
            s = K.sqrt((rad * cls[0].invert(K.m)).rem(K.m))
            if s is not None:                # sqrt(rad) = s * sqrt(rep)
                cls[1] = (cls[1] + coef * s).rem(K.m)
                break
        else:
            classes.append([rad, coef])
    return True if all(c[1].is_zero for c in classes) else None


def is_zero(x: sp.Expr) -> bool:
    """True only if x is proved to be exactly 0.

    Numerics are used solely to reject quickly: a value that is visibly nonzero
    at NUMERIC_DIGITS digits is nonzero.  Acceptance always needs an exact proof,
    by exact simplification or by showing the minimal polynomial of x is z.
    """
    if x == 0:
        return True
    if abs(sp.N(x, NUMERIC_DIGITS)) > NUMERIC_TOL:
        return False
    if _zero_in_radical_field(x):
        return True
    if sp.simplify(sp.radsimp(sp.expand(x))) == 0:
        return True
    z = sp.Symbol("_z")
    try:
        return sp.minimal_polynomial(x, z) == z
    except (NotImplementedError, ValueError, sp.polys.polyerrors.NotAlgebraic):
        return False


def _connected(nodes: list, adj: dict) -> bool:
    if not nodes:
        return True
    seen, stack = {nodes[0]}, [nodes[0]]
    while stack:
        x = stack.pop()
        for y in adj.get(x, ()):
            if y not in seen:
                seen.add(y)
                stack.append(y)
    return len(seen) == len(nodes)


def bipartite_connected(rows, cols, edges) -> bool:
    nodes = [("r", x) for x in rows] + [("c", y) for y in cols]
    adj: dict = {}
    for (a, b), m in edges.items():
        if m:
            adj.setdefault(("r", a), []).append(("c", b))
            adj.setdefault(("c", b), []).append(("r", a))
    return _connected(nodes, adj)


def norm_squared(M: sp.Matrix) -> sp.Expr:
    """Largest eigenvalue of M M^t, as an exact algebraic number."""
    x = sp.Symbol("x")
    poly = sp.Poly((M * M.T).charpoly(x).as_expr(), x)
    roots = [r for r in sp.real_roots(poly)]
    return max(roots, key=lambda r: sp.N(r, 30))


def unitarity_defect(M: sp.Matrix):
    """Return (True, 0) if M M^* = I is proved exactly, else (False, max |M M^* - I|)."""
    D = M * M.H - sp.eye(M.rows)
    if all(is_zero(e) for e in D):
        return True, 0
    return False, max(abs(sp.N(e, 20)) for e in D)


def check(con: Connection, label: str) -> Report:
    rep = Report()
    print(f"\n=== {con.name}  ({label})")
    for k, v in con.meta.items():
        print(f"    {k}: {v}")
    even, odd = con.even, con.odd

    # -- 1. labels -----------------------------------------------------------
    print("\n Data integrity")
    vset_even, vset_odd = set(even), set(odd)
    bad = []
    for g, (A, B) in {"G": (vset_even, vset_odd), "H": (vset_even, vset_even),
                      "K": (vset_odd, vset_odd)}.items():
        bad += [f"{g} {a} {b}" for (a, b) in getattr(con, g) if a not in A or b not in B]
    bad += [f"lambda {v}" for v in con.lam_src if v not in vset_even | vset_odd]
    bad += [f"u {k}" for k in con.u_src
            if k[0] not in vset_even or k[1] not in vset_odd
            or k[2] not in vset_odd or k[3] not in vset_even]
    rep.check(not bad and len(vset_even) == len(even) and len(vset_odd) == len(odd),
              "all labels are vertices of the right type", "; ".join(bad[:10]))
    missing_lam = [v for v in even + odd if v not in con.lam_src]
    rep.check(not missing_lam, "lambda given on every vertex", f"missing: {missing_lam}")
    try:
        lam, u = con.lam(), con.u()
        rep.ok(f"all {len(u)} entries of u and all values of lambda parse")
    except ParseError as e:
        rep.fail(f"parse error: {e}")
        return rep

    G, H, K = con.matrix("G"), con.matrix("H"), con.matrix("K")

    # -- 2. graphs -----------------------------------------------------------
    print("\n Commuting square (graphs)")
    rep.check(G * K == H * G, "G K = H G  (paths A00 -> A11 agree)",
              f"G K - H G = {(G * K - H * G).tolist()}")
    rep.check(G.T * H == K * G.T, "G^t H = K G^t  (nondegeneracy: paths A10 -> A01 agree)",
              f"G^t H - K G^t = {(G.T * H - K * G.T).tolist()}")
    rep.check(bipartite_connected(even, odd, con.G), "G is connected")
    rep.check(bipartite_connected(even, even, con.H), "H is connected")
    rep.check(bipartite_connected(odd, odd, con.K), "K is connected")
    nG, nH, nK = norm_squared(G), norm_squared(H), norm_squared(K)
    print(f"         index ||G||^2 = {sp.nsimplify(nG) if nG.is_algebraic else nG}"
          f" ~ {sp.N(nG, 15)}")
    if "index" in con.meta:
        try:
            claimed = parse_value(con.meta["index"], con.constants())
            rep.check(is_zero(nG - claimed), f"||G||^2 equals the stated index {con.meta['index']}")
        except ParseError:
            rep.warn(f"could not parse stated index {con.meta['index']!r}")
    rep.check(is_zero(nH - nK), "||H|| = ||K||")
    deg1 = [v for v in even + odd
            if sum(m for (a, b), m in con.G.items() if v in (a, b)) == 1]
    if deg1:
        rep.ok(f"G has a vertex of degree 1 ({deg1[0]}), so the subfactor is irreducible (Wenzl)")
    else:
        rep.warn("G has no vertex of degree 1; Wenzl's criterion does not apply directly")

    # -- 3. Perron-Frobenius --------------------------------------------------
    print("\n Perron-Frobenius vector")
    lo = sp.Matrix([lam[v] for v in odd])
    le = sp.Matrix([lam[v] for v in even])
    rep.check(all(sp.N(x, 30) > 0 for x in list(lo) + list(le)), "lambda is strictly positive")
    rep.check(all(is_zero(e) for e in (G * lo - le)),
              "lambda(even) = G lambda(odd)")
    rep.check(all(is_zero(e) for e in (G.T * le - nG * lo)),
              "G^t G lambda(odd) = ||G||^2 lambda(odd)")

    # -- 4. completeness of u -------------------------------------------------
    print("\n Block structure of u")
    expected = set()
    for p in even:
        for s in odd:
            rows, cols = u_summand_labels(con, p, s)
            for q, i in rows:
                for r, j in cols:
                    expected.add((p, s, q, r, i, j))
    missing = sorted(expected - set(u))
    extra = sorted(set(u) - expected)
    rep.check(not missing, f"every entry of u is given ({len(expected)} entries)",
              f"missing (p,s,q,r,i,j): {missing[:8]}{' ...' if len(missing) > 8 else ''}")
    rep.check(not extra, "no entries outside the block structure",
              f"extra (p,s,q,r,i,j): {extra[:8]}{' ...' if len(extra) > 8 else ''}")
    if missing:
        return rep

    # -- 5. unitarity -----------------------------------------------------------
    def run(kind, pairs, build):
        sizes, bad = {}, []
        for a, b in pairs:
            M = build(a, b)
            if M.rows == 0 and M.cols == 0:
                continue
            if M.rows != M.cols:
                bad.append(f"{kind}^({a},{b}) is {M.rows}x{M.cols}")
                continue
            sizes[M.rows] = sizes.get(M.rows, 0) + 1
            proved, worst = unitarity_defect(M)
            if not proved:
                bad.append(f"{kind}^({a},{b}) not proved unitary (max |MM*-I| ~ {sp.N(worst, 5)})")
        shape = ", ".join(f"{n} of size {k}x{k}" for k, n in sorted(sizes.items(), reverse=True))
        rep.check(not bad, f"every summand of {kind} is unitary, exactly [{shape}]", "; ".join(bad))

    print("\n Bi-unitary condition")
    run("u", [(p, s) for p in even for s in odd], lambda p, s: u_summand(con, u, p, s))
    print("         v is computed from u by v^(q,r)_(p,s) = w(p,q,r,s) (u^(p,s)_(q,r))^*,"
          "\n         w(p,q,r,s) = sqrt(lambda(p) lambda(s) / (lambda(q) lambda(r)))")
    run("v", [(q, r) for q in odd for r in even], lambda q, r: v_summand(con, u, lam, q, r))
    return rep


# --------------------------------------------------------------------------
# Display
# --------------------------------------------------------------------------

def show(con: Connection, kind: str, a: str, b: str) -> None:
    u, lam = con.u(), con.lam()
    if kind == "u":
        rows, cols = u_summand_labels(con, a, b)
        M = u_summand(con, u, a, b)
        title = f"u^({a},{b})   rows (q,i), columns (r,j)"
    else:
        rows, cols = v_summand_labels(con, a, b)
        M = v_summand(con, u, lam, a, b)
        M = M.applyfunc(lambda x: sp.radsimp(sp.nsimplify(x)))
        title = f"v^({a},{b})   rows (p,j), columns (s,i)"
    if not rows:
        print(f"{kind}^({a},{b}) is empty")
        return
    rl = [f"{x}" + (f".{i}" if any(y == x for y, _ in rows if (y, _) != (x, i)) else "")
          for x, i in rows]
    cl = [f"{x}" + (f".{i}" if any(y == x for y, _ in cols if (y, _) != (x, i)) else "")
          for x, i in cols]
    cells = [[sp.sstr(M[i, j]) for j in range(M.cols)] for i in range(M.rows)]
    w0 = max(len(x) for x in rl)
    ws = [max([len(cl[j])] + [len(cells[i][j]) for i in range(M.rows)]) for j in range(M.cols)]
    print(title)
    print(" " * (w0 + 3) + "  ".join(c.rjust(w) for c, w in zip(cl, ws)))
    for i in range(M.rows):
        print(rl[i].rjust(w0) + " | " + "  ".join(cells[i][j].rjust(ws[j]) for j in range(M.cols)))


# --------------------------------------------------------------------------

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="verify connection files")
    c.add_argument("files", nargs="+")
    s = sub.add_parser("show", help="print one summand of u or v")
    s.add_argument("file")
    s.add_argument("kind", choices=["u", "v"])
    s.add_argument("a")
    s.add_argument("b")
    v = sub.add_parser("convert", help="convert between .txt and .json")
    v.add_argument("src")
    v.add_argument("dst")
    args = ap.parse_args(argv)

    if args.cmd == "check":
        total = 0
        for f in args.files:
            rep = check(read(f), f)
            total += rep.failures
            print(f"\n  => {'ALL CHECKS PASSED' if rep.failures == 0 else f'{rep.failures} CHECK(S) FAILED'}"
                  + (f" ({rep.warnings} warning(s))" if rep.warnings else ""))
        return 1 if total else 0
    if args.cmd == "show":
        show(read(args.file), args.kind, args.a, args.b)
        return 0
    if args.cmd == "convert":
        con = read(args.src)
        dst = Path(args.dst)
        (write_json if dst.suffix.lower() == ".json" else write_txt)(con, dst)
        print(f"wrote {dst}")
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
