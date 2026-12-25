"""L-Fable R230 (four cases): invariant theory over F_17 for small groups (own code).

Polynomials are dicts {exponent tuple: coefficient mod 17}; groups are lists of n x n matrices mod 17
acting on coordinates (f is invariant when f(A x) = f(x) for all A). The group order must be prime to 17.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lf_linalg as la
import lf_np as NP
import lf_series as S

P = 17


def monos(nv, d):
    return [tuple(m) for m in S.mons_of_degree(nv, d)]


def to_vec(poly, ms):
    return [poly.get(m, 0) % P for m in ms]


def from_vec(vec, ms):
    return {m: v % P for m, v in zip(ms, vec) if v % P}


def reynolds(poly, mats):
    out = {}
    for A in mats:
        out = NP.poly_add(out, NP.linear_subst(poly, A))
    inv = pow(len(mats), -1, P)
    return {m: (a * inv) % P for m, a in out.items() if (a * inv) % P}


def invariant_basis(mats, nv, d):
    ms = monos(nv, d)
    rows = [to_vec(reynolds({m: 1}, mats), ms) for m in ms]
    R, _ = la.rref(rows, P)
    return [from_vec(r, ms) for r in R]


def is_invariant(poly, mats):
    return all(NP.poly_add(NP.linear_subst(poly, A), poly, P - 1) == {} for A in mats)


def cotangent_data(mats, nv, N):
    """per degree d <= N: invariant basis A_d, decomposable span (A_+^2)_d (rref rows), cotangent dim."""
    A = {d: invariant_basis(mats, nv, d) for d in range(1, N + 1)}
    out = {}
    for d in range(1, N + 1):
        ms = monos(nv, d)
        prods = []
        for i in range(1, d // 2 + 1):
            for a in A[i]:
                for b in A[d - i]:
                    prods.append(to_vec(NP.poly_mul(a, b), ms))
        Dec, _ = la.rref(prods, P) if prods else ([], [])
        out[d] = dict(ms=ms, inv=[to_vec(a, ms) for a in A[d]], dec=Dec,
                      cot=len(A[d]) - len(Dec))
    return out


def cotangent_rank(functions, cdat, N):
    """rank of the images of the functions in m/m^2 (degrees 1..N) and the needed total."""
    rows = []
    for f in functions:
        row = []
        for d in range(1, N + 1):
            ms = cdat[d]['ms']
            v = to_vec(NP.homog(f, d), ms)
            row.append(v)
        rows.append(row)
    # reduce each degree component modulo decomposables: concatenate with decomposable rows as zero-rank
    total_need = sum(cdat[d]['cot'] for d in range(1, N + 1))
    # build matrix: rows = functions (all degrees concatenated) plus decomposable rows (in their degree block)
    widths = [len(cdat[d]['ms']) for d in range(1, N + 1)]
    def place(d, v):
        out = []
        for k, dd in enumerate(range(1, N + 1)):
            out += v if dd == d else [0] * widths[k]
        return out
    dec_rows = [place(d, r) for d in range(1, N + 1) for r in cdat[d]['dec']]
    fun_rows = [sum(r, []) for r in rows]
    rk = la.rank(dec_rows + fun_rows, P) - la.rank(dec_rows, P) if dec_rows else la.rank(fun_rows, P)
    return rk, total_need
