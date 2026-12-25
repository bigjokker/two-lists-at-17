# ct_poly.py -- Claude (lead) R229. Polynomial helpers copied unchanged from my R228 claude/r228/square/sq_ring.py
# (monos, padd, pmul, pscale, var, const, part, row_of, rref_mod, red_row, certify), bound to ct_common.
import itertools
from fractions import Fraction as Fr
import numpy as np
import ct_common as SC

p = SC.P_
NV = 6
D = 6

def monos(d):
    return [e for e in itertools.product(range(d + 1), repeat=NV) if sum(e) == d]

MON = {d: monos(d) for d in range(D + 1)}

def padd(a, b, c=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + c * v
        if out[k] == 0:
            del out[k]
    return out

def _buckets(a):
    bk = {}
    for k, v in a.items():
        bk.setdefault(sum(k), []).append((k, v))
    return bk

def pmul(a, b, Dmax=D):
    out = {}
    ba, bb = _buckets(a), _buckets(b)
    for da, la in ba.items():
        for db, lb in bb.items():
            if da + db > Dmax:
                continue
            for ka, va in la:
                for kb, vb in lb:
                    k = (ka[0] + kb[0], ka[1] + kb[1], ka[2] + kb[2], ka[3] + kb[3], ka[4] + kb[4], ka[5] + kb[5])
                    out[k] = out.get(k, 0) + va * vb
    return {k: v for k, v in out.items() if v != 0}

def pscale(a, c):
    return {k: v * c for k, v in a.items() if v * c != 0}

def var(i):
    e = [0] * NV; e[i] = 1
    return {tuple(e): Fr(1)}

def const(c):
    return {(0,) * NV: Fr(c)} if c != 0 else {}

def part(f, d):
    return {k: v for k, v in f.items() if sum(k) == d}

def row_of(f, degs):
    """coefficient row over the monomials of the given degrees (Fractions)."""
    return [f.get(m_, Fr(0)) for d in degs for m_ in MON[d]]

def rref_mod(rows, p):
    """reduced echelon form mod p (numpy); returns (rank, pivot columns, basis row origins, R)."""
    A = np.array(rows, dtype=np.int64) % p
    n, ncol = A.shape
    origin = list(range(n))
    r = 0; piv = []
    for c in range(ncol):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
            origin[r], origin[i] = origin[i], origin[r]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        col = A[:, c].copy(); col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            A[nzr] = (A[nzr] - col[nzr, None] * A[r][None, :]) % p
        piv.append(c); r += 1
        if r == n:
            break
    return r, piv, origin[:r], A[:r]

def red_row(row):
    return [SC.red(x, p) for x in row]

def certify(rows_exact, ncols, label):
    """exact saturation certificate for the lattice spanned by rows_exact (lists of Fractions, length ncols)."""
    rm = [red_row(r) for r in rows_exact]
    rk, piv, orig, _ = rref_mod(rm, p)
    B = [rows_exact[i] for i in orig]
    # pivot minor: columns piv of B (r x r), invertible mod p
    Bp = [[B[i][c] for c in piv] for i in range(rk)]
    Bpm = [[SC.red(x, p) for x in r] for r in Bp]
    assert rref_mod(Bpm, p)[0] == rk, "pivot minor not invertible mod p"
    Bpi = SC.inv(Bp) if rk else []
    bad = 0; maxden = 1
    for w in rows_exact:
        wp = [w[c] for c in piv]
        cvec = [sum(wp[j] * Bpi[j][i] for j in range(rk)) for i in range(rk)]
        for cc in cvec:
            assert cc.denominator % p != 0
            maxden = max(maxden, cc.denominator)
        back = [sum(cvec[i] * B[i][k] for i in range(rk)) for k in range(ncols)]
        if back != list(w):
            bad += 1
    return {"cutoff": label, "rows": len(rows_exact), "rank_mod_p": rk, "rows_not_in_exact_span": bad,
            "saturated": bad == 0, "max_coefficient_denominator": maxden}



MON = {d: monos(d) for d in range(D + 1)}


def int_rows(rows):
    import math
    out = []
    for r in rows:
        den = 1
        for x in r:
            if x != 0:
                den = den * x.denominator // math.gcd(den, x.denominator)
        assert den % p
        out.append([int(x * den) for x in r])
    return out
