"""L-Fable R230 (four cases): numpy helpers over F_17 (own code).

Polynomials are dicts {exponent tuple: coefficient mod 17}. Points of F_17^n are enumerated in the
order index = sum_i a_i 17^i (a_0 fastest).
"""
import numpy as np

P = 17
INV = np.array([0] + [pow(v, -1, P) for v in range(1, P)], dtype=np.int64)


def all_points(n):
    N = P ** n
    idx = np.arange(N, dtype=np.int64)
    pts = np.empty((N, n), dtype=np.int64)
    for i in range(n):
        pts[:, i] = (idx // (P ** i)) % P
    return pts


def index_of(pts):
    n = pts.shape[1]
    w = np.array([P ** i for i in range(n)], dtype=np.int64)
    return (pts % P) @ w


def poly_from_vec(vec, monos):
    return {tuple(m): int(a) % P for m, a in zip(monos, vec) if int(a) % P}


def eval_poly(poly, pts, cache=None):
    """values of poly at all points (int64 array mod 17)."""
    N, n = pts.shape
    if cache is None:
        cache = {}
    out = np.zeros(N, dtype=np.int64)
    for m, a in poly.items():
        term = np.full(N, a % P, dtype=np.int64)
        for i, e in enumerate(m):
            if e:
                key = (i, e)
                if key not in cache:
                    cache[key] = np.power(pts[:, i], e) % P
                term = (term * cache[key]) % P
        out = (out + term) % P
    return out


def deriv(poly, i):
    out = {}
    for m, a in poly.items():
        if m[i]:
            mm = list(m)
            mm[i] -= 1
            mm = tuple(mm)
            out[mm] = (out.get(mm, 0) + a * m[i]) % P
    return {k: v for k, v in out.items() if v}


def poly_mul(f, g):
    out = {}
    for m1, a in f.items():
        for m2, b in g.items():
            m = tuple(x + y for x, y in zip(m1, m2))
            out[m] = (out.get(m, 0) + a * b) % P
    return {k: v for k, v in out.items() if v}


def poly_add(f, g, c=1):
    out = dict(f)
    for m, b in g.items():
        out[m] = (out.get(m, 0) + c * b) % P
    return {k: v for k, v in out.items() if v}


def linear_subst(poly, rows):
    """poly(x) with x_i = sum_j rows[i][j] y_j (rows: n x k list), result in k variables."""
    k = len(rows[0])
    out = {}
    for m, a in poly.items():
        term = {tuple([0] * k): a % P}
        for i, e in enumerate(m):
            lin = {tuple(1 if t == j else 0 for t in range(k)): rows[i][j] % P for j in range(k) if rows[i][j] % P}
            for _ in range(e):
                term = poly_mul(term, lin)
        out = poly_add(out, term)
    return out


def affine_shift(poly, omega, maxdeg=None):
    """poly(omega + xi) as a polynomial in xi (terms of xi-degree > maxdeg dropped if maxdeg is given)."""
    n = len(omega)
    out = {}
    for m, a in poly.items():
        term = {tuple([0] * n): a % P}
        for i, e in enumerate(m):
            fac = {tuple([0] * n): omega[i] % P}
            unit = tuple(1 if t == i else 0 for t in range(n))
            fac = poly_add(fac, {unit: 1})
            for _ in range(e):
                term = poly_mul(term, fac)
                if maxdeg is not None:
                    term = {mm: c for mm, c in term.items() if sum(mm) <= maxdeg}
        out = poly_add(out, term)
    return out


def eval_at(poly, omega):
    tot = 0
    for m, a in poly.items():
        t = a
        for i, e in enumerate(m):
            if e:
                t = (t * pow(omega[i], e, P)) % P
        tot = (tot + t) % P
    return tot


def homog(poly, d):
    return {m: a for m, a in poly.items() if sum(m) == d}


def batch_rank(mats):
    """ranks mod 17 of a batch of matrices, shape (N, r, c)."""
    A = mats.copy() % P
    N, r, c = A.shape
    rank = np.zeros(N, dtype=np.int64)
    row_used = np.zeros((N, r), dtype=bool)
    ar = np.arange(N)
    for col in range(c):
        cand = (A[:, :, col] != 0) & (~row_used)
        has = cand.any(axis=1)
        piv = np.argmax(cand, axis=1)
        sel = ar[has]
        if sel.size == 0:
            continue
        prow = A[sel, piv[has], :]
        pv = INV[prow[:, col]]
        prow = (prow * pv[:, None]) % P
        # eliminate column col from all other rows of the selected matrices
        f = A[sel, :, col].copy()
        f[np.arange(sel.size), piv[has]] = 0
        A[sel] = (A[sel] - f[:, :, None] * prow[:, None, :]) % P
        A[sel, piv[has], :] = prow
        row_used[sel, piv[has]] = True
        rank[sel] += 1
    return rank


def orbit_canonical(pts, mats):
    """minimum point index over the images A pts for A in mats (list of n x n int arrays)."""
    best = None
    for A in mats:
        img = (pts @ np.array(A, dtype=np.int64).T) % P
        ix = index_of(img)
        best = ix if best is None else np.minimum(best, ix)
    return best


def stabiliser_mask(pts, mats):
    """for each point, bitmask of group elements fixing it."""
    N = pts.shape[0]
    mask = np.zeros(N, dtype=np.int64)
    for k, A in enumerate(mats):
        img = (pts @ np.array(A, dtype=np.int64).T) % P
        fixed = np.all(img == pts, axis=1)
        mask |= (fixed.astype(np.int64) << k)
    return mask


def count_signatures(sig):
    """number of distinct rows of an (N, m) array with entries < 17."""
    s = np.ascontiguousarray(sig.astype(np.uint8))
    v = s.view(np.dtype((np.void, s.dtype.itemsize * s.shape[1]))).ravel()
    u, inv = np.unique(v, return_inverse=True)
    return len(u), inv
