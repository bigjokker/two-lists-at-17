"""Opus R231: polynomials and linear algebra over F_17 (own code)."""
import itertools

P = 17


def inv(a):
    a %= P
    assert a
    return pow(a, P - 2, P)


# ---------------- linear algebra ----------------
def rref(rows, ncols=None):
    """Return (reduced rows, pivot columns)."""
    m = [[v % P for v in r] for r in rows]
    if ncols is None:
        ncols = len(m[0]) if m else 0
    piv, rk = [], 0
    for c in range(ncols):
        p = next((r for r in range(rk, len(m)) if m[r][c]), None)
        if p is None:
            continue
        m[rk], m[p] = m[p], m[rk]
        iv = inv(m[rk][c])
        m[rk] = [(v * iv) % P for v in m[rk]]
        for r in range(len(m)):
            if r != rk and m[r][c]:
                f = m[r][c]
                m[r] = [(a - f * b) % P for a, b in zip(m[r], m[rk])]
        piv.append(c)
        rk += 1
    return m[:rk], piv


def rank(rows):
    if not rows:
        return 0
    return len(rref(rows)[0])


def left_kernel(rows):
    """Basis of {c : sum_i c_i rows_i = 0}."""
    n = len(rows)
    if n == 0:
        return []
    ncols = len(rows[0])
    aug = [list(r) + [int(i == j) for j in range(n)] for i, r in enumerate(rows)]
    red, piv = rref(aug, ncols + n)
    out = []
    for r in red:
        if all(v == 0 for v in r[:ncols]):
            out.append(r[ncols:])
    # rows of red with zero left part give kernel vectors; complete count check
    assert len(out) == n - rank(rows), (len(out), n, rank(rows))
    return out


def right_kernel(rows, ncols):
    red, piv = rref(rows, ncols)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [0] * ncols
        v[f] = 1
        for i, c in enumerate(piv):
            v[c] = (-red[i][f]) % P
        basis.append(v)
    return basis


def mat_vec_mod(m, v):
    return [sum(a * b for a, b in zip(r, v)) % P for r in m]


def mat_mul_mod(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(len(b))) % P for j in range(len(b[0]))] for i in range(len(a))]


def det_mod(m):
    m = [[v % P for v in r] for r in m]
    n, d = len(m), 1
    for c in range(n):
        p = next((r for r in range(c, n) if m[r][c]), None)
        if p is None:
            return 0
        if p != c:
            m[c], m[p] = m[p], m[c]
            d = -d
        d = d * m[c][c] % P
        iv = inv(m[c][c])
        for r in range(c + 1, n):
            if m[r][c]:
                f = m[r][c] * iv % P
                m[r] = [(a - f * b) % P for a, b in zip(m[r], m[c])]
    return d % P


# ---------------- polynomials (dict exponent-tuple -> coeff) ----------------
def monomials(n, d):
    out = []
    for c in itertools.combinations_with_replacement(range(n), d):
        e = [0] * n
        for i in c:
            e[i] += 1
        out.append(tuple(e))
    return sorted(set(out), reverse=True)


def padd(a, b, cb=1):
    out = dict(a)
    for k, v in b.items():
        w = (out.get(k, 0) + cb * v) % P
        if w:
            out[k] = w
        else:
            out.pop(k, None)
    return out


def pscale(a, c):
    c %= P
    return {k: v * c % P for k, v in a.items()} if c else {}


def pmul(a, b, maxdeg=None):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            if maxdeg is not None and sum(k) > maxdeg:
                continue
            out[k] = (out.get(k, 0) + va * vb) % P
    return {k: v for k, v in out.items() if v}


def ppow(a, k, n, maxdeg=None):
    out = {tuple([0] * n): 1}
    for _ in range(k):
        out = pmul(out, a, maxdeg)
    return out


def plin_sub(f, A):
    """f(A w): substitute w_i -> sum_j A[i][j] w_j."""
    n = len(A)
    lin = []
    for i in range(n):
        lin.append({tuple(int(j == k) for k in range(n)): A[i][j] % P for j in range(n) if A[i][j] % P})
    out = {}
    cache = {}
    for e, c in f.items():
        term = {tuple([0] * n): c}
        for i, ei in enumerate(e):
            if ei:
                key = (i, ei)
                if key not in cache:
                    cache[key] = ppow(lin[i], ei, n)
                term = pmul(term, cache[key])
        out = padd(out, term)
    return out


def pshift(f, omega):
    """f(omega + xi) as a polynomial in xi."""
    n = len(omega)
    out = {}
    for e, c in f.items():
        term = {tuple([0] * n): c}
        for i, ei in enumerate(e):
            if ei:
                lin = {tuple([0] * n): omega[i] % P} if omega[i] % P else {}
                lin = padd(lin, {tuple(int(j == i) for j in range(n)): 1})
                term = pmul(term, ppow(lin, ei, n))
        out = padd(out, term)
    return out


def phomog(f, d):
    return {k: v for k, v in f.items() if sum(k) == d}


def pdiff(f, i):
    out = {}
    for e, c in f.items():
        if e[i]:
            k = list(e)
            k[i] -= 1
            out[tuple(k)] = (out.get(tuple(k), 0) + c * e[i]) % P
    return {k: v for k, v in out.items() if v}


def peval(f, pt):
    tot = 0
    for e, c in f.items():
        t = c
        for x, k in zip(pt, e):
            if k:
                t = t * pow(x, k, P) % P
        tot += t
    return tot % P


def pvec(f, mons):
    return [f.get(m, 0) % P for m in mons]


def vec2p(v, mons):
    return {m: c % P for m, c in zip(mons, v) if c % P}


def pstr(f, names=None):
    if not f:
        return '0'
    n = len(next(iter(f)))
    names = names or ['w%d' % (i + 1) for i in range(n)]
    terms = []
    for e in sorted(f, reverse=True):
        mon = '*'.join(('%s^%d' % (names[i], k) if k > 1 else names[i]) for i, k in enumerate(e) if k)
        terms.append('%d%s' % (f[e], ('*' + mon) if mon else ''))
    return ' + '.join(terms)


def reynolds(f, mats):
    out = {}
    for A in mats:
        out = padd(out, plin_sub(f, A))
    return pscale(out, inv(len(mats)))


def invariant_basis(mats, n, d):
    mons = monomials(n, d)
    rows = [pvec(reynolds({m: 1}, mats), mons) for m in mons]
    red, _ = rref(rows, len(mons))
    return red, mons


def span_basis(polys, mons):
    rows = [pvec(f, mons) for f in polys]
    if not rows:
        return [], []
    red, piv = rref(rows, len(mons))
    return red, piv


def in_span(vec, basis_rows):
    if not basis_rows:
        return all(v % P == 0 for v in vec)
    return rank(basis_rows + [vec]) == rank(basis_rows)
