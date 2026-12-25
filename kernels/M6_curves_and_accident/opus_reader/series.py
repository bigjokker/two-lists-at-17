"""Opus R230: truncated multivariate power series over K = Q(T) for the rectangle chart (own code).

Variables (index): x0=x, x1=y, x2=z, x3=u, x4=v, x5=r.  Chart (README sec. 1, rebuilt by hand in NOTES.md):
  row1 = A + x C + y L + z X,   row2 = W + m (u C + v L) + r X,   W = D + T E, X = 2E - T D, g = 4 + 2T^2, m = g/4.
Label value = (b1, b2) G^-1 (b1, b2)^T by direct 2x2 Gram inversion, expanded to total degree NMAX.
"""
from sympy import QQ
from sympy.polys.fields import field

K, T = field("T", QQ)
NV = 6
NAMES = ['x', 'y', 'z', 'u', 'v', 'r']
ZERO = K(0)
ONE = K(1)


def mono(i):
    e = [0] * NV
    e[i] = 1
    return tuple(e)


ZE = (0,) * NV


def s_const(c):
    c = K(c)
    return {} if c == 0 else {ZE: c}


def s_var(i, c=1):
    return {mono(i): K(c)}


def s_add(*ss):
    out = {}
    for s in ss:
        for e, c in s.items():
            v = out.get(e, ZERO) + c
            if v == 0:
                out.pop(e, None)
            else:
                out[e] = v
    return out


def s_scale(s, c):
    c = K(c)
    if c == 0:
        return {}
    return {e: v * c for e, v in s.items()}


def s_neg(s):
    return {e: -v for e, v in s.items()}


def s_sub(a, b):
    return s_add(a, s_neg(b))


def s_trunc(s, n):
    return {e: c for e, c in s.items() if sum(e) <= n}


def s_mul(a, b, n):
    out = {}
    for e1, c1 in a.items():
        d1 = sum(e1)
        if d1 > n:
            continue
        for e2, c2 in b.items():
            if d1 + sum(e2) > n:
                continue
            e = tuple(p + q for p, q in zip(e1, e2))
            v = out.get(e, ZERO) + c1 * c2
            if v == 0:
                out.pop(e, None)
            else:
                out[e] = v
    return out


def s_pow(a, k, n):
    out = s_const(1)
    for _ in range(k):
        out = s_mul(out, a, n)
    return out


def s_inv(a, n):
    """1/a for a series with nonzero constant term."""
    c0 = a.get(ZE, ZERO)
    assert c0 != 0
    rest = s_scale({e: c for e, c in a.items() if e != ZE}, ONE / c0)
    out = s_const(1)
    term = s_const(1)
    for _ in range(n):
        term = s_mul(term, s_neg(rest), n)
        if not term:
            break
        out = s_add(out, term)
    return s_scale(out, ONE / c0)


def s_deg_part(s, d):
    return {e: c for e, c in s.items() if sum(e) == d}


def s_subst_r(s, rser, n):
    """Substitute r = rser (a series in x..v, no r) into s (series in x..v, r)."""
    # group by power of r
    by = {}
    for e, c in s.items():
        k = e[5]
        e0 = e[:5] + (0,)
        by.setdefault(k, {})[e0] = c
    out = {}
    rp = s_const(1)
    for k in range(0, max(by) + 1 if by else 1):
        if k > 0:
            rp = s_mul(rp, rser, n)
        if k in by:
            out = s_add(out, s_mul(by[k], rp, n))
    return out


# chart vectors (chart order 0..5)
A = [1, 1, -1, -1, 0, 0]
D = [1, -1, -1, 1, 0, 0]
E = [0, 0, 0, 0, 1, -1]
C = [1, -1, 1, -1, 0, 0]
L = [1, 1, 1, 1, -2, -2]
g = 4 + 2 * T ** 2
m = g / 4
W = [D[i] + T * E[i] for i in range(6)]
X = [2 * E[i] - T * D[i] for i in range(6)]


def rows():
    r1 = []
    r2 = []
    for i in range(6):
        r1.append(s_add(s_const(A[i]), s_var(0, C[i]), s_var(1, L[i]), s_var(2, X[i])))
        r2.append(s_add(s_const(W[i]), s_var(3, m * C[i]), s_var(4, m * L[i]), s_var(5, X[i])))
    return r1, r2


def dot(u, w, n):
    out = {}
    for i in range(6):
        out = s_add(out, s_mul(u[i], w[i], n))
    return out


SINGLES = [(i,) for i in range(6)]
EDGES = [(i, j) for i in range(6) for j in range(i + 1, 6)]


def label_vec(lab):
    v = [0] * 6
    for i in lab:
        v[i] += 1
    return v


def label_sums(lab):
    """(a, h, c, l, j) = sums of A, W, C, L, X over the label's vertices (elements of K)."""
    a = sum(A[i] for i in lab)
    h = sum((W[i] for i in lab), ZERO)
    c = sum(C[i] for i in lab)
    l = sum(L[i] for i in lab)
    j = sum((X[i] for i in lab), ZERO)
    return K(a), K(h), K(c), K(l), K(j)


def base_value(lab):
    a, h, c, l, j = label_sums(lab)
    return a * a / 4 + h * h / g


def label_values(n):
    """Exact series (in x,y,z,u,v,r) of every label value, truncated at total degree n."""
    r1, r2 = rows()
    G11 = dot(r1, r1, n)
    G12 = dot(r1, r2, n)
    G22 = dot(r2, r2, n)
    det = s_sub(s_mul(G11, G22, n), s_mul(G12, G12, n))
    idet = s_inv(det, n)
    vals = {}
    for lab in SINGLES + EDGES:
        chi = label_vec(lab)
        b1 = {}
        b2 = {}
        for i in range(6):
            if chi[i]:
                b1 = s_add(b1, s_scale(r1[i], chi[i]))
                b2 = s_add(b2, s_scale(r2[i], chi[i]))
        N = s_add(s_mul(s_mul(b1, b1, n), G22, n),
                  s_scale(s_mul(s_mul(b1, b2, n), G12, n), -2),
                  s_mul(s_mul(b2, b2, n), G11, n))
        vals[lab] = s_mul(N, idet, n)
    return vals, {'G11': G11, 'G12': G12, 'G22': G22, 'det': det}


def solve_r(vals, n):
    """r(x,..,v) with d4 + d5 = 2T^2/g on the slice, by fixed-point iteration with the unit derivative 8T/g."""
    S = s_add(vals[(4,)], vals[(5,)], s_const(-2 * T ** 2 / g))
    # check: constant 0, linear part = 8T/g r
    assert S.get(ZE, ZERO) == 0
    lin = s_deg_part(S, 1)
    assert lin == {mono(5): 8 * T / g}, lin
    rser = {}
    for _ in range(n + 1):
        Sr = s_subst_r(S, rser, n)
        rser = s_sub(rser, s_scale(Sr, g / (8 * T)))
        rser = s_trunc(rser, n)
    assert not s_subst_r(S, rser, n), 'r not solved'
    return rser, S


def to_str(s):
    items = []
    for e, c in sorted(s.items()):
        mon = '*'.join(f'{NAMES[i]}^{k}' if k > 1 else NAMES[i] for i, k in enumerate(e) if k)
        items.append(f'({c.as_expr()})*{mon if mon else "1"}')
    return ' + '.join(items) if items else '0'
