"""Opus R231: bind the four rows from REPS.bin (own code, written before opening any producer code).

Record layout (bot_work/after228/base/README.md line 32): 22 bytes = t mod 17, six diagonal entries,
fifteen upper-triangular entries in lexicographic order (01,02,...,45), each in 0..16.
"""
import hashlib
import itertools
import os
import sys
from fractions import Fraction as Fr

P = 17
ROWS = {'B45136': 45136, 'B58580': 58580, 'B70006': 70006, 'B70301': 70301}
PAIRS = [(i, j) for i in range(6) for j in range(i + 1, 6)]
LABELS = [('e', i) for i in range(6)] + [('p', ij) for ij in PAIRS]


def lab_name(lab):
    return 'e%d' % lab[1] if lab[0] == 'e' else 'p%d%d' % lab[1]


def lab_vec(lab):
    v = [0] * 6
    if lab[0] == 'e':
        v[lab[1]] = 1
    else:
        v[lab[1][0]] = 1
        v[lab[1][1]] = 1
    return v


def default_reps():
    here = os.path.dirname(os.path.abspath(__file__))
    return os.path.normpath(os.path.join(here, '..', '..', '..', '..', 'bot_work', 'after228', 'base', 'REPS.bin'))


def read_row(path, b):
    with open(path, 'rb') as fh:
        fh.seek(22 * b)
        rec = fh.read(22)
    assert len(rec) == 22
    scale = rec[0]
    x = [[0] * 6 for _ in range(6)]
    for i in range(6):
        x[i][i] = rec[1 + i]
    for k, (i, j) in enumerate(PAIRS):
        x[i][j] = x[j][i] = rec[7 + k]
    return scale, x, rec


def matmul_mod(a, b, p=P):
    n, m, k = len(a), len(b[0]), len(b)
    return [[sum(a[i][t] * b[t][j] for t in range(k)) % p for j in range(m)] for i in range(n)]


def rank_mod(rows, p=P):
    m = [list(r) for r in rows]
    rk, col = 0, 0
    ncol = len(m[0]) if m else 0
    for col in range(ncol):
        piv = None
        for r in range(rk, len(m)):
            if m[r][col] % p:
                piv = r
                break
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        inv = pow(m[rk][col], p - 2, p)
        m[rk] = [(v * inv) % p for v in m[rk]]
        for r in range(len(m)):
            if r != rk and m[r][col] % p:
                f = m[r][col]
                m[r] = [(a - f * b) % p for a, b in zip(m[r], m[rk])]
        rk += 1
    return rk


def check_row(x, scale):
    out = {}
    out['symmetric'] = all(x[i][j] == x[j][i] for i in range(6) for j in range(6))
    x2 = matmul_mod(x, x)
    out['idempotent'] = (x2 == [[v % P for v in r] for r in x])
    out['kills_ones'] = all(sum(r) % P == 0 for r in x)
    out['trace'] = sum(x[i][i] for i in range(6)) % P
    out['rank'] = rank_mod(x)
    out['scale'] = scale
    return out


def perm_act(x, g):
    """(g.x)[g(i)][g(j)] = x[i][j], i.e. R_g x R_g^T with R_g e_i = e_g(i)."""
    y = [[0] * 6 for _ in range(6)]
    for i in range(6):
        for j in range(6):
            y[g[i]][g[j]] = x[i][j]
    return y


def stabiliser(x):
    return [g for g in itertools.permutations(range(6)) if perm_act(x, g) == x]


def cycles(g):
    seen, cyc = set(), []
    for i in range(6):
        if i in seen:
            continue
        c, j = [], i
        while j not in seen:
            seen.add(j)
            c.append(j)
            j = g[j]
        if len(c) > 1:
            cyc.append('(' + ''.join(map(str, c)) + ')')
    return ''.join(cyc) or 'id'


# --- exact rational helpers ---
def projector(basis):
    """Orthogonal projector (dot product) onto the row space of basis (list of rational vectors)."""
    k = len(basis)
    gram = [[sum(Fr(a) * b for a, b in zip(basis[i], basis[j])) for j in range(k)] for i in range(k)]
    ginv = inv_rat(gram)
    n = len(basis[0])
    return [[sum(Fr(basis[a][i]) * ginv[a][b] * basis[b][j] for a in range(k) for b in range(k)) for j in range(n)]
            for i in range(n)]


def inv_rat(m):
    n = len(m)
    a = [[Fr(v) for v in r] + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(m)]
    for c in range(n):
        piv = next(r for r in range(c, n) if a[r][c] != 0)
        a[c], a[piv] = a[piv], a[c]
        f = a[c][c]
        a[c] = [v / f for v in a[c]]
        for r in range(n):
            if r != c and a[r][c] != 0:
                g = a[r][c]
                a[r] = [u - g * w for u, w in zip(a[r], a[c])]
    return [r[n:] for r in a]


def det_rat(m):
    n = len(m)
    a = [[Fr(v) for v in r] for r in m]
    d = Fr(1)
    for c in range(n):
        piv = next((r for r in range(c, n) if a[r][c] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != c:
            a[c], a[piv] = a[piv], a[c]
            d = -d
        d *= a[c][c]
        for r in range(c + 1, n):
            if a[r][c] != 0:
                g = a[r][c] / a[c][c]
                a[r] = [u - g * w for u, w in zip(a[r], a[c])]
    return d


def v17(q):
    q = Fr(q)
    if q == 0:
        return 10 ** 9
    n, d, v = q.numerator, q.denominator, 0
    while n % P == 0:
        n //= P
        v += 1
    while d % P == 0:
        d //= P
        v -= 1
    return v


def red(q):
    q = Fr(q)
    assert q.denominator % P != 0, q
    return (q.numerator * pow(q.denominator, P - 2, P)) % P


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


if __name__ == '__main__':
    path = sys.argv[1] if len(sys.argv) > 1 else default_reps()
    print('REPS.bin', path, os.path.getsize(path), sha256(path))
    for name, b in ROWS.items():
        scale, x, rec = read_row(path, b)
        print(name, 'record', rec.hex(), check_row(x, scale))
        st = stabiliser(x)
        print('  |Stab| =', len(st), [cycles(g) for g in st])
