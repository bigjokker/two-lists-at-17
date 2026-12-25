"""L-Fable R230 (four cases): small exact linear algebra over F_p and Q (own code).

Matrices are lists of rows. Over F_p entries are ints in 0..p-1; over Q entries are Fractions.
"""
from fractions import Fraction


def _norm(x, p):
    return x % p if p is not None else Fraction(x)


def rref(rows, p=None):
    """Reduced row echelon form. Returns (R, pivots). Works over F_p (p prime) or Q (p=None)."""
    M = [[_norm(x, p) for x in r] for r in rows]
    if not M:
        return [], []
    ncols = len(M[0])
    piv = []
    r = 0
    for c in range(ncols):
        pr = None
        for i in range(r, len(M)):
            if M[i][c] != 0:
                pr = i
                break
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        inv = pow(M[r][c], -1, p) if p is not None else 1 / M[r][c]
        M[r] = [(x * inv) % p if p is not None else x * inv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                if p is not None:
                    M[i] = [(a - f * b) % p for a, b in zip(M[i], M[r])]
                else:
                    M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == len(M):
            break
    return M[:r], piv


def rank(rows, p=None):
    if not rows:
        return 0
    return len(rref(rows, p)[1])


def nullspace(rows, ncols, p=None):
    """Basis of {x : rows . x = 0} (right kernel), as list of vectors."""
    if not rows:
        one = 1 if p is not None else Fraction(1)
        zero = 0 if p is not None else Fraction(0)
        return [[one if i == j else zero for i in range(ncols)] for j in range(ncols)]
    R, piv = rref(rows, p)
    free = [c for c in range(ncols) if c not in piv]
    basis = []
    for f in free:
        v = [0 if p is not None else Fraction(0)] * ncols
        v[f] = 1 if p is not None else Fraction(1)
        for i, c in enumerate(piv):
            v[c] = (-R[i][f]) % p if p is not None else -R[i][f]
        basis.append(v)
    return basis


def left_kernel(rows, p=None):
    """Basis of {y : y^T rows = 0}: combinations of the rows that vanish."""
    if not rows:
        return []
    n = len(rows)
    T = [[rows[i][j] for i in range(n)] for j in range(len(rows[0]))]
    return nullspace(T, n, p)


def combine(coeffs, rows, p=None):
    """sum_i coeffs[i] * rows[i]."""
    ncols = len(rows[0])
    out = [0 if p is not None else Fraction(0)] * ncols
    for a, r in zip(coeffs, rows):
        if a == 0:
            continue
        for j in range(ncols):
            out[j] = out[j] + a * r[j]
    if p is not None:
        out = [x % p for x in out]
    return out


def matmul(A, B, p=None):
    n, m, k = len(A), len(B), len(B[0])
    out = [[sum(A[i][t] * B[t][j] for t in range(m)) for j in range(k)] for i in range(n)]
    if p is not None:
        out = [[x % p for x in r] for r in out]
    return out


def det(M, p=None):
    n = len(M)
    A = [[_norm(x, p) for x in r] for r in M]
    d = 1 if p is not None else Fraction(1)
    for c in range(n):
        pr = None
        for i in range(c, n):
            if A[i][c] != 0:
                pr = i
                break
        if pr is None:
            return 0 if p is not None else Fraction(0)
        if pr != c:
            A[c], A[pr] = A[pr], A[c]
            d = -d
        d = d * A[c][c]
        inv = pow(A[c][c], -1, p) if p is not None else 1 / A[c][c]
        for i in range(c + 1, n):
            f = A[i][c] * inv
            A[i] = [a - f * b for a, b in zip(A[i], A[c])]
            if p is not None:
                A[i] = [x % p for x in A[i]]
    return d % p if p is not None else d


def inverse(M, p=None):
    n = len(M)
    aug = [list(M[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    R, piv = rref(aug, p)
    assert piv[:n] == list(range(n)), 'singular matrix'
    return [r[n:] for r in R]


def span_contains(basis_rows, v, p=None):
    return rank(basis_rows + [v], p) == rank(basis_rows, p)
