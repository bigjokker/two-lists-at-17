# ct_common.py -- Claude (lead) R229. Exact chart at an isolated rational centre (generalises my R228 sq_common.py
# and dt_common.py).  The centre is chosen by the environment variable CT_CENTRE:
#   doubled_triangle, triangle_zeros, cross, quad_pair  (the four inherited centres), square_zeros (regression control).
# For each centre: an exact rational projector P0 (my own formula), BW = two orthogonal rows spanning its image W,
# BN = three rows spanning N = W-perp inside the sum-zero space V.  plane(t) = row space of BW + t BN, t a 2x3 matrix,
# coordinates (t00,t01,t02,t10,t11,t12) row-major.  Because BW.BN^T = 0, Gram(t) = g0 + t Gam t^T.
# A vertex permutation s acts by (s.v)_{s(i)} = v_i.  If s fixes the plane, BW S^T = a BW and BN S^T = b BN and the
# action on t is t -> a^-1 t b (exact, rational).
# Labels: 0..5 singletons e_i, then 6..20 pairs e_i + e_j (i<j, lexicographic).
import itertools, os
from fractions import Fraction as Fr

P_ = 17
EDGES = list(itertools.combinations(range(6), 2))
LABELS = [(i,) for i in range(6)] + list(EDGES)
XV = [[1 if t in lab else 0 for t in range(6)] for lab in LABELS]
CENTRE = os.environ.get('CT_CENTRE', '')

_CH = {
    # quadruple point and a mirror pair: W = <(1,1,1,1,-2,-2), (0,0,0,0,1,-1)>, N = sum-zero vectors on the first four
    'quad_pair': ([[1, 1, 1, 1, -2, -2], [0, 0, 0, 0, 1, -1]],
                  [[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, 0, 0], [1, 1, -1, -1, 0, 0]]),
    # doubled triangle (my R228 dt_common chart): W = vectors constant on {0,1},{2,3},{4,5} with sum 0
    'doubled_triangle': ([[1, 1, -1, -1, 0, 0], [1, 1, 1, 1, -2, -2]],
                         [[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, 0, 0], [0, 0, 0, 0, 1, -1]]),
    # triangle and three zero vectors: W = sum-zero vectors on {0,1,2}
    'triangle_zeros': ([[1, -1, 0, 0, 0, 0], [1, 1, -2, 0, 0, 0]],
                       [[1, 1, 1, -1, -1, -1], [0, 0, 0, 1, -1, 0], [0, 0, 0, 1, 1, -2]]),
    # cross: frame (x,-x,y,-y,-y,y), |x|^2 = 1/2, |y|^2 = 1/4: W = <(1,-1,0,0,0,0), (0,0,1,-1,-1,1)>
    'cross': ([[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, -1, 1]],
              [[2, 2, -1, -1, -1, -1], [0, 0, 1, 1, -1, -1], [0, 0, 1, -1, 1, -1]]),
    # square and two zero vectors (control; same plane as R228 sq_common, BW = W, complement re-chosen orthogonal)
    'square_zeros': ([[0, 0, 1, 0, 0, -1], [0, 0, 0, 1, -1, 0]],
                     [[1, -1, 0, 0, 0, 0], [2, 2, -1, -1, -1, -1], [0, 0, 1, -1, -1, 1]]),
}


def dot(u, v):
    return sum(a * b for a, b in zip(u, v))


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def transpose(A):
    return [list(r) for r in zip(*A)]


def inv(A):
    n = len(A)
    M = [list(map(Fr, r)) + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        pr = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[pr] = M[pr], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [r[n:] for r in M]


if CENTRE not in _CH:
    raise SystemExit('set CT_CENTRE to one of ' + ', '.join(sorted(_CH)))
BW = [[Fr(x) for x in r] for r in _CH[CENTRE][0]]
BN = [[Fr(x) for x in r] for r in _CH[CENTRE][1]]


def projector():
    g0 = matmul(BW, transpose(BW))
    gi = inv(g0)
    return matmul(matmul(transpose(BW), gi), BW)


def _checks():
    for r in BW + BN:
        assert sum(r) == 0, 'not in V'
    for r in BW:
        for s in BN:
            assert dot(r, s) == 0, 'N not orthogonal to W'
    g0 = matmul(BW, transpose(BW))
    assert g0[0][1] == 0 and g0[1][0] == 0, 'BW rows not orthogonal'
    # the five rows are independent mod 17 (so the chart covers the residue disc)
    rows = [[int(x) % P_ for x in r] for r in BW + BN]
    assert _rank_mod(rows) == 5
    P0 = projector()
    n = 6
    assert all(P0[i][j] == P0[j][i] for i in range(n) for j in range(n))
    assert matmul(P0, P0) == P0 and all(sum(r) == 0 for r in P0) and sum(P0[i][i] for i in range(n)) == 2


def _rank_mod(M):
    M = [list(r) for r in M]
    r = 0
    for c in range(len(M[0])):
        pr = next((i for i in range(r, len(M)) if M[i][c] % P_), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        iv = pow(M[r][c], -1, P_)
        M[r] = [x * iv % P_ for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % P_:
                f = M[i][c]
                M[i] = [(x - f * y) % P_ for x, y in zip(M[i], M[r])]
        r += 1
    return r


_checks()


def permute_vec(s, v):
    o = [0] * 6
    for i in range(6):
        o[s[i]] = v[i]
    return o


def in_span_coords(B, v):
    k = len(B)
    G = matmul(B, transpose(B))
    Gi = inv(G)
    rhs = [dot(r, v) for r in B]
    c = [sum(Gi[i][j] * rhs[j] for j in range(k)) for i in range(k)]
    back = [sum(c[i] * B[i][j] for i in range(k)) for j in range(6)]
    return c if back == list(v) else None


def group():
    out = []
    for s in itertools.permutations(range(6)):
        a = []
        ok = True
        for r in BW:
            c = in_span_coords(BW, permute_vec(s, r))
            if c is None:
                ok = False
                break
            a.append(c)
        if not ok:
            continue
        b = [in_span_coords(BN, permute_vec(s, r)) for r in BN]
        assert all(x is not None for x in b)
        ai = inv(a)
        rho = [[Fr(0)] * 6 for _ in range(6)]
        for r2 in range(2):
            for q2 in range(3):
                for r in range(2):
                    for q in range(3):
                        rho[3 * r2 + q2][3 * r + q] += ai[r2][r] * b[q][q2]
        out.append({"perm": s, "a": a, "b": b, "rho": rho})
    return out


def red(x, p=P_):
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, p) % p


def rho_mod(g, p=P_):
    return [[red(x, p) for x in r] for r in g["rho"]]


def plane_rows(t):
    return [[BW[r][j] + sum(t[r][q] * BN[q][j] for q in range(3)) for j in range(6)] for r in range(2)]


def values(t):
    B = plane_rows(t)
    Gm = matmul(B, transpose(B))
    Gi = inv(Gm)
    out = []
    for x in XV:
        bx = [dot(r, x) for r in B]
        out.append(sum(bx[i] * Gi[i][j] * bx[j] for i in range(2) for j in range(2)))
    return out


def reduced_record():
    """(diag, off) of P0 mod 17 in the REPS.bin layout."""
    P0 = projector()
    return [red(P0[i][i]) for i in range(6)], [red(P0[i][j]) for (i, j) in EDGES]
