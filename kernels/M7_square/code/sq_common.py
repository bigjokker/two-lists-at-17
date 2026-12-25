# sq_common.py -- Claude (lead) R228. Independent chart and group at the square with two zero vectors.
# Chart (written from bot_work/after227/square/README.md section 1, with the complement basis halved so that the
# coordinates are literally those of fable522/r226x: BW = W, BN = N/2):
#   plane(t) = row space of BW + t BN, t a 2x3 matrix, coordinates (t00,t01,t02,t10,t11,t12) row-major.
# Labels: 0..5 singletons e_i, then 6..20 pairs e_i+e_j (i<j, lexicographic).
# A vertex permutation s acts by (s.v)_{s(i)} = v_i.  If s fixes the plane, BW S^T = a BW and BN S^T = b BN,
# and plane(t) S^T = a (BW + a^-1 t b BN): the action on t is t -> a^-1 t b.
from fractions import Fraction as Fr
import itertools

P_ = 17
EDGES = list(itertools.combinations(range(6), 2))
LABELS = [(i,) for i in range(6)] + list(EDGES)
XV = [[1 if t in lab else 0 for t in range(6)] for lab in LABELS]

BW = [[Fr(x) for x in r] for r in ([0, 0, 1, 0, 0, -1], [0, 0, 0, 1, -1, 0])]
BN = [[Fr(x, 2) for x in r] for r in ([2, 0, 0, -1, -1, 0], [0, 2, 0, -1, -1, 0], [0, 0, 2, -2, -2, 2])]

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

def permute_vec(s, v):
    o = [0] * 6
    for i in range(6):
        o[s[i]] = v[i]
    return o

def in_span_coords(B, v):
    """coordinates c with c B = v exactly, or None."""
    k = len(B)
    G = matmul(B, transpose(B))
    Gi = inv(G)
    rhs = [dot(r, v) for r in B]
    c = [sum(Gi[i][j] * rhs[j] for j in range(k)) for i in range(k)]
    back = [sum(c[i] * B[i][j] for i in range(k)) for j in range(6)]
    return c if back == list(v) else None

def group():
    """all vertex permutations fixing the plane, with a (2x2), b (3x3) and the 6x6 action on t (exact)."""
    out = []
    for s in itertools.permutations(range(6)):
        a = []
        ok = True
        for r in BW:
            c = in_span_coords(BW, permute_vec(s, r))
            if c is None:
                ok = False; break
            a.append(c)
        if not ok:
            continue
        b = [in_span_coords(BN, permute_vec(s, r)) for r in BN]
        assert all(x is not None for x in b)
        # rows: BW S^T = a BW means row r of BW maps to sum_r' a[r][r'] BW[r']
        ai = inv(a)
        # t -> a^-1 t b ; index (r, q) -> 3 r + q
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
    """rows of BW + t BN for a 2x3 matrix t (exact)."""
    return [[BW[r][j] + sum(t[r][q] * BN[q][j] for q in range(3)) for j in range(6)] for r in range(2)]

def values(t):
    """exact 21 labelled values lambda^t P lambda of the plane(t)."""
    B = plane_rows(t)
    Gm = matmul(B, transpose(B))
    Gi = inv(Gm)
    out = []
    for x in XV:
        bx = [dot(r, x) for r in B]
        out.append(sum(bx[i] * Gi[i][j] * bx[j] for i in range(2) for j in range(2)))
    return out
