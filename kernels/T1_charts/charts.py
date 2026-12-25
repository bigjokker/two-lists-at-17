"""charts.py -- bind every chart used for the eighteen exceptional rows to the stored row bytes.

Usage: python -I -B charts.py PACKAGE_ROOT [--controls]
Reads only PACKAGE_ROOT/data/REPS.bin (22 bytes per row: s, the six diagonal entries, the fifteen entries x_ij,
i < j in lexicographic order, all mod 17). Standard library only.

For each chart below (a centre plane W0 given by two rational rows, three complement rows, and a map from chart
vertices to stored vertices) it checks:
  1. the orthogonal projector P0 of W0 is 17-integral and, after the vertex map, P0 mod 17 equals the stored row;
  2. the five chart rows lie in the sum-zero space, are independent mod 17, and the Gram determinants of the two
     blocks are 17-units, so the chart covers the whole residue disc;
  3. the stabiliser of the stored row (computed over all 720 permutations) fixes W0 exactly over Q, and equals the
     stabiliser of W0.
It prints one line per row and a final line, and exits 0 only if every check passes. With --controls it instead
damages one byte of each of the eighteen rows in memory and requires every damaged row to be rejected.
The constants are those of the modules that decide the rows (centres, cross certificates, square, small rows,
rectangles, S3 and hexagon); each block names its module.
"""
import sys, os, itertools
from fractions import Fraction as Fr

P = 17
PAIRS = list(itertools.combinations(range(6), 2))
ID = (0, 1, 2, 3, 4, 5)


def F(rows):
    return [[Fr(x) for x in r] for r in rows]


CHARTS = []  # (row, name, BW, BN, map chart vertex -> stored vertex)
# centres module (exact centres); the triangle with zeros needs the substitution (3,4,5,0,1,2)
CHARTS += [
    (70167, 'centres quad_pair', F([[1, 1, 1, 1, -2, -2], [0, 0, 0, 0, 1, -1]]),
     F([[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, 0, 0], [1, 1, -1, -1, 0, 0]]), ID),
    (67354, 'centres doubled_triangle', F([[1, 1, -1, -1, 0, 0], [1, 1, 1, 1, -2, -2]]),
     F([[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, 0, 0], [0, 0, 0, 0, 1, -1]]), ID),
    (34741, 'centres triangle_zeros', F([[1, -1, 0, 0, 0, 0], [1, 1, -2, 0, 0, 0]]),
     F([[1, 1, 1, -1, -1, -1], [0, 0, 0, 1, -1, 0], [0, 0, 0, 1, 1, -2]]), (3, 4, 5, 0, 1, 2)),
    (70015, 'centres cross', F([[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, -1, 1]]),
     F([[2, 2, -1, -1, -1, -1], [0, 0, 1, 1, -1, -1], [0, 0, 1, -1, 1, -1]]), ID),
    (70015, 'cross certificates', F([[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, -1, 1]]),
     F([[2, 2, -1, -1, -1, -1], [0, 0, 1, 1, -1, -1], [0, 0, 1, -1, 1, -1]]), ID),
]
# square module: W and N/2
CHARTS += [(37041, 'square', F([[0, 0, 1, 0, 0, -1], [0, 0, 0, 1, -1, 0]]),
            [[Fr(x, 2) for x in r] for r in ([2, 0, 0, -1, -1, 0], [0, 2, 0, -1, -1, 0], [0, 0, 2, -2, -2, 2])], ID)]
# small rows module: rational centres and complements
CHARTS += [
    (45136, 'small_rows', F([[1, -1, 5, -5, 0, 0], [0, 0, 0, 0, 1, -1]]),
     F([['127/156', '-23/156', '-41/156', '-11/156', '-1/6', '-1/6'], ['-23/156', '127/156', '-11/156', '-41/156', '-1/6', '-1/6'],
        ['-41/156', '-11/156', '55/156', '49/156', '-1/6', '-1/6']]), ID),
    (58580, 'small_rows', F([[3, -3, 1, -1, 0, 0], [0, 0, 0, 0, 1, -1]]),
     F([['23/60', '17/60', '-19/60', '-1/60', '-1/6', '-1/6'], ['17/60', '23/60', '-1/60', '-19/60', '-1/6', '-1/6'],
        ['-19/60', '-1/60', '47/60', '-7/60', '-1/6', '-1/6']]), ID),
    (70006, 'small_rows', F([[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, 2, -2]]),
     F([['1/3', '1/3', '-1/6', '-1/6', '-1/6', '-1/6'], ['-1/6', '-1/6', '11/15', '-1/15', '-11/30', '1/30'],
        ['-1/6', '-1/6', '-1/15', '11/15', '1/30', '-11/30']]), ID),
    (70301, 'small_rows', F([[2, -2, 0, -1, 1, 0], [2, 0, -2, -1, 0, 1]]),
     F([['3/10', '1/10', '1/10', '1/10', '-3/10', '-3/10'], ['1/10', '3/10', '1/10', '-3/10', '1/10', '-3/10'],
        ['1/10', '1/10', '3/10', '-3/10', '-3/10', '1/10']]), ID),
]
# rectangles module: A, W = D + T E; complement C, L, X = 2E - T D; table "chart vertex for each stored vertex"
_A, _D, _E = (1, 1, -1, -1, 0, 0), (1, -1, -1, 1, 0, 0), (0, 0, 0, 0, 1, -1)
_C, _L = (1, -1, 1, -1, 0, 0), (1, 1, 1, 1, -2, -2)
for T, row, stored_to_chart in [(1, 58924, (4, 5, 0, 3, 2, 1)), (3, 58141, (0, 1, 3, 2, 4, 5)), (4, 65438, ID),
                                (5, 52042, (0, 1, 3, 2, 5, 4)), (6, 70246, (0, 3, 2, 1, 4, 5)), (8, 34385, (0, 2, 3, 1, 5, 4))]:
    Wv = [d + T * e for d, e in zip(_D, _E)]
    Xv = [2 * e - T * d for d, e in zip(_D, _E)]
    CHARTS.append((row, 'rectangles T=%d' % T, F([_A, Wv]), F([_C, _L, Xv]),
                   tuple(stored_to_chart.index(i) for i in range(6))))
# S3 module: rows (a + y1, a - y1), (b + y2, b - y2), y = T w, chart vertices (A0,A1,A2,B0,B1,B2); anti-diagonal complement
_a, _b, _w1, _w2 = (1, -1, 0), (1, 1, -2), (-1, -1, 2), (3, -3, 0)
_stored = ('A0', 'B0', 'B2', 'B1', 'A1', 'A2')
_chartv = ('A0', 'A1', 'A2', 'B0', 'B1', 'B2')
for T, row, vmap in [(12, 67353, tuple(_stored.index(c) for c in _chartv)), (14, 67355, tuple(_stored.index(c) for c in _chartv)),
                     (0, 67354, (0, 2, 4, 1, 3, 5))]:
    y1 = [T * v for v in _w1]
    y2 = [T * v for v in _w2]
    r1 = [_a[i] + y1[i] for i in range(3)] + [_a[i] - y1[i] for i in range(3)]
    r2 = [_b[i] + y2[i] for i in range(3)] + [_b[i] - y2[i] for i in range(3)]
    CHARTS.append((row, 'S3 T=%d' % T, F([r1, r2]), F([[1, 0, 0, -1, 0, 0], [0, 1, 0, 0, -1, 0], [0, 0, 1, 0, 0, -1]]), vmap))
# hexagon module: the numbered hexagon is a relabelling of the stored row
CHARTS.append((67352, 'hexagon', F([[2, 1, -1, -2, -1, 1], [0, 1, 1, 0, -1, -1]]),
               F([[0, 1, -1, 0, 1, -1], [1, -1, 1, -1, 1, -1], [2, -1, -1, 2, -1, -1]]), (0, 1, 4, 3, 5, 2)))

EXCEPTIONAL = [34385, 34741, 37041, 45136, 52042, 58141, 58580, 58924, 65438, 67352, 67353, 67354, 67355, 70006,
               70015, 70167, 70246, 70301]


def red(x):
    if x.denominator % P == 0:
        raise ValueError('not 17-integral')
    return x.numerator * pow(x.denominator, -1, P) % P


def mat(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def tr(A):
    return [list(r) for r in zip(*A)]


def det(M):
    M = [list(r) for r in M]
    n, d = len(M), Fr(1)
    for c in range(n):
        pr = next((i for i in range(c, n) if M[i][c] != 0), None)
        if pr is None:
            return Fr(0)
        if pr != c:
            M[c], M[pr] = M[pr], M[c]
            d = -d
        d *= M[c][c]
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return d


def rank(rows, modp):
    M = [[red(x) if modp else Fr(x) for x in r] for r in rows]
    rk = 0
    for c in range(len(M[0])):
        pr = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if pr is None:
            continue
        M[rk], M[pr] = M[pr], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                if modp:
                    f = M[i][c] * pow(M[rk][c], -1, P) % P
                    M[i] = [(x - f * y) % P for x, y in zip(M[i], M[rk])]
                else:
                    f = M[i][c] / M[rk][c]
                    M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk


def projector(BW):
    g = mat(BW, tr(BW))
    dg = g[0][0] * g[1][1] - g[0][1] * g[1][0]
    gi = [[g[1][1] / dg, -g[0][1] / dg], [-g[1][0] / dg, g[0][0] / dg]]
    return mat(mat(tr(BW), gi), BW), dg


def act(s, x):
    y = [[0] * 6 for _ in range(6)]
    for a in range(6):
        for b in range(6):
            y[s[a]][s[b]] = x[a][b]
    return y


def decode(rec):
    x = [[0] * 6 for _ in range(6)]
    for i in range(6):
        x[i][i] = rec[1 + i]
    for k, (i, j) in enumerate(PAIRS):
        x[i][j] = x[j][i] = rec[7 + k]
    return x


def fixes(s, BW):
    img = [[r[s.index(i)] for i in range(6)] for r in BW]
    return rank(BW + img, False) == 2


def check(row, BW, BN, vmap, data):
    rec = data[22 * row: 22 * row + 22]
    if len(rec) != 22 or rec[0] != 1:
        return 'not an interior row'
    x = decode(rec)
    P0, dg = projector(BW)
    try:
        P0r = [[red(v) for v in r] for r in P0]
    except ValueError:
        return 'centre projector not 17-integral'
    if act(vmap, P0r) != x:
        return 'centre does not reduce to the stored row'
    if any(sum(r) != 0 for r in BW + BN):
        return 'chart row outside the sum-zero space'
    if rank(BW + BN, True) != 5:
        return 'chart rows dependent mod 17'
    if dg.numerator % P == 0 or det(mat(BN, tr(BN))).numerator % P == 0:
        return 'Gram determinant not a unit'
    stab = [s for s in itertools.permutations(range(6)) if act(s, x) == x]
    inv = [vmap.index(i) for i in range(6)]
    stab_chart = sorted(tuple(inv[s[vmap[i]]] for i in range(6)) for s in stab)
    if not all(fixes(s, BW) for s in stab_chart):
        return 'stabiliser does not fix the centre'
    if sorted(s for s in itertools.permutations(range(6)) if fixes(s, BW)) != stab_chart:
        return 'stabiliser of the centre differs from that of the row'
    return 'ok %d' % len(stab)


def controls(data):
    """damage one off-diagonal byte of each exceptional row (in memory); every damaged row must be rejected."""
    rejected = 0
    for row in EXCEPTIONAL:
        d2 = bytearray(data)
        d2[22 * row + 7] = (d2[22 * row + 7] + 1) % P
        outs = [check(r, BW, BN, vmap, bytes(d2)) for r, name, BW, BN, vmap in CHARTS if r == row]
        rejected += int(all(not o.startswith('ok') for o in outs))
    print('%s controls: %d of %d damaged rows rejected' % ('PASS' if rejected == len(EXCEPTIONAL) else 'FAIL', rejected,
                                                          len(EXCEPTIONAL)))
    return rejected == len(EXCEPTIONAL)


def main():
    sys.stdout.reconfigure(newline='\n')  # the same bytes on every platform
    root = sys.argv[1]
    data = open(os.path.join(root, 'data', 'REPS.bin'), 'rb').read()
    if '--controls' in sys.argv[2:]:
        return 0 if controls(data) else 1
    results = {}
    for row, name, BW, BN, vmap in CHARTS:
        results.setdefault(row, []).append((name, check(row, BW, BN, vmap, data)))
    bad = 0
    for row in EXCEPTIONAL:
        rs = results.get(row, [])
        ok = rs and all(r.startswith('ok') for _, r in rs)
        bad += 0 if ok else 1
        stab = rs[0][1].split()[1] if ok else '-'
        print('%s B%05d charts=%d stabiliser=%s %s' % ('PASS' if ok else 'FAIL', row, len(rs), stab,
                                                       '; '.join(n if r.startswith('ok') else n + ': ' + r for n, r in rs)))
    print('%s charts: %d rows, %d charts' % ('PASS' if bad == 0 else 'FAIL', len(EXCEPTIONAL), len(CHARTS)))
    return 0 if bad == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
