"""L-Fable R230 (four cases): binding of the four rows, stabilisers, labels, classes, centres, chart.

Own code. Inputs: bot_work/after228/base/REPS.bin (22-byte records: scale byte, six diagonal entries,
fifteen off-diagonal entries in lexicographic order, all mod 17). Nothing else is read.

A rational G-fixed centre is proposed per row (CENTRE_BASIS, from the hand analysis in PROOF.md) and
verified here: its projector is 17-integral, reduces to the recorded row, and is fixed by the full
stabiliser of the row.
"""
from fractions import Fraction
from itertools import permutations, combinations
import hashlib
from pathlib import Path

import lf_linalg as la

P = 17
ROOT = Path(__file__).resolve().parents[4]
REPS = ROOT / 'bot_work' / 'after228' / 'base' / 'REPS.bin'
TARGETS = (45136, 58580, 70006, 70301)

# Rational bases of the proposed centres (rows span the plane W0); see PROOF.md section 1.
CENTRE_BASIS = {
    45136: [(1, -1, 5, -5, 0, 0), (0, 0, 0, 0, 1, -1)],
    58580: [(3, -3, 1, -1, 0, 0), (0, 0, 0, 0, 1, -1)],
    70006: [(1, -1, 0, 0, 0, 0), (0, 0, 1, -1, 2, -2)],
    70301: [(2, -2, 0, -1, 1, 0), (2, 0, -2, -1, 0, 1)],
}

PAIRS = list(combinations(range(6), 2))          # lexicographic: 01,02,...,45
LABELS = [('e%d' % i, tuple(1 if k == i else 0 for k in range(6))) for i in range(6)] + \
         [('p%d%d' % (i, j), tuple(1 if k in (i, j) else 0 for k in range(6))) for i, j in PAIRS]
LIST_OF = {name: ('single' if name[0] == 'e' else 'pair') for name, _ in LABELS}


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def read_record(b, data=None):
    if data is None:
        data = REPS.read_bytes()
    assert len(data) % 22 == 0
    r = data[22 * b: 22 * b + 22]
    assert len(r) == 22
    scale, diag, off = r[0], list(r[1:7]), list(r[7:22])
    x = [[0] * 6 for _ in range(6)]
    for i in range(6):
        x[i][i] = diag[i]
    for (i, j), v in zip(PAIRS, off):
        x[i][j] = x[j][i] = v
    return dict(B=b, scale=scale, diag=diag, off=off, x=x, record_hex=r.hex())


def check_projector_mod_p(x):
    """interior row: symmetric idempotent, x1 = 0, trace 2, rank 2 over F_17."""
    xx = la.matmul(x, x, P)
    ok = dict(
        symmetric=all(x[i][j] == x[j][i] for i in range(6) for j in range(6)),
        idempotent=(xx == [[v % P for v in r] for r in x]),
        kills_ones=all(sum(r) % P == 0 for r in x),
        trace_two=(sum(x[i][i] for i in range(6)) % P == 2),
        rank=la.rank(x, P),
    )
    ok['all'] = ok['symmetric'] and ok['idempotent'] and ok['kills_ones'] and ok['trace_two'] and ok['rank'] == 2
    return ok


def stabiliser(x):
    """all permutations pi with x[pi(i)][pi(j)] = x[i][j] (R e_i = e_pi(i) fixes x)."""
    G = []
    for pi in permutations(range(6)):
        if all(x[pi[i]][pi[j]] == x[i][j] for i in range(6) for j in range(i, 6)):
            G.append(pi)
    return G


def act_label(pi, name):
    if name[0] == 'e':
        return 'e%d' % pi[int(name[1])]
    i, j = sorted((pi[int(name[1])], pi[int(name[2])]))
    return 'p%d%d' % (i, j)


def label_orbits(G):
    names = [n for n, _ in LABELS]
    seen, orbits = set(), []
    for n in names:
        if n in seen:
            continue
        orb = sorted({act_label(g, n) for g in G}, key=names.index)
        seen.update(orb)
        orbits.append(orb)
    return orbits


def values_mod_p(x):
    return {name: sum(vec[i] * x[i][j] * vec[j] for i in range(6) for j in range(6)) % P for name, vec in LABELS}


def classes_mod_p(x):
    vals = values_mod_p(x)
    cls = {}
    for name, _ in LABELS:
        cls.setdefault((LIST_OF[name], vals[name]), []).append(name)
    return cls


def projector_of(basis_rows):
    M = [[Fraction(v) for v in r] for r in basis_rows]
    g = la.matmul(M, [list(c) for c in zip(*M)])
    gi = la.inverse(g)
    Mt = [list(c) for c in zip(*M)]
    return la.matmul(la.matmul(Mt, gi), M)


def perm_matrix(pi):
    R = [[0] * 6 for _ in range(6)]
    for i in range(6):
        R[pi[i]][i] = 1
    return R


def centre(b):
    """Verify the proposed rational centre; return chart data."""
    rec = read_record(b)
    x = rec['x']
    G = stabiliser(x)
    BW = [[Fraction(v) for v in r] for r in CENTRE_BASIS[b]]
    P0 = projector_of(BW)
    red = [[None] * 6 for _ in range(6)]
    for i in range(6):
        for j in range(6):
            q = P0[i][j]
            assert q.denominator % P != 0, 'centre not 17-integral'
            red[i][j] = (q.numerator * pow(q.denominator, -1, P)) % P
    reduces = red == x
    fixed = all(P0[pi[i]][pi[j]] == P0[i][j] for pi in G for i in range(6) for j in range(6))
    ones = all(sum(r) == 0 for r in P0)
    # complement projector onto N0 = V minus W0
    Q0 = [[(Fraction(1) if i == j else Fraction(0)) - Fraction(1, 6) - P0[i][j] for j in range(6)] for i in range(6)]
    BN = []
    for i in range(6):
        cand = BN + [Q0[i]]
        if la.rank([[(v.numerator * pow(v.denominator, -1, P)) % P for v in r] for r in cand], P) == len(cand):
            BN.append(Q0[i])
        if len(BN) == 3:
            break
    assert len(BN) == 3
    full = BW + BN
    full_mod = [[(v.numerator * pow(v.denominator, -1, P)) % P for v in r] for r in full]
    assert la.rank(full_mod, P) == 5, 'chart rows not a basis mod 17'
    assert all(sum(a * c for a, c in zip(r1, r2)) == 0 for r1 in BW for r2 in BN)
    assert all(sum(r) == 0 for r in full)
    gW = la.matmul(BW, [list(c) for c in zip(*BW)])
    gN = la.matmul(BN, [list(c) for c in zip(*BN)])
    dW, dN = la.det(gW), la.det(gN)
    assert dW.numerator % P != 0 and dW.denominator % P != 0
    assert dN.numerator % P != 0 and dN.denominator % P != 0
    # G action on t (2x3): rho_g(t) = alpha^-1 t beta with BW R^T = alpha BW, BN R^T = beta BN
    acts = []
    for pi in G:
        R = perm_matrix(pi)
        Rt = [list(c) for c in zip(*R)]
        BWR = la.matmul(BW, Rt)
        BNR = la.matmul(BN, Rt)
        alpha = la.matmul(la.matmul(BWR, [list(c) for c in zip(*BW)]), la.inverse(gW))
        beta = la.matmul(la.matmul(BNR, [list(c) for c in zip(*BN)]), la.inverse(gN))
        assert la.matmul(alpha, BW) == BWR and la.matmul(beta, BN) == BNR
        ai = la.inverse(alpha)
        # 6x6 matrix on vec(t) (row-major t00 t01 t02 t10 t11 t12)
        rho = [[Fraction(0)] * 6 for _ in range(6)]
        for col in range(6):
            t = [[Fraction(0)] * 3 for _ in range(2)]
            t[col // 3][col % 3] = Fraction(1)
            img = la.matmul(la.matmul(ai, t), beta)
            for r in range(6):
                rho[r][col] = img[r // 3][r % 3]
        acts.append(dict(pi=pi, alpha=alpha, beta=beta, rho=rho))
    return dict(rec=rec, x=x, G=G, BW=BW, BN=BN, P0=P0, reduces=reduces, G_fixed=fixed, kills_ones=ones,
                gW=gW, gN=gN, acts=acts)


def element_order(pi):
    k, cur = 1, list(pi)
    ident = list(range(6))
    while cur != ident:
        cur = [pi[c] for c in cur]
        k += 1
    return k


def isotypic(cdata):
    """Decompose T = Hom(W0, N0) (6-dim) under G. Returns blocks: list of (name, vectors)."""
    G = [a['pi'] for a in cdata['acts']]
    rhos = [a['rho'] for a in cdata['acts']]
    n = len(G)
    ident = tuple(range(6))
    blocks = []
    if n == 4:
        # Klein four group: characters by values on two generators
        non_id = [g for g in G if g != ident]
        g1, g2 = non_id[0], non_id[1]
        idx = {g: i for i, g in enumerate(G)}
        def comp(a, b):
            return tuple(a[b[i]] for i in range(6))
        chars = []
        for e1 in (1, -1):
            for e2 in (1, -1):
                val = {ident: 1, g1: e1, g2: e2, comp(g1, g2): e1 * e2}
                chars.append(val)
        for val in chars:
            Pi = [[sum(Fraction(val[g]) * rhos[idx[g]][r][c] for g in G) / 4 for c in range(6)] for r in range(6)]
            vecs = pick_columns(Pi)
            name = 'triv' if all(v == 1 for v in val.values()) else 'chi' + ''.join('+' if val[g] == 1 else '-' for g in non_id)
            blocks.append(dict(name=name, char={str(g): val[g] for g in G}, vecs=vecs))
    elif n == 6:
        sgn = {g: (-1 if element_order(g) == 2 else 1) for g in G}
        Pt = [[sum(rhos[i][r][c] for i in range(n)) / 6 for c in range(6)] for r in range(6)]
        Ps = [[sum(Fraction(sgn[G[i]]) * rhos[i][r][c] for i in range(n)) / 6 for c in range(6)] for r in range(6)]
        Pstd = [[(Fraction(1) if r == c else Fraction(0)) - Pt[r][c] - Ps[r][c] for c in range(6)] for r in range(6)]
        blocks.append(dict(name='triv', vecs=pick_columns(Pt)))
        blocks.append(dict(name='sgn', vecs=pick_columns(Ps)))
        blocks.append(dict(name='std', vecs=pick_columns(Pstd)))
    else:
        raise ValueError('unexpected group order %d' % n)
    return blocks


def pick_columns(Pi):
    """columns of the projector Pi independent mod 17, as rational 6-vectors (exact span = image)."""
    cols = [[Pi[r][c] for r in range(6)] for c in range(6)]
    rk = la.rank(Pi)
    chosen = []
    for col in cols:
        cand = chosen + [col]
        modp = [[(v.numerator * pow(v.denominator, -1, P)) % P for v in w] for w in cand]
        if la.rank(modp, P) == len(cand):
            chosen.append(col)
        if len(chosen) == rk:
            break
    assert len(chosen) == rk, 'isotypic image not saturated mod 17'
    return chosen
