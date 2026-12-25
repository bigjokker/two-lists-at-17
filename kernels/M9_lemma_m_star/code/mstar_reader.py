"""R233 lead: second reading of Lemma M* -- own exact implementation (standard library only).

Usage (under run83):  mstar_reader.py OUT.json
Frozen definitions: claude/r233/lead/mstar/FREEZE_MSTAR.md.  Exact over Q (fractions); mod-17 ranks by reduction.
Checks, at the square B37041 (omega = (16,1,0,16,1,0)) and the cross B70015 (omega = (0,1,0,0,0,0)):
  group, H, s, T^H, T'_H, T^{s,-}, tau_s, invariant dimensions, invariant part of tau_s;
  at s-fixed and H-fixed points (moving slice centres 17^e(1+17mu) omega^ and points outside the disc):
  s = -1 on W*, graph-chart property, per-label rank-one / pairing, class functions vs adverse invariants,
  slice-restricted pairing, Q-rank and 17-rank of second-level quadratic jets of an own function pool.
"""
import sys, json, itertools, time, hashlib, os
from fractions import Fraction as Fr

PR = 17
NV = 6
ZERO = (0,) * NV

# ---------------- linear algebra over Q ----------------
def rref(M):
    M = [[Fr(x) for x in r] for r in M]
    rows = len(M)
    cols = len(M[0]) if rows else 0
    piv = []
    r = 0
    for c in range(cols):
        p = None
        for i in range(r, rows):
            if M[i][c] != 0:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = 1 / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c)
        r += 1
        if r == rows:
            break
    return M[:r], piv

def rank(M):
    return len(rref(M)[0]) if M else 0

def nullspace(M, n):
    if not M:
        return [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    R, piv = rref(M)
    free = [c for c in range(n) if c not in piv]
    out = []
    for f in free:
        x = [Fr(0)] * n
        x[f] = Fr(1)
        for i, c in enumerate(piv):
            x[c] = -R[i][f]
        out.append(x)
    return out

def matmul(A, B):
    return [[sum(a * b for a, b in zip(r, col)) for col in zip(*B)] for r in A]

def tr(A):
    return [list(c) for c in zip(*A)]

def inverse(M):
    n = len(M)
    A = [[Fr(x) for x in r] + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(M)]
    R, piv = rref(A)
    assert piv[:n] == list(range(n)), 'singular'
    return [r[n:] for r in R]

def solve_left(X, B):
    """A with A B = X, B of full row rank."""
    A = matmul(matmul(X, tr(B)), inverse(matmul(B, tr(B))))
    assert matmul(A, B) == [[Fr(x) for x in r] for r in X], 'not in row space'
    return A

def modp(x):
    x = Fr(x)
    assert x.denominator % PR != 0, ('non-integral at 17', x)
    return x.numerator * pow(x.denominator, -1, PR) % PR

def rank_mod(M):
    M = [[modp(x) for x in r] for r in M]
    if not M:
        return 0
    rows, cols = len(M), len(M[0])
    r = 0
    for c in range(cols):
        p = None
        for i in range(r, rows):
            if M[i][c]:
                p = i
                break
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        inv = pow(M[r][c], -1, PR)
        M[r] = [x * inv % PR for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c]:
                f = M[i][c]
                M[i] = [(x - f * y) % PR for x, y in zip(M[i], M[r])]
        r += 1
        if r == rows:
            break
    return r

def v17(x):
    x = Fr(x)
    if x == 0:
        return 10 ** 9
    n, d, k = x.numerator, x.denominator, 0
    while n % PR == 0:
        n //= PR
        k += 1
    while d % PR == 0:
        d //= PR
        k -= 1
    return k

# ---------------- truncated series in 6 variables, degree <= 2 ----------------
DMAX = 2
def s_add(a, b, f=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + f * v
    return {k: v for k, v in r.items() if v != 0}

def s_mul(a, b):
    r = {}
    for k1, v1 in a.items():
        d1 = sum(k1)
        for k2, v2 in b.items():
            if d1 + sum(k2) > DMAX:
                continue
            k = tuple(x + y for x, y in zip(k1, k2))
            r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}

def s_const(c):
    c = Fr(c)
    return {ZERO: c} if c != 0 else {}

def s_scale(a, f):
    f = Fr(f)
    return {k: v * f for k, v in a.items()} if f != 0 else {}

def s_inv(a):
    d0 = a.get(ZERO, 0)
    assert d0 != 0
    u = s_scale({k: v for k, v in a.items() if k != ZERO}, 1 / d0)
    res = s_const(1)
    term = s_const(1)
    for _ in range(DMAX):
        term = s_scale(s_mul(term, u), -1)
        res = s_add(res, term)
    return s_scale(res, 1 / d0)

def s_pow(a, k):
    r = s_const(1)
    for _ in range(k):
        r = s_mul(r, a)
    return r

def unit(i):
    e = [0] * NV
    e[i] = 1
    return tuple(e)

def jets(ser):
    c = ser.get(ZERO, Fr(0))
    lin = [ser.get(unit(i), Fr(0)) for i in range(NV)]
    S = [[Fr(0)] * NV for _ in range(NV)]
    for i in range(NV):
        for j in range(NV):
            if i == j:
                e = [0] * NV
                e[i] = 2
                S[i][i] = ser.get(tuple(e), Fr(0))
            else:
                e = [0] * NV
                e[i] = 1
                e[j] = 1
                S[i][j] = ser.get(tuple(e), Fr(0)) / 2
    return c, lin, S

def bil(S, X, Y):
    return sum(X[i] * S[i][j] * Y[j] for i in range(NV) for j in range(NV))

def dot(a, b):
    return sum(x * y for x, y in zip(a, b))

# ---------------- the two centres ----------------
def centre(name):
    if name == 'square':
        BW = [[0, 0, 1, 0, 0, -1], [0, 0, 0, 1, -1, 0]]
        N = [[2, 0, 0, -1, -1, 0], [0, 2, 0, -1, -1, 0], [0, 0, 2, -2, -2, 2]]
        BN = [[Fr(x, 2) for x in r] for r in N]
        omega = [16, 1, 0, 16, 1, 0]
        s_expected = (1, 0, 5, 4, 3, 2)
    else:
        BW = [[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, -1, 1]]
        BN = [[2, 2, -1, -1, -1, -1], [0, 0, 1, 1, -1, -1], [0, 0, 1, -1, 1, -1]]
        omega = [0, 1, 0, 0, 0, 0]
        s_expected = (1, 0, 4, 5, 2, 3)
    BW = [[Fr(x) for x in r] for r in BW]
    BN = [[Fr(x) for x in r] for r in BN]
    return BW, BN, omega, s_expected

LABELS = [tuple(int(k == i) for k in range(6)) for i in range(6)] + \
         [tuple(int(k in (i, j)) for k in range(6)) for i, j in itertools.combinations(range(6), 2)]
LIST = [0] * 6 + [1] * 15
LIDX = {x: n for n, x in enumerate(LABELS)}

def perm_vec(w, g):
    out = [None] * 6
    for i in range(6):
        out[g[i]] = w[i]
    return out

def perm_label(n, g):
    return LIDX[tuple(perm_vec(list(LABELS[n]), g))]

def T2(t):
    return [[Fr(t[0]), Fr(t[1]), Fr(t[2])], [Fr(t[3]), Fr(t[4]), Fr(t[5])]]

def flat(T):
    return [T[0][0], T[0][1], T[0][2], T[1][0], T[1][1], T[1][2]]

def rows_at(BW, BN, t):
    T = T2(t)
    return [[BW[a][j] + sum(T[a][k] * BN[k][j] for k in range(3)) for j in range(6)] for a in range(2)]

def values(BW, BN, t):
    R = rows_at(BW, BN, t)
    Gi = inverse(matmul(R, tr(R)))
    out = []
    for x in LABELS:
        c = [dot(R[a], x) for a in range(2)]
        out.append(sum(c[a] * Gi[a][b] * c[b] for a in range(2) for b in range(2)))
    return out

def label_series(BW, BN, tstar):
    T = T2(tstar)
    R = [[None] * 6 for _ in range(2)]
    for a in range(2):
        for j in range(6):
            ser = s_const(BW[a][j] + sum(T[a][k] * BN[k][j] for k in range(3)))
            for k in range(3):
                if BN[k][j] != 0:
                    ser = s_add(ser, {unit(3 * a + k): BN[k][j]})
            R[a][j] = ser
    G = [[{} for _ in range(2)] for _ in range(2)]
    for a in range(2):
        for b in range(2):
            acc = {}
            for j in range(6):
                acc = s_add(acc, s_mul(R[a][j], R[b][j]))
            G[a][b] = acc
    det = s_add(s_mul(G[0][0], G[1][1]), s_mul(G[0][1], G[1][0]), -1)
    idet = s_inv(det)
    out = []
    for x in LABELS:
        c = []
        for a in range(2):
            acc = {}
            for j in range(6):
                if x[j]:
                    acc = s_add(acc, R[a][j])
            c.append(acc)
        num = s_add(s_add(s_mul(s_mul(c[0], c[0]), G[1][1]),
                          s_scale(s_mul(s_mul(c[0], c[1]), G[0][1]), -2)),
                    s_mul(s_mul(c[1], c[1]), G[0][0]))
        out.append(s_mul(num, idet))
    return out

def group(BW, BN):
    G = []
    for g in itertools.permutations(range(6)):
        BWg = [perm_vec(r, g) for r in BW]
        if rank(BW + BWg) != 2:
            continue
        a = solve_left(BWg, BW)
        b = solve_left([perm_vec(r, g) for r in BN], BN)
        G.append((g, a, b))
    return G

def rho_apply(a, b, t):
    return flat(matmul(matmul(inverse(a), T2(t)), b))

def rho_matrix(a, b):
    cols = [rho_apply(a, b, [Fr(int(i == j)) for i in range(NV)]) for j in range(NV)]
    return [[cols[j][i] for j in range(NV)] for i in range(NV)]

def mat_vec(M, v):
    return [dot(r, v) for r in M]

def charpoly(M):
    """coefficients c[0..n] of det(zI - M) = sum c_i z^i (Faddeev-LeVerrier)."""
    n = len(M)
    c = [Fr(0)] * (n + 1)
    c[n] = Fr(1)
    Mk = [[Fr(0)] * n for _ in range(n)]
    I = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        Mk = [[sum(M[i][l] * Mk[l][j] for l in range(n)) + c[n - k + 1] * I[i][j] for j in range(n)] for i in range(n)]
        MMk = matmul(M, Mk)
        c[n - k] = -sum(MMk[i][i] for i in range(n)) / k
    return c

def molien_dims(mats, kmax):
    tot = [Fr(0)] * (kmax + 1)
    for M in mats:
        n = len(M)
        c = charpoly(M)
        d = [c[n - i] for i in range(n + 1)]   # det(I - zM) = sum d_i z^i
        inv = [Fr(0)] * (kmax + 1)
        inv[0] = 1 / d[0]
        for k in range(1, kmax + 1):
            inv[k] = -sum(d[i] * inv[k - i] for i in range(1, min(k, n) + 1)) / d[0]
        for k in range(kmax + 1):
            tot[k] += inv[k]
    return [x / len(mats) for x in tot]

# ---------------- functions of the labels ----------------
def power_sum(sers, S, k, c):
    acc = {}
    for n in S:
        acc = s_add(acc, s_pow(s_add(sers[n], s_const(c), -1), k))
    return acc

def orbits(perms, idx):
    seen, out = set(), []
    for n in idx:
        if n in seen:
            continue
        orb = sorted({perm_label(n, g) for g in perms})
        seen.update(orb)
        out.append(orb)
    return out

def run_centre(name, log):
    t0 = time.time()
    BW, BN, omega, s_exp = centre(name)
    res = {'centre': name}
    # chart sanity: sum-zero, BW perp BN, rank 5 mod 17
    for r in BW + BN:
        assert sum(r) == 0
    assert all(dot(w, n) == 0 for w in BW for n in BN)
    assert rank_mod(BW + BN) == 5
    G = group(BW, BN)
    res['G_order'] = len(G)
    # convention check v_{g.x}(rho(g) t) = v_x(t) at a random rational point
    tr_ = [Fr(3, 7), Fr(-2, 5), Fr(1, 3), Fr(5, 11), Fr(-1, 2), Fr(2, 9)]
    v0 = values(BW, BN, tr_)
    conv_ok = True
    for g, a, b in G:
        v1 = values(BW, BN, rho_apply(a, b, tr_))
        conv_ok &= all(v1[perm_label(n, g)] == v0[n] for n in range(21))
    res['convention_v_gx_rho_g_t_eq_v_x_t'] = conv_ok
    assert conv_ok
    # H, s
    om = [Fr(x) for x in omega]
    H = [(g, a, b) for g, a, b in G if [modp(x) for x in rho_apply(a, b, om)] == [x % PR for x in omega]]
    res['H'] = sorted(list(g) for g, _, _ in H)
    mI = [[Fr(-1), Fr(0)], [Fr(0), Fr(-1)]]
    sl = [(g, a, b) for g, a, b in H if a == mI]
    res['a_minus_I_in_H'] = [list(g) for g, _, _ in sl]
    assert len(sl) == 1 and sl[0][0] == s_exp
    s, a_s, b_s = sl[0]
    res['other_involutions_minus1_dims'] = []
    for g, a, b in H:
        if g == tuple(range(6)) or g == s:
            continue
        Rm = rho_matrix(a, b)
        dimm = len(nullspace([[Rm[i][j] + int(i == j) for j in range(NV)] for i in range(NV)], NV))
        res['other_involutions_minus1_dims'].append({'g': list(g), 'a': [[str(x) for x in r] for r in a], 'dim_minus1': dimm})
    # T^H, T'_H
    Hmats = [rho_matrix(a, b) for _, a, b in H]
    stack = []
    for Mh in Hmats:
        stack += [[Mh[i][j] - int(i == j) for j in range(NV)] for i in range(NV)]
    TH = nullspace(stack, NV)
    res['dim_TH'] = len(TH)
    assert len(TH) == 1
    d0 = TH[0]
    # normalise d0 to the exact lift omega^ = omega mod 17 with entries in {-8..8}
    om_hat = [Fr(((x + 8) % PR) - 8) for x in omega]
    lam = None
    for i in range(NV):
        if d0[i] != 0:
            lam = om_hat[i] / d0[i]
            break
    d0 = [x * lam for x in d0]
    res['omega_hat'] = [str(x) for x in d0]
    assert d0 == om_hat, ('omega^ not the H-fixed line', d0, om_hat)
    Reyn = [[sum(Mh[i][j] for Mh in Hmats) / len(Hmats) for j in range(NV)] for i in range(NV)]
    IminusR = [[int(i == j) - Reyn[i][j] for j in range(NV)] for i in range(NV)]
    cols = tr(IminusR)
    Rr, piv = rref(cols)
    W5 = Rr  # row-reduced basis of the column space of (I - Reyn) = T'_H
    res['dim_TprimeH'] = len(W5)
    assert len(W5) == 5
    # T^{s,-}, N^+, E vectors, tau
    Rs = rho_matrix(a_s, b_s)
    Tsm = nullspace([[Rs[i][j] + int(i == j) for j in range(NV)] for i in range(NV)], NV)
    res['dim_Ts_minus'] = len(Tsm)
    Np = nullspace([[b_s[j][i] - int(i == j) for j in range(3)] for i in range(3)], 3)  # r b = r
    assert len(Np) == 2
    n1, n2 = Np
    Ea = list(n1) + [Fr(0)] * 3
    Ed = [Fr(0)] * 3 + list(n2)
    Eg = list(n2) + [Fr(0)] * 3
    Eb = [Fr(0)] * 3 + list(n1)
    assert rank(Tsm + [Ea, Ed, Eg, Eb]) == 4 and rank([Ea, Ed, Eg, Eb]) == 4
    assert rank(W5 + [Ea, Ed, Eg, Eb]) == 5, 'T^{s,-} not inside T\'_H'
    res['Ts_minus_inside_TprimeH'] = True
    res['N_plus'] = [[str(x) for x in n1], [str(x) for x in n2]]

    def pair(S):
        return bil(S, Ea, Ed) - bil(S, Eg, Eb)

    def Mmat(lin):
        return [[dot(lin, Ea), dot(lin, Eg)], [dot(lin, Eb), dot(lin, Ed)]]

    # coordinates on T'_H: y -> w = y W5
    Hy = []
    for Mh in Hmats:
        imgs = [mat_vec(Mh, w) for w in W5]
        Hy.append(tr(solve_left(imgs, W5)))  # column-vector convention: y' = M y
    def ycoords(w):
        return solve_left([w], W5)[0]
    yE = [ycoords(E) for E in (Ea, Ed, Eg, Eb)]
    # invariant dimensions
    dims = molien_dims(Hy, 4)
    res['dim_A'] = [str(x) for x in dims]
    # A_2 basis by Reynolds on symmetric 5x5
    sym = []
    for i in range(5):
        for j in range(i, 5):
            S = [[Fr(0)] * 5 for _ in range(5)]
            S[i][j] += Fr(1, 2) if i != j else Fr(1)
            if i != j:
                S[j][i] += Fr(1, 2)
            sym.append(S)
    def symvec(S):
        return [S[i][j] for i in range(5) for j in range(i, 5)]
    def reyn2(S):
        acc = [[Fr(0)] * 5 for _ in range(5)]
        for My in Hy:
            T = matmul(matmul(tr(My), S), My)
            acc = [[acc[i][j] + T[i][j] for j in range(5)] for i in range(5)]
        return [[x / len(Hy) for x in r] for r in acc]
    imgs = [symvec(reyn2(S)) for S in sym]
    A2, _ = rref(imgs)
    res['dim_A2_reynolds'] = len(A2)
    def unsym(v):
        S = [[Fr(0)] * 5 for _ in range(5)]
        k = 0
        for i in range(5):
            for j in range(i, 5):
                S[i][j] = v[k]
                S[j][i] = v[k]
                k += 1
        return S
    def pair_y(S5):
        b = lambda X, Y: sum(X[i] * S5[i][j] * Y[j] for i in range(5) for j in range(5))
        return b(yE[0], yE[1]) - b(yE[2], yE[3])
    inv_pair = [pair_y(unsym(v)) for v in A2]
    res['invariant_pairing_own_A2_basis'] = [str(x) for x in inv_pair]
    res['invariant_pairing_nonzero_exact'] = any(x != 0 for x in inv_pair)
    res['invariant_pairing_nonzero_mod17'] = any(modp(x) for x in inv_pair)
    # A2 cap tau-perp
    ann = nullspace([inv_pair], len(A2))
    res['dim_A2_cap_tau_perp_Q'] = len(ann)
    res['dim_A2_cap_tau_perp_mod17'] = len(A2) - rank_mod([inv_pair])

    # centre data (t = 0): classes, linear parts, sub-classes at omega, V'' splits
    sers0 = label_series(BW, BN, [0] * NV)
    J0 = [jets(x) for x in sers0]
    classes = {}
    for n in range(21):
        classes.setdefault((LIST[n], J0[n][0]), []).append(n)
    res['classes_centre'] = sorted([[LIST[c[0]], str(k[1]), c] for k, c in classes.items()], key=lambda z: z[2])
    # residues of class values distinct within a list
    for L_ in (0, 1):
        vals = [k[1] for k in classes if k[0] == L_]
        assert len({modp(v) for v in vals}) == len(vals), 'class residues not distinct'
    subs = []
    for (L_, cval), mem in classes.items():
        bucket = {}
        for n in mem:
            bucket.setdefault(modp(dot(J0[n][1], om)), []).append(n)
        for cres, part in bucket.items():
            subs.append({'list': L_, 'cC': cval, 'c': cres, 'labels': sorted(part)})
    # V'' : split sub-classes whose labels have identical exact linear parts
    vpp = []
    for sub in subs:
        lins = {tuple(J0[n][1]) for n in sub['labels']}
        if len(sub['labels']) > 1 and len(lins) == 1:
            m = len(sub['labels'])
            meanS = [[sum(J0[n][2][i][j] for n in sub['labels']) / m for j in range(NV)] for i in range(NV)]
            bucket = {}
            for n in sub['labels']:
                Sd = [[J0[n][2][i][j] - meanS[i][j] for j in range(NV)] for i in range(NV)]
                bucket.setdefault(modp(bil(Sd, om, om)), []).append(n)
            if len(bucket) > 1:
                for r_, part in bucket.items():
                    vpp.append({'parent': sub['labels'], 'labels': sorted(part)})
    res['subclasses'] = sorted([s_['labels'] for s_ in subs])
    res['vpp_splits'] = sorted([v['labels'] for v in vpp])
    Hperms = [g for g, _, _ in H]
    for s_ in subs + vpp:
        for g in Hperms:
            assert sorted(perm_label(n, g) for n in s_['labels']) == s_['labels'], 'sub-class not H-stable'
    res['subclasses_H_stable'] = True
    # V2 relations: exact dependencies among Lambda_s = sum of centre linear parts over sub-classes
    Lam = [[sum(J0[n][1][i] for n in s_['labels']) for i in range(NV)] for s_ in subs]
    rels = nullspace(tr(Lam), len(subs))
    res['V2_relations'] = len(rels)
    res['rank_Lambda_Q'] = rank(Lam)
    res['rank_Lambda_17'] = rank_mod(Lam)

    sorbits = {L_: orbits([tuple(range(6)), s], [n for n in range(21) if LIST[n] == L_]) for L_ in (0, 1)}
    horbits = {L_: orbits(Hperms, [n for n in range(21) if LIST[n] == L_]) for L_ in (0, 1)}
    res['s_orbits'] = sorbits
    res['H_orbits'] = horbits
    s_fixed_labels = [n for n in range(21) if perm_label(n, s) == n]

    # ------------- test points -------------
    pts = []
    for e, mu in [(1, 0), (1, 1), (2, 5), (3, -3), (1, Fr(2, 3)), (2, Fr(-7, 5))]:
        lam_ = Fr(PR) ** e * (1 + PR * Fr(mu))
        pts.append(('H_fixed_disc', e, str(mu), [lam_ * x for x in d0]))
    for lam_ in [Fr(3, 7), Fr(1), Fr(-2)]:
        pts.append(('H_fixed_outside', None, str(lam_), [lam_ * x for x in d0]))
    Tsp = nullspace([[Rs[i][j] - int(i == j) for j in range(NV)] for i in range(NV)], NV)  # s-fixed locus
    assert len(Tsp) == 2
    for al, be in [(17, 34), (34, -85), (Fr(17, 3), 289), (Fr(1, 3), Fr(2, 5)), (2, -1)]:
        p = [Fr(al) * x + Fr(be) * y for x, y in zip(*Tsp)]
        isH = all(mat_vec(Mh, p) == p for Mh in Hmats)
        pts.append(('s_fixed_not_H' if not isH else 's_fixed_but_H', None, '%s,%s' % (al, be), p))

    rng_state = [12345]
    def rnd(n):
        rng_state[0] = (1103515245 * rng_state[0] + 12345) % (1 << 31)
        return rng_state[0] % n

    point_reports = []
    adverse_s_total = adverse_s_nonzero = 0
    adverse_H_total = adverse_H_nonzero = 0
    for kind, e, mu, tstar in pts:
        rep = {'kind': kind, 'e': e, 'param': mu, 'tstar': [str(x) for x in tstar]}
        # s-fixed check
        assert mat_vec(Rs, tstar) == tstar
        Rstar = rows_at(BW, BN, tstar)
        rep['s_minus1_on_Wstar'] = all(perm_vec(r, s) == [-x for x in r] for r in Rstar)
        assert rep['s_minus1_on_Wstar']
        ok = True
        for dt in Tsm:
            DT = T2(dt)
            for a in range(2):
                row = [sum(DT[a][k] * BN[k][j] for k in range(3)) for j in range(6)]
                ok &= all(dot(row, u) == 0 for u in Rstar)
        rep['graph_chart_dtBN_perp_Wstar'] = ok
        assert ok
        sers = label_series(BW, BN, tstar)
        J = [jets(x) for x in sers]
        # per label
        rk1 = all(Mmat(J[n][1])[0][0] * Mmat(J[n][1])[1][1] - Mmat(J[n][1])[0][1] * Mmat(J[n][1])[1][0] == 0 for n in range(21))
        pq = all(pair(J[n][2]) == 0 for n in range(21))
        anti = all(Mmat(J[perm_label(n, s)][1]) == [[-x for x in r] for r in Mmat(J[n][1])] for n in range(21))
        fixed0 = all(Mmat(J[n][1]) == [[0, 0], [0, 0]] for n in s_fixed_labels)
        rep.update(per_label_rank_le1=rk1, per_label_Q_pairing0=pq, M_sx_eq_minus_M_x=anti, s_fixed_labels_M0=fixed0)
        assert rk1 and pq and anti and fixed0
        # class functions over s-stable sets (raw chart pairing)
        sstable = []
        for L_ in (0, 1):
            orbs = sorbits[L_]
            sstable += orbs
            sstable.append(sorted(sum(orbs, [])))
            for _ in range(4):
                i, j = rnd(len(orbs)), rnd(len(orbs))
                if i != j:
                    sstable.append(sorted(orbs[i] + orbs[j]))
        vals = [Jn[0] for Jn in J]
        cents = [Fr(0), Fr(1, 3)]
        fs = []
        for S in sstable:
            for k in (1, 2, 3):
                for c in cents + [vals[S[0]]]:
                    fs.append(power_sum(sers, S, k, c))
        prods = []
        for _ in range(40):
            prods.append(s_mul(fs[rnd(len(fs))], fs[rnd(len(fs))]))
        cls_raw = [pair(jets(f)[2]) for f in fs + prods]
        rep['class_functions_tested'] = len(cls_raw)
        rep['class_raw_pairing_nonzero'] = sum(1 for x in cls_raw if x != 0)
        assert rep['class_raw_pairing_nonzero'] == 0
        lin_ok = all(dot(jets(f)[1], E) == 0 for f in fs + prods for E in (Ea, Ed, Eg, Eb))
        rep['class_linear_parts_vanish_on_Ts_minus'] = lin_ok
        assert lin_ok
        # adverse s-invariant functions: (v_l - c)(v_m - c') + (v_sl - c)(v_sm - c'), l, m in different s-orbits
        alls = sorbits[0] + sorbits[1]
        nz = tot = 0
        for i in range(len(alls)):
            for j in range(i + 1, len(alls)):
                l, m = alls[i][0], alls[j][0]
                c1, c2 = Fr(1, 5), Fr(-2, 7)
                f = s_add(s_mul(s_add(sers[l], s_const(c1), -1), s_add(sers[m], s_const(c2), -1)),
                          s_mul(s_add(sers[perm_label(l, s)], s_const(c1), -1),
                                s_add(sers[perm_label(m, s)], s_const(c2), -1)))
                tot += 1
                nz += pair(jets(f)[2]) != 0
        rep['adverse_s_invariant_tested'] = tot
        rep['adverse_s_invariant_pairing_nonzero'] = nz
        adverse_s_total += tot
        adverse_s_nonzero += nz
        point_reports.append(rep)
        if not kind.startswith('H_fixed'):
            continue
        # ---- H-fixed: slice restriction, A2 membership, second-level pool ----
        def slice_res(lin, S, linU, SU):
            gam = dot(lin, d0) / dot(linU, d0)
            return [[S[i][j] - gam * SU[i][j] for j in range(NV)] for i in range(NV)], gam
        def to_y(S6):
            return [[bil(S6, W5[i], W5[j]) for j in range(5)] for i in range(5)]
        def in_A2(S5):
            return rank(A2 + [symvec(S5)]) == len(A2)
        Hstable = []
        for L_ in (0, 1):
            orbs = horbits[L_]
            Hstable += orbs
            for _ in range(3):
                i, j = rnd(len(orbs)), rnd(len(orbs))
                if i != j:
                    Hstable.append(sorted(orbs[i] + orbs[j]))
        Hstable += [s_['labels'] for s_ in subs] + [v['labels'] for v in vpp]
        # second-level rescaling at depth e (H-fixed disc points): t* = 17^e (omega^ + xi_0)
        ee = e if e is not None else 0
        scale = Fr(PR) ** ee
        pool = []   # (name, lin_xi, S_xi) exact, in xi-coordinates (dt = 17^e dxi)
        for sub in subs + vpp:
            S = sub['labels']
            cC = J0[S[0]][0]
            ct = modp(dot(J0[S[0]][1], om))
            for k in (1, 2, 3):
                f = power_sum(sers, S, k, cC + scale * ct)
                _, lin, Q = jets(f)
                fac_l = scale ** (1 - k) if ee else Fr(1)
                fac_q = scale ** (2 - k) if ee else Fr(1)
                pool.append(('p%d' % k, [x * fac_l for x in lin], [[x * fac_q for x in r] for r in Q]))
        for (L_, cval), mem in classes.items():
            for k in (1, 2):
                f = power_sum(sers, mem, k, cval)
                _, lin, Q = jets(f)
                fac_l = scale ** (-1) if ee else Fr(1)
                pool.append(('g%d' % k, [x * fac_l for x in lin], Q))
        for rel in rels:
            f = {}
            for cs, sub in zip(rel, subs):
                if cs != 0:
                    f = s_add(f, s_scale(power_sum(sers, sub['labels'], 1, J0[sub['labels'][0]][0]), cs))
            _, lin, Q = jets(f)
            fac_l = scale ** (-1) if ee else Fr(1)
            pool.append(('V2', [x * fac_l for x in lin], Q))
        # slice function: first pool element with unit linear coefficient along d0
        U = None
        for nm, lin, Q in pool:
            if nm in ('g1', 'g2', 'V2') and dot(lin, d0) != 0 and (not ee or v17(dot(lin, d0)) == 0):
                U = (nm, lin, Q)
                break
        assert U is not None
        rep['slice_function'] = U[0]
        Sres_list = []
        bad_pair = bad_A2 = bad_lin = 0
        for nm, lin, Q in pool:
            bad_lin += any(dot(lin, w) != 0 for w in W5)
            Sr, _ = slice_res(lin, Q, U[1], U[2])
            Sy = to_y(Sr)
            bad_pair += pair(Sr) != 0
            bad_A2 += not in_A2(Sy)
            Sres_list.append((nm, Sy))
        rep['pool_size'] = len(pool)
        rep['pool_linear_nonzero_on_TprimeH'] = bad_lin
        rep['pool_slice_pairing_nonzero'] = bad_pair
        rep['pool_not_in_A2'] = bad_A2
        assert bad_lin == 0 and bad_pair == 0 and bad_A2 == 0
        vecs = [symvec(Sy) for _, Sy in Sres_list]
        rep['J_rank_Q'] = rank(vecs)
        if ee:
            rep['J_rank_17'] = rank_mod(vecs)
            rep['J_rank_17_without_p1_p3'] = rank_mod([symvec(Sy) for nm, Sy in Sres_list if nm not in ('p1', 'p3')])
            rep['J_rank_Q_by_kind'] = {k_: rank([symvec(Sy) for nm, Sy in Sres_list if nm == k_]) for k_ in sorted({nm for nm, _ in Sres_list})}
            rep['J_rank_17_by_kind'] = {k_: rank_mod([symvec(Sy) for nm, Sy in Sres_list if nm == k_]) for k_ in sorted({nm for nm, _ in Sres_list})}
            p3 = [symvec(Sy) for nm, Sy in Sres_list if nm == 'p3']
            rep['p3_quadratic_parts_zero_mod17'] = all(modp(x) == 0 for v in p3 for x in v)
            rep['p3_quadratic_parts_nonzero_exact'] = sum(1 for v in p3 if any(x != 0 for x in v))
        # adverse H-invariant symmetrisations across H-orbits, slice restricted
        allh = horbits[0] + horbits[1]
        nzH = totH = 0
        adv_vec = None
        for i in range(len(allh)):
            for j in range(i + 1, len(allh)):
                l, m = allh[i][0], allh[j][0]
                f = {}
                for g in Hperms:
                    f = s_add(f, s_mul(s_add(sers[perm_label(l, g)], s_const(vals[l]), -1),
                                       s_add(sers[perm_label(m, g)], s_const(vals[m]), -1)))
                _, lin, Q = jets(f)
                Sr, _ = slice_res(lin, Q, U[1], U[2])
                totH += 1
                if pair(Sr) != 0:
                    nzH += 1
                    if adv_vec is None:
                        adv_vec = (l, m, symvec(to_y(Sr)))
        rep['adverse_H_invariant_tested'] = totH
        rep['adverse_H_invariant_slice_pairing_nonzero'] = nzH
        adverse_H_total += totH
        adverse_H_nonzero += nzH
        if adv_vec is not None:
            rep['adverse_example_labels'] = [list(LABELS[adv_vec[0]]), list(LABELS[adv_vec[1]])]
            rep['J_rank_Q_plus_adverse'] = rank(vecs + [adv_vec[2]])
            if ee:
                v17adv = [x * PR for x in adv_vec[2]]
                rep['J_rank_17_plus_17xadverse'] = rank_mod(vecs + [v17adv])
                rep['J_rank_Q_plus_17xadverse'] = rank(vecs + [v17adv])
        log.write('%s %s e=%s param=%s done %.1fs\n' % (name, kind, e, mu, time.time() - t0))
        log.flush()
    res['points'] = point_reports
    res['adverse_s_invariant'] = [adverse_s_nonzero, adverse_s_total]
    res['adverse_H_invariant'] = [adverse_H_nonzero, adverse_H_total]
    res['seconds'] = round(time.time() - t0, 2)
    return res

def main():
    out = sys.argv[1]
    try:
        import ctypes
        cw = ctypes.windll.kernel32.GetConsoleWindow()
    except Exception:
        cw = None
    rep = {'tool': 'claude/r233/lead/mstar/mstar_reader.py',
           'tool_sha256': hashlib.sha256(open(__file__, 'rb').read()).hexdigest(),
           'GetConsoleWindow': cw, 'started_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}
    logp = os.path.splitext(out)[0] + '_progress.txt'
    with open(logp, 'w', encoding='utf-8', newline='\n') as log:
        rep['square'] = run_centre('square', log)
        rep['cross'] = run_centre('cross', log)
    rep['finished_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())
    with open(out, 'w', encoding='utf-8', newline='\n') as fp:
        json.dump(rep, fp, indent=1, sort_keys=True)
        fp.write('\n')
    for c in ('square', 'cross'):
        r = rep[c]
        print(c, 'G', r['G_order'], 'H', r['H'], 's', r['a_minus_I_in_H'], 'dimTH', r['dim_TH'], "dimT'H", r['dim_TprimeH'],
              'dimA', r['dim_A'], 'A2', r['dim_A2_reynolds'], 'invpair', r['invariant_pairing_own_A2_basis'],
              'A2capTau', r['dim_A2_cap_tau_perp_Q'], r['dim_A2_cap_tau_perp_mod17'],
              'adv_s', r['adverse_s_invariant'], 'adv_H', r['adverse_H_invariant'], 'sec', r['seconds'])
        for p in r['points']:
            print(' ', p['kind'], p['e'], p['param'], 'cls', p['class_functions_tested'], p['class_raw_pairing_nonzero'],
                  'advS', p['adverse_s_invariant_pairing_nonzero'], '/', p['adverse_s_invariant_tested'],
                  'J', p.get('J_rank_Q'), p.get('J_rank_17'), p.get('J_rank_17_without_p1_p3'),
                  'p3', p.get('p3_quadratic_parts_zero_mod17'), p.get('p3_quadratic_parts_nonzero_exact'),
                  'advH', p.get('adverse_H_invariant_slice_pairing_nonzero'), '/', p.get('adverse_H_invariant_tested'),
                  '+adv', p.get('J_rank_Q_plus_adverse'), p.get('J_rank_Q_plus_17xadverse'), p.get('J_rank_17_plus_17xadverse'))
    print('OUT', out)

if __name__ == '__main__':
    main()
