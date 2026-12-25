"""Stand-alone reader for the six rectangle rows (Opus R230), Astra's proof bot_work/after229/rectangle/README.md.

Run from the work7 root (or anywhere):  python -I -B reader.py PATH/TO/REPS.bin OUT.json
Needs Python 3.11, sympy (exact arithmetic in Q(T)) and numpy (the F_17^5 enumeration).  Writes only OUT.json.
Every check below is a finite input of the hand proof; the lifting arguments are mathematical (DERIVATION.md).

Per row the verdict is PASS only if all of the following hold.
 B  binding: REPS.bin sha256, the 22-byte record, t = 1, symmetric idempotent of rank 2 with P1 = 0 and trace 2;
    exactly 8 chart solutions (perm, T); the first with 1 <= T <= 8 is the README chart; stabiliser of order 4,
    acting in chart order by the four sign characters (actual vertex permutations).
 X  exact algebra over Q(T) (every lift): r = O(2) and invariant; every bin moment (p <= min(3, size), every
    centre in a merged bin) has no linear term, quadratic part in span{x^2,y^2,z^2,u^2,v^2,xv+yu} with the xv and
    yu coefficients EQUAL, cubic part in span{zxy,zxu,zvy,zvu}; the lambda*S route equals direct substitution.
 R  ranks mod 17 (any lift): quadratic block 6, all ten columns 10.
 O  orbits: README linear-part table; selected sums have linear part sJz and pq coefficient 2 lambda on the plane
    (p,-p,0,q,q) including r_2; quartic identity; lambda^2 distinct; all pairs (lambda, sJ) independent; merges as
    README; two clean orbits with nonzero lambda.
 F  F_17^5 (exhaustive): key classes with more than one orbit = exactly the 64 pairs omega(a,b)/omega(a,-b); decisive
    unit nonzero for every pair of qualifying orbits; free directions: Jacobian rank 5, or (16 axis classes) 5 with G
    and a separating selection; one block: (h,N) Jacobian full for (x,v), (y,u); z block rank 10 of 11 with kernel
    E_xv - E_yu.
"""
import sys, os, json, hashlib, itertools, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import series as S
from sympy import Poly, symbols, lcm, Integer
from fractions import Fraction

P = 17
REPS_SHA = 'd67ca9843892cab2c43ec70ed5bc40f13c42dfa6f2d5959addea8cea3166af01'
ROWS = {58924: 1, 58141: 3, 65438: 4, 52042: 5, 70246: 6, 34385: 8}
README_CHART = {58924: [4, 5, 0, 3, 2, 1], 58141: [0, 1, 3, 2, 4, 5], 65438: [0, 1, 2, 3, 4, 5],
                52042: [0, 1, 3, 2, 5, 4], 70246: [0, 3, 2, 1, 4, 5], 34385: [0, 2, 3, 1, 5, 4]}
PAIRS = [(i, j) for i in range(6) for j in range(i + 1, 6)]
QMON = [(2, 0, 0, 0, 0, 0), (0, 2, 0, 0, 0, 0), (0, 0, 2, 0, 0, 0), (0, 0, 0, 2, 0, 0), (0, 0, 0, 0, 2, 0)]
XV, YU = (1, 0, 0, 0, 1, 0), (0, 1, 0, 1, 0, 0)
CMON = [(1, 1, 1, 0, 0, 0), (1, 0, 1, 1, 0, 0), (0, 1, 1, 0, 1, 0), (0, 0, 1, 1, 1, 0)]
Tsym = symbols('T')


# ---------- arithmetic mod 17 ----------
def rank_mod(rows):
    A = [[int(v) % P for v in r] for r in rows]
    r = 0
    for c in range(len(A[0]) if A else 0):
        piv = next((i for i in range(r, len(A)) if A[i][c]), None)
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        iv = pow(A[r][c], P - 2, P)
        A[r] = [v * iv % P for v in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c]:
                f = A[i][c]
                A[i] = [(A[i][k] - f * A[r][k]) % P for k in range(len(A[0]))]
        r += 1
    return r


def red17(c, T0):
    ex = c.as_expr()
    num, den = ex.as_numer_denom()
    pn, pd = Poly(num, Tsym, domain='QQ'), Poly(den, Tsym, domain='QQ')
    cn = lcm([Integer(Fraction(str(q)).denominator) for q in pn.coeffs()] + [1])
    cd = lcm([Integer(Fraction(str(q)).denominator) for q in pd.coeffs()] + [1])
    vn, vd = int((pn * cn).eval(T0)) % P, int((pd * cd).eval(T0)) % P
    f = Fraction(int(cd), int(cn))
    assert vd and f.denominator % P and (f.numerator % P or f.numerator == 0)
    return vn * (f.numerator % P) * pow(vd * f.denominator % P, P - 2, P) % P


# ---------- B: binding ----------
def bind(path):
    data = open(path, 'rb').read()
    assert hashlib.sha256(data).hexdigest() == REPS_SHA, 'REPS.bin hash'
    A, D, E = S.A, S.D, S.E
    out = {}
    for b, T0 in ROWS.items():
        rec = data[22 * b: 22 * b + 22]
        M = [[0] * 6 for _ in range(6)]
        for i in range(6):
            M[i][i] = rec[1 + i]
        for k, (i, j) in enumerate(PAIRS):
            M[i][j] = M[j][i] = rec[7 + k]
        M2 = [[sum(M[i][k] * M[k][j] for k in range(6)) % P for j in range(6)] for i in range(6)]
        ok = rec[0] == 1 and M2 == M and all(sum(r) % P == 0 for r in M) and \
            sum(M[i][i] for i in range(6)) % P == 2 and rank_mod(M) == 2
        sols = []
        for T in range(P):
            g = (4 + 2 * T * T) % P
            if not g:
                continue
            W = [(D[i] + T * E[i]) % P for i in range(6)]
            Pr = [[(A[i] * A[j] * pow(4, -1, P) + W[i] * W[j] * pow(g, -1, P)) % P for j in range(6)] for i in range(6)]
            for p in itertools.permutations(range(6)):
                if all(Pr[p[i]][p[j]] == M[i][j] for i in range(6) for j in range(6)):
                    sols.append((list(p), T))
        main = [s for s in sols if 1 <= s[1] <= 8]
        p = main[0][0] if main else None
        stab = [s for s in itertools.permutations(range(6)) if all(M[s[i]][s[j]] == M[i][j] for i in range(6) for j in range(6))]
        acts = set()
        if p:
            pinv = [p.index(k) for k in range(6)]
            for s in stab:
                c = [p[s[pinv[k]]] for k in range(6)]
                sg = []
                for v in (S.A, S.D, S.C, S.L, S.E):
                    w = [0] * 6
                    for i in range(6):
                        w[c[i]] = v[i]
                    sg.append(1 if w == v else (-1 if w == [-x for x in v] else 0))
                acts.add(tuple(sg))
        # expected: (A, D, C, L, E) signs = (e1, e2, e1 e2, 1, e2)
        expect = {(e1, e2, e1 * e2, 1, e2) for e1 in (1, -1) for e2 in (1, -1)}
        out[b] = {'record_hex': rec.hex(), 'matrix_ok': ok, 'n_chart_solutions': len(sols),
                  'chart': p, 'T0': main[0][1] if main else None,
                  'chart_equals_README': p == README_CHART[b] and main[0][1] == T0,
                  'stabiliser_order': len(stab), 'stabiliser_signs_ok': acts == expect,
                  'pass': ok and len(sols) == 8 and p == README_CHART[b] and main[0][1] == T0 and len(stab) == 4 and acts == expect}
    return out


# ---------- X, R, O: exact algebra ----------
def algebra():
    vals, _ = S.label_values(3)
    rser, Sfun = S.solve_r(vals, 3)
    inv_mon = lambda e: (e[0] + e[4] + e[2]) % 2 == 0 and (e[1] + e[3] + e[2]) % 2 == 0
    r_ok = all(sum(e) >= 2 and inv_mon(e) for e in rser)
    sl = {lab: S.s_subst_r(v, rser, 3) for lab, v in vals.items()}
    base = {lab: S.base_value(lab) for lab in vals}
    Tk = S.T
    orb = {'D0': ([(0,), (1,), (2,), (3,)], 1, S.K(1), -Tk),
           'M+': ([tuple(sorted((i, 4 if S.E[4] == S.D[i] else 5))) for i in range(4)], -1, -(1 + Tk), 2 - Tk),
           'M-': ([tuple(sorted((i, 4 if S.E[4] == -S.D[i] else 5))) for i in range(4)], -1, -(1 - Tk), -2 - Tk)}
    o_ok = True
    qsel = {}
    for name, (labs, s_, lam, J) in orb.items():
        for i, lab in enumerate(labs):
            eps, eta = S.A[i], S.D[i]
            pred = S.s_scale(S.s_add(S.s_var(0, eta), S.s_var(4, eta * lam), S.s_var(1, s_ * eps),
                                     S.s_var(3, s_ * eps * lam), S.s_var(2, eps * eta * J)), S.K(1) / 2)
            o_ok &= S.s_deg_part(sl[lab], 1) == pred
        chosen = [labs[i] for i in range(4) if s_ * S.A[i] == S.D[i]]
        F = S.s_add(*[S.s_sub(sl[l], S.s_const(base[l])) for l in chosen])
        o_ok &= S.s_deg_part(F, 1) == {(0, 0, 1, 0, 0, 0): s_ * J}
        pq = sum(((-1) ** e[1] * c for e, c in S.s_deg_part(F, 2).items()
                  if not e[2] and e[0] + e[1] == 1 and e[3] + e[4] == 1), S.ZERO)
        o_ok &= pq == 2 * lam
        tot = {}
        for lab in labs:
            tot = S.s_add(tot, S.s_pow(S.s_scale(S.s_deg_part(sl[lab], 1), 2), 4, 4))
        R_ = S.s_pow(S.s_add(S.s_var(0), S.s_var(4, lam)), 2, 4)
        Sq = S.s_pow(S.s_add(S.s_var(1), S.s_var(3, lam)), 2, 4)
        Z = S.s_scale(S.s_pow(S.s_var(2), 2, 4), J * J)
        RS = S.s_add(R_, Sq)
        o_ok &= S.s_scale(tot, S.K(1) / 4) == S.s_add(S.s_mul(RS, RS, 4), S.s_scale(S.s_mul(R_, Sq, 4), 4),
                                                       S.s_scale(S.s_mul(Z, RS, 4), 6), S.s_mul(Z, Z, 4))
        qsel[name] = S.s_deg_part(F, 2)
    S_r0 = {e: c for e, c in Sfun.items() if e[5] == 0}
    return vals, sl, base, orb, rser, S_r0, r_ok, o_ok, qsel


def row_algebra(T0, vals, sl, base, orb, S_r0):
    bins = []
    for lst in (S.SINGLES, S.EDGES):
        groups = {}
        for lab in lst:
            groups.setdefault(red17(base[lab], T0), []).append(lab)
        bins += [labs for _, labs in sorted(groups.items())]
    exact_ok = True
    rows = []
    for labs in bins:
        cents = []
        for l in labs:
            if all(base[l] != c for c in cents):
                cents.append(base[l])
        for p in range(1, min(3, len(labs)) + 1):
            if set(labs) == {(4,), (5,)} and p == 1:
                continue
            reds = []
            for c in cents:
                M, Mf = {}, {}
                for lab in labs:
                    M = S.s_add(M, S.s_pow(S.s_sub(sl[lab], S.s_const(c)), p, 3))
                    Mf = S.s_add(Mf, S.s_pow(S.s_sub(vals[lab], S.s_const(c)), p, 3))
                k0 = sum(((base[l] - c) ** p for l in labs), S.ZERO)
                M, Mf = S.s_sub(M, S.s_const(k0)), S.s_sub(Mf, S.s_const(k0))
                lamc = Mf.get((0, 0, 0, 0, 0, 1), S.ZERO) / (8 * S.T / S.g)
                Mt = S.s_sub({e: v for e, v in Mf.items() if e[5] == 0}, S.s_scale(S_r0, lamc))
                q2, q3 = S.s_deg_part(M, 2), S.s_deg_part(M, 3)
                exact_ok &= (not S.s_deg_part(M, 1)) and all(e in QMON + [XV, YU] for e in q2) and \
                    q2.get(XV, S.ZERO) == q2.get(YU, S.ZERO) and all(e in CMON for e in q3) and \
                    S.s_trunc(Mt, 3) == S.s_trunc(M, 3)
                reds.append([red17(q2.get(e, S.ZERO), T0) for e in QMON + [XV]] +
                            [red17(q3.get(e, S.ZERO), T0) for e in CMON])
            exact_ok &= all(r == reds[0] for r in reds)
            rows.append(reds[0])
    rq, rf = rank_mod([r[:6] for r in rows]), rank_mod(rows)
    lam = {n: red17(o[2], T0) for n, o in orb.items()}
    sJ = {n: red17(o[1] * o[3], T0) for n, o in orb.items()}
    clean = {}
    merges = {}
    for n, o in orb.items():
        b = [labs for labs in bins if o[0][0] in labs][0]
        clean[n] = len(b) == 4
        merges[n] = [list(l) for l in b if l not in o[0]]
    l2 = [lam[n] ** 2 % P for n in orb]
    names = list(orb)
    indep = all((lam[a] * sJ[b] - lam[b] * sJ[a]) % P for a, b in itertools.combinations(names, 2))
    cn = [n for n in names if clean[n] and lam[n]]
    exp_merge = {4: {'M+': [[0, 2], [1, 3], [4, 5]]}, 6: {'M+': [[0, 2], [1, 3], [4, 5]]}, 5: {'M-': [[0, 3], [1, 2]]}}.get(T0, {})
    merges_ok = {n: sorted(v) for n, v in merges.items() if v} == {n: sorted(v) for n, v in exp_merge.items()}
    return {'n_observables': len(rows), 'exact_ok': exact_ok, 'rank_quadratic': rq, 'rank_full': rf,
            'lambda': lam, 'sJ': sJ, 'lambda2_distinct': len(set(l2)) == 3, 'pairs_independent': indep,
            'merges': {n: v for n, v in merges.items() if v}, 'merges_as_README': merges_ok,
            'clean_nonzero_lambda': cn, 'clean': clean}


# ---------- F: exhaustive F_17^5 ----------
INV = np.array([0] + [pow(i, P - 2, P) for i in range(1, P)], dtype=np.int64)


def enc(a):
    return (a % P) @ np.array([P ** i for i in range(a.shape[1])], dtype=np.int64)


def canon(d):
    return np.min(np.stack([enc((d * np.array([e2, e1, e1 * e2, e1, e2])) % P) for e1 in (1, -1) for e2 in (1, -1)]), axis=0)


def keyparts(d, lams):
    x, y, z, u, v = d.T
    parts = [x * x, y * y, z * z, u * u, v * v, x * v + y * u, z * x * y, z * x * u, z * v * y, z * v * u]
    parts += [((x + l * v) ** 2 % P) * ((y + l * u) ** 2 % P) for l in lams]
    return np.stack([q % P for q in parts], axis=1)


def grads(d, lams):
    x, y, z, u, v = d.T
    o = np.zeros_like(x)
    g = [[2 * x, o, o, o, o], [o, 2 * y, o, o, o], [o, o, 2 * z, o, o], [o, o, o, 2 * u, o], [o, o, o, o, 2 * v],
         [v, u, o, y, x], [z * y, z * x, x * y, o, o], [z * u, o, x * u, z * x, o], [o, z * v, v * y, o, z * y],
         [o, o, v * u, z * v, z * u]]
    for l in lams:
        X, Y = (x + l * v) % P, (y + l * u) % P
        g.append([2 * X * Y * Y, 2 * Y * X * X, o, 2 * l * Y * X * X, 2 * l * X * Y * Y])
    return np.stack([np.stack(r, axis=1) for r in g], axis=1) % P


def batch_rank(Ms):
    M = Ms.copy() % P
    B, R, C = M.shape
    rp = np.zeros(B, dtype=np.int64)
    for c in range(C):
        mask = (M[:, :, c] != 0) & (np.arange(R)[None, :] >= rp[:, None])
        b = np.nonzero(mask.any(axis=1))[0]
        if not len(b):
            continue
        pv, r0 = np.argmax(mask[b], axis=1), rp[b]
        tmp = M[b, r0, :].copy()
        M[b, r0, :] = M[b, pv, :]
        M[b, pv, :] = tmp
        M[b, r0, :] = (M[b, r0, :] * INV[M[b, r0, c]][:, None]) % P
        f = M[b, :, c].copy()
        f[np.arange(len(b)), r0] = 0
        M[b] = (M[b] - f[:, :, None] * M[b, r0, :][:, None, :]) % P
        rp[b] += 1
    return rp


def finite(T0, ra, orb, qsel, dirs, can):
    lam, sJ, cn = ra['lambda'], ra['sJ'], ra['clean_nonzero_lambda']
    ok = True
    pair = ('D0', [n for n in cn if n != 'D0'][0])
    lams = [lam[n] for n in pair]
    kc = enc(keyparts(dirs, lams))
    order = np.lexsort((can, kc))
    k2, c2 = kc[order], can[order]
    cut = np.nonzero(np.diff(k2))[0] + 1
    multi = [sorted(set(c2[s:e].tolist())) for s, e in zip(np.r_[0, cut], np.r_[cut, len(k2)]) if c2[s] != c2[e - 1]]
    om = lambda a, b: int(canon(np.array([[a, -a % P, 0, b, b]]))[0])
    omega_pairs = {tuple(sorted([om(a, b), om(a, (-b) % P)])): (a, b) for a in range(1, P) for b in range(1, P)}
    ok &= len(multi) == 64 and all(tuple(m) in omega_pairs for m in multi)
    dec_ok = True
    for m in multi:
        a, b = omega_pairs[tuple(m)]
        q = [n for n in orb if (a * a - lam[n] ** 2 * b * b) % P]
        dec_ok &= len(q) >= 2 and all(4 * a * b * (lam[n1] * sJ[n2] - lam[n2] * sJ[n1]) % P
                                      for n1, n2 in itertools.combinations(q, 2))
    ok &= dec_ok
    reps = np.array([[(int(c) // P ** i) % P for i in range(5)] for c in np.unique(can)], dtype=np.int64)
    nb = ((reps[:, 0] != 0) | (reps[:, 4] != 0)).astype(int) + ((reps[:, 1] != 0) | (reps[:, 3] != 0)) + (reps[:, 2] != 0)
    free = reps[nb >= 2]
    rk = batch_rank(grads(free, lams))
    defi = free[rk < 5]
    # G = sJ2 F1 - sJ1 F2 quadratic form mod 17
    def qmat(q2):
        M = np.zeros((5, 5), dtype=np.int64)
        for e, c in q2.items():
            idx = [i for i in range(5) for _ in range(e[i])]
            cm = red17(c, T0)
            if idx[0] == idx[1]:
                M[idx[0], idx[0]] += cm
            else:
                h = cm * pow(2, -1, P)
                M[idx[0], idx[1]] += h
                M[idx[1], idx[0]] += h
        return M % P
    G2 = (sJ[pair[1]] * qmat(qsel[pair[0]]) - sJ[pair[0]] * qmat(qsel[pair[1]])) % P
    axis_ok = len(defi) == 16
    for dv in defi:
        x, y, z, u, v = [int(t) for t in dv]
        typ = (z == 0 and u == 0 and v == 0 and x and (x * x - y * y) % P == 0) or \
              (z == 0 and x == 0 and y == 0 and u and (u * u - v * v) % P == 0)
        Jx = np.concatenate([grads(dv[None, :], lams)[0], ((2 * G2 @ dv) % P)[None, :]], axis=0)
        axis_ok &= bool(typ) and int(batch_rank(Jx[None])[0]) == 5
    ok &= axis_ok
    hn_ok = True
    for xb in range(P):
        for vb in range(P):
            if xb or vb:
                for l in lams:
                    X2 = (xb + l * vb) ** 2 % P
                    M = np.array([[2 * xb, 0, 0, 0, 0, 0, 0, 0], [0, 2 * vb, 0, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0, 0, 0],
                                  [0, 0, 0, 1, 0, 0, 0, 0], [0, 0, 0, 0, 1, 0, 0, 0], [vb, xb, 0, 0, 0, 1, 0, 0],
                                  [0, 0, 0, 0, 0, 0, xb, 0], [0, 0, 0, 0, 0, 0, 0, xb], [0, 0, 0, 0, 0, 0, vb, 0],
                                  [0, 0, 0, 0, 0, 0, 0, vb], [0, 0, X2, X2 * l * l, 0, 2 * l * X2, 0, 0]]) % P
                    hn_ok &= int(batch_rank(M[None])[0]) == 8
    for zb in range(1, P):
        rws = [[2 * zb] + [0] * 10] + [[0] * (1 + k) + [1] + [0] * (9 - k) for k in range(4)] + \
              [[0] * 5 + [1, 1] + [0] * 4] + [[0] * (7 + k) + [zb] + [0] * (3 - k) for k in range(4)]
        M = np.array(rws) % P
        ker = np.array([0, 0, 0, 0, 0, 1, P - 1, 0, 0, 0, 0])
        hn_ok &= int(batch_rank(M[None])[0]) == 10 and not np.any((M @ ker) % P)
    ok &= hn_ok
    return {'pair_for_P': list(pair), 'multi_classes': len(multi), 'decisive_ok': dec_ok,
            'free_reps': int(len(free)), 'deficient_axis_classes': int(len(defi)), 'axis_ok': bool(axis_ok),
            'one_block_ok': bool(hn_ok), 'pass': bool(ok)}


def main():
    t0 = time.time()
    reps, outp = sys.argv[1], sys.argv[2]
    bd = bind(reps)
    vals, sl, base, orb, rser, S_r0, r_ok, o_ok, qsel = algebra()
    dirs = np.indices((P,) * 5).reshape(5, -1).T.astype(np.int64)[1:]
    can = canon(dirs)
    out = {'reps_sha256': REPS_SHA, 'r_invariant_order2': r_ok, 'orbit_identities_exact': o_ok, 'rows': {}}
    for b, T0 in ROWS.items():
        ra = row_algebra(T0, vals, sl, base, orb, S_r0)
        fi = finite(T0, ra, orb, qsel, dirs, can)
        algebra_pass = ra['exact_ok'] and ra['rank_quadratic'] == 6 and ra['rank_full'] == 10 and \
            ra['lambda2_distinct'] and ra['pairs_independent'] and ra['merges_as_README'] and \
            len(ra['clean_nonzero_lambda']) >= 2 and r_ok and o_ok
        verdict = 'PASS' if bd[b]['pass'] and algebra_pass and fi['pass'] else 'FAIL'
        out['rows']['B%05d' % b] = {'T0': T0, 'binding': bd[b], 'algebra': ra, 'finite': fi, 'verdict': verdict}
        print('B%05d' % b, 'T0', T0, verdict, 'ranks', ra['rank_quadratic'], ra['rank_full'], 'merges', ra['merges'],
              'clean', ra['clean_nonzero_lambda'], 'multi', fi['multi_classes'], 'axis', fi['deficient_axis_classes'],
              flush=True)
    out['all_pass'] = all(r['verdict'] == 'PASS' for r in out['rows'].values())
    out['seconds'] = round(time.time() - t0, 1)
    with open(outp, 'w', encoding='utf-8', newline='\n') as fh:
        json.dump(out, fh, indent=1, sort_keys=True, default=str)
        fh.write('\n')
    print('ALL PASS' if out['all_pass'] else 'SOME FAIL', out['seconds'], 's')


if __name__ == '__main__':
    main()
