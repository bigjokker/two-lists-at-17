"""Opus R231: own chart, own slice class, exact slice jets through degree 4 over Q (reduced mod 17 for export).

Usage: python -I -B op_jets.py REPS.bin OUT.json
Own construction (written before opening any producer code or detailed output):
 * BW = the integral centre basis of PROOF.md sec. 1 (claim verified here), BN = own integral basis of W0-perp in V
   (exact rational kernel, primitive integer rows), not rows of projectors.
 * Adapted basis of T = 2x3 matrices from the isotypic projectors of t -> alpha_g^-1 t beta_g, primitive integer
   vectors, unit determinant mod 17 checked.
 * Slice class: a single-orbit class with 17-unit s-derivative, chosen different from the producer's stated class.
 * Generators p_(C,k) = sum_C (v - c)^k, k <= |C|, c = centre value of the first label of C.
 * Base points: the rational centre (t1 = 0) and the curve points t1 = 17 E0, 34 E0 (base-movement control).
"""
import json
import os
import random
import sys
import time
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from op_rows import (ROWS, LABELS, P, lab_name, lab_vec, read_row, check_row, stabiliser, cycles, projector,
                     inv_rat, det_rat, v17, red, rank_mod, sha256, perm_act)
from op_series import Ring

CENTRES = {  # PROOF.md sec. 1 table, verified below
    'B45136': [(1, -1, 5, -5, 0, 0), (0, 0, 0, 0, 1, -1)],
    'B58580': [(3, -3, 1, -1, 0, 0), (0, 0, 0, 0, 1, -1)],
    'B70006': [(1, -1, 0, 0, 0, 0), (0, 0, 1, -1, 2, -2)],
    'B70301': [(2, -2, 0, -1, 1, 0), (2, 0, -2, -1, 0, 1)],
}
PRODUCER_SLICE = {  # stated in PROOF.md sec. 1; we choose a different class
    'B45136': {'p02', 'p13'}, 'B58580': {'p03', 'p12'}, 'B70006': {'p02', 'p03', 'p12', 'p13'},
    'B70301': {'p04', 'p05', 'p13', 'p15', 'p23', 'p24'}}


def mat_mul(a, b):
    return [[sum(Fr(a[i][k]) * b[k][j] for k in range(len(b))) for j in range(len(b[0]))] for i in range(len(a))]


def transpose(a):
    return [list(r) for r in zip(*a)]


def perm_matrix(g):
    r = [[0] * 6 for _ in range(6)]
    for i in range(6):
        r[g[i]][i] = 1
    return r


def kernel_rat(rows, n):
    """Rational basis of {v : rows v = 0} by own RREF."""
    m = [[Fr(v) for v in r] for r in rows]
    piv_cols, rk = [], 0
    for c in range(n):
        p = next((r for r in range(rk, len(m)) if m[r][c] != 0), None)
        if p is None:
            continue
        m[rk], m[p] = m[p], m[rk]
        f = m[rk][c]
        m[rk] = [v / f for v in m[rk]]
        for r in range(len(m)):
            if r != rk and m[r][c] != 0:
                g = m[r][c]
                m[r] = [u - g * w for u, w in zip(m[r], m[rk])]
        piv_cols.append(c)
        rk += 1
    free = [c for c in range(n) if c not in piv_cols]
    basis = []
    for f in free:
        v = [Fr(0)] * n
        v[f] = Fr(1)
        for i, c in enumerate(piv_cols):
            v[c] = -m[i][f]
        basis.append(v)
    return basis


def primitive(v):
    from math import gcd
    den = 1
    for x in v:
        den = den * Fr(x).denominator // gcd(den, Fr(x).denominator)
    iv = [int(Fr(x) * den) for x in v]
    g = 0
    for x in iv:
        g = gcd(g, abs(x))
    return [x // g for x in iv]


def rank_rat(rows):
    m = [[Fr(v) for v in r] for r in rows]
    rk = 0
    ncol = len(m[0]) if m else 0
    for c in range(ncol):
        p = next((r for r in range(rk, len(m)) if m[r][c] != 0), None)
        if p is None:
            continue
        m[rk], m[p] = m[p], m[rk]
        for r in range(rk + 1, len(m)):
            if m[r][c] != 0:
                g = m[r][c] / m[rk][c]
                m[r] = [u - g * w for u, w in zip(m[r], m[rk])]
        rk += 1
    return rk


def setup_row(name, x):
    G = stabiliser(x)
    BW = [list(r) for r in CENTRES[name]]
    P0 = projector(BW)
    chk = {
        'P0_integral': all(v.denominator % P for r in P0 for v in r),
        'P0_reduces_to_row': all(red(P0[i][j]) == x[i][j] for i in range(6) for j in range(6)),
        'P0_kills_ones': all(sum(r) == 0 for r in P0),
        'P0_G_fixed': all(perm_act(P0, g) == P0 for g in G),
        'BW_in_V': all(sum(r) == 0 for r in BW),
    }
    ker = kernel_rat(BW + [[1] * 6], 6)
    BN = [primitive(v) for v in ker]
    five = BW + BN
    chk['BW_BNt_zero'] = all(sum(a * b for a, b in zip(r1, r2)) == 0 for r1 in BW for r2 in BN)
    chk['five_rank_mod17'] = rank_mod([[v % P for v in r] for r in five])
    gw = [[sum(a * b for a, b in zip(r1, r2)) for r2 in BW] for r1 in BW]
    gn = [[sum(a * b for a, b in zip(r1, r2)) for r2 in BN] for r1 in BN]
    chk['det_GW_v17'] = v17(det_rat(gw))
    chk['det_GN_v17'] = v17(det_rat(gn))
    # alpha_g, beta_g with BW R_g^T = alpha_g BW, BN R_g^T = beta_g BN
    pinvW = mat_mul(transpose(BW), inv_rat(gw))
    pinvN = mat_mul(transpose(BN), inv_rat(gn))
    reps = {}
    for g in G:
        R = perm_matrix(g)
        bwr = mat_mul(BW, transpose(R))
        bnr = mat_mul(BN, transpose(R))
        al = mat_mul(bwr, pinvW)
        be = mat_mul(bnr, pinvN)
        assert mat_mul(al, BW) == [[Fr(v) for v in r] for r in bwr]
        assert mat_mul(be, BN) == [[Fr(v) for v in r] for r in bnr]
        ali = inv_rat(al)
        # rho(g) on vec(t), t 2x3 row-major: t -> ali t be
        rho = [[Fr(0)] * 6 for _ in range(6)]
        for a in range(2):
            for b in range(3):
                # image of unit matrix E_ab
                Eab = [[Fr(int(i == a and j == b)) for j in range(3)] for i in range(2)]
                im = mat_mul(mat_mul(ali, Eab), be)
                for i in range(2):
                    for j in range(3):
                        rho[i * 3 + j][a * 3 + b] = im[i][j]
        reps[g] = {'alpha': al, 'beta': be, 'rho': rho}
    return G, BW, BN, P0, chk, reps


def mat_vec(m, v):
    return [sum(m[i][j] * v[j] for j in range(len(v))) for i in range(len(m))]


def isotypic(name, G, reps):
    """Return list of (label, projector 6x6) and character table info."""
    n = len(G)
    ident = tuple(range(6))
    if n == 4:
        nontriv = [g for g in G if g != ident]
        chars = {'triv': {g: 1 for g in G}}
        for k, gk in enumerate(nontriv):
            chars['chi_' + cycles(gk)] = {g: (1 if g in (ident, gk) else -1) for g in G}
    else:
        def sign(g):
            s, seen = 1, set()
            for i in range(6):
                if i in seen:
                    continue
                j, L = i, 0
                while j not in seen:
                    seen.add(j)
                    j = g[j]
                    L += 1
                if L % 2 == 0:
                    s = -s
            return s
        # sign of the permutation restricted to {0,1,2} (diagonal S3: the S3 sign)
        def s3sign(g):
            sub = [g[i] for i in range(3)]
            inv = sum(1 for i in range(3) for j in range(i + 1, 3) if sub[i] > sub[j])
            return -1 if inv % 2 else 1
        chars = {'triv': {g: 1 for g in G}, 'sgn': {g: s3sign(g) for g in G}}
    projs = {}
    for cname, ch in chars.items():
        pr = [[Fr(0)] * 6 for _ in range(6)]
        for g in G:
            for i in range(6):
                for j in range(6):
                    pr[i][j] += Fr(ch[g]) * reps[g]['rho'][i][j] / n
        projs[cname] = pr
    if n == 6:
        I6 = [[Fr(int(i == j)) for j in range(6)] for i in range(6)]
        projs['std'] = [[I6[i][j] - projs['triv'][i][j] - projs['sgn'][i][j] for j in range(6)] for i in range(6)]
    return chars, projs


def image_basis(pr):
    cols = [[pr[i][j] for i in range(6)] for j in range(6)]
    basis = []
    for c in cols:
        if all(v == 0 for v in c):
            continue
        cand = basis + [primitive(c)]
        if rank_rat(cand) == len(cand):
            basis = cand
    return basis


def build_E(name, G, reps):
    chars, projs = isotypic(name, G, reps)
    dims = {k: rank_rat([[pr[i][j] for j in range(6)] for i in range(6)]) for k, pr in projs.items()}
    ident = tuple(range(6))
    if len(G) == 4:
        # antipodal = the product of three transpositions
        s = next(g for g in G if len(cycles(g)) == 12)
        alpha_s = reps[s]['alpha']
        assert alpha_s == [[Fr(-1), Fr(0)], [Fr(0), Fr(-1)]], alpha_s
        order = ['triv']
        nontriv = [k for k in chars if k != 'triv']
        zc = [k for k in nontriv if chars[k][s] == 1]
        xy = [k for k in nontriv if chars[k][s] == -1]
        assert len(zc) == 1 and len(xy) == 2
        order += xy + zc
        blocks = {}
        E = []
        for k in order:
            b = image_basis(projs[k])
            blocks[k] = list(range(len(E), len(E) + len(b)))
            E += b
        info = {'antipodal': cycles(s), 'order': order, 'dims': dims,
                'blocks': {k: v for k, v in blocks.items()}}
    else:
        order = ['triv', 'std', 'sgn']
        blocks, E = {}, []
        for k in order:
            b = image_basis(projs[k])
            blocks[k] = list(range(len(E), len(E) + len(b)))
            E += b
        info = {'order': order, 'dims': dims, 'blocks': blocks}
    assert len(E) == 6
    detE = det_rat(transpose(E))
    info['detE_v17'] = v17(detE)
    info['E_integral'] = all(isinstance(v, int) for e in E for v in e)
    return E, info, chars


def group_on_w(G, reps, E):
    """A_g with g.E_k = sum_j A_g[j][k] E_j (6x6 exact); check block structure."""
    Ecols = transpose(E)  # columns = E_k
    Einv = inv_rat(Ecols)
    out = {}
    for g in G:
        rho = reps[g]['rho']
        A = mat_mul(Einv, mat_mul(rho, Ecols))
        out[g] = A
    return out


def series_setup(R, BW, BN, E, t1):
    """Return u_lambda (2 linear series) and M = (B B^T)^-1 (2x2 series); t = t1 + sum_k x_k E_k."""
    t = [[None] * 3 for _ in range(2)]
    for a in range(2):
        for b in range(3):
            coeffs = [E[k][a * 3 + b] for k in range(6)]
            t[a][b] = R.lin(coeffs, t1[a][b])
    B = [[None] * 6 for _ in range(2)]
    for a in range(2):
        for j in range(6):
            s = R.const(BW[a][j])
            for b in range(3):
                if BN[b][j]:
                    s = R.add(s, R.scale(t[a][b], BN[b][j]))
            B[a][j] = s
    BBt = [[None] * 2 for _ in range(2)]
    for a in range(2):
        for c in range(2):
            acc = {}
            for j in range(6):
                acc = R.add(acc, R.mul(B[a][j], B[c][j]))
            BBt[a][c] = acc
    det = R.sub(R.mul(BBt[0][0], BBt[1][1]), R.mul(BBt[0][1], BBt[1][0]))
    idet = R.inv(det)
    M = [[R.mul(BBt[1][1], idet), R.scale(R.mul(BBt[0][1], idet), -1)],
         [R.scale(R.mul(BBt[1][0], idet), -1), R.mul(BBt[0][0], idet)]]
    us = {}
    for lab in LABELS:
        lv = lab_vec(lab)
        u = []
        for a in range(2):
            s = {}
            for j in range(6):
                if lv[j]:
                    s = R.add(s, B[a][j])
            u.append(s)
        us[lab] = u
    vals = {}
    for lab in LABELS:
        u = us[lab]
        acc = {}
        for a in range(2):
            for c in range(2):
                acc = R.add(acc, R.mul(R.mul(u[a], M[a][c]), u[c]))
        vals[lab] = acc
    return vals, t


def exact_value(BW, BN, tnum, lab):
    B = [[Fr(BW[a][j]) + sum(Fr(tnum[a][b]) * BN[b][j] for b in range(3)) for j in range(6)] for a in range(2)]
    Pm = projector(B)
    lv = lab_vec(lab)
    return sum(lv[i] * Pm[i][j] * lv[j] for i in range(6) for j in range(6))


def eval_series(R, a, pt):
    tot = Fr(0)
    for k, v in a.items():
        m = R.dec[k]
        term = v
        for e, xv in zip(m, pt):
            if e:
                term *= Fr(xv) ** e
        tot += term
    return tot


def run_row(name, x, out_all, rng):
    t0 = time.time()
    G, BW, BN, P0, chk, reps = setup_row(name, x)
    E, einfo, chars = build_E(name, G, reps)
    A = group_on_w(G, reps, E)
    ident = tuple(range(6))
    # T^G is E0; check A_g block structure: E0 fixed, w-space stable
    for g in G:
        assert A[g][0][0] == 1 and all(A[g][0][k] == 0 for k in range(1, 6)) and all(A[g][k][0] == 0 for k in range(1, 6))
    Aw = {cycles(g): [[A[g][i][j] for j in range(1, 6)] for i in range(1, 6)] for g in G}
    R = Ring(6, 4)
    # residues and classes
    res = {lab: red(sum(lv_i * P0[i][j] * lv_j for i, lv_i in enumerate(lab_vec(lab)) for j, lv_j in enumerate(lab_vec(lab))))
           for lab in LABELS}
    classes = []
    for kind in ('e', 'p'):
        labs = [l for l in LABELS if l[0] == kind]
        byres = {}
        for l in labs:
            byres.setdefault(res[l], []).append(l)
        for r in sorted(byres):
            classes.append((kind, r, byres[r]))
    # G-orbits on labels
    def lab_image(lab, g):
        if lab[0] == 'e':
            return ('e', g[lab[1]])
        i, j = g[lab[1][0]], g[lab[1][1]]
        return ('p', (min(i, j), max(i, j)))
    orbits = {}
    for lab in LABELS:
        orb = sorted({lab_image(lab, g) for g in G})
        orbits[lab] = tuple(orb)
    t1s = {'centre': [[Fr(0)] * 3 for _ in range(2)]}
    E0m = [[Fr(E[0][a * 3 + b]) for b in range(3)] for a in range(2)]
    t1s['curve17'] = [[17 * v for v in r] for r in E0m]
    t1s['curve34'] = [[34 * v for v in r] for r in E0m]
    rowout = {'row': name, 'record_check': check_row(x, 1), 'G': [cycles(g) for g in G], 'centre_checks': chk,
              'BW': BW, 'BN': BN, 'E': E, 'E_info': einfo, 'A_w_exact': {k: [[str(v) for v in r] for r in m] for k, m in Aw.items()},
              'A_w_mod17': {k: [[red(v) for v in r] for r in m] for k, m in Aw.items()},
              'classes': [{'list': kind, 'residue': r, 'labels': [lab_name(l) for l in labs],
                           'orbits': sorted({tuple(lab_name(o) for o in orbits[l]) for l in labs})} for kind, r, labs in classes],
              'bases': {}}
    cvals = None
    for bname, t1 in t1s.items():
        vals, t = series_setup(R, BW, BN, E, t1)
        # self-test: truncated series vs exact projector at a 17^2-small point
        pt = [17 ** 2 * rng.randint(-5, 5) for _ in range(6)]
        tnum = [[t1[a][b] + sum(Fr(E[k][a * 3 + b]) * pt[k] for k in range(6)) for b in range(3)] for a in range(2)]
        st_v = min(v17(eval_series(R, vals[lab], pt) - exact_value(BW, BN, tnum, lab)) for lab in LABELS)
        base_vals = {lab: R.const_term(vals[lab]) for lab in LABELS}
        if cvals is None:
            cvals = base_vals
        # exact checks of base values against the projector at t1
        base_exact_ok = all(base_vals[lab] == exact_value(BW, BN, t1, lab) for lab in LABELS)
        # s-derivatives of single-orbit class sums
        sder = {}
        for kind, r, labs in classes:
            if len({orbits[l] for l in labs}) == 1:
                u = {}
                for l in labs:
                    u = R.add(u, vals[l])
                sder[','.join(lab_name(l) for l in labs)] = u.get(1, Fr(0))  # coefficient of x0 (code 1)
        # choose slice class: first single-orbit class (singletons first) with unit derivative, not the producer's
        choice = None
        for kind, r, labs in classes:
            key = ','.join(lab_name(l) for l in labs)
            if key in sder and v17(sder[key]) == 0 and set(lab_name(l) for l in labs) != PRODUCER_SLICE[name]:
                choice = labs
                break
        assert choice is not None
        ut = {}
        for l in choice:
            ut = R.add(ut, vals[l])
        a1 = ut.get(1, Fr(0))
        F = R.sub(ut, R.const(R.const_term(ut)))
        delta = {}
        for it in range(3):
            Fd = R.subst(F, 0, delta)
            delta = R.sub(delta, R.scale(Fd, Fr(1) / a1))
        resid = R.subst(F, 0, delta)
        slice_ok = (resid == {})
        sl = {lab: R.subst(vals[lab], 0, delta) for lab in LABELS}
        # merged-bin value differences at this base
        bins = []
        for kind, r, labs in classes:
            orbs = sorted({orbits[l] for l in labs})
            if len(orbs) > 1:
                vv = [base_vals[o[0]] for o in orbs]
                bins.append({'class': [lab_name(l) for l in labs], 'orbit_values': [str(v) for v in vv],
                             'diff_v17': [v17(vv[i] - vv[0]) for i in range(1, len(vv))]})
        # generators
        gens = []
        for kind, r, labs in classes:
            c = cvals[labs[0]]
            for k in range(1, len(labs) + 1):
                acc = {}
                for l in labs:
                    d = R.sub(sl[l], R.const(c))
                    acc = R.add(acc, R.power(d, k))
                acc = R.sub(acc, R.const(R.const_term(acc)))
                gens.append({'class': ','.join(lab_name(l) for l in labs), 'k': k, 'series': acc})
        # jets
        def jet(sr, d):
            return {R.mon_str(kk)[1:]: v for kk, v in sr.items() if R.deg[kk] == d}
        lin_zero = all(not jet(g['series'], 1) for g in gens)
        gens_out = []
        for g in gens:
            j2, j3, j4 = jet(g['series'], 2), jet(g['series'], 3), jet(g['series'], 4)
            gens_out.append({'class': g['class'], 'k': g['k'],
                             'J2': {m: red(v) for m, v in j2.items() if red(v)},
                             'J3': {m: red(v) for m, v in j3.items() if red(v)},
                             'J4': {m: red(v) for m, v in j4.items() if red(v)}})
        # Q ranks at this base (controls)
        mons2 = sorted({m for g in gens for m in jet(g['series'], 2)})
        mons3 = sorted({m for g in gens for m in jet(g['series'], 3)})
        J2rows = [[jet(g['series'], 2).get(m, Fr(0)) for m in mons2] for g in gens]
        J23rows = [r + [jet(g['series'], 3).get(m, Fr(0)) for m in mons3] for r, g in zip(J2rows, gens)]
        rowout['bases'][bname] = {
            't1': [[str(v) for v in r] for r in t1], 'series_selftest_min_v17': st_v, 'base_values_exact': base_exact_ok,
            's_derivatives': {k: str(v) for k, v in sder.items()},
            'slice_class': [lab_name(l) for l in choice], 'slice_derivative': str(a1), 'slice_solved_deg4': slice_ok,
            'linear_parts_zero': lin_zero, 'multi_orbit_classes': bins,
            'rank_Q_J2': rank_rat(J2rows), 'rank_Q_J2J3': rank_rat(J23rows),
            'generators': gens_out}
    rowout['seconds'] = round(time.time() - t0, 1)
    out_all[name] = rowout
    print(name, 'done', rowout['seconds'], 's', flush=True)


def main():
    reps_path, out_path = sys.argv[1], sys.argv[2]
    rng = random.Random(231)
    out = {'reps_sha256': sha256(reps_path), 'rows': {}}
    for name, b in ROWS.items():
        scale, x, rec = read_row(reps_path, b)
        run_row(name, x, out['rows'], rng)
    with open(out_path, 'w', newline='\n') as fh:
        json.dump(out, fh, indent=1, sort_keys=True)


if __name__ == '__main__':
    main()
