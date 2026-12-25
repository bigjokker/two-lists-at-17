"""Opus R231: mod-17 graded spaces from own jets; hypotheses L0-L2 (order four), B70301 forms; base movement.

Usage: python -I -B op_lemma.py JETS.json LEMMA.json
"""
import json
import os
import sys
from fractions import Fraction as Fr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from op_f17 import (P, rref, rank, left_kernel, right_kernel, monomials, pvec, vec2p, pmul, padd, pstr,
                    invariant_basis, in_span, det_mod)

N = 5
MONS = {d: monomials(N, d) for d in (2, 3, 4)}


def parse(jd):
    return {tuple(int(ch) for ch in k): v % P for k, v in jd.items() if v % P}


def gr_spaces(gens):
    J = {d: [pvec(parse(g['J%d' % d]), MONS[d]) for g in gens] for d in (2, 3, 4)}
    gr2, _ = rref(J[2], len(MONS[2])) if gens else ([], [])
    K2 = left_kernel(J[2])
    g3 = [[sum(c[i] * J[3][i][m] for i in range(len(gens))) % P for m in range(len(MONS[3]))] for c in K2]
    gr3, _ = rref(g3, len(MONS[3])) if g3 else ([], [])
    J23 = [a + b for a, b in zip(J[2], J[3])]
    K23 = left_kernel(J23)
    g4lin = [[sum(c[i] * J[4][i][m] for i in range(len(gens))) % P for m in range(len(MONS[4]))] for c in K23]
    gr2p = [vec2p(v, MONS[2]) for v in gr2]
    prods = []
    for i in range(len(gr2p)):
        for j in range(i, len(gr2p)):
            prods.append(pvec(pmul(gr2p[i], gr2p[j]), MONS[4]))
    gr4lin, _ = rref(g4lin, len(MONS[4])) if g4lin else ([], [])
    gr4, _ = rref(g4lin + prods, len(MONS[4])) if (g4lin or prods) else ([], [])
    return {'gr2': gr2, 'gr3': gr3, 'gr4': gr4, 'gr4_lin_rank': len(gr4lin), 'gr4_prod_rank': rank(prods),
            'J': J}


def contained(sub, big):
    return all(in_span(v, big) for v in sub)


def order_four_checks(row, grs, inv):
    out = {}
    Aex = row['A_w_exact']
    G = row['G']
    s = next(g for g in G if len(g) == 12)
    chars = {}
    ok = True
    for g in G:
        A = [[Fr(v) for v in r] for r in Aex[g]]
        diag = [A[i][i] for i in range(5)]
        offz = all(A[i][j] == 0 for i in range(5) for j in range(5) if i != j)
        ok &= offz and all(d in (1, -1) for d in diag) and diag[0] == diag[1] and diag[2] == diag[3]
        chars[g] = (int(diag[0]), int(diag[2]), int(diag[4]))
    imgs = sorted(set(chars.values()))
    out['L0_scalar_blocks'] = ok
    out['L0_image'] = imgs
    out['L0_image_is_even_sign_patterns'] = (imgs == sorted([(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]))
    out['L0_antipodal_image'] = chars[s]
    out['L1_gr2_eq_inv2'] = (len(grs['gr2']) == len(inv[2]) == 7 and contained(inv[2], grs['gr2']))
    # Inv_3 = z * (X (x) Y)^*: monomials w5 * x_i * y_j
    zxy = []
    for i in (0, 1):
        for j in (2, 3):
            e = [0] * 5
            e[i] += 1
            e[j] += 1
            e[4] += 1
            zxy.append(tuple(e))
    zxy_vecs = [pvec({m: 1}, MONS[3]) for m in zxy]
    out['inv3_eq_zXY'] = (len(inv[3]) == 4 and contained(inv[3], zxy_vecs) and contained(zxy_vecs, inv[3]))
    out['gr3_dim'] = len(grs['gr3'])
    # U as 2x2 matrices B[i][j], i in X coords (w1,w2), j in Y coords (w3,w4)
    U = []
    for v in grs['gr3']:
        f = vec2p(v, MONS[3])
        assert set(f) <= set(zxy), 'gr3 form outside z*XY'
        U.append([f.get(zxy[2 * i + j], 0) for i in range(2) for j in range(2)])
    out['U'] = U
    ann = right_kernel(U, 4)
    out['annihilator_dim'] = len(ann)
    M = ann[0] if len(ann) == 1 else None
    out['M'] = M
    out['M_rank'] = (2 if det_mod([[M[0], M[1]], [M[2], M[3]]]) else (1 if any(M) else 0)) if M else None
    # facts (a), (b) exhaustively
    pts = [(a, b) for a in range(P) for b in range(P) if (a, b) != (0, 0)]
    fa = all(rank([[sum(x[i] * B[2 * i + j] for i in range(2)) % P for j in range(2)] for B in U]) == 2 for x in pts)
    fa2 = all(rank([[sum(B[2 * i + j] * y[j] for j in range(2)) % P for i in range(2)] for B in U]) == 2 for y in pts)
    fb = all(any(sum(x[i] * B[2 * i + j] * y[j] for i in range(2) for j in range(2)) % P for B in U)
             for x in pts for y in pts)
    out['fact_a_onto_Ystar'] = fa
    out['fact_a_onto_Xstar'] = fa2
    out['fact_b'] = fb
    out['U_is_symmetric_forms_in_this_basis'] = None  # basis dependent; report M instead
    return out


def main():
    jets_path, out_path = sys.argv[1], sys.argv[2]
    d = json.load(open(jets_path))
    res = {'jets_input': jets_path, 'rows': {}}
    for name, row in d['rows'].items():
        mats = list(row['A_w_mod17'].values())
        inv = {k: invariant_basis(mats, N, k)[0] for k in (2, 3, 4)}
        rr = {'inv_dims': {k: len(v) for k, v in inv.items()}, 'bases': {}}
        grs_c = None
        for bname, base in row['bases'].items():
            gens = base['generators']
            grs = gr_spaces(gens)
            ent = {'gr_dims': [len(grs['gr2']), len(grs['gr3']), len(grs['gr4'])],
                   'gr4_lin_rank': grs['gr4_lin_rank'], 'gr4_prod_rank': grs['gr4_prod_rank'],
                   'gr_in_inv': [contained(grs['gr%d' % k], inv[k]) for k in (2, 3, 4)]}
            if bname == 'centre':
                grs_c = grs
                cgens = gens
            else:
                ent['jets_mod17_equal_centre'] = all(
                    g['J%d' % k] == c['J%d' % k] for g, c in zip(gens, cgens) for k in (2, 3, 4))
                ent['gr_equal_centre'] = all(grs['gr%d' % k] == grs_c['gr%d' % k] for k in (2, 3, 4))
            rr['bases'][bname] = ent
        if len(row['G']) == 4:
            rr['order_four'] = order_four_checks(row, grs_c, inv)
            forms = [(2, vec2p(v, MONS[2])) for v in grs_c['gr2']] + [(3, vec2p(v, MONS[3])) for v in grs_c['gr3']]
        else:
            forms = ([(2, vec2p(v, MONS[2])) for v in grs_c['gr2']] + [(3, vec2p(v, MONS[3])) for v in grs_c['gr3']]
                     + [(4, vec2p(v, MONS[4])) for v in grs_c['gr4']])
            # the missing quartic(s): complement of gr4 in Inv4
            miss = []
            cur = list(grs_c['gr4'])
            for v in inv[4]:
                if not in_span(v, cur):
                    miss.append(vec2p(v, MONS[4]))
                    cur.append(v)
            rr['missing_quartics_one_choice'] = [pstr(f) for f in miss]

        # variant: no generators from MERGED classes (orbit values differ somewhere on the curve)
        mlabs = set()
        for b in row['bases'].values():
            for mc in b['multi_orbit_classes']:
                if any(v < 10 ** 8 for v in mc['diff_v17']):
                    mlabs.add(','.join(mc['class']))
        gens_nm = [g for g in row['bases']['centre']['generators'] if g['class'] not in mlabs]
        g_nm = gr_spaces(gens_nm)
        rr['variant_no_merged_generators'] = {'dropped_classes': sorted(mlabs),
                                              'gr_dims': [len(g_nm['gr2']), len(g_nm['gr3']), len(g_nm['gr4'])]}
        fnm = [(2, vec2p(v, MONS[2])) for v in g_nm['gr2']] + [(3, vec2p(v, MONS[3])) for v in g_nm['gr3']]
        if len(row['G']) != 4:
            fnm += [(4, vec2p(v, MONS[4])) for v in g_nm['gr4']]
        rr['forms_no_merged'] = [[k, [[list(m), c] for m, c in sorted(f.items())]] for k, f in fnm]
        rr['forms'] = [[k, [[list(m), c] for m, c in sorted(f.items())]] for k, f in forms]
        rr['forms_readable'] = ['deg %d: %s' % (k, pstr(f)) for k, f in forms]
        res['rows'][name] = rr
        print(name, rr['inv_dims'], {b: e['gr_dims'] for b, e in rr['bases'].items()}, flush=True)
    with open(out_path, 'w', newline='\n') as fh:
        json.dump(res, fh, indent=1, sort_keys=True)


if __name__ == '__main__':
    main()
