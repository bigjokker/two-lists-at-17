"""L-Fable R230 (four cases): exact slice jets of the class power sums at the four rows (own code).

For a row b: verified rational centre W0 (lf_rows.centre), graph chart t -> rowspace(BW + t BN),
t = s E0 + sum_i w_i E_i adapted to T = T^G + T'. The slice through W0 is {u~ = u~(W0)} for one class sum
u~ of a single-orbit class whose derivative along the fixed curve is a 17-unit; it is solved as
s = delta(w) by Newton iteration in exact series. All 21 labelled values are then series in w.
Generators: power sums p_(C,k) = sum_(lambda in C) (v_lambda - c)^k, k = 1..|C|, over every class C
(labels of one list with one residue at the row); c is the exact centre value of the first label.

Outputs (JSON): binding, group, orbits, classes and exact bins on the fixed curve, tangent blocks,
jets ranks over Q and mod 17, invariant dimensions, gr_2, gr_3, gr_4 mod 17 with certificates, and the
mod-17 forms (for the enumeration programs).
"""
from fractions import Fraction
import json
import sys
import time
import ctypes
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lf_series as S
import lf_linalg as la
import lf_rows as R

P = 17


def modp(q):
    q = Fraction(q)
    assert q.denominator % P != 0
    return (q.numerator * pow(q.denominator, -1, P)) % P


def label_values(cd, ctx, tser, names=None):
    """labelled values as series, t given as 6 series (row-major 2x3)."""
    BW, BN = cd['BW'], cd['BN']
    coerce = ctx.coerce
    M = [[None] * 6 for _ in range(2)]
    for i in range(2):
        for j in range(6):
            acc = ctx.const(coerce(BW[i][j]))
            for k in range(3):
                if BN[k][j] != 0:
                    acc = acc + tser[3 * i + k].scale(coerce(BN[k][j]))
            M[i][j] = acc
    G00 = ctx.zero(); G01 = ctx.zero(); G11 = ctx.zero()
    for j in range(6):
        G00 = G00 + M[0][j] * M[0][j]
        G01 = G01 + M[0][j] * M[1][j]
        G11 = G11 + M[1][j] * M[1][j]
    det = G00 * G11 - G01 * G01
    idet = det.inv()
    out = {}
    for name, vec in R.LABELS:
        if names is not None and name not in names:
            continue
        m0 = ctx.zero(); m1 = ctx.zero()
        for j in range(6):
            if vec[j]:
                m0 = m0 + M[0][j]
                m1 = m1 + M[1][j]
        num = m0 * m0 * G11 - (m0 * m1 * G01).scale(2) + m1 * m1 * G00
        out[name] = num * idet
    return out


def tvec(ctx, E0, Ew, delta):
    """6 series of t = delta E0 + sum_l w_l Ew[l]."""
    coerce = ctx.coerce
    out = []
    for r in range(6):
        acc = ctx.zero()
        if delta is not None and E0[r] != 0:
            acc = acc + delta.scale(coerce(E0[r]))
        for l in range(len(Ew)):
            if Ew[l][r] != 0:
                acc = acc + ctx.var(l).scale(coerce(Ew[l][r]))
        out.append(acc)
    return out


def curve_series(cd, E0, D, p=None):
    """values along the fixed curve t = s E0 (one variable)."""
    ctx = S.Ctx(1, D, p)
    s = ctx.var(0)
    tser = [s.scale(ctx.coerce(E0[r])) for r in range(6)]
    return ctx, label_values(cd, ctx, tser)


def solve_slice(cd, ctx, E0, Ew, slice_labels, c0):
    """delta(w) with u~(delta E0 + w) = u~(0), u~ = sum of v over slice_labels; Newton in series."""
    delta = ctx.zero()
    target = None
    ic0 = ctx.cinv(ctx.coerce(c0))
    for it in range(ctx.D + 2):
        vals = label_values(cd, ctx, tvec(ctx, E0, Ew, delta), names=set(slice_labels))
        u = ctx.zero()
        for n in slice_labels:
            u = u + vals[n]
        if target is None:
            target = u.c[0]
        resid = u - ctx.const(target)
        if all(a == 0 for a in resid.c):
            return delta, it
        delta = delta - resid.scale(ic0)
    raise RuntimeError('slice Newton did not converge')


def poly_subst_linear(ctx, mono, A):
    """monomial (exponent tuple) evaluated at w -> A w (A as rows of coefficients)."""
    out = ctx.const(1)
    for i, e in enumerate(mono):
        if e == 0:
            continue
        lin = ctx.zero()
        for j in range(ctx.nv):
            if A[i][j] != 0:
                lin = lin + ctx.var(j).scale(A[i][j])
        for _ in range(e):
            out = out * lin
    return out


def analyse(b, D=4, with_Q=True, exclude_merged=False):
    t0 = time.time()
    cd = R.centre(b)
    rec = cd['rec']
    G = cd['G']
    orbits = R.label_orbits(G)
    classes = R.classes_mod_p(cd['x'])
    blocks = R.isotypic(cd)
    triv = [bl for bl in blocks if bl['name'] == 'triv'][0]
    assert len(triv['vecs']) == 1, 'fixed locus not one-dimensional'
    E0 = triv['vecs'][0]
    others = [bl for bl in blocks if bl['name'] != 'triv' and bl['vecs']]
    # order blocks: for Klein four put the 2-dim blocks first (X, Y), then the 1-dim block (Z)
    others.sort(key=lambda bl: (-len(bl['vecs']), bl['name']))
    Ew = [v for bl in others for v in bl['vecs']]
    assert len(Ew) == 5
    w_blocks, pos = [], 0
    for bl in others:
        w_blocks.append(dict(name=bl['name'], indices=list(range(pos, pos + len(bl['vecs']))), char=bl.get('char')))
        pos += len(bl['vecs'])
    Emat = [[E0[r]] + [v[r] for v in Ew] for r in range(6)]
    dE = la.det(Emat)
    assert dE != 0 and dE.numerator % P != 0 and dE.denominator % P != 0, 'adapted basis not unimodular mod 17'
    Einv = la.inverse(Emat)
    # action on adapted coordinates (s, w)
    actsw = []
    for a in cd['acts']:
        Ainv = la.matmul(la.matmul(Einv, a['rho']), Emat)
        assert Ainv[0][0] == 1 and all(Ainv[0][j] == 0 for j in range(1, 6)) and all(Ainv[i][0] == 0 for i in range(1, 6))
        actsw.append(dict(pi=a['pi'], A=[r[1:] for r in Ainv[1:]]))
    # exact centre values
    ctx0 = S.Ctx(5, 0, None)
    vals0 = label_values(cd, ctx0, [ctx0.zero() for _ in range(6)])
    cval = {n: vals0[n].c[0] for n in vals0}
    # curve series (exact bins on the fixed curve)
    cctx, cvals = curve_series(cd, E0, 6, None)
    orbit_of = {}
    for k, orb in enumerate(orbits):
        for n in orb:
            orbit_of[n] = k
    class_info = []
    for (lst, res), labs in sorted(classes.items()):
        orbs = sorted({orbit_of[n] for n in labs})
        reps = [orbits[k][0] for k in orbs]
        series = {k: cvals[orbits[k][0]].c for k in orbs}
        # within an orbit the curve values agree (structural); check it
        for k in orbs:
            for n in orbits[k]:
                if n in labs:
                    assert cvals[n].c == series[k], 'orbit values differ on curve'
        bins = []
        for k in orbs:
            placed = False
            for bn in bins:
                if series[bn[0]] == series[k]:
                    bn.append(k); placed = True; break
            if not placed:
                bins.append([k])
        diffs = []
        for i in range(len(bins)):
            for j in range(i + 1, len(bins)):
                d = [x - y for x, y in zip(series[bins[i][0]], series[bins[j][0]])]
                first = next(k for k, v in enumerate(d) if v != 0)
                diffs.append(dict(bins=[i, j], value_at_centre=str(d[0]), first_nonzero_s_degree=first,
                                  first_coeff=str(d[first]), first_coeff_mod17=modp(d[first])))
        class_info.append(dict(list=lst, residue=res, labels=labs, orbits=[orbits[k] for k in orbs],
                               single_orbit=(len(orbs) == 1), curve_bins=[[orbits[k] for k in bn] for bn in bins],
                               merged=(len(bins) > 1), bin_differences=diffs,
                               centre_values=sorted({str(cval[n]) for n in labs})))
    # slice class: single-orbit class whose sum has unit derivative along E0
    slice_choice = None
    for ci in class_info:
        if not ci['single_orbit']:
            continue
        d1 = sum(cvals[n].c[1] for n in ci['labels'])
        if modp(d1) != 0:
            slice_choice = (ci, d1)
            break
    assert slice_choice is not None
    sci, c0 = slice_choice
    out = dict(B=b, record_hex=rec['record_hex'], scale=rec['scale'], diag=rec['diag'], off=rec['off'],
               projector_check=R.check_projector_mod_p(cd['x']),
               stabiliser=[list(g) for g in G], order=len(G),
               centre_basis=[[str(v) for v in r] for r in cd['BW']],
               centre_reduces_to_row=cd['reduces'], centre_G_fixed=cd['G_fixed'], centre_kills_ones=cd['kills_ones'],
               chart_BN=[[str(v) for v in r] for r in cd['BN']],
               gram_W_det=str(la.det(cd['gW'])), gram_N_det=str(la.det(cd['gN'])),
               tangent_blocks=[dict(name=bl['name'], dim=len(bl['vecs']), char=bl.get('char')) for bl in blocks],
               adapted_basis_det=str(dE), E0=[str(v) for v in E0], Ew=[[str(v) for v in r] for r in Ew],
               w_blocks=w_blocks,
               action_on_w={str(a['pi']): [[str(v) for v in r] for r in a['A']] for a in actsw},
               label_orbits=orbits, classes=class_info,
               slice_class=dict(labels=sci['labels'], derivative=str(c0), derivative_mod17=modp(c0)))
    results = {}
    fields = [('F17', P)] + ([('Q', None)] if with_Q else [])
    for fname, p in fields:
        ctx = S.Ctx(5, D, p)
        delta, its = solve_slice(cd, ctx, E0, Ew, sci['labels'], c0)
        vals = label_values(cd, ctx, tvec(ctx, E0, Ew, delta))
        gens = []
        for ci in class_info:
            if exclude_merged and ci['merged']:
                continue
            labs = ci['labels']
            c = cval[labs[0]]
            for k in range(1, len(labs) + 1):
                g = ctx.zero()
                for n in labs:
                    dv = vals[n] - ctx.const(ctx.coerce(c))
                    term = ctx.const(1)
                    for _ in range(k):
                        term = term * dv
                    g = g + term
                kind = 'single-orbit' if ci['single_orbit'] else ('exact-bin-union' if not ci['merged'] else 'merged')
                gens.append(dict(cls=(ci['list'], ci['residue']), k=k, kind=kind, ser=g))
        results[fname] = dict(ctx=ctx, delta=delta, newton_iterations=its, vals=vals, gens=gens)
    # consistency: Q reduces to F17
    if with_Q:
        cq, cp = results['Q'], results['F17']
        same = all(cq['vals'][n].reduce_mod(cp['ctx']).c == cp['vals'][n].c for n in cp['vals'])
        same_delta = cq['delta'].reduce_mod(cp['ctx']).c == cp['delta'].c
        out['Q_reduces_to_F17'] = bool(same and same_delta)
        assert same and same_delta
    # jets and gr spaces mod 17
    rp = results['F17']
    ctx = rp['ctx']
    gens = rp['gens']
    lin_zero = all(all(v == 0 for v in g['ser'].vec(1)) for g in gens)
    out['all_linear_parts_zero_mod17'] = lin_zero
    if with_Q:
        out['all_linear_parts_zero_Q'] = all(all(v == 0 for v in g['ser'].vec(1)) for g in results['Q']['gens'])
    J = {d: [g['ser'].vec(d) for g in gens] for d in range(1, D + 1)}
    # invariant forms of each degree on T' (Reynolds over G, mod 17)
    inv_dims = {}
    inv_basis = {}
    Aw = [[[modp(v) for v in r] for r in a['A']] for a in actsw]
    for d in range(1, D + 1):
        monos = S.mons_of_degree(5, d)
        rows = []
        for m in monos:
            acc = ctx.zero()
            for A in Aw:
                acc = acc + poly_subst_linear(ctx, m, A)
            rows.append(acc.scale(pow(len(Aw), -1, P)).vec(d))
        Rb, piv = la.rref(rows, P)
        inv_dims[d] = len(Rb)
        inv_basis[d] = Rb
    out['invariant_dims'] = inv_dims
    # gr_2
    gr = {}
    cert = {}
    gr2, piv2 = la.rref(J[2], P)
    gr[2] = gr2
    out['rank_J2_mod17'] = len(gr2)
    # gr_3 = J3 of left kernel of J2
    K2 = la.left_kernel(J[2], P)
    gr3_rows = [la.combine(k, J[3], P) for k in K2] if K2 else []
    gr3, _ = la.rref(gr3_rows, P) if gr3_rows else ([], [])
    gr[3] = gr3
    # gr_4 = J4 of left kernel of [J2|J3] plus products of gr_2 basis
    if D >= 4:
        J23 = [a + b for a, b in zip(J[2], J[3])]
        K23 = la.left_kernel(J23, P)
        rows4 = [la.combine(k, J[4], P) for k in K23]
        # products of gr_2 basis elements (as degree-4 vectors)
        q2 = []
        mons2 = S.mons_of_degree(5, 2)
        for v in gr2:
            sser = ctx.zero()
            for m, a in zip(mons2, v):
                if a:
                    sser.c[ctx.index[m]] = a
            q2.append(sser)
        prods = []
        for i in range(len(q2)):
            for j in range(i, len(q2)):
                prods.append((q2[i] * q2[j]).vec(4))
        out['products_rank_deg4'] = la.rank(prods, P) if prods else 0
        gr4, _ = la.rref(rows4 + prods, P)
        gr[4] = gr4
        out['gr4_new_beyond_products'] = len(gr4) - out['products_rank_deg4']
    out['gr_dims'] = {d: len(gr[d]) for d in gr}
    # containment in invariants
    out['gr_in_invariants'] = {d: la.rank(inv_basis[d] + gr[d], P) == inv_dims[d] for d in gr}
    out['gr_complete'] = {d: len(gr[d]) == inv_dims[d] for d in gr}
    # ranks over Q at the centre (informative; uniform certification uses completeness)
    if with_Q:
        gq = results['Q']['gens']
        JQ = {d: [g['ser'].vec(d) for g in gq] for d in range(2, D + 1)}
        out['rank_J2_Q'] = la.rank(JQ[2])
        out['rank_J23_Q'] = la.rank([a + b for a, b in zip(JQ[2], JQ[3])])
        out['rank_J23_mod17'] = la.rank([a + b for a, b in zip(J[2], J[3])], P)
    # first-order parts L_lambda mod 17 and second-order parts (for pi/psi forms)
    L = {n: rp['vals'][n].vec(1) for n in rp['vals']}
    Q2 = {n: rp['vals'][n].vec(2) for n in rp['vals']}
    out['L_mod17'] = L
    out['Q_mod17'] = Q2
    out['gens_summary'] = [dict(cls=list(g['cls']), k=g['k'], kind=g['kind']) for g in gens]
    out['J'] = {d: J[d] for d in J}
    out['gr'] = {d: gr[d] for d in gr}
    out['inv_basis'] = {d: inv_basis[d] for d in inv_basis}
    out['monomials'] = {d: [list(m) for m in S.mons_of_degree(5, d)] for d in range(1, D + 1)}
    out['newton_iterations'] = {f: results[f]['newton_iterations'] for f in results}
    out['delta_mod17'] = {str(list(ctx.mons[i])): v for i, v in enumerate(rp['delta'].c) if v}
    out['seconds'] = round(time.time() - t0, 2)
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--rows', default='45136,58580,70006,70301')
    ap.add_argument('--D', type=int, default=4)
    ap.add_argument('--noQ', action='store_true')
    ap.add_argument('--exclude-merged', action='store_true', help='variant: no generators from merged classes')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    res = dict(program='lf_jets.py', reps_sha256=R.sha256(R.REPS), D=a.D,
               console_window_zero=(ctypes.windll.kernel32.GetConsoleWindow() == 0), rows={})
    for b in [int(x) for x in a.rows.split(',')]:
        res['rows'][str(b)] = analyse(b, a.D, with_Q=not a.noQ, exclude_merged=a.exclude_merged)
    res['exclude_merged'] = a.exclude_merged
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1, default=str) + '\n', encoding='utf-8')
    print('wrote', a.out)


if __name__ == '__main__':
    main()
