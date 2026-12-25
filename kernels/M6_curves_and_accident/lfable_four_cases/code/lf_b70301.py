"""L-Fable R230 (four cases): the order-six accident B70301 (own code).

Reads the frozen jets file (lf_jets.py) for row 70301 and decides Lemma C on the adapted slice:
  forms: certified gr_2 (4/4), gr_3 (5/5), gr_4 (13/14; certified because gr_2, gr_3 are complete) and the
         exact pi forms sum_C L^k (k = 5, 6) of the single-orbit classes C (exact bins on the whole curve);
  (C1)   complete enumeration of T'(F_17) = F_17^5: number of value vectors = number of G-orbits;
  (C2)   free directions: Jacobian rank 5 (Lemma V linear forms of exact bins added only where needed);
         directions fixed by an involution: Lemma S (cotangent test, degrees <= 2);
         directions fixed by the 3-cycles: Lemma S (degrees <= 3), else the second level: slice along the
         fixed line, second-level forms of degrees 2, 3, 4 with completeness certification, enumeration of
         F_17^4 against C3-orbits, Jacobian rank 4 at every nonzero second-level direction.
No merged class enters a pi form or Lemma V.
"""
import json
import sys
import time
import ctypes
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lf_linalg as la
import lf_np as NP
import lf_inv as IV
import lf_series as S

P = 17


def modp(s):
    q = Fraction(s)
    return (q.numerator * pow(q.denominator, -1, P)) % P


def lin_poly(coeffs):
    n = len(coeffs)
    return {tuple(1 if t == i else 0 for t in range(n)): c % P for i, c in enumerate(coeffs) if c % P}


def power(poly, k, n):
    out = {tuple([0] * n): 1}
    for _ in range(k):
        out = NP.poly_mul(out, poly)
    return out


def perm_order(pstr):
    pi = tuple(int(x) for x in pstr.strip('()').split(','))
    k, cur = 1, list(pi)
    while cur != list(range(6)):
        cur = [pi[c] for c in cur]
        k += 1
    return k


def lemmaV_forms(classes, L, omega, kmax=2):
    """Lemma V at omega: for single-orbit classes, sums over first-order sub-classes of L(xi)^k."""
    out = []
    n = len(omega)
    for ci in classes:
        if not ci['single_orbit']:
            continue
        groups = {}
        for name in ci['labels']:
            r = sum(a * b for a, b in zip(L[name], omega)) % P
            groups.setdefault(r, []).append(name)
        if len(groups) == 1:
            continue          # no split: the sub-class is the whole class (already in the ring)
        for r, names in groups.items():
            for k in range(1, min(kmax, len(names)) + 1):
                f = {}
                for nme in names:
                    f = NP.poly_add(f, power(lin_poly(L[nme]), k, n))
                if f:
                    out.append(f)
    return out


def ser_from_poly(ctx, poly, subs):
    """evaluate poly at (subs[0], ..., subs[n-1]) (Ser objects)."""
    out = ctx.zero()
    for m, a in poly.items():
        term = ctx.const(a)
        for i, e in enumerate(m):
            for _ in range(e):
                term = term * subs[i]
        out = out + term
    return out


def second_level(forms, omega, Hmats, D2=4, extra_xi=()):
    """forms are shifted to omega + xi; extra_xi are functions of xi already (Lemma V forms at omega)."""
    n = len(omega)
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    # fixed subspace of H and the complement (image of 1 - Reynolds)
    Rey = [[sum(M[i][j] for M in Hmats) * pow(len(Hmats), -1, P) % P for j in range(n)] for i in range(n)]
    Vp = la.nullspace([[(Hmats[k][i][j] - I[i][j]) % P for j in range(n)] for k in range(len(Hmats)) for i in range(n)], n, P)
    comp = [[(I[i][j] - Rey[i][j]) % P for j in range(n)] for i in range(n)]
    Rc, piv = la.rref([[comp[i][j] for i in range(n)] for j in range(n)], P)   # column space via transpose rref
    Vm = Rc
    assert len(Vp) + len(Vm) == n
    C = [[(Vp + Vm)[j][i] for j in range(n)] for i in range(n)]
    dp, dm = len(Vp), len(Vm)
    Cinv = la.inverse(C, P)
    Hy = [la.matmul(la.matmul(Cinv, M, P), C, P) for M in Hmats]
    for M in Hy:
        assert all(M[i][j] == 0 for i in range(dp) for j in range(dp, n)) and all(M[i][j] == 0 for i in range(dp, n) for j in range(dp))
    Hv = [[row[dp:] for row in M[dp:]] for M in Hy]
    shifted = []
    for f in forms:
        g = NP.affine_shift(f, omega, maxdeg=D2)
        g = {m: a for m, a in g.items() if sum(m) > 0}
        shifted.append(NP.linear_subst(g, C))
    for f in extra_xi:
        shifted.append(NP.linear_subst({m: c for m, c in f.items() if sum(m) > 0}, C))
    e0 = tuple(1 if t == 0 else 0 for t in range(n))
    lincoef = [g.get(e0, 0) for g in shifted]
    assert dp == 1
    k = next(i for i, c in enumerate(lincoef) if c)
    ctx = S.Ctx(dm, D2, P)
    v = [ctx.var(i) for i in range(dm)]
    phi = shifted[k]
    ic = pow(lincoef[k], -1, P)
    delta = ctx.zero()
    for it in range(D2 + 2):
        val = ser_from_poly(ctx, phi, [delta] + v)
        if all(a == 0 for a in val.c):
            break
        delta = delta - val.scale(ic)
    else:
        raise RuntimeError('second-level slice did not converge')
    restr = [ser_from_poly(ctx, g, [delta] + v) for i, g in enumerate(shifted) if i != k]
    lin_ok = all(all(a == 0 for a in r.vec(1)) for r in restr)
    Jd = {d: [r.vec(d) for r in restr] for d in range(1, D2 + 1)}
    invd = {d: len(IV.invariant_basis(Hv, dm, d)) for d in range(1, D2 + 1)}
    gr = {}
    gr[2], _ = la.rref(Jd[2], P)
    K2 = la.left_kernel(Jd[2], P)
    rows3 = [la.combine(kk, Jd[3], P) for kk in K2]
    gr[3], _ = la.rref(rows3, P) if rows3 else ([], [])
    cert3 = len(gr[2]) == invd[2]
    out = dict(H_order=len(Hmats), fixed_dim=dp, transversal_dim=dm, slice_form=k, linear_parts_zero=lin_ok,
               invariant_dims=invd, gr2_dim=len(gr[2]), gr3_dim=len(gr[3]), degree3_certified=cert3)
    forms2 = [IV.from_vec(r, IV.monos(dm, 2)) for r in gr[2]]
    forms3 = [IV.from_vec(r, IV.monos(dm, 3)) for r in gr[3]] if cert3 else []
    if D2 >= 4:
        J23 = [a + b for a, b in zip(Jd[2], Jd[3])]
        K23 = la.left_kernel(J23, P)
        rows4 = [la.combine(kk, Jd[4], P) for kk in K23]
        prods = []
        ms4 = IV.monos(dm, 4)
        for i in range(len(forms2)):
            for j in range(i, len(forms2)):
                prods.append(IV.to_vec(NP.poly_mul(forms2[i], forms2[j]), ms4))
        gr[4], _ = la.rref(rows4 + prods, P)
        cert4 = cert3 and len(gr[3]) == invd[3]
        out.update(gr4_dim=len(gr[4]), products_rank=la.rank(prods, P) if prods else 0, degree4_certified=cert4)
    # enumeration with the certified forms of degrees 2 and 3 (and 4 if certified)
    use = forms2 + forms3
    if D2 >= 4 and out.get('degree4_certified'):
        use += [IV.from_vec(r, IV.monos(dm, 4)) for r in gr[4]]
    pts = NP.all_points(dm)
    cache = {}
    sig = np.stack([NP.eval_poly(f, pts, cache) for f in use], axis=1)
    nsig, _ = NP.count_signatures(sig)
    canon = NP.orbit_canonical(pts, Hv)
    norb = len(np.unique(canon))
    grads = np.stack([np.stack([NP.eval_poly(NP.deriv(f, i), pts, cache) for i in range(dm)], axis=1) for f in use], axis=1)
    rk = NP.batch_rank(grads)
    nz = np.any(pts != 0, axis=1)
    stab = NP.stabiliser_mask(pts, Hv)
    idm = [[1 if a == b else 0 for b in range(dm)] for a in range(dm)]
    id_bit = 1 << [i for i, M in enumerate(Hv) if M == idm][0]
    free_nz = nz & (stab == id_bit)
    out.update(forms_used=len(use), signatures=int(nsig), orbits=int(norb), c1=bool(nsig == norb),
               all_nonzero_free=bool(np.all(free_nz == nz)), min_jacobian_rank_nonzero=int(rk[nz].min()),
               c2=bool(np.all(rk[nz] == dm) and np.all(free_nz == nz)))
    return out


def run(r, jets_file='', row='70301', no_pi56=False, no_lemmaV=False, no_gr4=False):
    """Decide Lemma C at the row from its jets record r (dict); returns the result dictionary."""
    class _A:
        pass
    a = _A()
    a.jets, a.row, a.no_pi56, a.no_lemmaV, a.no_gr4 = jets_file, row, no_pi56, no_lemmaV, no_gr4
    t0 = time.time()
    A = {g: [[modp(v) for v in row] for row in M] for g, M in r['action_on_w'].items()}
    gnames = sorted(A)
    mats = [A[g] for g in gnames]
    ms = {d: [tuple(m) for m in r['monomials'][str(d)]] for d in (1, 2, 3, 4)}
    gr = {d: [IV.from_vec(v, ms[d]) for v in r['gr'][str(d)]] for d in (2, 3, 4)}
    L = r['L_mod17']
    classes = r['classes']
    res = dict(program='lf_b70301.py', jets_file=a.jets, row=a.row, variant=dict(no_pi56=a.no_pi56, no_lemmaV=a.no_lemmaV, no_gr4=a.no_gr4),
               console_window_zero=(ctypes.windll.kernel32.GetConsoleWindow() == 0))
    res['gr_dims'] = {d: len(gr[d]) for d in gr}
    res['inv_dims'] = r['invariant_dims']
    res['gr_complete'] = r['gr_complete']
    # pi forms of single-orbit classes and their consistency with the gr spaces
    pis = {}
    for ci in classes:
        if not ci['single_orbit']:
            continue
        for k in range(2, 7):
            f = {}
            for name in ci['labels']:
                f = NP.poly_add(f, power(lin_poly(L[name]), k, 5))
            pis[(ci['list'], ci['residue'], k)] = f
    consist = {}
    for (lst, resid, k), f in pis.items():
        if k <= 4 and f:
            basis = [IV.to_vec(g, IV.monos(5, k)) for g in gr[k]]
            consist['%s/%s/%d' % (lst, resid, k)] = la.span_contains(basis, IV.to_vec(f, IV.monos(5, k)), P)
    res['pi_in_gr_consistency'] = consist
    res['pi_consistent'] = all(consist.values())
    forms_cert = gr[2] + gr[3] + ([] if a.no_gr4 else gr[4])
    pi56 = [] if a.no_pi56 else [f for (lst, resid, k), f in sorted(pis.items()) if k in (5, 6) and f]
    res['pi56_count'] = len(pi56)
    res['pi56_classes'] = sorted({'%s/%s' % (lst, resid) for (lst, resid, k), f in pis.items() if k in (5, 6) and f})
    allforms = forms_cert + pi56
    res['all_invariant'] = all(IV.is_invariant(f, mats) for f in allforms)
    # (C1)
    pts = NP.all_points(5)
    cache = {}
    sig = np.stack([NP.eval_poly(f, pts, cache) for f in forms_cert], axis=1)
    n_cert, _ = NP.count_signatures(sig)
    sig2 = np.concatenate([sig, np.stack([NP.eval_poly(f, pts, cache) for f in pi56], axis=1)], axis=1) if pi56 else sig
    n_all, inv_all = NP.count_signatures(sig2)
    canon = NP.orbit_canonical(pts, mats)
    norb = len(np.unique(canon))
    res['C1'] = dict(orbits=int(norb), signatures_degree_le4=int(n_cert), signatures_with_pi56=int(n_all),
                     holds_degree_le4=bool(n_cert == norb), holds_with_pi56=bool(n_all == norb))
    del sig, sig2
    # stabilisers
    mask = NP.stabiliser_mask(pts, mats)
    ident = gnames.index(str(tuple(range(6))))
    free = mask == (1 << ident)
    # (C2) free directions: Jacobian of all forms
    gradpolys = [[NP.deriv(f, i) for i in range(5)] for f in allforms]
    idx_free = np.nonzero(free)[0]
    deficient = []
    minrank = 5
    for st in range(0, len(idx_free), 100000):
        ids = idx_free[st: st + 100000]
        sub = pts[ids]
        c2 = {}
        g = np.stack([np.stack([NP.eval_poly(gp[i], sub, c2) for i in range(5)], axis=1) for gp in gradpolys], axis=1)
        rk = NP.batch_rank(g)
        minrank = min(minrank, int(rk.min()))
        deficient += [int(x) for x in ids[rk < 5]]
    res['C2_free'] = dict(free_points=int(free.sum()), min_rank_forms_only=minrank, deficient_points=len(deficient))
    # repair deficient points with Lemma V (exact bins only)
    repaired, still = 0, []
    for ix in deficient:
        omega = [int(v) for v in pts[ix]]
        extra = [] if a.no_lemmaV else lemmaV_forms(classes, L, omega, kmax=1)
        rows = [[NP.eval_at(gp[i], omega) for i in range(5)] for gp in gradpolys]
        for f in extra:
            rows.append([f.get(tuple(1 if t == i else 0 for t in range(5)), 0) for i in range(5)])
        if la.rank(rows, P) == 5:
            repaired += 1
        else:
            still.append(omega)
    res['C2_free'].update(repaired_by_lemmaV=repaired, unrepaired=len(still), unrepaired_examples=still[:10],
                          holds=bool(len(still) == 0))
    # non-free strata: one representative per projective point (first nonzero coordinate 1); the test at
    # c*omega is the test at omega after xi -> xi/c (homogeneous forms, sub-classes scale with c)
    nonfree = np.nonzero((~free) & np.any(pts != 0, axis=1))[0]
    strata = {}
    cot_cache = {}
    for ix in nonfree:
        omega = [int(v) for v in pts[ix]]
        Hb = int(mask[ix])
        H = [gnames[k] for k in range(len(gnames)) if Hb >> k & 1]
        key = str(tuple(H))
        stt = strata.setdefault(key, dict(H=H, order=len(H), points=0, reps=0, lemmaS_pass=0, ranks=set(),
                                          need=None, failing=[]))
        stt['points'] += 1
        first = next(v for v in omega if v)
        if first != 1:
            continue
        stt['reps'] += 1
        N = len(H)
        if key not in cot_cache:
            cot_cache[key] = IV.cotangent_data([A[g] for g in H], 5, N)
        funcs = []
        for f in allforms:
            g = NP.affine_shift(f, omega, maxdeg=N)
            funcs.append({m: c for m, c in g.items() if sum(m) > 0})
        funcs += [] if a.no_lemmaV else lemmaV_forms(classes, L, omega, kmax=N)
        rk, need = IV.cotangent_rank(funcs, cot_cache[key], N)
        stt['need'] = need
        stt['lemmaS_pass'] += int(rk == need)
        stt['ranks'].add(rk)
        if rk != need:
            stt['failing'].append(omega)
    res['strata'] = {k: dict(H=v['H'], order=v['order'], points=v['points'], projective_reps=v['reps'],
                             lemmaS_pass=v['lemmaS_pass'], cotangent_ranks=sorted(v['ranks']), needed=v['need'],
                             failing=v['failing']) for k, v in strata.items()}
    # second level at every failing representative (expected: the order-three line)
    sec = {}
    for k, v in strata.items():
        for omega in v['failing']:
            lv = [] if a.no_lemmaV else lemmaV_forms(classes, L, omega, kmax=4)
            try:
                out2 = second_level(allforms, omega, [A[g] for g in v['H']], D2=4, extra_xi=lv)
            except AssertionError:
                out2 = dict(c1=False, c2=False, not_attempted='second level implemented for a one-dimensional fixed space only')
            out2['lemmaV_forms_added'] = len(lv)
            sec[k + ' @ ' + str(omega)] = out2
    res['second_level'] = sec
    ok_strata = all(v['lemmaS_pass'] == v['reps'] or
                    all(sec.get(k + ' @ ' + str(om), {}).get('c1') and sec.get(k + ' @ ' + str(om), {}).get('c2')
                        for om in v['failing'])
                    for k, v in strata.items())
    res['strata_ok'] = bool(ok_strata)
    res['decided'] = bool(res['C1']['holds_with_pi56'] and res['C2_free']['holds'] and ok_strata
                          and res['pi_consistent'] and res['all_invariant'])
    res['seconds'] = round(time.time() - t0, 1)
    return res


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--jets', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--row', default='70301')
    ap.add_argument('--no-pi56', action='store_true', help='variant: drop the degree-5 and degree-6 pi forms')
    ap.add_argument('--no-lemmaV', action='store_true', help='variant: drop all Lemma V forms')
    ap.add_argument('--no-gr4', action='store_true', help='variant: drop the certified degree-4 forms')
    a = ap.parse_args()
    r = json.loads(Path(a.jets).read_text(encoding='utf-8'))['rows'][a.row]
    res = run(r, a.jets, a.row, a.no_pi56, a.no_lemmaV, a.no_gr4)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1, default=lambda o: sorted(o) if isinstance(o, set) else str(o)) + '\n',
                           encoding='utf-8')
    print('wrote', a.out, 'decided', res['decided'])


if __name__ == '__main__':
    main()
