"""Opus R231: exhaustive Lemma C checks mod 17 from own forms (own code).

Usage: python -I -B op_enum.py JETS.json LEMMA.json ROW VARIANT OUT.json
VARIANT: full (certified forms), cubic (degree <= 3 only), nomerged (forms without merged-class generators)
Checks: invariance; (C1) value vectors vs orbits on F_17^5 (canonical representatives and Burnside);
(C2) Jacobian rank 5 at every free projective point; Lemma S (cotangent of F_17[[xi]]^H) at every non-free nonzero
point; at failing points the second level (slice solved mod 17 through degree 4, second-level gr spaces from the
restricted rescaled certified forms only, enumeration of F_17^4, Jacobian rank 4), for two different slice functions.
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from op_f17 import (P, inv, rref, rank, left_kernel, monomials, pvec, vec2p, padd, pscale, pmul, ppow, plin_sub,
                    pshift, phomog, pdiff, peval, invariant_basis, in_span)

INVT = np.array([0] + [pow(a, P - 2, P) for a in range(1, P)], dtype=np.int64)


def forms_from(lst):
    return [(k, {tuple(m): c % P for m, c in poly}) for k, poly in lst]


def eval_polys(polys, X):
    """X: (n, N) int64 array of coordinates mod P. Returns (len(polys), N) int64 mod P."""
    n, N = X.shape
    mons = sorted({m for f in polys for m in f})
    maxe = max((max(m) for m in mons), default=0)
    pw = {}
    for i in range(n):
        pw[(i, 0)] = np.ones(N, dtype=np.int64)
        for k in range(1, maxe + 1):
            pw[(i, k)] = (pw[(i, k - 1)] * X[i]) % P
    out = np.zeros((len(polys), N), dtype=np.int64)
    for m in mons:
        arr = np.ones(N, dtype=np.int64)
        for i, e in enumerate(m):
            if e:
                arr = (arr * pw[(i, e)]) % P
        for j, f in enumerate(polys):
            c = f.get(m, 0)
            if c:
                out[j] += c * arr
    return out % P


def batched_rank(J):
    """J: (N, m, n) int64 mod P -> ranks (N,)."""
    J = J.copy() % P
    N, m, n = J.shape
    rk = np.zeros(N, dtype=np.int64)
    used = np.zeros((N, m), dtype=bool)
    ar = np.arange(N)
    for c in range(n):
        col = J[:, :, c]
        cand = (col != 0) & ~used
        has = cand.any(axis=1)
        piv = np.argmax(cand, axis=1)
        prow = J[ar, piv, :]
        pval = prow[:, c]
        f = (col * INVT[pval][:, None]) % P
        f[ar, piv] = 0
        f[~has] = 0
        J = (J - f[:, :, None] * prow[:, None, :]) % P
        used[ar[has], piv[has]] = True
        rk += has
    return rk


def all_points(n):
    N = P ** n
    idx = np.arange(N, dtype=np.int64)
    X = np.zeros((n, N), dtype=np.int64)
    for i in range(n):
        X[i] = (idx // P ** i) % P
    return X


def proj_points(n):
    X = all_points(n)
    nz = X != 0
    first = np.argmax(nz, axis=0)
    anynz = nz.any(axis=0)
    val = X[first, np.arange(X.shape[1])]
    keep = anynz & (val == 1)
    return X[:, keep]


def apply(A, X):
    return (np.array(A, dtype=np.int64) @ X) % P


def codes(X):
    n = X.shape[0]
    w = np.array([P ** i for i in range(n)], dtype=np.int64)
    return (w[:, None] * X).sum(axis=0)


def value_keys(V):
    """V: (k, N) values mod P -> (N, ceil(k/11)) int64 keys."""
    k, N = V.shape
    keys = []
    for s in range(0, k, 11):
        blk = V[s:s + 11]
        w = np.array([P ** i for i in range(blk.shape[0])], dtype=np.int64)
        keys.append((w[:, None] * blk).sum(axis=0))
    return np.stack(keys, axis=1)


def c1_check(forms, mats, n):
    X = all_points(n)
    V = eval_polys([f for _, f in forms], X)
    keys = value_keys(V)
    canon = codes(X)
    fixed = []
    for A in mats:
        Y = apply(A, X)
        canon = np.minimum(canon, codes(Y))
        fixed.append(int((Y == X).all(axis=0).sum()))
    norb = len(np.unique(canon))
    nval = len(np.unique(keys, axis=0))
    pairs = len(np.unique(np.concatenate([canon[:, None], keys], axis=1), axis=0))
    burnside = sum(fixed) // len(mats)
    return {'points': int(X.shape[1]), 'orbits_canonical': norb, 'orbits_burnside': burnside,
            'burnside_exact_division': sum(fixed) % len(mats) == 0, 'fixed_counts': fixed,
            'value_vectors': nval, 'orbit_value_pairs': pairs,
            'separates': (nval == norb == pairs)}


def jac_polys(forms, n):
    return [[pdiff(f, j) for j in range(n)] for _, f in forms]


def jac_ranks(forms, X, n):
    jp = jac_polys(forms, n)
    flat = [jp[i][j] for i in range(len(jp)) for j in range(n)]
    E = eval_polys(flat, X)  # (len*n, N)
    J = E.reshape(len(jp), n, X.shape[1]).transpose(2, 0, 1)
    return batched_rank(J)


def stabiliser_mask(mats, X):
    return [(apply(A, X) == X).all(axis=0) for A in mats]


# ---------------- invariant theory of a subgroup H on polynomials ----------------
class InvRing:
    def __init__(self, mats, n, maxd):
        self.mats, self.n = mats, n
        self.inv = {}
        self.mons = {}
        for d in range(1, maxd + 1):
            b, m = invariant_basis(mats, n, d)
            self.inv[d], self.mons[d] = b, m
        self.dec = {1: []}
        for d in range(2, maxd + 1):
            prods = []
            for a in range(1, d):
                bdeg = d - a
                if a > bdeg:
                    break
                for u in self.inv[a]:
                    for v in self.inv[bdeg]:
                        prods.append(pvec(pmul(vec2p(u, self.mons[a]), vec2p(v, self.mons[bdeg])), self.mons[d]))
            self.dec[d] = rref(prods, len(self.mons[d]))[0] if prods else []
        self.cot = {d: len(self.inv[d]) - len(self.dec[d]) for d in range(1, maxd + 1)}

    def normal_form(self, vec, d):
        red = self.dec[d]  # already in reduced row echelon form
        v = [x % P for x in vec]
        for r in red:
            c = next(i for i, x in enumerate(r) if x)
            if v[c]:
                f = v[c]
                v = [(a - f * b) % P for a, b in zip(v, r)]
        return v

    def image_rank(self, polys, maxd):
        rows = []
        for g in polys:
            row = []
            for d in range(1, maxd + 1):
                row += self.normal_form(pvec(phomog(g, d), self.mons[d]), d)
            rows.append(row)
        return rank(rows)


def shifted(forms, omega):
    out = []
    for _, f in forms:
        g = pshift(f, omega)
        c0 = g.get(tuple([0] * len(omega)), 0)
        if c0:
            g = padd(g, {tuple([0] * len(omega)): c0}, -1)
        out.append(g)
    return out


def trunc(f, d):
    return {k: v for k, v in f.items() if sum(k) <= d}


def second_level(gs, Hmats, fixed_idx, comp_idx, slice_coeffs, maxd=4):
    """gs: shifted polys in xi (5 vars). Slice function S = sum c_i g_i normalised to linear part xi_f.
    Returns second-level forms data."""
    n = len(fixed_idx) + len(comp_idx)
    assert len(fixed_idx) == 1
    f0 = fixed_idx[0]
    S = {}
    for c, g in zip(slice_coeffs, gs):
        if c % P:
            S = padd(S, g, c)
    e_f = tuple(int(i == f0) for i in range(n))
    lin = {k: v for k, v in S.items() if sum(k) == 1}
    assert set(lin) == {e_f}, ('slice function linear part', lin)
    S = pscale(S, inv(lin[e_f]))
    # solve S(phi(eta), eta) = 0, phi in eta (comp vars), phi(0)=0
    rest = padd(S, {e_f: 1}, -1)  # S = xi_f + rest
    phi = {}
    for _ in range(maxd + 1):
        # substitute xi_f = phi into rest
        sub = substitute_fixed(rest, f0, phi, n, maxd)
        phi = pscale(sub, -1)
    check = substitute_fixed(S, f0, phi, n, maxd)
    assert not trunc(check, maxd), 'slice not solved'
    restricted = []
    for g in gs:
        h = trunc(substitute_fixed(g, f0, phi, n, maxd), maxd)
        c0 = h.get(tuple([0] * n), 0)
        if c0:
            h = padd(h, {tuple([0] * n): c0}, -1)
        restricted.append(h)
    # project to comp coordinates (fixed var absent now)
    def proj(h):
        out = {}
        for k, v in h.items():
            assert k[f0] == 0
            out[tuple(k[i] for i in comp_idx)] = v
        return out
    R = [proj(h) for h in restricted]
    m = len(comp_idx)
    lin_zero = all(not phomog(h, 1) for h in R)
    mons = {d: monomials(m, d) for d in (2, 3, 4)}
    J2 = [pvec(phomog(h, 2), mons[2]) for h in R]
    J3 = [pvec(phomog(h, 3), mons[3]) for h in R]
    J4 = [pvec(phomog(h, 4), mons[4]) for h in R]
    gr2 = rref(J2, len(mons[2]))[0]
    K2 = left_kernel(J2)
    g3 = [[sum(c[i] * J3[i][j] for i in range(len(R))) % P for j in range(len(mons[3]))] for c in K2]
    gr3 = rref(g3, len(mons[3]))[0] if g3 else []
    Hc = [[[A[i][j] for j in comp_idx] for i in comp_idx] for A in Hmats]
    invd = {d: len(invariant_basis(Hc, m, d)[0]) for d in (2, 3, 4)}
    forms2 = [(2, vec2p(v, mons[2])) for v in gr2]
    legit3 = (len(gr2) == invd[2])
    if legit3:
        forms2 += [(3, vec2p(v, mons[3])) for v in gr3]
    return {'slice_phi_terms': len(phi), 'slice_phi_zero_mod17': (len(phi) == 0), 'linear_parts_zero': lin_zero,
            'inv_dims': invd, 'gr2': len(gr2), 'gr3': len(gr3), 'gr3_legitimate': legit3,
            'forms': forms2, 'Hc': Hc}


def substitute_fixed(g, f0, phi, n, maxd):
    """g(xi with xi_f0 -> phi(eta))."""
    out = {}
    cache = {0: {tuple([0] * n): 1}}
    for k, v in g.items():
        e = k[f0]
        if sum(k) - e > maxd:
            continue
        if e not in cache:
            cache[e] = trunc(ppow(phi, e, n, maxd), maxd) if phi else {}
        rest = list(k)
        rest[f0] = 0
        term = pmul({tuple(rest): v}, cache[e], maxd)
        out = padd(out, term)
    return out


def second_level_checks(sl):
    forms = sl['forms']
    m = len(sl['Hc'][0])
    c1 = c1_check(forms, sl['Hc'], m)
    X = all_points(m)
    nz = (X != 0).any(axis=0)
    Xn = X[:, nz]
    stabs = stabiliser_mask(sl['Hc'], Xn)
    nfix = sum(int(s.sum()) for s in stabs)  # identity counted for all
    free_all = (nfix == Xn.shape[1])
    rk = jac_ranks(forms, Xn, m)
    return {'C1': c1, 'all_nonzero_free': bool(free_all), 'jac_min_rank': int(rk.min()),
            'jac_full_everywhere': bool((rk == m).all()), 'points': int(Xn.shape[1])}


def main():
    jets_path, lemma_path, row, variant, out_path = sys.argv[1:6]
    t0 = time.time()
    J = json.load(open(jets_path))['rows'][row]
    L = json.load(open(lemma_path))['rows'][row]
    mats = list(J['A_w_mod17'].values())
    names = list(J['A_w_mod17'].keys())
    n = 5
    if variant == 'full':
        forms = forms_from(L['forms'])
    elif variant == 'cubic':
        forms = [f for f in forms_from(L['forms']) if f[0] <= 3]
    elif variant == 'nomerged':
        forms = forms_from(L['forms_no_merged'])
    elif variant == 'prodonly':
        # degree <= 3 certified forms plus products of the certified quadrics (no certified non-product quartic)
        base = [f for f in forms_from(L['forms']) if f[0] <= 3]
        q = [f for k, f in base if k == 2]
        mons4 = monomials(n, 4)
        prods = [pvec(pmul(q[i], q[j]), mons4) for i in range(len(q)) for j in range(i, len(q))]
        forms = base + [(4, vec2p(v, mons4)) for v in rref(prods, len(mons4))[0]]
    elif variant.startswith('drop:'):
        # mutation control: drop the listed indices of the certified list
        idx = {int(t) for t in variant[5:].split(',')}
        forms = [f for i, f in enumerate(forms_from(L['forms'])) if i not in idx]
    else:
        raise SystemExit('unknown variant')
    out = {'row': row, 'variant': variant, 'n_forms': len(forms), 'degrees': [k for k, _ in forms]}
    # invariance
    out['forms_invariant'] = all(plin_sub(f, A) == f for _, f in forms for A in mats)
    out['C1'] = c1_check(forms, mats, n)
    print('C1', out['C1'], round(time.time() - t0, 1), flush=True)
    # stabilisers of all nonzero points
    X = all_points(n)
    nz = (X != 0).any(axis=0)
    masks = stabiliser_mask(mats, X)
    ident = [i for i, A in enumerate(mats) if A == [[int(i == j) for j in range(n)] for i in range(n)]][0]
    stab_size = sum(m.astype(np.int64) for m in masks)
    free = nz & (stab_size == 1)
    out['free_points'] = int(free.sum())
    # Jacobian at free projective points (rank is scale invariant for homogeneous forms)
    Xp = proj_points(n)
    mp = stabiliser_mask(mats, Xp)
    sp = sum(m.astype(np.int64) for m in mp)
    Xf = Xp[:, sp == 1]
    rk = jac_ranks(forms, Xf, n)
    out['free_projective_points'] = int(Xf.shape[1])
    out['free_jac_rank_hist'] = {int(r): int((rk == r).sum()) for r in np.unique(rk)}
    print('free', out['free_points'], out['free_jac_rank_hist'], round(time.time() - t0, 1), flush=True)
    # non-free nonzero points: Lemma S
    nonfree_idx = np.where(nz & (stab_size > 1))[0]
    strata = {}
    inv_cache = {}
    fails = []
    for k in nonfree_idx:
        omega = [int(X[i, k]) for i in range(n)]
        H = tuple(sorted(i for i in range(len(mats)) if masks[i][k]))
        if H not in inv_cache:
            maxd = len(H)
            inv_cache[H] = InvRing([mats[i] for i in H], n, maxd + 1)
        IR = inv_cache[H]
        gs = shifted(forms, omega)
        r = IR.image_rank(gs, len(H))
        cot = sum(IR.cot[d] for d in range(1, len(H) + 1))
        key = '|'.join(names[i] for i in H)
        st = strata.setdefault(key, {'points': 0, 'cotangent_dims': [IR.cot[d] for d in sorted(IR.cot)],
                                     'image_rank_hist': {}})
        st['points'] += 1
        st['image_rank_hist'][str(r) + '/' + str(cot)] = st['image_rank_hist'].get(str(r) + '/' + str(cot), 0) + 1
        if r < cot:
            fails.append((omega, H))
    out['strata'] = strata
    print('strata', strata, round(time.time() - t0, 1), flush=True)
    # second level at failing points
    sec = []
    for omega, H in fails:
        Hm = [mats[i] for i in H]
        fixed_idx = [i for i in range(n) if all(A[i][i] == 1 and all(A[i][j] == 0 and A[j][i] == 0 for j in range(n) if j != i)
                                                 for A in Hm)]
        comp_idx = [i for i in range(n) if i not in fixed_idx]
        gs = shifted(forms, omega)
        # slice function choice 1: a quadric whose image has linear part only on the fixed coordinate
        f0 = fixed_idx[0] if len(fixed_idx) == 1 else None
        res_pt = {'omega': omega, 'H': [names[i] for i in H], 'fixed_coords': fixed_idx}
        if f0 is None:
            res_pt['error'] = 'fixed space not one coordinate axis'
            sec.append(res_pt)
            continue
        e_f = tuple(int(i == f0) for i in range(n))
        lin_forms = [i for i, g in enumerate(gs) if g.get(e_f, 0)]
        if not lin_forms:
            res_pt['error'] = 'no form with a unit linear coefficient on the fixed line'
            sec.append(res_pt)
            continue
        choices = {}
        # choice A: first form with a linear term (lowest degree)
        cA = [0] * len(gs)
        cA[lin_forms[0]] = 1
        choices['A_first'] = cA
        # choice B: choice A plus every form without a linear term (a slice that moves with eta mod 17)
        cB = [1 if (i == lin_forms[0] or i not in lin_forms) else 0 for i in range(len(gs))]
        choices['B_sum'] = cB
        for cname, coeffs in choices.items():
            sl = second_level(gs, Hm, fixed_idx, comp_idx, coeffs)
            chk = second_level_checks(sl)
            res_pt[cname] = {k: v for k, v in sl.items() if k not in ('forms', 'Hc')}
            res_pt[cname].update(chk)
        sec.append(res_pt)
        print('second level', omega, {c: (res_pt[c]['gr2'], res_pt[c]['gr3'], res_pt[c]['C1']['separates'],
                                          res_pt[c]['jac_full_everywhere']) for c in choices}, round(time.time() - t0, 1),
              flush=True)
    out['second_level'] = sec
    out['decided'] = bool(out['forms_invariant'] and out['C1']['separates'] and
                          list(out['free_jac_rank_hist'].keys()) == [n] and
                          all('error' not in pt and pt[c]['C1']['separates'] and pt[c]['jac_full_everywhere']
                              and pt[c]['all_nonzero_free'] and pt[c]['linear_parts_zero']
                              for pt in sec for c in ('A_first', 'B_sum')))
    out['seconds'] = round(time.time() - t0, 1)
    with open(out_path, 'w', newline='\n') as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    print('decided', out['decided'], out['seconds'], flush=True)


if __name__ == '__main__':
    main()
