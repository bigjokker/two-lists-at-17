"""L-Fable R230 (four cases): the common lemma for the three order-four rows (own code).

Reads the frozen jets file written by lf_jets.py and checks, for each of B45136, B58580, B70006:
  (L0) structure: G is a Klein four group acting on the adapted w-coordinates by scalars on the
       blocks X (2), Y (2), Z (1), through three distinct nontrivial characters; s = the element
       that is -1 on X and Y and +1 on Z exists (the antipodal involution);
  (L1) gr_2 = all 7 invariant quadrics (complete);
  (L2) gr_3 is the 3-dimensional space Z * U(X, Y) with U a space of bilinear forms whose
       annihilator tensor M (in X (x) Y) has rank 2.
(L0)-(L2) are the hypotheses of the hand lemma in PROOF.md section 3. As machine controls of that
hand lemma (not needed for the proof) the program also enumerates T'(F_17) = F_17^5:
  (C1) the 10 forms separate the G-orbits (number of value vectors = number of orbits);
  (C2) Jacobian rank 5 at every free direction; Lemma S (cotangent rank 8) at every direction
       fixed by a non-antipodal involution; at the antipodal directions the cotangent rank is
       9 of 10 (Lemma S fails, as Lemma M forces) and the second level is checked: the nine
       second-level quadrics separate +-pairs on F_17^4, have Jacobian rank 4 at every nonzero
       point, and their annihilator in Sym^2 has rank 4.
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

P = 17


def modp(s):
    q = Fraction(s)
    return (q.numerator * pow(q.denominator, -1, P)) % P


def cotangent_rank_involution(forms, omega, A):
    """Lemma S test at omega for H = <h> of order 2 acting by A (5x5 mod 17)."""
    n = len(omega)
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    Vp = la.nullspace([[(A[i][j] - I[i][j]) % P for j in range(n)] for i in range(n)], n, P)
    Vm = la.nullspace([[(A[i][j] + I[i][j]) % P for j in range(n)] for i in range(n)], n, P)
    assert len(Vp) + len(Vm) == n
    C = [[(Vp + Vm)[j][i] for j in range(n)] for i in range(n)]   # xi_i = sum_j C[i][j] y_j
    dp, dm = len(Vp), len(Vm)
    rows = []
    sanity = True
    for f in forms:
        g = NP.affine_shift(f, omega)
        g = NP.linear_subst(g, C)
        lin = [g.get(tuple(1 if t == j else 0 for t in range(n)), 0) for j in range(n)]
        if any(lin[j] for j in range(dp, n)):
            sanity = False
        quad = []
        for a in range(dp, n):
            for b in range(a, n):
                m = [0] * n
                m[a] += 1
                m[b] += 1
                quad.append(g.get(tuple(m), 0))
        for a in range(dp):
            for b in range(dp, n):
                m = [0] * n
                m[a] += 1
                m[b] += 1
                if g.get(tuple(m), 0):
                    sanity = False
        rows.append(lin[:dp] + quad)
    need = dp + dm * (dm + 1) // 2
    return la.rank(rows, P), need, sanity, dp, dm


def second_level(forms, omega, A_s):
    """second level at an antipodal direction omega (H = <s>, V+ = 1-dim)."""
    n = len(omega)
    I = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    Vp = la.nullspace([[(A_s[i][j] - I[i][j]) % P for j in range(n)] for i in range(n)], n, P)
    Vm = la.nullspace([[(A_s[i][j] + I[i][j]) % P for j in range(n)] for i in range(n)], n, P)
    assert len(Vp) == 1 and len(Vm) == 4
    C = [[(Vp + Vm)[j][i] for j in range(n)] for i in range(n)]
    shifted = [NP.linear_subst(NP.affine_shift(f, omega), C) for f in forms]
    # slice function: a form with nonzero linear coefficient on y_0 (the V+ coordinate)
    e0 = tuple(1 if t == 0 else 0 for t in range(n))
    lincoef = [g.get(e0, 0) for g in shifted]
    k = next(i for i, c in enumerate(lincoef) if c)
    phi = shifted[k]
    c = lincoef[k]
    ic = pow(c, -1, P)
    def quad_v(g):
        return {m: a for m, a in g.items() if sum(m) == 2 and m[0] == 0}
    Qphi = quad_v(phi)
    q2 = []
    for i, g in enumerate(shifted):
        if i == k:
            continue
        # degree-2 part on the slice y0 = -(Qphi)/c + ...: Q_g - (lin_g / c) Qphi
        Qg = NP.poly_add(quad_v(g), Qphi, (-lincoef[i] * ic) % P)
        # drop the y0 variable (all monomials have m[0] == 0)
        q2.append({m[1:]: a for m, a in Qg.items()})
    mons = [(a, b) for a in range(4) for b in range(a, 4)]
    def vec(qp):
        out = []
        for a, b in mons:
            m = [0] * 4
            m[a] += 1
            m[b] += 1
            out.append(qp.get(tuple(m), 0))
        return out
    Qrows = [vec(q) for q in q2]
    Rq, _ = la.rref(Qrows, P)
    dim2 = len(Rq)
    # annihilator: symmetric S with sum_{a<=b} Q_ab S_ab' = 0, pairing <Q,S> = sum_a Q_aa S_aa + sum_{a<b} Q_ab S_ab
    ann = la.nullspace(Rq, len(mons), P)
    ann_rank = None
    if len(ann) == 1:
        S = [[0] * 4 for _ in range(4)]
        for (a, b), v in zip(mons, ann[0]):
            if a == b:
                S[a][a] = v
            else:
                # pairing coefficient of Q_ab is S_ab + S_ba = 2 S_ab
                S[a][b] = S[b][a] = (v * pow(2, -1, P)) % P
        ann_rank = la.rank(S, P)
    # enumeration on F_17^4: signatures vs +- orbits, Jacobian rank 4 at nonzero points
    polys = []
    for r in Rq:
        poly = {}
        for (a, b), v in zip(mons, r):
            if v:
                m = [0] * 4
                m[a] += 1
                m[b] += 1
                poly[tuple(m)] = v
        polys.append(poly)
    pts = NP.all_points(4)
    cache = {}
    sig = np.stack([NP.eval_poly(f, pts, cache) for f in polys], axis=1)
    nsig, _ = NP.count_signatures(sig)
    canon = NP.orbit_canonical(pts, [[[1 if i == j else 0 for j in range(4)] for i in range(4)],
                                     [[(P - 1) if i == j else 0 for j in range(4)] for i in range(4)]])
    norb = len(np.unique(canon))
    grads = np.stack([np.stack([NP.eval_poly(NP.deriv(f, i), pts, cache) for i in range(4)], axis=1) for f in polys], axis=1)
    rk = NP.batch_rank(grads)
    nonzero = np.any(pts != 0, axis=1)
    return dict(slice_form_index=k, second_level_quadric_dim=dim2, annihilator_dim=len(ann), annihilator_rank=ann_rank,
                signatures=int(nsig), pm_orbits=int(norb), c1_second_level=bool(nsig == norb),
                jacobian_rank4_all_nonzero=bool(np.all(rk[nonzero] == 4)),
                min_rank_nonzero=int(rk[nonzero].min()))


def analyse_row(r):
    t0 = time.time()
    out = dict(B=r['B'])
    A = {k: [[modp(v) for v in row] for row in M] for k, M in r['action_on_w'].items()}
    blocks = r['w_blocks']
    assert [len(b['indices']) for b in blocks] == [2, 2, 1]
    X, Y, Z = blocks[0]['indices'], blocks[1]['indices'], blocks[2]['indices'][0]
    # (L0) scalar action by characters
    chars = {}
    scalar = True
    for g, M in A.items():
        ch = []
        for bl in blocks:
            idx = bl['indices']
            c0 = M[idx[0]][idx[0]]
            ok = all(M[i][j] == (c0 if i == j else 0) for i in idx for j in range(5))
            scalar = scalar and ok and c0 in (1, P - 1)
            ch.append(1 if c0 == 1 else -1)
        chars[g] = ch
    nontriv = [tuple(chars[g][i] for g in sorted(chars)) for i in range(3)]
    distinct = len(set(nontriv)) == 3 and all(any(v == -1 for v in c) for c in nontriv)
    s_elems = [g for g, ch in chars.items() if ch == [-1, -1, 1]]
    out['L0'] = dict(scalar_block_action=scalar, three_distinct_nontrivial_characters=distinct,
                     antipodal_element=s_elems, characters=chars)
    L0 = scalar and distinct and len(s_elems) == 1
    # (L1)
    L1 = r['gr_dims']['2'] == 7 and r['invariant_dims']['2'] == 7 and r['gr_complete']['2']
    out['L1'] = dict(gr2=r['gr_dims']['2'], inv2=r['invariant_dims']['2'], complete=bool(L1))
    # (L2)
    mons3 = [tuple(m) for m in r['monomials']['3']]
    gr3 = r['gr']['3']
    allowed = {}
    for i in range(2):
        for j in range(2):
            m = [0] * 5
            m[X[i]] += 1
            m[Y[j]] += 1
            m[Z] += 1
            allowed[(i, j)] = tuple(m)
    support_ok = all(all(v == 0 or m in allowed.values() for m, v in zip(mons3, row)) for row in gr3)
    U = [[row[mons3.index(allowed[(i, j)])] for i in range(2) for j in range(2)] for row in gr3]
    M = la.nullspace(U, 4, P) if U else []
    Mrank = la.rank([[M[0][0], M[0][1]], [M[0][2], M[0][3]]], P) if len(M) == 1 else None
    L2 = len(gr3) == 3 and support_ok and len(M) == 1 and Mrank == 2
    out['L2'] = dict(gr3=len(gr3), support_in_ZXY=support_ok, U=U,
                     annihilator=M, annihilator_rank=Mrank, holds=bool(L2))
    out['hypotheses_hold'] = bool(L0 and L1 and L2)
    # ---- machine controls over F_17^5 ----
    mons2 = [tuple(m) for m in r['monomials']['2']]
    forms = [NP.poly_from_vec(v, mons2) for v in r['gr']['2']] + [NP.poly_from_vec(v, mons3) for v in gr3]
    mats = [A[g] for g in sorted(A)]
    pts = NP.all_points(5)
    cache = {}
    sig = np.stack([NP.eval_poly(f, pts, cache) for f in forms], axis=1)
    nsig, _ = NP.count_signatures(sig)
    canon = NP.orbit_canonical(pts, mats)
    norb = len(np.unique(canon))
    del sig
    out['C1'] = dict(signatures=int(nsig), orbits=int(norb), holds=bool(nsig == norb))
    mask = NP.stabiliser_mask(pts, mats)
    full = (1 << len(mats)) - 1
    ident_bit = [k for k, g in enumerate(sorted(A)) if g == str(tuple(range(6)))][0]
    free = mask == (1 << ident_bit)
    # Jacobian at free points, chunked
    gradpolys = [[NP.deriv(f, i) for i in range(5)] for f in forms]
    minrank = 5
    nfree = int(free.sum())
    idx_free = np.nonzero(free)[0]
    for st in range(0, len(idx_free), 200000):
        sub = pts[idx_free[st: st + 200000]]
        c2 = {}
        g = np.stack([np.stack([NP.eval_poly(gp[i], sub, c2) for i in range(5)], axis=1) for gp in gradpolys], axis=1)
        rk = NP.batch_rank(g)
        minrank = min(minrank, int(rk.min()))
    out['C2_free'] = dict(free_points=nfree, min_jacobian_rank=minrank, holds=bool(minrank == 5))
    # non-free nonzero points
    nonfree = np.nonzero((~free) & np.any(pts != 0, axis=1))[0]
    strata = {}
    s_name = s_elems[0] if s_elems else None
    for ix in nonfree:
        omega = [int(v) for v in pts[ix]]
        Hbits = int(mask[ix])
        H = [g for k, g in enumerate(sorted(A)) if Hbits >> k & 1]
        nonid = [g for g in H if g != str(tuple(range(6)))]
        assert len(nonid) == 1, 'unexpected stabiliser'
        h = nonid[0]
        rk, need, sanity, dp, dm = cotangent_rank_involution(forms, omega, A[h])
        st = strata.setdefault(h, dict(points=0, lemmaS=0, ranks=set(), need=need, sanity=True, dims=(dp, dm)))
        st['points'] += 1
        st['lemmaS'] += int(rk == need)
        st['ranks'].add(rk)
        st['sanity'] = st['sanity'] and sanity
    out['nonfree_strata'] = {h: dict(points=v['points'], lemmaS_pass=v['lemmaS'], cotangent_ranks=sorted(v['ranks']),
                                     needed=v['need'], invariance_sanity=v['sanity'], dims_plus_minus=v['dims'],
                                     antipodal=(h == s_name)) for h, v in strata.items()}
    # second level at the antipodal direction (Z = 1)
    omega = [0] * 5
    omega[Z] = 1
    out['second_level_antipodal'] = second_level(forms, omega, A[s_name])
    ok_nonfree = all((v['lemmaS'] == v['points']) if h != s_name else (v['lemmaS'] == 0) for h, v in strata.items())
    sl = out['second_level_antipodal']
    out['controls_hold'] = bool(out['C1']['holds'] and out['C2_free']['holds'] and ok_nonfree and
                                sl['c1_second_level'] and sl['jacobian_rank4_all_nonzero'] and
                                sl['second_level_quadric_dim'] == 9 and sl['annihilator_rank'] == 4)
    out['seconds'] = round(time.time() - t0, 1)
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--jets', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--rows', default='45136,58580,70006')
    a = ap.parse_args()
    J = json.loads(Path(a.jets).read_text(encoding='utf-8'))
    res = dict(program='lf_order4.py', jets_file=a.jets,
               console_window_zero=(ctypes.windll.kernel32.GetConsoleWindow() == 0), rows={})
    for b in a.rows.split(','):
        res['rows'][b] = analyse_row(J['rows'][b])
    res['all_hypotheses_hold'] = all(v['hypotheses_hold'] for v in res['rows'].values())
    res['all_controls_hold'] = all(v['controls_hold'] for v in res['rows'].values())
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(res, indent=1, default=lambda o: sorted(o) if isinstance(o, set) else str(o)) + '\n',
                           encoding='utf-8')
    print('wrote', a.out, res['all_hypotheses_hold'], res['all_controls_hold'])


if __name__ == '__main__':
    main()
