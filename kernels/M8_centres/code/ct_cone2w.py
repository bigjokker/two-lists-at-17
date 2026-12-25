# ct_cone2w.py -- Claude (lead) R229. ct_cone2.py plus the translates of the certified finer forms (Lemma W(a), with
# V'' splits, all words of weighted degree <= DF, from ct_rect2.finer_forms) among the second-level functions.
# usage: (CT_CENTRE=name) ct_cone2w.py RING.json CENSUS.json OUT.json DF omega1 omega2 ...
# Base: ct_cone2.py -- Copied from my R228 sq_cone2.py for any isolated centre (CT_CENTRE); changes:
# chart ct_common and the generalised ct_stab / ct_free helpers; all certified degrees of ct_ring.py are translated.
# Original header: Independent second-level cone test (Lemma C at a direction).
# At a direction omega with stabiliser H where Lemma S fails:
#   functions = translates h(omega + xi) - h(omega) of ALL certified forms (gr_2, gr_4, gr_6) + Lemma V power
#   sums; coordinates xi = Bmat (u, w) (u on the fixed space, w on the H-stable complement T').
#   C0: the u-linear parts have rank aH.
#   Leading forms on the slice: degree 2 = pure-w quadratic parts of linear combinations with zero u-linear part;
#   degree 3 likewise with zero quadratic part too (used only when the degree-2 forms are all H-invariant quadrics
#   on T', rule H2).  Exact on the true slice (see claude/r228/lead/NOTES_LEAD.md, step G).
#   (C1): for eta, eta' in T'(F_17) not both zero with equal values of all forms: eta' in H eta.  Enumerated.
#   Free eta: Jacobian of the forms of rank mH.  eta with stabiliser K in H: Lemma S for K at eta with the
#   translates of the forms (recursion, depth <= 3, same rules).
# usage: sq_cone2.py RING.json CENSUS.json OUT.json omega1 omega2 ...   (omega written as a-b-c-d-e-f)
import sys, os, json, time, ctypes, itertools
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ct_common as SC
import ct_stab as ST
import ct_free as SF
import ct_rect2 as RT
import ct_ring as RG
from flint import fmpq_mpoly_ctx

p = SC.P_

def poly_space_forms(n, D):
    return {d: ST.monos_deg(n, d) for d in range(D + 1)}

def eval_forms(X, md, F):
    """values (npts, nforms) of forms with coefficient rows F over monomials md at points X (npts, n)."""
    return (SF_eval_monos(X, md) @ F.T) % p

def SF_eval_monos(X, md):
    n = X.shape[1]
    P_ = [[(X[:, i] ** k) % p for k in range(8)] for i in range(n)]
    out = np.ones((X.shape[0], len(md)), dtype=np.int64)
    for j, m_ in enumerate(md):
        v = np.ones(X.shape[0], dtype=np.int64)
        for i in range(n):
            if m_[i]:
                v = v * P_[i][m_[i]] % p
        out[:, j] = v
    return out

def grad_mats(F, md, n):
    d = sum(md[0])
    md1 = ST.monos_deg(n, d - 1)
    idx1 = {m_: j for j, m_ in enumerate(md1)}
    Cs = []
    for i in range(n):
        C = np.zeros((len(md1), F.shape[0]), dtype=np.int64)
        for fi in range(F.shape[0]):
            for j, m_ in enumerate(md):
                c = int(F[fi, j]) % p
                if c and m_[i]:
                    e = list(m_); e[i] -= 1
                    C[idx1[tuple(e)], fi] = (C[idx1[tuple(e)], fi] + c * m_[i]) % p
        Cs.append(C)
    return md1, Cs

def invariant_dims(Ah, n, Dt):
    """dimensions of H-invariant forms of degree d <= Dt on an n-dim space with action matrices Ah (w -> A w)."""
    Wsp = ST.PolySpace(n, Dt)
    nh = len(Ah)
    out = {}; bases = {}
    for d in range(1, Dt + 1):
        md = ST.monos_deg(n, d)
        acc = np.zeros((len(md), len(Wsp.mon)), dtype=np.int64)
        for A_ in Ah:
            acc = (acc + ST.substitution_matrix(md, [0] * n, np.array(A_).tolist(), Wsp)) % p
        acc = acc * pow(nh, -1, p) % p
        R_ = ST.rref_mod(acc.tolist())
        out[d] = R_[0]; bases[d] = R_[2]
    return out, bases, Wsp

def lemma_s_general(n, eta, Kmats, forms):
    """Lemma S at eta for the group K (matrices on F_p^n, fixing eta) with functions = translates of forms
    (list of (F rows, md)).  Returns (rank, dim)."""
    nh = len(Kmats)
    E = sum(np.array(M_, dtype=np.int64) for M_ in Kmats) * pow(nh, -1, p) % p
    Ub = col_basis_n(E, n); Vb = col_basis_n((np.eye(n, dtype=np.int64) - E) % p, n)
    aK, mK = len(Ub), len(Vb)
    if mK == 0:
        # trivial action: immersion test (u-linear parts of rank n)
        rows = []
        for F, md in forms:
            md1, Cs = grad_mats(F, md, n)
            Mv = SF_eval_monos(np.array([eta], dtype=np.int64), md1)
            for fi in range(F.shape[0]):
                rows.append([int((Mv @ Cs[i])[0, fi] % p) for i in range(n)])
        return ST.rref_mod(rows)[0] if rows else 0, n
    Bmat = np.array(Ub + Vb, dtype=np.int64).T % p
    Binv = np.array([[SC.red(x, p) for x in row] for row in SC.inv([[Fr(int(x)) for x in r] for r in Bmat.tolist()])],
                    dtype=np.int64)
    VbT = np.array(Vb, dtype=np.int64).T % p
    Ah = []
    for M_ in Kmats:
        co = (Binv @ ((np.array(M_, dtype=np.int64) @ VbT) % p)) % p
        assert not co[:aK].any()
        Ah.append(co[aK:])
    Dt = nh
    dims, inv_basis, Wsp = invariant_dims(Ah, mK, Dt)
    dec = {}
    for d in range(2, Dt + 1):
        prods = [Wsp.mul(a, b) for i in range(1, d) for a in inv_basis[i] for b in inv_basis[d - i]]
        dec[d] = ST.rref_mod(prods, len(Wsp.mon)) if prods else (0, [], np.zeros((0, len(Wsp.mon)), dtype=np.int64))
    cot = {d: dims[d] - (dec[d][0] if d in dec else 0) for d in range(1, Dt + 1)}
    assert cot.get(1, 0) == 0
    Qdim = aK + sum(cot[d] for d in range(2, Dt + 1))
    Ysp = ST.PolySpace(n, Dt); ymon = Ysp.mon
    u_lin = [Ysp.idx[tuple(1 if k == i else 0 for k in range(n))] for i in range(aK)]
    purew = {d: [i for i, m_ in enumerate(ymon) if sum(m_) == d and not any(m_[:aK])] for d in range(2, Dt + 1)}
    wmap = {d: [Wsp.idx[ymon[i][aK:]] for i in purew[d]] for d in purew}
    im = []
    for F, md in forms:
        Phi = ST.substitution_matrix(md, list(eta), Bmat.tolist(), Ysp)
        for v in (F @ Phi) % p:
            parts_ = [v[u_lin]]
            for d in range(2, Dt + 1):
                g = np.zeros(len(Wsp.mon), dtype=np.int64); g[wmap[d]] = v[purew[d]]
                parts_.append(ST.reduce_mod(g, dec[d][2], dec[d][1]) if d in dec and dec[d][0] else g)
            im.append(np.concatenate(parts_))
    rk = ST.rref_mod([list(map(int, r_)) for r_ in im])[0] if im else 0
    return int(rk), int(Qdim)

def col_basis_n(Mx, n):
    r, piv, R = ST.rref_mod([list(col) for col in np.array(Mx).T])
    return [list(map(int, row)) for row in R]

def cone_at(n, Hmats, lforms_fn, depth, label):
    """Lemma C on F_p^n for the group Hmats (acting linearly, no fixed vectors assumed), with certified leading
    forms lforms_fn = list of (F rows, md) homogeneous.  Enumerates all points."""
    pts_codes = np.arange(p ** n, dtype=np.int64)
    pw = np.array([p ** i for i in range(n)], dtype=np.int64)
    X = (pts_codes[:, None] // pw[None, :]) % p
    vals = np.concatenate([eval_forms(X, md, F) for F, md in lforms_fn], axis=1)
    # (C1): group points by value vector; within a group all points must be one H-orbit (zero alone)
    Hm = [np.array(M_, dtype=np.int64) for M_ in Hmats]
    orbit_min = np.full(len(X), np.iinfo(np.int64).max, dtype=np.int64)
    stabn = np.zeros(len(X), dtype=np.int64)
    for M_ in Hm:
        img = ((X @ M_.T) % p) @ pw
        np.minimum(orbit_min, img, out=orbit_min)
        stabn += (img == pts_codes)
    # exact grouping by value tuples
    order = np.lexsort(vals.T[::-1])
    sv = vals[order]
    newgrp = np.ones(len(sv), dtype=bool)
    newgrp[1:] = (sv[1:] != sv[:-1]).any(axis=1)
    gid = np.cumsum(newgrp) - 1
    om_sorted = orbit_min[order]
    bad_groups = 0; examples = []
    # a group is bad if it contains two different orbits
    start = 0
    ng = int(gid[-1]) + 1
    bounds = np.nonzero(newgrp)[0].tolist() + [len(sv)]
    colliding_orbit_pairs = 0
    groups_all = []
    for gi in range(ng):
        a, b = bounds[gi], bounds[gi + 1]
        orbs = np.unique(om_sorted[a:b])
        if len(orbs) > 1:
            bad_groups += 1
            k = len(orbs)
            colliding_orbit_pairs += k * (k - 1) // 2
            if len(examples) < 6:
                examples.append([int(o) for o in orbs[:4]])
            if len(groups_all) <= 200:
                groups_all.append([[int(v) for v in X[int(o)]] for o in orbs])
    # free points: Jacobian rank
    gm = [grad_mats(F, md, n) for F, md in lforms_fn]
    rk = np.zeros(len(X), dtype=np.int64)
    for s0 in range(0, len(X), 100000):
        Xc = X[s0:s0 + 100000]
        rows = []
        for md1, Cs in gm:
            Mv = SF_eval_monos(Xc, md1)
            rows.append(np.stack([(Mv @ Cs[i]) % p for i in range(n)], axis=2))
        rk[s0:s0 + 100000] = batch_rank_n(np.concatenate(rows, axis=1), n)
    free = (stabn == 1) & (pts_codes != 0)
    free_def = int((free & (rk < n)).sum())
    # classes of points with stabiliser (nonzero), representatives = least code in orbit
    sel = (stabn > 1) & (pts_codes != 0) & (orbit_min == pts_codes)
    reps = [[int(v) for v in X[i]] for i in np.nonzero(sel)[0]]
    res = {"label": label, "n": n, "points": int(p ** n), "C1": colliding_orbit_pairs == 0,
           "C1_colliding_orbit_pairs": colliding_orbit_pairs, "C1_examples_codes": examples,
           "C1_colliding_groups": groups_all if len(groups_all) <= 200 else None, "C1_bad_groups": bad_groups,
           "free_points": int(free.sum()), "free_points_rank_deficient": free_def,
           "stabiliser_classes": len(reps)}
    # recursion at points with stabiliser
    sub = []
    for eta in reps:
        etav = np.array(eta, dtype=np.int64)
        K = [M_ for M_ in Hm if ((M_ @ etav) % p == etav).all()]
        r_, d_ = lemma_s_general(n, eta, K, lforms_fn)
        rec = {"eta": eta, "K": len(K), "S_rank": r_, "S_Qdim": d_, "pass": r_ == d_, "by": "S"}
        if r_ != d_ and depth < 3:
            deep = deeper(n, eta, K, lforms_fn, depth + 1)
            rec["deeper"] = deep
            rec["pass"] = bool(deep.get("pass"))
            rec["by"] = "C (level %d)" % (depth + 2)
        sub.append(rec)
    res["stabiliser_results"] = sub
    res["stabiliser_all_pass"] = all(s["pass"] for s in sub)
    res["pass"] = bool(res["C1"] and free_def == 0 and res["stabiliser_all_pass"])
    return res

def batch_rank_n(J, n):
    J = J.copy() % p
    npt, k, m = J.shape
    rank = np.zeros(npt, dtype=np.int64)
    used = np.zeros((npt, k), dtype=bool)
    inv = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)
    for c in range(m):
        cand = (J[:, :, c] != 0) & ~used
        has = cand.any(axis=1)
        idx = np.nonzero(has)[0]
        if len(idx) == 0:
            continue
        r = cand[idx].argmax(axis=1)
        prow = J[idx, r, :]
        prow = prow * inv[prow[:, c]][:, None] % p
        f = J[idx, :, c].copy()
        J[idx] = (J[idx] - f[:, :, None] * prow[:, None, :]) % p
        used[idx, r] = True
        rank[idx] += 1
    return rank

def deeper(n, eta, Kmats, lforms_fn, depth):
    """Lemma C one level down at the point eta of F_p^n with stabiliser Kmats: functions = translates of the
    forms lforms_fn at eta; slice along the K-fixed space; degree 2 (and 3 when the quadrics are complete)."""
    nh = len(Kmats)
    Km = [np.array(M_, dtype=np.int64) for M_ in Kmats]
    E = sum(Km) * pow(nh, -1, p) % p
    Ub = col_basis_n(E, n); Vb = col_basis_n((np.eye(n, dtype=np.int64) - E) % p, n)
    aK, mK = len(Ub), len(Vb)
    Bmat = np.array(Ub + Vb, dtype=np.int64).T % p
    Binv = np.array([[SC.red(x, p) for x in row] for row in SC.inv([[Fr(int(x)) for x in r] for r in Bmat.tolist()])],
                    dtype=np.int64)
    VbT = np.array(Vb, dtype=np.int64).T % p
    Ah = []
    for M_ in Km:
        co = (Binv @ ((M_ @ VbT) % p)) % p
        assert not co[:aK].any()
        Ah.append(co[aK:])
    Ysp = ST.PolySpace(n, 3); ymon = Ysp.mon
    fun = []
    for F, md in lforms_fn:
        Phi = ST.substitution_matrix(md, list(eta), Bmat.tolist(), Ysp)
        fun += list((F @ Phi) % p)
    u_lin = [Ysp.idx[tuple(1 if k == i else 0 for k in range(n))] for i in range(aK)]
    w_lin = [i for i, m_ in enumerate(ymon) if sum(m_) == 1 and not any(m_[:aK])]
    md2 = ST.monos_deg(mK, 2); md3 = ST.monos_deg(mK, 3)
    q_idx = [Ysp.idx[(0,) * aK + m_] for m_ in md2]
    c_idx = [Ysp.idx[(0,) * aK + m_] for m_ in md3]
    rows = []
    for v in fun:
        assert not v[w_lin].any()
        rows.append(list(v[u_lin]) + list(v[q_idx]) + list(v[c_idx]))
    rk, piv, Rr = ST.rref_mod(rows)
    g1 = sum(1 for c in piv if c < aK)
    G2 = [Rr[i, aK:aK + len(md2)] for i, c in enumerate(piv) if aK <= c < aK + len(md2)]
    G3 = [Rr[i, aK + len(md2):] for i, c in enumerate(piv) if c >= aK + len(md2)]
    dims, _, _ = invariant_dims(Ah, mK, 3)
    rec = {"eta": list(eta), "K": nh, "aK": aK, "mK": mK, "linear_rank": g1, "gamma2": len(G2), "dimA2": dims[2],
           "gamma3": len(G3), "dimA3": dims[3], "level_depth": depth}
    if g1 != aK or not G2:
        rec["result"] = "C0 fails"; rec["pass"] = False
        return rec
    lf = [(np.array(G2, dtype=np.int64), md2)]
    if len(G2) == dims[2] and G3:
        lf.append((np.array(G3, dtype=np.int64), md3))
    rec["forms_used"] = {"2": len(G2), "3": (len(G3) if len(lf) > 1 else 0)}
    cone = cone_at(mK, [A_.tolist() for A_ in Ah], lf, depth, "level %d at %s" % (depth + 1, list(eta)))
    rec["cone"] = cone
    rec["pass"] = bool(cone["pass"])
    return rec

def main():
    t0 = time.time()
    ring = json.load(open(sys.argv[1])); cen = json.load(open(sys.argv[2])); outp = sys.argv[3]
    DF = int(sys.argv[4])
    oms = [[int(x) for x in a.split("-")] for a in sys.argv[5:]]
    G = SC.group(); R = [np.array(SC.rho_mod(g), dtype=np.int64) for g in G]
    mon1 = [tuple(m_) for m_ in ring["monomials"]["1"]]
    permv = [mon1.index(tuple(1 if t == i else 0 for t in range(6))) for i in range(6)]
    Lm = np.array([[SC.red(Fr(r[permv[i]]), p) for i in range(6)] for r in ring["L_exact"]], dtype=np.int64)
    classes = [c["labels"] for c in ring["classes"]]
    Lex = [[Fr(r[permv[i]]) for i in range(6)] for r in ring["L_exact"]]
    cbase = {}
    for c_ in ring["classes"]:
        for lam in c_["labels"]:
            cbase[lam] = Fr(c_["base"])
    vals = RG.series()
    ctx = fmpq_mpoly_ctx.get(('x', 6), 'lex')
    gforms = [(np.array(v, dtype=np.int64) % p, [tuple(m_) for m_ in ring["monomials"][d]])
              for d, v in sorted(ring["forms_mod_p"].items()) if v]
    stab_of = {tuple(c["omega"]): c for c in cen["classes_with_stabiliser"]}
    out = []
    for om in oms:
        t1 = time.time()
        cl = stab_of[tuple(om)]
        Hm = [R[i] for i in cl["H"]]
        nh = len(Hm)
        E = sum(Hm) * pow(nh, -1, p) % p
        Ub = ST.col_basis(E); Vb = ST.col_basis((np.eye(6, dtype=np.int64) - E) % p)
        aH, mH = len(Ub), len(Vb)
        Bmat = np.array(Ub + Vb, dtype=np.int64).T % p
        Binv = np.array([[SC.red(x, p) for x in row] for row in SC.inv([[Fr(int(x)) for x in r] for r in Bmat.tolist()])],
                        dtype=np.int64)
        VbT = np.array(Vb, dtype=np.int64).T % p
        Ah = []
        for M_ in Hm:
            co = (Binv @ ((M_ @ VbT) % p)) % p
            assert not co[:aH].any()
            Ah.append(co[aH:])
        Dt = 3
        Ysp = ST.PolySpace(6, Dt); ymon = Ysp.mon
        fun = []
        for F, md in gforms:
            Phi = ST.substitution_matrix(md, list(om), Bmat.tolist(), Ysp)
            fun += list((F @ Phi) % p)
        for C in classes:
            parts = {}
            for lam in C:
                if Lm[lam].any():
                    parts.setdefault(int(Lm[lam] @ np.array(om) % p), []).append(lam)
            for sub in parts.values():
                for k in range(1, min(len(sub), Dt) + 1):
                    acc = np.zeros(len(ymon), dtype=np.int64)
                    for lam in sub:
                        coefs = [int(x) for x in (Lm[lam] @ Bmat) % p]
                        v = np.zeros(len(ymon), dtype=np.int64); v[Ysp.idx[(0,) * 6]] = 1
                        for _ in range(k):
                            v = Ysp.mul_linear(v, 0, coefs)
                        acc = (acc + v) % p
                    fun.append(acc)
        fforms, finfo = RT.finer_forms(om, DF, ring, Lex, Lm, classes, cbase, vals, ctx)
        nfin = 0
        for key, (F, md) in sorted(fforms.items()):
            Phi = ST.substitution_matrix(md, list(om), Bmat.tolist(), Ysp)
            for v in (F @ Phi) % p:
                fun.append(v); nfin += 1
        u_lin = [Ysp.idx[tuple(1 if k == i else 0 for k in range(6))] for i in range(aH)]
        w_lin = [i for i, m_ in enumerate(ymon) if sum(m_) == 1 and not any(m_[:aH])]
        md2 = ST.monos_deg(mH, 2); md3 = ST.monos_deg(mH, 3)
        q_idx = [Ysp.idx[(0,) * aH + m_] for m_ in md2]
        c_idx = [Ysp.idx[(0,) * aH + m_] for m_ in md3]
        rows = []
        for v in fun:
            assert not v[w_lin].any()
            rows.append(list(v[u_lin]) + list(v[q_idx]) + list(v[c_idx]))
        rk, piv, Rr = ST.rref_mod(rows)
        g1 = sum(1 for c in piv if c < aH)
        G2 = [Rr[i, aH:aH + len(md2)] for i, c in enumerate(piv) if aH <= c < aH + len(md2)]
        G3 = [Rr[i, aH + len(md2):] for i, c in enumerate(piv) if c >= aH + len(md2)]
        dims, _, _ = invariant_dims(Ah, mH, 3)
        rec = {"omega": om, "H": cl["H"], "order": nh, "aH": aH, "mH": mH, "DF": DF, "finer": finfo, "finer_functions": nfin, "linear_rank": g1,
               "gamma2": len(G2), "dimA2": dims[2], "gamma3": len(G3), "dimA3": dims[3]}
        if g1 != aH or not G2:
            rec["result"] = "C0 fails"; out.append(rec); print(json.dumps(rec), flush=True); continue
        lf = [(np.array(G2, dtype=np.int64), md2)]
        if len(G2) == dims[2] and G3:
            lf.append((np.array(G3, dtype=np.int64), md3))
        rec["forms_used"] = {"2": len(G2), "3": (len(G3) if len(lf) > 1 else 0)}
        Ahl = [A_.tolist() for A_ in Ah]
        rec["cone"] = cone_at(mH, Ahl, lf, 1, "second level at %s" % om)
        rec["pass"] = rec["cone"]["pass"]
        rec["seconds"] = round(time.time() - t1, 1)
        out.append(rec)
        print(json.dumps({k: v for k, v in rec.items() if k != "cone"} | {"cone": {k: v for k, v in rec["cone"].items() if k != "stabiliser_results"}}), flush=True)
    json.dump({"p": p, "centre": SC.CENTRE, "results": out, "console_window": ctypes.windll.kernel32.GetConsoleWindow(),
               "seconds": round(time.time() - t0, 1)}, open(outp, "w"), indent=1)

if __name__ == "__main__":
    main()
