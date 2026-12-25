# ct_rect2.py -- Claude (lead) R229. Copied from my R228 sq_rect2.py for any isolated centre (CT_CENTRE) and a direction
# omega given on the command line; changes: chart ct_common (+ ct_ring series, ct_finer), the antipodal involution s of H
# (a = -I on W) and the Lemma M tensor q = det on W (x) N+ computed from the group data, not typed.
# Original header: Independent second level at the rectangle direction of the square.
# omega = (16,1,0,16,1,0), H of order 4 (from sq_census), fixed line spanned by omega (aH = 1), T' of dim 5.
# Functions at omega (H-invariant polynomials in y = (u, w), xi = Bmat y):
#   translates of ALL certified global forms (gr_2, gr_4, gr_6 of sq_ring), Lemma V power sums, and translates
#   of the certified forms of the finer algebra at omega (Lemma W(a); all words of weighted degree <= DF, exact
#   ranks over Q against ranks mod 17 at every cutoff).
# Slice: u~ = the first function with a nonzero u-linear coefficient; mod 17 the slice is u = phi(w) with
#   u~(phi(w), w) = u~(0, 0) (phi of order >= 2).  Restricted functions R(w) = F(phi(w), w) - F(0, 0), degree <= 4.
# Restricted algebra through degree 4: the R and all products R_i R_j (degree-4 part = product of quadratic
#   parts).  gr_2, gr_3, gr_4 mod 17.  Certification through degree 4: gr_2 Q_p-rank <= dim A_2 - 1 (Lemma M, q),
#   gr_3 complete; checked conditions are reported, the argument is in the lead notes.
# Second-level (C1) over all of T'(F_17) = F_17^5 with all basis forms of gr_2, gr_3, gr_4; free Jacobian;
#   stabiliser classes by Lemma S (translates) with one deeper level (sq_cone2.deeper).
# usage: (CT_CENTRE=name) ct_rect2.py RING.json CENSUS.json OUT.json DF OMEGA(a-b-c-d-e-f)
import sys, os, json, time, ctypes, itertools, math
from fractions import Fraction as Fr
import numpy as np
import flint
from flint import fmpq_mpoly_ctx, fmpq, fmpz_mat, nmod_mat
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ct_common as SC
import ct_ring as SR
import ct_poly as PL
import ct_stab as ST
import ct_cone2 as C2
import ct_finer as SFN

p = SC.P_
OMEGA = None

def finer_forms(om, DF, ring, Lex, Lm, classes, cbase, vals, ctx):
    """certified leading forms (mod p) of the finer algebra at om, degrees 2..cert, all words of weighted
    degree <= DF.  Returns (forms dict d -> (rows, monomials), info)."""
    Q = [{m_: c for m_, c in vals[k].items() if sum(m_) == 2} for k in range(21)]
    cent = []
    for k in range(21):
        f = dict(vals[k]); f.pop((0,) * 6, None)
        cent.append(SFN.to_mpoly(ctx, f, DF))
    subs = []
    for C in classes:
        parts = {}
        for lam in C:
            parts.setdefault(int(Lm[lam] @ np.array(om) % p), []).append(lam)
        for key in sorted(parts):
            mem = sorted(parts[key])
            pure = len(set(tuple(Lex[l]) for l in mem)) == 1
            if len(mem) >= 2 and pure:
                qv = [SC.red(sum(c * np.prod([om[i] ** m_[i] for i in range(6)]) for m_, c in Q[l].items()), p) for l in mem]
                mean = sum(qv) * pow(len(mem), -1, p) % p
                sp = {}
                for l, q_ in zip(mem, qv):
                    sp.setdefault((q_ - mean) % p, []).append(l)
                subs += [sorted(v) for _, v in sorted(sp.items())]
            else:
                subs.append(mem)
    gens = []
    for s in subs:
        for k in range(1, min(len(s), DF) + 1):
            f = ctx.from_dict({})
            for lam in s:
                f = f + cent[lam] ** k
            gens.append((SFN.trunc(ctx, f, DF), k))
    ng = len(gens)
    # words of weighted degree <= DF (weight of f_(s,k) = k <= its order)
    words = []
    def rec(start, wsum, poly, w):
        for i in range(start, ng):
            wt = gens[i][1]
            if wsum + wt > DF:
                continue
            f = SFN.trunc(ctx, poly * gens[i][0], DF)
            w2 = w + (i,)
            words.append((w2, f))
            rec(i, wsum + wt, f, w2)
    rec(0, 0, ctx.from_dict({(0,) * 6: 1}), ())
    monD = ST.monos_upto(6, DF)[1:]
    col_deg = [sum(m_) for m_ in monD]
    idx = {m_: j for j, m_ in enumerate(monD)}
    M = []
    for w, f in words:
        dct = f.to_dict()
        den = 1
        for m_, c in dct.items():
            if sum(m_):
                den = den * int(c.q) // math.gcd(den, int(c.q))
        assert den % p
        row = [0] * len(monD)
        for m_, c in dct.items():
            if sum(m_):
                row[idx[m_]] = int(c.p) * (den // int(c.q))
        M.append(row)
    ranks = {}
    for cut in range(1, DF + 1):
        cols = [j for j in range(len(monD)) if col_deg[j] <= cut]
        sub = [[r[j] for j in cols] for r in M]
        ranks[cut] = (int(fmpz_mat(sub).rank()), int(nmod_mat([[x % p for x in r] for r in sub], p).rank()))
    cert = 1
    for d in range(2, DF + 1):
        if ranks[d - 1][0] == ranks[d - 1][1]:
            cert = d
        else:
            break
    rk, piv, orig, Rr = PL.rref_mod([[x % p for x in r] for r in M], p)
    ff = {}
    for i, c in enumerate(piv):
        d = col_deg[c]
        if 2 <= d <= cert:
            js = [j for j in range(len(monD)) if col_deg[j] == d]
            ff.setdefault(d, []).append([int(Rr[i, j]) for j in js])
    forms = {("W", d): (np.array(v, dtype=np.int64) % p, [m_ for m_ in monD if sum(m_) == d]) for d, v in ff.items()}
    info = {"sub_class_sizes": sorted(len(s) for s in subs), "generators": ng, "words": len(words),
            "ranks_Q_vs_p": {str(k): v for k, v in ranks.items()}, "certified_degree": cert,
            "gr_finer": {str(d): len(v) for d, v in ff.items()}}
    return forms, info

def main():
    t0 = time.time()
    ring = json.load(open(sys.argv[1])); cen = json.load(open(sys.argv[2])); outp = sys.argv[3]
    DF = int(sys.argv[4])
    OMEGA_ = [int(x) for x in sys.argv[5].split('-')]
    G = SC.group(); R = [np.array(SC.rho_mod(g), dtype=np.int64) for g in G]
    mon1 = [tuple(m_) for m_ in ring["monomials"]["1"]]
    permv = [mon1.index(tuple(1 if t == i else 0 for t in range(6))) for i in range(6)]
    Lex = [[Fr(r[permv[i]]) for i in range(6)] for r in ring["L_exact"]]
    Lm = np.array([[SC.red(x, p) for x in r] for r in Lex], dtype=np.int64)
    classes = [c["labels"] for c in ring["classes"]]
    cbase = {}
    for c in ring["classes"]:
        for lam in c["labels"]:
            cbase[lam] = Fr(c["base"])
    vals = SR.series()
    ctx = fmpq_mpoly_ctx.get(('x', 6), 'lex')
    om = OMEGA_
    cl = {tuple(c["omega"]): c for c in cen["classes_with_stabiliser"]}[tuple(om)]
    Hm = [R[i] for i in cl["H"]]
    nh = len(Hm)
    E = sum(Hm) * pow(nh, -1, p) % p
    Ub = ST.col_basis(E); Vb = ST.col_basis((np.eye(6, dtype=np.int64) - E) % p)
    aH, mH = len(Ub), len(Vb)
    assert (aH, mH) == (1, 5)
    Bmat = np.array(Ub + Vb, dtype=np.int64).T % p
    Binv = np.array([[SC.red(x, p) for x in row] for row in SC.inv([[Fr(int(x)) for x in r] for r in Bmat.tolist()])],
                    dtype=np.int64)
    VbT = np.array(Vb, dtype=np.int64).T % p
    Ah = []
    for M_ in Hm:
        co = (Binv @ ((M_ @ VbT) % p)) % p
        assert not co[:aH].any()
        Ah.append(co[aH:])
    # functions in y-space, degree <= 4
    DS = 4
    Ysp = ST.PolySpace(6, DS); ymon = Ysp.mon
    fun = []; src = []
    gforms = [(np.array(v, dtype=np.int64) % p, [tuple(m_) for m_ in ring["monomials"][d]]) for d, v in sorted(ring["forms_mod_p"].items()) if v]
    for F, md in gforms:
        Phi = ST.substitution_matrix(md, list(om), Bmat.tolist(), Ysp)
        for v in (F @ Phi) % p:
            fun.append(v); src.append("global%d" % sum(md[0]))
    for C in classes:
        parts = {}
        for lam in C:
            if Lm[lam].any():
                parts.setdefault(int(Lm[lam] @ np.array(om) % p), []).append(lam)
        for sub in parts.values():
            for k in range(1, min(len(sub), DS) + 1):
                acc = np.zeros(len(ymon), dtype=np.int64)
                for lam in sub:
                    coefs = [int(x) for x in (Lm[lam] @ Bmat) % p]
                    v = np.zeros(len(ymon), dtype=np.int64); v[Ysp.idx[(0,) * 6]] = 1
                    for _ in range(k):
                        v = Ysp.mul_linear(v, 0, coefs)
                    acc = (acc + v) % p
                fun.append(acc); src.append("lemmaV")
    fforms, finfo = finer_forms(om, DF, ring, Lex, Lm, classes, cbase, vals, ctx)
    for key, (F, md) in sorted(fforms.items()):
        Phi = ST.substitution_matrix(md, list(om), Bmat.tolist(), Ysp)
        for v in (F @ Phi) % p:
            fun.append(v); src.append("finer%d" % key[1])
    # slice: u~ = first function with nonzero u-linear coefficient
    iu = Ysp.idx[(1, 0, 0, 0, 0, 0)]
    k0 = next(i for i, v in enumerate(fun) if v[iu] % p)
    ut = fun[k0]; a = int(ut[iu]); ainv = pow(a, -1, p)
    Wsp = ST.PolySpace(5, DS); wmon = Wsp.mon
    def substitute(v, phi):
        """F(phi(w), w) in Wsp for F given over Ysp (u = first variable)."""
        out = np.zeros(len(wmon), dtype=np.int64)
        phipow = [np.zeros(len(wmon), dtype=np.int64)]
        phipow[0][Wsp.idx[(0,) * 5]] = 1
        for k in range(1, DS + 1):
            phipow.append(Wsp.mul(phipow[-1], phi))
        for j, m_ in enumerate(ymon):
            c = int(v[j]) % p
            if not c:
                continue
            k = m_[0]; e = m_[1:]
            mono = np.zeros(len(wmon), dtype=np.int64); mono[Wsp.idx[e]] = 1
            out = (out + c * Wsp.mul(phipow[k], mono)) % p
        return out
    phi = np.zeros(len(wmon), dtype=np.int64)
    c0 = int(ut[Ysp.idx[(0,) * 6]])
    for _ in range(DS + 1):
        val = substitute(ut, phi)
        val[Wsp.idx[(0,) * 5]] = (val[Wsp.idx[(0,) * 5]] - c0) % p
        phi = (phi - ainv * val) % p
    chk = substitute(ut, phi); chk[Wsp.idx[(0,) * 5]] = (chk[Wsp.idx[(0,) * 5]] - c0) % p
    assert not chk.any(), "slice equation not solved"
    deg_w = np.array([sum(m_) for m_ in wmon])
    assert not phi[deg_w <= 1].any(), "slice not of order 2"
    Rf = []
    for v in fun:
        r_ = substitute(v, phi)
        r_[Wsp.idx[(0,) * 5]] = 0
        assert not r_[deg_w == 1].any(), "restricted function with a linear part"
        Rf.append(r_)
    # restricted algebra through degree 4: R and products (quadratic parts)
    i2 = np.nonzero(deg_w == 2)[0]; i3 = np.nonzero(deg_w == 3)[0]; i4 = np.nonzero(deg_w == 4)[0]
    rows = [np.concatenate([r_[i2], r_[i3], r_[i4]]) for r_ in Rf]
    quads = []
    for r_ in Rf:
        q = np.zeros(len(wmon), dtype=np.int64); q[i2] = r_[i2]
        quads.append(q)
    # products: only the span of quadratic parts matters
    rkq, pivq, Qb = ST.rref_mod([list(map(int, q[i2])) for q in quads])
    qbasis = []
    for row in Qb:
        q = np.zeros(len(wmon), dtype=np.int64); q[i2] = row; qbasis.append(q)
    for i in range(len(qbasis)):
        for j in range(i, len(qbasis)):
            pr = Wsp.mul(qbasis[i], qbasis[j])
            rows.append(np.concatenate([pr[i2], pr[i3], pr[i4]]))
    rk, piv, Rr = ST.rref_mod([list(map(int, r_)) for r_ in rows])
    n2, n3 = len(i2), len(i3)
    G2 = [Rr[i, :n2] for i, c in enumerate(piv) if c < n2]
    G3 = [Rr[i, n2:n2 + n3] for i, c in enumerate(piv) if n2 <= c < n2 + n3]
    G4 = [Rr[i, n2 + n3:] for i, c in enumerate(piv) if c >= n2 + n3]
    dims, _, _ = C2.invariant_dims(Ah, mH, 4)
    md2 = [wmon[i] for i in i2]; md3 = [wmon[i] for i in i3]; md4 = [wmon[i] for i in i4]
    # degree-4 algebra generators: G4 modulo the products of the quadratic forms G2
    prods = []
    for i in range(len(G2)):
        for j in range(i, len(G2)):
            a_ = np.zeros(len(wmon), dtype=np.int64); a_[i2] = G2[i]
            b_ = np.zeros(len(wmon), dtype=np.int64); b_[i2] = G2[j]
            prods.append(list(map(int, Wsp.mul(a_, b_)[i4])))
    rkP, pivP, PB = ST.rref_mod(prods, len(i4)) if prods else (0, [], np.zeros((0, len(i4)), dtype=np.int64))
    G4gen = []
    cur = [list(map(int, r_)) for r_ in PB]
    for g in G4:
        test = cur + [list(map(int, g))]
        if ST.rref_mod(test)[0] > len(cur):
            G4gen.append(g); cur = test
    G4 = G4gen if G4gen else G4[:0]
    lf = [(np.array(G2, dtype=np.int64), md2)]
    rec = {"omega": om, "H": cl["H"], "finer": finfo, "slice_function_source": src[k0],
           "gr2": len(G2), "dimA2": dims[2], "gr3": len(G3), "dimA3": dims[3], "gr4": int(rkP) + len(G4), "dimA4": dims[4],
           "gr4_products_of_quadrics": int(rkP), "gr4_generators": len(G4),
           "cumulative": [len(G2), len(G2) + len(G3), len(G2) + len(G3) + int(rkP) + len(G4)]}
    H2ok = len(G2) == dims[2] - 1         # with Lemma M (q) this bounds the Q_p rank: certification of degree 3
    H3ok = len(G3) == dims[3]
    rec["H2_codim1"] = H2ok; rec["H3_complete"] = H3ok
    if H2ok or len(G2) == dims[2]:
        lf.append((np.array(G3, dtype=np.int64), md3))
        if H3ok:
            lf.append((np.array(G4, dtype=np.int64), md4))
    rec["forms_used"] = {str(sum(md[0])): int(F.shape[0]) for F, md in lf}
    # Lemma M check: q = E_a.E_d - E_g.E_b (det on W (x) N^+ for s = (01)(25)(34), which acts as -1 on W),
    # E_a = w1 (x) f1 = (1,1,0,0,0,0), E_d = w2 (x) f2 = (0,0,0,0,0,1), E_g = w1 (x) f2 = (0,0,1,0,0,0),
    # E_b = w2 (x) f1 = (0,0,0,1,1,0) in chart coordinates; pairing <h, x.y> = polar form B_h(x, y).
    s_cand = [i for i in cl["H"] if G[i]["a"] == [[Fr(-1), Fr(0)], [Fr(0), Fr(-1)]]]
    assert s_cand, "no antipodal involution (a = -I) in H"
    s_idx = s_cand[0]
    bmat = G[s_idx]["b"]
    # N+ = left 1-eigenvectors r of b (r b = r), exact; basis n1, n2 by elimination on (b - I)^T
    Mt = [[bmat[j][i] - (Fr(1) if i == j else Fr(0)) for j in range(3)] for i in range(3)]
    rk_, piv_ = 0, []
    A_ = [list(r) for r in Mt]
    for c in range(3):
        pr = next((i for i in range(rk_, 3) if A_[i][c] != 0), None)
        if pr is None:
            continue
        A_[rk_], A_[pr] = A_[pr], A_[rk_]
        pv = A_[rk_][c]
        A_[rk_] = [x / pv for x in A_[rk_]]
        for i in range(3):
            if i != rk_ and A_[i][c] != 0:
                f = A_[i][c]
                A_[i] = [x - f * y for x, y in zip(A_[i], A_[rk_])]
        piv_.append(c); rk_ += 1
    free_ = [c for c in range(3) if c not in piv_]
    assert len(free_) == 2, "N+ is not two-dimensional"
    nb = []
    for fc in free_:
        v = [Fr(0)] * 3; v[fc] = Fr(1)
        for i, c in enumerate(piv_):
            v[c] = -A_[i][fc]
        nb.append(v)
    for v in nb:
        assert [sum(v[i] * bmat[i][j] for i in range(3)) for j in range(3)] == v
    z3 = [Fr(0)] * 3
    tv = lambda r0, r1: np.array([SC.red(x, p) for x in list(r0) + list(r1)], dtype=np.int64)
    Evec = {"a": tv(nb[0], z3), "d": tv(z3, nb[1]), "g": tv(nb[1], z3), "b": tv(z3, nb[0])}
    rec["antipodal_involution"] = list(G[s_idx]["perm"])
    Ew = {}
    for k, v in Evec.items():
        assert ((R[s_idx] @ v) % p == (p - 1) * v % p).all(), "E not in the (-1)-space of s"
        co = (Binv @ v) % p
        assert co[0] == 0, "E not in T'"
        Ew[k] = co[1:]
    def quad_val(h, x):
        X = np.array([x], dtype=np.int64)
        return int((C2.SF_eval_monos(X, md2) @ np.array(h, dtype=np.int64)) [0] % p)
    def polar(h, x, y):
        return (quad_val(h, (x + y) % p) - quad_val(h, x) - quad_val(h, y)) * pow(2, -1, p) % p
    pair_q = [(polar(h, Ew["a"], Ew["d"]) - polar(h, Ew["g"], Ew["b"])) % p for h in G2]
    rec["gr2_pairing_with_q"] = pair_q
    rec["gr2_orthogonal_to_q"] = all(x == 0 for x in pair_q)
    # q has a nonzero H-invariant part: some invariant quadric pairs nontrivially with q
    _, invb, Wsp2 = C2.invariant_dims(Ah, mH, 2)
    pair_inv = []
    for row in invb[2]:
        h = [int(row[Wsp2.idx[m_]]) for m_ in md2]
        pair_inv.append((polar(h, Ew["a"], Ew["d"]) - polar(h, Ew["g"], Ew["b"])) % p)
    rec["invariant_quadrics_pairing_with_q"] = pair_inv
    rec["q_has_invariant_part"] = any(x != 0 for x in pair_inv)
    cone = C2.cone_at(mH, [A_.tolist() for A_ in Ah], lf, 1, "rectangle second level")
    rec["cone"] = cone
    # decode colliding pairs: list all colliding groups with orbit representatives (w-coordinates)
    rec["seconds"] = round(time.time() - t0, 1)
    rec["console_window"] = ctypes.windll.kernel32.GetConsoleWindow()
    json.dump(rec, open(outp, "w"), indent=1)
    print(json.dumps({k: v for k, v in rec.items() if k != "cone"} | {"cone": {k: v for k, v in cone.items() if k != "stabiliser_results"}}))
    from collections import Counter
    print(Counter((s["K"], s["by"], s["pass"]) for s in cone["stabiliser_results"]))

if __name__ == "__main__":
    main()
