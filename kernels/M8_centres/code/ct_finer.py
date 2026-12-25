# ct_finer.py -- Claude (lead) R229. Copied from my R228 sq_finer.py for any isolated centre (CT_CENTRE); changes:
# chart ct_common, series from ct_ring, free directions allowed (H = identity, the test is then the Jacobian rank 6).
# Original header: Independent Lemma W (local form) at given directions, with ALL
# words (no closure step), exact ranks over Q (python-flint fmpz_mat) against ranks mod 17 (nmod_mat) at every
# cutoff, and the Lemma S test at the direction with the certified finer forms added.
# Sub-classes at omega: first order (residue of L(omega) in each exact class, Lemma V); a pure sub-class (all
# labels with the same exact linear part, size >= 2) is split by the residue of (Q - mean Q)(omega) (Lemma V'').
# Generators f_(s,k) = sum_{lambda in s} (v_lambda - c_C)^k, k = 1..min(|s|, D).  Words of length <= D (order of
# every generator >= 1).  Jets through degree D (default 4).
# Certification: degree-d forms are certified when rank over Q = rank mod 17 for the jets through degree d - 1
# (that equality implies saturation of the Z_(17)-span of the rows; all words are rows).
# usage: sq_finer.py RING.json CENSUS.json OUT.json D omega1 omega2 ...   (omega as 6 comma-free digits strings,
#        e.g. 11-2-1-0-0-0)
import sys, os, json, time, ctypes, itertools
from fractions import Fraction as Fr
import numpy as np
import flint
from flint import fmpq_mpoly_ctx, fmpq, fmpz_mat, nmod_mat
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ct_common as SC
import ct_poly as SR
import ct_ring as RG
import ct_stab as ST

p = SC.P_

def to_mpoly(ctx, f, D):
    return ctx.from_dict({k: fmpq(v.numerator, v.denominator) for k, v in f.items() if sum(k) <= D})

def trunc(ctx, f, D):
    d = f.to_dict()
    return ctx.from_dict({k: v for k, v in d.items() if sum(k) <= D})

def lemma_s(om, H, forms, Lm, classes, R):
    """Lemma S test at omega (sq_stab machinery).  forms: dict d -> (F mod p, monomial list)."""
    nh = len(H)
    Hm = [R[i] for i in H]
    E = sum(Hm) * pow(nh, -1, p) % p
    Ub = ST.col_basis(E); Vb = ST.col_basis((np.eye(6, dtype=np.int64) - E) % p)
    aH, mH = len(Ub), len(Vb)
    Bmat = np.array(Ub + Vb, dtype=np.int64).T % p
    if mH == 0:
        # free direction (H trivial): the test is the Jacobian rank of all functions at omega (must be 6)
        Ysp = ST.PolySpace(6, 1); ymon = Ysp.mon
        u_lin = [Ysp.idx[tuple(1 if k == i else 0 for k in range(6))] for i in range(6)]
        rows = []
        for key, (F, md) in forms.items():
            if F.shape[0] == 0:
                continue
            Phi = ST.substitution_matrix(md, list(om), Bmat.tolist(), Ysp)
            rows += [list(map(int, v[u_lin])) for v in (F @ Phi) % p]
        for C in classes:
            parts = {}
            for lam in C:
                if Lm[lam].any():
                    parts.setdefault(int(Lm[lam] @ np.array(om) % p), []).append(lam)
            for sub in parts.values():
                acc = np.zeros(6, dtype=np.int64)
                for lam in sub:
                    acc = (acc + (Lm[lam] @ Bmat) % p) % p
                rows.append(list(map(int, acc)))
        return int(ST.rref_mod(rows)[0]), 6, {}
    VbT = np.array(Vb, dtype=np.int64).T % p
    Binv = np.array([[SC.red(x, p) for x in row] for row in SC.inv([[Fr(int(x)) for x in r] for r in Bmat.tolist()])],
                    dtype=np.int64)
    Ah = []
    for M_ in Hm:
        co = (Binv @ ((M_ @ VbT) % p)) % p
        assert not co[:aH].any()
        Ah.append(co[aH:])
    Dt = nh
    Wsp = ST.PolySpace(mH, Dt); Wmon = Wsp.mon
    inv_basis = {}
    for d in range(1, Dt + 1):
        md = ST.monos_deg(mH, d)
        acc = np.zeros((len(md), len(Wmon)), dtype=np.int64)
        for A_ in Ah:
            acc = (acc + ST.substitution_matrix(md, [0] * mH, A_.tolist(), Wsp)) % p
        acc = acc * pow(nh, -1, p) % p
        inv_basis[d] = ST.rref_mod(acc.tolist())[2]
    dec = {}
    for d in range(2, Dt + 1):
        prods = [Wsp.mul(a, b) for i in range(1, d) for a in inv_basis[i] for b in inv_basis[d - i]]
        dec[d] = ST.rref_mod(prods, len(Wmon)) if prods else (0, [], np.zeros((0, len(Wmon)), dtype=np.int64))
    cot = {d: int(inv_basis[d].shape[0]) - int(dec[d][0] if d in dec else 0) for d in range(1, Dt + 1)}
    S_Qdim = aH + sum(cot[d] for d in range(2, Dt + 1))
    Ysp = ST.PolySpace(6, Dt); ymon = Ysp.mon
    u_lin = [Ysp.idx[tuple(1 if k == i else 0 for k in range(6))] for i in range(aH)]
    purew = {d: [i for i, m_ in enumerate(ymon) if sum(m_) == d and not any(m_[:aH])] for d in range(2, Dt + 1)}
    wmap = {d: [Wsp.idx[ymon[i][aH:]] for i in purew[d]] for d in purew}
    rows = []
    for key, (F, md) in forms.items():
        if F.shape[0] == 0:
            continue
        Phi = ST.substitution_matrix(md, list(om), Bmat.tolist(), Ysp)
        rows += list((F @ Phi) % p)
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
                rows.append(acc)
    im = []
    for v in rows:
        parts_ = [v[u_lin]]
        for d in range(2, Dt + 1):
            g = np.zeros(len(Wmon), dtype=np.int64); g[wmap[d]] = v[purew[d]]
            if inv_basis[d].shape[0]:
                rI = ST.reduce_mod(g, inv_basis[d], ST.rref_mod(inv_basis[d].tolist(), len(Wmon))[1])
            else:
                rI = g
            assert not rI.any(), "pure-w part not invariant"
            parts_.append(ST.reduce_mod(g, dec[d][2], dec[d][1]) if d in dec and dec[d][0] else g)
        im.append(np.concatenate(parts_))
    S_rank = ST.rref_mod([list(map(int, r_)) for r_ in im])[0]
    return int(S_rank), int(S_Qdim), {str(k): v for k, v in cot.items()}

def main():
    t0 = time.time()
    ring = json.load(open(sys.argv[1])); cen = json.load(open(sys.argv[2])); outp = sys.argv[3]
    NOV2 = sys.argv[4].endswith("n")          # "4n": no Lemma V'' refinement (dependency test)
    D = int(sys.argv[4].rstrip("n"))
    oms = [[int(x) for x in a.split("-")] for a in sys.argv[5:]]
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
    gforms = {int(d): (np.array(v, dtype=np.int64) % p, [tuple(m_) for m_ in ring["monomials"][d]])
              for d, v in ring["forms_mod_p"].items() if v}
    vals = RG.series()
    ctx = fmpq_mpoly_ctx.get(('x', 6), 'lex')
    cent = []
    for k in range(21):
        f = dict(vals[k]); f.pop((0,) * 6, None)
        assert vals[k].get((0,) * 6, Fr(0)) == cbase[k]
        cent.append(to_mpoly(ctx, f, D))
    # second-order parts mod p for V''
    Q = []
    for k in range(21):
        Q.append({m_: c for m_, c in vals[k].items() if sum(m_) == 2})
    stab_of = {tuple(c["omega"]): c for c in cen["classes_with_stabiliser"]}
    monD = ST.monos_upto(6, D)[1:]                         # degrees 1..D
    col_deg = [sum(m_) for m_ in monD]
    out = []
    for om in oms:
        t1 = time.time()
        ident = [i for i, g in enumerate(G) if tuple(g["perm"]) == tuple(range(6))]
        cl = stab_of.get(tuple(om), {"H": ident, "aH": 6, "free": True})
        H = cl["H"]
        # sub-classes
        subs = []
        for C in classes:
            parts = {}
            for lam in C:
                parts.setdefault(int(Lm[lam] @ np.array(om) % p), []).append(lam)
            for key in sorted(parts):
                mem = sorted(parts[key])
                pure = len(set(tuple(Lex[l]) for l in mem)) == 1
                if len(mem) >= 2 and pure and not NOV2:
                    qv = [SC.red(sum(c * np.prod([om[i] ** m_[i] for i in range(6)]) for m_, c in Q[l].items()), p)
                          for l in mem]
                    mean = sum(qv) * pow(len(mem), -1, p) % p
                    sp = {}
                    for l, q_ in zip(mem, qv):
                        sp.setdefault((q_ - mean) % p, []).append(l)
                    subs += [sorted(v) for _, v in sorted(sp.items())]
                else:
                    subs.append(mem)
        gens = []
        for s in subs:
            for k in range(1, min(len(s), D) + 1):
                f = ctx.from_dict({})
                for lam in s:
                    f = f + cent[lam] ** k
                gens.append((trunc(ctx, f, D), k))
        ng = len(gens)
        # all words of length <= D (multisets), built from prefixes; drop words whose minimal order exceeds D
        words = {(): ctx.from_dict({(0,) * 6: 1})}
        order = {(): 0}
        frontier = [()]
        rows_w = []
        for length in range(1, D + 1):
            nf = []
            for w in frontier:
                start = w[-1] if w else 0
                for i in range(start, ng):
                    o = order[w] + 1               # every generator has order >= 1
                    if o > D:
                        continue
                    f = trunc(ctx, words[w] * gens[i][0], D)
                    w2 = w + (i,)
                    words[w2] = f; order[w2] = o
                    nf.append(w2); rows_w.append(w2)
            frontier = nf
        # matrix rows over monomials of degree 1..D, cleared denominators
        idx = {m_: j for j, m_ in enumerate(monD)}
        M = []
        for w in rows_w:
            dct = words[w].to_dict()
            row = [0] * len(monD)
            den = 1
            for m_, c in dct.items():
                if sum(m_) == 0:
                    continue
                den = den * int(c.q) // __import__('math').gcd(den, int(c.q))
            for m_, c in dct.items():
                if sum(m_) == 0:
                    continue
                row[idx[m_]] = int(c.p) * (den // int(c.q))
            assert den % p != 0
            M.append(row)
        ranks = {}
        for cut in range(1, D + 1):
            cols = [j for j in range(len(monD)) if col_deg[j] <= cut]
            sub = [[r[j] for j in cols] for r in M]
            rq = fmpz_mat(sub).rank() if sub else 0
            rp = nmod_mat([[x % p for x in r] for r in sub], p).rank() if sub else 0
            ranks[cut] = (int(rq), int(rp))
        cert_deg = 1
        for d in range(2, D + 1):
            if ranks[d - 1][0] == ranks[d - 1][1]:
                cert_deg = d
            else:
                break
        # leading forms mod p by degree (columns ordered by degree)
        rk, piv, orig, Rr = SR.rref_mod([[x % p for x in r] for r in M], p)
        fforms = {}
        for i, c in enumerate(piv):
            d = col_deg[c]
            if d > cert_deg or d < 2:
                continue
            js = [j for j in range(len(monD)) if col_deg[j] == d]
            fforms.setdefault(d, []).append([int(Rr[i, j]) for j in js])
        allforms = dict(gforms)
        for d, rows_ in fforms.items():
            allforms["W%d" % d] = (np.array(rows_, dtype=np.int64) % p, [m_ for m_ in monD if sum(m_) == d])
        r0 = lemma_s(om, H, gforms, Lm, classes, R)
        r1 = lemma_s(om, H, allforms, Lm, classes, R)
        rec = {"omega": om, "H": H, "order": len(H), "aH": cl["aH"], "free": bool(cl.get("free")), "sub_class_sizes": sorted(len(s) for s in subs),
               "generators": ng, "words": len(rows_w), "ranks_Q_vs_p_by_cutoff": {str(k): v for k, v in ranks.items()},
               "certified_degree": cert_deg, "gr_finer": {str(d): len(v) for d, v in fforms.items()},
               "lemmaS_without_finer": {"S_rank": r0[0], "S_Qdim": r0[1]},
               "lemmaS_with_finer": {"S_rank": r1[0], "S_Qdim": r1[1], "cot": r1[2]},
               "pass_with_finer": r1[0] == r1[1], "seconds": round(time.time() - t1, 1)}
        out.append(rec)
        print(json.dumps(rec), flush=True)
    json.dump({"p": p, "centre": SC.CENTRE, "D": D, "no_V2_refinement": NOV2, "results": out, "console_window": ctypes.windll.kernel32.GetConsoleWindow(),
               "seconds": round(time.time() - t0, 1)}, open(outp, "w"), indent=1)

if __name__ == "__main__":
    main()
