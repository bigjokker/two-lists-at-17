# ct_stab.py -- Claude (lead) R229. Lemma S test at every class of directions with stabiliser, at an isolated
# rational centre (CT_CENTRE). Copied from my R228 sq_stab.py; changes: chart module ct_common, all certified degrees
# of ct_ring.py (2..6), the centre recorded in the output.
# For a class (omega, H) of sq_census: H acts linearly on xi (t = 17^e (omega^ + xi)).  Coordinates
# xi = Ub^T u + Vb^T w with Ub a basis of the fixed space im(E) and Vb a basis of the H-stable complement ker(E)
# (E = Reynolds).  The cotangent space of F_p[[xi]]^H is (u-linear) + sum_{d=2..|H|} A'_d / (A'_+^2)_d with
# A' = F_p[w]^H (Noether bound |H|, non-modular).  Functions at omega (reductions of rescaled list functions):
#   translates h(omega + xi) - h(omega) of ALL basis forms of gr_2..gr_6 (ct_ring, certified), and
#   Lemma V power sums sum_{lambda in s} L_lambda(xi)^k over the sub-classes s (residue of L_lambda(omega)).
# Image of f: u-linear coefficients and the pure-w components of degree 2..|H| modulo decomposables.
# Lemma S at omega holds iff the images span the cotangent space (rank = dimension).
# usage: sq_stab.py CENSUS.json RING.json OUT.json
import sys, os, json, time, ctypes, itertools
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ct_common as SC

p = SC.P_
INV = np.array([0] + [pow(x, -1, p) for x in range(1, p)], dtype=np.int64)

def monos_upto(nv, D):
    out = []
    for d in range(D + 1):
        out += [e for e in itertools.product(range(d + 1), repeat=nv) if sum(e) == d]
    return out

def monos_deg(nv, d):
    return [e for e in itertools.product(range(d + 1), repeat=nv) if sum(e) == d]

class PolySpace:
    """dense polynomials mod p in nv variables, degree <= D."""
    def __init__(self, nv, D):
        self.nv, self.D = nv, D
        self.mon = monos_upto(nv, D)
        self.idx = {m_: i for i, m_ in enumerate(self.mon)}
        n = len(self.mon)
        self.shift = []
        for j in range(nv):
            src = []; dst = []
            for i, m_ in enumerate(self.mon):
                e = list(m_); e[j] += 1
                if sum(e) <= D:
                    src.append(i); dst.append(self.idx[tuple(e)])
            self.shift.append((np.array(src, dtype=np.int64), np.array(dst, dtype=np.int64)))
        self.deg = np.array([sum(m_) for m_ in self.mon], dtype=np.int64)

    def mul_linear(self, v, c, coefs):
        """v * (c + sum_j coefs[j] y_j), truncated."""
        out = (c * v) % p
        for j, a in enumerate(coefs):
            if a % p:
                src, dst = self.shift[j]
                out[dst] = (out[dst] + a * v[src]) % p
        return out

    def mul(self, a, b):
        out = np.zeros(len(self.mon), dtype=np.int64)
        ia = np.nonzero(a)[0]; ib = np.nonzero(b)[0]
        for i in ia:
            mi = self.mon[i]
            for j in ib:
                e = tuple(x + y for x, y in zip(mi, self.mon[j]))
                if sum(e) <= self.D:
                    k = self.idx[e]
                    out[k] = (out[k] + a[i] * b[j]) % p
        return out

def substitution_matrix(src_mon, c, M, target):
    """rows: images of the source monomials xi^e (xi in len(c) variables) under xi = c + M y (M: len(c) x nv),
    in the target PolySpace (variables y)."""
    nx = len(c)
    img = {}
    zero_e = (0,) * nx
    one = np.zeros(len(target.mon), dtype=np.int64); one[target.idx[(0,) * target.nv]] = 1
    img[zero_e] = one
    order = sorted(set(src_mon) | {zero_e}, key=sum)
    # make sure every parent is available: build all monomials up to the max degree
    Dmax = max(sum(e) for e in src_mon)
    allm = monos_upto(nx, Dmax)
    for e in allm:
        if e == zero_e:
            continue
        i = next(k for k in range(nx) if e[k] > 0)
        par = list(e); par[i] -= 1
        img[e] = target.mul_linear(img[tuple(par)], c[i], [M[i][j] for j in range(target.nv)])
    return np.stack([img[e] for e in src_mon], axis=0)

def rref_mod(rows, ncol=None):
    A = (np.array(rows, dtype=np.int64) % p) if len(rows) else np.zeros((0, ncol), dtype=np.int64)
    n = A.shape[0]
    if n == 0:
        return 0, [], A
    r = 0; piv = []
    for c in range(A.shape[1]):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
        A[r] = A[r] * INV[A[r, c]] % p
        col = A[:, c].copy(); col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            A[nzr] = (A[nzr] - col[nzr, None] * A[r][None, :]) % p
        piv.append(c); r += 1
        if r == n:
            break
    return r, piv, A[:r]

def reduce_mod(v, basis, piv):
    v = v.copy() % p
    for b, c in zip(basis, piv):
        if v[c]:
            v = (v - v[c] * b) % p
    return v

def col_basis(Mx):
    """basis (as rows) of the column space of a 6x6 matrix mod p."""
    r, piv, R = rref_mod([list(col) for col in np.array(Mx).T])
    return [list(map(int, row)) for row in R]

def main():
    t0 = time.time()
    cen = json.load(open(sys.argv[1])); ring = json.load(open(sys.argv[2])); outp = sys.argv[3]
    G = SC.group()
    R = [np.array(SC.rho_mod(g), dtype=np.int64) for g in G]
    assert [list(g["perm"]) for g in G] == [g["perm"] for g in cen["group"]]
    mon1 = [tuple(m_) for m_ in ring["monomials"]["1"]]
    permv = [mon1.index(tuple(1 if t == i else 0 for t in range(6))) for i in range(6)]
    Lm = np.array([[SC.red(Fr(r[permv[i]]), p) for i in range(6)] for r in ring["L_exact"]], dtype=np.int64)
    classes = [c["labels"] for c in ring["classes"]]
    forms = {int(d): (np.array(v, dtype=np.int64) % p, [tuple(m_) for m_ in ring["monomials"][d]])
             for d, v in ring["forms_mod_p"].items() if v}
    results = []; hist = {}
    spaces = {}
    for cl in cen["classes_with_stabiliser"]:
        om = cl["omega"]; H = cl["H"]; nh = len(H)
        Hm = [R[i] for i in H]
        for M_ in Hm:
            assert ((M_ @ np.array(om)) % p == np.array(om)).all()
        E = sum(Hm) * pow(nh, -1, p) % p
        Ub = col_basis(E)
        Vb = col_basis((np.eye(6, dtype=np.int64) - E) % p)
        aH, mH = len(Ub), len(Vb)
        assert aH == cl["aH"] and aH + mH == 6
        Bmat = np.array(Ub + Vb, dtype=np.int64).T % p          # columns: basis vectors; xi = Bmat (u; w)
        # action on w: R_h Vb^T = Vb^T A_h
        VbT = np.array(Vb, dtype=np.int64).T % p
        Ah = []
        for M_ in Hm:
            img = (M_ @ VbT) % p                              # 6 x mH
            # solve VbT A = img using the full basis Bmat (u-part must vanish)
            Binv = np.array(SC.inv([[Fr(int(x)) for x in row] for row in Bmat.tolist()]), dtype=object)
            Binv = np.array([[SC.red(x, p) for x in row] for row in Binv], dtype=np.int64)
            co = (Binv @ img) % p                             # 6 x mH, rows aH.. are the w-coordinates
            assert not co[:aH].any()
            Ah.append(co[aH:])
        Dt = nh                                               # Noether bound
        # invariants A'_d and decomposables D_d in w (mH variables), d = 1..Dt
        Wsp = PolySpace(mH, Dt)
        Wmon = Wsp.mon
        inv_basis = {}
        for d in range(1, Dt + 1):
            md = monos_deg(mH, d)
            acc = np.zeros((len(md), len(Wmon)), dtype=np.int64)
            for A_ in Ah:
                acc = (acc + substitution_matrix(md, [0] * mH, A_.tolist(), Wsp)) % p
            acc = acc * pow(nh, -1, p) % p
            r_, piv_, Rr = rref_mod(acc.tolist())
            inv_basis[d] = Rr
        dec = {}
        for d in range(2, Dt + 1):
            prods = []
            for i in range(1, d):
                for a in inv_basis[i]:
                    for b in inv_basis[d - i]:
                        prods.append(Wsp.mul(a, b))
            dec[d] = rref_mod(prods, len(Wmon)) if prods else (0, [], np.zeros((0, len(Wmon)), dtype=np.int64))
        cot_dims = {d: int(inv_basis[d].shape[0]) - int(dec[d][0] if d in dec else 0) for d in range(1, Dt + 1)}
        assert cot_dims.get(1, 0) == 0 and inv_basis[1].shape[0] == 0
        S_Qdim = aH + sum(cot_dims[d] for d in range(2, Dt + 1))
        # functions: substitution xi = omega + Bmat y, y = (u, w), truncated at degree Dt
        Ysp = PolySpace(6, Dt)
        ymon = Ysp.mon
        u_lin = [Ysp.idx[tuple(1 if k == i else 0 for k in range(6))] for i in range(aH)]
        purew = {d: [i for i, m_ in enumerate(ymon) if sum(m_) == d and not any(m_[:aH])] for d in range(2, Dt + 1)}
        # map pure-w monomials of y-space to Wsp monomials
        wmap = {d: [Wsp.idx[ymon[i][aH:]] for i in purew[d]] for d in purew}
        fun_rows = []
        nfun = {"translates": 0, "lemmaV": 0}
        for d, (F, md) in forms.items():
            Phi = substitution_matrix(md, om, Bmat.tolist(), Ysp)          # (len(md), len(ymon))
            imgs = (F @ Phi) % p
            for v in imgs:
                fun_rows.append(v); nfun["translates"] += 1
        # Lemma V
        for C in classes:
            parts = {}
            for lam in C:
                if not Lm[lam].any():
                    continue
                parts.setdefault(int(Lm[lam] @ np.array(om) % p), []).append(lam)
            for sub in parts.values():
                for k in range(1, min(len(sub), Dt) + 1):
                    acc = np.zeros(len(ymon), dtype=np.int64)
                    for lam in sub:
                        coefs = [int(x) for x in (Lm[lam] @ Bmat) % p]     # L_lambda(xi) in y-coordinates
                        v = np.zeros(len(ymon), dtype=np.int64); v[Ysp.idx[(0,) * 6]] = 1
                        for _ in range(k):
                            v = Ysp.mul_linear(v, 0, coefs)
                        acc = (acc + v) % p
                    fun_rows.append(acc); nfun["lemmaV"] += 1
        # images
        imrows = []
        for v in fun_rows:
            parts_ = [v[u_lin]]
            for d in range(2, Dt + 1):
                g = np.zeros(len(Wmon), dtype=np.int64)
                g[wmap[d]] = v[purew[d]]
                # consistency: g is invariant (in A'_d)
                rI = reduce_mod(g, inv_basis[d], rref_mod(inv_basis[d].tolist(), len(Wmon))[1]) if inv_basis[d].shape[0] else g
                assert not rI.any(), "pure-w part not invariant"
                rD = reduce_mod(g, dec[d][2], dec[d][1]) if d in dec and dec[d][0] else g
                parts_.append(rD)
            imrows.append(np.concatenate(parts_))
            # consistency: degree-1 pure-w part vanishes (no invariant linear forms on the complement)
            w1 = [i for i, m_ in enumerate(ymon) if sum(m_) == 1 and not any(m_[:aH])]
            assert not v[w1].any(), "degree-1 w part of an invariant function"
        S_rank = rref_mod([list(map(int, r_)) for r_ in imrows])[0]
        ok = S_rank == S_Qdim
        key = "H=%d,aH=%d,%s" % (nh, aH, "pass" if ok else "fail")
        hist[key] = hist.get(key, 0) + 1
        rec = {"omega": om, "H": H, "order": nh, "aH": aH, "S_rank": int(S_rank), "S_Qdim": int(S_Qdim),
               "cot_dims": {str(k): v for k, v in cot_dims.items()}, "pass": bool(ok), "functions": nfun}
        results.append(rec)
    fails = [r_ for r_ in results if not r_["pass"]]
    out = {"p": p, "centre": SC.CENTRE, "classes": len(results), "histogram": hist, "failures": fails,
           "console_window": ctypes.windll.kernel32.GetConsoleWindow(), "seconds": round(time.time() - t0, 1),
           "all": results}
    json.dump(out, open(outp, "w"))
    print(json.dumps({k: v for k, v in out.items() if k != "all"}))

if __name__ == "__main__":
    main()
