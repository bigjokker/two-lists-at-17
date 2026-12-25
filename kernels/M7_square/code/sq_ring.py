# sq_ring.py -- Claude (lead) R228. Independent exact list ring at the square centre (chart of sq_common).
# 1. Exact power series (degree <= 6) of the 21 labelled values in t (Fractions).
# 2. Classes = labels with equal exact base value, the two lists separately.  Generators: power sums
#    sum_C (v - c)^k, k = 1..min(|C|, 6).  ALL words of length 1, 2, 3 (length >= 4 has order >= 8).
# 3. For each cutoff d in (2, 4): exact certificate that the Z_(17)-lattice of jets through degree d is
#    saturated: a set of rows independent mod 17 with a pivot minor that is a 17-unit, and EVERY row (restricted)
#    an exact combination of them (checked on all columns, coefficients 17-integral).
# 4. Leading forms mod 17 of degrees 2, 4, 6 (bases), first-order parts L, second-order parts Q (exact and mod 17).
# usage: sq_ring.py OUT.json
import sys, os, json, time, ctypes, itertools
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sq_common as SC

p = SC.P_
NV = 6
D = 6

def monos(d):
    return [e for e in itertools.product(range(d + 1), repeat=NV) if sum(e) == d]

MON = {d: monos(d) for d in range(D + 1)}

def padd(a, b, c=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + c * v
        if out[k] == 0:
            del out[k]
    return out

def _buckets(a):
    bk = {}
    for k, v in a.items():
        bk.setdefault(sum(k), []).append((k, v))
    return bk

def pmul(a, b, Dmax=D):
    out = {}
    ba, bb = _buckets(a), _buckets(b)
    for da, la in ba.items():
        for db, lb in bb.items():
            if da + db > Dmax:
                continue
            for ka, va in la:
                for kb, vb in lb:
                    k = (ka[0] + kb[0], ka[1] + kb[1], ka[2] + kb[2], ka[3] + kb[3], ka[4] + kb[4], ka[5] + kb[5])
                    out[k] = out.get(k, 0) + va * vb
    return {k: v for k, v in out.items() if v != 0}

def pscale(a, c):
    return {k: v * c for k, v in a.items() if v * c != 0}

def var(i):
    e = [0] * NV; e[i] = 1
    return {tuple(e): Fr(1)}

def const(c):
    return {(0,) * NV: Fr(c)} if c != 0 else {}

def series():
    T = [[var(3 * r + q) for q in range(3)] for r in range(2)]
    BW, BN = SC.BW, SC.BN
    Gam = SC.matmul(BN, SC.transpose(BN))            # 3x3
    g0 = SC.matmul(BW, SC.transpose(BW))             # = 2 I
    assert g0 == [[2, 0], [0, 2]]
    # S = t Gam t^T (2x2, quadratic)
    S = [[{} for _ in range(2)] for _ in range(2)]
    for r in range(2):
        for r2 in range(2):
            acc = {}
            for q in range(3):
                for q2 in range(3):
                    if Gam[q][q2] != 0:
                        acc = padd(acc, pscale(pmul(T[r][q], T[r2][q2]), Gam[q][q2]))
            S[r][r2] = acc
    # M = (2I + S)^-1 = 1/2 sum_k (-S/2)^k, k <= 3
    def mm(A, B):
        return [[padd(pmul(A[i][0], B[0][j]), pmul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]
    I2 = [[const(1), {}], [{}, const(1)]]
    Sh = [[pscale(S[i][j], Fr(-1, 2)) for j in range(2)] for i in range(2)]
    term = I2; M = [[dict(I2[i][j]) for j in range(2)] for i in range(2)]
    for k in range(1, 4):
        term = mm(term, Sh)
        M = [[padd(M[i][j], term[i][j]) for j in range(2)] for i in range(2)]
    M = [[pscale(M[i][j], Fr(1, 2)) for j in range(2)] for i in range(2)]
    vals = []
    for x in SC.XV:
        beta = [SC.dot(BW[r], x) for r in range(2)]
        nu = [SC.dot(BN[q], x) for q in range(3)]
        A = []
        for r in range(2):
            a = const(beta[r])
            for q in range(3):
                if nu[q] != 0:
                    a = padd(a, pscale(T[r][q], nu[q]))
            A.append(a)
        v = {}
        for r in range(2):
            for r2 in range(2):
                v = padd(v, pmul(pmul(A[r], A[r2]), M[r][r2]))
        vals.append(v)
    return vals

def part(f, d):
    return {k: v for k, v in f.items() if sum(k) == d}

def row_of(f, degs):
    """coefficient row over the monomials of the given degrees (Fractions)."""
    return [f.get(m_, Fr(0)) for d in degs for m_ in MON[d]]

def rref_mod(rows, p):
    """reduced echelon form mod p (numpy); returns (rank, pivot columns, basis row origins, R)."""
    A = np.array(rows, dtype=np.int64) % p
    n, ncol = A.shape
    origin = list(range(n))
    r = 0; piv = []
    for c in range(ncol):
        nz = np.nonzero(A[r:, c])[0]
        if len(nz) == 0:
            continue
        i = r + int(nz[0])
        if i != r:
            A[[r, i]] = A[[i, r]]
            origin[r], origin[i] = origin[i], origin[r]
        A[r] = A[r] * pow(int(A[r, c]), -1, p) % p
        col = A[:, c].copy(); col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            A[nzr] = (A[nzr] - col[nzr, None] * A[r][None, :]) % p
        piv.append(c); r += 1
        if r == n:
            break
    return r, piv, origin[:r], A[:r]

def red_row(row):
    return [SC.red(x, p) for x in row]

def certify(rows_exact, ncols, label):
    """exact saturation certificate for the lattice spanned by rows_exact (lists of Fractions, length ncols)."""
    rm = [red_row(r) for r in rows_exact]
    rk, piv, orig, _ = rref_mod(rm, p)
    B = [rows_exact[i] for i in orig]
    # pivot minor: columns piv of B (r x r), invertible mod p
    Bp = [[B[i][c] for c in piv] for i in range(rk)]
    Bpm = [[SC.red(x, p) for x in r] for r in Bp]
    assert rref_mod(Bpm, p)[0] == rk, "pivot minor not invertible mod p"
    Bpi = SC.inv(Bp) if rk else []
    bad = 0; maxden = 1
    for w in rows_exact:
        wp = [w[c] for c in piv]
        cvec = [sum(wp[j] * Bpi[j][i] for j in range(rk)) for i in range(rk)]
        for cc in cvec:
            assert cc.denominator % p != 0
            maxden = max(maxden, cc.denominator)
        back = [sum(cvec[i] * B[i][k] for i in range(rk)) for k in range(ncols)]
        if back != list(w):
            bad += 1
    return {"cutoff": label, "rows": len(rows_exact), "rank_mod_p": rk, "rows_not_in_exact_span": bad,
            "saturated": bad == 0, "max_coefficient_denominator": maxden}

def _mono_val(tv, e):
    out = Fr(1)
    for i in range(NV):
        out *= tv[i] ** e[i]
    return out

def check_identity(vals):
    T = [[var(3 * r + q) for q in range(3)] for r in range(2)]
    BW, BN = SC.BW, SC.BN
    Gam = SC.matmul(BN, SC.transpose(BN))
    S = [[{} for _ in range(2)] for _ in range(2)]
    for r in range(2):
        for r2 in range(2):
            acc = {}
            for q in range(3):
                for q2 in range(3):
                    if Gam[q][q2] != 0:
                        acc = padd(acc, pscale(pmul(T[r][q], T[r2][q2]), Gam[q][q2]))
            S[r][r2] = acc
    g00 = padd(const(2), S[0][0]); g11 = padd(const(2), S[1][1]); g01 = S[0][1]
    det = padd(pmul(g00, g11), pmul(g01, g01), -1)
    adj = [[g11, pscale(g01, -1)], [pscale(g01, -1), g00]]
    for k, x in enumerate(SC.XV):
        beta = [SC.dot(BW[r], x) for r in range(2)]
        nu = [SC.dot(BN[q], x) for q in range(3)]
        A = []
        for r in range(2):
            a = const(beta[r])
            for q in range(3):
                if nu[q] != 0:
                    a = padd(a, pscale(T[r][q], nu[q]))
            A.append(a)
        num = {}
        for r in range(2):
            for r2 in range(2):
                num = padd(num, pmul(pmul(A[r], A[r2]), adj[r][r2]))
        lhs = pmul(vals[k], det)
        assert lhs == {m_: c for m_, c in num.items() if sum(m_) <= D}, ("series identity", k)

def main():
    t0 = time.time()
    outp = sys.argv[1]
    vals = series()
    base = [v.get((0,) * NV, Fr(0)) for v in vals]
    assert base == SC.values([[0, 0, 0], [0, 0, 0]])
    # exact check of every coefficient of degree <= 6: v * det(g) = A^T adj(g) A modulo degree 7, with
    # g = BB^T = 2I + t Gam t^T and A = B lambda (polynomial identity, independent of the series inversion)
    check_identity(vals)
    # and the value at one rational point agrees to the truncation order (sanity)
    tt = [[Fr(1, 1000), Fr(2, 1000), Fr(-3, 1000)], [Fr(5, 1000), Fr(-1, 1000), Fr(2, 1000)]]
    ex = SC.values(tt)
    tv = [tt[0][0], tt[0][1], tt[0][2], tt[1][0], tt[1][1], tt[1][2]]
    for k in range(21):
        s_ = sum(c * Fr(1) * _mono_val(tv, e) for e, c in vals[k].items())
        assert abs(ex[k] - s_) < Fr(1, 10 ** 13), (k, float(ex[k] - s_))
    cent = [dict(v) for v in vals]
    for k in range(21):
        cent[k].pop((0,) * NV, None)
    L = [part(cent[k], 1) for k in range(21)]
    Q = [part(cent[k], 2) for k in range(21)]
    Cc = [part(cent[k], 3) for k in range(21)]
    # classes: (list type, exact base value)
    classes = {}
    for k in range(21):
        classes.setdefault((0 if k < 6 else 1, base[k]), []).append(k)
    cls = sorted(classes.items(), key=lambda kv: (kv[0][0], kv[0][1]))
    gens = []; gen_info = []
    for (typ, c), mem in cls:
        for kk in range(1, min(len(mem), 6) + 1):
            f = {}
            for lam in mem:
                pw = const(1)
                for _ in range(kk):
                    pw = pmul(pw, cent[lam])
                f = padd(f, pw)
            for d in (0, 1, 3, 5):
                assert not part(f, d), ("odd or low part", typ, c, kk, d)
            gens.append(f); gen_info.append({"list": typ, "base": str(c), "labels": mem, "k": kk})
    ng = len(gens)
    words = [(i,) for i in range(ng)] + [(i, j) for i in range(ng) for j in range(i, ng)] + \
            [(i, j, k) for i in range(ng) for j in range(i, ng) for k in range(j, ng)]
    q2 = [part(g, 2) for g in gens]
    rows = {}
    for w in words:
        if len(w) == 1:
            f = gens[w[0]]
        elif len(w) == 2:
            f = pmul(gens[w[0]], gens[w[1]])
        else:
            f = pmul(pmul(q2[w[0]], q2[w[1]]), q2[w[2]])
        rows[w] = f
    degs_all = (2, 4, 6)
    full_rows = [row_of(rows[w], degs_all) for w in words]
    # cumulative ranks mod p and leading forms
    nc2, nc4, nc6 = len(MON[2]), len(MON[4]), len(MON[6])
    rk, piv, orig, R = rref_mod([red_row(r) for r in full_rows], p)
    gr = {2: [], 4: [], 6: []}
    off = {2: 0, 4: nc2, 6: nc2 + nc4}
    size = {2: nc2, 4: nc4, 6: nc6}
    for i, c in enumerate(piv):
        d = 2 if c < nc2 else (4 if c < nc2 + nc4 else 6)
        gr[d].append([int(x) for x in R[i, off[d]:off[d] + size[d]]])
    cum = [len(gr[2]), len(gr[2]), len(gr[2]) + len(gr[4]), len(gr[2]) + len(gr[4]),
           len(gr[2]) + len(gr[4]) + len(gr[6])]
    # exact certificates at cutoffs 2 (for degree 3, 4 forms) and 4 (for degree 5, 6 forms); also 6 (information)
    certs = []
    for cut, degs in ((2, (2,)), (4, (2, 4))):
        ncols = sum(len(MON[d]) for d in degs)
        rr = [row_of(rows[w], degs) for w in words]
        certs.append(certify(rr, ncols, cut))
    # invariant counts (Molien-free check: dimension of the space of G-invariant forms of degree 2, 4, 6 mod p)
    out = {"p": p, "chart": "sq_common: BW = W, BN = N/2 (README chart with halved complement = R226X chart)",
           "class_sizes": sorted(len(m_) for _, m_ in cls),
           "classes": [{"list": typ, "base": str(c), "labels": mem} for (typ, c), mem in cls],
           "generators": len(gens), "words": len(words),
           "cumulative_ranks_mod_p": cum, "gr": {str(d): len(gr[d]) for d in gr},
           "certificates": certs,
           "forms_mod_p": {str(d): gr[d] for d in gr},
           "monomials": {str(d): [list(m_) for m_ in MON[d]] for d in (1, 2, 3, 4, 6)},
           "L_exact": [[str(L[k].get(m_, 0)) for m_ in MON[1]] for k in range(21)],
           "Q_exact": [[str(Q[k].get(m_, 0)) for m_ in MON[2]] for k in range(21)],
           "C_exact": [[str(Cc[k].get(m_, 0)) for m_ in MON[3]] for k in range(21)],
           "base": [str(b) for b in base],
           "console_window": ctypes.windll.kernel32.GetConsoleWindow(),
           "seconds": round(time.time() - t0, 1)}
    json.dump(out, open(outp, "w"))
    print(json.dumps({k: v for k, v in out.items() if k in ("class_sizes", "generators", "words",
                      "cumulative_ranks_mod_p", "gr", "certificates", "seconds", "console_window")}))

if __name__ == "__main__":
    main()
