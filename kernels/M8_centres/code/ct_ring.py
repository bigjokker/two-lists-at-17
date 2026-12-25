# ct_ring.py -- Claude (lead) R229. Exact list ring at an isolated rational centre (chart of ct_common.py, CT_CENTRE).
# Generalises my R228 dt_ring.py (doubled triangle) to any of the five centres:
#   exact series of the 21 labelled values through degree 6 (g0 = BW BW^T diagonal: (g0 + S)^-1 = sum_k (-g0^-1 S)^k g0^-1,
#   k <= 3, S = t Gam t^T), checked by v det(g) = A^t adj(g) A modulo degree 7 and at one rational point;
#   classes = equal exact base value, the two lists separately; generators sum_C (v - c)^k, k <= min(|C|, 6);
#   ALL words of length <= 3 (every generator has order >= 2 because T^G = 0: asserted);
#   rank over Q (flint fmpz_mat) = rank mod 17 (nmod_mat) at the cutoffs 2..5 certifies the forms of degree 3..6;
#   leading forms mod 17 of degrees 2..6; first-, second- and third-order parts L, Q, C of every label (exact).
# usage: (CT_CENTRE=name) ct_ring.py OUT.json
import sys, os, json, time, ctypes
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ct_common as CT
import ct_poly as SR
from flint import fmpz_mat, nmod_mat

p = CT.P_
D = 6
NV = 6


def matpoly_mul(A, B):
    return [[SR.padd(SR.pmul(A[i][0], B[0][j]), SR.pmul(A[i][1], B[1][j])) for j in range(2)] for i in range(2)]


def chart_polys():
    T = [[SR.var(3 * r + q) for q in range(3)] for r in range(2)]
    BW, BN = CT.BW, CT.BN
    Gam = CT.matmul(BN, CT.transpose(BN))
    g0 = CT.matmul(BW, CT.transpose(BW))
    assert g0[0][1] == 0 and g0[1][0] == 0
    S = [[{} for _ in range(2)] for _ in range(2)]
    for r in range(2):
        for r2 in range(2):
            acc = {}
            for q in range(3):
                for q2 in range(3):
                    if Gam[q][q2] != 0:
                        acc = SR.padd(acc, SR.pscale(SR.pmul(T[r][q], T[r2][q2]), Gam[q][q2]))
            S[r][r2] = acc
    A = []
    for x in CT.XV:
        beta = [CT.dot(BW[r], x) for r in range(2)]
        nu = [CT.dot(BN[q], x) for q in range(3)]
        Ax = []
        for r in range(2):
            a = SR.const(beta[r])
            for q in range(3):
                if nu[q] != 0:
                    a = SR.padd(a, SR.pscale(T[r][q], nu[q]))
            Ax.append(a)
        A.append(Ax)
    return g0, S, A


def series():
    g0, S, A = chart_polys()
    gi = [[SR.const(Fr(1) / g0[0][0]), {}], [{}, SR.const(Fr(1) / g0[1][1])]]
    X = matpoly_mul(gi, S)
    Xm = [[SR.pscale(X[i][j], -1) for j in range(2)] for i in range(2)]
    term = [[SR.const(1), {}], [{}, SR.const(1)]]
    tot = [[dict(term[i][j]) for j in range(2)] for i in range(2)]
    for k in range(1, 4):
        term = matpoly_mul(term, Xm)
        tot = [[SR.padd(tot[i][j], term[i][j]) for j in range(2)] for i in range(2)]
    M = matpoly_mul(tot, gi)
    vals = []
    for Ax in A:
        v = {}
        for r in range(2):
            for r2 in range(2):
                v = SR.padd(v, SR.pmul(SR.pmul(Ax[r], Ax[r2]), M[r][r2]))
        vals.append(v)
    # identity v det(g) = A^t adj(g) A modulo degree 7
    g = [[SR.padd(SR.const(g0[i][j]), S[i][j]) for j in range(2)] for i in range(2)]
    det = SR.padd(SR.pmul(g[0][0], g[1][1]), SR.pmul(g[0][1], g[1][0]), -1)
    adj = [[g[1][1], SR.pscale(g[0][1], -1)], [SR.pscale(g[1][0], -1), g[0][0]]]
    for k, Ax in enumerate(A):
        num = {}
        for r in range(2):
            for r2 in range(2):
                num = SR.padd(num, SR.pmul(SR.pmul(Ax[r], Ax[r2]), adj[r][r2]))
        assert SR.pmul(vals[k], det) == {m_: c for m_, c in num.items() if sum(m_) <= D}, ("identity", k)
    return vals


def _mono_val(tv, e):
    out = Fr(1)
    for i in range(NV):
        out *= tv[i] ** e[i]
    return out


def main():
    t0 = time.time()
    outp = sys.argv[1]
    vals = series()
    base = [v.get((0,) * NV, Fr(0)) for v in vals]
    assert base == CT.values([[0, 0, 0], [0, 0, 0]])
    tt = [[Fr(1, 1000), Fr(2, 1000), Fr(-3, 1000)], [Fr(5, 1000), Fr(-1, 1000), Fr(2, 1000)]]
    ex = CT.values(tt)
    tv = [tt[0][0], tt[0][1], tt[0][2], tt[1][0], tt[1][1], tt[1][2]]
    for k in range(21):
        s_ = sum(c * _mono_val(tv, e) for e, c in vals[k].items())
        assert abs(ex[k] - s_) < Fr(1, 10 ** 13), (k, float(ex[k] - s_))
    cent = [dict(v) for v in vals]
    for k in range(21):
        cent[k].pop((0,) * NV, None)
    L = [SR.part(cent[k], 1) for k in range(21)]
    Q = [SR.part(cent[k], 2) for k in range(21)]
    C3 = [SR.part(cent[k], 3) for k in range(21)]
    classes = {}
    for k in range(21):
        classes.setdefault((0 if k < 6 else 1, base[k]), []).append(k)
    cls = sorted(classes.items(), key=lambda kv: (kv[0][0], kv[0][1]))
    # residues of the bases mod 17 must separate the classes of each list (isolated rational centre: exact classes)
    for typ in (0, 1):
        res = [CT.red(c) for (t_, c), _ in cls if t_ == typ]
        assert len(res) == len(set(res)), 'two exact classes merge mod 17'
    gens = []
    gen_info = []
    for (typ, c), mem in cls:
        for kk in range(1, min(len(mem), 6) + 1):
            f = {}
            for lam in mem:
                pw = SR.const(1)
                for _ in range(kk):
                    pw = SR.pmul(pw, cent[lam])
                f = SR.padd(f, pw)
            assert not SR.part(f, 0) and not SR.part(f, 1), "linear part of a class sum (T^G != 0)"
            gens.append(f)
            gen_info.append({"list": typ, "base": str(c), "labels": mem, "k": kk})
    ng = len(gens)
    words = [(i,) for i in range(ng)] + [(i, j) for i in range(ng) for j in range(i, ng)] + \
            [(i, j, k) for i in range(ng) for j in range(i, ng) for k in range(j, ng)]
    q2 = [SR.part(g, 2) for g in gens]
    rows = {}
    for w in words:
        if len(w) == 1:
            f = gens[w[0]]
        elif len(w) == 2:
            f = SR.pmul(gens[w[0]], gens[w[1]])
        else:
            f = SR.pmul(SR.pmul(q2[w[0]], q2[w[1]]), q2[w[2]])
        rows[w] = f
    degs_all = (2, 3, 4, 5, 6)
    full = [SR.row_of(rows[w], degs_all) for w in words]
    rk, piv, orig, R = SR.rref_mod([SR.red_row(r) for r in full], p)
    off = {}
    o = 0
    for d in degs_all:
        off[d] = o
        o += len(SR.MON[d])
    gr = {d: [] for d in degs_all}
    for i, c in enumerate(piv):
        d = next(dd for dd in degs_all if off[dd] <= c < off[dd] + len(SR.MON[dd]))
        gr[d].append([int(x) for x in R[i, off[d]:off[d] + len(SR.MON[d])]])
    ranks = {}
    for cut in (2, 3, 4, 5, 6):
        degs = tuple(d for d in degs_all if d <= cut)
        sub = SR.int_rows([SR.row_of(rows[w], degs) for w in words])
        ranks[cut] = (int(fmpz_mat(sub).rank()), int(nmod_mat([[x % p for x in r] for r in sub], p).rank()))
    cert = 2
    for d in (3, 4, 5, 6):
        if ranks[d - 1][0] == ranks[d - 1][1]:
            cert = d
        else:
            break
    out = {"p": p, "centre": CT.CENTRE, "BW": [[str(x) for x in r] for r in CT.BW],
           "BN": [[str(x) for x in r] for r in CT.BN],
           "class_sizes": sorted(len(m_) for _, m_ in cls),
           "classes": [{"list": typ, "base": str(c), "labels": mem} for (typ, c), mem in cls],
           "generators": ng, "generator_info": gen_info, "words": len(words), "gr": {str(d): len(gr[d]) for d in gr},
           "cumulative_ranks_mod_p": [ranks[c][1] for c in (2, 3, 4, 5, 6)],
           "ranks_Q_vs_p_by_cutoff": {str(k): v for k, v in ranks.items()}, "certified_degree": cert,
           "forms_mod_p": {str(d): gr[d] for d in gr if d <= cert},
           "monomials": {str(d): [list(m_) for m_ in SR.MON[d]] for d in (1, 2, 3, 4, 5, 6)},
           "L_exact": [[str(L[k].get(m_, 0)) for m_ in SR.MON[1]] for k in range(21)],
           "Q_exact": [[str(Q[k].get(m_, 0)) for m_ in SR.MON[2]] for k in range(21)],
           "C_exact": [[str(C3[k].get(m_, 0)) for m_ in SR.MON[3]] for k in range(21)],
           "base": [str(b) for b in base],
           "console_window": ctypes.windll.kernel32.GetConsoleWindow(), "seconds": round(time.time() - t0, 1)}
    json.dump(out, open(outp, "w"))
    print(json.dumps({k: v for k, v in out.items() if k in ("centre", "class_sizes", "generators", "words", "gr",
                      "cumulative_ranks_mod_p", "ranks_Q_vs_p_by_cutoff", "certified_degree", "seconds")}))


if __name__ == "__main__":
    main()
