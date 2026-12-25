# ct_free_v2.py -- Claude (lead) R229. Copied from my R228 sq_free_v2.py for any isolated centre (CT_CENTRE); changes:
# chart ct_common, helpers ct_free, all certified degrees; the centre is recorded.
# Original header: Lemma V2 (second-order relations) at the free directions that remain
# deficient after Lemma V (FREE.json "free_r1_fail").
# At omega: sub-classes s of each exact class by the residue of L(omega).  Lam_s = sum_{lambda in s} L_lambda
# (exact rational linear forms).  If rank_Q(Lam) = rank_17(Lam) (saturation), every relation sum c_s Lam_s = 0 mod
# 17 lifts to an exact Z_(17) relation, and F = sum_s c_s sum_{lambda in s} (v_lambda - base) is divisible by
# 17^(2e) at 17^e (omega^ + xi) with reduction q(omega + xi), q = sum_s c_s sum_{lambda in s} Q_lambda.  So grad
# q(omega) is a further Jacobian row.  Rank of all rows mod 17 at omega.
# Also: G-orbit check of the failing set (it must be a union of G x F* classes) and a class count.
# usage: sq_free_v2.py RING.json FREE.json OUT.json
import sys, os, json, time, ctypes, itertools
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ct_common as SC
import ct_free as SF

p = SC.P_

def rank_mod(rows):
    return int(SF.batch_rank(np.array([rows], dtype=np.int64))[0]) if rows else 0

def kernel_Q(rows):
    """basis of {c : sum_i c_i rows[i] = 0} over Q (rows: list of lists of Fractions)."""
    n = len(rows); m = len(rows[0])
    A = [[rows[i][k] for i in range(n)] for k in range(m)]   # m x n
    piv = []; r = 0
    A = [list(x) for x in A]
    for c in range(n):
        pr = next((i for i in range(r, m) if A[i][c] != 0), None)
        if pr is None:
            continue
        A[r], A[pr] = A[pr], A[r]
        pv = A[r][c]; A[r] = [x / pv for x in A[r]]
        for i in range(m):
            if i != r and A[i][c] != 0:
                f = A[i][c]; A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        v = [Fr(0)] * n; v[fc] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -A[i][fc]
        basis.append(v)
    return r, basis

def main():
    t0 = time.time()
    ring = json.load(open(sys.argv[1])); free = json.load(open(sys.argv[2])); outp = sys.argv[3]
    mon1 = [tuple(m_) for m_ in ring["monomials"]["1"]]
    permv = [mon1.index(tuple(1 if t == i else 0 for t in range(6))) for i in range(6)]
    Lex = [[Fr(r[permv[i]]) for i in range(6)] for r in ring["L_exact"]]
    Lm = np.array([[SC.red(x, p) for x in r] for r in Lex], dtype=np.int64)
    mon2 = [tuple(m_) for m_ in ring["monomials"]["2"]]
    Qex = [[Fr(x) for x in r] for r in ring["Q_exact"]]            # over mon2
    classes = [c["labels"] for c in ring["classes"]]
    forms = ring["forms_mod_p"]
    dm = {d: SF.deriv_mats(forms[d], int(d)) for d in sorted(forms, key=int) if forms[d]}
    G = SC.group(); R = [np.array(SC.rho_mod(g), dtype=np.int64) for g in G]
    pts = [f["omega"] for f in free["free_r1_fail"]]
    res = []
    for om in pts:
        X = np.array([om], dtype=np.int64)
        rows = []
        for d in dm:
            md1, Cs = dm[d]
            Mv = SF.eval_monos(X, md1)
            for fi in range(Cs[0].shape[1]):
                rows.append([int((Mv @ Cs[i])[0, fi] % p) for i in range(6)])
        r_forms = rank_mod(rows)
        subs = []
        for C in classes:
            parts = {}
            for lam in C:
                parts.setdefault(int(Lm[lam] @ X[0] % p), []).append(lam)
            subs += [sorted(v) for _, v in sorted(parts.items())]
        Lam = [[sum(Lex[l][k] for l in s) for k in range(6)] for s in subs]
        Lam_m = [[SC.red(x, p) for x in r] for r in Lam]
        rowsV = rows + Lam_m
        r_V = rank_mod(rowsV)
        rQ, ker = kernel_Q(Lam)
        rP = rank_mod(Lam_m)
        sat = rQ == rP
        rowsV2 = list(rowsV)
        nrel = 0
        if sat:
            for c in ker:
                # clear denominators to a primitive Z_(17) vector (denominators are 17-units after saturation)
                for x in c:
                    assert x.denominator % p != 0
                cm = [SC.red(x, p) for x in c]
                if not any(cm):
                    continue
                # q = sum_s c_s sum_{lambda in s} Q_lambda ; gradient at omega mod p
                qv = [Fr(0)] * len(mon2)
                for s_, cs in zip(subs, c):
                    if cs == 0:
                        continue
                    for l in s_:
                        qv = [a + cs * b for a, b in zip(qv, Qex[l])]
                grad = [0] * 6
                for j, m_ in enumerate(mon2):
                    cq = SC.red(qv[j], p)
                    if not cq:
                        continue
                    for i in range(6):
                        if m_[i]:
                            e = list(m_); e[i] -= 1
                            val = 1
                            for k in range(6):
                                val = val * pow(om[k], e[k], p) % p
                            grad[i] = (grad[i] + cq * m_[i] * val) % p
                rowsV2.append(grad); nrel += 1
        r_V2 = rank_mod(rowsV2)
        res.append({"omega": om, "rank_forms": r_forms, "rank_with_V": r_V, "Lam_rank_Q": rQ, "Lam_rank_p": rP,
                    "saturated": sat, "relations": nrel, "rank_with_V2": r_V2,
                    "sub_class_sizes": [len(s) for s in subs]})
    # G x F* closure of the failing set
    S_ = {tuple(o) for o in pts}
    def normal(v):
        v = [int(x) % p for x in v]
        j = next(i for i in range(6) if v[i])
        iv = pow(v[j], -1, p)
        return tuple(x * iv % p for x in v)
    closed = all(normal(list((M_ @ np.array(o)) % p)) in S_ for o in pts for M_ in R)
    classes_ = set()
    for o in pts:
        classes_.add(min(normal(list((M_ @ np.array(o)) % p)) for M_ in R))
    out = {"p": p, "centre": SC.CENTRE, "points": len(pts), "set_closed_under_G": closed, "GxFstar_classes": len(classes_),
           "class_reps": sorted(map(list, classes_)),
           "all_pass_with_V2": all(r["rank_with_V2"] == 6 for r in res),
           "rank_with_V_histogram": {str(k): sum(1 for r in res if r["rank_with_V"] == k) for k in range(7)},
           "rank_with_V2_histogram": {str(k): sum(1 for r in res if r["rank_with_V2"] == k) for k in range(7)},
           "all_saturated": all(r["saturated"] for r in res),
           "results": res, "console_window": ctypes.windll.kernel32.GetConsoleWindow(),
           "seconds": round(time.time() - t0, 1)}
    json.dump(out, open(outp, "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("results",)}))

if __name__ == "__main__":
    main()
