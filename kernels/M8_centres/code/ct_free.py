# ct_free.py -- Claude (lead) R229. Free-direction test at an isolated rational centre (CT_CENTRE).
# Copied from my R228 sq_free.py; changes: chart module ct_common, all certified degrees 2..6 (not only even ones),
# any group order, point counts x 16 = (p - 1) scalars.
# At every projective point omega of F_17^6 (first nonzero coordinate 1) compute
#   r0 = rank mod 17 of the gradients at omega of ALL certified leading forms (bases of gr_2, gr_4, gr_6 from
#        sq_ring.py), and
#   r1 = rank after adding the Lemma V rows (for each class with exact base value, the sums of the first-order
#        parts L over the sub-classes of labels with equal residue L(omega)).
# The stabiliser of omega in G (16 matrices from sq_census / sq_common) is computed for each point.  Counts are
# reported for free points and for points with stabiliser separately, in projective points and in points
# (x 16).  Lists every free projective point with r1 < 6 (needs Lemma V2 or more).
# usage: sq_free.py RING.json OUT.json
import sys, os, json, time, ctypes, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ct_common as SC

p = SC.P_

def monos(d):
    return [e for e in itertools.product(range(d + 1), repeat=6) if sum(e) == d]

def deriv_mats(forms, d):
    """for a list of degree-d forms (coefficient rows over monos(d)), return 6 matrices C_i of shape
    (len(monos(d-1)), nforms) with d/dt_i form = monos(d-1) . C_i (mod p)."""
    md = monos(d); md1 = monos(d - 1)
    idx1 = {m_: j for j, m_ in enumerate(md1)}
    Cs = []
    for i in range(6):
        C = np.zeros((len(md1), len(forms)), dtype=np.int64)
        for fi, f in enumerate(forms):
            for j, m_ in enumerate(md):
                c = f[j] % p
                if c and m_[i] > 0:
                    e = list(m_); e[i] -= 1
                    C[idx1[tuple(e)], fi] = (C[idx1[tuple(e)], fi] + c * m_[i]) % p
        Cs.append(C)
    return md1, Cs

def eval_monos(X, md):
    n = X.shape[0]
    out = np.ones((n, len(md)), dtype=np.int64)
    pw = [np.ones(n, dtype=np.int64)]
    for k in range(1, 7):
        pw.append(pw[-1] * 0 + 1)
    P = [[(X[:, i] ** k) % p for k in range(7)] for i in range(6)]
    for j, m_ in enumerate(md):
        v = np.ones(n, dtype=np.int64)
        for i in range(6):
            if m_[i]:
                v = v * P[i][m_[i]] % p
        out[:, j] = v
    return out

def batch_rank(J):
    """J: (n, k, 6) int64 mod p -> rank per point."""
    J = J.copy() % p
    n, k, m = J.shape
    rank = np.zeros(n, dtype=np.int64)
    used = np.zeros((n, k), dtype=bool)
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

def proj_points():
    for j in range(6):
        k = 5 - j
        n = p ** k
        codes = np.arange(n, dtype=np.int64)
        tail = np.stack([(codes // p ** i) % p for i in range(k)], axis=1) if k else np.zeros((1, 0), dtype=np.int64)
        X = np.zeros((n, 6), dtype=np.int64)
        X[:, j] = 1
        if k:
            X[:, j + 1:] = tail
        yield X

def main():
    t0 = time.time()
    ring = json.load(open(sys.argv[1])); outp = sys.argv[2]
    forms = ring["forms_mod_p"]
    dm = {}
    DEGS = sorted(forms, key=int)
    for d in DEGS:
        if forms[d]:
            md1, Cs = deriv_mats(forms[d], int(d))
            dm[d] = (md1, Cs)
    from fractions import Fraction as Fr
    Lex = [[Fr(x) for x in r] for r in ring["L_exact"]]
    # L_exact columns follow sq_ring's MON[1] order (itertools order: variable 5 first); map to t-order
    mon1 = [tuple(m_) for m_ in ring["monomials"]["1"]]
    permv = [mon1.index(tuple(1 if t == i else 0 for t in range(6))) for i in range(6)]
    Lm = np.array([[SC.red(r[permv[i]], p) for i in range(6)] for r in Lex], dtype=np.int64)      # (21, 6)
    for d in DEGS:
        assert [tuple(m_) for m_ in ring["monomials"][d]] == monos(int(d))
    classes = [c["labels"] for c in ring["classes"]]
    lin_classes = [c for c in classes if any(Lm[l].any() for l in c)]
    G = SC.group()
    R = [np.array(SC.rho_mod(g), dtype=np.int64) for g in G]
    # consistency: L_{s(lambda)}(rho xi) = L_lambda(xi) for every group element and label (equivariance)
    lab_index = {lab: k for k, lab in enumerate(SC.LABELS)}
    for g, M_ in zip(G, R):
        s_ = g["perm"]
        for k, lab in enumerate(SC.LABELS):
            k2 = lab_index[tuple(sorted(s_[i] for i in lab))]
            assert ((Lm[k2] @ M_) % p == Lm[k]).all(), ("equivariance of L", g["perm"], lab)
    # consistency: every form is G-invariant (random points)
    rng = np.random.default_rng(228)
    Xr = rng.integers(0, p, size=(50, 6))
    for d in dm:
        md = monos(int(d))
        F = np.array(forms[d], dtype=np.int64) % p
        v0 = (eval_monos(Xr, md) @ F.T) % p
        for M_ in R:
            v1 = (eval_monos((Xr @ M_.T) % p, md) @ F.T) % p
            assert (v0 == v1).all(), ("invariance of forms", d)
    stats = {"free": {"points": 0, "r0_lt6": 0, "r1_lt6": 0}, "stab": {"points": 0, "r0_lt6": 0, "r1_lt6": 0}}
    free_r1_fail = []
    free_r0_fail_examples = []
    hist_r0 = {}
    for X0 in proj_points():
        for s in range(0, X0.shape[0], 20000):
            X = X0[s:s + 20000]
            n = X.shape[0]
            rows = []
            for d in dm:
                md1, Cs = dm[d]
                Mv = eval_monos(X, md1)
                for i in range(6):
                    pass
                Jd = np.stack([(Mv @ Cs[i]) % p for i in range(6)], axis=2)    # (n, nforms, 6)
                rows.append(Jd)
            J0 = np.concatenate(rows, axis=1)
            r0 = batch_rank(J0)
            Vrows = []
            for c in lin_classes:
                Lc = Lm[c]                                   # (|C|, 6)
                res = (X @ Lc.T) % p                         # (n, |C|)
                same = (res[:, :, None] == res[:, None, :]).astype(np.int64)   # (n, |C|, |C|)
                Vrows.append(np.einsum('nab,bk->nak', same, Lc) % p)
            J1 = np.concatenate([J0] + Vrows, axis=1)
            r1 = batch_rank(J1)
            # stabiliser
            stabn = np.zeros(n, dtype=np.int64)
            for M_ in R:
                stabn += ((X @ M_.T) % p == X).all(axis=1)
            for kind, sel in (("free", stabn == 1), ("stab", stabn > 1)):
                stats[kind]["points"] += int(sel.sum())
                stats[kind]["r0_lt6"] += int((sel & (r0 < 6)).sum())
                stats[kind]["r1_lt6"] += int((sel & (r1 < 6)).sum())
            selr0 = (stabn == 1) & (r0 < 6)
            for i in np.nonzero(selr0)[0]:
                hist_r0[int(r0[i])] = hist_r0.get(int(r0[i]), 0) + 1
                if len(free_r0_fail_examples) < 200:
                    free_r0_fail_examples.append([int(v) for v in X[i]])
            for i in np.nonzero((stabn == 1) & (r1 < 6))[0]:
                free_r1_fail.append({"omega": [int(v) for v in X[i]], "r0": int(r0[i]), "r1": int(r1[i])})
    out = {"p": p, "projective_points": stats["free"]["points"] + stats["stab"]["points"],
           "stats_projective": stats,
           "centre": SC.CENTRE, "group_order": len(G),
           "stats_points_x16": {k: {kk: vv * (p - 1) for kk, vv in v.items()} for k, v in stats.items()},
           "free_r0_rank_histogram": hist_r0,
           "free_r0_fail_examples": free_r0_fail_examples,
           "free_r1_fail": free_r1_fail,
           "n_forms": {d: len(forms[d]) for d in forms},
           "console_window": ctypes.windll.kernel32.GetConsoleWindow(),
           "seconds": round(time.time() - t0, 1)}
    json.dump(out, open(outp, "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k not in ("free_r0_fail_examples",)})[:3000])

if __name__ == "__main__":
    main()
