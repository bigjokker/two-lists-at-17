# op_sq_own.py -- Opus R232. Own recomputation at the square with two zero vectors (B37041).
# Stages (method recorded in FREEZE_METHOD.md before the runs):
#   ring   OUT_RING.json                     exact list ring to degree 6, ranks over Q and mod 17, certified forms
#   census OUT_CENSUS.json                   own G x F* class reduction of all projective points
#   free   RING CENSUS OUT_FREE.json         Jacobians at all free classes (forms; + Lemma V; + V2)
#   stab   RING CENSUS OUT_STAB.json         Lemma S at all classes with stabiliser (forms + V; variant + V2)
# Own code; uses my R231 helpers op_series.py (series over Q) and op_f17.py (F_17), and lemma_m_exact.py (chart,
# group).  usage: python -I -B op_sq_own.py STAGE ARGS...
import sys, os, json, time, itertools, ctypes, math
from fractions import Fraction as Fr
import numpy as np
import flint
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from op_series import Ring
import op_f17 as F
import lemma_m_exact as M

P = 17
D = 6
BW = M.mat(M.CENTRES["square"]["BW"])
BN = M.mat(M.CENTRES["square"]["BN"])
LABELS = M.LABELS
XV = M.XV


def console():
    try:
        return ctypes.windll.kernel32.GetConsoleWindow()
    except Exception:
        return None


# ---------------- series with degree buckets ----------------
class BRing(Ring):
    def mul(self, a, b):
        Dm, deg = self.D, self.deg
        ba, bb = {}, {}
        for k, v in a.items():
            ba.setdefault(deg[k], []).append((k, v))
        for k, v in b.items():
            bb.setdefault(deg[k], []).append((k, v))
        out = {}
        for da, la in ba.items():
            for db, lb in bb.items():
                if da + db > Dm:
                    continue
                for ka, va in la:
                    for kb, vb in lb:
                        k = ka + kb
                        out[k] = out.get(k, Fr(0)) + va * vb
        return {k: v for k, v in out.items() if v != 0}


def values_series(R):
    U = []
    for r in range(2):
        row = []
        for j in range(6):
            co = [Fr(0)] * 6
            for q in range(3):
                co[3 * r + q] = BN[q][j]
            row.append(R.lin(co, BW[r][j]))
        U.append(row)
    def dsum(lst):
        out = {}
        for x in lst:
            out = R.add(out, x)
        return out
    Gm = [[dsum([R.mul(U[a][j], U[b][j]) for j in range(6)]) for b in range(2)] for a in range(2)]
    det = R.sub(R.mul(Gm[0][0], Gm[1][1]), R.mul(Gm[0][1], Gm[1][0]))
    di = R.inv(det)
    adj = [[Gm[1][1], R.scale(Gm[0][1], -1)], [R.scale(Gm[1][0], -1), Gm[0][0]]]
    Ginv = [[R.mul(adj[a][b], di) for b in range(2)] for a in range(2)]
    vals, checks = [], []
    for x in XV:
        A = [dsum([R.scale(U[a][j], x[j]) for j in range(6) if x[j]]) for a in range(2)]
        v = {}
        w = {}
        for a in range(2):
            for b in range(2):
                v = R.add(v, R.mul(R.mul(A[a], Ginv[a][b]), A[b]))
                w = R.add(w, R.mul(R.mul(A[a], adj[a][b]), A[b]))
        # identity v det = A^T adj A modulo degree 7
        checks.append(R.sub(R.mul(v, det), w) == {})
        vals.append(v)
    assert all(checks), "series identity failed"
    return vals


def stage_ring(outp):
    t0 = time.time()
    R = BRing(6, D)
    vals = values_series(R)
    base = [R.const_term(v) for v in vals]
    classes = {}
    for k in range(21):
        classes.setdefault((len(LABELS[k]), base[k]), []).append(k)
    cls = [{"list": "singletons" if key[0] == 1 else "pairs", "base": str(key[1]), "labels": lab}
           for key, lab in sorted(classes.items(), key=lambda kv: (kv[0][0], kv[0][1]))]
    for lst in ("singletons", "pairs"):
        res = [M.red(Fr(c["base"])) for c in cls if c["list"] == lst]
        assert len(set(res)) == len(res), "base residues of one list not distinct mod 17"
    gens = []
    for c in cls:
        cb = Fr(c["base"])
        sh = [R.sub(vals[k], R.const(cb)) for k in c["labels"]]
        pw = [dict(s) for s in sh]
        for k in range(1, min(len(c["labels"]), D) + 1):
            if k > 1:
                pw = [R.mul(pw[i], sh[i]) for i in range(len(sh))]
            g = {}
            for x in pw:
                g = R.add(g, x)
            g.pop(0, None)
            gens.append({"class": cls.index(c), "k": k, "series": g,
                         "order": min((R.deg[m] for m in g), default=99)})
    assert all(g["order"] >= 2 for g in gens), "a generator with a linear part (T^G should be 0)"
    ng = len(gens)
    words = []
    for L in (1, 2, 3):
        for w in itertools.combinations_with_replacement(range(ng), L):
            f = gens[w[0]]["series"]
            for i in w[1:]:
                f = R.mul(f, gens[i]["series"])
            words.append((w, f))
    mons = [m for m in R.mons if R.deg[R.enc(m)] >= 1]
    codes = [R.enc(m) for m in mons]
    degs = [sum(m) for m in mons]
    rows = []
    for w, f in words:
        den = 1
        for v in f.values():
            den = den * v.denominator // math.gcd(den, v.denominator)
        assert den % P, "a word is not 17-integral"
        rows.append([int(f.get(c, Fr(0)) * den) for c in codes])
    ranks = {}
    for cut in range(1, D + 1):
        cols = [j for j in range(len(mons)) if degs[j] <= cut]
        sub = [[r[j] for j in cols] for r in rows]
        rq = flint.fmpz_mat(sub).rank()
        rp = flint.nmod_mat([[x % P for x in r] for r in sub], P).rank()
        ranks[cut] = (int(rq), int(rp))
    Mp = flint.nmod_mat([[x % P for x in r] for r in rows], P)
    Rr, rk = Mp.rref()
    forms = {}
    for i in range(int(rk)):
        rowv = [int(Rr[i, j]) for j in range(len(mons))]
        c = next(j for j, x in enumerate(rowv) if x)
        d = degs[c]
        forms.setdefault(d, []).append([rowv[j] for j in range(len(mons)) if degs[j] == d])
    cert = {}
    for d in range(2, D + 1):
        cert[d] = ranks[d - 1][0] == ranks[d - 1][1]
    LQ = []
    for v in vals:
        L = [str(v.get(R.enc(tuple(int(i == j) for j in range(6))), Fr(0))) for i in range(6)]
        Qd = {"".join(map(str, R.dec[k])): str(c) for k, c in v.items() if R.deg[k] == 2}
        LQ.append({"L": L, "Q": Qd})
    out = {"program": "op_sq_own.py ring", "author": "Opus R232", "D": D, "classes": cls,
           "generators": [{"class": g["class"], "k": g["k"], "order": g["order"]} for g in gens],
           "words": len(words), "ranks_Q_vs_17": {str(k): v for k, v in ranks.items()},
           "cumulative_rank_17": [ranks[d][1] for d in range(2, D + 1)],
           "gr": {str(d): len(v) for d, v in sorted(forms.items())}, "certified": {str(d): v for d, v in cert.items()},
           "monomials": {str(d): ["".join(map(str, m)) for m in mons if sum(m) == d] for d in range(1, D + 1)},
           "forms_mod17": {str(d): v for d, v in sorted(forms.items())}, "labels": LQ,
           "base_values": [str(b) for b in base], "seconds": round(time.time() - t0, 1), "console_window": console()}
    json.dump(out, open(outp, "x", encoding="utf-8"), indent=0)
    print(json.dumps({k: out[k] for k in ("words", "ranks_Q_vs_17", "cumulative_rank_17", "gr", "certified", "seconds")}))


# ---------------- group, projective points ----------------
def group_mod():
    G = M.group(BW, BN)
    return G, [np.array([[M.red(x) for x in r] for r in g["rho"]], dtype=np.int64) for g in G]


INV = np.array([0] + [pow(a, P - 2, P) for a in range(1, P)], dtype=np.int64)
PW = np.array([P ** i for i in range(6)], dtype=np.int64)


def proj_points():
    blocks = []
    for k in range(6):
        n_free = 5 - k
        idx = np.arange(P ** n_free, dtype=np.int64)
        X = np.zeros((len(idx), 6), dtype=np.int64)
        X[:, k] = 1
        for i in range(n_free):
            X[:, k + 1 + i] = (idx // (P ** i)) % P
        blocks.append(X)
    return np.concatenate(blocks)


def normalise(Y):
    nz = Y != 0
    first = nz.argmax(axis=1)
    lead = Y[np.arange(len(Y)), first]
    return (Y * INV[lead][:, None]) % P


def stage_census(outp):
    t0 = time.time()
    G, Rm = group_mod()
    X = proj_points()
    assert len(X) == (P ** 6 - 1) // (P - 1)
    canon = np.full(len(X), np.iinfo(np.int64).max, dtype=np.int64)
    stab = np.zeros(len(X), dtype=np.int64)
    pstab = np.zeros(len(X), dtype=np.int64)
    code = X @ PW
    for R in Rm:
        Y = (X @ R.T) % P
        stab += (Y == X).all(axis=1)
        Yn = normalise(Y)
        cy = Yn @ PW
        pstab += (cy == code)
        np.minimum(canon, cy, out=canon)
    free = stab == 1
    fc, finv, fcnt = np.unique(canon[free], return_inverse=True, return_counts=True)
    sc, scnt = np.unique(canon[~free], return_counts=True)
    def decode(c):
        return [int((c // P ** i) % P) for i in range(6)]
    srep = [decode(c) for c in sc]
    sorders = []
    for w in srep:
        wv = np.array(w, dtype=np.int64)
        sorders.append(int(sum(1 for R in Rm if ((R @ wv) % P == wv).all())))
    hist = {}
    for o in sorders:
        hist[str(o)] = hist.get(str(o), 0) + 1
    out = {"program": "op_sq_own.py census", "author": "Opus R232", "group_order": len(G),
           "projective_points": int(len(X)), "free_points": int(free.sum()), "stab_points": int((~free).sum()),
           "free_classes": int(len(fc)), "stab_classes": int(len(sc)), "stab_class_orders": hist,
           "stab_class_points_hist": {str(k): int(v) for k, v in zip(*np.unique(scnt, return_counts=True))},
           "free_class_points_hist": {str(k): int(v) for k, v in zip(*np.unique(fcnt, return_counts=True))},
           "stab_reps": srep, "stab_rep_orders": sorders,
           "free_reps_codes": [int(c) for c in fc], "free_rep_points": [int(c) for c in fcnt],
           "seconds": round(time.time() - t0, 1), "console_window": console()}
    json.dump(out, open(outp, "x", encoding="utf-8"))
    print(json.dumps({k: v for k, v in out.items() if k not in ("stab_reps", "stab_rep_orders", "free_reps_codes",
                                                              "free_rep_points")}))


# ---------------- forms ----------------
def mono_list(ring, d):
    return [tuple(int(ch) for ch in s) for s in ring["monomials"][str(d)]]


def load_forms(ring):
    forms = []
    for d in ("2", "4", "6"):
        if ring["certified"][d] is not True:
            raise SystemExit("degree %s not certified" % d)
        for row in ring["forms_mod17"].get(d, []):
            forms.append((int(d), np.array(row, dtype=np.int64)))
    return forms


def grad_mats(ring, d, rows):
    """C[i]: (M_{d-1} x nforms) with grad_i h(x) = monomials_{d-1}(x) @ C[i]."""
    md = mono_list(ring, d)
    md1 = mono_list(ring, d - 1)
    idx1 = {m: j for j, m in enumerate(md1)}
    Cs = []
    for i in range(6):
        C = np.zeros((len(md1), len(rows)), dtype=np.int64)
        for f, r in enumerate(rows):
            for j, m in enumerate(md):
                if r[j] and m[i]:
                    e = list(m); e[i] -= 1
                    C[idx1[tuple(e)], f] = (C[idx1[tuple(e)], f] + int(r[j]) * m[i]) % P
        Cs.append(C)
    return md1, Cs


def mono_vals(X, md):
    pw = [[np.ones(len(X), dtype=np.int64)] for _ in range(6)]
    for i in range(6):
        for k in range(1, 8):
            pw[i].append((pw[i][-1] * X[:, i]) % P)
    out = np.ones((len(X), len(md)), dtype=np.int64)
    for j, m in enumerate(md):
        v = np.ones(len(X), dtype=np.int64)
        for i in range(6):
            if m[i]:
                v = (v * pw[i][m[i]]) % P
        out[:, j] = v
    return out


def batch_rank(J):
    """J: (N, k, n) mod P; rank of each k x n matrix."""
    J = J.copy() % P
    N, k, n = J.shape
    rk = np.zeros(N, dtype=np.int64)
    used = np.zeros((N, k), dtype=bool)
    for c in range(n):
        cand = (J[:, :, c] != 0) & ~used
        has = cand.any(axis=1)
        idx = np.nonzero(has)[0]
        if len(idx) == 0:
            continue
        r = cand[idx].argmax(axis=1)
        prow = J[idx, r, :]
        prow = (prow * INV[prow[:, c]][:, None]) % P
        f = J[idx, :, c].copy()
        J[idx] = (J[idx] - f[:, :, None] * prow[:, None, :]) % P
        used[idx, r] = True
        rk[idx] += 1
    return rk


def exact_LQ(ring):
    Ls, Qs = [], []
    for lab in ring["labels"]:
        Ls.append([Fr(x) for x in lab["L"]])
        Qs.append({tuple(int(ch) for ch in k): Fr(v) for k, v in lab["Q"].items()})
    return Ls, Qs


def subclasses(ring, Ls, x):
    out = []
    for c in ring["classes"]:
        parts = {}
        for k in c["labels"]:
            parts.setdefault(sum(M.red(a) * b for a, b in zip(Ls[k], x)) % P, []).append(k)
        out += [sorted(v) for _, v in sorted(parts.items())]
    return out


def v2_relations(Ls, Qs, subs):
    """exact relations sum_s c_s Lam_s = 0 (rational kernel, primitive 17-integral rows) and saturation flag."""
    Lam = [[sum(Ls[k][i] for k in s) for i in range(6)] for s in subs]
    n = len(Lam)
    # left kernel over Q: solve c Lam = 0
    A = [[Lam[s][i] for s in range(n)] for i in range(6)]      # 6 x n, kernel of A
    Mtx = [list(r) for r in A]
    piv = []; rk = 0
    for c in range(n):
        pr = next((i for i in range(rk, 6) if Mtx[i][c] != 0), None)
        if pr is None:
            continue
        Mtx[rk], Mtx[pr] = Mtx[pr], Mtx[rk]
        pv = Mtx[rk][c]; Mtx[rk] = [v / pv for v in Mtx[rk]]
        for i in range(6):
            if i != rk and Mtx[i][c] != 0:
                f = Mtx[i][c]; Mtx[i] = [a - f * b for a, b in zip(Mtx[i], Mtx[rk])]
        piv.append(c); rk += 1
    freec = [c for c in range(n) if c not in piv]
    kern = []
    for fc in freec:
        v = [Fr(0)] * n; v[fc] = Fr(1)
        for i, c in enumerate(piv):
            v[c] = -Mtx[i][fc]
        den = 1
        for a in v:
            den = den * a.denominator // math.gcd(den, a.denominator)
        iv = [int(a * den) for a in v]
        g = 0
        for a in iv:
            g = math.gcd(g, a)
        iv = [a // g for a in iv]
        kern.append(iv)
    rank_q = rk
    rank_p = int(flint.nmod_mat([[M.red(a) for a in r] for r in Lam], P).rank()) if Lam else 0
    qs = []
    for c in kern:
        q = {}
        for s_i, s in enumerate(subs):
            if c[s_i]:
                for k in s:
                    for m, v in Qs[k].items():
                        q[m] = q.get(m, Fr(0)) + c[s_i] * v
        qs.append({m: v for m, v in q.items() if v != 0})
    return qs, rank_q == rank_p, Lam


def grad_quad(q, x):
    g = [0] * 6
    for m, v in q.items():
        vv = M.red(v)
        for i in range(6):
            if m[i]:
                e = list(m); e[i] -= 1
                t = vv * m[i]
                for j in range(6):
                    if e[j]:
                        t = t * pow(x[j], e[j], P)
                g[i] = (g[i] + t) % P
    return g


def stage_free(ringf, cenf, outp):
    t0 = time.time()
    ring = json.load(open(ringf, encoding="utf-8")); cen = json.load(open(cenf, encoding="utf-8"))
    forms = load_forms(ring)
    Ls, Qs = exact_LQ(ring)
    bydeg = {}
    for d, r in forms:
        bydeg.setdefault(d, []).append(r)
    gm = {d: grad_mats(ring, d, rows) for d, rows in bydeg.items()}
    codes = np.array(cen["free_reps_codes"], dtype=np.int64)
    npts = np.array(cen["free_rep_points"], dtype=np.int64)
    X = ((codes[:, None] // PW[None, :]) % P).astype(np.int64)
    rk = np.zeros(len(X), dtype=np.int64)
    for s0 in range(0, len(X), 5000):
        Xc = X[s0:s0 + 5000]
        blocks = []
        for d, (md1, Cs) in gm.items():
            Mv = mono_vals(Xc, md1)
            blocks.append(np.stack([(Mv @ C) % P for C in Cs], axis=2))
        rk[s0:s0 + 5000] = batch_rank(np.concatenate(blocks, axis=1))
    bad = np.nonzero(rk < 6)[0]
    hist0 = {str(k): int(v) for k, v in zip(*np.unique(rk, return_counts=True))}
    details = []
    for i in bad:
        x = [int(a) for a in X[i]]
        rows = []
        for d, (md1, Cs) in gm.items():
            Mv = mono_vals(np.array([x], dtype=np.int64), md1)
            for f in range(Cs[0].shape[1]):
                rows.append([int((Mv @ C)[0, f] % P) for C in Cs])
        r0 = F.rank(rows)
        subs = subclasses(ring, Ls, x)
        vrows = [[M.red(sum(Ls[k][j] for k in s)) for j in range(6)] for s in subs]
        r1 = F.rank(rows + vrows)
        qs, sat, _ = v2_relations(Ls, Qs, subs)
        v2rows = [grad_quad(q, x) for q in qs]
        r2 = F.rank(rows + vrows + v2rows)
        details.append({"rep": x, "projective_points": int(npts[i]), "rank_forms": r0, "rank_with_V": r1,
                        "rank_with_V2": r2, "V2_relations": len(qs), "lattice_saturated": sat,
                        "sub_class_sizes": sorted(len(s) for s in subs)})
    out = {"program": "op_sq_own.py free", "author": "Opus R232", "free_classes": int(len(X)),
           "free_points": int(npts.sum()), "rank_forms_histogram_classes": hist0,
           "deficient_classes_forms": int(len(bad)), "deficient_points_forms": int(npts[bad].sum()),
           "deficient_classes_after_V": sum(1 for d in details if d["rank_with_V"] < 6),
           "deficient_points_after_V": sum(d["projective_points"] for d in details if d["rank_with_V"] < 6),
           "deficient_classes_after_V2": sum(1 for d in details if d["rank_with_V2"] < 6),
           "all_saturated": all(d["lattice_saturated"] for d in details),
           "details": details, "seconds": round(time.time() - t0, 1), "console_window": console()}
    json.dump(out, open(outp, "x", encoding="utf-8"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "details"}))


# ---------------- Lemma S at classes with stabiliser ----------------
_TC = {}


def _tc_plan(ring, d, k):
    key = (d, k)
    if key not in _TC:
        md = mono_list(ring, d)
        mk = F.monomials(6, k)
        idxk = {m: j for j, m in enumerate(mk)}
        A_, MU, BIN, E = [], [], [], []
        for a, m in enumerate(md):
            for mu in mk:
                if all(mu[i] <= m[i] for i in range(6)):
                    c = 1
                    for i in range(6):
                        c *= math.comb(m[i], mu[i])
                    A_.append(a); MU.append(idxk[mu]); BIN.append(c % P); E.append([m[i] - mu[i] for i in range(6)])
        _TC[key] = (len(md), mk, np.array(A_, dtype=np.int64), np.array(MU, dtype=np.int64),
                    np.array(BIN, dtype=np.int64), np.array(E, dtype=np.int64))
    return _TC[key]


def translate_components(ring, d, rows, x, maxd):
    """homogeneous components of degrees 1..maxd of h(x + xi) for each form row of degree d (mod P)."""
    pw = np.ones((6, 8), dtype=np.int64)
    for i in range(6):
        for e in range(1, 8):
            pw[i, e] = (pw[i, e - 1] * x[i]) % P
    out = {}
    R_ = np.array(rows, dtype=np.int64)
    for k in range(1, min(d, maxd) + 1):
        nmd, mk, A_, MU, BIN, E = _tc_plan(ring, d, k)
        vals = BIN.copy()
        for i in range(6):
            vals = (vals * pw[i, E[:, i]]) % P
        T = np.zeros((nmd, len(mk)), dtype=np.int64)
        np.add.at(T, (A_, MU), vals)
        out[k] = ((R_ @ (T % P)) % P, mk)
    return out


_INVCACHE = {}


def inv_ring(Hidx, Rm, maxd):
    key = (tuple(Hidx), maxd)
    if key not in _INVCACHE:
        mats = [[[int(a) for a in r] for r in Rm[i]] for i in Hidx]
        _INVCACHE[key] = F_InvRing(mats, 6, maxd)
    return _INVCACHE[key]


class F_InvRing:
    def __init__(self, mats, n, maxd):
        self.n = n
        self.inv, self.mons, self.dec = {}, {}, {}
        for d in range(1, maxd + 1):
            b, m = F.invariant_basis(mats, n, d)
            self.inv[d], self.mons[d] = b, m
        self.dec[1] = []
        for d in range(2, maxd + 1):
            prods = []
            for a in range(1, d):
                bdeg = d - a
                if a > bdeg:
                    break
                for u in self.inv[a]:
                    for v in self.inv[bdeg]:
                        prods.append(F.pvec(F.pmul(F.vec2p(u, self.mons[a]), F.vec2p(v, self.mons[bdeg])), self.mons[d]))
            self.dec[d] = F.rref(prods, len(self.mons[d]))[0] if prods else []
        self.cot = {d: len(self.inv[d]) - len(self.dec[d]) for d in range(1, maxd + 1)}
        self.mats = mats

    def normal_form(self, vec, d):
        v = [x % P for x in vec]
        for r in self.dec[d]:
            c = next(i for i, x in enumerate(r) if x)
            if v[c]:
                f = v[c]
                v = [(a - f * b) % P for a, b in zip(v, r)]
        return v


def stage_stab(ringf, cenf, outp):
    t0 = time.time()
    ring = json.load(open(ringf, encoding="utf-8")); cen = json.load(open(cenf, encoding="utf-8"))
    forms = load_forms(ring)
    Ls, Qs = exact_LQ(ring)
    G, Rm = group_mod()
    bydeg = {}
    for d, r in forms:
        bydeg.setdefault(d, []).append(r)
    results = []
    inv_checked = 0
    for ci, x in enumerate(cen["stab_reps"]):
        xv = np.array(x, dtype=np.int64)
        Hidx = [i for i, R in enumerate(Rm) if ((R @ xv) % P == xv).all()]
        maxd = len(Hidx)
        IR = inv_ring(Hidx, Rm, maxd)
        rows_by_var = {"forms": [], "V": [], "V2": []}
        # translates of the certified forms
        for d, rows in bydeg.items():
            comps = translate_components(ring, d, rows, x, maxd)
            for f in range(len(rows)):
                vec = []
                for k in range(1, maxd + 1):
                    if k in comps:
                        mat_, mk = comps[k]
                        poly = {mk[j]: int(mat_[f, j]) for j in range(len(mk)) if mat_[f, j]}
                    else:
                        poly = {}
                    vec += IR.normal_form(F.pvec(poly, IR.mons[k]), k)
                rows_by_var["forms"].append(vec)
        # Lemma V power sums (reductions)
        subs = subclasses(ring, Ls, x)
        for s in subs:
            for kk in range(1, min(len(s), maxd) + 1):
                poly = {}
                for lam in s:
                    lin = {tuple(int(j == i) for j in range(6)): M.red(Ls[lam][i]) for i in range(6) if M.red(Ls[lam][i])}
                    poly = F.padd(poly, F.ppow(lin, kk, 6))
                vec = []
                for k in range(1, maxd + 1):
                    vec += IR.normal_form(F.pvec(poly if k == kk else {}, IR.mons[k]), k)
                rows_by_var["V"].append(vec)
        # V2 translates q(x + xi) - q(x)
        qs, sat, _ = v2_relations(Ls, Qs, subs)
        for q in qs:
            g = grad_quad(q, x)
            lin = {tuple(int(j == i) for j in range(6)): g[i] for i in range(6) if g[i]}
            quad = {m: M.red(v) for m, v in q.items() if M.red(v)}
            vec = []
            for k in range(1, maxd + 1):
                vec += IR.normal_form(F.pvec(lin if k == 1 else (quad if k == 2 else {}), IR.mons[k]), k)
            rows_by_var["V2"].append(vec)
        if ci < 60:   # invariance self-check of the inputs (translates and V sums) on a sample of classes
            for k in (1, 2):
                for d, rows in list(bydeg.items())[:1]:
                    comps = translate_components(ring, d, rows[:2], x, maxd)
                    if k in comps:
                        mat_, mk = comps[k]
                        poly = {mk[j]: int(mat_[0, j]) for j in range(len(mk)) if mat_[0, j]}
                        assert F.reynolds(poly, IR.mats) == poly, "translate not H-invariant"
                        inv_checked += 1
        qdim = sum(IR.cot[k] for k in range(1, maxd + 1))
        r_fv = F.rank(rows_by_var["forms"] + rows_by_var["V"]) if rows_by_var["forms"] else 0
        r_fv2 = F.rank(rows_by_var["forms"] + rows_by_var["V"] + rows_by_var["V2"])
        r_f = F.rank(rows_by_var["forms"])
        results.append({"rep": x, "H": [list(G[i]["perm"]) for i in Hidx], "order": maxd, "aH": IR.cot[1],
                        "cotangent_dim": qdim, "rank_forms": r_f, "rank_forms_V": r_fv, "rank_forms_V_V2": r_fv2,
                        "pass_forms_V": r_fv == qdim, "pass_forms_V_V2": r_fv2 == qdim,
                        "V2_relations": len(qs), "V_lattice_saturated": sat})
    fails = [r for r in results if not r["pass_forms_V"]]
    fails2 = [r for r in results if not r["pass_forms_V_V2"]]
    out = {"program": "op_sq_own.py stab", "author": "Opus R232", "classes": len(results),
           "pass_forms_V": len(results) - len(fails), "fail_forms_V": len(fails),
           "pass_forms_V_V2": len(results) - len(fails2), "fail_forms_V_V2": len(fails2),
           "failures_forms_V": [r["rep"] for r in fails], "failures_forms_V_V2": [r["rep"] for r in fails2],
           "invariance_checks": inv_checked, "results": results,
           "seconds": round(time.time() - t0, 1), "console_window": console()}
    json.dump(out, open(outp, "x", encoding="utf-8"), indent=0)
    print(json.dumps({k: v for k, v in out.items() if k != "results"}))


def main():
    st = sys.argv[1]
    if st == "ring":
        stage_ring(sys.argv[2])
    elif st == "census":
        stage_census(sys.argv[2])
    elif st == "free":
        stage_free(sys.argv[2], sys.argv[3], sys.argv[4])
    elif st == "stab":
        stage_stab(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
