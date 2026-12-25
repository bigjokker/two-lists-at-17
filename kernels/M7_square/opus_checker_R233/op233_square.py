# op233_square.py -- Opus R233 (method frozen in ../FREEZE_METHOD.md, sha256 in ../FREEZE_HASH.json).
# At the square B37041: W(a) all-words witnesses (finer algebra) at the eleven residual classes, Lemma S at each
# class with four function pools, and the second level (Lemma C at a direction) with complete enumeration at
# every class that still fails, with the third level where Lemma S fails at a second-level direction.
# Own code.  Imports only copies of my sealed R232 modules in ./lib (hashes asserted below).
# usage: python -I -B op233_square.py RING_OWN.json STAB_OWN.json OUT.json [ONLY_NAMES_COMMA_SEPARATED]
import sys, os, json, time, itertools, math, hashlib, ctypes
from fractions import Fraction as Fr
import numpy as np
import flint

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.join(HERE, "lib")
LIB_SHA = {"op_series.py": "f40543699b73f9832c956de7e8b44a4236a57cf302439787a6b8001ab920239a",
           "op_f17.py": "2da64da898f105a6a3a327c16702a6c63340b7198b0ab80dc96ed92cc5be104c",
           "lemma_m_exact.py": "f0d7d6f7ba1c1ee17584cdce624c725728344e546b5b9457881bc559a35decdb",
           "op_sq_own.py": "7c79e120464032c00fa71473852674e0678653e588651f9860b0d7c7e3060a31"}
INPUT_SHA = {"RING_OWN.json": "11c9e7b2438cf52cbc0c89613e2e82534065265062f89f6541884c37a65ac6ae",
             "STAB_OWN.json": "c9e2459a027138726c99a37e324e1727eefbd857f33e9cec721aeb92e2b575d7"}
for _f, _h in LIB_SHA.items():
    assert hashlib.sha256(open(os.path.join(LIB, _f), "rb").read()).hexdigest() == _h, "lib copy changed: " + _f
sys.path.insert(0, LIB)
import op_f17 as F
import lemma_m_exact as M
from op_sq_own import (BRing, values_series, translate_components, group_mod, F_InvRing, batch_rank,
                       v2_relations, grad_quad, exact_LQ)

if not __debug__:
    raise RuntimeError("run with assertions on")
P = 17
DF = 4            # finer algebra: words of weight <= 4, jets through degree 4
DS = 4            # second level: truncation degree
MAXDEPTH = 3      # levels below the root: direction (1), second level (2), third level (3)
INV = np.array([0] + [pow(a, P - 2, P) for a in range(1, P)], dtype=np.int64)

# the lead's eleven named representatives (as listed in my R232 SQUARE.md), with the role the lead's route gives
LEAD = [("W_11_2_1", [11, 2, 1, 0, 0, 0], "W(a)"), ("W_13_4_1", [13, 4, 1, 0, 0, 0], "W(a)"),
        ("W_15_15_1_16_1", [15, 15, 1, 16, 1, 0], "W(a)"),
        ("C_15_2", [15, 2, 0, 16, 1, 0], "second level"), ("C_14_3", [14, 3, 0, 16, 1, 0], "second level"),
        ("C_13_4", [13, 4, 0, 16, 1, 0], "second level"), ("C_12_5", [12, 5, 0, 16, 1, 0], "second level"),
        ("C_16_1", [16, 1, 0, 0, 0, 0], "second level"),
        ("SHORT_SWAP", [15, 15, 1, 0, 0, 1], "hand note"), ("THREE_FIXED", [0, 0, 1, 16, 1, 0], "hand note"),
        ("RECTANGLE", [16, 1, 0, 16, 1, 0], "rectangle")]


def console():
    try:
        return ctypes.windll.kernel32.GetConsoleWindow()
    except Exception:
        return None


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# ---------------------------------------------------------------- keys
PW6 = np.array([P ** i for i in range(6)], dtype=np.int64)


def normalise(v):
    v = [int(a) % P for a in v]
    nz = [a for a in v if a]
    if not nz:
        return v
    c = pow(nz[0], P - 2, P)
    return [(a * c) % P for a in v]


def code(v):
    return sum(int(a) * P ** i for i, a in enumerate(v))


def class_key(v, Rm):
    """least code of the normalised vector over G x F17*."""
    return min(code(normalise((R @ np.array(v, dtype=np.int64)) % P)) for R in Rm)


def orbit_key(v, mats):
    """least code of the vector over the group (vector orbit; no scaling)."""
    x = np.array(v, dtype=np.int64)
    return min(code(((np.array(A, dtype=np.int64) @ x) % P).tolist()) for A in mats)


# ---------------------------------------------------------------- small linear algebra mod P
def col_basis(Mx):
    n = len(Mx)
    cols = [[int(Mx[i][j]) % P for i in range(n)] for j in range(n)]
    Rr, piv = F.rref(cols, n)
    return [list(r) for r in Rr[:len(piv)]]


def minv(A):
    n = len(A)
    Mx = [[int(A[i][j]) % P for j in range(n)] + [int(i == j) for j in range(n)] for i in range(n)]
    Rr, piv = F.rref(Mx, 2 * n)
    assert piv[:n] == list(range(n)), "not invertible"
    return [r[n:] for r in Rr[:n]]


def split_basis(mats, n):
    """Reynolds projector E, fixed basis Ub, complement basis Vb, B = [Ub|Vb] (columns), block matrices on T'."""
    nh = len(mats)
    E = [[sum(int(A[i][j]) for A in mats) * pow(nh, -1, P) % P for j in range(n)] for i in range(n)]
    IE = [[((1 if i == j else 0) - E[i][j]) % P for j in range(n)] for i in range(n)]
    Ub, Vb = col_basis(E), col_basis(IE)
    a, m = len(Ub), len(Vb)
    assert a + m == n
    B = [[(Ub + Vb)[c][i] for c in range(n)] for i in range(n)]
    Bi = minv(B)
    blocks = []
    for A in mats:
        C = [[sum(Bi[i][k] * sum(int(A[k][l]) * B[l][j] for l in range(n)) for k in range(n)) % P for j in range(n)]
             for i in range(n)]
        assert all(C[i][j] == (1 if i == j else 0) for i in range(a) for j in range(a)), "fixed block not identity"
        assert all(C[i][j] == 0 for i in range(a) for j in range(a, n)), "not block diagonal"
        assert all(C[i][j] == 0 for i in range(a, n) for j in range(a)), "not block diagonal"
        blocks.append([row[a:] for row in C[a:]])
    return Ub, Vb, B, blocks


# ---------------------------------------------------------------- polynomial helpers
def trunc(f, d):
    return {k: v for k, v in f.items() if sum(k) <= d}


def homog(f, d):
    return {k: v for k, v in f.items() if sum(k) == d}


def polys_to_eval(polys):
    out = {}
    for j, f in enumerate(polys):
        for m, c in f.items():
            d = sum(m)
            out.setdefault(d, {})
            out[d].setdefault(m, [0] * len(polys))
            out[d][m][j] = (out[d][m][j] + c) % P
    res = []
    for d, mm in sorted(out.items()):
        mons = sorted(mm)
        res.append((mons, np.array([mm[m] for m in mons], dtype=np.int64)))
    return res


def eval_polys(plan, X, npoly):
    N, n = X.shape
    pw = [[np.ones(N, dtype=np.int64)] for _ in range(n)]
    for i in range(n):
        for k in range(1, 10):
            pw[i].append((pw[i][-1] * X[:, i]) % P)
    out = np.zeros((N, npoly), dtype=np.int64)
    for mons, C in plan:
        Mv = np.ones((N, len(mons)), dtype=np.int64)
        for j, m in enumerate(mons):
            v = np.ones(N, dtype=np.int64)
            for i in range(n):
                if m[i]:
                    v = (v * pw[i][m[i]]) % P
            Mv[:, j] = v
        out = (out + Mv @ C) % P
    return out


def all_points(n):
    idx = np.arange(P ** n, dtype=np.int64)
    return np.stack([(idx // P ** i) % P for i in range(n)], axis=1)


def subst_slice(f, phi, a, m, deg):
    """f(u, w) with u = phi(w): f over a + m variables (u first), phi = list of a polys in m variables."""
    out = {}
    cache = {}
    zero = tuple([0] * m)
    for e, c in f.items():
        term = {e[a:]: c}
        for j in range(a):
            if e[j]:
                key = (j, e[j])
                if key not in cache:
                    cache[key] = F.ppow(phi[j], e[j], m, deg) if phi[j] else {}
                term = F.pmul(term, cache[key], deg)
                if not term:
                    break
        out = F.padd(out, trunc(term, deg))
    out.pop(zero, None)
    return out


def solve_slice(funcs, a, m, deg):
    """u = phi(w) with funcs[i](phi(w), w) = 0, i < a, given the u-linear parts form an invertible a x a matrix."""
    A = [[f.get(tuple(int(k == j) for k in range(a + m)), 0) % P for j in range(a)] for f in funcs]
    Ai = minv(A)
    rest = []
    for f in funcs:
        g = dict(f)
        for j in range(a):
            g.pop(tuple(int(k == j) for k in range(a + m)), None)
        rest.append(g)
    phi = [{} for _ in range(a)]
    for _ in range(deg + 2):
        vals = [subst_slice(g, phi, a, m, deg) for g in rest]
        new = []
        for j in range(a):
            acc = {}
            for i in range(a):
                if Ai[j][i]:
                    acc = F.padd(acc, vals[i], -Ai[j][i])
            new.append(acc)
        phi = new
    for f in funcs:
        chk = subst_slice(f, phi, a, m, deg)
        assert not chk, "slice not solved"
    assert all(sum(k) >= 2 for p_ in phi for k in p_), "slice not of order 2"
    return phi


# ---------------------------------------------------------------- Lemma S (cotangent images)
def lemma_s_rows(IR, polys, maxd):
    rows = []
    for g in polys:
        vec = []
        for k in range(1, maxd + 1):
            vec += IR.normal_form(F.pvec(homog(g, k), IR.mons[k]), k)
        rows.append(vec)
    return rows


# ---------------------------------------------------------------- the cone at a level
def leading_forms(Rf, m, Am, deg):
    """gr_2..gr_deg of restricted functions (no constant, no linear part) with products of quadric forms."""
    mons = {d: F.monomials(m, d) for d in range(2, deg + 1)}
    blocks = [d for d in range(2, deg + 1)]
    offs = {}
    o = 0
    for d in blocks:
        offs[d] = o
        o += len(mons[d])
    ncol = o
    rows = []
    for r_ in Rf:
        row = []
        for d in blocks:
            row += F.pvec(homog(r_, d), mons[d])
        rows.append(row)
    Q2, p2 = F.rref([F.pvec(homog(r_, 2), mons[2]) for r_ in Rf], len(mons[2])) if Rf else ([], [])
    qb = [F.vec2p(v, mons[2]) for v in Q2[:len(p2)]]
    if deg >= 4:
        for i in range(len(qb)):
            for j in range(i, len(qb)):
                rows.append([0] * offs[4] + F.pvec(F.pmul(qb[i], qb[j]), mons[4]) + [0] * (ncol - offs[4] - len(mons[4])))
    gr = {d: [] for d in blocks}
    if rows:
        Rr, rk = flint.nmod_mat(rows, P).rref()
        for i in range(int(rk)):
            rowv = [int(Rr[i, j]) for j in range(ncol)]
            c = next(j for j, x in enumerate(rowv) if x)
            d = max(dd for dd in blocks if offs[dd] <= c)
            gr[d].append(rowv[offs[d]:offs[d] + len(mons[d])])
    dims = {d: len(F.invariant_basis(Am, m, d)[0]) for d in blocks}
    out = {"gr": {}, "dimA": {}, "forms": []}
    prods4 = 0
    if deg >= 4 and qb:
        prods = [F.pvec(F.pmul(qb[i], qb[j]), mons[4]) for i in range(len(qb)) for j in range(i, len(qb))]
        prods4 = F.rank(prods)
    for d in blocks:
        out["gr"][str(d)] = len(gr[d])          # degree 4 rows already include the products of quadric forms
        out["dimA"][str(d)] = dims[d]
    out["gr4_products_of_quadrics"] = prods4
    h2 = len(gr[2]) == dims[2]
    h3 = h2 and (3 in gr) and len(gr[3]) == dims.get(3, -1)
    cert = 2 + (1 if h2 and 3 in gr else 0) + (1 if h3 and 4 in gr else 0)
    out["H2_complete"], out["H3_complete"], out["certified_degree"] = h2, bool(h3), cert
    forms = [F.vec2p(v, mons[2]) for v in gr[2]]
    if cert >= 3:
        forms += [F.vec2p(v, mons[3]) for v in gr[3]]
    if cert >= 4:
        forms += [F.vec2p(v, mons[4]) for v in gr[4]]
    out["forms"] = forms
    out["forms_by_degree"] = {str(d): sum(1 for f in forms if sum(next(iter(f))) == d) for d in blocks}
    return out


_IRC = {}


def cone(n, Hm, forms, depth, label, tmap):
    """Lemma C on F_17^n for the group Hm with homogeneous certified forms.  tmap: n x 6 matrix (columns) mapping
    level coordinates to xi in t-coordinates (for keys).  C1 over all points (zero included), free Jacobian,
    Lemma S at stabiliser classes, deeper level for Lemma S failures."""
    X = all_points(n)
    N = len(X)
    pwc = np.array([P ** i for i in range(n)], dtype=np.int64)
    codes = X @ pwc
    omin = codes.copy()
    stab = np.zeros(N, dtype=np.int64)
    for A in Hm:
        Y = (X @ np.array(A, dtype=np.int64).T) % P
        cy = Y @ pwc
        np.minimum(omin, cy, out=omin)
        stab += (cy == codes)
    plan = polys_to_eval(forms)
    vals = np.concatenate([eval_polys(plan, X[s:s + 200000], len(forms)) for s in range(0, N, 200000)])
    _, gid = np.unique(vals, axis=0, return_inverse=True)
    gid = gid.reshape(-1)
    pairs = np.unique(np.stack([gid, omin], axis=1), axis=0)
    g_of, cnt = np.unique(pairs[:, 0], return_counts=True)
    bad = g_of[cnt > 1]
    colliding = int(sum(c * (c - 1) // 2 for c in cnt[cnt > 1]))
    groups = []
    for g in bad[:400]:
        orbs = pairs[pairs[:, 0] == g, 1]
        groups.append([[int((o // P ** i) % P) for i in range(n)] for o in orbs])
    grads = [F.pdiff(f, i) for f in forms for i in range(n)]
    gplan = polys_to_eval(grads)
    free = (stab == 1) & (codes != 0)
    fidx = np.nonzero(free)[0]
    deficient = []
    ndef = 0
    for s in range(0, len(fidx), 50000):
        Xc = X[fidx[s:s + 50000]]
        G = eval_polys(gplan, Xc, len(grads)).reshape(len(Xc), len(forms), n)
        rk = batch_rank(G)
        ndef += int((rk < n).sum())
        for i in np.nonzero(rk < n)[0]:
            if len(deficient) < 400:
                deficient.append([int(a) for a in Xc[i]])
    sel = np.nonzero((stab > 1) & (codes != 0) & (omin == codes))[0]
    children = []
    for i in sel:
        eta = [int(v) for v in X[i]]
        K = [A for A in Hm if ((np.array(A, dtype=np.int64) @ np.array(eta)) % P == np.array(eta)).all()]
        xi = [sum(int(tmap[r][c]) * eta[c] for c in range(n)) % P for r in range(6)]
        maxd = len(K)
        ck = (n, tuple(sorted(tuple(tuple(int(a) for a in r) for r in A) for A in K)))
        if ck not in _IRC:
            _IRC[ck] = F_InvRing([[[int(a) for a in r] for r in A] for A in K], n, maxd)
        IR = _IRC[ck]
        rows = lemma_s_rows(IR, [F.pshift(f, eta) for f in forms], maxd)
        r = F.rank(rows)
        qd = sum(IR.cot[k] for k in range(1, maxd + 1))
        rec = {"eta": eta, "xi": xi, "K": len(K), "S_rank": r, "S_cotangent": qd, "pass": r == qd, "by": "Lemma S"}
        if r != qd and depth < MAXDEPTH:
            dp = deeper(n, eta, K, forms, depth + 1, tmap)
            rec["deeper"] = dp
            rec["pass"] = bool(dp.get("pass"))
            rec["by"] = "level %d" % (depth + 1)
        children.append(rec)
    res = {"label": label, "n": n, "points": int(N), "C1_colliding_orbit_pairs": colliding, "C1_groups": groups,
           "free_points": int(free.sum()), "free_points_rank_deficient": ndef, "deficient_points": deficient,
           "stabiliser_orbits": len(children), "children": children,
           "children_pass": all(c["pass"] for c in children)}
    res["pass"] = colliding == 0 and ndef == 0 and res["children_pass"]
    return res


def deeper(n, eta, K, forms, depth, tmap):
    """the next level at a direction eta with stabiliser K: Reynolds split, pool = translates of the certified
    forms at eta, slice, leading forms through degree 3 (rules as frozen), cone on T'_K."""
    Ub, Vb, B, AK = split_basis(K, n)
    aK, mK = len(Ub), len(Vb)
    fun = []
    for f in forms:
        g = F.pshift(f, eta)
        g.pop(tuple([0] * n), None)
        fun.append(trunc(F.plin_sub(trunc(g, 3), B), 3))
    rec = {"eta": eta, "K": len(K), "aK": aK, "mK": mK, "level": depth}
    ulin = [tuple(int(k == i) for k in range(n)) for i in range(aK)]
    Ul = [[f.get(m_, 0) % P for m_ in ulin] for f in fun]
    if F.rank(Ul) != aK:
        rec["pass"] = False; rec["result"] = "C0 fails"; return rec
    chosen, cur = [], []
    for i, row in enumerate(Ul):
        if F.rank(cur + [row]) > len(cur):
            cur.append(row); chosen.append(i)
        if len(chosen) == aK:
            break
    phi = solve_slice([fun[i] for i in chosen], aK, mK, 3) if aK else []
    Rf = []
    for f in fun:
        r_ = subst_slice(f, phi, aK, mK, 3) if aK else {k: v for k, v in f.items() if sum(k) > 0}
        assert all(sum(k) >= 2 for k in r_), "restricted function with a linear part"
        Rf.append(r_)
    lf = leading_forms(Rf, mK, AK, 3)
    rec.update({"gr": lf["gr"], "dimA": lf["dimA"], "certified_degree": lf["certified_degree"],
                "forms_by_degree": lf["forms_by_degree"]})
    tm = [[sum(int(tmap[r][c]) * int(B[c][aK + j]) for c in range(n)) % P for j in range(mK)] for r in range(6)]
    if not lf["forms"]:
        rec["pass"] = False; rec["result"] = "no forms"; return rec
    c = cone(mK, AK, lf["forms"], depth, "level %d at %s" % (depth, eta), tm)
    rec["cone"] = c
    rec["pass"] = bool(c["pass"])
    return rec


# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    ringf, stabf, outp = sys.argv[1], sys.argv[2], sys.argv[3]
    only = set(sys.argv[4].split(",")) if len(sys.argv) > 4 else None
    assert sha(ringf) == INPUT_SHA["RING_OWN.json"] and sha(stabf) == INPUT_SHA["STAB_OWN.json"]
    ring = json.load(open(ringf, encoding="utf-8"))
    stab = json.load(open(stabf, encoding="utf-8"))
    out = {"program": "op233_square.py", "author": "Opus R233", "freeze": "FREEZE_METHOD.md",
           "lib_sha256": LIB_SHA, "input_sha256": INPUT_SHA, "DF": DF, "DS": DS}
    G, Rm = group_mod()
    assert len(G) == 16
    perms = [tuple(g["perm"]) for g in G]
    lact = [M.label_action(g["perm"]) for g in G]
    # ---- stage A: series, classes, join of the eleven
    R4 = BRing(6, DF)
    vals = values_series(R4)
    base = [R4.const_term(v) for v in vals]
    unit = [R4.enc(tuple(int(i == j) for j in range(6))) for i in range(6)]
    Lex = [[v.get(u, Fr(0)) for u in unit] for v in vals]
    Qex = [{R4.dec[k]: c for k, c in v.items() if R4.deg[k] == 2} for v in vals]
    classes = [c["labels"] for c in ring["classes"]]
    assert [str(base[c[0]]) for c in classes] == [c["base"] for c in ring["classes"]]
    assert all(base[l] == base[c[0]] for c in classes for l in c)
    Ls, Qs = exact_LQ(ring)
    assert all([Fr(a) for a in Ls[l]] == Lex[l] for l in range(21))
    resid = [list(map(int, v)) for v in stab["failures_forms_V"]]
    assert len(resid) == 11
    rkeys = [class_key(v, Rm) for v in resid]
    assert len(set(rkeys)) == 11
    join = []
    for name, v, role in LEAD:
        k = class_key(v, Rm)
        hits = [i for i, kk in enumerate(rkeys) if kk == k]
        assert len(hits) == 1, "lead name %s not in exactly one residual class" % name
        join.append({"name": name, "lead_rep": v, "role": role, "class_key": k, "own_R232_rep": resid[hits[0]]})
    assert sorted(j["class_key"] for j in join) == sorted(rkeys), "join is not a bijection"
    out["join_eleven"] = join
    gforms = {}
    for d in ("2", "4", "6"):
        assert ring["certified"][d] is True
        gforms[int(d)] = ring["forms_mod17"].get(d, [])
    out["global_forms"] = {str(d): len(r) for d, r in gforms.items()}

    def Lw(l, x):
        return sum(M.red(a) * b for a, b in zip(Lex[l], x)) % P

    def Qw(l, x):
        tot = 0
        for mm, c in Qex[l].items():
            t = M.red(c)
            for i in range(6):
                t = t * pow(int(x[i]), mm[i], P)
            tot += t
        return tot % P

    def global_translates(x, deg):
        """h(x + xi) - h(x), truncated at degree deg, for every certified global form."""
        polys = []
        for d, rows in sorted(gforms.items()):
            if not rows:
                continue
            comps = translate_components(ring, d, rows, x, deg)
            for fi in range(len(rows)):
                poly = {}
                for k, (mat_, mk) in comps.items():
                    for j, mm in enumerate(mk):
                        if mat_[fi, j]:
                            poly[mm] = int(mat_[fi, j])
                polys.append(poly)
        return polys

    def first_order(x):
        first = []
        for C in classes:
            parts = {}
            for l in C:
                parts.setdefault(Lw(l, x), []).append(l)
            first += [sorted(v) for _, v in sorted(parts.items())]
        return first

    def vpp_split(first, x):
        subs, splits = [], 0
        for s in first:
            if len(s) >= 2 and len({tuple(Lex[l]) for l in s}) == 1:
                qv = {l: Qw(l, x) for l in s}
                mean = sum(qv.values()) * pow(len(s), -1, P) % P
                sp = {}
                for l in s:
                    sp.setdefault((qv[l] - mean) % P, []).append(l)
                parts = [sorted(v) for _, v in sorted(sp.items())]
                splits += (len(parts) > 1)
                subs += parts
            else:
                subs.append(s)
        return subs, splits

    def finer(subs, x):
        gens = []
        for s in subs:
            cb = base[s[0]]
            sh = [R4.sub(vals[l], R4.const(cb)) for l in s]
            pw_ = [dict(y) for y in sh]
            for k in range(1, min(len(s), DF) + 1):
                if k > 1:
                    pw_ = [R4.mul(pw_[i], sh[i]) for i in range(len(sh))]
                g = {}
                for y in pw_:
                    g = R4.add(g, y)
                assert R4.const_term(g) == 0
                gens.append((g, k, s))
        words, wlist = [], []

        def rec_w(start, wsum, poly, ids):
            for i in range(start, len(gens)):
                if wsum + gens[i][1] > DF:
                    continue
                f = R4.mul(poly, gens[i][0]) if poly is not None else gens[i][0]
                words.append(f)
                wlist.append(ids + [i])
                rec_w(i, wsum + gens[i][1], f, ids + [i])
        rec_w(0, 0, None, [])
        mons = sorted([mm for mm in R4.mons if 1 <= sum(mm) <= DF], key=lambda mm: (sum(mm), tuple(-e for e in mm)))
        mcodes = [R4.enc(mm) for mm in mons]
        degs = [sum(mm) for mm in mons]
        rows = []
        for f in words:
            den = 1
            for v in f.values():
                den = den * v.denominator // math.gcd(den, v.denominator)
            assert den % P, "word not 17-integral"
            rows.append([int(f.get(c, Fr(0)) * den) for c in mcodes])
        ranks = {}
        for cut in range(1, DF + 1):
            cols = [j for j in range(len(mons)) if degs[j] <= cut]
            sub = [[r[j] for j in cols] for r in rows]
            ranks[cut] = (int(flint.fmpz_mat(sub).rank()), int(flint.nmod_mat([[y % P for y in r] for r in sub], P).rank()))
        cert = 1
        for d in range(2, DF + 1):
            if all(ranks[c][0] == ranks[c][1] for c in range(1, d)):
                cert = d
            else:
                break
        Rr, rk = flint.nmod_mat([[y % P for y in r] for r in rows], P).rref()
        ffs = {}
        for i in range(int(rk)):
            rowv = [int(Rr[i, j]) for j in range(len(mons))]
            c = next(j for j, y in enumerate(rowv) if y)
            d = degs[c]
            ffs.setdefault(d, []).append({mons[j]: rowv[j] for j in range(len(mons)) if degs[j] == d and rowv[j]})
        used = {d: v for d, v in ffs.items() if 2 <= d <= cert}
        wit = {"generators": [{"labels": [M.LABELS[l] for l in g[2]], "k": g[1]} for g in gens],
               "words": len(words), "word_index_lists_sha256": hashlib.sha256(json.dumps(wlist).encode()).hexdigest(),
               "ranks_Q_vs_17": {str(k): list(v) for k, v in ranks.items()}, "certified_degree": cert,
               "gr_by_degree_mod17": {str(d): len(v) for d, v in sorted(ffs.items())}}
        return wit, used, wlist, rows

    results = []
    for j in join:
        if only and j["name"] not in only:
            continue
        tc = time.time()
        x = j["lead_rep"]
        xv = np.array(x, dtype=np.int64)
        Hidx = [i for i, R in enumerate(Rm) if ((R @ xv) % P == xv).all()]
        Hm = [[[int(a) for a in r] for r in Rm[i]] for i in Hidx]
        maxd = len(Hidx)
        rec = {"name": j["name"], "rep": x, "role": j["role"], "H": [list(perms[i]) for i in Hidx], "order": maxd}
        first = first_order(x)
        subs, nsplit = vpp_split(first, x)
        for s in subs:
            for i in Hidx:
                assert sorted(lact[i][l] for l in s) == s, "sub-class not H-stable"
        rec["first_order_sub_classes"] = [[M.LABELS[l] for l in s] for s in first]
        rec["vpp_splits"] = nsplit
        # finer algebra, two variants
        witV, usedV, wlV, _ = finer(first, x)
        witVpp, usedVpp, wlVpp, _ = (finer(subs, x) if nsplit else (witV, usedV, wlV, None))
        rec["finer_V"] = witV
        rec["finer_Vpp"] = witVpp if nsplit else "no V'' split: identical to finer_V"
        used = usedVpp if witVpp["certified_degree"] >= witV["certified_degree"] else usedV
        rec["finer_primary"] = "Vpp" if (nsplit and used is usedVpp) else "V"
        # Lemma S at x with four pools
        IR = F_InvRing(Hm, 6, maxd)
        qd = sum(IR.cot[k] for k in range(1, maxd + 1))
        pools = {}
        pools["global"] = global_translates(x, maxd)
        vs = []
        for s in first:
            for kk in range(1, min(len(s), maxd) + 1):
                poly = {}
                for l in s:
                    lin = {tuple(int(t == i) for t in range(6)): M.red(Lex[l][i]) for i in range(6) if M.red(Lex[l][i])}
                    poly = F.padd(poly, F.ppow(lin, kk, 6))
                vs.append(poly)
        pools["V"] = vs
        qs, sat, _ = v2_relations(Ls, Qs, first)
        v2 = []
        for q in qs:
            g = grad_quad(q, x)
            poly = {tuple(int(t == i) for t in range(6)): g[i] for i in range(6) if g[i]}
            poly = F.padd(poly, {mm: M.red(v) for mm, v in q.items() if M.red(v)})
            v2.append(poly)
        pools["V2"] = v2
        fin = []
        for d, lst in sorted(used.items()):
            for f in lst:
                g = F.pshift(f, x)
                g.pop(tuple([0] * 6), None)
                fin.append(g)
        pools["finer"] = fin
        rows = {k: lemma_s_rows(IR, v, maxd) for k, v in pools.items()}
        variants = {"i_forms_V": ["global", "V"], "ii_forms_V_V2": ["global", "V", "V2"],
                    "iii_forms_V_finer": ["global", "V", "finer"], "iv_all": ["global", "V", "V2", "finer"]}
        rec["cotangent_dim"] = qd
        rec["cotangent_by_degree"] = {str(k): IR.cot[k] for k in range(1, maxd + 1)}
        rec["V2_relations"], rec["V_lattice_saturated"] = len(qs), sat
        rec["pool_sizes"] = {k: len(v) for k, v in pools.items()}
        rec["lemma_S"] = {}
        for nm, keys in variants.items():
            rr = sum((rows[k] for k in keys), [])
            r = F.rank(rr) if rr else 0
            rec["lemma_S"][nm] = {"rank": r, "pass": r == qd}
        rec["level1_pass"] = rec["lemma_S"]["iv_all"]["pass"]
        # second level where pool (iv) fails
        if not rec["level1_pass"]:
            Ub, Vb, B, Ah = split_basis(Hm, 6)
            aH, mH = len(Ub), len(Vb)
            pool = []
            src = []
            for nm in ("global", "V", "V2", "finer"):
                for f in pools[nm] if nm != "global" else global_translates(x, DS):
                    pool.append(trunc(F.plin_sub(trunc(f, DS), B), DS))
                    src.append(nm)
            ulin = [tuple(int(k == i) for k in range(6)) for i in range(aH)]
            Ul = [[f.get(m_, 0) % P for m_ in ulin] for f in pool]
            sec = {"aH": aH, "mH": mH, "Ub": Ub, "Vb": Vb, "pool": len(pool),
                   "pool_sources": {k: src.count(k) for k in sorted(set(src))}}
            if F.rank(Ul) != aH:
                sec["pass"] = False; sec["result"] = "C0 fails"
            else:
                chosen, cur = [], []
                for i, row in enumerate(Ul):
                    if F.rank(cur + [row]) > len(cur):
                        cur.append(row); chosen.append(i)
                    if len(chosen) == aH:
                        break
                sec["slice_functions"] = [{"index": i, "source": src[i]} for i in chosen]
                phi = solve_slice([pool[i] for i in chosen], aH, mH, DS) if aH else []
                Rf = []
                for f in pool:
                    r_ = subst_slice(f, phi, aH, mH, DS) if aH else {k: v for k, v in f.items() if sum(k) > 0}
                    assert all(sum(k) >= 2 for k in r_), "restricted function with a linear part"
                    Rf.append(r_)
                lf = leading_forms(Rf, mH, Ah, DS)
                sec.update({"gr": lf["gr"], "dimA": lf["dimA"], "H2_complete": lf["H2_complete"],
                            "H3_complete": lf["H3_complete"], "certified_degree": lf["certified_degree"],
                            "forms_by_degree": lf["forms_by_degree"]})
                tm = [[int(Vb[jj][r]) for jj in range(mH)] for r in range(6)]
                c = cone(mH, Ah, lf["forms"], 2, "second level at %s" % x, tm)
                sec["cone"] = c
                sec["pass"] = bool(c["pass"])
            rec["second_level"] = sec
            rec["pass"] = bool(sec.get("pass"))
        else:
            rec["pass"] = True
        rec["seconds"] = round(time.time() - tc, 1)
        results.append(rec)
        print(json.dumps({"name": rec["name"], "order": maxd, "lemma_S": rec["lemma_S"],
                          "certV": witV["certified_degree"], "ranksV": witV["ranks_Q_vs_17"],
                          "second": {k: rec.get("second_level", {}).get(k) for k in ("gr", "dimA", "certified_degree", "pass")},
                          "pass": rec["pass"], "s": rec["seconds"]}), flush=True)
    out["results"] = results
    # ---- successor lists
    out["L0"] = [r["name"] for r in results]
    out["L1_fail_level1"] = [r["name"] for r in results if not r["level1_pass"]]
    out["L2_fail_second_level"] = [r["name"] for r in results if not r["pass"]]
    out["seconds"] = round(time.time() - t0, 1)
    out["console_window"] = console()
    b = (json.dumps(out, indent=0, sort_keys=False) + "\n").encode()
    open(outp, "xb").write(b)
    print("DONE", hashlib.sha256(b).hexdigest(), out["L1_fail_level1"], out["L2_fail_second_level"], out["seconds"])


if __name__ == "__main__":
    main()
