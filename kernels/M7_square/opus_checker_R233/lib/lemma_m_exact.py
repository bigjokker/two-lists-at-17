# lemma_m_exact.py -- Opus R232. Own exact test of Lemma M (CHUNK1 sec. 2) in the form used at the two
# rectangle directions, at actual H-fixed planes away from the centre, with falsification controls.
#
# Literal inputs only: the chart rows BW, BN of the centre (square: M7 code sq_common = README sec. 1 with N/2;
# cross: M8 code ct_common), the direction omega and the name of the antipodal involution.  Everything else
# (group, action on t, H, T^H, T'_H, the tensor tau_s, exact 2-jets, functions, slices) is computed here.
#
# Exact 2-jets: a jet is (c, g, Q) with f(t* + d) = c + g.d + d^T Q d + O(d^3), all Fractions.
# Claim tested (LEMMA_M.md, form M2): for F a polynomial in power sums over H-stable label sets and S a slice
# {u~ = u~(t*)} through an exactly H-fixed plane t*, the quadratic part of F|S at t* (a form on T'_H, chart
# coordinates t) pairs to zero with tau_s = E_a.E_d - E_g.E_b, the 2x2 minor tensor of T^{s,-} = {t : t b = t}.
# usage: python -I -B lemma_m_exact.py OUT.json
import sys, json, itertools, time, random
from fractions import Fraction as Fr

P = 17
LABELS = [(i,) for i in range(6)] + list(itertools.combinations(range(6), 2))
XV = [[Fr(1) if k in lab else Fr(0) for k in range(6)] for lab in LABELS]

CENTRES = {
    "square": {"BW": [[0, 0, 1, 0, 0, -1], [0, 0, 0, 1, -1, 0]],
               "BN": [[Fr(2, 2), 0, 0, Fr(-1, 2), Fr(-1, 2), 0], [0, Fr(2, 2), 0, Fr(-1, 2), Fr(-1, 2), 0],
                      [0, 0, Fr(2, 2), Fr(-2, 2), Fr(-2, 2), Fr(2, 2)]],
               "omega": [16, 1, 0, 16, 1, 0], "s": (1, 0, 5, 4, 3, 2)},
    "cross": {"BW": [[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, -1, 1]],
              "BN": [[2, 2, -1, -1, -1, -1], [0, 0, 1, 1, -1, -1], [0, 0, 1, -1, 1, -1]],
              "omega": [0, 1, 0, 0, 0, 0], "s": (1, 0, 4, 5, 2, 3)},
}

# ---------- small exact linear algebra ----------
def mat(A):
    return [[Fr(x) for x in r] for r in A]

def mmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

def tr(A):
    return [list(r) for r in zip(*A)]

def dot(u, v):
    return sum(a * b for a, b in zip(u, v))

def solve_rows(B, v):
    """c with c B = v exactly (B has independent rows), or None."""
    G = mmul(B, tr(B)); k = len(B)
    rhs = [dot(r, v) for r in B]
    c = gauss_solve(G, rhs)
    back = [sum(c[i] * B[i][j] for i in range(k)) for j in range(len(v))]
    return c if back == list(v) else None

def gauss_solve(A, b):
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        pr = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[pr] = M[pr], M[c]
        pv = M[c][c]; M[c] = [x / pv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [M[i][n] for i in range(n)]

def rank(rows):
    M = [list(r) for r in rows]
    rk = 0; ncol = len(M[0]) if M else 0
    for c in range(ncol):
        pr = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if pr is None:
            continue
        M[rk], M[pr] = M[pr], M[rk]
        pv = M[rk][c]; M[rk] = [x / pv for x in M[rk]]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return rk

def col_space_basis(A):
    """basis (list of column vectors) of the column space of the square matrix A, exact."""
    cols = [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]
    basis = []
    for c in cols:
        if rank(basis + [c]) > len(basis):
            basis.append(c)
    return basis

def perm_vec(s, v):
    o = [None] * 6
    for i in range(6):
        o[s[i]] = v[i]
    return o

def red(x):
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, P) % P

# ---------- jets ----------
NV = 6
class Jet:
    __slots__ = ("c", "g", "Q")
    def __init__(self, c, g=None, Q=None):
        self.c = Fr(c)
        self.g = g if g is not None else [Fr(0)] * NV
        self.Q = Q if Q is not None else [[Fr(0)] * NV for _ in range(NV)]
    def __add__(self, o):
        o = o if isinstance(o, Jet) else Jet(o)
        return Jet(self.c + o.c, [a + b for a, b in zip(self.g, o.g)],
                   [[a + b for a, b in zip(r, s)] for r, s in zip(self.Q, o.Q)])
    __radd__ = __add__
    def __neg__(self):
        return Jet(-self.c, [-a for a in self.g], [[-a for a in r] for r in self.Q])
    def __sub__(self, o):
        return self + (-(o if isinstance(o, Jet) else Jet(o)))
    def __rsub__(self, o):
        return (-self) + o
    def __mul__(self, o):
        if not isinstance(o, Jet):
            o = Fr(o)
            return Jet(self.c * o, [a * o for a in self.g], [[a * o for a in r] for r in self.Q])
        c = self.c * o.c
        g = [self.c * b + o.c * a for a, b in zip(self.g, o.g)]
        Q = [[self.c * o.Q[i][j] + o.c * self.Q[i][j] + (self.g[i] * o.g[j] + self.g[j] * o.g[i]) / 2
              for j in range(NV)] for i in range(NV)]
        return Jet(c, g, Q)
    __rmul__ = __mul__
    def inv(self):
        c = self.c; assert c != 0
        g = [-a / c ** 2 for a in self.g]
        Q = [[self.g[i] * self.g[j] / c ** 3 - self.Q[i][j] / c ** 2 for j in range(NV)] for i in range(NV)]
        return Jet(1 / c, g, Q)
    def __pow__(self, k):
        out = Jet(1)
        for _ in range(k):
            out = out * self
        return out

def var_jet(i, c):
    g = [Fr(0)] * NV; g[i] = Fr(1)
    return Jet(c, g)

def value_jets(BW, BN, tstar):
    """exact 2-jets at t* of the 21 labelled values x^T P x of plane(t) = rows of BW + t BN."""
    T = [[var_jet(3 * r + q, tstar[3 * r + q]) for q in range(3)] for r in range(2)]
    U = [[Jet(BW[r][j]) + sum((T[r][q] * BN[q][j] for q in range(3)), Jet(0)) for j in range(6)] for r in range(2)]
    G = [[sum((U[a][j] * U[b][j] for j in range(6)), Jet(0)) for b in range(2)] for a in range(2)]
    det = G[0][0] * G[1][1] - G[0][1] * G[1][0]
    di = det.inv()
    Gi = [[G[1][1] * di, -(G[0][1] * di)], [-(G[1][0] * di), G[0][0] * di]]
    out = []
    for x in XV:
        A = [sum((U[a][j] * x[j] for j in range(6)), Jet(0)) for a in range(2)]
        v = Jet(0)
        for a in range(2):
            for b in range(2):
                v = v + A[a] * Gi[a][b] * A[b]
        out.append(v)
    return out

def exact_values(BW, BN, t):
    U = [[Fr(BW[r][j]) + sum(Fr(t[3 * r + q]) * BN[q][j] for q in range(3)) for j in range(6)] for r in range(2)]
    G = mmul(U, tr(U))
    det = G[0][0] * G[1][1] - G[0][1] * G[1][0]
    Gi = [[G[1][1] / det, -G[0][1] / det], [-G[1][0] / det, G[0][0] / det]]
    out = []
    for x in XV:
        A = [dot(U[a], x) for a in range(2)]
        out.append(sum(A[a] * Gi[a][b] * A[b] for a in range(2) for b in range(2)))
    return out

# ---------- group and action ----------
def group(BW, BN):
    out = []
    for s in itertools.permutations(range(6)):
        a = []
        for r in BW:
            c = solve_rows(BW, perm_vec(s, r))
            if c is None:
                break
            a.append(c)
        if len(a) < 2:
            continue
        b = [solve_rows(BN, perm_vec(s, r)) for r in BN]
        assert all(x is not None for x in b)
        ai = [[a[1][1], -a[0][1]], [-a[1][0], a[0][0]]]
        da = a[0][0] * a[1][1] - a[0][1] * a[1][0]
        ai = [[x / da for x in r] for r in ai]
        rho = [[Fr(0)] * 6 for _ in range(6)]
        for r2 in range(2):
            for q2 in range(3):
                for r in range(2):
                    for q in range(3):
                        rho[3 * r2 + q2][3 * r + q] += ai[r2][r] * b[q][q2]
        out.append({"perm": s, "a": a, "b": b, "rho": rho})
    return out

def act_t(rho, t):
    return [sum(rho[i][j] * t[j] for j in range(6)) for i in range(6)]

def label_action(s):
    """index map lambda -> s.lambda on the 21 labels, (s.v)_{s(i)} = v_i."""
    idx = {tuple(x): k for k, x in enumerate(XV)}
    return [idx[tuple(perm_vec(s, XV[k]))] for k in range(21)]

# ---------- quadratic forms ----------
def polar(Q, x, y):
    return sum(x[i] * Q[i][j] * y[j] for i in range(NV) for j in range(NV))

def main():
    t0 = time.time()
    outp = sys.argv[1]
    rec = {"program": "lemma_m_exact.py", "author": "Opus R232", "centres": {}}
    rng = random.Random(232)
    for name, cdat in CENTRES.items():
        BW = mat(cdat["BW"]); BN = mat(cdat["BN"])
        G = group(BW, BN)
        crec = {"group_order": len(G)}
        # equivariance and direction of the label action: v(rho(s) t) = v_{s^-1 lambda}(t) or v_{s lambda}(t)
        trand = [Fr(rng.randint(-5, 5), 17) for _ in range(6)]
        v0 = exact_values(BW, BN, trand)
        conv = set()
        for g in G:
            vg = exact_values(BW, BN, act_t(g["rho"], trand))
            la = label_action(g["perm"])
            if all(vg[la[k]] == v0[k] for k in range(21)):
                conv.add("v(rho(s)t)[s.lam] = v(t)[lam]")
            elif all(vg[k] == v0[la[k]] for k in range(21)):
                conv.add("v(rho(s)t)[lam] = v(t)[s.lam]")
            else:
                conv.add("NONE")
        crec["label_action_convention"] = sorted(conv)
        assert conv == {"v(rho(s)t)[s.lam] = v(t)[lam]"}, conv
        # H = stabiliser of omega mod 17
        om = cdat["omega"]
        H = [g for g in G if [red(x) for x in act_t(g["rho"], om)] == [x % P for x in om]]
        crec["H"] = [list(g["perm"]) for g in H]
        nh = len(H)
        E = [[sum(g["rho"][i][j] for g in H) / nh for j in range(6)] for i in range(6)]
        IE = [[(Fr(1) if i == j else Fr(0)) - E[i][j] for j in range(6)] for i in range(6)]
        THb = col_space_basis(E); TPb = col_space_basis(IE)
        crec["dim_TH"], crec["dim_TprimeH"] = len(THb), len(TPb)
        # exact H-fixed lift of omega on the fixed line
        omh = [Fr(x if x <= 8 else x - P) for x in om]
        assert all(act_t(g["rho"], omh) == omh for g in H), "integer lift of omega not H-fixed"
        assert rank(THb + [omh]) == len(THb)
        # antipodal s and tau_s
        sg = [g for g in G if g["perm"] == cdat["s"]][0]
        assert sg in H, "s not in H"
        assert sg["a"] == [[-1, 0], [0, -1]], "s is not -1 on W0"
        b = sg["b"]
        # N+ = left fixed vectors r b = r
        Mt = [[b[j][i] - (1 if i == j else 0) for j in range(3)] for i in range(3)]
        cand = []
        for v in itertools.product(range(-2, 3), repeat=3):
            vv = [Fr(x) for x in v]
            if any(vv) and all(sum(vv[i] * b[i][j] for i in range(3)) == vv[j] for j in range(3)):
                if rank(cand + [vv]) > len(cand):
                    cand.append(vv)
        assert len(cand) == 2, "N+ not two-dimensional"
        n1, n2 = cand
        z = [Fr(0)] * 3
        Ea, Ed, Eg, Eb = n1 + z, z + n2, n2 + z, z + n1
        for v in (Ea, Ed, Eg, Eb):
            assert act_t(sg["rho"], v) == [-x for x in v], "E not in T^{s,-}"
            assert [sum(E[i][j] * v[j] for j in range(6)) for i in range(6)] == [Fr(0)] * 6, "E not in T'_H"
        def pair_tau(Q):
            return polar(Q, Ea, Ed) - polar(Q, Eg, Eb)
        def pair_wrong(Q):          # a Sym2 (x) Sym2 tensor: non-vacuity control
            return polar(Q, Ea, Ed) + polar(Q, Eg, Eb)
        crec["N_plus_basis_BN_coords"] = [[str(x) for x in n1], [str(x) for x in n2]]
        # invariant part of tau: Reynolds average over H of the symmetric tensor
        def sym(x, y):
            return [[(x[i] * y[j] + x[j] * y[i]) / 2 for j in range(6)] for i in range(6)]
        tau = [[a - c for a, c in zip(r1, r2)] for r1, r2 in zip(sym(Ea, Ed), sym(Eg, Eb))]
        tauH = [[Fr(0)] * 6 for _ in range(6)]
        for g in H:
            R = g["rho"]
            RT = mmul(mmul(R, tau), tr(R))
            tauH = [[a + c / nh for a, c in zip(r1, r2)] for r1, r2 in zip(tauH, RT)]
        crec["tau_invariant_part_nonzero_exact"] = any(x != 0 for r in tauH for x in r)
        crec["tau_invariant_part_nonzero_mod17"] = any(red(x) != 0 for r in tauH for x in r)
        # labels: classes at the centre, H-orbits, sub-classes C_c(omega)
        jet0 = value_jets(BW, BN, [Fr(0)] * 6)
        base = [j.c for j in jet0]
        classes = {}
        for k in range(21):
            classes.setdefault((len(LABELS[k]), base[k]), []).append(k)
        classes = list(classes.values())
        la = {g["perm"]: label_action(g["perm"]) for g in H}
        orbs = []
        seen = set()
        for k in range(21):
            if k in seen:
                continue
            o = sorted({la[g["perm"]][k] for g in H}); seen |= set(o); orbs.append(o)
        subs = []
        for C in classes:
            parts = {}
            for k in C:
                parts.setdefault(red(dot(jet0[k].g, om)), []).append(k)
            subs += [sorted(v) for v in parts.values()]
        for s_ in subs:
            assert all(sorted(la[g["perm"]][k] for k in s_) == s_ for g in H), "sub-class not H-stable"
        crec["classes"] = [[LABELS[k] for k in C] for C in classes]
        crec["H_orbits"] = len(orbs); crec["sub_classes"] = [[LABELS[k] for k in s_] for s_ in subs]
        # test points: exactly H-fixed planes t* = lam * omh, 17-adically small and one generic rational
        lams = [Fr(17), Fr(5 * 17), Fr(3 * 289), Fr(17, 3), Fr(3, 7)]
        pts = []
        for lam in lams:
            ts = [lam * x for x in omh]
            jets = value_jets(BW, BN, ts)
            # functions: power sums over H-stable sets (sub-classes, H-orbits, classes), products, V2-type
            fams = {}
            def psum(S, k, c):
                return sum(((jets[i] - c) ** k for i in S), Jet(0))
            F = []
            for S in subs + orbs:
                c = jet0[S[0]].c
                for k in (1, 2, 3):
                    F.append(("psum", psum(S, k, c)))
            # products of power sums over different H-stable sets (cross terms must vanish on T'_H)
            for (a_, S1), (b_, S2) in itertools.combinations(list(enumerate(subs))[:6], 2):
                F.append(("prod", (psum(S1, 1, jet0[S1[0]].c) - 1) * (psum(S2, 2, jet0[S2[0]].c) + 3)))
            # slice function: the first class power sum with a nonzero omega-derivative at t*
            ut = None
            for C in classes:
                f = psum(C, 1, jet0[C[0]].c)
                if dot(f.g, omh) != 0:
                    ut = f; break
            assert ut is not None
            du = dot(ut.g, omh)
            def slice_Q(f):
                # intrinsic Hessian of f restricted to {u~ = u~(t*)} at t*, as a form on T'_H (chart coords)
                for v in TPb:
                    assert dot(f.g, v) == 0, "linear part not zero on T'_H"
                c = dot(f.g, omh) / du
                return [[f.Q[i][j] - c * ut.Q[i][j] for j in range(6)] for i in range(6)]
            res = {"lambda": str(lam), "functions": len(F), "slice_pairing_nonzero": 0,
                   "raw_pairing_nonzero": 0, "wrong_tensor_nonzero": 0}
            for kind, f in F:
                Qs = slice_Q(f)
                if pair_tau(Qs) != 0:
                    res["slice_pairing_nonzero"] += 1
                if pair_tau(f.Q) != 0:
                    res["raw_pairing_nonzero"] += 1
                if pair_wrong(Qs) != 0:
                    res["wrong_tensor_nonzero"] += 1
            # control: H-invariant function that is NOT a polynomial in power sums over H-stable sets
            mixed = []
            for o1, o2 in itertools.combinations(orbs, 2):
                for k1 in o1[:1]:
                    for k2 in o2:
                        f = Jet(0)
                        for g in H:
                            f = f + (jets[la[g["perm"]][k1]] - jet0[k1].c) * (jets[la[g["perm"]][k2]] - jet0[k2].c)
                        mixed.append(f)
            res["mixed_invariant_functions"] = len(mixed)
            res["mixed_slice_pairing_nonzero"] = sum(1 for f in mixed if pair_tau(slice_Q(f)) != 0)
            pts.append(res)
        crec["H_fixed_points"] = pts
        # uniformity at s-fixed planes that are not H-fixed: group <s>, slice along T^s (dim 2)
        Hs = [g for g in G if g["perm"] in (tuple(range(6)), cdat["s"])]
        Es = [[sum(g["rho"][i][j] for g in Hs) / 2 for j in range(6)] for i in range(6)]
        Tsb = col_space_basis(Es)
        IEs = [[(Fr(1) if i == j else Fr(0)) - Es[i][j] for j in range(6)] for i in range(6)]
        TPs = col_space_basis(IEs)
        las = label_action(cdat["s"])
        sorbs = []; seen = set()
        for k in range(21):
            if k not in seen:
                o = sorted({k, las[k]}); seen |= set(o); sorbs.append(o)
        sres = []
        for trial in range(3):
            coef = [Fr(17 * rng.randint(1, 9)), Fr(17 * rng.randint(1, 9))]
            ts = [coef[0] * Tsb[0][i] + coef[1] * Tsb[1][i] for i in range(6)]
            assert act_t(sg["rho"], ts) == ts
            jets = value_jets(BW, BN, ts)
            def psum(S, k, c):
                return sum(((jets[i] - c) ** k for i in S), Jet(0))
            F = [psum(S, k, jet0[S[0]].c) for S in sorbs for k in (1, 2)]
            F += [(F[i] - 1) * (F[j] + 2) for i, j in itertools.combinations(range(8), 2)]
            # slice: two functions whose differentials are independent on T^s
            cands = [f for f in F[:len(sorbs) * 2]]
            pick = None
            for f1, f2 in itertools.combinations(cands, 2):
                M2 = [[dot(f1.g, Tsb[0]), dot(f1.g, Tsb[1])], [dot(f2.g, Tsb[0]), dot(f2.g, Tsb[1])]]
                if M2[0][0] * M2[1][1] - M2[0][1] * M2[1][0] != 0:
                    pick = (f1, f2, M2); break
            assert pick is not None
            f1, f2, M2 = pick
            dM = M2[0][0] * M2[1][1] - M2[0][1] * M2[1][0]
            Mi = [[M2[1][1] / dM, -M2[0][1] / dM], [-M2[1][0] / dM, M2[0][0] / dM]]
            nz = 0
            for f in F:
                for v in TPs:
                    assert dot(f.g, v) == 0
                dfu = [dot(f.g, Tsb[0]), dot(f.g, Tsb[1])]
                # coefficients c with dF|T^s = c1 du1 + c2 du2
                c1 = dfu[0] * Mi[0][0] + dfu[1] * Mi[1][0]
                c2 = dfu[0] * Mi[0][1] + dfu[1] * Mi[1][1]
                Qs = [[f.Q[i][j] - c1 * f1.Q[i][j] - c2 * f2.Q[i][j] for j in range(6)] for i in range(6)]
                if pair_tau(Qs) != 0:
                    nz += 1
            sres.append({"t_star": [str(x) for x in ts], "functions": len(F), "slice_pairing_nonzero": nz})
        crec["s_fixed_not_H_fixed"] = sres
        # graph chart at a fixed plane: per-label check of the base claim (L rank one, Q in Sym2 (x) Sym2)
        lam = Fr(17)
        ts = [lam * x for x in omh]
        U = [[Fr(BW[r][j]) + sum(ts[3 * r + q] * BN[q][j] for q in range(3)) for j in range(6)] for r in range(2)]
        # N* basis: projections of BN rows onto W*-perp
        Gu = mmul(U, tr(U))
        def projN(v):
            co = gauss_solve(Gu, [dot(u, v) for u in U])
            return [v[j] - sum(co[a] * U[a][j] for a in range(2)) for j in range(6)]
        BNs = [projN(r) for r in BN]
        assert all(dot(u, n) == 0 for u in U for n in BNs)
        gj = value_jets(U, BNs, [Fr(0)] * 6)
        bad_L = bad_Q = 0
        for j in gj:
            Lm = [[j.g[3 * r + q] for q in range(3)] for r in range(2)]
            if rank(Lm) > 1:
                bad_L += 1
            Q = j.Q
            for i_, k_ in ((0, 1), (0, 2), (1, 2)):
                if Q[0 * 3 + i_][1 * 3 + k_] != Q[0 * 3 + k_][1 * 3 + i_]:
                    bad_Q += 1; break
        crec["graph_chart_at_17omega"] = {"labels": 21, "L_rank_gt_1": bad_L, "Q_not_Sym2xSym2": bad_Q}
        # control: the same per-label test in the chart t at t* != 0 (not the graph chart there)
        tj = value_jets(BW, BN, ts)
        bad_Qt = 0
        for j in tj:
            Q = j.Q
            for i_, k_ in ((0, 1), (0, 2), (1, 2)):
                if Q[i_][3 + k_] != Q[k_][3 + i_]:
                    bad_Qt += 1; break
        crec["t_chart_at_17omega_labels_Q_not_Sym2xSym2"] = bad_Qt
        rec["centres"][name] = crec
    rec["seconds"] = round(time.time() - t0, 1)
    json.dump(rec, open(outp, "w"), indent=1, default=str)
    for name, c in rec["centres"].items():
        print(name, {k: v for k, v in c.items() if k not in ("classes", "sub_classes")})

if __name__ == "__main__":
    main()
