# ct_c1bis.py -- Claude (lead) R229. Own second-order pair test (Lemma C1-bis) for the colliding pairs of ct_c1.py.
# Derivation (lead, from the labelled series v = c_C + L + Q + O(3)): two planes t = p^e x, t' = p^e x' (x = omega,
# x' = omega' mod p; omega' may be 0) with equal lists have, for every class C and residue c, equal sums over the
# matched sub-classes s = C_c(omega), s' = C_c(omega') (Lemma V; the profiles |s| = |s'| must agree), hence
#     Lmap(x, x') := (sum_{mu in s'} L_mu(x') - sum_{lambda in s} L_lambda(x))_{(C,c)} = -p^e q  mod p^(e+1),
#     q = (sum_{mu in s'} Q_mu(omega') - sum_{lambda in s} Q_lambda(omega))_{(C,c)}.
# If the Z_(p)-lattice Lmap(Z^12) is saturated (rank over Q = rank mod p), then q mod p lies in the image of Lmap mod p.
# A pair with q outside that image carries no pair of planes, at every depth e >= 1.
# For each colliding group of ct_c1.py and each unordered pair of its G-orbits {A, B}: omega = rep(A) is fixed and
# omega' runs over ALL points of B (relabelling plane 1 by G); the orbit pair is excluded only if every omega' is.
# usage: (CT_CENTRE=name) ct_c1bis.py RING.json C1.json OUT.json
import sys, os, json, time, ctypes
from fractions import Fraction as Fr
import numpy as np
import flint
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ct_common as SC

p = SC.P_


def lin_forms(ring):
    mon1 = [tuple(m) for m in ring["monomials"]["1"]]
    pos = [mon1.index(tuple(1 if t == i else 0 for t in range(6))) for i in range(6)]
    return [[Fr(r[pos[i]]) for i in range(6)] for r in ring["L_exact"]]


def quad_eval(ring):
    mon2 = [tuple(m) for m in ring["monomials"]["2"]]
    Qex = [[Fr(x) for x in r] for r in ring["Q_exact"]]

    def q(lam, om):
        tot = Fr(0)
        for m, c in zip(mon2, Qex[lam]):
            if c:
                v = Fr(1)
                for i in range(6):
                    v *= om[i] ** m[i]
                tot += c * v
        return SC.red(tot, p)
    return q


def test_pair(om, om2, L, Lp, qf, classes):
    rows_q, rows_p, rhs = [], [], []
    for C in classes:
        resA, resB = {}, {}
        for lam in C:
            resA.setdefault(int(np.dot(Lp[lam], om) % p), []).append(lam)
            resB.setdefault(int(np.dot(Lp[lam], om2) % p), []).append(lam)
        if sorted((k, len(v)) for k, v in resA.items()) != sorted((k, len(v)) for k, v in resB.items()):
            return {"profile_differs": True, "excluded": True}
        for c in sorted(resA):
            s, s2 = resA[c], resB[c]
            row = [-sum(L[l][i] for l in s) for i in range(6)] + [sum(L[m][i] for m in s2) for i in range(6)]
            rows_q.append(row)
            rows_p.append([SC.red(x, p) for x in row])
            rhs.append((sum(qf(m, om2) for m in s2) - sum(qf(l, om) for l in s)) % p)
    A_q = flint.fmpq_mat([[flint.fmpq(x.numerator, x.denominator) for x in r] for r in rows_q])
    rq = int(A_q.rank())
    A_p = flint.nmod_mat(len(rows_p), 12, [x for r in rows_p for x in r], p)
    rp = int(A_p.rank())
    aug = flint.nmod_mat(len(rows_p), 13, [x for r, b in zip(rows_p, rhs) for x in r + [b]], p)
    ra = int(aug.rank())
    saturated = rq == rp
    in_image = ra == rp
    return {"profile_differs": False, "rank_Q": rq, "rank_p": rp, "saturated": saturated, "q_in_image": in_image,
            "excluded": bool(saturated and not in_image)}


def main():
    t0 = time.time()
    ring = json.load(open(sys.argv[1]))
    c1 = json.load(open(sys.argv[2]))
    outp = sys.argv[3]
    assert ring["centre"] == c1["centre"] == SC.CENTRE
    L = lin_forms(ring)
    Lp = np.array([[SC.red(x, p) for x in r] for r in L], dtype=np.int64)
    qf = quad_eval(ring)
    classes = [c["labels"] for c in ring["classes"]]
    G = SC.group()
    R = np.array([SC.rho_mod(g) for g in G], dtype=np.int64)
    pw = np.array([p ** i for i in range(6)], dtype=np.int64)
    assert len(c1["colliding"]) == c1["colliding_groups"], "colliding list truncated"
    res = []
    n_pairs = n_excl = n_unsat = 0
    for grp in c1["colliding"]:
        orbs = grp["orbits"]
        for a in range(len(orbs)):
            for b in range(a + 1, len(orbs)):
                om = orbs[a]["rep"]
                repB = np.array(orbs[b]["rep"], dtype=np.int64)
                ptsB = np.unique(((R @ repB) % p) @ pw)
                assert len(ptsB) == orbs[b]["size"]
                outs = []
                for code in ptsB.tolist():
                    om2 = [int((code // p ** i) % p) for i in range(6)]
                    outs.append(test_pair(om, om2, L, Lp, qf, classes))
                excl = all(o["excluded"] for o in outs)
                unsat = sum(1 for o in outs if not o.get("profile_differs") and not o["saturated"])
                n_pairs += 1
                n_excl += excl
                n_unsat += unsat > 0
                res.append({"A": om, "B": orbs[b]["rep"], "sizeA": orbs[a]["size"], "sizeB": orbs[b]["size"],
                            "points_tested": len(outs), "excluded_points": sum(o["excluded"] for o in outs),
                            "unsaturated_points": unsat, "orbit_pair_excluded": bool(excl)})
    out = {"p": p, "centre": SC.CENTRE, "orbit_pairs": n_pairs, "excluded": n_excl, "open": n_pairs - n_excl,
           "orbit_pairs_with_unsaturated_points": n_unsat, "pairs": res,
           "console_window": ctypes.windll.kernel32.GetConsoleWindow(), "seconds": round(time.time() - t0, 1)}
    json.dump(out, open(outp, "w"))
    print(json.dumps({k: v for k, v in out.items() if k != "pairs"}))


if __name__ == "__main__":
    main()
