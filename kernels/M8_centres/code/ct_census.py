# ct_census.py -- Claude (lead) R229. Census of directions at an isolated rational centre (CT_CENTRE), all of F_17^6.
# Copied from my R228 sq_census.py; changes: chart module ct_common, any group order, -1 recorded (not asserted),
# chunk 2^16, and the class representatives also carry the stabiliser's fixed-space dimension aH.
# Group from actual vertex permutations (sq_common.group), action t -> a^-1 t b reduced mod 17.
# Output: JSON with group data, point counts by stabiliser, G-orbit counts, (G x F_17^*)-orbit counts, and the
# list of all G x F* classes of points with nontrivial stabiliser (representative = least code), with the
# stabiliser (indices into the group list), fixed-space dimension and orbit sizes.
# usage: sq_census.py OUT.json
import sys, json, time, ctypes
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import ct_common as SC

p = SC.P_

def main():
    t0 = time.time()
    out_path = sys.argv[1]
    G = SC.group()
    ng = len(G)
    R = [np.array(SC.rho_mod(g), dtype=np.int64) for g in G]
    # group closure and faithfulness on t
    codes_of = lambda M: tuple(int(x) for x in M.flatten())
    Rset = {codes_of(M) for M in R}
    assert len(Rset) == ng
    for A in R:
        for B in R:
            assert codes_of((A @ B) % p) in Rset
    minus = [i for i, M in enumerate(R) if (M == (p - 1) * np.eye(6, dtype=np.int64) % p).all()]
    pw = np.array([p ** i for i in range(6)], dtype=np.int64)
    N = p ** 6
    stab_hist = {}
    g_orbits = {}
    gs_orbits = {}
    classes = []
    chunk = 1 << 16
    for start in range(0, N, chunk):
        codes = np.arange(start, min(N, start + chunk), dtype=np.int64)
        X = (codes[:, None] // pw[None, :]) % p             # (n, 6)
        imgs = np.stack([((X @ M.T) % p) @ pw for M in R], axis=1)   # (n, |G|) codes of g.x
        fixed = imgs == codes[:, None]                      # stabiliser membership
        hs = fixed.sum(axis=1)
        gmin = imgs.min(axis=1)
        # scalar multiples: c.x for c = 1..16, images g.(c x) = c (g x)
        allmin = gmin.copy()
        Xi = [((imgs[:, j][:, None] // pw[None, :]) % p) for j in range(ng)]
        for c in range(2, p):
            for j in range(ng):
                cc = ((Xi[j] * c) % p) @ pw
                np.minimum(allmin, cc, out=allmin)
        for h in np.unique(hs):
            sel = hs == h
            stab_hist[int(h)] = stab_hist.get(int(h), 0) + int(sel.sum())
            g_orbits[int(h)] = g_orbits.get(int(h), 0) + int((gmin[sel] == codes[sel]).sum())
            gs_orbits[int(h)] = gs_orbits.get(int(h), 0) + int((allmin[sel] == codes[sel]).sum())
        # classes with nontrivial stabiliser: record representatives (least code of the G x F* orbit)
        selc = (hs > 1) & (allmin == codes) & (codes != 0)
        for i in np.nonzero(selc)[0]:
            x = [int(v) for v in X[i]]
            H = [int(j) for j in np.nonzero(fixed[i])[0]]
            E = sum(R[j] for j in H) * pow(len(H), -1, p) % p
            # fixed space dimension = rank of the Reynolds operator mod p
            aH = rank_mod(E.tolist(), p)
            classes.append({"omega": x, "H": H, "order": len(H), "aH": aH})
    res = {"p": p, "centre": SC.CENTRE, "group_order": ng,
           "group": [{"perm": list(g["perm"]), "rho_mod17": SC.rho_mod(g)} for g in G],
           "minus_one_index": minus[0] if minus else None,
           "points_by_stabiliser_order": stab_hist, "G_orbits_by_stabiliser_order": g_orbits,
           "GxFstar_orbits_by_stabiliser_order": gs_orbits,
           "nonzero_points": N - 1,
           "free_points": stab_hist.get(1, 0),
           "points_with_stabiliser": sum(v for k, v in stab_hist.items() if k > 1) - 1,
           "G_orbits_including_zero": sum(g_orbits.values()),
           "classes_with_stabiliser": classes,
           "n_classes_with_stabiliser": len(classes),
           "console_window": ctypes.windll.kernel32.GetConsoleWindow(),
           "seconds": round(time.time() - t0, 1)}
    hist2 = {}
    for c in classes:
        k = "H=%d,aH=%d" % (c["order"], c["aH"])
        hist2[k] = hist2.get(k, 0) + 1
    res["class_histogram"] = hist2
    json.dump(res, open(out_path, "w"), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k not in ("group", "classes_with_stabiliser")}))

def rank_mod(A, p):
    M = [list(r) for r in A]
    r = 0
    nc = len(M[0])
    for c in range(nc):
        pr = next((i for i in range(r, len(M)) if M[i][c] % p), None)
        if pr is None:
            continue
        M[r], M[pr] = M[pr], M[r]
        iv = pow(M[r][c], -1, p)
        M[r] = [x * iv % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] % p:
                f = M[i][c]
                M[i] = [(x - f * y) % p for x, y in zip(M[i], M[r])]
        r += 1
    return r

if __name__ == "__main__":
    main()
