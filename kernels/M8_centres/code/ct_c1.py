# ct_c1.py -- Claude (lead) R229. Own complete (C1) enumeration at an isolated rational centre (CT_CENTRE).
# (C1): for omega, omega' in F_17^6, not both zero, equal values of ALL certified leading forms (bases of gr_2..gr_cert
# from ct_ring.py) must force omega' in G omega.  Method: the value vector of every one of the 17^6 points is hashed
# (two independent 31-bit linear hashes, fixed seed); points are sorted by hash; every bucket is compared with the
# G-orbit of its least member (exact images under the 17-reduced group matrices).  Any bucket that is not exactly one
# G-orbit is re-examined with the exact value vectors (so hash collisions cannot hide or fake a collision).
# Output: the exact colliding classes: groups of points with equal value vectors containing >= 2 G-orbits, with
# orbit representatives; the count of colliding G-orbit pairs; nonzero points whose value vector is zero.
# usage: (CT_CENTRE=name) ct_c1.py RING.json OUT.json
import sys, os, json, time, ctypes, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ct_common as SC

p = SC.P_
P1, P2 = 2147483629, 2147483587


def monos(d):
    return [e for e in itertools.product(range(d + 1), repeat=6) if sum(e) == d]


def eval_monos(X, md):
    n = X.shape[0]
    Pw = [[(X[:, i] ** k) % p for k in range(7)] for i in range(6)]
    out = np.empty((n, len(md)), dtype=np.int64)
    for j, m_ in enumerate(md):
        v = np.ones(n, dtype=np.int64)
        for i in range(6):
            if m_[i]:
                v = v * Pw[i][m_[i]] % p
        out[:, j] = v
    return out


def values(X, FD):
    cols = []
    for d, (md, F) in FD.items():
        cols.append((eval_monos(X, md) @ F.T) % p)
    return np.concatenate(cols, axis=1)


def decode(codes, pw):
    return (codes[:, None] // pw[None, :]) % p


def main():
    t0 = time.time()
    ring = json.load(open(sys.argv[1]))
    outp = sys.argv[2]
    assert ring["centre"] == SC.CENTRE, (ring["centre"], SC.CENTRE)
    forms = ring["forms_mod_p"]
    FD = {}
    for d in sorted(forms, key=int):
        if forms[d]:
            md = monos(int(d))
            assert [tuple(m_) for m_ in ring["monomials"][d]] == md
            FD[d] = (md, np.array(forms[d], dtype=np.int64) % p)
    nf = sum(len(F) for _, F in FD.values())
    G = SC.group()
    R = np.array([SC.rho_mod(g) for g in G], dtype=np.int64)        # (|G|, 6, 6)
    rng = np.random.default_rng(229)
    w1 = rng.integers(1, P1, size=nf, dtype=np.int64)
    w2 = rng.integers(1, P2, size=nf, dtype=np.int64)
    pw = np.array([p ** i for i in range(6)], dtype=np.int64)
    N = p ** 6
    keys = np.empty(N, dtype=np.int64)
    # invariance of the forms under G (random points)
    Xr = rng.integers(0, p, size=(64, 6)).astype(np.int64)
    v0 = values(Xr, FD)
    for M in R:
        assert (values((Xr @ M.T) % p, FD) == v0).all(), "forms not invariant"
    chunk = 20000
    for s in range(0, N, chunk):
        codes = np.arange(s, min(N, s + chunk), dtype=np.int64)
        V = values(decode(codes, pw), FD)
        keys[s:s + len(codes)] = ((V @ w1) % P1) * P2 + ((V @ w2) % P2)
    t1 = time.time()
    order = np.argsort(keys, kind='stable')
    ks = keys[order]
    del keys
    bounds = np.nonzero(np.diff(ks))[0] + 1
    starts = np.concatenate([[0], bounds])
    ends = np.concatenate([bounds, [N]])
    del ks
    suspicious = []
    n_buckets = len(starts)
    orbit_hist = {}
    for a, b in zip(starts.tolist(), ends.tolist()):
        mem = order[a:b]
        m0 = int(mem.min())
        x0 = decode(np.array([m0], dtype=np.int64), pw)[0]
        imgs = np.unique(((R @ x0) % p) @ pw)
        orbit_hist[len(imgs)] = orbit_hist.get(len(imgs), 0) + 1
        if len(imgs) != len(mem) or not np.array_equal(np.sort(mem), imgs):
            suspicious.append(mem.copy())
    t2 = time.time()
    # exact re-examination
    colliding = []
    n_pairs = 0
    zero_like = 0
    for mem in suspicious:
        X = decode(mem, pw)
        V = values(X, FD)
        groups = {}
        for i in range(len(mem)):
            groups.setdefault(V[i].tobytes(), []).append(int(mem[i]))
        for key, codes in groups.items():
            codes = sorted(codes)
            # split into G-orbits
            left = set(codes)
            orbs = []
            while left:
                c0 = min(left)
                x0 = decode(np.array([c0], dtype=np.int64), pw)[0]
                o = set(int(c) for c in np.unique(((R @ x0) % p) @ pw))
                assert o <= left, "orbit not inside an exact group (forms not invariant?)"
                left -= o
                orbs.append((c0, len(o)))
            if len(orbs) >= 2:
                k = len(orbs)
                n_pairs += k * (k - 1) // 2
                vals = np.frombuffer(key, dtype=np.int64)
                if not vals.any():
                    zero_like += sum(sz for c0, sz in orbs if c0 != 0)
                colliding.append({"orbits": [{"rep": [int(v) for v in decode(np.array([c0], dtype=np.int64), pw)[0]],
                                              "size": sz} for c0, sz in orbs],
                                  "all_forms_zero": bool(not vals.any())})
    out = {"p": p, "centre": SC.CENTRE, "group_order": len(G), "n_forms": nf,
           "forms_by_degree": {d: len(F) for d, (md, F) in FD.items()},
           "points": N, "buckets": n_buckets, "bucket_orbit_size_hist": {str(k): v for k, v in sorted(orbit_hist.items())},
           "suspicious_buckets": len(suspicious),
           "colliding_groups": len(colliding), "colliding_G_orbit_pairs": n_pairs,
           "nonzero_points_with_all_forms_zero": zero_like,
           "colliding": colliding[:5000],
           "C1_holds": n_pairs == 0,
           "seconds_values": round(t1 - t0, 1), "seconds_buckets": round(t2 - t1, 1),
           "console_window": ctypes.windll.kernel32.GetConsoleWindow(), "seconds": round(time.time() - t0, 1)}
    json.dump(out, open(outp, "w"))
    print(json.dumps({k: v for k, v in out.items() if k != "colliding"}))


if __name__ == "__main__":
    main()
