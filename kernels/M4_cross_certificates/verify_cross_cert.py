"""verify_cross_cert.py -- independent verifier of the explicit W(b) pair certificates at the cross B70015 (R230 lead).

Claude (lead), R230. Written new for the R230 reader; it imports nothing from the R229 centre programs. Inputs are data:
  REPS.bin (to bind the chart to the row bytes) and the explicit certificate files CERT4_cross_d{3,4,5}.json written by
  ct_pairw_cert4.py.  What is checked, for every certificate:
  1. Chart.  W0 = row space of BW, N = row space of BN (constants below, from the R229 chart): rows in the sum-zero
     space, BW.BN^T = 0, rank 2 + 3; the projector P0 = BW^T (BW BW^T)^-1 BW is 17-integral and P0 mod 17 equals the
     22-byte record of B70015 in REPS.bin (scale byte 1).
  2. Own series.  Plane(T) = row space of BW + T.BN (T a 2x3 matrix, variables (t00,t01,t02,t10,t11,t12)); for each of
     the 21 labels x: v_x(T) = A_x^T adj(g) A_x / det g, g = Gram(T), expanded by own code as num * (1/det g) with
     1/det g = d0^-1 sum_k (-(det g - d0)/d0)^k, truncated at degree d. All coefficients 17-integral (checked through
     degree d; for every degree it follows from det g0 being a 17-unit and the polynomial entries).
  3. Own matching.  Classes = labels with equal exact value at T = 0 (singletons and pairs separately). For the two
     leading directions (omega, omega') the sub-multisets with equal (class, linear value mod 17) and, in mode T, the
     V'' splits of pure sub-classes by (quadric value - mean) mod 17 are recomputed and must equal the dumped ones.
  4. Certificate.  Pi = sum_w a_w w(F) and Pi' = sum_w a_w w(G), w a product of generators sum_{lam in s} c_lam^k, with
     the dumped exact coefficients a_w (each must be 17-integral): every jet of degree 1..d-1 vanishes EXACTLY on both
     sides, and Delta = Pi_d(omega) - Pi'_d(omega') is recomputed exactly; Delta mod 17 != 0 and equals the dump.
     No row scaling is used anywhere (the right-hand side is evaluated from the explicit combination itself).
  5. Asymmetry report: whether the two sides' matched sub-multisets differ as label sets (the side-B labels are not
     the side-A labels), i.e. the certificate cannot be read off one side.
Usage: python -I -B verify_cross_cert.py REPS.bin CERT_FILE [CERT_FILE ...] OUT.json
"""
import sys, json, time, itertools, ctypes
from fractions import Fraction as Fr

P = 17
EDGES = list(itertools.combinations(range(6), 2))
LABELS = [(i,) for i in range(6)] + EDGES
XV = [[1 if t in lab else 0 for t in range(6)] for lab in LABELS]
BW = [[1, -1, 0, 0, 0, 0], [0, 0, 1, -1, -1, 1]]
BN = [[2, 2, -1, -1, -1, -1], [0, 0, 1, 1, -1, -1], [0, 0, 1, -1, 1, -1]]
ROW = 70015
NV = 6

def red(x):
    x = Fr(x)
    assert x.denominator % P, 'not 17-integral'
    return x.numerator * pow(x.denominator, -1, P) % P

def dot(u, v):
    return sum(Fr(a) * Fr(b) for a, b in zip(u, v))

# ---- polynomials: dict exponent tuple -> Fraction, truncated at degree D (set per certificate)
def padd(a, b, s=1):
    c = dict(a)
    for m, v in b.items():
        c[m] = c.get(m, Fr(0)) + s * v
        if c[m] == 0:
            del c[m]
    return c

def pmul(a, b, D):
    c = {}
    for m1, v1 in a.items():
        d1 = sum(m1)
        for m2, v2 in b.items():
            if d1 + sum(m2) > D:
                continue
            m = tuple(x + y for x, y in zip(m1, m2))
            c[m] = c.get(m, Fr(0)) + v1 * v2
    return {m: v for m, v in c.items() if v != 0}

def pconst(x):
    return {(0,) * NV: Fr(x)} if x != 0 else {}

def pvar(i):
    return {tuple(1 if j == i else 0 for j in range(NV)): Fr(1)}

def pscale(a, s):
    return {m: v * s for m, v in a.items() if v * s != 0}

def ppow(a, k, D):
    r = pconst(1)
    for _ in range(k):
        r = pmul(r, a, D)
    return r

def pval_part(a, om, deg):
    tot = Fr(0)
    for m, v in a.items():
        if sum(m) == deg:
            t = Fr(v)
            for i in range(NV):
                t *= Fr(om[i]) ** m[i]
            tot += t
    return tot

def chart_check(reps_path):
    for r in BW + BN:
        assert sum(r) == 0, 'row not in the sum-zero space'
    for a in BW:
        for b in BN:
            assert dot(a, b) == 0, 'BW.BN^T != 0'
    g0 = [[dot(BW[i], BW[j]) for j in range(2)] for i in range(2)]
    det0 = g0[0][0] * g0[1][1] - g0[0][1] * g0[1][0]
    gi = [[g0[1][1] / det0, -g0[0][1] / det0], [-g0[1][0] / det0, g0[0][0] / det0]]
    P0 = [[sum(Fr(BW[a][i]) * gi[a][b] * BW[b][j] for a in range(2) for b in range(2)) for j in range(6)] for i in range(6)]
    rec = open(reps_path, 'rb').read()[22 * ROW: 22 * ROW + 22]
    mine = bytes([1] + [red(P0[i][i]) for i in range(6)] + [red(P0[i][j]) for (i, j) in EDGES])
    # rank of [BW; BN] = 5 (exact elimination)
    M = [[Fr(x) for x in r] for r in BW + BN]
    rk = 0
    for c in range(6):
        piv = next((i for i in range(rk, len(M)) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[rk], M[piv] = M[piv], M[rk]
        for i in range(len(M)):
            if i != rk and M[i][c] != 0:
                f = M[i][c] / M[rk][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[rk])]
        rk += 1
    return {'record_hex': rec.hex(), 'chart_record_hex': mine.hex(), 'record_matches': rec == mine, 'rank_BW_BN': rk,
            'det_g0': str(det0), 'det_g0_unit_mod_17': det0.numerator % P != 0 and det0.denominator % P != 0}, P0

def series(D):
    T = [[pvar(3 * r + q) for q in range(3)] for r in range(2)]
    Gam = [[dot(BN[i], BN[j]) for j in range(3)] for i in range(3)]
    g = [[None, None], [None, None]]
    for r in range(2):
        for r2 in range(2):
            acc = pconst(dot(BW[r], BW[r2]))
            for q in range(3):
                for q2 in range(3):
                    if Gam[q][q2] != 0:
                        acc = padd(acc, pscale(pmul(T[r][q], T[r2][q2], D), Gam[q][q2]))
            g[r][r2] = acc
    det = padd(pmul(g[0][0], g[1][1], D), pmul(g[0][1], g[1][0], D), -1)
    d0 = det.get((0,) * NV, Fr(0))
    assert d0 != 0
    e = dict(det); e.pop((0,) * NV, None)
    x = pscale(e, -1 / d0)
    inv = pconst(1)
    term = pconst(1)
    for _ in range(D):
        term = pmul(term, x, D)
        inv = padd(inv, term)
    inv = pscale(inv, 1 / d0)
    adj = [[g[1][1], pscale(g[0][1], -1)], [pscale(g[1][0], -1), g[0][0]]]
    vals = []
    for xv in XV:
        A = []
        for r in range(2):
            a = pconst(dot(BW[r], xv))
            for q in range(3):
                nu = dot(BN[q], xv)
                if nu != 0:
                    a = padd(a, pscale(T[r][q], nu))
            A.append(a)
        num = {}
        for r in range(2):
            for r2 in range(2):
                num = padd(num, pmul(pmul(A[r], A[r2], D), adj[r][r2], D))
        vals.append(pmul(num, inv, D))
    for v in vals:
        for m, c in v.items():
            assert c.denominator % P != 0, 'series coefficient not 17-integral'
    return vals

def verify_one(cert, vals, base, D):
    om, om2 = cert['omega'], cert['omega2']
    profile_kind = isinstance(cert.get('certificate'), str)
    ex = None if profile_kind else cert['certificate']['explicit']
    # classes by exact base value, two lists separately
    cls = {}
    for k in range(21):
        cls.setdefault((0 if k < 6 else 1, base[k]), []).append(k)
    classes = [v for kk, v in sorted(cls.items(), key=lambda kv: (kv[0][0], kv[0][1]))]
    lin = [{m: c for m, c in vals[k].items() if sum(m) == 1} for k in range(21)]
    quad = [{m: c for m, c in vals[k].items() if sum(m) == 2} for k in range(21)]
    def lval(k, o):
        return red(pval_part(lin[k], o, 1))
    def qval(k, o):
        return red(pval_part(quad[k], o, 2))
    sa, sb = {}, {}
    for ci, C in enumerate(classes):
        for lam in C:
            sa.setdefault((ci, lval(lam, om)), []).append(lam)
            sb.setdefault((ci, lval(lam, om2)), []).append(lam)
    prof_ok = sorted((k, len(v)) for k, v in sa.items()) == sorted((k, len(v)) for k, v in sb.items())
    matched = []
    for key in sorted(sa):
        s, s2 = sorted(sa[key]), sorted(sb[key])
        pure = len({tuple(sorted(lin[l].items())) for l in s}) == 1 and len({tuple(sorted(lin[l].items())) for l in s2}) == 1
        if cert['mode'] == 'T' and len(s) >= 2 and pure:
            def split(S, o):
                qv = [qval(l, o) for l in S]
                mean = sum(qv) * pow(len(S), -1, P) % P
                sp = {}
                for l, q in zip(S, qv):
                    sp.setdefault((q - mean) % P, []).append(l)
                return sp
            A_, B_ = split(s, om), split(s2, om2)
            if sorted((k, len(v)) for k, v in A_.items()) != sorted((k, len(v)) for k, v in B_.items()):
                # exclusion of the other kind: the split sub-multisets are list functions with different profiles
                return {'ok': profile_kind and prof_ok, 'kind': "V'' split profile", 'omega': om, 'omega2': om2,
                        'd': D, 'profile_equal': prof_ok, 'split_profiles_differ': True}
            for r_ in sorted(A_):
                matched.append((A_[r_], B_[r_]))
        else:
            matched.append((s, s2))
    if profile_kind:
        return {'ok': False, 'kind': "V'' split profile", 'omega': om, 'omega2': om2, 'd': D,
                'reason': 'dump says the split profiles differ, recomputation finds them equal'}
    dumped = [(list(a), list(b)) for a, b in ex['matched']]
    match_ok = [(list(a), list(b)) for a, b in matched] == dumped
    gens_expected = [[mi, k] for mi, (s, s2) in enumerate(matched) for k in range(1, min(len(s), D) + 1)]
    gens_ok = gens_expected == ex['generators']
    cent = []
    for k in range(21):
        c = dict(vals[k]); c.pop((0,) * NV, None)
        cent.append(c)
    gF, gG, gord = [], [], []
    for mi, k in ex['generators']:
        s, s2 = matched[mi]
        f, g = {}, {}
        for lam in s:
            f = padd(f, ppow(cent[lam], k, D))
        for lam in s2:
            g = padd(g, ppow(cent[lam], k, D))
        gF.append(f); gG.append(g); gord.append(k)
    PiF, PiG = {}, {}
    coef_int = True
    max_order = 0
    for t in ex['terms']:
        a = Fr(t['coef'])
        if a.denominator % P == 0:
            coef_int = False
        wF, wG, o = pconst(1), pconst(1), 0
        for gi in t['word']:
            wF = pmul(wF, gF[gi], D); wG = pmul(wG, gG[gi], D); o += gord[gi]
        max_order = max(max_order, o)
        PiF = padd(PiF, pscale(wF, a)); PiG = padd(PiG, pscale(wG, a))
    low_F = [m for m in PiF if 0 < sum(m) < D]
    low_G = [m for m in PiG if 0 < sum(m) < D]
    const = (0,) * NV in PiF or (0,) * NV in PiG
    Delta = pval_part(PiF, om, D) - pval_part(PiG, om2, D)
    dmod = red(Delta)
    asym = any(set(a) != set(b) for a, b in matched)
    ok = (prof_ok and match_ok and gens_ok and coef_int and not low_F and not low_G and not const and dmod != 0
          and dmod == cert['certificate']['Delta_mod_17'] and max_order <= D
          and Fr(ex['Delta_exact']) == Delta)
    return {'ok': ok, 'kind': 'explicit W(b) combination', 'omega': om, 'omega2': om2, 'd': D,
            'terms': len(ex['terms']), 'profile_equal': prof_ok,
            'matching_equal_dump': match_ok, 'generators_equal_dump': gens_ok, 'coefficients_17_integral': coef_int,
            'nonzero_low_jets_F': len(low_F), 'nonzero_low_jets_G': len(low_G), 'constant_term': const,
            'Delta_mod_17': dmod, 'Delta_equals_dump': Fr(ex['Delta_exact']) == Delta,
            'sides_differ_as_label_sets': asym, 'max_word_order': max_order}

def main():
    t0 = time.time()
    reps = sys.argv[1]
    files = sys.argv[2:-1]
    outp = sys.argv[-1]
    chart, P0 = chart_check(reps)
    res = {'chart': chart, 'files': {}, 'certificates': [], 'summary': {}}
    series_cache = {}
    for fn in files:
        d = json.load(open(fn, encoding='utf-8'))
        D = int(d['d'])
        if D not in series_cache:
            series_cache[D] = series(D)
        vals = series_cache[D]
        base = [v.get((0,) * NV, Fr(0)) for v in vals]
        assert base == [sum(Fr(XV[k][i]) * P0[i][j] * XV[k][j] for i in range(6) for j in range(6)) for k in range(21)]
        n_ok = n_cert = 0
        for r in d['results']:
            if not r.get('excluded_exactly'):
                continue
            if isinstance(r.get('certificate'), dict) and 'explicit' not in r['certificate']:
                res['certificates'].append({'file': fn, 'omega': r['omega'], 'omega2': r['omega2'], 'ok': None,
                                            'reason': 'certificate without explicit dump', 'certificate': r.get('certificate')})
                continue
            n_cert += 1
            v = verify_one(dict(r, mode=d['mode']), vals, base, D)
            v['file'] = fn
            n_ok += int(v['ok'])
            res['certificates'].append(v)
        res['files'][fn] = {'d': D, 'mode': d['mode'], 'results': len(d['results']), 'explicit_certificates': n_cert,
                            'verified': n_ok, 'excluded_exactly_in_file': d['excluded_exactly']}
    certs = [c for c in res['certificates'] if c.get('ok') is not None]
    res['summary'] = {'chart_record_matches': chart['record_matches'], 'certificates_checked': len(certs),
                      'by_kind': {k: sum(1 for c in certs if c.get('kind') == k) for k in sorted({c.get('kind') for c in certs})},
                      'verified': sum(1 for c in certs if c['ok']), 'failed': sum(1 for c in certs if not c['ok']),
                      'non_explicit_exclusions': sum(1 for c in res['certificates'] if c.get('ok') is None),
                      'asymmetric_verified': sum(1 for c in certs if c['ok'] and c.get('sides_differ_as_label_sets')),
                      'console_window': ctypes.windll.kernel32.GetConsoleWindow(), 'seconds': round(time.time() - t0, 1)}
    json.dump(res, open(outp, 'w', encoding='utf-8', newline='\n'), indent=1, default=str)
    print(json.dumps({'chart': chart, 'files': res['files'], 'summary': res['summary']}, default=str))

if __name__ == '__main__':
    main()
