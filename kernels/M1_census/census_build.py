# R230 reader package copy of claude/r229/assembly/coverage/cov_build.py (lead R229); only the three path lines changed.
"""R229 lead: own coverage table from the raw entries of bot_work/after228/base/REPS.bin.

Own code (reads no module of Astra's). For every 22-byte record:
  s = t mod 17, six diagonal entries, fifteen upper-triangular entries (i<j lexicographic), all in 0..16.
Computes, independently:
  * the defining equations mod 17: x1 = 0, x^2 = s x, tr x = 2 s; rank over F_17;
  * the stabiliser in S6 (all 720 permutations) and the lexicographically least permuted record
    (diagonal tuple first, then the off-diagonal tuple): distinct least records = distinct orbits;
  * orbit masses 720/|Stab| by stratum;
  * the two reduced lists (diagonal and the fifteen x_ii + x_jj + 2 x_ij) and the key (s, sorted, sorted);
  * for every row with trivial stabiliser, the rank of the stacked linear system
      (H1, tr H, xH + Hx - sH, class sums of the observations of H)  on the 21 coordinates of symmetric H;
  * for rank-one boundary rows, the projective shape of the isotropic vector r (x = c r r^T):
    least sorted multiset of lambda r over lambda in F_17^*.
Writes claude/r229/assembly/coverage/COVERAGE.tsv.gz and COVERAGE_BUILD.json.
Usage: cov_build.py   (one process, no workers)
"""
from pathlib import Path
import gzip, hashlib, itertools, json, sys, time, collections
import numpy as np
import flint

P = 17
# R230 package copy: paths are arguments (python -I -B census_build.py REPS.bin OUTDIR)
REPS = Path(sys.argv[1])
OUT = Path(sys.argv[2])
PAIRS = [(i, j) for i in range(6) for j in range(i + 1, 6)]
COORD = [(i, i) for i in range(6)] + PAIRS          # 21 coordinates: diagonal, then pairs


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load():
    raw = REPS.read_bytes()
    assert len(raw) % 22 == 0
    a = np.frombuffer(raw, dtype=np.uint8).reshape(-1, 22).astype(np.int64)
    assert a.max() <= 16
    return a


def matrices(a):
    n = len(a)
    x = np.zeros((n, 6, 6), dtype=np.int64)
    for i in range(6):
        x[:, i, i] = a[:, 1 + i]
    for m, (i, j) in enumerate(PAIRS):
        x[:, i, j] = a[:, 7 + m]
        x[:, j, i] = a[:, 7 + m]
    return x


def perm_index():
    """idx[p, k] = coordinate of x that becomes coordinate k of y = x permuted by p (y_ab = x_{p[a] p[b]})."""
    pos = {c: k for k, c in enumerate(COORD)}
    perms = list(itertools.permutations(range(6)))
    idx = np.zeros((720, 21), dtype=np.int64)
    for q, p in enumerate(perms):
        for k, (a, b) in enumerate(COORD):
            i, j = p[a], p[b]
            idx[q, k] = pos[(min(i, j), max(i, j))]
    return perms, idx


def stab_and_least(v21, idx):
    """Per row: stabiliser order and the least permuted record (as two int64 codes)."""
    n = len(v21)
    stab = np.zeros(n, dtype=np.int64)
    dmin = np.zeros(n, dtype=np.int64)
    omin = np.zeros(n, dtype=np.int64)
    wd = 17 ** np.arange(5, -1, -1, dtype=np.int64)
    wo = 17 ** np.arange(14, -1, -1, dtype=np.int64)
    for s in range(0, n, 2000):
        blk = v21[s:s + 2000]
        y = blk[:, idx]                              # (b, 720, 21)
        stab[s:s + 2000] = (y == blk[:, None, :]).all(axis=2).sum(axis=1)
        dc = (y[:, :, :6] * wd).sum(axis=2)
        oc = (y[:, :, 6:] * wo).sum(axis=2)
        dm = dc.min(axis=1)
        big = np.iinfo(np.int64).max
        oc2 = np.where(dc == dm[:, None], oc, big)
        dmin[s:s + 2000] = dm
        omin[s:s + 2000] = oc2.min(axis=1)
    return stab, dmin, omin


def lists(x):
    d = [int(x[i, i]) for i in range(6)]
    pr = [int((x[i, i] + x[j, j] + 2 * x[i, j]) % P) for (i, j) in PAIRS]
    return d, pr


def obs_rows(i_label):
    """Row vector (21) of the observation v_label(H)."""
    r = [0] * 21
    if i_label < 6:
        r[i_label] = 1
    else:
        i, j = PAIRS[i_label - 6]
        r[i] += 1
        r[j] += 1
        r[6 + (i_label - 6)] += 2
    return r


OBS = [obs_rows(k) for k in range(21)]


def hcoef():
    """For symmetric H written in the 21 coordinates: matrix entry (a,b) as a coefficient vector."""
    pos = {c: k for k, c in enumerate(COORD)}
    E = {}
    for a in range(6):
        for b in range(6):
            r = [0] * 21
            r[pos[(min(a, b), max(a, b))]] = 1
            E[(a, b)] = r
    return E


HC = hcoef()


def basis_mats():
    E = np.zeros((21, 6, 6), dtype=np.int64)
    for k, (a, b) in enumerate(COORD):
        E[k, a, b] = 1
        E[k, b, a] = 1
    return E


EB = basis_mats()
CI = np.array([a for a, b in COORD]); CJ = np.array([b for a, b in COORD])
A1 = np.array([[sum(HC[(a, b)][k] for b in range(6)) for k in range(21)] for a in range(6)], dtype=np.int64)
A2 = np.array([[1] * 6 + [0] * 15], dtype=np.int64)
OBSM = np.array(OBS, dtype=np.int64)


def tangent_blocks(x, s):
    """(n, 21, 21): column k = the 21 coordinates of x E_k + E_k x - s E_k."""
    n = len(x)
    out = np.zeros((n, 21, 21), dtype=np.int64)
    for k in range(21):
        m = np.einsum('nij,jk->nik', x, EB[k]) + np.einsum('ij,njk->nik', EB[k], x) - s[:, None, None] * EB[k][None]
        out[:, :, k] = m[:, CI, CJ]
    return out


def linear_system(x, s, tb):
    d, pr = lists(x)
    cls = collections.defaultdict(list)
    for i in range(6):
        cls[('d', d[i])].append(i)
    for m in range(15):
        cls[('p', pr[m])].append(6 + m)
    rows = [A1, A2, tb]
    for key in sorted(cls):
        rows.append(OBSM[cls[key]].sum(axis=0)[None, :])
    return np.vstack(rows) % P


def rank_mod(m2):
    r, c = m2.shape
    return flint.nmod_mat(r, c, m2.ravel().tolist(), P).rank()


def shape(x):
    col = None
    for j in range(6):
        if any(int(x[i, j]) for i in range(6)):
            col = [int(x[i, j]) for i in range(6)]
            break
    return min(tuple(sorted((l * v) % P for v in col)) for l in range(1, P))


def main():
    t0 = time.time()
    a = load()
    n = len(a)
    x = matrices(a)
    s = a[:, 0]
    assert set(np.unique(s)) <= {0, 1}
    # defining equations
    one = x.sum(axis=2) % P
    sq = np.einsum('nij,njk->nik', x, x) % P
    tr = np.trace(x, axis1=1, axis2=2) % P
    eq_ok = (one == 0).all(axis=1) & ((sq - s[:, None, None] * x) % P == 0).all(axis=(1, 2)) & (tr == (2 * s) % P)
    ranks = np.array([flint.nmod_mat(6, 6, [int(v) for v in x[q].ravel()], P).rank() for q in range(n)])
    perms, idx = perm_index()
    v21 = a[:, 1:]
    stab, dmin, omin = stab_and_least(v21, idx)
    wd = 17 ** np.arange(5, -1, -1, dtype=np.int64)
    wo = 17 ** np.arange(14, -1, -1, dtype=np.int64)
    own_d = (v21[:, :6] * wd).sum(axis=1)
    own_o = (v21[:, 6:] * wo).sum(axis=1)
    is_least = (own_d == dmin) & (own_o == omin)
    least_pairs = set(zip(dmin.tolist(), omin.tolist()))
    strictly_sorted = all((int(s[q]), int(own_d[q]), int(own_o[q])) < (int(s[q + 1]), int(own_d[q + 1]), int(own_o[q + 1]))
                          for q in range(n - 1))
    stratum = np.where(s == 1, 'I', np.where(ranks == 1, 'B1', 'B2'))
    mass = collections.Counter()
    for q in range(n):
        assert 720 % int(stab[q]) == 0
        mass[str(stratum[q])] += 720 // int(stab[q])
    keys = {}
    keyrows = collections.defaultdict(list)
    for q in range(n):
        d, pr = lists(x[q])
        k = (int(s[q]), tuple(sorted(d)), tuple(sorted(pr)))
        keys[q] = k
        keyrows[k].append(q)
    coll = {k: v for k, v in keyrows.items() if len(v) > 1}
    lin = {}
    triv = [q for q in range(n) if int(stab[q]) == 1]
    for c0 in range(0, len(triv), 5000):
        qs = triv[c0:c0 + 5000]
        tb = tangent_blocks(x[qs], s[qs])
        for u, q in enumerate(qs):
            lin[q] = rank_mod(linear_system(x[q], int(s[q]), tb[u]))
    shapes = {q: shape(x[q]) for q in range(n) if stratum[q] == 'B1'}
    # table
    lines = ['id\tstratum\trank\tstabiliser\teq_ok\tleast\tkey_rows\tlinear_rank\tshape']
    for q in range(n):
        kr = keyrows[keys[q]]
        lines.append('\t'.join([
            'B%05d' % q, str(stratum[q]), str(int(ranks[q])), str(int(stab[q])), str(bool(eq_ok[q])),
            str(bool(is_least[q])), ','.join('B%05d' % r for r in kr) if len(kr) > 1 else '',
            str(lin.get(q, '')), ','.join(map(str, shapes[q])) if q in shapes else '']))
    body = ('\n'.join(lines) + '\n').encode()
    (OUT / 'COVERAGE.tsv.gz').write_bytes(gzip.compress(body, mtime=0))
    strat_stab = collections.defaultdict(collections.Counter)
    for q in range(n):
        strat_stab[str(stratum[q])][int(stab[q])] += 1
    res = {
        'reps_sha256': sha(REPS), 'rows': n,
        'eq_ok_all': bool(eq_ok.all()),
        'rank_by_stratum': {k: dict(collections.Counter(int(ranks[q]) for q in range(n) if stratum[q] == k)) for k in ('I', 'B1', 'B2')},
        'rows_by_stratum': dict(collections.Counter(stratum.tolist())),
        'stabiliser_by_stratum': {k: dict(sorted(v.items())) for k, v in strat_stab.items()},
        'mass': dict(mass),
        'distinct_least_records': len(least_pairs) == n,
        'every_row_is_its_least_record': bool(is_least.all()),
        'strictly_sorted_by_s_then_record': strictly_sorted,
        'keys_by_s': dict(collections.Counter(k[0] for k in keyrows)),
        'collisions': [['B%05d' % r for r in v] for v in coll.values()],
        'linear_rank_hist': {k: dict(collections.Counter(lin[q] for q in lin if stratum[q] == k)) for k in ('I', 'B1', 'B2')},
        'shapes_B1': dict(collections.Counter(','.join(map(str, shapes[q])) for q in shapes)),
        'table_sha256': hashlib.sha256(body).hexdigest(),
        'seconds': round(time.time() - t0, 1),
    }
    (OUT / 'COVERAGE_BUILD.json').write_bytes((json.dumps(res, indent=1) + '\n').encode())
    print(json.dumps({k: v for k, v in res.items() if k not in ('shapes_B1',)}, indent=1))


if __name__ == '__main__':
    main()
