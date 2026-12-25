# R230 reader package copy of claude/r229/assembly/coverage/collide289.py (lead R229); only the path lines changed.
"""R229 lead: own test of the interior key collisions modulo 289, and own point counts for the census masses.

Part 1 (collisions). For each pair of different rows x, y of REPS.bin with one key (from COVERAGE.tsv.gz):
unknowns H, K (symmetric, 21 coordinates each) for lifts X = x + 17H, Y = y + 17K of the integer representatives.
Necessary conditions mod 17 (from X1 = 0, tr X = 2, X^2 = X mod 289 and the same for Y):
    H1 = -(x1)/17,  tr H = (2 - tr x)/17,  xH + Hx - H = (x - x^2)/17,   and the same for (y, K);
and, for every class C (type, residue c) of the common key, equality mod 289 of the class sums of the lifted values:
    sum_{C(x)} v(H) - sum_{C(y)} v(K) = (sum_{C(y)} v(y) - sum_{C(x)} v(x)) / 17.
Inconsistent (augmented rank > coefficient rank) means: no two planes with these reductions have equal lists.
Part 2 (counts). Brute force over the sum-zero space V of F_17^6: isotropic vectors; all 2-planes of V by reduced
echelon forms with their Gram ranks. These give the stratum masses independently of any formula.
Writes claude/r229/assembly/coverage/COLLIDE289.json.
"""
from pathlib import Path
import gzip, itertools, json, sys, time
import numpy as np
import flint

P = 17
# R230 package copy: paths are arguments (python -I -B census_collide.py REPS.bin OUTDIR); reads OUTDIR/COVERAGE.tsv.gz
REPS = Path(sys.argv[1])
OUT = Path(sys.argv[2]) / 'COLLIDE289.json'
PAIRS = [(i, j) for i in range(6) for j in range(i + 1, 6)]
COORD = [(i, i) for i in range(6)] + PAIRS
POS = {c: k for k, c in enumerate(COORD)}


def row_matrix(q):
    raw = REPS.read_bytes()[22 * q:22 * q + 22]
    x = np.zeros((6, 6), dtype=np.int64)
    for i in range(6):
        x[i, i] = raw[1 + i]
    for m, (i, j) in enumerate(PAIRS):
        x[i, j] = x[j, i] = raw[7 + m]
    return int(raw[0]), x


def coef(a, b):
    r = [0] * 21
    r[POS[(min(a, b), max(a, b))]] = 1
    return r


def obs(x, lab):
    if lab < 6:
        return int(x[lab, lab])
    i, j = PAIRS[lab - 6]
    return int(x[i, i] + x[j, j] + 2 * x[i, j])


def obs_coef(lab):
    r = [0] * 21
    if lab < 6:
        r[lab] = 1
    else:
        i, j = PAIRS[lab - 6]
        r[i] += 1; r[j] += 1; r[6 + lab - 6] += 2
    return r


def lift_block(x):
    """Rows (21 coefficients) and right-hand sides (integers, already divided by 17) for one matrix."""
    rows, rhs = [], []
    x1 = x.sum(axis=1)
    for a in range(6):
        r = [0] * 21
        for b in range(6):
            r = [u + v for u, v in zip(r, coef(a, b))]
        assert x1[a] % P == 0
        rows.append(r); rhs.append(-int(x1[a]) // P)
    t = int(np.trace(x))
    assert (2 - t) % P == 0
    rows.append([1] * 6 + [0] * 15); rhs.append((2 - t) // P)
    x2 = x @ x
    for (a, b) in COORD:
        r = [0] * 21
        for c in range(6):
            if x[a, c]:
                r = [u + int(x[a, c]) * v for u, v in zip(r, coef(c, b))]
            if x[c, b]:
                r = [u + int(x[c, b]) * v for u, v in zip(r, coef(a, c))]
        r = [u - v for u, v in zip(r, coef(a, b))]
        d = int(x[a, b] - x2[a, b])
        assert d % P == 0
        rows.append(r); rhs.append(d // P)
    return rows, rhs


def classes(x):
    cl = {}
    for lab in range(21):
        typ = 'd' if lab < 6 else 'p'
        cl.setdefault((typ, obs(x, lab) % P), []).append(lab)
    return cl


def test_pair(qx, qy):
    sx, x = row_matrix(qx)
    sy, y = row_matrix(qy)
    assert sx == sy == 1
    rx, bx = lift_block(x)
    ry, by = lift_block(y)
    rows = [r + [0] * 21 for r in rx] + [[0] * 21 + r for r in ry]
    rhs = bx + by
    cx, cy = classes(x), classes(y)
    assert {k: len(v) for k, v in cx.items()} == {k: len(v) for k, v in cy.items()}, 'keys differ'
    for k in sorted(cx):
        r = [0] * 42
        for lab in cx[k]:
            for i, v in enumerate(obs_coef(lab)):
                r[i] += v
        for lab in cy[k]:
            for i, v in enumerate(obs_coef(lab)):
                r[21 + i] -= v
        d = sum(obs(y, lab) for lab in cy[k]) - sum(obs(x, lab) for lab in cx[k])
        assert d % P == 0
        rows.append(r); rhs.append(d // P)
    m = flint.nmod_mat(len(rows), 42, [v % P for r in rows for v in r], P)
    aug = flint.nmod_mat(len(rows), 43, [v % P for r, b in zip(rows, rhs) for v in r + [b]], P)
    # controls: each lift system alone is consistent (the rows do lift mod 289)
    mx = flint.nmod_mat(len(rx), 21, [v % P for r in rx for v in r], P)
    ax = flint.nmod_mat(len(rx), 22, [v % P for r, b in zip(rx, bx) for v in r + [b]], P)
    my = flint.nmod_mat(len(ry), 21, [v % P for r in ry for v in r], P)
    ay = flint.nmod_mat(len(ry), 22, [v % P for r, b in zip(ry, by) for v in r + [b]], P)
    # control 2: the same class-sum system for a row against ITSELF (x = y) must be consistent
    return dict(x='B%05d' % qx, y='B%05d' % qy, classes=len(cx), coefficient_rank=m.rank(), augmented_rank=aug.rank(),
                inconsistent=aug.rank() > m.rank(), x_lifts=mx.rank() == ax.rank(), y_lifts=my.rank() == ay.rank(),
                x_lift_kernel=21 - mx.rank(), y_lift_kernel=21 - my.rank())


def self_control(q):
    """x against itself: the system must be consistent (H = K any common lift)."""
    sx, x = row_matrix(q)
    rx, bx = lift_block(x)
    rows = [r + [0] * 21 for r in rx] + [[0] * 21 + r for r in rx]
    rhs = bx + bx
    cx = classes(x)
    for k in sorted(cx):
        r = [0] * 42
        for lab in cx[k]:
            for i, v in enumerate(obs_coef(lab)):
                r[i] += v
                r[21 + i] -= v
        rows.append(r); rhs.append(0)
    m = flint.nmod_mat(len(rows), 42, [v % P for r in rows for v in r], P)
    aug = flint.nmod_mat(len(rows), 43, [v % P for r, b in zip(rows, rhs) for v in r + [b]], P)
    return aug.rank() == m.rank()


def counts():
    # basis of V = sum-zero vectors in F_17^6: e_i - e_5, i = 0..4; Gram Q_ij = 1 + delta_ij
    Q = np.ones((5, 5), dtype=np.int64) + np.eye(5, dtype=np.int64)
    # isotropic vectors (including 0)
    g = np.array(list(itertools.product(range(P), repeat=5)), dtype=np.int64)
    qv = np.einsum('ni,ij,nj->n', g, Q, g) % P
    iso = int((qv == 0).sum())
    # all 2-planes of F_17^5 by reduced echelon forms, Gram rank of each
    n_tot = n_nd = n_ti = n_r1 = 0
    for i, j in itertools.combinations(range(5), 2):
        free1 = [c for c in range(i + 1, 5) if c != j]
        free2 = [c for c in range(j + 1, 5)]
        nf = len(free1) + len(free2)
        inner = min(nf, 4)
        outer = nf - inner
        tail = np.array(list(itertools.product(range(P), repeat=inner)), dtype=np.int64).reshape(-1, inner) if inner else np.zeros((1, 0), dtype=np.int64)
        for head in itertools.product(range(P), repeat=outer):
            m = len(tail)
            vals = np.hstack([np.tile(np.array(head, dtype=np.int64), (m, 1)), tail]) if outer else tail
            b1 = np.zeros((m, 5), dtype=np.int64); b2 = np.zeros((m, 5), dtype=np.int64)
            b1[:, i] = 1; b2[:, j] = 1
            for u, c in enumerate(free1):
                b1[:, c] = vals[:, u]
            for u, c in enumerate(free2):
                b2[:, c] = vals[:, len(free1) + u]
            g11 = np.einsum('ni,ij,nj->n', b1, Q, b1) % P
            g12 = np.einsum('ni,ij,nj->n', b1, Q, b2) % P
            g22 = np.einsum('ni,ij,nj->n', b2, Q, b2) % P
            det = (g11 * g22 - g12 * g12) % P
            zero = (g11 == 0) & (g12 == 0) & (g22 == 0)
            n_tot += m
            n_nd += int((det != 0).sum())
            n_ti += int(zero.sum())
            n_r1 += int(((det == 0) & ~zero).sum())
    return dict(isotropic_vectors_with_zero=iso, isotropic_lines=(iso - 1) // (P - 1), planes=n_tot,
                nondegenerate_planes=n_nd, totally_isotropic_planes=n_ti, radical_one_planes=n_r1,
                interior_points=n_nd, rank_one_boundary_points=((iso - 1) // (P - 1)) * (P - 1),
                rank_two_boundary_points=n_ti * (P ** 3 - P ** 2))


def main():
    t0 = time.time()
    tab = gzip.decompress((Path(sys.argv[2]) / 'COVERAGE.tsv.gz').read_bytes()).decode().splitlines()
    hdr = tab[0].split('\t')
    groups = sorted({r.split('\t')[hdr.index('key_rows')] for r in tab[1:]} - {''})
    res = {'pairs': [], 'groups': groups}
    for g in groups:
        ids = [int(t[1:]) for t in g.split(',')]
        for a, b in itertools.combinations(ids, 2):
            res['pairs'].append(test_pair(a, b))
            res['pairs'].append(test_pair(b, a))
    res['self_controls_consistent'] = {('B%05d' % int(t[1:])): self_control(int(t[1:])) for g in groups for t in g.split(',')}
    res['counts'] = counts()
    res['seconds'] = round(time.time() - t0, 1)
    OUT.write_bytes((json.dumps(res, indent=1) + '\n').encode())
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
