#!/usr/bin/env python3
"""Tiny checker of the three exclusions mod 289 (standard library only, any platform).

  python -I -B tiny_check.py REPS.bin SHORT.json [--worked B43653]

For each separator (rows x, y; terms (size, residue, c)): A_z = sum_e c(|e|, v_e(z) mod 17) d_e d_e^T; checks that
[A_z, z] vanishes on the sum-zero space mod 17 (basis e_a - e_5) for z = x and z = y; lifts z to H = 3U^2 - 2U^3 mod 289
(U: the residues with the diagonal reset so that U1 = 0 exactly) and checks H^2 = H, H1 = 0; prints
F_z = trace(A_z H) mod 289 and requires the stated values and F_x != F_y.  Exit 0 iff all three pass.
"""
import json
import sys

PAIRS = [(i, j) for i in range(6) for j in range(i + 1, 6)]
LABELS = [(i,) for i in range(6)] + PAIRS


def row(data, k):
    r = data[22 * k:22 * k + 22]
    x = [[0] * 6 for _ in range(6)]
    for i in range(6):
        x[i][i] = r[1 + i]
    for t, (i, j) in enumerate(PAIRS):
        x[i][j] = x[j][i] = r[7 + t]
    return x


def mul(a, b, m):
    return [[sum(a[i][k] * b[k][j] for k in range(6)) % m for j in range(6)] for i in range(6)]


def val(m, e):
    return sum(m[a][b] for a in e for b in e)


def check(x, terms, worked=False):
    c = {(s, r): v for s, r, v in terms}
    A = [[0] * 6 for _ in range(6)]
    for e in LABELS:
        for a in e:
            for b in e:
                A[a][b] += c.get((len(e), val(x, e) % 17), 0)
    C = [[(u - w) % 17 for u, w in zip(r1, r2)] for r1, r2 in zip(mul(A, x, 17), mul(x, A, 17))]
    admissible = all((C[a][b] - C[a][5] - C[5][b] + C[5][5]) % 17 == 0 for a in range(5) for b in range(5))
    U = [[x[i][j] if i != j else 0 for j in range(6)] for i in range(6)]
    for i in range(6):
        U[i][i] = -sum(U[i])
    U2 = mul(U, U, 289)
    U3 = mul(U2, U, 289)
    H = [[(3 * U2[i][j] - 2 * U3[i][j]) % 289 for j in range(6)] for i in range(6)]
    assert mul(H, H, 289) == H and all(sum(r) % 289 == 0 for r in H)
    assert all((H[i][j] - x[i][j]) % 17 == 0 for i in range(6) for j in range(6))
    F = sum(c.get((len(e), val(x, e) % 17), 0) * val(H, e) for e in LABELS) % 289
    if worked:
        for e in LABELS:
            k = (len(e), val(x, e) % 17)
            if c.get(k, 0):
                print('  label %-6s group %-8s value mod 289 %3d  coefficient %3d' % (
                    ''.join(map(str, e)), str(k), val(H, e) % 289, c[k]))
        print('  F = %d (mod 289)' % F)
    return admissible, F


def main():
    data = open(sys.argv[1], 'rb').read()
    sep = json.load(open(sys.argv[2], encoding='utf-8'))['separators']
    worked = sys.argv[4] if len(sys.argv) > 4 and sys.argv[3] == '--worked' else None
    ok = True
    for s in sep:
        res = []
        for k in s['rows']:
            if worked == 'B%05d' % k:
                print('worked row B%05d' % k)
            res.append(check(row(data, k), s['terms'], worked == 'B%05d' % k))
        good = res[0][0] and res[1][0] and [res[0][1], res[1][1]] == s['values'] and res[0][1] != res[1][1]
        ok = ok and good
        print('B%05d/B%05d admissible %s %s F %d %d %s' % (s['rows'][0], s['rows'][1], res[0][0], res[1][0],
                                                         res[0][1], res[1][1], 'PASS' if good else 'FAIL'))
    print('PASS' if ok else 'FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
