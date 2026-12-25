#!/usr/bin/env python3
"""Census in a few lines (standard library, any platform):  python -I -B tiny_census.py REPS.bin
Checks every 22-byte row (s, diagonal, upper triangle mod 17): x1 = 0, x^2 = s x, tr x = 2s, rank 2 (s = 1) or 1-2 (s = 0);
each row is the least record of its S6-orbit (sorted diagonal, then least off-diagonal word over the permutations that keep
the diagonal sorted; the number of minimizers is |Stab|); records increase; orbit sizes 720/|Stab| add up to the three
masses; the keys (s, sorted singleton list, sorted pair list) are distinct except for the three listed interior pairs."""
import itertools
import sys

q, E = 17, [(i, j) for i in range(6) for j in range(i + 1, 6)]


def rank(m):
    m, r = [row[:] for row in m], 0
    for c in range(6):
        p = next((i for i in range(r, 6) if m[i][c] % q), None)
        if p is not None:
            m[r], m[p] = m[p], m[r]
            inv = pow(m[r][c], q - 2, q)
            for i in range(6):
                if i != r:
                    f = m[i][c] * inv
                    m[i] = [(a - f * b) % q for a, b in zip(m[i], m[r])]
            r += 1
    return r


data = open(sys.argv[1], 'rb').read()
iso = (q + 1) * (q * q + 1)
masses = {'I': (q**5 - 1) * (q**4 - 1) // ((q * q - 1) * (q - 1)) - iso * (q * q + 1), 'B1': iso * (q - 1), 'B2': iso * (q**3 - q * q)}
mass, keys, prev = {'I': 0, 'B1': 0, 'B2': 0}, {}, b''
for k in range(len(data) // 22):
    r = data[22 * k:22 * k + 22]
    s, x = r[0], [[0] * 6 for _ in range(6)]
    for i in range(6):
        x[i][i] = r[1 + i]
    for (i, j), v in zip(E, r[7:]):
        x[i][j] = x[j][i] = v
    assert r > prev and max(r) < q and s in (0, 1)
    prev = r
    assert all(sum(row) % q == 0 for row in x) and sum(x[i][i] for i in range(6)) % q == 2 * s
    assert all((sum(x[i][t] * x[t][j] for t in range(6)) - s * x[i][j]) % q == 0 for i in range(6) for j in range(6))
    rk = rank(x)
    assert (s, rk) in ((1, 2), (0, 1), (0, 2))
    blocks = [[i for i in range(6) if x[i][i] == d] for d in sorted(set(x[i][i] for i in range(6)))]
    best, stab = None, 0
    for choice in itertools.product(*map(itertools.permutations, blocks)):
        pi = sum(choice, ())
        w = bytes([x[pi[i]][pi[i]] for i in range(6)] + [x[pi[i]][pi[j]] for i, j in E])
        best, stab = (w, 1) if best is None or w < best else (best, stab + (w == best))
    assert best == r[1:], 'row %d is not the least record of its orbit' % k
    mass['I' if s else 'B%d' % rk] += 720 // stab
    key = (s, bytes(sorted(r[1:7])), bytes(sorted((x[i][i] + x[j][j] + 2 * x[i][j]) % q for i, j in E)))
    keys.setdefault(key, []).append(k)
assert mass == masses, mass
assert sorted(v for v in keys.values() if len(v) > 1) == [[39771, 39775], [43653, 43654], [57837, 57840]]
print('PASS', len(data) // 22, 'rows', mass, len(keys), 'keys')
