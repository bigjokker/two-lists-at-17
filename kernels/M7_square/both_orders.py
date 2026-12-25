"""both_orders.py -- the square's first-direction certificate (Astra, C1.json.gz) checked in BOTH orders of each pair.
Claude (lead), R231, new for the R231 reader. Standard library only.

Usage: python -I -B both_orders.py EXTRACTED_SQUARE_FOLDER OUT.json
EXTRACTED_SQUARE_FOLDER is a fresh extraction of A5-square-17-R227-local.zip (it holds verify.py and C1.json.gz).
For every record (x, y, k, S-row or matchings) Astra's certify(x, y, record) is run (forward), then the record is
reversed and certify(y, x, reversed) is run:
  * an S row (constant on the matched groups) becomes its values on y's groups;
  * a matching pi becomes sigma = pi^-1, the annihilator n becomes n'_k = -n_sigma(k), and a cubic witness T
    becomes T'_k = -(T_sigma(k) with its x and y column blocks exchanged).
Derivation: the reversed differences are f'_k = F_k(y) - F_sigma(k)(x) = -f_sigma(k), so with n' as above
n' f' = n f; M' z' = -P M z and q' = -P q give n' M' = 0 and n' q'(z') = (T' z')^t M' z'; the first surviving
condition n' c'(w') - (T' w')^t q'(w') equals n c(w) - (T w)^t q(w). The two orders must give equal counts, and the
covered orbit pairs must be all 86,660 pairs of all_pairs() (as in verify.main).
"""
import sys, os, json, gzip, time, ctypes
from collections import Counter

folder, outp = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
assert not os.path.exists(outp)
if not __debug__:
    raise SystemExit('run with assertions enabled')
sys.path.insert(0, folder)
import verify as V  # Astra's reader, from the extracted archive

t0 = time.time()
records = json.loads(gzip.decompress(open(os.path.join(folder, 'C1.json.gz'), 'rb').read()))


def reverse(r):
    x, y, k, coeff, ms = r[0], r[1], r[2], r[3], r[4] if len(r) > 4 else []
    if coeff:
        bx, by = V.buckets(V.jets(x)), V.buckets(V.jets(y))
        value = dict(zip(bx, coeff))
        return [y, x, k, [value[b] for b in by]]
    out = []
    for m in ms:
        pi = list(m[0])
        sigma = [0] * 21
        for i, j in enumerate(pi):
            sigma[j] = i
        n = m[1]
        n2 = [-n[sigma[t]] for t in range(21)]
        if len(m) == 2:
            out.append([sigma, n2])
        else:
            T = m[2]
            T2 = [[-v for v in (T[sigma[t]][6:12] + T[sigma[t]][0:6])] for t in range(21)]
            out.append([sigma, n2, T2])
    return [y, x, k, coeff, out]


fwd, rev = Counter(), Counter()
covered = set()
mism = 0
for r in records:
    x, y, k = r[:3]
    orb = {tuple(sorted((V.rep(x, h), V.rep(y, h)))) for h in range(1, 17)}
    assert len(orb) == k and not covered.intersection(orb)
    covered.update(orb)
    a = V.certify(x, y, r)
    b = V.certify(y, x, reverse(r))
    fwd.update(a)
    rev.update(b)
    if a != b:
        mism += 1
assert mism == 0 and fwd == rev
allp = V.all_pairs()
assert covered == allp
res = {'records': len(records), 'forward_counts': dict(fwd), 'reversed_counts': dict(rev), 'records_with_unequal_counts': mism,
       'covered_orbit_pairs': len(covered), 'all_pairs': len(allp), 'PASS': True, 'seconds': round(time.time() - t0, 1),
       'console_window': ctypes.windll.kernel32.GetConsoleWindow() if os.name == 'nt' else None}
with open(outp, 'x', encoding='utf-8', newline='\n') as f:
    json.dump(res, f, indent=1)
print(json.dumps(res))
print('PASS square C1 certificate in both orders of every pair')
