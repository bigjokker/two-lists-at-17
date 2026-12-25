"""mutate_certs.py -- negative controls for verify_cross_cert.py (R230 lead). Writes mutated copies of one real certificate:
  coef2 : one pivot coefficient doubled                     (lower jets no longer vanish)
  drop  : one pivot term removed                            (lower jets no longer vanish)
  swap  : omega2 replaced by omega                          (both sides the same direction: Delta = 0)
  delta : the claimed Delta mod 17 shifted by 1             (a wrongly evaluated right-hand side, as in the R229 error)
  sides : the dumped side-A and side-B label sets exchanged (the dump no longer matches the recomputed matching)
Each must be REJECTED. The verifier never rescales rows: Delta is evaluated from the explicit combination itself.
Usage: python -I -B mutate_certs.py CERT_IN.json OUT_DIR
"""
import sys, os, json, copy
from fractions import Fraction as Fr
src = json.load(open(sys.argv[1], encoding='utf-8'))
out = sys.argv[2]
os.makedirs(out, exist_ok=True)
pick = next(r for r in src['results'] if isinstance(r.get('certificate'), dict) and 'explicit' in r['certificate']
            and len(r['certificate']['explicit']['terms']) >= 3)
def write(tag, r):
    d = dict(src); d['results'] = [r]; d['pairs'] = 1; d['excluded_exactly'] = 1; d['survivors'] = []
    json.dump(d, open(os.path.join(out, 'MUT_%s.json' % tag), 'w', encoding='utf-8'), indent=0)
r = copy.deepcopy(pick); t = r['certificate']['explicit']['terms']; t[1]['coef'] = str(2 * Fr(t[1]['coef'])); write('coef2', r)
r = copy.deepcopy(pick); del r['certificate']['explicit']['terms'][1]; write('drop', r)
r = copy.deepcopy(pick); r['omega2'] = list(r['omega']); write('swap', r)
r = copy.deepcopy(pick); r['certificate']['Delta_mod_17'] = (r['certificate']['Delta_mod_17'] + 1) % 17; write('delta', r)
r = copy.deepcopy(pick); m = r['certificate']['explicit']['matched']; r['certificate']['explicit']['matched'] = [[b, a] for a, b in m]; write('sides', r)
print(json.dumps({'source': sys.argv[1], 'omega': pick['omega'], 'omega2': pick['omega2'],
                  'terms': len(pick['certificate']['explicit']['terms']), 'written': sorted(os.listdir(out))}))
