"""run_m4.py -- module M4 of the R230 local reader: the 352 W(b) pair certificates at the cross B70015. Claude (lead), R230.
Verifies every explicit certificate in certs/ with verify_cross_cert.py (independent verifier, standard library only):
  certs/CERT4_open352_p*_d3.json, *_d4.json, *_d5.json  -- all 352 open orbit pairs of C1 at the cross
      (C1: 1,184 colliding orbit pairs; 832 excluded by C1-bis; these 352 by an exact certificate at degree 3, 4 or 5)
  certs/CERT4_cross_d3/d4/d5.json                        -- the 44 F_17^*-class representatives (R229's runs)
and requires: chart bound to the B70015 bytes of ../data/REPS.bin; 288 + 56 + 8 = 352 distinct pairs certified.
Usage: python -I -B run_m4.py NEW_OUT.json
"""
import sys, os, json, glob
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import verify_cross_cert as V
out = os.path.abspath(sys.argv[1])
assert not os.path.exists(out)
files = sorted(glob.glob(os.path.join(HERE, 'certs', 'CERT4_open352_p*_d*.json'))) + \
        sorted(glob.glob(os.path.join(HERE, 'certs', 'CERT4_cross_d*.json')))
assert len(files) == 15, len(files)
sys.argv = ['verify_cross_cert.py', os.path.join(HERE, '..', 'data', 'REPS.bin')] + files + [out]
V.main()
r = json.load(open(out, encoding='utf-8'))
pairs = {}
for c in r['certificates']:
    if 'open352' in c.get('file', '') and c.get('ok'):
        pairs[(tuple(c['omega']), tuple(c['omega2']))] = c['d']
by_d = {}
for d in pairs.values():
    by_d[d] = by_d.get(d, 0) + 1
ok = (r['summary']['failed'] == 0 and r['summary']['chart_record_matches'] and len(pairs) == 352
      and by_d == {3: 288, 4: 56, 5: 8})
print(json.dumps({'open_pairs_certified': len(pairs), 'by_degree': by_d, 'failed': r['summary']['failed'],
                  'PASS': ok}))
if not ok:
    raise SystemExit('M4 FAIL')
