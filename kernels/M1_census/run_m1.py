"""run_m1.py -- module M1 (census and keys) of the R230 local reader. Claude (lead), R230.
Runs census_build.py and census_collide.py (copies of the lead's R229 programs, paths as arguments) on ../data/REPS.bin
into a fresh folder OUT (must not exist), then compares with expected/ (R229 outputs): COVERAGE.tsv.gz byte-equal,
COVERAGE_BUILD.json and COLLIDE289.json equal apart from the 'seconds' field.
Checks done by the two programs (see their headers): equations mod 17 and ranks of all 70,330 records, stabilisers from
all 720 permutations, distinct least records (distinct S6-orbits), orbit masses against brute-force counts of all
residue matrices (24,221,090 / 83,520 / 24,137,280), keys (34,380 boundary keys distinct; three interior collisions),
stacked rank 21 at the trivial-stabiliser rows, rank-one shapes; the three collisions inconsistent mod 289.
Usage: python -I -B run_m1.py OUT      (needs numpy and python-flint)
"""
import sys, os, json, gzip, time, importlib
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
out = os.path.abspath(sys.argv[1])
os.makedirs(out)
reps = os.path.join(HERE, '..', 'data', 'REPS.bin')
t0 = time.time()
sys.argv = ['census_build.py', reps, out]
import census_build
census_build.main()
t1 = time.time()
sys.argv = ['census_collide.py', reps, out]
import census_collide
census_collide.main()
t2 = time.time()
def strip(d):
    return {k: v for k, v in d.items() if k != 'seconds'}
exp = os.path.join(HERE, 'expected')
same_tsv = open(os.path.join(out, 'COVERAGE.tsv.gz'), 'rb').read() == open(os.path.join(exp, 'COVERAGE.tsv.gz'), 'rb').read()
b_new = json.load(open(os.path.join(out, 'COVERAGE_BUILD.json'))); b_old = json.load(open(os.path.join(exp, 'COVERAGE_BUILD.json')))
c_new = json.load(open(os.path.join(out, 'COLLIDE289.json'))); c_old = json.load(open(os.path.join(exp, 'COLLIDE289.json')))
res = {'COVERAGE.tsv.gz_byte_equal': same_tsv, 'COVERAGE_BUILD_equal_except_seconds': strip(b_new) == strip(b_old),
       'COLLIDE289_equal_except_seconds': strip(c_new) == strip(c_old), 'mass': b_new.get('mass'),
       'collision_pairs_inconsistent': [p['inconsistent'] for p in c_new['pairs']],
       'build_seconds': round(t1 - t0, 1), 'collide_seconds': round(t2 - t1, 1)}
res['PASS'] = res['COVERAGE.tsv.gz_byte_equal'] and res['COVERAGE_BUILD_equal_except_seconds'] and res['COLLIDE289_equal_except_seconds']
print(json.dumps(res))
if not res['PASS']:
    raise SystemExit('M1 FAIL')
