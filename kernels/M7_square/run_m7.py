"""run_m7.py -- module M7 of the R231 local reader: the square with two zero vectors, row B37041.

Claude (lead), R231. code/ = the lead's R228 square programs (bytes unchanged; docs/SQUARE_AUDIT_R228.md), expected/ =
outputs of the accepted R228 runs, JOBS.json = those runs with their arguments. The first direction (C1) is Astra's
proof with its own reader: A5-square-17-R227-local.zip (README, SHORT_SWAP, THREE_FIXED, RECTANGLE, verify.py ...).
Python 3.11 with assertions, numpy, python-flint (sympy for Astra's hand_checks.py). Commands:
  python -I -B run_m7.py job ID NEW_OUT_DIR       one job (~1 s to 6 min)
  python -I -B run_m7.py all NEW_OUT_DIR          all ten jobs in order (~12 min on one core)
  python -I -B run_m7.py compare NEW_OUT_DIR      each new output equals expected/ (timing keys ignored)
  python -I -B run_m7.py decide NEW_OUT_DIR SQUARE_FOLDER BOTH_ORDERS.json REPS.bin DECISION.json
        SQUARE_FOLDER = a fresh extraction of A5-square-17-R227-local.zip (after verify.py ran there);
        BOTH_ORDERS.json = output of both_orders.py on that folder. Joins every step of the square's descent.
  python -I -B run_m7.py controls NEW_OUT_DIR SQUARE_FOLDER BOTH_ORDERS.json REPS.bin CONTROLS.json
        wrong-centre and wrong-route mutations; each must be rejected
"""
import sys, os, json, runpy, subprocess, importlib.util, itertools, copy
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.join(HERE, 'code')
EXP = os.path.join(HERE, 'expected')
JOBS = json.load(open(os.path.join(HERE, 'JOBS.json'), encoding='utf-8'))['jobs']
P = 17
ROW = 37041
NPROJ = (P ** 6 - 1) // (P - 1)
HAND = {(15, 15, 1, 0, 0, 1): 'short exchange: SHORT_SWAP.md (Astra; Opus R228: holds at every depth)',
        (0, 0, 1, 16, 1, 0): 'three fixed coordinates: THREE_FIXED.md (Astra; Opus R228: holds at every depth)'}
RECT = (16, 1, 0, 16, 1, 0)
LEMMAS = {'C1 (first direction, every depth)': 'README.md secs. 1-3 in A5-square-17-R227-local.zip (Astra; Neon R228 '
          'independent reader)', 'chart and group (order 16)': 'README.md sec. 1 (Astra); docs/SQUARE_AUDIT_R228.md D1',
          'Lemma R (relabelling)': 'docs/SQUARE_AUDIT_R228.md sec. 4 (lead R228; proved by hand, no second reader)',
          'Lemma S, Lemma C, Lemma M, certification rules': 'docs/R226X_CHUNK1.md secs. 1-3 (Fable522 R226X; by hand)',
          'Lemmas V, V2, W(a), closure certificate': 'docs/SQUARE_AUDIT_R228.md sec. 5 (lead R228; by hand)',
          'the eight rectangle comparisons': 'RECTANGLE.md secs. 1-4 (Astra; L-Fable R228: correct, conditional on '
          'the completeness of the eight, which rect2_df4 supplies)'}


class Reject(Exception):
    pass


def need(c, m):
    if not c:
        raise Reject(m)


def find(jid):
    m = [j for j in JOBS if j['id'] == jid]
    assert len(m) == 1, jid
    return m[0]


def run_job(jid, outdir):
    j = find(jid)
    os.makedirs(outdir, exist_ok=True)
    argv = [os.path.join(outdir, a[4:]) if a.startswith('OUT/') else a for a in j['args']]
    for a in j['inputs']:
        assert os.path.isfile(os.path.join(outdir, a[4:])), 'missing input ' + a
    out = os.path.join(outdir, j['output'])
    assert not os.path.exists(out), 'output exists: ' + out
    prog = os.path.join(CODE, j['program'])
    sys.path.insert(0, CODE)
    sys.argv = [prog] + argv
    runpy.run_path(prog, run_name='__main__')
    assert os.path.isfile(out), 'no output ' + out


def run_all(outdir):
    for j in JOBS:
        r = subprocess.run([sys.executable, '-I', '-B', os.path.abspath(__file__), 'job', j['id'], outdir],
                           creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
        print(j['id'], 'exit', r.returncode, flush=True)
        assert r.returncode == 0, j['id']


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if 'seconds' not in k}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def compare(outdir):
    res = []
    for j in JOBS:
        new = strip(json.load(open(os.path.join(outdir, j['output']), encoding='utf-8')))
        old = strip(json.load(open(os.path.join(EXP, j['output']), encoding='utf-8')))
        res.append({'job': j['id'], 'output': j['output'], 'equal_ignoring_timing': new == old})
    ok = all(r['equal_ignoring_timing'] for r in res)
    print(json.dumps({'compared': len(res), 'equal': sum(r['equal_ignoring_timing'] for r in res), 'PASS': ok}))
    return res, ok


class Chart:
    def __init__(self):
        sp = importlib.util.spec_from_file_location('sq_common_m7', os.path.join(CODE, 'sq_common.py'))
        self.m = importlib.util.module_from_spec(sp)
        sp.loader.exec_module(self.m)
        self.G = self.m.group()
        self.R = [self.m.rho_mod(g) for g in self.G]

    def canon(self, w):
        best = None
        for M in self.R:
            v = [sum(M[i][k] * w[k] for k in range(6)) % P for i in range(6)]
            for c in range(1, P):
                code = sum(((c * v[i]) % P) * P ** i for i in range(6))
                best = code if best is None or code < best else best
        return best

    def classes(self, ws):
        return {self.canon(w) for w in ws}

    def record(self):
        m = self.m
        BW = m.BW
        Gi = m.inv(m.matmul(BW, m.transpose(BW)))
        P0 = [[sum(BW[r][i] * Gi[r][s] * BW[s][j] for r in range(2) for s in range(2)) for j in range(6)] for i in range(6)]
        return [1] + [m.red(P0[i][i]) for i in range(6)] + [m.red(P0[i][j]) for (i, j) in m.EDGES]


def bind(ch, reps, row):
    need(len(ch.G) == 16, 'group order %d' % len(ch.G))
    rec = ch.record()
    target = list(reps[22 * row: 22 * row + 22])
    edges = list(itertools.combinations(range(6), 2))
    for s in itertools.permutations(range(6)):
        d2 = [0] * 6
        for i in range(6):
            d2[s[i]] = rec[1 + i]
        o2 = {tuple(sorted((s[i], s[j]))): rec[7 + k] for k, (i, j) in enumerate(edges)}
        if [1] + d2 + [o2[e] for e in edges] == target:
            return {'row': 'B%05d' % row, 'group_order': 16, 'substitution': 'identity' if list(s) == list(range(6))
                    else list(s), 'chart_record_hex': bytes(rec).hex(), 'row_record_hex': bytes(target).hex()}
    raise Reject('square chart is not in the S6-orbit of B%05d' % row)


def decide(O, folder, both, reps, row=ROW, hand=None, rect_name='RECT2_DF4.json'):
    hand = HAND if hand is None else hand
    ch = Chart()
    d = {'binding': bind(ch, reps, row)}
    sys.path.insert(0, folder)
    V = importlib.import_module('verify')
    labels = [tuple(x) for x in ch.m.LABELS]
    need(labels == [tuple(c) for c in V.cells] == [(i,) for i in range(6)] + list(itertools.combinations(range(6), 2)),
         'label order differs between the chart, Astra\'s reader and the REPS.bin layout')
    d['labels'] = 'singletons 0..5, then the fifteen pairs in lexicographic order (chart = reader = REPS.bin)'
    need(both['PASS'] and both['records'] == 10854 and both['forward_counts'] == both['reversed_counts'] ==
         {'S': 10839, 'Q': 7160, 'C': 392} and both['covered_orbit_pairs'] == both['all_pairs'] == 86660, 'C1 both orders')
    steps = [{'step': 'C1 (README, Astra)', 'records': 10854, 'S': 10839, 'Q': 7160, 'C': 392, 'orbit_pairs': 86660,
              'both_orders': 'reversed certificate accepted for every record (both_orders.py)'}]
    cen, free, v2, stab = O['CENSUS.json'], O['FREE.json'], O['FREE_V2.json'], O['STAB.json']
    need(cen['nonzero_points'] == P ** 6 - 1 and cen['free_points'] + cen['points_with_stabiliser'] == P ** 6 - 1, 'census')
    fp = free['stats_projective']
    need(fp['free']['points'] + fp['stab']['points'] == NPROJ == free['projective_points'], 'free + stab points')
    after_v = [x['omega'] for x in free['free_r1_fail']]
    need(len(after_v) == fp['free']['r1_lt6'] == v2['points'] and v2['set_closed_under_G'] and v2['all_saturated'], 'V2 input')
    need({tuple(r['omega']) for r in v2['results']} == {tuple(w) for w in after_v}, 'V2 points = after-V points')
    need(all(r['rank_with_V2'] == 6 for r in v2['results']) and v2['all_pass_with_V2'], 'V2 does not repair all')
    steps.append({'step': 'C2 free', 'projective_points': fp['free']['points'], 'after_V': len(after_v),
                  'after_V2': 0, 'V2_classes': v2['GxFstar_classes']})
    need(stab['classes'] == cen['n_classes_with_stabiliser'] == 1914, 'stab classes')
    fails = [f['omega'] for f in stab['failures']]
    sc = ch.classes(fails)
    f4 = O['FINER4.json']['results']
    need(ch.classes([r['omega'] for r in f4]) == sc and len(f4) == len(fails), 'FINER4 list = Lemma S failures')
    left = [r['omega'] for r in f4 if not r['pass_with_finer']]
    cn = O['CONE2_r2.json']['results']
    need(all(r['pass'] for r in cn), 'second-level failure')
    rest = ch.classes(left) - ch.classes([r['omega'] for r in cn])
    need(len(ch.classes([r['omega'] for r in cn]) & ch.classes(left)) == len(cn), 'CONE2 list inside the FINER4 failures')
    need(rest == ch.classes([list(k) for k in hand] + [list(RECT)]), 'remaining classes = hand notes + rectangle')
    r4 = O[rect_name]
    need(ch.canon(r4['omega']) == ch.canon(list(RECT)), 'rectangle omega')
    cone = r4['cone']
    need(cone['free_points_rank_deficient'] == 0 and cone['stabiliser_all_pass'] and r4['H2_codim1'] and
         r4['H3_complete'] and r4['gr2_orthogonal_to_q'] and r4['q_has_invariant_part'], 'rectangle second level')
    rj = json.load(open(os.path.join(folder, 'rectangle.json'), encoding='utf-8'))
    eight = {frozenset((tuple(a), tuple(b))) for a, b in rj['comparisons']}
    found = {frozenset((tuple(a), tuple(b))) for a, b in cone['C1_colliding_groups']}
    need(cone['C1_colliding_orbit_pairs'] == len(found) == 8 and found == eight,
         'second-level collisions (%d) differ from the eight of rectangle.json' % len(found))
    steps.append({'step': 'C2 stabiliser', 'classes': 1914, 'Lemma_S_pass': 1914 - len(fails), 'Lemma_S_fail': len(fails),
                  'successors': {'W(a) degree 4': len(f4) - len(left), 'second level (Lemma C)': len(cn),
                                 'hand notes': [hand[k] for k in sorted(hand)],
                                 'rectangle (16,1,0,16,1,0)': 'rect2_df4: second-level C1 leaves exactly the eight pairs '
                                 'of rectangle.json (set equality, unordered pairs); free and 296 stabiliser classes '
                                 'pass; then RECTANGLE.md secs. 1-4'}})
    n4 = O['FINER4_noV2.json']['results']
    need(all(r['pass_with_finer'] for r in n4), 'V\'\' control')
    need(not O['RECT2_DF1.json']['cone']['pass'], 'DF1 control passed unexpectedly')
    d['steps'] = steps
    d['run_controls'] = {'FINER4_noV2': 'the three W(a) classes pass without V\'\'',
                         'RECT2_DF1': {'pass': False, 'colliding': O['RECT2_DF1.json']['cone']['C1_colliding_orbit_pairs']}}
    d['premises'] = {'computations': 'outputs of the jobs in JOBS.json, Astra\'s verify.py, both_orders.py',
                     'hand_lemmas': LEMMAS, 'not_used': 'no R226X output, no bound 54, no earlier verdict of this row'}
    d['decision'] = 'decided'
    return d


def main():
    a = sys.argv[1:]
    if not __debug__:
        raise SystemExit('run with assertions enabled')
    if a[0] == 'job':
        run_job(a[1], os.path.abspath(a[2]))
    elif a[0] == 'all':
        run_all(os.path.abspath(a[1]))
    elif a[0] == 'compare':
        res, ok = compare(a[1])
        if len(a) > 2:
            json.dump({'results': res, 'PASS': ok}, open(a[2], 'x', encoding='utf-8', newline='\n'), indent=1)
        if not ok:
            raise SystemExit('M7 compare FAIL')
    elif a[0] in ('decide', 'controls'):
        O = {j['output']: json.load(open(os.path.join(a[1], j['output']), encoding='utf-8')) for j in JOBS}
        folder = os.path.abspath(a[2])
        both = json.load(open(a[3], encoding='utf-8'))
        reps = open(a[4], 'rb').read()
        assert len(reps) == 70330 * 22
        if a[0] == 'decide':
            r = decide(O, folder, both, reps)
            r['PASS'] = True
            json.dump(r, open(a[5], 'x', encoding='utf-8', newline='\n'), indent=1)
            print('PASS M7 decide: square B37041 decided (C1 both orders, free, 1,914 stabiliser classes, the eight)')
        else:
            res = []
            def expect(name, fn):
                try:
                    fn()
                except Reject as e:
                    res.append({'control': name, 'rejected': True, 'reason': str(e)})
                    return
                res.append({'control': name, 'rejected': False})
            expect('wrong centre: square chart bound to B70015', lambda: decide(O, folder, both, reps, row=70015))
            h2 = dict(HAND); h2.pop((15, 15, 1, 0, 0, 1))
            expect('wrong route: short exchange left to the computation', lambda: decide(O, folder, both, reps, hand=h2))
            expect('wrong route: rectangle second level with degree-1 finer forms (64 pairs)',
                   lambda: decide(O, folder, both, reps, rect_name='RECT2_DF1.json'))
            b2 = copy.deepcopy(both); b2['reversed_counts'] = {'S': 10839, 'Q': 7159, 'C': 392}
            expect('wrong route: C1 accepted in one order only', lambda: decide(O, folder, both=b2, reps=reps))
            ok = all(r['rejected'] for r in res)
            json.dump({'controls': res, 'PASS': ok}, open(a[5], 'x', encoding='utf-8', newline='\n'), indent=1)
            print(json.dumps({'controls': len(res), 'rejected': sum(r['rejected'] for r in res), 'PASS': ok}))
            if not ok:
                raise SystemExit('M7 controls FAIL')
    else:
        raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
