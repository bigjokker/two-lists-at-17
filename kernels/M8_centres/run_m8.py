"""run_m8.py -- module M8 of the R231 local reader: the isolated centres B70167, B67354, B34741 and B70015.

Claude (lead), R231. Programs in code/ are the lead's R229 centre programs (bytes unchanged; docs/CENTRES.md,
docs/LEMMAS.md). expected/ holds the outputs of the accepted R229 runs; JOBS.json lists each run with its arguments.
Python 3.11 with assertions, numpy, python-flint. Commands (from this folder or anywhere):
  python -I -B run_m8.py job ID NEW_OUT_DIR        one job (CT_CENTRE is set from JOBS.json); ~1 s to 12 min
  python -I -B run_m8.py all NEW_OUT_DIR           every job in order, one subprocess each (~1 h 50 min on one core)
  python -I -B run_m8.py compare NEW_OUT_DIR       each new output equals expected/ (timing keys ignored)
  python -I -B run_m8.py decide NEW_OUT_DIR M4_OUT.json REPS.bin DECISIONS.json
        joins the outputs into one decision per centre (every hard-coded direction list must equal the classes
        left by the previous step; the cross's open C1 pairs must equal the pairs certified in M4's verifier output)
  python -I -B run_m8.py controls NEW_OUT_DIR M4_OUT.json REPS.bin CONTROLS.json
        wrong-centre and wrong-route mutations of the same inputs; each one must be rejected
"""
import sys, os, json, runpy, subprocess, importlib.util, itertools, copy

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.path.join(HERE, 'code')
EXP = os.path.join(HERE, 'expected')
SPEC = json.load(open(os.path.join(HERE, 'JOBS.json'), encoding='utf-8'))
JOBS = SPEC['jobs']
P = 17
ROWS = {'quad_pair': 70167, 'doubled_triangle': 67354, 'triangle_zeros': 34741, 'cross': 70015}
G_ORDER = {'quad_pair': 48, 'doubled_triangle': 48, 'triangle_zeros': 36, 'cross': 16}
NPROJ = (P ** 6 - 1) // (P - 1)
LEMMAS = {
    'chart': 'docs/LEMMAS.md sec. 0 (lead R229; text only, no second reader)',
    'transport/classes': 'docs/LEMMAS.md sec. 1 (lead R229; text only)',
    'C1, Lemma C, Lemma S, Lemma M, certification': 'docs/R226X_CHUNK1.md secs. 1-3 (Fable522 R226X; by hand)',
    'V, V2, V\'\' (sub-classes, second-order relations)': 'docs/LEMMAS.md sec. 2 (lead R229; text only)',
    'W(a), W(b) (finer algebra, pair form), C1-bis': 'docs/LEMMAS.md sec. 3 (lead R229; text only)',
    'second level': 'docs/LEMMAS.md sec. 4 (lead R229; text only)',
    'Lemma R (relabelling)': 'docs/LEMMAS.md sec. 1 (lead R229; text only); square version docs/SQUARE_AUDIT_R228.md sec. 4',
}


class Reject(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise Reject(msg)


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
    os.environ['CT_CENTRE'] = j['centre']
    prog = os.path.join(CODE, j['program'])
    sys.path.insert(0, CODE)
    sys.argv = [prog] + argv
    runpy.run_path(prog, run_name='__main__')
    assert os.path.isfile(out), 'no output ' + out


def run_all(outdir):
    for j in JOBS:
        flags = getattr(subprocess, 'CREATE_NO_WINDOW', 0)
        r = subprocess.run([sys.executable, '-I', '-B', os.path.abspath(__file__), 'job', j['id'], outdir],
                           creationflags=flags)
        print(j['id'], 'exit', r.returncode, flush=True)
        assert r.returncode == 0, j['id']


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if 'seconds' not in k}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def first_diff(a, b, path=''):
    if type(a) != type(b):
        return path + ' (type)'
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                return path + '/' + k + ' (missing)'
            d = first_diff(a[k], b[k], path + '/' + k)
            if d:
                return d
        return None
    if isinstance(a, list):
        if len(a) != len(b):
            return path + ' (length %d vs %d)' % (len(a), len(b))
        for i, (u, v) in enumerate(zip(a, b)):
            d = first_diff(u, v, path + '[%d]' % i)
            if d:
                return d
        return None
    return None if a == b else path


def compare(outdir):
    res = []
    for j in JOBS:
        new = json.load(open(os.path.join(outdir, j['output']), encoding='utf-8'))
        old = json.load(open(os.path.join(EXP, j['output']), encoding='utf-8'))
        d = first_diff(strip(new), strip(old))
        res.append({'job': j['id'], 'output': j['output'], 'equal_ignoring_timing': d is None, 'first_difference': d,
                    'console_window': new.get('console_window')})
    ok = all(r['equal_ignoring_timing'] for r in res)
    print(json.dumps({'compared': len(res), 'equal': sum(r['equal_ignoring_timing'] for r in res), 'PASS': ok}))
    return res, ok


def chart(centre):
    os.environ['CT_CENTRE'] = centre
    sp = importlib.util.spec_from_file_location('ct_common_' + centre, os.path.join(CODE, 'ct_common.py'))
    m = importlib.util.module_from_spec(sp)
    sp.loader.exec_module(m)
    return m


class Chart:
    def __init__(self, centre):
        self.m = chart(centre)
        self.G = self.m.group()
        self.R = [self.m.rho_mod(g) for g in self.G]

    def canon(self, w):
        best = None
        for M in self.R:
            v = [sum(M[i][k] * w[k] for k in range(6)) % P for i in range(6)]
            for c in range(1, P):
                code = sum(((c * v[i]) % P) * P ** i for i in range(6))
                if best is None or code < best:
                    best = code
        return best

    def classes(self, ws):
        return {self.canon(w) for w in ws}


def bind(centre, ch, row, reps, claimed):
    need(len(ch.G) == G_ORDER[centre], '%s: group order %d' % (centre, len(ch.G)))
    diag, off = ch.m.reduced_record()
    rec = [1] + list(diag) + list(off)
    target = list(reps[22 * row: 22 * row + 22])
    need(len(target) == 22, 'row out of range')
    edges = list(itertools.combinations(range(6), 2))
    for s in itertools.permutations(range(6)):
        d2 = [0] * 6
        for i in range(6):
            d2[s[i]] = rec[1 + i]
        o2 = {}
        for k, (i, j) in enumerate(edges):
            o2[tuple(sorted((s[i], s[j])))] = rec[7 + k]
        if [1] + d2 + [o2[e] for e in edges] == target:
            need(claimed == centre, 'B%05d claimed for %s but bound by the %s chart' % (row, claimed, centre))
            return {'row': 'B%05d' % row, 'centre': centre, 'group_order': len(ch.G),
                    'substitution': 'identity' if list(s) == list(range(6)) else list(s),
                    'chart_record_hex': bytes(rec).hex(), 'row_record_hex': bytes(target).hex()}
    raise Reject('%s chart is not in the S6-orbit of B%05d' % (centre, row))


def dirs(results, key='pass'):
    return [(r['omega'], bool(r[key])) for r in results]


def check_centre(centre, O, ch, m4, reps, row, claimed):
    def o(name):
        need(name in O, 'missing output ' + name)
        x = O[name]
        if isinstance(x, dict) and 'centre' in x:
            need(x['centre'] == centre, '%s is for centre %s, not %s' % (name, x['centre'], centre))
        return x
    d = {'binding': bind(centre, ch, row, reps, claimed)}
    cen, ring, c1 = o('CENSUS_%s.json' % centre), o('RING_%s.json' % centre), o('C1_%s.json' % centre)
    free, stab = o('FREE_%s.json' % centre), o('STAB_%s.json' % centre)
    need(cen['group_order'] == len(ch.G) and cen['nonzero_points'] == P ** 6 - 1, 'census size')
    need(cen['free_points'] + cen['points_with_stabiliser'] == cen['nonzero_points'], 'census partition')
    fp = free['stats_projective']
    need(fp['free']['points'] + fp['stab']['points'] == NPROJ, 'free + stab projective points')
    need(stab['classes'] == cen['n_classes_with_stabiliser'], 'stab classes = census classes')
    d['ring_cumulative_ranks'] = ring['cumulative_ranks_mod_p']
    d['ring_Q_equals_mod17'] = all(a == b for a, b in ring['ranks_Q_vs_p_by_cutoff'].values())
    need(d['ring_Q_equals_mod17'], 'ring ranks over Q and mod 17 differ')
    need(c1['nonzero_points_with_all_forms_zero'] == 0, 'a nonzero direction has all forms zero')
    steps = []
    # ---- C1 at the centre
    if centre == 'cross':
        bis = o('C1BIS_cross.json')
        need(not c1['C1_holds'] and c1['colliding_G_orbit_pairs'] == len(c1['colliding']), 'cross C1 data')
        cpairs = {frozenset((tuple(x['orbits'][0]['rep']), tuple(x['orbits'][1]['rep']))) for x in c1['colliding']}
        bpairs = {frozenset((tuple(x['A']), tuple(x['B']))) for x in bis['pairs']}
        need(bpairs == cpairs and len(cpairs) == bis['orbit_pairs'] == 1184, 'C1-bis input = C1 colliding pairs')
        need(bis['orbit_pairs_with_unsaturated_points'] == 0, 'C1-bis unsaturated points')
        open_ = {frozenset((tuple(x['A']), tuple(x['B']))) for x in bis['pairs'] if not x['orbit_pair_excluded']}
        need(len(open_) == bis['open'] == 352 and bis['excluded'] == 832, 'C1-bis counts')
        need(m4 is not None, 'no W(b) certificates supplied for the open C1 pairs')
        need(m4['summary']['failed'] == 0 and m4['summary']['chart_record_matches'], 'M4 verifier failures')
        cert = {}
        for c in m4['certificates']:
            if 'open352' in c.get('file', '') and c.get('ok'):
                cert[frozenset((tuple(c['omega']), tuple(c['omega2'])))] = c['d']
        need(set(cert) == open_, 'certified pairs (M4) differ from the open C1-bis pairs: %d missing, %d extra'
             % (len(open_ - set(cert)), len(set(cert) - open_)))
        byd = {}
        for v in cert.values():
            byd[v] = byd.get(v, 0) + 1
        need(byd == {3: 288, 4: 56, 5: 8}, 'certificate degrees %s' % byd)
        steps.append({'step': 'C1', 'colliding_orbit_pairs': 1184, 'C1_bis_excluded': 832,
                      'W(b)_certified_in_M4': {str(k): v for k, v in sorted(byd.items())},
                      'join': 'open C1-bis pairs (unordered) = M4 certified pairs; both orders compared as sets'})
    else:
        need(c1['C1_holds'] and c1['colliding_G_orbit_pairs'] == 0, '%s: C1 does not hold' % centre)
        steps.append({'step': 'C1', 'colliding_orbit_pairs': 0, 'buckets': c1['buckets']})
    # ---- free directions
    after_v = [x['omega'] for x in free['free_r1_fail']]
    need(len(after_v) == fp['free']['r1_lt6'], 'free_r1_fail list complete')
    fs = {'step': 'C2 free', 'projective_points': fp['free']['points'], 'deficient_forms': fp['free']['r0_lt6'],
          'after_V': len(after_v)}
    if after_v:
        v2 = o('FREEV2_%s.json' % centre)
        need(v2['points'] == len(after_v) and v2['set_closed_under_G'] and v2['all_saturated'], 'FREEV2 input')
        need({tuple(r['omega']) for r in v2['results']} == {tuple(w) for w in after_v}, 'FREEV2 points = after-V points')
        left = [r['omega'] for r in v2['results'] if r['rank_with_V2'] < 6]
        fs['after_V2'] = len(left)
        lc = ch.classes(left)
        fs['after_V2_classes'] = len(lc)
        if centre == 'cross':
            f4 = o('FINER4_cross_free.json')['results']
            need(ch.classes([r['omega'] for r in f4]) == lc and len(f4) == len(lc), 'FINER4 free list = V2 classes')
            fail4 = [r['omega'] for r in f4 if not r['pass_with_finer']]
            f5 = o('FINER5_cross_free.json')['results']
            need(ch.classes([r['omega'] for r in f5]) == ch.classes(fail4), 'FINER5 free list = FINER4 failures')
            need(all(r['pass_with_finer'] for r in f5), 'FINER5 free failure')
            fs['W(a)'] = {'degree4_pass_classes': len(f4) - len(fail4), 'degree5_pass_classes': len(f5)}
        elif centre == 'triangle_zeros':
            f5 = [r for r in o('FINER5_triangle_zeros.json')['results'] if r['free']]
            need(ch.classes([r['omega'] for r in f5]) == lc, 'FINER5 free list = V2 classes')
            need(all(r['pass_with_finer'] for r in f5), 'FINER5 free failure')
            fs['W(a)'] = {'degree5_pass_classes': len(f5)}
        else:
            need(not left, 'unhandled free failures at ' + centre)
    steps.append(fs)
    # ---- stabiliser classes
    fails = [f['omega'] for f in stab['failures']]
    sc = ch.classes(fails)
    need(len(sc) == len(fails), 'failure list has repeated classes')
    ss = {'step': 'C2 stabiliser', 'classes': stab['classes'], 'Lemma_S_pass': stab['classes'] - len(fails),
          'Lemma_S_fail': len(fails)}
    succ = {}
    if centre == 'cross':
        f4 = o('FINER4_cross_stab.json')['results']
        cn = o('CONE2_cross.json')['results']
        a, b = ch.classes([r['omega'] for r in f4]), ch.classes([r['omega'] for r in cn])
        need(not (a & b) and (a | b) == sc and len(f4) + len(cn) == len(fails), 'stab successors = Lemma S failures')
        f4f = [r['omega'] for r in f4 if not r['pass_with_finer']]
        f5 = o('FINER5_cross_stab.json')['results']
        need(ch.classes([r['omega'] for r in f5]) == ch.classes(f4f) and all(r['pass_with_finer'] for r in f5),
             'FINER5 stab')
        cf = [r['omega'] for r in cn if not r['pass']]
        rect = o('RECT2_cross_DF5.json')
        w5 = o('CONE2W5_cross.json')['results']
        rc = ch.canon(rect['omega'])
        wpass = ch.classes([r['omega'] for r in w5 if r['pass']])
        need(rect['cone']['pass'] and rect['H2_codim1'] and rect['H3_complete'] and rect['gr2_orthogonal_to_q']
             and rect['q_has_invariant_part'], 'rectangle direction second level')
        need(ch.classes(cf) == {rc} | (ch.classes(cf) & wpass) and ch.classes(cf) <= ({rc} | wpass)
             and rc in ch.classes(cf), 'cone failures = rectangle direction + finer second level')
        succ = {'W(a) degree 4': len(f4) - len(f4f), 'W(a) degree 5': len(f5),
                'second level degree <= 3': len(cn) - len(cf),
                'second level with finer forms (cone2w, degree 5)': len(ch.classes(cf) - {rc}),
                'rectangle direction (rect2, finer through degree 5; H2 = Lemma M, H3)': 1}
    elif centre == 'doubled_triangle':
        cn = o('CONE2_doubled_triangle.json')['results']
        f4 = o('FINER4_doubled_triangle.json')['results']
        s3 = ch.canon([11, 6, 5, 1, 1, 0])
        need(ch.canon([16, 1, 15, 3, 3, 0]) == s3, 'S3 normal-form vector not in the S3 class')
        a, b = ch.classes([r['omega'] for r in cn]), ch.classes([r['omega'] for r in f4])
        need(not (a & b) and s3 not in (a | b) and (a | b | {s3}) == sc, 'stab successors = Lemma S failures')
        need(all(r['pass'] for r in cn) and all(r['pass_with_finer'] for r in f4), 'dt successors pass')
        succ = {'second level degree <= 3': len(cn), 'W(a) degree 4': len(f4),
                'S3 class (11,6,5,1,1,0)': 'transport by C1 (exact) + Lemma R to the S3.md normal form; then module '
                                          'M5 S3.md (Astra), checked by Opus R229'}
    elif centre == 'triangle_zeros':
        cn = o('CONE2_triangle_zeros.json')['results']
        f5 = [r for r in o('FINER5_triangle_zeros.json')['results'] if not r['free']]
        a, b = ch.classes([r['omega'] for r in cn]), ch.classes([r['omega'] for r in f5])
        need(not (a & b) and (a | b) == sc and len(cn) + len(f5) == len(fails), 'stab successors = Lemma S failures')
        need(all(r['pass'] for r in cn) and all(r['pass_with_finer'] for r in f5), 'tz successors pass')
        succ = {'second level degree <= 3': len(cn), 'W(a) degree 5 (with V\'\')': len(f5)}
    else:
        need(not fails, 'unhandled Lemma S failures at ' + centre)
    ss['successors'] = succ
    steps.append(ss)
    d['steps'] = steps
    d['premises'] = {'computations': 'outputs of the jobs listed in JOBS.json (this module) and, at the cross, the M4 '
                     'verifier output', 'hand_lemmas': LEMMAS,
                     'not_used': 'no R226X output, no earlier verdict of this row, no bound 54'}
    d['decision'] = 'decided' if centre != 'doubled_triangle' else 'decided (the S3 class through module M5)'
    return d


def load(outdir):
    O = {}
    for j in JOBS:
        p = os.path.join(outdir, j['output'])
        if os.path.isfile(p):
            O[j['output']] = json.load(open(p, encoding='utf-8'))
    return O


def decide_all(O, m4, reps, rows=None):
    rows = rows or ROWS
    out = {}
    for centre in ('quad_pair', 'doubled_triangle', 'triangle_zeros', 'cross'):
        ch = Chart(centre)
        out[centre] = check_centre(centre, O, ch, m4, reps, rows[centre], centre)
    # controls that the runs themselves carry: V'' load-bearing at triangle_zeros, DF4 insufficient at the cross
    ctl = {}
    tz = Chart('triangle_zeros')
    n5 = O['FINER5n_triangle_zeros.json']['results']
    ctl['FINER5n_triangle_zeros_fail_classes'] = sorted(str(r['omega']) for r in n5 if not r['pass_with_finer'])
    need(tz.classes([r['omega'] for r in n5 if not r['pass_with_finer']]) ==
         tz.classes([[0, 1, 0, 0, 0, 0], [0, 0, 0, 0, 1, 0]]), 'V\'\' control')
    r4 = O['RECT2_cross.json']
    need(not r4['cone']['pass'], 'DF4 control at the cross rectangle direction passed unexpectedly')
    ctl['RECT2_cross_DF4'] = {'pass': r4['cone']['pass'], 'gr4': r4['gr4'], 'dimA4': r4['dimA4']}
    rq = O['RING_square_zeros.json']['cumulative_ranks_mod_p']
    need(rq == [4, 4, 23, 23, 81], 'square_zeros ring regression')
    ctl['RING_square_zeros_regression'] = rq
    return {'centres': out, 'run_controls': ctl}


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
            raise SystemExit('M8 compare FAIL')
    elif a[0] in ('decide', 'controls'):
        O = load(a[1])
        m4 = json.load(open(a[2], encoding='utf-8'))
        reps = open(a[3], 'rb').read()
        assert len(reps) == 70330 * 22
        if a[0] == 'decide':
            r = decide_all(O, m4, reps)
            r['PASS'] = True
            json.dump(r, open(a[4], 'x', encoding='utf-8', newline='\n'), indent=1)
            print(json.dumps({c: v['decision'] for c, v in r['centres'].items()}))
            print('PASS M8 decide: four centres decided, every successor list complete, cross joined to M4')
        else:
            res = []
            def expect_reject(name, fn):
                try:
                    fn()
                except Reject as e:
                    res.append({'control': name, 'rejected': True, 'reason': str(e)})
                    return
                res.append({'control': name, 'rejected': False})
            rows2 = dict(ROWS); rows2['cross'] = ROWS['quad_pair']
            expect_reject('wrong centre: cross outputs bound to B70167', lambda: decide_all(O, m4, reps, rows2))
            O2 = dict(O); O2['STAB_quad_pair.json'] = O['STAB_doubled_triangle.json']
            expect_reject('wrong centre: doubled-triangle STAB given for the quad pair', lambda: decide_all(O2, m4, reps))
            expect_reject('wrong route: cross decided without the W(b) certificates', lambda: decide_all(O, None, reps))
            m4b = copy.deepcopy(m4)
            k = next(i for i, c in enumerate(m4b['certificates']) if 'open352' in c.get('file', ''))
            m4b['certificates'][k]['ok'] = False
            expect_reject('wrong route: one open C1 pair without a valid certificate', lambda: decide_all(O, m4b, reps))
            O3 = dict(O); O3['FINER5_triangle_zeros.json'] = O['FINER5n_triangle_zeros.json']
            expect_reject('wrong route: triangle_zeros W(a) without V\'\'', lambda: decide_all(O3, m4, reps))
            O4 = dict(O); O4['RECT2_cross_DF5.json'] = O['RECT2_cross.json']
            expect_reject('wrong route: cross rectangle direction with degree <= 4 forms', lambda: decide_all(O4, m4, reps))
            ok = all(r['rejected'] for r in res)
            json.dump({'controls': res, 'PASS': ok}, open(a[4], 'x', encoding='utf-8', newline='\n'), indent=1)
            print(json.dumps({'controls': len(res), 'rejected': sum(r['rejected'] for r in res), 'PASS': ok}))
            if not ok:
                raise SystemExit('M8 controls FAIL')
    else:
        raise SystemExit(__doc__)


if __name__ == '__main__':
    main()
