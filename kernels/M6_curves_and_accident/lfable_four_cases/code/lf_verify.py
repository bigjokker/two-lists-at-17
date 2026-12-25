"""L-Fable R230 (four cases): stand-alone verification entry point (own code; Python 3.11 + numpy).

    python -I -B fable/r230/four_cases/code/lf_verify.py [--workdir DIR] [--reps PATH/TO/REPS.bin]

The folder fable/r230/four_cases can be copied anywhere: the program reads only REPS.bin (default: the work7
location four levels above code/, or --reps) and files inside the copied folder (code/, out/, SOURCE_BINDINGS.json).
It never reads the R226X records (only compare_old.py does, which is not part of the verification).

Run from the work7 root (under run83 on the shared PC: 1 core, 1,500 MiB, about 4 minutes).
Steps:
  1. binding: sha256 of bot_work/after228/base/REPS.bin and the four 22-byte records against SOURCE_BINDINGS.json;
  2. regenerate the jets (exact over Q and F_17), the order-four lemma file, the B70301 decision (default and
     minimal route) and the generator-subset table, and compare each with the frozen file in out/ (timing keys
     'seconds' removed);
  3. decide every row from the regenerated outputs (decide_* below; includes a binning check recomputed from
     REPS.bin) and compare with out/DECISIONS.json;
  4. negative controls, each of which must fail closed: a changed record byte, a swapped record, a tampered
     single-orbit flag on a merged class, a coarser binning, a missing second-level successor (order four and
     B70301), a missing stratum.
Exit code 0 only if every step passes. Writes VERIFY_SUMMARY.json and the regenerated files to the workdir.
"""
import copy
import ctypes
import hashlib
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lf_rows as R
import lf_jets as LJ
import lf_order4 as O4
import lf_b70301 as B7
import lf_subsets as SU

PKG = HERE.parent
OUT = PKG / 'out'
FROZEN = {
    'jets': OUT / 'JETS_D4.json',
    'order4': OUT / 'ORDER4.json',
    'b70301': OUT / 'B70301.json',
    'b70301_min': OUT / 'variants' / 'B70301_MINIMAL.json',
    'subsets': OUT / 'SUBSETS.json',
}
JETS_ARG = 'fable/r230/four_cases/out/JETS_D4.json'      # path string recorded inside the frozen files
ORDER4_ROWS = ('45136', '58580', '70006')
NPTS = 17 ** 5 - 1


def dumps(obj):
    return json.dumps(obj, indent=1, default=lambda o: sorted(o) if isinstance(o, set) else str(o))


def strip(obj):
    if isinstance(obj, dict):
        return {k: strip(v) for k, v in obj.items() if k != 'seconds'}
    if isinstance(obj, list):
        return [strip(v) for v in obj]
    return obj


def canon(obj):
    return json.dumps(strip(json.loads(dumps(obj))), sort_keys=True)


def same_as_frozen(obj, path):
    frozen = json.loads(Path(path).read_text(encoding='utf-8'))
    return canon(obj) == json.dumps(strip(frozen), sort_keys=True)


# ---------------------------------------------------------------- decisions
def binning_check(b, jrow):
    """recompute record, stabiliser, orbits and classes from REPS.bin and compare with the jets record."""
    rec = R.read_record(int(b))
    x = rec['x']
    if rec['record_hex'] != jrow['record_hex'] or not R.check_projector_mod_p(x)['all']:
        return False
    G = R.stabiliser(x)
    if [list(g) for g in G] != jrow['stabiliser']:
        return False
    orbits = R.label_orbits(G)
    orbit_of = {n: i for i, o in enumerate(orbits) for n in o}
    classes = R.classes_mod_p(x)
    mine = {(lst, res): sorted(labs) for (lst, res), labs in classes.items()}
    theirs = {(c['list'], c['residue']): sorted(c['labels']) for c in jrow['classes']}
    if mine != theirs:
        return False
    vals = R.values_mod_p(x)
    for c in jrow['classes']:
        if any(vals[n] != c['residue'] or R.LIST_OF[n] != c['list'] for n in c['labels']):
            return False
        one_orbit = len({orbit_of[n] for n in c['labels']}) == 1
        if c['single_orbit'] != one_orbit:
            return False
        if one_orbit and c['merged']:
            return False
    return True


def decide_order4(o4row):
    if not (o4row['hypotheses_hold'] and o4row['controls_hold']):
        return False
    strata = o4row['nonfree_strata']
    anti = [h for h, v in strata.items() if v['antipodal']]
    if len(anti) != 1:
        return False
    if o4row['C2_free']['free_points'] + sum(v['points'] for v in strata.values()) != NPTS:
        return False
    if not all(v['lemmaS_pass'] == v['points'] for v in strata.values() if not v['antipodal']):
        return False
    sl = o4row.get('second_level_antipodal')
    return bool(sl and sl['c1_second_level'] and sl['jacobian_rank4_all_nonzero']
                and sl['second_level_quadric_dim'] == 9 and sl['annihilator_rank'] == 4)


def decide_b70301(res):
    if not (res['gr_complete']['2'] and res['gr_complete']['3']):      # (U3) certifies the quartics
        return False
    if not (res['pi_consistent'] and res['all_invariant']):
        return False
    c1 = res['C1']['holds_with_pi56'] if res['pi56_count'] else res['C1']['holds_degree_le4']
    if not (c1 and res['C2_free']['holds']):
        return False
    strata = res['strata']
    if res['C2_free']['free_points'] + sum(v['points'] for v in strata.values()) != NPTS:
        return False
    for k, v in strata.items():
        if v['points'] != 16 * v['projective_reps']:
            return False
        if v['lemmaS_pass'] == v['projective_reps']:
            continue
        if len(v['failing']) != v['projective_reps'] - v['lemmaS_pass']:
            return False
        for om in v['failing']:
            s2 = res['second_level'].get(k + ' @ ' + str(om))
            if not (s2 and s2.get('c1') and s2.get('c2') and s2.get('degree3_certified')):
                return False
    return True


def decisions(J, O, B, Bmin):
    out = {}
    for b in ORDER4_ROWS:
        ok = binning_check(b, J['rows'][b]) and decide_order4(O['rows'][b])
        out['B' + b] = dict(decided=bool(ok), route='common lemma for the order-four rows (PROOF.md section 4)',
                            rules=['U1', 'U2'], uses=['gr2 complete (7)', 'gr3 = Z*U, annihilator rank 2'],
                            not_used=['pi forms', 'Lemma V', 'merged-class refinements', 'bound 54'],
                            successor='second level at the antipodal line (nine quadrics)',
                            record_hex=J['rows'][b]['record_hex'])
    okB = binning_check('70301', J['rows']['70301']) and decide_b70301(B) and decide_b70301(Bmin)
    out['B70301'] = dict(decided=bool(okB), route='Lemma C on the slice; second level at the order-three line (PROOF.md section 5)',
                         rules=['U1', 'U2', 'U3'],
                         uses=['gr2 4/4', 'gr3 5/5', 'gr4 13/14 (certified by U3)', 'C1 enumeration of F17^5',
                               'Jacobian at free directions', 'Lemma S at the three involution strata',
                               'second level: gr2 4/4, gr3 7/8, enumeration of F17^4'],
                         not_needed=['pi forms of degree 5, 6 (exact, used in the default run only)',
                                     'Lemma V (exact bins, default run only)', 'merged-class generators'],
                         record_hex=J['rows']['70301']['record_hex'])
    return out


# ---------------------------------------------------------------- regeneration
def regenerate():
    J = dict(program='lf_jets.py', reps_sha256=R.sha256(R.REPS), D=4,
             console_window_zero=(ctypes.windll.kernel32.GetConsoleWindow() == 0), rows={})
    for b in R.TARGETS:
        J['rows'][str(b)] = LJ.analyse(b, 4, with_Q=True)
    J['exclude_merged'] = False
    J = json.loads(dumps(J))           # same serialisation as the frozen file
    O = dict(program='lf_order4.py', jets_file=JETS_ARG,
             console_window_zero=(ctypes.windll.kernel32.GetConsoleWindow() == 0), rows={})
    for b in ORDER4_ROWS:
        O['rows'][b] = O4.analyse_row(J['rows'][b])
    O['all_hypotheses_hold'] = all(v['hypotheses_hold'] for v in O['rows'].values())
    O['all_controls_hold'] = all(v['controls_hold'] for v in O['rows'].values())
    O = json.loads(dumps(O))
    B = json.loads(dumps(B7.run(J['rows']['70301'], JETS_ARG, '70301')))
    Bmin = json.loads(dumps(B7.run(J['rows']['70301'], JETS_ARG, '70301', no_pi56=True, no_lemmaV=True)))
    S = json.loads(dumps(SU.run(J, JETS_ARG)))
    return J, O, B, Bmin, S


# ---------------------------------------------------------------- negative controls
def control_changed_byte():
    orig = R.read_record
    def bad(b, data=None):
        rec = orig(b, data)
        if b == 45136:
            raw = bytearray(bytes.fromhex(rec['record_hex']))
            raw[7] = (raw[7] + 1) % 17          # entry (0,1)
            data2 = bytearray(R.REPS.read_bytes())
            data2[22 * b: 22 * b + 22] = raw
            rec = orig(b, bytes(data2))
        return rec
    R.read_record = bad
    try:
        try:
            cd = R.centre(45136)
            failed = not (cd['reduces'] and R.check_projector_mod_p(cd['x'])['all'])
        except Exception:
            failed = True
    finally:
        R.read_record = orig
    return failed


def control_swapped_record():
    orig = R.read_record
    def bad(b, data=None):
        return orig(58580, data) if b == 45136 else orig(b, data)
    R.read_record = bad
    try:
        try:
            cd = R.centre(45136)
            failed = not cd['reduces']
        except Exception:
            failed = True
    finally:
        R.read_record = orig
    return failed


def control_flag(J):
    j = copy.deepcopy(J['rows']['70301'])
    for c in j['classes']:
        if c['merged']:
            c['single_orbit'] = True
    return not binning_check('70301', j)


def control_coarser_binning(J):
    orig = R.classes_mod_p
    def coarse(x):
        cls = orig(x)
        keys = sorted(k for k in cls if k[0] == 'single')
        merged = cls.pop(keys[0]) + cls.pop(keys[1])
        cls[keys[0]] = merged
        return cls
    R.classes_mod_p = coarse
    try:
        try:
            alt = json.loads(dumps(LJ.analyse(70301, 4, with_Q=False)))
            differs = canon(alt['gr']) != canon(J['rows']['70301']['gr']) or \
                canon(alt['classes']) != canon(J['rows']['70301']['classes'])
        except Exception:
            alt, differs = None, True
    finally:
        R.classes_mod_p = orig
    rejected = (alt is None) or (not binning_check('70301', alt))
    return bool(differs and rejected)


def control_missing_successor(O, B):
    o = copy.deepcopy(O['rows']['45136'])
    o.pop('second_level_antipodal')
    b = copy.deepcopy(B)
    b['second_level'] = {}
    return (not decide_order4(o)) and (not decide_b70301(b))


def control_missing_stratum(O, B):
    o = copy.deepcopy(O['rows']['58580'])
    k = next(h for h, v in o['nonfree_strata'].items() if not v['antipodal'])
    o['nonfree_strata'].pop(k)
    b = copy.deepcopy(B)
    k2 = next(iter(b['strata']))
    b['strata'].pop(k2)
    return (not decide_order4(o)) and (not decide_b70301(b))


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--workdir', default=None)
    ap.add_argument('--reps', default=None, help='path of REPS.bin (default: the work7 location)')
    a = ap.parse_args()
    if a.reps:
        R.REPS = Path(a.reps)
    t0 = time.time()
    stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    wd = Path(a.workdir) if a.workdir else PKG / 'replay' / ('verify_' + stamp)
    wd.mkdir(parents=True, exist_ok=False)
    def rel(q):
        for base in (R.ROOT, PKG.parent):
            try:
                return str(Path(q).resolve().relative_to(base.resolve())).replace('\\', '/')
            except ValueError:
                pass
        return Path(q).name
    summary = dict(program='lf_verify.py', started_utc=stamp, workdir=rel(wd), reps=rel(R.REPS),
                   console_window_zero=(ctypes.windll.kernel32.GetConsoleWindow() == 0))
    binding = json.loads((PKG / 'SOURCE_BINDINGS.json').read_text(encoding='utf-8'))
    summary['binding_reps_sha256'] = R.sha256(R.REPS) == binding['reps_sha256']
    summary['binding_records'] = all(R.read_record(int(b))['record_hex'] == h for b, h in binding['records'].items())
    J, O, B, Bmin, S = regenerate()
    for name, obj in (('JETS_D4.json', J), ('ORDER4.json', O), ('B70301.json', B), ('B70301_MINIMAL.json', Bmin),
                      ('SUBSETS.json', S)):
        (wd / name).write_text(dumps(obj) + '\n', encoding='utf-8')
    summary['same_as_frozen'] = dict(jets=same_as_frozen(J, FROZEN['jets']), order4=same_as_frozen(O, FROZEN['order4']),
                                     b70301=same_as_frozen(B, FROZEN['b70301']),
                                     b70301_minimal=same_as_frozen(Bmin, FROZEN['b70301_min']),
                                     subsets=same_as_frozen(S, FROZEN['subsets']))
    D = decisions(J, O, B, Bmin)
    (wd / 'DECISIONS.json').write_text(json.dumps(D, indent=1) + '\n', encoding='utf-8')
    dec_frozen = OUT / 'DECISIONS.json'
    summary['decisions'] = {k: v['decided'] for k, v in D.items()}
    summary['decisions_same_as_frozen'] = dec_frozen.exists() and \
        json.loads(dec_frozen.read_text(encoding='utf-8')) == D
    summary['internal_flags_agree'] = bool(B['decided'] == decide_b70301(B) and Bmin['decided'] == decide_b70301(Bmin))
    controls = dict(changed_record_byte=control_changed_byte(), swapped_record=control_swapped_record(),
                    tampered_single_orbit_flag=control_flag(J), coarser_binning=control_coarser_binning(J),
                    missing_successor=control_missing_successor(O, B), missing_stratum=control_missing_stratum(O, B))
    summary['negative_controls_fail_closed'] = controls
    summary['all_pass'] = bool(summary['binding_reps_sha256'] and summary['binding_records'] and
                               all(summary['same_as_frozen'].values()) and all(D[k]['decided'] for k in D) and
                               summary['decisions_same_as_frozen'] and summary['internal_flags_agree'] and
                               all(controls.values()))
    summary['seconds'] = round(time.time() - t0, 1)
    (wd / 'VERIFY_SUMMARY.json').write_text(json.dumps(summary, indent=1) + '\n', encoding='utf-8')
    print(json.dumps(summary, indent=1))
    sys.exit(0 if summary['all_pass'] else 1)


if __name__ == '__main__':
    main()
