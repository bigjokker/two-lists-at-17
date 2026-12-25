"""L-Fable R230: comparison with the older decisions, by literal row (run only after FREEZE.json).

Reads the frozen own outputs and, as data only, the R226X records fable522/r226x/CONE2_17_a.json and
CONE4_17_b3.json and Opus's R229 replays opus/r229/slices/small/RP5_B*.json. Rows are matched by the literal
(diag, off) of the REPS.bin record. Writes out/COMPARE.json (outside the frozen set).
"""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lf_rows as R

PKG = HERE.parent
ROOT = R.ROOT
OLD = {
    'R226X CONE2_17_a': ROOT / 'fable522' / 'r226x' / 'CONE2_17_a.json',
    'R226X CONE4_17_b3': ROOT / 'fable522' / 'r226x' / 'CONE4_17_b3.json',
}
OPUS = {b: ROOT / 'opus' / 'r229' / 'slices' / 'small' / ('RP5_B%d.json' % b) for b in R.TARGETS}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def own_row(b, J, O, B):
    j = J['rows'][str(b)]
    single_sizes = sorted(len(c['labels']) for c in j['classes'] if c['single_orbit'])
    merged = [c['labels'] for c in j['classes'] if c['merged']]
    out = dict(G=j['order'], gr2=j['gr_dims']['2'], inv2=j['invariant_dims']['2'], gr3=j['gr_dims']['3'],
               inv3=j['invariant_dims']['3'], gr4=j['gr_dims'].get('4'), inv4=j['invariant_dims'].get('4'),
               class_sizes=sorted(len(c['labels']) for c in j['classes']), single_orbit_class_sizes=single_sizes,
               merged_classes=merged)
    if b == 70301:
        out.update(orbits=B['C1']['orbits'], value_vectors=B['C1']['signatures_degree_le4'],
                   free_points=B['C2_free']['free_points'], free_rank_deficient=B['C2_free']['deficient_points'],
                   points_with_stabiliser=sum(v['points'] for v in B['strata'].values()),
                   decided=B['decided'])
    else:
        o = O['rows'][str(b)]
        out.update(orbits=o['C1']['orbits'], value_vectors=o['C1']['signatures'],
                   free_points=o['C2_free']['free_points'], free_rank_deficient=0 if o['C2_free']['holds'] else None,
                   points_with_stabiliser=sum(v['points'] for v in o['nonfree_strata'].values()),
                   decided=o['hypotheses_hold'] and o['controls_hold'])
    return out


def main():
    J = json.loads((PKG / 'out' / 'JETS_D4.json').read_text(encoding='utf-8'))
    O = json.loads((PKG / 'out' / 'ORDER4.json').read_text(encoding='utf-8'))
    B = json.loads((PKG / 'out' / 'B70301.json').read_text(encoding='utf-8'))
    freeze = json.loads((PKG / 'FREEZE.json').read_text(encoding='utf-8'))
    res = dict(program='compare_old.py', freeze_utc=freeze['frozen_utc'],
               inputs={k: dict(path=str(p.relative_to(ROOT)).replace('\\', '/'), sha256=sha(p)) for k, p in OLD.items()},
               opus_inputs={str(b): dict(path=str(p.relative_to(ROOT)).replace('\\', '/'), sha256=sha(p)) for b, p in OPUS.items()},
               rows={})
    old = {k: json.loads(p.read_text(encoding='utf-8')) for k, p in OLD.items()}
    for b in R.TARGETS:
        rec = R.read_record(b)
        key = (rec['diag'], rec['off'])
        mine = own_row(b, J, O, B)
        entries = []
        for name, d in old.items():
            for e in d['results']:
                if (e['diag'], e['off']) == key:
                    entries.append((name, e))
        op = json.loads(OPUS[b].read_text(encoding='utf-8'))
        op = op['results'][0] if isinstance(op, dict) and isinstance(op.get('results'), list) else op
        if (op['diag'], op['off']) == key:
            entries.append(('Opus R229 RP5 replay', op))
        cmp = []
        for name, e in entries:
            g2 = e.get('gamma2', e.get('gr2'))
            g3 = e.get('gamma3', e.get('gr3'))
            checks = dict(G=e['G'] == mine['G'], gr2=g2 == mine['gr2'], inv2=e['dimA2'] == mine['inv2'],
                          gr3=g3 == mine['gr3'], inv3=e['dimA3'] == mine['inv3'],
                          class_sizes=sorted(e['class_sizes']) == mine['class_sizes'],
                          single_orbit_class_sizes=sorted(e['single_orbit_class_sizes']) == mine['single_orbit_class_sizes'],
                          orbits=e['orbits'] == mine['orbits'], free_points=e['free_points'] == mine['free_points'],
                          points_with_stabiliser=e['points_with_stabiliser'] == mine['points_with_stabiliser'],
                          verdict=(e['verdict'] == 'decided by Lemma C') == bool(mine['decided']))
            if 'gr4' in e:
                checks['gr4'] = e['gr4'] == mine['gr4']
                checks['inv4'] = e['dimA4'] == mine['inv4']
            merged_sizes = sorted(len(m) for m in mine['merged_classes'])
            cmp.append(dict(source=name, forms_used=e.get('forms_used'), pi_forms_new=e.get('pi_forms_new'),
                            zero_class_forms_new=e.get('zero_class_forms_new'),
                            pi_forms_on_merged_class=False if all(s not in e['single_orbit_class_sizes'] or
                                                                  e['single_orbit_class_sizes'].count(s) ==
                                                                  mine['single_orbit_class_sizes'].count(s)
                                                                  for s in merged_sizes) else 'possible',
                            free_points_rank_deficient=e.get('free_points_rank_deficient'),
                            stabiliser_histogram=e.get('stabiliser_histogram'), keys=e.get('keys'),
                            checks=checks, all_shared_fields_agree=all(checks.values())))
        res['rows']['B%d' % b] = dict(literal_row=dict(diag=rec['diag'], off=rec['off']), own=mine, older=cmp)
    (PKG / 'out' / 'COMPARE.json').write_text(json.dumps(res, indent=1) + '\n', encoding='utf-8')
    print(json.dumps({b: [(c['source'], c['all_shared_fields_agree'], c['pi_forms_on_merged_class']) for c in v['older']]
                      for b, v in res['rows'].items()}, indent=1))


if __name__ == '__main__':
    main()
