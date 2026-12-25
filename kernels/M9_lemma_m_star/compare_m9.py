"""compare_m9.py -- R233: compare a fresh run of M9 (code/mstar_reader.py) with the shipped expected output.

Run inside the extracted folder:  python -I -B M9_lemma_m_star/compare_m9.py NEW_OUT.json
Every field must be equal except the volatile ones: started_utc, finished_utc, the per-centre 'seconds', the tool
path and GetConsoleWindow (recorded, must be 0). Also checks the decisive keys of both centres explicitly.
"""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
VOL = {'started_utc', 'finished_utc', 'seconds', 'GetConsoleWindow', 'tool'}


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if k not in VOL}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def decisive(r):
    for c in ('square', 'cross'):
        x = r[c]
        assert x['G_order'] == 16 and len(x['H']) == 4 and len(x['a_minus_I_in_H']) == 1, c
        assert x['dim_TH'] == 1 and x['dim_TprimeH'] == 5 and x['dim_Ts_minus'] == 4 and x['Ts_minus_inside_TprimeH'], c
        assert x['dim_A'] == ['1', '0', '7', '4', '26'] and x['dim_A2_reynolds'] == 7, c
        assert x['invariant_pairing_nonzero_exact'] and x['invariant_pairing_nonzero_mod17'], c
        assert x['dim_A2_cap_tau_perp_Q'] == 6 and x['dim_A2_cap_tau_perp_mod17'] == 6, c
        assert all(d['dim_minus1'] == 3 for d in x['other_involutions_minus1_dims']), c
        assert x['subclasses_H_stable'] and x['convention_v_gx_rho_g_t_eq_v_x_t'], c
        assert x['adverse_s_invariant'][0] > 0 and x['adverse_H_invariant'][0] > 0, c
        hf = 0
        for p in x['points']:
            assert p['s_minus1_on_Wstar'] and p['graph_chart_dtBN_perp_Wstar'], (c, p['kind'])
            assert p['per_label_rank_le1'] and p['per_label_Q_pairing0'] and p['M_sx_eq_minus_M_x'], (c, p['kind'])
            assert p['class_raw_pairing_nonzero'] == 0 and p['class_linear_parts_vanish_on_Ts_minus'], (c, p['kind'])
            if p['kind'].startswith('H_fixed'):
                hf += 1
                assert p['pool_slice_pairing_nonzero'] == 0 and p['pool_not_in_A2'] == 0, (c, p['kind'])
                assert p['J_rank_Q'] == 6 and p['J_rank_Q_plus_adverse'] == 7, (c, p['kind'])
                if p['kind'] == 'H_fixed_disc':
                    assert p['J_rank_Q_plus_17xadverse'] == 7 and p['J_rank_17_plus_17xadverse'] == p['J_rank_17'] <= 6
                    assert p['p3_quadratic_parts_zero_mod17'] and p['p3_quadratic_parts_nonzero_exact'] > 0
        assert hf == 9, c


def main(new):
    a = json.load(open(new, encoding='utf-8'))
    b = json.load(open(os.path.join(HERE, 'expected', 'MSTAR_READER.json'), encoding='utf-8'))
    assert a.get('GetConsoleWindow') in (0, None), 'console window'
    decisive(a)
    decisive(b)
    assert strip(a) == strip(b), 'fresh M9 output differs from the expected one'
    print('PASS M9: fresh output equal to expected (volatile fields excepted); decisive keys hold at both directions')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('run with assertions enabled (python -I -B)')
    main(sys.argv[1])
