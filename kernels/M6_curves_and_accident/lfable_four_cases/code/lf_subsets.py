"""L-Fable R230 (four cases): which generators carry gr_2, gr_3 (and gr_4) (own code).

Reads the frozen jets file and recomputes the leading-form spaces mod 17 from subsets of the generators
p_(C,k): all; without merged classes; without the zero-residue pair class; class sums only (k = 1, the
'linear labels'); k <= 2; pairs only; singletons only. For the order-four rows it also re-tests (L2)
(gr_3 = Z*U(X,Y) with an annihilator of rank 2) on each subset.
"""
import json
import sys
import ctypes
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lf_linalg as la

P = 17


def spaces(J, idx, D):
    J2 = [J['2'][i] for i in idx]
    J3 = [J['3'][i] for i in idx]
    gr2, _ = la.rref(J2, P) if J2 else ([], [])
    K2 = la.left_kernel(J2, P) if J2 else []
    rows3 = [la.combine(k, J3, P) for k in K2] if K2 else []
    gr3, _ = la.rref(rows3, P) if rows3 else ([], [])
    out = dict(gr2=len(gr2), gr3=len(gr3))
    if D >= 4:
        J4 = [J['4'][i] for i in idx]
        J23 = [a + b for a, b in zip(J2, J3)]
        K23 = la.left_kernel(J23, P) if J23 else []
        rows4 = [la.combine(k, J4, P) for k in K23] if K23 else []
        out['gr4_new_rank'] = la.rank(rows4, P) if rows4 else 0
    return out, gr3


def L2_test(gr3, mons3, blocks):
    X, Y, Z = blocks[0]['indices'], blocks[1]['indices'], blocks[2]['indices'][0]
    allowed = {}
    for i in range(2):
        for j in range(2):
            m = [0] * 5
            m[X[i]] += 1
            m[Y[j]] += 1
            m[Z] += 1
            allowed[(i, j)] = tuple(m)
    if len(gr3) != 3:
        return False
    U = [[row[mons3.index(allowed[(i, j)])] for i in range(2) for j in range(2)] for row in gr3]
    M = la.nullspace(U, 4, P)
    return len(M) == 1 and la.rank([[M[0][0], M[0][1]], [M[0][2], M[0][3]]], P) == 2


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('--jets', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    J = json.loads(Path(a.jets).read_text(encoding='utf-8'))
    res = run(J, a.jets)
    Path(a.out).write_text(json.dumps(res, indent=1) + '\n', encoding='utf-8')
    print('wrote', a.out)


def run(J, jets_file=''):
    D = J['D']
    res = dict(program='lf_subsets.py', jets_file=jets_file, console_window_zero=(ctypes.windll.kernel32.GetConsoleWindow() == 0),
               rows={})
    for b, r in J['rows'].items():
        gens = r['gens_summary']
        n = len(gens)
        zero_pair = [i for i, g in enumerate(gens) if g['cls'][0] == 'pair' and g['cls'][1] == 0]
        subsets = {
            'all': list(range(n)),
            'without_merged': [i for i, g in enumerate(gens) if g['kind'] != 'merged'],
            'without_zero_pair_class': [i for i in range(n) if i not in zero_pair],
            'class_sums_only_k1': [i for i, g in enumerate(gens) if g['k'] == 1],
            'k_le_2': [i for i, g in enumerate(gens) if g['k'] <= 2],
            'pairs_only': [i for i, g in enumerate(gens) if g['cls'][0] == 'pair'],
            'singletons_only': [i for i, g in enumerate(gens) if g['cls'][0] == 'single'],
        }
        mons3 = [tuple(m) for m in r['monomials']['3']]
        rowres = dict(order=r['order'], generators=n, merged_generators=sum(1 for g in gens if g['kind'] == 'merged'),
                      subsets={})
        for name, idx in subsets.items():
            sp, gr3 = spaces(r['J'], idx, D)
            sp['size'] = len(idx)
            if r['order'] == 4:
                sp['L1'] = sp['gr2'] == 7
                sp['L2'] = L2_test(gr3, mons3, r['w_blocks'])
                sp['lemma_applies'] = bool(sp['L1'] and sp['L2'])
            else:
                sp['gr2_complete'] = sp['gr2'] == r['invariant_dims']['2']
                sp['gr3_complete'] = sp['gr3'] == r['invariant_dims']['3']
            rowres['subsets'][name] = sp
        res['rows'][b] = rowres
    return res


if __name__ == '__main__':
    main()
