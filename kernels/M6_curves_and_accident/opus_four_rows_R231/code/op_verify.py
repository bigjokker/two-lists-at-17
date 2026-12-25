"""Opus R231 portable quick replay of the referee computation for B45136, B58580, B70006, B70301.

Usage (any working directory; Python 3.11 + numpy):
    python -I -B PATH/TO/code/op_verify.py [--reps REPS.bin] [--out DIR]
Default REPS.bin: <folder>/../../../bot_work/after228/base/REPS.bin (the work7 layout); default output directory:
<folder>/replay/verify_<UTC>/. Runs, in process and without subprocesses: own exact jets (op_jets), mod-17 graded
spaces and hypotheses (op_lemma), exhaustive Lemma C checks with the certified forms (op_enum, variant full) for the
four rows; then compares every regenerated JSON with the stored out/ copy (timing fields ignored) and prints
all_pass. About 70 s on one core, peak under 1 GB.
"""
import datetime
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
FOLDER = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import op_jets  # noqa: E402
import op_lemma  # noqa: E402
import op_enum  # noqa: E402
from op_rows import sha256  # noqa: E402

ROWS = ['B45136', 'B58580', 'B70006', 'B70301']
REPS_SHA = 'd67ca9843892cab2c43ec70ed5bc40f13c42dfa6f2d5959addea8cea3166af01'


def strip(o):
    if isinstance(o, dict):
        return {k: strip(v) for k, v in o.items() if k not in ('seconds', 'jets_input')}
    if isinstance(o, list):
        return [strip(v) for v in o]
    return o


def call(mod, argv):
    old = sys.argv
    sys.argv = argv
    try:
        mod.main()
    finally:
        sys.argv = old


def main():
    args = sys.argv[1:]
    reps = os.path.normpath(os.path.join(FOLDER, '..', '..', '..', 'bot_work', 'after228', 'base', 'REPS.bin'))
    out = None
    if '--reps' in args:
        reps = args[args.index('--reps') + 1]
    if '--out' in args:
        out = args[args.index('--out') + 1]
    if out is None:
        out = os.path.join(FOLDER, 'replay', 'verify_' + datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ'))
    os.makedirs(out, exist_ok=True)
    summary = {'reps': os.path.relpath(reps), 'reps_sha256': sha256(reps)}
    summary['reps_sha256_expected'] = summary['reps_sha256'] == REPS_SHA
    j = os.path.join(out, 'JETS.json')
    lm = os.path.join(out, 'LEMMA.json')
    call(op_jets, ['op_jets.py', reps, j])
    call(op_lemma, ['op_lemma.py', j, lm])
    files = ['JETS.json', 'LEMMA.json']
    decided = {}
    for r in ROWS:
        f = 'ENUM_%s_full.json' % r
        call(op_enum, ['op_enum.py', j, lm, r, 'full', os.path.join(out, f)])
        files.append(f)
        decided[r] = json.load(open(os.path.join(out, f)))['decided']
    same = {}
    for f in files:
        a = strip(json.load(open(os.path.join(out, f))))
        b = strip(json.load(open(os.path.join(FOLDER, 'out', f))))
        if f == 'JETS.json':
            a.pop('reps_sha256', None)
            b.pop('reps_sha256', None)
        same[f] = (a == b)
    summary['decided'] = decided
    summary['equal_to_stored'] = same
    summary['all_pass'] = bool(summary['reps_sha256_expected'] and all(decided.values()) and all(same.values()))
    with open(os.path.join(out, 'VERIFY_SUMMARY.json'), 'w', newline='\n') as fh:
        json.dump(summary, fh, indent=1, sort_keys=True)
    print(json.dumps(summary, indent=1, sort_keys=True))
    return 0 if summary['all_pass'] else 1


if __name__ == '__main__':
    sys.exit(main())
