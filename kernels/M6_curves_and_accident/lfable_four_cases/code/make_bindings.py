"""L-Fable R230: write SOURCE_BINDINGS.json / .md (the only mathematical input is REPS.bin)."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import lf_rows as R

PKG = HERE.parent
data = R.REPS.read_bytes()
recs = {str(b): R.read_record(b, data)['record_hex'] for b in R.TARGETS}
out = dict(reps_path='bot_work/after228/base/REPS.bin', reps_sha256=R.sha256(R.REPS), reps_bytes=len(data),
           record_size=22, records=recs,
           note='B = zero-based record index; bytes: scale, six diagonal entries, fifteen off-diagonal entries '
                '(01,02,03,04,05,12,13,14,15,23,24,25,34,35,45), all mod 17.')
(PKG / 'SOURCE_BINDINGS.json').write_text(json.dumps(out, indent=1) + '\n', encoding='utf-8')
lines = ['# Source bindings (L-Fable R230 four cases)', '',
         'The only mathematical input of the own route is `%s` (%d bytes, sha256 `%s`).' % (out['reps_path'], len(data), out['reps_sha256']),
         'Records (22 bytes each, at offset 22 B):', '', '| row | record hex |', '|---|---|']
for b, h in recs.items():
    lines.append('| B%s | `%s` |' % (b, h))
lines += ['', 'Files opened for reading only (method sources, before the freeze): START_HERE.md, REVIEW.md, BRIEF_L_FABLE.txt,',
          'opus/r229/slices/SMALL_AUDIT.md, fable522/r226x/CHUNK1.md, claude/r229/assembly/STATEMENT.md and centres/LEMMAS.md,',
          'bot_work/after228/base/README.md, bot_work/after228/ROUTES.tsv.gz (route lines of the four rows).',
          'Opened only after FREEZE.json for comparison: fable522/r226x/CONE2_17_a.json and CONE4_17_b3.json (records only, no code).', '']
(PKG / 'SOURCE_BINDINGS.md').write_text('\n'.join(lines), encoding='utf-8')
print('ok', out['reps_sha256'])
