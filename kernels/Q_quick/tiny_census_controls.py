#!/usr/bin/env python3
"""Negative controls for tiny_census.py: three damaged copies of REPS.bin must each be rejected (nonzero exit).
Usage: python -I -B tiny_census_controls.py REPS.bin TINY_CENSUS.py WORKDIR OUT.json   (writes only in WORKDIR and OUT)"""
import json
import os
import subprocess
import sys

reps, tiny, work, out = sys.argv[1:5]
os.makedirs(work, exist_ok=False)
data = open(reps, 'rb').read()
n = len(data) // 22
rec = lambda k: data[22 * k:22 * k + 22]
damaged = {
    'swap_two_records': data[:22 * 100] + rec(101) + rec(100) + data[22 * 102:],
    'one_offdiagonal_byte_changed': data[:22 * 5000 + 10] + bytes([(data[22 * 5000 + 10] + 1) % 17]) + data[22 * 5000 + 11:],
    'one_row_deleted': data[:22 * 777] + data[22 * 778:],
}
res = {}
for name, blob in damaged.items():
    p = os.path.join(work, name + '.bin')
    open(p, 'wb').write(blob)
    r = subprocess.run([sys.executable, '-I', '-B', tiny, p], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
    res[name] = {'exit': r.returncode, 'rejected': r.returncode != 0,
                 'last_stderr_line': (r.stderr.decode('utf-8', 'replace').strip().splitlines() or [''])[-1][:200]}
r = subprocess.run([sys.executable, '-I', '-B', tiny, reps], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                   stderr=subprocess.PIPE, creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0))
res['original'] = {'exit': r.returncode, 'stdout': r.stdout.decode().strip()}
ok = all(v['rejected'] for k, v in res.items() if k != 'original') and res['original']['exit'] == 0
json.dump({'controls': res, 'verdict': 'PASS' if ok else 'FAIL'}, open(out, 'w', encoding='utf-8', newline='\n'),
          indent=1, sort_keys=True)
print('PASS' if ok else 'FAIL', json.dumps({k: v.get('rejected', v.get('exit')) for k, v in res.items()}))
sys.exit(0 if ok else 1)
