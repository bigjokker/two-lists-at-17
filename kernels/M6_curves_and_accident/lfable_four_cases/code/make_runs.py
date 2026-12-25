"""L-Fable R230: RUNS.md from the run83 launch/resource receipts, and FREEZE_ADDENDUM.json."""
import hashlib
import json
import glob
from datetime import datetime, timezone
from pathlib import Path

PKG = Path(__file__).resolve().parent.parent
ROOT = PKG.parents[2]
LOGS = PKG / 'logs'

PURPOSE = {
    'lf230_jets_smoke': 'smoke test of lf_jets (B45136, D=3, F17 only); earlier code',
    'lf230_jets_d4': 'first full jets D=4 (earlier code; superseded by lf230_jets_final)',
    'lf230_order4_a': 'first order-four lemma check (same code as the final run; output superseded by it)',
    'lf230_b70301_a': 'first B70301 decision (earlier code; superseded)',
    'lf230_b70301_nopi': 'variant no pi56: FAILED (np.stack of an empty list; fixed)',
    'lf230_b70301_noV': 'variant no Lemma V (earlier code; superseded)',
    'lf230_b70301_nopi2': 'variant no pi56 (earlier code; superseded)',
    'lf230_b70301_min': 'variant minimal (earlier code; superseded)',
    'lf230_b70301_le3': 'variant degree <= 3: FAILED on assert dp == 1 (involution strata fail too); guarded',
    'lf230_b70301_le3b': 'variant degree <= 3 (earlier code; superseded)',
    'lf230_subsets': 'generator subsets (earlier code; superseded)',
    'lf230_jets_nomerge': 'jets without merged-class generators, B70301 (same code; output superseded by the final run)',
    'lf230_b70301_nomerge': 'B70301 minimal without merged generators (earlier code; superseded)',
    'lf230_bind': 'SOURCE_BINDINGS.json / .md',
    'lf230_jets_final': 'FINAL jets D=4, four rows, exact over Q and F17 -> out/JETS_D4.json',
    'lf230_order4_final': 'FINAL order-four lemma + controls -> out/ORDER4.json',
    'lf230_subsets_final': 'FINAL generator subsets -> out/SUBSETS.json',
    'lf230_b7_final': 'FINAL B70301 default route -> out/B70301.json',
    'lf230_b7_nopi_final': 'FINAL variant no pi56',
    'lf230_b7_le3_final': 'FINAL variant degree <= 3 (not decided, as reported)',
    'lf230_b7_min_final': 'FINAL minimal route -> out/variants/B70301_MINIMAL.json',
    'lf230_b7_noV_final': 'FINAL variant no Lemma V',
    'lf230_jets_nomerge_final': 'FINAL jets without merged generators (B70301)',
    'lf230_b7_nomerge_final': 'FINAL B70301 minimal without merged generators',
    'lf230_verify1': 'verifier, first run (DECISIONS not yet frozen: all else pass)',
    'lf230_verify2': 'verifier after FREEZE: ALL PASS',
    'lf230_compare': 'comparison with older records (after the freeze) -> out/COMPARE.json',
    'lf230_verify_copy': 'verifier from a relocated copy with its own REPS.bin: ALL PASS',
    'lf230_runs': 'first version of this table',
    'lf230_verify3': 'verifier in place with the final code (after the --reps edit): ALL PASS',
    'lf230_runs2': 'second version of this table',
    'lf230_runs3': 'this table (final)',
}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    rows = []
    for lf in sorted(glob.glob(str(LOGS / '*_launch.json'))):
        L = json.loads(Path(lf).read_text(encoding='utf-8'))
        tag = L['reservation']['tag']
        rf = LOGS / (tag + '_resource.json')
        Rr = json.loads(rf.read_text(encoding='utf-8')) if rf.exists() else {}
        script = L['script'].replace('\\', '/')
        sp = ROOT / script
        now = sha(sp) if sp.exists() else None
        rows.append(dict(start=L['reservation']['started_utc'][11:19] + 'Z', tag=tag, script=Path(script).name,
                         cores=L['reservation']['cores'], mib=L['reservation']['memory_mib'], wall=L['reservation']['wall_s'],
                         seconds=Rr.get('seconds'), peak_mib=round(Rr.get('peak_job_commit_bytes', 0) / 1048576),
                         exit=L.get('exit_code'), released=L.get('reservation_released'),
                         code=L['code_sha256'][:12], same=('same' if now == L['code_sha256'] else 'CHANGED'),
                         purpose=PURPOSE.get(tag, '')))
    rows.sort(key=lambda r: r['start'])
    lines = ['# Runs · L-Fable R230 four cases', '',
             'All computations through `bot_work/round83/run83.py native`, owner L-Fable, 1 core each, logs and receipts in',
             '`fable/r230/four_cases/logs`. Peak = peak job commit from the receipt. "code now" compares the script hash at',
             'launch with the current file (CHANGED = an earlier version; the FINAL runs and the verifier runs carry the outputs).',
             'No direct (unguarded) computation was run; only file reads and json inspection one-liners.', '',
             '| start (UTC) | tag | script | cores | MiB | wall | s | peak MiB | exit | released | code at launch | code now | purpose |',
             '|---|---|---|---:|---:|---:|---:|---:|---:|---|---|---|---|']
    for r in rows:
        lines.append('| %(start)s | %(tag)s | %(script)s | %(cores)s | %(mib)s | %(wall)s | %(seconds)s | %(peak_mib)s | %(exit)s | %(released)s | %(code)s | %(same)s | %(purpose)s |' % r)
    lines.append('')
    (PKG / 'RUNS.md').write_text('\n'.join(lines), encoding='utf-8')
    # freeze addendum: compare current hashes with FREEZE.json
    fr = json.loads((PKG / 'FREEZE.json').read_text(encoding='utf-8'))
    changed, unchanged = {}, []
    for path, h in fr['files'].items():
        cur = sha(ROOT / path)
        if cur == h:
            unchanged.append(path)
        else:
            changed[path] = dict(frozen=h, now=cur)
    add = dict(what='post-freeze changes to the frozen set', checked_utc=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
               freeze_utc=fr['frozen_utc'], unchanged=len(unchanged), changed=changed,
               explanation={'fable/r230/four_cases/code/lf_verify.py': 'packaging only: --reps option and relative path printing so '
                            'that a copy of the folder runs anywhere (lead request by message; first run with the option: lf230_verify_copy at 16:51:33Z); arithmetic modules and outputs unchanged; '
                            'verified by lf230_verify_copy (all pass) and the final verifier run'},
               new_after_freeze=['code/compare_old.py', 'code/make_runs.py', 'out/COMPARE.json', 'PROOF.md section 7',
                                 'REPORT_FOR_ASTRA.md', 'README.md', 'RUNS.md', 'PRIOR_WORK_CHECK.md', 'LAB_INDEX_RECORD_R230.jsonl'])
    (PKG / 'FREEZE_ADDENDUM.json').write_text(json.dumps(add, indent=1) + '\n', encoding='utf-8')
    print('runs', len(rows), 'changed since freeze', list(changed))


if __name__ == '__main__':
    main()
