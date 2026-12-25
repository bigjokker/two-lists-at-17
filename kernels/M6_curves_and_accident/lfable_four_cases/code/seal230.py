"""L-Fable R230: seal fable/r230/four_cases (SHA256SUMS.txt over every file except itself and DONE.json; DONE.json)."""
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

PKG = Path(__file__).resolve().parent.parent
ROOT = PKG.parents[2]
BASE = 'fable/r230/four_cases'


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for c in iter(lambda: f.read(1 << 20), b''):
            h.update(c)
    return h.hexdigest()


def rel(p):
    return str(Path(p).relative_to(ROOT)).replace('\\', '/')


def main():
    assert not (PKG / 'DONE.json').exists(), 'already sealed: never overwrite a seal'
    files = sorted(p for p in PKG.rglob('*') if p.is_file() and p.name not in ('SHA256SUMS.txt', 'DONE.json'))
    assert not any('__pycache__' in str(p) for p in files)
    lines = ['%s  %s' % (sha(p), rel(p)) for p in files]
    (PKG / 'SHA256SUMS.txt').write_text('\n'.join(lines) + '\n', encoding='utf-8')
    man = PKG / 'SHA256SUMS.txt'
    dec = json.loads((PKG / 'out' / 'DECISIONS.json').read_text(encoding='utf-8'))
    srcs = ['bot_work/round230/START_HERE.md', 'bot_work/round230/REVIEW.md', 'bot_work/round230/active/BRIEF_L_FABLE.txt',
            'bot_work/after228/base/REPS.bin', 'opus/r229/slices/SMALL_AUDIT.md', 'fable522/r226x/CHUNK1.md',
            'claude/r229/assembly/STATEMENT.md', 'claude/r229/assembly/centres/LEMMAS.md', 'bot_work/after228/base/README.md',
            'bot_work/after228/ROUTES.tsv.gz', 'claude/r230/lead/POOL_R230.md']
    after = ['fable522/r226x/CONE2_17_a.json', 'fable522/r226x/CONE4_17_b3.json'] + \
            ['opus/r229/slices/small/RP5_B%d.json' % b for b in (45136, 58580, 70006, 70301)]
    relay = sorted((ROOT / 'bot_work' / 'round230' / 'relay').glob('*LFABLE*'))
    done = dict(lane=BASE, owner='L-Fable', round='R230',
                sealed_utc=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
                brief='bot_work/round230/active/BRIEF_L_FABLE.txt', brief_sha256=sha(ROOT / 'bot_work/round230/active/BRIEF_L_FABLE.txt'),
                report=BASE + '/REPORT_FOR_ASTRA.md', proof=BASE + '/PROOF.md', readme=BASE + '/README.md',
                prior_work_check=BASE + '/PRIOR_WORK_CHECK.md', runs=BASE + '/RUNS.md',
                lab_index_draft=BASE + '/LAB_INDEX_RECORD_R230.jsonl',
                lab_index_validation='claude/r155/lab_index/validate_drafts.py: records checked 4, errors 0, warnings 0 (run lf230_validate)',
                freeze=dict(path=BASE + '/FREEZE.json', sha256=sha(PKG / 'FREEZE.json'),
                            addendum=BASE + '/FREEZE_ADDENDUM.json', addendum_sha256=sha(PKG / 'FREEZE_ADDENDUM.json')),
                decisions=dict(path=BASE + '/out/DECISIONS.json', sha256=sha(PKG / 'out' / 'DECISIONS.json'),
                               rows={k: v['decided'] for k, v in dec.items()}),
                verifier=dict(entry='python -I -B fable/r230/four_cases/code/lf_verify.py [--reps PATH]',
                              last_in_place_pass='fable/r230/four_cases/replay/verify_20261223T165623Z/VERIFY_SUMMARY.json',
                              copy_pass='see replay/LAST_COPYTEST.txt', runtime_s='about 135, one core, peak commit about 1.2 GB'),
                verdict=('All four rows decided by an independent own implementation (author level, unrefereed): B45136, B58580, B70006 by '
                         'one hand lemma from gr_2 = 7/7 and gr_3 = Z*U with an annihilator of rank 2 (uniform on the fixed curve; no pi '
                         'forms, Lemma V or merged-class refinement); B70301 computer-assisted with gr_2 4/4, gr_3 5/5, gr_4 13/14 '
                         '(load-bearing), C1 on F17^5, Lemma S on the involution strata and a second level on the order-three line; '
                         'pi forms of degree 5, 6, Lemma V and merged-class generators not needed. Older R226X route: pi forms only on '
                         'exact bins; valid as a fallback at all four rows.'),
                manifest=dict(path=BASE + '/SHA256SUMS.txt', sha256=sha(man), files=len(lines)),
                supplied_sources={s: sha(ROOT / s) for s in srcs if (ROOT / s).exists()},
                opened_after_freeze={s: sha(ROOT / s) for s in after},
                relay_files={rel(p): sha(p) for p in relay},
                resources='share 4 cores / 3,000 MiB returned in writing to the lead at the seal (relay done file and message); no job running',
                local_only=True, computer_and_ai_assisted=True)
    (PKG / 'DONE.json').write_text(json.dumps(done, indent=1) + '\n', encoding='utf-8')
    log = ROOT / 'fable' / 'r230' / 'seal_logs'
    log.mkdir(parents=True, exist_ok=True)
    msg = 'sealed %s: manifest %s files sha256 %s; DONE.json sha256 %s' % (done['sealed_utc'], len(lines), done['manifest']['sha256'],
                                                                           sha(PKG / 'DONE.json'))
    (log / ('SEAL_%s.txt' % done['sealed_utc'].replace(':', '').replace('-', ''))).write_text(msg + '\n', encoding='utf-8')
    print(msg)


if __name__ == '__main__':
    main()
