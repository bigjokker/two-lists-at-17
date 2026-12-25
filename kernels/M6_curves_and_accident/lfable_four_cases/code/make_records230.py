"""L-Fable R230: draft lab-index records (hashes computed from the files, never typed)."""
import hashlib
import json
from pathlib import Path

PKG = Path(__file__).resolve().parent.parent
ROOT = PKG.parents[2]
BASE = 'fable/r230/four_cases/'
DATE = '2026-12-23'


def sha(rel):
    return hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()


def path(rel, role, note=None):
    d = dict(path=rel, role=role, reported_sha256=sha(rel))
    if note:
        d['note'] = note
    return d


def common(rid, kind, title, aliases, keywords, summary, scope, exclusions, claim, review, paths, depends):
    return dict(round='R230', owner='L-Fable', source_date=DATE, current=True, indexed_at=DATE,
                integrity=dict(value='sealed', source=BASE + 'DONE.json',
                               note='seal lists the sha256 of every file in fable/r230/four_cases except SHA256SUMS.txt and DONE.json; seal log outside'),
                id=rid, kind=kind, title=title, aliases=aliases, keywords=keywords, summary=summary, scope=scope,
                exclusions=exclusions, claim_status=claim, review_status=review, paths=paths, depends_on=depends)


def main():
    recs = []
    recs.append(common(
        'theorem.r230.lfable-order-four-common-lemma', 'theorem',
        'L-Fable R230: the three order-four curve rows B45136, B58580, B70006 at 17 are decided by one common hand lemma whose only computed inputs are gr_2 = 7/7 and gr_3 = Z*U(X,Y) with an annihilator of rank 2',
        ['R230 four cases order four', 'B45136 B58580 B70006', 'common lemma order four', 'antipodal with a transposition rows'],
        ['two lists', 'p = 17', 'Lemma C', 'slice', 'antipodal involution', 'Klein four group', 'uniformity', 'second level',
         'nine quadrics', 'order four', 'fixed curve'],
        'The three rows are one family W(b) = <(1,-1,b,-b,0,0),(0,0,0,0,1,-1)> up to relabelling (b = 5, 1/3, 2). G = Klein four acts on '
        'T\' = X + Y + Z by three distinct characters. Hand lemma (PROOF.md section 4): if gr_2 is all 7 invariant quadrics and gr_3 = '
        'Z*U(X,Y) with an annihilator of rank 2, then C1, the free Jacobian, Lemma S on the two non-antipodal involution strata and a '
        'second level with nine quadrics on the antipodal line hold, so Lemma C proves the row claim. Both ranks computed by own exact '
        'series (Q and F_17, Q reduces to F_17); certification by completeness, uniform along the curve; no pi form, Lemma V or '
        'merged-class refinement. Machine controls: 355,113 value vectors = orbits; rank 5 at 1,419,264 free points; 8/8 on 576 '
        'involution points; second level 41,761 = 41,761, rank 4. Independent of the R226X programs.',
        'Interior residue discs of B45136, B58580, B70006 at 17 (both planes in the disc).',
        ['other residue rows', 'the residue-level reduction (claude/r229/assembly/STATEMENT.md)', 'rank-five work'],
        dict(value='proved-computer-assisted', source=BASE + 'PROOF.md', date=DATE,
             evidence='hand lemma (section 4) with two computed ranks (out/JETS_D4.json, out/ORDER4.json)'),
        dict(value='author-only', by='L-Fable', source=BASE + 'REPORT_FOR_ASTRA.md', date=DATE,
             evidence='unrefereed; a second implementation of the R226X decisions; exhaustive controls agree'),
        [path(BASE + 'PROOF.md', 'proof'), path(BASE + 'REPORT_FOR_ASTRA.md', 'primary'),
         path(BASE + 'out/ORDER4.json', 'data'), path(BASE + 'out/JETS_D4.json', 'data'),
         path(BASE + 'code/lf_order4.py', 'checker'), path(BASE + 'code/lf_verify.py', 'checker'),
         path(BASE + 'RUNS.md', 'receipt')],
        []))
    recs.append(common(
        'theorem.r230.lfable-b70301-accident', 'theorem',
        'L-Fable R230: the order-six accident B70301 at 17 decided by own code - gr_2 4/4, gr_3 5/5, gr_4 13/14 certified by completeness, enumeration of F_17^5, Lemma S on the involution strata, second level on the order-three line; quartics load-bearing, pi forms of degree 5 and 6, Lemma V and merged-class generators not needed',
        ['R230 B70301', 'order-six accident', 'accident row two lists'],
        ['two lists', 'p = 17', 'Lemma C', 'S3', 'order three', 'second level', 'quartics', 'load-bearing', 'accident'],
        'G = diagonal S3, T\' = std + std + sgn, fixed curve W(theta) with the pair class of residue 16 merged and exact only at the '
        'rational centre theta = -1/2. C1: 236,793 value vectors = 236,793 orbits with the 22 certified forms of degree <= 4; Jacobian '
        'rank 5 at all 1,418,976 free points; Lemma S 8/8 on the three involution strata (18 projective representatives each); the '
        'order-three line has cotangent rank 12 of 13 and is decided at the second level (gr_2 4/4, gr_3 7/8; 27,841 value vectors = '
        'C3-orbits on F_17^4; Jacobian rank 4). Variants: without pi forms of degree 5, 6 or without Lemma V or without merged-class '
        'generators still decided; without the quartics C1, the free Jacobian and all strata fail.',
        'Interior residue disc of B70301 at 17 (both planes in the disc).',
        ['other residue rows', 'the residue-level reduction', 'second levels with fixed spaces of dimension > 1 (not needed here)'],
        dict(value='proved-computer-assisted', source=BASE + 'PROOF.md', date=DATE,
             evidence='section 5; out/B70301.json and out/variants/B70301_MINIMAL.json'),
        dict(value='author-only', by='L-Fable', source=BASE + 'REPORT_FOR_ASTRA.md', date=DATE,
             evidence='unrefereed; a second implementation of the R226X decision CONE4_17_b3'),
        [path(BASE + 'PROOF.md', 'proof'), path(BASE + 'out/B70301.json', 'data'),
         path(BASE + 'out/variants/B70301_MINIMAL.json', 'data'), path(BASE + 'out/variants/B70301_DEG_LE3.json', 'data'),
         path(BASE + 'code/lf_b70301.py', 'checker'), path(BASE + 'REPORT_FOR_ASTRA.md', 'primary')],
        []))
    recs.append(common(
        'lemma.r230.lfable-uniformity-merged-classes', 'lemma',
        'L-Fable R230: uniformity rules for leading forms on moving fixed curves (degree 2 always; degree 3 and 4 under completeness; pi forms and Lemma V only on exact bins) and the merged classes of B45136, B70006, B70301',
        ['uniformity hypothesis', 'merged classes on fixed curves', 'exact bins'],
        ['two lists', 'p = 17', 'uniformity', 'merged class', 'exact bin', 'exact centre', 'pi forms', 'Lemma V', 'saturation'],
        'A leading form is usable on every slice only if some list function has exactly vanishing lower jets at the moving fixed point. '
        'Valid: degree 2 always (invariance); degree 3 if gr_2 is complete; degree 4 if gr_2 and gr_3 are complete (Nakayama at every '
        'fixed point); pi forms and Lemma V only on exact bins. Merged classes: B45136 zero pair class = antipodal triple + '
        '{p24,p25,p34,p35}, exact only at b^2 = -1/2 (17-adic, not rational); B70006 {p04,p05,p14,p15} + {p24,p35} and B70301 '
        '{p03,p14,p25} + {p34,p35,p45}, exact only at the rational centre; B58580 none.',
        'Fixed curves of the four rows; the rules apply to any slice argument on a fixed curve.',
        ['fixed loci of dimension > 1 (not needed here)'],
        dict(value='proved-computer-assisted', source=BASE + 'PROOF.md', date=DATE,
             evidence='section 2: rules by hand; merged classes from exact curve series (out/JETS_D4.json classes)'),
        dict(value='author-only', by='L-Fable', source=BASE + 'REPORT_FOR_ASTRA.md', date=DATE, evidence='unrefereed'),
        [path(BASE + 'PROOF.md', 'proof'), path(BASE + 'out/JETS_D4.json', 'data'), path(BASE + 'code/lf_jets.py', 'code')],
        []))
    recs.append(common(
        'review.r230.lfable-four-cases-older-route', 'review',
        'L-Fable R230: the R226X certificates CONE2_17_a / CONE4_17_b3 and the R229 replays for B45136, B58580, B70006, B70301 agree with the own implementation on every shared field; pi forms only on exact bins; the older route is valid as a fallback',
        ['R230 four cases comparison', 'CONE2_17_a CONE4_17_b3 review', 'fallback valid four rows'],
        ['two lists', 'p = 17', 'review', 'second implementation', 'literal row', 'fallback'],
        'After FREEZE.json (2026-12-23T16:45:23Z) the older records were matched by literal (diag, off): group, gr dimensions and '
        'invariant dimensions, class sizes, single-orbit class sizes, orbits = keys (355,113; 236,793), free points, stabiliser points '
        '(592; 880) and verdicts agree. The older single-orbit lists exclude the merged classes, so no pi form sits on a merged class; '
        'the zero-class forms at B70006 (CONE4_17_b3) are on the antipodal triple, an exact bin; no free point was rank deficient. '
        'Any Lemma V use inside the older stabiliser tests is unrecorded and not load-bearing (the own route passes without). An older, '
        'unused CONE2_17_a entry for B70301 is not decided (236,473 keys), consistent with the quartics being needed.',
        'The four rows; literal-row comparison of recorded fields.',
        ['rerun of the R226X programs', 'the six rectangle rows (Opus)'],
        dict(value='proved-computer-assisted', source=BASE + 'REPORT_FOR_ASTRA.md', date=DATE,
             evidence='own decisions (out/DECISIONS.json) and literal comparison (out/COMPARE.json)'),
        dict(value='independent-implementation', by='L-Fable', source=BASE + 'REPORT_FOR_ASTRA.md', date=DATE,
             evidence='separate code regenerated the four decisions; outputs frozen before the older records were opened'),
        [path(BASE + 'out/COMPARE.json', 'review'), path(BASE + 'out/DECISIONS.json', 'decision'),
         path(BASE + 'FREEZE.json', 'manifest'), path(BASE + 'code/compare_old.py', 'checker'),
         path(BASE + 'REPORT_FOR_ASTRA.md', 'primary')],
        ['theorem.r226x.fable522-two-lists-interior-17', 'theorem.r230.lfable-order-four-common-lemma',
         'theorem.r230.lfable-b70301-accident']))
    out = PKG / 'LAB_INDEX_RECORD_R230.jsonl'
    out.write_text(''.join(json.dumps(r) + '\n' for r in recs), encoding='utf-8')
    print('wrote', len(recs))


if __name__ == '__main__':
    main()
