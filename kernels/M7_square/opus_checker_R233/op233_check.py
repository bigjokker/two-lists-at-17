# op233_check.py -- Opus R233 slim checker for the square B37041 (reader row; module M7 of the R232 local reader).
# Scope: the C2 stabiliser chain at the square, from the 1,914 direction classes with stabiliser to the three
# leaves (SHORT_SWAP, THREE_FIXED, rectangle): Lemma S at every class (11 failures), the W(a) all-words witnesses
# at all eleven, the second level with complete enumeration at the five nonrectangle classes, the third level.
# It verifies the producer's records (the lead's M7 expected FINER4.json, FINER4_noV2.json, CONE2_r2.json, STAB.json,
# RECT2_DF4.json) by regenerating every claimed number from the definitions with my own code; it shares no code with
# the producer.  Not in scope: C1 at the centre, the free directions, Lemma M*, the rectangle's eight, the hand notes.
#
# usage:  python -I -B op233_check.py REPS.bin M7_EXPECTED_DIR OUT_DIR
#         (OUT_DIR must not exist; exit code 0 and "PASS" only if every check passes and all five corrupted
#          copies of the producer's records are rejected)
import sys, os, json, time, hashlib, shutil, copy, io, contextlib
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
FILES_SHA = {
    "op233_square.py": "f4d2820472e3ad97e0f93637a8ad8ea4c8673f4d642782198b29234586ab1fcb",
    "compare_square.py": "8fcfc2e350faa2a365c8e5dd1678fbb0103aa22031707db9657d80a53058423c",
    "lib/op_series.py": "f40543699b73f9832c956de7e8b44a4236a57cf302439787a6b8001ab920239a",
    "lib/op_f17.py": "2da64da898f105a6a3a327c16702a6c63340b7198b0ab80dc96ed92cc5be104c",
    "lib/lemma_m_exact.py": "f0d7d6f7ba1c1ee17584cdce624c725728344e546b5b9457881bc559a35decdb",
    "lib/op_sq_own.py": "7c79e120464032c00fa71473852674e0678653e588651f9860b0d7c7e3060a31",
    "data/RING_OWN.json": "11c9e7b2438cf52cbc0c89613e2e82534065265062f89f6541884c37a65ac6ae",
    "data/STAB_OWN.json": "c9e2459a027138726c99a37e324e1727eefbd857f33e9cec721aeb92e2b575d7"}
EXPECTED_SQUARE_CANONICAL = "eb3b320de752ed1bea8f1394a345d408a571adb49b7d44a41436cbaa0685159e"
M7_FILES = ["FINER4.json", "FINER4_noV2.json", "CONE2_r2.json", "STAB.json", "RECT2_DF4.json"]
ROW = 37041


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


for _f, _h in FILES_SHA.items():
    assert sha(os.path.join(HERE, _f)) == _h, "checker file changed: " + _f
sys.path.insert(0, HERE)
import op233_square as S          # asserts the lib hashes again on import
import compare_square as CS
import op_sq_own as O             # lib is on sys.path after the import of S
import lemma_m_exact as LM

if not __debug__:
    raise RuntimeError("run with assertions on")
P = 17


def canon(o):
    if isinstance(o, dict):
        return {k: canon(v) for k, v in o.items() if k not in ("seconds", "console_window", "s")}
    if isinstance(o, list):
        return [canon(v) for v in o]
    return o


def chash(path):
    return hashlib.sha256(json.dumps(canon(json.load(open(path, encoding="utf-8"))), sort_keys=True).encode()).hexdigest()


def quiet(fn, *args):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        r = fn(*args)
    return r, buf.getvalue()


def run_compare(own, m7dir, outp):
    argv = sys.argv
    sys.argv = ["compare_square.py", own, m7dir, outp]
    try:
        quiet(CS.main)
    finally:
        sys.argv = argv
    d = json.load(open(outp, encoding="utf-8"))
    return d["n_checks"], d["n_unequal"], [c["check"] for c in d["unequal"]][:5]


def corrupt(m7dir, dest, name):
    os.makedirs(dest)
    for f in M7_FILES:
        shutil.copyfile(os.path.join(m7dir, f), os.path.join(dest, f))
    rd = lambda f: json.load(open(os.path.join(dest, f), encoding="utf-8"))
    wr = lambda f, d: open(os.path.join(dest, f), "w", encoding="utf-8").write(json.dumps(d))
    if name == "a_word_deleted":            # one word removed from the all-words witness at (15,15,1,16,1,0)
        d = rd("FINER4.json")
        r = [x for x in d["results"] if x["omega"] == [15, 15, 1, 16, 1, 0]][0]
        r["words"] -= 1
        wr("FINER4.json", d)
        return "FINER4 (15,15,1,16,1,0): words 12649 -> 12648"
    if name == "b_reentry_deleted":         # one third-level re-entry removed at (16,1,0,0,0,0)
        d = rd("CONE2_r2.json")
        c = [x for x in d["results"] if x["omega"] == [16, 1, 0, 0, 0, 0]][0]["cone"]
        i = next(k for k, x in enumerate(c["stabiliser_results"]) if x["by"] != "S")
        eta = c["stabiliser_results"][i]["eta"]
        del c["stabiliser_results"][i]
        c["stabiliser_classes"] -= 1
        wr("CONE2_r2.json", d)
        return "CONE2 (16,1,0,0,0,0): third-level child %s deleted, count 296 -> 295" % eta
    if name == "c_child_perturbed":         # one nonrectangle stabiliser child moved
        d = rd("CONE2_r2.json")
        c = [x for x in d["results"] if x["omega"] == [16, 1, 0, 0, 0, 0]][0]["cone"]
        x = next(x for x in c["stabiliser_results"] if x["by"] == "S")
        old = list(x["eta"])
        x["eta"] = [(old[0] + 1) % P] + old[1:]
        wr("CONE2_r2.json", d)
        return "CONE2 (16,1,0,0,0,0): child eta %s -> %s" % (old, x["eta"])
    if name == "d_degree_perturbed":        # a cubic claimed at a class where H2 is not complete
        d = rd("CONE2_r2.json")
        r = [x for x in d["results"] if x["omega"] == [15, 2, 0, 16, 1, 0]][0]
        r["gamma3"] = 1
        r["forms_used"]["3"] = 1
        wr("CONE2_r2.json", d)
        return "CONE2 (15,2,0,16,1,0): gamma3 0 -> 1, forms_used deg 3: 0 -> 1"
    if name == "e_certified_degree_perturbed":
        d = rd("FINER4.json")
        r = [x for x in d["results"] if x["omega"] == [15, 15, 1, 16, 1, 0]][0]
        r["certified_degree"] = 3
        wr("FINER4.json", d)
        return "FINER4 (15,15,1,16,1,0): certified degree 4 -> 3"
    raise ValueError(name)


def binding(reps):
    raw = open(reps, "rb").read()
    rec = raw[22 * ROW:22 * ROW + 22]
    BW = [[Fr(a) for a in r] for r in LM.CENTRES["square"]["BW"]]
    g = [[sum(BW[a][k] * BW[b][k] for k in range(6)) for b in range(2)] for a in range(2)]
    det = g[0][0] * g[1][1] - g[0][1] * g[1][0]
    gi = [[g[1][1] / det, -g[0][1] / det], [-g[1][0] / det, g[0][0] / det]]
    P0 = [[sum(BW[a][i] * gi[a][b] * BW[b][j] for a in range(2) for b in range(2)) for j in range(6)] for i in range(6)]
    red = lambda q: (q.numerator * pow(q.denominator, -1, P)) % P
    own = bytes([1] + [red(P0[i][i]) for i in range(6)] + [red(P0[i][j]) for i in range(6) for j in range(i + 1, 6)])
    G, Rm = O.group_mod()
    perms = [tuple(x["perm"]) for x in G]
    # vertex stabiliser of the record
    x = [[0] * 6 for _ in range(6)]
    for i in range(6):
        x[i][i] = rec[1 + i]
    k = 7
    for i in range(6):
        for j in range(i + 1, 6):
            x[i][j] = x[j][i] = rec[k]
            k += 1
    import itertools
    stab = [s for s in itertools.permutations(range(6))
            if all(x[s[i]][s[j]] == x[i][j] for i in range(6) for j in range(6))]
    return {"row": "B%05d" % ROW, "record": list(rec), "chart_centre_record": list(own), "equal": own == rec,
            "record_stabiliser_order": len(stab), "chart_group_order": len(perms),
            "chart_group_equals_record_stabiliser": sorted(stab) == sorted(perms)}


def main():
    t0 = time.time()
    reps, m7dir, outd = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(outd)
    work = os.path.join(outd, "work")
    os.makedirs(work)
    res = {"program": "op233_check.py", "author": "Opus R233", "scope": __doc__ if __doc__ else "see header",
           "checker_files_sha256": FILES_SHA, "inputs": {"REPS.bin": sha(reps)}}
    for f in M7_FILES:
        res["inputs"][f] = sha(os.path.join(m7dir, f))
    jobs = os.path.join(os.path.dirname(os.path.abspath(m7dir)), "JOBS.json")
    if os.path.exists(jobs):
        exp = {j["output"]: j["expected_sha256"] for j in json.load(open(jobs, encoding="utf-8"))["jobs"]}
        res["inputs_match_JOBS_expected_sha256"] = {f: exp.get(f) == res["inputs"][f] for f in M7_FILES}
    ok = []
    # 1. binding of the row and the group
    b = binding(reps)
    res["binding"] = b
    ok.append(b["equal"] and b["chart_group_equals_record_stabiliser"] and b["record_stabiliser_order"] == 16)
    # 2. regenerate the global ring, the census and Lemma S at all 1,914 classes (R232 code), compare canonically
    ring_new, cen_new, stab_new = (os.path.join(work, n) for n in ("RING.json", "CENSUS.json", "STAB.json"))
    quiet(O.stage_ring, ring_new)
    quiet(O.stage_census, cen_new)
    quiet(O.stage_stab, ring_new, cen_new, stab_new)
    res["regenerated_equal_shipped"] = {
        "RING_OWN.json": chash(ring_new) == chash(os.path.join(HERE, "data", "RING_OWN.json")),
        "STAB_OWN.json": chash(stab_new) == chash(os.path.join(HERE, "data", "STAB_OWN.json"))}
    ok.append(all(res["regenerated_equal_shipped"].values()))
    st = json.load(open(stab_new, encoding="utf-8"))
    res["stab"] = {"classes": st["classes"], "fail_forms_V": st["fail_forms_V"], "pass_forms_V": st["pass_forms_V"]}
    # 3. W(a) and the second level at the eleven (my frozen program, unchanged)
    own = os.path.join(outd, "SQUARE_OWN.json")
    argv = sys.argv
    sys.argv = ["op233_square.py", os.path.join(HERE, "data", "RING_OWN.json"), os.path.join(HERE, "data", "STAB_OWN.json"), own]
    try:
        _, log = quiet(S.main)
    finally:
        sys.argv = argv
    res["square_own_canonical_sha256"] = chash(own)
    res["square_own_reproduces_frozen"] = res["square_own_canonical_sha256"] == EXPECTED_SQUARE_CANONICAL
    ok.append(res["square_own_reproduces_frozen"])
    # 4. the producer's records against the regeneration
    n, nu, first = run_compare(own, m7dir, os.path.join(outd, "COMPARE.json"))
    res["compare"] = {"checks": n, "unequal": nu, "first_unequal": first}
    ok.append(nu == 0)
    # 5. negative controls: every corrupted copy must be rejected
    ctr = {}
    for name in ("a_word_deleted", "b_reentry_deleted", "c_child_perturbed", "d_degree_perturbed",
                 "e_certified_degree_perturbed"):
        dest = os.path.join(outd, "controls", name)
        what = corrupt(m7dir, dest, name)
        n2, nu2, first2 = run_compare(own, dest, os.path.join(outd, "controls", name + "_COMPARE.json"))
        ctr[name] = {"corruption": what, "checks": n2, "unequal": nu2, "rejected": nu2 > 0, "first_unequal": first2}
    res["controls"] = ctr
    ok.append(all(c["rejected"] for c in ctr.values()))
    res["verdict"] = "PASS" if all(ok) else "FAIL"
    res["steps_ok"] = ok
    res["seconds"] = round(time.time() - t0, 1)
    out = (json.dumps(res, indent=1) + "\n").encode()
    open(os.path.join(outd, "CHECK.json"), "xb").write(out)
    print(res["verdict"], "checks", n, "unequal", nu, "controls rejected", sum(c["rejected"] for c in ctr.values()),
          "of", len(ctr), "CHECK.json", hashlib.sha256(out).hexdigest(), res["seconds"], "s")
    assert res["verdict"] == "PASS"


if __name__ == "__main__":
    main()
