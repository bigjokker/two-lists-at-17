# compare_square.py -- Opus R233. Keyed comparison of my frozen own square results (out/SQUARE_OWN.json) with the
# lead's M7 records (FINER4.json, FINER4_noV2.json, CONE2_r2.json, STAB.json, RECT2_DF4.json), after the freeze
# (FREEZE_OWN.json).  Keys as frozen: first level by the G x F17* class key; second-level children by H-orbit keys of
# the vectors xi = Vb.eta in t-coordinates (Vb = the canonical rref basis of the column space of I - E_H, the same
# construction on both sides) and, equivalently, by eta itself.  Every list is compared in both inclusions.
# usage: python -I -B compare_square.py SQUARE_OWN.json M7_EXPECTED_DIR OUT.json
import sys, os, json, hashlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import op233_square as S     # my own program (keys, group); asserts its lib hashes on import

P = 17


def main():
    own_f, exp_dir, outp = sys.argv[1], sys.argv[2], sys.argv[3]
    own = json.load(open(own_f, encoding="utf-8"))
    rd = lambda n: json.load(open(os.path.join(exp_dir, n), encoding="utf-8"))
    finer, finer_n, cone2, stab, rect = rd("FINER4.json"), rd("FINER4_noV2.json"), rd("CONE2_r2.json"), rd("STAB.json"), rd("RECT2_DF4.json")
    G, Rm = S.group_mod()
    perms = [tuple(g["perm"]) for g in G]
    res = {"inputs_sha256": {n: hashlib.sha256(open(os.path.join(exp_dir, n), "rb").read()).hexdigest()
                             for n in ("FINER4.json", "FINER4_noV2.json", "CONE2_r2.json", "STAB.json", "RECT2_DF4.json")},
           "own_sha256": hashlib.sha256(open(own_f, "rb").read()).hexdigest()}
    bykey = {}
    for r in own["results"]:
        bykey[S.class_key(r["rep"], Rm)] = r
    checks = []

    def chk(name, a, b):
        checks.append({"check": name, "own": a, "lead": b, "equal": a == b})
        return a == b

    # 1. the eleven: lead STAB failures vs own residual (both inclusions, by class key)
    lead11 = {S.class_key(f["omega"], Rm): f for f in stab["failures"]}
    chk("eleven classes: lead STAB failures = own residual (keys)", sorted(bykey), sorted(lead11))
    for k, f in lead11.items():
        r = bykey[k]
        chk("%s: H (permutations)" % r["name"], sorted(map(list, map(tuple, r["H"]))), sorted([list(perms[i]) for i in f["H"]]))
        chk("%s: Lemma S forms+V rank/cot" % r["name"], [r["lemma_S"]["i_forms_V"]["rank"], r["cotangent_dim"]], [f["S_rank"], f["S_Qdim"]])
        # the lead's cot_dims lists degree >= 2 (his degree-1 entry is 0; the fixed directions enter S_Qdim separately)
        chk("%s: cotangent dims in degrees >= 2" % r["name"], {k2: v for k2, v in r["cotangent_by_degree"].items() if k2 != "1"},
            {k2: v for k2, v in f["cot_dims"].items() if k2 != "1"})
    # 2. FINER4 (V'' refined) and FINER4_noV2 (no V'' split) at every class
    for tag, rec, var in (("FINER4", finer, "Vpp"), ("FINER4_noV2", finer_n, "V")):
        for f in rec["results"]:
            k = S.class_key(f["omega"], Rm)
            r = bykey[k]
            w = r["finer_V"] if (var == "V" or r["finer_Vpp"] == "no V'' split: identical to finer_V") else r["finer_Vpp"]
            sizes = sorted(len(g["labels"]) for g in w["generators"] if g["k"] == 1)
            chk("%s %s: sub-class sizes" % (tag, r["name"]), sizes, sorted(f["sub_class_sizes"]))
            chk("%s %s: generators" % (tag, r["name"]), len(w["generators"]), f["generators"])
            chk("%s %s: ranks Q vs 17 by cutoff" % (tag, r["name"]), w["ranks_Q_vs_17"], f["ranks_Q_vs_p_by_cutoff"])
            chk("%s %s: certified degree" % (tag, r["name"]), w["certified_degree"], f["certified_degree"])
            chk("%s %s: gr finer (deg 2-4)" % (tag, r["name"]), {d: w["gr_by_degree_mod17"].get(d) for d in ("2", "3", "4")}, f["gr_finer"])
            from math import comb as _comb
            chk("%s %s: words = all multisets of length 1..4 of the generators (complete enumeration)" % (tag, r["name"]),
                _comb(f["generators"] + 4, 4) - 1, f["words"])
            if tag == "FINER4":
                chk("%s %s: Lemma S without finer" % (tag, r["name"]), [r["lemma_S"]["i_forms_V"]["rank"], r["cotangent_dim"]],
                    [f["lemmaS_without_finer"]["S_rank"], f["lemmaS_without_finer"]["S_Qdim"]])
                chk("%s %s: Lemma S with finer" % (tag, r["name"]), [r["lemma_S"]["iii_forms_V_finer"]["rank"], r["cotangent_dim"]],
                    [f["lemmaS_with_finer"]["S_rank"], f["lemmaS_with_finer"]["S_Qdim"]])
                chk("%s %s: pass with finer" % (tag, r["name"]), r["lemma_S"]["iii_forms_V_finer"]["pass"], f["pass_with_finer"])
            else:
                chk("%s %s: Lemma S with finer (no V'')" % (tag, r["name"]), True, f["pass_with_finer"])
    # words: lead enumerates all multisets of length 1..4 of the 21 generators, I enumerate weight <= 4
    from math import comb
    chk("word count convention: lead 12,649 = C(25,4) - 1 multisets of length 1..4 of 21 generators",
        comb(21 + 4, 4) - 1, finer["results"][0]["words"])
    # 2b. the lead's STAB histogram against my census: H order, aH, pass, for the failures
    hist_fail = {}
    for k, f in lead11.items():
        key = "H=%d,aH=%d,fail" % (f["order"], f["aH"])
        hist_fail[key] = hist_fail.get(key, 0) + 1
    own_fail = {}
    for r in own["results"]:
        key = "H=%d,aH=%d,fail" % (r["order"], r["cotangent_by_degree"]["1"])
        own_fail[key] = own_fail.get(key, 0) + 1
    chk("STAB histogram, failure cells", own_fail, {k2: v for k2, v in stab["histogram"].items() if k2.endswith("fail")})
    chk("STAB histogram failure cells = the failures list", hist_fail, {k2: v for k2, v in stab["histogram"].items() if k2.endswith("fail")})
    chk("STAB classes", 1914, stab["classes"])
    # 3. W(a) passes, the classes left, the second level
    wa_own = sorted(k for k, r in bykey.items() if r["level1_pass"])
    wa_lead = sorted(S.class_key(f["omega"], Rm) for f in finer["results"] if f["pass_with_finer"])
    chk("W(a) passes (both inclusions)", wa_own, wa_lead)
    left_own = sorted(k for k, r in bykey.items() if not r["level1_pass"])
    left_lead = sorted(S.class_key(f["omega"], Rm) for f in finer["results"] if not f["pass_with_finer"])
    chk("classes left after W(a) (both inclusions)", left_own, left_lead)
    cone_lead = {S.class_key(c["omega"], Rm): c for c in cone2["results"]}
    cone_own = sorted(k for k, r in bykey.items() if r.get("second_level", {}).get("pass"))
    chk("second-level passes (both inclusions)", cone_own, sorted(k for k, c in cone_lead.items() if c["pass"]))
    l2_own = sorted(k for k, r in bykey.items() if not r["pass"])
    names_l2 = sorted(bykey[k]["name"] for k in l2_own)
    chk("left after the second level = SHORT_SWAP, THREE_FIXED, RECTANGLE", names_l2, ["RECTANGLE", "SHORT_SWAP", "THREE_FIXED"])
    chk("left after the second level = the 8 minus CONE2 (lead)", l2_own, sorted(set(left_lead) - set(cone_lead)))
    # 4. literal children at the five second-level classes
    lit = []
    for k, c in sorted(cone_lead.items()):
        r = bykey[k]
        s = r["second_level"]
        oc = s["cone"]
        chk("%s: aH, mH" % r["name"], [s["aH"], s["mH"]], [c["aH"], c["mH"]])
        chk("%s: gr2/dimA2, gr3/dimA3" % r["name"], [s["gr"]["2"], s["dimA"]["2"], s["gr"]["3"], s["dimA"]["3"]],
            [c["gamma2"], c["dimA2"], c["gamma3"], c["dimA3"]])
        chk("%s: forms used (deg 2, 3)" % r["name"], [s["forms_by_degree"]["2"], s["forms_by_degree"]["3"]],
            [c["forms_used"]["2"], c["forms_used"]["3"]])
        lc = c["cone"]
        for fld_o, fld_l in (("points", "points"), ("C1_colliding_orbit_pairs", "C1_colliding_orbit_pairs"),
                             ("free_points", "free_points"), ("free_points_rank_deficient", "free_points_rank_deficient"),
                             ("stabiliser_orbits", "stabiliser_classes"), ("pass", "pass")):
            chk("%s: cone %s" % (r["name"], fld_o), oc[fld_o], lc[fld_l])
        # literal stabiliser children: (eta, K, rank, cot, by) both inclusions
        def keyed_own(ch):
            out = {}
            for x in ch:
                by = "S" if x["by"] == "Lemma S" else "C (level %s)" % x["by"].split()[-1]
                out[tuple(x["eta"])] = (x["K"], x["S_rank"], x["S_cotangent"], by, x["pass"])
            return out
        def keyed_lead(ch):
            return {tuple(x["eta"]): (x["K"], x["S_rank"], x["S_Qdim"], x["by"], x["pass"]) for x in ch}
        ko, kl = keyed_own(oc["children"]), keyed_lead(lc["stabiliser_results"])
        only_o = sorted(set(ko) - set(kl)); only_l = sorted(set(kl) - set(ko))
        diff = [e for e in set(ko) & set(kl) if ko[e] != kl[e]]
        chk("%s: stabiliser children own - lead (eta)" % r["name"], [list(e) for e in only_o], [])
        chk("%s: stabiliser children lead - own (eta)" % r["name"], [], [list(e) for e in only_l])
        chk("%s: stabiliser children data equal at every common eta" % r["name"], len(diff), 0)
        # xi keys (basis-free) as a second key
        Vb = s["Vb"]
        def xi(e):
            return tuple(sum(int(Vb[j][i]) * int(e[j]) for j in range(len(e))) % P for i in range(6))
        Hm = [Rm[i] for i in range(16) if tuple(perms[i]) in {tuple(h) for h in r["H"]}]
        xo = sorted({S.orbit_key(xi(e), Hm) for e in ko}); xl = sorted({S.orbit_key(xi(e), Hm) for e in kl})
        chk("%s: stabiliser children by H-orbit keys of xi (both inclusions)" % r["name"], xo, xl)
        # third level
        dpo = {tuple(x["eta"]): x["deeper"] for x in oc["children"] if "deeper" in x}
        dpl = {tuple(x["eta"]): x["deeper"] for x in lc["stabiliser_results"] if "deeper" in x}
        chk("%s: third-level invocations (eta set, both inclusions)" % r["name"], sorted(map(list, dpo)), sorted(map(list, dpl)))
        for e in sorted(set(dpo) & set(dpl)):
            a, b = dpo[e], dpl[e]
            ca, cb = a["cone"], b["cone"]
            chk("%s level 3 at %s: aK, mK, gr2/dimA2, gr3/dimA3" % (r["name"], list(e)),
                [a["aK"], a["mK"], a["gr"]["2"], a["dimA"]["2"], a["gr"]["3"], a["dimA"]["3"]],
                [b["aK"], b["mK"], b["gamma2"], b["dimA2"], b["gamma3"], b["dimA3"]])
            chk("%s level 3 at %s: points, collisions, free, deficient, stabiliser, pass" % (r["name"], list(e)),
                [ca["points"], ca["C1_colliding_orbit_pairs"], ca["free_points"], ca["free_points_rank_deficient"], ca["stabiliser_orbits"], ca["pass"]],
                [cb["points"], cb["C1_colliding_orbit_pairs"], cb["free_points"], cb["free_points_rank_deficient"], cb["stabiliser_classes"], cb["pass"]])
        lit.append({"class": r["name"], "children_own": len(ko), "children_lead": len(kl), "third_level": len(dpo)})
    res["literal_children"] = lit
    # 5. rectangle second-level ring (not a target): gr against RECT2_DF4
    rr = [r for r in own["results"] if r["name"] == "RECTANGLE"][0]["second_level"]
    lead_gr = {k2: rect.get(k2) for k2 in ("gr2", "dimA2", "gr3", "dimA3", "gr4", "dimA4")}
    chk("RECTANGLE second-level ring gr2/dimA2/gr3/dimA3/gr4/dimA4 (default rules; M* not applied here)",
        [rr["gr"]["2"], rr["dimA"]["2"], rr["gr"]["3"], rr["dimA"]["3"], rr["gr"]["4"], rr["dimA"]["4"]],
        [lead_gr["gr2"], lead_gr["dimA2"], lead_gr["gr3"], lead_gr["dimA3"], lead_gr["gr4"], lead_gr["dimA4"]])
    res["checks"] = checks
    res["n_checks"] = len(checks)
    res["n_unequal"] = sum(1 for c in checks if not c["equal"])
    res["unequal"] = [c for c in checks if not c["equal"]]
    b = (json.dumps(res, indent=1) + "\n").encode()
    open(outp, "xb").write(b)
    print("checks", res["n_checks"], "unequal", res["n_unequal"], hashlib.sha256(b).hexdigest())
    for c in res["unequal"]:
        print("UNEQUAL", c["check"], "| own", str(c["own"])[:200], "| lead", str(c["lead"])[:200])


if __name__ == "__main__":
    main()
