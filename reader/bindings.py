"""Follow the index into actual records. This checks the cross-references.
The separate executable checks regenerate the finite mathematical evidence.
"""
import csv
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile


# Edition pins include the proof-label, route, prose and job list of each row.
PLAN = "6389ab2fc007fb5ce4bb7d84a7046550c7b5d9a7e8167a920c9ab52b80677ed8"
INDEX = "a7cd08429fa974c814a156f42987aba83a216eecd2b5e49275acccd513e56817"
M2 = "kernels/M2_common/A5-reductions-17-R228-local.zip"
M3 = "kernels/M3_rank_one/fiber/"
SMALL = "kernels/M6_curves_and_accident/lfable_four_cases/out/DECISIONS.json"
S3 = {"B67352": ("hexagon", "hexagon"), "B67353": ("T12", "S3 T=12"), "B67355": ("T14", "S3 T=14")}


def require(test, why):
    if not test:
        raise ValueError(why)


def check(pkg, rows, reps):
    expected = pkg / "data/expected"
    def read(rel):
        return json.loads((expected / rel).read_bytes())

    charts = {}
    for line in (expected / "T1.charts/STDOUT.txt").read_text(encoding="utf-8").splitlines():
        if line.startswith("PASS B"):
            _, name, charts_here, order, label = line.split(" ", 4)
            require(name not in charts, "duplicate chart row " + name)
            charts[name] = (order, label)
    require(len(charts) == 18, "exceptional chart count")
    with ZipFile(pkg / M2) as archive:
        stem = Path(M2).stem + "/"
        sym = json.loads(archive.read(stem + "SYM.json"))
        tiny = json.loads(archive.read(stem + "TINY.json"))
    require(sym["seed"] == hashlib.sha256(reps).hexdigest(), "M2 seed")
    shapes = {}
    for key in ("FIXED", "LOCAL"):
        table = json.loads((pkg / M3 / (key + ".json")).read_bytes())
        shapes[key] = {(",".join(map(str, a["u"])), a["order"]) for a in table}
        require(len(shapes[key]) == len(table), "duplicate M3 shape")
    rectangles = read("M6.exact_reader/out_m6_verdict.json")
    small = json.loads((pkg / SMALL).read_bytes())
    square = read("M7.run_m7.decide/out_m7_decision.json")
    centres = read("M8.run_m8.decide/out_m8_decision.json")
    require(rectangles["all_pass"] and centres["PASS"] and square["PASS"], "exceptional verdict")
    require(rectangles["reps_sha256"] == sym["seed"], "M6 seed")
    with (expected / "M1.run_m1.all_rows/out_m1/COVERAGE.tsv.txt").open(encoding="utf-8", newline="") as f:
        census = csv.DictReader(f, delimiter="\t")
        for i, row in enumerate(rows):
            name, route, group = row["id"], row["route"], row["module"]
            order, rec = row["stab_order"], row["bytes_hex"]
            c = next(census, None)
            require(c and (c["id"], c["stratum"], c["stabiliser"]) == (name, row["stratum"], order)
                    and c["eq_ok"] == c["least"] == "True", name + " census")
            require((c["linear_rank"] == "21") == (route == "linear"), name + " rank")
            require(len(set(row["finite_check"].split(";"))) == len(row["finite_check"].split(";")),
                    name + " repeated check")
            if route == "linear":
                link = "job:M1.run_m1.all_rows/out_m1/COVERAGE.tsv.gz#" + name
            elif route == "algebra":
                hit = sym["rows"][str(i)]
                require(hit[0] == int(order) and hit[1] is True, name + " invariant algebra")
                link = "pkg:" + M2 + "!" + stem + "SYM.json#/rows/" + str(i)
            elif route in ("C2", "C3"):
                require(tiny[str(i)][0] == route, name + " short route")
                link = "pkg:" + M2 + "!" + stem + "TINY.json#/" + str(i)
            elif group == "rank_one":
                key = "LOCAL" if route == "LOCAL" else "FIXED"
                require((c["shape"], int(order)) in shapes[key], name + " rank-one shape")
                link = "pkg:" + M3 + key + ".json#shape=" + c["shape"]
            else:
                require(name in charts, name + " absent chart")
                stabiliser, title = charts.pop(name)
                require(stabiliser == "stabiliser=" + order, name + " chart stabiliser")
                if group == "rectangles":
                    d = rectangles["rows"][name]
                    b = d["binding"]
                    require(d["verdict"] == "PASS" and b["pass"] and b["record_hex"] == rec
                            and int(order) == b["stabiliser_order"], name + " rectangle")
                    link = "job:M6.exact_reader/out_m6_verdict.json#/rows/" + name
                elif group == "small_rows":
                    require(small[name]["decided"] and small[name]["record_hex"] == rec, name + " small row")
                    link = "pkg:" + SMALL + "#/" + name
                elif group == "s3_hexagon":
                    # M5 gives a joint verdict. T1 identifies its three individual inputs.
                    require(S3[name] == (route, title), name + " M5 chart")
                    verdict = (expected / "M5.check_all/STDOUT_LAST.txt").read_text(encoding="ascii").split()
                    require(verdict == ["VERDICTS", "b12a719ebd9a090a63ae92787cbc38e8f459b6d49ce1a8201438b2c21d1da057"],
                            name + " M5 verdict")
                    link = "job:M5.check_all/stdout"
                else:
                    require(group in ("square", "centres"), name + " unknown group")
                    d = square if group == "square" else centres["centres"][route]
                    b = d["binding"]
                    decision = ("decided (the S3 class through module M5)"
                                if route == "doubled_triangle" else "decided")
                    require(d["decision"] == decision and b["row"] == name and b["row_record_hex"] == rec
                            and b["group_order"] == int(order), name + " centre")
                    link = ("job:M7.run_m7.decide/out_m7_decision.json#/decision" if group == "square"
                            else "job:M8.run_m8.decide/out_m8_decision.json#/centres/" + route)
            require(row["decision_record"] == link, name + " wrong decision record")
        require(next(census, None) is None and not charts, "unused census or chart records")
