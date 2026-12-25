"""Reader for this edition: file integrity, the row index, and one-row lookup (standard library only; writes nothing).

Usage:
  python -I -B reader/reader.py verify        integrity of every file, then the row index against data/REPS.bin
  python -I -B reader/reader.py row B34387    one row: bytes, stratum, stabilizer, route, proof label, checks, record

verify prints INTEGRITY_OK or INTEGRITY_FAIL for the files (every file listed in SHA256SUMS with its digest, nothing
missing, nothing unlisted), then one line per index check and "RESULT verify: PASS" or "RESULT verify: FAIL". The index
checks are: 70,330 rows B00000-B70329 in order, each exactly once; the bytes of every row equal its record in
data/REPS.bin and s is the first byte; every row has exactly one route, one module, the verdict DECIDED, a proof label
that is defined in the paper, finite checks that are steps of run/plan.json, and a decision record that resolves (an identified row, shape,
chart or shared decision in the evidence). Exit codes: 0 PASS, 1 FAIL, 2 integrity failure or usage error.
These checks prove no theorem: they show that the files are the published ones and that the index is complete and
consistent; the proofs are in the paper and the finite inputs are checked by run/full.py.
"""
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are required; run Python without -O or -OO.")
PKG = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True
sys.path.insert(0, str(PKG / "reader"))
import bindings

COLUMNS = ["id", "bytes_hex", "s", "stratum", "stab_order", "route", "module", "verdict", "lemma", "finite_check",
           "decision_record", "detail"]
MODULES = {"common", "rank_one", "rectangles", "small_rows", "s3_hexagon", "square", "centres"}
N_ROWS = 70330


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def integrity():
    listed, problems = {}, []
    for i, line in enumerate((PKG / "SHA256SUMS").read_text(encoding="utf-8").splitlines(), 1):
        m = re.fullmatch(r"([0-9a-f]{64})  (\S.*)", line)
        if not m:
            problems.append("line %d of SHA256SUMS is malformed" % i)
            continue
        name = m.group(2)
        if (name in listed or any(t in ("", ".", "..") for t in name.split("/"))
                or "\\" in name or ":" in name or name.split("/")[0] == ".git"):
            problems.append("invalid or repeated name " + name)
            continue
        listed[name] = m.group(1)
    present = set()
    for p in PKG.rglob("*"):
        rel = p.relative_to(PKG)
        if rel.parts[0] == ".git":
            continue
        if p.is_symlink():
            problems.append("symbolic link " + rel.as_posix())
        elif p.is_file():
            present.add(rel.as_posix())
    if sha(PKG / "run/plan.json") != bindings.PLAN:
        problems.append("plan differs from this edition")
    present.discard("SHA256SUMS")
    for rel in sorted(set(listed) - present):
        problems.append("missing file " + rel)
    for rel in sorted(present - set(listed)):
        problems.append("unlisted file " + rel)
    for rel in sorted(set(listed) & present):
        if sha(PKG / rel) != listed[rel]:
            problems.append("digest mismatch " + rel)
    return len(listed), problems


def load_rows():
    text = gzip.decompress((PKG / "data" / "rows.tsv.gz").read_bytes()).decode("utf-8")
    lines = text.split("\n")
    header = lines[0].split("\t")
    bindings.require(header == COLUMNS and all(l.count("\t") == len(header)-1 for l in lines[1:] if l),
                     "wrong number or names of columns")
    rows = [dict(zip(header, l.split("\t"))) for l in lines[1:] if l]
    return header, rows


def paper_labels():
    """Every \\label of the paper's TeX files, mapped to the title of the section or subsection that contains it."""
    labels = {}
    for p in sorted((PKG / "paper").glob("*.tex")):
        title = ""
        for line in p.read_text(encoding="utf-8").splitlines():
            m = re.search(r"\\(?:sub)?section\{([^}]*)\}", line)
            if m:
                title = m.group(1)
            for lab in re.findall(r"\\label\{([^}]+)\}", line):
                labels[lab] = title
    return labels


def verify():
    n, problems = integrity()
    if problems:
        print("INTEGRITY_FAIL %d files listed; %d problems" % (n, len(problems)))
        for p in problems[:20]:
            print("  " + p)
        print("RESULT verify: FAIL")
        return 2
    print("INTEGRITY_OK %d files" % n)
    reps = (PKG / "data" / "REPS.bin").read_bytes()
    header, rows = load_rows()
    steps = {s["key"] for s in json.loads((PKG / "run" / "plan.json").read_text(encoding="utf-8"))["steps"]}
    labels = paper_labels()
    checks = []
    checks.append(("columns", header == COLUMNS, "header " + ",".join(header)))
    checks.append(("REPS.bin size", len(reps) == 22 * N_ROWS, "%d bytes" % len(reps)))
    ids_ok = len(rows) == N_ROWS and all(r["id"] == "B%05d" % i for i, r in enumerate(rows))
    checks.append(("every row once, in order", ids_ok, "%d rows" % len(rows)))
    bad_bytes = [r["id"] for i, r in enumerate(rows) if reps[22 * i: 22 * i + 22].hex() != r["bytes_hex"]
                 or str(reps[22 * i]) != r["s"]]
    checks.append(("bytes and s equal REPS.bin", not bad_bytes, "%d mismatches" % len(bad_bytes)))
    bad_dec = [r["id"] for r in rows if r["verdict"] != "DECIDED" or r["module"] not in MODULES or not r["route"]]
    checks.append(("one route, one module, DECIDED", not bad_dec, "%d rows fail" % len(bad_dec)))
    bad_lab = sorted({r["lemma"] for r in rows if r["lemma"] not in labels})
    checks.append(("proof labels defined in the paper", not bad_lab, "undefined: " + ",".join(bad_lab[:5])))
    bad_chk = sorted({k for r in rows for k in r["finite_check"].split(";") if k not in steps})
    checks.append(("finite checks are plan steps", not bad_chk, "unknown: " + ",".join(bad_chk[:5])))
    try:
        bindings.check(PKG, rows, reps)
        checks.append(("decision records resolve", True, "%d rows" % len(rows)))
    except (ValueError, KeyError, IndexError, TypeError, OSError) as error:
        checks.append(("decision records resolve", False, str(error)))
    index = hashlib.sha256(gzip.decompress((PKG / "data/rows.tsv.gz").read_bytes())).hexdigest()
    checks.append(("edition index", index == bindings.INDEX, index))
    ok = all(c[1] for c in checks)
    for name, good, detail in checks:
        print(("PASS " if good else "FAIL ") + name + " (" + detail + ")")
    counts = {}
    for r in rows:
        counts[r["module"]] = counts.get(r["module"], 0) + 1
    print("rows by module: " + ", ".join("%s %d" % (m, counts[m]) for m in sorted(counts)))
    print("RESULT verify: " + ("PASS" if ok else "FAIL"))
    return 0 if ok else 1


def row(rid):
    if not re.fullmatch(r"B\d{5}", rid) or int(rid[1:]) >= N_ROWS:
        print("usage error: row ids are B00000 to B%05d" % (N_ROWS - 1), file=sys.stderr)
        return 2
    _, rows = load_rows()
    r = rows[int(rid[1:])]
    assert r["id"] == rid
    for k in COLUMNS:
        if k == "finite_check":
            print("%-16s %s" % (k, r[k].replace(";", ", ")))
        else:
            print("%-16s %s" % (k, r[k]))
    title = paper_labels().get(r["lemma"], "")
    print("proof            paper/plane17.pdf, " + (title + " " if title else "") +
          "(label %s, route table in Section 3)" % r["lemma"])
    print("run the checks   python -I -B run/full.py OUT --only " + " ".join(r["finite_check"].split(";")))
    return 0


def main(argv):
    if len(argv) == 1 and argv[0] == "verify":
        return verify()
    if len(argv) == 2 and argv[0] == "row":
        if integrity()[1]:
            print("INTEGRITY_FAIL (run verify for details)")
            return 2
        return row(argv[1])
    print("usage: python -I -B reader/reader.py verify | row B<number>", file=sys.stderr)
    return 2


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except (OSError, ValueError, IndexError, TypeError, KeyError) as error:
        print("FAIL:", error, file=sys.stderr)
        sys.exit(1)
