"""Run the module checks of this edition in a scratch copy and compare every output with data/expected.

Usage: python -I -B run/full.py OUT [--only KEY_OR_PATTERN ...] [--jobs N]

OUT must not exist and must lie outside this package. The wrapper copies kernels/ and data/REPS.bin into OUT/X, checks
the copies against SHA256SUMS, and runs the steps of run/plan.json there in dependency order (at most N at once; default
1). --only selects steps by exact key or shell pattern (for example "M9.*"); every step a selected step depends on is
added. Each module program runs with cwd = OUT/X as a plain child process `python -I -B SCRIPT ARGS` on Windows, and
through run/run_kernel.py elsewhere (on Windows without a console: no window opens). After a step its declared outputs and the last line of its standard output are
normalized (run/normalize.py) and compared byte for byte with data/expected/<key>/ (for steps marked
"stdout_full" the whole standard output, not only its last line). A step is PASS when it exits with 0
and every comparison is equal, FAIL otherwise, INCOMPLETE when it did not run because a dependency is not PASS. The
overall result is PASS only if every selected step passed. Exit codes: 0 PASS, 1 FAIL, 2 usage or integrity error,
3 INCOMPLETE. Nothing is written inside the package. Standard library only.
"""
import fnmatch
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import time
import zipfile
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are required; run Python without -O or -OO.")

PKG = Path(__file__).resolve().parents[1]
sys.dont_write_bytecode = True  # never write into the package, even without -B
sys.dont_write_bytecode = True
sys.path.insert(0, str(PKG / "reader"))
import reader  # noqa: E402
sys.path.insert(0, str(PKG / "run"))
import normalize  # noqa: E402  (the package's own module)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def usage(msg):
    print("usage error:", msg, file=sys.stderr)
    sys.exit(2)


def parse_args(argv):
    if not argv or argv[0].startswith("--"):
        usage("python -I -B run/full.py OUT [--only KEY ...] [--jobs N]")
    out, only, jobs, i = Path(argv[0]), [], 1, 1
    while i < len(argv):
        if argv[i] == "--only":
            i += 1
            if i == len(argv) or argv[i].startswith("--"):
                usage("missing pattern after --only")
            while i < len(argv) and not argv[i].startswith("--"):
                only.append(argv[i])
                i += 1
        elif argv[i] == "--jobs" and i + 1 < len(argv) and argv[i + 1].isdigit():
            jobs = int(argv[i + 1])
            if jobs < 1:
                usage("jobs must be positive")
            i += 2
        else:
            usage("unknown argument " + argv[i])
    return out, only, jobs


def select(plan, only):
    keys = [s["key"] for s in plan["steps"]]
    by_key = {s["key"]: s for s in plan["steps"]}
    if not only:
        return keys
    chosen = set()
    for pat in only:
        hits = [k for k in keys if fnmatch.fnmatchcase(k, pat)]
        if not hits:
            usage("no step matches " + pat)
        chosen.update(hits)
    stack = list(chosen)
    while stack:
        for d in by_key[stack.pop()]["deps"]:
            if d not in chosen:
                chosen.add(d)
                stack.append(d)
    return [k for k in keys if k in chosen]


def make_scratch(out):
    sums = {}
    for line in (PKG / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        h, rel = line.split("  ", 1)
        sums[rel] = h
    x = out / "X"
    x.mkdir(parents=True)
    copied, bad = 0, []
    for rel, h in sorted(sums.items()):
        if rel.startswith("kernels/"):
            target = x / rel[len("kernels/"):]
        elif rel == "data/REPS.bin":
            target = x / "data" / "REPS.bin"
        else:
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(PKG / rel, target)
        copied += 1
        if sha(target) != h:
            bad.append(rel)
    return x, copied, bad


def run_builtin(step, x):
    src, dest = x / step["src"], x / step["dest"]
    if dest.exists():
        return False, "destination exists"
    if step["kind"] == "unpack":
        if sha(src) != step["sha256"]:
            return False, "archive digest differs"
        with zipfile.ZipFile(src) as z:
            for m in z.namelist():
                if m.startswith("/") or ".." in m.split("/") or ":" in m or "\\" in m:
                    return False, "unsafe member " + m
            dest.mkdir(parents=True)
            z.extractall(dest)
        return True, "unpacked %d members" % len(z.namelist())
    shutil.copytree(src, dest)
    return True, "copied"


def launch(step, x, logs):
    argv = [a.replace("{X}", str(x)) for a in step["argv"]]
    if sys.platform == "win32":
        cmd = [sys.executable, "-I", "-B"] + argv
        mode = "plain"
    else:
        cmd = [sys.executable, "-I", "-B", str(PKG / "run" / "run_kernel.py")] + argv
        mode = "run_kernel"
    out = open(logs / (step["key"] + ".stdout.txt"), "wb")
    err = open(logs / (step["key"] + ".stderr.txt"), "wb")
    # On Windows the child gets no console at all (no window opens and the programs record a console handle of 0).
    flags = subprocess.DETACHED_PROCESS if sys.platform == "win32" else 0
    proc = subprocess.Popen(cmd, cwd=str(x), stdin=subprocess.DEVNULL, stdout=out, stderr=err, creationflags=flags)
    return proc, out, err, mode, time.time()


def find_output(x, rel):
    if "verify_" in rel and normalize.TS_DIR.search(rel):
        head, tail = normalize.TS_DIR.split(rel, 1)
        parent = x / head.rstrip("/")
        cands = sorted(p.name for p in parent.glob("verify_*") if normalize.TS_DIR.fullmatch(p.name))
        if len(cands) != 1:
            return None
        return parent / cands[0] / tail.lstrip("/")
    return x / rel


def compare(step, x, logs):
    problems, compared = [], 0
    exp_dir = PKG / "data" / "expected" / step["key"]
    for rel in step["outputs"]:
        p = find_output(x, rel)
        e = exp_dir / normalize.expected_name(rel)
        if p is None or not p.is_file():
            problems.append("missing output " + rel)
            continue
        if not e.is_file():
            problems.append("no expected copy for " + rel)
            continue
        if normalize.normalize_bytes(p.name, p.read_bytes(), x) != e.read_bytes():
            problems.append("differs: " + rel)
            continue
        compared += 1
    e = exp_dir / "STDOUT_LAST.txt"
    text = (logs / (step["key"] + ".stdout.txt")).read_bytes().decode("utf-8")
    if step["key"] == "M7b.square_checker":
        check = x / "out_m7b/CHECK.json"
        word = "CHECK.json " + (sha(check) if check.is_file() else "missing")
        if not check.is_file() or text.count(word) != 1:
            problems.append("raw CHECK.json digest mismatch")
        else:
            text = text.replace(word, "CHECK.json <H>")
    lines = [l for l in normalize.normalize_stdout(text, x).split("\n") if l.strip()]
    got = (lines[-1] + "\n") if lines else "\n"
    if not e.is_file():
        problems.append("no expected standard output")
    elif got.encode("utf-8") != e.read_bytes():
        problems.append("standard output differs")
    else:
        compared += 1
    if step.get("stdout_full"):
        e2 = exp_dir / "STDOUT.txt"
        full_text = "\n".join(lines) + "\n"
        if not e2.is_file() or full_text.encode("utf-8") != e2.read_bytes():
            problems.append("standard output differs (whole)")
        else:
            compared += 1
    return problems, compared


def main():
    out, only, jobs = parse_args(sys.argv[1:])
    out = out.resolve()
    if out.exists():
        usage("OUT exists: " + str(out))
    if out == PKG or PKG in out.parents:
        usage("OUT must lie outside the package")
    before = sha(PKG / "SHA256SUMS")
    _, faults = reader.integrity()
    if faults:
        print("INTEGRITY_FAIL:", faults[:5])
        sys.exit(2)
    plan = json.loads((PKG / "run" / "plan.json").read_text(encoding="utf-8"))
    steps = {s["key"]: s for s in plan["steps"]}
    order = select(plan, only)
    out.mkdir(parents=True)
    logs = out / "logs"
    logs.mkdir()
    x, copied, bad = make_scratch(out)
    record = {"package_sums_sha256": sha(PKG / "SHA256SUMS"), "python": sys.version.split()[0],
              "platform": platform.platform(), "selected": order, "copied_files": copied, "integrity_bad": bad,
              "steps": {}}
    if bad:
        print("INTEGRITY_FAIL scratch copy differs from SHA256SUMS:", ", ".join(bad[:5]))
        (out / "RUN_RECORD.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
        sys.exit(2)
    print("INTEGRITY_OK scratch copy of %d files" % copied, flush=True)
    status, running, pending = {}, {}, list(order)
    while pending or running:
        progressed = False
        for key in list(pending):
            step = steps[key]
            if any(status.get(d) in ("FAIL", "INCOMPLETE") for d in step["deps"]):
                status[key] = "INCOMPLETE"
                record["steps"][key] = {"status": "INCOMPLETE", "reason": "a dependency is not PASS"}
                print("INCOMPLETE", key, "(a dependency is not PASS)", flush=True)
                pending.remove(key)
                progressed = True
                continue
            if not all(status.get(d) == "PASS" for d in step["deps"]):
                continue
            if step["kind"] in ("unpack", "copy"):
                ok, msg = run_builtin(step, x)
                status[key] = "PASS" if ok else "FAIL"
                record["steps"][key] = {"status": status[key], "kind": step["kind"], "detail": msg}
                print(status[key], key, "(" + msg + ")", flush=True)
                pending.remove(key)
                progressed = True
                continue
            if len(running) >= jobs:
                break
            running[key] = launch(step, x, logs)
            pending.remove(key)
            progressed = True
        for key in list(running):
            proc, fo, fe, mode, t0 = running[key]
            step = steps[key]
            rc = proc.poll()
            if rc is None and time.time() - t0 > step["wall_s"]:
                proc.kill()
                rc = proc.wait()
                timed_out = True
            else:
                timed_out = False
            if rc is None:
                continue
            fo.close()
            fe.close()
            problems, compared = compare(step, x, logs)
            if timed_out:
                problems.insert(0, "wall time exceeded")
            if rc != 0:
                problems.insert(0, "exit code %d" % rc)
            st = "PASS" if not problems else "FAIL"
            status[key] = st
            secs = round(time.time() - t0, 1)
            record["steps"][key] = {"status": st, "exit_code": rc, "launch_mode": mode, "elapsed_s": secs,
                                    "comparisons_equal": compared, "problems": problems}
            print(st, key, "(%d comparisons equal, %.1f s)" % (compared, secs) if not problems else "(" + "; ".join(problems[:3]) + ")",
                  flush=True)
            del running[key]
            progressed = True
        if not progressed:
            time.sleep(0.2)
    counts = {s: sum(1 for k in order if status.get(k) == s) for s in ("PASS", "FAIL", "INCOMPLETE")}
    overall = "FAIL" if counts["FAIL"] else ("INCOMPLETE" if counts["INCOMPLETE"] else "PASS")
    record["scope"] = "complete" if len(order) == len(steps) else "selection only"
    _, faults = reader.integrity()
    if sha(PKG / "SHA256SUMS") != before or faults:
        record["integrity_after"] = faults or ["SHA256SUMS changed"]
        print("INTEGRITY_FAIL after run", record["integrity_after"][:5])
        overall = "FAIL"
    record["counts"], record["overall"] = counts, overall
    (out / "RUN_RECORD.json").write_text(json.dumps(record, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print("Scope:", record["scope"])
    print("RESULT %s: %d PASS, %d FAIL, %d INCOMPLETE of %d steps" % (overall, counts["PASS"], counts["FAIL"],
                                                                     counts["INCOMPLETE"], len(order)))
    sys.exit({"PASS": 0, "FAIL": 1, "INCOMPLETE": 3}[overall])


if __name__ == "__main__":
    main()
