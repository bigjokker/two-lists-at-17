"""Normalization of module outputs before comparison with data/expected (standard library only).

Every rule is listed here; nothing else is changed. A normalized file is compared byte for byte with its expected copy.
 1. JSON files: parsed, then
    - keys named in DROP_KEYS are removed wherever they occur: the timing fields "seconds", "seconds_values",
      "seconds_buckets" (two elapsed-time totals of the first-level jobs of M8), "started_utc" and "finished_utc"; "own_sha256" (the digest of another output file that itself contains "seconds"); and the console-handle
      fields "GetConsoleWindow", "console_window" and "console_window_zero" (a record of how the program was started; they
      decide nothing);
    - every string, and every dictionary key, that contains the absolute path of the scratch copy is rewritten: the path
      prefix is removed and the remainder is written with forward slashes (relative to the scratch copy);
    - a string that begins with the folder name of the scratch copy followed by a slash (one program records paths
      relative to the parent of that folder) loses that prefix in the same way;
    - the folder name "verify_<UTC timestamp>" written by one program is replaced by "verify_<T>";
    then written back with sorted keys and fixed separators, UTF-8, one trailing newline.
 2. Gzip-compressed text (.gz): decompressed, then the path and folder rules of 1 applied to the text.
 3. Other text files and standard output: the path and folder rules of 1; mask explicit timing fields and terminal elapsed times.
    For the square checker, full.py verifies the displayed digest of CHECK.json against the raw file before masking
    the digest for comparison. CHECK.json has its own normalized comparison. All other displayed digests are retained.
"""
import gzip
import json
import re

DROP_KEYS = frozenset({"seconds", "seconds_values", "seconds_buckets", "started_utc", "finished_utc", "own_sha256",
                       "GetConsoleWindow", "console_window", "console_window_zero"})
TS_DIR = re.compile(r"verify_\d{8}T\d{6}Z")
TIMING = re.compile(r'("(?:[a-z_]*seconds(?:_values|_buckets)?)":\s*)\d+\.\d+(?=[,}])')
ELAPSED = re.compile(r'(?<= )\d+\.\d+(?= ?s[ \t]*$)', re.MULTILINE)


def unique(pairs):
    d = {}
    for k, value in pairs:
        if k in d:
            raise ValueError("duplicate key: " + k)
        d[k] = value
    return d


def times(s):
    return ELAPSED.sub("<T>", TIMING.sub(r"\g<1><T>", s))


def _root_forms(root):
    """The absolute path of the scratch copy in its slash variants (longest first), then its folder name last."""
    r = str(root).rstrip("/\\")
    forms = {r, r.replace("\\", "/"), r.replace("/", "\\")}
    base = r.replace("\\", "/").rsplit("/", 1)[-1]
    return sorted(forms, key=len, reverse=True) + [base]


def norm_string(s, roots):
    base = roots[-1]
    for sep in ("/", "\\"):
        if base and s.startswith(base + sep):
            s = s[len(base) + 1:].replace("\\", "/")
    for form in roots[:-1]:
        while form in s:
            i = s.index(form)
            j = i + len(form)
            rest = s[j:]
            # the remainder of the path up to the next quote, space or end becomes relative with forward slashes
            m = re.match(r"[\\/]?([^\s\"']*)", rest)
            tail = m.group(1).replace("\\", "/") if m else ""
            s = s[:i] + tail + rest[m.end() if m else 0:]
    return TS_DIR.sub("verify_<T>", s)


def norm_obj(o, roots):
    if isinstance(o, dict):
        return unique((norm_string(k, roots), norm_obj(v, roots)) for k, v in o.items() if k not in DROP_KEYS)
    if isinstance(o, list):
        return [norm_obj(v, roots) for v in o]
    if isinstance(o, str):
        return norm_string(o, roots)
    return o


def normalize_bytes(name, data, root):
    """Return the normalized bytes of an output file called `name` (its suffix decides the rule)."""
    roots = _root_forms(root)
    if name.endswith(".json"):
        obj = norm_obj(json.loads(data.decode("utf-8"), object_pairs_hook=unique), roots)
        return (json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False) + "\n").encode("utf-8")
    if name.endswith(".gz"):
        text = gzip.decompress(data).decode("utf-8")
        return norm_string(text, roots).encode("utf-8")
    text = data.decode("utf-8").replace("\r\n", "\n")
    return times(norm_string(text, roots)).encode("utf-8")


def normalize_stdout(text, root):
    roots = _root_forms(root)
    t = norm_string(text.replace("\r\n", "\n"), roots)
    return times(t)


def expected_name(rel):
    """Name under data/expected/<key>/ of an output path (gz files are stored decompressed as text)."""
    rel = TS_DIR.sub("verify_<T>", rel).replace("<T>", "T")
    return rel[:-3] + ".txt" if rel.endswith(".gz") else rel
