#!/usr/bin/env python3
"""
Compare two MCMD executables on the regression cases with a FIXED random seed.

MCMD seeds drand48() from time(NULL). This script preloads a tiny shared
library that makes time() return a constant (Linux / glibc only), so both
binaries see the same random number stream and their whole trajectories can
be compared, not just the step-0 values that run_tests.py checks.

Use it when refactoring: a pure cleanup should give IDENTICAL output; a change
that reorders floating-point arithmetic gives CLOSE output for a while, until
Monte Carlo accept/reject decisions or MD chaos make trajectories diverge.

Usage
  python3 tests/compare_builds.py --base /path/to/old/mcmd --new ./mcmd
  python3 tests/compare_builds.py --base old --new new --tier full -k md -j 4

Output per case
  IDENTICAL   every output file matches byte for byte (timing lines excluded)
  CLOSE       numbers differ by at most --rtol (default 1e-9) relative
  DIVERGED    same at the start, different later: reports where and how much
  DIFFERENT   differs at the first data row, or files missing
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from cases import CASES  # noqa: E402
from run_tests import prepare_input, probe_features  # noqa: E402

SHIM_SRC = r"""
#include <time.h>
time_t time(time_t *t) { time_t v = 1700000000; if (t) *t = v; return v; }
"""
# stdout lines that legitimately differ between runs/binaries
VOLATILE = re.compile(r"(started on|sec/step|wall time|Time elapsed|ETA|model name|"
                      r"memory available|Efficiency|^\S+$|checkpoint|took )", re.I)
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?|nan|inf", re.I)


def build_shim(workdir):
    src = os.path.join(workdir, "fixtime.c")
    lib = os.path.join(workdir, "fixtime.so")
    with open(src, "w") as fh:
        fh.write(SHIM_SRC)
    cc = shutil.which("cc") or shutil.which("gcc")
    if not cc:
        sys.exit("a C compiler (cc/gcc) is needed to build the fixed-time shim")
    subprocess.check_call([cc, "-shared", "-fPIC", "-O2", "-o", lib, src])
    return lib


def run(binary, case, workdir, shim, timeout):
    os.makedirs(workdir)
    prepare_input(case, workdir)
    env = dict(os.environ, LD_PRELOAD=shim)
    try:
        p = subprocess.run([binary, "mcmd.inp"], cwd=workdir, env=env, timeout=timeout,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        out, rc = p.stdout.decode("utf-8", "replace"), p.returncode
    except subprocess.TimeoutExpired:
        out, rc = "", "timeout"
    with open(os.path.join(workdir, "stdout.log"), "w") as fh:
        fh.write(out)
    return rc


def file_lines(path, name):
    with open(path, errors="replace") as fh:
        lines = fh.read().splitlines()
    if name == "stdout.log":
        lines = [l for l in lines if not VOLATILE.search(l) and "mcmd" not in l.lower()]
    elif name.endswith(".pdb"):
        lines = [l for l in lines if not l.startswith("REMARK")]
    return lines


def compare_lines(a, b, rtol):
    """Return (status, max_rel, first_diff_line_no)."""
    if a == b:
        return "IDENTICAL", 0.0, None
    worst, first = 0.0, None
    n = min(len(a), len(b))
    for i in range(n):
        if a[i] == b[i]:
            continue
        na, nb = NUM.findall(a[i]), NUM.findall(b[i])
        if len(na) != len(nb) or NUM.sub("#", a[i]) != NUM.sub("#", b[i]):
            first = i if first is None else first
            worst = float("inf")
            continue
        for x, y in zip(na, nb):
            x, y = float(x), float(y)
            if x != y:
                rel = abs(x - y) / max(abs(x), abs(y), 1e-300)
                if rel > rtol and first is None:
                    first = i
                worst = max(worst, rel)
    if len(a) != len(b):
        first = n if first is None else first
        worst = float("inf")
    if first is None:
        return "CLOSE", worst, None
    return ("DIFFERENT" if first <= 1 else "DIVERGED"), worst, first


def compare_case(name, args, shim, root):
    case = CASES[name]
    dirs = {}
    rcs = {}
    for tag, binary in (("base", args.base), ("new", args.new)):
        dirs[tag] = os.path.join(root, name.replace("/", "__"), tag)
        rcs[tag] = run(binary, case, dirs[tag], shim, args.timeout)
    notes = []
    if rcs["base"] != rcs["new"]:
        notes.append("exit codes differ: base=%s new=%s" % (rcs["base"], rcs["new"]))
    files = sorted(set(os.listdir(dirs["base"])) | set(os.listdir(dirs["new"])))
    status_rank = {"IDENTICAL": 0, "CLOSE": 1, "DIVERGED": 2, "DIFFERENT": 3}
    overall = "IDENTICAL" if not notes else "DIFFERENT"
    for f in files:
        if f == "mcmd.inp" or f.endswith(".bak"):
            continue
        pa, pb = os.path.join(dirs["base"], f), os.path.join(dirs["new"], f)
        if not (os.path.isfile(pa) and os.path.isfile(pb)):
            notes.append("%s only in %s" % (f, "base" if os.path.isfile(pa) else "new"))
            overall = "DIFFERENT"
            continue
        st, worst, line = compare_lines(file_lines(pa, f), file_lines(pb, f), args.rtol)
        if st != "IDENTICAL":
            where = "" if line is None else " from line %d" % (line + 1)
            notes.append("%s: %s, max rel diff %.2e%s" % (f, st, worst, where))
        if status_rank[st] > status_rank[overall]:
            overall = st
    if not args.keep:
        shutil.rmtree(os.path.join(root, name.replace("/", "__")), ignore_errors=True)
    return name, overall, notes


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", required=True, help="reference executable")
    ap.add_argument("--new", required=True, help="executable under test")
    ap.add_argument("--tier", choices=["quick", "full"], default="quick")
    ap.add_argument("-k", dest="pattern", help="only cases whose name contains this")
    ap.add_argument("-j", "--jobs", type=int, default=1)
    ap.add_argument("--rtol", type=float, default=1e-9, help="tolerance for CLOSE (default 1e-9)")
    ap.add_argument("--timeout", type=float, default=900)
    ap.add_argument("--keep", action="store_true", help="keep run directories")
    ap.add_argument("-v", "--verbose", action="store_true", help="list differing files for every case")
    args = ap.parse_args()
    if not sys.platform.startswith("linux"):
        sys.exit("compare_builds.py needs LD_PRELOAD (Linux/glibc)")
    args.base, args.new = os.path.abspath(args.base), os.path.abspath(args.new)

    root = tempfile.mkdtemp(prefix="compare-", dir=os.path.join(HERE, "_work")
                            if os.path.isdir(os.path.join(HERE, "_work")) else None)
    shim = build_shim(root)
    feats = probe_features(args.base, root) & probe_features(args.new, root)
    names = [n for n, c in CASES.items()
             if (args.tier == "full" or c.get("tier", "quick") == "quick")
             and (not args.pattern or args.pattern in n)
             and not c.get("expect_fail")
             and (not c.get("requires") or c["requires"] in feats)]
    print("base: %s\nnew:  %s\ncases: %d (fixed seed)\n%s" % (args.base, args.new, len(names), "-" * 78))
    counts = {}
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        for name, st, notes in pool.map(lambda n: compare_case(n, args, shim, root), names):
            counts[st] = counts.get(st, 0) + 1
            print("%-10s %s" % (st, name))
            if st != "IDENTICAL" or args.verbose:
                for n in notes:
                    print("           %s" % n)
            sys.stdout.flush()
    print("-" * 78)
    print("  ".join("%s: %d" % (k, counts.get(k, 0)) for k in ("IDENTICAL", "CLOSE", "DIVERGED", "DIFFERENT")))
    if not args.keep:
        shutil.rmtree(root, ignore_errors=True)
    return 1 if counts.get("DIFFERENT") else 0


if __name__ == "__main__":
    sys.exit(main())
