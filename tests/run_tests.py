#!/usr/bin/env python3
"""
MCMD regression test runner (Python 3.6+, standard library only).

Runs each case in tests/cases.py in its own scratch directory, then checks:
  * the program exits cleanly and prints no ERROR lines
  * thermo.dat (if any) is well formed and contains only finite numbers
  * deterministic quantities match tests/reference.json (step-0 energies,
    single-point results, optimizer energies, built-structure atom counts)
  * case-specific physics/sanity invariants (energy conservation in NVE,
    constant N in NVT, monotone optimizer energy, ...)

Usage
  python3 tests/run_tests.py                 # quick tier
  python3 tests/run_tests.py --tier full     # everything the binary supports
  python3 tests/run_tests.py -k polar -v     # cases whose name contains "polar"
  python3 tests/run_tests.py -j 4            # run 4 cases in parallel
  python3 tests/run_tests.py --update-reference   # re-record golden values
  python3 tests/run_tests.py --list

Exit status is 0 when nothing FAILed (XFAIL / SKIP / XPASS do not fail the run).
"""
import argparse
import fnmatch
import glob
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
EXAMPLES = os.path.join(REPO, "examples")
REFERENCE = os.path.join(HERE, "reference.json")
sys.path.insert(0, HERE)
from cases import CASES  # noqa: E402

PATH_KEYWORDS = {"input_atoms", "input_atoms_xyz", "input_atoms_pqr"}
THERMO_COLS = ["step", "TotalE", "LinKE", "RotKE", "PE", "RD", "ES", "POL",
               "density", "temp", "pres", "N"]
DEFAULT_RTOL = 1e-6
DEFAULT_ATOL = 1e-6


# =============================================================== run a case
class Result:
    def __init__(self, name):
        self.name = name
        self.status = "PASS"     # PASS FAIL XFAIL XPASS SKIP
        self.messages = []       # (status, text)
        self.metrics = {}
        self.seconds = 0.0
        self.workdir = None
        self.rc = None
        self.stdout = ""


def prepare_input(case, workdir):
    """Copy the example to workdir, apply overrides, absolutize paths."""
    src = os.path.join(EXAMPLES, case["example"])
    for f in os.listdir(src):
        p = os.path.join(src, f)
        if f != "mcmd.inp" and os.path.isfile(p) and not f.startswith("."):
            shutil.copy(p, workdir)
    overrides = {k.lower(): v for k, v in case.get("overrides", {}).items()}
    lines = []
    with open(os.path.join(src, "mcmd.inp")) as fh:
        for line in fh:
            tok = line.split()
            key = tok[0].lower() if tok else ""
            if key in overrides:
                continue
            if key in PATH_KEYWORDS and len(tok) > 1 and not os.path.isabs(tok[1]):
                line = "%s %s\n" % (tok[0], os.path.normpath(os.path.join(src, tok[1])))
            lines.append(line)
    lines.append("\n! ---- overrides applied by tests/run_tests.py ----\n")
    for k, v in overrides.items():
        if v is not None:
            lines.append("%s %s\n" % (k, v))
    with open(os.path.join(workdir, "mcmd.inp"), "w") as fh:
        fh.writelines(lines)


def run_case(name, case, args, reference):
    res = Result(name)
    workdir = tempfile.mkdtemp(prefix=name.replace("/", "__") + "-", dir=args.workdir)
    res.workdir = workdir
    prepare_input(case, workdir)
    t0 = time.time()
    try:
        p = subprocess.run([args.mcmd, "mcmd.inp"], cwd=workdir, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=args.timeout)
        res.rc = p.returncode
        res.stdout = p.stdout.decode("utf-8", "replace")
    except subprocess.TimeoutExpired as e:
        res.rc = "timeout"
        res.stdout = (e.stdout or b"").decode("utf-8", "replace")
    res.seconds = time.time() - t0
    with open(os.path.join(workdir, "stdout.log"), "w") as fh:
        fh.write(res.stdout)

    ctx = Context(res, case, workdir)
    known = case.get("known_issues", {})

    def record(check, ok, msg):
        if ok:
            if args.verbose:
                res.messages.append(("ok", "%s: %s" % (check, msg) if msg else check))
            return
        ki = known.get(check)
        if ki and (not ki.get("stdout_regex") or re.search(ki["stdout_regex"], res.stdout)):
            res.messages.append(("XFAIL", "%s: %s  [known issue: %s]" % (check, msg, ki["reason"])))
        else:
            res.messages.append(("FAIL", "%s: %s" % (check, msg)))

    # Expected-failure cases only check that they do fail.
    if case.get("expect_fail"):
        ok, msg = check_exit_ok(ctx)
        res.status = "XPASS" if ok else "XFAIL"
        res.messages.append((res.status, case["expect_fail"] + ("" if ok else " (%s)" % msg)))
        finish(res, args)
        return res

    # Generic checks, then golden values, then case-specific checks.
    for check in ("exit_ok", "no_error_lines", "thermo_finite"):
        ok, msg = CHECKS[check](ctx)
        record(check, ok, msg)
    if res.rc == "timeout" or (isinstance(res.rc, int) and res.rc not in (0,) and not ctx.thermo):
        pass  # nothing more is meaningful
    else:
        for metric in case.get("golden", []):
            try:
                res.metrics[metric] = ctx.metric(metric)
            except Exception as e:  # missing output -> fail
                record("golden", False, "%s unavailable (%s)" % (metric, e))
        if not args.update_reference:
            ok, msg = compare_golden(name, case, res.metrics, reference)
            if ok is None:
                res.messages.append(("note", msg))
            else:
                record("golden", ok, msg)
        for check, kw in case.get("checks", []):
            try:
                ok, msg = CHECKS[check](ctx, **kw)
            except Exception as e:
                ok, msg = False, "check raised %s: %s" % (type(e).__name__, e)
            record(check, ok, msg)

    statuses = [s for s, _ in res.messages]
    res.status = "FAIL" if "FAIL" in statuses else ("XFAIL" if "XFAIL" in statuses else "PASS")
    finish(res, args)
    return res


def finish(res, args):
    if not args.keep and res.status in ("PASS", "XFAIL", "XPASS"):
        shutil.rmtree(res.workdir, ignore_errors=True)


def compare_golden(name, case, metrics, reference):
    ref = reference.get(name)
    if not case.get("golden"):
        return True, ""
    if ref is None:
        return None, "no reference values recorded (run with --update-reference)"
    rtol = case.get("rtol", DEFAULT_RTOL)
    atol = case.get("atol", DEFAULT_ATOL)
    bad = []
    for k in case["golden"]:
        if k not in ref:
            bad.append("%s: no reference value" % k)
            continue
        if k not in metrics:
            continue  # already reported as unavailable
        a, b = metrics[k], ref[k]
        if not (math.isclose(a, b, rel_tol=rtol, abs_tol=atol)):
            rel = abs(a - b) / max(abs(b), 1e-300)
            bad.append("%s = %.10g, expected %.10g (rel diff %.2e > %.0e)" % (k, a, b, rel, rtol))
    return (not bad), "; ".join(bad) if bad else "%d values match" % len(case["golden"])


# =============================================================== output parsing
class Context:
    def __init__(self, res, case, workdir):
        self.res = res
        self.case = case
        self.dir = workdir
        self.stdout = res.stdout
        self._thermo = None

    @property
    def thermo(self):
        if self._thermo is None:
            self._thermo = []
            path = os.path.join(self.dir, "thermo.dat")
            if os.path.exists(path):
                with open(path) as fh:
                    for line in fh:
                        if line.startswith("#") or not line.strip():
                            continue
                        vals = [float(x) for x in line.split()]
                        self._thermo.append(dict(zip(THERMO_COLS, vals)))
        return self._thermo

    def column(self, col):
        return [row[col] for row in self.thermo]

    def stdout_float(self, regex, which=-1):
        found = re.findall(regex, self.stdout)
        if not found:
            raise ValueError("pattern %r not found in stdout" % regex)
        return float(found[which])

    def opt_energies(self):
        return [float(x) for x in re.findall(r"^Energy =\s+(\S+) kcal/mol", self.stdout, re.M)]

    def metric(self, name):
        kind, _, key = name.partition(".")
        if kind == "thermo0":
            if not self.thermo:
                raise ValueError("thermo.dat has no data rows")
            return self.thermo[0][key]
        if kind == "sp":
            pats = {
                "total_Eh": r"Total Energy\s+=\s+(\S+) Eh",
                "LJ_Eh": r"LJ RD \(.*?\)\s+=\s+(\S+) Eh",
                "ES_Eh": r"^ES\s+=\s+(\S+) Eh",
                "nuc_Eh": r"Nuc\. Repul\.\s+=\s+(\S+) Eh",
                "edisp_Eh": r"Electronic Disp\.\s+=\s+(\S+) Eh",
                "erep_Eh": r"Electronic Repul\.\s+=\s+(\S+) Eh",
                "dipole": r"\(dipole magnitude\)\s+=\s+\{\s+(\S+)",
            }
            return float(re.findall(pats[key], self.stdout, re.M)[-1])
        if kind == "opt":
            e = self.opt_energies()
            if not e:
                raise ValueError("no optimizer energies in stdout")
            return {"E_initial": e[0], "E_final": e[-1], "n_steps": float(len(e) - 1)}[key]
        if kind == "natoms":
            return float(xyz_natoms(os.path.join(self.dir, key)))
        if kind == "count":
            return float(len(glob.glob(os.path.join(self.dir, key))))
        raise KeyError("unknown metric %s" % name)


def xyz_natoms(path):
    with open(path) as fh:
        return int(fh.readline().split()[0])


# =============================================================== checks
# Each check returns (ok: bool, message: str).

def check_exit_ok(ctx):
    rc = ctx.res.rc
    if rc == 0:
        return True, ""
    if rc == "timeout":
        return False, "timed out"
    if isinstance(rc, int) and rc < 0:
        try:
            sig = signal.Signals(-rc).name
        except ValueError:
            sig = str(-rc)
        return False, "killed by signal %s" % sig
    last = [l for l in ctx.stdout.strip().splitlines() if l.strip()][-1:] or [""]
    return False, "exit code %s; last output: %s" % (rc, last[0][:160])


def check_no_error_lines(ctx):
    errs = [l.strip() for l in ctx.stdout.splitlines() if re.match(r"\s*ERROR", l)]
    return (not errs), "; ".join(errs[:3])


def check_thermo_finite(ctx):
    bad = [(r["step"], c) for r in ctx.thermo for c, v in r.items() if not math.isfinite(v)]
    return (not bad), "non-finite values at (step, column): %s" % bad[:5]


def check_thermo_rows(ctx, n):
    got = len(ctx.thermo)
    return got == n, "thermo.dat has %d data rows, expected %d" % (got, n)


def check_column_constant(ctx, col, value=None):
    vals = ctx.column(col)
    if not vals:
        return False, "no thermo rows"
    target = vals[0] if value is None else value
    off = [v for v in vals if v != target]
    return (not off), "%s not constant at %s: saw %s" % (col, target, sorted(set(off))[:5])


def check_column_varies(ctx, col):
    vals = ctx.column(col)
    return len(set(vals)) > 1, "%s never changed (%s)" % (col, vals[:1])


def check_column_decreasing(ctx, col, strict=False):
    """Never increases; strict=True: every row lower than the last.
    Either way the final value must be below the first."""
    vals = ctx.column(col)
    cmp = (lambda a, b: b < a) if strict else (lambda a, b: b <= a)
    ok = len(vals) > 1 and all(cmp(a, b) for a, b in zip(vals, vals[1:])) and vals[-1] < vals[0]
    return ok, "%s not %sdecreasing: %s" % (col, "strictly " if strict else "", vals)


def check_column_positive(ctx, col):
    vals = ctx.column(col)
    return bool(vals) and all(v > 0 for v in vals), "%s has non-positive values: %s" % (col, vals)


def check_column_nonneg_int(ctx, col):
    vals = ctx.column(col)
    bad = [v for v in vals if v < 0 or v != int(v)]
    return (not bad), "%s has invalid values %s" % (col, bad[:5])


def check_zero_energy_when_empty(ctx):
    bad = [(r["step"], r["PE"]) for r in ctx.thermo
           if r["N"] == 0 and abs(r["PE"]) > 1e-9 and not ctx.case.get("frozen_self_energy")]
    return (not bad), "PE != 0 with no movable molecules at (step, PE): %s" % bad[:3]


def check_energy_conserved(ctx, max_rel):
    e = ctx.column("TotalE")
    if len(e) < 2:
        return False, "need at least two thermo rows"
    scale = max(abs(e[0]), 1e-12)
    drift = max(abs(x - e[0]) for x in e) / scale
    return drift <= max_rel, "max |E(t)-E(0)|/|E(0)| = %.3e (limit %.1e)" % (drift, max_rel)


def check_opt_energy_decreases(ctx):
    e = ctx.opt_energies()
    if len(e) < 2:
        return False, "fewer than two optimizer energies printed"
    rises = [(i, a, b) for i, (a, b) in enumerate(zip(e, e[1:])) if b > a + 1e-9]
    ok = not rises and e[-1] < e[0]
    return ok, "energy rose at steps %s" % rises[:3] if rises else "final >= initial"


def check_files(ctx, names):
    missing = [n for n in names if not os.path.isfile(os.path.join(ctx.dir, n))
               or os.path.getsize(os.path.join(ctx.dir, n)) == 0]
    return (not missing), "missing or empty: %s" % missing


def check_file_has(ctx, file, patterns):
    path = os.path.join(ctx.dir, file)
    if not os.path.isfile(path):
        return False, "%s not written" % file
    text = open(path, errors="replace").read()
    missing = [p for p in patterns if p not in text]
    return (not missing), "%s lacks %s" % (file, missing)


def check_stdout_has(ctx, patterns, ignore_case=False):
    text = ctx.stdout.lower() if ignore_case else ctx.stdout
    missing = [p for p in patterns if (p.lower() if ignore_case else p) not in text]
    return (not missing), "stdout lacks %s" % missing


def check_natoms(ctx, file, min=None, equals_pdb_atoms_times=None):
    n = xyz_natoms(os.path.join(ctx.dir, file))
    if min is not None and n < min:
        return False, "%s has %d atoms (< %d)" % (file, n, min)
    if equals_pdb_atoms_times:
        inp = open(os.path.join(ctx.dir, "mcmd.inp")).read()
        pdb = re.search(r"^input_atoms\s+(\S+)", inp, re.M).group(1)
        base = sum(1 for l in open(pdb) if l.startswith(("ATOM", "HETATM")))
        want = base * equals_pdb_atoms_times
        return n == want, "%s has %d atoms, expected %d x %d = %d" % (
            file, n, base, equals_pdb_atoms_times, want)
    return True, ""


def check_xyz_frames(ctx, file, n):
    frames, path = 0, os.path.join(ctx.dir, file)
    with open(path) as fh:
        lines = fh.readlines()
    i = 0
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        frames += 1
        i += int(lines[i].split()[0]) + 2
    return frames == n, "%s has %d frames, expected %d" % (file, frames, n)


def check_fragment_sizes(ctx, allowed):
    files = sorted(glob.glob(os.path.join(ctx.dir, "fragment-*.xyz")))
    if not files:
        return False, "no fragment files written"
    sizes = {os.path.basename(f): xyz_natoms(f) for f in files}
    bad = {f: s for f, s in sizes.items() if s not in allowed}
    return (not bad), "unexpected fragment sizes: %s" % bad


CHECKS = {
    "exit_ok": check_exit_ok,
    "no_error_lines": check_no_error_lines,
    "thermo_finite": check_thermo_finite,
    "thermo_rows": check_thermo_rows,
    "column_constant": check_column_constant,
    "column_varies": check_column_varies,
    "column_decreasing": check_column_decreasing,
    "column_positive": check_column_positive,
    "column_nonneg_int": check_column_nonneg_int,
    "zero_energy_when_empty": check_zero_energy_when_empty,
    "energy_conserved": check_energy_conserved,
    "opt_energy_decreases": check_opt_energy_decreases,
    "files": check_files,
    "file_has": check_file_has,
    "stdout_has": check_stdout_has,
    "natoms": check_natoms,
    "xyz_frames": check_xyz_frames,
    "fragment_sizes": check_fragment_sizes,
}


# =============================================================== features
def probe_features(mcmd, workdir):
    """Which optional features was the binary built with?"""
    feats = set()
    h2o = os.path.join(REPO, "atomfiles", "h2o.xyz")
    for feat, line in (("omp", "omp 1"), ("cuda", "cuda on")):
        d = tempfile.mkdtemp(prefix="probe-", dir=workdir)
        with open(os.path.join(d, "mcmd.inp"), "w") as fh:
            fh.write("mode sp\ninput_atoms_xyz %s\n%s\n" % (h2o, line))
        try:
            p = subprocess.run([mcmd, "mcmd.inp"], cwd=d, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, timeout=30)
            if p.returncode == 0 and b"did not compile" not in p.stdout:
                feats.add(feat)
        except Exception:
            pass
        shutil.rmtree(d, ignore_errors=True)
    return feats


# =============================================================== main
def find_mcmd(explicit):
    for cand in [explicit, os.path.join(REPO, "mcmd"), shutil.which("mcmd")]:
        if cand and os.path.isfile(cand) and os.access(cand, os.X_OK):
            return os.path.abspath(cand)
    sys.exit("mcmd executable not found; build it with `bash src/compile.sh` or pass --mcmd PATH")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mcmd", help="executable to test (default: <repo>/mcmd, then PATH)")
    ap.add_argument("--tier", choices=["quick", "full"], default="quick",
                    help="quick (default) or full (includes slow cases)")
    ap.add_argument("-k", dest="pattern", help="only cases whose name contains this (or matches glob)")
    ap.add_argument("-j", "--jobs", type=int, default=1, help="cases to run in parallel")
    ap.add_argument("-v", "--verbose", action="store_true", help="show passing checks too")
    ap.add_argument("--timeout", type=float, default=600, help="per-case timeout, s (default 600)")
    ap.add_argument("--keep", action="store_true", help="keep scratch directories of passing cases")
    ap.add_argument("--workdir", help="where scratch directories go (default: tests/_work)")
    ap.add_argument("--update-reference", action="store_true",
                    help="record golden values from this run into tests/reference.json")
    ap.add_argument("--list", action="store_true", help="list cases and exit")
    args = ap.parse_args()

    selected = []
    for name, case in CASES.items():
        if args.tier == "quick" and case.get("tier", "quick") != "quick":
            continue
        if args.pattern and args.pattern not in name and not fnmatch.fnmatch(name, args.pattern):
            continue
        selected.append(name)

    if args.list:
        for name in selected:
            c = CASES[name]
            extra = (" requires=" + c["requires"]) if c.get("requires") else ""
            print("%-48s %-5s%s" % (name, c.get("tier", "quick"), extra))
        return 0

    args.mcmd = find_mcmd(args.mcmd)
    args.workdir = os.path.abspath(args.workdir or os.path.join(HERE, "_work"))
    os.makedirs(args.workdir, exist_ok=True)
    reference = {}
    if os.path.exists(REFERENCE):
        with open(REFERENCE) as fh:
            reference = json.load(fh)

    feats = probe_features(args.mcmd, args.workdir)
    print("mcmd: %s   features: %s   tier: %s   cases: %d"
          % (args.mcmd, ", ".join(sorted(feats)) or "serial", args.tier, len(selected)))
    print("-" * 78)

    results, todo = [], []
    for name in selected:
        req = CASES[name].get("requires")
        if req and req not in feats:
            r = Result(name)
            r.status = "SKIP"
            r.messages.append(("SKIP", "binary not built with %s" % req))
            results.append(r)
            report(r, args)
        else:
            todo.append(name)

    t_start = time.time()
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futures = [pool.submit(run_case, n, CASES[n], args, reference) for n in todo]
        for fut in futures:
            r = fut.result()
            results.append(r)
            report(r, args)

    if args.update_reference:
        for r in results:
            if r.metrics and r.status != "FAIL":
                reference[r.name] = {k: r.metrics[k] for k in sorted(r.metrics)}
            elif r.status == "FAIL":
                print("  (not recording reference for failed case %s)" % r.name)
        with open(REFERENCE, "w") as fh:
            json.dump(dict(sorted(reference.items())), fh, indent=2)
            fh.write("\n")
        print("reference values written to %s" % os.path.relpath(REFERENCE))

    counts = {}
    for r in results:
        counts[r.status] = counts.get(r.status, 0) + 1
    print("-" * 78)
    print("  ".join("%s: %d" % (k, counts.get(k, 0)) for k in ("PASS", "FAIL", "XFAIL", "XPASS", "SKIP"))
          + "   (%.1f s)" % (time.time() - t_start))
    if counts.get("FAIL"):
        print("Scratch directories of failed cases kept under %s" % os.path.relpath(args.workdir))
    return 1 if counts.get("FAIL") else 0


COLORS = {"PASS": "32", "FAIL": "31", "XFAIL": "33", "XPASS": "35", "SKIP": "36"}


def report(r, args):
    tag = r.status
    if sys.stdout.isatty():
        tag = "\033[%sm%s\033[0m" % (COLORS.get(r.status, "0"), r.status)
    print("%-5s %-48s %6.1fs" % (tag, r.name, r.seconds) + (" " * 0))
    for status, msg in r.messages:
        if status in ("FAIL", "XFAIL", "XPASS", "SKIP", "note") or args.verbose:
            print("        [%s] %s" % (status, msg))
    if r.status == "FAIL" and r.workdir:
        print("        workdir: %s" % r.workdir)
    sys.stdout.flush()


if __name__ == "__main__":
    sys.exit(main())
