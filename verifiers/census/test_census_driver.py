#!/usr/bin/env python3
"""Regression tests for run_census_full.sh: complete small runs and forced errors.

nauty is not needed.  A small stand-in for geng prints graphs from a file, namely the
connected quartic graphs with 10 and 11 vertices in data/quartic_10_11.g6 (certified
by the labelled count inside the driver).

 1. n = 10 and n = 11 succeed.  At n = 11 five cases need the retry with two lifts.
 2. An enumerator that fails, or prints nothing, or omits or repeats a graph, makes
    the driver fail.
 3. A run at n = 16 on the six exceptional graphs alone keeps their eight open cases
    in the residual list, matches them with the rational laws, and still fails,
    because the graph count is wrong.
 4. The retry generator emits nothing for these eight cases; the accounting of the
    driver keeps them.  Two requested cases of one graph are both accepted.
 5. A missing graph header, a missing residual case, a changed residual case and a
    changed target of a stored law are detected.
Needs bash and a C++17 compiler.  Standard library only.
"""
import copy
import json
import os
import shutil
import stat
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from tsp43lib import need
import check_census_run
import verify_fractional_laws

HERE = os.path.dirname(os.path.abspath(__file__))
DRIVER = os.path.join(HERE, "run_census_full.sh")


def read(name):
    with open(os.path.join(HERE, name)) as fh:
        return fh.read().splitlines()


def fake_geng(tmp, name, graphs, status=0):
    """Prints the graphs whose position is k modulo P for the argument k/P."""
    path = os.path.join(tmp, name)
    with open(path + ".g6", "w") as fh:
        fh.write("".join(g + "\n" for g in graphs))
    with open(path, "w") as fh:
        fh.write("#!/usr/bin/env bash\nset -e\npart=${@: -1}\n"
                 "awk -v k=\"${part%%/*}\" -v P=\"${part##*/}\" 'NR %% P == k' '%s.g6'\nexit %d\n" % (path, status))
    os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR)
    return path


def run(geng, n, pieces, cwd=HERE):
    env = dict(os.environ, TMPDIR=os.path.dirname(geng), PYTHON=sys.executable)
    p = subprocess.run(["bash", os.path.join(cwd, "run_census_full.sh"), geng, str(n), str(pieces)], env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode, p.stdout


def fails(f, *args):
    try:
        f(*args)
    except ValueError:
        return True
    return False


def tools(tmp):
    """The retry generator and the checker, run by hand on chosen cases."""
    exe = {}
    for f in ("generate_two_lift", "generate_certificates", "check_certificates"):
        exe[f] = os.path.join(tmp, f)
        subprocess.run([os.environ.get("CXX", "c++"), "-O2", "-std=c++17", "-o", exe[f],
                        os.path.join(HERE, f + ".cpp")], check=True)

    def go(name, args, text):
        return subprocess.run([exe[name]] + args, input=text, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                              universal_newlines=True, check=True).stdout
    P = lambda x: os.path.join(tmp, x)
    open8 = read("n16_exceptional_cases.txt")
    need(go("generate_two_lift", ["1", P("f8")], "\n".join(open8) + "\n") == "", "no certificate for the eight cases")
    with open(P("f8")) as fh:
        need(sorted(fh.read().splitlines()) == sorted(open8), "the eight cases are only in the failure file")
    # one graph with eleven vertices, two requested cases
    g = [x for x in read("data/quartic_10_11.g6") if x[0] == "J"][-1]
    ask = ["%s 0 Z0" % g, "%s 0 Z1" % g]       # two lifts are possible for thirds laws only (parity)
    cert = go("generate_two_lift", ["1", P("f2")], "\n".join(ask) + "\n")
    go("check_certificates", ["ZT", P("u2"), "1", P("a2")], cert)
    with open(P("a2")) as fh:
        need(sorted(fh.read().splitlines()) == sorted(ask), "both requested cases are accepted")
    with open(P("u2")) as fh:
        need(set(ask) <= set(fh.read().splitlines()), "the other block lists each of them as uncovered")
    # a stream in which one graph header is deleted
    two = [x for x in read("data/quartic_10_11.g6") if x[0] == "I"][-2:]
    text = go("generate_certificates", ["1", "ZT", P("f3")], "\n".join(two) + "\n").splitlines()
    heads = [i for i, x in enumerate(text) if x.startswith("G ")]
    need(len(heads) == 2, "two graphs")
    cut = "\n".join(text[:heads[1]]) + "\n"
    tap = subprocess.run([sys.executable, "-I", os.path.join(HERE, "stream_tap.py"), P("h"), P("s")],
                         input=cut.encode(), stdout=subprocess.PIPE, check=True).stdout
    with open(P("h")) as fh:
        need(tap == cut.encode() and fh.read().splitlines() == two[:1], "headers differ from the atom list")


def residual_tests(tmp):
    rows = read("n16_exceptional_cases.txt")
    check_census_run.check_residual(16, rows)
    need(fails(check_census_run.check_residual, 16, rows[1:]), "missing residual case")
    need(fails(check_census_run.check_residual, 16, rows + rows[:1]), "repeated residual case")
    moved = rows[0].rsplit(" ", 1)[0] + " Z1"
    need(fails(check_census_run.check_residual, 16, [moved] + rows[1:]), "changed residual case")
    need(fails(check_census_run.check_residual, 14, rows), "open cases at n = 14")
    # change one target of a stored law, keeping the number of targets
    g = verify_fractional_laws.load("laws_n16_exceptions.json")[0]
    bad = copy.deepcopy(g)
    w, J, D = bad["laws"][0]["law"][0]
    bad["laws"][0]["law"][0] = [w, sorted(set(J) ^ set(D)) if D else J[1:], []]
    need(json.dumps(bad) != json.dumps(g) and fails(verify_fractional_laws.cases, bad), "changed law")


def main():
    ten = [g for g in read("data/quartic_10_11.g6") if g[0] == "I"]
    eleven = [g for g in read("data/quartic_10_11.g6") if g[0] == "J"]
    six = sorted({x.split()[0] for x in read("n16_exceptional_cases.txt")})
    tmp = tempfile.mkdtemp()
    try:
        jobs = [  # name, graphs, status of geng, n, pieces, must succeed, text that must appear
            ("ok10", ten, 0, 10, 3, True, "CENSUS n = 10 COMPLETE"),
            ("ok11", eleven, 0, 11, 1, True, "5 more after two lifts, 0 residual"),
            ("status", ten, 1, 10, 1, False, "CENSUS FAILED"),
            ("empty", [], 0, 10, 1, False, "CENSUS FAILED"),
            ("omit", ten[1:], 0, 10, 1, False, "CENSUS FAILED"),
            ("repeat", ten + ten[:1], 0, 10, 1, False, "CENSUS FAILED"),
            ("swap", ten[1:] + ten[1:2], 0, 10, 1, False, "CENSUS FAILED"),
            ("six", six, 0, 16, 1, False, "residual: 8 cases, all closed by verified rational laws")]

        def one(job):
            name, graphs, status, n, pieces, good, text = job
            sub = os.path.join(tmp, name)
            os.mkdir(sub)
            code, out = run(fake_geng(sub, "geng", graphs, status), n, pieces)
            need((code == 0) == good and text in out and good == ("COMPLETE" in out), "%s: exit %d\n%s" % (name, code, out))
            return name
        with ThreadPoolExecutor(4) as ex:
            done = list(ex.map(one, jobs))
        print("driver: %s behave as they should" % ", ".join(done))
        tools(tmp)
        print("retry generator, checker and stream tap: open cases stay open, headers are compared")
        residual_tests(tmp)
        print("residual list: missing, repeated and changed cases and a changed law are rejected")
    finally:
        shutil.rmtree(tmp)
    print("RESULT: ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
