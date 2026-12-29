"""Run each check in a clean copy, grouping related checks for the summary."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from time import monotonic

ROOT = Path(__file__).resolve().parent
PY = [sys.executable, "-E", "-s", "-B"]
CXX = [os.environ.get("CXX", "c++"), "-O3", "-std=c++17"]
MODE = sys.argv[1] if len(sys.argv) > 1 else "default"
FAST = MODE == "--fast"
FULL = MODE == "--full"
jobs = []


def add(label, folder, *steps):
    jobs.append((label, folder, steps))


def py(*args):
    return PY + list(args)


def build(name, *flags):
    return CXX + list(flags) + [name + ".cpp", "-o", name]


def run(job):
    label, directory, steps = job
    start = monotonic()
    cwd = work / directory
    try:
        for args in steps:
            if callable(args):
                args(cwd)
                continue
            p = subprocess.run(args, cwd=cwd, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, text=True)
            if p.returncode:
                raise RuntimeError(f"{' '.join(args)} exited {p.returncode}\n{p.stdout[-4000:]}")
            if os.environ.get("VERBOSE"):
                print(f"\n[{label}]\n{p.stdout}", flush=True)
    except Exception as exc:
        return label, monotonic() - start, str(exc) or type(exc).__name__
    return label, monotonic() - start, None


def check_named(cwd):
    exe = ["./check_certificates", "ZT", "residual", "0"]
    result = subprocess.run(exe, input=(cwd / "extra.cert").read_bytes(),
                            cwd=cwd, check=True, stdout=subprocess.PIPE)
    assert b"cases_covered 315 uncovered 0" in result.stdout, result.stdout
    assert not (cwd / "residual").read_bytes()
    bad = subprocess.run(exe, input=b"G " + b"A"*256 + b"\n", cwd=cwd,
                         stdout=subprocess.PIPE)
    assert bad.returncode == 1 and b"graph6 length" in bad.stdout


def chain_laws(cwd):
    src = Path(os.environ["CHAIN_STREAMS"]).resolve()
    streams = []
    for line in (cwd / "STREAMS.sha256").read_text().splitlines():
        digest, name = line.split()
        path = src / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Wrong digest for {name}")
        streams.append(str(path))
    out = subprocess.check_output(py("verify_class8.py", "quot12.txt", "types.json",
                                     "class8.txt", "0", "1", *streams), cwd=cwd, text=True)
    assert "laws verified 2400913" in out and "230133" in out, out
    print(out, flush=True)


def star_check(filename, leaves, transfers):
    def replay(cwd):
        output = subprocess.check_output(py(filename), cwd=cwd, text=True)
        rows = [row.split() for row in output.splitlines() if row.startswith("CERTIFIED (")]
        assert len(rows) == 30
        assert sum(int(row[-4]) for row in rows) == leaves
        assert sum(int(row[-1]) for row in rows) == transfers
        if filename == "strong.py":
            saved = (cwd / "star.log").read_text().splitlines()
            assert sorted(line.split() for line in saved if line.startswith("CERTIFIED (")) == sorted(rows)
        if os.environ.get("VERBOSE"):
            print(output, flush=True)
    return replay


def star_shards(cwd):
    with ThreadPoolExecutor(4) as pool:
        texts = pool.map(lambda i: subprocess.check_output(py("star.py", str(i)), cwd=cwd, text=True), range(4))
        rows = [r.split() for t in texts for r in t.splitlines() if r.startswith("CERTIFIED (")]
    assert (len(rows), sum(int(r[-4]) for r in rows), sum(int(r[-1]) for r in rows)) == (30, 347, 22572)


def suite():
    if FULL:
        add("Star 8917/4000", "rounding/star3", star_check("strong.py", 552, 32905))
        add("Version 1 star 222911/100000", "rounding/star2", star_check("star.py", 905, 41375))
        add("Independent T census", "interface", *[py("b1_census.py", ".", str(i)) for i in range(10)])
        if os.environ.get("CHAIN_STREAMS"):
            add("Archived chain laws", "chains", chain_laws)

    if not FAST:
        add("Census companion (16 scripts)", "census", ["bash", "run_all.sh"])

        add("Star 4479/2000", "rounding/star4", star_shards)
        add("Star 4479/2000, second program", "rounding/star4", py("check_star.py"))
        add("Star 11/5", "rounding/star1", py("star.py", "220", "100"))
        add("Cycle word enumeration", "rounding", build("words"), py("verify.py"))
        add("Condition T (10 shards)", "interface", *[py("verify.py", str(i)) for i in range(10)])
        add("300 vertices, quotient and flows", "obstructions/cell120", py("cell120.py"), py("lam10.py", "C2"))
        add("Rings and base cases", "polygons", py("verify_ring.py"))
        add("Additional interface examples", "interface", py("verify_large.py"))
        add("Conditional sampler", "rounding", py("conditional.py"))
        add("Hamilton divisions", "interface", py("check_divisions.py"))
        add("Chain and gluing examples", "interface", py("chain_check.py"), py("glue_test.py"), py("glue_test.py", "mixed"))
        add("992 vertices, stable cuts", "obstructions/bridges", py("cuts.py"))
        add("Structural examples", "obstructions", py("check_structures.py", "pole.json"))
        add("K5 separation and triangles", "interface", build("enum"), py("k5_simple_farkas.py"), py("thmN_check.py"))
        add("Star row identities", "rounding/star3", py("row.py"), py("../star1/rowproof.py"))
        add("Automaton cross-check", "polygons", build("b1_ring"), ["./b1_ring"])
        add("Raw module wirings", "polygons", py("b2_modules.py", "."))
        add("Markov tail", "rounding", py("tail.py"))
    else:
        add("Census laws", "census", py("verify_fractional_laws.py"))
    add("Rounding arithmetic", "rounding", py("check_v3.py"))
    add("Words, series and archive", "rounding", py("exact.py"))
    add("Link game", "rounding", py("games.py"))
    add("Named graphs and input bounds", "census", build("check_certificates", "-DNMAX=26"), check_named, py("extra.py"))
    add("K5 laws", "interface", py("check_k5.py", "check", "k5_laws.json"))
    add("Chain nodes and constants", "chains", py("nodes.py"), py("constants8.py"))
    add("Polygon modules", "polygons", py("verify_modules.py"))
    add("Star matching witnesses", "polygons", py("obstruction.py", "--check"))
    add("300 vertices, two laws", "obstructions/cell120", py("verify_certs.py"))
    add("992 vertices, eight matchings", "obstructions/bridges", py("ring.py"))

if __name__ == "__main__":
    if not __debug__ or sys.version_info < (3, 9):
        sys.exit("Use Python 3.9 or newer, with assertions enabled.")
    start = monotonic()
    suite()
    failed = []
    workers = int(os.environ.get("VERIFY_JOBS", min(5, os.cpu_count() or 2)))
    with tempfile.TemporaryDirectory(prefix="tsp-") as tmp:
        work = Path(tmp) / "verifiers"
        shutil.copytree(ROOT, work)
        print(f"{'Check':38} {'Result':6}  Seconds", flush=True)
        print("-"*55, flush=True)
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for future in as_completed([pool.submit(run, job) for job in jobs]):
                name, elapsed, error = future.result()
                print(f"{name:38} {'FAIL' if error else 'PASS':6}  {elapsed:7.1f}", flush=True)
                if error:
                    failed.append((name, error))
    for name, error in failed:
        print(f"\n{name}\n{error}", file=sys.stderr)
    print(f"\n{len(jobs)-len(failed)}/{len(jobs)} groups passed in {monotonic()-start:.1f}s")
    if not FULL:
        print("Use --full for the two earlier star certificates and the independent interface census.")
    print("Census stream digests are compared with records. Large streams are not regenerated.")
    if not (FULL and os.environ.get("CHAIN_STREAMS")):
        print("Chain nodes only. Set CHAIN_STREAMS and use --full to replay the external laws.")
    sys.exit(bool(failed))
