"""Replay every published certificate offline, in the order of results.txt."""

import gzip
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction

from certify_grid import verify as verify_cycle
from fine_dual import verify as verify_sparse_dual

ROOT = Path(__file__).resolve().parent


def heading(label):
    print("\n" + label, flush=True)


def run(*args):
    subprocess.run([str(x) for x in args], cwd=ROOT, check=True)


def python(script, *args):
    run(sys.executable, "-B", script, *args)


def compile_checker(directory, name, *, gmp=False):
    binary = directory / name
    libraries = ["-lgmpxx", "-lgmp"] if gmp else []
    run("g++", "-std=c++17", "-O3", "-ftrapv", name + ".cpp", *libraries, "-o", binary)
    return binary


def verify_all(directory):
    heading("One facility on the continuous circle, all populations")
    bernstein = compile_checker(directory, "bernstein_rank", gmp=True)
    for slots, rank, numerator, denominator in ((15, 7, 11, 8), (9, 5, 6891, 5000)):
        run(bernstein, slots, rank, numerator, denominator)
        python(
            "bernstein_bound.py",
            f"{numerator}/{denominator}",
            "--slots",
            slots,
            "--rank",
            rank,
        )
    run(compile_checker(directory, "sample_certificate"), 90, 9)
    python("verify_sample.py")

    heading("Fixed populations on the continuous circle")
    for script in ("rank_attribution.py", "exact_rank_ratio.py", "rank_optimal.py"):
        python(script)

    heading("Unrestricted finite-cycle primal and dual certificates")
    for m in (8, 12, 16, 24):
        for n in (4, 5, 6):
            lower, upper = verify_cycle(
                ROOT / "certificates" / f"C{m}_n{n}.json.gz", expected_shape=(m, n)
            )
            assert lower == upper

    heading("Fine-mesh dual certificates applying to the continuous circle")
    with gzip.open(ROOT / "fine_certificates/C122_n4.json.gz", "rt") as handle:
        certificate = json.load(handle)
    assert certificate["m"] == 122 and len(certificate["profiles"][0]) == 4
    lower = verify_sparse_dual(certificate)
    assert lower == Fraction(21784962455, 19999999792)
    assert lower > Fraction(108915743224029465417038484545972587, 10**35)

    heading("Two facilities on the continuous circle, Global Pair")
    sp = compile_checker(directory, "pair_sp")
    for n in (3, 4, 5, 6):
        run(sp, n)
    welfare = compile_checker(directory, "pair_ratio", gmp=True)
    for n, numerator, denominator in ((4, 2, 1), (5, 9, 4), (6, 12, 5)):
        assert Fraction(numerator, denominator) == Fraction(3 * (n - 2), n - 1)
        run(welfare, n, numerator, denominator)
    python("pair_ratio.py", 4, 2)
    python("pair_ratio.py", 5, "9/4")

    heading("Two facilities on finite cycles, Global Pair")
    python("two_facility.py")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Verification requires enabled Python assertions.")
    os.environ.pop("PYTHONOPTIMIZE", None)
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(prefix="circle-verification-") as directory:
        verify_all(Path(directory))
