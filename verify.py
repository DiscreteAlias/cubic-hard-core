#!/usr/bin/env python3
"""Restore the evidence in a clean directory, verify it and run selected checks."""
import argparse
import hashlib
import lzma
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
GATES = ("gates.sh", "separation/check.sh", "wide/check.sh")
PROFILES = ("even.sh", "trident.sh", "fork.sh")


def check_coverage(dest):
    """Check disjoint arithmetic in both coordinate systems from the mixed pair on."""
    records = (
        "pair/proof/reconcile.log",
        "second/proof/reconcile.log",
        "trident/proof/reconcile21.log",
        "fork/proof/reconcile51.log",
    )
    totals = {"classes": 143_903_323_352_205, "labels": 6_906_510_908_600_732}
    previous = {"classes": 113_174_403_168_359, "labels": 5_431_696_788_928_162}
    for record in records:
        lines = (dest / record).read_text(encoding="utf-8").splitlines()
        for unit, total in totals.items():
            row, = [line for line in lines if line.startswith(unit + " ")]
            words = row.split()[1:]
            data = {k: int(v) for k, v in zip(words[::2], words[1::2], strict=True)
                    if k != "percent"}
            isolated = data.get("isolation", 0) + data.get("further_isolated", 0)
            gain = data["full"] - data["prior_or_forced"] - data["further_zero"] - isolated
            assert gain == data["gain"], (record, unit, "gain")
            assert previous[unit] + gain == data["covered"], (record, unit, "covered")
            assert data["covered"] + data["remaining"] == data["of"] == total
            previous[unit] = data["covered"]
    assert previous == {"classes": 126_210_747_426_541, "labels": 6_057_388_467_432_166}
    print("PASS consecutive coverage totals for classes and labelled comparisons", flush=True)


def restore(dest):
    """Use only checked-in relative paths. Never merge with an existing directory."""
    shutil.copytree(ROOT / "checks", dest)
    for source in sorted((ROOT / "tables").rglob("*.xz")):
        target = dest / source.relative_to(ROOT / "tables").with_suffix("")
        target.parent.mkdir(parents=True, exist_ok=True)
        with lzma.open(source, "rb") as reader, target.open("xb") as writer:
            shutil.copyfileobj(reader, writer)
    expected = {}
    for line in (dest / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        if name in expected:
            raise ValueError(f"duplicate manifest entry for {name}")
        expected[name] = digest
    actual = {
        p.relative_to(dest).as_posix()
        for p in dest.rglob("*") if p.is_file() and p != dest / "SHA256SUMS"
    }
    if set(expected) != actual:
        raise ValueError(f"unexpected or missing files: {sorted(actual ^ set(expected))}")
    for name, digest in expected.items():
        with (dest / name).open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != digest:
                raise ValueError(f"SHA-256 mismatch for {name}")
    print(f"PASS {len(actual)} checksums in the restored tree", flush=True)
    check_coverage(dest)


def check_endpoints(tmp):
    """Compare an opposite-parity transfer to both finite certificates."""
    root = ROOT / "radii"
    exe = tmp / "crosscheck"
    subprocess.run(["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", "-ftrapv",
                    root / "crosscheck.cpp", "-lgmpxx", "-lgmp", "-o", exe], check=True)
    rows = subprocess.check_output([exe], cwd=tmp, text=True).splitlines()
    fresh = [tuple(map(int, row.split())) for row in rows]
    five = (root / "five" / "expected.txt").read_text().splitlines()
    six = (root / "six" / "counts.txt").read_text().splitlines()
    first = [tuple(map(int, re.findall(r"\d+", line))) for line in five
             if line.startswith(("B3 (", "B4 ("))]
    second = [tuple(map(int, line.split()[1:])) for line in six if line.startswith("p ")]
    assert [r for r, _, _ in fresh] == [3, 4, 5]
    assert fresh[:2] == first and fresh[1:] == second, "opposite-parity count mismatch"
    print("PASS independent occupied and total counts for B3, B4 and B5", flush=True)


def verify_radii(tmp):
    """Rebuild the independent-set transfers without using the saved tables."""
    root = ROOT / "radii"
    for tag, source, record in (
        ("five", "verify_r5.cpp", "expected.txt"),
        ("six", "data.cpp", "counts.txt"),
        ("six", "local.cpp", "result.txt"),
        ("six", "verify_r6_inner.cpp", "verify_r6_inner.out"),
        ("six", "verify_r6_nonfull.cpp", "verify_r6_nonfull.out"),
        ("six", "screen.cpp", "remaining.txt"),
        ("six", "baseline.cpp", "baseline.txt"),
        ("six", "anchor_counts.cpp", "anchor_counts.txt"),
        ("six", "exterior.cpp", "exterior.txt"),
        ("six", "mixed.cpp", "mixed.out"),
    ):
        src = root / tag / source
        exe = tmp / src.stem
        print("Rebuilding", src.relative_to(ROOT), flush=True)
        libs = ["-lgmpxx", "-lgmp"] if tag == "six" else []
        flags = [] if source == "anchor_counts.cpp" else ["-ftrapv"]
        subprocess.run(["g++", "-O3", "-std=c++17", "-Wall", "-Wextra",
                        *flags, src, "-o", exe, *libs], check=True)
        inputs = None
        args = [exe]
        here = src.parent
        if source == "anchor_counts.cpp":
            # Use the checks' sibling modules, never an ambient PYTHONPATH.
            py = [sys.executable, "-E", "-s", "-B", here / "anchors.py"]
            args = [*py, exe]
        elif source == "exterior.cpp":
            inputs = (here / "anchor.txt").read_bytes()
        elif source == "mixed.cpp":
            args += [here / "anchor.txt", here / "exterior.txt"]
        result = subprocess.check_output(args, cwd=tmp, input=inputs)
        if result != (here / record).read_bytes():
            raise ValueError(f"regenerated output disagrees with {tag}/{record}")
        if source == "anchor_counts.cpp":
            if subprocess.check_output(py, cwd=tmp) != (here / "anchor.txt").read_bytes():
                raise ValueError("regenerated anchor inequalities disagree")
            print("PASS 30 anchors with 942 fourth-shell site orbits", flush=True)
        elif source == "mixed.cpp":
            print(result.decode().splitlines()[-1], flush=True)
        elif record.endswith(".out") or source in ("local.cpp", "verify_r5.cpp"):
            print(result.decode(), end="", flush=True)
    subprocess.run([sys.executable, "-I", "-B", root / "six" / "verify.py"],
                   cwd=tmp, check=True)
    check_endpoints(tmp)
    print("PASS radii", flush=True)


def run(mode, dest):
    env = dict(os.environ, LC_ALL="C", PYTHONDONTWRITEBYTECODE="1")
    for key in ("PYTHONOPTIMIZE", "PYTHONPATH", "WORK", "CHECK4", "SAVE_BLOCK", "MIXED_RAM"):
        env.pop(key, None)

    def check(*args):
        print("+", *args, flush=True)
        subprocess.run(args, cwd=dest, env=env, check=True)

    if mode in ("quick", "all", "recount"):
        for script in GATES:
            check("bash", script, *(["recount"] if mode == "recount" else []))
    if mode in ("quick", "recount"):
        for example in sorted(dest.glob("Lunars-Cubic-*-Arithmetic.py")):
            check(sys.executable, "-B", example.name)
    if mode in ("profiles", "all"):
        for script in PROFILES:
            check("bash", script, "short")
    print(f"PASS {mode}", flush=True)


def verify_consistency():
    """Small exact replays and proof controls. Large searches have separate commands."""
    base = ROOT / "consistency"
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", LC_ALL="C", MODE="quick")
    env.pop("PYTHONOPTIMIZE", None)
    env.pop("PYTHONPATH", None)
    env.setdefault("OMP_NUM_THREADS", "2")

    def check(*args):
        subprocess.run(args, cwd=base, env=env, check=True)

    check("bash", "three/replay.sh", ROOT)
    check(sys.executable, "-B", "three/reviews/finite/check.py")
    check(sys.executable, "-B", "three/reviews/gap/height.py")
    check(sys.executable, "-B", "three/reviews/gap/bounds.py")
    check("bash", "four/replay.sh", "quick")
    check("bash", "aggregate/replay.sh", "quick")
    check("bash", "physical/replay.sh")
    check("bash", "travel/replay.sh", "graph")
    check("bash", ROOT / "mixing" / "extension" / "replay.sh", "quick")
    print("PASS consistency controls", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", nargs="?", default="quick",
                        choices=["quick", "profiles", "all", "recount", "radii", "endpoints", "mixing", "consistency", "extract"])
    parser.add_argument("destination", nargs="?", type=Path, help="new directory for extract")
    args = parser.parse_args()
    if sys.version_info < (3, 11) or not __debug__:
        parser.error("use Python 3.11 or later with assertions enabled")
    if args.mode == "extract":
        if args.destination is None or args.destination.exists():
            parser.error("extract requires a new destination path")
        dest = args.destination.resolve()
        if any(dest.is_relative_to(ROOT / name) for name in ("checks", "tables")):
            parser.error("choose a destination outside checks/ and tables/")
        restore(dest)
        print("Ready:", dest)
    elif args.destination is not None:
        parser.error("a destination is only valid with extract")
    else:
        if args.mode in ("consistency", "all"):
            verify_consistency()
            if args.mode == "consistency":
                return
        with tempfile.TemporaryDirectory(prefix="cubic-hard-core-") as tmp:
            if args.mode == "endpoints":
                check_endpoints(Path(tmp))
                return
            if args.mode in ("mixing", "all"):
                env = dict(os.environ, LC_ALL="C")
                for name in ("GRAPH_DIR", "CERT_DIR"):
                    env.pop(name, None)
                subprocess.run(["bash", ROOT / "mixing" / "replay.sh"],
                               cwd=tmp, env=env, check=True)
                print("PASS mixing", flush=True)
                if args.mode == "mixing":
                    return
            if args.mode in ("radii", "all"):
                verify_radii(Path(tmp))
            if args.mode == "radii":
                return
            dest = Path(tmp) / "checks"
            restore(dest)
            run(args.mode, dest)


if __name__ == "__main__":
    main()
