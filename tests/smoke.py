#!/usr/bin/env python3
"""Smoke test for refit.py — the smallest thing that would have caught the
regressions found in the 2026-11 audit.

For each fixture: run the CLI, require exit 0, require a STEP file, then read the
STEP back with OCP and require (a) at least one solid, (b) BRepCheck validity,
(c) a face count inside a generous band around the recorded value.

Usage:
    python tests/smoke.py            # all fixtures
    python tests/smoke.py test0      # one fixture by name
    python tests/smoke.py --list

Exit code 0 = all passed, 1 = a fixture failed, 2 = harness could not run.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
REFIT = ROOT / "refit.py"

# name -> (file, expected faces, tolerance band, timeout s)
# Bands are wide on purpose: the point is "did the pipeline still produce a
# closed, valid solid of roughly the right complexity", not bit-exact output.
FIXTURES = {
    "test0": ("test/test0.stl", 72, 0.25, 300),
    "test1": ("test/test1.stl", 196, 0.25, 300),
    "test13": ("test/test13.stl", 65, 0.30, 600),
}


def step_stats(path: Path) -> tuple[int, int, bool]:
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_Reader
    from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer

    def count(shape, kind) -> int:
        e = TopExp_Explorer(shape, kind)
        n = 0
        while e.More():
            n += 1
            e.Next()
        return n

    r = STEPControl_Reader()
    if r.ReadFile(str(path)) != IFSelect_RetDone:
        raise RuntimeError(f"cannot read {path}")
    r.TransferRoots()
    s = r.OneShape()
    return count(s, TopAbs_SOLID), count(s, TopAbs_FACE), BRepCheck_Analyzer(s).IsValid()


def run_one(name: str) -> bool:
    rel, want_faces, band, timeout = FIXTURES[name]
    src = ROOT / rel
    if not src.exists():
        print(f"FAIL {name}: fixture missing ({rel})")
        return False
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / f"{name}.step"
        cmd = [sys.executable, str(REFIT), str(src), "-o", str(out),
               "-j", "4", "--pcurves", "--validate"]
        t0 = time.time()
        try:
            p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            print(f"FAIL {name}: timeout after {timeout}s")
            return False
        dt = time.time() - t0
        if p.returncode != 0:
            tail = (p.stderr or p.stdout).strip().splitlines()[-3:]
            print(f"FAIL {name}: exit {p.returncode} after {dt:.0f}s :: {' | '.join(tail)}")
            return False
        if not out.exists() or out.stat().st_size < 1024:
            print(f"FAIL {name}: no STEP written (exit 0, {dt:.0f}s)")
            return False
        solids, faces, valid = step_stats(out)
        lo, hi = want_faces * (1 - band), want_faces * (1 + band)
        ok = solids >= 1 and valid and lo <= faces <= hi
        print(f"{'PASS' if ok else 'FAIL'} {name}: {faces} faces (want {want_faces} "
              f"±{band:.0%}), {solids} solid(s), valid={valid}, {dt:.0f}s")
        return ok


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="*", help="fixture names (default: all)")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    if a.list:
        for k, v in FIXTURES.items():
            print(f"{k:8s} {v[0]:20s} ~{v[1]} faces")
        return 0
    names = a.names or list(FIXTURES)
    unknown = [n for n in names if n not in FIXTURES]
    if unknown:
        print(f"unknown fixture(s): {', '.join(unknown)}")
        return 2
    results = [run_one(n) for n in names]
    print(f"\n{sum(results)}/{len(results)} passed")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
