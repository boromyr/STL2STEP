#!/usr/bin/env python3
"""
Regression test: two bodies that touch along an EDGE must stay two solids.

test/seam2cubes.stl is two 10 mm cubes sharing one edge, i.e. 24 triangles with
exactly one edge carrying four faces. Before the fix read_stl() sewed them into
ONE shell (1 solid / 1 shell / BRepCheck NotConnected) and the seams survived
into the STEP, where the shell came back invalid or with free edges.

Run:  python test/seam.py        (exit 0 = ok, 1 = the seam is welded again)
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def load_refit():
    spec = importlib.util.spec_from_file_location("refit_mod", os.path.join(ROOT, "refit.py"))
    mod = importlib.util.module_from_spec(spec)
    sys.modules["refit_mod"] = mod  # dataclasses in refit.py need the module registered
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    r = load_refit()
    stl = os.path.join(HERE, "seam2cubes.stl")
    shape, st = r.read_stl(stl)
    ok = st["solids"] == 2 and st["shells"] == 2 and r.is_valid(shape)
    print(
        f"seam2cubes: solids={st['solids']} shells={st['shells']} faces={st['faces']} "
        f"free_edges={r.count_free_edges(shape)} valid={r.is_valid(shape)} -> "
        + ("ok" if ok else "FAILED (the seam is welded into one shell)")
    )
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
