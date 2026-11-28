"""
Mixed-noise copies of a test mesh: Gaussian noise on the vertices of one
half of the part only (x above the median), the other half left exact.

    python tools/mkmix.py test/test10.stl [-o DIR]

writes DIR/test10_m5.stl (sigma 5e-4 mm) and DIR/test10_m20.stl (2e-3 mm),
DIR by default the temp folder's refit-mixed. The seed is fixed (12345):
the same mesh gives the same copies byte for byte, so the measures taken on
them (zone tolerance, long-facet checks - .operator specs) can be repeated.
"""
import argparse
import os
import sys
import tempfile

import numpy as np

REC = np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")])
LEVELS = (("m5", 5e-4), ("m20", 2e-3))
SEED = 12345


def read(path: str) -> np.ndarray:
    """Triangles (n, 3, 3) of a binary or ASCII STL."""
    b = open(path, "rb").read()
    n = int(np.frombuffer(b[80:84], "<u4")[0]) if len(b) >= 84 else -1
    if len(b) == 84 + 50 * n:
        return np.frombuffer(b[84:], REC)["v"].astype(np.float64)
    vs = [list(map(float, ln.split()[1:4])) for ln in b.decode("ascii", "replace").splitlines() if ln.strip().startswith("vertex")]
    return np.array(vs, float).reshape(-1, 3, 3)


def write(path: str, tri: np.ndarray) -> None:
    """Binary STL, normals from the float32 vertices."""
    tri = tri.astype(np.float32)
    nrm = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]).astype(np.float64)
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-30)
    r = np.zeros(len(tri), REC)
    r["v"] = tri
    r["n"] = nrm
    with open(path, "wb") as f:
        f.write(b"tolmatrix".ljust(80, b" "))
        f.write(np.uint32(len(tri)).tobytes())
        f.write(r.tobytes())


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("meshes", nargs="+")
    ap.add_argument("-o", "--out", default=os.path.join(tempfile.gettempdir(), "refit-mixed"))
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    for p in a.meshes:
        U, inv = np.unique(read(p).reshape(-1, 3), axis=0, return_inverse=True)
        half = U[:, 0] > np.median(U[:, 0])
        stem = os.path.splitext(os.path.basename(p))[0]
        for tag, s in LEVELS:
            rng = np.random.default_rng(SEED)
            W = U + rng.normal(0.0, s, U.shape) * half[:, None]
            q = os.path.join(a.out, f"{stem}_{tag}.stl")
            write(q, W[inv.ravel()].reshape(-1, 3, 3))
            print(q)
    return 0


if __name__ == "__main__":
    sys.exit(main())
