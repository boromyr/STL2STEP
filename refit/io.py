# 3. I/O
# =============================================================================


# Mesh pre-check / repair settings (set by main from the command line).
from refit import *  # noqa: F401,F403
MESH_REPAIR = True  # repair the defects that would break the conversion
NEEDLE = 1.1e-7  # sine of a triangle's second corner under which MakeShapeOnMesh drops it (measured: 1e-7, at any size)
TOUCH_GAP = 1e-4  # touching bodies: a gap between them up to this many diagonals of the mesh is none (_weld)
MESH_CLOSE_HOLES = 10  # close holes up to this many boundary edges (0 = none)
# The input mesh's chord sag, measured on its exact regions by the first
# curved phase (_measure_mesh_sag); None until then, or with too few of them.
MESH_SAG: Optional[float] = None
# Whether the arcs smooth the zigzag seams between faces that agree (snap_arcs,
# _seam_curve); --no-seams turns it off.
SEAMS = not os.environ.get("REFIT_NO_SEAMS")  # (the environment: the worker processes read it too)
# Edge tolerance ceilings an extruded band's strips may sag off its surface
# (Segmenter._extrusion_bands); the hints of refit/contours.py get two too.
SWEEP_CEILINGS = float(os.environ.get("REFIT_SWEEP_CEILINGS", "2.0"))
EXTRUDE_EXACT_R = float(os.environ.get("REFIT_EXTRUDE_EXACT_R", "3.0"))
# and how the chords' sag goes with the radius (_measure_mesh_turn): (sag
# per mm of radius or None, largest radius seen, [(radius, sag)] of the
# exact regions), or None.
MESH_TURN = None
# Significant digits of an ASCII STL's coordinates, when coarser than the
# float32 of a binary one (OpenSCAD writes six: 21.4919): None otherwise.
MESH_DIGITS: Optional[int] = None
# How far off the surface it came from a vertex is (one standard deviation)
# where that is more than float32: the file rounded its coordinates to a few
# decimals (_decimal_grid), or has noise (analyze_mesh's roughness). 0.0 for an
# exact mesh. The known faces are recognized by it (_known_prim), and the edge
# ceilings don't grow with a tolerance raised by it (edge_ceiling).
MESH_ERR = float(os.environ.get("REFIT_MESH_ERR", "0") or 0.0)  # (the environment: the worker processes read it too)
# ⚠️ THE LENGTHS WRITTEN IN THIS FILE ARE MILLIMETRES, OF PARTS 30-300 mm ACROSS,
# and an STL has no unit. test0 in metres came out in 315 faces, 48 of the
# CAD's 82: the last Phase A's 0.005 was 5 mm of it. A part whose diagonal is
# out of UNIT_DIAG is worked on UNIT times its size - a power of two, exact in
# float32 - and written back at its own. Only main() asks for it (UNIT_AUTO):
# the tools read a mesh as it is.
UNIT, UNIT_AUTO = float(os.environ.get("REFIT_UNIT", "1") or 1.0), False
UNIT_DIAG = (20.0, 1000.0)
# What the mesh says of itself before anything is fitted (analyze_mesh, set
# by read_stl), and what that makes of the automatic tolerances: a factor on
# the one the size alone gives (auto_tol).
MESH_INFO: Optional[dict] = None
try:
    TOL_FACTOR = float(os.environ.get("REFIT_TOL_FACTOR", "1") or 1.0)  # (the environment: the worker processes read it too)
except ValueError:
    TOL_FACTOR = 1.0


# --arc-tol default, as a multiple of the fit tolerance (see the Arcs phase)
ARC_TOL_FACTOR = 2.0


def size_tol(diag: float) -> float:
    """
    The vertex-surface tolerance the size alone gives: 1e-5 of the diagonal,
    what a CAD kernel holds its own faces to at that size - and no less than
    0.2 microns on a part in millimetres, but never more than 1e-4 of the
    diagonal (the same file in metres or inches is the same part: an
    absolute floor would be a thousandth of it).
    """
    return max(min(2e-4, 1e-4 * diag), 1e-5 * diag)


def edge_ceiling(tol: float, diag: float) -> float:
    """
    The default edge tolerance ceiling (--max-edge-tol): 20 tolerances, and no
    less than 2e-4 of the diagonal.
    ⚠️ FIVE WHERE THE MESH'S ERROR RAISED THE TOLERANCE: what the ceiling leaves
    room for is the chords' sag, which noise doesn't deepen. At 20, test10
    rounded to 0.01 mm (tolerance 0.012) took sheets standing 0.72 mm off it.
    """
    return max((5.0 if MESH_ERR > 0.0 else 20.0) * tol, 2e-4 * diag)


def auto_tol(diag: float) -> float:
    """The automatic vertex-surface tolerance: size_tol, as the mesh's own analysis corrects it (mesh_tolerance)."""
    return size_tol(diag) * TOL_FACTOR


def analyze_mesh(P, T, eps: Optional[float] = None) -> Optional[dict]:
    """
    ⚠️ THE MESH BEFORE ANYTHING IS FITTED: what its tolerances can be asked.
    P vertices (n x 3), T triangles (m x 3 indices). Returns
      diag   : the bounding box's diagonal;
      eps    : how far a vertex can be off a surface it is exactly on
               (coord_eps: float32, or an ASCII file's digits);
      edge   : the median side of its triangles (the density);
      flat   : the share of its smooth area (facets within 30 degrees of
               each other) where a facet's far vertex is within 2 eps of the
               plane of the one next to it: the faces a CAD mesh has cut
               flat, 35-80% of the test parts, none of a mesh with noise;
      rough  : how far that vertex stands off that plane over the flattest
               quarter of the smooth area: zero on a CAD mesh (its flat
               share is more than a quarter), 0.6 times the noise of a
               noisy one.
    None with nothing to measure.
    """
    P = np.asarray(P, dtype=float)
    T = np.asarray(T, dtype=np.int64)
    if len(P) < 4 or len(T) < 4:
        return None
    diag = float(np.linalg.norm(P.max(axis=0) - P.min(axis=0)))
    if not diag > 0.0:
        return None
    if eps is None:
        eps = coord_eps(float(np.abs(P).max()))
    N = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
    ar = np.linalg.norm(N, axis=1)
    ok = ar > 0.0
    N[ok] /= ar[ok, None]
    E = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    opp = np.concatenate([T[:, 2], T[:, 0], T[:, 1]])
    fi = np.tile(np.arange(len(T)), 3)
    el = np.linalg.norm(P[E[:, 0]] - P[E[:, 1]], axis=1)
    info = dict(diag=diag, eps=float(eps), edge=float(np.median(el)), triangles=int(len(T)), flat=1.0, rough=0.0)
    key = np.sort(E, axis=1)
    k = key[:, 0] * len(P) + key[:, 1]
    o = np.argsort(k, kind="stable")
    same = np.nonzero(k[o][1:] == k[o][:-1])[0]
    a, b = o[same], o[same + 1]
    m = ok[fi[a]] & ok[fi[b]]
    a, b = a[m], b[m]
    if not len(a):
        return info
    fa, fb = fi[a], fi[b]
    smooth = np.einsum("ij,ij->i", N[fa], N[fb]) > math.cos(math.radians(30.0))
    if not smooth.any():
        return info
    off = np.abs(np.einsum("ij,ij->i", P[opp[b]] - P[key[a, 0]], N[fa]))[smooth]
    w = (ar[fa] + ar[fb])[smooth]
    info["flat"] = float(w[off <= 2.0 * eps].sum() / max(float(w.sum()), 1e-300))
    info["rough"] = _flattest_quarter(off, w)
    # ⚠️ THE NOISE OF A PART OF THE MESH (matrix of 28/11/2026). The
    # flattest quarter is a clean quarter as soon as a quarter of the part
    # is clean: test10 with noise on half of it read rough 0 and got the
    # size's tolerance (382 faces, 110/142 CAD faces 1:1; 3x gives 245 and
    # 127). A zone - a box a fifth of the diagonal wide - is noisy when its
    # facets have almost no exactly flat neighbor (under 5% of its area: a
    # CAD mesh's zones have 0.7% of their area so on test13 and 0 on the
    # other 18 parts, a noisy one 60-100%). With at least 15% of the area in
    # such zones the roughness is read there only.
    sm_idx = np.nonzero(smooth)[0]
    zf = _noisy_zones(P, T, ar, fa[sm_idx], fb[sm_idx], off <= 2.0 * eps, diag)
    if zf is not None:
        noisy, frac = zf
        info["noisy"] = frac
        if frac >= NOISY_ZONE_MIN:
            sel = noisy[fa[sm_idx]] & noisy[fb[sm_idx]]
            if sel.any():
                info["rough"] = _flattest_quarter(off[sel], w[sel])
    return info


# share of the area in noisy zones above which the roughness is read in them
NOISY_ZONE_MIN = 0.15
CRUMB_TRIS = 12  # Segmenter._adopt_crumbs: a group of this many facets at most goes to the neighbour whose surface holds it


def _flattest_quarter(off, w) -> float:
    """off at a quarter of the weight w, from the smallest."""
    oo = np.argsort(off)
    cw = np.cumsum(w[oo])
    return float(off[oo][min(int(np.searchsorted(cw, 0.25 * cw[-1])), len(off) - 1)])


def _noisy_zones(P, T, ar, fa, fb, exact, diag):
    """
    Per facet, whether its zone is noisy: under 5% of the area within a
    tenth of the diagonal has an exactly flat smooth neighbor (fa, fb the
    smooth pairs, exact which of them are within 2 eps). Summed on a grid
    of 1/40 of the diagonal and box-filtered 9 cells wide. Returns (mask,
    share of the area) or None.
    """
    try:
        from scipy.ndimage import uniform_filter
    except Exception:
        return None
    C = P[T].mean(axis=1)
    h = 0.1 * diag / 4.0
    G = np.floor((C - C.min(axis=0)) / h).astype(np.int64)
    dims = tuple(int(x) for x in G.max(axis=0) + 1)
    fl = np.zeros(len(T))
    np.add.at(fl, fa[exact], ar[fa[exact]])
    np.add.at(fl, fb[exact], ar[fb[exact]])
    fl = np.minimum(fl, ar)
    A = np.zeros(dims)
    F = np.zeros(dims)
    np.add.at(A, tuple(G.T), ar)
    np.add.at(F, tuple(G.T), fl)
    share = (uniform_filter(F, size=9, mode="constant") / np.maximum(uniform_filter(A, size=9, mode="constant"), 1e-300))[tuple(G.T)]
    noisy = share < 0.05
    return noisy, float(ar[noisy].sum() / max(float(ar.sum()), 1e-300))


def mesh_tolerance(info: dict) -> Tuple[float, str]:
    """
    ⚠️ THE TOLERANCE IS THE MESH'S, NOT ONLY THE BOX'S. The size gives what
    a clean CAD mesh is asked (size_tol: on the 19 test parts nothing below
    changes it, and twice as much was tried on all of them - half the faces
    on test15's sculpted top, test8 invalid, 25 circles fewer on test16).
    The mesh corrects it where the size is wrong about it:
      roughness : vertices that are off the surface they came from (a scan,
                  a remeshed or decimated part) can't be held to less than
                  that: 5 times analyze_mesh's rough (3-4 times the noise),
                  within 5 times the size's - a sculpted part with no flat
                  face reads as rough too, and it is not;
      density   : no more than an eighth of the median side: a tolerance
                  near the facets' own size fits anything to anything (a
                  big part in very small triangles);
      grid      : no less than 4 times what the coordinates round to (a
                  small part far from the origin, an ASCII file with few
                  digits, coordinates cut to 2-3 decimals): below that the
                  vertices of an exact face are not on it.
    Returns (tolerance, which of them set it).
    """
    tol, why = size_tol(info["diag"]), "size"
    r = min(5.0 * info["rough"], 5.0 * tol)
    if r > tol:
        tol, why = r, "roughness"
    if info["edge"] > 0.0 and tol > info["edge"] / 8.0:
        tol, why = info["edge"] / 8.0, "density"
    if tol < 4.0 * info["eps"]:
        tol, why = 4.0 * info["eps"], "coordinate grid"
    return tol, why


def coord_eps(m: float) -> float:
    """
    How far a vertex can be from a surface it is EXACTLY on, at
    coordinates up to m in size: a few roundings of float32 (an STL stores
    float32: 1e-6 at 20 mm, 1.5e-5 at 160 mm), or of the decimal digits an
    ASCII STL was written with. ⚠️ OpenSCAD writes six significant digits:
    test17's r 21.5 wall corners land up to 5e-5 off the circle, eight
    times the float32 step, and "exact" found 16 of its 125 vertices where
    121 are - no consensus, the wall's radius left at the least squares'
    21.502.
    """
    e = max(1e-6, 2.5 * 2.0**-24 * m)
    if MESH_DIGITS is not None and m > 0:
        e = max(e, 0.75 * UNIT * 10.0 ** (math.floor(math.log10(m / UNIT)) + 1 - MESH_DIGITS))
    return e


def _decimal_grid(P) -> float:
    """
    The step (0.1 ... 1e-5) of the decimal grid the vertices lie on, 0.0 when
    it is no coarser than float32 tells.
    ⚠️ A BINARY STL CAN BE ROUNDED TOO, by a program that writes 2-3 decimals:
    its curved faces are off by that much and its flat ones along the axes
    still exact, so analyze_mesh reads no roughness - test10 cut to 0.001 mm
    kept the size's tolerance, and its cylinders came out B-splines (108 of 142
    CAD faces right, 134 told of it). At most 31% of the vertices of the 27
    test meshes lie on a grid coarser than float32, all of a rounded one's.
    """
    m = float(np.abs(P).max()) if len(P) else 0.0
    fe = 2.0**-23 * m
    for k in range(1, 6):
        s = 10.0**-k
        if s <= 8.0 * fe:
            break
        if (np.abs(P - np.round(P / s) * s) <= fe).all(axis=1).mean() > 0.99:
            return s
    return 0.0


def _unit_for(diag: float) -> float:
    """the power of two that brings a diagonal out of UNIT_DIAG back into it; 1.0 for one inside"""
    lo, hi = UNIT_DIAG
    if not diag > 0.0 or lo <= diag <= hi:
        return 1.0
    return 2.0 ** (math.ceil(math.log2(lo / diag)) if diag < lo else -math.ceil(math.log2(diag / hi)))


def _scaled(shape, k: float):
    """the shape k times larger, about the origin"""
    if k == 1.0:
        return shape
    t = _m("gp").gp_Trsf()
    t.SetScale(gp_Pnt(0.0, 0.0, 0.0), k)
    return _BRepBuilderAPI.BRepBuilderAPI_Transform(shape, t, True).Shape()


def _hint_units(groups, k: float) -> list:
    """the groups of a hints file (load_hints) k times larger"""
    if k == 1.0:
        return groups
    out = []
    for g in groups:
        g = dict(g)
        g["points"] = (np.asarray(g.get("points", []), float) * k).tolist()
        if g.get("areas"):
            g["areas"] = (np.asarray(g["areas"], float) * k * k).tolist()
        if isinstance(g.get("surface"), dict):
            g["surface"] = {n: (np.asarray(v, float) * k).tolist() if n in ("center", "r0", "r1") else v for n, v in g["surface"].items()}
        out.append(g)
    return out


def _ascii_digits(path: str) -> Optional[int]:
    """Significant digits of an ASCII STL's vertex coordinates (the most
    any of the first few thousand uses), if six or fewer; None for a binary
    file or a finer one."""
    try:
        with open(path, "rb") as fh:
            head = fh.read(1 << 20)
        if not head.lstrip().lower().startswith(b"solid") or b"vertex" not in head[:4096]:
            return None
        txt = head.decode("ascii")
    except Exception:
        return None
    best = 0
    for line in txt.splitlines()[:20000]:
        w = line.split()
        if len(w) != 4 or w[0] != "vertex":
            continue
        for x in w[1:]:
            m = x.lower().split("e")[0].lstrip("+-").replace(".", "").lstrip("0")
            best = max(best, len(m))
    return best if 0 < best <= 6 else None


def _tri_arrays(tri):
    """Poly_Triangulation -> (points n x 3, triangles m x 3, 0-based)."""
    n, m = tri.NbNodes(), tri.NbTriangles()
    P = np.array([[q.X(), q.Y(), q.Z()] for q in (tri.Node(i) for i in range(1, n + 1))], dtype=float).reshape(-1, 3)
    T = (np.array([tri.Triangle(i).Get() for i in range(1, m + 1)], dtype=np.int64) - 1).reshape(-1, 3)
    return P, T


def _tri_from_arrays(P, T):
    out = Poly_Triangulation(len(P), len(T), False)
    for i, q in enumerate(P):
        out.SetNode(i + 1, gp_Pnt(float(q[0]), float(q[1]), float(q[2])))
    for i, (a, b, c) in enumerate(T):
        out.SetTriangle(i + 1, Poly_Triangle(int(a) + 1, int(b) + 1, int(c) + 1))
    return out


def _needles(P, T):
    """Triangles with three DISTINCT but collinear vertices."""
    A, B, C = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    cr = np.linalg.norm(np.cross(B - A, C - A), axis=1)
    L2 = np.max(np.stack([((B - A) ** 2).sum(1), ((C - B) ** 2).sum(1), ((A - C) ** 2).sum(1)], 1), axis=1)
    distinct = (T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 0] != T[:, 2])
    # (or not quite, but MakeShapeOnMesh drops them just the same: shovel4 had three, 1e-8 to 1e-7 mm high)
    d1 = np.linalg.norm(B - A, axis=1) * np.linalg.norm(C - B, axis=1)
    return np.nonzero(distinct & ((cr <= 1e-12 * np.maximum(L2, 1e-300)) | (cr <= NEEDLE * d1)))[0]


def _flip_needles(P, T):
    """
    Triangles with three DISTINCT but collinear vertices, flipped away.
    Returns (triangles, how many were flipped).

    ⚠️ MakeShapeOnMesh DROPS A ZERO-AREA TRIANGLE WITHOUT A WORD, and a
    closed mesh gets a three-edge crack: test12 (54k triangles, closed,
    every edge shared by two) came out with 3 free edges from one triangle
    whose third vertex sits ON its long side (a T-junction the exporter
    closed with a flat triangle). Dropping it isn't the answer (MeshLab's
    "remove null faces" does exactly that and leaves the crack); keeping it
    can't be done (no plane). The classic fix: with C on segment AB and
    ABD the triangle across AB, the pair (ABC, BAD) becomes (BCD, CAD). Same
    surface, same triangle count, every edge still shared by two faces,
    orientation carried over from BAD.
    """
    bad = _needles(P, T)
    if not len(bad):
        return T, 0
    T = T.tolist()
    owner = defaultdict(list)  # directed edge -> triangles
    for t, (a, b, c) in enumerate(T):
        for e in ((a, b), (b, c), (c, a)):
            owner[e].append(t)
    flipped = 0
    for t in bad:
        a, b, c = T[t]
        # the middle vertex is the one opposite the longest side
        sides = [((a, b), c), ((b, c), a), ((c, a), b)]
        (x, y), mid = max(sides, key=lambda s: float(((P[s[0][0]] - P[s[0][1]]) ** 2).sum()))
        nbr = [u for u in owner.get((y, x), []) if u != t]
        if len(nbr) != 1:
            continue
        u = nbr[0]
        d = [v for v in T[u] if v not in (x, y)]
        if len(d) != 1 or d[0] == mid:
            continue
        d = d[0]
        # u traverses y -> x -> d; split it at mid on y->x
        for e in ((x, y), (y, mid), (mid, x)):
            owner[e].remove(t)
        uu = T[u]
        for e in ((uu[0], uu[1]), (uu[1], uu[2]), (uu[2], uu[0])):
            owner[e].remove(u)
        T[t] = [y, mid, d]
        T[u] = [mid, x, d]
        for tt in (t, u):
            p, q, r = T[tt]
            for e in ((p, q), (q, r), (r, p)):
                owner[e].append(tt)
        flipped += 1
    return np.array(T, dtype=np.int64).reshape(-1, 3), flipped


def _open_edges(T) -> int:
    """Directed edges with no opposite twin: a crack or a hole's rim."""
    E = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    k = E[:, 0] * (int(T.max()) + 1) + E[:, 1]
    r = E[:, 1] * (int(T.max()) + 1) + E[:, 0]
    return int((~np.isin(k, r)).sum())


def _cancel_folds(T):
    """
    Triangles folded onto their own reverse (same three vertices, opposite
    winding, joined across a side nobody else has), both removed: the sides
    left match each other. Returns (T, triangles removed).
    ⚠️ ONE OF THE TWO IS A HOLE. Fusion's STL of test20 has two such pairs, a
    fold 0.01 mm wide; "duplicates removed" kept one of each and left four
    free edges, from there to the STEP file. Two bodies touching on a
    triangle are the same pair too, but every side of theirs is shared by
    the bodies' other triangles: those stay.
    """
    n0 = len(T)
    while len(T):
        _, inv, cnt = np.unique(np.sort(T, axis=1), axis=0, return_inverse=True, return_counts=True)
        inv = np.asarray(inv).ravel()
        dup = np.flatnonzero(cnt[inv] == 2)
        if not len(dup):
            break
        E = np.sort(T[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
        _, ie, ce = np.unique(E, axis=0, return_inverse=True, return_counts=True)
        uses = ce[np.asarray(ie).ravel()].reshape(-1, 3)
        dup = dup[np.argsort(inv[dup], kind="stable")].reshape(-1, 2)
        sides = lambda t: {(int(t[0]), int(t[1])), (int(t[1]), int(t[2])), (int(t[2]), int(t[0]))}
        gone = [k for i, j in dup if (uses[i] == 2).any() and not (sides(T[i]) & sides(T[j])) for k in (i, j)]
        if not gone:
            break
        T = np.delete(T, gone, axis=0)
    return T, n0 - len(T)


def _touching(T) -> bool:
    """An edge with four triangles or more: bodies that touch."""
    E = np.sort(T[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
    return bool(len(T)) and bool((np.unique(E, axis=0, return_counts=True)[1] >= 4).any())


def _touch_gap(P, T) -> float:
    """How far apart two touching bodies may be: TOUCH_GAP diagonals, never past the mesh's shortest side."""
    E = T[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    short = float(np.linalg.norm(P[E[:, 1]] - P[E[:, 0]], axis=1).min())
    return max(coord_eps(float(np.abs(P).max())), min(TOUCH_GAP * float(np.linalg.norm(np.ptp(P, axis=0))), 0.99 * short))


def _weld(P, T):
    """
    In a mesh of touching bodies (any other stays as it is), vertices a rounding apart made one, then those nearer
    than TOUCH_GAP diagonals: (P, T, vertices gone). shovel4 has 23 pairs 1e-6 mm apart, the walls between its ribs
    touching along half their rim, and a few at 0.015, the corners of its borders: a void that thick in the solid.
    SketchUp itself takes two points within 0.025 mm for one. Never two ends of a side, nor farther than the shortest
    side is long: details that fine are the part's (test20 has sides of 2e-5).
    """
    if not _touching(T):
        return P, T, 0
    from scipy.spatial import cKDTree

    n, gone = len(P), 0
    for wide in (False, True):
        gap = _touch_gap(P, T) if wide else coord_eps(float(np.abs(P).max()))
        E = np.sort(T[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
        ids = np.unique(T)
        q = np.sort(ids[cKDTree(P[ids]).query_pairs(gap, output_type="ndarray")], axis=1)
        q = q[~np.isin(q[:, 0] * n + q[:, 1], E[:, 0] * n + E[:, 1])]
        to = np.arange(n)
        for a, b in q[np.lexsort((q[:, 1], q[:, 0]))].tolist():
            to[to == to[b]] = to[a]
        T = to[T]
        # (a triangle with two corners now one: the sides left are each other's reverse)
        T = T[(T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 2] != T[:, 0])]
        gone += int((to != np.arange(n)).sum())
    return P, T, gone


def _split_sides(T, split):
    """The triangles (lists) with a directed side in split fanned from the opposite corner to its vertices, one side each."""
    new = []
    for t in T:
        a, b, c = t
        for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
            if (x, y) in split:
                ch = [x] + split[(x, y)] + [y]
                new.extend([p, q, z] for p, q in zip(ch[:-1], ch[1:]))
                break
        else:
            new.append(t)
    return new


def _match_touching(P, T):
    """
    In a mesh of touching bodies, every side with a vertex on it split there, both its triangles: (triangles, sides split).
    ⚠️ THE TWO SIDES OF A WALL NEEDN'T HAVE THE SAME VERTICES. The rim of shovel4's blade is one rectangle 90 mm long
    against eleven strips: no side in common, the wall between them stayed in the solid (570 mm2 of them), and the
    faces lying on it, merged, were invalid: 7,433 faces after Phase A where 4,051 are. No vertex moves.
    """
    if not _touching(T):
        return T, 0
    from scipy.spatial import cKDTree

    n, T0, total = len(P), T, 0
    eps = coord_eps(float(np.abs(P).max()))
    seen = np.zeros(0, np.int64)
    for _ in range(20):
        E = np.unique(np.sort(T[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1), axis=0)
        key = E[:, 0] * n + E[:, 1]
        E = E[~np.isin(key, seen)]
        seen = key
        # (a side of a triangle no higher than the tolerance is left alone: its own third corner lies on it)
        V = P[T]
        cr = np.linalg.norm(np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), axis=1)
        low = np.concatenate([np.sort(T[cr <= 2.0 * eps * np.linalg.norm(V[:, b] - V[:, a], axis=1)][:, [a, b]], axis=1) for a, b in ((0, 1), (1, 2), (2, 0))])
        E = E[~np.isin(E[:, 0] * n + E[:, 1], low[:, 0] * n + low[:, 1])]
        ids = np.unique(T)
        tree, on = cKDTree(P[ids]), []
        for k in range(0, len(E), 2000):
            e = E[k : k + 2000]
            A, D = P[e[:, 0]], P[e[:, 1]] - P[e[:, 0]]
            L = np.linalg.norm(D, axis=1)
            near = tree.query_ball_point(A + 0.5 * D, 0.5 * L)
            i = np.repeat(np.arange(len(e)), [len(c) for c in near])
            v = ids[np.concatenate([np.asarray(c, int) for c in near])]
            w = P[v] - A[i]
            t = np.einsum("ij,ij->i", w, D[i]) / L[i]
            h = np.linalg.norm(w - (t / L[i])[:, None] * D[i], axis=1)
            m = (h <= eps) & (t > eps) & (t < L[i] - eps)
            on += zip((i[m] + k).tolist(), t[m].tolist(), v[m].tolist())
        if not on:
            break
        split = {}
        for i, _, v in sorted(on):
            split.setdefault((int(E[i, 0]), int(E[i, 1])), []).append(v)
        total += len(split)
        T = np.array(_split_sides(T.tolist(), {**split, **{(b, a): vs[::-1] for (a, b), vs in split.items()}}), dtype=np.int64)
        seen = seen[~np.isin(seen, [a * n + b for a, b in split])]
    return (T, total) if _open_edges(T) <= _open_edges(T0) else (T0, 0)


def _overlap_area(A, B) -> Tuple[float, float]:
    """(area, perimeter) of what two triangles of the plane, corners (3, 2) either way round, have in common."""
    q = A
    if (B[1, 0] - B[0, 0]) * (B[2, 1] - B[0, 1]) < (B[1, 1] - B[0, 1]) * (B[2, 0] - B[0, 0]):
        B = B[::-1]
    for k in range(3):
        a, e = B[k], B[(k + 1) % 3] - B[k]
        d = e[0] * (q[:, 1] - a[1]) - e[1] * (q[:, 0] - a[0])
        r = []
        for i in range(len(q)):
            j = (i + 1) % len(q)
            if d[i] >= 0.0:
                r.append(q[i])
            if (d[i] >= 0.0) != (d[j] >= 0.0):
                r.append(q[i] + (q[j] - q[i]) * d[i] / (d[i] - d[j]))
        if len(r) < 3:
            return 0.0, 0.0
        q = np.array(r)
    n = np.roll(q, -1, axis=0)
    return 0.5 * abs(float((q[:, 0] * n[:, 1] - q[:, 1] * n[:, 0]).sum())), float(np.linalg.norm(n - q, axis=1).sum())


def _fill_loops(X, edges, left_first: bool = True):
    """
    The triangles between the directed edges (pairs of rows of X, (n, 2)), no new point: turning left where the edges go
    round to the left, right where to the right. None if they cross, or don't close round regions covered once.
    """
    E = np.array(edges)
    if len(set(edges)) < len(edges) or sorted(E[:, 0].tolist()) != sorted(E[:, 1].tolist()):
        return None
    A, D = X[E[:, 0]], X[E[:, 1]] - X[E[:, 0]]

    def cr(a, b):
        return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]

    side = cr(D[:, None], X[E[:, 0]][None] - A[:, None]) * cr(D[:, None], X[E[:, 1]][None] - A[:, None])
    apart = (E[:, None, :, None] != E[None, :, None, :]).all(axis=(2, 3))
    if ((side < 0.0) & (side.T < 0.0) & apart).any():
        return None
    outs: Dict[int, List[int]] = defaultdict(list)
    for x, y in sorted(edges):
        outs[x].append(y)

    def onward(x, y):
        """(where a vertex is passed twice, the sharpest turn to one side: the loops touch there, they don't cross)"""
        b = math.atan2(*(X[x] - X[y])[::-1])
        turn = [(b - math.atan2(*(X[z] - X[y])[::-1])) * (1 if left_first else -1) % (2.0 * math.pi) for z in outs[y]]
        return outs[y].pop(int(np.argmin(turn)))

    loops, twice = [], any(len(v) > 1 for v in outs.values())
    for x in sorted(outs):
        while outs[x]:
            lp = [x, outs[x].pop(0)]
            while len(lp) > 1:
                k = lp.index(lp[-1])
                if k < len(lp) - 1:  # (back where it was: a loop of its own)
                    loops.append(lp[k:-1])
                    lp = lp[: k + 1]
                if len(lp) > 1:
                    lp.append(onward(lp[-2], lp[-1]))

    def area(lp):
        q = X[lp]
        return 0.5 * float(cr(q, np.roll(q, -1, axis=0)).sum())

    def inside(pt, lp):
        a, b = X[lp], X[np.roll(lp, -1)]
        m = (a[:, 1] > pt[1]) != (b[:, 1] > pt[1])
        return bool((pt[0] < a[m, 0] + (pt[1] - a[m, 1]) * (b[m, 0] - a[m, 0]) / (b[m, 1] - a[m, 1])).sum() % 2)

    def again():
        return _fill_loops(X, edges, False) if left_first and twice else None

    sg = [1 if area(lp) > 0.0 else -1 for lp in loops]
    around = [[j for j, o in enumerate(loops) if j != i and inside(0.5 * (X[lp[0]] + X[lp[1]]), o)] for i, lp in enumerate(loops)]
    out = []
    for i, lp in enumerate(loops):
        w = sum(sg[j] for j in around[i])
        if abs(w) > 1 or abs(w + sg[i]) > 1:
            return again()
        if w:
            continue  # (a hole, cut with the loop round it)
        holes = [loops[j] for j in range(len(loops)) if i in around[j] and len(around[j]) == len(around[i]) + 1]
        q = lp[:: sg[i]]
        whole = abs(area(lp)) - sum(abs(area(h)) for h in holes)
        # each hole joined by a cut to the nearest corner that sees it
        for h in sorted((h[:: sg[i]] for h in holes), key=lambda h: -float(X[h][:, 0].max())):
            rest = [e for o in [q] + [g[:: sg[i]] for g in holes] for e in zip(o, o[1:] + o[:1])]
            a, b = X[[e[0] for e in rest]], X[[e[1] for e in rest]]
            d = np.linalg.norm(X[q][:, None] - X[h][None], axis=2)
            for k in np.argsort(d, axis=None).tolist():
                m, n = divmod(k, len(h))
                u, v = X[q[m]], X[h[n]]
                s1, s2 = cr(v - u, a - u), cr(v - u, b - u)
                s3, s4 = cr(b - a, u - a), cr(b - a, v - a)
                if q[m] == h[n]:  # (they touch)
                    q = q[: m + 1] + h[n + 1 :] + h[: n + 1] + q[m + 1 :]
                    break
                if not ((s1 * s2 < 0.0) & (s3 * s4 < 0.0)).any():
                    q = q[: m + 1] + h[n:] + h[: n + 1] + q[m:]
                    break
            else:
                return again()
        # the ears, the best shaped first
        T, sum_ = [], 0.0

        def ear(k):
            a, b, c = X[q[k - 1]], X[q[k]], X[q[(k + 1) % len(q)]]
            ar = float(cr(b - a, c - a))
            far = max(float((b - a) @ (b - a)), float((c - b) @ (c - b)), float((a - c) @ (a - c)))
            if ar <= 1e-9 * far:
                return -1.0
            o = X[[v for v in q if v not in (q[k - 1], q[k], q[(k + 1) % len(q)])]]
            if len(o) and ((cr(b - a, o - a) >= 0.0) & (cr(c - b, o - b) >= 0.0) & (cr(a - c, o - c) >= 0.0)).any():
                return -1.0
            return ar / far

        while len(q) > 2:
            got = [ear(k) for k in range(len(q))]
            k = int(np.argmax(got))
            if got[k] < 0.0:
                return again()
            t = [q[k - 1], q[k], q[(k + 1) % len(q)]]
            sum_ += 0.5 * float(cr(X[t[1]] - X[t[0]], X[t[2]] - X[t[0]]))
            T.append(t[:: sg[i]])
            del q[k]
        if abs(sum_ - whole) > 1e-6 * whole:
            return again()
        out += T
    return out


def _drop_flat_walls(P, T):
    """
    In a mesh of touching bodies, two faces resting on each other, however each is cut in triangles: both go, and what one
    has past the other is cut anew between the vertices there are: (triangles, triangles of the walls).
    ⚠️ THE TWO SIDES OF A WALL CROSS. _match_touching and _part_touching want the same rims, a rounding apart: the bottom
    of shovel4's tray walls, 209 mm2, is on the top of its blade with one rim in common and the other in the middle of
    it, 6 microns off. It stayed, a slit under the two round corners at the back, and those came out in 11 flats each,
    the exact cylinder refused. The rim of what goes is the rim of what comes: the mesh is as closed as it was.
    """
    if not _touching(T):
        return T, 0
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree

    gap, eps = _touch_gap(P, T), coord_eps(float(np.abs(P).max()))
    V = P[T] - P.mean(axis=0)
    N = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
    A2 = np.linalg.norm(N, axis=1)
    L = np.linalg.norm(np.roll(V, -1, axis=1) - V, axis=2).max(axis=1)
    ok = np.flatnonzero(A2 > 2.0 * eps * L)
    N = N / np.maximum(A2, 1e-300)[:, None]
    # (a strip as thin as the gap may lean any way: its heights decide)
    lo, hi = V.min(axis=1) - gap, V.max(axis=1) + gap
    near = cKDTree(N[ok]).query_ball_point(-N[ok], 0.12)
    I, J = [], []
    for a, c in zip(ok.tolist(), near):
        b = ok[np.asarray(c, int)]
        b = b[b > a]
        b = b[((lo[b] <= hi[a]) & (hi[b] >= lo[a])).all(axis=1)]
        b = b[(np.abs((V[b] - V[a, 0]) @ N[a]).max(axis=1) <= gap) | (np.abs(np.einsum("ijk,ik->ij", V[a][None] - V[b, :1], N[b])).max(axis=1) <= gap)]
        for k in b.tolist():
            n = N[a] if A2[a] >= A2[k] else N[k]
            e1 = np.cross(n, [1.0, 0.0, 0.0] if abs(n[0]) < 0.9 else [0.0, 1.0, 0.0])
            e1 /= np.linalg.norm(e1)
            F = np.c_[e1, np.cross(n, e1)]
            if float(np.abs((np.vstack([V[a], V[k]]) - V[a if A2[a] >= A2[k] else k, 0]) @ n).max()) > gap:
                continue
            s, per = _overlap_area(V[a] @ F, V[k] @ F)
            if s > max(1e-3 * 0.5 * min(A2[a], A2[k]), eps * per):
                I.append(a)
                J.append(k)
    if not I:
        return T, 0
    lab = connected_components(coo_matrix((np.ones(len(I)), (I, J)), shape=(len(T),) * 2), directed=False)[1]
    keep, new, gone = np.ones(len(T), bool), [], 0
    for l in np.unique(lab[I]):
        m = np.flatnonzero(lab == l)
        n = N[m[int(np.argmax(A2[m]))]]
        e1 = np.cross(n, [1.0, 0.0, 0.0] if abs(n[0]) < 0.9 else [0.0, 1.0, 0.0])
        e1 /= np.linalg.norm(e1)
        cnt: Dict[Tuple[int, int], int] = {}
        for t in T[m].tolist():
            for x, y in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                if cnt.get((y, x), 0):
                    cnt[(y, x)] -= 1
                else:
                    cnt[(x, y)] = cnt.get((x, y), 0) + 1
        rim = [e for e, c in cnt.items() for _ in range(c)]
        ids = sorted({v for e in rim for v in e})
        at = {v: k for k, v in enumerate(ids)}
        X = (P[ids] - P[ids[0]]) @ np.c_[e1, np.cross(n, e1)] if ids else np.zeros((0, 2))
        got = _fill_loops(X, [(at[a], at[b]) for a, b in rim]) if rim else []
        Log.debug(f"  wall between touching bodies: {len(m)} triangles, rim {len(rim)} sides -> {None if got is None else len(got)} triangles")
        if got is None:
            continue
        keep[m] = False
        new += [[ids[v] for v in t] for t in got]
        gone += len(m) - len(got)
    if keep.all():
        return T, 0
    T2 = np.vstack([T[keep], np.array(new, dtype=np.int64).reshape(-1, 3)])
    return (T2, gone) if _open_edges(T2) <= _open_edges(T) else (T, 0)


def _part_touching(P, T):
    """
    Bodies that touch, put right where more than two triangles share an edge: (P, T, triangles removed, edges parted).
    ⚠️ ONE OF TWO COINCIDENT TRIANGLES IS A HOLE. A SketchUp model (shovel4) is closed, every edge with two triangles or
    four, its parts resting on each other: "duplicates removed" kept one triangle of each wall between them, the split
    of the edges left 162 open, and every region at one was refused. Around such an edge the two triangles lying on each
    other, opposite, are joined to each other, the rest by the wedges of solid between them; corners stay together only
    across joined sides. A wall inside the solid comes off as a shell of no volume, however its two sides are
    triangulated, and goes whole; bodies touching along an edge come apart. No vertex moves. An edge that can't be
    paired (a side missing) is left as it was, for MeshLab.
    """
    n = len(T)
    E = np.sort(T[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)  # side j of triangle i: 3 * i + j
    if not n or (E[:, 0] == E[:, 1]).any():
        return P, T, 0, 0
    _, inv, cnt = np.unique(E, axis=0, return_inverse=True, return_counts=True)
    inv = np.asarray(inv).ravel()
    many = np.flatnonzero(cnt > 2)
    if not len(many):
        return P, T, 0, 0
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    def groups(I, J, m):
        return connected_components(coo_matrix((np.ones(len(I)), (I, J)), shape=(m, m)), directed=False)[1]

    def nxt(s):  # (corner s begins side s, this one ends it)
        return s - s % 3 + (s % 3 + 1) % 3

    fwd = T.reshape(-1) < np.roll(T, -1, axis=1).reshape(-1)
    order, at = np.argsort(inv, kind="stable"), np.r_[0, np.cumsum(cnt)]
    V = (P - P.mean(axis=0))[T]
    vol = np.einsum("ij,ij->i", V[:, 0], np.cross(V[:, 1], V[:, 2])) / 6.0
    area = 0.5 * np.linalg.norm(np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), axis=1)
    inside_out = float(vol.sum()) < 0.0
    eps = 4.0 * coord_eps(float(np.abs(P).max()))
    parted, flat, loose = [], [], []  # the pairs of sides at each edge; triangles lying on another; sides left alone
    for e in many.tolist():
        ss = order[at[e] : at[e + 1]].tolist()
        a, b = E[ss[0]]
        ax = (P[b] - P[a]) / max(float(np.linalg.norm(P[b] - P[a])), 1e-300)
        w, ref = [], None
        for s in ss:
            r = P[T[s // 3, (s % 3 + 2) % 3]] - P[a]
            r = r - (r @ ax) * ax
            if ref is None:
                ref, ort = r, np.cross(ax, r)
            w.append((math.atan2(float(r @ ort), float(r @ ref)) % (2.0 * math.pi), s, float(np.linalg.norm(r)), bool(fwd[s])))
        got = []
        while len(w) >= 2:
            g = min(
                ((abs((x[0] - y[0] + math.pi) % (2.0 * math.pi) - math.pi), i, j) for i, x in enumerate(w) for j, y in enumerate(w) if i < j and x[3] != y[3]),
                default=None,
            )
            if g is None or g[0] * min(w[g[1]][2], w[g[2]][2]) > eps:
                break
            got.append((w[g[1]][1], w[g[2]][1]))
            w = [x for i, x in enumerate(w) if i not in g[1:]]
        on = [s // 3 for p in got for s in p]
        w.sort()
        m = len(w)
        if m % 2 or any(w[i][3] == w[(i + 1) % m][3] for i in range(m)):
            loose += ss
            continue
        k = next((i for i in range(m) if w[i][3] == inside_out), 0)
        parted.append(got + [(w[(k + i) % m][1], w[(k + i + 1) % m][1]) for i in range(0, m, 2)])
        flat += on
    if not parted:
        return P, T, 0, 0
    two = at[np.flatnonzero(cnt == 2)]
    S = np.vstack([np.c_[order[two], order[two + 1]], np.array([p for got in parted for p in got])])
    # the corners at the two ends of the sides joined; a vertex on no such edge, or on one left alone, stays one
    I, J = ([np.where(fwd[s], s, nxt(s)), np.where(fwd[s], nxt(s), s)] for s in (S[:, 0], S[:, 1]))
    whole = np.ones(len(P), bool)
    whole[E[order[at[many]]]] = False
    whole[E[loose]] = True
    c = np.argsort(T.ravel(), kind="stable")
    c = c[whole[T.ravel()[c]]]
    q = T.ravel()[c][1:] == T.ravel()[c][:-1]
    new = groups(np.concatenate(I + [c[1:][q]]), np.concatenate(J + [c[:-1][q]]), 3 * n)
    # the walls: closed, no thickness
    body = groups(S[:, 0] // 3, S[:, 1] // 3, n)
    wall = np.isin(np.arange(body.max() + 1), body[flat]) & (np.abs(np.bincount(body, vol)) <= eps * np.bincount(body, area))
    wall[body[np.flatnonzero(cnt[inv] == 1) // 3]] = False
    wall[body[np.array(loose, int) // 3]] = False
    gone = wall[body]
    first = np.zeros(int(new.max()) + 1, int)
    first[new] = np.arange(3 * n)
    P2, T2, own = P[T.ravel()[first]].tolist(), new.reshape(-1, 3).tolist(), list(range(n))
    # two pairs still between the same two vertices (an edge alone, one fan at each end): the second gets a vertex halfway
    for got in parted:
        seen = set()
        for p in got:
            x, y = int(new[p[0]]), int(new[nxt(p[0])])
            if gone[p[0] // 3]:
                continue
            if (min(x, y), max(x, y)) not in seen:
                seen.add((min(x, y), max(x, y)))
                continue
            P2.append([0.5 * (u + v) for u, v in zip(P2[x], P2[y])])
            for f in (p[0] // 3, p[1] // 3):
                i = next(i for i in [f] + list(range(n, len(T2))) if own[i] == f and x in T2[i] and y in T2[i])
                t = T2[i]
                j = next(j for j in range(3) if {t[j], t[(j + 1) % 3]} == {x, y})
                a, b, z = t[j], t[(j + 1) % 3], t[(j + 2) % 3]
                T2[i] = [a, len(P2) - 1, z]
                T2.append([len(P2) - 1, b, z])
                own.append(f)
    used, T2 = np.unique(np.array(T2)[~gone[own]], return_inverse=True)
    return np.array(P2)[used], np.asarray(T2).reshape(-1, 3).astype(np.int64), int(gone.sum()), len(parted)


def _zip_needles(P, T):
    """
    Zero-area triangles the flip couldn't take away, removed, and the crack
    they leave zipped shut. Returns (triangles, how many were removed).

    ⚠️ A STRIP OF NEEDLES DEFEATS THE FLIP: test14 (Fusion's exporter) has
    zero-width slivers tessellated as fans of flat triangles all on one
    line; flipping a needle against a needle gives two needles (478 flipped,
    376 left - and each one MakeShapeOnMesh drops became a crack: 441 free
    edges where the mesh has 54). The strip is a line, both its sides are
    polylines along it with different vertices. Removed, every open edge
    with a vertex of the other side strictly inside it gets its triangle
    split there (a fan from the opposite corner, orientation kept), until
    the two sides run through the same vertices and pair up. No vertex
    moves; kept only if no edge is left more open than before.
    """
    bad = _needles(P, T)
    if not len(bad):
        return T, 0
    from scipy.spatial import cKDTree

    keep = np.ones(len(T), bool)
    keep[bad] = False
    TT = T[keep].tolist()
    for _ in range(50):
        have = set()
        for a, b, c in TT:
            have.update(((a, b), (b, c), (c, a)))
        be = [(a, b) for a, b in have if (b, a) not in have]
        if not be:
            break
        bv = np.array(sorted({v for e in be for v in e}))
        tree = cKDTree(P[bv])
        split = {}
        for a, b in be:
            A, B = P[a], P[b]
            L = float(np.linalg.norm(B - A))
            ins = []
            for j in tree.query_ball_point(0.5 * (A + B), 0.5 * L + 1e-12):
                v = int(bv[j])
                if v in (a, b):
                    continue
                w = P[v] - A
                s = float(np.dot(w, B - A)) / (L * L)
                if 1e-9 < s < 1.0 - 1e-9 and float(np.linalg.norm(w - s * (B - A))) <= NEEDLE * L:
                    ins.append((s, v))
            if ins:
                split[(a, b)] = [v for _, v in sorted(ins)]
        if not split:
            break
        TT = _split_sides(TT, split)
    T2 = np.array(TT, dtype=np.int64).reshape(-1, 3)
    if len(_needles(P, T2)) or _open_edges(T2) > _open_edges(T):
        return T, 0
    return T2, len(bad)


def mesh_census(P, T) -> Dict[str, object]:
    """
    The mesh's health from the arrays alone (numpy + scipy, no other
    dependency). Pieces are counted through shared EDGES; the signed volume
    of each tells a body (positive) from a cavity or an inside-out piece
    (negative).
    """
    out: Dict[str, object] = {"triangles": int(len(T)), "vertices": int(len(P))}
    rep = (T[:, 0] == T[:, 1]) | (T[:, 1] == T[:, 2]) | (T[:, 0] == T[:, 2])
    out["repeated_vertex"] = int(rep.sum())
    out["zero_area"] = int(len(_needles(P, T)))
    _, cnt = np.unique(np.sort(T, axis=1), axis=0, return_counts=True)
    out["duplicate"] = int((cnt - 1).sum())
    nT = len(T)
    E = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    owner = np.tile(np.arange(nT), 3)
    ok = E[:, 0] != E[:, 1]
    E, owner = E[ok], owner[ok]
    _, inv, val = np.unique(np.sort(E, axis=1), axis=0, return_inverse=True, return_counts=True)
    inv = inv.ravel()
    out["boundary_edges"] = int((val == 1).sum())
    out["nonmanifold_edges"] = int((val > 2).sum())
    # winding: on a manifold edge the two faces run it opposite ways
    _, d_cnt = np.unique(E, axis=0, return_counts=True)
    out["same_direction_edges"] = int((d_cnt > 1).sum())
    try:
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components

        order = np.argsort(inv, kind="stable")
        a, b = owner[order[:-1]], owner[order[1:]]
        same = inv[order[:-1]] == inv[order[1:]]
        g = coo_matrix((np.ones(int(same.sum())), (a[same], b[same])), shape=(nT, nT))
        k, lab = connected_components(g, directed=False)
        A_, B_, C_ = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
        vol = np.einsum("ij,ij->i", A_, np.cross(B_, C_)) / 6.0
        vols = np.bincount(lab, weights=vol, minlength=k)
        out["components"] = int(k)
        out["component_volumes"] = sorted((float(v) for v in vols), key=lambda v: -abs(v))
    except Exception:
        pass
    return out


def _meshlab_measures(ms) -> Dict[str, int]:
    """What MeshLab itself says of the mesh (topology + self-intersections)."""
    tm = ms.get_topological_measures()
    out = {
        "boundary_edges": int(tm["boundary_edges"]),
        "holes": int(tm["number_holes"]) if tm["boundary_edges"] else 0,
        "nonmanifold_edges": int(tm["non_two_manifold_edges"]),
        "nonmanifold_vertices": int(tm["non_two_manifold_vertices"]),
    }
    try:
        ms.compute_selection_by_self_intersections_per_face()
        out["self_intersecting_faces"] = int(ms.current_mesh().selected_face_number())
        ms.set_selection_none()
    except Exception:
        pass
    return out


def mesh_precheck(P, T, name: str = "mesh"):
    """
    ⚠️ CHECK THE MESH BEFORE TRUSTING IT. Everything after this assumes a
    closed, 2-manifold, consistently oriented triangle mesh, and OCC's
    mesh-to-shape step doesn't complain when it isn't: it drops what it
    can't build (a zero-area triangle -> a crack), sews what it finds (four
    triangles on one edge -> an invalid solid: test11, sixty touching
    bodies) and goes on. Here the defects are counted and reported, and the
    ones that would break the conversion are repaired - each by the filter
    for THAT defect (MeshLab, through pymeshlab if installed), never by a
    global remesh: the vertices of a CAD export are exact and must stay so.
      - zero-area triangles with a vertex on their side: flipped (ours);
        strips of them removed and the crack zipped (ours);
      - vertices a rounding apart in a mesh of touching bodies: welded (ours);
      - bodies touching (four triangles on an edge): the walls between them
        removed, both sides, and their edges parted (ours: _drop_flat_walls,
        _part_touching);
      - duplicate triangles left: removed;
      - non-manifold edges and vertices left: vertices SPLIT, nothing moves;
      - inconsistent winding: re-oriented coherently;
      - holes: closed only up to MESH_CLOSE_HOLES boundary edges (a crack,
        a missing triangle); bigger ones stay open - no geometry invented;
      - self-intersections: only reported (fixing them moves the surface).
    Returns (P, T, report dict).
    """
    nweld = 0
    # (a fold isn't a body touching)
    T, nfold0 = _cancel_folds(T)
    if MESH_REPAIR:
        P, T, nweld = _weld(P, T)
    T, nflip = _flip_needles(P, T)
    T, nzip = _zip_needles(P, T)
    nsplit = 0
    if MESH_REPAIR:
        T, nsplit = _match_touching(P, T)
    T, nfold = _cancel_folds(T)
    nfold += nfold0
    nflat = nwall = npart = 0
    if MESH_REPAIR:
        T, nflat = _drop_flat_walls(P, T)
        P, T, nwall, npart = _part_touching(P, T)
    c0 = mesh_census(P, T)
    ms = None
    try:
        import pymeshlab

        ms = pymeshlab.MeshSet()
        ms.add_mesh(pymeshlab.Mesh(vertex_matrix=np.ascontiguousarray(P, dtype=np.float64), face_matrix=np.ascontiguousarray(T, dtype=np.int32)))
        c0.update(_meshlab_measures(ms))
    except ImportError:
        ms = None
    except Exception as ex:
        Log.debug(f"pymeshlab check failed: {type(ex).__name__}: {ex}")
        ms = None
    vols = c0.get("component_volumes", [])
    n_pos = sum(1 for v in vols if v > 0)
    issues = []
    if nweld:
        issues.append(f"{nweld} vertices of touching bodies made one with the vertex they lie on")
    if nflip:
        issues.append(f"{nflip} zero-area triangle(s) flipped with their neighbor")
    if nzip:
        issues.append(f"{nzip} zero-area triangle(s) in strips removed and the crack zipped")
    if nfold:
        issues.append(f"{nfold} triangles folded onto their own reverse removed")
    if nsplit:
        issues.append(f"{nsplit} sides split at a vertex of the body they touch")
    if nflat:
        issues.append(f"{nflat} triangles of walls between touching bodies removed, the rest of their faces cut anew")
    if npart:
        issues.append(f"{npart} edges shared by touching bodies parted" + (f", {nwall} triangles of the walls between them removed" if nwall else ""))
    labels = (
        ("repeated_vertex", "triangles with a repeated vertex"),
        ("zero_area", "zero-area triangles left"),
        ("duplicate", "duplicate triangles"),
        ("boundary_edges", "boundary edges (holes)"),
        ("nonmanifold_edges", "non-manifold edges"),
        ("nonmanifold_vertices", "non-manifold vertices"),
        ("same_direction_edges", "edges with inconsistent winding"),
        ("self_intersecting_faces", "self-intersecting triangles"),
    )
    for k, lab in labels:
        if c0.get(k):
            issues.append(f"{c0[k]:,} {lab}")
    comp = c0.get("components", 1)
    if comp > 1:
        kind = "internal cavities" if n_pos == 1 else "separate bodies"
        issues.append(f"{comp} pieces ({n_pos} of positive volume, {comp - n_pos} negative: {kind})")
    if vols and vols[0] < 0:
        issues.append("the largest piece is inside out")
    if not issues:
        Log.ok(f"Mesh check: {name} is closed, 2-manifold and consistently oriented")
        return P, T, c0
    Log.info("Mesh check: " + "; ".join(issues))
    need = any(c0.get(k) for k in ("repeated_vertex", "duplicate", "nonmanifold_edges", "nonmanifold_vertices", "same_direction_edges")) or bool(
        c0.get("boundary_edges") and MESH_CLOSE_HOLES > 0
    )
    if not need:
        return P, T, c0
    if not MESH_REPAIR:
        Log.warn("Mesh repair disabled (--no-mesh-repair): the defects above stay in")
        return P, T, c0
    if ms is None:
        Log.warn("Mesh repair needs pymeshlab (pip install pymeshlab): the defects above stay in")
        return P, T, c0
    done = []
    try:
        if c0.get("repeated_vertex") or c0.get("duplicate"):
            ms.meshing_remove_duplicate_faces()
            done.append("duplicates removed")
        if c0.get("nonmanifold_edges"):
            ms.meshing_repair_non_manifold_edges(method="Split Vertices")
            done.append("non-manifold edges split")
        if c0.get("same_direction_edges"):
            ms.meshing_re_orient_faces_coherently()
            done.append("re-oriented")
        # ⚠️ HOLES BEFORE VERTICES. Two holes sharing a corner make that
        # vertex non-manifold; splitting it first leaves two coincident
        # vertices where the closed mesh has one (a pinch the solid carries
        # forever). Closing the holes usually cures the vertex by itself:
        # only what is still non-manifold afterwards gets split.
        # (measured now: taking duplicates away and splitting edges open holes too)
        if MESH_CLOSE_HOLES > 0 and ms.get_topological_measures()["boundary_edges"]:
            nf0 = ms.current_mesh().face_number()
            ms.meshing_close_holes(maxholesize=int(MESH_CLOSE_HOLES), selfintersection=False, newfaceselected=False)
            added = ms.current_mesh().face_number() - nf0
            if added:
                done.append(f"{added} triangles closing holes up to {MESH_CLOSE_HOLES} edges")
        if ms.get_topological_measures()["non_two_manifold_vertices"]:
            ms.meshing_repair_non_manifold_vertices(vertdispratio=0.0)
            done.append("non-manifold vertices split")
        ms.meshing_remove_unreferenced_vertices()
        m = ms.current_mesh()
        P2 = np.array(m.vertex_matrix(), dtype=float)
        T2 = np.array(m.face_matrix(), dtype=np.int64)
    except Exception as ex:
        Log.warn(f"Mesh repair failed ({type(ex).__name__}: {ex}): the mesh is used as it was")
        return P, T, c0
    c1 = mesh_census(P2, T2)
    try:
        ms2 = pymeshlab.MeshSet()
        ms2.add_mesh(pymeshlab.Mesh(vertex_matrix=np.ascontiguousarray(P2), face_matrix=np.ascontiguousarray(T2, dtype=np.int32)))
        c1.update(_meshlab_measures(ms2))
    except Exception:
        pass
    left = [f"{c1[k]:,} {lab}" for k, lab in labels[3:7] if c1.get(k)]
    Log.ok("Mesh repaired (pymeshlab): " + ", ".join(done) + (" · still: " + ", ".join(left) if left else " · now closed and 2-manifold"))
    c1["repaired"] = done
    return P2, T2, c1


def read_stl(path: str):
    """Binary or ASCII STL -> solid of triangular faces with SHARED edges."""
    t0 = time.perf_counter()
    RWStl = _m("RWStl").RWStl
    tri = _st(RWStl, "ReadFile")(path)
    if tri is None or tri.NbTriangles() == 0:
        Log.error(f"Empty or unreadable STL: {path}")
        sys.exit(3)
    P, T = _tri_arrays(tri)
    diag = float(np.linalg.norm(P.max(axis=0) - P.min(axis=0)))
    _set_state(MESH_ERR=0.0, UNIT=_unit_for(diag) if UNIT_AUTO else 1.0)
    grid = _decimal_grid(P) * UNIT
    if UNIT != 1.0:
        Log.info(f"A part {diag:.3g} across: worked on at {UNIT:g} times its size, written back at its own (the lengths below are the scaled part's)")
        P = P * UNIT
    os.environ["REFIT_UNIT"] = repr(UNIT)
    _set_state(MESH_DIGITS=_ascii_digits(path))
    if MESH_DIGITS is not None:
        Log.info(f"ASCII STL with {MESH_DIGITS} significant digits: vertices count as exact within {coord_eps(float(np.abs(P).max())):.1e} mm")
    P2, T2, _ = mesh_precheck(P, T, os.path.basename(path))
    _set_state(MESH_INFO=None, TOL_FACTOR=1.0)
    try:
        _set_state(MESH_INFO=analyze_mesh(P2, T2))
        if grid > 0.0 and MESH_INFO is not None:
            # (0.3 steps: the standard deviation of a rounding. A part of flat faces at round sizes is on a grid too, and
            # exact: it was rounded only if more of it is flat within that)
            info = analyze_mesh(P2, T2, max(MESH_INFO["eps"], 0.3 * grid))
            if info["flat"] > MESH_INFO["flat"] + 0.02:
                _set_state(MESH_INFO=info, MESH_ERR=0.3 * grid)
                Log.info(f"Coordinates rounded to {grid / UNIT:g}: the vertices are off their surfaces by about {MESH_ERR:.1e} mm")
    except Exception as ex:
        Log.debug(f"mesh analysis failed: {ex}")
    if MESH_INFO is not None:
        i_ = MESH_INFO
        t_, why_ = mesh_tolerance(i_)
        _set_state(TOL_FACTOR=t_ / size_tol(i_["diag"]))
        i_["tol"], i_["tol_from"] = t_, why_
        if why_ == "roughness":
            _set_state(MESH_ERR=min(i_["rough"], t_ / 4.0))  # (past that the tolerance itself no longer holds it)
        Log.info(
            f"Mesh: diagonal {i_['diag']:.1f} mm · median side {i_['edge']:.3g} mm · coordinates exact to {i_['eps']:.1e} mm · "
            f"flat {100.0 * i_['flat']:.0f}% of the smooth area · " + (f"noisy zones {100.0 * i_['noisy']:.0f}% · " if i_.get("noisy", 0.0) >= 0.005 else "") + f"roughness {i_['rough']:.1e} mm -> automatic tolerance {t_:.1e} mm (from its {why_}"
            + (f": {TOL_FACTOR:.2g} times the size's" if abs(TOL_FACTOR - 1.0) > 1e-9 else "") + ")"
        )
    os.environ["REFIT_TOL_FACTOR"], os.environ["REFIT_MESH_ERR"] = repr(TOL_FACTOR), repr(MESH_ERR)
    if UNIT != 1.0 or P2 is not P or T2.shape != T.shape or not np.array_equal(T2, T):
        tri = _tri_from_arrays(P2, T2)
    mk = _BRepBuilderAPI.BRepBuilderAPI_MakeShapeOnMesh(tri)
    mk.Build()
    sh = mk.Shape()
    sol = make_solid_from_faces(sh)
    st = shape_stats(sol)
    Log.ok(f"STL read in {time.perf_counter() - t0:.2f}s -> {os.path.basename(path)}  ({tri.NbTriangles():,} triangles · {tri.NbNodes():,} vertices)")
    fe = count_free_edges(sol)
    if fe:
        Log.warn(f"Mesh not closed: {fe:,} edges with a single face. They stay open in the output too (no geometry is invented).")
    return sol, st


def read_step(path: str):
    t0 = time.perf_counter()
    r = STEPControl_Reader()
    if r.ReadFile(path) != IFSelect_RetDone:
        Log.error(f"STEP read failed: {path}")
        sys.exit(3)
    r.TransferRoots()
    shape = r.OneShape()
    if shape.IsNull():
        Log.error("The STEP file contains no transferable geometry.")
        sys.exit(3)
    shape = ensure_solid(_scaled(shape, UNIT))  # (what this run wrote: an input STEP says its unit, UNIT is 1)
    st = shape_stats(shape)
    Log.ok(f"STEP read in {time.perf_counter() - t0:.2f}s -> {os.path.basename(path)}  ({st['faces']:,} faces · {st['solids']} solids)")
    return shape, st


def side_file(out_path: str, suffix: str, make: bool = True) -> str:
    """
    <folder of the output>/temp/<its name><suffix>: where all a conversion writes besides its output goes (hints, report,
    log, the conversions it went through). make: the folder made if missing.
    """
    d, name = os.path.split(os.path.abspath(out_path))
    if make:
        os.makedirs(os.path.join(d, "temp"), exist_ok=True)
    return os.path.join(d, "temp", os.path.splitext(name)[0] + suffix)


def read_input(path: str):
    if not os.path.isfile(path):
        Log.error(f"File not found: {path}")
        sys.exit(2)
    if os.path.splitext(path)[1].lower() == ".stl":
        return read_stl(path)
    return read_step(path)


def _name_step_model(w, path: str, src: Optional[str]) -> None:
    """
    File header and product name: without this every output is called
    'Open CASCADE STEP translator 8.0 1' in the CAD's feature tree, with no
    trace of where it came from. The product and the solid take the input's
    name, the header says what wrote the file and from which mesh.
    """
    try:
        HS = _m("TCollection").TCollection_HAsciiString
        name = os.path.splitext(os.path.basename(src or path))[0]
        model = w.Model()
        Product = _m("StepBasic").StepBasic_Product
        Brep = _m("StepShape").StepShape_ManifoldSolidBrep
        for i in range(1, model.NbEntities() + 1):
            e = model.Value(i)
            if isinstance(e, Product):
                e.SetName(HS(name))
                e.SetId(HS(name))
            elif isinstance(e, Brep):
                e.SetName(HS(name))
        h = _m("APIHeaderSection").APIHeaderSection_MakeHeader(model)
        h.SetName(HS(os.path.basename(path)))
        h.SetAuthorValue(1, HS(""))
        h.SetOrganizationValue(1, HS(""))
        h.SetOriginatingSystem(HS("refit.py - mesh to analytic B-Rep"))
        if src:
            h.SetDescriptionValue(1, HS(f"rebuilt from {os.path.basename(src)}"))
    except Exception as ex:  # cosmetic: never worth a failed write
        Log.debug(f"STEP header: {ex}")


_EMPTY_SURFACE_CURVE = re.compile(
    r"(?ms)^[ \t]*#(?P<id>\d+)[ \t]*=[ \t]*SURFACE_CURVE[ \t]*\("
    r"[ \t]*'(?:[^']|'')*'[ \t]*,[ \t]*#(?P<base>\d+)[ \t]*,"
    r"[ \t]*\([ \t]*\)[ \t]*,[ \t]*\.PCURVE_S[12]\.[ \t]*\)[ \t]*;"
    r"[ \t]*(?:\r?\n)?"
)
_EDGE_CURVE_ENTITY = re.compile(
    r"(?ms)^[ \t]*#\d+[ \t]*=[ \t]*EDGE_CURVE[ \t]*\(.*?\)[ \t]*;"
)


def _drop_empty_surface_curves(path: str) -> int:
    """
    OCC writes SURFACE_CURVE('',#curve,(),...) when a face has no pcurve.
    Some STEP readers (CAD Assistant among them) crash on that empty list.
    EDGE_CURVE accepts the base 3D curve directly, so replace the wrapper by
    that curve and remove the empty wrapper, leaving real pcurves untouched.
    (⚠️ latin-1, every byte as it is: OCC folds its lines at 72 bytes, through
    a letter of two if need be, and a mesh with a long accented name stopped
    here, at the last step, on a file that wasn't UTF-8)
    """
    with open(path, "r", encoding="latin-1", newline="") as f:
        text = f.read()
    empty = list(_EMPTY_SURFACE_CURVE.finditer(text))
    if not empty:
        return 0
    replacements = {m.group("id"): m.group("base") for m in empty}

    def edge_curve(m):
        return re.sub(r"#(\d+)", lambda r: "#" + replacements.get(r[1], r[1]), m.group(0))

    text = _EMPTY_SURFACE_CURVE.sub("", text)
    text = _EDGE_CURVE_ENTITY.sub(edge_curve, text)
    # An unexpected reference elsewhere means this is not a safe transformation.
    if any(r[1] in replacements for r in re.finditer(r"#(\d+)", text)):
        return 0
    with open(path, "w", encoding="latin-1", newline="") as f:
        f.write(text)
    return len(empty)


def _file_precision(shape) -> float:
    """
    The precision a STEP file of shape declares (mm): 1e-4 of its size, 0.01 at most.
    ⚠️ NOT THE MEAN TOLERANCE (write.precision.mode 0, OpenCascade's default). The reader closes with a degenerated edge
    every gap between two pcurves wider than what the file declares, and the mesher gives up on that face. The mean over
    a part of small exact faces is 0.001 while its fillets' edges are 0.005 off: test12 written so read back with 171
    mm2 of holes, 0.6 at 0.01; test19 8.5 and 0.08. And a face tried alone declared its own mean: whole there, broken in
    the file.
    """
    V = Topo(shape).vpos if count_sub(shape, TopAbs_VERTEX) else np.zeros((0, 3))
    size = float(np.linalg.norm(V.max(axis=0) - V.min(axis=0))) if len(V) else 0.0
    return min(1e-2, 1e-4 * size) if size > 0.0 else 1e-3


def _set_file_precision(prec: float) -> None:
    _iface_set("write.precision.mode", "2")
    _st(_m("Interface").Interface_Static, "SetRVal")("write.precision.val", float(prec))


def write_step(shape, path: str, schema: str = "AP214IS", src: Optional[str] = None, pcurves: bool = False) -> None:
    """
    ⚠️ NO PCURVES BY DEFAULT, LIKE THE CAD. A segment of the mesh left on a
    curved face has no straight image in (u,v): OCC writes its pcurve as a
    20-30 pole 2D B-spline, and on test13 those were 1,160 curves and 90% of
    the file (3.5 MB against the CAD's 179 KB, which carries no pcurve at
    all). The reader rebuilds them by projection: OCC and Fusion re-read
    the same faces, edges, vertices and volume. main() re-reads the file
    and writes it again WITH pcurves if anything came back worse.
    """
    # ⚠️ the writer FIRST: on an STL input it's the first STEP object of the
    # run, and creating it loads the STEP defaults over anything set before
    # (the pcurves came back, the file stayed 3.5 MB)
    w = STEPControl_Writer()
    _iface_set("write.step.schema", schema)
    _iface_set("write.step.unit", "MM")
    _set_file_precision(_file_precision(shape) / UNIT)
    _iface_set("write.surfacecurve.mode", "1" if pcurves else "0")
    w.Transfer(_scaled(shape, 1.0 / UNIT), STEPControl_AsIs)
    _name_step_model(w, path, src)
    if w.Write(path) != IFSelect_RetDone:
        # ⚠️ NOT A WARNING: write_step_checked reads the file back, and a file
        # that wasn't replaced (read-only, locked, disk full) is the previous
        # conversion - checked and reported as this one
        Log.error(f"STEP write failed: {path}")
        sys.exit(3)
    n_empty = _drop_empty_surface_curves(path)
    if n_empty:
        Log.info(f"STEP compatibility: {n_empty} empty pcurve lists written as direct 3D curves")
    Log.ok(f"Saved: {path}  ({os.path.getsize(path) / 1024:,.0f} KB)")


def unmeshable_faces(shape, defl: float, sets: Optional[Sequence[Tuple[float, float]]] = None) -> List[int]:
    """
    Faces whose triangulation (BRepMesh at deflection defl) is missing or
    doesn't cover them: triangulated area off the face's own by over 10%
    (small faces with wide edge tolerances already differ by a few percent,
    a broken one by a factor).

    ⚠️ A VALID FACE CAN STILL BE BROKEN. Read back without pcurves, test2's
    four countersink cones passed BRepCheck with the right area, but the
    pcurves the reader had projected for them wrapped the wrong way: at a
    0.002 mm deflection one came out untriangulated and three covered 0.25
    or 28 mm2 instead of 8.4 - holes and spikes in any viewer, 2.9 mm of
    deviation in tools/qa.py. Meshing the read-back part finds them.
    ⚠️ AND THE MESHER'S ANSWER DEPENDS ON ITS SETTINGS: the same file came
    out clean at an angular deflection of 0.5 rad and with two other cones
    at 11.9 mm2 instead of 4.3 at 0.1 (the setting tools/qa.py uses). Both
    are tried, the triangulation cleared in between. sets: other (deflection,
    angle) pairs to try instead.
    """
    bad = set()
    faces = [td_Face(f) for f in explore(shape, TopAbs_FACE)]
    areas = [face_area(f) for f in faces]
    clean = _st(_m("BRepTools").BRepTools, "Clean")
    for d_, ang in sets or ((defl, 0.5), (defl, 0.1)):
        try:
            clean(shape)
            _BRepMesh.BRepMesh_IncrementalMesh(shape, float(d_), False, ang, True)
        except Exception:
            return [-1]
        for i, f in enumerate(faces):
            loc = TopLoc_Location()
            tri = bt_Triangulation(f, loc)
            if tri is None or tri.NbTriangles() == 0:
                bad.add(i)
                continue
            N = np.array([(q.X(), q.Y(), q.Z()) for q in (tri.Node(k) for k in range(1, tri.NbNodes() + 1))])
            T = np.array([tri.Triangle(k).Get() for k in range(1, tri.NbTriangles() + 1)], dtype=int) - 1
            a_mesh = 0.5 * float(np.linalg.norm(np.cross(N[T[:, 1]] - N[T[:, 0]], N[T[:, 2]] - N[T[:, 0]]), axis=1).sum())
            if abs(a_mesh - areas[i]) > 0.1 * areas[i] + 1e-6:
                bad.add(i)
    try:
        clean(shape)
    except Exception:
        pass
    return sorted(bad)


def _face_meshes(f, defl: float, ang: float = 0.3, area: Optional[float] = None) -> bool:
    """f triangulates (BRepMesh) over its own area (area, if already known), within 10%."""
    f = td_Face(f)  # (copy_shape hands back a plain TopoDS_Shape)
    try:
        _BRepMesh.BRepMesh_IncrementalMesh(f, float(defl), False, ang, False)
        tri = bt_Triangulation(f, TopLoc_Location())
    except Exception:
        return False
    if tri is None or tri.NbTriangles() == 0:
        return False
    g = GProp_GProps()
    gp_Surface(f, g, False, True)  # (over the triangles)
    a = face_area(f) if area is None else area
    return abs(abs(float(g.Mass())) - a) <= 0.1 * a + 1e-6


def _fragile_faces(shape, defl: float) -> Set[int]:
    """
    B-spline faces (explore order) that a file without pcurves breaks: each
    one written alone without them and read back, kept if it then won't
    triangulate where in memory it does.
    ⚠️ THE READER'S PROJECTION CAN OPEN A HOLE. test12's 55x26 patch over a
    blend (115 mm2), one of its edges 6.7e-3 off the surface, read back
    with that edge's projected pcurve ending 0.003 off its neighbours' in
    (u,v): ShapeFix closed both gaps with degenerated edges, and the
    mesher gave up on the face - a hole in any viewer, 3.3 mm off the
    mesh in tools/qa.py. The file also came back with three invalid faces,
    so it was mended on what the reader made of it, and the broken patch
    became the reference: "faithful". The same face alone does it the
    same way (0.04 s), and with its pcurves written comes back whole.
    """
    faces = [td_Face(f) for f in explore(shape, TopAbs_FACE)]
    cand = [i for i, f in enumerate(faces) if face_surface_type(f) == _GeomAbs.GeomAbs_BSplineSurface]
    out: Set[int] = set()
    if not cand:
        return out
    with _QuietStep(_file_precision(shape)) as q:
        for i in cand:
            f = faces[i]
            if not _face_meshes(f, defl):
                continue  # (not the file's doing)
            back = q.round_trip(f, pcurves=False)
            if back is None:
                continue
            if len(back) != 1 or not _face_meshes(back[0], defl):
                out.add(i)
    return out


class _QuietStep:
    """A face written alone to a scratch STEP file and read back, OpenCascade's
    printers silenced meanwhile (with: ... as q: q.round_trip(face, pcurves)).
    prec: the precision the part's own file declares (_file_precision)."""

    def __init__(self, prec: float):
        self.prec = prec

    def __enter__(self):
        import tempfile

        fd, self.tmp = tempfile.mkstemp(suffix=".refit.step")
        os.close(fd)
        self.msg = _m("Message").Message.DefaultMessenger_s()
        P = self.msg.Printers()
        self.printers = [P.Value(k) for k in range(1, P.Length() + 1)]
        for p in self.printers:
            self.msg.RemovePrinter(p)
        return self

    def round_trip(self, f, pcurves: bool = False):
        """the faces read back, or None if the file couldn't be written or read"""
        w = STEPControl_Writer()
        _iface_set("write.step.schema", "AP214IS")
        _iface_set("write.step.unit", "MM")
        _set_file_precision(self.prec)
        _iface_set("write.surfacecurve.mode", "1" if pcurves else "0")
        w.Transfer(f, STEPControl_AsIs)
        if w.Write(self.tmp) != IFSelect_RetDone:
            return None
        r = STEPControl_Reader()
        if r.ReadFile(self.tmp) != IFSelect_RetDone:
            return None
        r.TransferRoots()
        return [td_Face(g) for g in explore(r.OneShape(), TopAbs_FACE)]

    def __exit__(self, *exc):
        for p in self.printers:
            self.msg.AddPrinter(p)
        try:
            os.remove(self.tmp)
        except OSError:
            pass
        return False


def _outer_shell(shape) -> int:
    """which shell of a solid with cavities (explore order) the STEP writer
    takes for the outer one, -1 if none; 0 without cavities"""
    if count_sub(shape, TopAbs_SOLID) != 1 or count_sub(shape, TopAbs_SHELL) < 2:
        return 0
    try:
        out = _st(_BRepClass3d.BRepClass3d, "OuterShell")(td_Solid(explore(shape, TopAbs_SOLID)[0]))
        return next((i for i, s in enumerate(explore(shape, TopAbs_SHELL)) if s.IsSame(out)), -1)
    except Exception:
        return -1


def _strip_pcurves(shape, keep: Set[int]):
    """Copy of shape without the stored pcurves, except on the faces in keep
    (indices in explore order). Only for writing: the copy isn't valid.
    ⚠️ A PART WITH CAVITIES NEEDS SOME: the writer looks for its outer shell
    by classifying a point, which takes the pcurves of the curved faces it
    meets. test12 (six cavities) with five faces' alone came out EMPTY, so
    all its faces were written with theirs: 18 MB instead of 7, and a cone
    that then triangulated over its own hole. The first faces keep theirs
    too, twice as many each time, until the shell found is the right one."""
    outer, more, n = _outer_shell(shape), 0, count_sub(shape, TopAbs_FACE)
    while True:
        cp = _without_pcurves(shape, keep | set(range(more)))
        if more >= n or _outer_shell(cp) == outer:
            return cp
        more = max(1, 2 * more)


def _without_pcurves(shape, keep: Set[int]):
    """the copy _strip_pcurves tries"""
    cp = copy_shape(shape)
    bb = BRep_Builder()
    for i, f in enumerate(explore(cp, TopAbs_FACE)):
        if i in keep:
            continue
        f = td_Face(f)
        for e in explore(f, TopAbs_EDGE):
            e = td_Edge(e)
            # ⚠️ a degenerated edge (a cone's apex, a sphere's pole) has no 3D
            # curve: its pcurve is all it is, and without it the writer
            # drops the face (test8 read back with a face missing)
            if _st(BRep_Tool, "Degenerated")(e):
                continue
            tol = float(bt_Tolerance(e))
            if _st(BRep_Tool, "IsClosed")(e, f):
                bb.UpdateEdge(e, None, None, f, tol)
            else:
                bb.UpdateEdge(e, None, f, tol)
    return cp


def _faces_valid(shape) -> bool:
    """each face of shape valid. ⚠️ NOT is_valid(shape): a mesh with a hole in it gives an open shell, never valid, and
    an invalid face in test14's file was neither told from that nor mended"""
    return is_valid(shape) or not any(check_detail(td_Face(f)) for f in explore(shape, TopAbs_FACE))


def _read_back_check(shape, ri, base_bad: Set[int], defl: float, mended: bool = False):
    """
    (score, what's wrong, faces to blame) of a written file read back as ri,
    against the part in memory. score = (invalid, extra free edges or
    invalid faces, faces that triangulate worse than in memory): (0, 0, 0)
    is a faithful file, and lower is better. mended: shape is a read-back
    part already mended (_mend_for_step), maybe still invalid - ri is
    judged on its own validity, and the reader may have cut one of its
    faces in two (more faces, none lost).
    """
    n_ri = count_sub(ri, TopAbs_FACE) if ri is not None else -1
    n_sh = count_sub(shape, TopAbs_FACE)
    if n_ri != n_sh and not (mended and n_ri > n_sh):
        return (1, 1 << 20, 1 << 20), "a different face count", set()
    faces = explore(ri, TopAbs_FACE)
    bad = set() if is_valid(ri) else {i for i, f in enumerate(faces) if not is_valid(f)}
    if not is_valid(ri) and (mended or is_valid(shape) or bad and _faces_valid(shape)):
        return (1, len(bad), 0), f"an invalid part ({len(bad)} face{'s' if len(bad) != 1 else ''})", bad
    nfree0, nfree = count_free_edges(shape), count_free_edges(ri)
    if nfree > nfree0:
        # the faces along the free edges (test10: a seam read back as two)
        _, _, ef = face_edges_map(ri)
        return (0, nfree - nfree0, 0), f"free edges {nfree0} -> {nfree}", {f for fs in ef if len(fs) == 1 for f in fs}
    bad = set(unmeshable_faces(ri, defl)) - base_bad
    # ⚠️ AND THE FACES THE READER WINDS ROUND TWICE. test17's boss rim, a
    # torus all the way round with its seam slanting 0.29 radians from one
    # rim's vertex to the other's (valid: a seam needn't be a parameter
    # line), came back from the pcurve-less file with a strip covered
    # twice, the reader's pcurves taking the long way round - triangles
    # 2.5 mm off the torus, 0.47 mm off the part. A face going round its
    # surface whose span passes the period (the slanted seam) is
    # tessellated as read back: off its own surface, it gets its pcurves.
    wrap = set()
    for i, (fr, fs) in enumerate(zip(faces, explore(shape, TopAbs_FACE))):
        fr = td_Face(fr)
        try:
            if face_surface_type(fr) == face_surface_type(fs) and _wide_periodic(fr) and _face_strays(fr, defl):
                wrap.add(i)
        except Exception:
            continue
    bad |= wrap
    why = ", ".join(x for x in ((f"{len(bad - wrap)} faces that don't triangulate" if bad - wrap else ""), (f"{len(wrap)} covering part of their surface twice" if wrap else "")) if x)
    return (0, 0, len(bad)), why, bad


def _shift_to_vertices(f, e, ua: float, ub: float, axis: int = 0) -> Optional[int]:
    """Whole periods k to add to a new edge's pcurve (from ua to ub in u, or
    in v with axis 1) so its ends land where the edges face f already has at
    the same vertices have theirs (see Engine._pcurve_on_neighbor); None if
    no edge of f reaches either vertex."""
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d

    ends = []
    for v, u in ((te_FirstVertex(e), ua), (te_LastVertex(e), ub)):
        pv = _st(BRep_Tool, "Pnt")(v)
        cands = []
        for g in explore(f, TopAbs_EDGE):
            g = td_Edge(g)
            if not (te_FirstVertex(g).IsSame(v) or te_LastVertex(g).IsSame(v)):
                continue
            try:
                c = BRepAdaptor_Curve2d(g, f)
                cg = BRepAdaptor_Curve(g)
                for t in (c.FirstParameter(), c.LastParameter()):
                    if cg.Value(t).Distance(pv) <= max(10.0 * float(bt_Tolerance(v)), 1e-4):
                        cands.append(c.Value(t).X() if axis == 0 else c.Value(t).Y())
            except Exception:
                continue
        if cands:
            ends.append((u, cands))
    if not ends:
        return None
    best = None
    for k in range(-2, 3):
        d = sum(min(abs(u + 2.0 * math.pi * k - c) for c in cs) for u, cs in ends)
        if best is None or d < best[0]:
            best = (d, k)
    return best[1] if best[0] < 0.5 else None


def _wide_periodic(F) -> bool:
    """F on a periodic surface, spanning more than its period in u (a seam
    that isn't a parameter line: see _face_strays)."""
    try:
        ad = BRepAdaptor_Surface(F)
        if not ad.IsUPeriodic():
            return False
        b = _BRepTools.BRepTools.UVBounds_s(F)
        return b[1] - b[0] > ad.UPeriod() + 1e-3
    except Exception:
        return False


def _face_strays(F, defl: float) -> bool:
    """A copy of F tessellated at defl: a triangle whose centre is off F's
    surface by more than ten times defl (the face covers a strip of its
    surface twice and the tessellation bridges it - see _read_back_check).
    ⚠️ AT THE FINE ANGLE TOO: test20's countersink, 1.1 turns from one end of
    its boundary to the other, came out right at 0.12 rad and above and
    five times its area at 0.1, whatever the deflection: its hole capped in
    every viewer."""
    from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf

    if not _face_meshes(copy_shape(F), 10.0 * defl, 0.1):
        return True
    G = td_Face(copy_shape(F))
    _st(_m("BRepTools").BRepTools, "Clean")(G)
    _BRepMesh.BRepMesh_IncrementalMesh(G, float(defl), False, 0.5, True)
    loc = TopLoc_Location()
    t = bt_Triangulation(G, loc)
    if t is None or t.NbTriangles() == 0:
        return False
    P = np.array([[t.Node(i).X(), t.Node(i).Y(), t.Node(i).Z()] for i in range(1, t.NbNodes() + 1)])
    T = np.array([t.Triangle(i).Get() for i in range(1, t.NbTriangles() + 1)]) - 1
    C = P[T].mean(axis=1)
    surf = _st(BRep_Tool, "Surface")(G)
    # (the triangles with the longest sides first: a bridge is long)
    L = np.max(np.linalg.norm(P[T] - P[np.roll(T, 1, axis=1)], axis=2), axis=1)
    for k in np.argsort(-L)[:200]:
        pr = GeomAPI_ProjectPointOnSurf(_mk_pnt(C[k]), surf)
        if pr.NbPoints() and pr.LowerDistance() > 10.0 * defl:
            return True
    return False


def _lost_faces(shape, ri, tol: float) -> Set[int]:
    """Faces of shape (explore order) with no face of the same surface type
    within tol (centroid of the vertices) in the read-back ri."""
    def sig(sh):
        return [(int(face_surface_type(f)), face_vertices(f).mean(axis=0)) for f in explore(sh, TopAbs_FACE)]
    got: Dict[int, List[np.ndarray]] = defaultdict(list)
    for t, c in sig(ri):
        got[t].append(c)
    lost = set()
    for i, (t, c) in enumerate(sig(shape)):
        cs = got.get(t)
        if not cs or float(np.linalg.norm(np.array(cs) - c, axis=1).min()) > tol:
            lost.add(i)
    return lost


def _plane_crossing(A, B, P_v, fmap, reach: float, hits: list, a: int, b: int) -> bool:
    """Where the pcurves of two edges (fix_crossing_vertices' tuples) cross
    on a planar face they share, near the vertex P_v: appended to hits as
    (distance, a, b, point, ua, ub); True if one was found."""
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d

    for fi in sorted(A[6] & B[6]):
        F = td_Face(fmap.FindKey(fi))
        if BRepAdaptor_Surface(F, False).GetType() != GeomAbs_Plane:
            continue
        try:
            ta = np.linspace(A[8][0], A[8][1], 200)
            tb = np.linspace(B[8][0], B[8][1], 200)
            ca, cb = BRepAdaptor_Curve2d(A[0], F), BRepAdaptor_Curve2d(B[0], F)
            Qa = np.array([[p.X(), p.Y()] for p in (ca.Value(float(t)) for t in ta)])
            Qb = np.array([[p.X(), p.Y()] for p in (cb.Value(float(t)) for t in tb)])
        except Exception:
            continue
        ra, sa = Qa[:-1], Qa[1:] - Qa[:-1]
        rb, sb = Qb[:-1], Qb[1:] - Qb[:-1]
        # every segment of one against every segment of the other
        den = sa[:, None, 0] * sb[None, :, 1] - sa[:, None, 1] * sb[None, :, 0]
        dq = rb[None, :, :] - ra[:, None, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            s = (dq[..., 0] * sb[None, :, 1] - dq[..., 1] * sb[None, :, 0]) / den
            t = (dq[..., 0] * sa[:, None, 1] - dq[..., 1] * sa[:, None, 0]) / den
        ok = np.isfinite(s) & np.isfinite(t) & (s >= 0.0) & (s <= 1.0) & (t >= 0.0) & (t <= 1.0)
        cand = []
        for i, j in zip(*np.nonzero(ok)):
            cand.append((float(ta[i] + s[i, j] * (ta[i + 1] - ta[i])), float(tb[j] + t[i, j] * (tb[j + 1] - tb[j]))))
        # (or one's end ON the other: test12's 13.8 mm edge starts 2.1e-4
        # off the vertex, right on the 5.3 mm one running past it - a T that
        # touches, no crossing to find)
        near_tol = max(float(bt_Tolerance(A[0])), float(bt_Tolerance(B[0])), 1e-7)
        for Q0, T0, R_, S_, TR, mine in ((Qb, tb, ra, sa, ta, 1), (Qa, ta, rb, sb, tb, 0)):
            e_ = 0 if (B if mine else A)[4] else -1
            p = Q0[e_]
            L2 = np.maximum(np.einsum("ij,ij->i", S_, S_), 1e-300)
            w = np.clip(np.einsum("ij,ij->i", p - R_, S_) / L2, 0.0, 1.0)
            dd = np.linalg.norm(R_ + w[:, None] * S_ - p, axis=1)
            k = int(np.argmin(dd))
            if dd[k] <= near_tol:
                u_other = float(TR[k] + w[k] * (TR[k + 1] - TR[k]))
                cand.append((u_other, float(T0[e_])) if mine else (float(T0[e_]), u_other))
        found = False
        for ua, ub in cand:
            if not (A[2] <= ua <= A[3] and B[2] <= ub <= B[3]):
                continue
            qa, qb = A[1].Value(ua), B[1].Value(ub)
            X = 0.5 * (np.array([qa.X(), qa.Y(), qa.Z()]) + np.array([qb.X(), qb.Y(), qb.Z()]))
            dv = float(np.linalg.norm(X - P_v))
            if 1e-6 < dv < reach:
                hits.append((dv, a, b, X, ua, ub))
                found = True
        if found:
            return True
    return False


def fix_crossing_vertices(shape, faces, reach: float = 5e-3) -> int:
    """
    ⚠️ VALID IN MEMORY, SELF-INTERSECTING ONCE WRITTEN. Where two edges of a
    face reach their vertex at a narrow angle - a straight wall running into
    an arc, two arcs in a row, or the cusp where a line and an arc arrive
    from the same side - a small gap between the two curves makes them
    CROSS away from the vertex: gap/sin(angle), sqrt(2 R gap) when tangent
    (2.5e-4 from a gap of 3e-8 on test12). In memory the
    vertex's tolerance covers the crossing and BRepCheck is happy; STEP
    keeps no tolerance, the reader gives that vertex 1e-7, and the face
    reads back SelfIntersectingWire (test12: four faces, the whole part
    invalid, with or without pcurves). The vertex is moved TO the crossing
    and the two edges end there: the other edges at that vertex keep a gap
    instead, which the reader covers by itself (it raises a vertex's
    tolerance over a gap, never over a crossing).
    Only the vertices of `faces`; returns how many moved.
    """
    from OCP.GeomAPI import GeomAPI_ExtremaCurveCurve
    bb = BRep_Builder()
    vmap_e = TopTools_IndexedDataMapOfShapeListOfShape()
    te_MapAncestors(shape, TopAbs_VERTEX, TopAbs_EDGE, vmap_e)
    emap_f = edge_face_map(shape)
    fmap = TopTools_IndexedMapOfShape()
    te_MapShapes(shape, TopAbs_FACE, fmap)
    verts = TopTools_IndexedMapOfShape()
    for f in faces:
        te_MapShapes(f, TopAbs_VERTEX, verts)
    # (not only tangent pairs: a vertex 1.06e-4 off an arc that meets the
    # next one at 18 degrees makes them cross gap/sin = 3.4e-4 away)
    cos_t = math.cos(math.radians(80.0))
    moved = 0
    for iv in range(1, _size(verts) + 1):
        V = td_Vertex(verts.FindKey(iv))
        if vmap_e.FindIndex(V) == 0:
            continue
        P_v = vpos(V)
        es = []
        for e in _iter_list(vmap_e.FindFromKey(V)):
            e = td_Edge(e)
            if bt_Degenerated(e) or any(e.IsSame(x[0]) for x in es) or te_FirstVertex(e).IsSame(te_LastVertex(e)):
                continue
            c, c0, c1 = edge_curve(e)
            if c is None:
                continue
            first = te_FirstVertex(e).IsSame(V)
            p_, v_ = gp_Pnt(), gp_Vec()
            c.D1(c0 if first else c1, p_, v_)
            d_ = np.array([v_.X(), v_.Y(), v_.Z()]) * (1.0 if first else -1.0)
            nd = float(np.linalg.norm(d_))
            if nd < 1e-12:
                continue
            fs = {fmap.FindIndex(f) for f in _iter_list(emap_f.FindFromKey(e))}
            line = BRepAdaptor_Curve(e).GetType() == GeomAbs_Line
            L = max(edge_length(e), 1e-12)
            fr = min(1.0, reach / L)
            near = (c0, c0 + fr * (c1 - c0)) if first else (c1 - fr * (c1 - c0), c1)
            es.append((e, c, c0, c1, first, d_ / nd, fs, line, near))
        hits = []
        for a in range(len(es)):
            for b in range(a + 1, len(es)):
                A, B = es[a], es[b]
                if not (A[6] & B[6]):
                    continue
                # ⚠️ IN THE PLANE, NOT IN SPACE. Two straight edges of a
                # planar face meeting at a right angle (test12: 5.3 and 13.8
                # mm at a corner of an inclined plane) read back each a hair
                # off the plane, skew: in space they never meet, but their
                # pcurves cross 2e-4 from the vertex, past its 2.2e-4 once the
                # reader rebuilt them - SelfIntersectingWire. On a planar face
                # the crossing is looked for in its (u, v), any angle, lines
                # too.
                if _plane_crossing(A, B, P_v, fmap, reach, hits, a, b):
                    continue
                if (A[7] and B[7]) or abs(float(A[5] @ B[5])) < cos_t:
                    continue
                try:
                    # (parallel curves have no isolated extremum: Points raises,
                    # and the pair is skipped)
                    ex = GeomAPI_ExtremaCurveCurve(A[1], B[1], A[8][0], A[8][1], B[8][0], B[8][1])
                    for n in range(1, ex.NbExtrema() + 1):
                        if ex.Distance(n) > 1e-7:
                            continue
                        q1, q2 = gp_Pnt(), gp_Pnt()
                        ex.Points(n, q1, q2)
                        X = np.array([q1.X(), q1.Y(), q1.Z()])
                        ua, ub = ex.Parameters(n)
                        dv = float(np.linalg.norm(X - P_v))
                        if 1e-6 < dv < reach and A[2] < ua < A[3] and B[2] < ub < B[3]:
                            hits.append((dv, a, b, X, ua, ub))
                except Exception:
                    continue
        if not hits:
            continue
        dv, a, b, X, ua, ub = min(hits, key=lambda h: h[0])
        for (e, c, c0, c1, first, *_), u in ((es[a], ua), (es[b], ub)):
            if first:
                bb.Range(e, float(u), c1)
            else:
                bb.Range(e, c0, float(u))
        gap = 0.0
        for e, c, *_ in es:
            c, c0, c1 = edge_curve(e)
            for u in (c0, c1):
                q = c.Value(u)
                g = float(np.linalg.norm(np.array([q.X(), q.Y(), q.Z()]) - X))
                if g < 10.0 * reach:
                    gap = max(gap, g)
        tol = max(1.2 * gap, float(bt_Tolerance(V)) if gap > 0 else 1e-7, 1e-7)
        bb.UpdateVertex(V, gp_Pnt(*map(float, X)), tol)
        for (e, c, c0, c1, first, *_), u in ((es[a], ua), (es[b], ub)):
            bb.UpdateVertex(V, float(u), e, tol)
        moved += 1
    return moved


def _unfold_spikes(shape, faces) -> int:
    """
    ⚠️ A BORDER THAT GOES TWICE OVER ITSELF WHERE THE READER CUT THE FACE NEXT DOOR. Where a face narrows to less than its
    edges' tolerances (0.065 mm against 0.07, a fillet of test14) the STEP reader takes its two sides for touching and
    cuts it there: the straight edge on the other side - a plane's - is split at a vertex past its own end, and the last
    0.006 mm of the piece before belong to the short piece after it as well, its ends the wrong way round. The plane, 1492 mm2 and right, came back
    SelfIntersectingWire, and the whole conversion (927 CAD faces whole) was thrown away for one with 602.
    On the planar `faces` a straight edge lying on the one next to it, no longer than the tolerance of their vertex, is
    turned the right way round: the other ends short of it, and it goes on from there. Nothing leaves the
    line, no face or edge is lost. Works on shape in place; returns how many were turned.
    """
    ef = edge_face_map(shape)
    bb, fx, n = BRep_Builder(), _ShapeFix.ShapeFix_Edge(), 0

    def ends(e):
        c, c0, c1 = edge_curve(e)
        return [np.array([q.X(), q.Y(), q.Z()]) for q in (c.Value(c0), c.Value(c1))]

    for f in faces:
        if BRepAdaptor_Surface(f, False).GetType() != GeomAbs_Plane:
            continue
        at = TopTools_IndexedDataMapOfShapeListOfShape()
        te_MapAncestors(f, TopAbs_VERTEX, TopAbs_EDGE, at)
        for i in range(1, _size(at) + 1):
            V = td_Vertex(at.FindKey(i))
            es = [td_Edge(e) for e in _iter_list(at.FindFromIndex(i))]
            if len(es) != 2 or es[0].IsSame(es[1]) or any(bt_Degenerated(e) or BRepAdaptor_Curve(e).GetType() != GeomAbs_Line for e in es):
                continue
            # (B: the short one, back over A)
            B, A = sorted(es, key=edge_length)
            a_first, b_first = te_FirstVertex(A).IsSame(V), te_FirstVertex(B).IsSame(V)
            pa, pb = ends(A), ends(B)
            tip, far = (pa[0], pa[1]) if a_first else (pa[1], pa[0])
            # (where B goes on from: its end off the tip, whatever the vertex the reader gave it)
            W = max(pb, key=lambda p: float(np.linalg.norm(p - tip)))
            La, Lb = float(np.linalg.norm(tip - far)), float(np.linalg.norm(tip - W))
            tol = float(bt_Tolerance(V))
            if not 1e-7 < Lb < min(tol, La):
                continue
            d = (tip - far) / La
            s = float((W - far) @ d)
            if not 0.0 < s < La or min(float(np.linalg.norm(p - tip)) for p in pb) > 1e-2 * Lb or float(np.linalg.norm(far + s * d - W)) > 1e-2 * Lb:
                continue
            Q = far + (s - min(0.5 * s, Lb)) * d
            _, c0, c1 = edge_curve(A)
            u = float(np.linalg.norm(Q - pa[0])) / La * (c1 - c0) + c0
            bb.Range(A, *((u, c1) if a_first else (c0, u)))
            P0, P1 = (Q, W) if b_first else (W, Q)
            L = float(np.linalg.norm(P1 - P0))
            bb.UpdateEdge(B, Geom_Line(gp_Pnt(*map(float, P0)), gp_Dir(*map(float, (P1 - P0) / L))), float(bt_Tolerance(B)))
            bb.Range(B, 0.0, L)
            for g in _iter_list(ef.FindFromKey(B)):
                g = td_Face(g)
                if fx.FixRemovePCurve(B, g):
                    fx.FixAddPCurve(B, g, False)
            fx.FixSameParameter(B)
            bb.UpdateVertex(V, max(tol, 1.01 * float(np.linalg.norm(Q - vpos(V)))))
            n += 1
    return n


def _ring_island(es, nb, ef, gone, max_faces: int = 3):
    """The faces (at most max_faces, one wire each) filling an inner ring
    whose edges es have the single other faces nb: together bounded by the
    ring alone - every other edge of theirs between two of them. None if
    they aren't (or one is already gone)."""
    isl = []
    for x in nb:
        if not any(x[0].IsSame(g) for g in isl):
            isl.append(x[0])
    if len(isl) > max_faces or any(L.IsSame(g) for L in isl for g in gone):
        return None
    for L in isl:
        if count_sub(L, TopAbs_WIRE) != 1:
            return None
        for e in explore(L, TopAbs_EDGE):
            e = td_Edge(e)
            if any(e.IsSame(r) for r in es):
                continue
            fs_ = list(_iter_list(ef.FindFromKey(e)))
            if len(fs_) != 2 or not all(any(g.IsSame(h) for h in isl) for g in fs_):
                return None
    return [td_Face(L) for L in isl]


def remove_lens_holes(shape, faces, max_dev: float, max_edges: Optional[int] = None):
    """
    ⚠️ A LENS-SHAPED HOLE TOUCHING THE FACE'S RIM. A facet cut by an exact
    curve can end up as a planar sliver bounded by two edges only - the
    exact arc and the mesh's chord - sitting as an inner ring of the curved
    face around it (test12: two cylinders, slivers of 0.008 and 0.002 mm2
    between an ellipse and its chord). When that ring touches the outer one
    at a vertex the face is valid in memory and reads back from STEP as
    IntersectingWires. The sliver goes, and the face covers it with its
    own surface: the ring's edges must lie within max_dev of it (the lens
    is that thin), so nothing moves further than that.
    ⚠️ AND A LONE FACET. The same with one triangle of the mesh left inside
    a curved face, its corner on the face's rim (test14: ten faces, islands
    of 0.003-0.3 mm2 within 1e-3..3e-2 of the surface around them): any
    inner ring whose other side is a face bounded by that ring alone - and
    its inside within max_dev of the surface too, not only its rim (test12
    has a facet so: covered, the part lost 2 mm3). max_edges: rings of at
    most that many edges.
    ⚠️ OR TWO OF THEM. A ring can be filled by a few faces that together
    have no other border (test12: a cylinder's hole between an ellipse and
    its 0.83 mm chord, filled by a 0.0097 mm2 lens and a 0.0009 mm2 sliver,
    touching the outer wire at a point - IntersectingWires, the only
    invalid face left): they go together, up to three (_ring_island).
    Only `faces` (those that read back broken). Returns (shape, removed).
    """
    GeomAPI_ProjectPointOnSurf = _m("GeomAPI").GeomAPI_ProjectPointOnSurf
    ef = edge_face_map(shape)
    fmap = TopTools_IndexedMapOfShape()
    te_MapShapes(shape, TopAbs_FACE, fmap)
    rs = BRepTools_ReShape()
    gone = []
    bb = BRep_Builder()
    for F in faces:
        F = td_Face(F)
        # (the wires as stored, from the face taken FORWARD: explored from a
        # reversed face they come out reversed, and the new face, reversed
        # in turn, had them both ways - BadOrientationOfSubshape)
        Ff = td_Face(F.Oriented(TopAbs_FORWARD))
        ws = [td_Wire(w) for w in explore(Ff, TopAbs_WIRE)]
        if len(ws) < 2:
            continue
        outer = _BRepTools.BRepTools.OuterWire_s(Ff)
        keep, drop = [], []
        for w in ws:
            es = [td_Edge(e) for e in explore(w, TopAbs_EDGE)]
            lens = None
            if not w.IsSame(outer) and 2 <= len(es) <= (max_edges or len(es)):
                nb = [[g for g in _iter_list(ef.FindFromKey(e)) if not g.IsSame(F)] for e in es]
                isl = _ring_island(es, nb, ef, gone) if all(len(x) == 1 for x in nb) else None
                if isl is not None:
                    srf = BRep_Tool.Surface_s(F)
                    dev = 0.0
                    Q = []
                    for L in isl:
                        for e in explore(L, TopAbs_EDGE):
                            c, c0, c1 = edge_curve(td_Edge(e))
                            if c is not None:
                                Q.extend(c.Value(float(u)) for u in np.linspace(c0, c1, 9))
                        if count_sub(L, TopAbs_EDGE) > 2:
                            # (a facet's inside: towards its centre from every corner)
                            V = face_vertices(L)
                            m = V.mean(axis=0)
                            Q.extend(gp_Pnt(*map(float, m + t * (p - m))) for p in V for t in (0.0, 0.5))
                    for q in Q:
                        pr = GeomAPI_ProjectPointOnSurf(q, srf)
                        dev = max(dev, pr.LowerDistance() if pr.NbPoints() else math.inf)
                    if dev <= max_dev:
                        lens = isl
            if lens is None:
                keep.append(w)
            else:
                drop.extend(lens)
        if not drop:
            continue
        # (the raw surface and its location: Surface_s(F) alone is the surface
        # already moved, and moved again by the location it came out at the
        # wrong place, with no pcurve of its edges on it - test14 reads back
        # with located faces, test12 didn't)
        loc = TopLoc_Location()
        srf0 = BRep_Tool.Surface_s(F, loc)
        F2 = TopoDS_Face()
        bb.MakeFace(F2, srf0, loc, float(bt_Tolerance(F)))
        for w in keep:
            bb.Add(F2, w)
        F2.Orientation(F.Orientation())
        rs.Replace(F, F2)
        for L in drop:
            rs.Remove(L)
            gone.append(L)
    if not gone:
        return shape, 0
    return rs.Apply(shape), len(gone)


def _join_arc_ends(faces) -> int:
    """
    The circular arcs of these faces redrawn, in place, through ends they share
    with the next edge (the mean of the two arcs' ends, or the other edge's)
    and their own midpoint: how many.
    ⚠️ TWO ARCS INTO A NARROW TIP CROSS BEFORE IT. test9's lens between an
    r 400 and an r 82 arc, 9.6 mm long and 0.11 wide: they end 6.6e-4 mm apart
    at the vertex, the wrong way round, and cross 0.014 before it. Ending them
    at the crossing (fix_crossing_vertices) mended the lens and broke the
    56 mm2 face beside it. Two circles through the same two points don't meet
    anywhere else, and each moves by half the gap.
    """
    bb = BRep_Builder()
    pt = lambda c, t: np.array([c.Value(float(t)).X(), c.Value(float(t)).Y(), c.Value(float(t)).Z()])
    n = 0
    for f in faces:
        ends: List[Tuple[object, list]] = []
        arcs = []
        for e in explore(f, TopAbs_EDGE):
            e = td_Edge(e)
            c, a, b = edge_curve(e)
            if c is None or te_FirstVertex(e).IsSame(te_LastVertex(e)):
                continue
            arc = BRepAdaptor_Curve(e).GetType() == GeomAbs_Circle
            to = [None, None]
            if arc:
                arcs.append((e, c, a, b, to))
            for k, (v, t) in enumerate(((te_FirstVertex(e), a), (te_LastVertex(e), b))):
                slot = next((x for x in ends if x[0].IsSame(v)), None)
                if slot is None:
                    slot = (v, [])
                    ends.append(slot)
                slot[1].append((pt(c, t), arc, to, k))
        for v, lst in ends:
            if len(lst) != 2:
                continue
            fixed = [q for q, arc, _, _ in lst if not arc]
            q = fixed[0] if len(fixed) == 1 else 0.5 * (lst[0][0] + lst[1][0])
            if np.linalg.norm(lst[0][0] - lst[1][0]) <= float(bt_Tolerance(v)):
                for _, _, to, k in lst:
                    to[k] = q
        for e, c, a, b, to in arcs:
            P0, M, P1 = (to[0] if to[0] is not None else pt(c, a)), pt(c, 0.5 * (a + b)), (to[1] if to[1] is not None else pt(c, b))
            d = max(float(np.linalg.norm(P0 - pt(c, a))), float(np.linalg.norm(P1 - pt(c, b))))
            u, w = P0 - M, P1 - M
            x = np.cross(u, w)
            xx = float(x @ x)
            if d <= 1e-9 or xx < 1e-20:
                continue
            C = M + np.cross(float(u @ u) * w - float(w @ w) * u, x) / (2.0 * xx)
            ax = np.cross(P0 - C, M - C)
            ax /= np.linalg.norm(ax)
            r = float(np.linalg.norm(M - C))
            ex = (P0 - C) / np.linalg.norm(P0 - C)
            ey = np.cross(ax, ex)
            th = math.atan2(float((P1 - C) @ ey), float((P1 - C) @ ex)) % (2.0 * math.pi)
            # (the start stays at the parameter it had: the pcurves go by it)
            ex = math.cos(a) * ex - math.sin(a) * ey
            circ = Geom_Circle(gp_Ax2(gp_Pnt(*map(float, C)), gp_Dir(*map(float, ax)), gp_Dir(*map(float, ex))), r)
            if max(float(np.linalg.norm(pt(circ, a) - P0)), float(np.linalg.norm(pt(circ, a + th) - P1)), float(np.linalg.norm(pt(circ, a + 0.5 * th) - M))) > 2.0 * d + 1e-7:
                continue
            bb.UpdateEdge(e, circ, float(bt_Tolerance(e)) + 2.0 * d)
            bb.Range(e, float(a), float(a + th))
            n += 1
    return n


def _border_length(face) -> float:
    return sum(edge_length(td_Edge(e)) for e in explore(face, TopAbs_EDGE) if not bt_Degenerated(td_Edge(e)))


def _thinner(face, width: float) -> bool:
    """narrower than width on average (twice its area over its border)"""
    return 2.0 * face_area(face) < width * _border_length(face)


def _flat_cut(P: np.ndarray, Q: np.ndarray) -> Optional[List[Tuple[int, int, int]]]:
    """
    The polygon P (its corners in space, in turn; Q: the same on a sheet, counterclockwise) cut into triangles along its
    diagonals: as few as can be upside down on the sheet (none where the polygon doesn't cross itself, and then they
    cover it once), as thick as can be. None if one has no thickness at all.
    """
    n = len(P)
    if n < 3:
        return None
    cost = np.full((n, n), math.inf)
    cut = np.zeros((n, n), int)
    cost[np.arange(n - 1), np.arange(1, n)] = 0.0
    for s in range(2, n):
        for i in range(n - s):
            j, k = i + s, np.arange(i + 1, i + s)
            a = (Q[k, 0] - Q[i, 0]) * (Q[j, 1] - Q[i, 1]) - (Q[k, 1] - Q[i, 1]) * (Q[j, 0] - Q[i, 0])
            side = np.maximum(np.maximum(np.linalg.norm(P[k] - P[i], axis=1), np.linalg.norm(P[j] - P[k], axis=1)), np.linalg.norm(P[j] - P[i]))
            thick = np.linalg.norm(np.cross(P[k] - P[i], P[j] - P[i]), axis=1) / np.maximum(side, 1e-300)
            c = np.where(thick > 1e-7, np.where(a > 0.0, 1.0, 1e4) / np.maximum(thick, 1e-300), math.inf) + cost[i, k] + cost[k, j]
            m = int(np.argmin(c))
            cost[i, j], cut[i, j] = c[m], k[m]
    if not math.isfinite(cost[0, n - 1]):
        return None
    out, todo = [], [(0, n - 1)]
    while todo:
        i, j = todo.pop()
        if j - i > 1:
            k = int(cut[i, j])
            out.append((i, k, j))
            todo += [(i, k), (k, j)]
    return out


def _wire_loops(F) -> Optional[list]:
    """the border of a face of one wire as loops of (edge, its first vertex, its end) passing by each vertex once - a
    wire that touches itself comes apart in as many; None if it isn't closed or an edge is in it twice"""
    vm = TopTools_IndexedMapOfShape()
    es = []
    for e in explore(F, TopAbs_EDGE):
        e = td_Edge(e)
        if bt_Degenerated(e):
            continue
        a, b = te_FirstVertex(e), te_LastVertex(e)
        if e.Orientation() == TopAbs_REVERSED:
            a, b = b, a
        if any(e.IsSame(x[0]) for x in es):
            return None
        es.append((e, vm.Add(a), vm.Add(b)))
    if count_sub(F, TopAbs_WIRE) != 1 or len(es) < 3:
        return None
    left, cur, loops, trail = list(range(1, len(es))), 0, [], []
    while True:
        trail.append(cur)
        end = es[cur][2]
        t = next((k for k, q in enumerate(trail) if es[q][1] == end), None)
        if t is not None:
            loops.append([es[q] for q in trail[t:]])
            trail = trail[:t]
        nxt = [q for q in left if es[q][1] == end]
        if not nxt:
            break
        cur = min(nxt, key=lambda q: (q - cur) % len(es))
        left.remove(cur)
    return loops if not left and not trail else None


def _flat_again(shape, faces, max_dev: float):
    """
    These faces of the part, slivers with a border of straight edges, as flat triangles between the vertices of that
    border: (part, how many).
    """
    Curve2d, OnSurf = _m("BRepAdaptor").BRepAdaptor_Curve2d, _m("GeomAPI").GeomAPI_ProjectPointOnSurf
    bb, rs, n = BRep_Builder(), BRepTools_ReShape(), 0
    for F in faces:
        F = td_Face(F)
        loops = _wire_loops(F)
        if loops is None or any(len(L) < 3 for L in loops):
            continue
        if any(BRepAdaptor_Curve(e).GetType() != GeomAbs_Line for L in loops for e, _, _ in L):
            continue
        srf, sgn = BRep_Tool.Surface_s(F), -1.0 if F.Orientation() == TopAbs_REVERSED else 1.0
        made = []
        for L in loops:
            V = [te_LastVertex(e) if e.Orientation() == TopAbs_REVERSED else te_FirstVertex(e) for e, _, _ in L]
            P = np.array([vpos(v) for v in V])
            ends = []
            for e, _, _ in L:
                c = Curve2d(e, F)
                q = [c.Value(c.FirstParameter()), c.Value(c.LastParameter())]
                ends.append([(x.X(), x.Y()) for x in (q[::-1] if e.Orientation() == TopAbs_REVERSED else q)])
            E = np.array(ends)
            Q = 0.5 * (E[:, 0] + np.roll(E[:, 1], 1, axis=0))
            tri = _flat_cut(P, Q * np.array([sgn, 1.0]))
            if tri is None:
                break
            for i, j, _ in ((i, j, k) for a, b, c in tri for i, j, k in ((a, b, c), (b, c, a), (c, a, b)) if abs(i - j) not in (1, len(P) - 1)):
                pr = OnSurf(gp_Pnt(*map(float, 0.5 * (P[i] + P[j]))), srf)
                if pr.NbPoints() and pr.LowerDistance() > max_dev:
                    tri = None
                    break
            if tri is None:
                break
            sides = {}
            for k, (e, _, _) in enumerate(L):
                sides[(k, (k + 1) % len(L))] = e
            for t in tri:
                w = TopoDS_Wire()
                bb.MakeWire(w)
                for i, j in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                    e = sides.get((i, j))
                    if e is None:
                        e = BRepBuilderAPI_MakeEdge(td_Vertex(V[i].Oriented(TopAbs_FORWARD)), td_Vertex(V[j].Oriented(TopAbs_FORWARD))).Edge()
                        sides[(j, i)] = td_Edge(e.Reversed())
                    bb.Add(w, e)
                w.Closed(True)
                nrm = np.cross(P[t[1]] - P[t[0]], P[t[2]] - P[t[0]])
                f = BRepBuilderAPI_MakeFace(_gp.gp_Pln(gp_Pnt(*map(float, P[t[0]])), gp_Dir(*map(float, nrm))), w, False).Face()
                made.append(f)
        else:
            if made and not any(check_detail(f) for f in made):
                C = TopoDS_Compound()
                bb.MakeCompound(C)
                for f in made:
                    bb.Add(C, f)
                rs.Replace(F, C)
                n += 1
    return (rs.Apply(shape), n) if n else (shape, 0)


def _came_back(shape, broken: Sequence[np.ndarray], width: float) -> list:
    """for each broken face of the file (its vertices) the part's face it was, most of the vertices of each on the
    other's; None if there is none"""
    from scipy.spatial import cKDTree

    faces = [(td_Face(f), face_vertices(f)) for f in explore(shape, TopAbs_FACE)]
    got = []
    for V in broken:
        lo, hi = V.min(axis=0) - width, V.max(axis=0) + width
        tree, best = cKDTree(V), (0.5, None)
        for f, W in faces:
            if (W.min(axis=0) < lo).any() or (W.max(axis=0) > hi).any():
                continue
            m = min(float((tree.query(W)[0] < 0.25 * width).mean()), float((cKDTree(W).query(V)[0] < 0.25 * width).mean()))
            if m > best[0]:
                best = (m, f)
        got.append(best[1])
    return got


SLIVER_AGAIN = 20.0  # widths of a sliver: a broken face up to there goes back to triangles, once nothing else mends it


def _flat_slivers(shape, broken: Sequence[np.ndarray], width: float, again: Sequence[np.ndarray] = ()):
    """
    ⚠️ THINNER THAN THE TOLERANCE, A FACE IS NOTHING BUT TROUBLE. Where test19's triangles fold on themselves the
    segmentation laid a free-form sheet on 44 of them, 0.5 mm long and 3e-4 wide, its two rims crossing: valid in memory
    under its vertices' tolerances, never again once written, whatever was done to the arcs around it - and for its
    0.0004 mm2 the whole part was converted again the other way. The CAD has no face thinner than the tolerance: the
    broken ones go back to flat triangles, each valid by itself. Returns (part, how many).
    again: of the broken ones those no other arcs mended: up to SLIVER_AGAIN times as wide. (A face of 0.005 mm2 in
    test19, 0.009 wide, lost the whole conversion: 717 CAD faces whole instead of 1,316.)
    """
    # (a triangle stays: there is nothing simpler to make of it)
    slivers = []
    last = {id(V) for V in again}
    for V, f in zip(broken, _came_back(shape, broken, width)):
        if f is not None and len(face_vertices(f)) > 3 and _thinner(f, width * (SLIVER_AGAIN if id(V) in last else 1.0)) and not any(f.IsSame(g) for g in slivers):
            slivers.append(f)
    new, n = _flat_again(shape, slivers, 2.0 * width) if slivers else (shape, 0)
    if not n:
        return shape, 0
    v = shape_volume(shape)
    if not is_valid(new) or count_free_edges(new) > count_free_edges(shape) or abs(shape_volume(new) - v) > max(1e-4 * abs(v), 1e-3):
        Log.debug(f"{n} slivers as flat triangles refused: {', '.join(check_detail(new, 3)) or 'open, or another volume'}")
        return shape, 0
    return new, n


def _mend_for_step(ri, bad, max_dev: float, v_ref: float, part=None):
    """
    The part AS READ BACK (ri), with the faces that came back invalid (bad:
    indices in ri) mended: vertices moved to their edges' crossing, lens
    slivers removed (part: the one in memory). It works on what the reader sees - its own curves and
    ranges - rather than on the part in memory, whose tolerances hid the
    problem. None unless it leaves fewer invalid faces, no new one, no free
    edge and the volume of the part in memory (v_ref).
    """
    try:
        faces = [td_Face(f) for f in explore(ri, TopAbs_FACE)]
        sel = [faces[i] for i in sorted(bad) if i < len(faces)]
        if not sel:
            return None
        nbad = lambda sh: sum(1 for f in explore(sh, TopAbs_FACE) if check_detail(td_Face(f)))
        b0, f0 = nbad(ri), count_free_edges(ri)
        # (the spikes first, and alone if they were all there was)
        n_s = _unfold_spikes(ri, sel)
        n = fix_crossing_vertices(ri, sel) if not n_s or any(check_detail(f) for f in sel) else 0
        # the most mending first, then less: lone facets and lenses, lenses
        # only, the vertices alone (each one checked on its own - one island
        # too many mustn't throw away the vertices that were right)
        tried, cands = set(), []
        for me in (None, 2):
            cp, nl = remove_lens_holes(ri, [f for f in sel if check_detail(f)], max_dev, me)
            if nl and nl not in tried:
                tried.add(nl)
                cands.append((cp, nl))
        if n or n_s:
            cands.append((ri, 0))
        for cp, nl in cands:
            b1, f1 = nbad(cp), count_free_edges(cp)
            # (the volume of a part with an invalid face is no measure: test12
            # with one left read 44091 for 44160 - checked once all are valid;
            # and the file itself reads back 1-2 mm3 off the part in memory,
            # 5e-5 - a face turned inside out costs 70 on test12, 1000 on
            # test14)
            v0 = v_ref
            v1 = shape_volume(cp) if b1 == 0 else v0
            if part is not None and abs(v1 - v0) > max(1e-4 * abs(v0), 1e-3):
                # (the default integral's noise: test19 read 15563.8 for 15561.2, both 15551.2 - as in snap_arcs)
                v0, v1 = shape_volume_exact(part), shape_volume_exact(cp)
            if b1 >= b0 or f1 > f0 or abs(v1 - v0) > max(1e-4 * abs(v0), 1e-3):
                Log.debug(f"STEP mending refused: invalid faces {b0} -> {b1}, free edges {f0} -> {f1}, volume {v0:.4f} -> {v1:.4f}")
                continue
            Log.debug(f"STEP mending: {n_s} edges over the one before unfolded, {n} vertices moved to their edges' crossing, {nl} lens slivers and lone facets removed, invalid faces {b0} -> {b1}")
            return cp
        return None
    except Exception as ex:
        Log.debug(f"STEP mending failed: {type(ex).__name__}: {ex}")
        return None


def drop_stray_degenerate(shape):
    """
    ⚠️ A DEGENERATE EDGE WHERE THE SURFACE ISN'T. A degenerate edge (a
    point in 3D, a segment in (u,v)) belongs where the surface collapses: a
    sphere's pole, a cone's apex. On test14 the engine closed the wire of a
    0.33 mm2 face of a spindle torus (R 30.36 r 30.32, the face near the
    inner equator, 0.05 mm from the axis) with one: valid in memory, but the
    STEP reader made a wire of its own out of it and the face came back as
    the whole torus less a hole - 36,342 mm2, 57 mm off the mesh. On a plane,
    a cylinder or a torus with R > r nothing collapses: those edges go, the
    wire stays closed through their vertex. Kept only if no edge comes free
    and a valid part stays valid. Returns (shape, edges removed).
    ⚠️ ON A B-SPLINE TOO, WHERE IT ISN'T AT A POLE: the reader's caps over
    a gap between two pcurves (see _close_pcurve_gaps), a micron long where
    a pole's edge has no length whatever its span in (u, v).
    """
    def cap(ad, e, f) -> bool:
        from OCP.BRepAdaptor import BRepAdaptor_Curve2d

        c = BRepAdaptor_Curve2d(e, f)
        a, b = (c.Value(t) for t in (c.FirstParameter(), c.LastParameter()))
        P, Du, Dv = gp_Pnt(), gp_Vec(), gp_Vec()
        ad.D1(0.5 * (a.X() + b.X()), 0.5 * (a.Y() + b.Y()), P, Du, Dv)
        flat = abs(b.X() - a.X()) * Du.Magnitude() + abs(b.Y() - a.Y()) * Dv.Magnitude()
        return flat > 0.0 and ad.Value(a.X(), a.Y()).Distance(ad.Value(b.X(), b.Y())) > 0.1 * flat

    rs = BRepTools_ReShape()
    n = 0
    for f in explore(shape, TopAbs_FACE):
        f = td_Face(f)
        ad = BRepAdaptor_Surface(f, True)
        t = ad.GetType()
        free = t == _GeomAbs.GeomAbs_BSplineSurface
        if not (free or t in (GeomAbs_Plane, GeomAbs_Cylinder) or (t == GeomAbs_Torus and ad.Torus().MajorRadius() > ad.Torus().MinorRadius())):
            continue
        for e in explore(f, TopAbs_EDGE):
            e = td_Edge(e)
            if bt_Degenerated(e) and (not free or cap(ad, e, f)):
                rs.Remove(td_Edge(e.Oriented(TopAbs_FORWARD)))
                n += 1
    if not n:
        return shape, 0
    try:
        new = rs.Apply(shape)
    except Exception:
        return shape, 0
    if count_free_edges(new) > count_free_edges(shape) or (is_valid(shape) and not is_valid(new)):
        return shape, 0
    return new, n


def _close_pcurve_gaps(f) -> int:
    """
    The ends of face f's pcurves moved onto one point (u, v) at each vertex
    (their mean): the number of ends moved, 0 if none needed to or if the
    face came out invalid (then every pcurve is put back).
    ⚠️ A GAP IN (u, v) THAT A TOLERANCE COVERS IN MEMORY IS A POLE IN THE
    FILE. On a closed section of test18's window a 41x36 patch over a
    round's corner met a circle - the edge of a round, 7e-3 off the patch -
    whose pcurve ended 0.001 in (u, v) from the next line's: 1.2 microns on
    the surface, under the 5e-3 the file declares as its precision. The
    reader takes two ends that close in space and that far apart in the
    parameters for a singularity, closes the gap with a degenerated edge,
    and the mesher gives up on the face: a hole of 16 mm2 in every viewer,
    with pcurves in the file or without. With the ends on one point it read
    back whole both ways.
    """
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d

    g2c = _m("Geom2dConvert").Geom2dConvert
    ends: List[Tuple[object, list]] = []
    for e in explore(f, TopAbs_EDGE):
        e = td_Edge(e)
        if bt_Degenerated(e):
            continue
        try:
            ad = BRepAdaptor_Curve2d(e, f)
            # (a seam has two pcurves on f, and UpdateEdge would leave it one)
            if _st(BRep_Tool, "IsClosed")(e, f):
                return 0
        except Exception:
            return 0
        a, b = ad.FirstParameter(), ad.LastParameter()
        for v, t in ((_st(_TopExp.TopExp, "FirstVertex")(e), a), (_st(_TopExp.TopExp, "LastVertex")(e), b)):
            q = ad.Value(t)
            slot = next((x for x in ends if x[0].IsSame(v)), None)
            if slot is None:
                slot = (v, [])
                ends.append(slot)
            slot[1].append((e, t, t == a, np.array([q.X(), q.Y()])))
    bld = BRep_Builder()
    old: List[Tuple[object, object]] = []
    n = 0
    for _, lst in ends:
        if len(lst) < 2:
            continue
        tgt = np.mean([x[3] for x in lst], axis=0)
        for e, t, start, q in lst:
            if float(np.linalg.norm(q - tgt)) <= 1e-12:
                continue
            try:
                c = _st(BRep_Tool, "CurveOnSurface")(e, f, 0.0, 0.0)
            except Exception:
                c = None
            if c is None:
                continue
            ad = BRepAdaptor_Curve2d(e, f)
            a, b = ad.FirstParameter(), ad.LastParameter()
            try:
                bs = g2c.CurveToBSplineCurve_s(c)
                k = bs.NbPoles()
                i = 1 if start else k
                P_, Q_ = bs.Pole(i), bs.Value(t)
                to = gp_Pnt2d(float(tgt[0]), float(tgt[1]))
                if abs(bs.FirstParameter() - a) < 1e-12 and abs(bs.LastParameter() - b) < 1e-12 and abs(P_.X() - Q_.X()) + abs(P_.Y() - Q_.Y()) < 1e-12:
                    bs.SetPole(i, to)
                else:
                    bs.MovePoint(t, to, 1 if start else max(1, k - 1), min(k, 2) if start else k)
            except Exception:
                continue
            old.append((e, c))
            # (the end moved by a micron may pass a tolerance the edge already filled: test19's circle, 4.4e-3 off its
            # fillet under 4.1e-3, came out invalid and kept its gap)
            tol, surf, g = float(bt_Tolerance(e)), _st(BRep_Tool, "Surface")(f), BRepAdaptor_Curve(e)
            off = max(surf.Value(q.X(), q.Y()).Distance(g.Value(x)) for q, x in ((bs.Value(x), x) for x in np.linspace(a, b, 45)))
            tol = max(tol, min(1.05 * off, 1.5 * tol))
            bld.UpdateEdge(e, bs, f, tol)
            for w in (te_FirstVertex(e), te_LastVertex(e)):
                bld.UpdateVertex(w, tol)
            n += 1
    if n and not is_valid(f):
        for e, c in old:
            bld.UpdateEdge(e, c, f, bt_Tolerance(e))
        return 0
    return n


def _next_crossings(f, n: int = 41) -> list:
    """(edge, next edge, share of the first left after the crossing, share of the second before it) where the pcurves of
    two consecutive edges of f cross away from the vertex they share"""
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d

    out = []
    for w in explore(f, TopAbs_WIRE):
        x = _BRepTools.BRepTools_WireExplorer(td_Wire(w), f)
        E, S = [], []
        while x.More():
            E.append(td_Edge(x.Current()))
            x.Next()
        try:
            for e in E:
                c = BRepAdaptor_Curve2d(e, f)
                U = np.array([(q.X(), q.Y()) for q in (c.Value(t) for t in np.linspace(c.FirstParameter(), c.LastParameter(), n))])
                S.append(U[::-1] if e.Orientation() == TopAbs_REVERSED else U)
        except Exception:
            continue
        for i in range(len(S) if len(S) > 2 else len(S) - 1):
            A, B = S[i], S[(i + 1) % len(S)]
            if np.linalg.norm(A[-1] - B[0]) > 1e-2 * max(np.ptp(A, axis=0).max(), np.ptp(B, axis=0).max()):
                continue  # (a seam)
            r, s, d = (A[1:] - A[:-1])[:, None], (B[1:] - B[:-1])[None], B[None, :-1] - A[:-1, None]
            k = r[..., 0] * s[..., 1] - r[..., 1] * s[..., 0]
            with np.errstate(all="ignore"):
                a = (d[..., 0] * s[..., 1] - d[..., 1] * s[..., 0]) / k
                b = (d[..., 0] * r[..., 1] - d[..., 1] * r[..., 0]) / k
            hit = (a >= 0) & (a <= 1) & (b >= 0) & (b <= 1) & (k != 0)
            hit[-1, 0] = False  # (the vertex itself)
            if hit.any():
                ia, ib = np.nonzero(hit)
                out.append((E[i], E[(i + 1) % len(S)], 1.0 - float((ia + a[ia, ib]).min()) / (n - 1), float((ib + b[ia, ib]).max()) / (n - 1)))
    return out


def _straighten_pcurve(f, e, share: float, at_end: bool, max_tol: float, n: int = 200) -> bool:
    """The pcurve of e on f made straight in (u, v) over that share of it, at its end (as the face runs it) or its start,
    if e's tolerance then stays within max_tol"""
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d

    c, g = BRepAdaptor_Curve2d(e, f), BRepAdaptor_Curve(e)
    if e.Orientation() == TopAbs_REVERSED:
        at_end = not at_end
    t = np.linspace(c.FirstParameter(), c.LastParameter(), n)
    U = np.array([(q.X(), q.Y()) for q in (c.Value(x) for x in t)])
    k = min(n - 1, int(math.ceil(share * (n - 1))))
    s = np.linspace(0.0, 1.0, k + 1)[:, None]
    if at_end:
        U[n - 1 - k:] = U[n - 1 - k] * (1.0 - s) + U[-1] * s
    else:
        U[:k + 1] = U[0] * (1.0 - s) + U[k] * s
    surf = _st(BRep_Tool, "Surface")(f)
    tol = max(float(bt_Tolerance(e)), 1.05 * max(surf.Value(float(u), float(v)).Distance(g.Value(x)) for (u, v), x in zip(U, t)))
    if tol > max_tol:
        return False
    P, K, M = TColgp_Array1OfPnt2d(1, n), TColStd_Array1OfReal(1, n), TColStd_Array1OfInteger(1, n)
    for i in range(n):
        P.SetValue(i + 1, gp_Pnt2d(float(U[i, 0]), float(U[i, 1])))
        K.SetValue(i + 1, float(t[i]))
        M.SetValue(i + 1, 2 if i in (0, n - 1) else 1)
    bld = BRep_Builder()
    bld.UpdateEdge(e, Geom2d_BSplineCurve(P, K, M, 1), f, tol)
    for v in (te_FirstVertex(e), te_LastVertex(e)):
        bld.UpdateVertex(v, tol)
    return True


def _uncross_pcurves(shape, defl: float):
    """
    (copy of shape, faces mended): on the faces that don't triangulate, two edges meeting at a cusp whose pcurves cross
    before it get them straight from the cusp to just past the crossing - two straight lines from one point don't cross.
    ⚠️ EACH WITHIN ITS TOLERANCE, THE TWO TOGETHER A LOOP. test12's fillet (20.4 mm2) runs out between two edges 3
    degrees apart, 0.0155 mm of tolerance each: their projections crossed 0.32 mm before the tip. Valid for BRepCheck,
    right area, and no triangle at all under a deflection of 0.008.
    """
    sets = ((defl, 0.5), (defl, 0.1), (5.0 * defl, 0.1), (10.0 * defl, 0.3))
    bad = [i for i in unmeshable_faces(copy_shape(shape), defl, sets) if i >= 0]
    F = explore(shape, TopAbs_FACE)
    todo = [i for i in bad if _next_crossings(td_Face(F[i]))]
    if not todo:
        return shape, set()

    def score(f) -> int:
        return sum(_face_meshes(copy_shape(f), d_, a_) for d_, a_ in sets)

    def mend(f) -> bool:
        ok = True
        for e, g, a, b in _next_crossings(f):
            top = max(2.0 * float(bt_Tolerance(e)), 2.0 * float(bt_Tolerance(g)), defl)
            ok = _straighten_pcurve(f, e, min(1.0, 1.3 * a), True, top) and _straighten_pcurve(f, g, min(1.0, 1.3 * b), False, top) and ok
        return ok and not _next_crossings(f) and is_valid(f)

    good = []
    for i in todo:
        try:
            g = td_Face(copy_shape(F[i]))
            if mend(g) and score(g) > score(F[i]):
                good.append(i)
        except Exception as ex:
            Log.debug(f"pcurves uncrossed: {type(ex).__name__}: {ex}")
    if not good:
        return shape, set()
    out = copy_shape(shape)
    G = explore(out, TopAbs_FACE)
    done = {i for i in good if mend(td_Face(G[i]))}
    if not done or count_free_edges(out) > count_free_edges(shape) or (is_valid(shape) and not is_valid(out)):
        return shape, set()
    return out, done


def _close_reader_gaps(shape, ri, defl: float):
    """
    (copy of shape with the pcurves' ends closed on the faces that need it,
    those faces), or None: the faces of ri, the file read back, that don't
    triangulate at one of the settings a viewer may use, and do once their
    gaps are closed and their pcurves written (each tried alone in a file of
    its own).
    ⚠️ NOT ONLY WHERE IT SHOWS AT ONE SETTING, NOR ONLY B-SPLINES. test19's
    0.94 mm2 patch read back with four degenerated edges triangulated at
    the deflection of the check and at no other; test20's torus bands failed
    in memory already, their pcurves 7e-4 apart at the vertices, and were set
    down as nothing to do with the file.
    """
    A, B = explore(shape, TopAbs_FACE), explore(ri, TopAbs_FACE)
    if len(A) != len(B):
        return None
    sets = ((defl, 0.5), (defl, 0.1), (5.0 * defl, 0.1), (10.0 * defl, 0.3), (20.0 * defl, 0.1))

    def score(f) -> int:
        return sum(_face_meshes(copy_shape(f), d_, a_) for d_, a_ in sets)

    todo = []
    with _QuietStep(_file_precision(shape)) as q:
        for i in unmeshable_faces(ri, defl, sets):
            if not 0 <= i < len(A):
                continue
            g = td_Face(copy_shape(A[i]))
            if not _close_pcurve_gaps(g):
                continue
            back = q.round_trip(g, pcurves=True)
            if back is not None and len(back) == 1 and score(back[0]) > score(B[i]):
                todo.append(i)
    if not todo:
        return None
    out = copy_shape(shape)
    F = explore(out, TopAbs_FACE)
    done = {i for i in todo if _close_pcurve_gaps(td_Face(F[i]))}
    if not done or count_free_edges(out) > count_free_edges(shape) or (is_valid(shape) and not is_valid(out)):
        return None
    return out, done


def _split_edge(e, t: float):
    """edge e (FORWARD) cut at t: its two halves, in the curve's direction, and the vertex between them. Their pcurves are e's."""
    bb = BRep_Builder()
    c, t0, t1 = edge_curve(e)
    V = TopoDS_Vertex()
    bb.MakeVertex(V, c.Value(t), 2.0 * float(bt_Tolerance(e)) + 1e-7)  # (the pcurves too must end in it)
    a, b = te_FirstVertex(e), te_LastVertex(e)
    two = []
    for p, q, v0, v1 in ((t0, t, a, V), (t, t1, V, b)):
        h = td_Edge(e.EmptyCopied().Oriented(TopAbs_FORWARD))
        bb.Add(h, v0.Oriented(TopAbs_FORWARD))
        bb.Add(h, v1.Oriented(TopAbs_REVERSED))
        bb.Range(h, p, q)
        bb.UpdateEdge(h, 1.2 * float(bt_Tolerance(e)) + 1e-7)  # (BRepCheck samples each half anew: a hair over e's own tolerance)
        two.append(h)
    return two, V


def _reseam_face(shape, f):
    """
    shape with the seam of f - a cylinder or a cone all the way round - moved to where its boundary leaves the most room,
    or None. The rims are cut there, in the faces next door too, if they have no vertex.
    ⚠️ A SEAM NEXT TO A NOTCH IS A SLIVER OF THE FACE. test24's cone (114 mm2) had its seam end on the corner of a
    neighbour's notch, whose side leaned 0.018 mm away from it: valid, right area, and 11 mm2 of triangles in every
    viewer. It had meshed when it was made; the neighbour was converted after it.
    """
    from OCP.Geom2d import Geom2d_Line
    from OCP.gp import gp_Dir2d, gp_Pnt2d, gp_Vec2d

    # (on a copy: the edges left whole get their pcurves of this face shifted)
    i_f = next(i for i, q in enumerate(explore(shape, TopAbs_FACE)) if q.IsSame(f))
    shape = copy_shape(shape)
    f = td_Face(explore(shape, TopAbs_FACE)[i_f])
    ad = BRepAdaptor_Surface(td_Face(f))
    kind = ad.GetType()
    if kind not in (_GeomAbs.GeomAbs_Cone, _GeomAbs.GeomAbs_Cylinder):
        return None
    F = td_Face(f.Oriented(TopAbs_FORWARD))
    s = ad.Cone() if kind == _GeomAbs.GeomAbs_Cone else ad.Cylinder()
    ax = s.Position()
    O, X, Y, Z = (np.array([q.X(), q.Y(), q.Z()]) for q in (ax.Location(), ax.XDirection(), ax.YDirection(), ax.Direction()))
    cosa = math.cos(s.SemiAngle()) if kind == _GeomAbs.GeomAbs_Cone else 1.0

    def uv(P):
        d = np.atleast_2d(P) - O
        return np.arctan2(d @ Y, d @ X), (d @ Z) / cosa

    # the boundary without the seam, in closed chains of (edge, forward in the face, samples)
    closed, degen = _st(BRep_Tool, "IsClosed"), _st(BRep_Tool, "Degenerated")
    seams, sides = [], []
    for e in explore(F, TopAbs_EDGE):
        e = td_Edge(e)
        if degen(e):
            return None
        if closed(e, F):
            seams.append(e)
            continue
        c, t0, t1 = edge_curve(e)
        if c is None:
            return None
        ts = np.linspace(t0, t1, 65)
        P = np.array([(q.X(), q.Y(), q.Z()) for q in (c.Value(float(t)) for t in ts)])
        fwd = e.Orientation() == TopAbs_FORWARD
        g = td_Edge(e.Oriented(TopAbs_FORWARD))
        ends = (te_FirstVertex(g), te_LastVertex(g))
        sides.append((g, fwd, P if fwd else P[::-1], ts if fwd else ts[::-1], ends if fwd else ends[::-1]))
    if not seams or not sides:
        return None
    left, chains = list(range(len(sides))), []
    while left:
        ch = [left.pop(0)]
        while not sides[ch[-1]][4][1].IsSame(sides[ch[0]][4][0]):
            nx = [k for k in left if sides[k][4][0].IsSame(sides[ch[-1]][4][1])]
            if len(nx) != 1:
                return None  # (rims that touch at a vertex)
            left.remove(nx[0])
            ch.append(nx[0])
        chains.append(ch)
    U = [uv(q[2])[0] for q in sides]
    step = [np.angle(np.exp(1j * np.diff(u))) for u in U]
    turns = [round(sum(float(step[k].sum()) for k in ch) / (2 * math.pi)) for ch in chains]
    one, two = [c for c, t in zip(chains, turns) if t == 1], [c for c, t in zip(chains, turns) if t == -1]
    if len(one) != 1 or len(two) != 1 or any(t not in (0, 1, -1) for t in turns):
        return None
    rims, holes = (one[0], two[0]), [k for c, t in zip(chains, turns) if t == 0 for k in c]

    def hits(k, u0):
        """where side k crosses u0: the first sample of each crossing"""
        d = np.angle(np.exp(1j * (U[k] - u0)))
        return np.flatnonzero((d[:-1] * d[1:] <= 0.0) & (np.abs(d[:-1]) < 1.0) & (np.abs(d[1:]) < 1.0) & (d[:-1] != d[1:]))

    # the widest interval of u crossed once by each rim, and by nothing else: far from every corner, and from what leans
    ug = np.linspace(-math.pi, math.pi, 1440, endpoint=False) + 1.234e-3
    free = np.array([all(sum(len(hits(k, u)) for k in r) == 1 for r in rims) and not any(len(hits(k, u)) for k in holes) for u in ug])
    single = lambda r: len(r) == 1  # (a whole circle: its own vertex is the seam's)
    corners = [uv(sides[k][2][0])[0][0] for r in rims if not single(r) for k in r] + [uv(sides[k][2][0])[0][0] for k in holes]
    away = np.array([min([abs(np.angle(np.exp(1j * (u - c)))) for c in corners] or [math.pi]) for u in ug])
    away = np.minimum(away, np.array([min([abs(np.angle(np.exp(1j * (u - w)))) for w in ug[~free]] or [math.pi]) for u in ug]))
    away[~free] = -1.0
    if away.max() < 0.02:
        return None
    u0 = float(ug[int(np.argmax(away))])

    bb, rs, V, new_rims = BRep_Builder(), BRepTools_ReShape(), [], []
    faces = [td_Face(q) for q in explore(shape, TopAbs_FACE)]
    for r in rims:
        k = next(k for k in r if len(hits(k, u0)))
        g, fwd, P, ts, _ = sides[k]
        c, t0, t1 = edge_curve(g)
        i = int(hits(k, u0)[0])
        off = lambda t: float(np.angle(np.exp(1j * (uv([c.Value(t).X(), c.Value(t).Y(), c.Value(t).Z()])[0][0] - u0))))
        a, b = float(ts[i]), float(ts[i + 1])
        fa = off(a)
        for _ in range(60):
            m = 0.5 * (a + b)
            fm = off(m)
            a, b, fa = (m, b, fm) if fa * fm > 0 else (a, m, fa)
        t = 0.5 * (a + b)
        if single(r):
            # (a whole circle between this face and a plane only: it starts at the seam, nothing is cut)
            mates = [q for q in faces if not q.IsSame(f) and any(x.IsSame(g) for x in explore(q, TopAbs_EDGE))]
            d = np.array([c.Value(t).X(), c.Value(t).Y(), c.Value(t).Z()])
            (ua,), (va,) = uv(d)
            v_all = uv(P)[1]
            if BRepAdaptor_Curve(g).GetType() == _GeomAbs.GeomAbs_Circle and len(mates) == 1 and face_surface_type(mates[0]) == _GeomAbs.GeomAbs_Plane and np.ptp(v_all) < 1e-7:
                way = 1.0 if (r is rims[0]) == fwd else -1.0  # (how u goes along the circle: the first rim's grows)
                W_ = TopoDS_Vertex()
                bb.MakeVertex(W_, c.Value(t), 2.0 * max(float(bt_Tolerance(g)), 1e-7))
                h = TopoDS_Edge()
                bb.MakeEdge(h, c, float(bt_Tolerance(g)))
                bb.Add(h, W_.Oriented(TopAbs_FORWARD))
                bb.Add(h, W_.Oriented(TopAbs_REVERSED))
                bb.Range(h, t, t + 2 * math.pi)
                bb.UpdateEdge(h, Geom2d_Line(gp_Pnt2d(ua - way * t, va), gp_Dir2d(way, 0.0)), F, float(bt_Tolerance(g)))
                rs.Replace(g, h)
                V.append(W_)
                new_rims.append([(h, fwd)])
                continue
        halves, W_ = _split_edge(g, t)
        w = _TopoDS.TopoDS_Wire()
        bb.MakeWire(w)
        for h in halves:
            bb.Add(w, h)
        rs.Replace(g, w)
        V.append(W_)
        j = r.index(k)
        first, last = (halves[1], halves[0]) if fwd else (halves[0], halves[1])  # (from the cut on, in the face's turn)
        new_rims.append([(first, fwd)] + [(sides[q][0], sides[q][1]) for q in r[j + 1:] + r[:j]] + [(last, fwd)])
    # the pcurves of both rims in the one turn from u0, and the seam on its two sides
    pc = _st(BRep_Tool, "CurveOnSurface")
    for q, fw in new_rims[0] + new_rims[1]:
        p2 = pc(q, F, 0.0, 0.0)
        p2 = p2[0] if isinstance(p2, tuple) else p2
        if p2 is None:
            return None
        a, b = bt_Range(q)
        um = 0.5 * (p2.Value(a + 0.499 * (b - a)).X() + p2.Value(a + 0.501 * (b - a)).X())
        n = math.floor((um - u0) / (2 * math.pi))
        if n:
            bb.UpdateEdge(q, p2.Translated(gp_Vec2d(-2 * math.pi * n, 0.0)), F, float(bt_Tolerance(q)))
    surf = _st(BRep_Tool, "Surface")(F)
    iso = surf.UIso(u0)
    pv = [np.array([q.X(), q.Y(), q.Z()]) for q in (_st(BRep_Tool, "Pnt")(v) for v in V)]
    vs = [float(uv(p)[1][0]) for p in pv]
    for v, p, t in zip(V, pv, vs):
        q = iso.Value(t)
        grow_vertex_tolerance(v, float(np.linalg.norm(p - np.array([q.X(), q.Y(), q.Z()]))))
    up = vs[1] > vs[0]
    S = TopoDS_Edge()
    bb.MakeEdge(S, iso, 1e-7)
    bb.Add(S, V[0 if up else 1].Oriented(TopAbs_FORWARD))
    bb.Add(S, V[1 if up else 0].Oriented(TopAbs_REVERSED))
    bb.Range(S, min(vs), max(vs))
    far, near = (Geom2d_Line(gp_Pnt2d(u0 + x, 0.0), gp_Dir2d(0.0, 1.0)) for x in (2 * math.pi, 0.0))
    # (the first rim ends a turn on, and the seam goes from there to the second)
    bb.UpdateEdge(S, far if up else near, near if up else far, F, 1e-7)
    ori = lambda x: TopAbs_FORWARD if x else TopAbs_REVERSED
    w = _TopoDS.TopoDS_Wire()
    bb.MakeWire(w)
    for q, fw in new_rims[0] + [(S, up)] + new_rims[1] + [(S, not up)]:
        bb.Add(w, q.Oriented(ori(fw)))
    G = td_Face(F.EmptyCopied())
    bb.Add(G, w)
    for ch, t in zip(chains, turns):
        if t == 0:
            w = _TopoDS.TopoDS_Wire()
            bb.MakeWire(w)
            for k in ch:
                bb.Add(w, sides[k][0].Oriented(ori(sides[k][1])))
            bb.Add(G, w)
    # the faces next door first (the cut edges), then this one whole
    out = BRepTools_ReShape()
    out.Replace(F, G)
    for q in faces:
        if not q.IsSame(f):
            k0 = td_Face(q.Oriented(TopAbs_FORWARD))
            k1 = rs.Apply(k0)
            if not k1.IsSame(k0):
                out.Replace(k0, k1)
    return out.Apply(shape)


def reseam_unmeshed(shape, defl: float, sets):
    """(shape with the seams of the closed cones and cylinders that don't triangulate moved, their indices, those that
    don't triangulate in shape): see _reseam_face"""
    n0, free0, ok0, moved = count_sub(shape, TopAbs_FACE), count_free_edges(shape), is_valid(shape), []
    closed = _st(BRep_Tool, "IsClosed")
    bad = unmeshable_faces(shape, defl, sets)
    for i in bad:
        f = td_Face(explore(shape, TopAbs_FACE)[i]) if i >= 0 else None
        if f is None or not any(closed(td_Edge(e), f) for e in explore(f, TopAbs_EDGE)):
            continue
        try:
            new, a = _reseam_face(shape, f), face_area(f)
            if new is None or count_sub(new, TopAbs_FACE) != n0 or count_free_edges(new) != free0 or (ok0 and not is_valid(new)):
                continue
            G = td_Face(explore(new, TopAbs_FACE)[i])
            if is_valid(G) and abs(face_area(G) - a) <= 1e-3 * a and all(_face_meshes(copy_shape(G), d, g) for d, g in sets):
                shape = new
                moved.append(i)
        except Exception as ex:
            Log.debug(f"seam moved: {type(ex).__name__}: {ex}")
    return shape, moved, set(bad)


def write_step_checked(shape, path: str, src: Optional[str] = None, pcurves: bool = False):
    """
    _write_step_checked, then the closed cones and cylinders of the file that no viewer triangulates written again with
    their seam elsewhere (reseam_unmeshed) and their own pcurves. The part as read back.
    ⚠️ BOTH ARE NEEDED: a cone of 882 mm2, in a turned part of 7050, came back broken with its seam moved but no pcurves,
    and with its pcurves over the old seam. And the check against the part in memory says nothing where the face was
    already broken there.
    """
    ri = _write_step_checked(shape, path, src=src, pcurves=pcurves)
    if ri is None or count_sub(ri, TopAbs_FACE) == 0:
        return ri
    V = Topo(ri).vpos
    defl = 2e-5 * float(np.linalg.norm(V.max(axis=0) - V.min(axis=0)))
    sets = ((defl, 0.5), (defl, 0.1), (10.0 * defl, 0.3))
    new, moved, bad0 = reseam_unmeshed(ri, defl, sets)
    if not moved:
        return ri
    with open(path, "rb") as h:
        before = h.read()
    area = lambda sh, ix: sum(face_area(td_Face(explore(sh, TopAbs_FACE)[i])) for i in ix)
    keep, best = set(moved) | _fragile_faces(new, 10.0 * defl), None
    for _ in range(3):
        write_step(new if pcurves else _strip_pcurves(new, keep), path, src=src, pcurves=True)
        r = read_step(path)[0]
        if count_sub(r, TopAbs_FACE) != count_sub(ri, TopAbs_FACE):
            lost = _lost_faces(new, r, 50.0 * defl) - keep
        else:
            bad = set(unmeshable_faces(r, defl, sets))
            if (is_valid(r) or not is_valid(ri)) and count_free_edges(r) <= count_free_edges(ri) and area(r, bad) < area(ri, bad0):
                best = r
            lost = bad - bad0 - keep  # (broken by this file: their pcurves too)
        Log.debug(f"seams moved: pcurves on {len(keep)} faces, {len(lost)} more broken")
        if pcurves or not lost or best is not None and area(r, lost) < 1e-3 * area(ri, moved):
            break
        keep, best = keep | lost, None
    if best is None:
        with open(path, "wb") as h:
            h.write(before)
        return ri
    Log.info(f"{len(moved)} closed faces that didn't triangulate written with their seam moved")
    return best


def _write_step_checked(shape, path: str, src: Optional[str] = None, pcurves: bool = False):
    """
    write_step, then read back. Without pcurves the file is checked and, if
    it came back worse than the part in memory, written again with the
    pcurves kept only on the faces to blame, then (if that isn't enough)
    everywhere; the best of the three is kept, the smallest among equals.
    Returns the part as read back.
    ⚠️ ONE CONE IS NO REASON FOR 5 MB. On test8 a single 0.008 mm2 cone came
    back from the pcurve-less file triangulating badly; rewriting the whole
    part with pcurves made 6.7 MB of it, keeping them on that cone alone
    2.0 MB (1.3 without any) - and test2's countersinks, 380 KB against 932.
    ⚠️ AND PCURVES DON'T CURE EVERYTHING: test5 reads back with 4 free edges
    whatever is written (circles ending 5e-4 off a B-spline face's vertex):
    there the file without them is just as good, and three times smaller.
    """
    shape, n_deg = drop_stray_degenerate(shape)
    if n_deg:
        Log.info(f"Degenerate edges on surfaces with no pole removed before writing: {n_deg}")
    if pcurves:
        write_step(shape, path, src=src, pcurves=True)
        return read_step(path)[0]
    V = Topo(shape).vpos
    defl = 2e-5 * (float(np.linalg.norm(V.max(axis=0) - V.min(axis=0))) if len(V) else 1.0)
    # (the B-spline faces the reader would break carry their pcurves from
    # the start, in every file written here: see _fragile_faces)
    frag: Dict[int, Set[int]] = {}

    def fragile(sh) -> Set[int]:
        if id(sh) not in frag:
            frag[id(sh)] = _fragile_faces(sh, 10.0 * defl)
            if frag[id(sh)]:
                Log.info(f"{len(frag[id(sh)])} B-spline faces written with their pcurves: read back without them, they don't mesh")
        return frag[id(sh)]

    def wr(sh, keep: Set[int] = frozenset()):
        """sh written with pcurves on keep and the fragile faces only, read back"""
        k = set(keep) | fragile(sh)
        if not k:
            write_step(sh, path, src=src, pcurves=False)
            return read_step(path)[0]
        # ⚠️ a face left without pcurves can be DROPPED by the writer
        # (test8: four tori bounded by four circles, fine in a file without
        # any pcurve, gone from one with some): those get theirs back and
        # it's written again
        for _ in range(3):
            write_step(_strip_pcurves(sh, k), path, src=src, pcurves=True)
            r_, _ = read_step(path)
            lost = _lost_faces(sh, r_, 50.0 * defl)
            if not lost or lost <= k:
                break
            k = k | lost
        return r_

    whole = []  # (the parts replaced, kept alive: frag goes by id)

    def close_gaps(sh, r):
        """(sh, r), or the two with the faces the reader breaks closed at their vertices"""
        closed = _close_reader_gaps(sh, r, defl) if r is not None and is_valid(r) else None
        if closed is None:
            return sh, r
        whole.append(sh)
        sh_c, done = closed
        frag[id(sh_c)] = fragile(sh) | done
        r_c = wr(sh_c)
        if count_sub(r_c, TopAbs_FACE) == count_sub(r, TopAbs_FACE) and is_valid(r_c) and count_free_edges(r_c) <= count_free_edges(r):
            Log.info(f"{len(done)} faces written with their pcurves closed at the vertices: read back with gaps, they don't mesh")
            return sh_c, r_c
        whole.append(sh_c)
        return sh, wr(sh)

    new, done = _uncross_pcurves(shape, defl)
    if done:
        Log.info(f"{len(done)} faces with two pcurves crossing at a cusp, uncrossed: they didn't mesh")
        frag[id(new)] = _fragile_faces(new, 10.0 * defl) | done
        whole.append(shape)
        shape = new
    shape, ri = close_gaps(shape, wr(shape))
    # (only the faces that triangulate worse than in memory: a few did
    # already, and the pcurves aren't what's wrong with them)
    base_bad = set(unmeshable_faces(copy_shape(shape), defl))
    sc, why, bad = _read_back_check(shape, ri, base_bad, defl)
    if sc == (0, 0, 0):
        return ri
    # (the reader cut a face in two - more faces, none lost - and the part
    # came back invalid: its invalid faces are mended all the same, on what
    # the reader made of it, as after a first mending; on test14 this went
    # straight to the pcurves, which mended nothing)
    if not bad and ri is not None and count_sub(ri, TopAbs_FACE) > count_sub(shape, TopAbs_FACE) and not is_valid(ri):
        bad = {i for i, f in enumerate(explore(ri, TopAbs_FACE)) if not is_valid(f)}
    mended = False
    # ⚠️ AN INVALID FILE FROM A VALID PART: faces that only their vertices'
    # tolerances kept valid, and STEP doesn't carry tolerances - pcurves or
    # not (see fix_crossing_vertices, remove_lens_holes). Mended on a copy,
    # kept only if the part stays valid, closed, of the same volume, and
    # the file reads back better.
    if sc[0] == 1 and bad and _faces_valid(shape):
        fixed = _mend_for_step(ri, bad, 10.0 * defl, shape_volume(shape), shape)
        if fixed is not None:
            ri_f = wr(fixed)
            base_f = set(unmeshable_faces(copy_shape(fixed), defl))
            # (the mended part may still hold a face the reader cuts in two:
            # test14's eight that the reader joins at a vertex)
            sc_f, why_f, bad_f = _read_back_check(fixed, ri_f, base_f, defl, mended=True)
            if sc_f < sc:
                Log.info(f"the file read back with {why}: vertices and slivers mended, now " + (why_f or "faithful"))
                shape, ri, sc, why, bad, base_bad = fixed, ri_f, sc_f, why_f, bad_f, base_f
                mended = True
                if sc == (0, 0, 0):
                    # (the gaps again: nothing was closed on the invalid file, and the mended part holds the reader's
                    # degenerated edges over them - test19's fillet, 8.4 mm2, a hole at three settings out of six)
                    return close_gaps(drop_stray_degenerate(shape)[0], ri)[1]
            else:
                wr(shape)
    # (still invalid: arcs that cross before their common vertex, see
    # _join_arc_ends. Judged only once written and read back - the pcurves
    # next door still follow the old arcs - and again on what comes back:
    # test9's twin lens on the other side only broke in the second file)
    if sc[0] == 1 and bad and _faces_valid(shape):
        # (from the file: _mend_for_step works on ri in place)
        cur, cp = read_step(path)[0], None
        left, v0 = {i for i, f in enumerate(explore(cur, TopAbs_FACE)) if not is_valid(f)}, shape_volume(cur)
        for _ in range(3):
            nxt = copy_shape(cur)
            F = explore(nxt, TopAbs_FACE)
            if not _join_arc_ends([td_Face(F[i]) for i in sorted(left) if 0 <= i < len(F)]):
                break
            cp, cur = nxt, wr(nxt)
            left = {i for i, f in enumerate(explore(cur, TopAbs_FACE)) if not is_valid(f)}
            if not left:
                break
        if cp is not None:
            sc_c = (1, 0, 0)
            # (1e-3: a face inside out costs 1.6e-3 and more, and BRepGProp's
            # integral moved by 2e-4 on test9 with a mere rewriting)
            if not left and is_valid(cur) and abs(shape_volume(cur) - v0) <= 1e-3 * abs(v0):
                base_c = set(unmeshable_faces(copy_shape(cp), defl))
                sc_c, why_c, bad_c = _read_back_check(cp, cur, base_c, defl, mended=True)
                if count_free_edges(cur) > count_free_edges(shape):
                    sc_c = (1, 0, 0)
            if sc_c[0] == 0:
                Log.info(f"the file read back with {why}: arcs crossing next to their vertex redrawn through common ends, now " + (why_c or "faithful"))
                shape, ri, sc, why, bad, base_bad, mended = cp, cur, sc_c, why_c, bad_c, base_c, True
                if sc == (0, 0, 0):
                    return ri
            else:
                wr(shape)
    tried = [(sc, 0, "without pcurves", None)]
    if bad:
        # the faces to blame, then those plus their neighbors (an edge is
        # discretized once for both its faces: test8's cone only came back
        # whole with its neighbors' pcurves too)
        _, _, ef = face_edges_map(shape)
        ring = set(bad)
        for fs in ef:
            if ring.intersection(fs):
                ring.update(fs)
        for keep in (set(bad), ring):
            try:
                ri1 = wr(shape, keep)
                sc1, _, _ = _read_back_check(shape, ri1, base_bad, defl, mended)
                if sc1 == (0, 0, 0):
                    Log.info(f"the file without pcurves read back with {why}: written again with pcurves on {len(keep)} faces only")
                    return ri1
                tried.append((sc1, 1, f"pcurves on {len(keep)} faces", keep))
            except Exception as ex:
                Log.debug(f"pcurves on some faces only: {type(ex).__name__}: {ex}")
            if keep == ring:
                break
        # (the B-spline faces to blame with their pcurves' ends closed at
        # their vertices, on a copy: see _close_pcurve_gaps)
        gapped = copy_shape(shape)
        gf = explore(gapped, TopAbs_FACE)
        n_g = sum(_close_pcurve_gaps(td_Face(gf[i])) for i in sorted(bad)
                  if 0 <= i < len(gf) and face_surface_type(td_Face(gf[i])) == _GeomAbs.GeomAbs_BSplineSurface)
        if n_g and count_free_edges(gapped) <= count_free_edges(shape) and (is_valid(gapped) or not is_valid(shape)):
            try:
                ri_g = wr(gapped)
                sc_g, _, _ = _read_back_check(gapped, ri_g, base_bad, defl, mended)
                if sc_g == (0, 0, 0):
                    Log.info(f"the file without pcurves read back with {why}: the ends of {n_g} pcurves closed at their vertices, now faithful")
                    return ri_g
            except Exception as ex:
                Log.debug(f"pcurves' ends closed: {type(ex).__name__}: {ex}")
    write_step(shape, path, src=src, pcurves=True)
    ri2, _ = read_step(path)
    sc2, why2, _ = _read_back_check(shape, ri2, base_bad, defl, mended)
    tried.append((sc2, 2, "pcurves everywhere", None))
    best = min(tried, key=lambda t: (t[0], t[1]))
    if best[1] == 2:
        Log.warn(f"the file without pcurves reads back with {why}: written again with them" + (f" (still {why2})" if why2 else ""))
        return ri2
    # the pcurves didn't help: back to the smaller file
    Log.warn(f"the file reads back with {why} with or without pcurves: kept {best[2]}")
    ri = wr(shape, best[3] if best[1] == 1 else set())
    if count_sub(ri, TopAbs_FACE) == 0 and count_sub(shape, TopAbs_FACE) > 0:
        # (an invalid solid can come out of the writer with nothing in it:
        # say so loudly, never a quiet "Saved")
        Log.error(f"the STEP file is EMPTY: the writer dropped the whole solid ({'valid' if is_valid(shape) else 'NOT valid'} in memory)")
    return ri

