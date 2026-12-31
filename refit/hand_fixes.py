# 11bis. HAND FIXES (--hints): the faces the user picked, and what they are
# =============================================================================
#
# ⚠️ SOME ROUNDS COME OUT IN PIECES, AND THE USER CAN SEE WHAT THEY ARE. A
# round rolling along a curved edge, a loft, a blend no quadric holds: the
# segmentation covers them with strips - osculating cylinders and tori,
# little B-splines, the facets left between them - each right on its few
# facets, and where no rule finds the whole the user still sees one face.
# The viewer lets them pick it (the face under the cursor, grown across
# smooth edges into the pieces like it) and say what it is: a plane, a
# cylinder, a cone, a sphere, a torus, a tube, one free-form patch, or
# "auto". It writes the input's triangles under those faces to a hints file
# beside the input, <name>.hints.json:
#   {"refit_hints": 1, "groups": [{"type": "torus", "points": [[x, y, z], ...], "areas": [a, ...]}]}
# ("max_dev": N, optional - refit/contours.py writes 2: its surface may stand off the vertices
# and the facets' sag by N edge tolerance ceilings, not HINT_MAX_DEV off the vertices only; "surface":
# {"kind": "axial", "center", "axis", "r0", "slope"}, optional - the cylinder or cone it found, see fit_hint)
# one point per triangle, its centroid, and the triangle's area - the mesh's,
# not one conversion's: the faces the group was picked on are gone once it is
# rebuilt.
# Every Phase C takes the facets the group covers (see _hint_owner) as a
# region of its own, fits it as its type (a free-form patch or a tube on a
# closed ring: on each half - see fit_hint), takes its facets from the
# regions the seeds made and converts it first, with the tolerances its own
# fit needs - up to HINT_MAX_DEV edge tolerance ceilings off the facets, no
# further - and, if the engine still refuses it, converts what the seeds had
# made of those facets instead.

from refit import *  # noqa: F401,F403
HINT_KINDS = ("auto", "plane", "cylinder", "cone", "sphere", "torus", "tube", "freeform")
HINTS: Optional[List["Hint"]] = None
# A hand fix's surface may stand off its facets' vertices by this many edge
# tolerance ceilings, no more: the user says what the faces are, not how far
# the part may move. On test15 a torus picked over 27 faces missed them by
# 6 mm; built, it would have been a different part. Better tessellated than
# deformed: past this the group goes back to the automatic segmentation.
HINT_MAX_DEV = 5.0
# refit/contours.py's "auto" hints: a plane, cylinder or cone within this (mm, its FIT_TOL) before a free-form patch
HINT_NEAR = 5e-3
HINT_END = 0.12  # ... the surface it names holds the facets but this share of their area, those within 3 x HINT_NEAR
HINT_SHEET_FACETS = 200  # a contours hint nothing else holds: fit_sheet on up to this many facets (coarse faces: fit_fill has the fine ones)
HINT_FACET_SLACK = 2.0  # a hint's analytic piece may sag below its facets up to this x Engine.facet_cap


@dataclass(eq=False)  # confronto per identita': i campi sono array numpy
class Hint:
    kind: str
    points: np.ndarray
    label: str = ""
    done: bool = False  # converted by an earlier Phase C
    result: str = ""  # what it became, or why not
    areas: Optional[np.ndarray] = None  # each point's triangle area (files from the viewer)
    max_dev: Optional[float] = None  # edge tolerance ceilings its surface may stand off the vertices AND the facets (refit/contours.py)
    surface: Optional["Prim"] = None  # the cylinder, cone, torus or sphere refit/contours.py found holding its vertices (a start, see fit_hint)
    # (known_faces:)
    known: bool = False  # a face of the CAD, all of it and nothing else
    tris: Optional[np.ndarray] = None  # its triangles, n x 3 x 3, as the exporter wrote them
    row: Optional[np.ndarray] = None  # what they lie on (stl_order.surfaces); None: a hand fix, its type is the user's


def load_hints(path: str) -> List[Hint]:
    """The groups of a hints file (see above). ValueError on a bad one."""
    import json

    with open(path, "r", encoding="utf-8") as fh:
        d = json.load(fh)
    out: List[Hint] = []
    for k, g in enumerate(_hint_units(d.get("groups", []), UNIT) if isinstance(d, dict) else []):
        kind = str(g.get("type", "auto")).strip().lower().replace("-", "").replace("_", "").replace(" ", "")
        kind = {"bspline": "freeform", "free": "freeform", "spline": "freeform"}.get(kind, kind)
        if kind not in HINT_KINDS:
            raise ValueError(f"group {k + 1}: unknown type {g.get('type')!r} (one of {', '.join(HINT_KINDS)})")
        P = np.asarray(g.get("points", []), dtype=float).reshape(-1, 3)
        A = np.asarray(g.get("areas") or [], dtype=float).ravel()
        if len(P):
            md = g.get("max_dev")
            sf = None
            s = g.get("surface")
            try:
                if isinstance(s, dict) and s.get("kind") == "axial":
                    ax = np.asarray(s["axis"], float)
                    sf = Prim(AXIAL, np.asarray(s["center"], float), ax / np.linalg.norm(ax), float(s["r0"]), float(s.get("slope", 0.0)))
                elif isinstance(s, dict) and s.get("kind") == "torus":
                    ax = np.asarray(s["axis"], float)
                    sf = Prim(TORUS, np.asarray(s["center"], float), ax / np.linalg.norm(ax), float(s["r0"]), 0.0, float(s["r1"]))
                elif isinstance(s, dict) and s.get("kind") == "sphere":
                    sf = Prim(SPHERE, np.asarray(s["center"], float), None, float(s["r0"]))
            except (KeyError, TypeError, ValueError, ZeroDivisionError):
                sf = None
            out.append(Hint(kind, P, str(g.get("label", "") or ""), areas=A if len(A) == len(P) and np.all(np.isfinite(A)) else None,
                            max_dev=float(md) if isinstance(md, (int, float)) and md > 0 else None, surface=sf))
    return out


def _poly_rings(face) -> List[np.ndarray]:
    """A face's wires as ordered polygons of their vertices, the outer first."""
    Ff = td_Face(face.Oriented(TopAbs_FORWARD))
    try:
        outer = brt_OuterWire(Ff)
    except Exception:
        outer = None
    rings = []
    for w in explore(Ff, TopAbs_WIRE):
        ex = _BRepTools.BRepTools_WireExplorer(td_Wire(w), Ff)
        pts = []
        while ex.More():
            pts.append(vpos(ex.CurrentVertex()))
            ex.Next()
        if len(pts) >= 3:
            rings.append((0 if (outer is not None and w.IsSame(outer)) else 1, np.array(pts)))
    rings.sort(key=lambda r: r[0])
    return [r[1] for r in rings]


def _in_rings(Q: np.ndarray, rings: List[np.ndarray], n: np.ndarray) -> np.ndarray:
    """Which points (on the plane of normal n) fall inside the polygon - the
    outer ring less its holes: one even-odd count over every ring."""
    u, v = ortho_frame(n / max(float(np.linalg.norm(n)), 1e-12))
    x, y = Q @ u, Q @ v
    inside = np.zeros(len(Q), bool)
    for ring in rings:
        X, Y = ring @ u, ring @ v
        for a, b, c, d in zip(X, Y, np.roll(X, -1), np.roll(Y, -1)):
            cross = (b > y) != (d > y)
            if cross.any():
                xi = a + (y - b) * (c - a) / (d - b if d != b else 1e-300)
                inside ^= cross & (x < xi)
    return inside


def _hint_owner(n: int, rings_of, cents: np.ndarray, radii: np.ndarray, normals, eps: float, f_areas: Optional[np.ndarray] = None) -> Dict[int, int]:
    """
    face j (of n planar faces) -> the hint group whose points it holds - on
    its plane within eps, inside its polygon (rings_of(j)) - the group it
    holds most of when there are several.

    ⚠️ A POINT INSIDE ISN'T THE FACE PICKED. Phase A merges a plane's
    triangles into one facet: a lone triangle of a plane in the pick (test18's
    slot: five of them, 1 or 2 triangles each, among the round's 26 faces) put
    the whole of that plane in the group, and the free-form half it went into
    held no more. With the points' triangle areas (f_areas: the faces'), a
    face is the group's only if its triangles cover half of it.
    """
    if not HINTS or n == 0:
        return {}
    from scipy.spatial import cKDTree

    pts = np.vstack([h.points for h in HINTS])
    gid = np.concatenate([np.full(len(h.points), k) for k, h in enumerate(HINTS)])
    w = np.concatenate([h.areas if h.areas is not None else np.full(len(h.points), np.nan) for h in HINTS])
    tree = cKDTree(pts)
    out: Dict[int, int] = {}
    for j, js in enumerate(tree.query_ball_point(cents, radii + eps)):
        if not js:
            continue
        js = np.asarray(js)
        nj = np.asarray(normals[j], dtype=float)
        rings = rings_of(j)
        if not rings:
            continue
        Q = pts[js]
        on = np.abs((Q - rings[0][0]) @ nj) <= eps
        if not on.any():
            continue
        ins = np.zeros(len(js), bool)
        ins[on] = _in_rings(Q[on], rings, nj)
        if not ins.any():
            continue
        gi, wi = gid[js[ins]], w[js[ins]]
        if f_areas is not None and np.all(np.isfinite(wi)):
            cov = np.bincount(gi, weights=wi, minlength=len(HINTS))
            g = int(np.argmax(cov))
            if cov[g] >= 0.5 * float(f_areas[j]):
                out[j] = g
        else:
            out[j] = int(np.argmax(np.bincount(gi, minlength=len(HINTS))))
    return out


def hint_borders(V, fv, e_faces) -> np.ndarray:
    """
    per edge of a shape made of the input's triangles, whether it parts two of contours' hints, or one from the rest.

    ⚠️ A FACET OVER THE BORDER SPOILS BOTH FACES. Phase A's facets come from flatness alone, and next to a tangent edge
    one triangle of each side can be flat together: 21 facets of test17, among them two on each of the tori between its
    recesses' blends (a vertex 13 microns off, the wire folded there: one of the tori refused) and one on each strip r
    1.5 (7.5 microns). A hint takes whole facets, so the second conversion starts from facets that keep to them.
    """
    from scipy.spatial import cKDTree

    own = np.full(len(fv), -1)
    hs = [(k, h) for k, h in enumerate(HINTS or []) if h.max_dev is not None]
    if hs:
        at = np.array([V[idx].mean(axis=0) if len(idx) else np.full(3, 1e300) for idx in fv])
        gid = np.concatenate([np.full(len(h.points), k) for k, h in hs])
        d, j = cKDTree(np.vstack([h.points for _, h in hs])).query(at)
        near = d <= 1e-6 * float(np.linalg.norm(V.max(axis=0) - V.min(axis=0)))
        own[near] = gid[j[near]]
    return np.array([len(fs) == 2 and own[fs[0]] != own[fs[1]] for fs in e_faces], dtype=bool)


def _hint_axial(verts, norms, areas, G, P, cylinder: bool) -> Optional[Prim]:
    p = refit_exact(G, verts, norms, areas, AXIAL)
    if p is not None:
        # ⚠️ FEW FACETS, A POOR AXIS. Read off the normals of 9 facets (test9's face 7647, three strips r 271 mm
        # turning 3.3 deg) the axis left the vertices 0.011 mm off - a B-spline went in instead; from there on the
        # vertices it comes to 1.3e-6.
        # ⚠️ ...BUT THE VERTICES OF A NARROW BAND PIN NO AXIS: around test9's r403 cone a r401 band of three strips
        # slid off to an axis 58 degrees over (vertices 3e-5 off), its rim to the cone a 16 mm chord no curve could
        # take. The vertices only refine the axis the normals read: within a degree of it.
        Pu = np.unique(np.round(P, 9), axis=0)
        try:
            q = lm_refine(p, Pu, stall=True)
        except Exception:
            q = None
        if q is not None and np.isfinite(_worst(q, Pu)) and _worst(q, Pu) < _worst(p, Pu) \
                and abs(float(q.axis @ p.axis)) >= math.cos(math.radians(1.0)) * float(np.linalg.norm(q.axis) * np.linalg.norm(p.axis)):
            p = q
    if p is None or not cylinder or abs(p.slope) < 1e-12:
        return p
    t = (P - p.center) @ p.axis
    rad = P - p.center - np.outer(t, p.axis)
    c = Prim(AXIAL, p.center.copy(), p.axis.copy(), float(np.linalg.norm(rad, axis=1).mean()), 0.0)
    q = lm_refine(c, P, fix_slope=0.0) or c
    return q if abs(q.slope) < 1e-12 else Prim(AXIAL, q.center, q.axis, q.r0, 0.0)


def _hint_check_tol(tol: float) -> float:
    """what the facets' inner points may stand off a fitted patch: the mesh's
    own chord sag, as for the patches the merges make"""
    return 2.0 * (MESH_SAG if MESH_SAG is not None else tol) + 2.0 * tol


HINT_SPLITS = 2  # a free-form hint's piece that doesn't hold is cut in two again, this many times at most (see fit_hint)


def _hint_free(topo, G, tol: float, min_faces: int, widen=(1.0, 3.0, 10.0, 30.0), arcs_cap: float = math.inf) -> Optional[Prim]:
    """One B-spline over the whole group, the tolerances widened step by step
    until one holds (the user asked for one patch: how far it stands off is
    reported, see apply_hints)."""
    filler = PatchFiller(topo, tol, min_faces)
    args = filler.whole_args(sorted(G))
    if args is None:
        return None
    Pv, Tv, Nv, data, tol0, chk = args
    # ⚠️ THE FACETS' INNER POINTS SAG AS FAR AS THE GROUP'S OWN CHORDS DO, NOT THE MESH'S. p20's variable round
    # (r 1.5 -> 5, facets 0.5 mm) sags 0.027 at its chords where the mesh's flats hold 7e-4: the patch through the
    # vertices was turned away at 2.8e-3, the one that came at ten times the tolerance followed the chords (8e-3
    # off the CAD, its rim curves refused on it). 1.5 x _chord_sag, as fit_hint's cap allows past it.
    ct = max(_hint_check_tol(tol), 1.5 * _chord_sag(topo, sorted(G)))
    for k in widen:
        pr = fit_fill(Pv, Tv, Nv, data, k * tol0, chk, k * ct, chords="force")
        if pr is not None:
            # ⚠️ ITS BORDER'S ARCS, ONLY IF THE FACETS DON'T PAY FOR THEM. Through its vertices alone a patch follows
            # the chords of its border and swings past them (test18's r 16 rim: 4.9-9.1e-3 off the exact circle,
            # past the 2e-3 a pcurve may stand off - five polylines); the arcs' midpoints as data (_rim_arcs) fix
            # that, but taken always they moved which hints held at all (three patches 0.09-0.16 mm off their
            # facets, others refused). A second fit, kept where it stands off its facets no worse than the first.
            # (measured as apply_hints does - describe_region, vertices and facets: the vertices and the facets'
            # sample points alone let through a patch that swung 0.09-0.12 mm off between them, refused there)
            R1 = describe_region(pr, topo, sorted(G))
            w1 = max(R1.max_res, R1.sag)
            # ⚠️ ...AND ONLY ON A PATCH THAT HOLDS WITHOUT THEM (arcs_cap, the hint's cap in apply_hints). They mend
            # a patch's border, they don't decide whether it holds: test9's letter rings (122 facets, 0.1 mm off, out
            # as apply_hints wants them) came in at 8e-4 and their circles and cylinders went B-spline.
            pr2 = fit_fill(Pv, Tv, Nv, data, k * tol0, chk, k * ct, chords="force", rim_arcs=True) if w1 <= arcs_cap else None
            if pr2 is not None:
                R2 = describe_region(pr2, topo, sorted(G))
                w2 = max(R2.max_res, R2.sag)
                Log.debug(f"  hint free: border arcs {'kept' if w2 <= 1.05 * w1 + 1e-6 else 'dropped'} ({len(G)} facets, x{k}: worst {w1:.1e} -> {w2:.1e})")
                if w2 <= 1.05 * w1 + 1e-6:
                    pr = pr2
            pr.fill = None
            pr.merged = None
            return pr
    return None


def _hint_sheet(topo, G, tol: float) -> Optional[Prim]:
    """fit_sheet (a face the file tells) over the facets G of a refit/contours.py hint; None if it doesn't hold."""
    if len(G) > HINT_SHEET_FACETS or _is_ring(topo, G):
        return None
    tri = PatchFiller(topo, tol, 1).triangles(sorted(G))
    if tri is None:
        return None
    ct = max(_hint_check_tol(tol), 1.5 * _chord_sag(topo, sorted(G)))
    # (not _worker_sheet: it holds long sides straight, and the diagonals of these aren't rulings - 0.33 mm off)
    try:
        pr = fit_sheet(tri[0], tri[1], tol, sag_points(topo, sorted(G), long=True), ct)
    except Exception:
        pr = None
    if pr is not None:
        pr.fill = pr.merged = None
        d = np.abs(pr.dist(tri[0]))
        pr.rms, pr.max_res = float(np.sqrt(np.mean(d**2))), float(d.max())
    return pr


def _hint_tube(topo, G, tol: float) -> Optional[Prim]:
    ax = refit_exact(G, topo.verts, topo.norms, topo.areas, AXIAL)
    if ax is None:
        return None
    Pk = np.unique(np.round(np.vstack([topo.verts[i] for i in G]), 9), axis=0)
    chk = sag_points(topo, G)
    ct = _hint_check_tol(tol)
    for k in (1.0, 3.0, 10.0, 30.0):
        q = fit_tube(Pk, ax.axis, ax.center, k * tol, chk, k * ct)
        if q is not None:
            return q
    return None


def _worst(p, P: np.ndarray) -> float:
    if p is None:
        return math.inf
    d = np.abs(p.dist(P))
    return float(d.max()) if len(d) and np.all(np.isfinite(d)) else math.inf


def _chord_sag(topo, F: List[int]) -> float:
    """
    The sag any smooth surface through these facets' vertices stands off them: on each edge L * phi / 6 (phi the
    angle between its ends' normals, area-weighted over F - a circular arc's L^2 / 8r, a third more at a facet's
    centre). What the mesh's own chords hold, not a surface's wiggle.
    """
    VN: Dict[tuple, np.ndarray] = {}
    rings = []
    for i in F:
        V = np.asarray(topo.verts[i], float)
        if len(V) < 3:
            continue
        ks = [tuple(np.round(v, 7).tolist()) for v in V]
        rings.append((V, ks))
        n = np.asarray(topo.norms[i], float) * float(topo.areas[i])
        for k in ks:
            VN[k] = VN[k] + n if k in VN else n.copy()
    worst = 0.0
    for V, ks in rings:
        for a in range(len(V)):
            b = (a + 1) % len(V)
            na, nb = VN[ks[a]], VN[ks[b]]
            c = float(na @ nb) / max(float(np.linalg.norm(na) * np.linalg.norm(nb)), 1e-300)
            worst = max(worst, float(np.linalg.norm(V[a] - V[b])) * math.acos(min(1.0, max(-1.0, c))) / 6.0)
    return worst


def fit_hint_quadric(kind: str, verts, norms, areas, G: List[int], tol: float) -> Optional[Prim]:
    """A quadric of the type the user chose through facets G (verts, norms,
    areas: per facet, as in Topo); "auto": the simplest holding the vertices
    within twice the tolerance, else None. (The viewer previews with it.)"""
    P = np.vstack([verts[i] for i in G])
    if kind == "plane":
        p = fit_plane(P)
    elif kind in ("cylinder", "cone"):
        p = _hint_axial(verts, norms, areas, G, P, kind == "cylinder")
    elif kind in ("sphere", "torus"):
        p = refit_exact(G, verts, norms, areas, SPHERE if kind == "sphere" else TORUS)
    elif kind == "auto":
        p = None
        for k_ in ("plane", "cylinder", "cone", "sphere", "torus"):
            c = fit_hint_quadric(k_, verts, norms, areas, G, tol)
            if c is not None and _worst(c, P) <= 2.0 * tol:
                p = c
                break
    else:
        return None
    if p is None or not np.isfinite(_worst(p, P)):
        return None
    p.rms = float(np.sqrt(np.mean(p.dist(P) ** 2)))
    return p


def _is_ring(topo, G) -> bool:
    """Whether a group of facets has more than one boundary loop (a closed
    ring, or a patch with a hole in it): its boundary edges, the ones with
    one facet in the group, in more than one connected piece."""
    gs = set(G)
    bnd = {k for i in G for k in topo.f_edges[i] if sum(f in gs for f in topo.e_faces[k]) == 1}
    par: Dict[int, int] = {}

    def root(v):
        while par.setdefault(v, v) != v:
            par[v] = par[par[v]]
            v = par[v]
        return v

    for k in bnd:
        a, b = topo.e_verts[k]
        par[root(a)] = root(b)
    return len({root(v) for v in list(par)}) >= 2


def _hint_holes(topo, G: List[int], taken: Set[int]) -> List[int]:
    """
    G with the few facets it encloses: a triangle of another face left
    inside the pick (test18's slot: a sliver 0.1 x 2.9 mm in a round of
    1,676) would make it a ring, cut in two. Enclosed: a connected piece of
    the facets outside G, not the largest (the rest of the part), at most 5%
    of G's facets and 2% of its area - the floor of a pocket the pick goes
    round is more (a hole of radius a under a round of radius r: about
    a^2 / (pi r (a + r/2)) of it, 8% at a = r/2), it stays.
    """
    gs = set(G)
    comps = _face_groups(set(range(topo.nF)) - gs, topo.adj)
    if len(comps) < 2:
        return G
    big = max(comps, key=len)
    area = sum(topo.areas[i] for i in G)
    add: Set[int] = set()
    for c in comps:
        # (facets only: a face an earlier conversion made stays its own)
        if c is big or len(c) > 0.05 * len(G) or c & taken or not all(topo.planar[i] for i in c):
            continue
        if sum(topo.areas[i] for i in c) <= 0.02 * area:
            add |= c
    return sorted(gs | add) if add else G


def _hint_halves(topo, G: List[int], min_faces: int, azim: bool = False) -> List[List[int]]:
    """
    A ring of facets cut in two, at the median of the facets' centres across
    one of its principal directions (the longest first, as
    PatchFiller.pieces cuts), into 2 to 4 connected pieces none of them a
    ring any more; [] if no direction gives that.
    azim: first by where the normals point.
    ⚠️ A WALL GOING ROUND, CUT ACROSS ITS CENTRES, STILL GOES ROUND. test18's
    leg (a loft, 1,847 facets, its normals within 28 degrees of perpendicular
    to the leg): one piece of 471 facets went 166 degrees round, no patch
    flattens that, not at 30 x the tolerance. Where the normals lie near a
    plane, the median of their angle in it gives two pieces, each half the
    turn.
    """
    C = np.array([topo.cents[i] for i in G])
    w = np.array([topo.areas[i] for i in G])
    c = (C * w[:, None]).sum(axis=0) / max(float(w.sum()), 1e-300)
    small = max(min_faces, 2)
    cuts, spare = [], []
    if azim:
        N = np.array([topo.norms[i] for i in G], float)
        sv, vt = np.linalg.svd(N * np.sqrt(w)[:, None], full_matrices=False)[1:]
        if sv[2] <= 0.15 * sv[0]:
            ph = np.arctan2(N @ vt[1], N @ vt[0])
            mu = math.atan2(float((w * np.sin(ph)).sum()), float((w * np.cos(ph)).sum()))
            cuts.append(("the normals' azimuth", np.angle(np.exp(1j * (ph - mu)))))
    for ax in np.linalg.svd((C - c) * np.sqrt(w)[:, None], full_matrices=False)[2]:
        cuts.append((np.round(ax, 2), (C - c) @ ax))
    for ax, x in cuts:
        m = float(np.median(x))
        comps = []
        for half in ({i for i, t in zip(G, x) if t <= m}, {i for i, t in zip(G, x) if t > m}):
            comps += _face_groups(half, topo.adj)
        out = [g for g in comps if len(g) >= small]
        # (a few facets the cut leaves alone - their centre on one side, their
        # neighbours on the other - go with the piece they touch)
        for g in sorted((g for g in comps if len(g) < small), key=len):
            near = [q for q in out if any(j in q for i in g for j in topo.adj[i])]
            if not near:
                out = []
                break
            near[0] |= g
        out = [sorted(g) for g in out]
        Log.debug(f"  hand fix: ring of {len(G)} facets cut across {ax}: pieces {[len(g) for g in out]}")
        if 2 <= len(out) <= 4:
            if not any(_is_ring(topo, g) for g in out):
                return out
            # (azim: pieces with a hole left, cut again by the caller - p24's round along a closed outline, 8,269
            # facets with other hints' faces inside it, has one in either half whichever way it is cut)
            spare = spare or out
    return spare if azim else []


def _no_taper(prim: Prim, P: np.ndarray, tol: float) -> Prim:
    """
    prim, or the cylinder it is when its slope moves the radius by less than a tenth of the tolerance over the points P:
    contours fits a cone with a slope to spare, and four r 1.5 bores of test17 (slopes of 6e-6, float noise) were
    written as cones beside their twin, a cylinder.
    """
    if prim.kind != AXIAL or prim.slope == 0.0:
        return prim
    m = (P - prim.center) @ prim.axis
    if abs(prim.slope) * 0.5 * float(np.ptp(m)) > 0.1 * tol:
        return prim
    return Prim(AXIAL, prim.center, prim.axis, float(prim.r0 + prim.slope * 0.5 * (m.min() + m.max())), 0.0)


def fit_hint(kind: str, topo, G: List[int], tol: float, min_faces: int, allow_free: bool = True, near: Optional[float] = None,
             surface: Optional[Prim] = None, arcs_cap: float = math.inf,
             parts: Optional[List[List[int]]] = None) -> List[Tuple[Prim, List[int]]]:
    """
    The surfaces of a hand-fixed group of facets, of the type the user chose
    ("auto": the simplest quadric holding the vertices within twice the
    tolerance, else free-form, else the closest quadric), as [(prim,
    facets)]: the whole group, or - a free-form patch or a tube on a closed
    ring - the ring cut in two; [] if nothing fits.

    ⚠️ ONE SHEET DOESN'T GO ROUND. fit_fill flattens its facets (onto their
    mean plane, or conformally): a ring all round a hole doesn't lay flat. On
    test18 the round all round the slot (26 faces, 3,723 facets) came back
    from all four tolerances empty, after 165 s. A quadric goes round (a
    torus, a cylinder: periodic surfaces); a free-form patch or a tube is
    fitted on each half of the ring instead - two faces, not twenty-six.
    """
    def checked(p, F):
        P = np.vstack([topo.verts[i] for i in F])
        if p is None or not np.isfinite(_worst(p, P)):
            return None
        p.rms = float(np.sqrt(np.mean(p.dist(P) ** 2)))
        return p

    def sheets(k_):
        # ⚠️ A HALF THAT DOESN'T HOLD IS CUT IN TWO AGAIN (HINT_SPLITS times at most). p24's round all along a
        # closed spline outline (7,081 facets): one half held, the other - round the outline's tight end - not at
        # 30 x the tolerance, and the whole hint went back to the seeds (51 faces, a mosaic). In quarters every
        # piece held within 7.6e-3. A free-form patch only: a tube is one by construction.
        # (parts: the group whole has failed already, see apply_hints)
        azim = parts is not None
        ring = azim or _is_ring(topo, G)
        todo = [(F, 0) for F in (parts if azim else _hint_halves(topo, G, min_faces) if ring else [G])]
        out = []
        while todo:
            F, depth = todo.pop(0)
            # (cut before widening: a piece takes the 10 and 30 x tolerances only once it can't be cut further)
            last = k_ != "freeform" or depth >= HINT_SPLITS
            p = None if azim and not last and _is_ring(topo, F) else checked(_hint_tube(topo, F, tol) if k_ == "tube" else
                        _hint_free(topo, F, tol, min_faces, (1.0, 3.0, 10.0, 30.0) if last or depth == 0 and not ring else (1.0, 3.0),
                                   arcs_cap), F)
            if p is None and not last:
                sub = _hint_halves(topo, F, min_faces, azim)
                if sub:
                    Log.debug(f"  hand fix: no {k_} holds {len(F)} of its {len(G)} facets: cut in {len(sub)}")
                    todo += [(g, depth + 1) for g in sub]
                    continue
            if p is None:
                Log.debug(f"  hand fix: no {k_} holds {len(F)} of its {len(G)} facets")
                return []
            out.append((p, F))
        return out

    if kind == "tube":
        return sheets("tube")
    if kind == "freeform":
        return sheets("freeform") if allow_free else []
    p = checked(fit_hint_quadric(kind, topo.verts, topo.norms, topo.areas, G, tol), G)
    if p is not None or kind != "auto":
        return [(p, G)] if p is not None else []
    if near is not None:
        # ⚠️ A NEAR QUADRIC BEFORE A FREE-FORM PATCH (near: a refit/contours.py hint, that read a plane, cylinder or
        # cone within `near` mm off the mesh): test9's face 7647, a cylinder within 5 microns, 9 facets - past the
        # 2 x tolerance above, the B-spline it got stood its facets 0.055 mm off and its edge's tolerance went
        # 0.07 -> 0.11 mm.
        # ⚠️ THE SIMPLEST WITHIN `near`, NOT THE CLOSEST: on three strips a cone has a slope to spare, and test9's
        # r24.9 band took one of 0.57 degrees, its axis 0.48 mm off the cylinder beside it - their rim a chord no
        # curve could take. A cylinder holding it within `near` is the cylinder.
        P = np.vstack([topo.verts[i] for i in G])
        for k_ in ("plane", "cylinder", "cone"):
            c = fit_hint_quadric(k_, topo.verts, topo.norms, topo.areas, G, tol)
            if c is not None and _worst(c, P) <= near:
                c = checked(c, G)
                if c is not None:
                    return [(c, G)]
        # ⚠️ ...AND THE ONE CONTOURS FOUND, WHERE THESE FACETS' NORMALS CAN'T TELL THE AXIS: a coarse 45-degree
        # chamfer of 19 facets has them on a 3-degree arc, and its cone's axis is anywhere in a plane (test9's top
        # rims, 32-147 mm2 each: a B-spline, or flats). contours scanned that plane; the vertices refine it here,
        # within a degree of where it was.
        if surface is not None:
            Pu = np.unique(np.round(P, 9), axis=0)
            c = surface
            try:
                q = lm_refine(surface, Pu, stall=True)
                if q is not None and _worst(q, Pu) < _worst(c, Pu) \
                        and abs(float(q.axis @ c.axis)) >= math.cos(math.radians(1.0)) * float(np.linalg.norm(q.axis) * np.linalg.norm(c.axis)):
                    c = q
            except Exception:
                pass
            # (or, as contours read it, but for the end of a strip: contours' _wall_but_an_end)
            if _worst(c, P) > near:
                off = [i for i in G if _worst(surface, np.asarray(topo.verts[i])) > near]
                if sum(topo.areas[i] for i in off) <= HINT_END * sum(topo.areas[i] for i in G) and _worst(surface, P) <= 3.0 * near:
                    c = checked(_no_taper(surface, P, tol), G)
                    if c is not None:
                        return [(c, G)]
            elif checked(c, G) is not None:
                return [(c, G)]
    out = sheets("freeform") if allow_free else []
    if out:
        return out
    P = np.vstack([topo.verts[i] for i in G])
    cands = [fit_hint_quadric(k_, topo.verts, topo.norms, topo.areas, G, tol) for k_ in ("plane", "cylinder", "cone", "sphere", "torus")]
    cands = [c for c in cands if c is not None]
    p = checked(min(cands, key=lambda c: _worst(c, P)), G) if cands else None
    return [(p, G)] if p is not None else []


def _simplest_left(prim: "Prim", topo, faces: List[int], tol_fit: float) -> "Prim":
    """
    ⚠️ WHAT A HAND FIX LEAVES OF A REGION GETS ITS TYPE REOPENED.
    A hole wall in strips has its vertices on two circles only, and with the
    first row of the rounds at both ends, four: test16's r 7 bore, R8.5 r1.5
    rounds top and bottom, went to a seed as one "torus" R105.7 r99.0 exact
    through all four rings. Once the rounds' hints took their rows, the wall
    kept that barrel: vertices to 1.6e-5, its middle 0.37 mm inside the
    bore. The surface was chosen for facets the region no longer has: the
    simplest one (cylinder < cone < sphere < torus) that holds what is left
    within the tolerance, its normals too, takes its place.
    """
    if prim.kind not in (AXIAL, SPHERE, TORUS) or len(faces) < 3:
        return prim
    P = np.vstack([topo.verts[i] for i in faces])
    Nrep = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in faces])
    N = np.array([topo.norms[i] for i in faces])
    W = np.array([max(topo.areas[i], 1e-9) for i in faces])
    try:
        cands = rank_primitives(P, Nrep, N, W, max_ndev=15.0)
    except Exception:
        return prim
    for c in sorted(cands, key=_rank):
        if c.kind == PLANE or _rank(c) >= _rank(prim):
            continue
        try:
            c = lm_refine(c, P, iters=12)
            if c is None or float(np.abs(c.dist(P)).max()) > tol_fit or normal_deviation(c, P, Nrep) > 15.0:
                continue
        except Exception:
            continue
        Log.debug(f"  what a hand fix left of {prim.label()} ({len(faces)} facets) is a {c.label()}")
        return c
    return prim


HINT_RIM_ROWS = 2  # rows of facets a contours free-form hint may take past its border (see _hint_rim)


def _hint_rim(topo, pieces, Rs, busy: Set[int], tol_fit: float, min_faces: int, tag: str):
    """
    A contours hint's free-form pieces grown by the rows of facets just past the group whose vertices lie on them,
    each piece fitted again over them; a piece whose new patch doesn't hold keeps what it had.

    ⚠️ CONTOURS' BORDER CAN SIT A ROW OFF A TANGENT EDGE. Along p24's round at the foot of a closed spline outline
    its border ran one row up the wall: the hint took the wall's lowest row and left the round's first row by the
    plate - 196 facets, vertices 1.7e-3 off the round's patches (median; the wall's row: 0.35). Left out, they came
    back from the seeds as 30-odd slivers of 0.2-0.7 mm2, planes and patches.
    """
    out_p, out_R = [], []
    claimed = set(busy) | {i for _, F in pieces for i in F}
    for (pr, F), R in zip(pieces, Rs):
        if R.prim.kind != FREE:
            out_p.append((pr, F))
            out_R.append(R)
            continue
        lim = max(2.0 * tol_fit, R.max_res)
        cur, add = set(F), []
        for _ in range(HINT_RIM_ROWS):
            ring = {j for i in cur for j in topo.adj[i] if j not in claimed and j not in cur and topo.planar[j]}
            new = [j for j in sorted(ring) if float(np.abs(pr.dist(np.asarray(topo.verts[j]))).max()) <= lim]
            if not new:
                break
            add += new
            cur |= set(new)
        if not add:
            out_p.append((pr, F))
            out_R.append(R)
            continue
        F2 = sorted(cur)
        # (fitted again over them; else the patch as it is, its vertices already within lim of them)
        p2 = _hint_free(topo, F2, tol_fit, min_faces, (1.0, 3.0))
        R2 = describe_region(p2, topo, F2) if p2 is not None else None
        if R2 is None or R2.max_res > max(lim, R.max_res):
            p2 = pr
            R2 = describe_region(pr, topo, F2)
        if R2 is None or R2.max_res > max(lim, R.max_res) or R2.sag > max(1.5 * R.sag, R.sag + tol_fit):
            Log.debug(f"{tag}: {len(add)} facets past its border would not hold" + (f" ({R2.max_res:.1e}, sag {R2.sag:.1e})" if R2 else ""))
            out_p.append((pr, F))
            out_R.append(R)
            continue
        Log.debug(f"{tag}: +{len(add)} facets past its border")
        claimed |= set(add)
        out_p.append((p2, F2))
        out_R.append(R2)
    return out_p, out_R


# _hint_bends: facets of a piece, its share of the area, ratio of the turning
# rates of the two classes, the log-rate's median jump across the cut
BEND_TRIS, BEND_SHARE, BEND_RATIO, BEND_JUMP = 30, 0.1, 3.0, 0.5


def _hint_bends(topo, G: List[int]) -> List[List[int]]:
    """
    A group of facets cut where its normals start to turn faster, or [].
    ⚠️ A ROUND TANGENT TO A FREE-FORM WALL IS ANOTHER FACE. Across a tangent
    edge there is no dihedral: p24's round along a spline outline (r 2-4) and
    the wall it rounds reach here as one group of 8,269 facets, and its patches
    held the vertices with a bulge of 0.95 mm between them. The normals turn
    7 x faster on the round. The facets are parted in two by that rate (Otsu
    on its log), the classes smoothed by their neighbours, pieces under
    BEND_TRIS facets back to the piece around them. Only for a hint nothing
    holds: on every group (refit/contours.py) it cost test18 its arcs.
    """
    if len(G) < 2 * BEND_TRIS:
        return []
    Gs = set(G)
    turn: Dict[int, List[float]] = {i: [] for i in G}
    for i in G:
        for k in topo.f_edges[i]:
            for j in topo.e_faces[k]:
                if j in Gs and j != i:
                    a, b = topo.e_verts[k]
                    t = topo.vpos[b] - topo.vpos[a]
                    d = topo.cents[j] - topo.cents[i]
                    d = d - t * float(d @ t) / max(float(t @ t), 1e-300)
                    turn[i].append(math.acos(max(-1.0, min(1.0, float(topo.norms[i] @ topo.norms[j])))) / max(float(np.linalg.norm(d)), 1e-9))
    q = np.log(np.maximum([np.mean(turn[i]) if turn[i] else 0.0 for i in G], 1e-4))
    A = np.array([topo.areas[i] for i in G])
    o = np.sort(q)
    n = len(o)
    w = np.arange(1, n) / n
    c = np.cumsum(o)[:-1]
    m0, m1 = c / np.arange(1, n), (o.sum() - c) / np.arange(n - 1, 0, -1)
    j = int(np.argmax(w * (1.0 - w) * (m1 - m0) ** 2))
    hi = q > 0.5 * (o[j] + o[j + 1])
    if hi.all() or not hi.any() or min(A[hi].sum(), A[~hi].sum()) < BEND_SHARE * A.sum() \
            or float(np.median(q[hi]) - np.median(q[~hi])) < math.log(BEND_RATIO):
        return []
    cls = dict(zip(G, hi.tolist()))
    near = {i: [j for j in topo.adj[i] if j in Gs] for i in G}
    for _ in range(3):
        cls = {i: (not c) if 2 * sum(cls[j] != c for j in near[i]) > len(near[i]) else c for i, c in cls.items()}
    for _ in range(100):
        P = sorted((g for v in (True, False) for g in _face_groups([i for i in G if cls[i] is v], topo.adj)), key=lambda g: (len(g), min(g)))
        if len(P[0]) >= BEND_TRIS or len(P) == 1:
            break
        for i in P[0]:
            cls[i] = not cls[i]
    if len(P) < 2 or len(P[0]) < BEND_TRIS:
        return []
    lq = dict(zip(G, q.tolist()))
    if float(np.median([abs(lq[i] - lq[j]) for i in G for j in near[i] if cls[i] != cls[j]])) < BEND_JUMP:
        return []  # (the rate changes gradually there: one surface)
    return [sorted(g) for g in P]


# A contours free-form hint nothing holds goes to the seeds where one of their
# regions has this much of its area: cut in patches, test15's 1,424 mm2 group
# lost the exact tori and arcs round the one B-spline that has 77% of it.
HINT_SEED_SHARE = 0.7

ORPHAN_OFF, ORPHAN_TURN = 0.02, 25.0  # what a contours hint left goes to a seed region this far off at most (mm), turned this much (degrees)


def _orphans_home(topo, out: List[Region], left: List[List[int]], tol_fit: float, min_faces: int) -> List[Region]:
    """
    The few facets a contours hint left of a region, too few for one of their own, joined to the seed region beside
    them that holds them best: an analytic one as it is, a free-form one fitted again over them.

    ⚠️ LEFT ALONE THEY STAY FLAT. The first conversion had put two triangles of the bore, 11 microns off it, in the strip
    of each of test17's slots; the strips' hints gave them back and nothing took them: 210 faces for 187, and the whole
    second conversion went to waste. Never to a hint's own face: contours left them out of it.
    """
    owner = {i: k for k, R in enumerate(out) for i in R.faces}
    cos = math.cos(math.radians(ORPHAN_TURN))
    for G in left:
        V = np.vstack([np.asarray(topo.verts[i]) for i in G])
        best = None
        for k in sorted({owner[j] for i in G for j in topo.adj[i] if j in owner}):
            R = out[k]
            if R.prim is None or any(float(topo.norms[i] @ topo.norms[j]) < cos for i in G for j in topo.adj[i] if owner.get(j) == k):
                continue
            union, pr = sorted(set(R.faces) | set(G)), R.prim
            if pr.kind == FREE:
                pr = _hint_free(topo, union, tol_fit, min_faces, (1.0, 3.0))
                if pr is None:
                    continue
            off = float(np.abs(pr.dist(V)).max())
            if off > ORPHAN_OFF or (best is not None and off >= best[0]):
                continue
            Q = describe_region(pr, topo, union)
            if Q.max_res > max(R.max_res, ORPHAN_OFF if pr.kind != FREE else 3.0 * tol_fit) or Q.sag > max(1.5 * R.sag, R.sag + ORPHAN_OFF):
                continue
            best = off, k, Q
        if best is None:
            continue
        off, k, Q = best
        Q.note, Q.repeated, Q.fallback = out[k].note, out[k].repeated, out[k].fallback
        Q.bare = out[k].bare or out[k]  # (converted without them if it's rejected with them)
        Q.fobjs = [topo.faces[i] for i in Q.faces]
        out[k] = Q
        owner.update({i: k for i in G})
        Log.debug(f"  {len(G)} facets the hints left, to {Q.prim.label()} beside them ({off:.1e} mm off)")
    return out


def apply_hints(regions: List[Region], topo, tol_fit: float, max_edge_tol: float, min_faces: int, allow_free: bool = True, eng=None) -> List[Region]:
    """
    The hand-fixed groups as regions of their own (R.forced = the Hint),
    first in the list, their facets taken from the regions the seeds made:
    what those had inside a group becomes its fallback (converted if the
    engine refuses it), what they had outside stays theirs.
    """
    if not HINTS or all(h.done for h in HINTS):
        return regions
    diag = float(np.linalg.norm(topo.vpos.max(axis=0) - topo.vpos.min(axis=0))) if len(topo.vpos) else 1.0
    eps = max(2.0 * tol_fit, 1e-6 * diag)
    pl = [i for i in range(topo.nF) if topo.planar[i] and len(topo.verts[i]) >= 3]
    cents = np.array([np.asarray(topo.verts[i]).mean(axis=0) for i in pl]) if pl else np.zeros((0, 3))
    radii = np.array([float(np.linalg.norm(np.asarray(topo.verts[i]) - c, axis=1).max()) for i, c in zip(pl, cents)])

    def rings_of(j):
        i = pl[j]
        return [np.asarray(topo.verts[i])] if len(topo.verts[i]) == 3 else _poly_rings(topo.faces[i])

    own = _hint_owner(len(pl), rings_of, cents, radii, [topo.norms[i] for i in pl], eps, np.array([topo.areas[i] for i in pl]))
    groups: Dict[int, List[int]] = defaultdict(list)
    for j, g in own.items():
        if not HINTS[g].done:
            groups[g].append(pl[j])
    forced: List[Region] = []
    accepted = []
    taken: Set[int] = set()
    for g in sorted(groups):
        h = HINTS[g]
        G = [i for i in groups[g] if i not in taken]
        # (one piece: a facet the points reach across the part isn't the pick)
        G = largest_component(G, topo.adj) if G else []
        # (a hole that is another hint's face stays that hint's: test17's ring of 1,682 facets, once its patches
        # held, took the cone and cylinders of three hints inside it and they never became faces)
        G = _hint_holes(topo, G, taken | {i for k, F in groups.items() if k != g for i in F}) if G else []
        tag = f"Hand fix {g + 1} ({h.kind}{', ' + h.label if h.label else ''})"
        # ⚠️ A COARSE CYLINDER IS THREE FACETS. A hint of refit/contours.py's (max_dev set) names a face it read off
        # the mesh, every triangle of it: test9's 35 cylinders r 250-400 mm in three strips of two triangles,
        # vertices within 1e-7 mm, Phase A made each strip one facet and min_faces (4) left them three planes each.
        # Two facets are enough there; a hand pick keeps min_faces. ⚠️ A PLANE, CYLINDER OR CONE ONLY: a sphere on
        # 2 of its 17 facets (test10's, read off a few triangles of a blend) stood 7.6e-3 off them, an edge 0.159.
        coarse = h.max_dev is not None and h.kind in ("auto", "plane", "cylinder", "cone")
        if len(G) < (2 if coarse else max(2, min_faces)):
            # (the second Phase C finds the few facets the first one left:
            # its verdict says more)
            h.result = h.result or f"only {len(G)} facet{'s' if len(G) != 1 else ''} of it left to fit"
            continue
        def held(parts=None, sheet=None):
            """(pieces, their regions, why they won't do)"""
            pieces = [(sheet, G)] if sheet is not None else fit_hint(h.kind, topo, G, tol_fit, min_faces, allow_free, near=HINT_NEAR if h.max_dev is not None else None,
                              surface=h.surface, arcs_cap=(h.max_dev or HINT_MAX_DEV) * max_edge_tol, parts=parts)
            if not pieces:
                return [], [], f"no {h.kind} fits its {len(G)} facets"
            Rs = [describe_region(pr, topo, F) for pr, F in pieces]
            if sheet is not None:
                # (its own vertices: Topo.verts has the far end of a chord for a vertex on it, and one of these was
                # past the border, on the other side of the blade, 0.45 mm off - what fit_fill was refused for too)
                Rs[0].max_res = sheet.max_res
            worst, cap = max(R.max_res for R in Rs), (h.max_dev or HINT_MAX_DEV) * max_edge_tol
            if h.max_dev is not None:
                # (a hint no one picked - refit/contours.py's: on test12 a free-form patch within 12 microns of the
                # vertices had its facets 0.16 mm off it, and its edges' tolerance went 0.08 -> 0.29 mm)
                # A free-form patch only: a plane, cylinder, cone... the vertices lie on has its facets off it by the
                # chords' sag, as the CAD tessellated it (test9's coarse cylinders r 250-400 mm: vertices 1e-7 mm,
                # facets 0.12 mm - three planes each before).
                worst = max(worst, max((R.sag for R in Rs if R.prim.kind == FREE), default=0.0))
                # ⚠️ ...AND THE CHORDS' OWN SAG ON COARSE FACETS: test9's top rim blend (15 triangles, edges 3.4 mm) took
                # a patch through its vertices 0.061 mm off its facets, past 0.059 - the chords of a 10 mm round hold
                # 0.05 of that - and stayed eight flats, single triangles. Up to 1.5 x what the chords hold, within 2.5
                # caps; test9's fine faces (edges 0.15 mm, chords 2e-3) whose patches stood 0.07-0.1 off are still out.
                if worst > cap:
                    free = [F for (pr, F), R in zip(pieces, Rs) if R.prim.kind == FREE]
                    if free:
                        cap = min(2.5 * cap, max(cap, 1.5 * max(_chord_sag(topo, F) for F in free)))
            if worst > cap:
                return [], [], f"its {h.kind} stands {worst:.2g} mm off the facets, past {cap:.2g} mm: better tessellated than deformed"
            return pieces, Rs, ""

        pieces, Rs, why = held()
        if why and h.kind == "freeform" and h.max_dev is not None and allow_free:
            # ⚠️ A FEW COARSE FACETS BETWEEN TWO RAILS: the walls of shovel4's neck, 492 mm2 in 23 facets, every vertex
            # on their border. fit_fill was refused 0.45 mm off, and they stayed 23 planes each; fit_sheet, on their
            # triangles, holds them within the chords' own sag, 0.09, with 4 x 11 poles.
            # (not where the seeds have one analytic surface over most of it)
            Gs, area = set(G), sum(topo.areas[i] for i in G)
            lead = max((sum(topo.areas[i] for i in R.faces if i in Gs) for R in regions if R.prim.kind != FREE), default=0.0)
            sh = _hint_sheet(topo, G, tol_fit) if lead < HINT_SEED_SHARE * area else None
            if sh is not None:
                again = held(sheet=sh)
                if again[0]:
                    pieces, Rs, why = again
        if why and h.kind == "freeform" and h.max_dev is not None and allow_free:
            # ⚠️ WHAT NO SHEET HOLDS WHOLE, IN PIECES - WHERE THAT BEATS THE SEEDS. test18's leg: 6 patches for 28
            # faces. But one seed region had 77% of test15's 1,424 mm2 group, and in patches the exact tori and arcs
            # round it were lost; and test17's rails came to 13 patches where the seeds made 8 faces.
            Gs, area = set(G), sum(topo.areas[i] for i in G)
            inside = [sum(topo.areas[i] for i in R.faces if i in Gs) for R in regions]
            lead = max(inside, default=0.0)
            seeds = sum(x > 0.5 * sum(topo.areas[i] for i in R.faces) for x, R in zip(inside, regions))
            for cut in (lambda: _hint_halves(topo, G, min_faces, azim=True), lambda: _hint_bends(topo, G)) if lead < HINT_SEED_SHARE * area else ():
                parts = cut()
                again = held(parts) if len(parts) > 1 else ([], [], "no cut")
                if again[0] and len(again[0]) >= seeds:
                    again = [], [], f"{len(again[0])} pieces for the seeds' {seeds} regions"
                if again[0]:
                    pieces, Rs, why = again
                    break
                Log.debug(f"{tag}: cut in {[len(F) for F in parts]}: {again[2]}")
        if why:
            h.result = why
            Log.warn(f"{tag}: {h.result} - left to the automatic segmentation")
            continue
        # ⚠️ ...BUT ONLY AS DEEP AS THE MESH'S CHORDS SAG ELSEWHERE (Engine.facet_cap, what an automatic region gets).
        # test0's flat wall, four strips 20.4 mm long, took from a hint read off the mesh alone a cylinder r 262
        # through their ends: vertices within 3e-3, facets 0.199 mm below it - the chords of an exact mesh sag
        # 0.002. test9's coarse cylinders r 250-400 (facets 0.12 off) are within what its own chords sag at that
        # radius. Hand picks keep their surface: the user chose it.
        # ⚠️ ...WITH HINT_FACET_SLACK OVER IT: the cap is where the automatic segmentation gave up, and a hint is
        # there to do better. test12_foro's tori/cones/cylinders at 1.0-1.4 x it, all turned away: 230 -> 379 faces,
        # circles 46 -> 35. test0's wall stands 2.5 x, test15's sphere 15 x.
        if h.max_dev is not None and eng is not None:
            deep = None
            for (pr, F), R in zip(pieces, Rs):
                if R.prim.kind != FREE:
                    R.fobjs = [topo.faces[i] for i in F]
                    c_, _ = eng.facet_cap(R)
                    if c_ is not None and R.sag > HINT_FACET_SLACK * c_:
                        deep = (R.sag, HINT_FACET_SLACK * c_)
                        break
            if deep is not None:
                h.result = f"its facets sag {deep[0]:.2g} mm below its {h.kind}, the mesh's chords at most {deep[1]:.2g}: they aren't its chords"
                Log.warn(f"{tag}: {h.result} - left to the automatic segmentation")
                continue
        accepted.append((h, tag, pieces, Rs))
        taken |= {i for _, F in pieces for i in F}
    # ⚠️ THE ROWS PAST A PATCH'S BORDER ONCE EVERY HINT IS DECIDED. p20's variable round ends in 8 facets contours
    # read as a cylinder of their own: while that hint was pending they weren't the round's to grow into, then
    # the cylinder stood 0.26 mm off and was turned away, and they came back from the seeds as four slivers
    # (1.3 mm2), the round's rim curves polylines on them. Grown last, only into what no accepted hint holds.
    for h, tag, pieces, Rs in accepted:
        if h.max_dev is not None and allow_free and any(R.prim.kind == FREE for R in Rs):
            own = {i for _, F in pieces for i in F}
            pieces, Rs = _hint_rim(topo, pieces, Rs, taken - own, tol_fit, min_faces, tag)
            taken |= {i for _, F in pieces for i in F}
        for (pr, F), R in zip(pieces, Rs):
            R.forced = h
            R.repeated = True
            R.note = f"by hand ({h.kind})"
            R.fobjs = [topo.faces[i] for i in F]
            forced.append(R)
            Log.info(f"{tag}: {len(F)} facets -> {pr.label()}, vertices within {R.max_res:.1e} mm (rms {R.rms:.1e}), facets' sag {R.sag:.1e}")
    if not forced:
        return regions
    owner_f = {i: F for F in forced for i in F.faces}
    out: List[Region] = []
    left: List[List[int]] = []
    for R in regions:
        ins = [i for i in R.faces if i in owner_f]
        if not ins:
            out.append(R)
            continue
        for F in forced:
            part = [i for i in ins if owner_f[i] is F]
            if len(part) >= min_faces:
                Q = describe_region(R.prim, topo, part)
                Q.fobjs = [topo.faces[i] for i in part]
                F.fallback.append(Q)
        # (what's left of it, every piece of it big enough: a merged round the
        # pick cut through the middle keeps both its ends)
        rest = [i for i in R.faces if i not in owner_f]
        for part in _face_groups(set(rest), topo.adj):
            if len(part) < min_faces:
                if all(owner_f[i].forced.max_dev is not None for i in ins):
                    left.append(sorted(part))
            else:
                part = sorted(part)
                R2 = describe_region(_simplest_left(R.prim, topo, part, tol_fit), topo, part)
                R2.note, R2.repeated = R.note, R.repeated
                R2.fobjs = [topo.faces[i] for i in part]
                out.append(R2)
    if left and allow_free:
        out = _orphans_home(topo, out, left, tol_fit, min_faces)
    # ⚠️ A NEIGHBOUR ON THE HINT'S OWN SURFACE JOINS IT. The seeds' regions were merged on a common surface before
    # the hints took their facets (Segmenter._merge_cosurface), not after: p25's convex round, a torus R 29.2 r 0.8
    # all round, came from contours as 349 degrees, and the other 13 stayed a seed region on the same torus - two
    # faces, an edge across the round the CAD doesn't have. Taken when the hint's own surface holds its vertices
    # as well as it holds its own (no refit: the hint's surface stays the one it was checked with).
    owner_o = {i: k for k, R in enumerate(out) for i in R.faces}
    gone: Set[int] = set()
    for F in forced:
        if F.prim.kind in (FREE, PLANE):
            continue
        lim = max(2.0 * tol_fit, F.max_res)
        changed = True
        while changed:
            changed = False
            nb = sorted({owner_o[j] for i in F.faces for j in topo.adj[i] if j in owner_o} - gone)
            for k in nb:
                R = out[k]
                if R.prim is None or R.prim.kind != F.prim.kind or getattr(R, "forced", None) is not None:
                    continue
                P = np.vstack([np.asarray(topo.verts[i]) for i in R.faces])
                if float(np.abs(F.prim.dist(P)).max()) > lim:
                    continue
                union = sorted(set(F.faces) | set(R.faces))
                Q = describe_region(F.prim, topo, union)
                if Q is None or Q.max_res > lim or Q.sag > max(1.5 * F.sag, F.sag + tol_fit):
                    continue
                Log.debug(f"{F.note}: +{len(R.faces)} facets of a neighbour on its {F.prim.label()}")
                for a in ("forced", "repeated", "note", "fallback"):
                    setattr(Q, a, getattr(F, a))
                Q.fobjs = [topo.faces[i] for i in union]
                F.__dict__.update(Q.__dict__)
                gone.add(k)
                changed = True
    out = [R for k, R in enumerate(out) if k not in gone]
    return forced + out

