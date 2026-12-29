# 2. TOPOLOGY UTILITIES
# =============================================================================


from refit import *  # noqa: F401,F403
def _size(m) -> int:
    for attr in ("Extent", "Size"):
        fn = getattr(m, attr, None)
        if callable(fn):
            return int(fn())
    return int(len(m))


def _iter_list(lst):
    """
    Iterates a TopTools_ListOfShape. ⚠️ With OCP, native iteration (for s in
    lst) is 50 times faster than the ListIterator called from Python: on a
    part with 10,000 edges that's the difference between 3 s and 0.1 s per
    index.
    """
    try:
        return list(lst)
    except TypeError:
        pass
    it_cls = getattr(_TopTools, "TopTools_ListIteratorOfListOfShape", None)
    out = []
    if it_cls is not None:
        it = it_cls(lst)
        while it.More():
            out.append(it.Value())
            it.Next()
    return out


def explore(shape, kind) -> List:
    """Unique sub-shapes (no duplicates, orientation ignored)."""
    m = TopTools_IndexedMapOfShape()
    te_MapShapes(shape, kind, m)
    return [m.FindKey(i) for i in range(1, _size(m) + 1)]


def count_sub(shape, kind) -> int:
    m = TopTools_IndexedMapOfShape()
    te_MapShapes(shape, kind, m)
    return _size(m)


def shape_stats(shape) -> Dict[str, int]:
    return {
        "solids": count_sub(shape, TopAbs_SOLID),
        "shells": count_sub(shape, TopAbs_SHELL),
        "faces": count_sub(shape, TopAbs_FACE),
        "edges": count_sub(shape, TopAbs_EDGE),
        "verts": count_sub(shape, TopAbs_VERTEX),
    }


def edge_face_map(shape):
    m = TopTools_IndexedDataMapOfShapeListOfShape()
    te_MapAncestors(shape, TopAbs_EDGE, TopAbs_FACE, m)
    return m


def count_free_edges(shape) -> int:
    """Edges with a single face: 0 = closed shell.
    ⚠️ A DEGENERATED edge (a cone's apex, a sphere's pole: a point that
    spans a stretch of u) belongs to one face by construction: it closes
    the face's wire in (u, v), not a hole in the shell."""
    m = edge_face_map(shape)
    return sum(1 for i in range(1, _size(m) + 1) if _size(m.FindFromIndex(i)) == 1 and not bt_Degenerated(td_Edge(m.FindKey(i))))


_SFT = _ShapeFix.ShapeFix_ShapeTolerance


def set_tolerance(sub, tol: float) -> None:
    """
    SETS the tolerance of a vertex/edge (even lower). ⚠️
    BRep_Builder.UpdateVertex/UpdateEdge(tol) can only RAISE it: a rollback
    done with those never brings anything back down.
    """
    try:
        _SFT().SetTolerance(sub, float(max(tol, 1e-9)), sub.ShapeType())
    except Exception:
        pass


def face_edges_map(shape):
    """edge(map index) -> [faces] built by walking the faces.
    ⚠️ ef.FindFromIndex(k) copies a C++ list on every call (0.3 ms): on
    10,000 edges x 30 rebuilds that's 80 s. Built this way it's almost
    free."""
    emap = TopTools_IndexedMapOfShape()
    te_MapShapes(shape, TopAbs_EDGE, emap)
    fmap = TopTools_IndexedMapOfShape()
    te_MapShapes(shape, TopAbs_FACE, fmap)
    e_faces = [[] for _ in range(_size(emap))]
    for i in range(1, _size(fmap) + 1):
        f = fmap.FindKey(i)
        ex = TopExp_Explorer(f, TopAbs_EDGE)
        seen = set()
        while ex.More():
            k = emap.FindIndex(ex.Current())
            if k > 0 and k not in seen:
                seen.add(k)
                e_faces[k - 1].append(i - 1)
            ex.Next()
    return emap, fmap, e_faces


BRepGProp_Face = _BRepGProp.BRepGProp_Face


def vpos(v) -> np.ndarray:
    p = bt_Pnt(td_Vertex(v))
    return np.array([p.X(), p.Y(), p.Z()], dtype=float)


def face_vertices(face) -> np.ndarray:
    return np.array([vpos(v) for v in explore(face, TopAbs_VERTEX)], dtype=float)


# ⚠️ AN AREA IS MEASURED ONCE PER FACE. Every Topo has its own lazy areas,
# and a new Topo is made for every pass of the arcs, every phase, the
# segmentation's TopoLite: the same faces measured again - on test15 a
# third of the 86,000 areas, 7 s of the arm's B-spline integrations (all
# 50,000 repeats on test15 and test18 gave the same bits). Matched by
# IsSame (same TShape and location: the area ignores the orientation); a
# face edited in place keeps its integral (the edges' tolerances; a new
# edge's pcurves go on the new face). Emptied past 200,000 faces.
_AREA_MEMO: dict = {}  # hash(face) -> [(face, area)]


def face_area(face) -> float:
    h = hash(face)
    for f_, a_ in _AREA_MEMO.get(h, ()):
        if f_.IsSame(face):
            return a_
    g = GProp_GProps()
    gp_Surface(face, g)
    a = abs(float(g.Mass()))
    if len(_AREA_MEMO) > 200000:
        _AREA_MEMO.clear()
    _AREA_MEMO.setdefault(h, []).append((face, a))
    return a


def face_area_exact(face, eps: float = 1e-9) -> float:
    # ⚠️ THE DEFAULT INTEGRATION IS OFF BY MORE THAN A CRESCENT on a big
    # face with many edges: test9's r 404 lettered wall, 157 mm2 and 71
    # edges, read 156.9085 against 156.9047 (3.8e-3) - and every arc of the
    # letters beside it, 1.4e-3 allowed, was refused for that noise. With an
    # eps it costs 0.03 s there, so only a check that failed asks for it.
    g = GProp_GProps()
    gp_Surface(face, g, eps)
    return abs(float(g.Mass()))


# ⚠️ ...BUT NOT ON EVERY FACE. With an eps the integral walks every edge
# across the surface's spans: test15's thread flanks, B-splines of 213
# spans inside 1,684 and 1,632 polyline edges, take 36-45 s each, whatever
# the eps (1e-6 to 1e-9) - 943 s of the first arcs pass, 118 -> 640 s. Its
# other faces, up to 383 edges x 13 spans, take 0.6 s at most. Past this
# cost only the change is measured (face_area_change_exact).
EXACT_AREA_MAX_COST = 20000  # edges x spans


def face_area_exact_cost(face) -> int:
    """What face_area_exact costs, in edges x the surface's spans (the
    B-spline's knot spans along its longer direction, 1 for any other)."""
    ad = BRepAdaptor_Surface(td_Face(face), True)
    spans = max(ad.NbUKnots(), ad.NbVKnots()) - 1 if ad.GetType() == _GeomAbs.GeomAbs_BSplineSurface else 1
    return count_sub(face, TopAbs_EDGE) * max(1, spans)


def face_area_change_exact(F_old, F_new, eps: float = 1e-9) -> Optional[float]:
    """
    area(F_new) - area(F_old) for two faces on one surface, integrated with
    an eps over the edges that differ alone (both read FORWARD, where a
    valid face's area is positive). None if an edge has no pcurve on that
    surface.
    The area is a sum over the edges (Green's theorem): the edges both faces
    share cancel, and what is left is the loop the swapped edges make (the
    chain one way, its curve back), integrated inside its own UV bounds -
    0.3-19 s on test15's thread flanks, and the same as the two whole faces
    to 4e-3 (crescents of 0.1-1.4). ⚠️ NOT EVERYWHERE THE SAME: where the
    new edge's ends miss its neighbors' by a vertex tolerance in UV, the
    whole face's integral counts that gap across the whole face, and this
    loop only across itself - on short chains a tenth of it (test15 faces
    18, 40, 45: 1.3e-3 against 1.5e-2). Hence only past EXACT_AREA_MAX_COST.
    """
    loc = TopLoc_Location()
    srf = BRep_Tool.Surface_s(F_old, loc)
    fo, fn = F_old.Oriented(TopAbs_FORWARD), F_new.Oriented(TopAbs_FORWARD)

    def edges(F):
        out: Dict[int, list] = {}
        ex = TopExp_Explorer(F, TopAbs_EDGE)
        while ex.More():
            e = ex.Current()
            out.setdefault(hash(e), []).append(e)
            ex.Next()
        return out

    eo, en = edges(fo), edges(fn)

    def only(a, b):  # the edges of a that b lacks (IsSame: orientation ignored)
        return [e for h, lst in a.items() for e in lst if not any(e.IsSame(x) for x in b.get(h, ()))]

    loop = only(en, eo) + [e.Reversed() for e in only(eo, en)]
    if not loop:
        return 0.0
    Fc = TopoDS_Face()
    bb = BRep_Builder()
    bb.MakeFace(Fc, srf, loc, float(bt_Tolerance(F_old)))
    w = TopoDS_Wire()
    bb.MakeWire(w)
    for e in loop:
        bb.Add(w, e)
    bb.Add(Fc, w)
    cos_ = _st(BRep_Tool, "CurveOnSurface")
    for e in loop:
        try:
            if cos_(td_Edge(e), Fc, 0.0, 0.0) is None:
                return None
        except Exception:
            return None
    g = GProp_GProps()
    gp_Surface(Fc, g, eps)
    return float(g.Mass())


_VOL_MEMO: list = []  # [(shape, volume)], most recent last


def shape_volume(shape) -> float:
    # ⚠️ THE SAME SOLID WAS MEASURED OVER AND OVER: a phase's volume after
    # is the next one's before, the Engine's vol0, the arcs' v0 - on
    # test15 four to five seconds each, 39 s in all. The last few results
    # are kept, matched by IsEqual (same TShape, location and orientation).
    # (What is edited in place - vertex tolerances, pcurves added to new
    # edges - doesn't move the integral; a real change goes through
    # ReShape, which makes a new solid. The test: the same STEP.)
    for s, v in _VOL_MEMO:
        try:
            if s.IsEqual(shape):
                return v
        except Exception:
            pass
    g = GProp_GProps()
    gp_Volume(shape, g)
    v = float(g.Mass())
    _VOL_MEMO.append((shape, v))
    del _VOL_MEMO[:-6]
    return v


def shape_volume_exact(shape, eps: float = 1e-6) -> float:
    # (2-3 s on test9 against 0.1 s: only for a check the default failed)
    g = GProp_GProps()
    gp_Volume(shape, g, eps)
    return float(g.Mass())


def edge_length(edge) -> float:
    g = GProp_GProps()
    gp_Linear(edge, g)
    return float(g.Mass())


def face_surface_type(face) -> int:
    return BRepAdaptor_Surface(td_Face(face), True).GetType()


def face_plane_normal(face) -> Optional[np.ndarray]:
    """OUTWARD normal of a planar face (None if not planar)."""
    f = td_Face(face)
    ad = BRepAdaptor_Surface(f, True)
    if ad.GetType() != GeomAbs_Plane:
        return None
    d = ad.Plane().Axis().Direction()
    n = np.array([d.X(), d.Y(), d.Z()], dtype=float)
    if f.Orientation() == TopAbs_REVERSED:
        n = -n
    nn = np.linalg.norm(n)
    return n / nn if nn > 1e-12 else None


def face_plane_point(face) -> np.ndarray:
    ad = BRepAdaptor_Surface(td_Face(face), True)
    p = ad.Plane().Location()
    return np.array([p.X(), p.Y(), p.Z()], dtype=float)


def max_tolerance(shape) -> float:
    try:
        return float(ShapeAnalysis_ShapeTolerance().Tolerance(shape, 1))
    except Exception:
        return float("nan")


_BC_NAMES: Dict[int, str] = {}
for _n in dir(_BRepCheck):
    if _n.startswith("BRepCheck_") and _n != "BRepCheck_Analyzer":
        try:
            _BC_NAMES[int(getattr(_BRepCheck, _n))] = _n[10:]
        except Exception:
            pass


def _bc_name(st) -> str:
    return str(st).split("_")[-1]


def _probe_face(an, F) -> List[str]:
    """
    Statuses of an invalid face read from the single checkers, which return
    a BRepCheck_Status directly (OCP 8 can't hand over the status LIST).
    """
    out: List[str] = []
    try:
        bf = _BRepCheck.BRepCheck_Face(F)
        for st in (bf.IntersectWires(False), bf.ClassifyWires(False), bf.OrientationOfWires(False)):
            out.append(_bc_name(st))
        if bf.IsUnorientable():
            out.append("UnorientableShape")
    except Exception:
        pass
    for w in explore(F, TopAbs_WIRE):
        try:
            if an.IsValid(w):
                continue
            bw = _BRepCheck.BRepCheck_Wire(td_Wire(w))
            bw.Minimum()
            bw.InContext(F)
            e1, e2 = TopoDS_Edge(), TopoDS_Edge()
            for st in (bw.Closed(False), bw.Closed2d(F, False), bw.Orientation(F, False), bw.SelfIntersect(F, e1, e2, False)):
                out.append(_bc_name(st))
        except Exception:
            out.append("InvalidWire")
    return [x for x in dict.fromkeys(out) if x and x != "NoError"]


def check_detail(shape, limit: int = 6) -> List[str]:
    """BRepCheck errors in plain text ([] = valid, and ONLY when valid)."""
    try:
        an = BRepCheck_Analyzer(shape)
        if an.IsValid():
            return []
    except Exception as e:
        return [f"BRepCheck: {e}"]
    out: List[str] = []

    def add(tag: str) -> bool:
        if tag not in out:
            out.append(tag)
        return len(out) >= limit

    for kind, lab in ((TopAbs_FACE, "face"), (TopAbs_WIRE, "wire"), (TopAbs_EDGE, "edge"), (TopAbs_VERTEX, "vertex"), (TopAbs_SHELL, "shell")):
        for s in explore(shape, kind):
            names = None
            try:
                res = an.Result(s)
                if res is not None:
                    names = [_bc_name(st) for st in res.Status()]
            except Exception:
                names = None
            if names is None:
                # ⚠️ OCP 8: Result().Status() raises TypeError ("Unregistered
                # type NCollection_Shared<NCollection_List<BRepCheck_Status>>").
                # The old code swallowed it and returned [] = "valid" for an
                # INVALID face: the engine stopped rejecting broken faces and
                # the output file came out invalid. Here the sub-shape's
                # validity is asked directly, and the names come from the
                # single checkers.
                try:
                    if an.IsValid(s):
                        continue
                except Exception:
                    continue
                if lab == "face":
                    names = _probe_face(an, td_Face(s)) or ["Invalid"]
                elif lab == "wire":
                    continue  # already probed in its face's context
                else:
                    names = ["Invalid"]
            for nm in names:
                if nm and nm != "NoError" and add(f"{lab}:{nm}"):
                    return out
    # ⚠️ an invalid shape must NEVER come back as []: the callers read an
    # empty list as "valid"
    return out or ["shape:Invalid"]


def is_valid(shape) -> bool:
    try:
        return bool(BRepCheck_Analyzer(shape).IsValid())
    except Exception:
        return False


# ⚠️ A SOLID JUST CHECKED ISN'T CHECKED AGAIN. run_phase ends by checking
# its result whole, and the Phase A that follows began by checking the same
# solid again (4.5 s of test15, the arm's B-splines). The verdict is handed
# over with the very object (identity, not IsEqual: a solid edited in place
# - tolerances, pcurves - is the same TShape and could check differently)
# and taken once; nothing between the two touches it (main only passes it
# on).
_CHECKED_VALID: list = [None]


def _valid_handed_over(shape) -> bool:
    s, _CHECKED_VALID[0] = _CHECKED_VALID[0], None
    return s is not None and s is shape


def _face_groups(ids, adj) -> List[set]:
    """Connected groups (by shared edge, adj) of the facets in ids."""
    ids, out = set(ids), []
    while ids:
        st = [ids.pop()]
        g = set(st)
        while st:
            for j in adj[st.pop()]:
                if j in ids:
                    ids.discard(j)
                    g.add(j)
                    st.append(j)
        out.append(g)
    return out


def _face_components(faces) -> List[List[int]]:
    """Groups of faces connected through shared edges."""
    c = TopoDS_Compound()
    b = BRep_Builder()
    b.MakeCompound(c)
    for f in faces:
        b.Add(c, f)
    fmap = TopTools_IndexedMapOfShape()
    te_MapShapes(c, TopAbs_FACE, fmap)
    emap, _, e_faces = face_edges_map(c)
    parent = list(range(len(faces)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for fs in e_faces:
        for g in fs[1:]:
            ra, rb = root(fs[0]), root(g)
            if ra != rb:
                parent[rb] = ra
    groups = defaultdict(list)
    for i, f in enumerate(faces):
        groups[root(fmap.FindIndex(f) - 1)].append(i)
    return list(groups.values())


def _solid_with_voids(shape):
    """
    ⚠️ A PART WITH INTERNAL CAVITIES IS ONE SOLID WITH SEVERAL SHELLS. test12
    (the CAD writes it as BREP_WITH_VOIDS, six sealed cavities) arrives as
    seven closed meshes: the outside one with positive volume, six with
    negative volume (normals into the cavity). Poured into ONE shell they
    make a shell of seven disconnected pieces - BRepCheck lets it through,
    but it isn't what the CAD had and a CAD can take it badly. Here: one
    shell per piece, the outer one plus the cavities. Only when there is
    exactly ONE piece of positive volume: several (separate bodies, test1)
    are left as before. None if it doesn't apply.
    """
    faces = explore(shape, TopAbs_FACE)
    comps = _face_components(faces)
    if len(comps) < 2:
        return None
    b = BRep_Builder()
    shells = []
    for comp in comps:
        sh = TopoDS_Shell()
        b.MakeShell(sh)
        for i in comp:
            b.Add(sh, faces[i])
        sh.Closed(True)
        ms = BRepBuilderAPI_MakeSolid()
        ms.Add(sh)
        shells.append((shape_volume(ms.Solid()), sh))
    shells.sort(key=lambda t: -abs(t[0]))
    sign = 1.0 if shells[0][0] > 0 else -1.0  # the mesh may be inside out
    if sum(1 for v, _ in shells if sign * v > 0) != 1:
        return None
    ms = BRepBuilderAPI_MakeSolid()
    for _, sh in shells:
        ms.Add(sh if sign > 0 else td_Shell(sh.Reversed()))
    if sign < 0:
        Log.warn("Mesh normals point inward: flipping the shells.")
    Log.info(f"{len(shells) - 1} internal cavit{'y' if len(shells) == 2 else 'ies'}: one solid with {len(shells)} shells")
    return ms.Solid()


def make_solid_from_faces(shape):
    """Shell (closed, hopefully) + solid, with the orientation checked."""
    try:
        sol = _solid_with_voids(shape)
        if sol is not None:
            return sol
    except Exception as ex:
        Log.debug(f"cavities: {type(ex).__name__}: {ex}")
    b = BRep_Builder()
    shell = TopoDS_Shell()
    b.MakeShell(shell)
    for f in explore(shape, TopAbs_FACE):
        b.Add(shell, f)
    ms = BRepBuilderAPI_MakeSolid()
    ms.Add(shell)
    sol = ms.Solid()
    try:
        cl = BRepClass3d_SolidClassifier(sol)
        cl.PerformInfinitePoint(1e-6)
        if cl.State() == TopAbs_IN:
            Log.warn("Mesh normals point inward: flipping the shell.")
            sol = td_Solid(sol.Reversed())
    except Exception:
        pass
    return sol


def ensure_solid(shape):
    """If the shape isn't a solid (compound/shell), tries to make one."""
    if count_sub(shape, TopAbs_SOLID) >= 1:
        return shape
    return make_solid_from_faces(shape)

