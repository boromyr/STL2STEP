# 4. PHASE A — MERGING COPLANAR FACES
# =============================================================================
#
# ⚠️ WHY UnifySameDomain WITH AN ANGULAR TOLERANCE ISN'T ENOUGH.
# The "normals within X degrees" criterion has no right calibration:
#   - at 0.05 degrees (the old default), on the test part the 38 mm-long
#     fillet strips were merged with the corner spheres' triangles
#     (0.01-0.05 degrees of difference) and the merged face carried away a
#     tolerance of 0.03 mm: deformed geometry, silently;
#   - at 0.005 degrees, on the second part (0.001 mm2 triangles, 0.01-0.03
#     degrees of float32 noise from the STL) almost nothing merges anymore.
# The right criterion is a DISTANCE: two facets lie on the same plane if
# ALL the vertices of the group are within lin_tol of the group's mean
# plane. Small, noisy facets merge (the deviation is microscopic), long
# crooked strips don't. The groups are computed here in numpy and handed to
# UnifySameDomain, locking (KeepShape) the edges between different groups:
# that way OCC builds the merged faces, but only merges what we tell it to.


from refit import *  # noqa: F401,F403
def face_arrays(shape):
    """
    Data for the planar clustering of ANY shape with planar faces (even
    after phases B/C: curved faces remain their own groups).
    Returns V, lists of vertex indices per face, normals (None if curved),
    areas (0 for the curved faces), edge map, faces per edge.
    """
    emap, fmap, e_faces = face_edges_map(shape)
    vmap = TopTools_IndexedMapOfShape()
    te_MapShapes(shape, TopAbs_VERTEX, vmap)
    V = np.array([vpos(vmap.FindKey(j)) for j in range(1, _size(vmap) + 1)], dtype=float).reshape(-1, 3)
    fv, nrm, areas = [], [], []
    for i in range(1, _size(fmap) + 1):
        f = td_Face(fmap.FindKey(i))
        m = TopTools_IndexedMapOfShape()
        te_MapShapes(f, TopAbs_VERTEX, m)
        fv.append([vmap.FindIndex(m.FindKey(k)) - 1 for k in range(1, _size(m) + 1)])
        n = face_plane_normal(f)
        nrm.append(n)
        # ⚠️ only the planar faces' areas: the curved ones never join a group
        # (planar_clusters pairs planar faces only) and their area was 14 s
        # of BRepGProp on test15's B-spline faces, serial, at every Phase A
        areas.append(face_area(f) if n is not None else 0.0)
    return V, fv, nrm, np.array(areas), emap, fmap, e_faces


def face_scale(V, idx, cap: int = 64) -> float:
    """Typical size of a face: median distance between its vertices."""
    if len(idx) < 2:
        return 1e-12
    P = V[idx]
    if len(P) > cap:
        P = P[np.linspace(0, len(P) - 1, cap).astype(int)]
    d = np.linalg.norm(P[:, None, :] - P[None, :, :], axis=2)
    d = d[d > 0]
    return float(np.median(d)) if d.size else 1e-12


def texture_barrier(V, fv, nrm, areas, e_faces, size_cut: float = 1.5, ang_min_deg: float = 0.2):
    """
    Edges that used to be CAD edges and need to be protected from merging.

    ⚠️ THE MESH REMEMBERS THEM. A tessellator works one CAD face at a time:
    inside a face the texture is uniform, across a CAD edge it changes
    abruptly, because the two sides were tessellated by two independent
    passes (and with two different curvatures: the plane in huge facets,
    the fillet in thin strips). It's visible to the eye on the part and
    it's measurable: on test4 the facet-size jump is 0.00 (median) inside a
    planar face and 1.48 (p90, i.e. almost threefold) across different
    faces.
    Taken alone, the texture jump is sometimes wrong (inside a real planar
    face, Delaunay triangulation mixes slivers and huge triangles), but
    adding one condition is enough: inside a real planar face the facets
    are coplanar to within 0.04 degrees (p99 measured), so a texture jump
    that comes together with a half-degree angle isn't tessellation, it's
    an edge. With "texture > 1.5 AND angle > 0.2 degrees" on test4 the
    false cuts inside a planar face are ZERO and the true cuts 573.
    This matters for TANGENT edges (plane-fillet, where the dihedral is
    nearly zero and no angular criterion sees them): those are exactly the
    ones a loose-tolerance Phase A used to erase, flattening the fillet
    into the plane and taking away from Phase C the surface to recognize.
    """
    nE = len(e_faces)
    bar = np.zeros(nE, dtype=bool)
    if nE == 0:
        return bar
    siz = np.array([face_scale(V, idx) for idx in fv])
    N = np.array([n if n is not None else np.zeros(3) for n in nrm])
    cmin = math.cos(math.radians(ang_min_deg))
    for k, fs in enumerate(e_faces):
        if len(fs) != 2:
            continue
        a, b = fs
        if np.linalg.norm(N[a]) < 0.5 or np.linalg.norm(N[b]) < 0.5:
            continue
        if abs(math.log2(max(siz[a], 1e-12) / max(siz[b], 1e-12))) <= size_cut:
            continue
        if abs(float(N[a] @ N[b])) < cmin:
            bar[k] = True
    return bar


# ⚠️ ang_max 6 degrees: with -a 0.05 on an r=4 fillet, distance alone would
# merge facets up to 18 degrees apart from each other and the fillet would
# turn into a sharp-edged polygon. Truly coplanar faces differ by fractions
# of a degree, so the angular ceiling doesn't remove anything real.
def planar_clusters(V, fv, nrm, areas, e_faces, lin_tol: float, ang_max_deg: float = 6.0, narrow_frac: float = 0.5, barrier=None):
    """
    Planar-group label for every face (union-find).
    Two criteria, both mandatory:
      1. local : sin(angle between the normals) x max extent <= 2 lin_tol,
                 i.e. the REAL deviation the angle produces on the large
                 face. A tiny, noisy facet passes, a 38 mm-long strip
                 tilted 0.03 degrees doesn't;
      2. global: all vertices of the merged group within lin_tol of the
                 group's mean plane.
    With lin_tol = 0.01 you also merge the faces of a surface bulging by 10
    microns: that's the user's choice, and the resulting tolerance is
    recomputed and reported.
    """
    nF = len(fv)
    planar = [n is not None for n in nrm]
    N = np.array([n if n is not None else np.zeros(3) for n in nrm])
    cent = np.array([V[idx].mean(axis=0) if idx else np.zeros(3) for idx in fv])
    Lmax = np.array([float(np.linalg.norm(V[idx].max(axis=0) - V[idx].min(axis=0))) if idx else 0.0 for idx in fv])
    # "narrow" face: area much smaller than the square of its extent.
    # Its normal is barely meaningful, so the local criterion doesn't apply.
    narrow = np.array([a < 0.05 * L * L for a, L in zip(areas, np.maximum(Lmax, 1e-9))])
    narrow_tol = narrow_frac * lin_tol
    pairs = [(fs[0], fs[1]) for k, fs in enumerate(e_faces) if len(fs) == 2 and planar[fs[0]] and planar[fs[1]] and (barrier is None or not barrier[k])]
    parent = np.arange(nF)
    csum_n = N * areas[:, None]
    csum_c = cent * areas[:, None]
    carea = areas.copy()
    cverts = [set(idx) for idx in fv]

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    if pairs:
        pa = np.array(pairs)
        cosd = np.abs(np.einsum("ij,ij->i", N[pa[:, 0]], N[pa[:, 1]]))
        ang = np.degrees(np.arccos(np.clip(cosd, -1.0, 1.0)))
        sin_a = np.sqrt(np.maximum(0.0, 1.0 - cosd**2))
        dev_loc = sin_a * np.maximum(Lmax[pa[:, 0]], Lmax[pa[:, 1]])
        # ⚠️ sin(angle) x extent IS A BOUND, NOT THE DEVIATION. Two triangles
        # of 60 mm2 sharing a side (test12: 24.5 mm long, coplanar within
        # 4e-5 mm) have float32 normals 0.0016 degrees apart: the bound says
        # 6.8e-4, over the 6.2e-4 limit, and one CAD face stayed two. What
        # the angle really moves is each face's vertices off the OTHER's
        # plane: that's measured, for the pairs the bound rejects. (The
        # 38 mm strip tilted 0.03 degrees still fails: its far vertex is
        # two hundredths off.)
        for k in np.nonzero(dev_loc > 2.0 * lin_tol)[0]:
            a0, b0 = pa[k]
            if not fv[a0] or not fv[b0]:
                continue
            d_ab = float(np.abs((V[fv[b0]] - cent[a0]) @ N[a0]).max())
            d_ba = float(np.abs((V[fv[a0]] - cent[b0]) @ N[b0]).max())
            dev_loc[k] = min(dev_loc[k], max(d_ab, d_ba))
        # pairs admitted ONLY because one of the two faces is a sliver:
        # they must be checked against the least-squares plane, not the mean.
        slim = dev_loc > 2.0 * lin_tol
        for k in np.argsort(ang, kind="stable"):
            if ang[k] > ang_max_deg:
                break
            if dev_loc[k] > 2.0 * lin_tol and not (narrow[pa[k, 0]] or narrow[pa[k, 1]]):
                continue
            a_, c_ = find(pa[k, 0]), find(pa[k, 1])
            if a_ == c_:
                continue
            ns = csum_n[a_] + csum_n[c_]
            nn = np.linalg.norm(ns)
            if nn < 1e-12:
                continue
            nrm_ = ns / nn
            cen = (csum_c[a_] + csum_c[c_]) / (carea[a_] + carea[c_])
            vs = np.fromiter(cverts[a_] | cverts[c_], dtype=np.int64)
            Q = V[vs]
            # ⚠️ the AVERAGE normal isn't the best plane: a long, narrow
            # sliver (0.3 x 47 mm) has a poorly determined normal, and one
            # degree is enough to throw away a merge that would be within a
            # micron by least squares. For those slivers we use the
            # least-squares plane of ALL the union's vertices, but with a
            # much tighter tolerance: absorbing a sliver must not cost the
            # rest of the part any precision.
            if float(np.abs((Q - cen) @ nrm_).max()) > lin_tol or slim[k]:
                # ⚠️ TWO TWIN SLIVERS TOO. The least-squares fallback exists to
                # absorb a sliver inside a large face, hence the area ratio.
                # But the tessellation of a fillet produces PAIRS of equal
                # strips (the quadrilateral is warped and the two triangles
                # stay separated by five thousandths of a degree): they are
                # coplanar to within a tenth of a micron, and the 1:1 area
                # ratio kept them apart, doubling the fillet's faces and
                # making the region irregular. If both are slivers the
                # fallback still applies, with its tight tolerance.
                if min(carea[a_], carea[c_]) > 0.2 * max(carea[a_], carea[c_]) and not (narrow[pa[k, 0]] and narrow[pa[k, 1]]):
                    continue
                cen2 = Q.mean(axis=0)
                try:
                    _, _, Vt = np.linalg.svd(Q - cen2, full_matrices=False)
                except np.linalg.LinAlgError:
                    continue
                n2 = Vt[2]
                if float(np.abs((Q - cen2) @ n2).max()) > narrow_tol:
                    continue
                if float(np.abs(n2 @ nrm_)) < math.cos(math.radians(ang_max_deg)):
                    continue
            if len(cverts[a_]) < len(cverts[c_]):
                a_, c_ = c_, a_
            parent[c_] = a_
            csum_n[a_] = ns
            csum_c[a_] = csum_c[a_] + csum_c[c_]
            carea[a_] += carea[c_]
            cverts[a_] |= cverts[c_]
            cverts[c_] = set()
    return np.array([find(i) for i in range(nF)])


def _unify(shape, unify_edges: bool, unify_faces: bool, lin: float, ang_deg: float, keep=None):
    u = ShapeUpgrade_UnifySameDomain(shape, unify_edges, unify_faces, True)
    u.SetLinearTolerance(lin)
    u.SetAngularTolerance(math.radians(ang_deg))
    if hasattr(u, "SetSafeInputMode"):
        u.SetSafeInputMode(True)
    if keep:
        for s in keep:
            u.KeepShape(s)
    # ⚠️ With wide tolerances (e.g. -a 0.05) UnifySameDomain can fail
    # ("Courbes non jointives") merging nearly-collinear edges: in that case
    # the shape is kept as it was, which is still valid.
    try:
        u.Build()
        out = u.Shape()
    except Exception as e:
        Log.warn(f"UnifySameDomain failed ({e}): step skipped, shape unchanged.")
        return shape
    return shape if (out is None or out.IsNull()) else out


def copy_shape(shape):
    """DEEP copy: new faces, new edges, new vertices."""
    cp = _BRepBuilderAPI.BRepBuilderAPI_Copy(shape)
    cp.Perform(shape)
    return cp.Shape()


def refit_face_planes(shape, lin_tol: float) -> int:
    """
    ⚠️ UnifySameDomain gives the merged face the FIRST triangle's plane: on
    a tiny triangle the float32 normal is off by 0.03 degrees and at 4 mm
    away the vertices come out 2e-3 mm off. Here every planar face with
    more than 3 vertices gets the least-squares plane of ITS OWN vertices
    (in place, same edges, same orientation).
    """
    b = BRep_Builder()
    n = 0
    for f in explore(shape, TopAbs_FACE):
        f = td_Face(f)
        ad = BRepAdaptor_Surface(f, True)
        if ad.GetType() != GeomAbs_Plane:
            continue
        V = face_vertices(f)
        if len(V) < 4:
            continue
        c = V.mean(axis=0)
        _, _, Vt = np.linalg.svd(V - c, full_matrices=False)
        nrm = Vt[-1]
        d0 = ad.Plane().Axis().Direction()
        old = np.array([d0.X(), d0.Y(), d0.Z()])
        if float(nrm @ old) < 0:
            nrm = -nrm
        dev_new = float(np.abs((V - c) @ nrm).max())
        p0 = ad.Plane().Location()
        dev_old = float(np.abs((V - np.array([p0.X(), p0.Y(), p0.Z()])) @ old).max())
        if dev_new >= dev_old:
            continue
        loc = TopLoc_Location()
        surf = bt_Surface(f, loc)
        if not loc.IsIdentity():
            continue
        b.UpdateFace(f, Geom_Plane(_mk_pnt(c), _mk_dir(nrm)), loc, 1e-7)
        n += 1
    return n


def removable_vertices(shape, lin_tol: float, planar_only: bool = False):
    """
    Vertices that sit on a STRAIGHT edge between just two faces and are
    aligned (within lin_tol) with the chain: the ones UnifySameDomain can
    remove. The criterion is the distance from the chord of the whole
    merged stretch, not the angle between consecutive segments (which on
    short segments is just float32 noise and on long segments deforms).
    Returns (vertices to LOCK, number of removable ones).
    """
    ef, fmap, e_faces = face_edges_map(shape)
    ve = TopTools_IndexedMapOfShape()
    te_MapShapes(shape, TopAbs_VERTEX, ve)
    nE, nV = _size(ef), _size(ve)
    edges = [td_Edge(ef.FindKey(k)) for k in range(1, nE + 1)]
    fkey = [tuple(sorted(fs)) for fs in e_faces]
    # ⚠️ planar_only: ONLY BETWEEN TWO PLANES. On the final pass the part
    # also has cylinders and spheres whose boundary is still the mesh's
    # polyline: merging those collinear segments rebuilds the curved face's
    # wire, and on test12 UnifySameDomain got its orientation wrong
    # ("UnorientableShape" on 24 cylinders and spheres) - and the whole
    # merge was thrown away. Only asked for when that happened: elsewhere
    # merging them is harmless and saves edges.
    if planar_only:
        fplanar = [BRepAdaptor_Surface(td_Face(fmap.FindKey(i + 1)), True).GetType() == GeomAbs_Plane for i in range(_size(fmap))]
        is_line = [BRepAdaptor_Curve(e).GetType() == GeomAbs_Line and all(fplanar[i] for i in e_faces[k]) for k, e in enumerate(edges)]
    else:
        is_line = [BRepAdaptor_Curve(e).GetType() == GeomAbs_Line for e in edges]
    vp = np.array([vpos(ve.FindKey(j)) for j in range(1, nV + 1)]).reshape(-1, 3)
    e_verts = [(ve.FindIndex(te_FirstVertex(e)) - 1, ve.FindIndex(te_LastVertex(e)) - 1) for e in edges]
    v_edges = [set() for _ in range(nV)]
    for k, (a_, b_) in enumerate(e_verts):
        for j in (a_, b_):
            if j >= 0:
                v_edges[j].add(k)
    v_edges = [sorted(s) for s in v_edges]
    cand = set()
    for j in range(nV):
        es = v_edges[j]
        if len(es) == 2 and is_line[es[0]] and is_line[es[1]] and fkey[es[0]] == fkey[es[1]] and len(fkey[es[0]]) == 2:
            cand.add(j)

    def other(e, j):
        a_, c_ = e_verts[e]
        return c_ if a_ == j else a_

    removable = set()
    seen = set()
    for j in sorted(cand):
        if j in seen:
            continue
        seen.add(j)
        chain = [j]
        for k_dir, e0 in enumerate(v_edges[j]):
            cur, e = j, e0
            while True:
                nxt = other(e, cur)
                if k_dir == 0:
                    chain.append(nxt)
                else:
                    chain.insert(0, nxt)
                if nxt not in cand or nxt in seen:
                    break
                seen.add(nxt)
                es = [x for x in v_edges[nxt] if x != e]
                if not es:
                    break
                cur, e = nxt, es[0]
        if len(chain) < 3:
            continue
        start, k = 0, 1
        while k < len(chain) - 1:
            P0, P1 = vp[chain[start]], vp[chain[k + 1]]
            d = P1 - P0
            L = float(np.linalg.norm(d))
            ok = L > 1e-12
            if ok:
                d /= L
                q = vp[chain[start + 1 : k + 1]] - P0
                ok = bool(np.linalg.norm(q - np.outer(q @ d, d), axis=1).max() <= lin_tol)
            if ok:
                for m in chain[start + 1 : k + 1]:
                    removable.add(m)
                k += 1
            else:
                start = k
                k += 1
    # ⚠️ A FACE KEEPS THREE EDGES. A sliver triangle on test17's bore floor
    # shared two of its sides, nearly in line, with the same cylinder: the
    # merge made them one line, on top of its third side - a face bounded by
    # two coincident lines, valid, and no reader meshes it (collapse_lenses
    # leaves it: both its neighbours are curved). Each vertex removed takes
    # an edge from both its faces; a face left with fewer than three, every
    # face around it curved, keeps its vertices. (Beside a plane the lens
    # goes, as it should: a needle of the raw mesh, collapse_lenses - kept
    # there, test17 came out with a hundred faces more.)
    n_fe = Counter(i for fs in e_faces for i in fs)
    f_nb = defaultdict(set)
    for fs in e_faces:
        for i in fs:
            f_nb[i].update(j for j in fs if j != i)
    flat = {}

    def all_curved(i):
        for j in f_nb[i]:
            if j not in flat:
                flat[j] = BRepAdaptor_Surface(td_Face(fmap.FindKey(j + 1)), True).GetType() == GeomAbs_Plane
            if flat[j]:
                return False
        return True
    for _ in range(4):
        lost = Counter(i for j in removable for i in fkey[v_edges[j][0]])
        short = {i for i, n in lost.items() if n_fe[i] - n < 3 and all_curved(i)}
        if not short:
            break
        removable -= {j for j in removable if short & set(fkey[v_edges[j][0]])}
    keep = [ve.FindKey(j + 1) for j in range(nV) if j not in removable]
    return keep, len(removable)


MOVED_VOLUME = 1e-3  # of the volume: what a merge of coplanar faces never moves
MOVED_OPEN = 0.1  # the same, of an open part (see _blown_up)


def _blown_up(new, old, reach: float) -> bool:
    """
    Whether `new` is no longer the part `old` was: vertices more than `reach` out of its box, or another volume.
    ⚠️ NOTHING ELSE SEES IT. On test20 ShapeFix closed a 1 mm2 face on a nearly flat surface of revolution (r 457)
    through the surface's pole, 900 mm away: same faces, same shells, no free edge, a tolerance under the ceiling -
    and 400,146,636 mm3 instead of 499,768, that every later phase built on.
    ⚠️ AN OPEN PART HAS NO VOLUME OF ITS OWN: BRepGProp measures it from the mean of the vertices, and the merge takes
    vertices away. test14 (11 free edges) went from 128,278 to 127,988 with every face where it was, and all its merge
    was thrown away: 189,495 triangles to the phases after it instead of 44,142 faces.
    """
    def points(s_):
        vm = TopTools_IndexedMapOfShape()
        te_MapShapes(s_, TopAbs_VERTEX, vm)
        return np.array([vpos(vm.FindKey(j)) for j in range(1, _size(vm) + 1)]).reshape(-1, 3)

    A, B = points(old), points(new)
    if not len(A) or not len(B):
        return len(A) != len(B)
    if (B.min(axis=0) < A.min(axis=0) - reach).any() or (B.max(axis=0) > A.max(axis=0) + reach).any():
        return True
    v = abs(shape_volume(old))
    d = abs(abs(shape_volume(new)) - v)
    return d > max(MOVED_VOLUME * v, 1e-9) and (d > MOVED_OPEN * v or not count_free_edges(old))


def _fix_invalid_faces(shape, lt: float):
    """ShapeFix_Face on the faces BRepCheck rejects and nothing else, on a copy. None if it can't be done."""
    try:
        m = copy_shape(shape)
        ctx = _m("ShapeBuild").ShapeBuild_ReShape()
        for f in explore(m, TopAbs_FACE):
            f = td_Face(f)
            if check_detail(f):
                sf = _ShapeFix.ShapeFix_Face(f)
                sf.SetContext(ctx)
                sf.SetPrecision(1e-7)
                sf.SetMaxTolerance(max(lt, 1e-6))
                sf.Perform()
                r = sf.Result()
                if r is not None and not r.IsNull() and not r.IsSame(f):
                    ctx.Replace(f, r)
        out = ctx.Apply(m)
        return None if out is None or out.IsNull() else out
    except Exception as ex:
        Log.debug(f"ShapeFix on the invalid faces failed: {type(ex).__name__}: {ex}")
        return None


def recompute_tolerances(shape) -> float:
    """
    Tolerances RECOMPUTED from the real geometry (vertex-plane, vertex-curve,
    curve-plane) instead of the ones UnifySameDomain inflated. Set, not just
    raised.
    """
    emap, fmap, e_faces = face_edges_map(shape)
    vmap = TopTools_IndexedMapOfShape()
    te_MapShapes(shape, TopAbs_VERTEX, vmap)
    nV, nE, nF = _size(vmap), _size(emap), _size(fmap)
    planes = []
    for i in range(1, nF + 1):
        ad = BRepAdaptor_Surface(td_Face(fmap.FindKey(i)), True)
        if ad.GetType() == GeomAbs_Plane:
            p0 = ad.Plane().Location()
            d0 = ad.Plane().Axis().Direction()
            planes.append((np.array([p0.X(), p0.Y(), p0.Z()]), np.array([d0.X(), d0.Y(), d0.Z()])))
        else:
            planes.append(None)
    v_faces = [set() for _ in range(nV)]
    v_edges = [set() for _ in range(nE and nV)]
    e_verts = []
    for k in range(1, nE + 1):
        e = td_Edge(emap.FindKey(k))
        a_ = vmap.FindIndex(te_FirstVertex(e)) - 1
        b_ = vmap.FindIndex(te_LastVertex(e)) - 1
        e_verts.append((a_, b_))
        for j in (a_, b_):
            if j >= 0:
                v_edges[j].add(k - 1)
                for i in e_faces[k - 1]:
                    v_faces[j].add(i)
    curves = []
    for k in range(1, nE + 1):
        e = td_Edge(emap.FindKey(k))
        try:
            c = bt_Curve(e, 0.0, 0.0)
            t0, t1 = bt_Range(e)
            # ⚠️ a DEGENERATE edge (a sphere's pole point, a seam that closes
            # up) has no 3D curve: bt_Curve returns None, it doesn't raise.
            curves.append(None if c is None else (c, float(t0), float(t1)))
        except Exception:
            curves.append(None)
    worst = 0.0
    vtol = [1e-7] * nV
    for j in range(nV):
        v = td_Vertex(vmap.FindKey(j + 1))
        P = vpos(v)
        d = 0.0
        for i in v_faces[j]:
            pl = planes[i]
            if pl:
                d = max(d, abs(float((P - pl[0]) @ pl[1])))
        for k in v_edges[j]:
            cv = curves[k]
            if cv is None:
                continue
            c, t0, t1 = cv
            ends = []
            for t in (t0, t1):
                q = c.Value(t)
                ends.append(float(np.linalg.norm(P - np.array([q.X(), q.Y(), q.Z()]))))
            d = max(d, min(ends))
        tol = max(1e-7, 1.2 * d + 1e-9)
        # ⚠️ near CURVED faces the tolerance is needed by the pcurves: never lower it
        if any(planes[i] is None for i in v_faces[j]):
            tol = max(tol, float(bt_Tolerance(v)))
        set_tolerance(v, tol)
        vtol[j] = tol
        worst = max(worst, tol)
    for k in range(nE):
        e = td_Edge(emap.FindKey(k + 1))
        tol = 1e-7
        for j in e_verts[k]:
            if j >= 0:
                tol = max(tol, vtol[j])
        cv = curves[k]
        if cv is not None:
            c, t0, t1 = cv
            ts = np.linspace(t0, t1, 5)
            Q = np.array([[c.Value(t).X(), c.Value(t).Y(), c.Value(t).Z()] for t in ts])
            for i in e_faces[k]:
                pl = planes[i]
                if pl:
                    tol = max(tol, 1.2 * float(np.abs((Q - pl[0]) @ pl[1]).max()) + 1e-9)
        if any(planes[i] is None for i in e_faces[k]):
            tol = max(tol, float(bt_Tolerance(e)))
        set_tolerance(e, tol)
        worst = max(worst, tol)
    return worst


def collapse_lenses(shape, area_tol: float = 1e-9):
    """
    ⚠️ ZERO-AREA "LENS" FACES. A fan of collinear triangles (a T-junction
    the exporter closed with needles: test12, eleven at one spot) merges
    into a planar face of ZERO area bounded by two coincident edges between
    the same two vertices. It's valid only while its tolerance covers the
    two edges lying on each other: the tolerance recomputation lowers it,
    BRepCheck calls the face self-intersecting and the whole Phase A merge
    was thrown away for it. It isn't a face at all: it goes, and the face
    on the far side of one of its edges takes the other one - the two faces
    that the lens kept apart become neighbors, nothing moves. (The merge
    is validated as a whole afterwards, as always.)
    Returns (shape, lenses removed).
    """
    emap, fmap, e_faces = face_edges_map(shape)
    f_edges = defaultdict(list)
    for k, fs in enumerate(e_faces):
        for i in fs:
            f_edges[i].append(k)
    rs = BRepTools_ReShape()
    used = set()
    n = 0
    for i, ks in f_edges.items():
        if len(ks) != 2:
            continue
        f = td_Face(fmap.FindKey(i + 1))
        if face_area(f) > area_tol:
            continue
        k1, k2 = ks
        e1, e2 = td_Edge(emap.FindKey(k1 + 1)), td_Edge(emap.FindKey(k2 + 1))
        if e1.IsSame(e2) or any(k in used for k in ks):
            continue
        # ⚠️ the face across e2 gets e1 IN PLACE OF e2, and e1 has no pcurve
        # on it: fine on a plane (computed on the fly), fatal on a torus
        # (test12: a 0.12 mm2 torus fillet came out with zero area and
        # "face:Invalid"). The receiving face must be a plane: roles are
        # swapped if needed, and a lens between two curved faces stays.
        def _planar_across(k):
            others = [j for j in e_faces[k] if j != i]
            return bool(others) and all(BRepAdaptor_Surface(td_Face(fmap.FindKey(j + 1)), True).GetType() == GeomAbs_Plane for j in others)
        if not _planar_across(k2):
            if not _planar_across(k1):
                continue
            e1, e2 = e2, e1
        a1, b1 = te_FirstVertex(e1), te_LastVertex(e1)
        a2, b2 = te_FirstVertex(e2), te_LastVertex(e2)
        if a1.IsSame(b1):
            continue
        if a1.IsSame(a2) and b1.IsSame(b2):
            rep = e1
        elif a1.IsSame(b2) and b1.IsSame(a2):
            rep = td_Edge(e1.Reversed())
        else:
            continue
        rs.Remove(td_Face(f.Oriented(TopAbs_FORWARD)))
        rs.Replace(td_Edge(e2.Oriented(TopAbs_FORWARD)), rep)
        used.update(ks)
        n += 1
    if not n:
        return shape, 0
    try:
        out = rs.Apply(shape)
    except Exception as ex:
        Log.debug(f"lens collapse failed: {ex}")
        return shape, 0
    if count_free_edges(out) > count_free_edges(shape):
        Log.debug("lens collapse opened the shell: skipped")
        return shape, 0
    return out, n


def facets_over_borders(shape, lin_tol: Optional[float] = None, use_barrier: bool = True) -> int:
    """the facets the first Phase A makes of the input across the border of a hint of contours (see hint_borders)"""
    V, fv, nrm, areas, _, _, e_faces = face_arrays(shape)
    cut = hint_borders(V, fv, e_faces)
    if not cut.any():
        return 0
    lt = lin_tol if lin_tol is not None else max(1e-5, 2e-6 * float(np.linalg.norm(V.max(axis=0) - V.min(axis=0)))) * max(1.0, TOL_FACTOR)
    lab = planar_clusters(V, fv, nrm, areas, e_faces, lt, barrier=texture_barrier(V, fv, nrm, areas, e_faces) if use_barrier else None)
    return len({int(lab[e_faces[k][0]]) for k in np.flatnonzero(cut) if lab[e_faces[k][0]] == lab[e_faces[k][1]]})


def phase_a(shape, lin_tol: Optional[float] = None, ang_tol_deg: float = 0.005, validate: bool = False, title: str = "PHASE A — merging coplanar faces", use_barrier: bool = True, hinted: bool = False):
    """hinted: no facet across the border of a hint of contours (hint_borders)"""
    Log.banner(title)
    before = shape_stats(shape)
    Log.info(f"Input    : {before['faces']:,} faces · {before['edges']:,} edges · {before['verts']:,} vertices · {before['solids']} solid")
    free0 = count_free_edges(shape)
    base_ok = _valid_handed_over(shape) or is_valid(shape)
    originale = shape
    t0 = time.perf_counter()
    stato: Dict[str, object] = {}

    def _attempt(block_pts, planar_only=False, open_pts=None):
        """
        ⚠️ WORKING ON A COPY. refit_face_planes, ShapeFix and
        recompute_tolerances modify planes, edges and vertices IN PLACE,
        and they're the same objects as the starting shape's: without a
        copy, after a failed attempt the original is ruined too (measured:
        the input shape, after the round trip, also came out invalid) and
        there's no way to step back.
        block_pts = points inside the planar groups NOT to merge;
        open_pts = the vertices of the free edges a merge left: the groups
        with a facet that has all its own among them (the face that went
        missing) aren't merged either.
        """
        work = copy_shape(originale)
        V, fv, nrm, areas, emap, fmap, e_faces = face_arrays(work)
        diag = float(np.linalg.norm(V.max(axis=0) - V.min(axis=0))) if len(V) else 1.0
        # (a fifth of the vertex tolerance: with it where the mesh raises it)
        lt = lin_tol if lin_tol is not None else max(1e-5, 2e-6 * diag) * max(1.0, TOL_FACTOR)
        if KNOWN:  # (the borders of the CAD's faces, all of them and no other)
            own = known_owner([td_Face(fmap.FindKey(i + 1)) for i in range(len(fv))], [V[idx] for idx in fv], nrm, areas)
            bar = np.array([len(fs) == 2 and own[fs[0]] != own[fs[1]] for fs in e_faces], dtype=bool)
        else:
            bar = texture_barrier(V, fv, nrm, areas, e_faces) if use_barrier else None
            if hinted:
                bar = hint_borders(V, fv, e_faces) | (False if bar is None else bar)
        lab = planar_clusters(V, fv, nrm, areas, e_faces, lt, barrier=bar)
        cen = np.array([V[idx].mean(axis=0) if len(idx) else np.zeros(3) for idx in fv])
        bloccati = set()
        if block_pts is not None and len(block_pts) and len(cen):
            # ⚠️ NOT JUST THE NEAREST CENTROID: the centroid of a large
            # non-convex merged face (183 mm2, 52 edges on test12) falls
            # near some OTHER group, which got blocked instead, and the bad
            # face came back at every retry. Every group with facets on the
            # bad face's plane and inside its box is left alone.
            for W in block_pts:
                W = np.atleast_2d(W)
                q = W.mean(axis=0)
                bloccati.add(int(lab[int(np.argmin(np.linalg.norm(cen - q, axis=1)))]))
                if len(W) >= 3:
                    lo, hi = W.min(axis=0) - 2 * lt, W.max(axis=0) + 2 * lt
                    _, _, Vt = np.linalg.svd(W - q, full_matrices=False)
                    inside = np.all((cen >= lo) & (cen <= hi), axis=1) & (np.abs((cen - q) @ Vt[-1]) <= 2 * lt)
                    bloccati.update(int(x) for x in np.unique(lab[inside]))
        if open_pts is not None and len(open_pts):
            from scipy.spatial import cKDTree

            at_ = cKDTree(open_pts).query(V)[0] <= lt
            bloccati.update(int(lab[i]) for i, idx in enumerate(fv) if len(idx) and at_[list(idx)].all())
        keep = []
        for k, fs in enumerate(e_faces):
            if len(fs) != 2 or lab[fs[0]] != lab[fs[1]] or int(lab[fs[0]]) in bloccati:
                keep.append(emap.FindKey(k + 1))
        if block_pts is None:
            Log.info(
                f"Planar groups (vertices within {lt:.1e} mm of the plane): "
                f"{len(np.unique(lab)):,} · edges locked {len(keep):,}"
                f"{'' if bar is None else f' · of which {int(bar.sum()):,} are CAD edges'}"
                f"   [{time.perf_counter() - t0:.2f}s]"
            )
        m = _unify(work, False, True, lt, 6.0, keep=keep)
        nfix = refit_face_planes(m, lt)
        keep_v, nrem = removable_vertices(m, lt, planar_only)
        if bloccati:
            # ⚠️ a blocked group isn't merged, but its collinear vertices
            # were: the edge merge rebuilt its wire and that was enough to
            # leave it "UnorientableShape" (a 183 mm2 plane of test12, at
            # every retry). Its vertices stay where they are.
            from scipy.spatial import cKDTree

            bv = [j for i in range(len(fv)) if int(lab[i]) in bloccati for j in fv[i]]
            if bv:
                tree = cKDTree(V[sorted(set(bv))])
                vm = TopTools_IndexedMapOfShape()
                te_MapShapes(m, TopAbs_VERTEX, vm)
                have = {vm.FindIndex(v) for v in keep_v}
                for q in range(1, _size(vm) + 1):
                    if q not in have and tree.query(vpos(vm.FindKey(q)))[0] < 1e-9:
                        keep_v.append(vm.FindKey(q))
        if block_pts is None:
            Log.info(f"Re-fitted planes {nfix:,} · removable collinear vertices {nrem:,}")
        m = _unify(m, True, False, lt, 30.0, keep=keep_v)
        m, nlens = collapse_lenses(m)
        if nlens and block_pts is None:
            Log.info(f"Zero-area faces with two coincident edges removed: {nlens}")
        # ⚠️ UnifySameDomain leaves merged faces with the wire marked
        # "UnorientableShape". ShapeFix_Shape fixes it in place.
        try:
            # ⚠️ ON A COPY: ShapeFix sets tolerances, pcurves and SameParameter
            # IN PLACE on the shared sub-shapes. "Discarding" its result when
            # it opens the shell kept those changes anyway: on test12 the
            # merge came back with 404 invalid faces instead of 7.
            sf = ShapeFix_Shape(copy_shape(m))
            sf.SetPrecision(1e-7)
            sf.SetMaxTolerance(max(lt, 1e-6))
            sf.Perform()
            fixed = sf.Shape()
            # ⚠️ BUT IT CAN ALSO OPEN THE SHELL: a 0.8-micron edge in the
            # contour removes it from ONE face and leaves it in the other.
            # An "UnorientableShape" wire is a nuisance, an open shell is a
            # defect: if it opens the shell, the uncorrected shape is kept.
            # ⚠️ ...OR SPLIT IT: an island face inside a big B-spline (test15's
            # tube, eight of them) came back as a second face on the
            # B-spline over the same contour, the two a closed lens - ten
            # shells in the solid, no free edge, no invalid face, and the
            # whole merge thrown away. Neither more shells nor more faces.
            # ⚠️ ...OR BLOW UP A TOLERANCE, whatever SetMaxTolerance says: on
            # test19 a closed r 3.2 circle between a torus and a B-spline got
            # a pcurve starting half a turn away and 6.45 mm of tolerance to
            # cover it - "valid", 4% of the volume gone, and the next phases
            # built on it (the installed version's first pass came out open).
            # Then the fix goes only to the faces that need it: without any,
            # one 3e-5 mm2 plane stayed invalid and the merge was thrown away.
            if fixed is not None and not fixed.IsNull():
                cap = 10.0 * max(max_tolerance(m), lt)
                same = lambda s_: (count_free_edges(s_) <= count_free_edges(m) and count_sub(s_, TopAbs_SHELL) <= count_sub(m, TopAbs_SHELL)
                                   and count_sub(s_, TopAbs_FACE) <= count_sub(m, TopAbs_FACE))
                sane = lambda s_: max_tolerance(s_) <= cap and not _blown_up(s_, m, cap)
                ok_ = same(fixed)
                if ok_ and not sane(fixed):
                    fixed = _fix_invalid_faces(m, lt)
                    ok_ = fixed is not None and same(fixed) and sane(fixed)
                    Log.debug(f"ShapeFix was blowing up a tolerance or a face: {'done on the invalid faces alone' if ok_ else 'discarded'}")
                if ok_:
                    m = fixed
                else:
                    # ⚠️ AND WITHOUT IT THE TOLERANCES ARE THE OLD ONES. The
                    # merged, re-fitted planes move the edges they share
                    # with curved faces off by a few microns: 3,300 faces of
                    # test12 were "invalid" only for that (edge further from
                    # the plane than its tolerance). Recomputed here, BEFORE
                    # the validity check, they were 45.
                    Log.debug("ShapeFix was opening or splitting the shell: discarded, tolerances recomputed instead")
                    recompute_tolerances(m)
                    # ⚠️ ...AND THE ONE PART OF SHAPEFIX THAT WAS NEEDED. Its
                    # in-place side effects used to be what made the merge
                    # valid (test5): an edge made SameParameter again, with
                    # the tolerance of its REAL deviation from the re-fitted
                    # plane (a 20 mm circle at 2.7e-6, off by more: five
                    # samples in recompute_tolerances don't see it). Done
                    # here only on the edges of the faces still invalid, and
                    # without touching the topology.
                    nsp = 0
                    for f in explore(m, TopAbs_FACE):
                        f = td_Face(f)
                        if check_detail(f):
                            for e in explore(f, TopAbs_EDGE):
                                try:
                                    _ShapeFix.ShapeFix_Edge().FixSameParameter(td_Edge(e), f)
                                    nsp += 1
                                except Exception:
                                    pass
                    if nsp:
                        Log.debug(f"SameParameter redone on {nsp} edges of invalid faces")
        except Exception as e:
            Log.debug(f"ShapeFix after Unify skipped: {e}")
        stato["lt"] = lt
        return m

    merged = _attempt(None)
    # ⚠️ PHASE A MUST NOT MAKE THE SOLID WORSE. UnifySameDomain and ShapeFix
    # are robust but not infallible: on a free-form face with a contour of
    # hundreds of segments, the merge can occasionally leave a wire that
    # BRepCheck rejects. Merging faces is cosmetic, an invalid solid is a
    # defect. But throwing away the WHOLE merge for a single face is
    # disproportionate: we retry, blocking only the planar groups the bad
    # faces came from, and only give up if that isn't enough.
    guasti = []
    planar_only = False
    if base_ok and not is_valid(merged):
        for _ in range(3):
            nuovi = []
            curved = 0
            for f in explore(merged, TopAbs_FACE):
                f = td_Face(f)
                det = check_detail(f)
                if det:
                    W = face_vertices(f)
                    if len(W):
                        nuovi.append(W)
                    curved += BRepAdaptor_Surface(f, True).GetType() != GeomAbs_Plane
                    if len(nuovi) <= 8:
                        Log.debug(f"   invalid: {face_surface_type(f)} area {face_area(f):.4g} edges {count_sub(f, TopAbs_EDGE)} at {np.round(W.mean(axis=0), 3) if len(W) else '?'}: {', '.join(det)}")
            if not nuovi:
                break
            guasti.extend(nuovi)
            planar_only = planar_only or curved > 0
            Log.debug(f"Phase A: {len(nuovi)} invalid merged faces ({curved} curved), retrying leaving their groups alone ({len(guasti)} total)")
            merged = _attempt(guasti, planar_only)
            if is_valid(merged):
                break
        if not is_valid(merged):
            Log.warn("Phase A: the merge made the solid invalid, kept the starting shape")
            after0 = shape_stats(originale)
            Log.ok(f"Output   : {after0['faces']:,} faces (no merge)   [{time.perf_counter() - t0:.2f}s]")
            return originale, before, after0
    # ⚠️ NOR OPEN IT. UnifySameDomain can drop a sliver face altogether: on
    # test20 a 0.05 x 0.001 mm one between two merged faces went, and its
    # four edges stayed free - a part that no later phase can close, "not
    # valid" to every reader. Done again with that face's group left alone,
    # and kept if the shell opens less.
    n_open = count_free_edges(merged)
    if base_ok and n_open > free0:
        em_, _, ef_ = face_edges_map(merged)
        pts_ = [q for k, fs in enumerate(ef_) if len(fs) == 1 for q in edge_endpoints(td_Edge(em_.FindKey(k + 1)))]
        again = _attempt(guasti, planar_only, np.array(pts_, float).reshape(-1, 3)) if pts_ else merged
        n_again = count_free_edges(again)
        if n_again < n_open and (is_valid(again) or not is_valid(merged)):
            Log.info(f"The merge had opened the shell ({n_open} free edges): done again without the slivers it dropped, now {n_again}")
            merged = again
    # ⚠️ NOR MAKE IT ANOTHER PART - also when the input was not valid already, which the checks above let through.
    if _blown_up(merged, originale, 10.0 * max(max_tolerance(originale), float(stato["lt"]))):
        Log.warn("Phase A: the merge moved the part's volume, kept the starting shape")
        return originale, before, before
    worst = recompute_tolerances(merged)
    merged = ensure_solid(merged)
    dt = time.perf_counter() - t0

    after = shape_stats(merged)
    free1 = count_free_edges(merged)
    red_f = 100.0 * (1 - after["faces"] / max(1, before["faces"]))
    Log.ok(f"Output   : {after['faces']:,} faces · {after['edges']:,} edges · {after['verts']:,} vertices   [{dt:.2f}s]   face reduction -{red_f:.1f}%")
    Log.info(f"Free edges: {free1:,} (input {free0:,}) · recomputed max tolerance {worst:.1e} mm")
    if free1 > free0:
        Log.warn("Phase A opened up the shell somewhere (mesh non-manifold there).")
    if validate:
        ok = is_valid(merged)
        (Log.ok if ok else Log.warn)(f"BRepCheck after Phase A: {'OK' if ok else 'NOT valid'}")
    return merged, before, after

