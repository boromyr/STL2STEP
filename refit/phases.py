# 11. PHASES B and C
# =============================================================================


from refit import *  # noqa: F401,F403
@dataclass
class PhaseResult:
    shape: object
    regions: List[Region] = field(default_factory=list)
    n_ok: int = 0
    n_fail: int = 0
    faces_before: int = 0
    faces_after: int = 0
    free_before: int = 0
    free_after: int = 0
    vol_before: float = 0.0
    vol_after: float = 0.0
    max_tol: float = 0.0
    seconds: float = 0.0


def worst_tolerance_entity(shape) -> str:
    worst = (0.0, "")
    for v in explore(shape, TopAbs_VERTEX):
        t = float(bt_Tolerance(td_Vertex(v)))
        if t > worst[0]:
            worst = (t, f"vertex {np.round(vpos(v), 3)}")
    for e in explore(shape, TopAbs_EDGE):
        t = float(bt_Tolerance(td_Edge(e)))
        if t > worst[0]:
            worst = (t, f"edge from {np.round(vpos(te_FirstVertex(td_Edge(e))), 3)} ({str(BRepAdaptor_Curve(td_Edge(e)).GetType()).split('_')[-1]})")
    for f in explore(shape, TopAbs_FACE):
        t = float(bt_Tolerance(td_Face(f)))
        if t > worst[0]:
            worst = (t, f"face {str(face_surface_type(f)).split('_')[-1]} area {face_area(f):.3f}")
    return f"{worst[0]:.2e} mm on {worst[1]}"


def _print_regions(regions: List[Region], title: str) -> None:
    if not regions:
        return
    Log.info(title)
    hdr = f"   {'#':>3}  {'shape':<6} {'dimensions':<22} {'type':<8} {'ang.':>5} {'faces':>11}  {'RMS':>8} {'max':>8}  outcome"
    _out(hdr)
    for k, R in enumerate(regions):
        _out(f"   {k:>3}  {R.label()}  {R.rms:>8.1e} {R.max_res:>8.1e}  {R.status}" + (f"  [{R.note}]" if R.note and R.status == "OK" else ""))


def _prim_signature(p: "Prim"):
    """Primitive's identity regardless of where it sits."""
    if p.kind == AXIAL:
        return (AXIAL, round(float(p.r0), 3), round(float(p.slope), 3))
    if p.kind == TORUS:
        return (TORUS, round(float(p.r0), 3), round(float(p.r1), 3))
    return (p.kind, round(prim_radius(p), 3))


# ---------------------------------------------------------------------------
# 10b. POLYLINES -> ARCS (the CAD curves that had stayed polygonal)
# ---------------------------------------------------------------------------
#
# When a region is converted, the engine only rebuilds with the exact curve
# the boundaries for which it CAN compute the intersection between the two
# surfaces; everything else is left as it was ("reused"). On a real part
# those are the majority: on test8, 4,862 boundaries reused against 328
# rebuilt. So two already-fine analytic faces - a cylinder and the plane it
# emerges from - still touch along a six-segment polyline.
# Here the FINISHED B-Rep is examined and the question is asked: does this
# chain of segments sit on a circle? Measured on test8: 110 of 249 chains sit
# within a micron, and the radii are the ones from the drawing - R0.5 fifty-
# three times, R0.3 eighteen, R0.8 eight. It's not an approximation being
# allowed: it's the CAD's real edge, which the tessellation had split up.


def _is_line_edge(e) -> bool:
    try:
        return BRepAdaptor_Curve(td_Edge(e)).GetType() == GeomAbs_Line
    except Exception:
        return False


class _ArcSurf:
    """Minimal SurfParam over any Geom_Surface, for make_pcurve."""

    def __init__(self, surf, memo: Optional[dict] = None, tag: tuple = ()):
        self.s = surf
        self.memo, self.tag = memo, tag  # (see facts in snap_arcs)
        self.periodic_u = bool(surf.IsUPeriodic())
        self.periodic_v = bool(surf.IsVPeriodic())
        self._pr = _m("GeomAPI").GeomAPI_ProjectPointOnSurf()
        self._ready = False

    def uv(self, P):
        # ⚠️ INITIALIZED ONCE, NOT PER POINT. Init(P, S) rebuilds the
        # extrema grid of the whole surface for every point: on test15's
        # arm (B-spline faces of a couple of hundred poles) the pcurves of
        # the arcs spent 27 s of serial time there. Init(S, bounds) once and
        # Perform(P) per point is the same projection (same bounds, same
        # algorithm; the parameters can differ from Init(P, S)'s in the last
        # bits). A point's projection doesn't depend on the ones before it
        # (17,920 points on test15's and test18's 448 surfaces, the same
        # bits as a projector of their own): snap_arcs keeps one per face
        # for the whole pass, the first Perform builds the grid (up to 4 ms
        # on the arm's B-splines, once per chain and face before).
        P = np.atleast_2d(P)
        key = ("uv",) + self.tag + (P.tobytes(),) if self.memo is not None else None
        if key is not None and key in self.memo:
            u, v = self.memo[key]
            return u.copy(), v.copy()
        u = np.empty(len(P))
        v = np.empty(len(P))
        if not self._ready:
            self._pr.Init(self.s, *self.s.Bounds())
            self._ready = True
        for i, q in enumerate(P):
            self._pr.Perform(_mk_pnt(q))
            if self._pr.NbPoints() < 1:
                u[i] = v[i] = np.nan
            else:
                u[i], v[i] = self._pr.LowerDistanceParameters()
        if key is not None:
            self.memo[key] = (u.copy(), v.copy())
        return u, v

    def point(self, u, v):
        u = np.atleast_1d(np.asarray(u, float))
        v = np.atleast_1d(np.asarray(v, float))
        out = np.empty((len(u), 3))
        for i in range(len(u)):
            q = self.s.Value(float(u[i]), float(v[i]))
            out[i] = (q.X(), q.Y(), q.Z())
        return out


def _arc_fit_circle(P: np.ndarray):
    """(center, radius, normal, X, Y, max deviation) of the circle through points P."""
    c0 = P.mean(axis=0)
    Q = P - c0
    _, _, vt = np.linalg.svd(Q, full_matrices=False)
    nrm = vt[2]
    fuori_piano = float(np.abs(Q @ nrm).max())
    # (!) RIGHT-HANDED FRAME, mandatory. The SVD doesn't guarantee vt[0] x
    # vt[1] equals vt[2]: it comes out left-handed about half the time.
    # gp_Ax2(P, N, X), instead, measures the angle from X toward N x X, so
    # if vt[1] is used as the Y axis to compute the angles, half the time
    # the parameters passed to MakeEdge are the mirrored arc's and the arc
    # gets rejected.
    X = vt[0]
    Y = np.cross(nrm, X)
    Y = Y / max(float(np.linalg.norm(Y)), 1e-300)
    xy = np.c_[Q @ X, Q @ Y]
    A = np.c_[2 * xy, np.ones(len(xy))]
    b = (xy ** 2).sum(axis=1)
    try:
        sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    except np.linalg.LinAlgError:
        return None
    cen = sol[:2]
    r2 = sol[2] + cen @ cen
    if not np.isfinite(r2) or r2 <= 0:
        return None
    rad = math.sqrt(r2)
    dev = float(np.abs(np.linalg.norm(xy - cen, axis=1) - rad).max())
    return c0 + cen[0] * X + cen[1] * Y, rad, nrm, X, Y, max(dev, fuori_piano)


def _arc_chains(topo: "Topo", tol: Optional[float] = None):
    """
    Maximal chains of consecutive STRAIGHT edges replaceable by a single
    edge: interior vertices must have degree 2 (no other face touches
    there) and the two side faces must always be the same.
    With tol, also the single edges standing off their faces by more than
    twice it (see the chords below).
    Returns [(edges, vertices in order, [face, face]), ...].
    """
    nE = len(topo.edges)
    lin = [_is_line_edge(topo.edges[k]) for k in range(nE)]
    ef = {}
    for i in range(topo.nF):
        for k in topo.f_edges[i]:
            ef.setdefault(k, []).append(i)
    ve = {}
    for k in range(nE):
        a, b = topo.e_verts[k]
        ve.setdefault(a, []).append(k)
        ve.setdefault(b, []).append(k)
    usato = set()
    out = []
    for v0 in list(ve):
        if len(ve[v0]) == 2:
            continue                       # interior vertex: not an endpoint
        for e0 in ve[v0]:
            if e0 in usato or not lin[e0]:
                continue
            facce = frozenset(ef.get(e0, ()))
            if len(facce) != 2:
                continue
            cat = [e0]
            usato.add(e0)
            a, b = topo.e_verts[e0]
            v = b if a == v0 else a
            seq = [v0, v]
            while len(ve[v]) == 2:
                nxt = [k for k in ve[v] if k != cat[-1]]
                if not nxt or nxt[0] in usato or not lin[nxt[0]]:
                    break
                if frozenset(ef.get(nxt[0], ())) != facce:
                    break
                k = nxt[0]
                cat.append(k)
                usato.add(k)
                a, b = topo.e_verts[k]
                v = b if a == v else a
                seq.append(v)
            # two segments are enough when the curve is the EXACT
            # intersection of the two faces (snap_arcs asks for three to
            # trust a circle fitted through the vertices)
            # ⚠️ ONE CHORD OF A COARSE ARC IS STILL AN ARC. test9's r271
            # cylinders and cones came in three strips of 3.4 degrees: their
            # rims are 16 mm chords, one per neighboring face, each standing
            # 0.08-0.12 off the two exact surfaces it joins - the part's
            # largest tolerances, and never a chain. A single edge goes too
            # when its tolerance says it stands off its faces (snap_arcs then
            # takes only an exact or near-coaxial curve for it).
            if len(cat) >= 2 or (tol is not None and seq[0] != seq[-1] and float(bt_Tolerance(topo.edges[e0])) > 2.0 * tol):
                out.append((cat, seq, sorted(facce)))
    # ⚠️ A RIM WITH NO CORNER ON IT HAS NO END TO START FROM. Two known faces that meet all round a third's hole share a
    # ring of edges, every vertex of it between two of them: test12's round boss, a B-spline in one piece, kept its two
    # rims in 51 and 52 segments. From any of its vertices, back to it.
    for e0 in range(nE) if KNOWN else ():
        if e0 in usato or not lin[e0] or len(set(ef.get(e0, ()))) != 2:
            continue
        cat, seq = [e0], list(topo.e_verts[e0])
        while seq[-1] != seq[0] and len(ve[seq[-1]]) == 2:
            nxt = [k for k in ve[seq[-1]] if k != cat[-1]]
            if not nxt or nxt[0] in usato or not lin[nxt[0]]:
                break
            cat.append(nxt[0])
            a, b = topo.e_verts[nxt[0]]
            seq.append(b if a == seq[-1] else a)
        usato.update(cat)
        if seq[-1] == seq[0] and len(cat) >= 3:
            out.append((cat, seq, sorted(set(ef[e0]))))
    return out


def _edge_kind(e) -> int:
    """1 a line, 2 a B-spline, 3 a circle, 0 anything else (or closed on itself)."""
    try:
        t = BRepAdaptor_Curve(td_Edge(e)).GetType()
    except Exception:
        return 0
    return 1 if t == GeomAbs_Line else (2 if t == _GeomAbs.GeomAbs_BSplineCurve else (3 if t == _GeomAbs.GeomAbs_Circle else 0))


def _seam_runs(topo: "Topo"):
    """
    Maximal runs of straight, spline and circular edges between the same two
    faces, through vertices of degree 2, with at least one curve among them
    (the runs of lines alone are the business of _arc_chains). Same return.

    ⚠️ A CONTOUR IN PIECES IS STILL A BROKEN CONTOUR. The arcs take a chain
    whole or in pieces, and what a piece leaves behind is a line or two
    between two curves, alone: never a chain again, since a chain is made of
    lines. On a section of test18, once the zigzags had their curves, 142 of
    552 edges were the second, third... piece of a run a CAD has as ONE edge
    - spline, line, spline, line between the same two patches. These runs go
    to the seam curve as they are (snap_arcs with seams): the lines by their
    ends, the splines sampled. A circle in a run is the CAD's own curve, and
    stays: it is tried over the pieces beside it instead (arcs_over, in
    snap_arcs), and the seam curve takes what is left between the circles.
    """
    nE = len(topo.edges)
    kind = [_edge_kind(topo.edges[k]) if topo.e_verts[k][0] != topo.e_verts[k][1] else 0 for k in range(nE)]
    ef = {}
    for i in range(topo.nF):
        for k in topo.f_edges[i]:
            ef.setdefault(k, []).append(i)
    ve = {}
    for k in range(nE):
        a, b = topo.e_verts[k]
        ve.setdefault(a, []).append(k)
        if b != a:
            ve.setdefault(b, []).append(k)
    used = set()
    out = []

    def walk(k, v, facce):
        # from edge k past its vertex v, while the run goes on
        es, vs = [], []
        while len(ve[v]) == 2:
            nxt = [q for q in ve[v] if q != k]
            if not nxt or nxt[0] in used or not kind[nxt[0]] or frozenset(ef.get(nxt[0], ())) != facce:
                break
            k = nxt[0]
            used.add(k)
            a, b = topo.e_verts[k]
            v = b if a == v else a
            es.append(k)
            vs.append(v)
        return es, vs

    for e0 in range(nE):
        if e0 in used or not kind[e0]:
            continue
        facce = frozenset(ef.get(e0, ()))
        if len(facce) != 2:
            continue
        used.add(e0)
        a, b = topo.e_verts[e0]
        fw_e, fw_v = walk(e0, b, facce)
        bk_e, bk_v = walk(e0, a, facce)
        cat = bk_e[::-1] + [e0] + fw_e
        seq = bk_v[::-1] + [a, b] + fw_v
        if len(cat) >= 2 and seq[0] != seq[-1] and any(kind[k] != 1 for k in cat):
            out.append((cat, seq, sorted(facce)))
    return out


def _cusp_crossing(F_new, E_new) -> bool:
    """
    Does the new edge cross one of face F_new's edges ending at (or next to)
    its ends, away from the vertex itself? On a plane in the plane, on a
    curved face in its (u, v).

    ⚠️ A CUSP OF TWO ARCS. At a corner of test16's rim the top face's
    boundary closes in a needle between two arcs (r 7.5 and r 9.1) leaving
    the same point almost tangent: as polylines they only touched there; as
    circles, fitted each on its own chain, they crossed 0.02 mm further on -
    within the vertex's grown tolerance for the check in memory, a
    "SelfIntersectingWire" once read back from STEP (the only invalid face
    of the part). Sampled in the plane, outside a small disc around the
    vertex.
    """
    try:
        ad = BRepAdaptor_Surface(F_new)
        if ad.GetType() != GeomAbs_Plane:
            return _cusp_crossing_uv(F_new, E_new)
        pl = ad.Plane()
        o, X, Y = pl.Location(), pl.XAxis().Direction(), pl.YAxis().Direction()
        O = np.array([o.X(), o.Y(), o.Z()])
        Xv = np.array([X.X(), X.Y(), X.Z()])
        Yv = np.array([Y.X(), Y.Y(), Y.Z()])

        def pts(e, n=64):
            c = BRepAdaptor_Curve(e)
            a, b = c.FirstParameter(), c.LastParameter()
            if c.GetType() == GeomAbs_Line:
                t = np.array([a, b])
            else:
                # (dense near the ends, where a cusp crosses: test16's arcs
                # crossed 0.02 mm from their vertex, inside the first of 64
                # even steps)
                f = np.logspace(-6.0, -1.0, 30)
                t = np.unique(np.concatenate((np.linspace(a, b, n), a + f * (b - a), b - f * (b - a))))
            P = np.array([[p.X(), p.Y(), p.Z()] for p in (c.Value(float(x)) for x in t)])
            return np.c_[(P - O) @ Xv, (P - O) @ Yv]

        ends = [te_FirstVertex(E_new), te_LastVertex(E_new)]
        A = pts(E_new)
        for e in explore(F_new, TopAbs_EDGE):
            e = td_Edge(e)
            if e.IsSame(E_new):
                continue
            # (the edges ending at the new one's ends - or next to them: on
            # test16 a 1.4 micron edge sat between the two arcs)
            near = []
            for v in ends:
                pv_ = vpos(v)
                dmin = min(float(np.linalg.norm(vpos(w) - pv_)) for w in (te_FirstVertex(e), te_LastVertex(e)))
                if dmin <= max(0.05, 20.0 * float(bt_Tolerance(v))):
                    near.append((v, dmin))
            if not near:
                continue
            B = pts(e)
            for v, dmin in near:
                q = vpos(v)
                q = np.array([(q - O) @ Xv, (q - O) @ Yv])
                # (the disc is how far the curves' own ends stand from the
                # vertex, NOT the vertex's tolerance: in memory test16's had
                # grown to 1.1e-2 and hid the crossing at 2.2e-2 from the
                # check as well as from BRepCheck; the reader gives it back
                # 1.3e-3)
                gap = max(float(np.linalg.norm(A[[0, -1]] - q, axis=1).min()), float(np.linalg.norm(B[[0, -1]] - q, axis=1).min()))
                r = 2.0 * gap + dmin + 1e-5
                a_ = A[np.linalg.norm(A - q, axis=1) > r]
                b_ = B[np.linalg.norm(B - q, axis=1) > r]
                if len(a_) < 2 or len(b_) < 2:
                    continue
                for p0, p1 in zip(a_[:-1], a_[1:]):
                    rr = p1 - p0
                    s_ = b_[1:] - b_[:-1]
                    den = rr[0] * s_[:, 1] - rr[1] * s_[:, 0]
                    ok = np.abs(den) > 1e-18
                    if not ok.any():
                        continue
                    w = b_[:-1] - p0
                    tt = (w[:, 0] * s_[:, 1] - w[:, 1] * s_[:, 0]) / np.where(ok, den, 1.0)
                    uu = (w[:, 0] * rr[1] - w[:, 1] * rr[0]) / np.where(ok, den, 1.0)
                    if np.any(ok & (tt > 0.0) & (tt < 1.0) & (uu > 0.0) & (uu < 1.0)):
                        return True
    except Exception:
        return False
    return False


def _cusp_crossing_uv(F_new, E_new) -> bool:
    """
    _cusp_crossing on a CURVED face: the pcurves, crossing in (u, v) outside
    a small ball (in space) around the shared vertex.

    ⚠️ THE SAME NEEDLE ON A ROUND. On a closed section of test18's window
    the r 1.2 round - one B-spline once its slices had merged - ends in a
    needle between a cylinder and another patch it meets almost tangent:
    two edges leaving one vertex 0.01 to 0.1 mm apart for 3.5 mm, one a
    line, the other a chain of 18 segments. As a polyline the chain only
    touched the line at the vertex; as the patches' exact intersection (a
    spline, tolerance 0.021) it crossed it 1.6 mm further on - valid in
    memory and read back, but the mesher, given a wire crossing itself,
    left a corner of the round uncovered at the other end of the patch:
    0.50 mm off the part in tools/qa.py. Refused, the chain is cut, and
    its pieces away from the needle still become curves.
    """
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d

    def pts(e, n=64):
        if _st(BRep_Tool, "IsClosed")(e, F_new) or bt_Degenerated(e):
            return None
        c2 = BRepAdaptor_Curve2d(e, F_new)
        c3 = BRepAdaptor_Curve(e)
        a, b = c2.FirstParameter(), c2.LastParameter()
        f = np.logspace(-6.0, -1.0, 30)
        t = np.unique(np.concatenate((np.linspace(a, b, n), a + f * (b - a), b - f * (b - a))))
        Q = np.array([[q.X(), q.Y()] for q in (c2.Value(float(x)) for x in t)])
        P = np.array([[p.X(), p.Y(), p.Z()] for p in (c3.Value(float(x)) for x in t)])
        return Q, P

    try:
        ends = [te_FirstVertex(E_new), te_LastVertex(E_new)]
        got = pts(E_new)
        if got is None:
            return False
        A2, A3 = got
        for e in explore(F_new, TopAbs_EDGE):
            e = td_Edge(e)
            if e.IsSame(E_new):
                continue
            near = []
            for v in ends:
                pv_ = vpos(v)
                dmin = min(float(np.linalg.norm(vpos(w) - pv_)) for w in (te_FirstVertex(e), te_LastVertex(e)))
                if dmin <= max(0.05, 20.0 * float(bt_Tolerance(v))):
                    near.append((v, dmin))
            if not near:
                continue
            got = pts(e)
            if got is None:
                continue
            B2, B3 = got
            # (a ball round every vertex the two share or nearly do, at
            # once: two edges with both ends in common - a lens, test8's
            # ellipse and line on an r 0.5 round - touch at the far one too.
            # And the ball takes in the vertex's tolerance: those two cross
            # 3e-4 from their vertex, inside its 9.6e-3 - nearly tangent
            # there, crossing in the noise, and the file reads back valid and
            # meshes; refused, test8 lost 7 of its 17 ellipses. The needle on
            # test18's round crosses 1.6 mm from its.)
            ka = np.ones(len(A3), bool)
            kb = np.ones(len(B3), bool)
            for v, dmin in near:
                q = vpos(v)
                gap = max(float(np.linalg.norm(A3[[0, -1]] - q, axis=1).min()), float(np.linalg.norm(B3[[0, -1]] - q, axis=1).min()))
                r = max(2.0 * gap + dmin + 1e-5, float(bt_Tolerance(v)))
                ka &= np.linalg.norm(A3 - q, axis=1) > r
                kb &= np.linalg.norm(B3 - q, axis=1) > r
            # (runs, not points: a curve leaving a ball and coming back into
            # it is two runs, never one segment across the gap)
            for a_ in _runs(A2, ka):
                for b_ in _runs(B2, kb):
                    if _polylines_cross(a_, b_):
                        return True
    except Exception:
        return False
    return False


def _runs(Q: np.ndarray, keep: np.ndarray) -> list:
    """The stretches of polyline Q where keep holds, two points or more."""
    out, start = [], None
    for i, k in enumerate(list(keep) + [False]):
        if k and start is None:
            start = i
        elif not k and start is not None:
            if i - start >= 2:
                out.append(Q[start:i])
            start = None
    return out


def _polylines_cross(a_: np.ndarray, b_: np.ndarray) -> bool:
    """Do two 2D polylines cross (a segment of one strictly across one of the other)?"""
    s_ = b_[1:] - b_[:-1]
    lo_b, hi_b = np.minimum(b_[1:], b_[:-1]), np.maximum(b_[1:], b_[:-1])
    for p0, p1 in zip(a_[:-1], a_[1:]):
        lo, hi = np.minimum(p0, p1), np.maximum(p0, p1)
        m = (lo_b[:, 0] <= hi[0]) & (hi_b[:, 0] >= lo[0]) & (lo_b[:, 1] <= hi[1]) & (hi_b[:, 1] >= lo[1])
        if not m.any():
            continue
        rr = p1 - p0
        s = s_[m]
        den = rr[0] * s[:, 1] - rr[1] * s[:, 0]
        ok = np.abs(den) > 1e-18
        if not ok.any():
            continue
        w = b_[:-1][m] - p0
        tt = (w[:, 0] * s[:, 1] - w[:, 1] * s[:, 0]) / np.where(ok, den, 1.0)
        uu = (w[:, 0] * rr[1] - w[:, 1] * rr[0]) / np.where(ok, den, 1.0)
        if np.any(ok & (tt > 0.0) & (tt < 1.0) & (uu > 0.0) & (uu < 1.0)):
            return True
    return False


def _arc_wire_anchor(F_new, E_new):
    """
    ([(u_prev, v_prev), ...], traversed forward) for E_new in the face's
    wire: where the pcurve has to start, i.e. the end of its predecessor.
    Usually one candidate; [None] when the edge is alone in its wire.

    ⚠️ TWO EDGES BETWEEN THE SAME TWO VERTICES. When half of a hole's rim
    is already an arc and the other half is the chain being replaced, the
    new edge joins the SAME pair of vertices as the old arc, and on a cone
    one of the two sits on the seam, where the wire passes twice - once per
    side. The wire explorer walks by vertices and there it picks either
    side: with the wrong one the arc lands one period (2 pi) off, the wire
    has a 2D gap and the face is invalid (test0: both countersunk holes
    kept 23 and 15 segments with a 7.7e-3 tolerance). So every edge whose
    TRAVERSAL ends at the new edge's start is also a candidate; the caller
    tries them in order and keeps the one giving a valid face.
    """
    cos_ = _st(BRep_Tool, "CurveOnSurface")
    first, fwd = None, None
    for w in explore(F_new, TopAbs_WIRE):
        ex = _BRepTools.BRepTools_WireExplorer(td_Wire(w), F_new)
        seq = []
        while ex.More():
            seq.append(td_Edge(ex.Current()))
            ex.Next()
        for i, e in enumerate(seq):
            if not e.IsSame(E_new):
                continue
            fwd = e.Orientation() == TopAbs_FORWARD
            if len(seq) == 1:
                return [None], fwd
            pre = seq[i - 1]
            try:
                c2d = cos_(pre, F_new, 0.0, 0.0)
                a, b = bt_Range(pre)
                q = c2d.Value(b if pre.Orientation() == TopAbs_FORWARD else a)
                first = (float(q.X()), float(q.Y()))
            except Exception:
                pass
            break
        if fwd is not None:
            break
    out = [first] if first is not None else []
    for w in explore(F_new, TopAbs_WIRE):
        es = [td_Edge(e) for e in explore(w, TopAbs_EDGE)]
        mine = [e for e in es if e.IsSame(E_new)]
        if not mine:
            continue
        if fwd is None:
            fwd = mine[0].Orientation() == TopAbs_FORWARD
        Vs = te_FirstVertex(E_new) if fwd else te_LastVertex(E_new)
        # predecessors by traversal first, then any edge end at Vs - on BOTH
        # pcurves of a seam: a wire may carry the seam only once and use its
        # second side implicitly (test0's countersink cones)
        cand = []
        for pre in es:
            if pre.IsSame(E_new):
                continue
            pf = pre.Orientation() == TopAbs_FORWARD
            a, b = bt_Range(pre)
            ends = [(b, te_LastVertex(pre)), (a, te_FirstVertex(pre))] if pf else [(a, te_FirstVertex(pre)), (b, te_LastVertex(pre))]
            sides = [pre]
            if _st(BRep_Tool, "IsClosed")(pre, F_new):
                sides.append(td_Edge(pre.Reversed()))
            for rank, (t, V) in enumerate(ends):
                if not V.IsSame(Vs):
                    continue
                for sd in sides:
                    try:
                        q = cos_(sd, F_new, 0.0, 0.0).Value(t)
                    except Exception:
                        continue
                    cand.append((rank, (float(q.X()), float(q.Y()))))
        for _, c in sorted(cand, key=lambda z: z[0]):
            if all(abs(c[0] - o[0]) + abs(c[1] - o[1]) > 1e-6 for o in out):
                out.append(c)
        break
    if fwd is None:
        return [], None
    return (out or [None]), fwd


def face_prim(face) -> Optional["Prim"]:
    """
    The analytic primitive of a FINISHED face, read from its Geom surface
    (plane, cylinder, cone, sphere, torus). None for B-splines and the rest.
    ⚠️ gp_Cone's reference radius sits at the frame's origin and grows by
    tan(semi-angle) per unit along the axis: that's exactly Prim's
    r0 + slope * t, with the same origin.
    """
    try:
        ad = BRepAdaptor_Surface(td_Face(face), True)
        t = ad.GetType()

        def frame(pos):
            o, d = pos.Location(), pos.Direction()
            return np.array([o.X(), o.Y(), o.Z()]), np.array([d.X(), d.Y(), d.Z()])

        if t == GeomAbs_Plane:
            c, n = frame(ad.Plane().Position())
            return Prim(PLANE, c, n)
        if t == GeomAbs_Cylinder:
            cy = ad.Cylinder()
            c, n = frame(cy.Position())
            return Prim(AXIAL, c, n, float(cy.Radius()), 0.0)
        if t == GeomAbs_Cone:
            co = ad.Cone()
            c, n = frame(co.Position())
            return Prim(AXIAL, c, n, float(co.RefRadius()), float(math.tan(co.SemiAngle())))
        if t == GeomAbs_Sphere:
            sp = ad.Sphere()
            c, _ = frame(sp.Position())
            return Prim(SPHERE, c, None, float(sp.Radius()))
        if t == GeomAbs_Torus:
            to = ad.Torus()
            c, n = frame(to.Position())
            return Prim(TORUS, c, n, float(to.MajorRadius()), 0.0, float(to.MinorRadius()))
    except Exception:
        return None
    return None


def _plane_circle(P: np.ndarray, pl: "Prim"):
    """
    Circle through P constrained to lie IN the plane pl.
    ⚠️ The SVD plane of a few vertices is off by their noise: a circle fitted
    there sits BESIDE the planar face it bounds, and its pcurve on the plane
    is a projection - the edge then carries that gap as tolerance. The
    face's own plane is the right one: it's the plane the vertices were
    written on.
    """
    n = pl.axis / np.linalg.norm(pl.axis)
    X, Y = ortho_frame(n)
    Q = P - pl.center
    x, y = Q @ X, Q @ Y
    try:
        cx, cy, r = taubin_circle(x, y)
    except Exception:
        return None
    if not (np.isfinite(cx) and np.isfinite(cy) and np.isfinite(r)) or r <= 1e-9:
        return None
    c = pl.center + cx * X + cy * Y
    return CCircle(c, n, X, np.cross(n, X), float(r))


def _through_ends(cv, P: np.ndarray, tol: float):
    """
    ⚠️ A FITTED CIRCLE PASSES BY ITS ENDS, NOT THROUGH THEM. The vertex's tolerance closed the gap in memory; STEP carries
    none, and the reader put an edge a micron long in the wire of five faces of test19 (0.8-3.6 mm2), valid, that BRepMesh
    then laid at no deflection over 2 microns: holes in every viewer. The circle in cv's plane, tilted to hold both ends
    of the open chain P, its centre on their bisector where the other vertices lie best; cv as it was if it isn't a
    circle, holds them already, or the others would come off it by more than tol.
    """
    if not isinstance(cv, CCircle) or len(P) < 3 or float(np.abs(cv.dist(P[[0, -1]])).max()) <= 1e-6:
        return cv
    d = P[-1] - P[0]
    h = 0.5 * float(np.linalg.norm(d))
    if h <= 1e-9:
        return cv
    d = d / (2.0 * h)
    n = cv.n - float(cv.n @ d) * d
    if float(np.linalg.norm(n)) < 0.9 * float(np.linalg.norm(cv.n)):
        return cv
    n = n / np.linalg.norm(n)
    y = np.cross(n, d)
    Q = P[1:-1] - 0.5 * (P[0] + P[-1])
    a, b = Q @ d, Q @ y
    if float(b @ b) <= 1e-18:
        return cv
    k = float(b @ (a * a + b * b - h * h)) / (2.0 * float(b @ b))
    c = CCircle(0.5 * (P[0] + P[-1]) + k * y, n, d, y, math.hypot(h, k))
    return c if float(np.abs(c.dist(P)).max()) <= max(tol, 1.2 * float(np.abs(cv.dist(P)).max())) else cv


def _chain_spline(P: np.ndarray, max_turn_deg: float = 25.0) -> Optional["CGeom"]:
    """
    Cubic B-spline INTERPOLATING the chain's vertices, for a smooth chain
    along a free-form face (None if the chain has a corner in it).

    ⚠️ THE RAILS OF A FREE-FORM BAND. Where a chamfer runs around a corner
    whose wall is tilted against the floor, the band becomes one B-spline
    face - and its two rails, the edges shared with the wall and with the
    floor, have no analytic form either (in the CAD they're B-spline
    curves too). Left as they came, they're the mesh's 16-segment
    polylines: the band shows up with 35 sides and a kinked outline. The
    vertices lie on both faces; the spline through them stays within the
    chord sag of the polyline, and the usual checks (pcurve on both faces,
    valid faces, area) decide.
    """
    P = np.asarray(P, float)
    if len(P) < 4:
        return None
    D = np.diff(P, axis=0)
    L = np.linalg.norm(D, axis=1)
    if L.min() <= 1e-9:
        return None
    D = D / L[:, None]
    cosang = np.einsum("ij,ij->i", D[:-1], D[1:])
    if float(cosang.min()) < math.cos(math.radians(max_turn_deg)):
        return None
    try:
        arr = TColgp_HArray1OfPnt(1, len(P))
        for i, q in enumerate(P):
            arr.SetValue(i + 1, _mk_pnt(q))
        it = _m("GeomAPI").GeomAPI_Interpolate(arr, False, 1e-9)
        it.Perform()
        if not it.IsDone():
            return None
        return CGeom(_keep(it.Curve()))
    except Exception:
        return None


def _tangent_strays(fa, fb, P: np.ndarray, stray_deg: float = 1.5, tangent_deg: float = 0.5):
    """
    The vertices of a chain between two TANGENT faces that stand off their
    line of contact: the indices of P to keep, or None when there's
    nothing to leave out (the ends always stay).

    ⚠️ THE RAIL OF A ROLLING-BALL FILLET WAVED. Fillet and wall are tangent
    along it, so a facet of the fillet's first row is within tolerance of
    the wall too, and near the ends of test13's fillets (CAD fillets a few
    microns off the true ball, the r1 pieces, the needles) a few stayed
    with the bore: 6-7 of a 92-vertex rail's vertices sat 30-50 microns
    inside the fillet, and the spline through all of them waved by up to
    67 microns. On the line of contact the two faces' normals agree
    (within 0.5 degrees on every rail of test13); a vertex off it, inside
    the fillet, sees them part by its offset over the ball's radius (2-4
    degrees there). Those vertices are left out of the spline: along a
    tangent rail the curve through the others still lies on both faces -
    which the pcurves check anyway.
    """
    n = len(P)
    if n < 5:
        return None
    props = _m("GeomLProp").GeomLProp_SLProps
    surf = [_ArcSurf(_st(BRep_Tool, "Surface")(f)) for f in (fa, fb)]

    def angle(i):
        N = []
        for s in surf:
            u, v = (float(x[0]) for x in s.uv(P[i]))
            if not math.isfinite(u):
                return math.nan
            lp = props(s.s, u, v, 1, 1e-9)
            if not lp.IsNormalDefined():
                return math.nan
            d = lp.Normal()
            N.append((d.X(), d.Y(), d.Z()))
        return math.degrees(math.acos(min(1.0, abs(float(np.dot(N[0], N[1]))))))

    # (three vertices first: most chains run between faces that aren't tangent)
    probe = np.array([angle(i) for i in (n // 4, n // 2, (3 * n) // 4)])
    if not np.isfinite(probe).any() or float(np.nanmedian(probe)) > tangent_deg:
        return None
    phi = np.array([angle(i) for i in range(n)])
    if float(np.nanmedian(phi)) > tangent_deg:
        return None
    drop = {i for i in range(1, n - 1) if np.isfinite(phi[i]) and phi[i] > stray_deg}
    if not drop or len(drop) > 0.25 * (n - 2):
        return None
    return [i for i in range(n) if i not in drop]


def _seam_agree(fa, fb, P: np.ndarray, cv, g_lim: float, on_curve: bool = False) -> Optional[float]:
    """
    Do the two faces agree over ALL that changes hands between the chain P
    and the curve cv that takes its place? The widest gap between the two
    surfaces there, or None if it is over g_lim somewhere.

    ⚠️ NOT JUST ALONG THE CURVE. Between the chain and the curve every
    facet's piece goes from one face to the other: on test18 a 4-segment
    chain with one tooth 2.7 mm deep had a single point on its curve, the
    surfaces 2.3e-3 apart there, and inside the tooth the part came out 0.028
    off the mesh (0.024 before). Points along the chain's segments, and
    halfway from each to the curve, are dropped onto both surfaces (on_curve:
    their feet on the curve too - a curve that wasn't built on the surfaces).
    """
    sa, sb = (_ArcSurf(_st(BRep_Tool, "Surface")(f)) for f in (fa, fb))
    S1 = np.vstack([P[:-1] + t_ * (P[1:] - P[:-1]) for t_ in (0.25, 0.5, 0.75)])
    C1 = cv.point(cv.param(S1))
    gmax = 0.0
    for q in np.vstack([S1, 0.5 * (S1 + C1)] + ([C1] if on_curve else [])):
        feet = []
        for srf in (sa, sb):
            u, v = srf.uv(q)
            if not math.isfinite(u[0]):
                return None
            feet.append(srf.point(u, v)[0])
        g_ = float(np.linalg.norm(feet[0] - feet[1]))
        if g_ > g_lim:
            return None
        gmax = max(gmax, g_)
    return gmax


def _seam_curve(fa, fb, P: np.ndarray, lim: float, seg_max: float, g_lim: float, mu: float = 4.0):
    """
    The smooth curve of a chain that ZIGZAGS between two faces, or None:
    (CGeom, how far the chain's vertices stand off it).

    ⚠️ A SEAM BETWEEN TWO FACES THAT AGREE IS WHEREVER THE FACETS FELL. Two
    patches of one loft, a round and the wall it is tangent to, two
    osculating strips: across their border both surfaces hold the facets
    of either side, so the segmentation leaves each facet to the region
    that reached it first, and the border runs along the mesh's edges, a
    tooth a facet - turning 60 degrees at every vertex, so no spline goes
    through it (_chain_spline) and cut at its corners nothing is left
    (_chain_pieces). On test18 that was 650 mm of polyline between curved
    faces that meet smoothly, against 100 mm along true creases; on test12
    most of its 3,150 mm. The CAD's edge there is a smooth curve on both
    faces, and that is all an edge has to be: the chain is smoothed (its
    second differences penalized, the two ends where they are: a zigzag
    goes, an arc stays), points along it are dropped onto the two surfaces
    in turn - onto their line of contact where they are tangent, onto
    their intersection where they cross - and the curve goes through the
    points halfway between the two feet. Kept only where the two feet are
    within the tolerance of each other and no further from the chain than
    its own teeth and chords: where the surfaces part, the facets say
    which is which, and the polyline stays. The pcurves, the faces'
    validity and their areas are checked after, as for any other curve.
    """
    P = np.asarray(P, float)
    n = len(P)
    if n < 3:
        return None
    # the chain smoothed, ends fixed: min |x - P|^2 + mu |x'' |^2
    D = np.zeros((n - 2, n))
    for i in range(n - 2):
        D[i, i], D[i, i + 1], D[i, i + 2] = 1.0, -2.0, 1.0
    Dy = D[:, 1:-1]
    rhs = P[1:-1] - mu * Dy.T @ (np.outer(D[:, 0], P[0]) + np.outer(D[:, -1], P[-1]))
    try:
        Y = np.linalg.solve(np.eye(n - 2) + mu * Dy.T @ Dy, rhs)
    except np.linalg.LinAlgError:
        return None
    X = np.vstack([P[0], Y, P[-1]])
    amp = float(np.linalg.norm(X - P, axis=1).max())
    sl = np.linalg.norm(np.diff(X, axis=0), axis=1)
    s = np.r_[0.0, np.cumsum(sl)]
    if s[-1] <= 1e-9:
        return None
    K = int(min(64, max(2, math.ceil((n - 1) / 2))))
    st = np.linspace(0.0, s[-1], K + 1)[1:-1]
    Q = np.c_[np.interp(st, s, X[:, 0]), np.interp(st, s, X[:, 1]), np.interp(st, s, X[:, 2])]
    pr = _m("GeomAPI").GeomAPI_ProjectPointOnSurf()
    sa, sb = _st(BRep_Tool, "Surface")(fa), _st(BRep_Tool, "Surface")(fb)

    def foot(q, srf):
        pr.Init(_mk_pnt(q), srf)
        if pr.NbPoints() < 1:
            return None
        p = pr.NearestPoint()
        return np.array([p.X(), p.Y(), p.Z()])

    reach = max(2.0 * amp, 0.15 * seg_max) + 4.0 * lim
    M = []
    gmax = 0.0
    for q0 in Q:
        q = q0
        for _ in range(5):
            a = foot(q, sa)
            b = foot(a, sb) if a is not None else None
            if b is None:
                return None
            q = 0.5 * (a + b)
            if float(np.linalg.norm(a - b)) <= 0.2 * lim:
                break
        a, b = foot(q, sa), foot(q, sb)
        if a is None or b is None:
            return None
        q = 0.5 * (a + b)
        if float(np.linalg.norm(a - b)) > g_lim or float(np.linalg.norm(q - q0)) > reach:
            return None
        gmax = max(gmax, float(np.linalg.norm(a - b)))
        M.append(q)
    pts = [P[0]]
    for q in M + [P[-1]]:
        if float(np.linalg.norm(q - pts[-1])) > 1e-6:
            pts.append(q)
    if float(np.linalg.norm(pts[-1] - P[-1])) > 0.0:
        pts[-1] = P[-1]
    if len(pts) < 2:
        return None
    try:
        arr = TColgp_HArray1OfPnt(1, len(pts))
        for i, q in enumerate(pts):
            arr.SetValue(i + 1, _mk_pnt(q))
        it = _m("GeomAPI").GeomAPI_Interpolate(arr, False, 1e-9)
        it.Perform()
        if not it.IsDone():
            return None
        cv = CGeom(_keep(it.Curve()))
        # (and the two faces must agree over all that changes hands, not just
        # along the curve: see _seam_agree)
        g_ = _seam_agree(fa, fb, P, cv, g_lim)
        if g_ is None:
            return None
        return cv, amp, max(gmax, g_)
    except Exception:
        return None


def _chain_pieces(V: np.ndarray, cat, seq, exact, tol: float, max_turn_deg: float = 25.0):
    """
    Pieces of a chain that took no single curve: cut at its corners (a turn
    over max_turn_deg between two segments), then each piece cut again
    around its longest run of vertices within tol of one of the EXACT
    curves (two segments at least). Returns [(edges, vertices), ...], or []
    when there's nothing to cut.
    """
    seq = list(seq)
    cat = list(cat)
    closed = seq[0] == seq[-1]
    P = V[np.array(seq)]
    D = np.diff(P, axis=0)
    n_ = np.linalg.norm(D, axis=1)
    if len(D) < 2 or n_.min() <= 1e-12:
        return []
    D = D / n_[:, None]
    cmax = math.cos(math.radians(max_turn_deg))
    corner = [j for j in range(1, len(seq) - 1) if float(D[j - 1] @ D[j]) < cmax]
    if closed:
        if float(D[-1] @ D[0]) < cmax:
            corner = [0] + corner
        if not corner:
            return []
        # start at the first corner: the ring becomes an open chain
        k = corner[0]
        seq = seq[k:-1] + seq[:k + 1]
        cat = cat[k:] + cat[:k]
        corner = [j - k for j in corner[1:]]
    cuts = [0] + corner + [len(seq) - 1]
    pieces = [(cat[a:b], seq[a:b + 1]) for a, b in zip(cuts[:-1], cuts[1:]) if b > a]
    out = []
    for pc, ps in pieces:
        best = None
        if exact and len(pc) >= 3:
            Q = V[np.array(ps)]
            for cv in exact:
                try:
                    ok = np.abs(cv.dist(Q)) <= tol
                except Exception:
                    continue
                j = 0
                while j < len(ok):
                    if not ok[j]:
                        j += 1
                        continue
                    e = j
                    while e + 1 < len(ok) and ok[e + 1]:
                        e += 1
                    if e - j >= 2 and (best is None or e - j > best[1] - best[0]):
                        best = (j, e)
                    j = e + 1
        if best is not None and best[1] - best[0] < len(pc):
            a, b = best
            for x, y in ((0, a), (a, b), (b, len(pc))):
                if y > x:
                    out.append((pc[x:y], ps[x:y + 1]))
        else:
            out.append((pc, ps))
    out = [(c, s) for c, s in out if len(c) >= 2]
    if len(out) == 1 and len(out[0][0]) == len(cat):
        return []
    return out


SPIKE_WIDTH = 0.1  # collapse_spikes(): a needle cut off at its base, this much of its length wide at most


def _needle_base(es, A, C, faces, mid, gap):
    """the edge from A to C across a needle's base (collapse_spikes), its curve on both faces between where theirs end;
    None where mid, the needle's middle, is off either's surface by over a quarter of the width"""
    from OCP.BRepAdaptor import BRepAdaptor_Curve2d
    from OCP.Geom2d import Geom2d_BSplineCurve
    from OCP.GeomAPI import GeomAPI_ProjectPointOnSurf

    if faces[0].IsSame(faces[1]):
        return None
    E = BRepBuilderAPI_MakeEdge(td_Vertex(A.Oriented(TopAbs_FORWARD)), td_Vertex(C.Oriented(TopAbs_FORWARD))).Edge()
    bb, tol = BRep_Builder(), 1e-7
    for f in faces:
        f = td_Face(f.Oriented(TopAbs_FORWARD))
        srf = bt_Surface(f)
        pr = GeomAPI_ProjectPointOnSurf(gp_Pnt(*map(float, mid)), srf)
        if not pr.NbPoints() or pr.LowerDistance() > 0.25 * gap:
            return None
        if BRepAdaptor_Surface(f).GetType() == GeomAbs_Plane:
            continue
        q, t, n = TColgp_Array1OfPnt2d(1, 2), TColStd_Array1OfReal(1, 2), TColStd_Array1OfInteger(1, 2)
        for i, (e, v) in enumerate(zip(es, (A, C)), 1):
            c = BRepAdaptor_Curve2d(e, f)
            q.SetValue(i, c.Value(c.FirstParameter() if te_FirstVertex(e).IsSame(v) else c.LastParameter()))
        t.SetValue(1, 0.0)
        t.SetValue(2, gap)
        n.SetValue(1, 2)
        n.SetValue(2, 2)
        c2 = Geom2d_BSplineCurve(q, t, n, 1)
        x = c2.Value(0.5 * gap)
        x = srf.Value(x.X(), x.Y())
        tol = max(tol, 1.05 * float(np.linalg.norm(np.array([x.X(), x.Y(), x.Z()]) - 0.5 * (vpos(A) + vpos(C)))))
        bb.UpdateEdge(E, c2, f, tol)
    bb.UpdateEdge(E, tol)
    for v in (A, C):
        set_tolerance(v, max(float(bt_Tolerance(v)), tol))
    return E if tol <= gap else None


def collapse_spikes(shape):
    """
    ⚠️ A NEEDLE LEFT ON A FACE'S RIM. Where a rolling-ball fillet ends on a
    bore (test13: its four corners) the mesh has a needle triangle, 0.5 mm
    long and 3 microns wide, between the fillet and the bore: whichever
    face took it, their common rim runs out to the needle's tip and back
    - two edges between the same two faces, a tip B with no other edge,
    and ends A and C closer than their own tolerance. It reads as a kink in
    the fillet's outline, and the rail's spline stops short of the corner.
    The two edges go and A is merged into C (its tolerance raised over the
    gap): the rim runs straight through, the faces lose a sliver of 0.001
    mm2. Kept only if the part stays as valid, as closed and of the same
    volume (all the needles at once, else one by one). Returns (shape,
    needles removed).
    ⚠️ ...OR CUT OFF AT ITS BASE. test17's four slots: the blend's needle, 0.36
    mm long and 0.026 wide, is flush with a row of the strip beside it, and
    Phase A made the two one facet - the strip came with a thorn into the
    blend. Too wide for A and C to be one point: an edge from A to C takes
    the two's place, where the needle lies on both faces' surfaces.
    """
    vm = TopTools_IndexedDataMapOfShapeListOfShape()
    te_MapAncestors(shape, TopAbs_VERTEX, TopAbs_EDGE, vm)
    ef = edge_face_map(shape)
    bb = BRep_Builder()

    def other(e, v):
        a, b = te_FirstVertex(e), te_LastVertex(e)
        return b if a.IsSame(v) else a

    found, used = [], TopTools_IndexedMapOfShape()
    for k in range(1, _size(vm) + 1):
        B = td_Vertex(vm.FindKey(k))
        es = []
        for e in _iter_list(vm.FindFromIndex(k)):
            e = td_Edge(e)
            if not any(e.IsSame(x) for x in es):
                es.append(e)
        if len(es) != 2 or any(bt_Degenerated(e) for e in es):
            continue
        A, C = other(es[0], B), other(es[1], B)
        if A.IsSame(C) or A.IsSame(B) or C.IsSame(B) or any(used.Contains(v) for v in (A, B, C)):
            continue
        fa, fc = list(_iter_list(ef.FindFromKey(es[0]))), list(_iter_list(ef.FindFromKey(es[1])))
        if len(fa) != 2 or len(fc) != 2 or not all(any(f.IsSame(g) for g in fc) for f in fa):
            continue
        pa, pb, pc = vpos(A), vpos(B), vpos(C)
        gap = float(np.linalg.norm(pa - pc))
        short = min(float(np.linalg.norm(pb - pa)), float(np.linalg.norm(pb - pc)))
        base = None
        # (a needle: within its ends' tolerance, and a hundred times longer
        # than wide - test13's are 0.5% of their length; a 1.4% wedge between
        # a plane and a cylinder of test12, merged, left three faces of the
        # file invalid)
        if gap > max(float(bt_Tolerance(A)), float(bt_Tolerance(C))) or gap > 0.01 * short:
            base = _needle_base(es, A, C, fa, (pa + pb + pc) / 3.0, gap) if gap <= SPIKE_WIDTH * short else None
            if base is None:
                continue
        for v in (A, B, C):
            used.Add(v)
        found.append((es, A, C, gap, base))
    if not found:
        return shape, 0
    nbad = lambda sh: sum(1 for f in explore(sh, TopAbs_FACE) if check_detail(td_Face(f)))

    def attempt(base, items):
        b0, f0, v0 = nbad(base), count_free_edges(base), shape_volume(base)
        rs = BRepTools_ReShape()
        saved = []
        for es, A, C, gap, cut in items:
            if cut is not None:
                rs.Remove(td_Edge(es[1].Oriented(TopAbs_FORWARD)))
                rs.Replace(td_Edge(es[0].Oriented(TopAbs_FORWARD)), cut if te_FirstVertex(es[0]).IsSame(A) else td_Edge(cut.Reversed()))
                continue
            for e in es:
                rs.Remove(td_Edge(e.Oriented(TopAbs_FORWARD)))
            saved.append((C, float(bt_Tolerance(C))))
            bb.UpdateVertex(C, max(float(bt_Tolerance(C)), 1.5 * gap))
            rs.Replace(td_Vertex(A.Oriented(TopAbs_FORWARD)), td_Vertex(C.Oriented(TopAbs_FORWARD)))
        try:
            new = rs.Apply(base)
            # (1e-4 of the volume: BRepGProp over the fillet's B-spline reads
            # +0.15 mm3 on test13 where the triangulated part moves 0.015 - a
            # face turned inside out moves it by hundreds)
            if nbad(new) <= b0 and count_free_edges(new) == f0 and abs(shape_volume(new) - v0) <= 1e-4 * abs(v0) + 1e-6:
                return new
        except Exception as ex:
            Log.debug(f"needle collapse failed: {type(ex).__name__}: {ex}")
        for C, t in saved:
            set_tolerance(C, t)
        return None

    new = attempt(shape, found)
    if new is not None:
        return new, len(found)
    n = 0
    for it in found:
        new = attempt(shape, [it])
        if new is not None:
            shape, n = new, n + 1
    return shape, n


_W_ARCS = None  # worker: (path, shape, topo) of the pass being judged


def _worker_arcs(task):
    """Judges a slice of a pass's chains (snap_arcs with _only): returns
    (chain, refused keys, (key, fair) of those that passed) per chain, or
    None if the shape read back doesn't give the same chains."""
    import pickle

    global _W_ARCS
    path, tol, idx, digits, seams, known = task
    _set_state(MESH_DIGITS=digits, KNOWN=known)
    if _W_ARCS is None or _W_ARCS[0] != path:
        sh = _TopoDS.TopoDS_Shape()
        _st(_m("BinTools").BinTools, "Read")(sh, path)  # (the text format rounds every number to 15 digits: see face_tag)
        _W_ARCS = (path, sh, Topo(sh))
    with open(path + ".pkl", "rb") as fh:
        memo0, n_c = pickle.load(fh)
    lvl = Log.level
    Log.level = 100
    try:
        return snap_arcs(_W_ARCS[1], tol, memo=None if memo0 is None else set(memo0), seams=seams, _only=set(idx), _topo=_W_ARCS[2], _n_cands=n_c)
    finally:
        Log.level = lvl


def _arcs_speculate(shape, tol: float, memo: Optional[set], cost: List[int], threads: int, seams: bool = False, facts: Optional[dict] = None) -> Optional[dict]:
    """
    ⚠️ THE ARCS ON EVERY CORE, WITH THE RESULT OF ONE. Each chain's curve is
    judged against the two faces as they are - the edges swapped in by the
    chains before it only take effect at the end - so the chains of a pass
    are nearly independent: the only state they share is the tolerance a
    promoted curve bumps on its two end vertices. The workers judge every
    chain (and every piece of one) against the pass's starting state and
    report the verdicts - the checks cost a third of a second a chain on
    test15, the thread flanks' areas; snap_arcs then replays the chains in
    order and takes a verdict as read only where nothing promoted since
    could have changed it (see unchanged_for): a refusal is skipped, a
    curve that passed is built again without the checks. Everything else is
    judged again in place: same decisions, same order.
    Returns {chain key: True/False (which spline passed), None (refused)},
    or None (no pool, or the shape read back by the workers gives
    different chains). facts: takes what they measured (see snap_arcs).
    (it needs the memo: without one there are no keys, and nothing is
    sent to the workers)
    """
    import pickle
    import tempfile

    pool = _seed_pool(threads)
    if pool is None:
        return None
    n = max(1, _POOL_N)
    fd, path = tempfile.mkstemp(suffix=".refit.brep")
    os.close(fd)
    try:
        if not _st(_m("BinTools").BinTools, "Write")(shape, path):
            return None
        n_cands = len(cost)
        with open(path + ".pkl", "wb") as fh:
            pickle.dump((None if memo is None else list(memo), n_cands), fh, protocol=pickle.HIGHEST_PROTOCOL)
        # the dearest chains one to a task, the rest dealt out in 2n groups
        order = sorted(range(n_cands), key=lambda c: -cost[c])
        tot = float(sum(cost)) or 1.0
        heavy = [c for c in order if cost[c] > 0.25 * tot / n]
        light = [c for c in order if cost[c] <= 0.25 * tot / n]
        m = max(1, min(len(light), 2 * n))
        tasks = [(path, tol, c, MESH_DIGITS, seams, KNOWN) for c in [[c] for c in heavy] + [light[q::m] for q in range(m) if light[q::m]]]
        spec: dict = {}
        for part in pool.map(_worker_arcs, tasks):
            if part is None:
                Log.debug("arcs: the workers read back different chains, judged here")
                return None
            for _, refused, passed, found in part:
                if facts is not None:
                    facts.update(found)
                for k in refused:
                    spec[k] = None
                for k, fair in passed:
                    spec[k] = fair
        return spec
    except Exception as ex:
        Log.warn(f"worker processes unavailable ({type(ex).__name__}: {ex}): arcs on a single core")
        return None
    finally:
        for f in (path, path + ".pkl"):
            try:
                os.remove(f)
            except OSError:
                pass


def snap_arcs(shape, tol: float, title: str = "Arcs", memo: Optional[set] = None, threads: int = 1, seams: bool = False, _only: Optional[set] = None, _topo=None, _n_cands: Optional[int] = None, _retry: int = 0, skip: Sequence[np.ndarray] = ()):
    """
    Replaces every chain of segments running between the SAME two faces
    with the curve it really sits on. In order of preference:
      1. the EXACT intersection of the two faces' surfaces, when both are
         analytic (circle, ellipse, hyperbola, line): the edge then lies on
         both faces to within rounding, not to within the mesh's noise;
      2. a circle through the vertices - lying IN the planar face's plane
         when one of the two faces is a plane;
      3. along a free-form face, where neither exists: the cubic spline
         through the vertices, if the chain is smooth (see _chain_spline);
    Rings closed on themselves (a hole's rim left polygonal because, when the
    hole was converted, the plane around it was still loose facets) become a
    single closed edge. A single chord standing off its faces (a coarse
    arc's rim, see _arc_chains) takes only 1., the circle about two
    near-coaxial axes (_near_coax_circle) or, between analytic surfaces, their
    meet (_meet_spline). Every replacement is checked on BOTH faces touching
    it, and at the end the whole part is rechecked: if something doesn't
    hold up, the curves of the faces that broke are given up and the rest
    done again, and all of them at once if that can't mend it.
    With seams, what took none of these is tried last as the smooth curve of
    a zigzag between two faces that agree along it (see _seam_curve, and
    main() for why that waits for its own passes).
    With threads > 1 the chains are judged first on the worker processes
    (see _arcs_speculate); the result is the same as on one core.
    (_only, _topo, _n_cands: the workers' own call, see _worker_arcs)
    skip: per face to leave alone, its vertices - no chain between two of them is touched (see _known_pass).
    """
    t0 = time.perf_counter()
    topo = Topo(shape) if _topo is None else _topo
    cands = _arc_chains(topo, tol)
    # (with the seams, the runs a chain in pieces left behind: see _seam_runs)
    runs = _seam_runs(topo) if seams else []
    run_ids = {tuple(c) for c, _, _ in runs}
    kind_e = {k: _edge_kind(topo.edges[k]) for c, _, _ in runs for k in c}
    spl_e = {k for k, t in kind_e.items() if t != 1}  # the curves in the runs...
    circ_e = {k for k, t in kind_e.items() if t == 3}  # ...and the circles among them
    cands = cands + runs
    done: set = set()  # the edges replaced in this call
    if _only is not None and len(cands) != _n_cands:
        return None
    if not cands:
        Log.info(f"{title}: no replaceable polyline   "
                 f"[{time.perf_counter() - t0:.2f}s]")
        return shape, 0
    diag = float(np.linalg.norm(topo.vpos.max(axis=0) - topo.vpos.min(axis=0))) if topo.nV else 1.0
    fprim: Dict[int, Optional[Prim]] = {}
    arcsurf: Dict[int, "_ArcSurf"] = {}  # face -> its projector (see _ArcSurf.uv)

    def prim_of(fi):
        if fi not in fprim:
            fprim[fi] = face_prim(topo.faces[fi])
        return fprim[fi]

    rs = BRepTools_ReShape()
    fatti = n_exact = n_closed = n_spline = 0
    vt_backup: Dict[int, float] = {}
    sliver = 0.0  # summed area between the replaced polylines and their curves
    meshes_ok = {}  # face -> it triangulated before its arcs (try_curve)
    # ⚠️ WHAT NO TOLERANCE CHANGES IS MEASURED ONCE, BY WHOEVER GETS THERE FIRST. A chain beside a promoted one is judged
    # again here (its vertex has grown), and on test25 those were 142 of 212: 320 s of one core on projections and areas the
    # workers had just measured. They come back with the verdicts, each under all that goes into it, bit for bit (a value for
    # any other input is never found); what a tolerance does change - BRepCheck, the mesher, the crossings - is done again.
    facts: dict = {}

    def fact(what: str, key: tuple, measure):
        k = (what,) + key
        if k not in facts:
            facts[k] = measure()
        return facts[k]

    def face_tag(fi) -> tuple:
        # the face, in this process and in the workers' alike. ⚠️ ITS SURFACE TO THE LAST BIT: read back from a file an axis
        # is normalized again, 44 of test25's 124 surfaces came back a bit off, and pcurves projected on those differed
        # by 3e-15 from a single core's (a B-spline's poles come back as they were: the dear projections are all theirs)
        if fi not in tags:
            srf = _st(BRep_Tool, "Surface")(topo.faces[fi])
            q = [srf.Value(u_, v_) for u_ in (0.1, 0.3, 0.7, 1.9) for v_ in (0.2, 0.6, 0.9)]
            if hasattr(srf, "Position"):
                ax = srf.Position()
                q += [ax.Location(), ax.Direction(), ax.XDirection(), ax.YDirection()]
            tags[fi] = (fi, float(topo.areas[fi])) + tuple(c for p_ in q for c in (p_.X(), p_.Y(), p_.Z()))
        return tags[fi]

    tags: Dict[int, tuple] = {}
    n_faired = n_seam = n_join = n_over = 0
    new_keys: list = []  # chains refused in this call (the workers send them back)
    passed: list = []  # ...and (key, fair) of the curves that passed
    placed: list = []  # (key, faces) of every curve put in, for the final check
    spec: Optional[dict] = None  # here, the workers' verdicts: key -> fair, None if refused
    n_trusted = 0

    def attempt(cat, seq, facce, seam: bool = False, arc: Optional[int] = None) -> bool:
        """One chain (or piece of one) -> one curve; True if it was replaced.
        seam: the smooth curve of a zigzag only (_seam_curve) - one()'s last
        try, on what took no other curve. arc: or the circle of this edge of
        the run, over the pieces beside it (see arcs_over)."""
        # ⚠️ WHAT FAILED IN A PASS FAILS IN THE NEXT - IF ITS FACES ARE
        # THE SAME. The arcs replace edges, never surfaces: a chain whose two
        # faces kept every edge is judged on exactly what it was judged on
        # before, and is skipped (test15's thread flanks: one area of theirs
        # costs 2.3 s, and the second and third passes went through the same
        # refused chains again, +660 s). Once a face has lost edges to a
        # curve, its chains get their turn again - that's what the next pass
        # is for: keyed on the chain alone, test17's rim lost the closed ring
        # the second pass used to make of it, and the part read back from
        # STEP with a face the mending could no longer save.
        nonlocal n_trusted
        key = None
        if memo is not None:
            key = tuple(np.round(topo.vpos[np.array(seq)], 7).ravel().tolist()) + (len(topo.f_edges[facce[0]]), len(topo.f_edges[facce[1]])) + (("seam",) if seam else ())
            if arc is not None:
                cc_ = circle_of(arc)
                key += ("arc",) + (() if cc_ is None else tuple(np.round(np.r_[cc_.c, cc_.r], 6).tolist()))
            if key in memo:
                return False
            # (judged on the workers, on a state nothing since has changed
            # near this chain: see _arcs_speculate. A refusal is taken as
            # read; a curve that passed is built again - the same curve, the
            # same pcurves - without the checks it passed there)
            if spec is not None and key in spec and unchanged_for(seq, facce):
                n_trusted += 1
                if spec[key] is None:
                    memo.add(key)
                    new_keys.append(key)
                    return False
                # (an edge's number is this process's own: the arc is named here)
                if try_curve(cat, seq, facce, ("seam", arc) if arc is not None else spec[key], trusted=True):
                    placed.append((key, facce))
                    return True
        # (a worker reports only what it judged on the pass's starting
        # state: an earlier piece of the same chain may have bumped a vertex
        # next to this one)
        clean = _only is None or unchanged_for(seq, facce)
        fair = ("seam", arc) if arc is not None else ("seam" if seam else True)
        ok = try_curve(cat, seq, facce, fair)
        # (None: the spline that left out the strays didn't hold - the one
        # through every vertex gets its turn)
        if ok is None and not seam:
            ok = try_curve(cat, seq, facce, False)
            fair = False
        if not ok and key is not None:
            memo.add(key)
            if clean:
                new_keys.append(key)
        if ok and key is not None:
            placed.append((key, facce))
            if clean:
                passed.append((key, fair))
        return bool(ok)

    def try_curve(cat, seq, facce, fair, trusted=False) -> Optional[bool]:
        nonlocal fatti, sliver, n_exact, n_closed, n_spline, n_faired, n_seam, n_join, n_over
        arc_k = fair[1] if isinstance(fair, tuple) else None
        joined = not isinstance(fair, bool) and any(k in spl_e for k in cat)
        P = run_points(cat, seq) if joined else topo.vpos[np.array(seq)]
        closed = seq[0] == seq[-1]
        Pq = P[:-1] if closed else P
        chord = len(cat) == 1 and not closed and not joined  # a single chord (see _arc_chains)
        if len(Pq) < 3 and not chord:
            return False
        seg = np.linalg.norm(np.diff(P, axis=0), axis=1)
        # ⚠️ NOT A SLIVER INTO A LENS. A 0.001 mm2 triangle beside a test17
        # slot patch had two of its three edges in the chain: one arc and
        # the third edge left, 0.29 mm long and a few microns apart - valid
        # in memory, merged into ONE edge by the STEP reader, and the part
        # read back invalid. A face left with two edges and thinner than
        # twice the tolerance keeps its polyline.
        for fi in facce:
            if fi is not None and fi >= 0 and len(topo.f_edges[fi]) - len(cat) + 1 <= 2 and float(topo.areas[fi]) < 2.0 * tol * float(seg.sum()):
                return False
        if not closed:
            dr = P[-1] - P[0]
            L = float(np.linalg.norm(dr))
            if L < 1e-12:
                return False
            d0 = P - P[0]
            dr = dr / L
            dev_retta = float(np.linalg.norm(d0 - np.outer(d0 @ dr, dr), axis=1).max())
        else:
            dev_retta = math.inf
        pa, pb = prim_of(facce[0]), prim_of(facce[1])
        seam_only = not isinstance(fair, bool)
        # ⚠️ THE BORDER OF TWO KNOWN FACES IS ONE EDGE, STRAIGHT OR NOT. Phase A takes the vertices off a straight border
        # - when its merge holds: test19's last one didn't, for one 1e-4 mm2 face of its raised letters, and 256 borders
        # within the tolerance of a line stayed in up to 13 pieces.
        # (not on a face no wider than that: a band of test19 0.4 x 0.001 mm got its two sides crossed)
        flat = (KNOWN and not closed and not seam_only and len(cat) >= 2 and dev_retta <= tol
                and min(float(topo.areas[fi]) for fi in facce) >= 4.0 * tol * float(seg.sum()))
        if pa is not None and pb is not None and pa.kind == PLANE and pb.kind == PLANE and not flat:
            return False  # two planes meet along a line: nothing to snap
        # the polyline is a chord of the true curve: between two vertices the
        # curve may stand off by the chord's sag, never by more than a slice
        # of the segment (a 45-degree step sags by a tenth of its chord)
        arc_tol = max(tol, 0.12 * float(seg.max()))
        cv, exact = None, False
        ex_c = []
        if pa is not None and pb is not None and not seam_only:
            ex_c = [c for c in surf_surf_curves(pa, pb, tol) if not (closed and c.period is None)]
            cv = choose_curve(ex_c, Pq, tol, scale=diag, arc_tol=arc_tol)
            exact = cv is not None
        if cv is None and len(cat) >= 3 and not seam_only:
            pl = pa if (pa is not None and pa.kind == PLANE) else (pb if (pb is not None and pb.kind == PLANE) else None)
            circ = _plane_circle(Pq, pl) if pl is not None else None
            if circ is None:
                fit = _arc_fit_circle(Pq)
                if fit is not None:
                    cen, rad, nrm, X, Y, _ = fit
                    circ = CCircle(cen, nrm, X, Y, float(rad))
            if circ is not None and circ.r < 1e4:
                dev = float(np.abs(circ.dist(Pq)).max())
                # (!) the circle has to explain the chain MUCH better than the
                # line: an almost-straight polyline fits any old circle and
                # that doesn't mean anything.
                if dev <= tol and dev < 0.2 * dev_retta and arc_deviation(circ, P) <= arc_tol:
                    cv = circ
        # ⚠️ THE VERTICES STAND OFF THE CURVE AS FAR AS THEY STAND OFF THE
        # FACES. Under test17's windows the 47-gon wall meets the flange
        # along a curve of the window cutters' points between the polygon
        # and the circle, up to 0.04 inside it: the exact circle, wall x
        # flange, stood off them by that, no circle went through them, and
        # every chain with one stayed a polyline - 105 segments along the
        # flange once the wall had taken the fans above them (_close_walls).
        # An exact curve lies on both faces: last of all it may stand off the
        # vertices as far as the edges it replaces already stand off the
        # faces (their tolerance), never past the arc's own gate - on three
        # segments or more, after the circle through the vertices. (Tried
        # before it, or on two segments, it took the place of the circles
        # beside the windows' arches - the two-segment one below - and failed
        # their pcurves: eight arcs lost.)
        if cv is None and pa is not None and pb is not None and ex_c and len(cat) >= 3:
            vtol = min(max(tol, 1.1 * max(float(bt_Tolerance(topo.edges[k])) for k in cat)), arc_tol)
            if vtol > tol:
                cv = choose_curve(ex_c, Pq, vtol, scale=diag, arc_tol=arc_tol)
                exact = cv is not None
        # ⚠️ TWO SURFACES OF REVOLUTION ALMOST ON ONE AXIS: the circle
        # through the chain's ends about it (see _near_coax_circle). On
        # the faces within half of what the chain's edges stand off them,
        # never past the arc's own gate.
        near = False
        if cv is None and not seam_only and not closed and pa is not None and pb is not None:
            nc = _near_coax_circle(pa, pb, P[0], P[-1], tol)
            if nc is not None:
                lim_n = min(arc_tol, 0.5 * max(float(bt_Tolerance(topo.edges[k])) for k in cat))
                if lim_n > tol and choose_curve([nc], Pq, tol, scale=diag, arc_tol=arc_tol) is not None:
                    cv, near = nc, lim_n
        # ⚠️ ...AND A CHORD WHERE THE MEET HAS NO CLOSED FORM: the same cone's
        # rim ran into a torus whose axis crosses it, a fillet - 16 mm chords
        # 0.085 off the cone. The two surfaces' meet through the chord's
        # ends (see _meet_spline), held like the circle above. ⚠️ NOT
        # GeomAPI_IntSS: on test9 it ran 35 minutes on one chord, B-spline
        # or analytic, and never came back.
        if chord and cv is None and not seam_only and pa is not None and pb is not None and pa.kind != FREE and pb.kind != FREE:
            ms = _meet_spline(pa, pb, P[0], P[-1], tol)
            cv = choose_curve([ms], Pq, tol, scale=diag, arc_tol=arc_tol) if ms is not None else None
            if cv is not None:
                near = max(tol, min(arc_tol, 0.5 * float(bt_Tolerance(topo.edges[cat[0]]))))
        # ⚠️ ...AND A CHAIN WHERE THE MEET HAS NO CLOSED FORM: test18's r7 cross
        # bore runs into the r12.15 wall along 32 segments, its vertices 7e-4 -
        # 1.9e-3 off both cylinders. No circle explains a saddle, and the
        # spline through the vertices (3. below) stands off both faces as far
        # as they do: it stayed a polyline. The vertices walked onto both
        # surfaces at once (_meet_points) give the meet itself, held like the
        # exact curves above: off the vertices no farther than the chain's
        # edges already stand. (Only where the vertices stand off a face past
        # the tolerance: on both within it the spline through them holds, and
        # test15's torus x cylinder rail, which it had, stayed 14 segments when
        # the meet came first and then failed a later check.)
        if (cv is None and not chord and not closed and not seam_only and len(cat) >= 3 and pa is not None and pb is not None
                and FREE not in (pa.kind, pb.kind) and not (pa.kind == PLANE and pb.kind == PLANE)
                and max(float(np.abs(pa.dist(P)).max()), float(np.abs(pb.dist(P)).max())) > tol):
            Qm = _meet_points(pa, pb, P, tol)
            if Qm is None:
                Qm = _meet_points(pa, pb, P, tol, ext=0.0)
            ms = _chain_spline(Qm) if Qm is not None else None
            if ms is not None:
                vtol = min(max(tol, 1.1 * max(float(bt_Tolerance(topo.edges[k])) for k in cat)), arc_tol)
                cv = choose_curve([ms], Pq, vtol, scale=diag, arc_tol=arc_tol)
                exact = cv is not None
        if chord and cv is None:
            if Log.level <= 10:
                Log.debug(f"  arc: chord at {np.round(0.5 * (P[0] + P[-1]), 2)}: no curve ({pa.label() if pa else '-'} x {pb.label() if pb else '-'}, exact {len(ex_c)}"
                          + (f", ends off {min(float(np.abs(c.dist(Pq)).max()) for c in ex_c):.1e}" if ex_c else "") + ")")
            return False
        # ⚠️ TWO SEGMENTS: THE CIRCLE THROUGH THEM, ON PROBATION. Where a
        # rolling-ball fillet hands over to the r1 cylinder its ball sweeps
        # next (test13, each end of the fillets) the two faces are tangent
        # and meet along the ball's own section, a circle - which the mesh
        # gives as two chords, too few for any fit above, with no exact
        # intersection to find (a B-spline face, and tangent at that): they
        # stayed a visible kink at every corner. Three points always make a
        # circle, so it proves nothing by itself: it goes on only if the
        # pcurves below hold it within the tolerance on BOTH faces.
        if cv is None and not closed and len(cat) == 2 and dev_retta > tol and not seam_only:
            fit = _arc_fit_circle(Pq)
            if fit is not None:
                cen, rad, nrm, X, Y, _ = fit
                circ = CCircle(cen, nrm, X, Y, float(rad))
                if circ.r < 1e4 and arc_deviation(circ, P) <= arc_tol:
                    cv = circ
        # 3. along a FREE-FORM face: the spline through the vertices. The
        # pcurve may stand off as far as the edges it replaces already do
        # (their tolerance is the fit's deviation on those vertices), no more.
        # ⚠️ AND BETWEEN TWO ANALYTIC FACES WITH NO CLOSED-FORM MEET: test13's
        # R11.75 round runs into the slot's o4 rounds (torus x cylinder,
        # axes crossed) along four 16-segment polylines that no circle
        # explains. The spline goes there too, held to the bare tolerance on
        # both faces (the edges' own tolerance doesn't widen it: those are
        # exact surfaces, not a fit).
        spline = False
        lim_p = near if near else tol
        P_fit, strays = P, 0
        if cv is None and not closed and len(cat) >= 3 and dev_retta > tol and not seam_only:
            # (between tangent faces, the vertices off their line of contact
            # are left out first: see _tangent_strays)
            keep = _tangent_strays(topo.faces[facce[0]], topo.faces[facce[1]], P) if fair else None
            if keep is not None:
                Pk = P[keep]
                sp_c = _chain_spline(Pk)
                if sp_c is not None and arc_deviation(sp_c, Pk) <= max(tol, 0.12 * float(np.linalg.norm(np.diff(Pk, axis=0), axis=1).max())):
                    cv, spline, P_fit, strays = sp_c, True, Pk, len(P) - len(keep)
            if cv is None:
                sp_c = _chain_spline(P)
                if sp_c is not None and arc_deviation(sp_c, P) <= arc_tol:
                    cv, spline = sp_c, True
        # (a circle along a FREE-FORM face is held to the bare tolerance: let
        # it off as far as the edges it replaces, like the spline, and test12
        # read back with a face invalid - even at twice the tolerance)
        if spline and (pa is None or pb is None):
            lim_p = max(tol, 1.2 * max(float(bt_Tolerance(topo.edges[k])) for k in cat))
        # 4. a chain that zigzags between two faces that agree along it: the
        # smooth curve on both (see _seam_curve), held like the spline
        seam = False
        if seam_only and not closed and dev_retta > tol:
            # (a spline's tolerance is already 1.2 times what it stood off by:
            # counted once, or every run joined would widen the next one)
            lim_s = max(tol, max(float(bt_Tolerance(topo.edges[k])) * (1.0 / 1.2 if k in spl_e else 1.2) for k in cat))
            if arc_k is None:
                sc_ = _seam_curve(topo.faces[facce[0]], topo.faces[facce[1]], P, lim_s, float(seg.max()), lim_s)
                if sc_ is not None:
                    cv, spline, seam, lim_p = sc_[0], True, True, lim_s
                    seam_info = f" amp {sc_[1]:.1e} gap {sc_[2]:.1e} lim {lim_s:.1e}"
            else:
                # (the circle one of the run's edges already lies on, over the
                # pieces beside it: see arcs_over)
                cc_ = circle_of(arc_k)
                g_ = _seam_agree(topo.faces[facce[0]], topo.faces[facce[1]], P, cc_, lim_s, on_curve=True) if cc_ is not None else None
                if g_ is not None:
                    cv, seam, lim_p = cc_, True, lim_s
                    seam_info = f" over {len(cat)} pieces, gap {g_:.1e} lim {lim_s:.1e}"
        if KNOWN and not exact and not closed and not seam:
            cv = _through_ends(cv, P, tol)
        where = f"chain of {len(cat)} at {np.round(P[len(P) // 2], 2)}"
        if cv is None and flat:
            cv = CLine(P[0].copy(), dr)
        if cv is None:
            Log.debug(f"  arc: {where}: no curve (exact candidates {len(ex_c)})" + (" [seam]" if seam_only else ""))
            return False
        # it must turn one way only (no back-and-forth along the curve)
        if cv.period:
            tt = np.unwrap(np.asarray(cv.param(P), float))
            dt = np.diff(tt)
            if not (np.all(dt > 0) or np.all(dt < 0)):
                Log.debug(f"  arc: {where}: goes back and forth along the curve")
                return False
            span = abs(float(tt[-1] - tt[0]))
            if (closed and abs(span - 2 * math.pi) > 0.25 * math.pi) or (not closed and span >= 2 * math.pi - 1e-9):
                Log.debug(f"  arc: {where}: spans {math.degrees(span):.0f} degrees")
                return False
        i1, i2 = seq[0], seq[-1]
        V1 = td_Vertex(topo.vmap.FindKey(i1 + 1))
        V2 = td_Vertex(topo.vmap.FindKey(i2 + 1))
        # (!) the endpoints stay where they are: their tolerance has to cover
        # the distance from the curve, otherwise MakeEdge refuses the pair
        # (vertex, parameter). Put back if the arc is dropped.
        bumped: Dict[int, float] = {}  # this arc's bumps: vertex -> tolerance before

        def bump(j, dist):
            Vj = td_Vertex(topo.vmap.FindKey(j + 1))
            cur = float(bt_Tolerance(Vj))
            if 1.2 * dist + 1e-7 > cur:
                bumped.setdefault(j, cur)
                vt_backup.setdefault(j, cur)
                grow_vertex_tolerance(Vj, dist)

        # (a closed ring on a near-circular ellipse is a circle: see the same
        # rule in Engine._convert)
        if closed and isinstance(cv, CEllipse) and cv.a - cv.b <= 2e-4:
            cv = CCircle(cv.c, cv.n, cv.u, cv.v, 0.5 * float(cv.a + cv.b))
        for j in {i1, i2}:
            bump(j, float(np.abs(cv.dist(topo.vpos[j][None, :]))[0]))
        Pmid = P_fit[len(P_fit) // 2] if len(P_fit) > 2 else None
        try:
            E, fwd_is_v1 = make_edge_on_curve(cv, V1, V2, P[0], P[-1], None if closed else Pmid, closed, P_fit[1])
        except Exception:
            E = None
        if E is None:
            Log.debug(f"  arc: {where}: MakeEdge refused")
            for j, t in bumped.items():
                set_tolerance(td_Vertex(topo.vmap.FindKey(j + 1)), t)
            return None if strays else False
        E = td_Edge(E)
        # tangent junctions at the two ends (see tangent_gap)
        own = set(cat)
        gap = 0.0
        for j in {i1, i2}:
            for k in topo.v_edges.get(j, ()):
                if k not in own:
                    g = tangent_gap(cv, topo.edges[k], topo.vpos[j])
                    if g > 0.0:
                        gap = max(gap, g)
                        bump(j, g)
        # (!) THE DIRECTION. The new edge takes the place of the chain's FIRST
        # one and inherits its orientation flag in the two wires: its natural
        # direction has to match. make_edge_on_curve says whether the new
        # edge runs from seq[0] onward; the first edge runs that way iff its
        # FirstVertex is seq[0].
        testa = topo.e_verts[cat[0]][0] == seq[0]
        E_rep = E if fwd_is_v1 == testa else td_Edge(E.Reversed())
        rl = BRepTools_ReShape()
        rl.Replace(td_Edge(topo.edges[cat[0]].Oriented(TopAbs_FORWARD)), E_rep)
        for k in cat[1:]:
            rl.Remove(td_Edge(topo.edges[k].Oriented(TopAbs_FORWARD)))
        buono = True
        worst = 0.0
        curve, c0, c1 = edge_curve(E)
        made: Dict[int, tuple] = {}  # face -> all that its new area depends on
        for fi in facce:
            F_new = td_Face(rl.Apply(topo.faces[fi]))
            anchors, fwd = _arc_wire_anchor(F_new, E)
            if fwd is None or curve is None:
                Log.debug(f"  arc: {where}: the new edge isn't in face {fi}'s wire")
                buono = False
                break
            sp = arcsurf.get(fi)
            if sp is None:
                sp = arcsurf[fi] = _ArcSurf(_st(BRep_Tool, "Surface")(topo.faces[fi]), facts, face_tag(fi))
            placed = False
            for anc in anchors:
                up, vp = anc if anc is not None else (None, None)
                try:
                    c2d, _, devp = make_pcurve(sp, curve, float(c0), float(c1), fwd, up, vp)
                except Exception as ex_:
                    Log.debug(f"  arc: {where}: pcurve on face {fi} failed ({type(ex_).__name__}: {ex_})")
                    continue
                if c2d is None or not np.isfinite(devp) or devp > lim_p:
                    Log.debug(f"  arc: {where}: pcurve on face {fi} off by {devp:.1e}" + (f" (seam, limit {lim_p:.1e})" if seam else ""))
                    continue
                BRep_Builder().UpdateEdge(E, c2d, topo.faces[fi], float(1.2 * max(devp, gap) + 1e-7))
                # several candidate starts: the right one closes the wire in 2D
                if len(anchors) > 1 and not is_valid(F_new):
                    continue
                worst = max(worst, devp)
                placed = True
                made[fi] = face_tag(fi) + (topo.vpos[np.array(seq)].tobytes(), curve_points(curve, float(c0), float(c1), 17)[0].tobytes(), fwd, up, vp)
                break
            if not placed:
                buono = False
                break
        # (!) how far the new boundary can move each face: the curve stays
        # within dev of the polyline, so the face gains or loses at most a
        # crescent of that width along the chain. An arc taken the wrong way
        # round, or a curve wandering between the vertices, moves whole
        # square millimeters and is stopped here - face by face, not by a
        # volume that can't tell which arc did it.
        dev_arc = arc_deviation(cv, P_fit)
        crescent = 1.5 * float(seg.sum()) * max(dev_arc, tol) + 1e-9
        if strays:
            # (plus the triangle each vertex left out of the curve stands over)
            for i in sorted(set(range(len(P))) - set(keep)):
                crescent += 0.75 * float(np.abs(cv.dist(P[i][None, :]))[0]) * float(seg[i - 1] + seg[i])
        # ⚠️ A SEAM NEVER WIDENS WHAT IT SMOOTHS. Its limit is the pieces'
        # tolerance times 1.2, and the curve's own is 1.2 times what it stood
        # off: pass after pass a run's tolerance grew by half - test9's
        # 4 mm circle between two B-spline patches ended 0.132, over pieces of
        # 0.05-0.11, the part's largest. The seam's curve is looks, not
        # precision: at most the tolerance of what it replaces.
        if buono and seam:
            old_t = max(tol, max(float(bt_Tolerance(topo.edges[k])) for k in cat))
            if 1.2 * max(worst, gap) + 1e-7 > 1.001 * old_t:
                Log.debug(f"  arc: {where}: the seam would need {1.2 * max(worst, gap):.1e}, its pieces {old_t:.1e}")
                buono = False
        if buono and not trusted:
            for fi in facce:
                F_new = td_Face(rl.Apply(topo.faces[fi]))
                # ⚠️ nor may it squash a face: a lens between a straight edge
                # and a 6-segment polyline (test8, 0.047 mm2) closed down to
                # 0.0006 under a circle fitted through the polyline - valid
                # in memory, "SelfIntersectingWire" once read back from STEP
                # (each measured once: an area on a big B-spline face costs a
                # fifth of a second - test15's arm, 1,400 of them in a pass)
                ok_f = is_valid(F_new)
                a_new = a_int = fact("area", made[fi], lambda: face_area(F_new)) if ok_f else 0.0
                a_old = topo.areas[fi]
                if ok_f and abs(a_new - a_old) > crescent:
                    # (the default integral's own error, not the arc's: both
                    # measured again exactly - or, on a face too dear for
                    # that, the change alone: see EXACT_AREA_MAX_COST)
                    if face_area_exact_cost(topo.faces[fi]) <= EXACT_AREA_MAX_COST:
                        a_old, a_new = fact("exact", face_tag(fi), lambda: face_area_exact(topo.faces[fi])), fact("exact", made[fi], lambda: face_area_exact(F_new))
                    else:
                        d_ex = fact("change", made[fi], lambda: face_area_change_exact(topo.faces[fi], F_new))
                        if d_ex is not None:
                            a_new = a_old + d_ex
                if not ok_f or abs(a_new - a_old) > crescent or a_new < 0.5 * a_old:
                    if Log.level <= 10:
                        Log.debug(f"  arc: {where}: face {fi} " + (f"area {a_old:.4f} -> {a_new:.4f} (crescent {crescent:.1e})" if ok_f else "invalid: " + ", ".join(check_detail(F_new, 3))))
                    buono = False
                    break
                # ⚠️ NOR LEAVE A FACE THE MESHER CAN'T TRIANGULATE: a hole in every
                # viewer. On test18 the border arcs of a hint's 33 mm2 B-spline
                # patch passed BRepCheck and the area test, and BRepMesh then
                # covered 0.002 mm2 of it at any deflection: 2 mm off the mesh
                # in tools/qa.py. (B-spline faces only, each one's old state
                # measured once.)
                if face_surface_type(F_new) == _GeomAbs.GeomAbs_BSplineSurface:
                    mk = (id(topo), fi)
                    if mk not in meshes_ok:
                        meshes_ok[mk] = _face_meshes(copy_shape(topo.faces[fi]), 2.0 * tol, area=float(topo.areas[fi]))
                    if meshes_ok[mk] and not _face_meshes(copy_shape(F_new), 2.0 * tol, area=a_int):
                        Log.debug(f"  arc: {where}: face {fi} would no longer triangulate")
                        buono = False
                        break
                # (nor cross its neighbor past their shared vertex: see _cusp_crossing)
                if _cusp_crossing(F_new, E):
                    Log.debug(f"  arc: {where}: crosses a neighboring edge of face {fi} past their vertex")
                    buono = False
                    break
        if not buono:
            for j, t in bumped.items():
                set_tolerance(td_Vertex(topo.vmap.FindKey(j + 1)), t)
            return None if strays else False
        rs.Replace(td_Edge(topo.edges[cat[0]].Oriented(TopAbs_FORWARD)), E_rep)
        for k in cat[1:]:
            rs.Remove(td_Edge(topo.edges[k].Oriented(TopAbs_FORWARD)))
        Log.debug(f"  arc: {where}: -> {cv.label()} (faces {facce[0]}, {facce[1]}, areas {topo.areas[facce[0]]:.4f}, {topo.areas[facce[1]]:.4f})"
                  + (f", {strays} vertices off the line of contact left out" if strays else "") + (" [seam]" + seam_info if seam else ""))
        fatti += 1
        done.update(cat)
        n_join += int(joined)
        n_over += int(arc_k is not None)
        sliver += crescent
        n_exact += int(exact)
        n_closed += int(closed)
        n_spline += int(spline and not seam)
        n_seam += int(seam)
        n_faired += int(strays > 0)
        return True

    n_split = 0

    def run_points(cat, seq):
        # a run of lines and splines as one polyline: a line by its two ends,
        # a spline sampled along its curve, from seq[i] to seq[i + 1]
        pts = [topo.vpos[seq[0]]]
        for i, k in enumerate(cat):
            if k in spl_e:
                c, t0, t1 = edge_curve(topo.edges[k])
                if c is not None:
                    q = [c.Value(float(t)) for t in np.linspace(t0, t1, 11)]
                    q = np.array([[p.X(), p.Y(), p.Z()] for p in q])
                    if np.linalg.norm(q[0] - topo.vpos[seq[i]]) > np.linalg.norm(q[-1] - topo.vpos[seq[i]]):
                        q = q[::-1]
                    pts += list(q[1:-1])
            pts.append(topo.vpos[seq[i + 1]])
        return np.array(pts)

    def circle_of(k) -> Optional[CCircle]:
        try:
            g = BRepAdaptor_Curve(td_Edge(topo.edges[k])).Circle()
        except Exception:
            return None
        ax = g.Position()
        x_ = lambda d: np.array([d.X(), d.Y(), d.Z()])
        return CCircle(x_(g.Location()), x_(ax.Direction()), x_(ax.XDirection()), x_(ax.YDirection()), float(g.Radius()))

    def arcs_over(cat, seq, facce):
        """
        ⚠️ ONE ARC OF THE CAD, FOUND IN THREE PIECES. A chain cut in pieces
        gives its circle only the vertices that sit on it: on a section of
        test18 the R3.2 - R7.5 - R3.2 profile between two patches came out
        as line, R3.2 (39 degrees), line, R3.22 (9 degrees), R7.57, R7.49,
        line, spline, R3.21, line - ten edges where the CAD has three, the
        teeth between the arcs left as they were. Along a seam between two
        faces that agree the teeth are nobody's edge (see _seam_curve): each
        circle of the run, the widest first, is tried over the pieces beside
        it for as far as they stay near it - a line within a third of its
        length, a curve within four tolerances - and with both ends on it.
        Held like the seam's own curve: the two faces within the tolerance
        of each other over all that changes hands (_seam_agree), the pcurves
        within it on both. A circle under 10 degrees proves no radius, and
        is only ever taken over.
        """
        hosts = []
        for i, k in enumerate(cat):
            if k in circ_e and k not in done:
                try:
                    c_ = BRepAdaptor_Curve(td_Edge(topo.edges[k]))
                    sweep = abs(float(c_.LastParameter()) - float(c_.FirstParameter()))
                except Exception:
                    continue
                if sweep >= math.radians(10.0):
                    hosts.append((sweep, i))
        if not hosts:
            return
        lim_r = max(tol, max(float(bt_Tolerance(topo.edges[k])) * (1.0 / 1.2 if k in spl_e else 1.2) for k in cat))
        for _, i in sorted(hosts, key=lambda t: (-t[0], t[1])):
            if cat[i] in done:
                continue
            cc = circle_of(cat[i])
            if cc is None:
                continue

            def near(j) -> bool:
                if cat[j] in done:
                    return False
                q = run_points([cat[j]], [seq[j], seq[j + 1]])
                L = float(np.linalg.norm(q[-1] - q[0]))
                return float(np.abs(cc.dist(q)).max()) <= (4.0 * lim_r if cat[j] in spl_e else max(4.0 * lim_r, 0.35 * L))

            on = lambda v: float(np.abs(cc.dist(topo.vpos[v][None, :]))[0]) <= lim_r
            lo = hi = i
            while lo > 0 and near(lo - 1):
                lo -= 1
            while hi < len(cat) - 1 and near(hi + 1):
                hi += 1
            if Log.level <= 10:
                Log.debug(f"  arc: {cc.label()} at {np.round(topo.vpos[seq[i]], 2)}, piece {i + 1} of a run of {len(cat)}: pieces {lo + 1}-{hi + 1} near it (limit {lim_r:.1e})")
            for _try in range(4):
                while lo < i and not on(seq[lo]):
                    lo += 1
                while hi > i and not on(seq[hi + 1]):
                    hi -= 1
                if hi - lo < 1:
                    break
                if attempt(list(cat[lo:hi + 1]), list(seq[lo:hi + 2]), facce, seam=True, arc=cat[i]):
                    break
                # (one piece less, on the longer side)
                if i - lo >= hi - i:
                    lo += 1
                else:
                    hi -= 1

    def one(cat, seq, facce):
        if any(float(np.linalg.norm(V - topo.vpos[seq[0]], axis=1).min()) < 1e-5 and float(np.linalg.norm(V - topo.vpos[seq[-1]], axis=1).min()) < 1e-5 for V in skip):
            return
        if tuple(cat) in run_ids:
            # a run of lines and curves: its circles over the pieces beside
            # them, then one seam curve (or two halves of it) for the lines
            # and splines left between
            # (a run this call has already replaced a piece of waits for the
            # next pass: its edges aren't there any more)
            if any(k in done for k in cat):
                return
            arcs_over(cat, seq, facce)
            work, a = [], None
            for j, k in enumerate(list(cat) + [None]):
                if k is not None and k not in done and k not in circ_e:
                    if a is None:
                        a = j
                elif a is not None:
                    work.append((list(cat[a:j]), list(seq[a:j + 1]), 0))
                    a = None
            while work:
                c_, s_, depth = work.pop()
                if len(c_) < 2 or not any(k in spl_e for k in c_):
                    continue
                if attempt(c_, s_, facce, seam=True):
                    continue
                if depth < 2 and len(c_) >= 4:
                    h = len(c_) // 2
                    work += [(c_[:h], s_[: h + 1], depth + 1), (c_[h:], s_[h:], depth + 1)]
            return
        taken: list = []  # the pieces of the chain that became curves
        one_exact(cat, seq, facce, taken)
        # ⚠️ LAST, THE ZIGZAGS. What took no curve - the whole chain, or the
        # runs between the pieces that did - is tried as a seam between two
        # faces that agree along it (_seam_curve): after the circles and the
        # exact intersections have had the chain and its pieces, never
        # before (tried first on the whole chain, the smooth curve took the
        # place of a circle a piece of it sat on).
        if not seams or seq[0] == seq[-1]:
            return
        gone = {k for c_ in taken for k in c_}
        runs, a = [], None
        for j, k in enumerate(list(cat) + [None]):
            if k is not None and k not in gone:
                if a is None:
                    a = j
            elif a is not None:
                runs.append((a, j))
                a = None
        work = [(list(cat[a:b]), list(seq[a:b + 1]), 0) for a, b in runs if b - a >= 2]
        while work:
            c_, s_, depth = work.pop()
            if attempt(c_, s_, facce, seam=True):
                continue
            if depth < 3 and len(c_) >= 6:
                h = len(c_) // 2
                work += [(c_[:h], s_[: h + 1], depth + 1), (c_[h:], s_[h:], depth + 1)]

    def one_exact(cat, seq, facce, taken):
        nonlocal n_split
        if attempt(cat, seq, facce):
            taken.append(cat)
            return
        # ⚠️ ONE CURVE FOR THE WHOLE CHAIN OR NOTHING was too strict. The rim
        # of test13's R11.75 round is 57 segments on the exact tangent circle
        # but for the last two at each end, where the round meets the
        # fillets (the vertex there stands 0.05 off the circle): the circle
        # was refused and all 57 stayed. A rolling-ball fillet's rail with
        # one corner in it was refused by the spline for the same reason.
        # Second try: the chain is cut at its corners, and the longest run
        # sitting on an exact intersection is taken apart from its tails.
        pa_, pb_ = prim_of(facce[0]), prim_of(facce[1])
        ex_ = surf_surf_curves(pa_, pb_, tol) if (pa_ is not None and pb_ is not None) else []
        # (a long piece that fails is halved, up to three times: the rail of
        # test13's big fillet, 87 segments once its corners were gone, moved
        # the bore's area by 2.7 mm2 as one spline and passed in halves)
        work = [(c_, s_, 0) for c_, s_ in _chain_pieces(topo.vpos, cat, seq, ex_, tol)]
        # (a chain with no corner to cut is halved straight away: test13's
        # rail, once the needle at its end was gone, had nothing left to
        # cut it, and its 87 segments stayed where the halves pass)
        if not work and len(cat) >= 8 and (KNOWN or seq[0] != seq[-1]):  # (a ring no circle holds: two curves)
            h = len(cat) // 2
            work = [(cat[:h], seq[: h + 1], 1), (cat[h:], seq[h:], 1)]
        # (a short one is tried without its last segment, then without its
        # first: its end may be a corner the faces only approximate - test13's
        # r1 piece meets a fillet along a circle, and the corner where the
        # fillet's last triangle went back to it stands 2.5 microns off the
        # fillet, so the circle across all three segments was refused)
        if not work and 3 <= len(cat) < 8 and seq[0] != seq[-1]:
            if attempt(cat[:-1], seq[:-1], facce):
                n_split += 1
                taken.append(cat[:-1])
            elif attempt(cat[1:], seq[1:], facce):
                n_split += 1
                taken.append(cat[1:])
        while work:
            c_, s_, depth = work.pop()
            if attempt(c_, s_, facce):
                n_split += 1
                taken.append(c_)
            elif depth < 3 and len(c_) >= 8:
                h = len(c_) // 2
                work += [(c_[:h], s_[: h + 1], depth + 1), (c_[h:], s_[h:], depth + 1)]

    fverts: Dict[int, set] = {}

    def verts_of(fi):
        if fi not in fverts:
            fverts[fi] = {v for k in topo.f_edges[fi] for v in topo.e_verts[k]}
        return fverts[fi]

    def unchanged_for(seq, facce) -> bool:
        # (what a promoted curve leaves behind is a wider tolerance on its
        # end vertices, and a wider tolerance only relaxes the checks within
        # it - a vertex on the curve, a wire closing, two edges crossing near
        # it. So a refused chain's verdict stands unless one of its two
        # faces' vertices has grown, and stands within its new tolerance
        # plus a segment of the chain, where the new curve runs: on test15's
        # thread flanks, 2,800 edges each, "any vertex of the face" sent
        # nearly every chain back to be judged again)
        grown = [v for v in (verts_of(facce[0]) | verts_of(facce[1])) if v in vt_backup]
        if not grown:
            return True
        P = topo.vpos[np.array(seq)]
        reach = float(np.linalg.norm(np.diff(P, axis=0), axis=1).max()) if len(P) > 1 else 0.0
        for v in grown:
            t_v = float(bt_Tolerance(td_Vertex(topo.vmap.FindKey(v + 1))))
            if t_v <= vt_backup[v]:
                continue  # put back as it was
            if float(np.linalg.norm(P - topo.vpos[v], axis=1).min()) <= reach + 2.0 * t_v:
                return False
        return True

    if _only is not None:
        # a worker: each chain judged on the pass's starting state - the
        # vertex tolerances its own successes bumped are put back before the
        # next one (see _arcs_speculate)
        out = []
        for ci in sorted(_only):
            cat, seq, facce = cands[ci]
            k0, a0 = len(new_keys), len(passed)
            one(cat, seq, facce)
            for j, t in vt_backup.items():
                set_tolerance(td_Vertex(topo.vmap.FindKey(j + 1)), t)
            vt_backup.clear()
            done.clear()
            out.append((ci, new_keys[k0:], passed[a0:], dict(facts)))
            facts.clear()
        return out
    if memo is not None and threads > 1 and len(cands) >= 64:
        # (a chain's checks cost about its length times the size of its two
        # faces - an area on a 2,800-edge flank is 2.3 s: the dearest go
        # first, one to a task, so none of them waits behind the others)
        cost = [len(cat) * (len(topo.f_edges[facce[0]]) + len(topo.f_edges[facce[1]])) for cat, _, facce in cands]
        spec = _arcs_speculate(shape, tol, memo, cost, threads, seams, facts)

    for cat, seq, facce in cands:
        one(cat, seq, facce)
    if spec is not None:
        Log.debug(f"{title}: {len(spec)} chains judged on the workers, {n_trusted} verdicts taken as read here")
    if not fatti:
        Log.info(f"{title}: no polyline to promote "
                 f"({len(cands)} chains examined)   [{time.perf_counter() - t0:.2f}s]")
        return shape, 0
    nuovo = rs.Apply(shape)
    # (!) and now the usual check: if the whole part doesn't hold up,
    # EVERYTHING is given up. A prettier edge isn't worth a broken solid.
    fe0, fe1 = count_free_edges(shape), count_free_edges(nuovo)
    v0, v1 = shape_volume(shape), shape_volume(nuovo)
    lever = float(np.linalg.norm(topo.vpos, axis=1).max()) if topo.nV else 0.0
    male = ""
    if fe1 > fe0:
        male = f"free edges {fe0} -> {fe1}"
    elif not is_valid(nuovo) and is_valid(shape):
        # (!) only a part that WAS valid can be spoiled: if it arrived invalid
        # already (a defect of an earlier phase) every arc used to be thrown
        # away for a fault that isn't theirs
        male = "BRepCheck: " + ", ".join(check_detail(nuovo, 3))
    elif abs(v1 - v0) > sliver * (lever / 3.0 + 1.0) + 1e-6 * abs(v0) + 1e-9 and abs(
            (v1 := shape_volume_exact(nuovo)) - (v0 := shape_volume_exact(shape))) > sliver * (lever / 3.0 + 1.0) + 1e-6 * abs(v0) + 1e-9:
        # (measured again with an eps before giving up: the default integral
        # is off by tens of mm3 on test9, 21568 against 21632 - two arcs on
        # its letters were refused for 0.16 of that noise)
        # (!) the volume DOES change, and not only because the true arc
        # lies outside the chord. With a polygonal rim the planar face and
        # the cylinder don't meet exactly: between the polygon and the
        # circle there's a crescent that belongs to neither, and the "volume"
        # of a surface with a gap depends on where the origin is (the
        # divergence theorem charges the gap x.n/3 per unit area). Closing
        # the gap moves it by that much - on test2 nineteen rims shifted it
        # by 1.05 mm3, and the old ceiling (1e-4 of the volume) threw away
        # all nineteen for the correction. The ceiling is now the crescents'
        # area times the largest lever arm: still an order of magnitude
        # below what a wrong arc does.
        male = f"volume {v0:.4f} -> {v1:.4f}"
    if male:
        # ⚠️ ONE BROKEN FACE IS NOT THE PART. On test19 (3DBenchy, 2,622 faces)
        # 959 arcs, each good on its own two faces, left one wire crossing
        # itself: every one was thrown away, the seams after them too, and
        # the file came out with 17,862 lines where 9,000 edges would do. The
        # arcs of the faces that broke are refused and the pass done again
        # (three times at most: a face can break only once its neighbor's
        # arcs are gone). The faces are read before the vertices they were
        # built with get their tolerances back.
        drop: set = set()
        if memo is not None and _retry < 3 and male.startswith("BRepCheck"):
            bad = {fi for fi in {i for _, fs in placed for i in fs} if is_valid(topo.faces[fi]) and not is_valid(rs.Apply(topo.faces[fi]))}
            drop = {k for k, fs in placed if not bad.isdisjoint(fs)}
        for j, t in vt_backup.items():
            set_tolerance(td_Vertex(topo.vmap.FindKey(j + 1)), t)
        if drop:
            memo |= drop
            Log.info(f"{title}: {len(bad)} faces broken by their arcs ({male}): done again without those {len(drop)}")
            return snap_arcs(shape, tol, title, memo, threads, seams, _retry=_retry + 1, skip=skip)
        Log.warn(f"{title}: {fatti} arcs rejected all together ({male})")
        return shape, 0
    n0, n1 = len(topo.edges), len(Topo(nuovo).edges)
    Log.ok(f"{title}: {fatti:,} polylines promoted to exact curves "
           f"({n_exact} exact intersections, {n_spline} splines along free-form faces"
           + (f" ({n_faired} past vertices off a tangent rail)" if n_faired else "")
           + (f", {n_seam} zigzag seams smoothed" + (f" ({n_join} joining the pieces of a run" + (f", {n_over} along a circle of it" if n_over else "") + ")" if n_join else "") if n_seam else "")
           + f", {n_closed} closed rings, {n_split} pieces of split chains) · "
           f"edges {n0:,} -> {n1:,} · volume {100 * (v1 - v0) / max(abs(v0), 1e-12):+.4f}%"
           f"   [{time.perf_counter() - t0:.2f}s]")
    # (a chord whose exact curve is a line is a chord again: not replaced by itself at every pass)
    if memo is not None:
        memo |= {k for k, _ in placed}
    return nuovo, fatti


def _exact_rms(p, r: float, tol_fit: float) -> float:
    """
    How close its vertices must sit to a surface for the mesh's sag to be
    measured on it: a twentieth of the tolerance, or four float steps at the
    surface's coordinates if that is more.

    ⚠️ WHAT THE MESH IS EXACT TO DOESN'T DEPEND ON THE TOLERANCE ASKED. A
    section of test12 cut around its hexagonal hole (69 mm across, up to
    z 124) gets by itself a tolerance of 6.9e-4 where the whole part has
    1.55e-3: a twentieth of it, 3.5e-5, is two steps of the STL's float32
    there (1.8e-5), and the walls' cylinders, on their vertices to 4-7e-5
    like every exact surface of that file, no longer counted. The sag was
    measured on the r 0.2 rounds alone - 1.8e-3 against 8.8e-3 - the cap
    fell to 5e-3, and 138 regions whose facets sag what the exporter let
    them were refused: 1,103 faces where the same mesh with the part's
    tolerance gives 449.
    """
    return max(0.05 * tol_fit, 4.0 * coord_eps(float(np.abs(np.asarray(p.center, float)).max()) + r))


def _exact_lim(R: "Region", tol_fit: float, k: float = 0.05) -> float:
    """_exact_rms for a region, wherever the segmentation asks whether one
    is exact (k of the tolerance: a twentieth, or a tenth where it asks
    whether one is surely not): the same floor of four float steps (eight
    for a tenth), so that a part's exact cylinders are the same ones
    whatever tolerance its size, or the user, gives."""
    r = _region_radius(R)
    return (k / 0.05) * _exact_rms(R.prim, 0.0 if r is None else float(r), tol_fit)


def _chord_turn(r: float, s: float) -> float:
    """The angle (radians) a chord sagging s turns on a radius r."""
    return 2.0 * math.acos(min(1.0, max(-1.0, 1.0 - s / max(r, 1e-300))))


def _turn_ref(rs) -> float:
    """
    ⚠️ A CHORD THAT TURNS LESS THAN THE REST IS NO OUTLIER, HOWEVER DEEP. An
    exporter holds its chords to a sag AND to an angle: test12's r 0.2
    rounds turn 15 degrees a facet and sag 1.7e-3, its r 5.2 cylinder
    turns 6.7 and sags 8.8e-3 - the chord tolerance, which only a radius
    large enough can show. Around its hexagonal hole there are a dozen of
    the first and one of the second: three times the 90th percentile was
    5e-3, the one region that measured the tolerance was left out as an
    outlier, the reference fell to 1.8e-3 and every surface whose facets
    sag what the exporter let them was refused - 551 faces or 1,173 as two
    r 0.2 rounds more or less counted as exact. An outlier is a facet that
    isn't a chord, and that one turns MORE than the others: a sag is kept
    whenever its chord turns no more than three quarters of what the
    regions within the percentile do at the median (test14's 0.46 on r 21
    would turn 24 degrees where its chords turn 19 at most; test8's 0.045
    on r 0.3, 64).
    rs: [(radius, sag)]. Returns that angle (0 with nothing to go by).
    """
    if not rs:
        return 0.0
    p90 = float(np.quantile([x for _, x in rs], 0.9))
    a = [_chord_turn(r, x) for r, x in rs if x <= 3.0 * p90]
    return 0.75 * float(np.median(a)) if a else 0.0


def _measure_mesh_sag(regions: List[Region], tol_fit: float, err: float = 0.0) -> Optional[float]:
    """
    How far the mesh's facets sag below the surfaces they tessellate: the
    exporter's chord tolerance, measured where nobody can doubt the surface
    - regions whose vertices sit on a cylinder, a sphere or a torus to a
    twentieth of the tolerance, over eight facets or more. (A sag above a
    tenth of the radius isn't a chord: a 0.36 mm "torus" through ten facets
    of test14 fits its vertices and sags 0.2 mm, it's the fit that's wrong.)
    The largest of them, outliers left out: past three times the 90th
    percentile an exact region has taken in a facet that isn't a chord (one
    of test14's sagged 0.46 mm where the CAD and the mesh are 0.05 apart at
    most). test8's legitimate sags run up to four times their 90th
    percentile: its exact r0.3 torus at 0.045 is left out of the
    reference (0.029) and still well within the engine's cap, twice that
    plus twice the tolerance. None with fewer than five. err: a region is
    exact within that too (the known faces of a mesh with an error of its own).
    """
    s = []
    for R in regions:
        p = R.prim
        if p.kind == SPHERE:
            r = abs(p.r0)
        elif p.kind == TORUS:
            r = abs(p.r1)
        elif p.kind == AXIAL and abs(p.slope) < 1e-3:
            r = abs(p.r0)
        else:
            continue
        if R.rms <= max(_exact_rms(p, r, tol_fit), err) and len(R.faces) >= 8 and R.sag <= 0.1 * r:
            s.append((float(R.sag), r))
    if len(s) < 5:
        return None
    a_ref = _turn_ref([(r, x) for x, r in s])
    turn_of = {}
    for x, r in s:
        turn_of[x] = min(turn_of.get(x, math.inf), _chord_turn(r, x))
    s = [x for x, _ in s]
    p90 = float(np.quantile(s, 0.9))
    # ⚠️ AN OUTLIER STANDS ALONE. test17's two big rounds, R47 r3 and R19
    # r2.5 (1,314 and 465 facets), sag 0.050 and 0.063 - OpenSCAD's fixed
    # steps, the r 21.5 wall's sides 0.048 - among forty small rounds at
    # 0.002-0.028: the 90th percentile sat at 0.022, the R19 round just
    # under three times it, and two of the window blends' spheres more or
    # less put it on either side: the reference fell to 0.023, the wall's
    # regions were refused and the part came out with 989 faces instead of
    # 657. Past three times the percentile a sag is left out only if it is
    # also half again the next one down (test14's 0.46 among sags of
    # hundredths; test8's 0.045 over 0.029).
    v = sorted(s, reverse=True)
    for k, x in enumerate(v):
        if x <= 3.0 * p90 or (k + 1 < len(v) and x <= 1.5 * v[k + 1]) or turn_of[x] <= a_ref:
            return x
    return v[-1]


def _tube_rows_uneven(R: Region, topo) -> bool:
    """
    ⚠️ A BARREL WHERE THE MESH HAS A WALL. test16's hanging hole came out a
    torus R105.7 r99 through the rows of its two end rounds at 6e-6, and
    nothing in between: a barrel standing 0.39 mm proud of the wall halfway
    down, let through by the cap a tube of r 99 may sag to (an exporter
    capping the angle chords r 99 in steps of 9 degrees). But such an
    exporter steps evenly round the tube; here two pairs of rows a degree
    apart stand at the ends of one 9-degree gap - two features, not one
    round. A torus whose vertex rows round the tube have a gap past three
    times the median of the others gets the plain cap (nor does it prove its own
    sag by its widest facets: _chord_cap).
    """
    p = R.prim
    if p.kind != TORUS:
        return False
    try:
        ix = [topo.face_index(f) for f in R.fobjs] if R.fobjs else list(R.faces)
        if any(i < 0 for i in ix):
            return False
        P = np.vstack([topo.verts[i] for i in ix]) - p.center
        h = P @ p.axis
        rho = np.linalg.norm(P - np.outer(h, p.axis), axis=1)
        a = np.arctan2(h, rho - p.r0)
        # (round the tube from the rows' mean direction: no wrap at +-pi)
        a0 = math.atan2(float(np.sin(a).mean()), float(np.cos(a).mean()))
        v = np.unique(np.round(np.angle(np.exp(1j * (a - a0))), 3))
        if len(v) < 3:
            return False
        g = np.sort(np.diff(v))
        # (against the OTHER gaps: of three rows, two gaps, the median is
        # half the big one)
        return float(g[-1]) > 3.0 * float(np.median(g[:-1]))
    except Exception:
        return False


def _region_radius(R: Region) -> Optional[float]:
    """The radius a region's facets are chords of: a sphere's, a torus'
    tube, a cylinder's, a cone's at the middle of the region, a thread
    flank's outer one (None for the rest)."""
    p = R.prim
    if p.kind == FREE and getattr(p, "helix", None) is not None:
        return float(p.helix[3])
    if p.kind == SPHERE:
        return abs(p.r0)
    if p.kind == TORUS:
        return abs(p.r1)
    if p.kind == AXIAL:
        return abs(p.r0 + p.slope * 0.5 * (R.t_lo + R.t_hi))
    return None


def _measure_mesh_turn(regions: List[Region], tol_fit: float, err: float = 0.0):
    """
    ⚠️ SOME EXPORTERS LIMIT THE ANGLE, NOT THE SAG. test16's chords turn
    about 10 degrees wherever the radius is: its exact r 1.5-3 fillets sag
    0.011, its r 6-12 rounds 0.023 - and its r 18 tori, r 15 sphere and r 18
    cylinder 0.06-0.08, against a cap of 0.059 measured on the small ones:
    all refused, the handle's end wall and the scoop's big rounds left as
    mesh. test14's exporter caps the sag instead (0.035-0.045 from r 3 to
    25), and there the cap is what stops a r21 sphere standing 0.13 over a
    flat top. So: on the exact regions of the largest radii (half the
    largest and up, outliers out as in _measure_mesh_sag) the sag per mm of
    radius, k; a region of radius rho may then sag 1.5 rho k, rho counted up
    to four times the largest radius seen (past that there's no evidence).
    On test14 that's 0.0033/mm, 0.1 at r21; on test16 0.0038/mm.
    ⚠️ AND OTHERS THE CHORD'S LENGTH. OpenSCAD's chords are 2.5-3 mm long
    whatever the radius (test17: its r 14-23 cylinders sag 0.04-0.055,
    below what its small exact regions sag at their rounded 12 degrees), and
    there the one exact big region was a cone - so cones count here too,
    and a region may also sag 1.5 times what the exact regions of a radius
    within a factor of two do.
    Returns (k or None, largest radius, [(radius, sag)]), or None with
    fewer than five exact regions.
    """
    s = []
    for R in regions:
        r = _region_radius(R)
        if r is None or r <= 0 or R.prim.kind == FREE:
            continue
        if R.rms <= max(_exact_rms(R.prim, r, tol_fit), err) and len(R.faces) >= 8 and R.sag <= 0.1 * r:
            s.append((r, float(R.sag), R.prim.kind == AXIAL and abs(R.prim.slope) >= 1e-3))
    if len(s) < 5:
        return None
    p90 = float(np.quantile([x for _, x, _ in s], 0.9))
    # (or a chord turning less than the others: see _turn_ref)
    a_ref = _turn_ref([(r, x) for r, x, _ in s])
    s = [(r, x, c) for r, x, c in s if x <= 3.0 * p90 or _chord_turn(r, x) <= a_ref]
    # (the slope k from spheres, tori and cylinders only: on test16 a cone
    # r 14 raised the largest radius, half of it left out the r 6-8 rounds
    # that measure the turn best, and k fell from 0.0038 to 0.0027)
    q = [(r, x) for r, x, c in s if not c]
    r_max = max(r for r, _ in q) if q else max(r for r, _, _ in s)
    # (and an outlier stands alone, as in _measure_mesh_sag: one 12-facet torus r 3 of test22 sagged half again what its
    # r 5 cylinders do for their radius, and a chamfer cone's facets passed for the chords of a sphere, 0.22 mm off)
    big = sorted((x / r for r, x in q if r >= 0.5 * r_max), reverse=True)
    while len(big) >= 2 and big[0] > 1.5 * big[1]:
        big.pop(0)
    k = big[0] if len(big) >= 2 else None
    return k, r_max, [(r, x) for r, x, _ in s]

