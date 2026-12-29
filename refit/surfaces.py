# 9. ANALYTIC SURFACES: parametrization, pcurves, edges
# =============================================================================
#
# ⚠️ We compute the pcurves (curves in the surface's (u,v) space) OURSELVES,
# not OCC's projector. The projector reports u in [0, 2pi): a boundary
# crossing the seam (u = 0) gets split, the wire doesn't close in parameter
# space and the face comes out invalid or, worse, as the region's
# COMPLEMENT (an 18 mm2 cap turning into a whole sphere). By sampling the
# 3D curve, projecting with our own parametrization and UNWRAPPING u and v
# along the wire, the seam no longer exists: every wire is continuous by
# construction.


from refit import *  # noqa: F401,F403
class SurfParam:
    """Explicit parametrization (identical to Geom_*Surface's)."""

    def __init__(self, prim: "Prim", ref: Optional[np.ndarray] = None, pole_axis: Optional[np.ndarray] = None):
        # ⚠️ cone with a negative semi-angle: STEP writes it as a generic
        # SURFACE_OF_REVOLUTION. The axis (and the slope's sign) is flipped
        # on a COPY: same geometry, positive semi-angle.
        if prim.kind == AXIAL and prim.slope < 0:
            prim = Prim(AXIAL, prim.center.copy(), -prim.axis, prim.r0, -prim.slope)
        self.prim = prim
        k = prim.kind
        C = np.asarray(prim.center, float)
        if k == FREE:
            ff = prim.free
            self.C, self.X, self.Y, self.Z = ff.C, ff.X, ff.Y, ff.Z
            self.periodic_u = self.periodic_v = False
            return
        if k == PLANE:
            Z = prim.axis / np.linalg.norm(prim.axis)
            X, Y = ortho_frame(Z)
        elif k == SPHERE:
            if pole_axis is None:
                pole_axis = np.array([0.0, 0.0, 1.0])
            Z = np.asarray(pole_axis, float)
            Z = Z / np.linalg.norm(Z)
            if ref is not None:
                # ⚠️ THE SEAM BEHIND THE FACE, NOT THROUGH IT. u = 0 is
                # where Geom_SphericalSurface's seam runs: with X on the
                # region's middle every sphere face sat across it. In memory
                # our own pcurves unwrap it; a STEP written without pcurves
                # has the reader project the wires again, in [0, 2pi), and a
                # cap with an island across the seam read back with wires
                # crossing (test16: a 1.6 mm2 r2 corner, the only invalid
                # face of the part). X opposite the region: the face sits
                # around u = pi, nowhere near the seam.
                X = -(np.asarray(ref, float) - float(np.asarray(ref, float) @ Z) * Z)
            else:
                X = ortho_frame(Z)[0]
            if np.linalg.norm(X) < 1e-9:
                X = ortho_frame(Z)[0]
            X = X / np.linalg.norm(X)
            Y = np.cross(Z, X)
        else:
            Z = prim.axis / np.linalg.norm(prim.axis)
            if ref is not None:
                X = np.asarray(ref, float) - float(np.asarray(ref, float) @ Z) * Z
            else:
                X = ortho_frame(Z)[0]
            if np.linalg.norm(X) < 1e-9:
                X = ortho_frame(Z)[0]
            X = X / np.linalg.norm(X)
            Y = np.cross(Z, X)
        self.C, self.X, self.Y, self.Z = C, X, Y, Z
        self.periodic_u = k != PLANE
        self.periodic_v = k == TORUS
        if k == AXIAL:
            self.alpha = math.atan(prim.slope)

    # --- 3D -> (u, v) --------------------------------------------------------
    def uv(self, P: np.ndarray):
        P = np.atleast_2d(P)
        d = P - self.C
        k = self.prim.kind
        if k == FREE:
            # (a SplineSurf's uv is a projection already)
            ff = self.prim.free
            return ff.foot(P) if isinstance(ff, FreeForm) else ff.uv(P)
        if k == PLANE:
            return d @ self.X, d @ self.Y
        t = d @ self.Z
        x, y = d @ self.X, d @ self.Y
        if k == SPHERE:
            r = np.maximum(np.linalg.norm(d, axis=1), 1e-300)
            return np.arctan2(y, x), np.arcsin(np.clip(t / r, -1.0, 1.0))
        u = np.arctan2(y, x)
        if k == TORUS:
            rho = np.hypot(x, y)
            return u, np.arctan2(t, rho - self.prim.r0)
        if abs(self.prim.slope) < 1e-12:
            return u, t
        return u, t / math.cos(self.alpha)

    # --- (u, v) -> 3D --------------------------------------------------------
    def point(self, u, v):
        u = np.atleast_1d(np.asarray(u, float))
        v = np.atleast_1d(np.asarray(v, float))
        k = self.prim.kind
        if k == FREE:
            return self.prim.free.point(u, v)
        cu, su = np.cos(u)[:, None], np.sin(u)[:, None]
        radial = cu * self.X + su * self.Y
        if k == PLANE:
            return self.C + u[:, None] * self.X + v[:, None] * self.Y
        if k == SPHERE:
            r = self.prim.r0
            return self.C + r * np.cos(v)[:, None] * radial + r * np.sin(v)[:, None] * self.Z
        if k == TORUS:
            R, r = self.prim.r0, self.prim.r1
            return self.C + (R + r * np.cos(v))[:, None] * radial + r * np.sin(v)[:, None] * self.Z
        if abs(self.prim.slope) < 1e-12:
            return self.C + self.prim.r0 * radial + v[:, None] * self.Z
        sa, ca = math.sin(self.alpha), math.cos(self.alpha)
        return self.C + (self.prim.r0 + v * sa)[:, None] * radial + (v * ca)[:, None] * self.Z

    def geom(self):
        k = self.prim.kind
        if k == FREE:
            return self.prim.free.geom()
        ax3 = gp_Ax3(_mk_pnt(self.C), _mk_dir(self.Z), _mk_dir(self.X))
        if k == PLANE:
            return Geom_Plane(ax3)
        if k == SPHERE:
            return Geom_SphericalSurface(ax3, float(self.prim.r0))
        if k == TORUS:
            return Geom_ToroidalSurface(ax3, float(self.prim.r0), float(self.prim.r1))
        if abs(self.prim.slope) < 1e-12:
            return Geom_CylindricalSurface(ax3, float(self.prim.r0))
        return Geom_ConicalSurface(ax3, float(self.alpha), float(self.prim.r0))

    def iso_u_curve(self, u: float):
        """3D curve at constant u (generatrix or meridian): (Geom_Curve, param==v)."""
        k = self.prim.kind
        if k == FREE:
            return None
        radial = math.cos(u) * self.X + math.sin(u) * self.Y
        if k == AXIAL:
            if abs(self.prim.slope) < 1e-12:
                return Geom_Line(_mk_pnt(self.C + self.prim.r0 * radial), _mk_dir(self.Z))
            sa, ca = math.sin(self.alpha), math.cos(self.alpha)
            return Geom_Line(_mk_pnt(self.C + self.prim.r0 * radial), _mk_dir(sa * radial + ca * self.Z))
        if k == TORUS:
            c = self.C + self.prim.r0 * radial
            ax2 = gp_Ax2(_mk_pnt(c), _mk_dir(np.cross(radial, self.Z)), _mk_dir(radial))
            return Geom_Circle(ax2, float(self.prim.r1))
        if k == SPHERE:
            ax2 = gp_Ax2(_mk_pnt(self.C), _mk_dir(np.cross(radial, self.Z)), _mk_dir(radial))
            return Geom_Circle(ax2, float(self.prim.r0))
        return None


class CGeom(_Curve):
    """
    GENERIC intersection curve (a GeomAPI_IntSS B-spline) wrapped with the
    same interface as the analytic curves: needed for the boundary between
    two fillets at different angles, or between a fillet and a round
    chamfer, where the intersection is neither a line nor a circle.
    Without this the boundary stayed the mesh's staircase between two
    smooth faces.
    """

    period = None

    def __init__(self, curve):
        self.c = curve
        self._proj = _m("GeomAPI").GeomAPI_ProjectPointOnCurve
        self._grid = None

    # ⚠️ PROJECTED IN A WINDOW, NOT ALONG THE WHOLE CURVE. A generic
    # intersection against a whole surface comes back as long B-splines
    # with hundreds of poles (test16: a free-form face against a torus and
    # two cylinders, nine branches each), and projecting a point on all of
    # it took ten seconds a call - 384 s of one region, rejected in the
    # end. The curve is sampled once; each point is projected only between
    # the samples either side of its nearest chord, which finds the same
    # foot (the orthogonal one, as before) at a fraction of the cost.
    def _window(self, p):
        if self._grid is None:
            try:
                a, b = float(self.c.FirstParameter()), float(self.c.LastParameter())
                ok = math.isfinite(a) and math.isfinite(b) and b > a
            except Exception:
                ok = False
            if ok:
                n = 256
                try:
                    n = int(min(20000, max(256, 8 * self.c.NbPoles())))
                except Exception:
                    pass
                ts = np.linspace(a, b, n)
                self._grid = (ts, self.point(ts))
            else:
                self._grid = False
        if self._grid is False:
            return None
        ts, S = self._grid
        A, B = S[:-1], S[1:]
        AB = B - A
        L2 = np.maximum(np.einsum("ij,ij->i", AB, AB), 1e-30)
        u = np.clip(np.einsum("ij,ij->i", p - A, AB) / L2, 0.0, 1.0)
        d = np.linalg.norm(A + u[:, None] * AB - p, axis=1)
        k = int(np.argmin(d))
        return ts[max(k - 1, 0)], ts[min(k + 2, len(ts) - 1)]

    def _foot(self, p):
        w = self._window(p)
        if w is not None:
            pr = self._proj(_mk_pnt(p), self.c, float(w[0]), float(w[1]))
            if pr.NbPoints() > 0:
                return pr
        return self._proj(_mk_pnt(p), self.c)

    def param(self, P):
        out = []
        for p in np.atleast_2d(P):
            pr = self._foot(p)
            out.append(float(pr.LowerDistanceParameter()) if pr.NbPoints() > 0 else float("nan"))
        return np.array(out)

    def point(self, t):
        out = []
        for x in np.atleast_1d(t):
            q = self.c.Value(float(x))
            out.append((q.X(), q.Y(), q.Z()))
        return np.array(out, dtype=float).reshape(-1, 3)

    def dist(self, P):
        out = []
        for p in np.atleast_2d(P):
            pr = self._foot(p)
            out.append(float(pr.LowerDistance()) if pr.NbPoints() > 0 else float("inf"))
        return np.array(out)

    def to_geom(self):
        return self.c

    def label(self):
        return "intersection"


def intersection_curves(surf_a, surf_b, tol: float) -> List[_Curve]:
    """Intersection curves between two Geom_Surface (GeomAPI_IntSS)."""
    out: List[_Curve] = []
    try:
        ss = _m("GeomAPI").GeomAPI_IntSS(surf_a, surf_b, float(tol))
        if ss.IsDone():
            for i in range(1, ss.NbLines() + 1):
                c = ss.Line(i)
                if c is not None and not c.IsNull() if hasattr(c, "IsNull") else c is not None:
                    out.append(CGeom(_keep(c)))
    except Exception as e:
        Log.debug(f"IntSS: {e}")
    return out


def _unwrap_to(vals: np.ndarray, start: float, period: float) -> np.ndarray:
    """Unwraps a periodic sequence so the first value is close to start."""
    out = np.unwrap(vals, period=period)
    k = round((start - out[0]) / period)
    return out + k * period


def curve_points(curve, t0: float, t1: float, n: int) -> np.ndarray:
    ts = np.linspace(t0, t1, n)
    return np.array([[curve.Value(t).X(), curve.Value(t).Y(), curve.Value(t).Z()] for t in ts]), ts


def make_pcurve(sp: SurfParam, curve, t0: float, t1: float, traverse_fwd: bool, u_prev: Optional[float], v_prev: Optional[float], n: int = 25):
    """
    Pcurve of the edge (3D curve `curve` between t0 and t1) on surface sp.
    Returns (Geom2d_Curve, (u_end, v_end) in the direction of travel, deviation).
    u_prev/v_prev = end of the previous edge in the wire: the pcurve is
    unwrapped to start from there.

    ⚠️ THE DEVIATION BECOMES THE EDGE'S TOLERANCE, so it must be the
    geometry's, not the interpolation's. 25 samples leave a spline error
    of ~1e-5 x radius on a circle that isn't an iso-line of the surface (a
    cap's boundary on a sphere, anything on a B-spline): on a 10 mm arc
    that's 1e-4 of tolerance invented by the sampling. The samples are
    doubled while the error BETWEEN them exceeds the one AT them (at the
    samples the pcurve is exact, what's left there is the true distance
    curve-surface - the sag of a chord, which more samples can't remove).
    """
    # ⚠️ AND A SPLINE THROUGH 60 VERTICES IS NOT A CIRCLE: its shape
    # changes at every knot, and 97 samples on a 64-pole rail of test13's
    # rolling-ball fillet left 1.4e-2 of interpolation error, refused as
    # "pcurve off". The samples start from three per pole.
    try:
        n = max(n, min(3 * int(curve.NbPoles()) + 1, 400))
    except Exception:
        pass
    out = None
    for nn in (n, 2 * n - 1, 4 * n - 3):
        out = _make_pcurve_n(sp, curve, t0, t1, traverse_fwd, u_prev, v_prev, nn)
        c2d, _, dev, node_dev = out
        if c2d is None or dev <= max(1.5 * node_dev, 1e-7):
            break
    return out[0], out[1], out[2]


def _make_pcurve_n(sp: SurfParam, curve, t0: float, t1: float, traverse_fwd: bool, u_prev: Optional[float], v_prev: Optional[float], n: int):
    P, ts = curve_points(curve, t0, t1, n)
    u, v = sp.uv(P)
    # ⚠️ A CONE'S APEX HAS NO u: arctan2 of the fit's noise, anywhere in
    # [-pi, pi]. An edge ending there (a ruling of a cone tip) gets the u of
    # its own neighbouring sample - a ruling has one u all along - instead
    # of a jump that unwrapped the wire by a whole turn (test10: a 32-facet
    # tip converted or not depending on a micron of the apex)
    pk_ = getattr(sp, "prim", None)  # (snap_arcs' _ArcSurf has none)
    if pk_ is not None and pk_.kind == FREE and isinstance(pk_.free, SplineSurf):
        u, v = pk_.free.uv_along(P, u, v)
    if pk_ is not None and pk_.kind == AXIAL and abs(pk_.slope) >= 1e-12 and len(u) > 2:
        d_ = P - sp.C
        rho_ = np.linalg.norm(d_ - np.outer(d_ @ sp.Z, sp.Z), axis=1)
        tip = rho_ <= max(1e-9, 1e-4 * float(rho_.max()))
        if tip.any() and not tip.all():
            idx = np.nonzero(~tip)[0]
            for i in np.nonzero(tip)[0]:
                u[i] = u[idx[int(np.argmin(np.abs(idx - i)))]]
    if not traverse_fwd:
        u, v = u[::-1], v[::-1]
    if sp.periodic_u:
        u = _unwrap_to(u, u_prev if u_prev is not None else float(u[0]), 2 * math.pi)
    if sp.periodic_v:
        v = _unwrap_to(v, v_prev if v_prev is not None else float(v[0]), 2 * math.pi)
    u_end, v_end = float(u[-1]), float(v[-1])
    if not traverse_fwd:
        u, v = u[::-1], v[::-1]
    # the true curve-surface distance, at the nodes (the projections)
    node_dev = float(np.linalg.norm(P - sp.point(u, v), axis=1).max())
    # a line in (u,v) and linear in t?  -> degree-1 B-spline (exact)
    lin_u = u[0] + (u[-1] - u[0]) * (ts - t0) / max(t1 - t0, 1e-300)
    lin_v = v[0] + (v[-1] - v[0]) * (ts - t0) / max(t1 - t0, 1e-300)
    if float(np.abs(lin_u - u).max()) < 1e-9 and float(np.abs(lin_v - v).max()) < 1e-9:
        poles = TColgp_Array1OfPnt2d(1, 2)
        poles.SetValue(1, gp_Pnt2d(float(u[0]), float(v[0])))
        poles.SetValue(2, gp_Pnt2d(float(u[-1]), float(v[-1])))
        knots = TColStd_Array1OfReal(1, 2)
        knots.SetValue(1, float(t0))
        knots.SetValue(2, float(t1))
        mults = TColStd_Array1OfInteger(1, 2)
        mults.SetValue(1, 2)
        mults.SetValue(2, 2)
        c2d = Geom2d_BSplineCurve(poles, knots, mults, 1)
    else:
        pts = TColgp_HArray1OfPnt2d(1, n)
        prm = TColStd_HArray1OfReal(1, n)
        for i in range(n):
            pts.SetValue(i + 1, gp_Pnt2d(float(u[i]), float(v[i])))
            prm.SetValue(i + 1, float(ts[i]))
        it = _Geom2dAPI.Geom2dAPI_Interpolate(pts, prm, False, 1e-12)
        it.Perform()
        if not it.IsDone():
            return None, (u_end, v_end), math.inf, 0.0
        c2d = it.Curve()
    # "same parameter" deviation: |C3d(t) - S(pcurve(t))| over a dense sample
    tt = np.linspace(t0, t1, 2 * n + 1)
    Q = np.array([[curve.Value(t).X(), curve.Value(t).Y(), curve.Value(t).Z()] for t in tt])
    uu = np.array([c2d.Value(t).X() for t in tt])
    vv = np.array([c2d.Value(t).Y() for t in tt])
    dev = float(np.linalg.norm(Q - sp.point(uu, vv), axis=1).max())
    return c2d, (u_end, v_end), dev, node_dev


def edge_curve(edge):
    """(Geom_Curve, t0, t1) of the edge, with the location applied."""
    e = td_Edge(edge)
    loc = TopLoc_Location()
    c = bt_Curve(e, loc, 0.0, 0.0)
    t0, t1 = bt_Range(e)
    if c is None:
        return None, t0, t1
    if not loc.IsIdentity():
        c = c.Transformed(loc.Transformation())
    return c, float(t0), float(t1)


def edge_endpoints(edge) -> Tuple[np.ndarray, np.ndarray]:
    e = td_Edge(edge)
    return vpos(te_FirstVertex(e)), vpos(te_LastVertex(e))


def edge_is_analytic(edge) -> bool:
    try:
        return BRepAdaptor_Curve(td_Edge(edge)).GetType() in (GeomAbs_Line, GeomAbs_Circle, GeomAbs_Ellipse)
    except Exception:
        return False


def _pin_ends(g, t1: float, t2: float, V1, V2):
    """
    ⚠️ AN INTERSECTION CURVE MUST END ON ITS VERTICES, NOT NEAR THEM. The
    vertices come from the mesh, and the exact intersection of the two new
    surfaces passes next to them, not through them: 0.7-3.7 microns on
    test13's torus-torus edges. In memory the vertex tolerance covers it,
    but STEP carries no tolerances: reading the file back, OpenCascade
    closed the gap on ONE of the two faces with a "lacking" micro-edge,
    and the part came back with two free edges. The curve between the
    two parameters is made a B-spline whose end poles ARE the vertices
    (clamped: the ends are the poles), so the pcurves computed from it
    end there too. The change fades within the first and last span and
    is no bigger than the gap. Returns (curve, t1, t2).
    """
    try:
        GC = _m("GeomConvert").GeomConvert
        tc = _m("Geom").Geom_TrimmedCurve(g, float(t1), float(t2))
        bs = _st(GC, "CurveToBSplineCurve")(tc)
        p1, p2 = bt_Pnt(V1), bt_Pnt(V2)
        a, b = bs.FirstParameter(), bs.LastParameter()
        gap = max(bs.Value(a).Distance(p1), bs.Value(b).Distance(p2))
        if gap <= 1e-9 or gap > 0.2 * bs.Value(a).Distance(bs.Value(b)) or bs.NbPoles() < 4:
            return g, t1, t2
        bs.SetPole(1, p1)
        bs.SetPole(bs.NbPoles(), p2)
        return _keep(bs), float(a), float(b)
    except Exception as ex:
        Log.debug(f"pinning the intersection curve's ends failed: {ex}")
        return g, t1, t2


def make_edge_on_curve(cv: "_Curve", V1, V2, P1: np.ndarray, P2: np.ndarray, Pmid: Optional[np.ndarray], closed: bool, Pnext: Optional[np.ndarray] = None):
    """
    Analytic edge between two EXISTING vertices (shared with the
    neighbors). For a circle/ellipse the right arc is the one passing
    through the chain's midpoint vertex (Pmid). Returns (edge, fwd): fwd =
    True if the FORWARD edge follows the chain's direction of travel
    (from V1). For a CLOSED chain the direction is read from the second
    vertex (Pnext).
    """
    g = _keep(cv.to_geom())
    if closed:
        t0 = float(cv.param(P1[None, :])[0])
        me = _keep(BRepBuilderAPI_MakeEdge(g, V1, V1, t0, t0 + cv.period))
        fwd = True
        if Pnext is not None:
            dt = (float(cv.param(Pnext[None, :])[0]) - t0) % cv.period
            fwd = dt < 0.5 * cv.period
        return (me.Edge() if me.IsDone() else None), fwd
    t1 = float(cv.param(P1[None, :])[0])
    t2 = float(cv.param(P2[None, :])[0])
    if cv.period:
        while t2 <= t1:
            t2 += cv.period
        if Pmid is not None:
            tm = float(cv.param(Pmid[None, :])[0])
            while tm < t1:
                tm += cv.period
            if tm > t2:  # the short arc doesn't pass through Pmid
                t1, t2 = t2 - cv.period, t1
                V1, V2 = V2, V1
                fwd_is_v1 = False
            else:
                fwd_is_v1 = True
        else:
            if t2 - t1 > math.pi:  # prefer the short arc
                t1, t2 = t2 - cv.period, t1
                V1, V2 = V2, V1
                fwd_is_v1 = False
            else:
                fwd_is_v1 = True
    else:
        if t2 < t1:
            t1, t2 = t2, t1
            V1, V2 = V2, V1
            fwd_is_v1 = False
        else:
            fwd_is_v1 = True
    if t2 - t1 < 1e-12:
        return None, fwd_is_v1
    if isinstance(cv, CGeom):
        g, t1, t2 = _pin_ends(g, t1, t2, V1, V2)
    me = _keep(BRepBuilderAPI_MakeEdge(g, V1, V2, t1, t2))
    if not me.IsDone():
        return None, fwd_is_v1
    return me.Edge(), fwd_is_v1


def tangent_gap(cv: "_Curve", edge, P_v: np.ndarray, cos_tan: float = math.cos(math.radians(5.0))) -> float:
    """
    Tolerance a new edge on curve cv needs at vertex P_v because of the
    other edge `edge` that leaves the same vertex nearly TANGENT to it.

    ⚠️ TANGENT JUNCTIONS. A straight boundary running into a corner fillet
    meets the fillet's arc tangentially (G1). The vertex sits gap = 3e-5
    off the fitted arc (the fit's noise, well inside the vertex tolerance),
    but because the two curves are tangent that small gap turns into a real
    crossing sqrt(2 R gap) away along the edges - 13 microns on test5's R3
    corners, far outside the vertex. BRepCheck calls it SelfIntersectingWire
    and the region fell back to a polygonal boundary. Over that stretch the
    two edges are the same curve to within the gap: the edge's tolerance
    has to say so, as any CAD does at a G1 junction. Returns 0 when the
    junction isn't tangent (a real corner: nothing to cover).
    """
    try:
        curve, t0, t1 = edge_curve(edge)
        if curve is None:
            return 0.0
        L = edge_length(edge)
        if L <= 1e-12:
            return 0.0
        q0, q1 = curve.Value(t0), curve.Value(t1)
        d0 = float(np.linalg.norm(np.array([q0.X(), q0.Y(), q0.Z()]) - P_v))
        d1 = float(np.linalg.norm(np.array([q1.X(), q1.Y(), q1.Z()]) - P_v))
        t_end, t_in = (t0, t0 + 0.05 * (t1 - t0)) if d0 <= d1 else (t1, t1 - 0.05 * (t1 - t0))
        qa, qb = curve.Value(t_end), curve.Value(t_in)
        d_other = np.array([qb.X() - qa.X(), qb.Y() - qa.Y(), qb.Z() - qa.Z()])
        tc = float(np.asarray(cv.param(P_v[None, :]), float)[0])
        h = 1e-6 * max(1.0, abs(tc))
        d_new = cv.point(np.array([tc + h]))[0] - cv.point(np.array([tc - h]))[0]
        nd, no = float(np.linalg.norm(d_new)), float(np.linalg.norm(d_other))
        if nd < 1e-300 or no < 1e-300 or abs(float(d_new @ d_other)) / (nd * no) < cos_tan:
            return 0.0
        return float(np.abs(cv.dist(P_v[None, :]))[0]) + float(bt_Tolerance(td_Edge(edge)))
    except Exception:
        return 0.0


def tri_flux(faces, defl: float) -> float:
    """
    Enclosed-volume contribution of the faces, (1/3) * integral of x.n, summed
    over a triangulation of each face (normals as the face is oriented).
    NaN if a face can't be triangulated.

    ⚠️ WHY NOT BRepGProp. Its analytic volume is fine on a whole solid made
    of simple faces, but on the faces this engine builds - trimmed by
    interpolated B-spline pcurves - its CHANGE is off by 20-100 times the
    geometric one: a R17.7 cap swapped for its 25 facets (area identical to
    the fourth digit, vertices at 2e-7) "moved" the volume by 5.4e-3 mm3
    where the triangulated integral says 4e-5; an R2 cap, 1.7e-2 against
    8e-4. The volume check was rejecting correct conversions (on test6, on
    test8's thirty R0.3 fillets, on test9's lettering) and the last
    attempt's "orientation" message hid it. BRepMesh shares each edge's
    discretization between its two faces, so the triangulated shell is
    watertight and the difference before/after is the real one.
    """
    tot = 0.0
    for f in faces:
        f = td_Face(f)
        try:
            _BRepMesh.BRepMesh_IncrementalMesh(f, float(defl), False, 0.3, False)
            loc = TopLoc_Location()
            tri = bt_Triangulation(f, loc)
        except Exception:
            return float("nan")
        if tri is None or tri.NbTriangles() == 0:
            return float("nan")
        tr = loc.Transformation()
        ident = loc.IsIdentity()
        N = np.empty((tri.NbNodes(), 3))
        for k in range(1, tri.NbNodes() + 1):
            q = tri.Node(k)
            if not ident:
                q = q.Transformed(tr)
            N[k - 1] = (q.X(), q.Y(), q.Z())
        T = np.array([tri.Triangle(k).Get() for k in range(1, tri.NbTriangles() + 1)], dtype=int) - 1
        if f.Orientation() == TopAbs_REVERSED:
            T = T[:, [0, 2, 1]]
        A, B, C = N[T[:, 0]], N[T[:, 1]], N[T[:, 2]]
        tot += float(np.einsum("ij,ij->i", A + B + C, np.cross(B - A, C - A)).sum()) / 18.0
    return tot


def composed_edge_orientations(face, edge) -> List:
    """
    Edge orientations in the face, COMPOSED with the wire's and the face's
    (TopExp_Explorer only returns the one stored in the wire). In a
    consistent shell, every edge is FORWARD in one face and REVERSED in the
    other, in composed terms.
    """
    out = []
    f_rev = face.Orientation() == TopAbs_REVERSED
    it_w = _TopoDS.TopoDS_Iterator(face, False, True)
    while it_w.More():
        w = it_w.Value()
        w_rev = w.Orientation() == TopAbs_REVERSED
        it_e = _TopoDS.TopoDS_Iterator(w, False, True)
        while it_e.More():
            ed = it_e.Value()
            if ed.IsSame(edge):
                e_rev = ed.Orientation() == TopAbs_REVERSED
                out.append(TopAbs_REVERSED if (f_rev ^ w_rev ^ e_rev) else TopAbs_FORWARD)
            it_e.Next()
        it_w.Next()
    return out


def grow_vertex_tolerance(V, dist: float) -> None:
    cur = float(bt_Tolerance(td_Vertex(V)))
    need = 1.2 * dist + 1e-7
    if need > cur:
        BRep_Builder().UpdateVertex(td_Vertex(V), need)

