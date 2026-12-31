# 6. ANALYTIC CURVES and surface-surface intersections
# =============================================================================
from refit import *  # noqa: F401,F403
class _Curve:
    period = None

    def param(self, P: np.ndarray) -> np.ndarray:  # pragma: no cover
        raise NotImplementedError

    def point(self, t: np.ndarray) -> np.ndarray:  # pragma: no cover
        raise NotImplementedError

    def dist(self, P: np.ndarray) -> np.ndarray:
        return np.linalg.norm(P - self.point(self.param(P)), axis=1)

    def to_geom(self):  # pragma: no cover
        raise NotImplementedError


@dataclass
class CLine(_Curve):
    p: np.ndarray
    d: np.ndarray

    def param(self, P):
        return np.atleast_1d((np.atleast_2d(P) - self.p) @ self.d)

    def point(self, t):
        t = np.atleast_1d(t)
        return self.p + np.outer(t, self.d)

    def to_geom(self):
        return Geom_Line(_mk_pnt(self.p), _mk_dir(self.d))

    def label(self):
        return "line"


@dataclass
class CCircle(_Curve):
    c: np.ndarray
    n: np.ndarray
    u: np.ndarray
    v: np.ndarray
    r: float
    period = 2.0 * math.pi

    def param(self, P):
        d = np.atleast_2d(P) - self.c
        return np.arctan2(d @ self.v, d @ self.u)

    def point(self, t):
        t = np.atleast_1d(t)
        return self.c + self.r * (np.cos(t)[:, None] * self.u + np.sin(t)[:, None] * self.v)

    def to_geom(self):
        ax2 = gp_Ax2(_mk_pnt(self.c), _mk_dir(self.n), _mk_dir(self.u))
        return Geom_Circle(ax2, float(self.r))

    def label(self):
        return f"circle r={self.r:.4f}"


@dataclass
class CEllipse(_Curve):
    c: np.ndarray
    n: np.ndarray
    u: np.ndarray  # MAJOR axis
    v: np.ndarray  # minor axis
    a: float
    b: float
    period = 2.0 * math.pi

    def param(self, P):
        d = np.atleast_2d(P) - self.c
        return np.arctan2((d @ self.v) / max(self.b, 1e-12), (d @ self.u) / max(self.a, 1e-12))

    def point(self, t):
        t = np.atleast_1d(t)
        return self.c + (self.a * np.cos(t))[:, None] * self.u + (self.b * np.sin(t))[:, None] * self.v

    def to_geom(self):
        ax2 = gp_Ax2(_mk_pnt(self.c), _mk_dir(self.n), _mk_dir(self.u))
        return Geom_Ellipse(ax2, float(self.a), float(self.b))

    def label(self):
        return f"ellipse {self.a:.4f}x{self.b:.4f}"


@dataclass
class CHyperbola(_Curve):
    """
    Hyperbola branch, parametrized like Geom_Hyperbola:
        P(t) = c + a*cosh(t)*u + b*sinh(t)*v
    `u` points toward the VERTEX of the represented branch (the other
    branch is the same curve with u flipped in sign). Not periodic.
    """

    c: np.ndarray
    n: np.ndarray
    u: np.ndarray  # transverse axis, toward the vertex
    v: np.ndarray  # conjugate axis
    a: float
    b: float
    period = None

    def param(self, P):
        P = np.atleast_2d(P)
        d = P - self.c
        t = np.arcsinh((d @ self.v) / max(self.b, 1e-12))
        # ⚠️ the closest point is NOT the one with the same ordinate: on a
        # steep branch the difference is tens of microns, i.e. more than
        # the tolerance the curve is judged by. Three Newton steps on
        # (P - S(t)) . S'(t) = 0 are enough and cost nothing.
        for _ in range(3):
            ch, sh = np.cosh(t), np.sinh(t)
            S = self.c + (self.a * ch)[:, None] * self.u + (self.b * sh)[:, None] * self.v
            T = (self.a * sh)[:, None] * self.u + (self.b * ch)[:, None] * self.v
            T2 = (self.a * ch)[:, None] * self.u + (self.b * sh)[:, None] * self.v
            W = P - S
            f = np.einsum("ij,ij->i", W, T)
            fp = np.einsum("ij,ij->i", W, T2) - np.einsum("ij,ij->i", T, T)
            step = np.where(np.abs(fp) > 1e-30, f / fp, 0.0)
            t = t - np.clip(step, -1.0, 1.0)
        return t

    def point(self, t):
        t = np.atleast_1d(np.asarray(t, float))
        return self.c + (self.a * np.cosh(t))[:, None] * self.u + (self.b * np.sinh(t))[:, None] * self.v

    def to_geom(self):
        ax2 = gp_Ax2(_mk_pnt(self.c), _mk_dir(self.n), _mk_dir(self.u))
        return Geom_Hyperbola(ax2, float(self.a), float(self.b))

    def label(self):
        return f"hyperbola {self.a:.4f}x{self.b:.4f}"


def _hyperbola(c, n, u, a: float, b: float) -> Optional[CHyperbola]:
    n = np.asarray(n, float)
    nn = np.linalg.norm(n)
    if nn < 1e-12 or not (a > 0.0 and b > 0.0):
        return None
    n = n / nn
    u = np.asarray(u, float)
    u = u - float(u @ n) * n
    nu = np.linalg.norm(u)
    if nu < 1e-12:
        return None
    u = u / nu
    return CHyperbola(np.asarray(c, float), n, u, np.cross(n, u), float(a), float(b))


def _circle(c, n, r) -> CCircle:
    n = n / np.linalg.norm(n)
    u, v = ortho_frame(n)
    return CCircle(np.asarray(c, float), n, u, np.cross(n, u), float(r))


def _ellipse(c, n, u, a: float, b: float) -> Optional[CEllipse]:
    """
    ⚠️ Orthonormalization is MANDATORY before building the ellipse.
    Geom_Ellipse requires the major axis >= minor and derives Y = Z x X: if
    the minor unit vector passed here were the opposite one, the Python
    parameter and OCC's would have opposite signs and the trim would take
    the wrong arc.
    """
    n = np.asarray(n, float)
    nn = np.linalg.norm(n)
    u = np.asarray(u, float) - 0.0
    if nn < 1e-12:
        return None
    n = n / nn
    u = u - float(u @ n) * n
    nu = np.linalg.norm(u)
    if nu < 1e-12:
        return None
    u = u / nu
    if b > a:
        a, b = b, a
        u = np.cross(n, u)
    return CEllipse(np.asarray(c, float), n, u, np.cross(n, u), float(a), float(b))


# --- 5C.6a  the cone: planar sections and coaxial circles ---------------------
# ⚠️ THE CONE USED TO BE THE BLACK HOLE OF INTERSECTIONS. Until now the only
# section computed was cone x plane ORTHOGONAL to the axis (a circle). But
# a countersink or a conical chamfer almost always borders something else:
# the counterbore it flares from (coaxial cylinder), the fillet that
# closes it off (coaxial torus), a slot's wall cutting across it (plane
# PARALLEL to the axis -> hyperbola), a tilted face (oblique plane ->
# ellipse). Without these curves the boundary stayed the mesh's polyline,
# and when the "circle through the vertices" fallback invented a circle
# outside the cone, the face came out SelfIntersectingWire and the
# countersink went back to being tessellated.


def _cone_frame(cone: "Prim"):
    """(apex, axis oriented toward the opening, semi-angle) of the cone."""
    a = cone.axis / np.linalg.norm(cone.axis)
    sg = 1.0 if cone.slope > 0 else -1.0
    a = sg * a
    s = abs(cone.slope)
    apex = cone.center - sg * (cone.r0 / s) * a
    return apex, a, math.atan(s)


def _cone_plane_curves(cone: "Prim", plane: "Prim", tol: float) -> List["_Curve"]:
    """
    Section of a cone with an arbitrary plane: circle, ellipse or
    hyperbola. In the plane, with the origin at the apex's projection and
    x along the axis's projection, the conic is
        (sin^2(psi) - cos^2(alpha)) x^2 - cos^2(alpha) y^2
        + 2 D cos(psi) sin(psi) x + D^2 (cos^2(psi) - cos^2(alpha)) = 0
    with psi = angle between the plane's normal and the axis, D =
    apex-to-plane distance. The sign of (sin^2(psi) - cos^2(alpha))
    decides: <0 ellipse, >0 hyperbola, ~0 parabola (skipped: a
    measure-zero case, stays the polyline).
    """
    apex, a, alpha = _cone_frame(cone)
    n = plane.axis / np.linalg.norm(plane.axis)
    D = float((plane.center - apex) @ n)
    if n @ a < 0.0:
        n, D = -n, -D
    if abs(D) <= max(10.0 * tol, 1e-9):
        return []  # plane through the apex: degenerate
    cps = float(n @ a)
    # ⚠️ x runs along the AXIS'S PROJECTION ONTO THE PLANE (a - cos(psi) n),
    # not along the normal's projection onto the axis's orthogonal plane
    # (n - cos(psi) a): that one isn't even in the plane. With it every
    # oblique section came out wrong - the ellipse 5 mm off the cone, the
    # hyperbola 1.6 mm - and the plane parallel to the axis (psi = 90,
    # the countersink cut by a slot's wall) gave no curve at all.
    W = a - cps * n
    sps = float(np.linalg.norm(W))
    ca, sa = math.cos(alpha), math.sin(alpha)
    out: List[_Curve] = []
    P0 = apex + D * n  # apex's foot on the plane
    if sps < 1e-9:  # ORTHOGONAL plane -> circle
        r = abs(D) * sa / ca
        if r > 10.0 * tol:
            out.append(_circle(P0, n, r))
        return out
    E1 = W / sps
    A2 = sps * sps - ca * ca
    if abs(A2) < 1e-6:
        return []  # parabola
    x0 = -D * cps * sps / A2
    C = P0 + x0 * E1
    if A2 < 0.0:  # ELLIPSE
        if D <= 0.0:
            return out  # it lies on the VIRTUAL nappe (radius < 0)
        ax = abs(D) * ca * sa / abs(A2)
        ay = abs(D) * sa / math.sqrt(-A2)
        # ⚠️ THE ELLIPSE THAT IS A CIRCLE. A plane orthogonal to the axis
        # but for a 1e-7 tilt of the fit gives axes equal to the micron
        # and a major axis pointing anywhere: a closed edge on it starts
        # at that arbitrary point, not at the boundary's vertex (test10: a
        # 360-degree countersink rejected at tolerance 1.3e-2). What can't
        # be told from a circle is a circle.
        if abs(ax - ay) <= 0.01 * tol and min(ax, ay) > 10.0 * tol:
            out.append(_circle(C, n, 0.5 * (ax + ay)))
            return out
        if min(ax, ay) > 10.0 * tol:
            el = _ellipse(C, n, E1, ax, ay)
            if el is not None:
                out.append(el)
        return out
    # HYPERBOLA: two branches, one per nappe. Both are emitted and the
    # residual on the vertices decides (the wrong branch sits on the other
    # nappe, far away).
    ax = abs(D) * ca * sa / A2
    ay = abs(D) * sa / math.sqrt(A2)
    if min(ax, ay) <= 10.0 * tol:
        return out
    for sgn in (+1.0, -1.0):
        hy = _hyperbola(C, n, sgn * E1, ax, ay)
        if hy is None:
            continue
        # keeps only the branch on the cone's REAL nappe (the one with radii > 0)
        vtx = hy.point(np.array([0.0]))[0]
        if float((vtx - apex) @ a) > 0.0:
            out.append(hy)
    return out


def _coax_t(pa: "Prim", pb: "Prim", tol: float):
    """If pb is coaxial with pa: (t of pb's center on pa's axis, axes' sign)."""
    a = pa.axis / np.linalg.norm(pa.axis)
    if pb.kind == SPHERE:
        d = pb.center - pa.center
        t = float(d @ a)
        if float(np.linalg.norm(d - t * a)) > max(tol, 1e-6):
            return None
        return t, 1.0
    b = pb.axis / np.linalg.norm(pb.axis)
    cs = float(a @ b)
    if abs(cs) < 1.0 - 1e-6:
        return None
    d = pb.center - pa.center
    t = float(d @ a)
    if float(np.linalg.norm(d - t * a)) > max(tol, 1e-6):
        return None
    return t, (1.0 if cs > 0 else -1.0)


def _cone_coax_circles(cone: "Prim", other: "Prim", tol: float) -> List["_Curve"]:
    """
    Cone x COAXIAL surface of revolution -> circles, at the points where the
    two radius(t) profiles meet. Covers countersink-hole, chamfer-chamfer,
    chamfer-fillet and chamfer-cap, which are everyday cases on a turned or
    drilled part.
    """
    co = _coax_t(cone, other, tol)
    if co is None:
        return []
    tc, sg = co
    a = cone.axis / np.linalg.norm(cone.axis)
    s, r0 = cone.slope, cone.r0  # radius(t) = r0 + s*t
    roots: List[float] = []
    if other.kind == AXIAL:
        s2 = other.slope * sg
        b0 = other.r0 - s2 * tc  # radius(t) = b0 + s2*t
        den = s - s2
        if abs(den) < 1e-9:
            return []  # parallel profiles
        roots.append((b0 - r0) / den)
    elif other.kind in (SPHERE, TORUS):
        # (K + s t)^2 + (t - tc)^2 = rr^2   with K = r0 - Rmajor, rr = radius
        K = r0 if other.kind == SPHERE else r0 - other.r0
        rr = other.r0 if other.kind == SPHERE else other.r1
        qa = s * s + 1.0
        qb = 2.0 * (K * s - tc)
        qc = K * K + tc * tc - rr * rr
        disc = qb * qb - 4.0 * qa * qc
        if disc < 0.0:
            if disc < -(4.0 * qa * max(tol, 1e-9) * rr):
                return []
            disc = 0.0  # tangency
        sq = math.sqrt(disc)
        roots.append((-qb + sq) / (2.0 * qa))
        if sq > 1e-12:
            roots.append((-qb - sq) / (2.0 * qa))
    else:
        return []
    out: List[_Curve] = []
    for t in roots:
        r = r0 + s * t
        if r > 10.0 * tol:
            out.append(_circle(cone.center + t * a, a, r))
    return out


# --- 5C.6  EXACT intersection between two primitives ---------------------------
#
# ⚠️ TANGENT JOINTS ARE THE NORM, AND THEY'RE ILL-CONDITIONED. A fillet is
# tangent to both faces it joins: torus-plane at a boss's base, torus-
# cylinder around a hole, sphere-torus at a corner. There the two profiles
# TOUCH instead of crossing, and on fitted primitives (radius off by eps) the
# exact solution splits into two circles sqrt(2 r eps) apart - with eps = 1e-4
# on r = 1, fourteen hundredths on each side of the true edge. Neither passes
# the vertex test, and the boundary stayed the mesh's polyline. So whenever
# two roots come out close, the DOUBLE root (the tangency) is offered too,
# and the vertices choose.


def _profile_hits(pr_a, pr_b, tol: float):
    """
    Meeting points (t, rho) of two meridian profiles, in the same axial
    frame. A profile is ("line", b, s) for rho = b + s t, or ("circle", tc,
    rc, rr) for (t - tc)^2 + (rho - rc)^2 = rr^2.
    """
    hits: List[Tuple[float, float]] = []

    def near_double(sep: float, scale: float) -> bool:
        return sep <= 0.3 * max(scale, 1e-12)

    if pr_a[0] == "circle" and pr_b[0] == "line":
        pr_a, pr_b = pr_b, pr_a
    if pr_a[0] == "line" and pr_b[0] == "line":
        _, b1, s1 = pr_a
        _, b2, s2 = pr_b
        if abs(s1 - s2) > 1e-9:
            t = (b2 - b1) / (s1 - s2)
            hits.append((t, b1 + s1 * t))
        return hits
    if pr_a[0] == "line":
        _, b, s = pr_a
        _, tc, rc, rr = pr_b
        # (t - tc)^2 + (b + s t - rc)^2 = rr^2
        K = b - rc
        qa = 1.0 + s * s
        qb = 2.0 * (K * s - tc)
        qc = tc * tc + K * K - rr * rr
        disc = qb * qb - 4.0 * qa * qc
        t0 = -qb / (2.0 * qa)
        if disc < -(4.0 * qa * max(tol, 1e-9) * max(rr, 1e-9)):
            return hits
        half = math.sqrt(max(disc, 0.0)) / (2.0 * qa)
        ts = [t0 - half, t0 + half] if half > 1e-12 else [t0]
        if half > 1e-12 and near_double(half, rr):
            ts.append(t0)
        return [(t, b + s * t) for t in ts]
    _, t1, r1c, R1 = pr_a
    _, t2, r2c, R2 = pr_b
    c1, c2 = np.array([t1, r1c]), np.array([t2, r2c])
    dv = c2 - c1
    d = float(np.linalg.norm(dv))
    if d < 1e-12:
        return hits
    if d > R1 + R2 + tol or d < abs(R1 - R2) - tol:
        return hits
    x = (d * d + R1 * R1 - R2 * R2) / (2.0 * d)
    h = math.sqrt(max(R1 * R1 - x * x, 0.0))
    e = dv / d
    q = np.array([-e[1], e[0]])
    base = c1 + x * e
    pts = [base + h * q, base - h * q] if h > 1e-12 else [base]
    if h > 1e-12 and near_double(h, min(R1, R2)):
        pts.append(base)
    return [(float(p[0]), float(p[1])) for p in pts]


def _coax_profile_circles(pa: "Prim", pb: "Prim", tol: float) -> List["_Curve"]:
    """
    ANY two coaxial surfaces of revolution (cylinder, cone, sphere, torus)
    meet along circles, found where their meridian profiles meet - line or
    circle in the (t, rho) half-plane. Covers what had no branch at all
    (sphere x torus, torus x torus: the corner sphere closing a toroidal
    fillet, two stacked fillets on a turned part) and adds the tangency
    candidates to the ones that had a branch.
    """
    ref = pa if pa.kind != SPHERE else pb
    if ref.kind == SPHERE or ref.axis is None:
        return []
    a = ref.axis / np.linalg.norm(ref.axis)
    O = ref.center

    def profile(p):
        d = p.center - O
        tc = float(d @ a)
        if float(np.linalg.norm(d - tc * a)) > max(tol, 1e-6):
            return None
        if p.kind == SPHERE:
            return ("circle", tc, 0.0, float(p.r0))
        b = p.axis / np.linalg.norm(p.axis)
        cs = float(a @ b)
        if abs(cs) < 1.0 - 1e-6:
            return None
        if p.kind == TORUS:
            return ("circle", tc, float(p.r0), float(p.r1))
        s = float(p.slope) * (1.0 if cs > 0 else -1.0)
        return ("line", float(p.r0) - s * tc, s)

    pr_a, pr_b = profile(pa), profile(pb)
    if pr_a is None or pr_b is None:
        return []
    out: List[_Curve] = []
    for t, rho in _profile_hits(pr_a, pr_b, tol):
        if rho > 10.0 * tol:
            out.append(_circle(O + t * a, a, rho))
    return out


def _near_coax_circle(pa: "Prim", pb: "Prim", P0: np.ndarray, P1: np.ndarray, tol: float) -> Optional[CCircle]:
    """
    ⚠️ COAXIAL IN THE PART, NOT IN THE FIT. test9's r271 cylinder and the
    45-degree cone on it were each fitted on three facets of 3.4 degrees:
    vertices on both to 1e-6, the axes parallel to 1e-7 - and 0.012 mm apart,
    as close as a 10-degree arc pins an axis 271 mm away. The exact circle
    about one axis misses the chord's ends by 0.017 and no exact curve is
    taken: the 16 mm chord stays, 0.12 off both faces. Their meet is the
    circle about the axis they nearly share, through the two ends: a
    hundredth off each face where the chord was a tenth. For two surfaces
    of revolution with axes within half a degree and 2e-4 of the radius,
    and ends at one height on it; snap_arcs judges it on the faces.
    """
    ax = [p for p in (pa, pb) if p is not None and p.kind in (AXIAL, TORUS) and p.axis is not None]
    if len(ax) < 1 or any(p.kind not in (AXIAL, TORUS, SPHERE) for p in (pa, pb)):
        return None
    a = ax[0].axis / np.linalg.norm(ax[0].axis)
    O = ax[0].center
    if len(ax) == 2:
        b = ax[1].axis / np.linalg.norm(ax[1].axis)
        cs = float(a @ b)
        if abs(cs) < math.cos(math.radians(0.5)):
            return None
        a = a + (b if cs > 0 else -b)
        a = a / np.linalg.norm(a)
    other = pb if ax[0] is pa else pa
    d = other.center - O
    off = float(np.linalg.norm(d - (d @ a) * a))
    rr = [float(np.linalg.norm((P - O) - ((P - O) @ a) * a)) for P in (P0, P1)]
    if off > max(tol, 2e-4 * max(rr)):
        return None
    if off > 0.0:
        O = O + 0.5 * (d - (d @ a) * a)  # between the two axes
    if abs(float((P1 - P0) @ a)) > tol:
        return None  # not at one height: no circle about this axis
    m = 0.5 * (P0 + P1)
    c = O + float((m - O) @ a) * a
    u = (P1 - P0) - float((P1 - P0) @ a) * a
    if float(np.linalg.norm(u)) < 1e-9:
        return None
    u = u / np.linalg.norm(u)
    c = c - float((c - m) @ u) * u  # on the chord's bisector: through both ends
    r = float(np.linalg.norm(P0 - c))
    if r <= 10.0 * tol or abs(r - 0.5 * (rr[0] + rr[1])) > max(tol, 2e-4 * r):
        return None
    return _circle(c, a, r)


def _meet_spline(pa: "Prim", pb: "Prim", P0: np.ndarray, P1: np.ndarray, tol: float, n: int = 9) -> Optional["CGeom"]:
    """
    The meet of two analytic surfaces between two points on both, as the
    cubic spline through n points of it: the chord's points walked onto both
    surfaces at once (Newton, the least step off the pair of constraints).
    None where it doesn't converge (tangent surfaces) or turns back.
    """
    Q = P0 + np.linspace(0.0, 1.0, n)[:, None] * (P1 - P0)
    for _ in range(40):
        f = np.stack([pa.dist(Q), pb.dist(Q)], axis=1)  # (n, 2)
        if float(np.abs(f).max()) < 1e-9:
            break
        Na, Nb = pa.normal_at(Q), pb.normal_at(Q)
        # (dist and normal_at agree in sign: the step is -J^T (J J^T)^-1 f)
        g11 = np.einsum("ij,ij->i", Na, Na)
        g12 = np.einsum("ij,ij->i", Na, Nb)
        g22 = np.einsum("ij,ij->i", Nb, Nb)
        det = g11 * g22 - g12 * g12
        if float(det.min()) < 1e-6:
            return None  # tangent: no well-posed meet
        la = (g22 * f[:, 0] - g12 * f[:, 1]) / det
        lb = (g11 * f[:, 1] - g12 * f[:, 0]) / det
        Q = Q - la[:, None] * Na - lb[:, None] * Nb
    if not np.all(np.isfinite(Q)) or float(np.abs(np.stack([pa.dist(Q), pb.dist(Q)])).max()) > 0.1 * tol:
        return None
    if float(np.linalg.norm(Q[0] - P0)) > tol or float(np.linalg.norm(Q[-1] - P1)) > tol:
        return None
    Q[0], Q[-1] = P0, P1
    d = np.diff(Q, axis=0)
    if float((d @ (P1 - P0)).min()) <= 0.0:
        return None  # walked back along it: not one branch between the ends
    return _chain_spline(Q)


def _meet_points(pa: "Prim", pb: "Prim", P: np.ndarray, tol: float, ext: float = 0.3) -> Optional[np.ndarray]:
    """
    The meet of two surfaces along a chain whose vertices lie near both:
    the vertices, the midpoints between them and a point `ext` of a segment
    past each end (so the curve reaches past the end vertices, which stand
    off it sideways), each walked onto both surfaces at once as in
    _meet_spline. None where a point doesn't converge (tangent surfaces) or
    the walk turns back along the chain.
    """
    P = np.asarray(P, float)
    Q = np.empty((2 * len(P) - 1, 3))
    Q[0::2] = P
    Q[1::2] = 0.5 * (P[:-1] + P[1:])
    if ext > 0.0:
        Q = np.vstack([P[0] + ext * (P[0] - P[1]), Q, P[-1] + ext * (P[-1] - P[-2])])
    Q0 = Q.copy()
    for _ in range(40):
        f = np.stack([pa.dist(Q), pb.dist(Q)], axis=1)
        if float(np.abs(f).max()) < 1e-10:
            break
        Na, Nb = pa.normal_at(Q), pb.normal_at(Q)
        g11 = np.einsum("ij,ij->i", Na, Na)
        g12 = np.einsum("ij,ij->i", Na, Nb)
        g22 = np.einsum("ij,ij->i", Nb, Nb)
        det = g11 * g22 - g12 * g12
        if float(det.min()) < 1e-6:
            return None  # tangent: no well-posed meet
        la = (g22 * f[:, 0] - g12 * f[:, 1]) / det
        lb = (g11 * f[:, 1] - g12 * f[:, 0]) / det
        Q = Q - la[:, None] * Na - lb[:, None] * Nb
    if not np.all(np.isfinite(Q)) or float(np.abs(np.stack([pa.dist(Q), pb.dist(Q)])).max()) > 0.1 * tol:
        return None
    if float(np.einsum("ij,ij->i", np.diff(Q, axis=0), np.diff(Q0, axis=0)).min()) <= 0.0:
        return None  # walked back along it: not one branch along the chain
    return Q


def _sphere_torus_meridian(sp: "Prim", tr: "Prim", tol: float) -> List["_Curve"]:
    """
    ⚠️ THE CORNER SPHERE CLOSING A TOROIDAL FILLET. The torus is the envelope
    of the spheres of radius r centered on its core circle: a sphere of the
    same radius centered ON that circle touches it along the meridian
    through its center. Not coaxial, so the profile method can't see it.
    """
    a = tr.axis / np.linalg.norm(tr.axis)
    d = sp.center - tr.center
    h = float(d @ a)
    rad = d - h * a
    rn = float(np.linalg.norm(rad))
    lim = max(10.0 * tol, 1e-3 * tr.r0)
    if abs(sp.r0 - tr.r1) > max(tol, 1e-3 * tr.r1) or abs(h) > lim or abs(rn - tr.r0) > lim or rn < 1e-9:
        return []
    return [_circle(sp.center, np.cross(a, rad / rn), 0.5 * (sp.r0 + tr.r1))]


def surf_surf_curves(pa: "Prim", pb: "Prim", tol: float) -> List[_Curve]:
    """
    Analytic intersection curves between two primitives: the specific
    branches below, plus the circles of any COAXIAL pair of surfaces of
    revolution and the tangency candidates.
    """
    out = _surf_surf_core(pa, pb, tol)
    if pa is None or pb is None or pa.kind in (PLANE, FREE) or pb.kind in (PLANE, FREE):
        if pa is not None and pb is not None and {pa.kind, pb.kind} == {PLANE, TORUS}:
            out = out + _plane_torus_tangent(pa if pa.kind == PLANE else pb, pb if pb.kind == TORUS else pa, tol)
        return out
    try:
        out = out + _coax_profile_circles(pa, pb, tol)
        if {pa.kind, pb.kind} == {SPHERE, TORUS}:
            s_, t_ = (pa, pb) if pa.kind == SPHERE else (pb, pa)
            out = out + _sphere_torus_meridian(s_, t_, tol)
    except Exception as e:
        Log.debug(f"coaxial intersection {pa.kind}x{pb.kind} failed: {e}")
    return out


def _plane_torus_tangent(pl: "Prim", tr: "Prim", tol: float) -> List["_Curve"]:
    """Fillet at a boss's base: the plane orthogonal to the axis touches the
    torus along the circle of radius R, one tube radius from its center."""
    n, a = pl.axis / np.linalg.norm(pl.axis), tr.axis / np.linalg.norm(tr.axis)
    cph = float(a @ n)
    if abs(cph) < 1.0 - 1e-6:
        return []
    t = float((pl.center - tr.center) @ n) / cph
    if abs(abs(t) - tr.r1) > 0.3 * tr.r1 or abs(t) <= tol:
        return []
    return [_circle(tr.center + t * a, n, tr.r0)]


def _surf_surf_core(pa: "Prim", pb: "Prim", tol: float) -> List[_Curve]:
    """
    Analytic intersection curves between two primitives.
    Returns ALL possible solutions (0, 1 or 2): the comparison against the
    mesh's vertices will pick the right one.
    """
    if pa is None or pb is None:
        return []
    if pa.kind == FREE or pb.kind == FREE:
        return []  # free-form: no exact curve
    ka, kb = pa.kind, pb.kind
    if (ka, kb) in ((AXIAL, PLANE), (SPHERE, PLANE), (SPHERE, AXIAL), (TORUS, PLANE), (TORUS, AXIAL), (TORUS, SPHERE)):
        pa, pb = pb, pa
        ka, kb = pa.kind, pb.kind
    out: List[_Curve] = []
    try:
        # ---------- plane x plane -> line ----------
        if ka == PLANE and kb == PLANE:
            d = np.cross(pa.axis, pb.axis)
            nd = np.linalg.norm(d)
            if nd < 1e-9:
                return []
            d /= nd
            A = np.vstack([pa.axis, pb.axis, d])
            rhs = np.array([pa.axis @ pa.center, pb.axis @ pb.center, 0.0])
            p = np.linalg.solve(A, rhs)
            out.append(CLine(p, d))

        # ---------- plane x sphere -> circle ----------
        elif ka == PLANE and kb == SPHERE:
            h = float((pb.center - pa.center) @ pa.axis)
            if abs(h) > pb.r0 + tol:
                return []
            rr = math.sqrt(max(pb.r0**2 - h**2, 0.0))
            if rr < 10 * tol:
                return []
            out.append(_circle(pb.center - h * pa.axis, pa.axis, rr))

        # ---------- plane x cylinder/cone ----------
        elif ka == PLANE and kb == AXIAL:
            # ⚠️ No exclusive branch: ALL plausible interpretations are
            # generated and the residual on the vertices will choose. A
            # fitted axis is parallel to the plane to within 1e-6 rad,
            # never within 1e-9: a rigid test would pick the ellipse with a
            # 4e6 mm semi-axis instead of the tangency line.
            n, a = pa.axis, pb.axis
            cph = float(a @ n)
            if abs(cph) > 1.0 - 1e-6:  # ORTHOGONAL plane
                tstar = float((pa.center - pb.center) @ n) / cph
                r = pb.r0 + pb.slope * tstar
                if r > 10 * tol:
                    # ⚠️ normal = the PLANE's, not the axis's: a fitted axis
                    # is off orthogonal by theta, and the circle with the
                    # axis as normal leaves the plane by r*theta (first
                    # order: 3-5e-5 on test5's corner fillets, while the
                    # edge declared 1e-7). In the plane it leaves the
                    # cylinder by r*theta^2/2: second order, nothing.
                    out.append(_circle(pb.center + tstar * a, n, r))
            if abs(pb.slope) >= 1e-9:  # CONE: generic conic
                out += _cone_plane_curves(pb, pa, tol)
            if abs(pb.slope) < 1e-9:
                if abs(cph) < 1e-2:  # ~PARALLEL plane
                    h = float((pb.center - pa.center) @ n)
                    foot = pb.center - h * n
                    w = np.cross(n, a)
                    nw = np.linalg.norm(w)
                    # same reason: the line runs along the axis PROJECTED
                    # onto the plane, or it climbs out of it (by 1e-2 per
                    # unit length at the 0.57-degree limit of this branch)
                    ap = a - float(a @ n) * n
                    ap = ap / max(float(np.linalg.norm(ap)), 1e-300)
                    if nw > 1e-12 and abs(h) <= pb.r0 * 1.02 + tol:
                        w /= nw
                        s = math.sqrt(max(pb.r0**2 - h**2, 0.0))
                        out.append(CLine(foot, ap))  # TANGENCY
                        if s > max(tol, 1e-9):
                            out.append(CLine(foot + s * w, ap))
                            out.append(CLine(foot - s * w, ap))
                if 1e-9 < abs(cph) < 1.0 - 1e-9:  # OBLIQUE plane
                    tstar = float((pa.center - pb.center) @ n) / cph
                    c = pb.center + tstar * a
                    umaj = a - cph * n
                    nu = np.linalg.norm(umaj)
                    if nu > 1e-12:
                        umaj /= nu
                        el = _ellipse(c, n, umaj, pb.r0 / abs(cph), pb.r0)
                        if el is not None:
                            out.append(el)

        # ---------- plane x torus ----------
        elif ka == PLANE and kb == TORUS:
            n, a = pa.axis, pb.axis
            cph = float(a @ n)
            if abs(cph) > 1.0 - 1e-6:  # plane ORTHOGONAL to the axis
                t = float((pa.center - pb.center) @ n) / cph
                if abs(t) <= pb.r1 + tol:
                    s = math.sqrt(max(pb.r1**2 - t**2, 0.0))
                    ctr = pb.center + t * a
                    for rr in (pb.r0 + s, pb.r0 - s):
                        if rr > 10 * tol:
                            out.append(_circle(ctr, n, rr))
            elif abs(cph) < 1e-2:  # MERIDIAN plane
                h = float((pb.center - pa.center) @ n)
                if abs(h) <= max(tol, 1e-6):
                    w = np.cross(n, a)
                    nw = np.linalg.norm(w)
                    if nw > 1e-12:
                        w /= nw
                        for sg in (+1.0, -1.0):
                            out.append(_circle(pb.center + sg * pb.r0 * w, n, pb.r1))

        # ---------- cylinder x torus ----------
        elif ka == AXIAL and kb == TORUS:
            if abs(pa.slope) > 1e-9:
                return _cone_coax_circles(pa, pb, tol)
            d = pb.center - pa.center
            t0 = float(d @ pa.axis)
            off = d - t0 * pa.axis
            # ⚠️ A STRAIGHT FILLET CONTINUING INTO A CORNER FILLET: ORTHOGONAL
            # axes, same tube radius, cylinder axis at distance R from the
            # torus center. The two surfaces are tangent along the torus's
            # meridian: a circle of radius r in the plane orthogonal to the
            # cylinder's axis, passing through the torus's center. Without
            # this case the boundary stayed the mesh's staircase.
            if abs(float(pa.axis @ pb.axis)) < 1e-3:
                rt = pb.r1
                if abs(pa.r0 - rt) <= max(tol, 1e-3 * pa.r0) and abs(float(np.linalg.norm(off)) - pb.r0) <= max(10.0 * tol, 1e-3 * pb.r0):
                    cj = pa.center + t0 * pa.axis  # point of the cylinder's axis closest to C
                    out.append(_circle(cj, pa.axis, pa.r0))
                return out
            if float(np.linalg.norm(off)) > max(tol, 1e-6):
                return []
            if abs(float(pa.axis @ pb.axis)) < 1.0 - 1e-6:
                return []
            dr = pa.r0 - pb.r0
            if abs(dr) > pb.r1 + tol:
                return []
            s = math.sqrt(max(pb.r1**2 - dr**2, 0.0))
            for sg in (0.0,) if s <= max(tol, 1e-9) else (+1.0, -1.0):
                out.append(_circle(pa.center + (t0 + sg * s) * pa.axis, pa.axis, pa.r0))

        # ---------- torus x torus (coaxial) -> circles ----------
        elif ka == TORUS and kb == TORUS:
            if abs(float(pa.axis @ pb.axis)) < 1.0 - 1e-6:
                return []
            d = pb.center - pa.center
            t0 = float(d @ pa.axis)
            if float(np.linalg.norm(d - t0 * pa.axis)) > max(tol, 1e-6):
                return []
            return []  # quartic: handled by the point-based fit

        # ---------- cylinder x sphere (coaxial) -> circles ----------
        elif ka == AXIAL and kb == SPHERE:
            if abs(pa.slope) > 1e-9:
                return _cone_coax_circles(pa, pb, tol)
            d = pb.center - pa.center
            t0 = float(d @ pa.axis)
            off = float(np.linalg.norm(d - t0 * pa.axis))
            if off > max(tol, 1e-6):
                return []
            # ⚠️ sqrt(rs^2 - rc^2) is unusable as a tangency test: with rs
            # and rc equal to within 1e-6 mm, the radicand is -8e-6 and the
            # tangent branch never fires. The comparison must be on the RADII.
            dr = pb.r0 - pa.r0
            if abs(dr) <= max(tol, 1e-3 * pa.r0):
                out.append(_circle(pa.center + t0 * pa.axis, pa.axis, pa.r0))
            if dr > 0.0:
                h = math.sqrt(max(pb.r0**2 - pa.r0**2, 0.0))
                if h > max(tol, 1e-9):
                    out.append(_circle(pa.center + (t0 + h) * pa.axis, pa.axis, pa.r0))
                    out.append(_circle(pa.center + (t0 - h) * pa.axis, pa.axis, pa.r0))

        # ---------- sphere x sphere -> circle ----------
        elif ka == SPHERE and kb == SPHERE:
            d = pb.center - pa.center
            dd = float(np.linalg.norm(d))
            if dd < 1e-9:
                return []
            x = (dd**2 + pa.r0**2 - pb.r0**2) / (2.0 * dd)
            rr2 = pa.r0**2 - x**2
            if rr2 < -(tol**2):
                return []
            out.append(_circle(pa.center + x * (d / dd), d / dd, math.sqrt(max(rr2, 0.0))))

        # ---------- cylinder x cylinder (parallel axes) -> lines ----------
        elif ka == AXIAL and kb == AXIAL:
            if abs(pa.slope) > 1e-9 or abs(pb.slope) > 1e-9:
                # at least one is a cone: coaxial -> circles, otherwise
                # quartic, handled by the point-based fit
                cn, ot = (pa, pb) if abs(pa.slope) > 1e-9 else (pb, pa)
                return _cone_coax_circles(cn, ot, tol)
            if abs(float(pa.axis @ pb.axis)) < 1.0 - 1e-9:
                # ⚠️ SHARP EDGE BETWEEN TWO FILLETS. Where two fillets of the
                # same radius meet with no corner sphere, the two cylinders
                # have INTERSECTING axes: the intersection isn't a quartic
                # but TWO planar ELLIPSES (Steinmetz). Without this case,
                # that edge stays polygonal and the face doesn't close.
                if abs(pa.r0 - pb.r0) > max(tol, 1e-3 * pa.r0):
                    return []
                a1 = pa.axis
                a2 = pb.axis * (1.0 if float(pa.axis @ pb.axis) > 0 else -1.0)
                w0 = pa.center - pb.center
                b_ = float(a1 @ a2)
                den = 1.0 - b_ * b_
                if abs(den) < 1e-12:
                    return []
                dd_ = float(a1 @ w0)
                ee_ = float(a2 @ w0)
                s_ = (b_ * ee_ - dd_) / den
                t_ = (ee_ - b_ * dd_) / den
                Q1 = pa.center + s_ * a1
                Q2 = pb.center + t_ * a2
                if float(np.linalg.norm(Q1 - Q2)) > max(10.0 * tol, 1e-6 * pa.r0):
                    return []
                Q = 0.5 * (Q1 + Q2)
                w = np.cross(a1, a2)
                nw = np.linalg.norm(w)
                if nw < 1e-12:
                    return []
                w /= nw
                th = math.acos(max(-1.0, min(1.0, b_)))
                r = 0.5 * (pa.r0 + pb.r0)
                for sgn in (-1.0, +1.0):
                    nrm = a1 + sgn * a2
                    maj = a1 - sgn * a2
                    if np.linalg.norm(nrm) < 1e-9 or np.linalg.norm(maj) < 1e-9:
                        continue
                    nrm = nrm / np.linalg.norm(nrm)
                    maj = maj / np.linalg.norm(maj)
                    half = math.cos(th / 2.0) if sgn > 0 else math.sin(th / 2.0)
                    if abs(half) < 1e-9:
                        continue
                    el = _ellipse(Q, nrm, maj, r / abs(half), r)
                    if el is not None:
                        out.append(el)
                return out
            a = pa.axis
            d = pb.center - pa.center
            perp = d - float(d @ a) * a
            dd = float(np.linalg.norm(perp))
            if dd < 1e-9:
                return []
            ex = perp / dd
            ey = np.cross(a, ex)
            x = (dd**2 + pa.r0**2 - pb.r0**2) / (2.0 * dd)
            y2 = pa.r0**2 - x**2
            if y2 < -(tol**2):
                return []
            y = math.sqrt(max(y2, 0.0))
            base = pa.center + x * ex
            if y <= max(tol, 1e-9):
                out.append(CLine(base, a))
            else:
                out.append(CLine(base + y * ey, a))
                out.append(CLine(base - y * ey, a))
    except Exception as e:
        Log.debug(f"intersection {ka}x{kb} failed: {e}")
        return []
    return out


# --- 5C.7  fallback fit (when the analytic intersection isn't available) ------


def fit_curve(P: np.ndarray, tol: float, arc_tol: Optional[float] = None) -> Optional[_Curve]:
    """Line or circle through the vertices (tol on the vertices, arc_tol on the arc between them)."""
    if arc_tol is None:
        arc_tol = tol
    if len(P) < 2:
        return None
    c = P.mean(axis=0)
    Q = P - c
    _, S, Vt = np.linalg.svd(Q, full_matrices=False)
    line = CLine(c, Vt[0])
    if float(np.abs(line.dist(P)).max()) <= tol:
        return line
    if len(P) < 4:
        return None
    n = Vt[-1]
    if float(np.abs(Q @ n).max()) > tol:
        return None
    u, v = ortho_frame(n)
    try:
        cx, cy, r = taubin_circle(Q @ u, Q @ v)
    except Exception:
        return None
    if not (np.isfinite(cx) and np.isfinite(cy) and np.isfinite(r)) or r <= 1e-9:
        return None
    circ = CCircle(c + cx * u + cy * v, n, u, np.cross(n, u), float(r))
    if float(np.abs(circ.dist(P)).max()) <= tol and arc_deviation(circ, P) <= arc_tol:
        return circ
    return None


def _curve_tol(P: np.ndarray, tol: float) -> float:
    """
    How far a chain's vertices can be from the line or circle put for it: tol,
    or up to twice that when it is under a fifth of the chain's own sag.
    ⚠️ A CIRCLE THE VERTICES AREN'T ON IS NOT THE CAD'S. The mesh has them on
    the true curve to float32: with twice as much everywhere, a hundred spline
    outlines of test2, test8 and test9 became arcs of odd radii 2-6 microns
    off (one "circle" on a wall of r 404), and five edges of test10. But where
    the chords are long (test12_foro: 2 mm of r 23.5, sag 0.023) an arc 0.0027
    off stands far closer than the polyline left in its place.
    """
    if len(P) < 4:
        return tol
    D = np.diff(P, axis=0)
    L = np.maximum(np.linalg.norm(D, axis=1), 1e-300)
    turn = np.arccos(np.clip(np.einsum("ij,ij->i", D[:-1], D[1:]) / (L[:-1] * L[1:]), -1.0, 1.0))
    sag = float(np.median(0.5 * (L[:-1] + L[1:]) * turn)) / 8.0
    return max(tol, min(2.0 * tol, 0.2 * sag))


def arc_deviation(cv: _Curve, P: np.ndarray, dens: int = 6) -> float:
    """
    Deviation of the ARC TRAVELED from the vertices' polyline, not just the
    vertices.

    ⚠️ THIS IS THE CHECK THAT WAS MISSING, AND IT'S WHY CURVES USED TO
    STICK OUT. Judging a curve only AT THE VERTICES is like judging a
    bridge by looking at the piers: an ellipse with an 889 mm semi-axis on
    a 49 mm part can pass exactly through every vertex of a short chain and
    then, BETWEEN one vertex and the next, drift millimeters outside the
    part. Here the curve is sampled densely along the whole arc and
    compared against the vertices' polyline: if it strays from it, it's
    rejected.
    """
    P = np.atleast_2d(P)
    if len(P) < 2:
        return 0.0
    try:
        t = np.asarray(cv.param(P), dtype=float)
        if cv.period:
            t = np.unwrap(t)
        ts = [np.linspace(t[k], t[k + 1], dens, endpoint=False) for k in range(len(t) - 1)]
        ts.append(np.array([t[-1]]))
        S_ = cv.point(np.concatenate(ts))
    except Exception:
        return math.inf
    A = P[:-1]
    B = P[1:]
    AB = B - A
    L2 = np.maximum(np.einsum("ij,ij->i", AB, AB), 1e-30)
    worst = 0.0
    for s in S_:
        u = np.clip(np.einsum("ij,ij->i", s - A, AB) / L2, 0.0, 1.0)
        d = float(np.linalg.norm(A + u[:, None] * AB - s, axis=1).min())
        if d > worst:
            worst = d
    return worst


def cusped(cv: _Curve, P: np.ndarray, n: int = 400) -> bool:
    """
    Whether the arc of cv along the vertices P turns sharply somewhere, where their polyline doesn't.

    ⚠️ TWO TANGENT SURFACES MEET ALONG A CURVE WITH SPIKES. Where a blend is tangent to the wall it runs into, the
    fitted patch crosses it back and forth and GeomAPI_IntSS follows: on test17 the border at the tip of a slot came out
    with a spike of 0.32 mm and a turn of 42 degrees, well within a yardstick made of the facets' length.
    """
    def turn(Q):
        d = np.diff(Q, axis=0)
        L = np.linalg.norm(d, axis=1)
        d = d[L > 1e-9] / L[L > 1e-9][:, None]
        return float(np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", d[1:], d[:-1]), -1.0, 1.0)).max())) if len(d) > 1 else 0.0
    try:
        t = np.asarray(cv.param(P), dtype=float)
        if cv.period:
            t = np.unwrap(t)
        S_ = cv.point(np.linspace(t[0], t[-1], n))
    except Exception:
        return False  # (arc_deviation judges it)
    return turn(S_) > max(20.0, turn(P))


def choose_curve(cands: List[_Curve], P: np.ndarray, tol: float, scale: float = 0.0, arc_tol: Optional[float] = None) -> Optional[_Curve]:
    """
    tol     : max deviation of the VERTICES from the curve.
    arc_tol : max deviation of the ARC from the vertices' polyline (must
              allow for the mesh chords' sag, otherwise no circle fits).
    """
    if arc_tol is None:
        arc_tol = tol
    best, bs = None, math.inf
    for cv in cands:
        if scale > 0:
            big = getattr(cv, "a", None)
            if big is None:
                big = getattr(cv, "r", None)
            if big is not None and float(big) > 20.0 * scale:
                continue  # huge primitive: a fit artifact
        try:
            s = float(np.abs(cv.dist(P)).max())
        except Exception:
            continue
        if s > tol:
            continue
        s2 = arc_deviation(cv, P)
        if s2 > arc_tol:
            continue
        # ⚠️ THE VERTICES FIRST. The arc's deviation from the polyline is
        # mostly the chords' own sag, and it's smaller for a curve slightly
        # INSIDE them: scored on max(s, s2), test13's R11.75 round took the
        # r11.748 plane cut over the tangent circle the vertices sit on
        # exactly. The arc is the gate; among the curves passing it, the one
        # through the vertices wins.
        sc = s + 0.05 * s2
        if sc < bs:
            best, bs = cv, sc
    return best


# --- 5C.8  nodes: exact position as the intersection of the incident curves ---

