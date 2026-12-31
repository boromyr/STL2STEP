# 5. PRIMITIVES: algebraic fit + nonlinear refinement (from the previous engine)
# =============================================================================


from refit import *  # noqa: F401,F403
def taubin_circle(x: np.ndarray, y: np.ndarray, iters: int = 40, eps: float = 1e-12) -> Tuple[float, float, float]:
    """Least-squares circle fit (Taubin). Returns (cx, cy, r)."""
    n = x.size
    if n < 3:
        raise ValueError("need at least 3 points")
    mx, my = x.mean(), y.mean()
    u, v = x - mx, y - my
    z = u * u + v * v

    Mz = z.mean()
    Mxy = (u * v).mean()
    Mxx = (u * u).mean()
    Myy = (v * v).mean()
    Mxz = (u * z).mean()
    Myz = (v * z).mean()
    Mzz = (z * z).mean()

    Cov_xy = Mxx * Myy - Mxy * Mxy
    Var_z = Mzz - Mz * Mz

    A3 = 4.0 * Mz
    A2 = -3.0 * Mz * Mz - Mzz
    A1 = Var_z * Mz + 4.0 * Cov_xy * Mz - Mxz * Mxz - Myz * Myz
    A0 = Mxz * (Mxz * Myy - Myz * Mxy) + Myz * (Myz * Mxx - Mxz * Mxy) - Var_z * Cov_xy
    A22, A33 = 2.0 * A2, 3.0 * A3

    xn, yn = 0.0, 1e30
    for _ in range(iters):
        yo = yn
        yn = A0 + xn * (A1 + xn * (A2 + xn * A3))
        if abs(yn) > abs(yo):
            xn = 0.0
            break
        dy = A1 + xn * (A22 + xn * A33)
        if abs(dy) < eps:
            break
        xo, xn = xn, xn - yn / dy
        if xn == 0.0 or abs((xn - xo) / xn) < eps:
            break
        if xn < 0.0:
            xn = 0.0
            break

    det = xn * xn - xn * Mz + Cov_xy
    if abs(det) < eps:  # degenerate -> Kasa
        A = np.column_stack([u, v, np.ones(n)])
        sol, *_ = np.linalg.lstsq(A, z, rcond=None)
        cx, cy = sol[0] / 2.0, sol[1] / 2.0
        r = math.sqrt(max(0.0, sol[2] + cx * cx + cy * cy))
        return cx + mx, cy + my, r

    cx = (Mxz * (Myy - xn) - Myz * Mxy) / det / 2.0
    cy = (Myz * (Mxx - xn) - Mxz * Mxy) / det / 2.0
    r = math.sqrt(max(0.0, cx * cx + cy * cy + Mz))
    return cx + mx, cy + my, r


def ortho_frame(axis: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    tmp = np.array([1.0, 0.0, 0.0]) if abs(axis[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(axis, tmp)
    u /= np.linalg.norm(u)
    v = np.cross(axis, u)
    return u, v


# --- 5.2  geometric primitives ------------------------------------------------

PLANE, AXIAL, SPHERE, TORUS = "plane", "axial", "sphere", "torus"
FREE = "free"  # free-form surface (B-spline) — see 5.4bis


@dataclass
class Prim:
    """
    kind == PLANE  : center (point), axis (normal)
    kind == AXIAL  : center (point on the axis at t=0), axis, r0, slope
                     radius(t) = r0 + slope*t   ->  slope==0 cylinder, else cone
    kind == SPHERE : center, r0
    """

    kind: str
    center: np.ndarray
    axis: Optional[np.ndarray] = None
    r0: float = 0.0  # TORUS: MAJOR radius (tube's axis)
    slope: float = 0.0
    r1: float = 0.0  # TORUS: MINOR radius (of the tube)
    rms: float = 1e30
    free: Optional["FreeForm"] = None  # FREE: the free-form surface

    # --- geometry -------------------------------------------------------------
    def _tr(self, P: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Cylindrical coordinates: (axial t, radial rho, radial unit vector)."""
        d = P - self.center
        t = d @ self.axis
        rad = d - np.outer(t, self.axis)
        rho = np.linalg.norm(rad, axis=1)
        uh = rad / np.maximum(rho, 1e-12)[:, None]
        return t, rho, uh

    def dist(self, P: np.ndarray) -> np.ndarray:
        """(Signed) distance of the points from the surface."""
        if self.kind == FREE:
            return self.free.dist(P)
        if self.kind == PLANE:
            return (P - self.center) @ self.axis
        if self.kind == SPHERE:
            return np.linalg.norm(P - self.center, axis=1) - self.r0
        if self.kind == TORUS:
            t, rho, _ = self._tr(P)
            return np.hypot(rho - self.r0, t) - self.r1
        t, rho, _ = self._tr(P)
        # for the cone, the true distance is the radial deviation * cos(semi-angle)
        return (rho - (self.r0 + self.slope * t)) / math.hypot(1.0, self.slope)

    def normal_at(self, P: np.ndarray) -> np.ndarray:
        """(Unoriented) normal of the primitive at the given points."""
        if self.kind == FREE:
            return self.free.normal_at(P)
        if self.kind == PLANE:
            return np.tile(self.axis, (len(P), 1))
        if self.kind == SPHERE:
            d = P - self.center
            return d / np.maximum(np.linalg.norm(d, axis=1), 1e-12)[:, None]
        if self.kind == TORUS:
            t, rho, uh = self._tr(P)
            n = (rho - self.r0)[:, None] * uh + t[:, None] * self.axis
            return n / np.maximum(np.linalg.norm(n, axis=1), 1e-12)[:, None]
        _, _, uh = self._tr(P)
        n = uh - self.slope * self.axis
        return n / np.maximum(np.linalg.norm(n, axis=1), 1e-12)[:, None]

    def label(self) -> str:
        if self.kind == FREE:
            return "FREE"
        if self.kind == PLANE:
            return "PLANE"
        if self.kind == SPHERE:
            return "SPHERE"
        if self.kind == TORUS:
            return "TORUS"
        return "CYL" if abs(self.slope) < 1e-3 else "CONE"


# --- 5.3  primitive fitting ---------------------------------------------------


def fit_plane(P: np.ndarray) -> Optional[Prim]:
    if len(P) < 3:
        return None
    c = P.mean(axis=0)
    _, _, Vt = np.linalg.svd(P - c, full_matrices=False)
    n = Vt[-1]
    p = Prim(PLANE, c, n / np.linalg.norm(n))
    p.rms = float(np.sqrt(np.mean(p.dist(P) ** 2)))
    return p


def fit_sphere(P: np.ndarray) -> Optional[Prim]:
    if len(P) < 4:
        return None
    A = np.column_stack([2.0 * P, np.ones(len(P))])
    b = (P**2).sum(axis=1)
    try:
        sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    except np.linalg.LinAlgError:
        return None
    c = sol[:3]
    rr = sol[3] + c @ c
    if not np.isfinite(rr) or rr <= 1e-12:
        return None
    p = Prim(SPHERE, c, None, math.sqrt(rr))
    p.rms = float(np.sqrt(np.mean(p.dist(P) ** 2)))
    return p


def _cone_algebraic(px, py, t, max_slope: float):
    """
    Cone with a known axis, in closed form.

    ⚠️ A SINGLE CIRCLE WON'T DO. Projecting a cone onto the plane
    orthogonal to the axis, the points sit on circles of DIFFERENT radius
    (one per height): fitting just one shifts the center, the radii come
    out wrong and the taper estimated by regression is off by an order of
    magnitude (-0.07 instead of -1). Here we use the cone's equation
        (x-cx)^2 + (y-cy)^2 = (r0 + s t)^2
    which, expanded, is LINEAR in the unknowns (cx, cy, A, B, C) with
    A = cx^2+cy^2-r0^2, B = 2 r0 s, C = s^2. Taper and radius, sign
    included, are recovered from C and B.
    """
    if len(t) < 6 or float(t.max() - t.min()) < 1e-9:
        return None
    M = np.column_stack([2.0 * px, 2.0 * py, -np.ones_like(px), t, t * t])
    rhs = px * px + py * py
    try:
        sol, *_ = np.linalg.lstsq(M, rhs, rcond=None)
    except np.linalg.LinAlgError:
        return None
    cx, cy, A, B, C = (float(x) for x in sol)
    if not all(np.isfinite(v) for v in (cx, cy, A, B, C)) or C < 0.0:
        return None
    s = math.sqrt(C)
    if s < 1e-9:
        return None
    if B < 0:
        s = -s
    r0 = 0.5 * B / s
    if not np.isfinite(r0) or r0 <= 1e-9 or abs(s) > max_slope:
        return None
    return cx, cy, r0, s


def _cone_rings(px, py, t, max_slope: float):
    """
    Cone with a known axis, derived from RINGS.

    ⚠️ A band tessellated with a SINGLE ROW of facets has vertices at only
    two heights: the cone's algebraic form becomes singular (with two
    values of t, the t^2 column is a linear combination of t and the
    constant) and the taper comes out random. But those two rings are
    exactly what's needed: one circle per ring gives center and radius, and
    two radii at two heights give the exact taper.
    """
    n = len(t)
    if n < 6:
        return None
    span = float(t.max() - t.min())
    if span < 1e-9:
        return None
    order = np.argsort(t)
    groups, cur = [], [int(order[0])]
    for i in order[1:]:
        i = int(i)
        if t[i] - t[cur[-1]] > 0.05 * span:
            groups.append(cur)
            cur = [i]
        else:
            cur.append(i)
    groups.append(cur)
    groups = [g for g in groups if len(g) >= 3]
    # ⚠️ needed for bands with one or two rows of facets: with many rings the
    # normal fit already has all the data it needs, and here we'd pay for a
    # circle fit per ring on every call.
    if not 2 <= len(groups) <= 4:
        return None
    cs = []
    for g in groups:
        try:
            cx, cy, _ = taubin_circle(px[g], py[g])
        except Exception:
            continue
        if np.isfinite(cx) and np.isfinite(cy):
            cs.append((cx, cy, len(g)))
    if len(cs) < 2:
        return None
    wsum = sum(k for _, _, k in cs)
    cx = sum(a * k for a, _, k in cs) / wsum
    cy = sum(b * k for _, b, k in cs) / wsum
    tt = np.array([float(t[g].mean()) for g in groups])
    rr = np.array([float(np.hypot(px[g] - cx, py[g] - cy).mean()) for g in groups])
    if len(tt) == 2:
        slope = float((rr[1] - rr[0]) / (tt[1] - tt[0]))
        r0 = float(rr[0] - slope * tt[0])
    else:
        slope, r0 = (float(x) for x in np.polyfit(tt, rr, 1))
    if not (np.isfinite(r0) and np.isfinite(slope)) or abs(slope) > max_slope:
        return None
    return cx, cy, r0, slope


def _axial_on_axis(P: np.ndarray, axis: np.ndarray, force_cyl: bool, max_slope: float) -> Optional[Prim]:
    """Least-squares radius and taper around a given axis."""
    O = P.mean(axis=0)
    u, v = ortho_frame(axis)
    Q = P - O
    px, py, t = Q @ u, Q @ v, Q @ axis
    best = None
    variants = []
    try:
        cx, cy, _ = taubin_circle(px, py)
        if np.isfinite(cx) and np.isfinite(cy):
            rho = np.hypot(px - cx, py - cy)
            if (not force_cyl) and t.max() - t.min() > 1e-9 and len(t) > 3:
                slope, r0 = np.polyfit(t, rho, 1)
            else:
                slope, r0 = 0.0, float(rho.mean())
            variants.append((cx, cy, float(r0), float(slope)))
    except Exception:
        pass
    # ⚠️ shortcut: if the first attempt already hugs the points there's
    # nothing to gain by trying the other two forms, which cost a linear
    # system and a couple of circle fits per call.
    good = float(np.ptp(np.hypot(px, py)) + (t.max() - t.min())) * 1e-5 + 1e-12
    if variants and not force_cyl:
        cx0, cy0, r00, s0 = variants[0]
        q0 = Prim(AXIAL, P.mean(axis=0) + cx0 * u + cy0 * v, axis, float(r00), float(s0))
        if float(np.abs(q0.dist(P)).max()) > good:
            for fn in (_cone_algebraic, _cone_rings):
                alt = fn(px, py, t, max_slope)
                if alt is not None:
                    variants.append(alt)
    elif not force_cyl:
        for fn in (_cone_algebraic, _cone_rings):
            alt = fn(px, py, t, max_slope)
            if alt is not None:
                variants.append(alt)
    tm = 0.5 * float(t.min() + t.max())
    for cx, cy, r0, slope in variants:
        if not np.isfinite(r0) or abs(slope) > max_slope:
            continue
        # origin at the data's center: this way the reference radius is the
        # band's real one, not the (maybe negative) one at the cone's apex
        cen = O + cx * u + cy * v + tm * axis
        rm = float(r0 + slope * tm)
        if not np.isfinite(rm) or rm <= 1e-6:
            continue
        q = Prim(AXIAL, cen, axis, rm, float(slope))
        q.rms = float(np.sqrt(np.mean(q.dist(P) ** 2)))
        if best is None or q.rms < best.rms:
            best = q
    return best


def fit_axial(P: np.ndarray, N: np.ndarray, W: np.ndarray, max_slope: float = 3.0, ratio_1d: float = 0.05,
              shallow: bool = False) -> Optional[Prim]:
    """
    Cylinder or cone. (`shallow`: the cylinder across the normals' spread tried next to the cone always, not only
    where the cone missed - refit/contours.py, reading a coarse mesh's faces; see below.)

    The normals satisfy  n·a = s  constant  (s = 0 cylinder, s = sin(alpha)
    cone): i.e. the points {n_i} in normal-space lie on a PLANE. The fit is
    therefore the smallest eigenvector of the CENTERED normals' covariance.
    Centering is mandatory: without it, partial arcs and cones get the axis
    wrong.

    ⚠️ DEGENERATE CASE. A SMALL cylinder neighborhood has nearly COLLINEAR
    normals (they sit on a very short arc). Infinitely many planes contain
    a line, so the smallest eigenvector is arbitrary and the axis comes out
    random. In that case the degeneracy is resolved by picking the
    cylinder interpretation (s = 0): the axis must be orthogonal to both
    the mean normal and the spread direction, so  a = mean_n x w.

    ⚠️ BUT NOT ALWAYS. A CURVED CHAMFER (a 45-degree cone around a rounded
    edge) also has its normals on a short arc, yet its axis is very well
    determined: the normals' component along the axis is CONSTANT, and the
    smallest eigenvector finds it. If the cylinder is forced, the axis
    comes out orthogonal to the true one and the fit is off by hundredths;
    then a sphere through the two boundary circles "explains" the band
    better than the fake cylinder, and a cap turns up in place of the
    chamfer. So in the degenerate case BOTH interpretations are tried and
    the one that hugs the points more closely is kept.
    """
    if len(P) < 6 or len(N) < 3:
        return None
    w = W / max(W.sum(), 1e-300)
    nb = (N * w[:, None]).sum(axis=0)
    D = N - nb
    M = (D * w[:, None]).T @ D
    evals, evecs = np.linalg.eigh(M)

    if evals[2] <= 1e-16:
        return None  # all normals identical

    cands = []
    fallback = None
    if evals[1] <= ratio_1d * evals[2]:
        # --- 1D spread: degenerate ---
        spread = evecs[:, 2]
        a = np.cross(nb, spread)
        na = np.linalg.norm(a)
        if na > 1e-9:
            cands.append((a / na, True))  # cylinder interpretation
        n0 = np.linalg.norm(evecs[:, 0])
        if n0 > 1e-9:
            cands.append((evecs[:, 0] / n0, False))  # cone interpretation
    else:
        # --- 2D spread: the plane fit in normal-space is valid ---
        if evals[0] / evals[1] > 0.15:
            return None  # 3D spread -> sphere, not axial
        n0 = np.linalg.norm(evecs[:, 0])
        if n0 < 1e-9:
            return None
        cands.append((evecs[:, 0] / n0, False))
        # ⚠️ AND THE CYLINDER ACROSS THE SPREAD TOO, ON A PARTIAL ARC: a coarse wall's facets are chords of the
        # cylinder skewed in height, their normals tilted 1-3 degrees off the plane across the axis - the second
        # spread, as large as the arc's own. The smallest eigenvector is then the MEAN NORMAL, and a cone along it
        # came out (test9's lettered wall, r 271 mm, 16 degrees of arc: slope 0.7, 5.6 mm off; the cylinder 0.003).
        # ⚠️ ONLY AS A FALLBACK, where the cone misses by 1% of the region's size: tried next to it on every region
        # (even only on the flat cones, axis within 26 degrees of the mean normal) the cylinder won some of
        # test13's rolling-ball cones and tori by a hair, 57 -> 74 faces
        a = np.cross(nb, evecs[:, 2])
        na = np.linalg.norm(a)
        # (and the spread wide both ways, evals 15%: a chord's tilt is a third of the arc's spread or more there,
        # test4's toroidal fillet patches, 3-10%, went cylinders - 47 -> 46 faces whole)
        fallback = (a / na, True) if np.linalg.norm(nb) > 0.5 and na > 1e-9 and evals[1] > 0.15 * evals[2] else None
        if shallow and fallback is not None:
            cands.append(fallback)
            fallback = None

    best = None
    for axis, force_cyl in cands:
        q = _axial_on_axis(P, axis, force_cyl, max_slope)
        if q is not None and (best is None or q.rms < best.rms):
            best = q
    span = float(np.linalg.norm(P.max(axis=0) - P.min(axis=0)))
    # (where the cone came out and missed - not where none did: test13's small toroidal patches went cylinders)
    if fallback is not None and best is not None and best.rms > 1e-2 * span:
        q = _axial_on_axis(P, fallback[0], True, max_slope)
        # (a shallow arc only, under 30 degrees: the radius twice the region)
        if q is not None and q.r0 > 2.0 * span and q.rms < best.rms:
            best = q
    return best


def fit_axial_rev(P: np.ndarray, Nrep: np.ndarray, Wp: np.ndarray) -> Optional[Prim]:
    """
    Cone/cylinder with the axis taken from revolution_axis instead of the
    normals' covariance.

    ⚠️ CURVED CHAMFER, A SINGLE ROW OF FACETS. A 45-degree chamfer around a
    rounded edge is a CONE, but tessellated it has vertices only on the two
    boundary circles and normals on a short arc: the normals' covariance is
    degenerate (1D spread), fit_axial falls back to the cylinder and gets
    the axis badly wrong. Then the same surface also gets "explained" very
    well by a SPHERE through the two circles, and the part fills up with
    spherical caps in place of the chamfers. The positions do carry the
    information, though: n . (a x (p - c)) = 0 is linear in (a, a x c) and
    gives the axis with no degenerate cases. From there, two least-squares
    fits are enough for radius and taper. The final verdict is still given
    by the normals' deviation, which on the cone is a third of the
    sphere's.
    """
    ra = revolution_axis(P, Nrep, Wp)
    if ra is None:
        return None
    a, c = ra
    na = float(np.linalg.norm(a))
    if na < 1e-9:
        return None
    a = a / na
    t = (P - c) @ a
    rho = np.linalg.norm((P - c) - np.outer(t, a), axis=1)
    if t.max() - t.min() < 1e-9 or len(t) < 4:
        return None
    try:
        slope, r0 = np.polyfit(t, rho, 1)
    except Exception:
        return None
    if not (np.isfinite(r0) and np.isfinite(slope)) or abs(slope) > 3.0:
        return None
    # ⚠️ the axis's reference point can fall beyond the cone's apex, and
    # there the "radius at t=0" is NEGATIVE: it's not a wrong fit, it's just
    # an inconvenient origin. The origin is moved to the middle of the data.
    tm = 0.5 * float(t.min() + t.max())
    c = c + tm * a
    r0 = float(r0 + slope * tm)
    if r0 <= 1e-6:
        return None
    q = Prim(AXIAL, c, a, float(r0), float(slope))
    q.rms = float(np.sqrt(np.mean(q.dist(P) ** 2)))
    return q


def _tangent_cones(cyl: "Prim", P: np.ndarray, keep: int = 40) -> List[Prim]:
    """
    Cones osculating a cylinder along the ruling through the data's middle:
    same tangent plane, same normal curvature across the ruling (the cone's
    is cos(alpha)/rho, the cylinder's 1/r), for a ladder of semi-angles on
    both sides. Over the few degrees a cylinder covers by mistake the true
    cone is one of them to within its curvature along the band. Returned
    closest to the points first (at most `keep`), as starting points for LM.
    """
    if cyl is None or cyl.kind != AXIAL or len(P) < 6:
        return []
    a_c = cyl.axis / np.linalg.norm(cyl.axis)
    x0 = P[int(np.argmin(np.linalg.norm(P - P.mean(axis=0), axis=1)))]
    c0 = cyl.center + float((x0 - cyl.center) @ a_c) * a_c
    n = x0 - c0
    nn = float(np.linalg.norm(n))
    if nn < 1e-12:
        return []
    n = n / nn
    out = []
    for deg in range(5, 90, 5):
        al = math.radians(deg)
        for sg in (1.0, -1.0):
            ax = math.cos(al) * a_c + sg * math.sin(al) * n
            ax = ax / np.linalg.norm(ax)
            q = Prim(AXIAL, c0.copy(), ax, float(cyl.r0 / math.cos(al)), float(-sg * math.tan(al)))
            out.append((float(np.abs(q.dist(P)).max()), q))
    out.sort(key=lambda h: h[0])
    return [q for _, q in out[:keep]]


def revolution_axis(P: np.ndarray, N: np.ndarray, W: np.ndarray):
    """
    Axis of a surface of revolution, in closed form.

    For ANY surface of revolution (cylinder, cone, sphere, torus) the
    normal at a point has no tangential component:  n . (a x (p - c)) = 0.
    Written as  a.(p x n) = (a x c).n , it's LINEAR and homogeneous in
    (a, a x c): the axis comes out of the SVD, with no seeding and no
    degenerate cases. It's much more robust than the normals' covariance
    on thin strips.
    """
    if len(P) < 6:
        return None
    A = np.column_stack([np.cross(P, N), -N]) * np.sqrt(np.maximum(W, 1e-12))[:, None]
    try:
        _, _, Vt = np.linalg.svd(A, full_matrices=False)
    except np.linalg.LinAlgError:
        return None
    m, g = Vt[-1][:3], Vt[-1][3:]
    nm = float(np.linalg.norm(m))
    if nm < 1e-9:
        return None
    m = m / nm
    return m, -np.cross(m, g / nm)


def fit_torus(P: np.ndarray, N: np.ndarray, W: np.ndarray) -> Optional[Prim]:
    """
    Torus: the FILLET ALONG A CURVED EDGE.

    ⚠️ Without this primitive a real mechanical part won't convert. Every
    chamfer or fillet around a hole, a hub or a rounded edge is a TORUS,
    not a cylinder: on its triangles the best cylinder is off by a tenth of
    a millimeter and the region gets expelled every pass. What stays
    tessellated are exactly the round edges, which are the ones you see.
    In the meridian plane (rho, z) the torus's profile is a CIRCLE: axis
    from the SVD, then a Taubin circle on the profile.
    """
    return _torus_on_axis(P, revolution_axis(P, N, W))


def _torus_on_axis(P: np.ndarray, q) -> Optional[Prim]:
    """the torus around the axis q = (a, c) through P: its profile circle"""
    if q is None:
        return None
    a, c = q
    d = P - c
    z = d @ a
    rho = np.linalg.norm(d - np.outer(z, a), axis=1)
    try:
        R, z0, r = taubin_circle(rho, z)
    except Exception:
        return None
    if not (np.isfinite(R) and np.isfinite(r) and np.isfinite(z0)):
        return None
    if r <= 1e-9 or R <= 1e-9:
        return None
    if R < 0.15 * r or R > 60.0 * r:
        return None  # degenerates into a sphere or a cylinder
    p = Prim(TORUS, c + z0 * a, a, float(R), 0.0, float(r))
    p.rms = float(np.sqrt(np.mean(p.dist(P) ** 2)))
    return p


# --- 5.4bis  the FREE-FORM surface --------------------------------------------
# ⚠️ WHY IT'S NEEDED. A chamfer or fillet running along a CURVED edge is
# neither a cone nor a torus: it's a blending surface that the CAD writes
# as a B-spline. The primitive fit splits it into dozens of 10-degree
# osculating little cylinders, each with a jagged outline: those are
# exactly the "faces with too many sides" you see in the finished part.
# Here the patch is taken WHOLE and approximated with a least-squares
# tensor B-spline. It's not a compromise on precision: unlike a quadric, a
# B-spline has as many degrees of freedom as it needs, and on these
# patches it reaches a hundredth of the tolerance the little cylinders were
# barely passing with. One face instead of forty, and closer to the mesh.
#
# The surface is a HEIGHT FIELD over a base plane:
#     S(u, v) = C + u*X + v*Y + h(u, v)*Z
# so (u, v) are Cartesian coordinates on the base plane and the
# parametrization matches the one SurfParam uses for quadrics. It only
# holds for patches that don't fold back onto the base plane: the check is
# the normals' tilt (past ~70 degrees the patch is rejected and stays
# tessellated).

_BS_DEG = 3


def _bs_knots(t0: float, t1: float, n: int, deg: int = _BS_DEG) -> np.ndarray:
    """Uniform clamped knots for n poles of degree deg (full vector)."""
    inner = np.linspace(t0, t1, n - deg + 1)
    return np.concatenate([np.full(deg, t0), inner, np.full(deg, t1)])


def _bs_basis(t: np.ndarray, kv: np.ndarray, n: int, deg: int = _BS_DEG) -> np.ndarray:
    """(len(t), n) matrix of B-spline basis functions (Cox-de Boor recurrence)."""
    t = np.clip(np.asarray(t, float), kv[0], kv[-1])
    N = np.zeros((len(t), n + deg))
    idx = np.clip(np.searchsorted(kv, t, side="right") - 1, deg, n - 1)
    N[np.arange(len(t)), idx] = 1.0
    for d in range(1, deg + 1):
        Nn = np.zeros_like(N)
        for i in range(n + deg - d):
            d1 = kv[i + d] - kv[i]
            d2 = kv[i + d + 1] - kv[i + 1]
            a = (t - kv[i]) / d1 * N[:, i] if d1 > 0 else 0.0
            b = (kv[i + d + 1] - t) / d2 * N[:, i + 1] if d2 > 0 else 0.0
            Nn[:, i] = a + b
        N = Nn
    return N[:, :n]


def _bs_greville(kv: np.ndarray, n: int, deg: int = _BS_DEG) -> np.ndarray:
    """Greville abscissae: with the poles placed there the B-spline reproduces t."""
    return np.array([kv[i + 1 : i + deg + 1].mean() for i in range(n)])


def _d2_matrix(n: int) -> np.ndarray:
    if n < 3:
        return np.zeros((0, n))
    D = np.zeros((n - 2, n))
    for i in range(n - 2):
        D[i, i], D[i, i + 1], D[i, i + 2] = 1.0, -2.0, 1.0
    return D


@dataclass
class FreeForm:
    """B-spline height field over a plane: S(u,v) = C + uX + vY + h(u,v)Z."""

    C: np.ndarray
    X: np.ndarray
    Y: np.ndarray
    Z: np.ndarray
    poles: np.ndarray  # (nu, nv): pole heights
    ku: np.ndarray
    kv: np.ndarray

    def height(self, u, v) -> np.ndarray:
        u = np.atleast_1d(np.asarray(u, float))
        v = np.atleast_1d(np.asarray(v, float))
        if _ff_height_nb is not None:
            return _ff_height_nb(u, v, self.poles, self.ku, self.kv, _BS_DEG)
        Bu = _bs_basis(u, self.ku, self.poles.shape[0])
        Bv = _bs_basis(v, self.kv, self.poles.shape[1])
        return np.einsum("ni,ij,nj->n", Bu, self.poles, Bv)

    def uv(self, P: np.ndarray):
        d = np.atleast_2d(P) - self.C
        return d @ self.X, d @ self.Y

    def point(self, u, v) -> np.ndarray:
        u = np.atleast_1d(np.asarray(u, float))
        v = np.atleast_1d(np.asarray(v, float))
        return self.C + u[:, None] * self.X + v[:, None] * self.Y + self.height(u, v)[:, None] * self.Z

    def _grad(self, u, v):
        h = 1e-4 * max(float(self.ku[-1] - self.ku[0]), 1e-9)
        return ((self.height(u + h, v) - self.height(u - h, v)) / (2.0 * h), (self.height(u, v + h) - self.height(u, v - h)) / (2.0 * h))

    def foot(self, P: np.ndarray, iters: int = 5):
        """
        (u, v) of the CLOSEST point of the surface, not of the one straight
        below (uv): Gauss-Newton from the vertical foot, a point kept only
        where its distance went down.
        ⚠️ A PCURVE MADE FROM THE VERTICAL FOOT MEASURES THE VERTICAL GAP. An
        edge's tolerance is |C(t) - S(pcurve(t))|, and with the point below
        that is the gap along Z: on a flank at 60-70 degrees from the base
        plane two to three times the true distance - test17's slot ends,
        whose spline sits 0.02 off a chord, got edges of 0.05-0.085 against
        a ceiling of 0.035 and were refused.
        """
        d = np.atleast_2d(P) - self.C
        x, y, z = d @ self.X, d @ self.Y, d @ self.Z
        u, v = x.copy(), y.copy()
        r2 = (z - self.height(u, v)) ** 2
        for _ in range(iters):
            h = self.height(u, v)
            gu, gv = self._grad(u, v)
            ru, rv, rz = u - x, v - y, h - z
            a, b, c = 1.0 + gu * gu, gu * gv, 1.0 + gv * gv
            fu, fv = ru + rz * gu, rv + rz * gv
            det = np.maximum(a * c - b * b, 1e-300)
            un = u - (c * fu - b * fv) / det
            vn = v - (a * fv - b * fu) / det
            rn = (un - x) ** 2 + (vn - y) ** 2 + (self.height(un, vn) - z) ** 2
            ok = rn < r2
            if not ok.any():
                break
            u, v, r2 = np.where(ok, un, u), np.where(ok, vn, v), np.where(ok, rn, r2)
        return u, v

    def dist(self, P: np.ndarray) -> np.ndarray:
        """
        (Signed) PERPENDICULAR distance from the surface.
        ⚠️ The deviation along Z would only be fine for a flat patch: on a
        strip tilted 70 degrees it overestimates threefold, and a
        comparison between two surfaces measured that way means nothing.
        It's corrected with the cosine of the local slope, which is exact
        to first order - and we need microns on slopes that change plane.
        """
        d = np.atleast_2d(P) - self.C
        u, v = d @ self.X, d @ self.Y
        dz = (d @ self.Z) - self.height(u, v)
        gu, gv = self._grad(u, v)
        return dz / np.sqrt(1.0 + gu * gu + gv * gv)

    def normal_at(self, P: np.ndarray) -> np.ndarray:
        u, v = self.uv(P)
        gu, gv = self._grad(u, v)
        n = -gu[:, None] * self.X - gv[:, None] * self.Y + np.ones((len(np.atleast_1d(u)), 1)) * self.Z
        return n / np.maximum(np.linalg.norm(n, axis=1), 1e-12)[:, None]

    def geom(self):
        """Geom_BSplineSurface with the SAME parametrization (poles at the Greville points)."""
        nu, nv = self.poles.shape
        gu = _bs_greville(self.ku, nu)
        gv = _bs_greville(self.kv, nv)
        arr = TColgp_Array2OfPnt(1, nu, 1, nv)
        for i in range(nu):
            for j in range(nv):
                q = self.C + gu[i] * self.X + gv[j] * self.Y + self.poles[i, j] * self.Z
                arr.SetValue(i + 1, j + 1, gp_Pnt(float(q[0]), float(q[1]), float(q[2])))

        def _kn(kk):
            vals = np.unique(np.round(kk, 12))
            ka = TColStd_Array1OfReal(1, len(vals))
            ma = TColStd_Array1OfInteger(1, len(vals))
            for i, t in enumerate(vals):
                ka.SetValue(i + 1, float(t))
                ma.SetValue(i + 1, int((np.abs(kk - t) < 1e-12).sum()))
            return ka, ma

        kau, mau = _kn(self.ku)
        kav, mav = _kn(self.kv)
        return Geom_BSplineSurface(arr, kau, kav, mau, mav, _BS_DEG, _BS_DEG, False, False)


def _free_tame(ff: "FreeForm", x, y, z, ngrid: int = 25) -> bool:
    """The surface doesn't rear up BETWEEN the data points: a grid is
    sampled and only the nodes with nearby data are checked (outside the
    patch the spline is free to go wherever, nobody uses it there)."""
    ex, ey = float(np.ptp(x)), float(np.ptp(y))
    hz = float(np.ptp(z))
    gx = np.linspace(x.min(), x.max(), ngrid)
    gy = np.linspace(y.min(), y.max(), ngrid)
    GX, GY = np.meshgrid(gx, gy, indexing="ij")
    d2 = ((GX.ravel()[:, None] - x[None, :]) ** 2 + (GY.ravel()[:, None] - y[None, :]) ** 2).min(axis=1)
    rad = (1.5 * max(ex / ngrid, ey / ngrid)) ** 2
    m = d2 <= rad
    if not m.any():
        return True
    H = ff.height(GX.ravel()[m], GY.ravel()[m])
    lim = 0.5 * hz + 1e-6
    return bool(H.max() <= z.max() + lim and H.min() >= z.min() - lim)


def fit_free(
    P: np.ndarray,
    Nrep: np.ndarray,
    tol: float,
    check: Optional[np.ndarray] = None,
    check_tol: Optional[float] = None,
    max_tilt_deg: float = 70.0,
    soft: Optional[np.ndarray] = None,
    soft_w: float = 0.05,
    bnd: Optional[np.ndarray] = None,
    bnd_w: float = 0.0,
    pull: bool = False,
    edge: Optional[np.ndarray] = None,
    edge_tol: float = math.inf,
) -> Optional[Prim]:
    """
    Least-squares B-spline over a point cloud with normals.

    tol       : maximum deviation allowed on the mesh's VERTICES.
    check     : points INSIDE the facets (centroids and side midpoints).
    check_tol : how far those are allowed to be.
    soft      : points INSIDE the facets used as WEAK data (weight soft_w).
    bnd       : points along the face's future EDGES (weight bnd_w), inside
                the grid even where they leave the vertices' footprint (see
                Engine._refit_to_boundary).
    edge      : points along those edges as close as they will be measured;
                a grid that stands further than edge_tol from one is passed
                over for the next (the first that held the vertices and the
                facets stood 0.030 off test12's wall's edges for a ceiling
                of 0.029, the sparser bnd points seeing 0.016).
    pull      : a fit that misses the vertices by less than four tolerances
                is done again, up to four times, with the soft points moved
                onto the surface just found (see _fill_chords: the facets
                give the shape, the vertices take it home). Held along all
                its facets' sides, the 403-facet wall of test12's hole
                stopped at 7.4e-4 of 6.9e-4 with 14x23 poles.

    ⚠️ A FAN-TESSELLATED BAND HAS NO VERTEX INSIDE. A chamfer running
    around a corner whose wall is tilted against the floor is a RULED
    surface (the CAD writes it as a B-spline ruled in one direction), and
    the tessellator covers it with a fan of long triangles whose vertices
    sit only on the two rails. The grid spans the band's bounding
    rectangle, so across the band the poles see no data at all: with the
    vertices alone, test0's 1.4 mm band around an R3 corner would not go
    below 6.5e-4 on the vertices with 5x5 poles (the cap), and with more
    poles it wobbles by 8e-3 between the rails. The facets themselves say
    where the surface is between the rails, to within their sag: as weak
    data (1/20 of a vertex) they hold the spline across the band without
    pulling it off the vertices - 6x8 poles, 3.7e-4 on the vertices and
    4.4e-3 in the facets, which is the sag of the rails' own chords.

    ⚠️ THE VERTICES TELL YOU NOTHING. A B-spline with enough poles passes
    through every vertex and does whatever it wants between one vertex and
    the next: on a test4 patch, 19x17 poles give 9e-05 on the vertices and
    7.6e-02 (seventy-five times the tolerance) in between. The two knobs
    are the grid's DENSITY and the REGULARIZATION, and they don't pull the
    same way: more poles bring the vertices closer and make it wobble, more
    regularization smooths and pushes it away. Here both are tried and the
    combination that passes the test even IN THE EMPTY SPACES is kept, the
    sparsest one possible. If none passes, None is returned: better
    tessellated than invented.
    """
    P = np.unique(np.round(np.asarray(P, float), 9), axis=0)
    # with the facets as weak data the band is covered even between the
    # rails: 20 vertices around a corner are enough (test0's R3 corners
    # have 27); without them 30 stays the floor
    n_soft = 0 if soft is None else len(soft)
    if len(P) < (20 if n_soft >= 2 * len(P) else 30):
        return None
    pl = fit_plane(P)
    if pl is None:
        return None
    Z = pl.axis / np.linalg.norm(pl.axis)
    Nrep = np.atleast_2d(np.asarray(Nrep, float))
    if float(np.sum(Nrep @ Z)) < 0.0:
        Z = -Z
    ct = Nrep @ Z
    if float(np.quantile(ct, 0.02)) < math.cos(math.radians(max_tilt_deg)):
        # ⚠️ THE LEAST-SQUARES PLANE ISN'T THE LEAST-TILTED VIEW. On a lopsided
        # patch (test12: a 60 mm2 B-spline face turning 140 degrees, more on
        # one side) its normal leaves the steep side at 76 degrees while the
        # axis of the normals' narrowest cone sees every facet within 70:
        # pushed toward the most tilted normals until they stop improving.
        Zb, qb = Z, float(np.quantile(ct, 0.02))
        Zc = Nrep.sum(axis=0)
        Zc = Zc / max(float(np.linalg.norm(Zc)), 1e-12)
        step = 0.5
        for _ in range(40):
            c_ = Nrep @ Zc
            q_ = float(np.quantile(c_, 0.02))
            if q_ > qb:
                Zb, qb = Zc, q_
            low = Nrep[c_ <= q_]
            Zn = Zc + step * (low.mean(axis=0) - Zc)
            Zc = Zn / max(float(np.linalg.norm(Zn)), 1e-12)
            step *= 0.85
        Z = Zb
        ct = Nrep @ Z
    if float(np.quantile(ct, 0.02)) < math.cos(math.radians(max_tilt_deg)):
        return None  # the patch folds back on itself
    X, Y = ortho_frame(Z)
    C = P.mean(axis=0)
    d = P - C
    x, y, z = d @ X, d @ Y, d @ Z
    ex, ey = float(np.ptp(x)), float(np.ptp(y))
    if min(ex, ey) < 1e-9:
        return None
    x0, x1 = x.min() - 0.06 * ex, x.max() + 0.06 * ex
    y0, y1 = y.min() - 0.06 * ey, y.max() + 0.06 * ey
    if bnd is not None and len(bnd) and bnd_w > 0.0:
        db = np.atleast_2d(np.asarray(bnd, float)) - C
        xb, yb, zb = db @ X, db @ Y, db @ Z
        x0, x1 = min(x0, float(xb.min()) - 0.02 * ex), max(x1, float(xb.max()) + 0.02 * ex)
        y0, y1 = min(y0, float(yb.min()) - 0.02 * ey), max(y1, float(yb.max()) + 0.02 * ey)
    else:
        xb = yb = zb = np.zeros(0)
    S = np.zeros((0, 3)) if soft is None else np.atleast_2d(np.asarray(soft, float))
    if S.size:
        ds = S - C
        xs, ys, zs = ds @ X, ds @ Y, ds @ Z
        # outside the vertices' footprint the soft points would move the knots' span
        ms = (xs >= x0) & (xs <= x1) & (ys >= y0) & (ys <= y1)
        xs, ys, zs = xs[ms], ys[ms], zs[ms]
    else:
        xs = ys = zs = np.zeros(0)
    nmax2 = max(16, (len(P) + len(xs)) // 2)
    # ⚠️ THE GRID MUST BE SCALED TO THE PATCH. A SQUARE grid on a 1.4 x 4.3
    # mm strip puts the poles 0.16 mm apart crosswise, where the data sits
    # 0.3 mm apart: under-determined, and the spline wobbles. With square
    # cells - same degrees of freedom, well distributed - the same patch
    # fits to 2.6e-04 with no wave.
    rat = math.sqrt(max(ex, 1e-9) / max(ey, 1e-9))
    best = None
    for n in (5, 7, 9, 11, 14, 18):
        nu = max(4, int(round(n * rat)))
        nv = max(4, int(round(n / rat)))
        if nu * nv > nmax2:
            break
        try:
            ku = _bs_knots(x0, x1, nu)
            kv = _bs_knots(y0, y1, nv)
            Bu = _bs_basis(x, ku, nu)
            Bv = _bs_basis(y, kv, nv)
            A = (Bu[:, :, None] * Bv[:, None, :]).reshape(len(P), nu * nv)
            Du, Dv = _d2_matrix(nu), _d2_matrix(nv)
            Rg = np.vstack([np.kron(Du, np.eye(nv)), np.kron(np.eye(nu), Dv)])
            sc = float(np.linalg.norm(A)) / max(float(np.linalg.norm(Rg)), 1e-12)
            AtA = A.T @ A
            Atz = A.T @ z
            if len(xs):
                As = (_bs_basis(xs, ku, nu)[:, :, None] * _bs_basis(ys, kv, nv)[:, None, :]).reshape(len(xs), nu * nv)
                AtA = AtA + soft_w**2 * (As.T @ As)
                Atz = Atz + soft_w**2 * (As.T @ zs)
            if len(xb):
                Ab = (_bs_basis(xb, ku, nu)[:, :, None] * _bs_basis(yb, kv, nv)[:, None, :]).reshape(len(xb), nu * nv)
                AtA = AtA + bnd_w**2 * (Ab.T @ Ab)
                Atz = Atz + bnd_w**2 * (Ab.T @ zb)
            RtR = Rg.T @ Rg
            I = np.eye(nu * nv)
        except Exception:
            continue
        for lam in (1e-4, 1e-3, 1e-5, 1e-6, 1e-8):
            try:
                c = np.linalg.solve(AtA + (lam * sc**2) * RtR + 1e-10 * I, Atz).reshape(nu, nv)
            except Exception:
                continue
            ff = FreeForm(C, X, Y, Z, c, ku, kv)
            if pull and len(xs) and tol < float(np.abs(ff.dist(P)).max()) <= 4.0 * tol:
                try:
                    for _ in range(4):
                        Atz2 = A.T @ z + soft_w**2 * (As.T @ (As @ c.reshape(-1)))
                        if len(xb):
                            Atz2 = Atz2 + bnd_w**2 * (Ab.T @ zb)
                        c = np.linalg.solve(AtA + (lam * sc**2) * RtR + 1e-10 * I, Atz2).reshape(nu, nv)
                        ff = FreeForm(C, X, Y, Z, c, ku, kv)
                        if float(np.abs(ff.dist(P)).max()) <= tol:
                            break
                except Exception:
                    continue
            if float(np.abs(ff.dist(P)).max()) > tol:
                continue
            if not _free_tame(ff, x, y, z):
                continue
            if edge is not None and len(edge) and float(np.abs(ff.dist(edge)).max()) > edge_tol:
                continue
            pr = Prim(FREE, C, Z, 0.0, 0.0, 0.0, float(np.abs(ff.dist(P)).max()))
            pr.free = ff
            if check is None or not len(check):
                return pr
            cr = float(np.abs(ff.dist(np.asarray(check, float))).max())
            if best is None or cr < best[0]:
                best = (cr, pr)
            if check_tol is not None and cr <= check_tol:
                return pr
    if best is not None and check_tol is not None and best[0] <= check_tol:
        return best[1]
    return None


def _fit_ellipse_wall(P: np.ndarray, Nrep: np.ndarray, d: np.ndarray, X: np.ndarray, Z: np.ndarray, tol: float, check, check_tol) -> Optional[Prim]:
    """
    An arc of an ellipse swept along d, up to a half turn and a little: fit_extrusion's height field can't stand up
    where the ellipse meets a straight side (P: one row per row of Nrep; X, Z: the profile's plane). Only an exact one,
    seven profile points or more within a tenth of tol: SketchUp's stretched circles, the ends of shovel4's 130 slots,
    whose first and last strips stayed planes of their own, four to a slot. None otherwise.
    """
    C = P.mean(axis=0)
    q = np.c_[(P - C) @ X, (P - C) @ Z]
    # (a strip's two ends: a vertex between them is on the chord, not on the curve)
    N2 = np.c_[Nrep @ X, Nrep @ Z]
    turn = np.arctan2(N2[:, 0], N2[:, 1])  # (from Z: under 100 degrees)
    by = np.argsort(turn, kind="stable")
    strip = np.zeros(len(turn), int)
    strip[by] = np.r_[0, np.cumsum(np.diff(turn[by]) > math.radians(0.3))]
    ends = []
    for k in range(int(strip.max()) + 1):
        m = np.flatnonzero(strip == k)
        t = q[m] @ np.array([-N2[m[0], 1], N2[m[0], 0]])
        ends += [m[int(np.argmin(t))], m[int(np.argmax(t))]]
    q = q[ends]
    q = q[[i for i in range(len(q)) if i == 0 or float(np.linalg.norm(q[:i] - q[i], axis=1).min()) > 0.1 * tol]]
    if len(q) < 7:
        return None
    c0, sc = q.mean(axis=0), float(np.abs(q - q.mean(axis=0)).max())
    x, z = ((q - c0) / sc).T
    a, b, c, f, g, h = np.linalg.svd(np.c_[x * x, x * z, z * z, x, z, np.ones(len(x))])[2][-1]
    M = np.array([[a, 0.5 * b], [0.5 * b, c]])
    if 4.0 * a * c - b * b <= 1e-9:
        return None
    o = np.linalg.solve(2.0 * M, [-f, -g])
    w, U = np.linalg.eigh(M / -(h + 0.5 * float(np.array([f, g]) @ o)))
    if w[0] <= 0.0 or w[0] < 0.0025 * w[1]:  # (no ellipse, or flatter than 20 to 1)
        return None
    ax = sc / np.sqrt(w)
    if abs(float(ax[0] - ax[1])) <= tol:  # (a circle: cut in arcs under 70 degrees each a cylinder, as ever)
        return None
    o = c0 + sc * o

    def near(r):
        """(parameter, distance) of the ellipse's nearest point"""
        e = (r - o) @ U
        t = np.arctan2(e[:, 1] / ax[1], e[:, 0] / ax[0])
        for _ in range(12):
            ct, st = np.cos(t), np.sin(t)
            dx, dy = ax[0] * ct - e[:, 0], ax[1] * st - e[:, 1]
            g1 = -ax[0] * st * dx + ax[1] * ct * dy
            g2 = np.maximum((ax[0] * st) ** 2 + (ax[1] * ct) ** 2 - ax[0] * ct * dx - ax[1] * st * dy, 1e-3 * ax.min() ** 2)
            t = t - np.clip(g1 / g2, -0.3, 0.3)
        return t, np.hypot(ax[0] * np.cos(t) - e[:, 0], ax[1] * np.sin(t) - e[:, 1])

    t, dev = near(q)
    if float(dev.max()) > 0.1 * tol:
        return None
    t = np.sort(t % (2.0 * math.pi))
    gap = np.diff(np.r_[t, t[0] + 2.0 * math.pi])
    k = int(np.argmax(gap))
    span = 2.0 * math.pi - float(gap[k])
    if span > math.radians(200.0):
        return None
    t0, t1 = t[(k + 1) % len(t)] - 0.06 * span, t[(k + 1) % len(t)] + 1.06 * span
    n = _BS_DEG + max(4, int(math.ceil(math.degrees(t1 - t0) / 8.0)))
    y = (P - C) @ d
    ey = float(np.ptp(y))
    r_ = float(ax.mean())
    ku, kv = _bs_knots(t0 * r_, t1 * r_, n), _bs_knots(y.min() - 0.06 * ey, y.max() + 0.06 * ey, 4)
    ts = np.linspace(t0, t1, 8 * n)
    curve = o + np.c_[ax[0] * np.cos(ts), ax[1] * np.sin(ts)] @ U.T
    pl = np.linalg.lstsq(_bs_basis(ts * r_, ku, n), curve, rcond=None)[0]
    line = C + pl[:, :1] * X + pl[:, 1:] * Z
    S = SplineSurf(line[:, None, :] + _bs_greville(kv, 4)[None, :, None] * d, ku, kv, local=True)
    pr = Prim(FREE, C, Z, 0.0, 0.0, 0.0, float(dev.max()))
    pr.free = S
    if check is not None and len(check) and check_tol is not None and float(np.abs(S.dist(np.asarray(check, float))).max()) > check_tol:
        return None
    return pr


def fit_extrusion(P: np.ndarray, Nrep: np.ndarray, d: np.ndarray, tol: float, check: Optional[np.ndarray] = None, check_tol: Optional[float] = None, max_tilt_deg: float = 70.0, max_radius: float = math.inf, spline: bool = True) -> Optional[Prim]:
    """
    A B-spline profile swept along d: the wall of an extruded sketch.

    ⚠️ AN EXTRUDED SPLINE IS NOT A QUADRIC, AND IT ISN'T A BLEND EITHER.
    A pocket or a boss drawn with a spline outline (test9's whole outer
    wall, the letters of the embossed text on test8 and test9) is a
    surface of linear extrusion: the tessellator cuts it into planar
    strips along the rulings, with every crease parallel to d. No
    cylinder holds more than a strip or two (the curvature changes along
    the outline), and _blend_patches never sees it (no quadric fragment
    in the section): it stayed as 3 to 14 planar faces per curved stretch,
    591 faces on test9.
    The profile is a height field h(u) over the chord, fitted in 1D (a
    strip has vertices only on its two rims, which project onto the SAME
    profile point: a 2D fit would have nothing across the band), then
    swept along d as a FreeForm whose poles don't change along v - the
    exact extrusion, in the representation the engine already converts.
    None when it doesn't hold within tol on the vertices and check_tol in
    the facets' interior: better tessellated than invented.
    ⚠️ A CIRCLE FIRST. A slot end or a small bore cut into three or four
    strips is a cylinder the seeds can't see: five unknowns against the
    handful of vertices, and the DOF filter rightly drops the fit. With
    the axis known from the creases the circle has three unknowns in the
    profile plane, and the cylinder is what the CAD had (test6: twelve
    such bands would otherwise have become B-splines).
    """
    P_all = np.asarray(P, float)  # one row per Nrep row
    P = np.unique(np.round(P_all, 9), axis=0)
    Nrep = np.atleast_2d(np.asarray(Nrep, float))
    d = np.asarray(d, float) / np.linalg.norm(d)
    Nt = Nrep - np.outer(Nrep @ d, d)
    Z = Nt.sum(axis=0)
    if float(np.linalg.norm(Z)) < 1e-9:
        return None
    Z = Z / np.linalg.norm(Z)
    ct = Nrep @ Z
    if float(ct.min()) < math.cos(math.radians(max_tilt_deg)):
        # the profile folds back on itself, or nearly
        return _fit_ellipse_wall(P_all, Nrep, d, np.cross(d, Z), Z, tol, check, check_tol) if spline and float(ct.min()) > math.cos(math.radians(100.0)) else None
    Y = d
    X = np.cross(Y, Z)
    X = X / np.linalg.norm(X)
    C = P.mean(axis=0)
    D = P - C
    x, y, z = D @ X, D @ Y, D @ Z
    ex, ey = float(np.ptp(x)), float(np.ptp(y))
    if ex < 1e-9 or ey < 1e-9:
        return None
    xu = np.unique(np.round(x, 7))
    if len(xu) < 4:
        return None
    prof = np.unique(np.round(np.c_[x, z], 9), axis=0)
    if len(prof) >= 4:
        try:
            cx, cz, r = taubin_circle(prof[:, 0], prof[:, 1])
        except Exception:
            r = math.inf
        # ⚠️ PAST THE RADIUS CAP ONLY WHEN THE VERTICES SIT ON THE ARC.
        # test9's bottom outline is two CAD arcs, r 248.5 and r 381.8, three
        # strips each, vertices on them within 1e-5: over the cap (1.5 diag,
        # 222 mm), both went into one B-spline. A band is curved by its
        # creases, so a big circle isn't a plane in disguise - but only an
        # exact one is trusted (EXTRUDE_EXACT_R caps, 0.1 tol on the vertices).
        if np.isfinite(r) and 0.0 < r <= EXTRUDE_EXACT_R * max_radius:
            cyl = Prim(AXIAL, C + cx * X + cz * Z, Y.copy(), float(r), 0.0)
            if r <= max_radius:
                # (past it the axis IS d: at r 400 a tilt of 0.01 degrees turns
                # the rims into ellipses (test9), so the profile circle is kept)
                cyl = lm_refine(cyl, P, fix_r=None)
            if cyl is not None and abs(cyl.slope) < 1e-9 and float(np.abs(cyl.axis @ Y)) >= math.cos(math.radians(1.0)):
                cyl.slope = 0.0
                dm = float(np.abs(cyl.dist(P)).max())
                ok = dm <= (tol if cyl.r0 <= max_radius else 0.1 * tol) and normal_deviation(cyl, P_all, Nrep) <= 10.0
                if ok and check is not None and len(check) and check_tol is not None:
                    ok = float(np.abs(cyl.dist(np.asarray(check, float))).max()) <= check_tol
                if ok:
                    cyl.rms = float(np.sqrt(np.mean(cyl.dist(P) ** 2)))
                    return cyl
    if not spline:
        return None  # --no-free: circular profiles only
    x0, x1 = x.min() - 0.06 * ex, x.max() + 0.06 * ex
    y0, y1 = y.min() - 0.06 * ey, y.max() + 0.06 * ey
    kv = _bs_knots(y0, y1, 4)
    for nu in (4, 5, 6, 8, 10, 13, 16, 20, 25, 32, 40):
        if nu > len(xu) + 2:
            break
        ku = _bs_knots(x0, x1, nu)
        try:
            B = _bs_basis(x, ku, nu)
            Du = _d2_matrix(nu)
            sc = float(np.linalg.norm(B)) / max(float(np.linalg.norm(Du)), 1e-12)
            BtB, Btz, RtR = B.T @ B, B.T @ z, Du.T @ Du
        except Exception:
            continue
        for lam in (1e-4, 1e-5, 1e-6, 1e-8):
            try:
                c = np.linalg.solve(BtB + (lam * sc**2) * RtR + 1e-10 * np.eye(nu), Btz)
            except Exception:
                continue
            ff = FreeForm(C, X, Y, Z, np.repeat(c[:, None], 4, axis=1), ku, kv)
            dv = float(np.abs(ff.dist(P)).max())
            if dv > tol or not _free_tame(ff, x, y, z):
                continue
            pr = Prim(FREE, C, Z, 0.0, 0.0, 0.0, dv)
            pr.free = ff
            if check is None or not len(check) or check_tol is None:
                return pr
            if float(np.abs(ff.dist(np.asarray(check, float))).max()) <= check_tol:
                return pr
    return None


# --- 5.3b'  helical sweeps (threads) ------------------------------------------
#
# ⚠️ A THREAD IS NEITHER A QUADRIC NOR AN EXTRUSION. Its flanks are the
# profile swept by a SCREW motion (turn and advance together): every facet
# of a flank is cut a few degrees across, and each strip sits on SOME cylinder,
# sphere or B-spline patch within the tolerance - test15's internal thread
# (4.4 turns, pitch 2.14) came out as 190 of them, a sphere here, a 9-degree
# cylinder there, 3,400 triangles in between, and test17's as 1,800
# triangles. A surface swept by a screw is recognized from its normals: the
# screw's velocity v(x) = a x (x - c) + h a is tangent to it everywhere,
# n . v = 0, LINEAR in the six numbers (a, c x a + h a) - the smallest
# eigenvector of the facets' line coordinates (n, x x n) gives axis, point
# and pitch at once (Pottmann's kinematic surfaces). A plane, a cylinder, a
# sphere fit several motions, a surface of revolution a pure rotation (h = 0),
# an extrusion a pure translation; only a helical surface leaves one with a
# real pitch. In screw coordinates (rho, zeta = t - h theta, theta unwrapped
# along the strip) a flank collapses onto its profile: a straight segment
# for a V or trapezoidal thread, a vertical one for the crest and root
# cylinders.


def _screw_fit(X: np.ndarray, N: np.ndarray, W: np.ndarray):
    """Least-squares screw through facets (centroids X, normals N, weights W):
    (axis, point on it, pitch per radian, residual, second residual) or None.
    The residuals are the normals' sine against the screw's velocity: one
    small and the next one not means ONE motion explains the facets."""
    X0 = X.mean(axis=0)
    sc = float(np.sqrt(np.mean(np.sum((X - X0) ** 2, axis=1)))) or 1.0
    Y = (X - X0) / sc
    L = np.c_[N, np.cross(Y, N)] * np.sqrt(W)[:, None]
    w, U = np.linalg.eigh(L.T @ L)
    cb, ab = U[:3, 0], U[3:, 0]
    na = float(np.linalg.norm(ab))
    if na < 1e-9:
        return None
    a = ab / na
    h = float(ab @ cb) / na**2 * sc
    c = X0 + np.cross(ab, cb) / na**2 * sc
    w = np.maximum(w, 0.0) / float(W.sum())
    return a, c, h, float(np.sqrt(w[0])), float(np.sqrt(w[1]))


def _screw_unwrap(topo, comp, a, c, e1, e2, prev=None):
    """theta at every vertex of the facets comp, continuous along them (one
    breadth-first walk); (theta, clashes) - a clash is an edge where the walk
    comes back a turn off: a ring around the axis, not a strip. With prev the
    angles are moved continuously from those (a slightly different screw)."""
    fv = {i: sorted({v for e in topo.f_edges[i] for v in topo.e_verts[e]}) for i in comp}
    vf = defaultdict(list)
    for i in comp:
        for v in fv[i]:
            vf[v].append(i)
    vs = list(vf)
    P = topo.vpos[vs] - c
    raw = dict(zip(vs, np.arctan2(P @ e2, P @ e1).tolist()))
    tp = 2.0 * math.pi
    if prev is not None:
        return {v: prev[v] + ((raw[v] - prev[v] + math.pi) % tp - math.pi) for v in vs}, 0
    th: Dict[int, float] = {}
    bad = 0
    for v0 in vs:
        if v0 in th:
            continue
        th[v0] = raw[v0]
        q = deque([v0])
        while q:
            v = q.popleft()
            for i in vf[v]:
                for w in fv[i]:
                    val = th[v] + ((raw[w] - th[v] + math.pi) % tp - math.pi)
                    if w not in th:
                        th[w] = val
                        q.append(w)
                    elif abs(th[w] - val) > 1.0:
                        bad += 1
    return th, bad


def _screw_profile(topo, th, a, c, h):
    """(vertex ids, rho, zeta, theta) of the unwrapped vertices"""
    vids = sorted(th)
    D = topo.vpos[vids] - c
    t = D @ a
    rho = np.linalg.norm(D - np.outer(t, a), axis=1)
    thv = np.array([th[v] for v in vids])
    return vids, rho, t - h * thv, thv


def _profile_poly(rho, zeta, tol, max_deg=3):
    """the profile as an offset polynomial over its principal direction: (q0, d, coefficients, residuals)"""
    Q = np.c_[rho, zeta]
    q0 = Q.mean(axis=0)
    _, _, Vt = np.linalg.svd(Q - q0, full_matrices=False)
    d = Vt[0]
    s = (Q - q0) @ d
    w = (Q - q0) @ np.array([-d[1], d[0]])
    cf = np.polyfit(s, w, 1)
    for deg in range(1, max_deg + 1):
        if len(s) < deg + 4:
            break
        cf = np.polyfit(s, w, deg)
        if float(np.abs(w - np.polyval(cf, s)).max()) <= tol:
            break
    return q0, d, cf, w - np.polyval(cf, s)


def _circle3_2d(p, q, r):
    """(centre, radius) of the circle through three points of the plane, or (None, None)"""
    ax, ay = q - p
    bx, by = r - p
    den = 2.0 * (ax * by - ay * bx)
    if abs(den) < 1e-15:
        return None, None
    a2, b2 = ax * ax + ay * ay, bx * bx + by * by
    o = p + np.array([(by * a2 - ay * b2) / den, (ax * b2 - bx * a2) / den])
    return o, float(np.linalg.norm(p - o))


def _circle_fit_2d(Q):
    """least-squares (algebraic) circle through points of the plane: (centre, radius) or (None, None)"""
    if len(Q) < 3:
        return None, None
    A = np.c_[2.0 * Q, np.ones(len(Q))]
    try:
        x = np.linalg.lstsq(A, (Q**2).sum(axis=1), rcond=None)[0]
    except Exception:
        return None, None
    o = x[:2]
    r2 = float(x[2] + o @ o)
    return (o, math.sqrt(r2)) if r2 > 0 else (None, None)


def _profile_pieces(z, r, pitch, tol):
    """
    ⚠️ A THREAD IS ONE PROFILE, NOT A STACK OF STRIPS. In screw coordinates
    every vertex of a thread falls on the same curve, rho a periodic function
    of zeta (mod the pitch): test14's G1/8 has two flanks at 27.5 degrees,
    rounded crests and roots of 0.1246 (0.137 of the pitch, Whitworth's) and
    a flat on the crest - 6 pieces, each a face of the CAD over all the
    turns. Cut strip by strip (facets grouped by their normals), a root was
    split in two at its bottom row and half of it went to the flank's strip,
    where straight segments took it as chords: 2,200 of 8,600 facets of a
    4-turn section stayed out of the thread. Here the curve is cut ONCE,
    from every vertex: zeta in bins, each bin's densest row of rho (the
    turns pile up on it; strays from a run-out or another feature don't),
    and the fewest straight pieces and arcs that hold them within tol, the
    way a CAD would draw it - arcs only up to a fifth of the pitch (a
    rounding; a wider "arc" is a line and a rounding taken together), a
    line before an arc. A piece takes the rows it shares with its
    neighbours (the tangent rows, where the exporter put the CAD edge), and
    two pieces with no row between them are joined by the straight piece
    between their ends (a flat crest has rows only on its edges).
    [(kind, model, z0, z1)]: kind 'line' (q0, d) or 'arc' (centre, radius)
    in (rho, zeta) like _screw_profile, z0 < z1 within [0, 2 pitch); None
    when the vertices make no such curve.
    """
    z = np.mod(np.asarray(z, float), pitch)
    r = np.asarray(r, float)
    nb = max(60, min(400, int(pitch / max(tol, 1e-12) / 2.0)))
    w = pitch / nb
    k = np.minimum((z / w).astype(int), nb - 1)
    order = np.argsort(k, kind="stable")
    ks, zs, rs = k[order], z[order], r[order]
    bins = []
    for g in np.split(np.arange(len(ks)), np.flatnonzero(np.diff(ks)) + 1):
        if len(g) < 3:
            continue
        o_ = np.argsort(rs[g])
        gr = rs[g][o_]
        hi_ = np.searchsorted(gr, gr + tol, side="right")
        cnt = hi_ - np.arange(len(gr))
        a0 = int(np.argmax(cnt))
        sel = g[o_[a0:hi_[a0]]]
        bins.append((float(np.median(zs[sel])), float(np.median(rs[sel])), int(cnt[a0])))
    if not bins:
        return None
    cmax = float(np.percentile([b[2] for b in bins], 90))
    bins = [b for b in bins if b[2] >= max(3, 0.15 * cmax)]
    n = len(bins)
    if n < 6:
        return None
    BZ = np.array([b[0] for b in bins])
    BR = np.array([b[1] for b in bins])

    def pts(i, j):
        m_ = np.arange(i, j + 1)
        return np.c_[BR[m_ % n], BZ[m_ % n] + pitch * (m_ // n)]

    def fit(i, j):
        Q = pts(i, j)
        if len(Q) < 2:
            return None
        q0 = Q.mean(axis=0)
        d = np.linalg.svd(Q - q0, full_matrices=False)[2][0]
        if float(np.abs((Q - q0) @ np.array([-d[1], d[0]])).max()) <= tol:
            return ("line", (q0, d))
        if len(Q) >= 4:
            o, rad = _circle_fit_2d(Q)
            if o is not None and 4.0 * tol <= rad <= 0.2 * pitch and float(np.abs(np.linalg.norm(Q - o, axis=1) - rad).max()) <= tol:
                ang = np.arctan2(Q[:, 1] - o[1], Q[:, 0] - o[0])
                mid = math.atan2(float(np.sin(ang).sum()), float(np.cos(ang).sum()))
                if float(np.ptp((ang - mid + math.pi) % (2.0 * math.pi))) <= 0.9 * math.pi:
                    return ("arc", (o, rad))
        return None

    reach = np.zeros(n, int)
    for i in range(n):
        hi = i + n - 1
        if fit(i, i + 1) is None:
            reach[i] = i
            continue
        lo = i + 1
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if fit(i, mid) is not None:
                lo = mid
            else:
                hi = mid - 1
        reach[i] = lo
    best = None
    for s in range(n):
        cur, cuts = s, [s]
        while cur < s + n and len(cuts) <= 13:
            nxt = int(reach[cur % n]) + (cur - cur % n)
            if nxt <= cur:
                break
            cur = min(nxt + 1, s + n)
            cuts.append(cur)
        if cur >= s + n and (best is None or len(cuts) < len(best)):
            best = cuts
    if best is None:
        return None
    # each piece takes the rows next to it that it holds too (shared tangent rows)
    spans = []
    for a_, b_ in zip(best[:-1], best[1:]):
        i, j = a_, b_ - 1
        if fit(i - 1, j) is not None:
            i -= 1
        if fit(i, j + 1) is not None:
            j += 1
        spans.append((i, j))
    out = []
    for m, (i, j) in enumerate(spans):
        f = fit(i, j) if j > i else None
        if f is not None:
            Q = pts(i, j)
            out.append((f[0], f[1], float(Q[0, 1]), float(Q[-1, 1])))
        # the straight piece between two pieces that share no row (a flat crest)
        i2, _ = spans[(m + 1) % len(spans)]
        if m + 1 == len(spans):
            i2 += n
        if i2 > j:
            Q = pts(j, i2)
            Q = Q[[0, -1]]
            d = Q[1] - Q[0]
            L = float(np.linalg.norm(d))
            if L > 1e-12:
                out.append(("line", (Q.mean(axis=0), d / L), float(Q[0, 1]), float(Q[1, 1])))
    if not out:
        return None
    base = out[0][2]
    if base < 0.0 or base >= pitch:
        sh = pitch * math.floor(base / pitch)
        # (a point of the (rho, zeta) plane in both: a line's q0, an arc's centre)
        out = [(kd, (md[0] - np.array([0.0, sh]), md[1]), z0 - sh, z1 - sh) for kd, md, z0, z1 in out]
    return out


def helix_spline(a, c, h, q0, d, s0, s1, th0, th1, tol, arc=None):
    """
    Cubic B-spline of the straight profile q0 + s d (s0..s1, in (rho, zeta))
    swept by the screw (a, c, h) from theta th0 to th1, within 2% of tol: a
    tensor of cos, sin and theta in u (theta itself is exact on the Greville
    abscissae) and the segment in v - the representation a CAD gives a
    swept thread, there is no exact one. arc = (centre, radius): the profile
    is that circle's arc from angle s0 to s1 instead (a rounded crest or
    root), its poles fitted within 2% of tol too.
    """
    e1, e2 = ortho_frame(a)
    if arc is None:
        nv = 4
        kv = _bs_knots(s0, s1, nv)
        gv = _bs_greville(kv, nv)
        cr = q0[0] + gv * d[0]
        cz = q0[1] + gv * d[1]
        rmax = float(max(abs(q0[0] + s0 * d[0]), abs(q0[0] + s1 * d[0])))
    else:
        (o_r, o_z), rr = arc
        ss = np.linspace(s0, s1, 200)
        for nv in (4, 5, 6, 8, 10):
            kv = _bs_knots(s0, s1, nv)
            Bv = _bs_basis(ss, kv, nv)
            cr = np.linalg.lstsq(Bv, o_r + rr * np.cos(ss), rcond=None)[0]
            cz = np.linalg.lstsq(Bv, o_z + rr * np.sin(ss), rcond=None)[0]
            if float(np.hypot(Bv @ cr - o_r - rr * np.cos(ss), Bv @ cz - o_z - rr * np.sin(ss)).max()) <= 0.02 * tol:
                break
        rmax = float(np.abs(o_r + rr * np.cos(ss)).max())
    for per_turn in (24, 32, 48, 64, 96):
        nu = int(math.ceil((th1 - th0) / (2.0 * math.pi / per_turn))) + 3
        ku = _bs_knots(th0, th1, nu)
        tt = np.linspace(th0, th1, 6 * nu)
        Bu = _bs_basis(tt, ku, nu)
        cc = np.linalg.lstsq(Bu, np.cos(tt), rcond=None)[0]
        cs = np.linalg.lstsq(Bu, np.sin(tt), rcond=None)[0]
        err = float(np.hypot(Bu @ cc - np.cos(tt), Bu @ cs - np.sin(tt)).max()) * rmax
        if err <= 0.02 * tol:
            break
    tg = _bs_greville(ku, nu)
    P = c[None, None, :] + cr[None, :, None] * (cc[:, None, None] * e1 + cs[:, None, None] * e2) + (cz[None, :] + h * tg[:, None])[:, :, None] * a
    return SplineSurf(P, ku, kv, local=True)


# --- 5.3c  rolling-ball fillets -----------------------------------------------
#
# ⚠️ A FILLET BETWEEN TWO CURVED WALLS IS NOT A QUADRIC. A constant-radius
# fillet is the surface swept by a ball rolling in contact with two walls:
# between a plane and a coaxial cylinder the ball's centre runs on a circle
# (a torus), between two planes on a line (a cylinder), but between two
# cylinders with crossing axes - a hole meeting another hole - it runs on a
# saddle-shaped 3D curve, and the CAD writes the fillet as a B-spline. Its
# visible width changes all along (test13: 0.3 to 1.57 mm for r = 1, as the
# walls meet at 17 to 90 degrees), and so does the curvature along it. The
# quadric fit cuts it into dozens of osculating tori and cylinders (plus
# tori of the wrong family with R - r = 1), the height-field B-spline can't
# take it either (it turns 180 degrees around the bore), and it stayed a
# mosaic of 20 tori and 200 planar chips per fillet.
# The surface is rebuilt from what defines it: the two walls (already
# recognized), the radius and the side the ball sits on. Its centre solves
#     A.dist(c) = sA * rho,   B.dist(c) = sB * rho
# (a 3D curve, the spine), and the fillet is the arc of radius rho around the
# spine between the two contact points. It's written as a tensor B-spline
# with the arc across (u, 0 on A and 1 on B) and the spine's length along
# (v): the same kind of surface the CAD exports, not a height field.


def _bs_basis_d1(t: np.ndarray, kv: np.ndarray, n: int, deg: int = _BS_DEG):
    """(N, dN/dt): values and first derivatives of the n basis functions."""
    t = np.clip(np.asarray(t, float), kv[0], kv[-1])
    N = np.zeros((len(t), n + deg))
    idx = np.clip(np.searchsorted(kv, t, side="right") - 1, deg, n - 1)
    N[np.arange(len(t)), idx] = 1.0
    low = None
    for d in range(1, deg + 1):
        if d == deg:
            low = N.copy()  # degree deg-1: the derivative is made of these
        Nn = np.zeros_like(N)
        for i in range(n + deg - d):
            d1 = kv[i + d] - kv[i]
            d2 = kv[i + d + 1] - kv[i + 1]
            a = (t - kv[i]) / d1 * N[:, i] if d1 > 0 else 0.0
            b = (kv[i + d + 1] - t) / d2 * N[:, i + 1] if d2 > 0 else 0.0
            Nn[:, i] = a + b
        N = Nn
    dN = np.zeros((len(t), n))
    for i in range(n):
        d1 = kv[i + deg] - kv[i]
        d2 = kv[i + deg + 1] - kv[i + 1]
        a = low[:, i] / d1 if d1 > 0 else 0.0
        b = low[:, i + 1] / d2 if d2 > 0 else 0.0
        dN[:, i] = deg * (a - b)
    return N[:, :n], dN


def _bs_local_d1(t: np.ndarray, kv: np.ndarray, n: int, deg: int = _BS_DEG):
    """(first index, N, dN/dt) of the deg+1 basis functions that don't vanish
    at each t - the same values as _bs_basis_d1, without the n columns of
    zeros: a thread's flank has 200 poles along it and every projection
    went through all of them."""
    t = np.clip(np.asarray(t, float), kv[0], kv[-1])
    k = np.clip(np.searchsorted(kv, t, side="right") - 1, deg, n - 1)
    m = len(t)

    def tri(p):
        B = np.zeros((m, p + 1))
        B[:, 0] = 1.0
        left = np.zeros((m, p + 1))
        right = np.zeros((m, p + 1))
        for j in range(1, p + 1):
            left[:, j] = t - kv[k + 1 - j]
            right[:, j] = kv[k + j] - t
            saved = np.zeros(m)
            for r in range(j):
                den = right[:, r + 1] + left[:, j - r]
                tmp = np.divide(B[:, r], den, out=np.zeros(m), where=den != 0)
                B[:, r] = saved + right[:, r + 1] * tmp
                saved = left[:, j - r] * tmp
            B[:, j] = saved
        return B

    B = tri(deg)
    L = tri(deg - 1)  # functions k-deg+1 .. k
    dB = np.zeros((m, deg + 1))
    for r in range(deg + 1):
        i = k - deg + r
        if r >= 1:
            d1 = kv[i + deg] - kv[i]
            dB[:, r] += np.divide(L[:, r - 1], d1, out=np.zeros(m), where=d1 > 0)
        if r <= deg - 1:
            d2 = kv[i + deg + 1] - kv[i + 1]
            dB[:, r] -= np.divide(L[:, r], d2, out=np.zeros(m), where=d2 > 0)
    return k - deg, B, deg * dB


def _occ_knots(kk: np.ndarray):
    """Full knot vector -> (distinct knots, multiplicities) for OpenCascade."""
    vals = np.unique(np.round(kk, 12))
    ka = TColStd_Array1OfReal(1, len(vals))
    ma = TColStd_Array1OfInteger(1, len(vals))
    for i, t in enumerate(vals):
        ka.SetValue(i + 1, float(t))
        ma.SetValue(i + 1, int((np.abs(kk - t) < 1e-12).sum()))
    return ka, ma


# ⚠️ SplineSurf's projection IS COMPILED (numba) WHEN AVAILABLE. test15's
# tube_patches spent 13 s of serial time in uv(): Newton steps on a few
# thousand points, each one a dozen small numpy calls (local basis,
# einsum) - interpreter overhead. Same steps here (same local basis, same
# lockstep stopping rule on the largest step of all the points), point by
# point: the parameters agree to the last few bits. REFIT_NO_NUMBA=1 or no
# numba: the numpy code runs.
_ss_uv_nb = _ss_eval_nb = _ff_height_nb = None
if not os.environ.get("REFIT_NO_NUMBA"):
    try:
        import numba as _nb

        @_nb.njit(cache=True)
        def _nb_span(t, kv, n, deg):
            lo, hi = 0, kv.shape[0]
            while lo < hi:  # searchsorted(side="right")
                mid = (lo + hi) // 2
                if kv[mid] <= t:
                    lo = mid + 1
                else:
                    hi = mid
            k = lo - 1
            if k < deg:
                k = deg
            if k > n - 1:
                k = n - 1
            return k

        @_nb.njit(cache=True)
        def _nb_tri(t, kv, k, p, B, left, right):
            for j in range(p + 1):
                B[j] = 0.0
                left[j] = 0.0
                right[j] = 0.0
            B[0] = 1.0
            for j in range(1, p + 1):
                left[j] = t - kv[k + 1 - j]
                right[j] = kv[k + j] - t
                saved = 0.0
                for r in range(j):
                    den = right[r + 1] + left[j - r]
                    tmp = B[r] / den if den != 0 else 0.0
                    B[r] = saved + right[r + 1] * tmp
                    saved = left[j - r] * tmp
                B[j] = saved

        @_nb.njit(cache=True)
        def _nb_local(t, kv, n, deg, B, dB, L, left, right):
            if t < kv[0]:
                t = kv[0]
            if t > kv[-1]:
                t = kv[-1]
            k = _nb_span(t, kv, n, deg)
            _nb_tri(t, kv, k, deg, B, left, right)
            _nb_tri(t, kv, k, deg - 1, L, left, right)
            for r in range(deg + 1):
                i = k - deg + r
                val = 0.0
                if r >= 1:
                    d1 = kv[i + deg] - kv[i]
                    if d1 > 0:
                        val += L[r - 1] / d1
                if r <= deg - 1:
                    d2 = kv[i + deg + 1] - kv[i + 1]
                    if d2 > 0:
                        val -= L[r] / d2
                dB[r] = deg * val
            return k - deg

        @_nb.njit(cache=True)
        def _nb_point(u, v, poles, ku, kv, deg, Bu, dBu, Bv, dBv, L, left, right, S, Su, Sv):
            nu, nv = poles.shape[0], poles.shape[1]
            iu = _nb_local(u, ku, nu, deg, Bu, dBu, L, left, right)
            iv = _nb_local(v, kv, nv, deg, Bv, dBv, L, left, right)
            for c in range(3):
                s = 0.0
                su = 0.0
                sv = 0.0
                for a in range(deg + 1):
                    ra = 0.0
                    rv = 0.0
                    for b in range(deg + 1):
                        p = poles[iu + a, iv + b, c]
                        ra += p * Bv[b]
                        rv += p * dBv[b]
                    s += Bu[a] * ra
                    su += dBu[a] * ra
                    sv += Bu[a] * rv
                S[c] = s
                Su[c] = su
                Sv[c] = sv

        @_nb.njit(cache=True)
        def _ss_eval_nb(u, v, poles, ku, kv, deg):
            m = u.shape[0]
            S = np.empty((m, 3))
            Su = np.empty((m, 3))
            Sv = np.empty((m, 3))
            Bu = np.empty(deg + 1)
            dBu = np.empty(deg + 1)
            Bv = np.empty(deg + 1)
            dBv = np.empty(deg + 1)
            L = np.empty(deg + 1)
            left = np.empty(deg + 1)
            right = np.empty(deg + 1)
            for q in range(m):
                _nb_point(u[q], v[q], poles, ku, kv, deg, Bu, dBu, Bv, dBv, L, left, right, S[q], Su[q], Sv[q])
            return S, Su, Sv

        @_nb.njit(cache=True)
        def _ss_uv_nb(P, u, v, poles, ku, kv, deg, iters):
            m = P.shape[0]
            Bu = np.empty(deg + 1)
            dBu = np.empty(deg + 1)
            Bv = np.empty(deg + 1)
            dBv = np.empty(deg + 1)
            L = np.empty(deg + 1)
            left = np.empty(deg + 1)
            right = np.empty(deg + 1)
            S = np.empty(3)
            Su = np.empty(3)
            Sv = np.empty(3)
            u0, u1, v0, v1 = ku[0], ku[-1], kv[0], kv[-1]
            for _ in range(iters):
                big = 0.0
                for q in range(m):
                    _nb_point(u[q], v[q], poles, ku, kv, deg, Bu, dBu, Bv, dBv, L, left, right, S, Su, Sv)
                    a11 = a12 = a22 = b1 = b2 = 0.0
                    for c in range(3):
                        r = P[q, c] - S[c]
                        a11 += Su[c] * Su[c]
                        a12 += Su[c] * Sv[c]
                        a22 += Sv[c] * Sv[c]
                        b1 += Su[c] * r
                        b2 += Sv[c] * r
                    det = a11 * a22 - a12 * a12
                    if abs(det) < 1e-300:
                        det = 1e-300
                    du = (a22 * b1 - a12 * b2) / det
                    dv = (a11 * b2 - a12 * b1) / det
                    if abs(du) > big:
                        big = abs(du)
                    if abs(dv) > big:
                        big = abs(dv)
                    uu = u[q] + du
                    vv = v[q] + dv
                    u[q] = u0 if uu < u0 else (u1 if uu > u1 else uu)
                    v[q] = v0 if vv < v0 else (v1 if vv > v1 else vv)
                if big < 1e-13:
                    break
            return u, v
        @_nb.njit(cache=True)
        def _ff_height_nb(u, v, poles, ku, kv, deg):
            # FreeForm.height: the same Cox-de Boor values, only the deg+1
            # that don't vanish (pcurves on height fields: 9 s on test15)
            m = u.shape[0]
            nu, nv = poles.shape[0], poles.shape[1]
            out = np.empty(m)
            Bu = np.empty(deg + 1)
            dBu = np.empty(deg + 1)
            Bv = np.empty(deg + 1)
            dBv = np.empty(deg + 1)
            L = np.empty(deg + 1)
            left = np.empty(deg + 1)
            right = np.empty(deg + 1)
            for q in range(m):
                iu = _nb_local(u[q], ku, nu, deg, Bu, dBu, L, left, right)
                iv = _nb_local(v[q], kv, nv, deg, Bv, dBv, L, left, right)
                s = 0.0
                for a in range(deg + 1):
                    r = 0.0
                    for b in range(deg + 1):
                        r += poles[iu + a, iv + b] * Bv[b]
                    s += Bu[a] * r
                out[q] = s
            return out
    except Exception:  # numba missing or broken: numpy
        _ss_uv_nb = _ss_eval_nb = _ff_height_nb = None


class SplineSurf:
    """
    Cubic tensor B-spline with 3D poles (nu, nv, 3) and clamped knots: a
    free-form surface that ISN'T a height field. Same interface as FreeForm
    (uv / point / dist / normal_at / geom), with (u, v) found by projection:
    the nearest node of a sampled grid, then Newton on the surface itself,
    so the parameters are exactly Geom_BSplineSurface's.
    """

    def __init__(self, poles: np.ndarray, ku: np.ndarray, kv: np.ndarray, local: bool = False):
        self.poles = np.asarray(poles, float)
        self.ku, self.kv = np.asarray(ku, float), np.asarray(kv, float)
        # (only the basis functions that don't vanish: see _bs_local_d1)
        self.local = local
        self.own = None  # (the nodes of the grid that are the face's: see keep_near)
        nu, nv = self.poles.shape[:2]
        # SurfParam reads a frame for FREE; only FreeForm's uv() uses it
        self.C = self.poles.reshape(-1, 3).mean(axis=0)
        self.X, self.Y, self.Z = np.eye(3)
        self._grid()

    def _grid(self):
        nu, nv = self.poles.shape[:2]
        gu = np.linspace(self.ku[0], self.ku[-1], max(4 * nu, 24))
        gv = np.linspace(self.kv[0], self.kv[-1], max(6 * nv, 60))
        GU, GV = np.meshgrid(gu, gv, indexing="ij")
        self._gu, self._gv = GU.ravel(), GV.ravel()
        if self.own is not None:
            self._gu, self._gv = self._gu[self.own], self._gv[self.own]
        self._gp = self.point(self._gu, self._gv)
        self._tree = None

    def keep_near(self, W: np.ndarray) -> None:
        """
        The nodes uv() starts from, only those by the points W of (u, v), the face's own.
        ⚠️ PAST ITS BORDER A SHEET IS NOBODY'S. It goes on by a twentieth of the face, holding nothing, and may fold back
        over it: a whole edge of test19's face 38 (1.7 mm2) was laid on such a fold, half the sheet away from the ends of
        the edges beside it, and the face was invalid.
        """
        from scipy.spatial import cKDTree

        h = np.array([(k[-1] - k[0]) / max(n - _BS_DEG, 1) for k, n in ((self.ku, self.poles.shape[0]), (self.kv, self.poles.shape[1]))])
        self.own = None
        self._grid()
        self.own = cKDTree(W / h).query(np.c_[self._gu, self._gv] / h)[0] < 0.75
        self._grid()

    # ⚠️ PICKLED WITHOUT ITS PROJECTION GRID. The grid uv() starts from
    # (tens of thousands of samples) and the KD-tree over it were 17 of the
    # 28 MB of test15's segmentation in the cache - 70 MB an entry on
    # test15 and test18, 700 MB of cache in a day - and went through the
    # pipes of fit_fill's workers too. They are rebuilt from the poles and
    # knots by the same calls as __init__ (nothing changes those after it):
    # the same bits, in a few milliseconds.
    def __getstate__(self):
        d = dict(self.__dict__)
        for k in ("_gu", "_gv", "_gp", "_tree"):
            d.pop(k, None)
        return d

    def __setstate__(self, d):
        self.__dict__.update(d)
        self.own = d.get("own")
        self._grid()

    def _eval(self, u, v, der: bool = True):
        u = np.atleast_1d(np.asarray(u, float))
        v = np.atleast_1d(np.asarray(v, float))
        nu, nv = self.poles.shape[:2]
        if getattr(self, "local", False):
            if _ss_eval_nb is not None:
                S, Su, Sv = _ss_eval_nb(u, v, self.poles, self.ku, self.kv, _BS_DEG)
                return (S, Su, Sv) if der else S
            iu, Bu, dBu = _bs_local_d1(u, self.ku, nu)
            iv, Bv, dBv = _bs_local_d1(v, self.kv, nv)
            r_ = np.arange(_BS_DEG + 1)
            Pl = self.poles[(iu[:, None] + r_)[:, :, None], (iv[:, None] + r_)[:, None, :]]
            S = np.einsum("na,nabk,nb->nk", Bu, Pl, Bv)
            if not der:
                return S
            return S, np.einsum("na,nabk,nb->nk", dBu, Pl, Bv), np.einsum("na,nabk,nb->nk", Bu, Pl, dBv)
        Bu, dBu = _bs_basis_d1(u, self.ku, nu)
        Bv, dBv = _bs_basis_d1(v, self.kv, nv)
        S = np.einsum("ni,ijk,nj->nk", Bu, self.poles, Bv)
        if not der:
            return S
        return S, np.einsum("ni,ijk,nj->nk", dBu, self.poles, Bv), np.einsum("ni,ijk,nj->nk", Bu, self.poles, dBv)

    def point(self, u, v) -> np.ndarray:
        return self._eval(u, v, der=False)

    def uv(self, P: np.ndarray, iters: int = 12):
        P = np.atleast_2d(np.asarray(P, float))
        if self._tree is None:
            from scipy.spatial import cKDTree

            self._tree = cKDTree(self._gp)
        d0, k = self._tree.query(P)
        u, v = self._gu[k].copy(), self._gv[k].copy()
        if getattr(self, "local", False) and _ss_uv_nb is not None:
            u, v = _ss_uv_nb(np.ascontiguousarray(P), u, v, self.poles, self.ku, self.kv, _BS_DEG, iters)
            # ⚠️ NEWTON CAN END ANYWHERE. On a sheet whose (u, v) lean, as they do near the rim of a long face, a step out
            # of the domain is clipped to its edge and stays there: of a chord of test19 0.0003 off its sheet every other
            # sample read 0.04 to 0.07, and the face (251 triangles, 0.8 mm2) was refused for it. A foot point the way to
            # its point still leaves along the surface is sought again, downhill from the same node.
            S, Su, Sv = self._eval(u, v)
            r = P - S
            g = np.zeros((2, len(P)))
            for t, D, x, k_ in ((g[0], Su, u, self.ku), (g[1], Sv, v, self.kv)):
                t[:] = np.einsum("ij,ij->i", r, D) / np.maximum(np.linalg.norm(D, axis=1), 1e-300)
                t[(x <= k_[0]) & (t < 0.0) | (x >= k_[-1]) & (t > 0.0)] = 0.0  # (nowhere to go)
            lost = np.nonzero((np.abs(g).max(axis=0) > 1e-7) | (np.linalg.norm(r, axis=1) > d0 + 1e-9))[0]
            if len(lost):
                u[lost], v[lost] = self.uv_from(P[lost], self._gu[k[lost]], self._gv[k[lost]])
            return u, v
        for _ in range(iters):
            S, Su, Sv = self._eval(u, v)
            r = P - S
            a11 = np.einsum("ij,ij->i", Su, Su)
            a12 = np.einsum("ij,ij->i", Su, Sv)
            a22 = np.einsum("ij,ij->i", Sv, Sv)
            b1 = np.einsum("ij,ij->i", Su, r)
            b2 = np.einsum("ij,ij->i", Sv, r)
            det = a11 * a22 - a12 * a12
            det = np.where(np.abs(det) < 1e-300, 1e-300, det)
            du = (a22 * b1 - a12 * b2) / det
            dv = (a11 * b2 - a12 * b1) / det
            u = np.clip(u + du, self.ku[0], self.ku[-1])
            v = np.clip(v + dv, self.kv[0], self.kv[-1])
            if max(float(np.abs(du).max()), float(np.abs(dv).max())) < 1e-13:
                break
        return u, v

    def uv_from(self, P: np.ndarray, u: np.ndarray, v: np.ndarray, iters: int = 40):
        """the foot points downhill from (u, v), never further off than there (Levenberg-Marquardt, each point its own)"""
        u, v = u.copy(), v.copy()
        lam = np.full(len(P), 1e-4)
        S, Su, Sv = self._eval(u, v)
        r = P - S
        f = np.einsum("ij,ij->i", r, r)
        for _ in range(iters):
            a11, a12, a22 = (np.einsum("ij,ij->i", x, y) for x, y in ((Su, Su), (Su, Sv), (Sv, Sv)))
            b1, b2 = np.einsum("ij,ij->i", Su, r), np.einsum("ij,ij->i", Sv, r)
            a11, a22 = a11 * (1.0 + lam) + 1e-300, a22 * (1.0 + lam) + 1e-300
            det = np.maximum(a11 * a22 - a12 * a12, 1e-300)
            u1, v1 = u + (a22 * b1 - a12 * b2) / det, v + (a11 * b2 - a12 * b1) / det
            cu, cv = np.clip(u1, self.ku[0], self.ku[-1]), np.clip(v1, self.kv[0], self.kv[-1])
            # (a step out of the domain goes on along its edge)
            u1, v1 = (np.where(cv != v1, np.clip(u + (b1 - a12 * (cv - v)) / a11, self.ku[0], self.ku[-1]), cu),
                      np.where(cu != u1, np.clip(v + (b2 - a12 * (cu - u)) / a22, self.kv[0], self.kv[-1]), cv))
            step = float(np.maximum(np.abs(u1 - u), np.abs(v1 - v)).max())
            S1, Su1, Sv1 = self._eval(u1, v1)
            r1 = P - S1
            f1 = np.einsum("ij,ij->i", r1, r1)
            ok = f1 < f
            u, v, f = np.where(ok, u1, u), np.where(ok, v1, v), np.where(ok, f1, f)
            r, Su, Sv = (np.where(ok[:, None], a, b) for a, b in ((r1, r), (Su1, Su), (Sv1, Sv)))
            lam = np.where(ok, 0.1 * lam, 10.0 * lam + 1e-6)
            if step < 1e-13:
                break
        return u, v

    def uv_along(self, P: np.ndarray, u: np.ndarray, v: np.ndarray):
        """
        The foot points (u, v) of a curve's points P in turn. Where they jump - the sheet passes twice within a hair of the
        curve, and the nearer of the two is not always the same - they are found again one after the other from one end
        (a vertex, on the sheet), if that comes to the other end's own; else left as they are.
        """
        n = len(P)
        W = np.c_[u, v]
        if n < 4:
            return u, v
        step = max(float(np.median(np.linalg.norm(np.diff(W, axis=0), axis=1))), 1e-9)
        if float(np.linalg.norm(W[2:] - 2.0 * W[1:-1] + W[:-2], axis=1).max()) <= step:
            return u, v
        lo, hi = np.array([self.ku[0], self.kv[0]]), np.array([self.ku[-1], self.kv[-1]])
        for way in (1, -1):
            Q, G = P[::way], W[::way].copy()
            end = G[-1].copy()
            for k in range(1, n):
                x = np.clip(2.0 * G[k - 1] - G[k - 2] if k > 1 else G[0], lo, hi)
                G[k] = np.concatenate(self.uv_from(Q[k: k + 1], x[:1], x[1:]))
            if float(np.linalg.norm(G[-1] - end)) <= 0.5 * step:
                G = G[::way]
                return G[:, 0].copy(), G[:, 1].copy()
        return u, v

    def _frame(self, u, v):
        S, Su, Sv = self._eval(u, v)
        n = np.cross(Su, Sv)
        return S, n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]

    def dist(self, P: np.ndarray) -> np.ndarray:
        """Signed perpendicular distance (positive along Su x Sv)."""
        P = np.atleast_2d(np.asarray(P, float))
        S, n = self._frame(*self.uv(P))
        return np.einsum("ij,ij->i", P - S, n)

    def normal_at(self, P: np.ndarray) -> np.ndarray:
        return self._frame(*self.uv(np.atleast_2d(P)))[1]

    def geom(self):
        nu, nv = self.poles.shape[:2]
        arr = TColgp_Array2OfPnt(1, nu, 1, nv)
        for i in range(nu):
            for j in range(nv):
                arr.SetValue(i + 1, j + 1, _mk_pnt(self.poles[i, j]))
        kau, mau = _occ_knots(self.ku)
        kav, mav = _occ_knots(self.kv)
        return Geom_BSplineSurface(arr, kau, kav, mau, mav, _BS_DEG, _BS_DEG, False, False)


def fit_tube(
    P: np.ndarray,
    a: np.ndarray,
    c: np.ndarray,
    tol,
    check: Optional[np.ndarray] = None,
    check_tol: Optional[float] = None,
    max_span_deg: float = 300.0,
    quantile: float = 1.0,
) -> Optional[Prim]:
    """
    ⚠️ A TUBE THAT ISN'T A CONE. test15's guide arm narrows from r 10 to
    r 6 over 40 mm, its cross-sections ellipses (axes 0.93 apart) on
    planes that tilt along it: the best cone misses its vertices by 0.12
    (rms), so the quadric fit covered it with sixty osculating cylinders
    and cones, r 6 to 10, each a 10-30 degree strip with its own axis,
    each refused for its sag, the arm left in strips. A height field can't
    hold it either - it wraps 250 degrees around its axis.
    Its own coordinates can: the angle around the axis (a, c) and the
    height along it, a cubic B-spline with 3D poles fitted to the vertices
    there by least squares (second differences as a light regularization,
    the parameters corrected by projecting onto the result), the sparsest
    grid - cells about square, from a few spans up - with the vertices
    within tol (a number, or one per vertex) and the facets' inner points
    (check) within check_tol.
    None past max_span_deg around the axis (it would need a periodic
    surface) or if no grid holds. (quantile < 1: only that fraction of the
    vertices need be within tol - a first look, before the facets are
    sorted out.)
    """
    a = a / np.linalg.norm(a)
    u, v = ortho_frame(a)
    D = P - c
    t = D @ a
    rho = np.linalg.norm(D - np.outer(t, a), axis=1)
    if float(rho.min()) <= 1e-6:
        return None
    th = np.arctan2(D @ v, D @ u)
    s = np.sort(th)
    g = np.diff(np.concatenate([s, [s[0] + 2.0 * math.pi]]))
    th0 = float(s[(int(np.argmax(g)) + 1) % len(s)])
    th = np.mod(th - th0, 2.0 * math.pi)
    span = float(th.max())
    if span > math.radians(max_span_deg) or len(P) < 30:
        return None
    t_ext = float(np.ptp(t))
    ratio = float(np.median(rho)) * span / max(t_ext, 1e-9)
    mu, mv = 0.02 * span + 1e-3, 0.02 * t_ext + 1e-3

    def lsq(nu, nv, lam, uu, vv, ku, kv):
        Bu = _bs_basis(uu, ku, nu)
        Bv = _bs_basis(vv, kv, nv)
        A = (Bu[:, :, None] * Bv[:, None, :]).reshape(len(uu), -1)
        Du = np.kron(_d2_matrix(nu), np.eye(nv))
        Dv = np.kron(np.eye(nu), _d2_matrix(nv))
        M = np.vstack([A, math.sqrt(lam) * Du, math.sqrt(lam) * Dv])
        rhs = np.vstack([P, np.zeros((Du.shape[0] + Dv.shape[0], 3))])
        return np.linalg.lstsq(M, rhs, rcond=None)[0].reshape(nu, nv, 3)

    tried = set()
    # (around the axis a cubic span follows a circle to 1e-4 of r 8 only
    # up to about 20 degrees, whatever the cells' shape)
    su0 = int(math.ceil(math.degrees(span) / 20.0))
    for m in range(1, 9):
        sv = m
        su = max(su0, int(round(m * ratio)))
        nu, nv = su + _BS_DEG, sv + _BS_DEG
        if nu > 48 or (nu, nv) in tried or nu * nv > 4 * len(P):
            continue
        tried.add((nu, nv))
        ku = _bs_knots(-mu, span + mu, nu)
        kv = _bs_knots(float(t.min()) - mv, float(t.max()) + mv, nv)
        for lam in (1e-5,):
            uu, vv = th.copy(), t.copy()
            S = None
            for _ in range(2):
                S = SplineSurf(lsq(nu, nv, lam, uu, vv, ku, kv), ku, kv, local=True)
                uu, vv = S.uv(P)
            dv = np.abs(S.dist(P))
            if float(np.quantile(dv - tol, quantile)) > 0.0:
                continue
            if check is not None and len(check) and check_tol is not None and float(np.abs(S.dist(check)).max()) > check_tol:
                continue
            pr = Prim(FREE, P.mean(axis=0), a.copy(), 0.0, 0.0, 0.0, float(np.sqrt(np.mean(dv**2))))
            pr.free = S
            pr.tube = (a.copy(), c.copy())
            return pr
    return None


def lscm_uv(P: np.ndarray, T: np.ndarray) -> Optional[np.ndarray]:
    """
    (u, v) for every point of a triangulated patch (P: points, T:
    triangles as index triples), least-squares conformal (Levy et al.,
    2002): every triangle mapped to the plane as close to a similarity as
    the others let it, two far-apart points pinned at their distance - so
    the lengths stay about lengths. Slivers (a fan over a T-vertex on a
    chord) are left out. None if the system can't be solved.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    n = len(P)
    if n < 4 or len(T) < 2:
        return None
    c = P.mean(axis=0)
    a = int(np.argmax(np.linalg.norm(P - c, axis=1)))
    b = int(np.argmax(np.linalg.norm(P - P[a], axis=1)))
    L = float(np.linalg.norm(P[b] - P[a]))
    if a == b or L <= 0.0:
        return None
    rows, cols, vals = [], [], []
    r = 0
    for t in T:
        p0, p1, p2 = P[t[0]], P[t[1]], P[t[2]]
        e1 = p1 - p0
        l1 = float(np.linalg.norm(e1))
        nrm = np.cross(e1, p2 - p0)
        A2 = float(np.linalg.norm(nrm))
        if l1 <= 0.0 or A2 <= 1e-6 * l1 * l1:
            continue
        e1 /= l1
        e2 = np.cross(nrm / A2, e1)
        x = [0.0, l1, float((p2 - p0) @ e1)]
        y = [0.0, 0.0, float((p2 - p0) @ e2)]
        s_ = 1.0 / math.sqrt(A2)
        for j in range(3):
            k, l = (j + 1) % 3, (j + 2) % 3
            wr, wi = (x[l] - x[k]) * s_, (y[l] - y[k]) * s_
            # real part: wr*u - wi*v ; imaginary part: wi*u + wr*v
            rows += [r, r, r + 1, r + 1]
            cols += [t[j], n + t[j], t[j], n + t[j]]
            vals += [wr, -wi, wi, wr]
        r += 2
    if r == 0:
        return None
    M = coo_matrix((vals, (rows, cols)), shape=(r, 2 * n)).tocsc()
    pin = [a, n + a, b, n + b]
    pv = np.array([0.0, 0.0, L, 0.0])
    free = np.setdiff1d(np.arange(2 * n), pin)
    Mf, Mp = M[:, free], M[:, pin]
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sol = spsolve((Mf.T @ Mf).tocsc(), Mf.T @ (-(Mp @ pv)))
    except Exception:
        return None
    if not np.all(np.isfinite(sol)):
        return None
    z = np.zeros(2 * n)
    z[free] = sol
    z[pin] = pv
    UV = np.c_[z[:n], z[n:]]
    # (a point no triangle holds goes anywhere: the map is no good then)
    if float(np.ptp(UV, axis=0).max()) > 4.0 * float(np.ptp(P, axis=0).max()) + 1e-9:
        return None
    return UV


def _rim_arcs(P: np.ndarray, T: np.ndarray, Nrep: np.ndarray, data: np.ndarray, tol: float):
    """
    ⚠️ A PATCH'S BORDER IS AN ARC, NOT ITS CHORDS. test18's leg patches end on
    the r 16 rim (a plane cut), their border vertices 0.69 mm apart: fitted
    through the vertices only, the B-spline followed the chords there (sag
    3.7e-3) and swung past them, 4.9-9.1e-3 off the exact circle snap_arcs
    put on it, over the 2e-3 its pcurve may stand off: five polylines. Here
    the arc between two border vertices, from the circles through them and
    their neighbours along the border (both, averaged; the one on the
    smooth side at a corner, over 20 degrees; none where it is straight), gives its midpoint as
    one more data point, placed in the layout by extending the border
    facet's own (barycentric, so the patch needn't stretch). (X, N, tri,
    bary): points, normals, border facet and its weights - or None.
    """
    D = np.asarray(data, bool)
    E = np.r_[T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]
    tri = np.r_[np.arange(len(T)), np.arange(len(T)), np.arange(len(T))]
    key = np.sort(E, axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    inv = np.asarray(inv).ravel()
    one = np.nonzero(cnt[inv] == 1)[0]
    if len(one) < 3:
        return None
    nb = defaultdict(list)
    for k in one:
        a, b = int(E[k, 0]), int(E[k, 1])
        nb[a].append(b)
        nb[b].append(a)

    FR = (0.25, 0.5, 0.75)

    def arc_mid(x, y, z):
        # the points at FR of the arc x-y on the circle through x, y, z (None if straight)
        u, w = x - z, y - z
        c_ = np.cross(u, w)
        cc = float(c_ @ c_)
        if cc <= 1e-24:
            return None
        o = z + np.cross(float(u @ u) * w - float(w @ w) * u, c_) / (2.0 * cc)
        r = float(np.linalg.norm(x - o))
        out = []
        for f_ in FR:
            d = (1.0 - f_) * x + f_ * y - o
            dn = float(np.linalg.norm(d))
            if dn <= 1e-12:
                return None
            out.append(o + d * (r / dn))
        return np.array(out)

    def circ(x, y, z):
        # (centre, radius) of the circle through x, y, z (None if straight)
        u, w = x - z, y - z
        c_ = np.cross(u, w)
        cc = float(c_ @ c_)
        if cc <= 1e-24:
            return None
        o = z + np.cross(float(u @ u) * w - float(w @ w) * u, c_) / (2.0 * cc)
        return o, float(np.linalg.norm(x - o))

    def turn(a, b, c):
        u, w = P[b] - P[a], P[c] - P[b]
        return float(u @ w) / max(float(np.linalg.norm(u) * np.linalg.norm(w)), 1e-300)

    ct = math.cos(math.radians(20.0))
    X, Nn, TR, BA = [], [], [], []
    for k in one:
        a, b = int(E[k, 0]), int(E[k, 1])
        if not (D[a] and D[b]) or len(nb[a]) != 2 or len(nb[b]) != 2:
            continue
        p_ = nb[a][0] if nb[a][1] == b else nb[a][1]
        n_ = nb[b][0] if nb[b][1] == a else nb[b][1]
        # (at the end of a smooth stretch - a corner on one side - the circle from the other side alone: the
        # last chord before test18's leg patches turn up the leg was 3.6-7.3e-3 off, and the whole arc polylines)
        ms = [arc_mid(P[a], P[b], P[q]) for q, ok in ((p_, p_ != b and turn(p_, a, b) >= ct), (n_, n_ != a and turn(a, b, n_) >= ct)) if ok]
        ms = [q for q in ms if q is not None]
        if not ms:
            continue
        if len(ms) == 1:
            # (one side alone has no second circle to agree with: the arc must carry on past the vertex on that
            # side - the circle one step further along has the same centre - or a staircase next to a corner
            # passes for one: on test18 a straight border along a plane came out a r 2400 "circle" 0.04 mm off
            # its patch)
            q, o_ = (p_, a) if (p_ != b and turn(p_, a, b) >= ct) else (n_, b)
            qq = nb[q][0] if nb[q][1] == o_ else nb[q][1]
            c1 = circ(P[q], P[a], P[b])
            c2 = circ(P[qq], P[q], P[o_]) if qq not in (a, b) and len(nb[q]) == 2 else None
            if c1 is None or c2 is None or float(np.linalg.norm(c1[0] - c2[0])) > 0.05 * c1[1] or abs(c1[1] - c2[1]) > 0.05 * c1[1]:
                continue
        m = np.mean(ms, axis=0)
        L = float(np.linalg.norm(P[b] - P[a]))
        sag = float(np.linalg.norm(m[len(FR) // 2] - 0.5 * (P[a] + P[b])))
        if sag < 0.1 * tol or sag > 0.25 * L:
            continue
        # (the two circles agree, or it is no arc: a border along the facets' staircase - a contours face cut
        # across a mesh's rows - turns one way, then the other, and its circles fall on either side; on test18
        # four patches went 0.09-0.16 mm off their facets, refused)
        if len(ms) == 2 and float(np.linalg.norm(ms[0][len(FR) // 2] - ms[1][len(FR) // 2])) > 0.3 * sag + 0.5 * tol:
            continue
        t = int(tri[k])
        c = [int(v) for v in T[t] if v != a and v != b][0]
        A = np.c_[P[b] - P[a], P[c] - P[a]]
        nv = Nrep[a] + Nrep[b]
        nv = nv / max(float(np.linalg.norm(nv)), 1e-300)
        # (its midpoint alone: three points per arc - quarters too - weighed the border so much that three
        # of test18's patches went 0.09-0.16 mm off their facets)
        for q in m:
            st = np.linalg.lstsq(A, q - P[a], rcond=None)[0]
            X.append(q)
            Nn.append(nv)
            TR.append([a, b, c])
            BA.append([1.0 - st[0] - st[1], float(st[0]), float(st[1])])
    if not X:
        return None
    return np.array(X), np.array(Nn), np.array(TR, int), np.array(BA)


def fit_fill(
    P: np.ndarray,
    T: np.ndarray,
    Nrep: np.ndarray,
    data: np.ndarray,
    tol: float,
    check: np.ndarray,
    check_tol: float,
    max_poles: int = 1600,
    chords: bool = False,
    rim_arcs: bool = False,
) -> Optional[Prim]:
    """
    ⚠️ BETWEEN THE ROUNDS THERE ARE PATCHES NO QUADRIC AND NO HEIGHT FIELD
    HOLDS. Where test16's handle flares into the scoop, the r4 rounds along
    the handle and the r2 rounds along the rim meet, and the CAD fills the
    corners between them with patches of its own - free-form, folding over
    90 degrees, bounded by a dozen pieces of round. Their facets don't lie
    on any neighbour (the best one misses by 2.5e-2 at the median) and one
    B-spline over the whole group can't follow the curvature jumping from
    1/2 to 1/4 to 0 across it. Here a piece of such a group (P: points, T:
    triangles, data: which points are the CAD's - not a T-vertex on a
    chord) is filled the way a plate is: flattened (onto its mean plane,
    or conformally - lscm_uv - when it folds too much for that), a coarse
    4x4 spline through the points, the rest a polyharmonic interpolation
    (r^5, smooth enough at its centres for a cubic B-spline to follow;
    r^2 log r - the thin plate - has a log singularity there and wants
    40x40 poles for 60 facets), and that surface sampled densely near the
    data and fitted by the sparsest B-spline that keeps the points within
    tol, the facets' inner points (check) within check_tol and the normals
    with the facets. None if no grid up to max_poles does.
    """
    from scipy.interpolate import RBFInterpolator
    from scipy.spatial import cKDTree

    if len(P) < 5 or int(np.count_nonzero(data)) < 5:
        return None
    # (a patch asked for by hand: fitted to the arcs of its border too - _rim_arcs)
    rim = _rim_arcs(P, T, Nrep, data, tol) if rim_arcs else None
    if rim is not None:
        Pa_, Na_ = np.vstack([P, rim[0]]), np.vstack([Nrep, rim[1]])
        Da_ = np.r_[np.asarray(data, bool), np.ones(len(rim[0]), bool)]

    def _rx(UV_):
        return (Pa_, T, Na_, Da_) if rim is not None else (P, T, Nrep, data)

    def _ru(UV_):
        return np.vstack([UV_, np.einsum("nk,nkd->nd", rim[3], UV_[rim[2]])]) if rim is not None else UV_

    n0 = Nrep.mean(axis=0)
    nn = float(np.linalg.norm(n0))
    UV = None
    if nn > 1e-9:
        n0 = n0 / nn
        if float((Nrep @ n0).min()) > 0.3:
            e1 = np.cross(n0, [1.0, 0.0, 0.0] if abs(n0[0]) < 0.9 else [0.0, 1.0, 0.0])
            e1 /= np.linalg.norm(e1)
            e2 = np.cross(n0, e1)
            UV = np.c_[(P - P.mean(axis=0)) @ e1, (P - P.mean(axis=0)) @ e2]
    flat = UV is not None
    UV_flat = UV
    if UV is None:
        UV = lscm_uv(P, T)
    if UV is None:
        return None
    UV_conf = None if flat else UV
    pr, thin = _fill_on(*_rx(UV), tol, check, check_tol, max_poles, _ru(UV), n0, nn)
    # ⚠️ A STRIP FLATTENED ONTO ITS MEAN PLANE IS BENT IN IT. test18's leg
    # rounds come out of the seeds as strips of osculating cylinders (r 1.2
    # to 6, 20-80 degrees each) whose facets run 1.6 mm along the leg and
    # 0.07 across: on the mean plane each strip is a curved band, and no
    # grid followed it (3e-3 off at 7.7e-4); laid out conformally it's
    # straight, and holds at 2.8e-4.
    if pr is None and flat and thin:
        UV = UV_conf = lscm_uv(P, T)
        if UV is not None:
            pr, _ = _fill_on(*_rx(UV), tol, check, check_tol, max_poles, _ru(UV), n0, nn)
            flat = False
    # ⚠️ A CONFORMAL MAP JITTERS WHERE THE FACETS ARE SLIVERS. test17's
    # window bottoms are one round wrapped 180 degrees round the slot's end,
    # its corners and middle exported as separate pieces whose seams carry
    # vertex pairs 0.01 mm apart: laid out by lscm_uv, each pair's offset
    # comes out a few percent off its 3D one, and the interpolation through
    # the points (exact at them) swung 2.2 mm off the facets between them -
    # the union of the bottom's two halves held by no grid (3e-2 off at
    # 42x23). On its mean plane the same patch interpolates within its
    # chords (4e-2), but a 180-degree bend has no mean plane. So the
    # conformal map is smoothed - least squares of (u, v) on a quadratic in
    # the points' coordinates, a map as smooth as the surface - and tried
    # again, if it turns every triangle the way it faces in 3D
    # (_smooth_uv): the whole bottom in one B-spline, 54x27 poles.
    if pr is None and not flat:
        UVs = _smooth_uv(P, T, Nrep, UV)
        if UVs is not None:
            # (0.42 between 0.5 and 0.35: test17's window bottom held at 54x27,
            # over the cap at 63x32; tried everywhere, a strip under another
            # window came out a face the file's readers can't mesh)
            pr, _ = _fill_on(*_rx(UVs), tol, check, check_tol, max_poles, _ru(UVs), n0, nn, steps=(3.0, 2.0, 1.5, 1.0, 0.7, 0.5, 0.42, 0.35, 0.25))
    # ⚠️ AND WHERE THE POINTS COME IN ROWS, THE FACETS BETWEEN THEM SAY WHERE
    # THE SURFACE IS. A CAD tessellates a round along a gently curved edge
    # in rows: the cross-section cut finely (0.07 mm on test18's r 1.2
    # window rounds), the rows 1.6-3.5 mm apart, long facets between them
    # - its chord tolerance is what keeps the surface within their sag.
    # The polyharmonic interpolation knows nothing of that: across a gap
    # of 3.5 mm with two rows either side it swung 0.16 mm off the facets
    # (thin plate 0.03) where they sag 0.009, and two strips of the same
    # round, each an osculating cylinder, couldn't become one face (nor
    # could 21 of them: the round in pieces). So, when no interpolation
    # holds, the spline is fitted to the vertices and, with a weight a
    # twentieth of theirs in all, to points spread over the facets
    # themselves: the vertices hold it (within tol, as before), the facets
    # keep it from swinging between them (their inner points within
    # check_tol, as before). Last, so a patch that held already is the same.
    # ⚠️ ONLY WHERE THE POINTS DO COME IN ROWS, AND ONLY WHEN ASKED (chords).
    # Everywhere, it held unions the interpolation had refused for good
    # reason - a round against a flat, the curvature jumping across - and
    # the exact pieces went: test8 452 -> 384 faces but 38 more polylines,
    # 33 circles and 7 ellipses fewer, test6 4 mm3 of volume; and a CAD's
    # cylinder is in rows too (its vertices on its two end circles): test4's
    # r 3 and r 5 went into 17x42 patches, 9 more polylines. So the caller
    # says when (_merge_free: slices of one round), and the points must be
    # in rows: the widest gap between the vertices (from a facet's inner
    # point to the nearest one) six times their spacing or more - 6 to 14
    # on test18's rounds, 1.5 for the median region.
    # ⚠️ AND NOT TOO FAR APART: A STRAIGHT ROUND IS A QUADRIC'S. A CAD puts
    # a round's rows where its spine turns - the chord's sag along it, like
    # the arcs' across: the gap between rows grows as the square root of
    # the spine's radius, the spacing within a row as that of the round's.
    # Slices of one round along a straight or circular edge are exact
    # quadrics, mitred where the edge has a corner, and their rows are its
    # ends: test8's r 0.5 pieces along a polygon's sides 19 to 95 times
    # their spacing apart, test16's r 1 cylinders along the handle 100 to
    # 680 - fitted on the facets, they became patches (test8: 9 ellipses
    # gone, test16: a sphere beside them refused, 801 -> 837 faces). 16
    # spacings is a spine bending on some 250 times the round's radius:
    # straight, to a quadric.
    # (chords="force": one patch the user asked for by hand - see apply_hints)
    # (chords="rim": a patch and the loose band along it - Segmenter.
    # _rim_bands: one row beside a patch that holds already, so four
    # spacings will do and there is no straight round to mistake it for)
    if pr is None and not chords:
        return None
    if pr is None and len(check) and chords != "force":
        from scipy.spatial import cKDTree

        Pd_ = P[np.asarray(data, bool)]
        tr_ = cKDTree(Pd_)
        nn_ = float(np.median(tr_.query(Pd_, k=2)[0][:, 1]))
        gap_ = float(tr_.query(check)[0].max())
        if chords == "rim":
            if gap_ < 4.0 * nn_:
                return None
        elif not 6.0 * nn_ <= gap_ <= 16.0 * nn_:
            return None
    if pr is None:
        if UV_conf is None and not (flat and thin):
            UV_conf = lscm_uv(P, T)
        for UV_ in (UV_flat, UV_conf):
            if UV_ is None:
                continue
            if chords in ("rim", "force"):
                pr = _fill_chords(*_rx(UV_), tol, check, check_tol, max_poles, _ru(UV_), n0, nn, steps=(3.0, 2.0, 1.5, 1.0, 0.7, 0.6, 0.5, 0.35, 0.25), pull=True)
            else:
                pr = _fill_chords(P, T, Nrep, data, tol, check, check_tol, max_poles, UV_, n0, nn)
            if pr is not None:
                pr.chords = True
                break
    return pr


def _chord_samples(P: np.ndarray, T: np.ndarray, UV: np.ndarray, h: float):
    """Points spread over the triangles T (3D, and in the layout UV), about
    h apart in the layout, without the vertices themselves: (X, UVx)."""
    L = np.max(np.linalg.norm(UV[T] - UV[np.roll(T, -1, axis=1)], axis=2), axis=1)
    n = np.clip(np.ceil(L / max(h, 1e-12)), 1, 16).astype(int)
    xs, us = [], []
    for m in np.unique(n):
        if m < 2:
            continue
        ij = np.array([(i, j) for i in range(m + 1) for j in range(m + 1 - i)], float)
        B = np.c_[ij, m - ij.sum(axis=1)] / m
        B = B[B.max(axis=1) < 1.0 - 1e-12]
        if not len(B):
            continue
        Tm = T[n == m]
        xs.append(np.einsum("sk,tkd->tsd", B, P[Tm]).reshape(-1, 3))
        us.append(np.einsum("sk,tkd->tsd", B, UV[Tm]).reshape(-1, 2))
    if not xs:
        return np.zeros((0, 3)), np.zeros((0, 2))
    return np.vstack(xs), np.vstack(us)


def _fill_chords(P, T, Nrep, data, tol, check, check_tol, max_poles, UV, n0, nn, steps=(3.0, 2.0, 1.5, 1.0, 0.7, 0.5, 0.35, 0.25), rho: float = 0.05, pull: bool = False):
    """fit_fill's last resort (see there) on one layout UV: the sparsest
    B-spline through the data points (weight 1) and the facets (points
    spread over them, rho of the data's weight in all) that keeps the data
    within tol, the inner points (check) within check_tol and the normals
    with the facets; None if no grid up to max_poles does."""
    from scipy.sparse import csr_matrix, eye as speye, kron as spkron, diags
    from scipy.sparse.linalg import spsolve

    uu, vv = UV[:, 0], UV[:, 1]
    eu, ev = float(np.ptp(uu)), float(np.ptp(vv))
    E = np.r_[T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]
    dE = UV[E[:, 0]] - UV[E[:, 1]]
    el = float(np.median(np.linalg.norm(dE, axis=1)))
    if min(eu, ev) <= 1e-9 or el <= 1e-9:
        return None
    elu, elv = float(np.median(np.abs(dE[:, 0]))), float(np.median(np.abs(dE[:, 1])))
    thin = max(elu, elv) > 3.0 * max(min(elu, elv), 1e-12)
    if thin:
        elu, elv = max(elu, 0.02 * el), max(elv, 0.02 * el)
    else:
        elu = elv = el
    mu, mv = 0.05 * eu + elu, 0.05 * ev + elv
    u0, u1, v0, v1 = uu.min() - mu, uu.max() + mu, vv.min() - mv, vv.max() + mv
    D = np.asarray(data, bool)
    Pd, UVd, Nd = P[D], UV[D], Nrep[D]
    Xs, UVs = _chord_samples(P, T, UV, 0.5 * (min(elu, elv) if thin else el))
    X = np.vstack([Pd, Xs])
    GU, GV = np.r_[UVd[:, 0], UVs[:, 0]], np.r_[UVd[:, 1], UVs[:, 1]]
    w = np.r_[np.ones(len(Pd)), np.full(len(Xs), rho * len(Pd) / max(len(Xs), 1))]
    for k in steps:
        nu = max(4, int(round(eu / (k * elu))) + _BS_DEG)
        nv = max(4, int(round(ev / (k * elv))) + _BS_DEG)
        if nu * nv > max_poles or nu * nv > len(X):
            break
        ku, kv = _bs_knots(u0, u1, nu), _bs_knots(v0, v1, nv)
        try:
            iu, Bu, _ = _bs_local_d1(GU, ku, nu)
            iv, Bv, _ = _bs_local_d1(GV, kv, nv)
            d = _BS_DEG + 1
            r_ = np.arange(d)
            cols = ((iu[:, None, None] + r_[None, :, None]) * nv + (iv[:, None, None] + r_[None, None, :])).reshape(-1)
            rows = np.repeat(np.arange(len(GU)), d * d)
            A = csr_matrix(((Bu[:, :, None] * Bv[:, None, :]).reshape(-1), (rows, cols)), shape=(len(GU), nu * nv))
            Du = spkron(csr_matrix(_d2_matrix(nu)), speye(nv))
            Dv = spkron(speye(nu), csr_matrix(_d2_matrix(nv)))
            M = (A.T @ diags(w) @ A + 1e-6 * (Du.T @ Du + Dv.T @ Dv)).tocsc()
            M = M + 1e-12 * max(float(M.diagonal().max()), 1e-300) * speye(nu * nv, format="csc")
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sol = np.asarray(spsolve(M, np.asarray(A.T @ (w[:, None] * X))), float)
            if not np.all(np.isfinite(sol)):
                continue
            S = SplineSurf(sol.reshape(nu, nv, 3), ku, kv, local=True)
            dv = np.abs(S.dist(Pd))
            # ⚠️ THE FACETS HOLD THE SHAPE, THEN THE VERTICES TAKE IT HOME. The
            # points on the facets lie a chord's sag off the surface, and
            # however light they keep it off the vertices by a little: the
            # coarse walls of test12's hexagonal hole (146 vertices, 6,000
            # points on 246 facets) stopped at 1.3e-3 with 15x21 poles and
            # 9.6e-4 with 20x29, for a tolerance of 6.9e-4 or 1.55e-3 as the
            # hole is cut out or not. Within four tolerances the fit is done
            # again, up to four times, with the facets' points moved onto
            # the surface just found: they still say what it is like between
            # the vertices and no longer where, and the vertices pull it in
            # (15x21: 7.3e-4, 5.7e-4; the facets' inner points at 1.2e-2
            # before and after).
            # (only for a patch and its rim - pull: the merges of a round's
            # slices are what they were)
            if pull and tol < float(dv.max()) <= 4.0 * tol and len(Xs):
                nP_ = len(Pd)
                X2 = X.copy()
                for _ in range(4):
                    X2[nP_:] = np.asarray(A[nP_:] @ sol)
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        sol = np.asarray(spsolve(M, np.asarray(A.T @ (w[:, None] * X2))), float)
                    if not np.all(np.isfinite(sol)):
                        break
                    S = SplineSurf(sol.reshape(nu, nv, 3), ku, kv, local=True)
                    dv = np.abs(S.dist(Pd))
                    if float(dv.max()) <= tol:
                        break
        except Exception:
            continue
        if not np.all(np.isfinite(dv)) or float(dv.max()) > tol:
            continue
        if len(check) and float(np.abs(S.dist(check)).max()) > check_tol:
            continue
        nd = np.einsum("ij,ij->i", S.normal_at(Pd), Nd)
        if nd.sum() < 0.0:
            S = SplineSurf(np.transpose(S.poles, (1, 0, 2)).copy(), kv, ku, local=True)
            nd = -nd
        if float(nd.min()) < 0.5:
            continue
        pr = Prim(FREE, Pd.mean(axis=0), n0 if nn > 1e-9 else Nd.mean(axis=0), 0.0, 0.0, 0.0, float(np.sqrt(np.mean(dv**2))))
        pr.free = S
        return pr
    return None


def _smooth_uv(P: np.ndarray, T: np.ndarray, Nrep: np.ndarray, UV: np.ndarray) -> Optional[np.ndarray]:
    """UV (a conformal layout of the triangles T over the points P, Nrep
    their normals) fitted by least squares with a quadratic in the points'
    coordinates (see fit_fill); None if that leaves a triangle turned
    against the way it faces in 3D - a fan's triangle over a polygon
    that isn't convex faces backwards there, and turned backwards in the
    layout it is no fold (the conformal one turns it forwards)."""
    if len(P) < 20:
        return None
    X = P - P.mean(axis=0)
    X = X / max(float(np.abs(X).max()), 1e-300)
    cols = [np.ones(len(X))] + [X[:, a] for a in range(3)] + [X[:, a] * X[:, b] for a in range(3) for b in range(a, 3)]
    Phi = np.array(cols).T
    try:
        UVs = Phi @ np.linalg.lstsq(Phi, UV, rcond=None)[0]
    except np.linalg.LinAlgError:
        return None
    n3 = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
    face = np.einsum("ij,ij->i", n3, Nrep[T].sum(axis=1))
    a, b = UVs[T[:, 1]] - UVs[T[:, 0]], UVs[T[:, 2]] - UVs[T[:, 0]]
    turn = a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0]
    real = np.linalg.norm(n3, axis=1) > 1e-12 * max(float(np.max(np.linalg.norm(n3, axis=1))), 1e-300)
    sense = np.sign(float(np.sum(np.sign(turn[real]) * np.sign(face[real]))))
    if sense == 0.0 or np.any(np.sign(turn[real]) * np.sign(face[real]) != sense):
        return None
    return UVs


def _fill_on(P, T, Nrep, data, tol, check, check_tol, max_poles, UV, n0, nn, steps=(3.0, 2.0, 1.5, 1.0, 0.7, 0.5, 0.35, 0.25)):
    """fit_fill on one flattening UV: (prim or None, whether the facets
    are thin strips there). steps: the grids tried, as facets per knot span."""
    from scipy.interpolate import RBFInterpolator
    from scipy.spatial import cKDTree

    uu, vv = UV[:, 0], UV[:, 1]
    eu, ev = float(np.ptp(uu)), float(np.ptp(vv))
    E = np.r_[T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]
    dE = UV[E[:, 0]] - UV[E[:, 1]]
    el = float(np.median(np.linalg.norm(dE, axis=1)))
    if min(eu, ev) <= 1e-9 or el <= 1e-9:
        return None, False
    # ⚠️ THE GRID FOLLOWS THE FACETS' SPACING IN EACH DIRECTION. Long thin
    # facets (a round's rows: 1.6 mm along, 0.07 across) sized by their
    # median edge got a margin and a sampling step of 1.6 mm across a band
    # 0.86 wide - the samples off the band, where the interpolation runs
    # wild, outweighed the data (3e-2 off). Only past a 3:1 spread: on an
    # even mesh the grid stays what it was.
    elu, elv = float(np.median(np.abs(dE[:, 0]))), float(np.median(np.abs(dE[:, 1])))
    thin = max(elu, elv) > 3.0 * max(min(elu, elv), 1e-12)
    if thin:
        elu, elv = max(elu, 0.02 * el), max(elv, 0.02 * el)
    else:
        elu = elv = el
    mu, mv = 0.05 * eu + elu, 0.05 * ev + elv
    u0, u1, v0, v1 = uu.min() - mu, uu.max() + mu, vv.min() - mv, vv.max() + mv
    if (u1 - u0) * (v1 - v0) / (0.16 * elu * elv) > 2e5:
        return None, thin
    D = np.asarray(data, bool)
    Pd, UVd = P[D], UV[D]

    def lsq(nu, nv, lam, u_, v_, ku, kv, X):
        # (sparse: 16 basis functions per sample, and with 20,000 samples
        # and 1,600 poles a dense least squares took minutes a fit)
        from scipy.sparse import csr_matrix, eye as speye, kron as spkron
        from scipy.sparse.linalg import spsolve

        iu, Bu, _ = _bs_local_d1(u_, ku, nu)
        iv, Bv, _ = _bs_local_d1(v_, kv, nv)
        d = _BS_DEG + 1
        r_ = np.arange(d)
        cols = ((iu[:, None, None] + r_[None, :, None]) * nv + (iv[:, None, None] + r_[None, None, :])).reshape(-1)
        rows = np.repeat(np.arange(len(u_)), d * d)
        A = csr_matrix(((Bu[:, :, None] * Bv[:, None, :]).reshape(-1), (rows, cols)), shape=(len(u_), nu * nv))
        Du = spkron(csr_matrix(_d2_matrix(nu)), speye(nv))
        Dv = spkron(speye(nu), csr_matrix(_d2_matrix(nv)))
        M = (A.T @ A + lam * (Du.T @ Du + Dv.T @ Dv)).tocsc()
        # (poles no sample reaches: a whisker of ridge keeps them put)
        M = M + 1e-12 * max(float(M.diagonal().max()), 1e-300) * speye(nu * nv, format="csc")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sol = spsolve(M, np.asarray(A.T @ X))
        sol = np.asarray(sol, float).reshape(nu * nv, 3)
        if not np.all(np.isfinite(sol)):
            raise ValueError("singular fit")
        return sol.reshape(nu, nv, 3)

    ku0, kv0 = _bs_knots(u0, u1, 4), _bs_knots(v0, v1, 4)
    try:
        S0 = SplineSurf(lsq(4, 4, 1e-4, UVd[:, 0], UVd[:, 1], ku0, kv0, Pd), ku0, kv0, local=True)
        corr = RBFInterpolator(UVd, Pd - S0.point(UVd[:, 0], UVd[:, 1]), kernel="quintic", degree=2)
    except Exception:
        return None, thin
    GU, GV = np.meshgrid(np.arange(u0, u1 + 0.4 * elu, 0.4 * elu), np.arange(v0, v1 + 0.4 * elv, 0.4 * elv), indexing="ij")
    GU, GV = GU.ravel(), GV.ravel()
    dg, _ = cKDTree(UV / [elu, elv]).query(np.c_[GU / elu, GV / elv])
    near = dg <= 1.5
    GU, GV = GU[near], GV[near]
    X = S0.point(GU, GV) + corr(np.c_[GU, GV])
    GU, GV, X = np.r_[GU, UVd[:, 0]], np.r_[GV, UVd[:, 1]], np.vstack([X, Pd])
    Nd = Nrep[D]
    # ⚠️ A CORNER SLIVER'S NORMAL ISN'T THE SURFACE'S. test17's sockets at the bore's floor (245 facets, one B-spline
    # within 3.6e-4): in three of the four copies one corner vertex is held by a single facet a twentieth of the median
    # facet's area, tilted 63 degrees, and the patch was refused for it - the chords' fallback, 1.5e-3 off, came instead
    # and its rim arcs stayed polylines. A vertex whose facets are all under a tenth of the median doesn't vote.
    FA = 0.5 * np.linalg.norm(np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]]), axis=1)
    pa = np.zeros(len(P))
    np.maximum.at(pa, T.ravel(), np.repeat(FA, 3))
    vote = pa[D] >= 0.1 * float(np.median(FA))
    if not vote.any():
        vote[:] = True
    for k in steps:
        nu = max(4, int(round(eu / (k * elu))) + _BS_DEG)
        nv = max(4, int(round(ev / (k * elv))) + _BS_DEG)
        if nu * nv > max_poles or nu * nv > len(X):
            break
        ku, kv = _bs_knots(u0, u1, nu), _bs_knots(v0, v1, nv)
        try:
            S = SplineSurf(lsq(nu, nv, 1e-6, GU, GV, ku, kv, X), ku, kv, local=True)
            dv = np.abs(S.dist(Pd))
        except Exception:
            continue
        if float(dv.max()) > tol:
            continue
        if len(check) and float(np.abs(S.dist(check)).max()) > check_tol:
            continue
        nd = np.einsum("ij,ij->i", S.normal_at(Pd), Nd)
        if nd.sum() < 0.0:
            # (the side the facets face: Su x Sv the other way round, the
            # u and v of the poles swapped)
            S = SplineSurf(np.transpose(S.poles, (1, 0, 2)).copy(), kv, ku, local=True)
            nd = -nd
        if float(nd[vote].min()) < 0.5:
            continue
        pr = Prim(FREE, Pd.mean(axis=0), n0 if nn > 1e-9 else Nd.mean(axis=0), 0.0, 0.0, 0.0, float(np.sqrt(np.mean(dv**2))))
        pr.free = S
        return pr, thin
    return None, thin


def _pt_tri_dist(Q: np.ndarray, T: np.ndarray, J: np.ndarray) -> np.ndarray:
    """Distance of each point Q[i] from the nearest of the triangles T[J[i]]
    (exact point-to-triangle distance)."""
    A, B, C = T[J, 0], T[J, 1], T[J, 2]
    P = Q[:, None, :]
    ab, ac = B - A, C - A
    nrm = np.cross(ab, ac)
    nn = np.maximum(np.einsum("...i,...i->...", nrm, nrm), 1e-300)
    # inside the triangle: the distance to its plane
    w = np.einsum("...i,...i->...", P - A, nrm) / nn
    X = P - w[..., None] * nrm
    v2 = X - A
    d00, d01, d11 = np.einsum("...i,...i->...", ab, ab), np.einsum("...i,...i->...", ab, ac), np.einsum("...i,...i->...", ac, ac)
    d20, d21 = np.einsum("...i,...i->...", v2, ab), np.einsum("...i,...i->...", v2, ac)
    den = np.maximum(d00 * d11 - d01 * d01, 1e-300)
    bv, bw = (d11 * d20 - d01 * d21) / den, (d00 * d21 - d01 * d20) / den
    inside = (bv >= 0) & (bw >= 0) & (bv + bw <= 1)
    d_in = np.where(inside, np.linalg.norm(P - X, axis=-1), np.inf)

    def seg(U, V):
        uv = V - U
        t = np.clip(np.einsum("...i,...i->...", P - U, uv) / np.maximum(np.einsum("...i,...i->...", uv, uv), 1e-300), 0.0, 1.0)
        return np.linalg.norm(P - (U + t[..., None] * uv), axis=-1)

    d = np.minimum(np.minimum(d_in, seg(A, B)), np.minimum(seg(B, C), seg(C, A)))
    return d.min(axis=1)


# --- 5.3d  one sheet over a known face ----------------------------------------
#
# ⚠️ A FACE KNOWN WHOLE IS ONE SHEET, HOLES AND ALL. fit_fill was made for pieces the segmentation puts together: on the
# facets as Phase A merged them (a polygon cut in a fan: a concave one has triangles turned over, and the patch was
# refused for its own normals), a ring of them cut in two before anything was tried. With the CAD's faces told by the
# file (known_faces) the triangles are the exporter's own and all on one surface: laid flat - on their mean plane, by
# the screw that sweeps them, conformally, on a rectangle - and fitted by sparse least squares on ever finer grids, the
# parameters moved to where the surface has the points. Of 1,329 free-form faces of test12, 14, 19 and 20 it holds
# 1,318 in one sheet (fit_fill, whole: 1,244), in a third of the time.


def _tri_loops(T: np.ndarray) -> Optional[List[List[int]]]:
    """the border of the triangles T as loops of vertices, in their own turn; None if it pinches or a side has two"""
    he = set()
    for a, b, c in T.tolist():
        for e in ((a, b), (b, c), (c, a)):
            if e in he:
                return None
            he.add(e)
    nxt: Dict[int, int] = {}
    for x, y in sorted(he):
        if (y, x) not in he:
            if x in nxt:
                return None
            nxt[x] = y
    out = []
    while nxt:
        s = next(iter(nxt))
        L, v = [s], nxt.pop(s)
        while v != s:
            if v not in nxt:
                return None
            L.append(v)
            v = nxt.pop(v)
        out.append(L)
    return out


def _one_sheet(T: np.ndarray) -> np.ndarray:
    """
    The triangles T without the spots where some lie over others: one of each written twice, then none of those that go
    along one side the same way, nor of the fewer ones on one side of a vertex where the border pinches. T as it was if
    that takes more than 2% of them, or cuts it in two.
    ⚠️ AN EXPORTER WRITES SOME TWICE. Two faces of test27 (70 mm2 and 1,200 triangles each) had two spots of four to six
    triangles laid over one another: no border to go round, so no layout along it, and 32 pieces for two faces of the CAD.
    """
    _, first = np.unique(np.sort(T, axis=1), axis=0, return_index=True)
    left = set(first.tolist())
    tris = T.tolist()
    for _ in range(8):
        sides: Dict[Tuple[int, int], List[int]] = defaultdict(list)
        for i in sorted(left):
            a, b, c = tris[i]
            for e in ((a, b), (b, c), (c, a)):
                sides[e].append(i)
        off = {i for q in sides.values() if len(q) > 1 for i in q}
        if not off:
            starts = [e[0] for e in sides if (e[1], e[0]) not in sides]
            for v in {v for v in starts if starts.count(v) > 1}:
                # (the fans round it, side by side)
                fan, fans = {i for i in left if v in tris[i]}, []
                while fan:
                    todo, one = [fan.pop()], set()
                    while todo:
                        i = todo.pop()
                        one.add(i)
                        near = {k for k in fan if len(set(tris[i]) & set(tris[k])) > 1}
                        fan -= near
                        todo += near
                    fans.append(one)
                off |= set().union(*sorted(fans, key=lambda f: (len(f), min(f)))[:-1])
        if not off:
            break
        left -= off
    out = T[sorted(left)]
    if len(T) - len(out) > max(4, 0.02 * len(T)) or not len(out) or _tri_loops(out) is None:
        return T
    # (in one piece still)
    seen, todo, sides = {0}, [0], defaultdict(list)
    for i, (a, b, c) in enumerate(out.tolist()):
        for e in ((a, b), (b, c), (c, a)):
            sides[frozenset(e)].append(i)
    while todo:
        a, b, c = out[todo.pop()].tolist()
        for e in ((a, b), (b, c), (c, a)):
            new = [k for k in sides[frozenset(e)] if k not in seen]
            seen.update(new)
            todo += new
    return out if len(seen) == len(out) else T


def _turned_share(T: np.ndarray, UV: np.ndarray, big: np.ndarray) -> float:
    """the part of the layout UV that lies the other way up (triangles that aren't slivers: big)"""
    A, B, C = UV[T[big, 0]], UV[T[big, 1]], UV[T[big, 2]]
    s = (B[:, 0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (B[:, 1] - A[:, 1]) * (C[:, 0] - A[:, 0])
    return float(min(-s[s < 0].sum(), s[s > 0].sum()) / max(float(np.abs(s).sum()), 1e-300))


def _rect_uv(P: np.ndarray, T: np.ndarray, loop: List[int], holes: List[List[int]]) -> Optional[np.ndarray]:
    """
    A disc laid on a rectangle: the four sharpest corners of its border (loop) on the corners, chord lengths along the
    sides, the inside by mean value coordinates - it can't fold, whatever the shape. holes: other loops, each counted as
    filled by a fan.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    n0, L = len(P), np.array(loop)
    m = len(L)
    if m < 4:
        return None
    for H in holes:
        c = len(P)
        P = np.vstack([P, P[H].mean(axis=0)])
        T = np.vstack([T, [(H[i], H[i - 1], c) for i in range(len(H))]])
    n = len(P)
    ang = np.zeros(n)
    I, J, Wt = [], [], []
    for k in range(3):
        i, j, l = T[:, k], T[:, (k + 1) % 3], T[:, (k + 2) % 3]
        a, b = P[j] - P[i], P[l] - P[i]
        la, lb = np.maximum(np.linalg.norm(a, axis=1), 1e-300), np.maximum(np.linalg.norm(b, axis=1), 1e-300)
        th = np.arccos(np.clip(np.einsum("ij,ij->i", a, b) / la / lb, -1.0, 1.0))
        np.add.at(ang, i, th)
        t2 = np.tan(0.5 * np.minimum(th, 3.1))
        I += [i, i]
        J += [j, l]
        Wt += [t2 / la, t2 / lb]
    I, J, Wt = np.concatenate(I), np.concatenate(J), np.concatenate(Wt)
    d = np.linalg.norm(P[np.roll(L, -1)] - P[L], axis=1)
    per = float(d.sum())
    s = np.r_[0.0, np.cumsum(d)][:-1]
    cs: List[int] = []
    for k in np.argsort(ang[L], kind="stable").tolist():  # (none within a fiftieth of the way round of another)
        if all(min(abs(s[k] - s[c]), per - abs(s[k] - s[c])) > 0.02 * per for c in cs):
            cs.append(k)
            if len(cs) == 4:
                break
    if len(cs) < 4:
        return None
    cs.sort()
    D = [float((s[cs[(i + 1) % 4]] - s[cs[i]]) % per) for i in range(4)]
    lu, lv = 0.5 * (D[0] + D[2]), 0.5 * (D[1] + D[3])
    Q = np.array([[0.0, 0.0], [lu, 0.0], [lu, lv], [0.0, lv]])
    UV, on = np.zeros((n, 2)), np.zeros(n, bool)
    on[L] = True
    for i in range(4):
        k = cs[i]
        while k != cs[(i + 1) % 4]:
            f = float((s[k] - s[cs[i]]) % per) / D[i]
            UV[L[k]] = (1.0 - f) * Q[i] + f * Q[(i + 1) % 4]
            k = (k + 1) % m
    ins = np.flatnonzero(~on)
    if len(ins):
        at = np.full(n, -1)
        at[ins] = np.arange(len(ins))
        k = at[I] >= 0
        I, J, Wt = I[k], J[k], Wt[k]
        q = at[J] >= 0
        b = np.zeros((len(ins), 2))
        np.add.at(b, at[I[~q]], Wt[~q, None] * UV[J[~q]])
        r = np.arange(len(ins))
        M = coo_matrix((np.r_[-Wt[q], np.bincount(at[I], Wt, minlength=len(ins))], (np.r_[at[I[q]], r], np.r_[at[J[q]], r])), shape=(len(ins),) * 2).tocsc()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            UV[ins] = np.asarray(spsolve(M, b)).reshape(-1, 2)
    return UV[:n0] if np.all(np.isfinite(UV)) else None


def _ribbon_uv(P: np.ndarray, T: np.ndarray, loop: List[int]) -> Optional[np.ndarray]:
    """
    A long narrow disc laid straight, whatever way it bends: along it the heat that flows from one end to the other (at
    the pace of the length on the face), across it from one long side to the other, neither held on the other two sides.
    None for a face that is no ribbon.
    ⚠️ A STRIP 1 MM WIDE ROUND THREE SIDES OF A PART (test27, 70 mm2 and 100 mm long; test24 has it too) is a hook on any
    flat layout, and the grid over the hook's box had no poles to spare for its bends: 15 to 23 pieces of plane, cylinder
    and spline for one face of the CAD. The four sharpest corners of its border are not its ends either.
    """
    import itertools

    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu

    L, n = np.array(loop), len(P)
    m = len(L)
    e = P[T[:, [1, 2, 0]]] - P[T]
    a2 = np.linalg.norm(np.cross(e[:, 0], -e[:, 2]), axis=1)
    d = np.linalg.norm(P[np.roll(L, -1)] - P[L], axis=1)
    per, area = float(d.sum()), 0.5 * float(a2.sum())
    if m < 6 or per * per < 60.0 * area:
        return None
    # its ends: of the sharpest corners the four that leave two long sides the most alike and two short ones
    ang = np.zeros(n)
    for k in range(3):
        a, b = e[:, k], -e[:, (k + 2) % 3]
        np.add.at(ang, T[:, k], np.arctan2(a2, np.einsum("ij,ij->i", a, b)))
    s = np.r_[0.0, np.cumsum(d)][:-1]
    wide = 2.0 * area / per
    top = sorted(np.argsort(ang[L], kind="stable")[:12].tolist())
    best = None
    for c in itertools.combinations(top, 4):
        D = [float((s[c[(i + 1) % 4]] - s[c[i]]) % per) for i in range(4)]
        for q in (0, 1):
            long_, short = (D[q], D[q + 2]), (D[1 - q], D[3 - q])
            if max(short) <= 4.0 * wide and min(long_) > 2.0 * max(short):
                f = abs(long_[0] - long_[1]) + sum(short) + 0.5 * wide * float(ang[L[list(c)]].sum())
                if best is None or f < best[0]:
                    best = (f, c if q == 0 else (c[1], c[2], c[3], c[0]))
    if best is None:
        return None
    c = best[1]
    side = [L[np.arange(c[i], c[i] + (c[(i + 1) % 4] - c[i]) % m + 1) % m] for i in range(4)]
    # (the cotangents, whole: cut off at 50 a straight stretch in triangles 5 mm by 0.1 was no longer straight)
    I, J, V = [], [], []
    for k in range(3):
        i, j = T[:, (k + 1) % 3], T[:, (k + 2) % 3]
        w = 0.5 * np.einsum("ij,ij->i", e[:, k], -e[:, (k + 2) % 3]) / np.maximum(a2, 1e-12 * float(a2.max()))
        I += [i, j, i, j]
        J += [j, i, i, j]
        V += [-w, -w, w, w]
    K = coo_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(n, n)).tocsr()

    def flow(lo, hi):
        x = np.zeros(n)
        x[hi] = 1.0
        ins = np.setdiff1d(np.arange(n), np.r_[lo, hi])
        if len(ins):
            x[ins] = splu(K[ins][:, ins].tocsc()).solve(-(K[ins] @ x))
        return x

    try:
        u, v = flow(side[3], side[1]), flow(side[0], side[2])
    except Exception:
        return None
    if not (np.all(np.isfinite(u)) and np.all(np.isfinite(v))):
        return None
    # u at the pace of the length: how fast it goes on each triangle, by where it is
    h = e[:, [1, 2, 0]]
    N = np.cross(e[:, 0], -e[:, 2]) / np.maximum(a2, 1e-300)[:, None]
    g = np.linalg.norm(sum(u[T[:, k]][:, None] * np.cross(N, h[:, k]) for k in range(3)), axis=1) / np.maximum(a2, 1e-300)
    ok = a2 > 1e-9 * float(a2.max())
    nb = min(200, max(8, m // 4))
    b = np.clip((u[T].mean(axis=1) * nb).astype(int), 0, nb - 1)
    A_, G = np.bincount(b[ok], a2[ok], minlength=nb), np.bincount(b[ok], (a2 * g)[ok], minlength=nb)
    pace = np.interp(np.arange(nb), np.flatnonzero(A_ > 0), (A_ / np.maximum(G, 1e-300))[A_ > 0])
    # and slower where the border's vertices crowd, as they do in its bends: even knots are closer there (the root of how
    # many a millimetre, evened out over a few steps: with no more than the length test27's needed twice the poles)
    many = np.maximum(np.histogram(u[L], np.linspace(0.0, 1.0, nb + 1))[0] / np.maximum(pace, 1e-300), 0.1 * m / float(pace.sum()))
    w = np.exp(-0.125 * np.arange(-8.0, 9.0) ** 2)
    pace = pace * np.exp(0.5 * np.convolve(np.pad(np.log(many), 8, mode="edge"), w / w.sum(), "valid"))
    x = np.r_[0.0, np.cumsum(pace)] * 0.5 * per / float(pace.sum())
    return np.c_[np.interp(u, np.linspace(0.0, 1.0, nb + 1), x), v * wide]


def _screw_uv(P: np.ndarray, T: np.ndarray, FN: np.ndarray, A: np.ndarray, drift: bool = False) -> Optional[np.ndarray]:
    """
    A face swept by a screw - a thread's flank, turn after turn, that every flat layout lays over itself - by the angle
    about its axis, followed from vertex to vertex, and the way along its profile; None for any other. (Its facets'
    normals are a chord's step off: a residual of 0.01-0.02 on test14's and test20's threads, the next motion's 3 to 30
    times that.) drift: the profile moves steadily as it turns, and the way along it is told without that.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import breadth_first_order

    f = _screw_fit(P[T].mean(axis=1), FN, np.maximum(A, 1e-12))
    if f is None:
        return None
    a, c, h, r1, r2 = f
    D = P - c
    t = D @ a
    e1, e2 = ortho_frame(a)
    x, y = D @ e1, D @ e2
    rho = np.hypot(x, y)
    if r1 > 3e-2 or r2 < 2.0 * r1 or 2.0 * math.pi * abs(h) < 1e-2 * rho.mean() or rho.min() < 1e-3 * rho.max():
        return None
    n = len(P)
    E = np.r_[T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]
    order, prev = breadth_first_order(coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(n, n)).tocsr(), int(E[0, 0]), directed=False)
    if len(order) < n:
        return None
    raw = np.arctan2(y, x)
    th = raw.copy()
    for v in order[1:].tolist():
        q = prev[v]
        th[v] = th[q] + (raw[v] - raw[q] + math.pi) % (2.0 * math.pi) - math.pi
    if float(np.ptp(th)) < math.pi:
        return None
    K = np.c_[rho, t - h * th]
    K = K - K.mean(axis=0)
    if drift:
        x = th - th.mean()
        K = K - np.outer(x, x @ K / (x @ x))
    return np.c_[th * math.hypot(float(rho.mean()), h), K @ np.linalg.svd(K, full_matrices=False)[2][0]]


def _sheet_lsq(P, UV, Tm, Bm, nu: int, nv: int, tol: float, past: np.ndarray) -> Optional["SplineSurf"]:
    """
    The nu x nv spline by least squares on the vertices P (laid at UV) and, lightly - a twentieth of their weight in
    all - on points of the facets (corners Tm, weights Bm), which say what it is like between the vertices and not
    where: they are drawn onto the surface found and it is fitted again, four times (as _fill_chords). It goes on past
    the border by a twentieth of the face and by `past`: an edge bulging off a face 0.01 mm wide was projected on the
    rim of the surface, all of it on one point.
    """
    from scipy.sparse import csr_matrix, eye as speye, kron as spkron, diags
    from scipy.sparse.linalg import splu

    lo, hi = UV.min(axis=0), UV.max(axis=0)
    mg = 0.05 * (hi - lo) + past
    ku, kv = _bs_knots(lo[0] - mg[0], hi[0] + mg[0], nu), _bs_knots(lo[1] - mg[1], hi[1] + mg[1], nv)
    G = np.vstack([UV, np.einsum("sk,skd->sd", Bm, UV[Tm])])
    X = np.vstack([P, np.einsum("sk,skd->sd", Bm, P[Tm])])
    n = len(P)
    w = np.r_[np.ones(n), np.full(len(Tm), 0.05 * n / max(len(Tm), 1))]
    iu, Bu, _ = _bs_local_d1(G[:, 0], ku, nu)
    iv, Bv, _ = _bs_local_d1(G[:, 1], kv, nv)
    d = _BS_DEG + 1
    r_ = np.arange(d)
    cols = ((iu[:, None, None] + r_[None, :, None]) * nv + (iv[:, None, None] + r_[None, None, :])).reshape(-1)
    M = csr_matrix(((Bu[:, :, None] * Bv[:, None, :]).reshape(-1), (np.repeat(np.arange(len(G)), d * d), cols)), shape=(len(G), nu * nv))
    Du, Dv = spkron(csr_matrix(_d2_matrix(nu)), speye(nv)), spkron(speye(nu), csr_matrix(_d2_matrix(nv)))
    N = (M.T @ diags(w) @ M + 1e-6 * (Du.T @ Du + Dv.T @ Dv)).tocsc()
    N = N + 1e-12 * max(float(N.diagonal().max()), 1e-300) * speye(nu * nv, format="csc")
    lu = splu(N)
    sol = None
    for it in range(5):
        sol = lu.solve(np.asarray(M.T @ (w[:, None] * X)))
        if not np.all(np.isfinite(sol)):
            return None
        S = np.asarray(M @ sol)
        off = float(np.linalg.norm(S[:n] - P, axis=1).max())
        if off <= 0.5 * tol or off > 30.0 * tol:
            break
        X[n:] = S[n:]
    return SplineSurf(sol.reshape(nu, nv, 3), ku, kv, local=True)


SHEET_POLES = 5000  # a sheet's grid has so many poles at most
SCREW_SHEET_POLES = 50000  # a multi-turn thread needs a finer grid along the helix


def fit_sheet(P: np.ndarray, T: np.ndarray, tol: float, check: np.ndarray, check_tol: float, rim=None, fine: bool = False) -> Optional[Prim]:
    """
    One B-spline over the triangles T of the points P, every one of them the CAD's: the vertices within tol, the facets'
    inner points (check) within check_tol, no more than 0.2% of the area facing off by 60 degrees or more. The sparsest
    grid of the first layout that holds; None if none does. rim: points of its border's curves between the vertices
    (_rim_points: the two ends, how far along, the point), held as these are.
    fine: only the layouts along a screw or a ribbon, on grids up to SCREW_SHEET_POLES - for a thread the usual ones don't hold.
    """
    n = len(P)
    ea, eb, et, eX = rim[:4] if rim is not None else (np.zeros(0, int), np.zeros(0, int), np.zeros(0), np.zeros((0, 3)))
    PX = np.vstack([P, eX])
    c = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
    A = 0.5 * np.linalg.norm(c, axis=1)
    FN = c / np.maximum(2.0 * A, 1e-300)[:, None]
    E = np.r_[T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]]
    big = 2.0 * A > 0.02 * (np.linalg.norm(P[E[:, 0]] - P[E[:, 1]], axis=1).reshape(3, -1).max(axis=0)) ** 2  # (a sliver's normal is noise)
    if not big.any():
        big[:] = True
    n0 = (FN * A[:, None]).sum(axis=0)
    nn = float(np.linalg.norm(n0))
    n0 = n0 / max(nn, 1e-300)
    lay = [lambda: _screw_uv(P, T, FN, A)]
    if nn > 1e-9 * float(A.sum()) and float((FN[big] @ n0).min()) > 0.1:
        e1 = np.cross(n0, [1.0, 0.0, 0.0] if abs(n0[0]) < 0.9 else [0.0, 1.0, 0.0])
        e1 /= np.linalg.norm(e1)
        lay.append(lambda: np.c_[(P - P.mean(axis=0)) @ e1, (P - P.mean(axis=0)) @ np.cross(n0, e1)])
    lay.append(lambda: lscm_uv(P, T))
    loops, ribbon = _tri_loops(T), lambda: None
    if loops:
        per = [float(np.linalg.norm(P[np.roll(l, -1)] - P[l], axis=1).sum()) for l in loops]
        j = int(np.argmax(per))
        if all(x < 0.6 * per[j] for i, x in enumerate(per) if i != j):  # (a ring's two rims are as long: it goes round)
            lay.append(lambda: _rect_uv(P, T, loops[j], [l for i, l in enumerate(loops) if i != j]))
        if all(x < 0.05 * per[j] for i, x in enumerate(per) if i != j):  # (a pinhole or two are nothing to it)
            ribbon = lambda: _ribbon_uv(P, T, loops[j])
            lay.append(ribbon)
    # (⚠️ a fillet 1 mm wide along a spiral, 21 mm of radius down to 19 in a turn: the way along its profile followed the
    # radius and folded 4% of it over, no other layout held 130 mm of it, and test21's one face came out in 69)
    lay.append(lambda: _screw_uv(P, T, FN, A, drift=True))
    Q = P[T].mean(axis=1)
    pole_cap = SCREW_SHEET_POLES if fine else SHEET_POLES
    for fn in (lay[0], lay[-1], ribbon) if fine else lay:
        UV = fn()
        if UV is None or float(np.ptp(UV, axis=0).min()) <= 1e-9 or _turned_share(T, UV, big) > 0.02:
            continue
        UV = np.vstack([UV, (1.0 - et)[:, None] * UV[ea] + et[:, None] * UV[eb]])
        for k in (8.0, 5.0, 3.0, 2.0, 1.4, 1.0, 0.7, 0.5, 0.35, 0.25, 0.18):  # facets to a knot span
            dE = UV[E[:, 0]] - UV[E[:, 1]]
            Le = np.linalg.norm(dE, axis=1)
            el = float(np.median(Le))
            eu, ev = np.ptp(UV, axis=0)
            elu, elv = np.median(np.abs(dE), axis=0)
            thin = max(elu, elv) > 3.0 * max(min(elu, elv), 1e-12)
            elu, elv = (max(elu, 0.02 * el), max(elv, 0.02 * el)) if thin else (el, el)
            if fn is ribbon:  # (its few rows are anywhere across it)
                thin, elv = True, max(elv, 0.25 * ev)
            nu, nv = max(4, int(round(eu / (k * elu))) + _BS_DEG), max(4, int(round(ev / (k * elv))) + _BS_DEG)
            if nu * nv > pole_cap:
                break
            # the facets' points: two to a knot span
            step = 0.5 * min(elu, elv) * max(k, 1.0) if thin else 0.5 * min(eu / max(nu - _BS_DEG, 1), ev / max(nv - _BS_DEG, 1))
            m = np.clip(np.ceil(Le.reshape(3, -1).max(axis=0) / max(step, 1e-12)), 2, 14).astype(int)
            Tm, Bm = [], []
            for q in np.unique(m):
                ij = np.array([(a, b) for a in range(q + 1) for b in range(q + 1 - a)], float)
                B = np.c_[ij, q - ij.sum(axis=1)] / q
                B = B[B.max(axis=1) < 1.0 - 1e-12]
                t = T[m == q]
                Tm.append(np.repeat(t, len(B), axis=0))
                Bm.append(np.tile(B, (len(t), 1)))
            Tm, Bm = np.vstack(Tm), np.vstack(Bm)
            if nu * nv > len(P) + len(Tm):
                break
            S = None
            for turn in range(3):
                try:
                    S = _sheet_lsq(PX, UV, Tm, Bm, nu, nv, tol, 0.5 * np.array([elu, elv]))
                    if S is None:
                        break
                    u, v = S.uv(PX)
                    off = float(np.linalg.norm(S.point(u, v) - PX, axis=1).max())
                except Exception:
                    S = None
                    break
                if (fine or fn is ribbon) and off > tol:
                    # On a multi-turn helix the projection can select a different
                    # turn even though the supplied UV already fits the vertices,
                    # and at a ribbon's bends five rim points of 855 went astray.
                    # Keep that valid layout instead of rejecting a good sheet.
                    direct = float(np.linalg.norm(S.point(UV[:, 0], UV[:, 1]) - PX, axis=1).max())
                    if direct <= tol and _turned_share(T, UV, big) <= 2e-3:
                        off = direct
                        break
                if off <= tol or off > 40.0 * tol or turn == 2:
                    break
                U2 = np.c_[u, v]  # (where the surface has the points, if that turns nothing over)
                if _turned_share(T, U2, big) > 2e-3:
                    break
                UV = U2
            if S is None or not off <= tol:
                continue
            S.keep_near(np.vstack([UV, np.einsum("sk,skd->sd", Bm, UV[Tm])]))
            side = np.einsum("ij,ij->i", S.normal_at(Q), FN)
            if float((side * A).sum()) < 0.0:
                S = SplineSurf(np.transpose(S.poles, (1, 0, 2)).copy(), S.kv, S.ku, local=True)
                S.keep_near(np.vstack([UV, np.einsum("sk,skd->sd", Bm, UV[Tm])])[:, ::-1])
                side = -side
            if float(A[big & (side < 0.5)].sum()) > 2e-3 * float(A.sum()) or (len(check) and float(np.abs(S.dist(check)).max()) > check_tol):
                continue
            pr = Prim(FREE, P.mean(axis=0), n0, 0.0, 0.0, 0.0, float(np.sqrt(np.mean(S.dist(P) ** 2))))
            pr.free = S
            return pr
    return None


def _rim_points(P: np.ndarray, chains, tol: float):
    """
    ⚠️ A SHEET THROUGH ITS VERTICES SWINGS BETWEEN THEM, AND ITS EDGE WITH IT: the curve through a border's vertices stood
    3e-3 to 4e-2 off the sheets on its two sides, past what a pcurve may (snap_arcs), and 67 borders of test19 stayed
    polylines. Here the border's own curve is laid first - per chain of vertices with one neighbour (indices in P,
    whether it closes, the neighbour's surface if it is a quadric): the circle snap_arcs would find, else the spline
    through them, on the neighbour where that is exact - and three points of it a side are data for the sheet, the same
    ones for the sheet across it. (ea, eb, t, X, chain): the side's ends, how far along, the point; None without any.
    """
    ea, eb, et, eX, ec = [], [], [], [], []
    fr = np.array([0.25, 0.5, 0.75])
    for ids, closed, nb in chains:
        ids = np.asarray(ids)
        Q = P[ids]
        if len(Q) < 3:
            continue
        seg = np.linalg.norm(np.diff(Q, axis=0), axis=1)
        L = float(np.linalg.norm(Q[-1] - Q[0]))
        if float(seg.min()) <= 1e-9 or not closed and L <= 1e-9:
            continue
        d = (Q[-1] - Q[0]) / max(L, 1e-300)
        bow = math.inf if closed else float(np.linalg.norm((Q - Q[0]) - np.outer((Q - Q[0]) @ d, d), axis=1).max())
        if bow <= 0.1 * tol:
            continue
        cv, Qk = None, Q[:-1] if closed else Q
        circ = _plane_circle(Qk, nb) if nb is not None and nb.kind == PLANE and len(Qk) >= 3 else None
        if circ is None and len(Qk) >= 3:
            f = _arc_fit_circle(Qk)
            circ = CCircle(f[0], f[2], f[3], f[4], float(f[1])) if f is not None else None
        if circ is not None and circ.r < 1e4 and float(np.abs(circ.dist(Qk)).max()) <= tol and float(np.abs(circ.dist(Qk)).max()) < 0.2 * bow \
                and arc_deviation(circ, Q) <= max(tol, 0.12 * float(seg.max())):
            cv = circ
        mids = (Q[:-1, None, :] * (1.0 - fr)[None, :, None] + Q[1:, None, :] * fr[None, :, None]).reshape(-1, 3)
        if cv is None and len(Q) >= 4:
            cv = _chain_spline(Q)
        if cv is None:
            continue
        try:
            X = np.asarray(cv.point(cv.param(mids)), float).reshape(-1, 3)
        except Exception:
            continue
        if nb is not None and nb.kind != FREE:
            X = X - nb.dist(X)[:, None] * nb.normal_at(X)
        off = np.linalg.norm(X - mids, axis=1)
        if not np.all(np.isfinite(X)) or float((off - 0.25 * np.repeat(seg, len(fr))).max()) > 0.0:
            continue
        ea.append(np.repeat(ids[:-1], len(fr)))
        eb.append(np.repeat(ids[1:], len(fr)))
        et.append(np.tile(fr, len(seg)))
        eX.append(X)
        ec.append(np.full(len(X), len(ec)))
    return (np.concatenate(ea), np.concatenate(eb), np.concatenate(et), np.vstack(eX), np.concatenate(ec)) if ea else None


def _worker_sheet(task):
    """
    fit_sheet for a known face: held at its border's curves too, else at its vertices alone; then with three times the
    tolerances. Where the whole border doesn't hold (a chain laid wrong: three vertices at a corner make a circle), the
    chains the vertices' sheet stands farthest from are let go, one, two, four of them.
    ⚠️ AND A LONG SIDE WITH NO VERTEX ON IT STAYS A LINE: nine facets of test14, 25 mm long, took a sheet that bulged 0.1
    mm past them between their ends, and its edges that tolerance. The sides it leaves by more than ten tolerances are
    data too. Those inside the face as well: a fillet of test15, 22 mm long and 0.04 mm a strip, in one face with the
    blend at its end, took a sheet 0.14 mm off its strips a millimetre from it, between the points looked at. A sheet
    still that far off is no sheet.
    """
    P, T, tol, check, check_tol, rim, E = task
    L_ = np.linalg.norm(P[np.roll(T, -1, axis=1)] - P[T], axis=2)
    far_ = np.sort(np.stack([T, np.roll(T, -1, axis=1)], axis=2), axis=2)[L_ > 8.0 * np.maximum(L_.min(axis=1), 1e-12)[:, None]]
    E = np.unique(np.vstack([np.sort(np.asarray(E, int).reshape(-1, 2), axis=1), far_]), axis=0)
    long_ = np.linalg.norm(P[E[:, 0]] - P[E[:, 1]], axis=1)
    many = np.clip(np.ceil(long_ / max(4.0 * float(np.median(L_.min(axis=1))), 1e-9)), 4, 48).astype(int)

    def fit(w, r):
        try:
            return fit_sheet(P, T, w * tol, check, w * check_tol, r, fine)
        except Exception:
            return None

    def held(w, r, pr):
        if not len(E):
            return pr
        k = np.repeat(np.arange(len(E)), many - 1)
        t = np.concatenate([np.arange(1, q) / q for q in many.tolist()])
        a, b = E[k].T
        X = (1.0 - t)[:, None] * P[a] + t[:, None] * P[b]

        def off(pr):
            d = np.zeros(len(E))
            np.maximum.at(d, k, np.abs(pr.dist(X)))
            return d

        d = off(pr)
        m = d[k] > 10.0 * tol
        if not m.any():
            return pr
        x = (a[m], b[m], t[m], X[m], np.zeros(int(m.sum()), int))
        q = fit(w, x if r is None else tuple(np.concatenate([u, v]) for u, v in zip(r, x)))
        lim = max(10.0 * tol, 3.0 * w * check_tol)
        return q if q is not None and float(off(q).max()) <= lim else pr if float(d.max()) <= lim else None

    # (⚠️ the fine grids last, once three times the tolerances hold nothing either: before them test15's thread went from
    # 20x155 poles to 52x439, the file to twice its size and a rim from a curve to a polyline)
    for fine, w in ((False, 1.0), (False, 3.0), (True, 1.0), (True, 3.0)):
        pr = fit(w, rim) if rim is not None else None
        if pr is not None:
            return held(w, rim, pr)
        pr = fit(w, None)
        if pr is not None:
            if rim is not None:
                far = np.zeros(int(rim[4].max()) + 1)
                np.maximum.at(far, rim[4], np.abs(pr.dist(rim[3])))
                worst = np.argsort(-far, kind="stable")
                for k in (1, 2, 4):
                    m = ~np.isin(rim[4], worst[:k])
                    r = tuple(x[m] for x in rim)
                    q = fit(w, r) if m.any() else None
                    if q is not None:
                        return held(w, r, q)
            return held(w, None, pr)
    return None


class RollingBall:
    """
    The ball of radius rho touching walls A and B: centre c with
    A.dist(c) = sA*rho and B.dist(c) = sB*rho (sA, sB: the side it sits on).
    The contact points are c - sA*rho*nA(c) and c - sB*rho*nB(c).
    """

    def __init__(self, A: Prim, B: Prim, sA: float, sB: float, rho: float):
        self.A, self.B = A, B
        self.sA, self.sB, self.rho = float(sA), float(sB), float(rho)
        self.spine = None  # (points, arc length) once marched

    def _tangent(self, c):
        t = np.cross(self.A.normal_at(c), self.B.normal_at(c))
        tl = np.linalg.norm(t, axis=1)
        return t / np.maximum(tl, 1e-300)[:, None], tl

    def centre(self, c0, P=None, plane_pt=None, plane_n=None, iters: int = 40, exact: bool = False):
        """
        Newton onto the spine. Third equation: the centre is in the plane
        through P normal to the spine (the foot of P), or in a given plane.
        Returns (c, ok).
        """
        c = np.array(c0, float)
        ok = np.ones(len(c), bool)
        h = 1e-6 * self.rho
        for _ in range(iters):
            nA, nB = self.A.normal_at(c), self.B.normal_at(c)
            t, tl = self._tangent(c)
            if P is not None and not exact:
                f3, g3 = np.einsum("ij,ij->i", c - P, t), t
            elif P is not None:
                # ⚠️ THE TANGENT TURNS WITH THE CENTRE: its derivative belongs
                # in the Jacobian (exact=True). Without it (g3 = t) Newton
                # crawls at 0.85 a step where the spine bends, and 40 steps
                # left test13's corner vertices 1e-5..3e-3 off their centre.
                # ⚠️ BUT THE GROWTH KEEPS THE CHEAP ITERATION: its "no centre"
                # where the spine bends sharply is what stops a fillet at the
                # end caps of test8's r0.3 rods (with exact centres it ran down
                # the rod and left islands that no face could hold). Exact
                # centres serve the steps that place facets one by one after
                # the fillet is known: pieces taken in, the last facets at the
                # corners.
                f3 = np.einsum("ij,ij->i", c - P, t)
                g3 = np.empty_like(c)
                for k in range(3):
                    e = np.zeros(3)
                    e[k] = h
                    tp, _ = self._tangent(c + e)
                    tm, _ = self._tangent(c - e)
                    g3[:, k] = (np.einsum("ij,ij->i", c + e - P, tp) - np.einsum("ij,ij->i", c - e - P, tm)) / (2.0 * h)
            else:
                f3, g3 = np.einsum("ij,ij->i", c - plane_pt, plane_n), plane_n
            F = np.c_[self.A.dist(c) - self.sA * self.rho, self.B.dist(c) - self.sB * self.rho, f3]
            J = np.stack([nA, nB, g3], axis=1)
            bad = (np.abs(np.linalg.det(J)) < 1e-10) | (tl < 1e-6)
            J[bad] = np.eye(3)
            dc = np.linalg.solve(J, -F[:, :, None])[:, :, 0]
            dc[bad] = 0.0
            ok &= ~bad
            st = np.linalg.norm(dc, axis=1)
            dc *= np.minimum(1.0, 0.5 * self.rho / np.maximum(st, 1e-300))[:, None]
            c = c + dc
            if float(st.max()) < 1e-12:
                break
        # a centre that doesn't sit on both offsets isn't a centre
        ok &= (np.abs(self.A.dist(c) - self.sA * self.rho) <= 1e-6 * self.rho) & (np.abs(self.B.dist(c) - self.sB * self.rho) <= 1e-6 * self.rho)
        return c, ok

    def contacts(self, c):
        """Unit vectors from the centre to the contact points on A and on B."""
        return -self.sA * self.A.normal_at(c), -self.sB * self.B.normal_at(c)

    def _arc_frame(self, c):
        a, b = self.contacts(c)
        cab = np.clip(np.einsum("ij,ij->i", a, b), -1.0, 1.0)
        e2 = b - cab[:, None] * a
        e2 /= np.maximum(np.linalg.norm(e2, axis=1), 1e-300)[:, None]
        return a, e2, np.arccos(cab)

    def foot(self, P, c0, iters: int = 40, exact: bool = False):
        """(centre, |P - c| - rho, theta across the arc: 0 on A, 1 on B, ok)."""
        c, ok = self.centre(c0, P=P, iters=iters, exact=exact)
        w = P - c
        res = np.linalg.norm(w, axis=1) - self.rho
        a, e2, ph = self._arc_frame(c)
        th = np.arctan2(np.einsum("ij,ij->i", w, e2), np.einsum("ij,ij->i", w, a)) / np.maximum(ph, 1e-12)
        return c, res, th, ok & (ph > 1e-3)

    def surface_point(self, c, th, dr=None):
        a, e2, ph = self._arc_frame(c)
        ang = np.asarray(th, float) * ph
        rr = self.rho if dr is None else (self.rho + np.asarray(dr, float))[:, None]
        return c + rr * (np.cos(ang)[:, None] * a + np.sin(ang)[:, None] * e2)

    def march(self, c_start: np.ndarray, length: float, h: float, near=None, reach: float = 0.0):
        """Spine polyline through c_start, up to `length` each way (stops
        where the walls turn parallel and the ball has nowhere to sit, and,
        given the data's centres `near`, once it is `reach` past them)."""
        tree = None
        if near is not None and len(near):
            from scipy.spatial import cKDTree

            tree = cKDTree(np.asarray(near, float))
        runs = {}
        for sgn in (1.0, -1.0):
            pts = []
            c = np.asarray(c_start, float)[None, :]
            d = sgn * self._tangent(c)[0][0]
            s, hk = 0.0, h
            while s < length:
                cp = c + hk * d
                cn, ok = self.centre(cp, plane_pt=cp, plane_n=d[None, :])
                step = float(np.linalg.norm(cn - c))
                if not ok[0] or step < 0.2 * hk or step > 3.0 * hk:
                    break
                tn, tl = self._tangent(cn)
                if tl[0] < 1e-3:
                    break
                dn = tn[0] if float(tn[0] @ d) >= 0.0 else -tn[0]
                # the step follows the bend: about 3 degrees of turn at most
                kap = math.acos(min(1.0, float(dn @ d))) / step
                hk = min(h, max(0.02 * h, 0.05 / max(kap, 1e-12)))
                d = dn
                s += step
                pts.append(cn[0])
                c = cn
                if len(pts) > 8 and float(np.linalg.norm(cn[0] - c_start)) < 0.5 * h:
                    break  # the spine closed on itself
                if tree is not None and tree.query(cn[0])[0] > reach:
                    break
            runs[sgn] = pts
        S = np.array(runs[-1.0][::-1] + [np.asarray(c_start, float)] + runs[1.0])
        L = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(S, axis=0), axis=1))])
        self.spine = (S, L)
        return S, L

    def spine_param(self, c: np.ndarray) -> np.ndarray:
        """Arc length along the marched spine of centres lying on it."""
        S, L = self.spine
        if getattr(self, "_stree", None) is None or self._stree[0] is not S:
            from scipy.spatial import cKDTree

            self._stree = (S, cKDTree(S))
        c = np.atleast_2d(np.asarray(c, float))
        _, j = self._stree[1].query(c)
        best_s = L[j].astype(float)
        best_d = np.linalg.norm(S[j] - c, axis=1)
        for off in (-1, 0):  # the segments before and after the nearest node
            a = np.clip(j + off, 0, len(S) - 2)
            seg = S[a + 1] - S[a]
            sl = np.maximum(np.einsum("ij,ij->i", seg, seg), 1e-300)
            t = np.clip(np.einsum("ij,ij->i", c - S[a], seg) / sl, 0.0, 1.0)
            d = np.linalg.norm(S[a] + t[:, None] * seg - c, axis=1)
            m = d < best_d
            best_d = np.where(m, d, best_d)
            best_s = np.where(m, L[a] + t * np.sqrt(sl), best_s)
        return best_s

    def spine_point(self, s: np.ndarray) -> np.ndarray:
        """Exact spine points at arc lengths s (interpolated, then projected)."""
        S, L = self.spine
        s = np.clip(np.asarray(s, float), L[0], L[-1])
        c0 = np.c_[np.interp(s, L, S[:, 0]), np.interp(s, L, S[:, 1]), np.interp(s, L, S[:, 2])]
        t, _ = self._tangent(c0)
        c, _ = self.centre(c0, plane_pt=c0, plane_n=t)
        return c

    def spine_analytic(self, tol: float) -> bool:
        """The spine is a line or a circle: the fillet is a cylinder or a
        torus, and the quadric fit already does it exactly."""
        S = self.spine[0]
        if len(S) < 5:
            return True
        ctr = S.mean(axis=0)
        _, sv, Vt = np.linalg.svd(S - ctr)
        if float(np.abs((S - ctr) @ Vt[1:].T).max()) <= tol:
            return True
        if float(np.abs((S - ctr) @ Vt[2]).max()) > tol:
            return False
        x, y = (S - ctr) @ Vt[0], (S - ctr) @ Vt[1]
        try:
            cx, cy, r = taubin_circle(x, y)
        except Exception:
            return False
        return bool(np.isfinite(r) and float(np.abs(np.hypot(x - cx, y - cy) - r).max()) <= tol)


    def spine_quadric(self, tol: float) -> Optional["Prim"]:
        """The cylinder (straight spine) or torus (circular spine) the ball
        sweeps, when the spine is one - None otherwise."""
        S = self.spine[0] if self.spine is not None else None
        if S is None or len(S) < 3:
            return None
        ctr = S.mean(axis=0)
        _, _, Vt = np.linalg.svd(S - ctr)
        if float(np.abs((S - ctr) @ Vt[1:].T).max()) <= tol:
            return Prim(AXIAL, ctr, Vt[0] / np.linalg.norm(Vt[0]), float(self.rho), 0.0)
        if len(S) < 5 or float(np.abs((S - ctr) @ Vt[2]).max()) > tol:
            return None
        x, y = (S - ctr) @ Vt[0], (S - ctr) @ Vt[1]
        try:
            cx, cy, r = taubin_circle(x, y)
        except Exception:
            return None
        if not (np.isfinite(r) and float(np.abs(np.hypot(x - cx, y - cy) - r).max()) <= tol):
            return None
        return Prim(TORUS, ctr + cx * Vt[0] + cy * Vt[1], Vt[2] / np.linalg.norm(Vt[2]), float(r), 0.0, float(self.rho))


def _bs_knots_graded(t0: float, t1: float, n: int, ts: np.ndarray, w: np.ndarray, deg: int = _BS_DEG) -> np.ndarray:
    """Clamped knots for n poles, spaced so that every span holds the same
    integral of the density w (sampled at ts)."""
    cw = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(ts))])
    inner = np.interp(np.linspace(0.0, cw[-1], n - deg + 1), cw, ts)
    inner[0], inner[-1] = t0, t1
    return np.concatenate([np.full(deg, t0), inner, np.full(deg, t1)])


def _fillet_domain(ball: RollingBall, th: np.ndarray, s: np.ndarray):
    """
    (theta0, theta1, s0, s1): the data's footprint plus a margin.
    ⚠️ SMALL MARGINS. Past the data the spine may run on a wall's phantom
    extension: on test13 the ball between the bore and the slot's R2 round,
    once the round turns tangent into a plane, keeps rolling around the
    round's axis with a radius under rho (0.44 mm) - a folded tube nobody
    needs. The margin only has to catch the rim's projection.
    """
    d0, d1 = float(th.min()), float(th.max())
    mt = 0.05 * max(d1 - d0, 0.2)
    L = ball.spine[1]
    e0, e1 = float(s.min()), float(s.max())
    ms = max(0.02 * (e1 - e0), 0.02 * ball.rho)
    return max(d0 - mt, -0.5), min(d1 + mt, 1.5), max(e0 - ms, float(L[0])), min(e1 + ms, float(L[-1]))


class FilletCorrection:
    """Radial correction h(theta, s) over a rolling-ball surface: a cubic
    tensor B-spline, constant past its domain."""

    def __init__(self, coef: np.ndarray, ku: np.ndarray, kv: np.ndarray):
        self.coef, self.ku, self.kv = coef, ku, kv

    def __call__(self, th, s) -> np.ndarray:
        Bu = _bs_basis(np.clip(th, self.ku[0], self.ku[-1]), self.ku, self.coef.shape[0])
        Bv = _bs_basis(np.clip(s, self.kv[0], self.kv[-1]), self.kv, self.coef.shape[1])
        return np.einsum("ni,ij,nj->n", Bu, self.coef, Bv)


def fit_fillet_correction(dom, th, s, r, th_c, s_c, r_c, tol: float, check_tol: float, soft_w: float = 0.05) -> Optional[FilletCorrection]:
    """
    ⚠️ THE MESH ISN'T ON THE EXACT FILLET EITHER. The CAD writes a
    rolling-ball fillet as a B-spline that approximates it (test13: 5 poles
    across a 90-degree arc, 1e-3 off the true circle), and the mesh is cut
    from that B-spline: 5e-4 to 1.6e-3 from the exact surface in places,
    three times tol_fit; where the ball changes wall (the bore turning
    tangent into the top edge's round) the exact surface of the first pair
    is off the same way. The rolling ball stays the model and a smooth
    radial correction h(theta, s) takes the difference, fitted like
    fit_free: the sparsest grid with the strongest smoothing that brings
    the vertices within tol and keeps the facets' interior (weak data)
    within check_tol. None if nothing does.
    """
    t0, t1, s0, s1 = dom
    n = len(th)
    # ⚠️ AND NOTHING WILD WHERE THERE IS NO DATA. The domain is a rectangle
    # in (theta, s), the fillet's end often isn't: on test13 a 6x6 grid
    # passed the vertices and swung to 0.08 mm in an empty corner, and no
    # B-spline could follow it. The correction stays within twice the
    # largest one the data asks for, all over the domain.
    gu, gv = np.meshgrid(np.linspace(t0, t1, 25), np.linspace(s0, s1, 61), indexing="ij")
    gu, gv = gu.ravel(), gv.ravel()
    h_max = 2.0 * max(float(np.abs(r).max()) if n else 0.0, float(np.abs(r_c).max()) if len(r_c) else 0.0) + tol
    for nv in (4, 6, 8, 12, 16, 24, 32):
        for nu in (4, 5, 6):
            if nu * nv > max(16, n // 2):
                continue
            ku, kv = _bs_knots(t0, t1, nu), _bs_knots(s0, s1, nv)
            A = (_bs_basis(np.clip(th, t0, t1), ku, nu)[:, :, None] * _bs_basis(np.clip(s, s0, s1), kv, nv)[:, None, :]).reshape(n, nu * nv)
            Ac = (_bs_basis(np.clip(th_c, t0, t1), ku, nu)[:, :, None] * _bs_basis(np.clip(s_c, s0, s1), kv, nv)[:, None, :]).reshape(len(th_c), nu * nv)
            Du, Dv = _d2_matrix(nu), _d2_matrix(nv)
            Rg = np.vstack([np.kron(Du, np.eye(nv)), np.kron(np.eye(nu), Dv)])
            sc = float(np.linalg.norm(A)) / max(float(np.linalg.norm(Rg)), 1e-12)
            AtA = A.T @ A + soft_w**2 * (Ac.T @ Ac)
            Atb = A.T @ r + soft_w**2 * (Ac.T @ r_c)
            RtR = Rg.T @ Rg
            for lam in (1e-3, 1e-4, 1e-5, 1e-6):
                try:
                    c = np.linalg.solve(AtA + (lam * sc**2) * RtR + (1e-6 * sc**2) * np.eye(nu * nv), Atb)
                except np.linalg.LinAlgError:
                    continue
                if float(np.abs(A @ c - r).max()) > tol or float(np.abs(Ac @ c - r_c).max()) > check_tol:
                    continue
                fc = FilletCorrection(c.reshape(nu, nv), ku, kv)
                if float(np.abs(fc(gu, gv)).max()) > h_max:
                    continue
                return fc
    return None


def fillet_spline(ball: RollingBall, dom, tol: float, corr: Optional[FilletCorrection] = None) -> Optional[SplineSurf]:
    """
    The fillet (plus its correction) as a tensor B-spline over the domain:
    least squares through a grid of exact points, poles added until the
    grid's midpoints are within tol.
    ⚠️ THE KNOTS FOLLOW THE CURVATURE. Where the walls turn almost parallel
    the spine bends hard (test13: radius 3 mm at the sides of the bore, 2 mm
    on the far side of the arc) and elsewhere it's nearly straight: uniform
    knots needed 128 poles along the spine for 1e-5, most of them wasted.
    Spaced by the square root of the curvature, 48-64 are enough; the grid
    is spaced the same way, so no span goes without samples.
    """
    t0, t1, s0, s1 = dom
    if s1 - s0 < 1e-6 or t1 - t0 < 1e-6:
        return None
    dr = (lambda u, v: corr(np.full(len(v), u), v)) if corr is not None else (lambda u, v: None)
    tf = np.linspace(s0, s1, max(64, int(math.ceil((s1 - s0) / (0.02 * ball.rho))) + 1))
    Cf = ball.spine_point(tf)
    Rf = np.stack([ball.surface_point(Cf, np.full(len(tf), u), dr(u, tf)) for u in (t0, 0.5 * (t0 + t1), t1)])
    hf = tf[1] - tf[0]
    k = np.zeros(len(tf))
    k[1:-1] = np.linalg.norm(Rf[:, 2:] - 2.0 * Rf[:, 1:-1] + Rf[:, :-2], axis=2).max(axis=0) / hf**2
    k[0], k[-1] = k[1], k[-2]
    w = np.sqrt(k + 1.0 / (s1 - s0))
    cw = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(tf))])
    mu, mv = 17, 6 * 128
    us = np.linspace(t0, t1, mu)
    vs = np.interp(np.linspace(0.0, cw[-1], mv), cw, tf)
    C = ball.spine_point(vs)
    Q = np.stack([ball.surface_point(C, np.full(mv, u), dr(u, vs)) for u in us])  # (mu, mv, 3)
    um = 0.5 * (us[1:] + us[:-1])
    vm = 0.5 * (vs[1:] + vs[:-1])
    Cm = ball.spine_point(vm)
    Qm = np.stack([ball.surface_point(Cm, np.full(len(vm), u), dr(u, vm)) for u in um])
    for nv in (8, 12, 16, 24, 32, 48, 64, 96, 128):
        kv = _bs_knots_graded(s0, s1, nv, tf, w)
        Pv, Mv = np.linalg.pinv(_bs_basis(vs, kv, nv)), _bs_basis(vm, kv, nv)
        for nu in (7, 9):
            ku = _bs_knots(t0, t1, nu)
            poles = np.einsum("ia,abk,jb->ijk", np.linalg.pinv(_bs_basis(us, ku, nu)), Q, Pv)
            err = float(np.linalg.norm(np.einsum("ia,abk,jb->ijk", _bs_basis(um, ku, nu), poles, Mv) - Qm, axis=2).max())
            if err <= tol:
                # (local: up to 128 poles along the spine, and every
                # projection onto it evaluated all of them - the long
                # facets' checks of 28/11/2026 made test13's phase C 49 -> 80 s)
                return SplineSurf(poles, ku, kv, local=True)
    return None


def normal_deviation(prim: Prim, P: np.ndarray, Nrep: np.ndarray) -> float:
    """
    Mean angular deviation (degrees) between the faces' normals and the
    normal the primitive predicts at their centroids.

    ⚠️ THIS IS THE MAIN DISCRIMINANT, more than the points' distance.
    Real example: a hole wall tessellated in strips as tall as the whole
    part has vertices only on the two edges. Those points lie EXACTLY on
    both a cylinder and a sphere (r = sqrt(50^2+250^2)), and the
    positional residual can't decide: floating-point noise wins. The
    normals, though, are horizontal, while the sphere would want them
    tilted 79 degrees.

    ⚠️ It's evaluated on the VERTICES, not the face's centroid. In the
    case above, the strip's centroid falls on the sphere's equator, where
    the sphere's normal is also horizontal: the comparison there
    distinguishes nothing. On the vertices (at the two edges) the sphere
    is off by 79 degrees and gets rejected.
    """
    if len(P) == 0:
        return 0.0
    pn = prim.normal_at(P)
    d = np.abs(np.einsum("ij,ij->i", pn, Nrep))
    return float(np.degrees(np.arccos(np.clip(d, -1.0, 1.0))).mean())


def rank_primitives(P, Nrep, N, W, allow_sphere=True, allow_cone=True, flat_slope: float = 1e-3, max_ndev: float = 25.0, allow_torus: bool = True) -> List[Prim]:
    """
    All plausible primitives, SORTED by residual (progressive penalty to
    prefer the simpler models).

    ⚠️ Returns a LIST, not just the winner. On a small neighborhood the
    residual is nearly identical for different primitives: a hole wall can
    look like a sphere. If the first choice grows badly, the caller must
    be able to fall back to the second instead of wasting the faces.
    """
    cands = []
    pl = fit_plane(P)
    if pl:
        cands.append((pl.rms * 1.00, pl))
    ax = fit_axial(P, N, W)
    span_ = float(np.linalg.norm(P.max(axis=0) - P.min(axis=0))) or 1.0
    if ax is None or ax.rms > 1e-4 * span_:
        # thin band: the axis from the normals is degenerate, try the
        # revolution one instead (see fit_axial_rev)
        alt = fit_axial_rev(P, Nrep, np.ones(len(P)))
        if alt is not None and (ax is None or alt.rms < ax.rms):
            ax = alt
    if ax:
        if abs(ax.slope) < flat_slope:
            ax.slope = 0.0
            cands.append((ax.rms * 1.06, ax))
        elif allow_cone:
            cands.append((ax.rms * 1.15, ax))
    if allow_sphere:
        sp = fit_sphere(P)
        if sp:
            cands.append((sp.rms * 1.10, sp))
    # ⚠️ the torus must be fitted on points, not faces: it needs the
    #    per-vertex repeated normals (Nrep), not one per face.
    tr = fit_torus(P, Nrep, np.ones(len(P))) if allow_torus else None
    if tr:
        cands.append((tr.rms * 1.25, tr))  # penalty: only wins if it must
    keep = []
    for sc, pr in cands:
        nd = normal_deviation(pr, P, Nrep)
        if nd <= max_ndev:
            keep.append((sc, pr))
    keep.sort(key=lambda c: c[0])
    return [c[1] for c in keep]


_ALIVE: List[object] = []  # OCC builders to keep alive (SWIG/pybind: references)


def _keep(obj):
    _ALIVE.append(obj)
    return obj


_EDGE_ERR = (
    "ok",
    "point projection failed",
    "parameter out of range",
    "different points on a closed curve",
    "infinite parameter",
    "inconsistent point and parameter",
    "line through coincident points",
)


def _mk_vertex(p: np.ndarray, tol: float):
    """
    Vertex with an EXPLICIT tolerance.
    BRepBuilderAPI_MakeVertex uses Precision::Confusion() = 1e-7 mm. The
    recomputed nodes sit on the curves within the mesh's noise (~1e-5 mm on
    a 500 mm part): with 1e-7, every MakeEdge fails with "inconsistent
    point and parameter". The tolerance has to be sized to the real
    deviation.
    """
    v = TopoDS_Vertex()
    BRep_Builder().MakeVertex(v, _mk_pnt(p), float(max(tol, 1e-7)))
    return v


def _mk_dir(v: np.ndarray):
    v = np.asarray(v, dtype=float)
    n = np.linalg.norm(v)
    if n < 1e-12:
        raise ValueError("null direction")
    v = v / n
    return gp_Dir(float(v[0]), float(v[1]), float(v[2]))


def _mk_pnt(p: np.ndarray):
    p = np.asarray(p, dtype=float)
    return gp_Pnt(float(p[0]), float(p[1]), float(p[2]))


# --- 5C.1  nonlinear primitive refinement (Levenberg-Marquardt) ---------------
#
# ⚠️ THIS IS WHERE THE PREVIOUS DISASTER USED TO COME FROM.
# The algebraic fit (normals' covariance + Taubin) is only a SEED: on a
# 90-degree arc it gets the radius wrong by 0.1 mm and the axis by 1e-4
# rad. With that error the cylinder is no longer tangent to the plane and
# every boolean degenerates. The true minimization of the orthogonal
# distance brings the residual down to the mesh's noise level (1e-5 mm),
# i.e. the exact nominal value.

LM_MAX_PTS = 900
LM_MAX_SLOPE = 3.0  # = the fitters' max_slope: atan(3) = 71.6 degrees

# ⚠️ THE LM LOOP IS COMPILED (numba) WHEN AVAILABLE. Profiled on test0 (-j 1):
# lm_refine was 53% of the run - 300k residual evaluations on arrays of a
# few hundred points, i.e. numpy call overhead, not arithmetic (OCCT: 5%).
# The kernel below is the SAME algorithm step by step (numeric Jacobian,
# same lambda schedule, same stopping rules), only without the interpreter.
# Without numba, or with REFIT_NO_NUMBA=1, the Python loop runs.
_lm_core = None
if not os.environ.get("REFIT_NO_NUMBA"):
    try:
        import numba as _nb

        @_nb.njit(cache=True, fastmath=False)
        def _lm_res(mode, x, P, w, c0, a0, u0, v0, fix_r, fs, out):
            n = P.shape[0]
            if mode == 0:  # sphere
                cx = c0[0] + x[0]
                cy = c0[1] + x[1]
                cz = c0[2] + x[2]
                R = x[3] if math.isnan(fix_r) else fix_r
                for i in range(n):
                    dx = P[i, 0] - cx
                    dy = P[i, 1] - cy
                    dz = P[i, 2] - cz
                    out[i] = w[i] * (math.sqrt(dx * dx + dy * dy + dz * dz) - R)
            else:
                ax = a0[0] + x[0] * u0[0] + x[1] * v0[0]
                ay = a0[1] + x[0] * u0[1] + x[1] * v0[1]
                az = a0[2] + x[0] * u0[2] + x[1] * v0[2]
                an = math.sqrt(ax * ax + ay * ay + az * az)
                ax /= an
                ay /= an
                az /= an
                cx = c0[0] + x[2] * u0[0] + x[3] * v0[0]
                cy = c0[1] + x[2] * u0[1] + x[3] * v0[1]
                cz = c0[2] + x[2] * u0[2] + x[3] * v0[2]
                if mode == 1:  # torus: centre also slides along a0
                    cx += x[4] * a0[0]
                    cy += x[4] * a0[1]
                    cz += x[4] * a0[2]
                for i in range(n):
                    dx = P[i, 0] - cx
                    dy = P[i, 1] - cy
                    dz = P[i, 2] - cz
                    t = dx * ax + dy * ay + dz * az
                    ex = dx - t * ax
                    ey = dy - t * ay
                    ez = dz - t * az
                    rho = math.sqrt(ex * ex + ey * ey + ez * ez)
                    if mode == 1:
                        v = math.hypot(rho - x[5], t) - x[6]
                    elif mode == 2:  # radius held
                        v = rho - fix_r
                    elif mode == 3:  # cylinder
                        v = rho - x[4]
                    else:  # cone, free (4) or held (5) taper
                        S = x[5] if mode == 4 else fs
                        v = (rho - (x[4] + S * t)) / math.sqrt(1.0 + S * S)
                    out[i] = w[i] * v
            for i in range(n):
                if not math.isfinite(out[i]):
                    out[i] = 1e12

        @_nb.njit(cache=True, fastmath=False)
        def _lm_core(mode, x0, P, w, c0, a0, u0, v0, fix_r, fs, iters, stall):
            x = x0.copy()
            n = P.shape[0]
            m = x.shape[0]
            r = np.empty(n)
            _lm_res(mode, x, P, w, c0, a0, u0, v0, fix_r, fs, r)
            cost = np.dot(r, r)
            lam = 1e-3
            converged = False
            hist = np.empty(iters)
            J = np.empty((n, m))
            rp = np.empty(n)
            rn = np.empty(n)
            xp = np.empty(m)
            dx = np.zeros(m)
            for it_ in range(iters):
                if converged:
                    break
                hist[it_] = cost
                if stall and it_ >= 20 and cost > 0.5 * hist[it_ - 10]:
                    break
                for k in range(m):
                    h = 1e-7 * max(1.0, abs(x[k]))
                    xp[:] = x
                    xp[k] += h
                    _lm_res(mode, xp, P, w, c0, a0, u0, v0, fix_r, fs, rp)
                    for i in range(n):
                        J[i, k] = (rp[i] - r[i]) / h
                A = J.T @ J
                g = J.T @ r
                dA = np.empty(m)
                for k in range(m):
                    dA[k] = max(A[k, k], 1e-12)
                xs = 1e-13 * (1.0 + np.sqrt(np.dot(x, x)))
                for _try in range(30):
                    M = A.copy()
                    for k in range(m):
                        M[k, k] += lam * dA[k]
                    ok = True
                    try:
                        dx = np.linalg.solve(M, -g)
                    except Exception:
                        ok = False
                    if not ok:
                        lam *= 10.0
                        continue
                    if np.sqrt(np.dot(dx, dx)) < xs:
                        converged = True
                        break
                    xn = x + dx
                    _lm_res(mode, xn, P, w, c0, a0, u0, v0, fix_r, fs, rn)
                    cn = np.dot(rn, rn)
                    if cn < cost:
                        converged = (cost - cn) < 1e-7 * max(cost, 1e-300) or cn < 1e-24 * n
                        x = xn
                        r[:] = rn
                        cost = cn
                        lam = max(lam * 0.3, 1e-12)
                        break
                    lam *= 10.0
                    if lam > 1e10:
                        break
                if lam > 1e10 or converged:
                    break
                if np.sqrt(np.dot(dx, dx)) < 1e-14 * (1.0 + np.sqrt(np.dot(x, x))):
                    break
            return x
    except Exception:  # numba missing or broken: Python loop
        _lm_core = None


def lm_refine(prim: "Prim", P: np.ndarray, W: Optional[np.ndarray] = None, iters: int = 80, fix_r: Optional[float] = None, stall: bool = False, fix_slope: Optional[float] = None) -> "Prim":
    """Minimizes the orthogonal points-to-surface distance. Returns a new Prim.
    fix_r: cylinder or sphere with the radius held at that value (only the
    position and the axis move).
    fix_slope: cone with the taper held at that value (axis, position and
    radius move).
    stall: give up on a fit that crawls (exploratory fits on a seed only)."""
    if prim is None or len(P) < 4:
        return prim
    if prim.kind == PLANE:
        return prim  # SVD is already optimal for the plane
    P_all = P
    if len(P) > LM_MAX_PTS:  # on huge regions the sample is enough
        sel = np.linspace(0, len(P) - 1, LM_MAX_PTS).astype(int)
        P = P[sel]
        if W is not None:
            W = W[sel]

    w = np.ones(len(P)) if W is None else np.sqrt(np.maximum(W, 1e-12))
    w = w / w.mean()

    if prim.kind == SPHERE:
        c0 = prim.center.astype(float).copy()
        x = np.array([0.0, 0.0, 0.0, float(prim.r0)]) if fix_r is None else np.zeros(3)

        def build(v):
            return Prim(SPHERE, c0 + v[:3], None, float(v[3]) if fix_r is None else float(fix_r))

        def batch(X):
            R_ = X[:, 3:4] if fix_r is None else float(fix_r)
            return np.linalg.norm(P[None, :, :] - (c0[None, :] + X[:, :3])[:, None, :], axis=2) - R_

    elif prim.kind == TORUS:
        a0 = prim.axis / np.linalg.norm(prim.axis)
        u0, v0 = ortho_frame(a0)
        c0 = prim.center.astype(float).copy()
        x = np.array([0.0, 0.0, 0.0, 0.0, 0.0, float(prim.r0), float(prim.r1)])

        def build(v):
            a = a0 + v[0] * u0 + v[1] * v0
            a = a / np.linalg.norm(a)
            c = c0 + v[2] * u0 + v[3] * v0 + v[4] * a0
            return Prim(TORUS, c, a, float(v[5]), 0.0, float(v[6]))

        def batch(X):
            A = a0[None, :] + X[:, 0:1] * u0[None, :] + X[:, 1:2] * v0[None, :]
            A = A / np.linalg.norm(A, axis=1)[:, None]
            C = c0[None, :] + X[:, 2:3] * u0[None, :] + X[:, 3:4] * v0[None, :] + X[:, 4:5] * a0[None, :]
            D = P[None, :, :] - C[:, None, :]
            T = np.einsum("knj,kj->kn", D, A)
            rho = np.linalg.norm(D - T[:, :, None] * A[:, None, :], axis=2)
            return np.hypot(rho - X[:, 5:6], T) - X[:, 6:7]

    else:
        a0 = prim.axis / np.linalg.norm(prim.axis)
        u0, v0 = ortho_frame(a0)
        c0 = prim.center.astype(float).copy()
        is_cyl = (abs(prim.slope) < 1e-9 and fix_slope is None) or fix_r is not None
        fs = None if (is_cyl or fix_slope is None) else float(fix_slope)
        # ⚠️ THE REFERENCE POINT GOES WHERE THE POINTS ARE. With the cone's
        # origin far along the axis from the data, a tilt of the axis moves
        # the band by (distance x angle) and the radius has to chase it: the
        # parameters are strongly coupled and LM crawled for the full 80
        # iterations on more than a third of the fits (a 107k-triangle part). Same
        # surface, origin at the data's mean height: well conditioned.
        tm = float(np.mean((P - c0) @ a0))
        c0 = c0 + tm * a0
        r_ref = float(prim.r0) + (0.0 if is_cyl else float(prim.slope) * tm)
        if fix_r is not None:
            x = np.zeros(4)
        else:
            x = np.array([0.0, 0.0, 0.0, 0.0, r_ref]) if (is_cyl or fs is not None) else np.array([0.0, 0.0, 0.0, 0.0, r_ref, float(prim.slope)])

        def build(v):
            a = a0 + v[0] * u0 + v[1] * v0
            a = a / np.linalg.norm(a)
            c = c0 + v[2] * u0 + v[3] * v0
            if fix_r is not None:
                return Prim(AXIAL, c, a, float(fix_r), 0.0)
            return Prim(AXIAL, c, a, float(v[4]), 0.0 if is_cyl else (fs if fs is not None else float(v[5])))

        def batch(X):
            A = a0[None, :] + X[:, 0:1] * u0[None, :] + X[:, 1:2] * v0[None, :]
            A = A / np.linalg.norm(A, axis=1)[:, None]
            C = c0[None, :] + X[:, 2:3] * u0[None, :] + X[:, 3:4] * v0[None, :]
            D = P[None, :, :] - C[:, None, :]
            T = np.einsum("knj,kj->kn", D, A)
            rho = np.linalg.norm(D - T[:, :, None] * A[:, None, :], axis=2)
            if fix_r is not None:
                return rho - float(fix_r)
            if is_cyl:
                return rho - X[:, 4:5]
            S_ = X[:, 5:6] if fs is None else fs
            return (rho - (X[:, 4:5] + S_ * T)) / np.sqrt(1.0 + S_ * S_)

    if _lm_core is not None:
        _z = np.zeros(3)
        if prim.kind == SPHERE:
            mode, fr, fsl, A0, U0, V0 = 0, (np.nan if fix_r is None else float(fix_r)), 0.0, _z, _z, _z
        elif prim.kind == TORUS:
            mode, fr, fsl, A0, U0, V0 = 1, np.nan, 0.0, a0, u0, v0
        else:
            A0, U0, V0, fsl = a0, u0, v0, (0.0 if fs is None else fs)
            fr = np.nan if fix_r is None else float(fix_r)
            mode = 2 if fix_r is not None else (3 if is_cyl else (5 if fs is not None else 4))
        xo = _lm_core(mode, np.asarray(x, dtype=float), np.ascontiguousarray(P, dtype=float), np.ascontiguousarray(w, dtype=float), np.asarray(c0, dtype=float), np.asarray(A0, dtype=float), np.asarray(U0, dtype=float), np.asarray(V0, dtype=float), fr, float(fsl), int(iters), bool(stall))
        return _lm_finish(prim, build(xo), P_all)

    # ⚠️ ALL THE PERTURBATIONS IN ONE PASS. The Jacobian is numeric: m+1
    # residual evaluations per step, and building a Prim for each one cost
    # more than the arithmetic (on a 107k-triangle part, 8.6 million dist() calls were 70%
    # of phase B). Here the m perturbed parameter vectors go through numpy
    # together.
    def resid_batch(X):
        with np.errstate(all="ignore"):
            R_ = w[None, :] * batch(np.atleast_2d(X))
        return np.where(np.isfinite(R_), R_, 1e12)

    def resid(v):
        return resid_batch(v[None, :])[0]

    r = resid(x)
    cost = float(r @ r)
    lam = 1e-3
    m = len(x)
    converged = False
    hist = []
    for it_ in range(iters):
        if converged:
            break
        # ⚠️ A FIT THAT CRAWLS IS A FIT ON THE WRONG DATA: a 25 mm cone on
        # a 0.05 mm patch of tiny facets drifts for the full 80 iterations,
        # the cost halving every 10 or 20 - 37% of all the fits on a 107k-triangle part,
        # most of the segmentation time. A real surface converges in under
        # twenty... but not always: a wall whose rail vertices are off by
        # the CAD's own approximation takes longer, and stopping those -
        # even only the seeds' exploratory fits - changes what the seeds grow
        # into (test4's R3 corner split in two, 52 -> 61 faces). So only
        # Phase B's seed fits give up (past twenty iterations, less than a
        # halving over ten): Phase B keeps nothing but closed holes, whose
        # fits converge at once, and Phase C redoes the segmentation anyway.
        hist.append(cost)
        if stall and it_ >= 20 and cost > 0.5 * hist[-11]:
            break
        h = 1e-7 * np.maximum(1.0, np.abs(x))
        J = ((resid_batch(x[None, :] + np.diag(h)) - r[None, :]) / h[:, None]).T
        A = J.T @ J
        g = J.T @ r
        dA = np.diag(np.maximum(np.diag(A), 1e-12))
        xs = 1e-13 * (1.0 + float(np.linalg.norm(x)))
        for _try in range(30):
            try:
                dx = np.linalg.solve(A + lam * dA, -g)
            except np.linalg.LinAlgError:
                lam *= 10.0
                continue
            # ⚠️ at the minimum every step fails, and lambda used to climb
            # from 1e-12 to 1e10 - 22 more solves and residuals per fit -
            # before giving up. A step already below the rounding of the
            # parameters can't improve anything: that IS convergence.
            if float(np.linalg.norm(dx)) < xs:
                converged = True
                break
            xn = x + dx
            rn = resid(xn)
            cn = float(rn @ rn)
            if cn < cost:
                # ⚠️ 1e-9 relative kept LM going ~40 iterations per fit on
                # exact data (the cost shrinks linearly under a numeric
                # Jacobian): 1e-7 relative, or residuals at a picometer,
                # is already far below any tolerance downstream
                converged = (cost - cn) < 1e-7 * max(cost, 1e-300) or cn < 1e-24 * len(P)
                x, r, cost = xn, rn, cn
                lam = max(lam * 0.3, 1e-12)
                break
            lam *= 10.0
            if lam > 1e10:
                break
        if lam > 1e10 or converged:
            break
        if np.linalg.norm(dx) < 1e-14 * (1.0 + np.linalg.norm(x)):
            break

    return _lm_finish(prim, build(x), P_all)


def _lm_finish(prim: "Prim", out: "Prim", P_all: np.ndarray) -> "Prim":
    """Window checks on the refined primitive (shared by both LM loops)."""
    # ⚠️ LM CAN RUN AWAY TOWARD THE DEGENERATE CONE, and the script used to
    # die. A cone's residual is  (rho - r0 - s*t) / hypot(1, s):  as s -> oo
    # the cone becomes a PLANE and the cost keeps dropping, so the minimum
    # isn't where you'd expect. On test9, LM reached s = 77.8 (semi-angle
    # 89.26 degrees) with a NEGATIVE reference radius (-0.81); OCC refuses
    # to build a Geom_ConicalSurface with radius < 0 and raised
    # Standard_ConstructionError, which nothing caught: end of the run and
    # of all the work already done. The fitters search for the cone within
    # |slope| <= max_slope with a positive radius: the refinement has no
    # right to leave that window. If it does, the refinement gets thrown
    # away, not the starting primitive.
    if out is not None and out.kind == AXIAL and out.slope != 0.0:
        if not (np.isfinite(out.r0) and np.isfinite(out.slope) and out.r0 > 1e-9 and abs(out.slope) <= LM_MAX_SLOPE):
            out = prim
    # ⚠️ same window for the others: the residual depends on |radius|, so a
    # sphere or a tube can cross zero and come out with a NEGATIVE radius
    # that explains the points just as well - and Geom_*Surface refuses it.
    # A torus whose major radius collapses under the tube's is a spindle:
    # a self-intersecting surface no CAD writes for a fillet.
    if out is not None and out.kind == SPHERE and not (np.isfinite(out.r0) and out.r0 > 1e-9):
        out = prim
    if out is not None and out.kind == TORUS and not (np.isfinite(out.r0) and np.isfinite(out.r1) and out.r1 > 1e-9 and out.r0 > 0.15 * out.r1):
        out = prim
    out.rms = float(np.sqrt(np.mean(out.dist(P_all) ** 2)))
    return out


def _refit(region, verts, norms, areas, kind) -> Optional[Prim]:
    idx = list(region)
    P = np.vstack([verts[i] for i in idx])
    N = np.array([norms[i] for i in idx])
    W = np.array([max(areas[i], 1e-9) for i in idx])
    ok = np.einsum("ij,ij->i", N, N) > 0.5
    if kind == PLANE:
        return fit_plane(P)
    if kind == SPHERE:
        return fit_sphere(P)
    if ok.sum() < 3:
        return None
    if kind == TORUS:
        Wp = np.concatenate([np.full(len(verts[i]), max(areas[i], 1e-12)) for i in idx])
        Nr = np.vstack([np.tile(norms[i], (len(verts[i]), 1)) for i in idx])
        return fit_torus(P, Nr, Wp)
    return fit_axial(P, N[ok], W[ok])


# --- 5.7  full segmentation ----------------------------------------------------


def refit_exact(faces_idx, verts, norms, areas, kind, stall: bool = False, init: Optional["Prim"] = None) -> Optional["Prim"]:
    """_refit() followed by the LM refinement.
    init: the region's current torus, also refined as a starting point."""
    p = _refit(set(faces_idx), verts, norms, areas, kind)
    P = np.vstack([verts[i] for i in faces_idx])
    Wt = np.concatenate([np.full(len(verts[i]), max(areas[i], 1e-12) / max(len(verts[i]), 1)) for i in faces_idx])
    q = lm_refine(p, P, Wt, stall=stall) if p is not None else None
    # ⚠️ A THIN TORUS BAND HAS NO AXIS OF ITS OWN. fit_torus takes the
    # revolution axis from the normals, and on a fillet band spanning a few
    # degrees of its major circle the normals fit a cylinder's axis just as
    # well: the construction degenerates (None) or LM lands on a different
    # surface (test8: a r0.3 fillet corner refitted after the boundary
    # reassignment came back as r0.08 at rms 1.5e-2). The torus the region
    # already had is the better starting point: both are refined, the one
    # closer to the points wins. Only for the tori _merge_promote built:
    # elsewhere a torus the refit loses was a seed's guess, and keeping it
    # alive turned a B-spline of test4's CAD into a spindle torus.
    if init is not None and kind == TORUS and init.kind == TORUS and getattr(init, "promoted", False):
        r = lm_refine(init, P, Wt, stall=stall)
        if r is not None and (q is None or float(np.abs(r.dist(P)).max()) < float(np.abs(q.dist(P)).max())):
            q = r
        if q is not None:
            q.promoted = True
    # ⚠️ second path for cylinders and cones: if the normals-based fit is
    # missing or poor (thin band, normals on a short arc), retry with the
    # revolution axis, which on those bands is the only one that holds up.
    if kind == AXIAL:
        span = float(np.linalg.norm(P.max(axis=0) - P.min(axis=0))) or 1.0
        dq = float(np.abs(q.dist(P)).max()) if q is not None else math.inf
        # ⚠️ deliberately wide threshold: the second path costs an extra SVD
        # and LM per fit, and is only needed when the first one really went
        # wrong (on thin bands it's off by a hundredth, not a micron). At
        # 1e-5 every part paid double.
        if dq > 1e-4 * span:
            Nr = np.vstack([np.tile(norms[i], (len(verts[i]), 1)) for i in faces_idx])
            r = fit_axial_rev(P, Nr, Wt)
            if r is not None:
                r = lm_refine(r, P, Wt, stall=stall)
                if r is not None and float(np.abs(r.dist(P)).max()) < dq:
                    q = r
    if q is None:
        return None
    # ⚠️ TAPER BELOW THE NOISE: a reamed hole often comes out as a cone with
    # a taper of a few hundredths of a micron (ø7.9999-8.0000). It becomes
    # a CONICAL_SURFACE instead of a CYLINDRICAL_SURFACE, and the face
    # misbehaves with its neighbors. If the radius variation along the
    # region doesn't exceed the fit's residual, it's noise: zeroed out.
    if q is not None and q.kind == AXIAL and q.slope != 0.0:
        t = (P - q.center) @ q.axis
        span = float(t.max() - t.min())
        if abs(q.slope) * span <= max(2.0 * float(q.rms), 1e-4):
            tm = 0.5 * float(t.max() + t.min())
            q.center = q.center + tm * q.axis
            q.r0 = float(q.r0 + q.slope * tm)
            q.slope = 0.0
    return q


# --- 5C.1b  GLOBAL primitive extraction (Schnabel-style RANSAC) ---------------
#
# ⚠️ WHY IT'S NEEDED, AND WHY GROWING FROM SEEDS ISN'T ENOUGH.
# Seed growth decides the primitive's type by looking at two rings of
# triangles and then carries that choice forward. On a real part it
# produces dozens of tiny regions (3-5-facet cylinders with 3% coverage):
# these are the "overly dense zones" you see in the converted model.
# Global RANSAC reasons the other way around: it proposes a primitive from
# a handful of nearby faces and then counts HOW MANY faces of the whole
# part support it. The primitive with the biggest support wins, which by
# construction is the large, true one, not the fragment. It's the idea
# behind CGAL Shape Detection (Schnabel's Efficient RANSAC), here in numpy
# to avoid adding dependencies.


def refit_best(faces_idx, verts, norms, areas, current_kind: Optional[str] = None) -> Optional["Prim"]:
    """
    Reopens the question of the primitive's TYPE, not just its parameters.

    ⚠️ THIS IS WHY ROUND FILLETS STAYED TESSELLATED.
    The type is chosen at the SEED, i.e. on two rings of triangles: there,
    plane, cylinder, sphere and torus are all equivalent and the simplest
    one almost always wins. Then the region grows into a 300-facet
    toroidal band... and keeps getting refitted AS A SPHERE, because
    _refit preserves the kind. The residual stays a hundred times above
    the gate, the purge crumbles it every pass and those facets never
    become a surface.
    Here, once the region has grown, ALL types are tried again and the
    best one is kept (with a complexity penalty: at equal residual the
    simpler one wins).
    """
    idx = list(faces_idx)
    if len(idx) < 3:
        return None
    P = np.vstack([verts[i] for i in idx])
    if P.size == 0:
        return None
    Nrep = np.vstack([np.tile(norms[i], (len(verts[i]), 1)) for i in idx])
    Wp = np.concatenate([np.full(len(verts[i]), max(areas[i], 1e-12)) for i in idx])
    N = np.array([norms[i] for i in idx])
    W = np.array([max(areas[i], 1e-9) for i in idx])
    ok = np.einsum("ij,ij->i", N, N) > 0.5

    cands = []
    pl = fit_plane(P)
    if pl is not None:
        cands.append((1.00, pl))
    if ok.sum() >= 3:
        ax = fit_axial(P, N[ok], W[ok])
        if ax is not None:
            cands.append((1.06 if abs(ax.slope) < 1e-3 else 1.15, ax))
    sp = fit_sphere(P)
    if sp is not None:
        cands.append((1.10, sp))
    tr = fit_torus(P, Nrep, Wp)
    if tr is not None:
        cands.append((1.25, tr))
    if not cands:
        return None

    best, bs = None, math.inf
    for pen, p in cands:
        p2 = lm_refine(p, P, Wp)
        if p2 is None:
            continue
        d = p2.dist(P)
        rms = float(np.sqrt(np.mean(d**2)))
        # small bonus for whatever was already the chosen type: avoids oscillation
        s = rms * pen * (0.95 if p2.kind == current_kind else 1.0)
        if s < bs:
            best, bs = p2, s
    return best


# --- 5C.2b  merging co-surface regions -----------------------------------------
#
# ⚠️ WITHOUT THIS THE MODEL FALLS APART. Growth starts from different seeds
# and a long fillet often ends up as TWO regions with the exact same
# primitive. They'd become two overlapping cylindrical faces separated by
# a nonexistent edge. Here, neighboring regions lying on the SAME surface
# are merged and refitted.


def prims_same(pa: "Prim", pb: "Prim", tol_len: float, cos_ang: float) -> bool:
    if pa is None or pb is None or pa.kind != pb.kind:
        return False
    if pa.kind == FREE:
        return False  # two free-form shapes never merge on sight
    if pa.kind == PLANE:
        if float(pa.axis @ pb.axis) < cos_ang:
            return False
        return abs(float((pb.center - pa.center) @ pa.axis)) <= tol_len
    if pa.kind == SPHERE:
        return float(np.linalg.norm(pa.center - pb.center)) <= tol_len and abs(pa.r0 - pb.r0) <= tol_len
    if abs(float(pa.axis @ pb.axis)) < cos_ang:
        return False
    d = pb.center - pa.center
    if float(np.linalg.norm(d - float(d @ pa.axis) * pa.axis)) > tol_len:
        return False
    if pa.kind == TORUS:
        return abs(pa.r0 - pb.r0) <= tol_len and abs(pa.r1 - pb.r1) <= tol_len and abs(float(d @ pa.axis)) <= tol_len
    # ⚠️ with the axis flipped the taper flips sign (t -> -t): it's the
    # SIGNED slope that has to match. abs(pb.slope) made two identical cones
    # with a negative taper always look different.
    if abs(pa.slope - pb.slope * (1.0 if float(pa.axis @ pb.axis) > 0 else -1.0)) > 1e-4:
        return False
    t = float(d @ pa.axis)
    return abs((pa.r0 + pa.slope * t) - pb.r0) <= tol_len

