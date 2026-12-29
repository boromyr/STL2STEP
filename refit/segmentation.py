# 8. SEGMENTATION: regions of facets lying on ONE curved primitive
# =============================================================================
#
# Model-guided seed growth (as in the previous engine), but with a
# "refine -> regrow" cycle and a final purge at the TIGHT tolerance: a
# region only enters play if EVERY one of its vertices lies on the surface
# within the mesh's noise. Faces that don't hold up stay free, and stay
# free: nothing is forced.


from refit import *  # noqa: F401,F403
@dataclass
class Region:
    prim: "Prim"
    faces: List[int]
    rms: float = 0.0
    max_res: float = 0.0
    sag: float = 0.0  # max facet-to-surface deviation (chord sag)
    repeated: bool = False  # the same primitive appears elsewhere in the part
    closed_u: bool = False  # closed 360 degrees around the axis
    concave: bool = False  # material on the OUTSIDE of the surface (a hole)
    t_lo: float = 0.0
    t_hi: float = 0.0
    coverage: float = 0.0  # fraction of the full angle covered
    status: str = ""  # conversion outcome
    note: str = ""
    # what it replaced, converted instead if it's rejected (_extrusion_bands)
    fallback: List["Region"] = field(default_factory=list)
    # a fillet as it was before taking the leftover facets at its corners,
    # tried at once if it's rejected with them (segment_curved)
    bare: Optional["Region"] = None
    left_out: str = ""  # facets the engine left tessellated, and why

    def label(self) -> str:
        p = self.prim
        if p.kind == FREE:
            ff = p.free
            return f"{'FREE':<6} {f'{ff.poles.shape[0]}x{ff.poles.shape[1]} poles':<22} {'CONCAVE' if self.concave else 'CONVEX':<8} {'--':>5} {len(self.faces):>5} faces"
        if p.kind == SPHERE:
            dim = f"ø{2 * p.r0:.4f}"
        elif p.kind == TORUS:
            dim = f"R{p.r0:.4f} r{p.r1:.4f}"
        elif abs(p.slope) < 1e-9:
            dim = f"ø{2 * p.r0:.4f}"
        else:
            dim = f"ø{2 * (p.r0 + p.slope * self.t_lo):.4f}-{2 * (p.r0 + p.slope * self.t_hi):.4f}"
        kind = "CONCAVE" if self.concave else "CONVEX"
        cl = "360°" if self.closed_u else f"{self.coverage * 360:.0f}°"
        return f"{p.label():<6} {dim:<22} {kind:<8} {cl:>5} {len(self.faces):>5} faces"


def _ring(seed: int, adj, taken, rings: int = 2, cap: int = 80, norms=None, cos_smooth: float = None) -> List[int]:
    """Complete adjacency rings around the seed, only through smooth edges."""
    out, seen, frontier = [seed], {seed}, [seed]
    for _ in range(max(1, rings)):
        nxt = []
        for f in frontier:
            for nb in adj[f]:
                if nb in seen or taken[nb]:
                    continue
                if norms is not None and cos_smooth is not None:
                    na, nb_ = norms[f], norms[nb]
                    if np.dot(na, na) > 0.5 and np.dot(nb_, nb_) > 0.5:
                        if abs(float(na @ nb_)) < cos_smooth:
                            continue
                seen.add(nb)
                out.append(nb)
                nxt.append(nb)
        frontier = nxt
        if not frontier or len(out) >= cap:
            break
    return out


def grow_region(seed_faces, prim, adj, taken, verts, norms, areas, tol: float, cos_ang: float, max_faces: int = 200000, refit: bool = True, chord_in: float = 0.0):
    """chord_in: how much deeper than tol a vertex may lie INSIDE the
    surface (a chord's - see _partial_chord); the caller judges them."""
    region = set(seed_faces)
    frontier = list(seed_faces)
    next_refit = max(12, 2 * len(seed_faces)) if refit else 10**9
    while frontier:
        f = frontier.pop()
        for nb in adj[f]:
            if nb in region or taken[nb]:
                continue
            V = verts[nb]
            if V.size == 0:
                continue
            if chord_in > 0.0:
                d_ = prim.dist(V)
                if float(d_.max()) > tol or float(d_.min()) < -(tol + chord_in):
                    continue
            elif float(np.abs(prim.dist(V)).max()) > tol:
                continue
            nrm = norms[nb]
            if np.dot(nrm, nrm) < 0.5:
                continue
            pn = prim.normal_at(V.mean(axis=0)[None, :])[0]
            if abs(float(pn @ nrm)) < cos_ang:
                continue
            region.add(nb)
            frontier.append(nb)
            if len(region) >= max_faces:
                frontier = []
                break
        if len(region) >= next_refit:
            newp = _refit(region, verts, norms, areas, prim.kind)
            if newp is not None:
                prim = newp
            next_refit = int(next_refit * 2)
    return sorted(region), prim


def largest_component(faces_idx, adj) -> List[int]:
    fs = set(faces_idx)
    best: List[int] = []
    while fs:
        s = fs.pop()
        comp, stack = {s}, [s]
        while stack:
            f = stack.pop()
            for nb in adj[f]:
                if nb in fs:
                    fs.discard(nb)
                    comp.add(nb)
                    stack.append(nb)
        if len(comp) > len(best):
            best = sorted(comp)
    return best


def sag_points(topo: Topo, faces: List[int], dense: bool = False, long: bool = False) -> np.ndarray:
    """
    INTERIOR points of the facets: centroids and side midpoints.

    ⚠️ A BIG PLANAR POLYGON IS NOT A FACET. On test16 the flat underside of
    the handle (a 1,270 mm2 face merged by Phase A, 25 mm across, the slot
    through it) joined the strips of the fillet along its edge in one swept
    band: its centroid and four midpoints held the 10-pole profile, which
    waved 0.4 mm between them - and the face read back with its wires
    crossing. With dense, a polygon of more than four vertices gives every
    side's midpoint and the point halfway to each vertex too (only the
    swept bands ask: elsewhere these points weigh in averages - the type
    reviews - and on test14 the extra ones left 290 more faces planar).
    With long, a long thin facet gives a grid along it too
    (_long_facet_points): the CHECK of a B-spline fit, not its data.
    """
    pts = []
    for i in faces:
        V = topo.verts[i]
        if len(V) < 3:
            continue
        c = V.mean(axis=0)
        pts.append(c)
        pts.append(0.5 * (V[0] + V[1]))
        pts.append(0.5 * (V[1] + V[2]))
        pts.append(0.5 * (V[0] + V[2]))
        if len(V) > 3:
            pts.append(0.5 * (V[-1] + V[0]))
        if dense and len(V) > 4:
            pts.extend(0.5 * (V[1:-1] + V[2:]))
            pts.extend(0.5 * (V + c))
        if long and len(V) <= 4:
            pts.extend(_long_facet_points(V))
    return np.array(pts) if pts else np.zeros((0, 3))


def rim_points(topo: Topo, faces: List[int], chk: Optional[np.ndarray] = None) -> np.ndarray:
    """
    sag_points and the midpoints of the sides it leaves out - a quad's third
    side, all but three of a polygon's: what a B-spline is held by (weakly)
    between its vertices.

    ⚠️ A SIDE NOBODY LOOKS AT IS WHERE THE SPLINE SWINGS. The walls of
    test12's hexagonal hole are fine strips ending on a rim cut in 2.6 mm
    chords: the strips are quads and polygons, the rim their side that
    sag_points skips (it gives three sides and, past a triangle, the
    closing one). Asked to hold the vertices to 6.9e-4 (the hole cut out on
    its own: a smaller part, a tighter tolerance) the wall's patch took
    14x23 poles and, with nothing between the rim's vertices, stood
    0.06-0.08 off those chords, which lie 0.013 off the wall: refused by
    the engine at its edges (polygonal edge tolerance 9.1e-2 against a
    ceiling of 2.9e-2), 403 facets left to 42 pieces - on one wall of six.
    ⚠️ AND A LONG SIDE HAS MORE THAN A MIDDLE. Held at the rim, the same
    patch still stood 0.034 off the 10.9 mm side it ends on towards the
    corner, and 0.035 off two 2 mm ones: fourteen poles along a side that
    gave one point. A side longer than the facets' own spacing - the square
    root of their area a vertex - gives a point every spacing (sixteen at
    most), a midpoint as before otherwise.
    Only as weak data: as check points they would refuse fits the rest of
    the script has always kept (sag_points: test14). And only for a patch
    the engine has refused at its edges (Engine._refit_to_boundary): given
    to every fit, the patches come out with more poles (a test16 one 14x23
    for 11x18), what is left around them changes, and there two exact r 1
    tori ended up in a patch with their neighbours - four circles fewer,
    0.036 mm from the mesh for 0.024.
    """
    pts = [] if chk is None else [np.asarray(chk, float).reshape(-1, 3)]
    Vs = [topo.verts[i] for i in faces]
    Vs = [V for V in Vs if len(V) >= 3]
    if not Vs:
        return pts[0] if pts else np.zeros((0, 3))
    nv_ = len(np.unique(np.round(np.vstack(Vs), 9), axis=0))
    h = math.sqrt(max(float(sum(topo.areas[i] for i in faces)), 0.0) / max(nv_, 1))
    for V in Vs:
        W = np.roll(V, -1, axis=0)
        L = np.linalg.norm(W - V, axis=1)
        n = np.clip(np.ceil(L / max(h, 1e-12)).astype(int) - 1, 1, 16)
        for k in range(len(V)):
            # (sag_points has the midpoints of sides 0, 1 and the last)
            if n[k] == 1 and (k < 2 or k == len(V) - 1):
                continue
            t = (np.arange(1, n[k] + 1) / (n[k] + 1.0))[:, None]
            pts.append(V[k] + t * (W[k] - V[k]))
    pts = [p for p in pts if len(p)]
    return np.vstack(pts) if pts else np.zeros((0, 3))


# the widest chord a facet may be of a cylinder or cone (OpenSCAD's
# default $fa is 12 degrees; a hexagon's sides are 60)
CHORD_MAX_DEG = 15.0


def chord_depth(prim: "Prim", V: np.ndarray, tol: float) -> Optional[float]:
    """
    ⚠️ A FLAT FACET IS A CHORD, AND A CHORD CAN CARRY VERTICES INSIDE IT.
    OpenSCAD cuts its 47-gon r21.5 wall with windows: the window's edge
    runs across the flat sides, and its vertices sit on those sides, 0.048
    below the circle - the side's own sag - while every corner of the
    polygon is on it to a float. Measured against the cylinder, those
    vertices look like a facet that doesn't belong.
    How deep a PLANAR facet's vertices may lie under a cylinder or cone,
    if the facet is a chord of it: none outside, the first and last in
    angle ON it (the chord's two generators), the extent around the axis
    at most CHORD_MAX_DEG, and none deeper than a chord that wide sags.
    None if it isn't a chord.
    """
    if prim.kind != AXIAL or V.shape[0] < 3:
        return None
    d = prim.dist(V)
    if float(d.max()) > tol:
        return None
    if float(d.min()) >= -tol:
        return 0.0
    D = V - prim.center
    t = D @ prim.axis
    u, v = ortho_frame(prim.axis)
    th = np.arctan2(D @ v, D @ u)
    th = np.angle(np.exp(1j * (th - th[0])))
    ext = float(th.max() - th.min())
    r = float(np.max(np.abs(prim.r0 + prim.slope * t)))
    if ext > math.radians(CHORD_MAX_DEG) or abs(d[int(np.argmin(th))]) > tol or abs(d[int(np.argmax(th))]) > tol:
        return _partial_chord(prim, V, d, r, tol)
    # ⚠️ AND ITS PLANE HOLDS TWO GENERATORS. A polygon's side is parallel to
    # the axis (through the apex, on a cone); a triangle of the fillet
    # tangent to a cylinder also has two vertices on it and the third a
    # little inside (test13: 0.7 micron on its r2 rounds, the rolling-ball
    # fillet then lost its rows and fell apart in 16 pieces).
    c0 = V.mean(axis=0)
    n = np.linalg.svd(V - c0, full_matrices=False)[2][-1]
    if abs(prim.slope) < 1e-9:
        if abs(float(n @ prim.axis)) > 1e-3:
            return _partial_chord(prim, V, d, r, tol)
    else:
        apex = prim.center - (prim.r0 / prim.slope) * prim.axis
        if abs(float((apex - c0) @ n)) > max(tol, 1e-3 * r):
            return None
    depth = r * (1.0 - math.cos(0.5 * ext)) / math.hypot(1.0, prim.slope)
    return depth if float(-d.min()) <= depth + tol else None


def _partial_chord(prim: "Prim", V: np.ndarray, d: np.ndarray, r: float, tol: float) -> Optional[float]:
    """
    ⚠️ A PIECE OF A CHORD IS STILL UNDER THE CIRCLE. test17's 47-gon wall
    meets the flange in a ring that the window blends' feet break up: its
    points lie on the polygon's sides and on the blends' traces, 0.02-0.045
    inside the circle, and the wall's strips run from the circle at the
    top (or at a blend's tangent line) down to them. Their last vertex in
    angle is one of those points, or the strip leans 0.5-1 degree to reach
    two of them at different depths: no longer a whole chord, and the
    wall's windowed half, 185 facets, was left to weak bands (tilted
    cylinders r 16-31 across three strips each) and a B-spline.
    On a cylinder, a flat facet with two vertices on it whose others are
    inside it, each no deeper than a quarter of what the cylinder itself
    drops over its distance to the nearest vertex on it (L^2 / 4r): a
    chord's T-point at depth 0.02 lies 2.5 mm from the generator it
    starts on (0.07 allowed); a round tangent to the cylinder drops as
    L^2 / 2 r_f from its tangent line - an r2 round ten times too deep
    already - and keeps its rows. None deeper than the widest chord
    (CHORD_MAX_DEG).
    """
    if abs(prim.slope) >= 1e-9 or V.shape[0] < 3:
        return None
    on = np.abs(d) <= tol
    if int(on.sum()) < 2 or on.all():
        return None
    dep = -d[~on]
    # (a coarse mesh's chord, not a fine one's noise: test13's CAD mesh
    # has hundreds of facets a few tolerances under its r1-r2 rounds, and
    # each taken in widened the rounds' threshold by that much)
    if float(dep.max()) < 10.0 * tol or float(dep.max()) > r * (1.0 - math.cos(0.5 * math.radians(CHORD_MAX_DEG))) + tol:
        return None
    L = np.linalg.norm(V[~on][:, None, :] - V[on][None, :, :], axis=2).min(axis=1)
    # (with no tolerance on top: a facet a few tenths across would pass
    # anything a hair past tol - test13's r4 rounds took the rolling
    # fillet's first rows)
    if np.any(dep > L * L / (4.0 * r)):
        return None
    return float(dep.max())


def region_sag(prim: "Prim", topo: Topo, faces: List[int]) -> float:
    """
    Sag: max distance between the facets' INTERIOR points and the surface.

    ⚠️ ON THE CHORDS FOR AN ANALYTIC SURFACE, ON THE FACET AS IT IS FOR A
    FREE-FORM ONE (see Topo._chord_verts: verts / pverts). test16's r4
    round strips, measured as they are, sag from their T-vertex 0.012
    inside the round and were refused (1,136 faces instead of 813); test15's
    thread patch, a 5,700-facet B-spline, measured on the chords sagged
    6.3e-3 its facets don't have (809 faces instead of 545). Taking the
    smaller of the two everywhere let test16 keep regions that then stood
    in the way of better ones (1,136 again).
    """
    pts = []
    free = prim.kind == FREE
    src = getattr(topo, "pverts", topo.verts) if free else topo.verts
    for i in faces:
        V = src[i]
        if len(V) < 3:
            continue
        pts.append(V.mean(axis=0))
        pts.append(0.5 * (V[0] + V[1]))
        pts.append(0.5 * (V[1] + V[2]))
        pts.append(0.5 * (V[0] + V[2]))
        if len(V) > 3:
            pts.append(0.5 * (V[-1] + V[0]))
        if free and len(V) <= 4:
            pts.extend(_long_facet_points(V))
    if not pts:
        return 0.0
    return float(np.abs(prim.dist(np.array(pts))).max())


def _long_facet_points(V: np.ndarray, nmax: int = 8) -> List[np.ndarray]:
    """
    A grid inside a LONG, THIN facet (triangle or quad), as fine as the
    facet is long against its height on the longest side; none for a
    compact one. (Against the shortest side a flat triangle - two long
    sides and a third as long as both, a vertex on a chord - read compact.)

    ⚠️ A B-SPLINE WAVES BETWEEN THE FOUR POINTS. test10 with noise on half
    of it (2e-3): a fillet tessellated in 4.8 x 0.26 mm strips, its
    vertices only at the strips' two ends, took a 10x20-pole B-spline that
    held the vertices to 2.1e-3 and the centroids and side midpoints to
    1.2e-2 - and stood 0.30 mm off the mesh between them, over half of its
    51 mm2. Along the strip the points are 1/n of it apart.
    """
    tris = [V] if len(V) == 3 else [V[[0, 1, 2]], V[[0, 2, 3]]]
    out = []
    for W in tris:
        L = np.linalg.norm(W - np.roll(W, 1, axis=0), axis=1)
        if float(L.min()) <= 1e-12:
            continue
        L2 = float(L.max()) ** 2
        a2 = float(np.linalg.norm(np.cross(W[1] - W[0], W[2] - W[0])))
        n = min(nmax, int(math.ceil(L2 / max(a2, 1e-12 * L2) - 1e-9)))
        if n < 3:
            continue
        for a_ in range(n + 1):
            for b_ in range(n + 1 - a_):
                c_ = n - a_ - b_
                if max(a_, b_, c_) == n:
                    continue
                out.append((a_ * W[0] + b_ * W[1] + c_ * W[2]) / n)
    return out


def _arc_coverage(prim: "Prim", topo: Topo, faces: List[int]) -> float:
    """Fraction of the turn around the axis covered by the vertices (as in describe_region)."""
    if prim.kind not in (AXIAL, TORUS) or prim.axis is None:
        return 0.0
    dd = np.vstack([topo.verts[i] for i in faces]) - prim.center
    u, v = ortho_frame(prim.axis)
    ang = np.sort(np.unique(np.round(np.arctan2(dd @ v, dd @ u), 6)))
    if len(ang) < 3:
        return 0.0
    gmax = float(np.diff(np.concatenate([ang, [ang[0] + 2 * math.pi]])).max())
    return min(1.0, (2 * math.pi - gmax) / (2 * math.pi))


def _boundary_winds(prim: "Prim", topo: Topo, faces: List[int]) -> bool:
    """A loop of the region's boundary goes once around the axis."""
    rset = set(faces)
    bed = [k for i in faces for k in topo.f_edges[i] if sum(1 for f in topo.e_faces[k] if f in rset) == 1]
    if not bed:
        return False
    at = defaultdict(list)
    for k in set(bed):
        a, b = topo.e_verts[k]
        at[a].append(k)
        at[b].append(k)
    u, v = ortho_frame(prim.axis)

    def ang(j):
        d = topo.vpos[j] - prim.center
        return math.atan2(float(d @ v), float(d @ u))

    used = set()
    for k0 in set(bed):
        if k0 in used:
            continue
        used.add(k0)
        start, cur = topo.e_verts[k0]
        total = 0.0
        prev_a = ang(start)
        for _ in range(len(bed) + 1):
            a_ = ang(cur)
            total += (a_ - prev_a + math.pi) % (2 * math.pi) - math.pi
            prev_a = a_
            if cur == start:
                break
            nxt = [k for k in at[cur] if k not in used]
            if not nxt:
                break
            k = nxt[0]
            used.add(k)
            a, b = topo.e_verts[k]
            cur = b if a == cur else a
        if cur == start and abs(total) > math.pi:
            return True
    return False


def describe_region(prim: "Prim", topo: Topo, faces: List[int]) -> Region:
    P = np.vstack([topo.verts[i] for i in faces])
    d = prim.dist(P)
    R = Region(prim=prim, faces=list(faces), rms=float(np.sqrt(np.mean(d**2))), max_res=float(np.abs(d).max()))
    R.sag = region_sag(prim, topo, faces)
    C = np.array([topo.cents[i] for i in faces])
    N = np.array([topo.norms[i] for i in faces])
    W = np.array([max(topo.areas[i], 1e-12) for i in faces])
    nat = prim.normal_at(C)
    R.concave = float(np.sum(W * np.einsum("ij,ij->i", nat, N))) < 0.0
    if prim.kind == FREE:
        R.coverage = 0.0
        R.closed_u = False
        return R
    if prim.kind in (AXIAL, TORUS):
        dd = P - prim.center
        t = dd @ prim.axis
        R.t_lo, R.t_hi = float(t.min()), float(t.max())
        u, v = ortho_frame(prim.axis)
        # (a vertex ON the axis - a cone's tip - has no angle: its arctan2 is
        # the fit's noise, and a 75-degree tip read 187 when a refit moved
        # the apex by a micron)
        rho = np.linalg.norm(dd - np.outer(t, prim.axis), axis=1)
        dd = dd[rho > max(1e-3 * float(rho.max()), 1e-9)]
        ang = np.sort(np.unique(np.round(np.arctan2(dd @ v, dd @ u), 6)))
        if len(ang) >= 3:
            gaps = np.diff(np.concatenate([ang, [ang[0] + 2 * math.pi]]))
            med = float(np.median(gaps))
            gmax = float(gaps.max())
            R.coverage = float(min(1.0, (2 * math.pi - gmax) / (2 * math.pi)))
            R.closed_u = gmax <= max(4.0 * med, math.radians(2.0)) and R.coverage > 0.9
            # ⚠️ THE GAPS CAN'T TELL, THE BOUNDARY CAN. A bore crossed by
            # another hole (test13: R10.25, 402 facets) is a full ring at one
            # end and two tongues elsewhere: the ring's vertices sit 3.4
            # degrees apart, the tongues' edges crowd the median gap down to
            # 0.45, and "3.4 > 4 x 0.45" called it open - then "ambiguous
            # coverage" rejected the whole bore. Closed means a boundary loop
            # goes once around the axis.
            # (from 0.9: test12's 3.5 hole is a whole ring of uneven strips,
            # its widest gap between vertices 11 degrees under one strip -
            # 0.969 "covered", taken as open, and the cut of u fell under
            # that strip: "wire not closed in parameter space, du 6.283")
            if not R.closed_u and R.coverage > 0.9 and hasattr(topo, "e_faces"):
                R.closed_u = _boundary_winds(prim, topo, faces)
        else:
            R.coverage = 0.0
    elif prim.kind == SPHERE:
        dd = C - prim.center
        dd = dd / np.maximum(np.linalg.norm(dd, axis=1), 1e-12)[:, None]
        m = (dd * W[:, None]).sum(axis=0) / W.sum()
        R.coverage = float(1.0 - np.linalg.norm(m))  # 0 = small cap, 1 = full sphere
        R.closed_u = False
    return R


def _left_out_walls(eng, R: Region, min_faces: int, is_b: bool, out: List[Region]) -> int:
    """The facets R left out (Engine.convert: not chords of its surface),
    each connected group of them refitted as a cylinder or cone and
    converted if it holds their vertices and sags no deeper than the mesh's
    chords. The regions go to out; how many converted."""
    topo = eng.topo
    ix = [topo.face_index(f) for f in R.left_fobjs]
    ix = [i for i in ix if i >= 0]
    n_ok = 0
    for g in _face_groups(set(ix), topo.adj):
        g = sorted(g)
        if len(g) < max(3, min_faces):
            continue
        try:
            q = refit_exact(g, topo.verts, topo.norms, topo.areas, AXIAL)
        except Exception:
            q = None
        if q is None:
            continue
        P = np.vstack([topo.verts[i] for i in g])
        if float(np.abs(q.dist(P)).max()) > eng.tol_fit:
            continue
        if eng.sag_cap is not None and region_sag(q, topo, g) > eng.sag_cap:
            continue
        Q = describe_region(q, topo, g)
        Q.fobjs = [topo.faces[i] for i in g]
        Q.repeated = R.repeated
        Q.note = "the facets a torus left out"
        if eng.convert(Q, strict_hole=is_b)[0]:
            n_ok += 1
        out.append(Q)
    return n_ok


def _refill(eng, R: Region, min_faces: int, is_b: bool, out: List[Region], depth: int = 0) -> Tuple[int, int]:
    """
    A filled piece the engine refused, cut in two and each half filled
    again (PatchFiller.pieces) on the engine's own facets, converted at once;
    a half refused in turn is cut again, three times at most. The pieces go
    to out. (pieces converted, pieces tried)
    """
    topo = eng.topo
    rf = [topo.face_index(f) for f in R.fobjs]
    if any(i < 0 for i in rf) or len(rf) < 2 * min_faces or depth > 2:
        return 0, 0
    ctol, cap = R.prim.fill
    n_ok = n_try = 0
    # (each piece held by its facets' faces, not their indices: converting
    # one renumbers the topology under the next)
    got = [(pr, [topo.faces[i] for i in G]) for pr, G in PatchFiller(topo, eng.tol_fit, min_faces).pieces(rf, ctol, cap, whole=False)]
    for pr, fo in got:
        topo = eng.topo
        G = [topo.face_index(f) for f in fo]
        if any(i < 0 for i in G):
            continue
        Q = describe_region(pr, topo, G)
        Q.fobjs = fo
        Q.repeated = R.repeated
        Q.note = "piece of a refused filled patch"
        n_try += 1
        if eng.convert(Q, strict_hole=is_b)[0]:
            n_ok += 1
        else:
            a, b = _refill(eng, Q, min_faces, is_b, out, depth + 1)
            n_ok += a
            n_try += b
        out.append(Q)
    return n_ok, n_try


def angular_pieces(R: Region, topo: Topo, min_faces: int, n: int = 2) -> List[Region]:
    """
    ⚠️ ALMOST ROUND IS NOT A REASON TO STAY TESSELLATED. test17's bore
    (r 10.5, cut by ten radial slots) came out a ring on top and ten
    tongues below it, 351 degrees of it with a facet missing: neither
    closed (two rings) nor clearly open, and the engine refused it as
    ambiguous - 174 fan triangles left in the part. The same surface in
    n pieces around the axis, cut at the widest gap between the facets'
    angles, each connected part of a sector a piece of its own: two faces
    instead of a fan. [] if fewer than two come out big enough.
    """
    p = R.prim
    if p.kind not in (AXIAL, TORUS) or p.axis is None:
        return []
    u, v = ortho_frame(p.axis)
    C = np.array([topo.cents[i] for i in R.faces]) - p.center
    a = np.arctan2(C @ v, C @ u)
    s = np.sort(a)
    g = np.diff(np.concatenate([s, [s[0] + 2.0 * math.pi]]))
    a0 = float(s[(int(np.argmax(g)) + 1) % len(s)])
    rel = np.mod(a - a0, 2.0 * math.pi)
    span = float(rel.max()) + 1e-9
    # ⚠️ A HELICAL STRIP GOES ROUND MORE THAN ONCE. test17's r 12.6 land
    # between the turns of a thread is one loop with no turns, some three
    # turns long: in two sectors of absolute angle it fell apart into 8
    # pieces of ~187 degrees, one per half turn. The angle unwrapped along
    # the strip itself, facet to facet, gives its length in turns; past one
    # and a half it is cut along that, in pieces of at most 0.8 of a turn.
    pos = {f: q for q, f in enumerate(R.faces)}
    un = np.full(len(a), np.nan)
    un[0] = a[0]
    stack = [0]
    while stack:
        q = stack.pop()
        for j in topo.adj[R.faces[q]]:
            r = pos.get(j)
            if r is not None and np.isnan(un[r]):
                un[r] = un[q] + ((a[r] - a[q] + math.pi) % (2.0 * math.pi) - math.pi)
                stack.append(r)
    if np.all(np.isfinite(un)) and float(un.max() - un.min()) > 1.5 * 2.0 * math.pi:
        rel = un - float(un.min())
        span = float(rel.max()) + 1e-9
        n = max(n, int(math.ceil(span / (0.8 * 2.0 * math.pi))))
    out = []
    for j in range(n):
        sel = {R.faces[q] for q in np.nonzero((rel >= j * span / n) & (rel < (j + 1) * span / n))[0]}
        # (every connected part of the sector big enough: a rim with the
        # cone below it cut in, test17, falls apart in several)
        while sel:
            comp = largest_component(sorted(sel), topo.adj)
            sel -= set(comp)
            if len(comp) >= max(min_faces, 3):
                out.append(describe_region(p, topo, comp))
    return out if len(out) >= 2 else []


_COS_QUASI = math.cos(math.radians(1.0))


def prims_equal(pa: "Prim", pb: "Prim", tol_len: float) -> bool:
    return prims_same(pa, pb, tol_len, math.cos(math.radians(0.05)))


_KIND_RANK = {AXIAL: 0, SPHERE: 2, TORUS: 3}


def _rank(p: "Prim") -> int:
    if p.kind == AXIAL:
        return 0 if abs(p.slope) < 1e-9 else 1
    return _KIND_RANK.get(p.kind, 9)


def prim_radius(p: "Prim") -> float:
    if p.kind in (PLANE, FREE):
        return 0.0
    if p.kind == TORUS:
        return float(p.r0 + p.r1)
    return float(abs(p.r0))


class PatchFiller:
    """
    The filled patches (fit_fill) of a group of facets: cut into pieces
    until each holds, each piece's boundary checked as the engine will trim
    it. Used by the segmentation on the loose groups (_fill_late) and by
    run_phase on a filled piece the engine still refused.
    """

    def __init__(self, topo, tol_fit: float, min_faces: int, cache: bool = False):
        self.topo = topo
        self.tol_fit = tol_fit
        self.min_faces = min_faces
        # (each facet's walked polygon, when the topology can't change under
        # the filler: _merge_free tries the same facets in hundreds of unions)
        self._loops: Optional[Dict[int, Optional[List[int]]]] = {} if cache else None

    def _loop(self, i):
        """The polygon of facet i walked along its own edges, turning the
        facet's way; None if it doesn't close."""
        if self._loops is not None and i in self._loops:
            return self._loops[i]
        topo = self.topo
        nb: Dict[int, List[int]] = defaultdict(list)
        for k in topo.f_edges[i]:
            a, b = topo.e_verts[k]
            if a != b:
                nb[a].append(b)
                nb[b].append(a)
        loop = None
        if nb and all(len(x) == 2 for x in nb.values()):
            start = next(iter(nb))
            lp, prev, cur = [start], None, start
            while True:
                nxt = nb[cur][0] if nb[cur][0] != prev else nb[cur][1]
                if nxt == start:
                    break
                lp.append(nxt)
                prev, cur = cur, nxt
                if len(lp) > len(nb):
                    lp = None
                    break
            if lp is not None and len(lp) == len(nb) and len(lp) >= 3:
                Q = topo.vpos[np.array(lp)]
                if float(np.cross(Q[1:] - Q[0], np.roll(Q[1:], -1, axis=0) - Q[0])[:-1].sum(axis=0) @ topo.norms[i]) < 0.0:
                    lp = lp[::-1]
                loop = lp
        if self._loops is not None:
            self._loops[i] = loop
        return loop

    def triangles(self, G):
        """(points, triangles, one normal per point, mesh vertex ids) of a
        group of facets, each polygon walked along its own edges and cut
        into a fan turning the facet's way; None if a polygon doesn't
        close."""
        topo = self.topo
        vid: Dict[int, int] = {}
        T, N = [], {}
        for i in G:
            loop = self._loop(i)
            if loop is None:
                return None
            ids = [vid.setdefault(v, len(vid)) for v in loop]
            for q in range(1, len(ids) - 1):
                T.append((ids[0], ids[q], ids[q + 1]))
            for v in loop:
                N.setdefault(vid[v], []).append(topo.norms[i])
        order = sorted(vid, key=lambda v: vid[v])
        Pv = topo.vpos[np.array(order)]
        Nv = np.array([np.mean(N[vid[v]], axis=0) for v in order])
        Nv /= np.maximum(np.linalg.norm(Nv, axis=1), 1e-300)[:, None]
        return Pv, np.array(T, int), Nv, order

    def bounds_ok(self, G, S) -> bool:
        """
        ⚠️ A PIECE THE ENGINE CAN'T TRIM IS WORSE THAN NO PIECE. On test15
        two small pieces came back from the engine touching themselves at a
        vertex:
        the facets stayed loose, and the second Phase C, seeing another
        part, went another way. A piece is kept only if its boundary closes
        in loops that don't touch, each a simple polygon on the surface and
        none crossing another; otherwise it is cut again.
        """
        topo = self.topo
        loops, _ = Engine.region_loops(types.SimpleNamespace(topo=topo), list(G))
        if not loops:
            return False
        seqs, seen = [], set()
        for L in loops:
            vs = []
            for ch in L.chains:
                for v in ch.verts:
                    if not vs or vs[-1] != v:
                        vs.append(v)
            if len(vs) > 1 and vs[0] == vs[-1]:
                vs.pop()
            if len(vs) < 3 or len(set(vs)) < len(vs) or seen & set(vs):
                return False
            seen |= set(vs)
            u, v = S.uv(topo.vpos[np.array(vs)])
            seqs.append(np.c_[u, v])
        A = np.vstack([q for q in seqs])
        B = np.vstack([np.roll(q, -1, axis=0) for q in seqs])
        n = len(A)
        lid = np.concatenate([np.full(len(q), k) for k, q in enumerate(seqs)])
        pos = np.concatenate([np.arange(len(q)) for q in seqs])
        ln = np.array([len(q) for q in seqs])[lid]

        def orient(P, Q, R):
            return (Q[..., 0] - P[..., 0]) * (R[..., 1] - P[..., 1]) - (Q[..., 1] - P[..., 1]) * (R[..., 0] - P[..., 0])

        for i in range(n):
            j = np.arange(i + 1, n)
            # (the two sides of a vertex share it: not a crossing)
            same = lid[j] == lid[i]
            adj_ = same & ((pos[j] == (pos[i] + 1) % ln[i]) | ((pos[j] + 1) % ln[i] == pos[i]))
            j = j[~adj_]
            if not len(j):
                continue
            d1 = orient(A[i], B[i], A[j])
            d2 = orient(A[i], B[i], B[j])
            d3 = orient(A[j], B[j], A[i][None, :])
            d4 = orient(A[j], B[j], B[i][None, :])
            if np.any((d1 * d2 < 0.0) & (d3 * d4 < 0.0)):
                return False
        return True

    def whole_args(self, G):
        """fit_fill's arguments for the whole of a sorted group of facets, but
        the check tolerance (points, triangles, normals, which points are
        data, tol, check points); None if a polygon doesn't close. fit_fill
        is a pure function of them: _merge_free runs it in the workers."""
        topo = self.topo
        tri = self.triangles(G)
        if tri is None:
            return None
        Pv, Tv, Nv, order = tri
        # (the CAD's points: not a T-vertex left on a chord - see Topo._chord_verts)
        own = set(map(tuple, np.round(np.vstack([topo.verts[i] for i in G]), 9).tolist()))
        data = np.array([q in own for q in map(tuple, np.round(Pv, 9).tolist())])
        return Pv, Tv, Nv, data, self.tol_fit, sag_points(topo, G)

    def whole_ok(self, G, pr, check_tol: float, sag_cap: Optional[float]) -> bool:
        """Whether a fit of the whole group is kept (its sag under the cap, its
        boundary one the engine can trim); kept, it remembers (check_tol,
        sag_cap) as .fill."""
        if pr is not None and (sag_cap is None or region_sag(pr, self.topo, G) <= sag_cap) and self.bounds_ok(G, pr.free):
            pr.fill = (check_tol, sag_cap)
            return True
        return False

    def pieces(self, G, check_tol: float, sag_cap: Optional[float] = None, depth: int = 0, whole: bool = True, chords: bool = False) -> list:
        """
        [(prim, facets)] covering what fit_fill can of a group of facets:
        the whole group if it holds (and whole), otherwise the group cut in
        two across its longest direction (at the median of the facets'
        centres) and each connected half tried again, down to pieces of
        min_faces facets. Every prim keeps (check_tol, sag_cap) as .fill.
        """
        topo = self.topo
        G = sorted(G)
        if len(G) < self.min_faces:
            return []
        args = self.whole_args(G) if whole else None
        if args is not None:
            pr = fit_fill(*args, check_tol, chords=chords)
            if self.whole_ok(G, pr, check_tol, sag_cap):
                return [(pr, G)]
        if len(G) < 2 * self.min_faces or depth > 6:
            return []
        C = np.array([topo.cents[i] for i in G])
        w = np.array([topo.areas[i] for i in G])
        c = (C * w[:, None]).sum(axis=0) / max(float(w.sum()), 1e-300)
        ax = np.linalg.svd((C - c) * np.sqrt(w)[:, None], full_matrices=False)[2][0]
        x = (C - c) @ ax
        m = float(np.median(x))
        out = []
        for half in ({i for i, t in zip(G, x) if t <= m}, {i for i, t in zip(G, x) if t > m}):
            for g in _face_groups(half, topo.adj):
                out += self.pieces(g, check_tol, sag_cap, depth + 1)
        return out


class Segmenter:
    """
    Regions of facets sitting EXACTLY on cylinders/cones/spheres/tori.
    only_cyl: only searches for cylinders (Phase B).
    """

    # ⚠️ seed_smooth = 20 degrees: the seed's neighborhood only crosses
    # nearly-smooth edges. At 50 degrees, the 45-degree CHAMFER facets next
    # to a cylinder strip got pulled in, the seed's fit was garbage, and
    # the part's rounded ends never got recognized.
    #
    # ⚠️ BUT 20 DEGREES IS A TESSELLATION THRESHOLD, NOT A GEOMETRIC ONE.
    # Between two facets of the SAME fillet, the angle is just the step it
    # was tessellated at: fine on good meshes (5-15 degrees), but a fillet
    # split into 8 strips over 180 degrees has 22.5-degree steps and stays
    # ENTIRELY outside: no neighbor, no candidate, the surface isn't even
    # visible. That's why the threshold is a ladder: try it tight first,
    # and only if the seed produces NO candidate at all does it reopen up
    # to seed_smooth_wide. The ceiling stays under the 45 degrees of
    # chamfers, which is the case the tight threshold protects us from.
    def __init__(
        self,
        topo,
        tol_fit: float,
        tol_grow: float,
        diag: float,
        min_faces: int = 4,
        grow_angle: float = 35.0,
        seed_smooth: float = 20.0,
        seed_smooth_wide: float = 32.0,
        allow_sphere: bool = True,
        allow_cone: bool = True,
        allow_torus: bool = True,
        allow_free: bool = True,
        blend_angle: float = 20.0,
        blend_min: int = 3,
        only_cyl: bool = False,
        threads: int = 1,
    ):
        self.topo = topo
        self.threads = max(1, int(threads))
        # exact constructor parameters: needed to rebuild the same
        # Segmenter inside the worker processes
        self._kw = dict(
            tol_fit=tol_fit,
            tol_grow=tol_grow,
            diag=diag,
            min_faces=min_faces,
            grow_angle=grow_angle,
            seed_smooth=seed_smooth,
            seed_smooth_wide=seed_smooth_wide,
            allow_sphere=allow_sphere,
            allow_cone=allow_cone,
            allow_torus=allow_torus,
            allow_free=allow_free,
            blend_angle=blend_angle,
            blend_min=blend_min,
            only_cyl=only_cyl,
            threads=1,
        )
        self.tol_fit, self.tol_grow, self.diag = tol_fit, tol_grow, diag
        self.min_faces = min_faces
        self.cos_ang = math.cos(math.radians(grow_angle))
        self.cos_seed = math.cos(math.radians(seed_smooth))
        self.cos_seed_wide = math.cos(math.radians(max(seed_smooth, seed_smooth_wide)))
        self.allow_sphere, self.allow_cone, self.allow_torus = allow_sphere, allow_cone, allow_torus
        self.allow_free = allow_free and not only_cyl
        self.blend_angle, self.blend_min = blend_angle, int(blend_min)
        self.only_cyl = only_cyl
        self.max_radius = 1.5 * diag
        self.taken = [False] * topo.nF
        self._used = None  # facets a seed's search depended on (see _seed_loop_parallel)

    # --- criteria ------------------------------------------------------------------
    def face_tol(self, p, i) -> float:
        """
        How far a facet can be from the surface, GIVEN HOW COARSE IT IS.

        ⚠️ A FACET KNOWS NO MORE THAN ITS CHORD LETS IT. A facet cutting an
        R1.5 fillet in 22-degree steps is already two or three hundredths
        below the true surface: demanding that its VERTICES land within a
        micron of that surface is asking the mesh for a precision it
        doesn't have. On test7 that's exactly what was happening to the
        compartments' vertical edges: the cone with the draft angle
        (r 1.585 at the bottom, 1.495 at the top) left a residual of a
        hundredth - a THIRD of the facets' own sag - and the region kept
        getting emptied out, leaving seven flat strips in place of one
        conical face.
        So the threshold is the wider of the absolute one and HALF the
        facet's sag, and it never exceeds the growth tolerance, which
        stays the definition of "close" for the rest of the code.
        """
        V = self.topo.verts[i]
        if V.shape[0] < 3:
            return self.tol_fit
        try:
            mids = np.vstack(((V + np.roll(V, -1, axis=0)) * 0.5, self.topo.cents[i][None, :]))
            sag = float(np.abs(p.dist(mids)).max())
        except Exception:
            return self.tol_fit
        if not np.isfinite(sag):
            return self.tol_fit
        ft = max(self.tol_fit, min(0.5 * sag, self.tol_grow))
        # (a flat facet that is a chord of a cylinder: its vertices may lie
        # as deep as the chord sags - see chord_depth)
        if p.kind == AXIAL and self.topo.planar[i]:
            ch = chord_depth(p, V, self.tol_fit)
            if ch is not None:
                ft = max(ft, ch + self.tol_fit)
        return ft

    def within(self, p, i) -> bool:
        V = self.topo.verts[i]
        if not V.size or float(np.abs(p.dist(V)).max()) > self.face_tol(p, i):
            return False
        # ⚠️ A BIG POLYGON HAS ALL ITS VERTICES ON ITS RIM. test17's flange
        # foot, one 7,844 mm2 face from Phase A, has every vertex on the
        # circle its outer wall stands on - and on the r 50 sphere through
        # that wall's two rings: the sphere took it in, sagged 49 mm below
        # it, was refused, and the wall stayed 72 planar strips. A chord of a
        # surface turns from it by half the arc it spans; a polygon whose
        # normal is 45 degrees off the surface's at its vertices is no chord.
        if len(V) >= 5:
            try:
                c_ = np.abs(p.normal_at(V) @ self.topo.norms[i])
                if float(c_.min()) < 0.7071:
                    return False
            except Exception:
                pass
        return True

    def _use(self, faces) -> None:
        """
        Records facets the current seed's search USED (in a neighborhood or
        a grown region). ⚠️ taken[] is read only by _ring and grow_region,
        and both return exactly the free facets they went through: a facet
        claimed later can change the search only if it is in here.
        """
        if self._used is not None:
            self._used.update(faces)

    def _concave(self, p, faces) -> bool:
        """Material outside the surface (a hole), as in describe_region."""
        topo = self.topo
        C = np.array([topo.cents[i] for i in faces])
        N = np.array([topo.norms[i] for i in faces])
        W = np.array([max(topo.areas[i], 1e-12) for i in faces])
        return float(np.sum(W * np.einsum("ij,ij->i", p.normal_at(C), N))) < 0.0

    def _excess(self, p, reg):
        """residual of each facet MEASURED IN ITS OWN threshold (1.0 = at the limit)."""
        topo = self.topo
        out = []
        for i in reg:
            r_ = float(np.abs(p.dist(topo.verts[i])).max())
            out.append(r_ / max(self.face_tol(p, i), 1e-12))
        return np.array(out)

    def kind_ok(self, p) -> bool:
        if p is None or p.kind == PLANE:
            return False
        if self.only_cyl:
            return p.kind == AXIAL and abs(p.slope) < 1e-9
        return True

    def is_flat(self, reg) -> bool:
        """
        Region indistinguishable from a plane: not a curved feature.
        The curvature signal (deviation from the plane) has to clearly
        exceed the tolerance, otherwise it's noise that a huge cylinder
        "explains" by chance.
        """
        P = np.vstack([self.topo.verts[i] for i in reg])
        pl = fit_plane(P)
        return pl is not None and float(np.abs(pl.dist(P)).max()) <= 3.0 * self.tol_fit

    # --- type choice -----------------------------------------------------------------
    def choose_prim(self, faces: List[int], max_ndev: float = 15.0) -> Optional["Prim"]:
        """
        Reopens the question of the primitive's TYPE on a grown region,
        trying THE SIMPLEST FIRST and stopping at the first one that holds
        up (cylinder < cone < sphere < torus).

        ⚠️ A hole wall tessellated in strips has vertices ONLY on the two
        boundary circles: those points also lie exactly on a sphere. The
        residual can't tell them apart, the NORMALS can: the sphere would
        want them tilted by tens of degrees. That's why every candidate
        also has to pass the normals check.
        """
        topo = self.topo
        idx = list(faces)
        if len(idx) < 3:
            return None
        P = np.vstack([topo.verts[i] for i in idx])
        Nrep = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in idx])
        failed = []
        Q = []

        def judge(p):
            if p is None or prim_radius(p) > self.max_radius:
                return False
            try:
                mx = float(np.abs(p.dist(P)).max())
                nd = normal_deviation(p, P, Nrep)
            except Exception:
                return False
            if not (np.isfinite(mx) and np.isfinite(nd)) or nd > max_ndev:
                return False
            if mx <= self.tol_fit:
                return True
            if not Q:
                Q.append(sag_points(topo, idx))
            try:
                sg = float(np.abs(p.dist(Q[0])).max()) if len(Q[0]) else 0.0
            except Exception:
                sg = math.inf
            failed.append((mx, sg if np.isfinite(sg) else math.inf, p))
            return False

        def fallback_prim():
            # ⚠️ NONE HOLDS: THE CLOSEST ONE - INSIDE THE FACETS TOO. The
            # vertices alone picked, on test8's outer fingers, a torus of the
            # wrong family (axis along the fillet, tube R44) at 1.3e-3 over
            # the r0.5 cylinder at 2.6e-3: the fillet's strips are 8 mm
            # long with vertices only at their ends, and between them that
            # torus leaves the strips by 0.19 mm where the cylinder stays
            # within 4.3e-3. The engine then rejected the torus and the
            # fillet stayed five planar strips. What a candidate strays
            # inside the facets BEYOND the best one counts as much as its
            # vertices do; between candidates that sag alike nothing
            # changes.
            if not failed:
                return None
            s0 = min(sg for _, sg, _ in failed)
            return min(failed, key=lambda t: max(t[0], t[1] - s0) if t[2].kind == TORUS else t[0])[2]

        ax = refit_exact(idx, topo.verts, topo.norms, topo.areas, AXIAL)
        if ax is not None:
            cyl = ax
            if abs(ax.slope) > 1e-9:
                cyl = lm_refine(Prim(AXIAL, ax.center.copy(), ax.axis.copy(), ax.r0, 0.0), P)
            if judge(cyl):
                return cyl
            if self.allow_cone and not self.only_cyl and abs(ax.slope) > 1e-9 and judge(ax):
                return ax
        if not self.only_cyl:
            if self.allow_sphere:
                sp = refit_exact(idx, topo.verts, topo.norms, topo.areas, SPHERE)
                if judge(sp):
                    return sp
            if self.allow_torus:
                tr = refit_exact(idx, topo.verts, topo.norms, topo.areas, TORUS)
                if judge(tr):
                    return tr
        return fallback_prim()

    # --- seeds ---------------------------------------------------------------------
    def seed_candidates(self, seed: List[int]):
        """
        Candidate primitives from the seed's neighborhood, ROBUST to
        unrelated neighbors.

        ⚠️ The neighborhood crosses smooth edges, so on a fillet (tangent
        by definition to its neighbors) it also picks up facets from OTHER
        surfaces, maybe even the big planar face next to it: the fit on
        that mixture is garbage and the seed dies. Here the large faces are
        removed, a fit is made, the facets within the growth tolerance are
        kept and it's refitted on the "inliers" alone.
        """
        topo = self.topo
        med = float(np.median([topo.areas[i] for i in seed]))
        core = [i for i in seed if topo.nverts[i] <= 8 and topo.areas[i] <= 12.0 * med]
        if len(core) < 4:
            return []
        vs = [topo.verts[i] for i in core]
        P = np.vstack(vs)
        Nrep = np.vstack([np.tile(topo.norms[i], (len(v), 1)) for i, v in zip(core, vs)])
        N = np.array([topo.norms[i] for i in core])
        W = np.array([max(topo.areas[i], 1e-9) for i in core])
        pl = fit_plane(P)
        if pl is not None and float(np.abs(pl.dist(P)).max()) <= 3.0 * self.tol_fit:
            return []
        # ⚠️ PHASE B ON A DOUBLY CURVED ZONE: ALL COST, NO CYLINDER. Under a
        # cylinder the facet normals are all perpendicular to the axis: the
        # normals matrix has rank 2 (third singular value ~ 0). On a sphere,
        # a torus, a free-form patch they span all three directions. Phase B
        # only wants cylinders, and every seed there costs a dozen LM fits
        # that never converge: a 107k-triangle part (37k faces, mostly spheres and
        # B-splines) spent 40 minutes in phase B for three holes.
        if self.only_cyl and len(N) >= 4:
            sv = np.linalg.svd(N, compute_uv=False)
            if sv[1] > 1e-3 * sv[0] and sv[2] > 0.25 * sv[1]:
                return []
        out = []
        raw = rank_primitives(
            P, Nrep, N, W, self.allow_sphere and not self.only_cyl, self.allow_cone and not self.only_cyl, max_ndev=60.0, allow_torus=self.allow_torus and not self.only_cyl
        )
        raw = [c for c in raw if c.kind != PLANE]
        # ⚠️ algebraic fits on 4-10 facets can be off by 40% on the radius:
        # without an LM refinement, the true sphere never gets within
        # tolerance and the seed dies. Here every candidate (plus a sphere
        # and a cylinder tried regardless) gets refined on the inliers
        # alone, three times.
        extra = []
        if not self.only_cyl and self.allow_sphere and not any(c.kind == SPHERE for c in raw):
            sp0 = fit_sphere(P)
            if sp0 is not None:
                extra.append(sp0)
        if not any(c.kind == AXIAL for c in raw):
            ax0 = fit_axial(P, N, W)
            if ax0 is not None:
                if self.only_cyl:
                    ax0.slope = 0.0
                extra.append(ax0)
        for c in raw + extra:
            if self.only_cyl:
                if c.kind != AXIAL:
                    continue
                c.slope = 0.0
            try:
                c = lm_refine(c, P, iters=12)
            except Exception:
                continue
            inl = core
            for _ in range(3):
                inl2 = [i for i in core if float(np.abs(c.dist(topo.verts[i])).max()) <= self.tol_grow]
                if len(inl2) < 3:
                    c = None
                    break
                if set(inl2) == set(inl) and _ > 0:
                    break
                inl = inl2
                c2 = refit_exact(inl, topo.verts, topo.norms, topo.areas, c.kind, stall=self.only_cyl)
                if c2 is None:
                    break
                if self.only_cyl:
                    c2.slope = 0.0
                c = c2
            if c is not None and prim_radius(c) <= self.max_radius:
                out.append((c, inl))
        out.sort(key=lambda t: (-len(t[1]), _rank(t[0])))
        return out[:3]

    def _reclaim_chords(self, found):
        """
        ⚠️ A COARSE WALL'S CHORDS ARE THE WALL'S, WHOEVER GOT THERE FIRST.
        test17's 47-gon wall (r 21.5, sides 7.66 degrees) ends at the flange
        in fans of long strips from the circle down to the window blends'
        feet, a few hundredths inside it: too shallow for a partial chord
        (_partial_chord), so the seeds covered them with three- and
        four-facet cylinders r 10-27 and tori that happen to pass through
        them, or left them loose - grey and yellow slivers between the
        windows, a dozen per window. On a cylinder that is a coarse polygon
        (_deep_chords on its own facets) and goes half round at least, a
        neighbouring facet - loose, or of a small region (under 16 facets)
        - with no vertex outside, none deeper than the widest chord, two on
        it and its normal the wall's at its middle within half the widest
        chord's turn, goes over to it, ring after
        ring. Without a refit: the facets are chords, not samples. A region
        left under min_faces is dissolved.
        """
        topo = self.topo
        tol = self.tol_fit
        owner = {i: k for k, (_, rf) in enumerate(found) for i in rf}
        sizes = [len(rf) for _, rf in found]
        faces = [set(rf) for _, rf in found]
        n_take = 0
        for w, (p, rf) in enumerate(found):
            if p is None or p.kind != AXIAL or abs(p.slope) >= 1e-9 or len(rf) < 50:
                continue
            C = np.array([topo.cents[i] for i in rf]) - p.center
            ex, ey = ortho_frame(p.axis)
            th = np.floor((np.arctan2(C @ ey, C @ ex) + math.pi) / (2.0 * math.pi) * 36.0).astype(int)
            if len(set(th.tolist())) < 18 or not self._deep_chords(rf, p, ring=False):
                continue
            deep = p.r0 * (1.0 - math.cos(0.5 * math.radians(CHORD_MAX_DEG))) + tol
            sn = math.sin(math.radians(0.5 * CHORD_MAX_DEG))
            for _ in range(50):
                add = []
                for j in {j for i in faces[w] for j in topo.adj[i]} - faces[w]:
                    k = owner.get(j)
                    if k is not None and sizes[k] >= 16:
                        continue
                    V = topo.verts[j]
                    if len(V) < 3 or not topo.planar[j]:
                        continue
                    # ⚠️ A CHORD RUNS ALONG THE WALL, A ROUND'S FACET DOESN'T. A
                    # round leaving the wall tangentially has facets a few
                    # hundredths inside it with the wall's normal: the top of
                    # a test17 window arch lost two of its blend's (0.27 and
                    # 0.56 mm long) to the wall, a knee of another one a
                    # third - notches in the arches' contours, which came in
                    # with this rule (19/10). The chord it is for ran 37.6 mm
                    # down the wall: a facet is taken if it spans along the
                    # axis at least as far as the widest chord is wide.
                    za = V @ p.axis
                    if float(za.max() - za.min()) < abs(p.r0) * 2.0 * math.sin(math.radians(0.5 * CHORD_MAX_DEG)):
                        continue
                    # (only into a notch of the wall, two sides or more on
                    # it: taken one side at a time, the facets ran up the
                    # window blends' rims and the wall's boundary there went
                    # from its arcs to a staircase of chords)
                    if sum(1 for q in topo.adj[j] if q in faces[w]) < 2:
                        continue
                    d = p.dist(V)
                    if float(d.max()) > tol or float(d.min()) < -deep or int((np.abs(d) <= tol).sum()) < 2:
                        continue
                    if abs(float(topo.norms[j] @ p.axis)) > sn:
                        continue
                    # (and facing out of the wall, as a chord does at its
                    # middle: a window's side has two corners on the circle
                    # too, 25 degrees off it)
                    if abs(float(p.normal_at(topo.cents[j][None, :])[0] @ topo.norms[j])) < math.cos(math.radians(0.5 * CHORD_MAX_DEG)):
                        continue
                    add.append(j)
                if not add:
                    break
                for j in add:
                    k = owner.get(j)
                    if k is not None:
                        faces[k].discard(j)
                    owner[j] = w
                    faces[w].add(j)
                n_take += len(add)
        if not n_take:
            return found
        out = []
        for k, (p, _) in enumerate(found):
            if len(faces[k]) == sizes[k] and set(found[k][1]) == faces[k]:
                out.append(found[k])
            elif len(faces[k]) >= self.min_faces:
                out.append((p, sorted(faces[k])))
        Log.debug(f"Chords of coarse walls taken back: {n_take} facets ({len(found) - len(out)} regions dissolved)")
        return out

    def _deep_chords(self, reg, p, ring: bool = True) -> bool:
        """A cylinder region with three flat chords - its own or neighbor
        facets the growth stopped at - whose vertices lie ten tolerances or
        more inside it: a coarse polygon (see _partial_chord)."""
        if p is None or p.kind != AXIAL or abs(p.slope) >= 1e-9:
            return False
        topo = self.topo
        tol = self.tol_fit
        rs = set(reg)
        deep = p.r0 * (1.0 - math.cos(0.5 * math.radians(CHORD_MAX_DEG))) + tol
        n_deep = 0
        for i in list(rs) + (sorted({j for i in rs for j in topo.adj[i]} - rs) if ring else []):
            V = topo.verts[i]
            if not topo.planar[i] or len(V) < 3:
                continue
            # (judged loosely: the fit it is asked about is still off by a
            # tolerance or two, and against it the chords' corners stand
            # just outside - test17's wall at r 21.4993)
            d = p.dist(V)
            if float(d.max()) > 3.0 * tol or not -deep <= float(d.min()) < -10.0 * tol:
                continue
            on = np.abs(d) <= 3.0 * tol
            if int(on.sum()) < 2 or abs(float(topo.norms[i] @ p.axis)) > 0.05:
                continue
            # (and as shallow as a chord of this circle can be that far from
            # its ends - see _partial_chord: test13's 0.18 mm2 r1 round,
            # gated on the rolling fillet's facets beside it, came out a
            # torus with them)
            L = np.linalg.norm(V[~on][:, None, :] - V[on][None, :, :], axis=2).min(axis=1)
            if np.all(-d[~on] <= L * L / (4.0 * abs(p.r0))):
                n_deep += 1
                # (three of them, not one facet that happens to lean in:
                # test18's r1.2 rounds along its lofts have dozens)
                if n_deep >= 3:
                    return True
        return False

    def _chord_refit(self, reg, p):
        """
        ⚠️ A CHORD'S INNER POINTS AREN'T SAMPLES OF THE CIRCLE. Fitted with
        every vertex, test17's r 21.5 wall - its sides and their pieces
        (_partial_chord) carry points down to 0.045 inside - came out
        r 21.4989-21.4997 from one pass to the next: the corners, exact to
        the float on r 21.5, stood a tolerance outside, the chords stopped
        being chords, and the region swung between 67 and 258 facets. On a
        coarse polygon only (_deep_chords), it is refitted with only the
        vertices ON it of the flat facets that are its chords (chord_depth).
        (Tried: every flat facet's on-vertices, in two bands - test17 607,
        test18 797 instead of 623; ungated, test13's r 20.5 bore split in
        two.) p itself when there's none, or the refit fails.
        """
        if not self._deep_chords(reg, p):
            return p
        topo = self.topo
        tol = self.tol_fit
        sub = {}
        for i in reg:
            V = topo.verts[i]
            if not topo.planar[i] or len(V) < 3:
                continue
            d = p.dist(V)
            if float(d.min()) >= -tol:
                continue
            on = np.abs(d) <= tol
            if int(on.sum()) >= 2 and chord_depth(p, V, tol) is not None:
                sub[i] = V[on]
        if not sub:
            return p

        class _Verts:
            def __getitem__(self_, i):
                return sub[i] if i in sub else topo.verts[i]

        try:
            q = refit_exact(reg, _Verts(), topo.norms, topo.areas, AXIAL, init=p)
        except Exception:
            q = None
        if q is None or q.kind != AXIAL or prim_radius(q) > self.max_radius:
            return p
        if abs(q.slope) < 1e-9:
            q.slope = 0.0
        return q

    # --- consolidation -------------------------------------------------------------
    def settle(self, reg, prim):
        """refine -> regrow -> tight purge, until the region is stable."""
        topo = self.topo
        reg = list(reg)
        p = prim
        last_n = 0
        if self.is_flat(reg):
            return None, "flat"
        for _ in range(6):
            if len(reg) > 1.25 * last_n or last_n == 0:
                p2 = self.choose_prim(reg)
                last_n = len(reg)
            else:
                p2 = refit_exact(reg, topo.verts, topo.norms, topo.areas, p.kind, init=p)
                if p2 is not None and prim_radius(p2) > self.max_radius:
                    p2 = None
            if not self.kind_ok(p2) and len(reg) >= 6:
                # ⚠️ region contaminated by facets from neighboring surfaces
                # (typical with the growth tolerance on long strips): keep
                # the half the SEED's fit explains better and try again
                res = self._excess(p, reg)
                cut = max(1.0, float(np.median(res)))
                trimmed = largest_component([i for i, r_ in zip(reg, res) if r_ <= cut], topo.adj)
                if len(trimmed) >= 4 and len(trimmed) < len(reg):
                    reg = trimmed
                    p2 = self.choose_prim(reg)
            if not self.kind_ok(p2):
                return None, "no primitive holds up"
            p = self._chord_refit(reg, p2)
            # ⚠️ CONTAMINATED REGION: growth from the wrong seed also
            # picked up facets from neighboring surfaces and the fit is a
            # compromise. The better half is kept, refitted, and restarted
            # from there.
            res = self._excess(p, reg)
            if res.max() > 1.0 and len(reg) >= 6:
                cut = max(1.0, float(np.median(res)))
                trimmed = largest_component([i for i, r_ in zip(reg, res) if r_ <= cut], topo.adj)
                if len(trimmed) >= 3:
                    p3 = self._chord_refit(trimmed, refit_exact(trimmed, topo.verts, topo.norms, topo.areas, p.kind, init=p))
                    if p3 is not None and prim_radius(p3) <= self.max_radius:
                        p = p3
                        reg = trimmed
            # (a cylinder's chords may hold vertices deeper than tol_grow:
            # within() judges them - see _partial_chord. Only where the
            # growth that lets them through finds such chords: on test13's
            # CAD mesh the hole's facets sag a few microns, and letting it
            # through anyway split its r 20.5 bore in two)
            reg2 = None
            if p.kind == AXIAL and abs(p.slope) < 1e-9:
                ci = p.r0 * (1.0 - math.cos(0.5 * math.radians(CHORD_MAX_DEG)))
                rc, _ = grow_region(reg, p, topo.adj, self.taken, topo.verts, topo.norms, topo.areas, self.tol_grow, self.cos_ang, refit=False, chord_in=ci)
                # (found next to the region - test18's r1.2 rounds - or only
                # past facets deeper than tol_grow - test17's wall, its sides'
                # pieces beyond the whole sides)
                if self._deep_chords(reg, p) or self._deep_chords(rc, p, ring=False):
                    reg2 = rc
            if reg2 is None:
                reg2, _ = grow_region(reg, p, topo.adj, self.taken, topo.verts, topo.norms, topo.areas, self.tol_grow, self.cos_ang, refit=False)
            self._use(reg2)
            keep = largest_component([i for i in reg2 if self.within(p, i)], topo.adj)
            if len(keep) < self.min_faces:
                return None, f"too small ({len(keep)} faces within tolerance)"
            if set(keep) == set(reg):
                break
            reg = keep
        p = refit_exact(reg, topo.verts, topo.norms, topo.areas, p.kind, init=p)
        if not self.kind_ok(p) or prim_radius(p) > self.max_radius:
            return None, "final fit invalid"
        p = self._chord_refit(reg, p)
        if abs(p.slope) < 1e-9:
            p.slope = 0.0
        if not all(self.within(p, i) for i in reg):
            keep = largest_component([i for i in reg if self.within(p, i)], topo.adj)
            if len(keep) < self.min_faces:
                return None, "too small after the final fit"
            reg = keep
        if self.is_flat(reg):
            return None, "flat"
        return reg, p

    def try_seed(self, s: int):
        """(prim, faces) from seed face s, or (None, reason)."""
        topo = self.topo
        # ⚠️ ADAPTIVE NEIGHBORHOOD. On a very fine mesh (0.03 mm facets on a
        # 5 mm radius) two rings of neighbors are flat within tolerance:
        # the curvature isn't visible and the seed dies ("no candidate").
        # The neighborhood widens until the curvature emerges or it runs out.
        # ⚠️ ONE CANDIDATE ISN'T ENOUGH: IT NEEDS SUPPORT. A primitive fitted
        # on three strips spanning twenty degrees of arc has a radius wrong
        # by a few hundredths, and growth stops right away: the fillet comes
        # out split into two or three faces instead of whole (this is
        # exactly what was happening to test7's vertical edges). So, as
        # long as the best support stays under MIN_SUPPORT facets, the
        # search keeps widening - first the rings, then the smoothing
        # threshold - and in the end the candidate with the most support is
        # tried first.
        MIN_SUPPORT = 6
        self.last_dead = []
        cands = []
        for cs in (self.cos_seed, self.cos_seed_wide):
            last_n = 0
            for rings, cap in ((1, 40), (2, 80), (4, 250)):
                seed = _ring(s, topo.adj, self.taken, rings, cap=cap, norms=topo.norms, cos_smooth=cs)
                self._use(seed)
                seed = [i for i in seed if topo.planar[i] and topo.verts[i].size]
                if len(seed) < 4 or len(seed) == last_n:
                    if len(seed) == last_n:
                        break
                    continue
                last_n = len(seed)
                cands += self.seed_candidates(seed)
                if max((len(inl) for _, inl in cands), default=0) >= MIN_SUPPORT:
                    break
            if max((len(inl) for _, inl in cands), default=0) >= MIN_SUPPORT or cs == self.cos_seed_wide:
                break
        if not cands:
            return None, "no candidate on the seed"
        cands.sort(key=lambda t: (-len(t[1]), _rank(t[0])))
        # ⚠️ PHASE B WANTS HOLES, AND A HOLE IS CONCAVE. A boss, a pin, the
        # rounding of an outer edge: convex cylinders that phase B throws
        # away at the end anyway - after paying growth and consolidation
        # (65 ms each) and, for every facet that stays unclaimed, a new seed.
        # On a 108k-triangle part phase B spent 1000 s on 2017 regions to
        # keep 6. Here the convex candidate grows once (cheap, no refit) and
        # its facets stop being seeds: they're still free for the growth of
        # a real hole next to them.
        if self.only_cyl:
            conc = [(p, inl) for p, inl in cands if self._concave(p, inl)]
            if not conc:
                p, inl = cands[0]
                reg, _ = grow_region(inl, p, topo.adj, self.taken, topo.verts, topo.norms, topo.areas, self.tol_grow, self.cos_ang, refit=False)
                self._use(reg)
                self.last_dead = list(reg)
                return None, "convex"
            cands = conc
        why = ""
        for prim, inl in cands:
            reg, p2 = grow_region(inl, prim, topo.adj, self.taken, topo.verts, topo.norms, topo.areas, self.tol_grow, self.cos_ang)
            self._use(reg)
            if len(reg) < self.min_faces:
                why = "insufficient growth"
                continue
            # ⚠️ ...AND A HOLE GOES ALL THE WAY ROUND. A concave band that
            # has grown and still covers less than a quarter turn is the
            # rounding of an inside corner: phase B has nothing to do with it.
            if self.only_cyl and p2 is not None and _arc_coverage(p2, topo, reg) < 0.25:
                self.last_dead = list(reg)
                return None, "open arc"
            keep, pk = self.settle(reg, p2)
            if keep is None:
                why = pk
                continue
            return (pk, keep), ""
        return None, why

    # --- main loop -----------------------------------------------------------------
    # --- seed loop, sequential ------------------------------------------------------
    def _seed_loop(self, order, tries) -> Tuple[list, int]:
        topo = self.topo
        found: List[Tuple["Prim", List[int]]] = []
        tried = 0
        for s in order:
            if self.taken[s] or not topo.planar[s] or tries[s] >= 2:
                continue
            tried += 1
            res, why = self.try_seed(s)
            if res is None:
                tries[s] += 2
                for i in self.last_dead:
                    tries[i] = 2
                continue
            pk, keep = res
            for i in keep:
                self.taken[i] = True
            found.append((pk, keep))
        return found, tried

    # --- seed loop, on multiple processes --------------------------------------------
    def _seed_loop_parallel(self, order, tries, pool) -> Tuple[list, int]:
        """
        The SAME search as _seed_loop, on several processes, with the SAME
        result: speculative execution with an in-order replay. PIPELINED:
        the workers never wait for a whole batch to be replayed. Every seed
        goes out on its own, with the claimed facets as they are at that
        moment and a version number (how many regions were claimed so far);
        the replay takes the results in the sequential order, and a result
        is good if none of the facets its search went through (_use) was
        claimed after its version - the search is a pure function of those
        facets. Meanwhile the next seeds are already being computed. A
        stale one is tried again here; three stale in a row and everything
        computed on an older version is sent out again on the current one.
        Same decisions, in the same order: the same regions as -j 1.
        """
        import pickle
        import tempfile
        from concurrent.futures import FIRST_COMPLETED, wait

        topo = self.topo
        nF = len(self.taken)
        found: List[Tuple["Prim", List[int]]] = []
        tried = 0
        fd, path = tempfile.mkstemp(suffix=".refit.pkl")
        with os.fdopen(fd, "wb") as fh:
            pickle.dump((TopoLite(topo), self._kw, MESH_DIGITS), fh, protocol=pickle.HIGHEST_PROTOCOL)
        key = os.path.basename(path)
        pending = [s for s in order if topo.planar[s]]
        n = max(1, _POOL_N or self.threads)
        INF = 1 << 60
        claimed_at = np.full(nF, INF, dtype=np.int64)
        tk = np.fromiter((1 if t else 0 for t in self.taken), dtype=np.uint8, count=nF)
        st = dict(ver=0, snap=None, snap_v=-1, sub=0, pos=0, L=4 * n, n_task=0)

        def packed():
            if st["snap_v"] != st["ver"]:
                st["snap"] = (np.packbits(tk).tobytes(), nF)
                st["snap_v"] = st["ver"]
            return st["snap"]

        res = {}  # seed -> (version, prim, keep, dead, used)
        fut_of = {}  # future -> seed
        inflight = {}  # seed -> future

        def send(s):
            f = pool.submit(_worker_seeds_v, (key, path, packed(), [s], st["ver"]))
            fut_of[f] = s
            inflight[s] = f
            st["n_task"] += 1

        def topup():
            ahead = len(inflight) + len(res)
            while st["sub"] < len(pending) and ahead < st["L"]:
                s = pending[st["sub"]]
                st["sub"] += 1
                if self.taken[s] or tries[s] >= 2 or s in inflight or s in res:
                    continue
                send(s)
                ahead += 1

        def collect(f):
            s = fut_of.pop(f)
            if inflight.get(s) is f:
                del inflight[s]
            if f.cancelled():
                return
            for r in f.result():
                res[r[0]] = r[1:]

        n_flush = n_redo = n_stale = 0
        t_wait = t_redo = 0.0
        streak = ok_run = 0
        try:
            while st["pos"] < len(pending):
                pos = st["pos"]
                s = pending[pos]
                if self.taken[s] or tries[s] >= 2:
                    res.pop(s, None)
                    st["pos"] = pos + 1
                    continue
                if st["sub"] <= pos:
                    st["sub"] = pos
                topup()
                if s not in res and s not in inflight:
                    send(s)
                t_ = time.perf_counter()
                while s not in res:
                    done, _ = wait(list(fut_of), return_when=FIRST_COMPLETED)
                    for f in done:
                        collect(f)
                t_wait += time.perf_counter() - t_
                v, prim, keep, dead, used = res.pop(s)
                tried += 1
                stale = False
                if v < st["ver"] and len(used):
                    u = claimed_at[np.asarray(used, dtype=np.int64)]
                    stale = bool(((u > v) & (u < INF)).any())
                if stale:
                    n_stale += 1
                    streak += 1
                    ok_run = 0
                    if streak >= 3:
                        # a run of stale ones: everything computed on an
                        # older version goes out again on the current one
                        n_flush += 1
                        streak = 0
                        st["L"] = max(n, st["L"] // 2)
                        for q in [q for q, r in res.items() if r[0] < st["ver"]]:
                            del res[q]
                        for f in list(fut_of):
                            if f.cancel():
                                q = fut_of.pop(f)
                                if inflight.get(q) is f:
                                    del inflight[q]
                        st["sub"] = pos + 1
                    n_redo += 1
                    t_ = time.perf_counter()
                    r_, _ = self.try_seed(s)
                    t_redo += time.perf_counter() - t_
                    if r_ is None:
                        prim, keep, dead = None, [], list(self.last_dead)
                    else:
                        prim, keep, dead = r_[0], r_[1], []
                else:
                    streak = 0
                    ok_run += 1
                    if ok_run >= 4 * n:
                        ok_run = 0
                        st["L"] = min(16 * n, 2 * st["L"])
                if prim is None:
                    tries[s] += 2
                    for i in dead:
                        tries[i] = 2
                else:
                    st["ver"] += 1
                    for i in keep:
                        self.taken[i] = True
                    ki = np.asarray(keep, dtype=np.int64)
                    tk[ki] = 1
                    claimed_at[ki] = st["ver"]
                    found.append((prim, keep))
                st["pos"] = pos + 1
        except Exception as ex:
            Log.warn(f"worker processes unavailable ({type(ex).__name__}: {ex}): continuing on a single core")
            for f in fut_of:
                f.cancel()
            f2, t2 = self._seed_loop(pending[st["pos"]:], tries)
            return found + f2, tried + t2
        finally:
            for f in fut_of:
                f.cancel()
            Log.debug(f"Parallel seeds (pipelined): {st['n_task']} seeds sent out for {tried} tried, {n_stale} stale ({n_flush} flushes), {n_redo} tried again here; {t_wait:.1f}s waiting on the workers, {t_redo:.1f}s on the seeds tried again")
            try:
                os.unlink(path)
            except OSError:
                pass
        return found, tried

    @staticmethod
    def _pinch_count(topo, rf) -> int:
        """
        Vertices where the region's boundary PINCHES: more than two
        boundary edges at the same point. It's an inner ring touching the
        outer one.
        """
        rset = set(rf)
        cnt: Dict[int, int] = defaultdict(int)
        for i in rf:
            for k in topo.f_edges[i]:
                fs = topo.e_faces[k]
                if len(fs) == 2 and sum(1 for f in fs if f in rset) == 1:
                    for j in topo.e_verts[k]:
                        cnt[j] += 1
        return sum(1 for c in cnt.values() if c > 2)

    def _worth_merging(self, pa: "Prim", pb: "Prim", tol_len: float) -> bool:
        """
        Is it worth TRYING to merge these two? The final word is given by
        the union's refit: this is only the filter that avoids trying them
        all.
        ⚠️ prims_equal ALONE IS TOO STRICT FOR TWO PIECES OF THE SAME WALL.
        It asks for axes within 0.05 degrees, but a cylinder fitted on ten
        facets spanning 20 degrees has its axis uncertain by a few tenths
        of a degree: the two pieces of test4's R=3 cylinder come out 0.14
        and 0.28 degrees apart from each other and wouldn't merge. Here it
        widens to one degree and 2% of the radius - enough for the fit's
        uncertainty, too little to merge two different walls (in free-form
        fillet zones the neighboring "cylinders" sit at 2-13 degrees).
        """
        if prims_equal(pa, pb, tol_len):
            return True
        if pa is None or pb is None or pa.kind != pb.kind:
            return False
        if pa.kind in (PLANE, FREE):
            return False
        r = max(prim_radius(pa), prim_radius(pb), 1e-9)
        lim = max(tol_len, 0.02 * r)
        if pa.kind == SPHERE:
            return float(np.linalg.norm(pa.center - pb.center)) <= lim and abs(pa.r0 - pb.r0) <= lim
        if pa.axis is None or pb.axis is None:
            return False
        cos_ax = abs(float(pa.axis @ pb.axis))
        if cos_ax < _COS_QUASI:
            return False
        if pa.kind == TORUS:
            if abs(pa.r0 - pb.r0) > lim or abs(pa.r1 - pb.r1) > lim:
                return False
        else:
            sgn = 1.0 if float(pa.axis @ pb.axis) > 0 else -1.0
            if abs(pa.slope - sgn * pb.slope) > 0.02:
                return False
            if abs(prim_radius(pa) - prim_radius(pb)) > lim:
                return False
        d = pb.center - pa.center
        return float(np.linalg.norm(d - float(d @ pa.axis) * pa.axis)) <= lim

    def _merge_cosurface(self, found, tag: str = ""):
        """
        NEIGHBORING regions lying on the SAME surface: made into one.
        ⚠️ WITHOUT THIS THE MODEL FALLS APART: growth starts from different
        seeds and a long wall often ends up as two regions with the exact
        same primitive, which in the file become two faces separated by an
        edge that doesn't exist in the CAD.
        The union is refitted and accepted only if the single surface
        explains ALL the vertices within tol_fit: if it doesn't, they truly
        were two.
        """
        topo = self.topo
        tol_len = max(50.0 * self.tol_fit, 1e-5 * self.diag)
        n0 = len(found)
        changed = True
        while changed and len(found) > 1:
            changed = False
            owner = {}
            for k, (_, rf) in enumerate(found):
                for i in rf:
                    owner[i] = k
            for k in range(len(found)):
                pa, ra = found[k]
                if pa is None:
                    continue
                nbrs = {owner[j] for i in ra for j in topo.adj[i] if j in owner and owner[j] != k}
                for q in sorted(nbrs):
                    pb, rb = found[q]
                    if pb is None or not self._worth_merging(pa, pb, tol_len):
                        continue
                    union = sorted(set(ra) | set(rb))
                    p = refit_exact(union, topo.verts, topo.norms, topo.areas, pa.kind, init=pa)
                    P = np.vstack([topo.verts[i] for i in union])
                    if (p is None or float(np.abs(p.dist(P)).max()) > self.tol_grow) and pa.kind == AXIAL and abs(pa.slope) > 1e-9:
                        # A cone is poorly conditioned when each piece spans only a
                        # small angular sector: its independently fitted apex may
                        # move along the axis although both pieces lie on the same
                        # conic support. Keep an existing support only when it and
                        # the neighbor each explain the entire union within the
                        # growth tolerance; never use this for cylinders or other
                        # surfaces, whose fallback could hide a real radius step.
                        cone_support_tol = max(2.0 * self.tol_fit, 1e-5 * self.diag)
                        if max(float(np.abs(pa.dist(P)).max()), float(np.abs(pb.dist(P)).max())) <= cone_support_tol:
                            p = pa
                    if p is None:
                        continue
                    if abs(p.slope) < 1e-9:
                        p.slope = 0.0
                    p = self._snap_cylinder(p, union)
                    # ⚠️ THE YARDSTICK IS tol_grow, NOT tol_fit. tol_fit is
                    # the threshold for saying "this facet is on this
                    # surface": the distance between two pieces of the SAME
                    # wall fitted separately is a different matter. A
                    # twenty-degree arc has a poorly conditioned fit -
                    # radius and center trade off against each other - and
                    # its vertices sit a micron from the cylinder that
                    # explains everything else: with tol_fit the merge
                    # almost never fired (zero times on test4) and the R=3
                    # cylinder stayed split into three faces with three
                    # slivers in between, where the CAD has ONE face.
                    # tol_grow is already the definition of "close" the
                    # regions grew by, and it's tight enough: a real step
                    # between two bores (2 hundredths) blows through it
                    # sixfold and stays two faces.
                    if float(np.abs(p.dist(P)).max()) > self.tol_grow:
                        continue
                    # ⚠️ AND IT MUST NOT PINCH. Merging four little sphere
                    # fragments of 0.015 mm2 used to produce a face whose
                    # inner ring touches the outer one at a vertex:
                    # BRepCheck accepts it in memory, but after the STEP
                    # write-and-reread round trip it becomes
                    # "IntersectingWires" and the part is no longer valid
                    # (measured on test8). If the union pinches where the
                    # pieces didn't, they're left separate.
                    if self._pinch_count(topo, union) > max(
                        self._pinch_count(topo, ra), self._pinch_count(topo, rb)
                    ):
                        continue
                    found[k] = (p, union)
                    found[q] = (None, [])
                    changed = True
                    break
                if changed:
                    break
            found = [(p, rf) for p, rf in found if p is not None]
        if tag and len(found) < n0:
            Log.debug(f"Co-surface merge ({tag}): {n0} -> {len(found)} regions")
        return found

    def _tangent_join(self, pa, ra, pb, rb, cos_max: float) -> bool:
        """
        The two regions share facet edges, and along them the two surfaces
        have the same normal (within acos(cos_max)): a smooth continuation,
        not a crease.
        """
        topo = self.topo
        sa, sb = set(ra), set(rb)
        X = []
        for i in ra:
            for k in topo.f_edges[i]:
                if any(f in sb for f in topo.e_faces[k]):
                    X.extend(topo.e_verts[k])
        if not X:
            return False
        X = topo.vpos[sorted(set(X))]
        try:
            c = np.abs(np.einsum("ij,ij->i", pa.normal_at(X), pb.normal_at(X)))
        except Exception:
            return False
        return bool(np.all(np.isfinite(c)) and float(c.min()) >= cos_max)

    def _torus_from_strips(self, pa, ra, pb, rb) -> Optional["Prim"]:
        """
        The torus two cylinder strips were cut from: their axes are tangent
        to its spine circle, so the torus axis is normal to both, and the
        center is where the two perpendiculars through the tangent points
        meet. (fit_torus can't get there: see refit_exact.)
        """
        if pa.kind != AXIAL or pb.kind != AXIAL or abs(pa.slope) > 1e-9 or abs(pb.slope) > 1e-9:
            return None
        a1 = pa.axis / np.linalg.norm(pa.axis)
        a2 = pb.axis / np.linalg.norm(pb.axis)
        n = np.cross(a1, a2)
        s = float(np.linalg.norm(n))
        if s < math.sin(math.radians(0.2)):
            return None
        A = n / s
        T = []
        for p, a, rf in ((pa, a1, ra), (pb, a2, rb)):
            c = np.vstack([self.topo.verts[i] for i in rf]).mean(axis=0)
            T.append(p.center + float((c - p.center) @ a) * a)
        try:
            O = np.linalg.solve(np.array([a1, a2, A]), np.array([a1 @ T[0], a2 @ T[1], A @ (0.5 * (T[0] + T[1]))]))
        except np.linalg.LinAlgError:
            return None
        R = 0.5 * float(np.linalg.norm(O - T[0]) + np.linalg.norm(O - T[1]))
        if not np.isfinite(R) or R <= 0:
            return None
        return Prim(TORUS, O, A, R, 0.0, 0.5 * float(pa.r0 + pb.r0))

    def _promote_plausible(self, pa, pb) -> bool:
        """
        Could these two be pieces of ONE surface of revolution? A cheap
        geometric filter before the fits: _merge_promote tried every
        tangent pair, and on test8 2,800 of 2,970 attempts (50 s of LM
        fits) were fillets meeting a corner sphere or a different fillet.
        What the successful ones have in common: cylinder strips of a torus
        share the tube radius and their axes lie in one plane, tangent to
        the spine circle; latitude bands (cones, spheres, tori) share the
        axis. Generous margins: a pair let through costs only a fit.
        """
        tol = self.tol_grow
        cyl = lambda p: p.kind == AXIAL and abs(p.slope) < 1e-9
        a, b = (pa, pb) if _rank(pa) <= _rank(pb) else (pb, pa)

        def unit(v):
            return v / max(float(np.linalg.norm(v)), 1e-300)

        def pt_line(q, c, ax):
            d = q - c
            return float(np.linalg.norm(d - float(d @ ax) * ax))

        def close(x, y, f):
            return abs(x - y) <= f * max(abs(x), abs(y)) + tol

        def coaxial(p, q):
            if p.axis is None or q.axis is None:
                return False
            ap, aq = unit(p.axis), unit(q.axis)
            if abs(float(ap @ aq)) < math.cos(math.radians(2.0)):
                return False
            return pt_line(q.center, p.center, ap) <= 0.02 * max(prim_radius(p), prim_radius(q)) + tol

        if a.kind == AXIAL and b.kind == AXIAL:
            if cyl(a) and cyl(b):
                a1, a2 = unit(a.axis), unit(b.axis)
                n = np.cross(a1, a2)
                s = float(np.linalg.norm(n))
                if s < math.sin(math.radians(0.2)) or not close(a.r0, b.r0, 0.05):
                    return False
                return abs(float((b.center - a.center) @ (n / s))) <= 0.05 * a.r0 + tol
            return coaxial(a, b)
        if a.kind == AXIAL and b.kind == SPHERE:
            if cyl(a):
                return close(a.r0, b.r0, 0.2)
            return pt_line(b.center, a.center, unit(a.axis)) <= 0.02 * b.r0 + tol
        if a.kind == AXIAL and b.kind == TORUS:
            if not cyl(a):
                return coaxial(a, b)
            at = unit(b.axis)
            if not close(a.r0, b.r1, 0.05) or abs(float(unit(a.axis) @ at)) > math.sin(math.radians(3.0)):
                return False
            if abs(float((a.center - b.center) @ at)) > 0.05 * b.r1 + tol:
                return False
            return abs(pt_line(b.center, a.center, unit(a.axis)) - b.r0) <= 0.1 * b.r0 + 0.2 * b.r1 + tol
        if a.kind == SPHERE and b.kind == SPHERE:
            if close(a.r0, b.r0, 0.05) and float(np.linalg.norm(a.center - b.center)) <= 0.05 * a.r0 + tol:
                return True
            # (or two latitude bands of one torus: test17's bore floor round,
            # R8.5 r2 in 47 sectors, came out as four spheres r 10.5-14,
            # each exact through its two rings - their centres on the axis)
            return self.allow_torus and float(np.linalg.norm(a.center - b.center)) > 0.05 * min(a.r0, b.r0)
        if a.kind == SPHERE and b.kind == TORUS:
            return close(a.r0, b.r1, 0.2)
        if a.kind == TORUS and b.kind == TORUS:
            return close(a.r1, b.r1, 0.05) and abs(float(unit(a.axis) @ unit(b.axis))) >= math.cos(math.radians(5.0))
        return True

    def _bands(self, pa, pb) -> bool:
        """two spheres with different centres: perhaps latitude bands of one
        torus, which a coarse round's steps (test17's bore floor, 18
        degrees) keep from meeting tangentially - the torus is then taken
        only if exact (_promote_fit)"""
        return self.allow_torus and pa.kind == SPHERE and pb.kind == SPHERE and float(np.linalg.norm(pa.center - pb.center)) > 0.05 * min(pa.r0, pb.r0)

    def _promote_fit(self, pa, ra, pb, rb, union) -> Optional["Prim"]:
        """
        One surface for the union of two neighboring regions, or None.
        The simplest type that explains every facet within its tolerance
        wins, and it must also explain them about as well as the two pieces
        did on their own.
        ⚠️ WITHIN TOLERANCE IS NOT ENOUGH. A ø0.6 sphere corner and the
        cylinder fillet tangent to it are two exact CAD surfaces (vertices
        at 1e-7); a spindle torus passes through both within the tolerance
        (6.6e-4) and merged them into one approximate face - test8's finger
        tips. A torus cut into strips goes the other way: every strip's
        cylinder is only an approximation (1e-5) and the true torus explains
        the union BETTER than the pieces explained themselves. So the union
        must explain EACH piece at most twice as badly (rms) as the piece's
        own surface did, or within 5% of the tolerance, below which nothing
        is visible. Per piece, not overall: an exact ø1 fillet merged with
        a sloppy neighbor (rms 3e-4) into a "torus" R47.7 r47.4 because the
        sloppy one set the bar for both.
        And the tube keeps its size: a cylinder strip of a torus has the
        tube's radius, a sphere or torus taking in a cylinder must have it
        too (5%).
        """
        topo = self.topo
        # (in order: the same arithmetic here and on the workers, whatever
        # order the sets came in - see _merge_promote)
        ra, rb = sorted(ra), sorted(rb)
        P = np.vstack([topo.verts[i] for i in union])
        Nrep = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in union])
        Wt = np.concatenate([np.full(len(topo.verts[i]), max(topo.areas[i], 1e-12) / max(len(topo.verts[i]), 1)) for i in union])
        pieces = []
        for p, rf in ((pa, ra), (pb, rb)):
            Q = np.vstack([topo.verts[i] for i in rf])
            pieces.append((p, Q, max(2.0 * float(np.sqrt(np.mean(p.dist(Q) ** 2))), 0.05 * self.tol_fit)))

        # "exact" = a few float32 roundings of the coordinates (as in _exact_consensus)
        eps = coord_eps(float(np.abs(P).max()))

        def fits_pieces(c):
            improved = False
            exact = True
            for p, Q, lim in pieces:
                r_c = float(np.sqrt(np.mean(c.dist(Q) ** 2)))
                r_p = float(np.sqrt(np.mean(p.dist(Q) ** 2)))
                if r_c > lim:
                    return False
                if p.kind == AXIAL and abs(p.slope) < 1e-9 and c.kind in (TORUS, SPHERE):
                    tube = c.r1 if c.kind == TORUS else c.r0
                    if abs(tube - p.r0) > 0.05 * p.r0 + self.tol_fit:
                        return False
                improved = improved or r_c < 0.5 * r_p
                exact = exact and r_c <= 2.0 * eps
            # ⚠️ AND IT MUST EXPLAIN SOMETHING. On test4's free-form zones
            # (the CAD's B-splines) the seeds leave OSCULATING cylinders
            # r4.2-5.3, and a torus through two of them is just as
            # approximate as they are (union/piece rms 0.6-1.6): merged, it
            # kept _blend_patches from replacing the zone with ONE B-spline,
            # +5 faces. A torus cut into cylinder strips explains at least
            # one strip far better than its cylinder did (ratio 0.0-0.3); a
            # stack of latitude cones, each exact through its two circles,
            # is explained exactly by the torus as well (1e-7). Either one.
            return improved or exact

        cands = []
        c0 = self.choose_prim(union)
        if c0 is not None:
            cands.append(c0)
        if self.allow_torus:
            seeds = [x for x, rf in sorted(((pa, ra), (pb, rb)), key=lambda t: -len(t[1])) if x.kind == TORUS]
            if not seeds and pa.kind == SPHERE and pb.kind == SPHERE:
                dc = pb.center - pa.center
                if float(np.linalg.norm(dc)) > 1e-9:
                    seeds = [_torus_on_axis(P, (dc / float(np.linalg.norm(dc)), pa.center))]
            if not seeds:
                seeds = [self._torus_from_strips(pa, ra, pb, rb)]
            for t0 in seeds:
                if t0 is None:
                    continue
                try:
                    t = lm_refine(t0, P, Wt)
                except Exception:
                    t = None
                if t is not None and t.r0 > 0 and t.r1 > 0:
                    cands.append(t)
        best = None
        for c in cands:
            if not self.kind_ok(c) or prim_radius(c) > self.max_radius:
                continue
            try:
                d = float(np.abs(c.dist(P)).max())
                nd = normal_deviation(c, P, Nrep)
            except Exception:
                continue
            if not (np.isfinite(d) and np.isfinite(nd)) or nd > 15.0 or not fits_pieces(c):
                continue
            if not all(self.within(c, i) for i in union):
                continue
            # (two different spheres make a torus only exactly: on the
            # top of test17's bore, spheres r 29 and r 40 osculating a
            # free-form blend made tori R11 r4.8 within the tolerance and
            # 0.09 off the part between the vertices)
            if pa.kind == SPHERE and pb.kind == SPHERE and c.kind == TORUS and d > 0.1 * self.tol_fit:
                continue
            key = (_rank(c), d)
            if best is None or key < best[0]:
                best = (key, c)
        return None if best is None else best[1]

    def _merge_promote(self, found, tag: str = ""):
        """
        ⚠️ A TORUS CUT INTO CYLINDERS. A fillet running along a CURVED edge
        is a torus, and the tessellator cuts it into strips across the
        edge: each strip has its vertices on just two meridian circles, and
        a cylinder through those two circles holds them within a few
        tenths of a micron. choose_prim tries the simplest surface first,
        so every strip came out as its OWN cylinder, with the axis turned by
        the strip's angle; _merge_cosurface only merges regions of the same
        surface, and they aren't. test8: the fillet round the rim of the
        disk (R14.75 r0.5) left as 18 cylinders 4 degrees apart, the one
        along each finger's bend (R7) as 6. It's the same with the latitude
        bands of a torus or a sphere: two coaxial circles always lie on one
        cone, and a corner came out as a stack of cones.
        Here two NEIGHBORING regions meeting TANGENTIALLY are refitted
        together, the type reopened (cylinder, cone, sphere, torus: the
        simplest that holds up), and merged when the single surface explains
        every facet within its own tolerance - the same test each piece
        passed on its own. A real crease, or a straight fillet meeting its
        curved continuation, fails that test and stays two faces.
        """
        if self.only_cyl or len(found) < 2:
            return found
        topo = self.topo
        kinds = (AXIAL, SPHERE, TORUS)
        cos_max = math.cos(math.radians(8.0))
        prims = [p for p, _ in found]
        faces = [set(rf) for _, rf in found]
        alive = [p is not None and p.kind in kinds for p in prims]
        owner = {}
        for k, fs in enumerate(faces):
            for i in fs:
                owner[i] = k
        # ⚠️ A FAILED PAIR IS RETRIED ONLY ONCE THE UNION HAS GROWN BY A
        # THIRD. A torus chain absorbs its strips one at a time, and every
        # merge used to retry all its neighbors - the straight fillet the
        # bend continues into was refitted after each of the 18 strips.
        failed: Dict[Tuple[int, int], int] = {}
        n_merge = 0
        order = sorted(range(len(found)), key=lambda k: -len(faces[k]))
        # ⚠️ THE FITS ON EVERY CORE. Each pair's fit is a pure function of the
        # two regions; the merging that follows is greedy and in order. So
        # the pairs as they stand now are fitted on the workers first, and
        # the loop below uses a fit only while neither region has changed
        # since - same fits, same merges as on one core. (test15: 960 fits,
        # 43 s on one; a pair is first tried with the region that comes
        # first in the order as k, so it's fitted that way round)
        spec: Dict[Tuple[int, int], Optional["Prim"]] = {}
        changed = [False] * len(found)
        if self.threads > 1:
            pos = {k: n_ for n_, k in enumerate(order)}
            pairs = []
            for k in order:
                if not alive[k]:
                    continue
                for q in {owner[j] for i in faces[k] for j in topo.adj[i] if j in owner and owner[j] != k}:
                    if alive[q] and pos[q] > pos[k] and self._promote_plausible(prims[k], prims[q]) and (self._bands(prims[k], prims[q]) or self._tangent_join(prims[k], faces[k], prims[q], faces[q], cos_max)):
                        pairs.append((k, q))
            if len(pairs) >= 16:
                m = min(len(pairs), 3 * max(1, _POOL_N or self.threads))
                pairs.sort(key=lambda kq: -(len(faces[kq[0]]) + len(faces[kq[1]])))
                parts = self._parallel(_worker_promote, [[((k, q), prims[k], faces[k], prims[q], faces[q]) for k, q in pairs[r::m]] for r in range(m)])
                if parts is not None:
                    spec = {pair: q_ for part in parts for pair, q_ in part}
        for k in order:
            grew = True
            while alive[k] and grew:
                grew = False
                nbrs = {owner[j] for i in faces[k] for j in topo.adj[i] if j in owner and owner[j] != k}
                for q in sorted(nbrs, key=lambda q: -len(faces[q])):
                    if not alive[q]:
                        continue
                    key = (min(k, q), max(k, q))
                    n_u = len(faces[k]) + len(faces[q])
                    if key in failed and n_u < 1.3 * failed[key]:
                        continue
                    failed[key] = n_u
                    if not self._promote_plausible(prims[k], prims[q]):
                        continue
                    if not self._bands(prims[k], prims[q]) and not self._tangent_join(prims[k], faces[k], prims[q], faces[q], cos_max):
                        continue
                    union = sorted(faces[k] | faces[q])
                    if (k, q) in spec and not changed[k] and not changed[q]:
                        p = spec.pop((k, q))
                    else:
                        p = self._promote_fit(prims[k], faces[k], prims[q], faces[q], union)
                    if p is None:
                        continue
                    if self._pinch_count(topo, union) > max(self._pinch_count(topo, faces[k]), self._pinch_count(topo, faces[q])):
                        continue
                    failed.pop(key, None)
                    if abs(p.slope) < 1e-9:
                        p.slope = 0.0
                    p.promoted = True
                    Log.debug(f"  promoted merge: {prims[k].label()} r {prims[k].r0:.4f} ({len(faces[k])}) + {prims[q].label()} r {prims[q].r0:.4f} ({len(faces[q])}) -> {p.label()} r {p.r0:.4f}{f' r1 {p.r1:.4f}' if p.kind == TORUS else ''} at {np.round(topo.vpos[topo.e_verts[topo.f_edges[union[0]][0]][0]], 2)}")
                    prims[k] = p
                    faces[k] = set(union)
                    changed[k] = changed[q] = True
                    for i in faces[q]:
                        owner[i] = k
                    faces[q] = set()
                    alive[q] = False
                    prims[q] = None
                    n_merge += 1
                    grew = True
                    break
        if not n_merge:
            return found
        Log.debug(f"Promoted merge ({tag}): {len(found)} -> {len(found) - n_merge} regions")
        return [(prims[k], sorted(faces[k])) for k in range(len(found)) if prims[k] is not None and faces[k]]

    def _parallel(self, worker, chunks) -> Optional[list]:
        """
        worker((key, path, chunk)) for every chunk, on the pool; None when
        there's no pool or it fails (the caller then works on one core).
        The workers rebuild this Segmenter from a TopoLite snapshot written
        once per segmentation (see _w_segmenter): every step parallelized
        this way must be a pure function of TopoLite and its arguments, or
        the result would depend on -j.
        """
        import pickle
        import tempfile

        pool = _seed_pool(self.threads)
        if pool is None or not chunks:
            return None
        try:
            if getattr(self, "_snap", None) is None:
                fd, path = tempfile.mkstemp(suffix=".refit.pkl")
                with os.fdopen(fd, "wb") as fh:
                    pickle.dump((TopoLite(self.topo), self._kw, MESH_DIGITS), fh, protocol=pickle.HIGHEST_PROTOCOL)
                self._snap = (os.path.basename(path), path)
            key, path = self._snap
            return list(pool.map(worker, [(key, path, c) for c in chunks]))
        except Exception as ex:
            Log.warn(f"worker processes unavailable ({type(ex).__name__}: {ex}): continuing on a single core")
            return None

    # (the steps timed for the -v log: where a segmentation spends its time)
    _TIMED = ("_seed_loop", "_seed_loop_parallel", "_merge_cosurface", "_merge_promote", "relabel", "_absorb_free", "_wedged",
              "_reseed", "_coaxial_bands", "_absorb_regions", "_review_type", "_consensus_all", "_absorb_exact",
              "_snap_cylinder", "_rolling_fillets", "_blend_patches", "_tube_patches", "_extrusion_bands")

    def run(self) -> List[Region]:
        spent: Dict[str, float] = defaultdict(float)
        depth = [0]

        def timed(name, fn):
            def w(*a, **k):
                depth[0] += 1
                t0 = time.perf_counter()
                try:
                    return fn(*a, **k)
                finally:
                    depth[0] -= 1
                    if depth[0] == 0:
                        spent[name] += time.perf_counter() - t0
            return w

        for name in self._TIMED:
            setattr(self, name, timed(name, getattr(self, name)))
        t_all = time.perf_counter()
        try:
            return self._run()
        finally:
            for name in self._TIMED:
                self.__dict__.pop(name, None)
            if Log.level <= 10 and spent:
                rest = time.perf_counter() - t_all - sum(spent.values())
                Log.debug("Segmentation steps: " + ", ".join(f"{k.strip('_')} {v:.1f}s" for k, v in sorted(spent.items(), key=lambda kv: -kv[1]) if v >= 0.5) + f", other {rest:.1f}s")
            snap = getattr(self, "_snap", None)
            self._snap = None
            if snap is not None:
                try:
                    os.unlink(snap[1])
                except OSError:
                    pass

    def _run(self) -> List[Region]:
        topo = self.topo
        nF = topo.nF
        order = sorted(range(nF), key=lambda i: -topo.areas[i])
        tries = [0] * nF
        t_seed = time.perf_counter()
        pool = _seed_pool(self.threads, want=nF // 200) if nF >= 400 else None
        if pool is not None:
            found, tried = self._seed_loop_parallel(order, tries, pool)
        else:
            found, tried = self._seed_loop(order, tries)
        Log.debug(f"Seeds: {tried:,} tried in {time.perf_counter() - t_seed:.2f}s ({'1 process' if pool is None else f'{_POOL_N} processes'})")

        # ⚠️ STRAIGHTEN BEFORE MERGING. Two seeds on the same hole wall come
        # out as two CONES with semi-angle 0.03 and 0.35 degrees: it's the
        # same surface, but prims_equal sees them as different and doesn't
        # merge them, and the file ends up with two faces where the CAD has
        # one (measured on test4: a 13.7 mm2 cylinder split into two cones
        # of 10.4 and 2.4). Snapping to a cylinder BEFORE the comparison
        # makes them merge on their own.
        found = [(self._snap_cylinder(pp, rf), rf) for pp, rf in found]
        found = self._merge_cosurface(found, "after the seeds")
        found = self._merge_promote(found, "after the seeds")
        if self.only_cyl:
            # ⚠️ phase B converts only walls closed 360 degrees and concave:
            # the rest (outer fillets, arcs of slots, concave corner
            # roundings) would still go through relabel, the recovery and
            # the exact consensus - 260 s out of 1700 on a 108k-triangle part
            # - to be thrown away at the end. Half a turn is the margin for a
            # wall that closes only once the free facets are recovered.
            def _hole_like(p, rf):
                R = describe_region(p, topo, rf)
                return R.concave and R.coverage >= 0.5
            found = [(p, rf) for p, rf in found if _hole_like(p, rf)]

        found = self.relabel(found)
        regions = [describe_region(p, topo, rf) for p, rf in found]
        # ⚠️ facets each covering more than 30 degrees aren't a tessellation
        # of that surface: it's a random fit on 4 faces
        coarse = lambda R: R.prim.kind in (AXIAL, TORUS) and R.coverage > 0 and R.coverage * 360.0 / max(len(R.faces), 1) > 30.0
        frags = [R for R in regions if coarse(R)]
        regions = [R for R in regions if not coarse(R)]

        # ⚠️ fragments: a 5-facet "cylinder" covering 7 degrees, or a torus
        # with a major radius under 0.3 mm, isn't a real feature: it's a
        # random fit on noise, and converted it produces a curved chip
        # between smooth faces (the step artifacts). They stay tessellated.
        def _fragment(R):
            # ⚠️ a narrow but LONG band (60 facets over 10 degrees) is a
            # real fillet: the facet count matters as much as the coverage
            if R.prim.kind in (AXIAL, TORUS) and not R.closed_u and R.coverage * 360.0 < 15.0 and len(R.faces) < 12:
                return True
            if R.prim.kind == TORUS and (R.prim.r0 < 0.3 * R.prim.r1 or (len(R.faces) < 6 and R.coverage * 360.0 < 30.0)):
                return True
            if R.prim.kind == SPHERE and R.coverage < 0.005 and len(R.faces) < 10:
                return True
            # ⚠️ THE SPINDLE TORUS. With R < r the tube crosses the axis, and
            # STEP can't carry it as a TOROIDAL_SURFACE (it comes back as a
            # SURFACE_OF_REVOLUTION over a B-spline profile). It does exist -
            # a fillet bigger than the pin it rounds (test8: R0.43 r0.49,
            # vertices at 1.8e-5 against a tolerance of 6.6e-4) - but most of
            # the ones found were fits on a fillet zone's noise (test0: R1.32
            # r4.47 on 15 facets, R2.02 r5.11 on 8). What tells them apart
            # is the fit: a real surface exported by a CAD sits at a few
            # percent of the tolerance, the noise fits at 35-120%.
            if R.prim.kind == TORUS and R.prim.r0 < R.prim.r1 and not R.closed_u and R.rms > 0.25 * self.tol_fit:
                return True
            # ⚠️ WEAK FITS MUST HOLD ON AVERAGE. face_tol widens a coarse
            # facet's threshold to half its sag: that's for the WORST facets
            # of a well-determined surface, not for the whole region. A
            # 4-facet cylinder or a 3-degree cap with vertices on average
            # beyond the tolerance (rms 1.7e-3 against 8e-4, 4e-3 against
            # 1e-3: a o78 "sphere" on 12 facets, a o25.7 on 23) isn't the
            # surface, it's the one that happens to pass through those few
            # points - the random radii that clutter the model.
            if (len(R.faces) < 8 or (R.prim.kind == SPHERE and R.coverage < 0.02)) and R.rms > self.tol_fit:
                return True
            # ⚠️ AS MANY POINTS AS UNKNOWNS: THE RESIDUAL PROVES NOTHING. A
            # torus has 7 degrees of freedom; through the 6-7 distinct
            # vertices of 4 facets it passes "exactly" whatever they are
            # (test0: a spindle torus R2.93 r6.36 at rms 2.6e-16 on four
            # facets of a chamfer, left as a SURFACE_OF_REVOLUTION sliver
            # between the chamfer's B-spline and its plane). The fit can
            # only be judged with points to spare: torus 7 unknowns + 2,
            # the others with at least one more point than unknowns.
            if len(R.faces) < 12:
                nv = len(np.unique(np.round(np.vstack([topo.verts[i] for i in R.faces]), 9), axis=0))
                dof = {TORUS: 9, SPHERE: 5, AXIAL: 6 if abs(R.prim.slope) > 0 else 5}.get(R.prim.kind, 0)
                if nv <= dof:
                    return True
            return False

        frags += [R for R in regions if _fragment(R)]
        regions = [R for R in regions if not _fragment(R)]
        # ⚠️ RECOVERY MUST BE DONE ON THE FINAL MAP. Regions thrown out by
        # the filters (fragments, random fits) keep their facets occupied
        # up to here: recovering before the filters would mean finding
        # them still claimed by a region that then disappears, leaving
        # them unclaimed.
        found = self._absorb_free([(R.prim, list(R.faces)) for R in regions])
        found = self._wedged(found)
        found = self._reseed(found, lambda R: coarse(R) or _fragment(R))
        found = self._coaxial_bands(found)
        found = [(self._snap_cylinder(pp, rf), rf) for pp, rf in found]
        # ⚠️ AND IT MERGES AGAIN. The first pass looks at the regions AS
        # THEY COME OUT OF THE SEEDS: two pieces of the same wall separated
        # by a few unclaimed facets don't even touch, and pass unscathed.
        # Only after the unclaimed facets are recovered (_absorb_free) and
        # the second straightening to a cylinder do they become neighbors
        # and comparable. Measured on test4: the R=3 cylinder came out
        # split into two faces of 10.5 and 2.4 mm2 with three slivers in
        # between, and in the CAD it's ONE single face.
        found = self._merge_cosurface(found, "after recovery")
        found = self._merge_promote(found, "after recovery")
        found = self._absorb_regions(found)
        found = self._review_all(found)
        cons = self._consensus_all(found)
        changed = [k for k, (q, (pp, _)) in enumerate(zip(cons, found)) if q is not pp]
        found = [(q, rf) for q, (_, rf) in zip(cons, found)]
        found = self._absorb_exact(found, changed)
        found = [(self._snap_cone_angle(pp, rf), rf) for pp, rf in found]
        found = self._reclaim_chords(found)
        regions = [describe_region(pp, topo, rf) for pp, rf in found]
        regions = self._rolling_fillets(regions)
        regions = self._blend_patches(regions, frags)
        regions = self._tube_patches(regions)
        regions = self._extrusion_bands(regions)
        # ⚠️ AND ONE LAST CO-SURFACE MERGE: the extruded bands come last, and
        # a band on the same round as a region found by the seeds stayed a
        # face of its own (test4: a 5-strip o6 sliver next to the 54-facet
        # rest of the same round, one CAD face).
        analytic = [R for R in regions if R.prim.kind != FREE]
        merged = self._merge_cosurface([(R.prim, list(R.faces)) for R in analytic], "final")
        if len(merged) < len(analytic):
            same = {tuple(sorted(R.faces)): R for R in analytic}
            regions = [same.get(tuple(sorted(rf))) or describe_region(p, topo, rf) for p, rf in merged] + [R for R in regions if R.prim.kind == FREE]
        # (and the strips of a torus that only now stand side by side:
        # test17's rounded rim, 49 sides of OpenSCAD's, came out of the
        # recovery as 55 cylinders r 2.497 - a torus R19 r2.5 explains every
        # pair)
        analytic = [R for R in regions if R.prim.kind != FREE]
        merged = self._merge_promote([(R.prim, list(R.faces)) for R in analytic], "final")
        if len(merged) < len(analytic):
            same = {tuple(sorted(R.faces)): R for R in analytic}
            regions = [same.get(tuple(sorted(rf))) or describe_region(p, topo, rf) for p, rf in merged] + [R for R in regions if R.prim.kind == FREE]
        # ⚠️ A NOTCH IN A TANGENT BORDER. Where a free-form band runs into the
        # round it's tangent to (test4: the chamfer bands at the R3 corners),
        # the band's facets along the contact line are within a micron of the
        # round as well, and the round, grown first, took four of them at one
        # end: the band came out with a notch, its rail a zigzag of three short
        # segments 0.2 mm inside the CAD's band. A facet with more of its sides
        # on a neighbouring region than on its own (one of the two free-form,
        # neither planar),
        # every vertex on the neighbour's surface within tol_fit and its normal
        # the neighbour's, goes over to it - round after round, while both can
        # still be walked.
        owner_n = {i: k for k, R in enumerate(regions) for i in R.faces}
        fset_n = [set(R.faces) for R in regions]
        eng_n = types.SimpleNamespace(topo=topo)
        cos5 = math.cos(math.radians(5.0))
        changed_n = set()
        for _ in range(8):
            cand = defaultdict(set)
            for i, a in owner_n.items():
                nb = [owner_n.get(j) for j in topo.adj[i]]
                for b in set(nb) - {a, None}:
                    # (more sides on the neighbour than on its own region: a
                    # facet's fourth side often runs along a plane, no region)
                    if nb.count(b) < 2 or nb.count(b) <= nb.count(a):
                        continue
                    pa_, pb_ = regions[a].prim, regions[b].prim
                    # (a rolling-ball fillet's rails have their own trimming,
                    # against the ball: here test13 came out with 5 more edges)
                    if FREE not in (pa_.kind, pb_.kind) or PLANE in (pa_.kind, pb_.kind) or getattr(pa_, "ball", None) is not None or getattr(pb_, "ball", None) is not None:
                        continue
                    if float(np.abs(pb_.dist(topo.verts[i])).max()) > self.tol_fit:
                        continue
                    if abs(float(pb_.normal_at(topo.cents[i][None, :])[0] @ topo.norms[i])) < cos5:
                        continue
                    cand[(a, b)].add(i)
            moved = False
            for (a, b), G in cand.items():
                G = {i for i in G if owner_n[i] == a}
                fa_, fb_ = fset_n[a] - G, fset_n[b] | G
                if not G or len(fa_) < self.min_faces:
                    continue
                if Engine.region_loops(eng_n, sorted(fa_))[0] is None or Engine.region_loops(eng_n, sorted(fb_))[0] is None:
                    continue
                fset_n[a], fset_n[b] = fa_, fb_
                for i in G:
                    owner_n[i] = b
                changed_n |= {a, b}
                moved = True
            if not moved:
                break
        if changed_n:
            Log.debug(f"Tangent borders smoothed: {sum(len(fset_n[k] ^ set(regions[k].faces)) for k in changed_n) // 2} facets between {len(changed_n)} regions")
            for k in changed_n:
                R0 = regions[k]
                regions[k] = describe_region(R0.prim, topo, sorted(fset_n[k]))
                regions[k].fallback = R0.fallback
        # ⚠️ THE WIDE STRIP ON A ROUND. Where the tessellator crossed a round
        # with one wide strip, the growth took it for a real plane of the
        # part (big facets are walls) and it stayed a planar face beside its
        # cylinder (test10: 0.58 mm2, its four vertices 1e-5 from the CAD's
        # r2.9337, only the chord's sag inside). A loose facet joins the
        # curved region next to it when every vertex is on the surface, its
        # middle no further than tol_grow, its normal the surface's, and the
        # region's boundary can still be walked.
        owner_f = {i: k for k, R in enumerate(regions) for i in R.faces}
        eng_like = types.SimpleNamespace(topo=topo)
        cos10 = math.cos(math.radians(10.0))
        n_strip = 0
        med_a = float(np.median([topo.areas[i] for i in range(nF)])) if nF else 0.0
        # (a big facet is a real plane of the part, not a strip)
        loose_f = {i for i in range(nF) if i not in owner_f and len(topo.verts[i]) >= 3 and topo.areas[i] <= 20.0 * med_a}

        def on_chords(p, G, k):
            """every vertex of G on the surface, or off it no more than the
            strip's own chord (a T-vertex of the next tessellation along its
            long side: on test10 1.8e-3 inside the round, the strip's middle
            1.3-1.9e-3): on the chord's side, at most twice its sag; or off
            it on the edge with ANOTHER face, which the CAD itself only
            approximated (test10: 8.4e-4 off a 45-degree cone where it meets
            a cylinder that isn't coaxial - the exact consensus' rule)"""
            vid = sorted({a for i in G for e in topo.f_edges[i] for a in topo.e_verts[e]})
            V = topo.vpos[vid]
            d = p.dist(V)
            dc = p.dist(np.array([topo.cents[i] for i in G]))
            off = np.abs(d) > self.tol_fit
            if int((~off).sum()) < 2 or float(np.abs(d).max()) > self.tol_grow:
                return False
            if not off.any():
                return True
            sg = float(np.sign(np.mean(dc)))
            if bool(np.all(np.sign(d[off]) == sg) and float(np.abs(d[off]).max()) <= 2.0 * float(np.abs(dc).max()) + self.tol_fit):
                return True
            # (an approximated edge strays by a fraction of the tolerance,
            # not by tol_grow: test11's 1.7e-2 was another surface's vertex)
            if float(np.abs(d[off]).max()) > 2.0 * self.tol_fit:
                return False
            inside = set(regions[k].faces) | set(G)

            def foreign(f):
                return f not in inside and (owner_f.get(f, k) != k or (f not in owner_f and f not in loose_f))

            ok_ = all(any(foreign(f) for e in topo.v_edges[j] for f in topo.e_faces[e]) for j, o in zip(vid, off) if o)
            if ok_:
                Log.debug(f"  strip on the edge with another face: {len(G)} facets at {np.round(topo.cents[min(G)], 2)}, vertices off {float(np.abs(d[off]).max()):.1e}")
            return ok_

        # ⚠️ AND ON A ROLLING-BALL FILLET. At a corner of one of test13's
        # fillets (where it, the r1 piece and the r2 round meet) a 0.015 mm2
        # triangle of the CAD's fillet stayed a planar facet: the B-spline
        # holds two of its vertices and passes 2.5 microns from the third,
        # the corner itself (the CAD's fillet is that far off the true ball
        # there), and the ball no longer touches both walls, which stops the
        # fillet's own growth. Its middle sags 4.5 microns below the ball, as
        # any 0.2 mm chord of a r1 round does: on a fillet the middle may sag
        # as deep as the facet's longest side does on its ball.
        is_ball = lambda p: p.kind == FREE and getattr(p, "ball", None) is not None
        curved = sorted({owner_f[j] for i in loose_f for j in topo.adj[i] if j in owner_f and (regions[owner_f[j]].prim.kind not in (PLANE, FREE) or is_ball(regions[owner_f[j]].prim))})
        rims = {}  # the rows of a round kept from a wall (_rim_of_other)
        rim_k = []  # (the region that would have taken them, the group)
        wall_memo = {}

        def is_wall(k):
            # (a coarse polygon cylinder, as _close_walls has them: the rule
            # is for its chord band only - on a sphere at test17's top it
            # left a dozen facets of mesh)
            if k not in wall_memo:
                R_ = regions[k]
                p_ = R_.prim
                wall_memo[k] = bool(p_ is not None and p_.kind == AXIAL and abs(p_.slope) < 1e-9 and len(R_.faces) >= 50 and self._deep_chords(R_.faces, p_, ring=False))
            return wall_memo[k]
        for k in curved:
            p = regions[k].prim
            # the loose facets near the surface, a few rings out (a strip's
            # far end holds the chord's other end), then the connected groups
            # of them touching the region
            near, front = set(), {j for i in regions[k].faces for j in topo.adj[i] if j in loose_f}
            for _ in range(6):
                ok_ = set()
                for i in front - near:
                    c_i = topo.cents[i][None, :]
                    lim_c = self.tol_grow
                    if is_ball(p):
                        side = float(np.linalg.norm(topo.verts[i] - np.roll(topo.verts[i], -1, axis=0), axis=1).max())
                        lim_c = max(lim_c, side**2 / (8.0 * p.ball.rho))
                    if abs(float(p.dist(c_i)[0])) > lim_c or float(np.abs(p.dist(topo.verts[i])).max()) > self.tol_grow:
                        continue
                    if abs(float(p.normal_at(c_i)[0] @ topo.norms[i])) < cos10:
                        continue
                    ok_.add(i)
                near |= ok_
                front = {j for i in ok_ for j in topo.adj[i] if j in loose_f and j not in near}
            kset = set(regions[k].faces)
            for G in _face_groups(near - set(owner_f), topo.adj):
                if len(G) > 20 or not any(j in kset for i in G for j in topo.adj[i]):
                    continue
                # (on a fillet only an island, every facet around it already in
                # a region, as test13's triangle is: on test14 the groups ran
                # into the mesh left loose around them, the fillets came out
                # with boundaries the engine refused, and the little that did
                # change sent the next Phase C down another road - 6 faces
                # invalid once read back instead of 2)
                if is_ball(p) and any(j not in owner_f for i in G for j in topo.adj[i] if j not in G):
                    continue
                if not on_chords(p, G, k):
                    continue
                q_ = self._rim_of_other(G, k, regions, owner_f) if is_wall(k) else None
                if q_ is not None:
                    rims.setdefault(q_, set()).update(G)
                    rim_k.append((k, G))
                    continue
                new = sorted(kset | set(G))
                if Engine.region_loops(eng_like, new)[0] is None:
                    continue
                bare = regions[k].bare if regions[k].bare is not None else regions[k]
                regions[k] = describe_region(p, topo, new)
                # (on test14 two big fillets, 658 and 189 facets, came out of
                # this with a boundary the engine then refused - 1.4 mm of
                # polygonal edge - and stayed mesh: they keep what they were)
                if is_ball(p):
                    regions[k].bare = bare
                kset = set(new)
                for i in G:
                    owner_f[i] = k
                n_strip += len(G)
        n_rim, back = self._rims_to_rounds(rims, regions, owner_f)
        n_strip += n_rim
        for k, G in rim_k:
            G = [i for i in G if i in back and i not in owner_f]
            if not G:
                continue
            new = sorted(set(regions[k].faces) | set(G))
            if Engine.region_loops(eng_like, new)[0] is None:
                continue
            bare = regions[k].bare if regions[k].bare is not None else regions[k]
            p = regions[k].prim
            regions[k] = describe_region(p, topo, new)
            if is_ball(p):
                regions[k].bare = bare
            for i in G:
                owner_f[i] = k
            n_strip += len(G)
        if n_strip:
            Log.debug(f"Wide strips on curved regions: {n_strip} loose facets taken in")
        regions = self._helical_bands(regions)
        regions = self._merge_free(regions)
        regions = self._fill_late(regions)
        regions = self._close_walls(regions)
        # ⚠️ A FILLED CORNER IS STILL PART OF THE ROUND NEXT TO IT. The loose
        # facets a window bottom's B-spline didn't get (a wedge at the
        # slot's corner, the row where the side round hands over, the rim
        # near the wall) came out of the late fill as patches of 7-20 facets
        # each, six on one test17 bottom: they get the merges once more, each
        # with the patches next to it - after the walls have taken their fans
        # back (merged first, two fan pieces and a rim piece made one patch
        # the wall could no longer take whole).
        # ⚠️ AND THE SMALL PIECES THE FIRST MERGES LEFT. A merge is tried
        # against the patch as it is at that moment: a 23-facet strip along a
        # test17 window bottom's slot edge failed against the half-bottom it
        # met first and fits the whole bottom (44x23 poles). So the small
        # pieces (40 facets at most, free-form or a quadric off its facets -
        # an exact one stays, unless it's a sphere or torus one facet wide:
        # _merge_free) and what the walls
        # cut (_close_walls) get their turn too.
        late = {id(R) for R in getattr(self, "_late_fills", []) + getattr(self, "_walls_cut", [])}
        only = {k for k, R in enumerate(regions) if id(R) in late or (len(R.faces) <= 40 and (R.prim.kind == FREE or (R.prim.kind in (AXIAL, TORUS, SPHERE) and (R.rms > _exact_lim(R, self.tol_fit) or (R.prim.kind != AXIAL and self._one_wide(R.faces))))))}
        if only:
            regions = self._merge_free(regions, only=only)
        regions = self._small_rounds(regions)
        regions = self._rim_bands(regions)
        regions = self._close_free(regions)
        regions = self._adopt_crumbs(regions)
        n_before = sum(len(R.faces) <= CRUMB_TRIS for R in regions)
        regions = self._settle_notches(regions)
        # (and once more for the regions the notches left a crumb: test17's
        # rim strip, 12 facets on the torus once two went over to it)
        if sum(len(R.faces) <= CRUMB_TRIS for R in regions) != n_before:
            regions = self._adopt_crumbs(regions)
        regions.sort(key=lambda R: -sum(topo.areas[i] for i in R.faces))
        Log.info(f"Seeds tried {tried:,} · curved regions found {len(regions)} · facets involved {sum(len(R.faces) for R in regions):,} / {nF:,}")
        return regions

    def _adopt_crumbs(self, regions):
        """
        ⚠️ A CRUMB ON ITS NEIGHBOUR'S SURFACE IS ITS NEIGHBOUR'S. What every
        pass above left: needle facets no region took (their normals are
        noise, and growth reads normals), and regions of a few facets on a
        surface of their own - test17 came out with 27 faces under 1 mm2,
        single-triangle planes and an r 2.497 island inside a socket's
        B-spline, every vertex on the neighbour's surface within 1e-3. A
        group of CRUMB_TRIS facets at most goes to the analytic neighbour
        whose surface holds every vertex within face_tol, with its boundary
        still walkable. ⚠️ A FREE-FORM HOST ONLY WHERE NO OTHER FREE PATCH
        TOUCHES THE GROUP: one facet more on a test12_foro B-spline, taken
        from between two patches, made the next one fail (230 -> 241
        faces). With the group wedged between a free patch and analytic
        faces only, the patch's own surface decides: test17's r 2.497
        island in a socket's B-spline, and the two triangles and the r 1.75
        torus sliver at a rod's elbow, all had no other host.
        ⚠️ AND A COARSE WALL'S CHORDS ARE ITS OWN. Beside the elbows of
        test17's arches two triangles of the 47-gon wall (r 21.5) stayed
        loose: two corners on the circle, the third 0.042 inside, as deep
        as the wall's own facets go (0.047) - far past face_tol, and two
        mesh triangles in the output. On a wall (_close_walls' kind: a
        cylinder of 50 facets or more) a facet with two corners on the
        surface, none outside it nor deeper than the wall's own, and its
        normal within 20 degrees of the wall's, is the wall's.
        ⚠️ NOR A GROUP WITH NO VERTEX INSIDE: on a coarse mesh a
        true small face has all its vertices on its border, so on its
        neighbour's surface too (contours' p06 crossed holes) - its middles
        must stand off no further than the host's own facets' do.
        ⚠️ AN ISLAND CAN BE LARGER THAN A CRUMB. On test18 an r 3.2 cylinder
        of 17 facets stood in the middle of a 1,226-facet B-spline that held
        it to 6e-5, on test17 a 13-facet patch lay on an exact torus to
        1.5e-6. A region of up to 40 facets (the small pieces of _run) that
        is not exact itself goes too, held to tol_fit flat, not to the
        wider face_tol, by a surface its own facets are chords of
        (_settle_notches).
        """
        topo = self.topo
        cap = self._chords_cap(regions)
        owner = {i: k for k, R in enumerate(regions) for i in R.faces}
        fset = [set(R.faces) for R in regions]
        eng_like = types.SimpleNamespace(topo=topo)
        is_ball = lambda p: getattr(p, "ball", None) is not None
        sag = {}
        def host_sag(b):
            if b not in sag:
                C = np.array([topo.cents[i] for i in fset[b]])
                sag[b] = float(np.abs(regions[b].prim.dist(C)).max())
            return sag[b]
        walk_memo = {}
        def walk0(b):
            if b not in walk_memo:
                walk_memo[b] = Engine.region_loops(eng_like, sorted(fset[b]))[0] is not None
            return walk_memo[b]
        deep = {}
        def wall_chords(b, G):
            pb = regions[b].prim
            if pb.kind != AXIAL or abs(pb.slope) >= 1e-9 or len(fset[b]) < 50:
                return False
            if b not in deep:
                deep[b] = max([-float(pb.dist(topo.verts[j]).min()) for j in fset[b] if len(topo.verts[j]) >= 3] + [0.0])
            cos20 = math.cos(math.radians(20.0))
            for i in G:
                d = pb.dist(topo.verts[i])
                if float(d.max()) > self.tol_fit or float(d.min()) < -(deep[b] + self.tol_fit) or int((np.abs(d) <= self.tol_fit).sum()) < 2:
                    return False
                if abs(float(pb.normal_at(topo.cents[i][None, :])[0] @ topo.norms[i])) < cos20:
                    return False
            return True
        groups = []
        loose = {i for i in range(topo.nF) if i not in owner and len(topo.verts[i]) >= 3}
        seen = set()
        for i0 in sorted(loose):
            if i0 in seen:
                continue
            G, todo = [], [i0]
            seen.add(i0)
            while todo:
                i = todo.pop()
                G.append(i)
                for j in topo.adj[i]:
                    if j in loose and j not in seen:
                        seen.add(j)
                        todo.append(j)
            if len(G) <= CRUMB_TRIS:
                groups.append((None, G))
        groups += [(k, sorted(fset[k])) for k, R in enumerate(regions) if not is_ball(R.prim) and (
            len(fset[k]) <= CRUMB_TRIS or (len(fset[k]) <= 40 and (R.prim.kind == FREE or R.rms > _exact_lim(R, self.tol_fit))))]
        groups.sort(key=lambda g: sum(topo.areas[i] for i in g[1]))
        alive = [True] * len(regions)
        changed = set()
        n = 0
        for src, G in groups:
            if src is not None and (not alive[src] or set(G) != fset[src]):
                continue
            cnt = defaultdict(int)
            for i in G:
                for j in topo.adj[i]:
                    b = owner.get(j)
                    if b is not None and b != src and alive[b]:
                        cnt[b] += 1
            for b in sorted(cnt, key=lambda b: (-cnt[b], -len(fset[b]))):
                pb = regions[b].prim
                if pb is None or len(fset[b]) < 3 * len(G) or (len(G) > CRUMB_TRIS and regions[b].sag > cap):
                    continue
                if pb.kind == FREE and any(c != b and regions[c].prim is not None and regions[c].prim.kind == FREE for c in cnt):
                    continue
                try:
                    if not wall_chords(b, G):
                        if any(float(np.abs(pb.dist(topo.verts[i])).max()) > (self.face_tol(pb, i) if len(G) <= CRUMB_TRIS else self.tol_fit) for i in G):
                            continue
                        if float(np.abs(pb.dist(np.array([topo.cents[i] for i in G]))).max()) > 1.5 * host_sag(b) + self.tol_fit:
                            continue
                except Exception:
                    continue
                U = fset[b] | set(G)
                # (walkable after if it was before: test17's wall, windows
                # and all, was not, and kept its loose chords off)
                if Engine.region_loops(eng_like, sorted(U))[0] is None and walk0(b):
                    continue
                fset[b] = U
                sag.pop(b, None)
                for i in G:
                    owner[i] = b
                if src is not None:
                    alive[src] = False
                    fset[src] = set()
                changed.add(b)
                n += 1
                break
        if not n:
            return regions
        Log.debug(f"Crumbs adopted by the neighbour whose surface holds them: {n}")
        out = []
        for k, R0 in enumerate(regions):
            if not alive[k]:
                continue
            if k in changed:
                R = describe_region(R0.prim, topo, sorted(fset[k]))
                R.fallback = R0.fallback
                out.append(R)
            else:
                out.append(R0)
        return out

    def _chords_cap(self, regions) -> float:
        """How far below its surface a region's facets may sag and still be its chords (inf with nothing to measure it on)."""
        ms = MESH_SAG if MESH_SAG is not None else _measure_mesh_sag(regions, self.tol_fit)
        return math.inf if ms is None else 2.0 * ms + 2.0 * self.tol_fit

    def _settle_notches(self, regions, rounds: int = 3):
        """
        ⚠️ A FACET WEDGED INTO ITS NEIGHBOUR IS A NOTCH IN BOTH FACES. Where a
        rod meets its elbow on test17 one facet of the elbow stood between
        two of the rod's, or one of the rod's between two of the elbow's:
        the edge came back around it, a step in an otherwise straight
        boundary. A facet with at least two neighbours in one other region,
        and more there than in its own - or half its outline along it, more
        than along its own (a quad of the coarse mesh, two long sides and
        two short, is wedged by its long ones whatever the count says) -
        goes to that region when its
        surface holds it as _adopt_crumbs asks (vertices within face_tol,
        middle no further off than the host's own facets' are) or, wedged
        as it is, no point of it (corners, sides' middles, middle) stands
        further off than the host's own facets' worst point: the face gets
        no worse than it was. On test17 the elbow facet stuck into a rod's
        r 1.5 cylinder had a corner 5.9e-3 off, past its face_tol (3.3e-3),
        with the rod's own facets' middles up to 1.1e-2 off. Both regions
        still walkable. It has at most one neighbour left in its
        own region, so that one stays connected. Free-form hosts as in
        _adopt_crumbs: not with another free patch on the facet.
        ⚠️ AND A BUMP OF TWO TO FOUR FACETS IS A NOTCH TOO. Between test17's
        arch legs and their elbows, two B-splines, the leg's border ran along
        the mesh's ring and then dropped a row for three facets, none of
        them wedged on its own: the edge came out with a rounded step. A
        group of up to four connected facets along the border goes over
        when the border between the two regions gets shorter by a tenth of
        what the group shares with the other side (the step there: four
        facets, 0.72 mm shared, 0.13 shorter), under the same surface
        test.
        ⚠️ AN EXACT REGION KEEPS ITS FACETS. On test15 the strips of the exact
        r 5.35 cylinders went over one after the other to the tori and the
        B-splines next to them, which held them within their own worst
        point and a hundred times worse than the cylinder: three cylinders
        gone, one of them the region the mesh's chord sag is measured on,
        and with the cap down from 4.7e-3 to 3.8e-3 a 5,731-facet patch was
        refused (154 -> 584 faces). A facet leaves an exact region only for
        a surface that holds it as exactly.
        ⚠️ AND A BUMP GOES WHERE IT IS HELD. Each group handed over makes the
        next row a bump: 26 facets of a test15 r 2.14 cylinder went that way
        to the r 2.14 one beside it, 7e-4 off their own and 9e-3 off the
        other, and came out as 13 planes of mesh. So the other surface must
        hold the group within twice what its own does, or the border it
        shares get shorter by half. Not that second way for a free piece of
        40 facets at most, which the passes to come take whole or not at
        all: a 13-facet one at a test17 elbow got two facets and gave four,
        and stayed three slivers where it used to end up in the elbow.
        ⚠️ A SURFACE ITS OWN FACETS AREN'T CHORDS OF TAKES NO PART. test18's
        r 16.28 sphere through the two rings of an r 16 cylinder's band stands
        0.28 off its strips: with that for a worst point it took 32 facets
        from around it, 2.6e-2 off, Engine.convert no longer found the
        cylinder in it and 200 strips stayed mesh (343 -> 532 faces).
        """
        topo = self.topo
        cap = self._chords_cap(regions)
        # (a thread's flanks and turns keep their facets: their borders are
        # the helix's, and on test17 moving them left seven planes of mesh)
        owner = {i: k for k, R in enumerate(regions) for i in R.faces
                 if R.prim is not None and R.sag <= cap and getattr(R.prim, "chord_ok", None) is None and getattr(R.prim, "helix", None) is None}
        fset = [set(R.faces) for R in regions]
        eng_like = types.SimpleNamespace(topo=topo)
        sag = {}
        def host_sag(b):
            if b not in sag:
                C = np.array([topo.cents[i] for i in fset[b]])
                sag[b] = float(np.abs(regions[b].prim.dist(C)).max())
            return sag[b]
        def pts(i):
            V = topo.verts[i]
            return np.vstack((V, (V + np.roll(V, -1, axis=0)) * 0.5, topo.cents[i][None, :]))
        walk_memo = {}
        def walk0(b):
            # (walkable after if it was before, as in _adopt_crumbs; the
            # regions as they came in)
            if b not in walk_memo:
                walk_memo[b] = Engine.region_loops(eng_like, sorted(regions[b].faces))[0] is not None
            return walk_memo[b]
        worst = {}
        def host_worst(b):
            if b not in worst:
                pb = regions[b].prim
                worst[b] = max(float(np.abs(pb.dist(pts(j))).max()) for j in fset[b])
            return worst[b]
        exact_memo = {}
        def keeps(a, b, G):
            if a not in exact_memo:
                Ra = regions[a]
                lim = _exact_lim(Ra, self.tol_fit)
                exact_memo[a] = lim if Ra.prim.kind != FREE and Ra.rms <= lim else None
            lim = exact_memo[a]
            return lim is not None and any(float(np.abs(regions[b].prim.dist(topo.verts[i])).max()) > lim for i in G)
        changed = set()
        n = 0
        for _ in range(rounds):
            moved = 0
            for i in sorted(owner):
                a = owner[i]
                if len(fset[a]) <= CRUMB_TRIS or len(topo.verts[i]) < 3:
                    continue
                cnt = Counter(owner.get(j, -1) for j in topo.adj[i])
                own_n = cnt.pop(a, 0)
                Ls, per = defaultdict(float), 0.0
                for k in topo.f_edges[i]:
                    u, w = topo.e_verts[k]
                    L = float(np.linalg.norm(topo.vpos[u] - topo.vpos[w]))
                    per += L
                    for j in topo.e_faces[k]:
                        if j != i:
                            Ls[owner.get(j, -1)] += L
                La = Ls.get(a, 0.0)
                for b, m in sorted(cnt.items(), key=lambda t: -t[1]):
                    if b < 0 or not ((m >= 2 and m > own_n) or (Ls[b] >= 0.5 * per and Ls[b] > La)):
                        continue
                    pb = regions[b].prim
                    if pb is None or getattr(pb, "ball", None) is not None:
                        continue
                    if pb.kind == FREE and any(c not in (a, b) and c >= 0 and regions[c].prim is not None and regions[c].prim.kind == FREE for c in cnt):
                        continue
                    try:
                        held = (float(np.abs(pb.dist(topo.verts[i])).max()) <= self.face_tol(pb, i)
                                and float(abs(pb.dist(topo.cents[i][None, :])[0])) <= 1.5 * host_sag(b) + self.tol_fit)
                        if not held and float(np.abs(pb.dist(pts(i))).max()) > host_worst(b):
                            continue
                        if keeps(a, b, (i,)):
                            continue
                    except Exception:
                        continue
                    Ua, Ub = fset[a] - {i}, fset[b] | {i}
                    if (Engine.region_loops(eng_like, sorted(Ub))[0] is None and walk0(b)) or (Engine.region_loops(eng_like, sorted(Ua))[0] is None and walk0(a)):
                        continue
                    fset[a], fset[b] = Ua, Ub
                    owner[i] = b
                    sag.pop(b, None)
                    sag.pop(a, None)
                    worst.pop(a, None)
                    changed |= {a, b}
                    moved += 1
                    break
            n += moved
            if not moved:
                break
        elen = {}
        def el(k):
            if k not in elen:
                u, w = topo.e_verts[k]
                elen[k] = float(np.linalg.norm(topo.vpos[u] - topo.vpos[w]))
            return elen[k]
        def shares(G, a, b):
            Lb = La = 0.0
            for i in G:
                for k in topo.f_edges[i]:
                    for j in topo.e_faces[k]:
                        if j == i or j in G:
                            continue
                        o = owner.get(j, -1)
                        if o == b:
                            Lb += el(k)
                        elif o == a:
                            La += el(k)
            return Lb, La
        n_g = 0
        for _ in range(rounds):
            moved = 0
            pairs = defaultdict(set)
            for i in sorted(owner):
                a = owner[i]
                for j in topo.adj[i]:
                    b = owner.get(j, -1)
                    if b >= 0 and b != a:
                        pairs[(a, b)].add(i)
            for (a, b), Sab in sorted(pairs.items()):
                if len(fset[a]) <= CRUMB_TRIS or len(fset[b]) <= CRUMB_TRIS:
                    continue
                pb = regions[b].prim
                if pb is None or getattr(pb, "ball", None) is not None or getattr(regions[a].prim, "ball", None) is not None:
                    continue
                band = set(Sab) | {j for i in Sab for j in topo.adj[i] if owner.get(j) == a and len(topo.verts[j]) >= 3}
                tried = set()
                for i0 in sorted(Sab):
                    if owner.get(i0) != a:
                        continue
                    # (every connected group of up to 4 facets of the band holding i0)
                    best, stack = None, [frozenset((i0,))]
                    while stack:
                        G = stack.pop()
                        if G in tried:
                            continue
                        tried.add(G)
                        if len(G) >= 2:
                            Lb, La = shares(G, a, b)
                            if Lb - La > 0.1 * Lb and (best is None or (Lb - La, -len(G)) > (best[0], -len(best[1]))):
                                best = (Lb - La, set(G))
                        if len(G) < 4:
                            for i in G:
                                for j in topo.adj[i]:
                                    if j in band and j not in G and owner.get(j) == a:
                                        stack.append(G | {j})
                    if best is None:
                        continue
                    G = best[1]
                    if any(owner.get(i) != a for i in G):
                        continue
                    try:
                        V = np.vstack([topo.verts[i] for i in G])
                        off_a, off_b = (float(np.abs(regions[k_].prim.dist(V)).max()) for k_ in (a, b))
                    except Exception:
                        continue
                    if off_b > max(2.0 * off_a, 0.1 * self.tol_fit) and (
                            best[0] < 0.5 * shares(G, a, b)[0] or any(regions[k_].prim.kind == FREE and len(regions[k_].faces) <= 40 for k_ in (a, b))):
                        continue
                    if pb.kind == FREE and any(regions[owner[q]].prim is not None and regions[owner[q]].prim.kind == FREE
                                               for i in G for q in topo.adj[i] if owner.get(q, -1) not in (a, b, -1)):
                        continue
                    try:
                        if any(float(np.abs(pb.dist(pts(i))).max()) > host_worst(b) for i in G) or keeps(a, b, G):
                            continue
                    except Exception:
                        continue
                    Ua, Ub = fset[a] - G, fset[b] | G
                    if (Engine.region_loops(eng_like, sorted(Ub))[0] is None and walk0(b)) or (Engine.region_loops(eng_like, sorted(Ua))[0] is None and walk0(a)):
                        continue
                    fset[a], fset[b] = Ua, Ub
                    for i in G:
                        owner[i] = b
                    for k_ in (a, b):
                        sag.pop(k_, None)
                        worst.pop(k_, None)
                    changed |= {a, b}
                    moved += len(G)
            n_g += moved
            if not moved:
                break
        n += n_g
        if not n:
            return regions
        Log.debug(f"Notch facets handed to the region they stick into: {n} ({n_g} in small bumps)")
        out = []
        for k, R0 in enumerate(regions):
            if k in changed:
                R = describe_region(R0.prim, topo, sorted(fset[k]))
                R.fallback = R0.fallback
                out.append(R)
            else:
                out.append(R0)
        return out
    def _face_scale(self, i) -> float:
        """Face extent: median distance BETWEEN ALL its vertices.
        ⚠️ NOT the side lengths: a large planar face with a finely
        segmented outline (a plate's shaped edge) would have sides as
        short as a facet's and would look just as fine."""
        V = self.topo.verts[i]
        if V.shape[0] < 2:
            return 1e-12
        if V.shape[0] > 64:
            V = V[np.linspace(0, V.shape[0] - 1, 64).astype(int)]
        d = np.linalg.norm(V[:, None, :] - V[None, :, :], axis=2)
        d = d[d > 0]
        return float(np.median(d)) if d.size else 1e-12

    @staticmethod
    def _bridges(nF: int, adj):
        """
        BRIDGE edges of the facet graph (Tarjan, iterative).
        ⚠️ THESE ARE NEEDED BECAUSE THE TEXTURE SIGNAL IS ALREADY NEARLY
        PERFECT. Measured on test4 against the real CAD file: the rule
        "dihedral > 30 or texture > 1.5" finds 1,285 of the CAD's 1,323
        edges with 18 false positives out of 7,200. The ones that escape
        all have a SINGLE mesh edge: they're corner contacts, where two CAD
        faces touch almost at a point. Geometrically invisible (dihedral
        1-3 degrees, same texture), but topologically obvious: they're
        bridges, and without cutting them, twenty CAD faces ended up in a
        single section. Cutting them, the sections spanning more than one
        original face drop from 7 to 3.
        """
        disc = [-1] * nF
        low = [0] * nF
        out = set()
        timer = 0
        for s0 in range(nF):
            if disc[s0] >= 0:
                continue
            disc[s0] = low[s0] = timer
            timer += 1
            stack = [(s0, -1, iter(adj[s0]))]
            while stack:
                u, par, it = stack[-1]
                avanti = False
                for v in it:
                    if v == par:
                        continue
                    if disc[v] < 0:
                        disc[v] = low[v] = timer
                        timer += 1
                        stack.append((v, u, iter(adj[v])))
                        avanti = True
                        break
                    low[u] = min(low[u], disc[v])
                if not avanti:
                    stack.pop()
                    if stack:
                        q = stack[-1][0]
                        low[q] = min(low[q], low[u])
                        if low[u] > disc[q]:
                            out.add((min(q, u), max(q, u)))
        return out

    def sections(self, ang_cut: float = 30.0, size_cut: float = 1.5):
        """
        The original CAD's FACES, cut out from the mesh.

        ⚠️ THE TESSELLATOR WORKS ONE FACE AT A TIME, and the mesh remembers
        it: inside a face the texture is uniform, across a CAD edge it
        changes abruptly. Cuts are made where there's a sharp edge (large
        dihedral) or where the texture changes, and what's left are the
        starting part's faces. Measured on test4 against the real CAD
        file: the sections cut out EXACTLY the countersink's cone (26.99
        mm2), the cylinders (105.52, 60.31) and - what matters here - the
        free-form surfaces (5.21 and 5.21) that the quadric fit was
        covering with five spheres and a torus.
        """
        topo = self.topo
        nF = topo.nF
        N = np.array([topo.norms[i] for i in range(nF)])
        siz = np.array([self._face_scale(i) for i in range(nF)])
        cang = math.cos(math.radians(ang_cut))
        adj = [[] for _ in range(nF)]
        for i in range(nF):
            for j in topo.adj[i]:
                if float(N[i] @ N[j]) < cang:
                    continue
                if abs(math.log2(max(siz[i], 1e-12) / max(siz[j], 1e-12))) > size_cut:
                    continue
                adj[i].append(j)
        br = self._bridges(nF, adj)
        if br:
            adj = [[j for j in adj[i] if (min(i, j), max(i, j)) not in br] for i in range(nF)]
        lab = np.full(nF, -1)
        nc = 0
        for s0 in range(nF):
            if lab[s0] >= 0:
                continue
            lab[s0] = nc
            stack = [s0]
            while stack:
                x = stack.pop()
                for y in adj[x]:
                    if lab[y] < 0:
                        lab[y] = nc
                        stack.append(y)
            nc += 1
        return lab, nc

    def _width_split(self, m) -> list:
        """
        The facets of a section, cut where their width jumps (see sections:
        a tessellator that follows the faces' parameter lines leaves a round
        between two lofted faces as a band of slivers as long as the faces'
        own triangles and many times narrower - same size, different width,
        and the section-maker can't tell). Width = twice the area over the
        facet's longest extent; cut where it jumps past threefold between
        facets not quite coplanar (0.2 degrees). Pieces as index arrays,
        biggest first; [] if nothing is cut.
        """
        topo = self.topo
        mset = set(int(i) for i in m)
        wid = {}
        for i in mset:
            V = topo.verts[i]
            if len(V) >= 3:
                ext = float(np.max(np.linalg.norm(V[:, None, :] - V[None, :, :], axis=2)))
                wid[i] = 2.0 * float(topo.areas[i]) / max(ext, 1e-12)
            else:
                wid[i] = 0.0
        cflat = math.cos(math.radians(0.2))
        adj = {i: [] for i in mset}
        for i in mset:
            for j in topo.adj[i]:
                if j not in mset or j <= i:
                    continue
                if float(topo.norms[i] @ topo.norms[j]) < cflat and abs(math.log2(max(wid[i], 1e-12) / max(wid[j], 1e-12))) > 1.5:
                    continue
                adj[i].append(j)
                adj[j].append(i)
        out, seen = [], set()
        for s0 in sorted(mset):
            if s0 in seen:
                continue
            comp, st = [s0], [s0]
            seen.add(s0)
            while st:
                x = st.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y)
                        comp.append(y)
                        st.append(y)
            out.append(np.array(sorted(comp)))
        if len(out) < 2:
            return []
        out.sort(key=lambda x: (-len(x), int(x[0])))
        return out

    def _snap_cylinder(self, p, rf):
        """
        ⚠️ THE CONE THAT'S REALLY A CYLINDER. The axial fit has one more
        degree of freedom than the cylinder and always uses it: on a hole
        wall it comes out as a cone with a 0.02-degree semi-angle, i.e. a
        cylinder with a half-micron taper over the whole face.
        Geometrically it's the same surface, but in the STEP file it's a
        CONICAL_SURFACE where the CAD had a CYLINDRICAL_SURFACE, and anyone
        who opens the model notices. The cylinder is tried: if it explains
        the facets as well as the cone, it wins. (on test4: six cones out
        of nine turn back into cylinders, and the three that remain are
        the part's three real ones, all at 45 degrees)
        """
        if p is None or p.kind != AXIAL or abs(p.slope) < 1e-12:
            return p
        try:
            if abs(p.slope) > 0.05:
                return p  # real taper (>2.9 degrees)
            P = np.vstack([self.topo.verts[i] for i in rf])
            t = (P - p.center) @ p.axis
            rad = P - p.center - np.outer(t, p.axis)
            c = Prim(AXIAL, p.center.copy(), p.axis.copy(), float(np.linalg.norm(rad, axis=1).mean()), 0.0)
            q = lm_refine(c, P) or c
            if abs(q.slope) > 1e-12:
                q = Prim(AXIAL, q.center, q.axis, q.r0, 0.0)
            if all(self.within(q, i) for i in rf):
                return q
            # ⚠️ OR: THE CYLINDER DOESN'T EXPLAIN IT WORSE THAN THE CONE.
            # After a merge, the union's refit comes out conical almost
            # every time (the axial fit has one more degree of freedom and
            # uses it): a 0.04-degree semi-angle is a cylinder, but its
            # vertices sit just past face_tol and the snap wouldn't fire,
            # leaving a CONICAL_SURFACE in the file where the CAD has a
            # CYLINDRICAL_SURFACE.
            d_cono = float(np.abs(p.dist(P)).max())
            d_cil = float(np.abs(q.dist(P)).max())
            if d_cil <= max(1.05 * d_cono, self.tol_fit):
                return q
        except Exception:
            pass
        return p

    def _coaxial_bands(self, found):
        """
        ⚠️ THE CHAMFER TOO SMALL TO FIT, WHOSE AXIS IS KNOWN ANYWAY.
        A 0.2-0.5 mm2 chamfer on the rim of a boss is tessellated with 3 to
        6 facets: 4-7 distinct vertices for a free cone's 6 unknowns. The
        seeds can't get it (the DOF filter rightly throws such fits away),
        and it stays as a fan of flat triangles between two exact faces
        (test10: four chamfers, 1.5 mm2 of mesh).
        But in a CAD part that chamfer is not a free cone: it's COAXIAL
        with the cylinder or cone it runs along, already found. With the
        axis fixed the cone has two unknowns (radius and taper), and 4+
        exact vertices determine it with points to spare: on an exact mesh
        they sit at 1e-6, a wrong guess at tenths of a millimeter. Groups
        of unclaimed facets are tried against the axis of every axial
        region they touch; the facets that don't fit are peeled off one at
        a time (the worst first) and whatever is left must still be one
        connected band.
        """
        if self.only_cyl or not self.allow_cone:
            return found
        topo = self.topo
        owner = {}
        for k, (_, rf) in enumerate(found):
            for i in rf:
                owner[i] = k
        loose = [i for i in range(topo.nF) if i not in owner and 3 <= len(topo.verts[i]) <= 6 and topo.planar[i]]
        if not loose:
            return found
        lset = set(loose)
        cos_smooth = math.cos(math.radians(30.0))
        par = {i: i for i in loose}

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        for i in loose:
            for j in topo.adj[i]:
                if j in lset and abs(float(topo.norms[i] @ topo.norms[j])) >= cos_smooth:
                    a, b = find(i), find(j)
                    if a != b:
                        par[a] = b
        comps = defaultdict(list)
        for i in loose:
            comps[find(i)].append(i)

        def fit_on(p, g):
            P = np.unique(np.round(np.vstack([topo.verts[i] for i in g]), 9), axis=0)
            if len(P) < 4:
                return None
            a = p.axis / np.linalg.norm(p.axis)
            t = (P - p.center) @ a
            rho = np.linalg.norm(P - p.center - np.outer(t, a), axis=1)
            if float(t.max() - t.min()) < 1e-3 * max(float(rho.mean()), 1e-9):
                return None  # a flat ring around the axis: that's a plane
            A = np.c_[np.ones_like(t), t]
            r0, s = np.linalg.lstsq(A, rho, rcond=None)[0]
            if not (np.isfinite(r0) and np.isfinite(s)) or abs(s) > LM_MAX_SLOPE:
                return None
            if float((r0 + s * t).min()) <= 1e-6:
                return None
            # origin at the band's middle: the reference radius must be the
            # band's own, not the one at the neighbor's origin (which can be
            # past the apex, and a negative radius is a ConstructionError)
            tm = 0.5 * float(t.min() + t.max())
            q = Prim(AXIAL, p.center + tm * a, a.copy(), float(r0 + s * tm), 0.0 if abs(s) < 1e-9 else float(s))
            q.rms = float(np.sqrt(np.mean(q.dist(P) ** 2)))
            return q

        # ⚠️ ONLY WHERE THE MESH IS EXACT. Two unknowns through four or five
        # points always fit somewhere near a tenth of the tolerance; what
        # makes the coaxial cone THE surface is that its vertices land on
        # it to a float's precision. On test0, without this, a 3-facet
        # "cone" at rms 2.4e-4 was carved out of a real chamfer.
        vmax = max((float(np.abs(topo.verts[i]).max()) for i in loose), default=1.0)
        lim = min(0.1 * self.tol_fit, max(1e-6, 64.0 * 2.0**-24 * vmax))
        new = []
        for g in comps.values():
            if len(g) > 60:
                continue
            axes = {owner[j] for i in g for j in topo.adj[i] if j in owner and found[owner[j]][0] is not None and found[owner[j]][0].kind == AXIAL}
            best = None
            for k in axes:
                p = found[k][0]
                sub = list(g)
                q = None
                while len(sub) >= 2:
                    q = fit_on(p, sub)
                    if q is None:
                        break
                    res = [float(np.abs(q.dist(topo.verts[i])).max()) for i in sub]
                    worst = int(np.argmax(res))
                    if res[worst] <= lim:
                        break
                    sub.pop(worst)
                    sub = largest_component(sub, topo.adj) if sub else sub
                    q = None
                if q is None or len(sub) < 2:
                    continue
                P = np.vstack([topo.verts[i] for i in sub])
                Nrep = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in sub])
                if normal_deviation(q, P, Nrep) > 10.0 or prims_equal(q, p, self.tol_fit):
                    continue
                if best is None or q.rms < best[0].rms:
                    best = (q, sorted(sub), p)
            if best is not None:
                Log.debug(f"  coaxial band: {best[0].label()} r {best[0].r0:.4f} slope {best[0].slope:.4f} rms {best[0].rms:.1e} on {len(best[1])} facets, axis of {best[2].label()} r {best[2].r0:.4f}")
                new.append(best[:2])
        if new:
            Log.debug(f"Coaxial bands: {len(new)} ({sum(len(s) for _, s in new)} facets)")
        return found + new

    def _absorb_regions(self, found):
        """
        ⚠️ A SMALLER REGION LYING ENTIRELY ON ITS NEIGHBOR'S SURFACE IS ITS
        NEIGHBOR. A band of a torus tessellated with two rings of vertices
        also fits a sphere exactly (two coaxial circles always lie on one),
        and whichever seed gets there first claims it: test6's R1.5 r0.5
        fillet came out as 70 facets of torus plus a 14-facet "sphere"
        o4.31 in the middle of it. _merge_cosurface only compares regions of
        the same kind. Here: if every vertex of the smaller region is
        within the fit tolerance of the bigger neighbor's surface, with the
        normals agreeing, the smaller one is handed over - without a refit,
        the neighbor's surface already explains it.
        """
        topo = self.topo
        alive = [True] * len(found)
        faces = [list(rf) for _, rf in found]
        prims = [p for p, _ in found]
        changed = True
        n_abs = 0
        while changed:
            changed = False
            owner = {}
            for k, rf in enumerate(faces):
                if alive[k]:
                    for i in rf:
                        owner[i] = k
            for a in sorted((k for k in range(len(found)) if alive[k]), key=lambda k: len(faces[k])):
                if not alive[a]:
                    continue
                nbs = {owner[j] for i in faces[a] for j in topo.adj[i] if j in owner and owner[j] != a}
                for b in sorted(nbs, key=lambda k: -len(faces[k])):
                    pb = prims[b]
                    if pb is None or pb.kind == FREE or len(faces[b]) < len(faces[a]):
                        continue
                    P = np.vstack([topo.verts[i] for i in faces[a]])
                    Nrep = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in faces[a]])
                    if float(np.abs(pb.dist(P)).max()) > self.tol_fit or normal_deviation(pb, P, Nrep) > 5.0 or not all(self.within(pb, i) for i in faces[a]):
                        # ⚠️ OR THE NEIGHBOR REFITTED ON BOTH. A 5-facet
                        # region with a random cone (axis 49 degrees off,
                        # test10) beside the 7 facets of the same 45-degree
                        # tip: the 7-facet fit doesn't reach that far out
                        # unrefitted, but refitted on the union it holds at
                        # 1.8e-5. Only for small regions (a weak fit's size)
                        # and only if the union stays as exact as the
                        # neighbor was on its own.
                        # (on a noisy mesh a refit on the union moves the
                        # neighbor within its noise: test8 0.0427 -> 0.0436)
                        if len(faces[a]) >= 12 or pb.kind not in (AXIAL, SPHERE, TORUS) or not self._mesh_is_exact():
                            continue
                        U = sorted(set(faces[b]) | set(faces[a]))
                        PU = np.vstack([topo.verts[i] for i in U])
                        q = lm_refine(pb, PU)
                        if q is None or q is pb or q.kind != pb.kind:
                            continue
                        db = float(np.abs(pb.dist(np.vstack([topo.verts[i] for i in faces[b]]))).max())
                        # (normals at the facets' middles: near a cone's tip a
                        # facet spans 30 degrees of it, and at its corners the
                        # surface turns 15 away from the chord's normal)
                        CU = np.array([topo.cents[i] for i in U])
                        NU = np.array([topo.norms[i] for i in U])
                        if float(np.abs(q.dist(PU)).max()) > max(2.0 * db, 0.25 * self.tol_fit) or normal_deviation(q, CU, NU) > 5.0 or not all(self.within(q, i) for i in U):
                            continue
                        prims[b] = q
                    faces[b] = sorted(set(faces[b]) | set(faces[a]))
                    alive[a] = False
                    n_abs += 1
                    changed = True
                    break
        if n_abs:
            Log.debug(f"Regions lying on a neighbor's surface, absorbed: {n_abs}")
        return [(prims[k], faces[k]) for k in range(len(found)) if alive[k]]

    def _absorb_exact(self, found, which, rounds: int = 3):
        """
        After the exact consensus: the facets the least-squares surface had
        left out because it was off by a hundredth can now sit on the
        corrected one (test0: the triangle where the R3 wall meets the
        chamfer band, 4.6e-4 from R3.000 and further from R3.015). Loose
        neighbors within their own tolerance and parallel within 5 degrees
        join, WITHOUT a refit - refitting is exactly what would undo the
        consensus.
        """
        if not which:
            return found
        topo = self.topo
        taken = set()
        for _, rf in found:
            taken.update(rf)
        n_add = 0
        for k in which:
            p, rf = found[k]
            cur = set(rf)
            for _ in range(rounds):
                add = []
                for i in {j for f in cur for j in topo.adj[f]} - taken:
                    V = topo.verts[i]
                    if len(V) < 3 or not self.within(p, i):
                        continue
                    nd = normal_deviation(p, V, np.tile(topo.norms[i], (len(V), 1)))
                    if np.isfinite(nd) and nd <= 5.0:
                        add.append(i)
                if not add:
                    break
                cur.update(add)
                taken.update(add)
                n_add += len(add)
            found[k] = (p, sorted(cur))
        if n_add:
            Log.debug(f"Facets recovered by the exact surfaces: +{n_add}")
        return found

    def _review_all(self, found):
        """
        _review_type on every region - on the workers when there's a pool,
        like _consensus_all: a pure function of the region's facets. The
        exactness of the mesh is judged here first (the workers' TopoLite
        has no vertex table), and the lines the reviews log come back and
        are logged here, in order.
        """
        jobs = [k for k, (pp, rf) in enumerate(found) if pp is not None and pp.kind in (SPHERE, AXIAL) and len(rf) >= 4]
        parts = None
        if self.threads > 1 and len(jobs) >= 32 and not self.only_cyl:
            ex = self._mesh_is_exact()
            m = min(len(jobs), 3 * max(1, _POOL_N or self.threads))
            jobs.sort(key=lambda k: -len(found[k][1]))
            parts = self._parallel(_worker_review, [(ex, [(k, found[k][0], found[k][1]) for k in jobs[q::m]]) for q in range(m)])
        if parts is None:
            return [(self._review_type(pp, rf), rf) for pp, rf in found]
        out = list(found)
        res = {k: (q, lines) for part in parts for k, q, lines in part}
        for k in sorted(res):
            q, lines = res[k]
            _w_replay(lines)
            if q is not None:
                out[k] = (q, found[k][1])
        return out

    def _bound_keys(self, rf) -> set:
        """The region's boundary vertices, rounded (see _exact_consensus)."""
        topo = self.topo
        rset = set(rf)
        bverts = set()
        for i in rf:
            for k in topo.f_edges[i]:
                if sum(1 for f in topo.e_faces[k] if f in rset) == 1:
                    bverts.update(topo.e_verts[k])
        return {tuple(np.round(topo.vpos[j], 9)) for j in bverts}

    def _consensus_all(self, found):
        """
        _exact_consensus on every region - on the worker processes when
        there's a pool: one region's consensus is a pure function of its
        facets (its RANSAC is seeded by its own vertex count), so the result
        is the same as on one core. test15: 447 regions, 72 s on one.
        The workers only have TopoLite: the boundary vertices are found here.
        """
        jobs = [k for k, (pp, _) in enumerate(found) if pp is not None and pp.kind in (AXIAL, SPHERE, TORUS)]
        parts = None
        if self.threads > 1 and len(jobs) >= 32:
            m = min(len(jobs), 3 * max(1, _POOL_N or self.threads))
            # (the biggest regions spread first: they cost the most)
            jobs.sort(key=lambda k: -len(found[k][1]))
            parts = self._parallel(_worker_consensus, [[(k, found[k][0], found[k][1], self._bound_keys(found[k][1])) for k in jobs[q::m]] for q in range(m)])
        if parts is None:
            return [self._exact_consensus(pp, rf) for pp, rf in found]
        out = [pp for pp, _ in found]
        res = {k: (q, notes) for part in parts for k, q, notes in part}
        for k in sorted(res):
            q, notes = res[k]
            for t in notes:
                Log.debug(t)
            if q is not None:
                out[k] = q
        return out

    def _exact_consensus(self, p, rf, bkeys=None, say=None):
        """
        ⚠️ THE SURFACE THE CAD HAD, NOT THE ONE THE LEAST SQUARES LIKES.
        An exact mesh isn't exact everywhere. Vertices on a circle the CAD
        knows analytically sit on the surface to a float's precision
        (5e-7 on test0's R3 corner walls), but the ones on an edge the CAD
        itself only APPROXIMATED - the B-spline where the wall meets a
        ruled chamfer - are 1-4e-3 off (test0's own STEP writes those edges
        with tolerances 2.4e-3 and 3.6e-3). Least squares shares that error
        among all the vertices: R3.015 and R3.0074 with the axis shifted by
        a hundredth, not a single vertex left exact, where the drawing
        says R3.
        The model "a vertex is either exact or off by the CAD's own
        approximation" has a better estimator: the surface through the
        MOST exact vertices (RANSAC on minimal subsets, then a refit on the
        consensus). It wins if it clearly beats the free fit and still
        explains every facet - the off vertices being allowed only on the
        region's boundary, where the edge tolerance takes them, as in the
        CAD. On a noisy or re-meshed mesh no subset is exact, the search
        gives up after a few tries and nothing changes.
        """
        say = Log.debug if say is None else say
        if p is None or p.kind not in (AXIAL, SPHERE, TORUS):
            return p
        # ⚠️ AND THE CONE THAT THOSE OFF VERTICES TILTED. On a short wall
        # the approximated edge's vertices don't just shift the radius,
        # they buy the free fit its extra unknown: test0's R3 corner walls
        # (two CAD faces each, both exact) came out as one CONE, semi-angle
        # 1.06 degrees and axis 1 degree off, the cylinder through all the
        # vertices worse than it. The consensus starts from that cylinder.
        cone_in = p.kind == AXIAL and abs(p.slope) > 1e-9
        if cone_in and abs(p.slope) > 0.05:
            return p  # real taper (>2.9 degrees)
        topo = self.topo
        p_free = p
        try:
            P = np.unique(np.round(np.vstack([topo.verts[i] for i in rf]), 9), axis=0)
            if cone_in:
                t_ = (P - p.center) @ p.axis
                p = Prim(AXIAL, p.center.copy(), p.axis.copy(), float(np.linalg.norm(P - p.center - np.outer(t_, p.axis), axis=1).mean()), 0.0)
            # "exact" = within a few float32 roundings of the coordinates
            # (an STL stores float32: 1e-6 at 20 mm, 1.5e-5 at 160 mm)
            eps = coord_eps(float(np.abs(P).max()))
            d0 = np.abs(p_free.dist(P))
            if len(P) < 10 or float(d0.max()) <= 10.0 * eps:
                return p_free
            n0 = int((d0 <= eps).sum())
            dof = {SPHERE: 4, TORUS: 7}.get(p.kind, 5 if abs(p.slope) < 1e-9 else 6)
            m = dof + 1
            rng = np.random.default_rng(len(P))
            hyp = []
            for it in range(60):
                if it == 30 and not hyp:
                    break  # nothing exact to be found: noisy mesh
                S_ = rng.choice(len(P), m, replace=False)
                q = lm_refine(p, P[S_])
                if q is None:
                    continue
                inl = np.abs(q.dist(P)) <= 10.0 * eps
                if int(inl.sum()) <= m:
                    continue
                q = lm_refine(q, P[inl])
                d = np.abs(q.dist(P))
                n = int((d <= eps).sum())
                if n > m:
                    hyp.append((n, float(d.max()), it, q))
            need = max(m + 3, n0 + 3, int(0.3 * len(P)))
            hyp = sorted((h for h in hyp if h[0] >= need), key=lambda h: (-h[0], h[1]))
            if not hyp:
                return p_free
            # ⚠️ the vertices the consensus leaves off are the ones on the
            # CAD's approximated edges, i.e. on the region's BOUNDARY: there
            # the edge tolerance absorbs them (test0's own CAD writes those
            # B-spline edges at 2.4e-3 and 3.6e-3 from the wall). Inside the
            # region every facet must still be within its own tolerance.
            if bkeys is None:
                bkeys = self._bound_keys(rf)

            def radii(x):
                return [x.r0, x.r1] if x.kind == TORUS else [x.r0]

            def round_(r):
                return any(abs(r - round(r / g) * g) <= max(3.0 * eps, 2e-5 * r) for g in (0.05, 25.4 / 64.0))

            def acceptable(q, dmax):
                # ⚠️ AND THE CONSENSUS MUST LAND ON A DRAWING'S NUMBER. On a
                # mesh that is only NEARLY exact (test4: rms 5e-6 against a
                # float step of 1.5e-5) a dozen vertices agree by chance,
                # and on a short arc that is enough to swing a radius from
                # 3.5000 to 3.6276 and double the deviation. What a CAD
                # really draws has round radii: the consensus is taken only
                # when it turns a non-round radius into a round one (test0:
                # 3.0150 and 3.0074 -> 3.0000), never the other way round.
                if not all(round_(r) for r in radii(q)) or (not cone_in and all(round_(r) for r in radii(p))):
                    return False
                # a correction of the least squares' drift (0.5% on test0),
                # not a different surface that happens to hit a round number
                if any(abs(a - b) > 0.01 * max(abs(b), 1e-9) for a, b in zip(radii(q), radii(p))):
                    return False
                # (from a cone the free fit spent its extra unknown on the
                # off vertices - test0: 8e-4 against the cylinder's 3.6e-3 -
                # and only the facets below can judge)
                # (the vertices inside a flat chord - see chord_depth - are
                # the chord's, not the surface's: test17's windows cut the
                # wall's sides 0.048 under the circle)
                if q.kind == AXIAL and dmax > max(3.0 * float(d0.max()), self.tol_fit) and not cone_in:
                    dmax = 0.0
                    for i in rf:
                        V = topo.verts[i]
                        dv = q.dist(V)
                        ch = topo.planar[i] and chord_depth(q, V, self.tol_fit) is not None
                        dmax = max(dmax, float(dv.max()) if ch else float(np.abs(dv).max()))
                if dmax > max(3.0 * float(d0.max()), self.tol_fit) and not cone_in:
                    return False
                for i in rf:
                    V = topo.verts[i]
                    d = np.abs(q.dist(V))
                    ft = self.face_tol(q, i)
                    if float(d.max()) <= ft:
                        continue
                    on_b = np.array([tuple(np.round(x, 9)) in bkeys for x in V])
                    if float(d[~on_b].max(initial=0.0)) > ft or float(d.max()) > self.tol_grow:
                        return False
                return True

            # a sparse consensus can pass exactly through its few points and
            # swing away elsewhere: the most exact hypothesis that ALSO holds
            # everywhere else wins, not merely the most exact one
            for n, dmax, _, q in hyp[:10]:
                if acceptable(q, dmax):
                    if q.kind == AXIAL and abs(q.slope) < 1e-9:
                        q.slope = 0.0
                    say(f"Exact consensus: {p_free.label()} r {p_free.r0:.5f} -> {q.label()} r {q.r0:.5f} ({n0} -> {n} exact vertices of {len(P)})")
                    return q
            say(f"Exact consensus refused: {p_free.label()} {n0} -> {hyp[0][0]} exact of {len(P)}, deviation {float(d0.max()):.1e} -> {hyp[0][1]:.1e}")
            return p_free
        except Exception:
            return p_free

    def _review_type(self, p, rf):
        """
        ⚠️ SPHERE OR CONE? THE VERTICES CAN'T TELL, THE CHORDS CAN.
        A 45-degree chamfer band tessellated with its two rims only has
        vertices on two coaxial circles - and two coaxial circles always lie
        on a sphere as well as on a cone. Both fit at 1e-6; which one wins
        is down to the seed (test10: two chamfers r7.8 and r2.9 came out as
        spheres o22.1 and o5.7, and the CAD has cones).
        What separates them is the rest of the tessellation: the facet sides
        joining the two rims are the cone's RULINGS, so their midpoints lie
        on the cone and a whole sag below the sphere. The surface under
        which the mesh's chords sag less is the one the mesh was cut from
        (a tessellator would have added a ring if the sphere's meridian
        sagged that much).
        Only on exact meshes (vertices within a quarter of the tolerance):
        on noisy ones the sag says nothing a residual doesn't.
        """
        if p is None or p.kind not in (SPHERE, AXIAL) or self.only_cyl or len(rf) < 4:
            return p
        topo = self.topo
        try:
            P = np.vstack([topo.verts[i] for i in rf])
            d0 = float(np.abs(p.dist(P)).max())
            if p.kind == AXIAL and abs(p.slope) < 1e-9 and self.allow_cone:
                q = self._cone_not_cylinder(p, rf, P, d0)
                if q is not None:
                    return q
            # Only past the tolerance: test18's sphere at 0.9 x tol_fit taken as a cone cost 16 faces, 2 tori, 2 ellipses.
            if p.kind == SPHERE and self.allow_cone and d0 > self.tol_fit:
                q = self._cone_not_sphere(p, rf, P, d0)
                if q is not None:
                    return q
            if d0 > 0.25 * self.tol_fit:
                return p
            if p.kind == SPHERE and self.allow_cone:
                q = refit_exact(rf, topo.verts, topo.norms, topo.areas, AXIAL)
                # (a good cylinder stays: test18's 57-facet sphere is one, and the cone search's pick there cost 16 faces)
                if q is None or q.kind != AXIAL or float(np.abs(q.dist(P)).max()) > max(2.0 * d0, 0.05 * self.tol_fit):
                    best = self._cone_search(p, rf, P)
                    q = best[1] if best is not None else q
            elif p.kind == AXIAL and self.allow_sphere:
                q = refit_exact(rf, topo.verts, topo.norms, topo.areas, SPHERE)
            else:
                return p
            if q is None or q.kind == p.kind or prim_radius(q) > self.max_radius:
                return p
            if float(np.abs(q.dist(P)).max()) > max(2.0 * d0, 0.05 * self.tol_fit):
                return p
            Nrep = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in rf])
            if normal_deviation(q, P, Nrep) > 15.0 or not all(self.within(q, i) for i in rf):
                return p
            Q = sag_points(topo, rf)
            s_p = float(np.sqrt(np.mean(p.dist(Q) ** 2)))
            s_q = float(np.sqrt(np.mean(q.dist(Q) ** 2)))
            pen = lambda x: 1.10 if x.kind == SPHERE else (1.0 if abs(x.slope) < 1e-9 else 1.15)
            if s_q * pen(q) < 0.5 * s_p * pen(p):
                Log.debug(f"Type review: {p.label()} -> {q.label()} on {len(rf)} facets (chord sag {s_p:.1e} -> {s_q:.1e})")
                return q
            # ⚠️ ON A WIDE RING NOTHING IN THE MESH TELLS THEM APART. test9's
            # 45-degree rim bands (r85-95, 1.5 mm tall, fan-tessellated) have
            # every vertex on the two rims and no side along a ruling: the
            # facets sag 3e-2 under sphere and cone alike. The drawing does:
            # the cone through the two rims is at 45.000 degrees, the sphere
            # r129.899 - a chamfer, not a spherical band. A cone as exact as
            # the sphere at a round semi-angle (a multiple of 5 degrees,
            # within a hundredth) wins.
            if p.kind == SPHERE and q.kind == AXIAL:
                ang = math.degrees(math.atan(abs(q.slope)))
                if abs(ang - 5.0 * round(ang / 5.0)) <= 0.01 and 0.0 < round(ang / 5.0) < 18:
                    Log.debug(f"Type review: {p.label()} -> {q.label()} on {len(rf)} facets (cone at {ang:.4f} degrees, vertices {d0:.1e})")
                    return q
        except Exception:
            pass
        return p

    def _snap_cone_angle(self, p, rf):
        """
        ⚠️ THE DRAWING SAYS 45 DEGREES. A narrow cone band has its taper
        badly conditioned - axis tilt and semi-angle trade off against each
        other - and the free fit lands a few tenths off the drawing's angle
        with the vertices as close as at the round one (test10: a 45-degree
        chamfer at 44.33, another at 44.90, a 47.5 at 47.505). The rounder
        angles are tried first (multiples of 15 degrees, then 5, 1, 0.5),
        within a degree of the fit: the first that explains the vertices as
        well as the free cone - no more than two float steps or a tenth of
        the tolerance further - and still holds every facet, wins.
        """
        if p is None or p.kind != AXIAL or abs(p.slope) <= 0.05 or self.only_cyl:
            return p
        ang = math.degrees(math.atan(abs(p.slope)))
        try:
            topo = self.topo
            P = np.vstack([topo.verts[i] for i in rf])
            Wt = np.concatenate([np.full(len(topo.verts[i]), max(topo.areas[i], 1e-12) / max(len(topo.verts[i]), 1)) for i in rf])
            eps = coord_eps(float(np.abs(P).max()))
            lim = float(np.abs(p.dist(P)).max()) + max(2.0 * eps, 0.1 * self.tol_fit)
            tried = set()
            for g in (15.0, 5.0, 1.0, 0.5):
                for tgt in sorted({math.floor(ang / g) * g, math.ceil(ang / g) * g}, key=lambda x: abs(x - ang)):
                    if tgt in tried or abs(tgt - ang) > 1.0 or not 0.0 < tgt < 80.0:
                        continue
                    tried.add(tgt)
                    if abs(tgt - ang) < 1e-7:
                        return p  # already on the drawing's number
                    q = lm_refine(p, P, Wt, fix_slope=math.copysign(math.tan(math.radians(tgt)), p.slope))
                    if q is None or q is p or q.kind != AXIAL or abs(abs(q.slope) - math.tan(math.radians(tgt))) > 1e-12:
                        continue
                    if float(np.abs(q.dist(P)).max()) <= lim and all(self.within(q, i) for i in rf):
                        Log.debug(f"Cone angle: {ang:.4f} -> {tgt:g} degrees on {len(rf)} facets")
                        return q
        except Exception:
            pass
        return p

    def _mesh_is_exact(self) -> bool:
        """
        Was the mesh exported from a CAD with its vertices ON the surfaces
        (to the float32 of the STL), or is it noisy (scanned, re-meshed,
        exported through other software)? Judged once on the planar faces
        with five or more vertices: on an exact mesh their vertices sit on
        the plane to a few float roundings (test10: ~1e-6), on a noisy one
        at the Phase A merge tolerance.
        """
        ex = getattr(self, "_exact_mesh", None)
        if ex is None:
            topo = self.topo
            eps = coord_eps(float(np.abs(topo.vpos).max()))
            devs = []
            for i in range(topo.nF):
                V = topo.verts[i]
                if len(V) >= 5 and topo.planar[i]:
                    W = V - V.mean(axis=0)
                    try:
                        devs.append(float(np.abs(W @ np.linalg.svd(W, full_matrices=False)[2][2]).max()))
                    except np.linalg.LinAlgError:
                        continue
            ex = len(devs) >= 5 and float(np.median(devs)) <= 4.0 * eps
            self._exact_mesh = ex
            Log.debug(f"Mesh exact to the float: {ex} ({len(devs)} planar faces, median deviation {float(np.median(devs)) if devs else -1:.1e}, float step {eps:.1e})")
        return ex

    def _cone_not_sphere(self, p, rf, P, d0):
        """
        ⚠️ THE CHAMFER THAT GREW AS A SPHERE PAST THE TOLERANCE. A 45-degree
        chamfer band round a big step (test9's r94-r96 rim) has vertices on
        two coaxial circles only, and its seeds - 4 to 9 facets of a ring
        r94 - can't fix an axis: rank_primitives offers a sphere and a
        cylinder, the sphere holds both circles and grows. Over 36 degrees
        of the ring the sphere strays 1.8e-3 from the vertices (tol_fit
        1.5e-3), the cone through them 1.9e-4: past a quarter of the
        tolerance _review_type's sag comparison doesn't look at it, and on
        a mesh that isn't exact _cone_not_cylinder doesn't either.
        Revolution-axis fits fail on such data (every axis through the
        sphere's centre explains the normals): _cone_search starts from the
        vertices instead. Only when the cone holds every facet, explains
        the vertices at least twice as well and doesn't sag more.
        """
        topo = self.topo
        eps = coord_eps(float(np.abs(P).max()))
        best = self._cone_search(p, rf, P)
        if best is None:
            return None
        dq, q = best
        Nr = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in rf])
        if dq > self.tol_fit or dq > 0.5 * d0:
            return None
        if normal_deviation(q, P, Nr) > 15.0 or not all(self.within(q, i) for i in rf):
            return None
        Q = sag_points(topo, rf)
        s_p = float(np.sqrt(np.mean(p.dist(Q) ** 2)))
        s_q = float(np.sqrt(np.mean(q.dist(Q) ** 2)))
        if s_q > s_p + eps:
            return None
        Log.debug(f"Type review: {p.label()} -> {q.label()} on {len(rf)} facets (vertices {d0:.1e} -> {dq:.1e})")
        return q

    def _cone_search(self, p, rf, P):
        """
        The cone closest to a sphere region's vertices, as (max deviation,
        cone) or None: coaxial chamfer bands that grew as spheres (see
        _cone_not_sphere). The facet normals of a fan band alternate a
        degree either side of the cone's, too noisy for its axis; the
        vertices' least direction is a few degrees off it and each pass -
        radius line on the axis, LM - brings it closer (test9's rim: 7
        degrees -> 1.4 -> 0.06). refit_exact's cone is tried too.
        """
        topo = self.topo
        eps = coord_eps(float(np.abs(P).max()))
        Wt = np.concatenate([np.full(len(topo.verts[i]), max(topo.areas[i], 1e-12) / max(len(topo.verts[i]), 1)) for i in rf])
        c = np.asarray(p.center, dtype=float)

        def cone_on(a, c):
            D = P - c
            t = D @ a
            if float(np.ptp(t)) <= 10.0 * eps:
                return None
            rho = np.linalg.norm(D - np.outer(t, a), axis=1)
            k, r0 = np.polyfit(t, rho, 1, w=np.sqrt(Wt))
            return lm_refine(Prim(AXIAL, c.copy(), a.copy(), float(r0), float(k)), P, Wt)

        try:
            U = (P - P.mean(axis=0)) * np.sqrt(Wt)[:, None]
            a = np.linalg.svd(U, full_matrices=False)[2][2]
        except np.linalg.LinAlgError:
            return None
        best = None
        q = None
        for _ in range(6):
            q = cone_on(a, c)
            if q is None or q.kind != AXIAL:
                break
            dq_ = float(np.abs(q.dist(P)).max())
            if best is not None and dq_ >= 0.9 * best[0]:
                break
            if abs(q.slope) > 0.05 and prim_radius(q) <= self.max_radius:
                best = (dq_, q)
            a = q.axis / np.linalg.norm(q.axis)
            c = np.asarray(q.center, dtype=float)
        q = refit_exact(rf, topo.verts, topo.norms, topo.areas, AXIAL)
        q = lm_refine(q, P, Wt) if q is not None else None
        if q is not None and q.kind == AXIAL and abs(q.slope) > 0.05 and prim_radius(q) <= self.max_radius:
            dq_ = float(np.abs(q.dist(P)).max())
            if best is None or dq_ < best[0]:
                best = (dq_, q)
        return best

    def _cone_not_cylinder(self, p, rf, P, d0):
        """
        ⚠️ THE CHAMFER ON A BIG ARC THAT PASSES FOR A CYLINDER. A 45-degree
        chamfer band around an R36 arc covers a few degrees of it, and over
        those few degrees its rulings are nearly parallel: a cylinder with
        the axis along them and r = R/cos(45) passes within the tolerance
        (test10: r52.68 at 3.2e-4 against tol_fit 5e-4), and the simplest
        primitive that fits wins. On an exact mesh the cone through the same
        vertices sits at float precision (4.4e-6), seventy times closer: the
        cylinder is a coincidence of the tolerance, the cone is the CAD's.
        Only when the cone is exact and the cylinder clearly isn't; on a
        noisy mesh no cone gets there and nothing changes.
        """
        topo = self.topo
        eps = coord_eps(float(np.abs(P).max()))
        if d0 <= 10.0 * eps or not self._mesh_is_exact():
            return None
        Wt = np.concatenate([np.full(len(topo.verts[i]), max(topo.areas[i], 1e-12) / max(len(topo.verts[i]), 1)) for i in rf])
        Nr = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in rf])
        # (over a few degrees the facet normals can't tell the cone's axis
        # from the cylinder's - revolution_axis lands on the rulings - so the
        # cones osculating the cylinder are tried too, every one refined:
        # the problem is ill-conditioned and only the right angle's start
        # reaches the float precision)
        best = None
        for q in [fit_axial_rev(P, Nr, Wt)] + _tangent_cones(p, P):
            q = lm_refine(q, P, Wt) if q is not None else None
            if q is None or q.kind != AXIAL or abs(q.slope) <= 0.05 or prim_radius(q) > self.max_radius:
                continue
            dq_ = float(np.abs(q.dist(P)).max())
            if best is None or dq_ < best[0]:
                best = (dq_, q)
        if best is None:
            return None
        dq, q = best
        if dq > max(2.0 * eps, 0.05 * self.tol_fit) or dq > 0.1 * d0:
            return None
        if normal_deviation(q, P, Nr) > 15.0 or not all(self.within(q, i) for i in rf):
            return None
        Q = sag_points(topo, rf)
        s_p = float(np.sqrt(np.mean(p.dist(Q) ** 2)))
        s_q = float(np.sqrt(np.mean(q.dist(Q) ** 2)))
        if s_q > 1.5 * s_p + eps:
            return None
        Log.debug(f"Type review: {p.label()} -> {q.label()} on {len(rf)} facets (vertices {d0:.1e} -> {dq:.1e})")
        return q

    def _blend_patches(self, regions, frags=None):
        """
        ⚠️ THE CHAMFER RUNNING ALONG A CURVED EDGE. Where the edge to be
        chamfered is neither straight nor a circular arc, the blending
        surface is neither a cone nor a torus: it's a free-form surface,
        and the CAD writes it as a B-spline (also recognizable from the
        tessellation, which there is ten times denser). A quadric fit
        can't help but split it into dozens of ten-degree OSCULATING
        little cylinders, each with a different radius and a jagged
        outline: those are the "faces with too many sides" you see in the
        finished part.
        Here those fragments are recognized (a curved band covering a few
        degrees), grouped by contact, stitched together with the loose
        islands they pull in, and replaced by ONE free-form surface. The
        fit must stay within the SAME tolerance as the fragments: if it
        doesn't fit, nothing is touched.
        """
        frags = list(frags or [])
        self._fill_todo = []
        if not self.allow_free or len(regions) + len(frags) < self.blend_min:
            return regions
        topo = self.topo
        ms_box = []  # the mesh's chord sag, measured once (see below)
        owner = {}
        for k, R in enumerate(regions):
            for i in R.faces:
                owner[i] = k
        lab, nc = self.sections()
        # ⚠️ THE FRAGMENTS THE FILTERS THREW AWAY COUNT TOO. A fan-tessellated
        # chamfer band (test0: 74 facets around an R3 corner) comes out of
        # the seeds as eleven 8-to-16-degree cones and tori: every one of
        # them is a fragment, the filters drop them all, and a section made
        # only of loose facets never got here - the band stayed a fan of
        # long triangles in the finished part. They are what the patch
        # replaces: they qualify the section and give the sag reference,
        # exactly like the fragments that survived.
        drop, extra = set(), []
        # (a section no surface holds is cut again where the facets' width
        # jumps, and its pieces tried as sections of their own: see
        # _width_split)
        work = [(np.where(lab == c)[0], True) for c in range(nc)]
        w_k = 0
        while w_k < len(work):
            m, may_split = work[w_k]
            w_k += 1
            if len(m) < 4 * self.min_faces:
                continue
            mset = set(int(i) for i in m)
            # regions that lie ALMOST ENTIRELY inside this section: only
            # those can be dissolved. A straddling region is left alone,
            # otherwise a hole would open up in it.
            cnt, tot = {}, {}
            for i in m:
                q = owner.get(i)
                if q is not None:
                    cnt[q] = cnt.get(q, 0) + 1
            for q in cnt:
                tot[q] = len(regions[q].faces)
            # (a rolling-ball fillet is a finished surface: never dissolved)
            dentro = [q for q in cnt if cnt[q] >= 0.8 * tot[q] and getattr(regions[q].prim, "ball", None) is None]
            # ⚠️ A STRONG REGION THAT OWNS THE SECTION IS NOT A FRAGMENT. A
            # region sitting on the mesh the way a CAD surface does (a few
            # thousandths of the tolerance) is the real thing: on test6 a
            # R1.5 r0.5 torus at rms 1.3e-6 and three exact spheres shared a
            # section with some fragments, and once the facets' interior
            # points made the spline fit there, they were all melted into
            # one 17x19 B-spline (which then failed on its edges and left the
            # whole corner tessellated). Leaving it OUT of the patch doesn't
            # work either - the patch gets a hole where it was and comes out
            # InvalidImbricationOfWires (test7). So: a strong region that is
            # a small part of the section is dissolved with the rest, as
            # before; one covering more than a quarter of it keeps the
            # section as it is.
            a_sec = float(sum(topo.areas[i] for i in m))
            if any(regions[q].rms <= _exact_lim(regions[q], self.tol_fit) and tot[q] >= 8 and sum(topo.areas[i] for i in regions[q].faces) > 0.25 * a_sec for q in dentro):
                Log.debug(f"  free-form section at {np.round(np.mean([topo.cents[i] for i in m], axis=0), 2)} left alone: a strong region owns it")
                continue
            # ⚠️ ...AND SO DOES A PLANE. A flat side of test14 (two coplanar CAD
            # faces, 486 mm2) shared its section with the fragments of the
            # fillets along it, and the patch over all of them came out a
            # B-spline flat to 6e-3 - where the CAD has a plane. Facets
            # coplanar with one of the section's largest (vertices within the
            # tolerance of its plane) covering a quarter of it are that plane.
            # ⚠️ ONLY AMONG THE FACETS THE PATCH WOULD TAKE. On test17's slots
            # the section of a shoulder (where the slot's r1.5 round turns)
            # held three big triangles of the r21.5 wall it is tangent to, the
            # biggest 2.2 mm2: 26% of the section, "a plane" - and the shoulder
            # stayed a mosaic of tori merged late into a jagged spline, while
            # its mirror twin, whose triangle was 25%, became one clean patch.
            # Those triangles belong to the wall's cylinder, which straddles
            # the section: the patch leaves them out anyway.
            fuori = {i for i in m if owner.get(i) is not None and owner[i] not in dentro}
            m_in = [i for i in m if i not in fuori]
            cos1 = math.cos(math.radians(1.0))
            owned = False
            for i0 in sorted(m_in, key=lambda i: -topo.areas[i])[:5]:
                n_pl, c_pl = topo.norms[i0], topo.cents[i0]
                a_pl = sum(topo.areas[i] for i in m_in if float(topo.norms[i] @ n_pl) > cos1 and float(np.abs((topo.verts[i] - c_pl) @ n_pl).max()) <= self.tol_fit)
                if a_pl > 0.25 * a_sec:
                    owned = True
                    break
            if owned:
                Log.debug(f"  free-form section at {np.round(np.mean([topo.cents[i] for i in m], axis=0), 2)} left alone: a plane owns it")
                continue
            dentro_f = [q for q, R in enumerate(frags) if sum(1 for i in R.faces if i in mset) >= 0.8 * len(R.faces)]
            # ⚠️ TWO PIECES ARE ENOUGH. How many quadrics a band breaks into
            # is scheduling noise: on test0's R3 corner the sequential seeds
            # give a cone and four fragments, the parallel ones a 20-facet
            # cone and one fragment, and the band stayed a fan. (A strong
            # region owning the section has already stopped it above.)
            n_pc = len(dentro) + len(dentro_f)
            if n_pc < min(2, self.blend_min):
                continue
            faces =[int(i) for i in m if i not in fuori]
            if len(faces) < 4 * self.min_faces:
                continue
            faces = self._fill_islands(faces, owner)
            P = np.vstack([topo.verts[i] for i in faces])
            N = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in faces])
            # ⚠️ THE REAL TEST IS AGAINST THE MESH, NOT AGAINST THE
            # FRAGMENTS. Probe points taken on the fragments' primitives
            # seemed like a good idea, but on a 1 mm-radius patch covered
            # by ø6 spheres, the fragments are the ones getting it wrong,
            # and the B-spline was rejected while being CLOSER to the part
            # than they were. The sag - distance of the facets' INTERIOR
            # points from the surface - is measured the same way for
            # everyone and tells you how far it strays from the mesh
            # between one vertex and the next: the new surface only needs
            # to not be worse than the ones it replaces.
            sag_old = max([region_sag(regions[q].prim, topo, list(regions[q].faces)) for q in dentro] + [region_sag(frags[q].prim, topo, list(frags[q].faces)) for q in dentro_f])
            chk = sag_points(topo, faces)
            # ⚠️ A TORUS REBUILT FROM STRIPS STAYS, THE BLEND GOES AROUND IT.
            # On test8's finger tips two r0.3 cylinders, one inside the tip's
            # blend and one straddling its edge (so left out of the patch),
            # were merged into one torus by _merge_promote: now wholly inside
            # the section, it dragged the patch over the rim where the height
            # field folds, the fit failed, and the tip stayed a mosaic of
            # fifteen quadrics (17 -> 35 faces). So the patch is tried FIRST
            # on the rest, the torus kept as it is - it's the CAD's own
            # surface, and a patch that can see steeper sections would
            # swallow it otherwise (test8: four R2 r0.3 rims turned into
            # B-spline) - and only if the rest doesn't hold is it taken in.
            prom = [q for q in dentro if getattr(regions[q].prim, "promoted", False)]
            pr = None
            if prom:
                keep_out = {i for q in prom for i in regions[q].faces}
                faces2 = [i for i in faces if i not in keep_out]
                dentro2 = [q for q in dentro if q not in prom]
                if len(faces2) >= 4 * self.min_faces and len(dentro2) + len(dentro_f) >= min(2, self.blend_min):
                    P2 = np.vstack([topo.verts[i] for i in faces2])
                    N2 = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in faces2])
                    sag2 = max([region_sag(regions[q].prim, topo, list(regions[q].faces)) for q in dentro2] + [region_sag(frags[q].prim, topo, list(frags[q].faces)) for q in dentro_f])
                    chk2 = sag_points(topo, faces2)
                    pr = fit_free(P2, N2, self.tol_fit, check=sag_points(topo, faces2, long=True), check_tol=2.0 * sag2 + 2.0 * self.tol_fit, soft=chk2)
                    if pr is not None:
                        faces, dentro, sag_old = faces2, dentro2, sag2
            if pr is None:
                pr = fit_free(P, N, self.tol_fit, check=sag_points(topo, faces, long=True), check_tol=2.0 * sag_old + 2.0 * self.tol_fit, soft=chk)
            if pr is None:
                Log.debug(f"  free-form section at {np.round(np.mean([topo.cents[i] for i in m], axis=0), 2)}: no B-spline holds on its {len(faces)} facets ({len(dentro)} regions, {len(dentro_f)} fragments)")
                subs = self._width_split(m) if may_split else []
                if len(subs) > 1:
                    Log.debug(f"    cut where the facets' width jumps: {len(subs)} pieces ({', '.join(str(len(x)) for x in subs[:12])}{', ...' if len(subs) > 12 else ''})")
                    work += [(x, False) for x in subs]
                    continue
                extra += self._loose_patches(m, owner, regions, extra)
                continue
            drop |= set(dentro)
            busy = {i for k, R in enumerate(regions) if k not in drop for i in R.faces}
            busy |= {i for R in extra for i in R.faces}
            pr, faces = self._grow_free(pr, faces, busy, 2.0 * sag_old + 2.0 * self.tol_fit)
            R_ = describe_region(pr, topo, faces)
            # ⚠️ AND IF THE ENGINE REFUSES IT, WHAT IT REPLACED. On test17's
            # second Phase C a 147-facet section patch took the place of 9
            # tori and cylinders and came back SelfIntersectingWire: all 147
            # facets stayed mesh, where the rounds alone convert (809 -> 913
            # faces). Its regions are converted after all, as a rejected
            # swept face's are.
            R_.fallback = [regions[q] for q in dentro]
            # (and in halves, filled again, before them, when its edge is what
            # the engine refused: see run_phase)
            if not ms_box:
                ms_box.append(MESH_SAG if MESH_SAG is not None else _measure_mesh_sag(regions, self.tol_fit))
            ms_ = ms_box[0]
            pr.merged = (2.0 * sag_old + 2.0 * self.tol_fit, None if ms_ is None else 2.0 * ms_ + 2.0 * self.tol_fit)
            extra.append(R_)
        if not extra:
            return regions
        Log.debug(f"Free-form patches: {len(extra)} sections (in place of {len(drop)} fragments)")
        return [R for k, R in enumerate(regions) if k not in drop] + extra

    def _loose_patches(self, m, owner, regions, extra) -> list:
        """
        ⚠️ WHEN THE SECTION IS TOO MUCH FOR ONE PATCH, ITS GAPS STILL CAN BE
        PATCHED. Where test16's handle flares into the scoop, the smooth
        section is 1,176 facets of 26 regions and 31 fragments - the r4
        round along the outline in cylinders and tori, the flare's tori, the
        r2 rounds on top - which no single B-spline holds, and everything
        between the regions stayed loose triangles. Here each connected
        group of the section's loose facets (the fragments the filters
        dropped among them) gets a patch of its own, held to what the
        regions around it sag, with the regions left as they are.
        """
        topo = self.topo
        busy = {i for R in regions for i in R.faces} | {i for R in extra for i in R.faces}
        loose = {int(i) for i in m if owner.get(int(i)) is None and int(i) not in busy and topo.verts[int(i)].size}
        out = []
        for G in _face_groups(loose, topo.adj):
            G = sorted(G)
            nbr = {owner[j] for i in G for j in topo.adj[i] if owner.get(j) is not None}
            if not nbr:
                continue
            sag_ref = max(region_sag(regions[q].prim, topo, list(regions[q].faces)) for q in nbr)
            if len(G) < 4 * self.min_faces:
                # (too few for a B-spline of its own, not for a filled piece)
                if len(G) >= self.min_faces:
                    self._fill_todo.append((G, 2.0 * sag_ref + 2.0 * self.tol_fit))
                Log.debug(f"  loose group at {np.round(np.mean([topo.cents[i] for i in G], axis=0), 2)}: {len(G)} facets, too few")
                continue
            P = np.vstack([topo.verts[i] for i in G])
            N = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in G])
            chk = sag_points(topo, G)
            pr = fit_free(P, N, self.tol_fit, check=sag_points(topo, G, long=True), check_tol=2.0 * sag_ref + 2.0 * self.tol_fit, soft=chk)
            if pr is None:
                # (the corners between the rounds: filled at the very end, on
                # what nothing else takes - see _fill_late)
                self._fill_todo.append((list(G), 2.0 * sag_ref + 2.0 * self.tol_fit))
                Log.debug(f"  loose group at {np.round(np.mean([topo.cents[i] for i in G], axis=0), 2)}: {len(G)} facets, no B-spline holds (sag ref {sag_ref:.1e})")
                continue
            busy |= set(G)
            pr, G2 = self._grow_free(pr, G, busy, 2.0 * sag_ref + 2.0 * self.tol_fit)
            busy |= set(G2)
            Log.debug(f"  loose patch at {np.round(np.mean([topo.cents[i] for i in G2], axis=0), 2)}: {len(G2)} facets between {len(nbr)} regions")
            out.append(describe_region(pr, topo, G2))
        return out

    def _one_wide(self, faces) -> bool:
        """no vertex of the facets has all its facets among them: a strip
        one facet wide, whose fit says nothing across it"""
        topo = self.topo
        fs = set(faces)
        vs = {a for i in fs for e in topo.f_edges[i] for a in topo.e_verts[e] if a >= 0}
        return not any(all(f in fs for e in topo.v_edges[v] for f in topo.e_faces[e]) for v in vs)

    def _merge_free(self, regions, only: Optional[set] = None):
        """
        ⚠️ A LOFT IS ONE FACE, NOT A STACK OF OSCULATING STRIPS. test18's legs
        are lofts from a quarter ring at the foot to a rounded rectangle at
        the top, the r 1.2 rounds along their curved edges rolling-ball
        fillets between two lofts: no quadric holds any of them, and the
        seeds cover each with strips of cylinders (r 1.2, 3.8, 5.5), cones
        and little B-splines, each right to the tolerance on its few degrees
        - a leg in forty faces. The CAD has a handful of B-splines there. So
        adjacent weak regions (not exact: a cylinder exported exactly sits
        on its vertices to a few hundredths of the tolerance; or a free-form
        patch) across a smooth edge are merged when ONE filled B-spline
        (PatchFiller) holds the union - vertices within the tolerance, the
        facets within what the pieces themselves sag, the engine's cap on
        the sag - biggest first, each merged cluster trying its neighbours
        again. A junction where the curvature jumps (a round against a flat
        loft) is no B-spline's and stays as it was; a merged patch the
        engine refuses gives way to its pieces (fallback).
        ⚠️ WITH THE HOLES IN IT. The loose facets a union encloses - test17's
        window bottoms had islands of 3-12 inside their B-spline - go into
        its fit: left out, the spline over them is held by nothing, the
        patch that closes slits (_close_free) finds them off it, and the
        late fill (_fill_late) made each a B-spline of its own - a window
        bottom in eight faces. Enclosed: every neighbour in the union or the
        island, 40 facets at most, none on the mesh's border.
        only: the regions a merge has to involve (the late fill's patches,
        once the walls have taken their fans: _run); all of them if None.
        """
        if not self.allow_free or len(regions) < 2:
            return regions
        topo = self.topo
        tol = self.tol_fit

        # ⚠️ ONE FACET WIDE IS NO EVIDENCE. A strip one facet wide across a
        # test17 window bottom - every vertex on one of its two long sides -
        # fitted a sphere to 2.3e-5 (r 2.08 on one window, 2.45 on its copy,
        # a torus on the others): two samples across say nothing of the
        # curvature across. A sphere or torus with no vertex inside its
        # region (_one_wide) is weak; a cylinder's band of full-length facets
        # is held by its two circles and stays exact.
        def weak(R):
            p = R.prim
            if getattr(p, "ball", None) is not None or getattr(p, "helix", None) is not None:
                return False
            # (a tube's patch too, unless it holds its facets as a CAD's own
            # tube does: across a test17 window bottom the middle rows of the
            # round, three strips going a quarter turn round the slot, came
            # out a tube of their own at 0.45 of the tolerance and the bottom
            # stayed in three faces - its twins, where no tube held, in one.
            # test9's pipes, 0.01-0.1 of it, merged with the pieces around
            # them were refused at their coarse edge, and the pieces given
            # back last left 22 planes of mesh beside them)
            if getattr(p, "tube", None) is not None and R.rms <= 0.2 * tol:
                return False
            if p.kind == FREE:
                return True
            if p.kind not in (AXIAL, TORUS, SPHERE):
                return False
            if R.rms <= _exact_lim(R, tol) and len(R.faces) >= 8 and not (p.kind in (TORUS, SPHERE) and self._one_wide(R.faces)):
                return False
            return len(R.faces) < 60 or R.coverage * 360.0 < 45.0

        cand = [k for k, R in enumerate(regions) if weak(R)]
        if len(cand) < 2:
            return regions
        ms = MESH_SAG if MESH_SAG is not None else _measure_mesh_sag(regions, tol)
        cap = None if ms is None else 2.0 * ms + 2.0 * tol
        filler = PatchFiller(topo, tol, self.min_faces, cache=True)
        pool = _seed_pool(getattr(self, "threads", 1))
        owner = {i: k for k, R in enumerate(regions) for i in R.faces}
        rep_of = {k: k for k in cand}
        groups = {k: set(regions[k].faces) for k in cand}
        absorbed = set()  # loose facets already in a group (its holes)

        def holes(G):
            ring = {j for i in G for j in topo.adj[i] if j not in G and j not in owner and j not in absorbed}
            out_, seen = set(), set()
            for s0 in ring:
                if s0 in seen:
                    continue
                comp, st, closed = {s0}, [s0], True
                seen.add(s0)
                while st and closed:
                    x = st.pop()
                    if len(comp) > 40 or len(topo.adj[x]) < 3 or not (topo.planar[x] and 3 <= len(topo.verts[x]) <= 4):
                        closed = False
                        break
                    for y in topo.adj[x]:
                        if y in G or y in comp:
                            continue
                        if y in owner or y in absorbed:
                            closed = False
                            break
                        comp.add(y)
                        seen.add(y)
                        st.append(y)
                if closed:
                    out_ |= comp
            return out_
        members = {k: [k] for k in cand}
        sag_r = {k: float(regions[k].sag) for k in cand}

        # ⚠️ ONE ROUND IN SLICES. The seeds cut a round rolling along a curved
        # edge into osculating cylinders, cones and tori - test18's r 1.2
        # window rounds: every slice's section radius 1.2 - whose vertices
        # come in rows the interpolation can't bridge (see fit_fill): their
        # union may be fitted to the facets themselves (chords). Only such a
        # union: quadrics all, their section radius within a twenty-fifth of
        # their median (a cylinder's radius, a cone's where its facets are, a
        # torus' tube, a sphere's - test18's slices within 2.2%); a free-form
        # piece or a radius apart is no slice of the same round (test4: an
        # exact r 3 cylinder and the blend beside it; test11: an exact r 3
        # cylinder and a 4-facet r 3.35 piece beside it, 5.5% off - within a
        # tenth, they made a patch and three ellipses went).
        def round_r(q):
            p = regions[q].prim
            if p.kind == TORUS:
                return float(p.r1)
            if p.kind == SPHERE:
                return float(p.r0)
            if p.kind == AXIAL:
                c_ = np.mean([topo.cents[i] for i in regions[q].faces], axis=0)
                return float(p.r0 + p.slope * float((c_ - p.center) @ p.axis))
            return None

        rr_ = {q: round_r(q) for q in cand}

        def one_round(qs) -> bool:
            r_ = [rr_[q] for q in qs]
            if any(x is None or not x > 0.0 for x in r_):
                return False
            m_ = float(np.median(r_))
            return all(abs(x - m_) <= 0.04 * m_ for x in r_)

        # ⚠️ AND A FREE-FORM FACE WITH THE OSCULATING CYLINDER BESIDE IT. The
        # six walls of test12's tapered hexagonal hole are three pairs of
        # mirrored B-splines; the CAD tessellated four of them finely and two
        # in a few facets as long as the wall is deep, their vertices on its
        # two rims only. On those two the seeds made a cylinder of the outer
        # band (r 38-40 over 6 degrees, 11-12 facets, at 0.4 of the tolerance:
        # the surface's own curvature there), the patch took the rest, and no
        # union held: with vertices on two rows 3 mm apart the interpolation
        # swings between them - four walls in one face each, two in 26. Such
        # a union too is fitted on the facets (12x12 poles, the vertices at
        # 1.4e-3, the facets' inner points at 1.4e-2 of the 2.1e-2 they sag):
        # one free-form patch at least, and every quadric with it a cylinder
        # or cone that is neither exact (above a tenth of the tolerance: see
        # _extrusion_bands) nor a round (under 15 degrees, fewer than 60
        # facets). fit_fill still asks for points in rows before it does.
        # ⚠️ A PATCH AND ITS RIM, NOT A ROW OF BANDS. Asked of any free-form
        # piece, the swept bands of three strips along the back of the same
        # part (free-form and r 6 cylinders, by turns) went into unions the
        # engine then refused, and stayed planes: 427 -> 446 faces. The
        # free-form side is a patch (60 facets in one piece at least) and
        # the cylinders a quarter of it at most.
        def osculating(qs) -> bool:
            n_free = [len(regions[q].faces) for q in qs if regions[q].prim.kind == FREE]
            if not n_free or max(n_free) < 60:
                return False
            if 4 * sum(len(regions[q].faces) for q in qs if regions[q].prim.kind != FREE) > sum(n_free):
                return False
            for q in qs:
                R_ = regions[q]
                if R_.prim.kind == FREE:
                    continue
                if R_.prim.kind != AXIAL or getattr(R_.prim, "ball", None) is not None:
                    return False
                if not (R_.rms > _exact_lim(R_, tol, 0.1) and R_.coverage * 360.0 < 15.0 and len(R_.faces) < 60):
                    return False
            return any(regions[q].prim.kind != FREE for q in qs)

        # ⚠️ SLICES OF A ROUND ONLY WHERE NOTHING ELSE HOLDS. Fitted on the
        # facets from the first step (8/11), the union of two "slices" -
        # quadrics a twenty-fifth apart in radius - took pieces that were no
        # round's: on test17 the fans under the slots (long facets of the
        # r 21.5 outer wall, which the seeds cut into cylinders r 10 and
        # r 22-24 of 3-13 facets) and the r 2 slices at a slot's end, before
        # the slot's U round had gathered them. Each became a B-spline of its
        # own that nothing took back: the U in two faces, the slot's lower
        # contour in a dozen slivers - 348 faces on 3/11, 380 after. So the
        # merges go in two passes: the first without such unions (the U
        # takes its slices, as before), the second with them, for what is
        # left (test18's window rounds: no union without chords holds them).
        # A wall's fan merged so is still the wall's (_close_walls: chords).
        prims = {}
        by_chords = set()  # (the groups a fit on the facets merged: logged)
        cos_s = math.cos(math.radians(15.0))
        tried, n_try = set(), 0
        budget = min(1500, 300 + 2 * len(cand))
        for pass_ in (0, 1):
            for k in sorted(cand, key=lambda q: (-len(regions[q].faces), q)):
                if k not in groups:
                    continue
                while n_try < budget:
                    nb = Counter()
                    for i in groups[k]:
                        for j in topo.adj[i]:
                            q = owner.get(j)
                            if q is None or q not in rep_of or j in groups[k]:
                                continue
                            if float(topo.norms[i] @ topo.norms[j]) > cos_s:
                                nb[rep_of[q]] += 1
                    merged = False
                    # ⚠️ THE STEP'S CANDIDATES FITTED ALL AT ONCE, TAKEN IN ORDER. A
                    # merge is one B-spline fit of the union (fit_fill, 0.1-0.3 s),
                    # and a step tries the group's neighbours one after the other
                    # until one holds: on a closed section of test18's window, 766
                    # fits, 618 that didn't hold, 160 s - a third of the whole
                    # segmentation. Nothing a union reads (the groups, the facets
                    # already absorbed) changes until a merge, which ends the step:
                    # so every candidate's union is built first, the fits go to the
                    # workers together (fit_fill is a pure function of its arrays),
                    # and the results are read in the same order as before - the
                    # first that holds is the merge, the fits after it are thrown
                    # away unread (not "tried", not counted). Same merges as on one
                    # core, at the time of the slowest fit up to the one that holds.
                    todo = []
                    for r, _ in sorted(nb.items(), key=lambda x: (-len(groups[x[0]]), x[0])):
                        key = (frozenset(members[k]), frozenset(members[r]))
                        if r == k or key in tried:
                            continue
                        if only is not None and not any(q in only for q in members[k] + members[r]):
                            continue
                        union = groups[k] | groups[r]
                        union |= holes(union)
                        # (late, the loose facets in its notches too - two sides
                        # on it: a test17 window bottom and the strip along its
                        # slot edge held at 44x23 with them, at no grid without)
                        if only is not None:
                            for _ in range(3):
                                nt = {j for i in union for j in topo.adj[i] if j not in union and j not in owner and j not in absorbed
                                      and topo.planar[j] and 3 <= len(topo.verts[j]) <= 4 and sum(1 for q in topo.adj[j] if q in union) >= 2}
                                if not nt:
                                    break
                                union |= nt
                        rnd_ = one_round(members[k] + members[r]) and not osculating(members[k] + members[r])
                        if pass_ == 0 and rnd_:
                            continue
                        ch_ = rnd_ or osculating(members[k] + members[r])
                        todo.append((r, key, union, 2.0 * max(sag_r[k], sag_r[r]) + 2.0 * tol, ch_))
                    ahead = [None] * len(todo)
                    if pool is not None and len(todo) > 1:
                        for q, (r, key, union, ctol, ch_) in enumerate(todo):
                            if self.min_faces <= len(union) <= 1200:
                                G_ = sorted(union)
                                a_ = filler.whole_args(G_)
                                fu_ = None
                                if a_ is not None:
                                    try:
                                        fu_ = pool.submit(fit_fill, *a_, ctol, chords=ch_)
                                    except Exception:
                                        fu_ = None
                                ahead[q] = (G_, a_, fu_)
                    for q, (r, key, union, ctol, ch_) in enumerate(todo):
                        tried.add(key)
                        if len(union) > 1200:
                            continue
                        n_try += 1
                        if ahead[q] is None:
                            got = filler.pieces(sorted(union), ctol, cap, depth=7, chords=ch_)
                        else:
                            G_, a_, fu_ = ahead[q]
                            pr_ = None
                            if a_ is not None:
                                try:
                                    pr_ = fu_.result() if fu_ is not None else fit_fill(*a_, ctol, chords=ch_)
                                except Exception:
                                    pr_ = fit_fill(*a_, ctol, chords=ch_)
                            got = [(pr_, G_)] if filler.whole_ok(G_, pr_, ctol, cap) else []
                        if not got:
                            continue
                        pr = got[0][0]
                        # ⚠️ ONE FACE, NOT A HEAVIER ONE. On test15 the late pass
                        # merged a 6-facet corner into a 5x11 thread patch: 18x48
                        # poles, and the phases after it came out with four faces
                        # more. Two free-form patches go together late only if the
                        # union needs no more than half again the poles of the two
                        # (test17's window bottom: 54x27 for 32x41 and 12x12). (A
                        # quadric's piece is no measure: held to it, test16's torus
                        # r 23 osculating a blend stayed, 0.032 off between its
                        # vertices.)
                        if only is not None:
                            fa_ = getattr(prims.get(k, regions[k].prim), "free", None)
                            fb_ = getattr(prims.get(r, regions[r].prim), "free", None)
                            if fa_ is not None and fb_ is not None:
                                n_poles = lambda f_: int(np.prod(f_.poles.shape[:2]))
                                if n_poles(pr.free) > 1.5 * (n_poles(fa_) + n_poles(fb_)):
                                    continue
                        pr.fill = None
                        pr.merged = (ctol, cap)
                        absorbed |= union - groups[k] - groups[r]
                        groups[k] = union
                        members[k] += members[r]
                        sag_r[k] = max(sag_r[k], sag_r[r])
                        prims[k] = pr
                        if getattr(pr, "chords", False) or r in by_chords:
                            by_chords.add(k)
                        for q in members[r]:
                            rep_of[q] = k
                        del groups[r]
                        prims.pop(r, None)
                        merged = True
                        break
                    for a_ in ahead:
                        if a_ is not None and a_[2] is not None:
                            a_[2].cancel()
                    if not merged:
                        break
        if not prims:
            return regions
        out = [R for q, R in enumerate(regions) if q not in rep_of or (rep_of[q] == q and q not in prims)]
        n_in = 0
        for k, pr in prims.items():
            R_ = describe_region(pr, topo, sorted(groups[k]))
            R_.fallback = [regions[q] for q in members[k]]
            out.append(R_)
            n_in += len(members[k])
        Log.debug(f"Free-form merges: {n_in} weak regions in {len(prims)} B-spline faces ({n_try} fits tried)")
        for k in sorted(by_chords & set(prims)):
            c_ = np.mean([topo.cents[i] for i in groups[k]], axis=0)
            sl_ = ", ".join(f"{regions[q].prim.kind} r {rr_[q]:.3g} rms {regions[q].rms / tol:.2f}tol n {len(regions[q].faces)}" for q in members[k] if rr_.get(q) is not None)
            what_ = "slices of a round" if one_round(members[k]) else "pieces, a patch and the cylinders along it"
            Log.debug(f"  merged on the facets (chords): {len(members[k])} {what_}, {len(groups[k])} facets, at {np.round(c_, 2)}: {sl_}")
        return out

    def _small_rounds(self, regions):
        """
        ⚠️ HALF A ROUND IS EXACT ON ITS FOUR FACETS AND TAKES NO MORE. The
        r 4.5 rounds between the walls of test12's hexagonal hole taper a
        little: five came out a cylinder or cone of 8-10 facets, 1-2
        tolerances off their vertices; the sixth, tessellated in facets as
        long as the wall is deep, started as a cylinder on four of them, to
        0.08 of the tolerance - and the five beside it, loose, 5e-3 off
        THAT cylinder, stayed out: a region of four facets among loose ones,
        refused by the engine ("small region isolated among tessellated
        facets"), the corner left a fan of planes. Here, late, a small
        cylinder or cone (under 12 facets, no rolling ball's) is fitted
        again with the loose small facets around it that lie near it
        (twenty tolerances, normals within 20 degrees of its own, two rings):
        it keeps those the new surface holds as it holds any facet
        (within), if it still holds every one it had and they sag no deeper
        than the mesh's chords.
        """
        topo = self.topo
        tol = self.tol_fit
        ms = MESH_SAG if MESH_SAG is not None else _measure_mesh_sag(regions, tol)
        cap = None if ms is None else 2.0 * ms + 2.0 * tol
        owner = {i: k for k, R in enumerate(regions) for i in R.faces}
        cos_s = math.cos(math.radians(20.0))
        n_r = n_f = 0
        for k, R in enumerate(regions):
            p = R.prim
            if p is None or p.kind != AXIAL or not 3 <= len(R.faces) < 12 or getattr(p, "ball", None) is not None or getattr(p, "helix", None) is not None:
                continue

            def near(j):
                V = topo.verts[j]
                if j in owner or not topo.planar[j] or not 3 <= len(V) <= 4:
                    return False
                try:
                    return float(np.abs(p.dist(V)).max()) <= 20.0 * tol and abs(float(p.normal_at(topo.cents[j][None, :])[0] @ topo.norms[j])) >= cos_s
                except Exception:
                    return False

            cur = set(R.faces)
            cand = set()
            for _ in range(2):
                new = {j for i in cur | cand for j in topo.adj[i] if j not in cur and j not in cand and near(j)}
                if not new:
                    break
                cand |= new
            if not cand:
                continue
            q = None
            for _ in range(3):
                try:
                    q = refit_exact(sorted(cur | cand), topo.verts, topo.norms, topo.areas, AXIAL)
                except Exception:
                    q = None
                if q is None or prim_radius(q) > self.max_radius:
                    q = None
                    break
                keep = {j for j in cand if self.within(q, j)}
                if keep == cand:
                    break
                cand = keep
                if not cand:
                    q = None
                    break
            if q is None or not cand:
                continue
            union = sorted(cur | cand)
            if len(largest_component(union, topo.adj)) != len(union) or not all(self.within(q, i) for i in cur):
                continue
            if cap is not None and region_sag(q, topo, union) > cap:
                continue
            R2 = describe_region(q, topo, union)
            R2.note, R2.repeated, R2.fallback = R.note, R.repeated, [R]
            regions[k] = R2
            for j in cand:
                owner[j] = k
            n_r += 1
            n_f += len(cand)
        if n_r:
            Log.debug(f"Small rounds: {n_f} loose facets taken by {n_r} cylinders and cones fitted again with them")
        return regions

    def _rim_bands(self, regions):
        """
        ⚠️ THE BAND ALONG A PATCH'S RIM IS THE PATCH. A wall tessellated in
        facets as long as it is deep ends, along a rim, in a row of big
        triangles zigzagging between two rows of vertices 3 mm apart: on
        the two coarse walls of test12's hexagonal hole nineteen of them,
        57 mm2 of a wall of 165. No seed holds them (two rows are a
        cylinder's at best), the late fill can't fill them on their own (no
        vertex inside), no merge sees them (they are no region) and the
        patch beside them doesn't reach them (_close_free asks its surface,
        extrapolated, to hold their far vertices): the wall came out one
        B-spline and nineteen planes, where its four finely tessellated
        twins are one face each. Here, last, every group of loose small
        facets lying along a free-form patch - most of its smooth contact
        with that one patch, of 60 facets or more, and a quarter of it at
        most - is tried in ONE fit with it: by interpolation first, then on
        the facets themselves (fit_fill, chords="rim"), held to what the
        patch sags and to the engine's cap, with a boundary the engine can
        trim (PatchFiller.whole_ok). If the engine refuses the union, the
        patch as it was (fallback).
        """
        if not self.allow_free:
            return regions
        topo = self.topo
        tol = self.tol_fit
        ms = MESH_SAG if MESH_SAG is not None else _measure_mesh_sag(regions, tol)
        cap = None if ms is None else 2.0 * ms + 2.0 * tol
        owner = {i: k for k, R in enumerate(regions) for i in R.faces}
        loose = {i for i in range(topo.nF) if i not in owner and topo.planar[i] and 3 <= len(topo.verts[i]) <= 4}
        if not loose:
            return regions
        filler = PatchFiller(topo, tol, self.min_faces)
        cos_s = math.cos(math.radians(20.0))
        n_b = n_f = 0
        for g in sorted(_face_groups(loose, topo.adj), key=lambda x: min(x)):
            if len(g) < 2:
                continue
            nb = Counter()
            n_other = 0
            for i in g:
                for j in topo.adj[i]:
                    k = owner.get(j)
                    if k is None or float(topo.norms[i] @ topo.norms[j]) <= cos_s:
                        continue
                    p_ = regions[k].prim
                    if p_.kind == FREE and getattr(p_, "helix", None) is None and getattr(p_, "tube", None) is None and getattr(p_, "ball", None) is None:
                        nb[k] += 1
                    else:
                        n_other += 1
            if not nb:
                continue
            k = min(nb, key=lambda q: (-nb[q], q))
            K = regions[k]
            if len(K.faces) < 60 or 4 * len(g) > len(K.faces) or 2 * nb[k] < sum(nb.values()) + n_other:
                continue
            union = sorted(set(K.faces) | set(g))
            if len(union) > 1200:
                continue
            a_ = filler.whole_args(union)
            if a_ is None:
                continue
            ctol = 2.0 * float(K.sag) + 2.0 * tol
            try:
                pr = fit_fill(*a_, ctol, chords="rim")
            except Exception:
                pr = None
            if not filler.whole_ok(union, pr, ctol, cap):
                continue
            pr.fill = None
            pr.merged = (ctol, cap)
            R2 = describe_region(pr, topo, union)
            R2.fallback = [K]
            R2.note, R2.repeated = K.note, K.repeated
            regions[k] = R2
            for i in g:
                owner[i] = k
            n_b += 1
            n_f += len(g)
        if n_b:
            Log.debug(f"Rim bands: {n_f} loose facets along {n_b} free-form patches taken into them")
        return regions

    def _own_chords(self, g, regions) -> float:
        """
        ⚠️ A NEARLY FLAT FACE IS CUT IN BIG TRIANGLES, AND THEY SAG DEEPER
        THAN ANY ROUND'S. An exporter holding its chords to an angle (see
        _measure_mesh_turn) cuts a face bending on 400 mm in triangles 7 mm
        across: 0.015 mm deep, where the same part's r 2-5 rounds - all the
        exact regions there are to measure - sag 0.002, and the cap for a
        radius counts up to four times the largest one seen. The two faces
        the arm of test15 springs from, saddles of 350-950 mm radius in 13
        and 29 triangles, were refused every fill for that and stayed as
        many planes. But the facets tell it themselves: side by side they
        turn no more than the exporter's chords do.
        Returns what the facets of a loose group may sag for that reason:
        1.5 times what a chord as long as its longest side sags when turning
        as much as its facets turn against each other at most - if that is
        no more than 1.5 times the angle the exact regions' chords turn
        (2.9 degrees on test15); 0 otherwise, or with no such angle measured.
        """
        topo = self.topo
        mt = MESH_TURN if MESH_TURN is not None else _measure_mesh_turn(regions, self.tol_fit)
        if mt is None or mt[0] is None or not mt[0] > 0.0:
            return 0.0
        a_ref = 2.0 * math.acos(max(-1.0, 1.0 - min(float(mt[0]), 1.0)))
        gs = set(g)
        turn = L = 0.0
        for i in gs:
            V = topo.verts[i]
            if len(V) < 3:
                return 0.0
            L = max(L, float(np.linalg.norm(V - np.roll(V, -1, axis=0), axis=1).max()))
            for j in topo.adj[i]:
                if j in gs and j > i:
                    turn = max(turn, math.acos(min(1.0, max(-1.0, float(topo.norms[i] @ topo.norms[j])))))
        if turn <= 0.0 or turn > 1.5 * a_ref:
            return 0.0
        return 1.5 * L * turn / 8.0

    def _fill_late(self, regions):
        """
        ⚠️ FILLED LAST, OR THE REST CHANGES. The loose groups no B-spline
        holds (_loose_patches) are filled only here, once the extruded bands,
        the merges and the strips have taken what they take: filled where
        they are found, on test16 they took a facet an exact r 18 region
        would have grown into, its sag (0.044, the largest of the exact
        ones) dropped out of the mesh's chord sag, the engine's cap fell
        from 0.092 to 0.071 - and the r 18 tori and the r 20 cylinder of
        the scoop, sagging 0.08, were refused (788 faces -> 861). Each group
        is filled on its facets that are still loose, piece by piece.
        """
        todo = getattr(self, "_fill_todo", None) or []
        if not self.allow_free:
            return regions
        topo = self.topo
        # ⚠️ AND WITHIN THE ENGINE'S CAP ON THE SAG. The engine leaves out of a
        # region the facets sagging below it deeper than the mesh's chords
        # do (Engine.convert): out of test15's 173-facet piece it took 13,
        # the piece came back with a hole in it - two wires the same way
        # round, InvalidImbricationOfWires - and the whole of it stayed
        # mesh (388 -> 402 faces). The cap is the one the engine will use
        # (run_phase: the exact regions' sag, measured once), the sag the
        # engine's own (region_sag).
        ms = MESH_SAG if MESH_SAG is not None else _measure_mesh_sag(regions, self.tol_fit)
        cap = None if ms is None else 2.0 * ms + 2.0 * self.tol_fit
        owned = {i for R in regions for i in R.faces}
        filler = PatchFiller(topo, self.tol_fit, self.min_faces)
        n_p = n_f = 0
        for G, ctol in todo:
            free = {i for i in G if i not in owned and topo.verts[i].size}
            for g in _face_groups(free, topo.adj):
                own_ = self._own_chords(g, regions)
                cap_ = cap if cap is None or own_ <= 0.0 else max(cap, own_ + 2.0 * self.tol_fit)
                for pr, G2 in filler.pieces(g, max(ctol, own_ + 2.0 * self.tol_fit) if own_ > 0.0 else ctol, cap_):
                    if own_ > 0.0 and cap_ is not None:
                        pr.chord_ok = cap_
                    regions.append(describe_region(pr, topo, G2))
                    owned |= set(G2)
                    n_p += 1
                    n_f += len(G2)
        # ⚠️ AND THE LOOSE CURVED FACETS NO SECTION ASKED FOR. test17's eight
        # windows run down into the bore's floor round, and where each meets
        # it the CAD blends the window's rounds into the floor's: 40-odd
        # loose triangles a window, 200 at the bottom of the bore, in a
        # section a plane owns - never a todo group, though a filled piece
        # holds every one of them to the tolerance. Every group of loose
        # facets that are curved - small polygons (Phase A's big ones are the
        # part's planes) whose vertices are off one plane - is filled too,
        # its facets held to the mesh's own chord sag (test9: held to the
        # engine's cap, twice that, two pieces stood 0.086 mm off their
        # chords where the part's exact surfaces sag 0.054).
        if cap is not None:
            small = {i for i in range(topo.nF) if i not in owned and topo.planar[i] and 3 <= len(topo.verts[i]) <= 4}
            for g in sorted(_face_groups(small, topo.adj), key=lambda x: min(x)):
                if len(g) < self.min_faces:
                    continue
                # (curved: its vertices off one plane - coplanar ones Phase A
                # would have merged; a neighbour's normal can't tell, a
                # converted face has none in the facets' table)
                Pg = np.vstack([topo.verts[i] for i in g])
                pl_ = fit_plane(Pg)
                if pl_ is not None and float(np.abs(pl_.dist(Pg)).max()) <= 3.0 * self.tol_fit:
                    continue
                own_ = self._own_chords(g, regions)
                cap_ = cap if own_ <= 0.0 else max(cap, own_ + 2.0 * self.tol_fit)
                for pr, G2 in filler.pieces(g, max(ms, own_ + 2.0 * self.tol_fit) if own_ > 0.0 else ms, cap_):
                    if own_ > 0.0:
                        pr.chord_ok = cap_
                    regions.append(describe_region(pr, topo, G2))
                    owned |= set(G2)
                    n_p += 1
                    n_f += len(G2)
        if n_p:
            Log.debug(f"Filled corners between the rounds: {n_p} patches on {n_f} loose facets")
        self._late_fills = regions[len(regions) - n_p:] if n_p else []
        return regions

    def _tube_patches(self, regions):
        """
        The strips a quadric fit leaves on a tube that isn't one (see
        fit_tube), rebuilt as ONE B-spline face: weak cylinders and cones
        (not exact, under half a turn each, on the same side) touching each
        other - directly or across a loose facet - with axes within 15
        degrees and radii within half again, three or more of them going
        around a common axis at least a quarter turn. The common axis is a
        cone's, fitted on all their vertices. The patch keeps the facets
        whose vertices it holds within their own threshold (face_tol): a
        first fit on most of them, the facets far off it dropped, refitted,
        closer each time, until every one left holds - at least 60% of them
        (test15's arm: 140 strips, a sixth of them on the fillets at its
        root), and no more sag than the strips it replaces. Then it grows
        over the facets around it it holds (loose ones, weak regions'),
        refitted so that its domain covers them, takes the rows along the
        seams of the CAD's own faces at twice their threshold, and keeps
        its largest connected part. A region mostly taken goes, one mostly
        left out stays with the rest of its facets.
        """
        if not self.allow_free or self.only_cyl:
            return regions
        topo = self.topo
        tol = self.tol_fit
        owner = {i: k for k, R in enumerate(regions) for i in R.faces}
        cand = [k for k, R in enumerate(regions) if R.prim.kind == AXIAL and R.rms > _exact_lim(R, tol) and R.coverage < 0.5 and not R.closed_u and len(R.faces) >= self.min_faces]
        cset = set(cand)
        if len(cand) < 3:
            return regions
        cos_ax = math.cos(math.radians(15.0))
        link = defaultdict(set)
        for k in cand:
            ring = {j for i in regions[k].faces for j in topo.adj[i]}
            ring |= {j2 for j in ring if j not in owner for j2 in topo.adj[j]}
            for j in ring:
                q = owner.get(j)
                if q is None or q == k or q not in cset or abs(float(regions[k].prim.axis @ regions[q].prim.axis)) < cos_ax:
                    continue
                # (the same side of the same tube: test15's guide channel runs
                # inside the arm, parallel to it)
                ra, rb = _region_radius(regions[k]), _region_radius(regions[q])
                if regions[k].concave != regions[q].concave or not ra or not rb or max(ra, rb) > 1.5 * min(ra, rb):
                    continue
                link[k].add(q)
                link[q].add(k)
        seen, comps = set(), []
        for k in cand:
            if k in seen:
                continue
            st, comp = [k], []
            seen.add(k)
            while st:
                x = st.pop()
                comp.append(x)
                for y in link[x]:
                    if y not in seen:
                        seen.add(y)
                        st.append(y)
            if len(comp) >= 3:
                comps.append(comp)
        drop, extra = set(), []
        for comp in sorted(comps, key=lambda cc: -sum(len(regions[k].faces) for k in cc)):
            faces = sorted({i for k in comp for i in regions[k].faces})
            P = np.unique(np.round(np.vstack([topo.verts[i] for i in faces]), 9), axis=0)
            C = np.array([topo.cents[i] for i in faces])
            N = np.array([topo.norms[i] for i in faces])
            W = np.array([max(topo.areas[i], 1e-12) for i in faces])
            p0 = fit_axial(C, N, W)
            if p0 is None:
                continue
            p0 = lm_refine(p0, P) or p0
            if p0.axis is None or _arc_coverage(p0, topo, faces) < 0.25:
                continue
            sag_old = max(region_sag(regions[k].prim, topo, list(regions[k].faces)) for k in comp)
            check_tol = 2.0 * sag_old + 2.0 * tol
            where = np.round(C.mean(axis=0), 2)
            pr = None
            why = ""
            n0 = len(faces)

            def judge(q_, fs_):
                """each facet's worst vertex and its threshold (face_tol), all
                at once: one projection onto the spline instead of thousands"""
                V_ = [topo.verts[i] for i in fs_]
                M_ = [np.vstack(((x + np.roll(x, -1, axis=0)) * 0.5, x.mean(axis=0)[None, :])) for x in V_]
                dv_ = np.abs(q_.free.dist(np.vstack(V_)))
                dm_ = np.abs(q_.free.dist(np.vstack(M_)))
                cv_ = np.cumsum([0] + [len(x) for x in V_])
                cm_ = np.cumsum([0] + [len(x) for x in M_])
                res_ = np.maximum.reduceat(dv_, cv_[:-1])
                sag_ = np.maximum.reduceat(dm_, cm_[:-1])
                return res_, np.maximum(tol, np.minimum(0.5 * sag_, self.tol_grow))

            q, ft = None, None
            for it in range(4):
                # every vertex within the threshold of its facets (face_tol, as
                # the strips it replaces were judged; on the previous fit)
                vt = {}
                for n_, i in enumerate(faces):
                    f_ = float(ft[n_]) if ft is not None else tol
                    for x in np.round(topo.verts[i], 9):
                        key = tuple(x)
                        vt[key] = min(vt.get(key, math.inf), f_)
                Pk = np.array(list(vt.keys()))
                # (first most of them: a few rows at a tube's ends often
                # belong to the fillet beyond, they're dropped and refitted)
                qt, mt = ((0.85, 1.0), (0.95, 1.0), (0.99, 2.0), (0.99, 1.25))[it]
                q2 = fit_tube(Pk, p0.axis, p0.center, mt * np.array(list(vt.values())), sag_points(topo, faces), check_tol, quantile=qt)
                if q2 is None:
                    why = f"no fit with {100 * qt:.0f}% of the vertices within {mt:g} times their facets' threshold and {check_tol:.1e} inside the facets ({len(faces)} facets)"
                    break
                q = q2
                res, ft = judge(q, faces)
                # (pruned gently first: the sparse first fit is off by a few
                # thresholds where it's still wrong, not only where the facets
                # are another surface's)
                ok_ = res <= (4.0, 2.0, 1.25, 1.0)[it] * ft
                if ok_.all() and it == 3 or (res <= ft).all():
                    pr = q
                    break
                # (not yet the largest connected part: the strips may touch only
                # across loose facets, which the growth below takes in)
                faces = [i for n_, i in enumerate(faces) if ok_[n_]]
                if len(faces) < 0.6 * n0 or len(faces) < 4 * self.min_faces:
                    why = f"{n0 - len(faces)} of {n0} facets off the fit"
                    break
                if it == 3:
                    # the last fit stands; the facets it doesn't hold were just left out
                    res, ft = judge(q, faces)
                    if (res <= ft).all():
                        pr = q
                    break
                res, ft = judge(q, faces)
            if pr is None:
                Log.debug(f"  tube at {where}: no B-spline holds on {len(faces)} facets of {len(comp)} strips (axis {np.round(p0.axis, 3)}{', ' + why if why else ''})")
                continue
            # it grows over the facets around it that it holds: loose ones,
            # and those of weak regions (not exact) - the strips that didn't
            # make the group, the rows dropped on the way - then it's
            # refitted on all of it, so that the spline's domain covers what
            # it took (projected past the edge of the domain a pcurve lands a
            # millimetre off - test15), and the facets the new fit doesn't
            # hold are let go again
            weak = lambda j: j not in owner or (regions[owner[j]].rms > _exact_lim(regions[owner[j]], tol) and getattr(regions[owner[j]].prim, "ball", None) is None)
            for _ in range(3):
                fs = set(faces)
                for _ in range(50):
                    ring = sorted({j for i in fs for j in topo.adj[i] if j not in fs and weak(j)})
                    if not ring:
                        break
                    res, ft = judge(pr, ring)
                    add = [j for n_, j in enumerate(ring) if res[n_] <= ft[n_]]
                    if not add:
                        break
                    fs |= set(add)
                if len(fs) <= len(faces):
                    break
                grown = sorted(fs)
                res, ft = judge(pr, grown)
                vt = {}
                for n_, i in enumerate(grown):
                    for x in np.round(topo.verts[i], 9):
                        key = tuple(x)
                        vt[key] = min(vt.get(key, math.inf), float(ft[n_]))
                q3 = fit_tube(np.array(list(vt.keys())), p0.axis, p0.center, np.array(list(vt.values())), sag_points(topo, grown), check_tol, quantile=0.99)
                if q3 is None:
                    break
                res, ft = judge(q3, grown)
                kept_ = [i for n_, i in enumerate(grown) if res[n_] <= ft[n_]]
                if len(kept_) <= len(faces):
                    break
                pr, faces = q3, kept_
            fs = set(faces)
            # ⚠️ AND THE SEAMS OF THE CAD'S OWN FACES. test15's arm is three
            # faces joined smoothly; the vertices on the edges between them
            # lie on the CAD's approximation of those edges, 1-1.6e-3 off
            # any smooth surface through the rest (knots inserted there
            # don't help: they're scattered, not a shape) - rows of strips
            # and loose facets left along the arm. They're taken at twice
            # their threshold, inside the spline's domain, with no refit.
            for _ in range(50):
                ring = sorted({j for i in fs for j in topo.adj[i] if j not in fs and weak(j)})
                if not ring:
                    break
                res, ft = judge(pr, ring)
                add = []
                for n_, j in enumerate(ring):
                    if res[n_] > 2.0 * ft[n_]:
                        continue
                    u_, v_ = pr.free.uv(topo.verts[j])
                    if u_.min() <= pr.free.ku[0] or u_.max() >= pr.free.ku[-1] or v_.min() <= pr.free.kv[0] or v_.max() >= pr.free.kv[-1]:
                        continue
                    add.append(j)
                if not add:
                    break
                fs |= set(add)
            # one face: its largest connected part
            faces = largest_component(sorted(fs), topo.adj)
            if len(faces) < 0.6 * n0 or len(faces) < 4 * self.min_faces:
                Log.debug(f"  tube at {where}: the B-spline holds {len(fs)} facets, connected only {len(faces)} of the {n0} of {len(comp)} strips")
                continue
            fs = set(faces)
            # (a region mostly taken goes, one mostly left out stays with
            # what's left of it)
            drop |= {k for k in {owner[i] for i in fs if i in owner} if len(fs.intersection(regions[k].faces)) >= 0.5 * len(regions[k].faces)}
            extra.append(describe_region(pr, topo, faces))
            Log.debug(f"  tube at {where}: {len(comp)} strips, {len(faces)} facets -> B-spline {pr.free.poles.shape[0]}x{pr.free.poles.shape[1]}, rms {pr.rms:.1e}")
        if not extra:
            return regions
        taken = {i for R in extra for i in R.faces}
        kept = []
        for k, R in enumerate(regions):
            if k in drop:
                continue
            if taken.intersection(R.faces):
                rest = [i for i in R.faces if i not in taken]
                rest = largest_component(rest, topo.adj) if rest else []
                if len(rest) >= self.min_faces:
                    kept.append(describe_region(R.prim, topo, rest))
                continue
            kept.append(R)
        return kept + extra

    def _rolling_fillets(self, regions):
        """
        Constant-radius fillets between two curved walls (see RollingBall),
        rebuilt as ONE B-spline face each.

        The hypotheses are the pieces the quadric fit left on them: a torus
        or a cylinder whose tube radius is the ball's (each strip of such a
        fillet is osculated by one). For every pair of good walls around the
        piece, the ball of that radius is placed from the facets' normals
        (it must sit about rho from both walls), the piece's vertices are
        projected onto the rolling-ball surface, and the pair that explains
        them is kept; the radius is refined on the data, then the surface
        grows over the neighbouring facets that lie on it (vertices within
        the facet's own threshold, across the arc, normals agreeing). A
        region mostly on the fillet is dissolved into it, one only grazed by
        it keeps all its facets.
        ⚠️ WHEN THE SPINE IS A LINE OR A CIRCLE THE FILLET IS A QUADRIC (a
        cylinder, a torus): no B-spline, but the piece is rebuilt on the
        exact quadric the ball sweeps (exact_piece), not left to its own
        free fit.
        Where the CAD's B-spline strays from the ball, the pieces between
        the fillet's ends are taken in afterwards (absorb_pieces), and the
        walls' last row along such a rail goes back to its wall.
        """
        if not self.allow_free or self.only_cyl:
            return regions
        topo = self.topo
        tol_fit, tol_grow = self.tol_fit, self.tol_grow
        areas = topo.areas
        med_area = float(np.median([areas[i] for i in range(topo.nF)]))
        area = lambda fs: float(sum(areas[i] for i in fs))
        owner = {i: k for k, R in enumerate(regions) for i in R.faces}
        cos_n = math.cos(math.radians(20.0))

        def pts(fs):
            P = np.vstack([topo.verts[i] for i in fs])
            N = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in fs])
            return P, N

        def supports(fs, a_min):
            """good walls touching the piece, or touching the loose facets around it"""
            fset = set(fs)
            ring = {j for i in fs for j in topo.adj[i] if j not in fset}
            ring2 = set(ring)
            for j in ring:
                if j not in owner:
                    ring2 |= {q for q in topo.adj[j] if q not in fset}
            out = {}
            for j in ring2:
                k = owner.get(j)
                if k is not None:
                    R = regions[k]
                    if k not in dissolved and R.prim.kind != FREE and R.rms <= 2.0 * tol_fit and area(R.faces) >= a_min:
                        out[("r", k)] = R.prim
                elif areas[j] >= max(a_min, 20.0 * med_area):
                    pp = plane_prim_of_face(topo, j)
                    if pp is not None:
                        out[("p", j)] = pp
            return out

        def fit_rho(ball, P, c, lo, hi):
            """least squares on the vertices' residuals: Gauss-Newton on rho
            (derivative by a finite step), kept inside [lo, hi]"""
            r0 = ball.rho
            for _ in range(6):
                c, rr, _, oo = ball.foot(P, c)
                dh = 1e-4 * ball.rho
                ball.rho = r0 + dh
                c2, r2, _, o2 = ball.foot(P, c)
                ball.rho = r0
                m = oo & o2
                if not m.any():
                    return
                J = (r2[m] - rr[m]) / dh
                jj = float(J @ J)
                if jj < 1e-300:
                    return
                step = -float(J @ rr[m]) / jj
                r0 = min(max(r0 + step, lo), hi)
                ball.rho = r0
                if abs(step) < 1e-7 * r0:
                    return

        def facets_on(ball, kap, ids, cap=math.inf, corr=None):
            """which facets lie on the fillet: vertices within the facet's own
            threshold (half its sag, as in face_tol), across the arc, normal
            agreeing - all the facets in ONE projection"""
            ids = [i for i in ids if len(topo.verts[i]) >= 3]
            if not ids:
                return []
            Qs, own, span = [], [], []
            for i in ids:
                V = topo.verts[i]
                Q = np.vstack([V, (V + np.roll(V, -1, axis=0)) * 0.5, topo.cents[i][None, :]])
                Qs.append(Q)
                own.append(np.tile(topo.norms[i], (len(Q), 1)))
                span.append(len(V))
            Q, Nq = np.vstack(Qs), np.vstack(own)
            c, res, th, ok = ball.foot(Q, Q - kap * ball.rho * Nq)
            if corr is not None:
                res = res - corr(th, ball.spine_param(c))
            w = Q - c
            wn = np.linalg.norm(w, axis=1)
            cosn = kap * np.einsum("ij,ij->i", w, Nq) / np.maximum(wn, 1e-300)
            out, o = [], 0
            for i, nv, Qi in zip(ids, span, Qs):
                m = len(Qi)
                r, t = np.abs(res[o : o + m]), th[o : o + nv]
                good = bool(ok[o : o + m].all()) and float(t.min()) >= -0.05 and float(t.max()) <= 1.05 and cosn[o + m - 1] >= cos_n
                if good and float(r[:nv].max()) <= max(tol_fit, min(0.5 * float(r[nv:].max()), tol_grow, cap)):
                    out.append(i)
                o += m
            return out

        def grow(ball, kap, seed, blocked, cap=math.inf, corr=None):
            F = set(facets_on(ball, kap, seed, cap, corr))
            if len(F) < 0.8 * len(seed):
                return None
            seen = F | blocked
            front = list(F)
            while front:
                cand = []
                for i in front:
                    for j in topo.adj[i]:
                        if j in seen:
                            continue
                        seen.add(j)
                        if areas[j] <= 20.0 * med_area:  # a big one is a real plane of the part
                            cand.append(j)
                front = facets_on(ball, kap, cand, cap, corr)
                F |= set(front)
            return F

        def vfeet(ball, kap, F):
            """distinct vertices of F with their ball: (V, centres, residuals,
            theta); the few without a centre are left out, None if many are"""
            V = np.unique(np.round(np.vstack([topo.verts[i] for i in F]), 9), axis=0)
            Nv = np.zeros_like(V)
            vi = {tuple(p): j for j, p in enumerate(V)}
            for i in F:
                for p in np.round(topo.verts[i], 9):
                    Nv[vi[tuple(p)]] += areas[i] * topo.norms[i]
            Nv /= np.maximum(np.linalg.norm(Nv, axis=1), 1e-300)[:, None]
            c, res, th, ok = ball.foot(V, V - kap * ball.rho * Nv)
            if ok.sum() < max(0.9 * len(V), 8):
                return None, None, None, None
            return V[ok], c[ok], res[ok], th[ok]

        def correction(ball, kap, F, res, th, sv):
            """the radial correction on F's vertices (the facets' interior as
            weak data, never worse than twice the exact fillet there)"""
            Qc, Nc = interior(F)
            cc, rc, tc, okc = ball.foot(Qc, Qc - kap * ball.rho * Nc)
            if not okc.any():
                return None
            return fit_fillet_correction(_fillet_domain(ball, th, sv), th, sv, res, tc[okc], ball.spine_param(cc[okc]), rc[okc], tol_fit, 2.0 * float(np.abs(rc[okc]).max()) + 2.0 * tol_fit)

        def march(ball, V, c):
            j0 = int(np.argmin(np.linalg.norm(V - V.mean(axis=0), axis=1)))
            ball.march(c[j0], 1.5 * float(np.linalg.norm(V.max(axis=0) - V.min(axis=0))) + 2.0 * ball.rho, 0.1 * ball.rho, c, reach(c, ball.rho))

        def interior(F):
            """the facets' side midpoints and centroids, with their normals"""
            Q, Nq = [], []
            for i in F:
                Vf = topo.verts[i]
                q = np.vstack([(Vf + np.roll(Vf, -1, axis=0)) * 0.5, topo.cents[i][None, :]])
                Q.append(q)
                Nq.append(np.tile(topo.norms[i], (len(q), 1)))
            return np.vstack(Q), np.vstack(Nq)

        def reach(c, rho):
            """how far past the data's centres the spine is still needed: half a
            ball, or more where the sections are sparse (long facets)"""
            from scipy.spatial import cKDTree

            cu = np.unique(np.round(c, 7), axis=0)
            if len(cu) < 2:
                return 0.5 * rho
            d = cKDTree(cu).query(cu, k=2)[0][:, 1]
            return max(0.5 * rho, 1.5 * float(d.max()))

        def seed_core(F, fs):
            core = [i for i in fs if i in F]
            return core if core else sorted(F)

        def settle_regions(F, supp):
            """regions mostly on the fillet are dissolved, the others keep their facets"""
            cnt = Counter(owner[i] for i in F if i in owner)
            gone, keep = set(), set()
            for q, n in cnt.items():
                if q in dissolved:
                    continue
                if q not in supp and n >= 0.5 * len(regions[q].faces):
                    gone.add(q)
                else:
                    keep |= set(regions[q].faces)
            return gone, keep

        fverts = lambda i: {j for e in topo.f_edges[i] for j in topo.e_verts[e]}
        # can the engine walk the boundary of these facets?
        eng_like = types.SimpleNamespace(topo=topo)
        walks = lambda fs_: bool(fs_) and Engine.region_loops(eng_like, sorted(fs_))[0] is not None
        vfaces = defaultdict(list)  # vertex -> facets
        for i_ in range(topo.nF):
            for v_ in fverts(i_):
                vfaces[v_].append(i_)

        def holds(FL, spl):
            """the facets of FL that hold on the B-spline (face_tol, in one projection)"""
            Qv = [np.vstack([topo.verts[i], (topo.verts[i] + np.roll(topo.verts[i], -1, axis=0)) * 0.5, topo.cents[i][None, :]]) for i in FL]
            if not Qv:
                return []
            dq = np.abs(spl.dist(np.vstack(Qv)))
            ok_, o = [], 0
            for i, q in zip(FL, Qv):
                nv_ = len(topo.verts[i])
                if float(dq[o : o + nv_].max()) <= max(tol_fit, min(0.5 * float(dq[o + nv_ : o + len(q)].max()), tol_grow)):
                    ok_.append(i)
                o += len(q)
            return ok_

        def exact_piece(k, q, wall_keys):
            """
            ⚠️ THE QUADRIC OF AN ANALYTIC SPINE IS KNOWN EXACTLY: USE IT. Left
            to their own fit, test13's bore-to-floor tori came out R 11.236
            instead of 11.25 and a second piece with its axis 14 degrees off:
            seven free parameters bend to take in the first rows of the
            B-spline fillets next door (tangent there, and on test13 a CAD
            approximation a few microns off the true ball). The exact torus
            the ball sweeps between the two walls holds every facet of the
            CAD torus and none of the neighbours'. Region k takes the facets
            with every vertex within tol_fit of it (its own, loose ones, and
            those of the other pieces of the same fillet - same tube radius -
            around it); the pieces keep what is left, or dissolve.
            """
            # (a fit that already is that surface stays: it may carry a radius
            # snapped to its round value, the ball's is measured)
            if prims_same(regions[k].prim, q, tol_fit, math.cos(math.radians(0.05))):
                return False
            wallf = set(consumed)
            for kk in wall_keys:
                wallf |= set(regions[kk[1]].faces) if kk[0] == "r" else {kk[1]}
            tube = q.r1 if q.kind == TORUS else q.r0

            def piece(j):
                o_ = owner.get(j)
                return o_ is None or o_ == k or o_ in dissolved or (o_ in hyp_rho and abs(hyp_rho[o_] - tube) <= 0.1 * tube)

            # (vertices within tol_fit: the surface is exact, and half a coarse
            # facet's sag reaches into the B-spline fillet's first rows)
            on_q = lambda j: float(np.abs(q.dist(topo.verts[j])).max()) <= tol_fit
            core = [i for i in regions[k].faces if on_q(i)]
            if area(core) < 0.5 * area(regions[k].faces):
                return False
            # (and only when it holds more of the piece than the piece's own
            # fit: on test9 a ball measured 0.01 off would have traded an
            # exact o13 for an o12.98)
            p0 = regions[k].prim
            if len(core) <= sum(1 for i in regions[k].faces if float(np.abs(p0.dist(topo.verts[i])).max()) <= tol_fit):
                return False
            F, seen = set(core), set(core) | wallf
            front = list(core)
            while front:
                nxt = []
                for i in front:
                    for j in topo.adj[i]:
                        if j in seen:
                            continue
                        seen.add(j)
                        if areas[j] <= 20.0 * med_area and len(topo.verts[j]) >= 3 and piece(j) and on_q(j):
                            nxt.append(j)
                F |= set(nxt)
                front = nxt
            F = set(largest_component(sorted(F), topo.adj))
            if area(F) < 0.5 * area(regions[k].faces):
                return False
            for q2 in {owner[i] for i in F if i in owner} - {k}:
                if q2 in dissolved:
                    continue
                rest = [i for i in regions[q2].faces if i not in F]
                if len(rest) < self.min_faces:
                    dissolved.add(q2)
                    for i in rest:
                        owner.pop(i, None)
                else:
                    regions[q2] = describe_region(regions[q2].prim, topo, rest)
            for i in regions[k].faces:
                if i not in F:
                    owner.pop(i, None)
            regions[k] = describe_region(q, topo, sorted(F))
            for i in F:
                owner[i] = k
            exact_regs.add(k)
            Log.debug(f"  rolling-ball fillet at {np.round(q.center, 2)}: the exact {q.label()} of its ball takes {len(F)} facets")
            return True

        touch_cache = {}

        def wall_touch(ball, wall_keys, c_):
            """
            Does the ball centred at c_ touch both walls ON THEIR FACETS - not
            on a wall's phantom extension past its edge? Per centre: both
            contact points within max(tol_grow, 1% rho) of the wall's facets
            (exact point-to-triangle distance over the nearest ones).
            """
            from scipy.spatial import cKDTree

            lim = max(tol_grow, 0.01 * ball.rho)
            ok_ = np.ones(len(c_), bool)
            for side, kk in enumerate(wall_keys):
                if kk not in touch_cache:
                    # (the wall's own facets and, connected to them, every
                    # facet on its surface: test13's r2 round came with a
                    # five-facet sliver of its own along the stray rail)
                    Wp = ball.A if side == 0 else ball.B
                    fs_w = set(regions[kk[1]].faces if kk[0] == "r" else [kk[1]])
                    front = list(fs_w)
                    while front:
                        nxt = [j for i in front for j in topo.adj[i] if j not in fs_w and len(topo.verts[j]) >= 3 and float(np.abs(Wp.dist(topo.verts[j])).max()) <= tol_grow]
                        nxt = set(nxt)
                        fs_w |= nxt
                        front = list(nxt)
                    T = [np.stack([topo.verts[i][0], topo.verts[i][m], topo.verts[i][m + 1]]) for i in fs_w for m in range(1, len(topo.verts[i]) - 1)]
                    T = np.array(T) if T else np.zeros((0, 3, 3))
                    ctr = T.mean(axis=1)
                    rad = np.linalg.norm(T - ctr[:, None, :], axis=2).max(axis=1) if len(T) else np.zeros(0)
                    touch_cache[kk] = (T, ctr, rad, cKDTree(ctr) if len(T) else None)
                T, ctr, rad, tc = touch_cache[kk]
                if tc is None:
                    continue
                n_ = -(ball.sA if side == 0 else ball.sB) * (ball.A if side == 0 else ball.B).normal_at(c_)
                Q = c_ + ball.rho * n_
                # (candidates by bounding sphere: a wall's facets can be strips
                # far longer than the ball, their centroids far from the point)
                for m, cand in enumerate(tc.query_ball_point(Q, float(rad.max()) + lim)):
                    if not ok_[m]:
                        continue
                    cand = np.asarray(cand, int)
                    cand = cand[np.linalg.norm(ctr[cand] - Q[m], axis=1) <= rad[cand] + lim]
                    ok_[m] = len(cand) > 0 and float(_pt_tri_dist(Q[m : m + 1], T, cand[None, :])[0]) <= lim
            return ok_

        def absorb_pieces(ball, kap, F, gone, keep, supp, blocked, wall_keys):
            """
            ⚠️ THE PIECES THE GROWTH COULDN'T REACH. Where the CAD's B-spline
            strays from the true ball (test13: two of the four bore-to-slot
            fillets, 2-5e-3 off it) the growth stops at six times the
            fillet's scatter, and the pieces the quadric fit cut there - a
            23-facet cylinder r 0.995, a few loose facets - stayed as
            separate faces inside the fillet. A piece next to the fillet
            joins it when all its vertices sit on the ball (across the arc,
            within 1% of its radius: the correction then takes the
            difference) AND its ball touches both walls on their actual
            facets. Past a wall's edge the ball rolls on the wall's phantom
            extension, as close to the mesh as inside (test13: the r1
            cylinder where the chain runs on along a flat wall, the torus
            where it runs on along the floor), and what is there is another
            face.
            Returns (F, gone, keep, number of facets taken in).
            """
            # (the CAD's stray is a fraction of the ball: never past 1% of it)
            bound = min(edge_ceiling(tol_fit, self.diag), 0.01 * ball.rho)
            added, took = set(), set()
            wallf = set(blocked)
            free_ = lambda q_: q_ is None or q_ in dissolved or q_ in gone

            def on_ball(fs_):
                fs_ = [i for i in fs_ if len(topo.verts[i]) >= 3]
                if not fs_:
                    return False
                P_, N_ = pts(fs_)
                c_, r_, t_, o_ = ball.foot(P_, P_ - kap * ball.rho * N_, exact=True)
                if not o_.all() or float(t_.min()) < -0.05 or float(t_.max()) > 1.05 or float(np.abs(r_).max()) > bound:
                    return False
                if not wall_touch(ball, wall_keys, c_).all():
                    return False
                w_ = P_ - c_
                cosn_ = kap * np.einsum("ij,ij->i", w_, N_) / np.maximum(np.linalg.norm(w_, axis=1), 1e-300)
                return float(cosn_.min()) >= cos_n

            for _ in range(30):
                ring_ = {j for i in (F | added) for j in topo.adj[i]} - F - added - wallf
                units = []
                for q_ in sorted({owner.get(j) for j in ring_} - {None} - took):
                    if q_ in supp or q_ in dissolved or q_ in gone or q_ in exact_regs or regions[q_].prim.kind == FREE or area(regions[q_].faces) > area(F):
                        continue
                    units.append((q_, set(regions[q_].faces) - wallf))
                for j in sorted(ring_):
                    # (one by one also the facets an exact quadric of the
                    # chain took where the two run tangent: those between
                    # this fillet's walls are this fillet's)
                    if (free_(owner.get(j)) or owner.get(j) in exact_regs) and areas[j] <= 20.0 * med_area and len(topo.verts[j]) >= 3:
                        units.append((None, {j}))
                grew = False
                for q_, fs_ in units:
                    if fs_ and on_ball(sorted(fs_)):
                        added |= fs_
                        grew = True
                        if q_ is not None:
                            took.add(q_)
                if not grew:
                    break
            if not added:
                return F, gone, keep, 0
            for q_ in took:
                keep -= set(regions[q_].faces)
            for q_ in {owner.get(i) for i in added} & exact_regs:
                mine = {i for i in added if owner.get(i) == q_}
                rest = [i for i in regions[q_].faces if i not in mine]
                # (the quadric must still close its boundary without them)
                if len(rest) < self.min_faces or not walks(rest):
                    added -= mine
                    continue
                regions[q_] = describe_region(regions[q_].prim, topo, rest)
                for i in mine:
                    owner.pop(i)
            keep -= added
            if not added:
                return F, gone, keep, 0
            Log.debug(f"  rolling-ball fillet r {ball.rho:.4f}: {len(added)} facets ({len(took)} pieces, the rest loose) on its walls taken in")
            return F | added, gone | took, keep, len(added)

        hyp = []
        for k, R in enumerate(regions):
            p = R.prim
            if p.kind == TORUS:
                rho0 = p.r1
            elif p.kind == AXIAL and abs(p.slope) < 1e-9:
                rho0 = p.r0
            else:
                continue
            if R.closed_u or not (0.0 < rho0 <= 0.05 * self.diag) or len(R.faces) < self.min_faces:
                continue
            hyp.append((area(R.faces), k, rho0))
        hyp.sort(reverse=True)
        hyp_rho = {k: rho0 for _, k, rho0 in hyp}
        exact_regs = set()
        consumed, dissolved, out, analytic, general = set(), set(), [], set(), set()
        stolen_all, out_fl, rails = set(), [], []
        for a_w, k, rho0 in hyp:
            fs = regions[k].faces
            if k in dissolved or sum(1 for i in fs if i in consumed) > 0.5 * len(fs):
                continue
            P, N = pts(fs)
            sup = supports(fs, a_w)
            keys = list(sup)
            cands = []
            # (each wall's median distance from the ball centres, once per wall
            # and side - not once per PAIR: test16's pieces have dozens of
            # walls around them, 1.2 million medians, 38 s)
            c0s = {kap: P - kap * rho0 * N for kap in (1.0, -1.0)}
            med = {(key, kap): float(np.median(sup[key].dist(c0s[kap]))) for key in keys for kap in (1.0, -1.0)}
            for a in range(len(keys)):
                for b in range(a + 1, len(keys)):
                    A, B = sup[keys[a]], sup[keys[b]]
                    for kap in (1.0, -1.0):
                        c0 = c0s[kap]
                        mA, mB = med[(keys[a], kap)], med[(keys[b], kap)]
                        if not (0.5 * rho0 < abs(mA) < 1.5 * rho0 and 0.5 * rho0 < abs(mB) < 1.5 * rho0):
                            continue
                        ball = RollingBall(A, B, math.copysign(1.0, mA), math.copysign(1.0, mB), rho0)
                        c, res, th, ok = ball.foot(P, c0, iters=12)
                        if not ok.all() or th.min() < -0.2 or th.max() > 1.2:
                            continue
                        rm = float(np.sqrt(np.mean(res**2)))
                        if rm <= 0.05 * rho0 + tol_fit:
                            cands.append((rm, a, b, kap, ball, c))
            if not cands:
                continue
            _, a, b, kap, ball, c = min(cands, key=lambda t: t[0])
            pair = (keys[a], keys[b], kap)
            if pair in analytic:
                continue
            fit_rho(ball, P, c, 0.9 * rho0, 1.1 * rho0)
            c, _, _, okp = ball.foot(P, c)
            if pair not in general and okp.any():
                # ⚠️ A CIRCULAR SPINE IS A TORUS: find it out on the piece
                # itself, before growing anything (on test13 the bore-to-face
                # tori paid growth, correction and a long march to be thrown
                # away). Remembered per pair of walls, either way.
                cp = c[okp]
                # (strict: a short piece of a saddle curve can pass for a circle)
                ball.march(cp[int(np.argmin(np.linalg.norm(cp - cp.mean(axis=0), axis=1)))], 0.6 * float(np.linalg.norm(P.max(axis=0) - P.min(axis=0))) + ball.rho, 0.2 * ball.rho)
                if ball.spine_analytic(max(1e-6 * self.diag, 1e-8)):
                    analytic.add(pair)
                    Log.debug(f"  rolling-ball fillet at {np.round(P.mean(axis=0), 2)}: the spine is a line or a circle, left to the quadrics")
                    q = ball.spine_quadric(max(1e-6 * self.diag, 1e-8))
                    if q is not None:
                        exact_piece(k, q, (keys[a], keys[b]))
                    continue
                general.add(pair)
            supp = {kk[1] for kk in (keys[a], keys[b]) if kk[0] == "r"}
            blocked = set(consumed)
            for kk in (keys[a], keys[b]):
                blocked |= set(regions[kk[1]].faces) if kk[0] == "r" else {kk[1]}
            F = grow(ball, kap, fs, blocked)
            if F is None:
                Log.debug(f"  rolling-ball fillet r {ball.rho:.4f} from region {k}: the piece itself doesn't lie on it")
                continue
            # ⚠️ THE FACET'S THRESHOLD IS NOT ENOUGH TO STOP IT. Half the sag
            # of a coarse facet reaches tol_grow, and where the fillet runs
            # into the next one (test13: the bore-to-slot fillet meeting the
            # bore-to-face torus) the ball's surface goes on tangent and stays
            # within that for a few rows: it ate a third of the torus. Once
            # the fillet is known, its own scatter sets the limit: no vertex
            # past six times its rms.
            cap = math.inf
            for _ in range(2):
                gone, keep = settle_regions(F, supp)
                F = set(largest_component(sorted(F - keep), topo.adj))
                if len(F) < 4 * self.min_faces:
                    break
                Pf, Nf = pts(sorted(F))
                c, rr, _, oo = ball.foot(Pf, Pf - kap * ball.rho * Nf)
                fit_rho(ball, Pf, c, 0.97 * ball.rho, 1.03 * ball.rho)
                _, rr, _, oo = ball.foot(Pf, c)
                cap = max(tol_fit, 6.0 * float(np.sqrt(np.mean(rr[oo] ** 2))))
                F2 = grow(ball, kap, list(seed_core(F, fs)), blocked | keep, cap)
                if F2 is None or F2 == F:
                    break
                F = F2
            gone, keep = settle_regions(F, supp)
            F = set(largest_component(sorted(F - keep), topo.adj))
            if len(F) < 4 * self.min_faces:
                continue
            V, c, res, th = vfeet(ball, kap, F)
            if V is None:
                Log.debug(f"  rolling-ball fillet r {ball.rho:.4f} from region {k}: vertices without a ball centre")
                continue
            march(ball, V, c)
            F, gone, keep, n_in = absorb_pieces(ball, kap, F, gone, keep, supp, blocked, (keys[a], keys[b]))
            if n_in:
                V, c, res, th = vfeet(ball, kap, F)
                if V is None:
                    continue
                march(ball, V, c)
            # the correction, and the facets that hold on the corrected surface
            corr = None
            for _ in range(3):
                sv = ball.spine_param(c)
                if float(np.abs(res).max()) <= 0.5 * tol_fit:
                    break
                corr = correction(ball, kap, F, res, th, sv)
                if corr is None:
                    break
                F2 = grow(ball, kap, sorted(F), blocked | keep, cap, corr)
                if F2 is None:
                    break
                gone2, keep2 = settle_regions(F2, supp)
                F2 = set(largest_component(sorted(F2 - keep2), topo.adj))
                if F2 == F or len(F2) < len(F):
                    break
                V2 = vfeet(ball, kap, F2)
                if V2[0] is None:
                    break
                F, gone, keep = F2, gone2, keep2
                V, c, res, th = V2
                march(ball, V, c)
                corr = None  # fitted on the previous map
            sv = ball.spine_param(c)
            if corr is None and float(np.abs(res).max()) > 0.5 * tol_fit:
                corr = correction(ball, kap, F, res, th, sv)
            spl = fillet_spline(ball, _fillet_domain(ball, th, sv), 0.1 * tol_fit, corr)
            if spl is None:
                Log.debug(f"  rolling-ball fillet r {ball.rho:.4f} from region {k}: no B-spline within {0.1 * tol_fit:.1e} of it")
                continue
            pr = Prim(FREE, V.mean(axis=0), np.array([0.0, 0.0, 1.0]), 0.0, 0.0, 0.0, 0.0)
            pr.free = spl
            pr.ball = ball
            pr.corr = corr
            # the facets that hold on the B-spline (face_tol, all in one projection)
            fl = largest_component(holds(sorted(F), spl), topo.adj)
            # (and the loose facets around it that hold on it too: at the
            # corners, where the round turns into the flat wall, the ball's
            # centre is ill-conditioned and the growth never got there)
            # (only where its ball touches both walls' facets: past a wall's
            # edge the B-spline runs on tangent to the next face as closely,
            # the r1 cylinder at the flat wall)
            fls = set(fl)
            for _ in range(5):
                ring_ = {j for i in fls for j in topo.adj[i]} - fls - blocked
                add = []
                for j in sorted(ring_):
                    if (owner.get(j) is None or owner[j] in dissolved or owner[j] in gone) and areas[j] <= 20.0 * med_area and len(topo.verts[j]) >= 3:
                        P_, N_ = pts([j])
                        c_, _, t_, o_ = ball.foot(P_, P_ - kap * ball.rho * N_, exact=True)
                        if o_.all() and float(t_.min()) >= -0.05 and float(t_.max()) <= 1.05 and wall_touch(ball, (keys[a], keys[b]), c_).all():
                            add.append(j)
                add = holds(add, spl)
                if not add:
                    break
                fls |= set(add)
            fl = sorted(fls)
            if len(fl) < 4 * self.min_faces:
                Log.debug(f"  rolling-ball fillet r {ball.rho:.4f} from region {k}: {len(fl)} of {len(F)} facets hold on the B-spline")
                continue
            Pf = np.vstack([topo.verts[i] for i in fl])
            dv = np.abs(pr.dist(Pf))
            pr.rms = float(np.sqrt(np.mean(dv**2)))
            Log.debug(
                f"  rolling-ball fillet r {ball.rho:.4f} between {keys[a][0]}{keys[a][1]} {ball.A.label()} and {keys[b][0]}{keys[b][1]} {ball.B.label()}: "
                f"{len(fl)} facets ({len(gone)} regions dissolved) at {np.round(Pf.mean(axis=0), 2)}, vertices max {float(dv.max()):.1e} rms {pr.rms:.1e}, "
                f"{spl.poles.shape[0]}x{spl.poles.shape[1]} poles{'' if corr is None else f', corrected {corr.coef.shape[0]}x{corr.coef.shape[1]} max {float(np.abs(corr.coef).max()):.1e}'}"
            )
            consumed |= set(fl)
            dissolved |= gone
            out_fl.append((pr, set(fl)))
            rails.append((len(out_fl) - 1, ball, kap, spl, keys[a], keys[b]))
        # ⚠️ THE RAILS ARE THE CONTACT LINES. Near the contact the fillet
        # and its wall are tangent, so a fillet facet there is within
        # tolerance of the wall too - and the walls' facets are blocked while
        # the fillet grows. Here and there a row of fillet facets stayed with
        # the bore: the rail came out a staircase up to 0.08 mm off the
        # contact line, and the spline through it waved (test13, seen in the
        # CAD). The CAD tessellation puts its vertices ON the contact line
        # (95% of the rail's within 1e-3 mm of the ball's), so the wall's
        # facets with a vertex inside the fillet past delta, and none
        # outside, are the fillet's.
        # ⚠️ AND THE WALL IS EVERY REGION ON ITS SURFACE: test13's o19.5 bore
        # came in four pieces, only one of them the support, and the rail ran
        # inside the fillet wherever another piece held the strip.
        # ⚠️ ONLY ONCE ALL THE FILLETS ARE BUILT: done fillet by fillet, the
        # facets one took changed what the next one grew over (a small
        # fillet on test13 came out with a 7e-3 correction and broke).
        taken_all = set().union(*[f for _, f in out_fl]) if out_fl else set()
        cos_w = math.cos(math.radians(0.5))
        for idx, ball, kap, spl, key_a, key_b in rails:
            flset = out_fl[idx][1]
            delta = max(5.0 * tol_fit, 2e-3 * ball.rho)
            n_stolen = 0
            for side, kk in ((0, key_a), (1, key_b)):
                if kk[0] != "r":
                    continue
                Wp = ball.A if side == 0 else ball.B
                wall = set()
                for q, Rq in enumerate(regions):
                    if q == kk[1] or (q not in dissolved and Rq.prim.kind != FREE and prims_same(Rq.prim, Wp, tol_grow, cos_w)):
                        wall |= set(Rq.faces)
                wall -= taken_all
                for _ in range(8):
                    ring = sorted({j for i in flset for j in topo.adj[i] if j in wall and len(topo.verts[j]) >= 3})
                    if not ring:
                        break
                    Q = np.vstack([topo.verts[j] for j in ring])
                    Nq = np.vstack([np.tile(topo.norms[j], (len(topo.verts[j]), 1)) for j in ring])
                    cq, _, tq, oq = ball.foot(Q, Q - kap * ball.rho * Nq)
                    ph = ball._arc_frame(cq)[2]
                    off = (tq if side == 0 else 1.0 - tq) * ph * ball.rho
                    inside, o = [], 0
                    for j in ring:
                        m = len(topo.verts[j])
                        oo = off[o : o + m]
                        # along the rail only: a facet touching (even by a
                        # vertex) anything but this wall and this fillet is at
                        # one of its ends, where the walls meet other features
                        near = {g for v in fverts(j) for g in vfaces[v]} - {j}
                        at_end = any(g not in flset and g not in wall for g in near)
                        if not at_end and oq[o : o + m].all() and float(oo.max()) > delta and float(oo.min()) >= -delta:
                            inside.append(j)
                        o += m
                    add = holds(inside, spl)
                    if not add:
                        break
                    flset |= set(add)
                    wall -= set(add)
                    taken_all |= set(add)
                    stolen_all |= set(add)
                    n_stolen += len(add)
            if n_stolen:
                Log.debug(f"  rolling-ball fillet r {ball.rho:.4f}: {n_stolen} facets of its walls inside the contact lines taken back")
        # ⚠️ AND CHECKED AGAIN ONCE ALL THE FILLETS ARE IN: the facets one
        # fillet takes off a wall and those the next one takes can leave it
        # with a boundary the engine can't walk (a merged non-convex facet
        # between two of them on test13's o19.5 bore: "boundary can't be
        # closed"). Taken facets around any new such vertex go back.
        # (the engine's own walk decides: the direction test above is stricter
        # than its turn-around-the-vertex rule, and a merged planar facet that
        # isn't convex already fails it before anything is taken)
        if stolen_all:
            taken_now = set().union(*[f for _, f in out_fl])
            back = set()
            for q in {owner[i] for i in stolen_all if i in owner}:
                mine = set(regions[q].faces) & stolen_all
                rest = set(regions[q].faces) - taken_now
                if walks(rest) or not walks(rest | mine):
                    continue
                # piece by piece: each connected group of taken facets stays
                # taken only if the wall can still be walked without it
                cur = rest | mine
                for grp in sorted(_face_groups(mine, topo.adj), key=len, reverse=True):
                    if walks(cur - grp):
                        cur -= grp
                    else:
                        back |= grp
            for _, f in out_fl:
                mine = f & stolen_all
                if mine and not walks(f) and walks(f - mine):
                    back |= mine
            if back:
                for _, f in out_fl:
                    f -= back
                stolen_all -= back
                Log.debug(f"  rolling-ball fillets: {len(back)} facets taken off the walls given back (they left a boundary the engine can't walk)")
        # ⚠️ THE SHORT STRAIGHT PIECE BETWEEN TWO FILLETS. Where test13's
        # bore-to-slot fillet chain runs along the slot's flat wall, the CAD
        # has a 0.18 mm2 r1 cylinder - the ball rolling between the bore and
        # the plane, on a straight spine. Its 7 facets are too few for any
        # seed (fragment filters), and they stayed as planar scraps between
        # two B-spline fillets. A loose group touching a rolling-ball fillet
        # is tried with the ball of that fillet between the walls around it:
        # if every vertex is on it and its spine is a line or a circle, the
        # group becomes that exact cylinder or torus.
        fil_faces = set().union(*[f for _, f in out_fl]) if out_fl else set()
        held = set(fil_faces)
        for q, Rq in enumerate(regions):
            if q not in dissolved:
                held |= set(Rq.faces)
        fil_of = {i: n for n, (_, f) in enumerate(out_fl) for i in f}
        # (a big planar face is a real plane of the part: a wall, not a scrap)
        loose = {i for i in range(topo.nF) if i not in held and len(topo.verts[i]) >= 3 and areas[i] <= 20.0 * med_area}
        extra = []
        for grp in _face_groups(loose, topo.adj):
            nbf = {fil_of[j] for i in grp for j in topo.adj[i] if j in fil_of}
            if not nbf or len(grp) > 60:
                continue
            G = sorted(grp)
            P, N = pts(G)
            sup = supports(G, area(G))
            keys_g = list(sup)
            best = None
            for rho in sorted({out_fl[n][0].ball.rho for n in nbf}):
                c0s = {kap: P - kap * rho * N for kap in (1.0, -1.0)}
                med = {(key, kap): float(np.median(sup[key].dist(c0s[kap]))) for key in keys_g for kap in (1.0, -1.0)}
                for ia in range(len(keys_g)):
                    for ib in range(ia + 1, len(keys_g)):
                        A, B = sup[keys_g[ia]], sup[keys_g[ib]]
                        for kap in (1.0, -1.0):
                            c0 = c0s[kap]
                            mA, mB = med[(keys_g[ia], kap)], med[(keys_g[ib], kap)]
                            if not (0.5 * rho < abs(mA) < 1.5 * rho and 0.5 * rho < abs(mB) < 1.5 * rho):
                                continue
                            ball = RollingBall(A, B, math.copysign(1.0, mA), math.copysign(1.0, mB), rho)
                            c, res, th, ok = ball.foot(P, c0, iters=20)
                            # facet by facet: a merged planar facet can run past
                            # the piece's end onto the next fillet (test13: a
                            # quad across the r1 cylinder's end) - it stays loose
                            good_v = ok & (th >= -0.1) & (th <= 1.1) & (np.abs(res) <= tol_fit)
                            on, o = [], 0
                            for i in G:
                                m = len(topo.verts[i])
                                if good_v[o : o + m].all():
                                    on.append(i)
                                o += m
                            on = largest_component(on, topo.adj) if on else []
                            a_on = area(on)
                            if len(on) >= 3 and a_on >= 0.5 * area(G) and (best is None or a_on > best[0]):
                                best = (a_on, ball, on, kap)
            if best is None:
                Log.debug(f"  rolling-ball junction at {np.round(P.mean(axis=0), 2)}: {len(G)} loose facets, walls {[f'{k_[0]}{k_[1]} {sup[k_].label()}' for k_ in keys_g]}: no ball sits on them")
                continue
            _, ball, G, kap = best
            P, N = pts(G)
            c, _, _, _ = ball.foot(P, P - kap * ball.rho * N, iters=20)
            ext = float(np.linalg.norm(P.max(axis=0) - P.min(axis=0)))
            ball.march(c[int(np.argmin(np.linalg.norm(c - c.mean(axis=0), axis=1)))], 2.0 * ext + ball.rho, 0.1 * ball.rho)
            q = ball.spine_quadric(max(1e-6 * self.diag, 1e-8))
            if q is None:
                Log.debug(f"  rolling-ball junction at {np.round(P.mean(axis=0), 2)}: {len(G)} loose facets on a ball r {ball.rho:.4f}, but its spine isn't a line or a circle")
                continue
            dq = np.abs(q.dist(P))
            if float(dq.max()) > tol_fit or not all(self.within(q, i) for i in G):
                Log.debug(f"  rolling-ball junction at {np.round(P.mean(axis=0), 2)}: {q.label()} off by {float(dq.max()):.1e}")
                continue
            q.rms = float(np.sqrt(np.mean(dq**2)))
            extra.append(describe_region(q, topo, G))
            Log.debug(f"  rolling-ball junction at {np.round(P.mean(axis=0), 2)}: {len(G)} loose facets are a {q.label()} (vertices max {float(dq.max()):.1e})")
        # ⚠️ AND THE WALL'S LAST ROW, WHERE THE CAD'S EDGE STRAYS. The rail
        # of an approximated fillet is the CAD's own edge curve, and on
        # test13 two of them run up to 4.3e-3 off the r2 round they lie on
        # (the other two within 7e-5): the round's facets along that
        # stretch have one vertex off its surface, the quadric fit left them
        # out, and they stayed planar scraps or a cylinder r 1.815 of their
        # own between the round and the fillet. A loose group (or a small
        # region) on the wall's side of a rail joins the wall when every
        # vertex is on it, or is a vertex of the fillet's facets lying on the
        # fillet and within tol_grow of the wall: the edge between the two
        # faces runs through those vertices anyway.
        if rails:
            held2 = set(held) | {i for R in extra for i in R.faces}
            fil_v = {}
            for idx, ball, kap, spl, key_a, key_b in rails:
                for i in out_fl[idx][1]:
                    for v_ in fverts(i):
                        fil_v.setdefault(v_, set()).add(idx)
            n_back = 0
            for idx, ball, kap, spl, key_a, key_b in rails:
                flset = out_fl[idx][1]
                for kk in (key_a, key_b):
                    if kk[0] != "r" or kk[1] in dissolved:
                        continue
                    w = kk[1]
                    W = regions[w]
                    wset = set(W.faces)
                    small = {q for q, Rq in enumerate(regions) if q != w and q not in dissolved and q not in exact_regs and Rq.prim.kind != FREE
                             and area(Rq.faces) <= 0.1 * area(W.faces) and any(j in wset for i in Rq.faces for j in topo.adj[i])}
                    pool = {i for i in range(topo.nF) if i not in held2 and len(topo.verts[i]) >= 3 and areas[i] <= 20.0 * med_area}
                    pool |= {i for q in small for i in regions[q].faces}
                    pool -= flset

                    def fits_wall(i):
                        for v_ in fverts(i):
                            d_ = abs(float(W.prim.dist(topo.vpos[v_][None, :])[0]))
                            if d_ <= tol_fit:
                                continue
                            if d_ <= tol_grow and idx in fil_v.get(v_, ()) and abs(float(spl.dist(topo.vpos[v_][None, :])[0])) <= tol_fit:
                                continue
                            return False
                        return True

                    for grp in _face_groups(pool, topo.adj):
                        if not any(j in wset for i in grp for j in topo.adj[i]) or not any(j in flset for i in grp for j in topo.adj[i]):
                            continue
                        owners_ = {owner.get(i) for i in grp} - {None}
                        if any(q not in small for q in owners_ if q not in dissolved):
                            continue
                        if any(set(regions[q].faces) - grp for q in owners_ if q in small):
                            continue
                        if not all(fits_wall(i) for i in grp):
                            continue
                        new = sorted(wset | grp)
                        if not walks(new):
                            continue
                        regions[w] = describe_region(W.prim, topo, new)
                        W, wset = regions[w], set(new)
                        for q in owners_:
                            if q in small:
                                dissolved.add(q)
                        for i in grp:
                            owner[i] = w
                        held2 |= grp
                        n_back += len(grp)
            if n_back:
                Log.debug(f"  rolling-ball fillets: {n_back} facets along the rails back to their wall")
        out = [describe_region(pr, topo, sorted(f)) for pr, f in out_fl] + extra
        if not out:
            return regions
        Log.debug(f"Rolling-ball fillets: {len(out)} B-spline faces in place of {len(dissolved)} regions")
        taken = {i for R in out for i in R.faces}
        kept = []
        for k, R in enumerate(regions):
            if k in dissolved:
                continue
            if any(i in taken for i in R.faces):
                fs = [i for i in R.faces if i not in taken]
                if len(fs) < self.min_faces:
                    continue
                R = describe_region(R.prim, topo, fs)
            kept.append(R)
        return kept + out

    def _extrusion_bands(self, regions):
        """
        Unclaimed planar facets that are strips of an EXTRUDED outline
        (see fit_extrusion): neighbors meeting at 0.3-30 degrees along a
        crease, all the creases parallel to one direction d (within 3
        degrees) and every facet's normal perpendicular to it. Each band
        becomes one free-form face swept along d; a band that doesn't fit
        is cut where its curvature jumps (see kink: a real corner of the
        outline, the tip of a letter, the end of a fillet) and the pieces
        are tried again.

        ⚠️ THE CYLINDERS ON A SPLINE OUTLINE ARE ITS PIECES, NOT ITS FACES.
        test14's walls are extruded splines (5,130 of its 8,041 mm2 of
        B-spline faces are exact extrusions), tessellated in strips a degree
        or two apart: four strips of a spline whose radius drifts from 20 to
        24 mm sit on SOME cylinder within the tolerance, so the seeds made a
        ø45.9 cylinder of seven strips in the middle of a wall, and the loose
        strips on either side became two more cylinders and a few planes -
        one CAD face in six pieces. So the band also runs through the
        cylinders along d that aren't exact (rms above a tenth of the
        tolerance: test14's sat at a fifth; a real arc of the sketch sits on
        its cylinder to the mesh's rounding - test4's r1 rounds at 0.05-0.085,
        and taking them in cost a CAD face). The band is fitted with them
        and without them, and kept with them only if it ends up in two faces
        fewer at least; each swept piece carries the regions it replaced,
        converted instead if the engine rejects it.
        """
        if self.only_cyl:
            return regions
        topo = self.topo
        claimed = {i for R in regions for i in R.faces}
        owner = {i: k for k, R in enumerate(regions) for i in R.faces}
        soft = {
            k
            for k, R in enumerate(regions)
            if R.prim.kind == AXIAL and abs(R.prim.slope) < 1e-3 and getattr(R.prim, "ball", None) is None and R.rms > _exact_lim(R, self.tol_fit, 0.1)
        }
        # ⚠️ AND THE SPHERES THROUGH A WALL'S TWO RIMS. The inner walls of
        # test15's engraved "8" and of its degree sign are closed loops of
        # strips 1 mm tall, not quite circles: two rims that close to equal
        # circles 1 mm apart lie on a sphere (r 1.93 for rims of r 1.87), and
        # the seeds made spheres of them - 92, 59, 31 strips, 2-3
        # tolerances off the vertices, standing 0.065 off the strips halfway
        # up - which the engine refused at their edges: three loops left in
        # seventy planes, where the outer walls of the same letters are
        # swept faces. A sphere or torus that isn't exact, one facet wide
        # (_one_wide: no vertex inside it, nothing said across) and all flat
        # strips is soft too.
        # ⚠️ ...IF THE WHOLE OF IT IS A SWEPT WALL. The narrow ring under
        # test17's top rim is such a torus too, one facet wide - but a ring
        # round an axis, its strips leaning in: soft, the bands took the
        # stretch of it whose creases happened to run within three degrees
        # of each other, and what was one face between two circles came out
        # in four, the circle r 14.56 in four arcs of four radii and a lens
        # of a face across it. A wall of a letter is swept along ONE
        # direction: every crease between its strips runs along it and every
        # strip's normal is square to it (the bands' own rule, asked here of
        # the region whole).
        cos3_, sin3_ = math.cos(math.radians(3.0)), math.sin(math.radians(3.0))

        def swept_whole(faces) -> bool:
            fs = set(faces)
            dd = []
            for i in fs:
                for j in topo.adj[i]:
                    if j > i and j in fs:
                        c = np.cross(topo.norms[i], topo.norms[j])
                        n = float(np.linalg.norm(c))
                        if n > math.sin(math.radians(0.3)):
                            dd.append(c / n)
            if len(dd) < 2:
                return False
            D = np.array(dd)
            D = D * np.where(D @ D[0] >= 0.0, 1.0, -1.0)[:, None]
            d = D.mean(axis=0)
            n = float(np.linalg.norm(d))
            if n <= 0.0:
                return False
            d /= n
            return bool((np.abs(D @ d) >= cos3_).all()) and all(abs(float(topo.norms[i] @ d)) <= sin3_ for i in fs)

        soft |= {
            k
            for k, R in enumerate(regions)
            if R.prim.kind in (SPHERE, TORUS) and getattr(R.prim, "ball", None) is None and R.rms > _exact_lim(R, self.tol_fit, 0.1)
            and all(topo.planar[i] and 3 <= len(topo.verts[i]) <= 4 for i in R.faces) and self._one_wide(R.faces) and swept_whole(R.faces)
        }
        cand = [i for i in range(topo.nF) if (i not in claimed or owner[i] in soft) and topo.planar[i] and len(topo.verts[i]) >= 3]
        cset = set(cand)
        c_lo, c_hi = math.cos(math.radians(30.0)), math.cos(math.radians(0.3))
        cos3, sin3 = math.cos(math.radians(3.0)), math.sin(math.radians(3.0))
        crease = {}
        for i in cand:
            ni = topo.norms[i]
            for j in topo.adj[i]:
                if j <= i or j not in cset:
                    continue
                c = float(ni @ topo.norms[j])
                if c_lo <= c <= c_hi:
                    dd = np.cross(ni, topo.norms[j])
                    crease[(i, j)] = (dd / np.linalg.norm(dd), math.acos(min(1.0, c)))
        if not crease:
            return regions
        nb = defaultdict(list)
        for (i, j), (dd, th) in crease.items():
            nb[i].append((j, dd, th))
            nb[j].append((i, dd, th))
        # ⚠️ A SHALLOW CREASE HAS NO DIRECTION. test9's outer rim is a wall
        # one facet tall whose lower rim runs downhill: the strips come in
        # pairs of triangles, one dead vertical, the other leaning 0.3-1.4
        # degrees. Between two strips 0.7-1.7 degrees apart that lean is as
        # big as the turn, and n_a x n_b swung 25-65 degrees off the wall's
        # axis: the band broke at every leaning triangle, and the rim came
        # out in planes, triangles and small splines. Under 3 degrees the
        # crease only has to join two strips square to d (the strips'
        # own rule); the direction is read from the sharper creases, each
        # weighted by its turn.
        # ⚠️ ...AND A BAND GROWN THAT WAY ONLY REPLACES THE STRICT ONES WHEN
        # IT ENDS UP IN FEWER FACES. On a rolling-ball fillet (test13) the
        # same noise sits on creases 3-10 degrees off d: relaxed, they grew
        # bands of 30-50 strips over the round that failed and were cut into
        # cylinders (57 -> 61 faces, arcs lost; test16/17 +2..+22). Locally
        # the two are the same thing (dd is the shared edge, never anything
        # else): only the outcome tells them apart. The strict bands run
        # first, as they always did; a relaxed band is fitted afterwards and
        # kept where it takes every strict piece it touches and leaves fewer
        # faces behind. It only joins two or more swept faces that are already
        # there into fewer: on strips no strict band took, 3-7 of them made a
        # spline each and the round they belonged to came out in more pieces
        # (test16 +6); stretching a single strict face over its loose
        # neighbours cost test12 27 faces downstream.
        shallow = math.radians(3.0)

        def along(dd, th, d0, relax) -> bool:
            return (relax and th < shallow) or abs(float(dd @ d0)) >= cos3

        def grow_bands(allowed, relaxed=False):
            done = set()
            bands_ = []
            # a relaxed seed has to say where d is: the sharp creases first,
            # and a band seeded on a shallow one stays strict
            key = (lambda kv: (kv[1][1] < shallow, -(topo.areas[kv[0][0]] + topo.areas[kv[0][1]]))) if relaxed else (lambda kv: -(topo.areas[kv[0][0]] + topo.areas[kv[0][1]]))
            for (i, j), (d0, th0) in sorted(crease.items(), key=key):
                if i in done or j in done or i not in allowed or j not in allowed:
                    continue
                relax = relaxed and th0 >= shallow
                g = {i, j}
                st = [i, j]
                while st:
                    a = st.pop()
                    for b, dd, th in nb[a]:
                        if b in g or b in done or b not in allowed:
                            continue
                        if along(dd, th, d0, relax) and abs(float(topo.norms[b] @ d0)) <= sin3:
                            g.add(b)
                            st.append(b)
                if len(g) >= 3:
                    done |= g
                    bands_.append((g, d0))
            return bands_

        out = []

        def links(g):
            return [(k, v[1]) for k, v in crease.items() if k[0] in g and k[1] in g]

        lean = [False]

        def fit_once(g, d0, cut):
            fs = sorted(g)
            # the extrusion direction: the band's creases averaged (sign-aligned);
            # in a relaxed band only the creases along d0, weighted by their turn
            if lean[0]:
                ds = [crease[k][0] * (th if float(crease[k][0] @ d0) >= 0 else -th) for k, th in links(g) if k not in cut and abs(float(crease[k][0] @ d0)) >= cos3]
                d = np.sum(ds, axis=0) if ds else d0
            else:
                ds = [crease[k][0] * (1.0 if float(crease[k][0] @ d0) >= 0 else -1.0) for k, _ in links(g) if k not in cut]
                d = np.mean(ds, axis=0) if ds else d0
            d = d / np.linalg.norm(d)
            P = np.vstack([topo.verts[i] for i in fs])
            Nrep = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in fs])
            # a strip is a chord of the profile: its interior sits the chord's
            # sag (w * angle / 8 on an arc) inside the true surface; twice that
            ang = defaultdict(float)
            for (a, b), th in links(g):
                if (a, b) not in cut:
                    ang[a] = max(ang[a], th)
                    ang[b] = max(ang[b], th)
            sag = 0.0
            width = {}
            for i in fs:
                V = topo.verts[i] - np.outer(topo.verts[i] @ d, d)
                w = float(np.max(np.linalg.norm(V[:, None, :] - V[None, :, :], axis=2)))
                width[i] = w
                sag = max(sag, w * ang[i] / 8.0)
            # ⚠️ ...BUT NEVER PAST THE EDGE CEILING. On test9's big walls the
            # strips are 11 mm wide: their chords sit 0.1-0.2 mm inside the
            # curve, the spline through the vertices took all of it, and the
            # rims came out with 0.14 mm tolerances. That coarse, the mesh
            # doesn't say where the wall is: it stays as it was.
            # ⚠️ ...TWO CEILINGS WHERE THE CHORDS THEMSELVES SAG PAST ONE, AS
            # FOR THE HINTS. test9's rim is a wall one facet tall cut in
            # strips 5.7 mm wide, 2.3-2.7 degrees apart: their chords sit
            # 0.033 mm inside the curve, one ceiling is 0.0296 - no surface
            # through the vertices could pass - and every strip stayed a plane
            # of its own (refit/contours.py's hints get HINT_DEV = 2 ceilings
            # off the facets). ONLY THERE: two ceilings everywhere let test2's
            # two bands of fine strips (sag under one) grow into one of 17
            # the B-Rep refused - 83 -> 95 faces, 40 polylines more.
            ceiling = edge_ceiling(self.tol_fit, self.diag)
            if sag > ceiling:
                ceiling *= SWEEP_CEILINGS
            pr = fit_extrusion(P, Nrep, d, self.tol_fit, check=sag_points(topo, fs, dense=True), check_tol=min(2.0 * sag + 2.0 * self.tol_fit, ceiling), max_radius=self.max_radius, spline=self.allow_free)
            return pr, fs, P, d, sag, width

        def chain_of(fs, live):
            """The band's strips in order along the profile; None if not a chain."""
            sfs = set(fs)
            adj_ = defaultdict(list)
            for (a_, b_), th in live:
                if a_ in sfs and b_ in sfs:
                    adj_[a_].append(b_)
                    adj_[b_].append(a_)
            if not adj_ or any(len(v) > 2 for v in adj_.values()):
                return None
            ends = [i for i, v in adj_.items() if len(v) == 1]
            if len(ends) != 2:
                return None
            chain = [ends[0]]
            while len(chain) < len(adj_):
                nx = [j for j in adj_[chain[-1]] if j not in chain[-2:-1]]
                if not nx or nx[0] in chain:
                    return None
                chain.append(nx[0])
            return chain

        def kink(fs, live, d, width):
            """
            ⚠️ CUT WHERE THE CURVATURE JUMPS, NOT AT THE SHARPEST CREASE. On
            an outline whose radius drifts from 20 to 24 mm the strips meet at
            1-5 degrees, the widest strips at the widest angles: cutting at
            the sharpest crease split test14's wall in the middle of a smooth
            stretch, again and again, into six pieces - while what kept the
            band from fitting was a 2 mm fillet at one end (curving the other
            way) and a reversed 1.4-degree crease (two CAD faces meeting at a
            corner of 4 degrees) where the turns run +2.3, +2.4. Along the
            strips' chain each crease's signed curvature (turn over the mean
            width of its two strips) is compared with its neighbours'; the
            crease that departs most is cut. None if the band isn't a chain.
            """
            chain = chain_of(fs, live)
            if chain is None or len(chain) < 3:
                return None
            k_ = []
            for a_, b_ in zip(chain[:-1], chain[1:]):
                na, nb_ = topo.norms[a_], topo.norms[b_]
                th = math.acos(max(-1.0, min(1.0, float(na @ nb_))))
                sg = 1.0 if float(np.cross(na, nb_) @ d) >= 0.0 else -1.0
                k_.append(sg * th / max(0.5 * (width[a_] + width[b_]), 1e-9))
            best, kb = -1.0, None
            for m in range(len(k_)):
                nbk = [k_[j] for j in (m - 1, m + 1) if 0 <= j < len(k_)]
                dev = abs(k_[m] - sum(nbk) / len(nbk))
                if dev > best:
                    a_, b_ = chain[m], chain[m + 1]
                    best, kb = dev, (min(a_, b_), max(a_, b_))
            return kb

        def fit_band(g, d0, cut, depth, out):
            if len(g) < 3:
                return
            # ⚠️ A PLANE WITH TWO SLIVERS ON ITS RIM IS NOT A SWEPT FACE. On
            # test14's side a 485 mm2 face Phase A had already made planar
            # met two 0.4 mm2 slivers of the round along it, at 0.8 and 2.4
            # degrees: three "strips", a profile that bends only in the
            # slivers, within the tolerance - and the plane came out a 8x4
            # B-spline. A polygon Phase A merged (five vertices or more: a
            # strip of the tessellation has three or four) carrying twenty
            # times the area of all the other strips together is the face;
            # the rest is tried without it. (Four times, and any strip, took
            # ten good bands off test9's spline walls: one wide strip of a
            # flat stretch and two narrow ones of the bend, 884 -> 890.)
            ar = {i: float(topo.areas[i]) for i in g}
            i_big = max(ar, key=ar.get)
            if len(topo.verts[i_big]) >= 5 and ar[i_big] > 20.0 * (sum(ar.values()) - ar[i_big]):
                cut = cut | {k for k, _ in links(g) if i_big in k}
                g = set(g) - {i_big}
                nb_ = defaultdict(set)
                for (a_, b_), _ in links(g):
                    if (a_, b_) not in cut:
                        nb_[a_].add(b_)
                        nb_[b_].add(a_)
                for c in _face_groups(g, nb_):
                    if len(c) >= 3:
                        fit_band(set(c), d0, cut, depth + 1, out)
                return
            pr, fs, P, d, sag, width = fit_once(g, d0, cut)
            if pr is not None and pr.kind == FREE and sag > edge_ceiling(self.tol_fit, self.diag):
                # ⚠️ A SPLINE THE SECOND CEILING LET THROUGH MAY BE TWO ARCS.
                # test9's bottom wall: r 248.5 then r 381.8, three strips each,
                # one B-spline over both. The curvature steps there, and kink()
                # (departure from the neighbours) peaks BESIDE a step - it cut
                # 4 + 2. Every cut of the chain leaving three strips or more a
                # side is tried; the two pieces are kept only if both are
                # analytic, the best by vertex rms.
                ch = chain_of(fs, [(k, th) for k, th in links(g) if k not in cut])
                best = None
                if ch is not None and len(ch) == len(fs) and len(ch) >= 6:
                    for m in range(3, len(ch) - 2):
                        kb = (min(ch[m - 1], ch[m]), max(ch[m - 1], ch[m]))
                        pa, fa = fit_once(set(ch[:m]), d, cut | {kb})[:2]
                        if pa is None or pa.kind == FREE:
                            continue
                        pb, fb = fit_once(set(ch[m:]), d, cut | {kb})[:2]
                        if pb is None or pb.kind == FREE:
                            continue
                        sc_ = pa.rms * len(fa) + pb.rms * len(fb)
                        if best is None or sc_ < best[0]:
                            best = (sc_, [(pa, fa), (pb, fb)])
                if best is not None:
                    Log.debug(f"  extruded band at {np.round(P.mean(axis=0), 2)}: two arcs {[f'{p_.r0:.2f}' for p_, _ in best[1]]}, not one spline")
                    out.extend(best[1])
                    return
            if pr is not None:
                if Log.level <= 10:
                    chk = sag_points(topo, fs)
                    Log.debug(f"  extruded band: {pr.label()}{f' r {pr.r0:.4f}' if pr.kind == AXIAL else ''} on {len(fs)} strips, d {np.round(d, 3)}, at {np.round(P.mean(axis=0), 2)}, vertices {float(np.abs(pr.dist(P)).max()):.1e}, inside the strips {float(np.abs(pr.dist(chk)).max()):.1e} (chord sag estimate {sag:.1e})")
                out.append((pr, fs))
                return
            if depth >= 12:
                return
            live = [(k, th) for k, th in links(g) if k not in cut]
            if not live:
                return
            # ⚠️ A STRAIGHT STRETCH IS A PLANE, NOT PART OF THE CURVE. A
            # letter's outline runs straight, then bends: the tessellator
            # makes the straight stretch ONE wide strip (a real planar face
            # of the CAD) and the bend a row of narrow ones. A cubic through
            # both overshoots along the straight chord by a tenth of a
            # millimeter and the whole band failed (test8's "3 mm": 5 strips,
            # one 1.45 mm wide next to four of 0.15). The strip far wider than
            # the others leaves the band first; only then the sharpest crease.
            i_w = max(fs, key=lambda i: width[i])
            others = [w for i, w in width.items() if i != i_w]
            if len(fs) >= 4 and others and width[i_w] > 3.0 * float(np.median(others)):
                cut2 = cut | {k for k, _ in live if i_w in k}
                g = set(g) - {i_w}
                live = [(k, th) for k, th in live if i_w not in k]
            else:
                k_max = kink(fs, live, d, width)
                if k_max is None:
                    k_max = max(live, key=lambda t: t[1])[0]
                cut2 = cut | {k_max}
            # connected pieces over the creases left
            par = {i: i for i in g}

            def find(a):
                while par[a] != a:
                    par[a] = par[par[a]]
                    a = par[a]
                return a

            for (a, b), _ in live:
                if (a, b) not in cut2:
                    par[find(a)] = find(b)
            comps = defaultdict(set)
            for i in g:
                comps[find(i)].add(i)
            for c in comps.values():
                fit_band(c, d, cut2, depth + 1, out)

        # the loose strips, as they always were
        loose = {i for i in cand if i not in owner}
        for g, d0 in grow_bands(loose):
            fit_band(g, d0, frozenset(), 0, out)
        lean[0] = True
        for g, d0 in grow_bands(loose, relaxed=True):
            old = [(p_, f_) for p_, f_ in out if g.intersection(f_)]
            if len(old) < 2 or any(not g.issuperset(f_) for _, f_ in old):
                continue
            new = []
            fit_band(g, d0, frozenset(), 0, new)
            if not new or len(new) >= len(old):
                continue
            cov_new = {i for _, fs in new for i in fs}
            cov_old = {i for _, fs in old for i in fs}
            n_new = len(new) + sum(1 for i in g if i not in cov_new)
            n_old = len(old) + sum(1 for i in g if i not in cov_old)
            if n_new >= n_old:
                continue
            Log.debug(f"  relaxed band at {np.round(np.mean([topo.cents[i] for i in g], axis=0), 2)}: {n_old} faces -> {n_new}")
            out = [(p_, f_) for p_, f_ in out if not g.intersection(f_)] + new
        lean[0] = False
        # then the bands through the cylinders: kept only where they end up
        # in two faces fewer at least than the cylinders plus what the loose
        # strips gave (one less isn't worth a swept face in place of a
        # cylinder - test6, 3 -> 2, and 0.0104 off the mesh where the
        # cylinder was 0.008); never touching a piece that runs outside them
        dissolved = set()
        fallback = {}
        for g, d0 in (grow_bands(cset) if soft else []):
            sk = {owner[i] for i in g if i in owner}
            if not sk or sk & dissolved:
                continue
            old = [(p_, f_) for p_, f_ in out if g.intersection(f_)]
            if any(not g.issuperset(f_) for _, f_ in old):
                continue
            new = []
            fit_band(g, d0, frozenset(), 0, new)
            cov_new = {i for _, fs in new for i in fs}
            cov_old = {i for _, fs in old for i in fs}
            rest = [k for k in sk if any(i not in cov_new for i in regions[k].faces)]
            n_new = len(new) + sum(1 for i in g if i not in owner and i not in cov_new) + len(rest)
            n_old = len(old) + sum(1 for i in g if i not in owner and i not in cov_old) + len(sk)
            if not new or n_new > n_old - 2:
                continue
            Log.debug(f"  extruded band through {len(sk)} cylinders at {np.round(np.mean([topo.cents[i] for i in g], axis=0), 2)}: {n_old} faces -> {n_new}")
            # each piece keeps what it replaces: the engine may still reject
            # a swept face (test4: a 32x4 spline whose rims stay 3e-2 off
            # it), and the cylinders must not be lost
            for pr_, fs_ in new:
                sf = set(fs_)
                fallback[tuple(fs_)] = [regions[k] for k in sk if sf.intersection(regions[k].faces)] + [describe_region(p_, topo, f_) for p_, f_ in old if sf.intersection(f_)]
            out = [(p_, f_) for p_, f_ in out if not g.intersection(f_)] + new
            dissolved |= sk
        if not out:
            return regions
        if dissolved:
            taken = {i for _, fs in out for i in fs}
            kept = []
            for k, R in enumerate(regions):
                if k in dissolved:
                    rest = [i for i in R.faces if i not in taken]
                    if len(rest) >= self.min_faces:
                        kept.append(describe_region(R.prim, topo, rest))
                    continue
                kept.append(R)
            regions = kept
        Log.debug(f"Extruded bands: {len(out)} swept faces ({sum(1 for p, _ in out if p.kind == AXIAL)} cylinders) in place of {sum(len(f) for _, f in out)} planar strips")
        made = []
        for p, fs in out:
            R = describe_region(p, topo, fs)
            R.fallback = fallback.get(tuple(fs), [])
            made.append(R)
        return regions + made

    def _helical_bands(self, regions):
        """
        Threads (see 5.3b'): one face per flank, a helical B-spline, and the
        crest and root cylinders cut into turns.

        The screws come from big smooth patches of the facets (300 facets
        grown from random seeds, no crease over 30 degrees): a patch on a
        flank runs along it for a good part of a turn and gives back ONE
        motion with a real pitch; patches agreeing on axis and pitch are
        pooled. Then every facet the screw sweeps along itself (normal
        within 3 degrees of perpendicular to the velocity) near the radii
        the patches saw, loose or held by a region that is mostly such
        facets (the spheres and 9-degree cylinders the seeds put on the
        flanks) or by a cylinder on the axis (a crest, a root), is grouped
        by where its normal points in the profile (a crease of 12 degrees
        there is a corner of the profile). A group that winds 270 degrees
        or more is a candidate strip; axis, point and pitch are refined on
        the strips' profiles (least squares on how far their vertices fall
        from a common profile curve, turn after turn), and each strip is
        split into the straight segments of its profile (consensus over
        vertex pairs; a facet belongs when all its vertices are within
        2.5 tol_fit of the segment - test15's CAD sweep wanders 1.5e-3 off
        a true helicoid). A sloping segment is a flank: its facets become one
        region on the B-spline sweep, with the turns one by one and the
        regions it took as fallbacks. A vertical one is a cylinder, kept
        only when it winds more than a turn (a crest or a root) and the
        screw has a flank: cut into pieces of at most 300 degrees, which the
        engine converts as ordinary partial cylinders.
        """
        if not self.allow_free or self.only_cyl:
            return regions
        topo = self.topo
        nF = topo.nF
        if nF < 400:
            return regions
        tol_fit, tol_grow = self.tol_fit, self.tol_grow
        tol_p = 2.5 * tol_fit
        A = np.array([topo.areas[i] for i in range(nF)])
        X = np.array([topo.cents[i] for i in range(nF)])
        N = np.array([topo.norms[i] for i in range(nF)])
        med = float(np.median(A))
        elig = np.array([bool(topo.planar[i]) and len(topo.verts[i]) >= 3 and A[i] <= 20.0 * med for i in range(nF)])
        # (any size along the thread: test17's flank quads are 21-26 times the
        # median facet, a part with finer detail elsewhere)
        flat = np.array([bool(topo.planar[i]) and len(topo.verts[i]) >= 3 for i in range(nF)])
        pool = np.flatnonzero(elig)
        if len(pool) < 300:
            return regions
        rng = np.random.default_rng(7)
        cos30 = math.cos(math.radians(30.0))
        ps = 300
        cands = []
        for s in rng.choice(pool, size=min(300, len(pool)), replace=False):
            s = int(s)
            seen, q, order = {s}, deque([s]), [s]
            while q and len(order) < ps:
                i = q.popleft()
                for j in topo.adj[i]:
                    if j not in seen and elig[j] and float(N[i] @ N[j]) > cos30:
                        seen.add(j)
                        q.append(j)
                        order.append(j)
                        if len(order) >= ps:
                            break
            if len(order) < ps // 2:
                continue
            ids = np.array(order)
            sf = _screw_fit(X[ids], N[ids], A[ids])
            if sf is None:
                continue
            a, c, h, r0, r1 = sf
            if r0 > 0.015 or r1 < 3.0 * r0:
                continue
            D = X[ids] - c
            rm = float(np.median(np.linalg.norm(D - np.outer(D @ a, a), axis=1)))
            if not (0.3 <= math.degrees(math.atan2(abs(h), rm)) <= 60.0) or float(np.median(np.abs(N[ids] @ a))) < 0.1:
                continue
            cands.append((a, c, h, rm, ids))
        if not cands:
            return regions
        screws = []
        used = [False] * len(cands)
        for k, (a, c, h, rm, _) in enumerate(cands):
            if used[k]:
                continue
            grp = []
            for m in range(k, len(cands)):
                a2, c2, h2, _, _ = cands[m]
                d_ = (c2 - c) - ((c2 - c) @ a) * a
                if not used[m] and abs(float(a @ a2)) >= math.cos(math.radians(3.0)) and float(np.linalg.norm(d_)) <= 0.05 * rm + 0.05 and abs(h2 / h - 1.0) <= 0.08:
                    grp.append(m)
            if len(grp) < 3:
                continue
            for m in grp:
                used[m] = True
            ids = np.unique(np.concatenate([cands[m][4] for m in grp]))
            sf = _screw_fit(X[ids], N[ids], A[ids])
            if sf is not None:
                screws.append((sf[0], sf[1], sf[2], ids))
        if not screws:
            return regions
        owner = {i: k for k, R in enumerate(regions) for i in R.faces}
        fverts = lambda i: sorted({v for e in topo.f_edges[i] for v in topo.e_verts[e]})

        def strips(a, c, h, rlo, rhi):
            """(strips with their unwrapped angles, regions to dissolve, coaxial cylinders, phi)"""
            e1, e2 = ortho_frame(a)
            D = X - c
            t = D @ a
            rad = D - np.outer(t, a)
            rho = np.linalg.norm(rad, axis=1)
            v = np.cross(a, D) + h * a
            e = np.abs(np.einsum("ij,ij->i", N, v)) / np.maximum(np.linalg.norm(v, axis=1), 1e-12)
            inv = (e < math.sin(math.radians(3.0))) & (np.abs(N @ a) < 0.995) & flat & (rho >= rlo) & (rho <= rhi)

            def coaxial(p):
                if p.kind not in (AXIAL, TORUS, SPHERE):
                    return False
                if p.kind != SPHERE and abs(float(p.axis @ a)) / float(np.linalg.norm(p.axis)) < math.cos(math.radians(1.0)):
                    return False
                d_ = (p.center - c) - ((p.center - c) @ a) * a
                return float(np.linalg.norm(d_)) < max(tol_grow, 1e-3 * abs(p.r0))

            dissolve, cyls = set(), set()
            for k, R in enumerate(regions):
                if getattr(R.prim, "ball", None) is not None:
                    continue
                fs = np.array(R.faces)
                if coaxial(R.prim):
                    if R.prim.kind == AXIAL and abs(R.prim.slope) < 1e-9 and rlo <= R.prim.r0 <= rhi:
                        cyls.add(k)
                elif float(A[fs][inv[fs]].sum()) >= 0.6 * float(A[fs].sum()):
                    dissolve.add(k)
            C = [i for i in np.flatnonzero(inv).tolist() if owner.get(i) is None or owner[i] in dissolve or owner[i] in cyls]
            if Log.level <= 10:
                held_ = defaultdict(list)
                for i in np.flatnonzero(inv).tolist():
                    if owner.get(i) is not None and owner[i] not in dissolve and owner[i] not in cyls:
                        held_[owner[i]].append(i)
                for k_, fs_ in sorted(held_.items(), key=lambda t: -len(t[1]))[:6]:
                    Log.debug(f"  screw: {len(fs_)} of its facets held by {regions[k_].prim.label()} ({len(regions[k_].faces)} facets), rho {float(np.median(rho[fs_])):.3f}")
            Cs = set(C)
            er = rad / np.maximum(rho, 1e-12)[:, None]
            phi = np.degrees(np.arctan2(np.einsum("ij,ij->i", N, er), -(N @ a)))
            par = {i: i for i in C}

            def find(x_):
                while par[x_] != x_:
                    par[x_] = par[par[x_]]
                    x_ = par[x_]
                return x_

            cos25 = math.cos(math.radians(25.0))
            for i in C:
                for j in topo.adj[i]:
                    if j > i and j in Cs and abs((phi[i] - phi[j] + 180.0) % 360.0 - 180.0) < 12.0 and float(N[i] @ N[j]) > cos25:
                        par[find(i)] = find(j)
            comp = defaultdict(list)
            for i in C:
                comp[find(i)].append(i)
            out = []
            for P_ in sorted(comp.values(), key=len, reverse=True):
                if len(P_) < 12:
                    continue
                th, bad = _screw_unwrap(topo, P_, a, c, e1, e2)
                if bad:
                    continue
                thv = np.fromiter(th.values(), float)
                if float(thv.max() - thv.min()) >= 1.5 * math.pi:
                    out.append((P_, th))
            return out, dissolve, cyls, C

        def refine(a, c, h, sts):
            """axis, point and pitch from the strips' profiles (their outliers trimmed)"""
            from scipy.optimize import least_squares

            e1, e2 = ortho_frame(a)
            masks = [None] * len(sts)

            def screw(x):
                a_ = a + x[0] * e1 + x[1] * e2
                return a_ / np.linalg.norm(a_), c + x[2] * e1 + x[3] * e2, h * (1.0 + x[4])

            def prof(x, k):
                a_, c_, h_ = screw(x)
                f1, f2 = ortho_frame(a_)
                th, _ = _screw_unwrap(topo, sts[k][0], a_, c_, f1, f2, prev=sts[k][1])
                return _screw_profile(topo, th, a_, c_, h_)

            def resid(x):
                out = []
                for k in range(len(sts)):
                    _, rv, zv, _ = prof(x, k)
                    m = masks[k] if masks[k] is not None else slice(None)
                    out.append(_profile_poly(rv[m], zv[m], tol_fit)[3])
                return np.concatenate(out)

            x = np.zeros(5)
            for _ in range(3):
                try:
                    x = least_squares(resid, x, x_scale=[1e-3, 1e-3, 1e-2, 1e-2, 1e-3], method="lm").x
                except Exception:
                    break
                changed = False
                for k in range(len(sts)):
                    _, rv, zv, _ = prof(x, k)
                    r_ = _profile_poly(rv, zv, tol_fit)[3]
                    m = np.abs(r_) <= max(4.0 * 1.4826 * float(np.median(np.abs(r_))), tol_p)
                    changed |= masks[k] is None or bool((m != masks[k]).any())
                    masks[k] = m
                if not changed:
                    break
            return screw(x)

        def segments(P_, th, a, c, h):
            """the straight pieces of a strip's profile: [(facets, q0, d)],
            then its arcs: [(facets, (centre, radius), None)]"""
            pitch = 2.0 * math.pi * abs(h)
            vids, rv, zv, _ = _screw_profile(topo, th, a, c, h)
            pos = {v: k for k, v in enumerate(vids)}
            Q = np.c_[rv, zv]
            fl = [np.array([pos[v] for v in fverts(i)]) for i in P_]
            rest = list(range(len(P_)))
            out = []
            for _ in range(6):
                if len(rest) < 12:
                    break
                flat = np.concatenate([fl[k] for k in rest])
                offs = np.cumsum([0] + [len(fl[k]) for k in rest[:-1]])
                vsel = np.unique(flat)

                def inliers(p0, nrm):
                    dv = np.abs((Q - p0) @ nrm)
                    return np.maximum.reduceat(dv[flat], offs) <= tol_p

                best, best_n = None, 11
                for _t in range(150):
                    i, j = rng.choice(vsel, 2, replace=False)
                    dq = Q[j] - Q[i]
                    L = float(np.linalg.norm(dq))
                    if L < 20.0 * tol_p:
                        continue
                    m = inliers(Q[i], np.array([-dq[1], dq[0]]) / L)
                    if int(m.sum()) > best_n:
                        best, best_n = m, int(m.sum())
                if best is None:
                    break
                for _r in range(3):
                    vv = np.unique(np.concatenate([fl[rest[k]] for k in np.flatnonzero(best)]))
                    q0 = Q[vv].mean(axis=0)
                    d = np.linalg.svd(Q[vv] - q0, full_matrices=False)[2][0]
                    m = inliers(q0, np.array([-d[1], d[0]]))
                    if int(m.sum()) < 12:
                        break
                    best = m
                if int(best.sum()) < 12:
                    break
                out.append(([P_[rest[k]] for k in np.flatnonzero(best)], q0, d))
                rest = [rest[k] for k in np.flatnonzero(~best)]
            # ⚠️ AND THE ROUNDED ONES. test14's M10 thread has its crest and
            # root rounded: their facets sit on no straight piece of the
            # profile, stayed out of every flank and came out 2,900 slivers
            # of mesh between the helical faces. A circular arc of the
            # profile (radius up to a pitch, under half a turn) is swept
            # like a segment: (facets, (centre, radius), None).
            for _ in range(4):
                if len(rest) < 12:
                    break
                flat = np.concatenate([fl[k] for k in rest])
                offs = np.cumsum([0] + [len(fl[k]) for k in rest[:-1]])
                vsel = np.unique(flat)
                if len(vsel) < 3:
                    break

                def inl_arc(o, r):
                    dv = np.abs(np.linalg.norm(Q - o, axis=1) - r)
                    return np.maximum.reduceat(dv[flat], offs) <= tol_p

                best, best_n, arc = None, 11, None
                for _t in range(200):
                    i, j, k = rng.choice(vsel, 3, replace=False)
                    o, r = _circle3_2d(Q[i], Q[j], Q[k])
                    if o is None or not (4.0 * tol_p <= r <= pitch):
                        continue
                    m = inl_arc(o, r)
                    if int(m.sum()) > best_n:
                        best, best_n, arc = m, int(m.sum()), (o, r)
                if best is None:
                    break
                for _r in range(3):
                    vv = np.unique(np.concatenate([fl[rest[k]] for k in np.flatnonzero(best)]))
                    o, r = _circle_fit_2d(Q[vv])
                    if o is None or not (4.0 * tol_p <= r <= pitch):
                        break
                    m = inl_arc(o, r)
                    if int(m.sum()) < 12:
                        break
                    best, arc = m, (o, r)
                vv = np.unique(np.concatenate([fl[rest[k]] for k in np.flatnonzero(best)]))
                ang = np.arctan2(Q[vv, 1] - arc[0][1], Q[vv, 0] - arc[0][0])
                mid = math.atan2(float(np.sin(ang).sum()), float(np.cos(ang).sum()))
                if int(best.sum()) < 12 or float(np.ptp((ang - mid + math.pi) % (2.0 * math.pi))) > 0.9 * math.pi:
                    break
                out.append(([P_[rest[k]] for k in np.flatnonzero(best)], arc, None))
                rest = [rest[k] for k in np.flatnonzero(~best)]
            return out

        def profile_bands(a, c, h, C):
            """(flanks, rings, pieces) of the thread from its profile cut once
            (_profile_pieces), in the shapes the strip-by-strip cut gives
            them; None when the profile doesn't come out"""
            if len(C) < 24:
                return None
            pitch = 2.0 * math.pi * abs(h)
            e1, e2 = ortho_frame(a)
            fv = {i: fverts(i) for i in C}
            vs = sorted({v for i in C for v in fv[i]})
            D = topo.vpos[vs] - c
            t = D @ a
            rho = np.linalg.norm(D - np.outer(t, a), axis=1)
            zm = np.mod(t - h * np.arctan2(D @ e2, D @ e1), pitch)
            pieces = _profile_pieces(zm, rho, pitch, tol_fit)
            if not pieces:
                return None
            pos = {v: k for k, v in enumerate(vs)}
            mg = max(2.0 * tol_p, 0.01 * pitch)
            lab = defaultdict(list)
            for i in C:
                idx = [pos[v] for v in fv[i]]
                zz, rr = zm[idx], rho[idx]
                best = None
                for k, (kd, md, z0, z1) in enumerate(pieces):
                    zk = zz + pitch * np.round((0.5 * (z0 + z1) - zz) / pitch)
                    if float(zk.min()) < z0 - mg or float(zk.max()) > z1 + mg:
                        continue
                    Q = np.c_[rr, zk]
                    if kd == "line":
                        res = float(np.abs((Q - md[0]) @ np.array([-md[1][1], md[1][0]])).max())
                    else:
                        res = float(np.abs(np.linalg.norm(Q - md[0], axis=1) - md[1]).max())
                    if res > tol_p:
                        continue
                    key = (not (z0 <= float(zk.mean()) <= z1), res)
                    if best is None or key < best[0]:
                        best = (key, k)
                if best is not None:
                    lab[best[1]].append(i)
            flanks, rings = [], []
            for k, fs in lab.items():
                kd, md, z0, z1 = pieces[k]
                for G in _face_groups(set(fs), topo.adj):
                    G = sorted(G)
                    if len(G) < 12:
                        continue
                    th, bad = _screw_unwrap(topo, G, a, c, e1, e2)
                    if bad:
                        continue
                    vids, rv, zv, thv = _screw_profile(topo, th, a, c, h)
                    sh = np.array([0.0, pitch * round((float(np.median(zv)) - 0.5 * (z0 + z1)) / pitch)])
                    if kd == "line" and float(np.ptp(rv)) <= 2.0 * tol_p:
                        if len(G) >= self.min_faces:
                            rings.append((G, float(np.median(rv)), th))
                    # (a piece of a turn too: the profile is the whole
                    # thread's, and test14's G1/8 runs into a pocket for
                    # eight turns, 0.24 to 0.83 of each left - the CAD's
                    # small faces there, 60 of them, came out 30-55 facets
                    # of mesh each)
                    elif float(thv.max() - thv.min()) >= 0.25 * math.pi:
                        if kd == "line":
                            flanks.append((G, md[0] + sh, md[1], th))
                        else:
                            flanks.append((G, (md[0] + sh, md[1]), None, th))
            return flanks, rings, pieces

        done = []
        new_regions, taken = [], set()
        dissolved, cut_cyls = set(), set()
        for a, c, h, ids in screws:
            if any(abs(float(a @ a2)) >= math.cos(math.radians(2.0)) and abs(h / h2 - 1.0) <= 0.05 and float(np.linalg.norm((c - c2) - ((c - c2) @ a2) * a2)) <= 0.05 for a2, c2, h2 in done):
                continue
            D = X[ids] - c
            rr = np.linalg.norm(D - np.outer(D @ a, a), axis=1)
            rlo, rhi = float(rr.min()), float(rr.max())
            rlo, rhi = rlo - 0.25 * (rhi - rlo) - tol_grow, rhi + 0.25 * (rhi - rlo) + tol_grow
            sts, _, _, _ = strips(a, c, h, rlo, rhi)
            if not sts:
                continue
            a, c, h = refine(a, c, h, sts)
            if any(abs(float(a @ a2)) >= math.cos(math.radians(2.0)) and abs(h / h2 - 1.0) <= 0.01 and float(np.linalg.norm((c - c2) - ((c - c2) @ a2) * a2)) <= tol_grow for a2, c2, h2 in done):
                continue
            done.append((a, c, h))
            sts, dis, cyl, C_all = strips(a, c, h, rlo, rhi)
            flanks, rings = [], []
            for P_, th in sts:
                segs_ = segments(P_, th, a, c, h)
                if Log.level <= 10:
                    left_ = set(P_) - {i for fs, _, _ in segs_ for i in fs}
                    if left_:
                        _, rl_, zl_, _ = _screw_profile(topo, {v: th[v] for i in left_ for v in fverts(i)}, a, c, h)
                        Log.debug(f"  strip of {len(P_)} facets: {len(left_)} on no piece of the profile, rho {np.round(np.quantile(rl_, [0.0, 0.5, 1.0]), 3).tolist()}")
                Log.debug(f"  strip of {len(P_)} facets: profile segments {[(len(fs), round(float(np.degrees(np.arctan2(d[1], d[0]))), 1) if d is not None else f'arc r {q0[1]:.3f}') for fs, q0, d in segs_]}")
                for fs, q0, d in segs_:
                    fs = [i for i in fs if i not in taken]
                    fset = set(fs)
                    for G in _face_groups(fset, topo.adj):
                        G = sorted(G)
                        if len(G) < 12:
                            continue
                        vids, rv, zv, thv = _screw_profile(topo, {v: th[v] for i in G for v in fverts(i)}, a, c, h)
                        span = float(thv.max() - thv.min())
                        if float(np.ptp(rv)) <= 2.0 * tol_p:
                            if len(G) >= self.min_faces:
                                rings.append((G, float(np.median(rv)), {v: th[v] for v in vids}))
                        elif span >= 1.5 * math.pi:
                            flanks.append((G, q0, d, {v: th[v] for v in vids}))
            # the profile cut once for the whole thread (see _profile_pieces):
            # kept when it puts more facets in the thread's bands
            pb = profile_bands(a, c, h, C_all)
            if pb is not None:
                n_s = sum(len(x[0]) for x in flanks) + sum(len(x[0]) for x in rings)
                n_g = sum(len(x[0]) for x in pb[0]) + sum(len(x[0]) for x in pb[1])
                Log.debug(f"  thread profile: {len(pb[2])} pieces {[(kd, round(float(np.degrees(np.arctan2(md[1][1], md[1][0]))), 1) if kd == 'line' else round(md[1], 4)) for kd, md, _, _ in pb[2]]}: {n_g} facets in {len(pb[0])} bands and {len(pb[1])} rings (strip by strip {n_s})")
                if n_g > n_s:
                    flanks, rings = pb[0], pb[1]
            if not flanks:
                continue

            def chords(G, th):
                """how deep G's facets may sag as chords of the helix: an arc
                over each one's angular extent, at its outer radius"""
                s_ = 0.0
                for i in G:
                    vs = fverts(i)
                    t_ = [th[v] for v in vs]
                    D_ = topo.vpos[vs] - c
                    r_ = float(np.linalg.norm(D_ - np.outer(D_ @ a, a), axis=1).max())
                    s_ = max(s_, r_ * (1.0 - math.cos(0.5 * min(max(t_) - min(t_), math.pi))))
                return 1.5 * s_ + 2.0 * tol_fit

            def sweep(G, q0, d, th):
                vids, rv, zv, thv = _screw_profile(topo, th, a, c, h)
                dt = 0.02
                if d is None:
                    # (an arc: its angle around the centre, continuous)
                    (o, r) = q0
                    ang = np.arctan2(zv - o[1], rv - o[0])
                    mid = math.atan2(float(np.sin(ang).sum()), float(np.cos(ang).sum()))
                    s = mid + (ang - mid + math.pi) % (2.0 * math.pi) - math.pi
                    ds = 0.03 * float(np.ptp(s)) + tol_grow / r
                    spl = helix_spline(a, c, h, None, None, float(s.min()) - ds, float(s.max()) + ds, float(thv.min()) - dt, float(thv.max()) + dt, tol_fit, arc=(o, r))
                else:
                    s = (np.c_[rv, zv] - q0) @ d
                    ds = 0.03 * float(np.ptp(s)) + tol_grow
                    spl = helix_spline(a, c, h, q0, d, float(s.min()) - ds, float(s.max()) + ds, float(thv.min()) - dt, float(thv.max()) + dt, tol_fit)
                dv = np.abs(spl.dist(topo.vpos[vids]))
                if float(dv.max()) > tol_p:
                    return None
                pr = Prim(FREE, topo.vpos[vids].mean(axis=0), a.copy(), 0.0, 0.0, 0.0, float(np.sqrt(np.mean(dv**2))))
                pr.free = spl
                pr.helix = (a.copy(), c.copy(), h, float(rv.max()))
                pr.chord_ok = chords(G, th)
                return describe_region(pr, topo, G)

            def turns(G, th, per):
                """G cut into pieces of at most `per` radians (by the facets' mean angle), connected"""
                tc = {i: float(np.mean([th[v] for v in fverts(i)])) for i in G}
                lo, hi = min(tc.values()), max(tc.values())
                n = max(1, int(math.ceil((hi - lo) / per)))
                step = (hi - lo) / n + 1e-12
                cuts = defaultdict(set)
                for i in G:
                    cuts[min(n - 1, int((tc[i] - lo) / step))].add(i)
                return [sorted(g) for k in sorted(cuts) for g in _face_groups(cuts[k], topo.adj)]

            def notches(G, th, spl):
                """G with the facets wedged in its rim: two sides on it, every
                vertex already G's and on its sweep, loose or of a region the
                thread dissolves - or of a flank not built yet, which loses it"""
                gs = set(G)
                why = defaultdict(int)
                while True:
                    add = []
                    for i in {j for k in gs for j in topo.adj[k]} - gs - taken:
                        if sum(1 for j in topo.adj[i] if j in gs) < 2:
                            continue
                        q = owner.get(i)
                        if q is not None and q not in dis and q not in cyl and i not in in_flank:
                            why["held"] += 1
                            continue
                        vs = fverts(i)
                        if not flat[i] or any(v not in th for v in vs):
                            why["vertex not the flank's"] += 1
                            continue
                        if float(np.abs(spl.dist(topo.vpos[vs])).max()) <= tol_p:
                            add.append(i)
                        else:
                            why["off the sweep"] += 1
                    if not add:
                        Log.debug(f"  flank of {len(G)} facets: {len(gs) - len(G)} notches taken, left {dict(why)}")
                        return sorted(gs)
                    gs.update(add)

            # ⚠️ A FLANK WITH A SAWTOOTH RIM IS NO FACE. On test14's M10
            # thread a flank's profile segment took, along a row, only the
            # triangles standing on it (base on the lower row, apex on the
            # upper): those between them, apex down, went elsewhere, and the
            # flank's wire came back to every upper vertex twice - 13 flanks
            # "SelfIntersectingWire", the thread 3,500 faces of mesh. Their
            # vertices are the flank's own: the notches go in with it. Where
            # two flanks meet on a row the triangles alternate between them:
            # one whose corners are all on this flank's sweep is this flank's
            # (no triangle has all three on both), and the other one, built
            # later, does without it.
            in_flank = {i for G, *_ in flanks for i in G}
            n0 = len(new_regions)
            for G, q0, d, th in flanks:
                G = [i for i in G if i not in taken]
                if len(G) < 12:
                    continue
                R = sweep(G, q0, d, th)
                if R is None:
                    continue
                G2 = notches(G, th, R.prim.free)
                if len(G2) > len(G):
                    R2 = sweep(G2, q0, d, th)
                    if R2 is not None:
                        G, R = G2, R2
                fb = []
                thv = np.fromiter(th.values(), float)
                if float(thv.max() - thv.min()) > 2.2 * math.pi:
                    for g in turns(G, th, 2.0 * math.pi):
                        if len(g) >= 12:
                            Q_ = sweep(g, q0, d, {v: th[v] for i in g for v in fverts(i)})
                            if Q_ is not None:
                                fb.append(Q_)
                gs = set(G)
                fb += [regions[k] for k in sorted(dis) if gs.intersection(regions[k].faces)]
                R.fallback = fb
                new_regions.append(R)
                taken |= gs
            if len(new_regions) == n0:
                continue
            nfl = len(new_regions) - n0
            for G, r, th in rings:
                pr = Prim(AXIAL, c.copy(), a.copy(), r, 0.0)
                pr.chord_ok = chords(G, th)
                # (a crest band is a helix on its cylinder, and with the
                # facets' own width a 300-degree piece of test14's M10 crest
                # went 354 degrees round - "ambiguous angular coverage", 449
                # facets of mesh: a piece refused gives way to its halves)
                for g in turns(G, th, 5.0 * math.pi / 3.0):
                    if len(g) >= self.min_faces:
                        Rg = describe_region(pr, topo, g)
                        Rg.fallback = [describe_region(pr, topo, g2) for g2 in turns(g, th, math.pi) if len(g2) >= self.min_faces]
                        new_regions.append(Rg)
                        taken |= set(g)
            dissolved |= dis
            cut_cyls |= cyl
            Log.debug(f"Thread: axis {np.round(a, 4)} through {np.round(c, 3)}, pitch {2.0 * math.pi * h:.4f}: {nfl} helical flanks, {len(new_regions) - n0 - nfl} pieces of crest/root cylinders, {len([k for k in dis if set(regions[k].faces) & taken])} regions dissolved")
        if not new_regions:
            return regions
        kept = []
        for k, R in enumerate(regions):
            if (k in dissolved or k in cut_cyls) and taken.intersection(R.faces):
                rest = [i for i in R.faces if i not in taken]
                if len(rest) >= self.min_faces:
                    rest = largest_component(rest, topo.adj)
                    if len(rest) >= self.min_faces:
                        kept.append(describe_region(R.prim, topo, rest))
                continue
            kept.append(R)
        return kept + new_regions

    def _close_free(self, regions):
        """
        ⚠️ A PATCH WITH SLITS IN IT IS A BROKEN CONTOUR. A free-form patch
        is grown and fitted on the facets its stage hands it; the loose ones
        it didn't get stay single triangles - a slit cut into its edge, a
        ring of one or two facets inside it. On test17 the window bottoms'
        B-splines had 13 such holes (planar triangles of 0.01-0.1 mm2) and
        their edges were notched all along. Here a patch takes the loose
        facets with two sides on it and the loose islands beside it (12
        facets at most, every other neighbour a big quadric's), if
        its surface AS FITTED already holds them: every vertex within
        tol_fit, the normal within 20 degrees, the sag no deeper than the
        patch's own or the mesh's chords (as close as the patch's own worst vertex was tried:
        test15's thread patches came 0.0089 off the mesh, 0.008 before,
        and no hole on test17 closed). Nothing is
        refitted, nothing moves; if the engine refuses the closed patch,
        the patch as it was is tried (bare).
        ⚠️ AND THE TEETH OF THE PATCH NEXT TO IT. Where two free-form
        patches meet, the line between them zigzags facet by facet (on
        test17 two B-splines shared a window bottom along a saw-tooth): a
        facet of the neighbour with two sides on this patch, held by this
        surface, changes hands, if the neighbour stays in one piece - a
        quadric's as well as a patch's.
        """
        if not self.allow_free:
            return regions
        topo = self.topo
        owner = {i: k for k, R in enumerate(regions) for i in R.faces}
        cmin = math.cos(math.radians(20.0))
        # (the sag as deep as the mesh's own chords, as _fill_late holds its
        # pieces: the patch's own, on test17's fine remeshed window bottoms,
        # left out a quad two triangles wide whose vertices sit on it to 6e-4)
        ms = MESH_SAG if MESH_SAG is not None else _measure_mesh_sag(regions, self.tol_fit)
        n_add = n_reg = n_moved = 0
        gone_regs = set()  # patches taken whole
        for k, R in enumerate(regions):
            p = R.prim
            ff = getattr(p, "free", None)
            if p.kind != FREE or ff is None:
                continue
            fs = set(R.faces)
            sag0 = max(region_sag(p, topo, R.faces), self.tol_fit, ms or 0.0)
            memo = {}

            def holds(j):
                if j in memo:
                    return memo[j]
                ok = False
                V = topo.verts[j]
                try:
                    if V.size and float(np.abs(ff.dist(V)).max()) <= self.tol_fit and float(np.min(ff.normal_at(V) @ topo.norms[j])) >= cmin:
                        ku, kv = getattr(ff, "ku", None), getattr(ff, "kv", None)
                        if ku is not None and kv is not None:
                            u, v = ff.uv(V)
                            ok = not (u.min() < ku[0] or u.max() > ku[-1] or v.min() < kv[0] or v.max() > kv[-1])
                        else:
                            ok = True
                        ok = ok and region_sag(p, topo, [j]) <= sag0
                except Exception:
                    ok = False
                memo[j] = ok
                return ok

            add = set()
            took = {}  # neighbour patch -> the facets it gives
            # (and the teeth of an exact quadric next to it: where a test17
            # window's arch leg meets its knee, the leg's cylinder - on its
            # vertices to 1e-7 - had grown a facet or two down past the seam,
            # a step in the seam on every window. Held back while the final
            # Phase A could leave the sliver beside them a face of two
            # coincident edges: removable_vertices. Not a noisy one's: on
            # test16 50 facets changed hands and it came out with 32 faces
            # more)
            free_nb = lambda j: j not in owner or (owner[j] != k and (regions[owner[j]].prim.kind == FREE or (regions[owner[j]].prim.kind in (AXIAL, TORUS, SPHERE) and regions[owner[j]].rms <= _exact_lim(regions[owner[j]], self.tol_fit))))
            for _ in range(20):
                cur = fs | add
                cand = {j for i in cur for j in topo.adj[i] if j not in cur and free_nb(j)}
                new = {j for j in cand if sum(1 for q in topo.adj[j] if q in cur) >= 2 and holds(j)}
                by = {}
                for j in new:
                    if j in owner:
                        by.setdefault(owner[j], set()).add(j)
                for kb, G in by.items():
                    gone = took.get(kb, set()) | G
                    rest = [i for i in regions[kb].faces if i not in gone]
                    if len(rest) < max(3, self.min_faces) or len(largest_component(rest, topo.adj)) != len(rest):
                        new -= G
                    else:
                        took[kb] = gone
                if not new:
                    break
                add |= new
            cur = fs | add
            ring = {j for i in cur for j in topo.adj[i] if j not in cur and j not in owner}
            seen = set()
            for s0 in sorted(ring):
                if s0 in seen:
                    continue
                comp, st, closed = [], [s0], True
                seen.add(s0)
                while st:
                    x = st.pop()
                    comp.append(x)
                    if len(comp) > 12 or len(topo.adj[x]) < 3:
                        closed = False
                        break
                    for y in topo.adj[x]:
                        if y in cur:
                            continue
                        # (bounded by a big quadric too: test17's window bottom
                        # had three rim facets in a row between it and the
                        # wall, one side on each, left a grey triangle; by any
                        # region, a bore floor corner's plane came out a face
                        # the readers can't mesh)
                        if y in owner:
                            Q_ = regions[owner[y]]
                            if Q_.prim.kind == FREE or len(Q_.faces) < 50:
                                closed = False
                            continue
                        if y not in seen:
                            seen.add(y)
                            st.append(y)
                if closed and all(holds(j) for j in comp):
                    add |= set(comp)
            # (a small patch of its own enclosed by this one: test17's window
            # bottoms had B-splines of 0.3 mm2 inside them, rings in the face)
            cur = fs | add
            for kb in sorted({owner[j] for i in cur for j in topo.adj[i] if j in owner and owner[j] != k}):
                B = regions[kb]
                if kb in gone_regs or B.prim.kind != FREE or len(B.faces) > 40 or kb in took:
                    continue
                bs = set(B.faces)
                if all(q in cur or q in bs for i in bs for q in topo.adj[i]) and all(holds(j) for j in bs):
                    add |= bs
                    gone_regs.add(kb)
            if not add:
                continue
            R2 = describe_region(p, topo, sorted(fs | add))
            R2.note, R2.repeated, R2.fallback = R.note, R.repeated, R.fallback
            R2.bare = R.bare if R.bare is not None else R
            regions[k] = R2
            for kb in gone_regs:
                if regions[kb].faces and all(i in add for i in regions[kb].faces):
                    regions[kb] = Region(prim=regions[kb].prim, faces=[])
            for kb, G in took.items():
                B = regions[kb]
                B2 = describe_region(B.prim, topo, [i for i in B.faces if i not in G])
                B2.note, B2.repeated, B2.fallback = B.note, B.repeated, B.fallback
                B2.bare = B.bare if B.bare is not None else B
                regions[kb] = B2
                n_moved += len(G)
            for j in add:
                owner[j] = k
            n_add += len(add)
            n_reg += 1
        if n_add:
            Log.debug(f"Free-form patches closed: {n_add} facets in slits and holes taken by {n_reg} patches ({n_moved} of them from the patch next to it, {len(gone_regs)} small patches taken whole)")
        return [R for R in regions if R.faces]

    def _rim_of_other(self, G, k, regions, owner) -> Optional[int]:
        """
        ⚠️ A FACET OFF ONE SURFACE AND ON THE ROUND BESIDE IT IS THE ROUND'S.
        Along the slanted sides of test17's window arches the r 1.5 round
        leaves the 47-gon wall tangentially, and its first row of facets -
        two slivers the arch's length, one vertex 0.011 inside the wall -
        lies in the wall's chord band: the wall took it, as a strip (-c) or
        as a fan (_close_walls, after Phase A), and the round's contour
        moved a row inward, off the mesh's - no hand fix could give it back,
        the row was the wall's. A chord's points inside the circle are on
        no other surface; that row's are on the round's cylinder to 1e-4.
        The round there is no cylinder (a rolling ball along the arch's
        slope on a curved wall: its middle bulges 0.012 off the cylinder
        where it meets the wall, the cylinder holds the other rows at 0.9 of
        the tolerance), so the row goes to the round as one B-spline with it
        (_rims_to_rounds). The index of that round - not exact, holding its
        facets, every vertex of G off region k's surface on it, next to G -
        or None. (An exact one stays out of it: under test17's windows the
        side rounds' r 1.5 cylinders, on their vertices to 1e-7, have fan
        facets touching them too, and keeping those from the wall left 14
        faces more.)
        """
        topo = self.topo
        tol = self.tol_fit
        p = regions[k].prim
        vid = sorted({a for i in G for e in topo.f_edges[i] for a in topo.e_verts[e]})
        V = topo.vpos[vid]
        try:
            off = np.abs(p.dist(V)) > tol
        except Exception:
            return None
        if not off.any():
            return None
        for q in sorted({owner[j] for i in G for j in topo.adj[i] if j in owner and owner[j] != k}):
            R_ = regions[q]
            if R_.prim is None or R_.prim.kind not in (AXIAL, TORUS, SPHERE) or len(R_.faces) < 8:
                continue
            if R_.rms > tol or R_.rms <= _exact_lim(R_, tol):
                continue
            try:
                if float(np.abs(R_.prim.dist(V[off])).max()) <= tol:
                    return q
            except Exception:
                continue
        return None

    def _rims_to_rounds(self, rims, regions, owner):
        """
        The rows _rim_of_other kept from a wall ({round: facets}), each
        round refitted with its row as one B-spline (fit_fill, held as
        _merge_free holds a merge: vertices within the tolerance, the facets
        within twice the round's own sag) - the round's previous self its
        fallback. Returns (facets placed, the facets of the rows no B-spline
        holds with their round): those go back to the wall, as before (left
        loose, test17's top rim came out a dozen planes of mesh).
        """
        if not rims:
            return 0, set()
        if not self.allow_free:
            return 0, {j for G in rims.values() for j in G if j not in owner}
        topo = self.topo
        tol = self.tol_fit
        ms = MESH_SAG if MESH_SAG is not None else _measure_mesh_sag(regions, tol)
        cap = None if ms is None else 2.0 * ms + 2.0 * tol
        filler = PatchFiller(topo, tol, self.min_faces)
        n = 0
        back = set()
        for q in sorted(rims):
            R_ = regions[q]
            G = {j for j in rims[q] if j not in owner}
            if not G:
                continue
            if not R_.faces:
                back |= G
                continue
            union = sorted(set(R_.faces) | G)
            ctol = 2.0 * float(R_.sag) + 2.0 * tol
            got = filler.pieces(union, ctol, cap, depth=7)
            if len(got) != 1 or len(got[0][1]) != len(union):
                got = filler.pieces(union, ctol, cap, depth=7, chords=True)
            if len(got) != 1 or len(got[0][1]) != len(union):
                Log.debug(f"  rim of a round given back to the wall: {len(G)} facets at {np.round(topo.cents[min(G)], 2)}, no B-spline holds them with the {R_.prim.kind} beside them")
                back |= G
                continue
            pr = got[0][0]
            pr.fill = None
            pr.merged = (ctol, cap)
            # (fitted on the facets, it is no fan's patch: the walls leave it
            # alone - see _close_walls)
            pr.rim = True
            R2 = describe_region(pr, topo, union)
            R2.fallback = [R_]
            regions[q] = R2
            for j in G:
                owner[j] = q
            n += len(G)
            Log.debug(f"  rim of a round: {len(G)} facets at {np.round(topo.cents[min(G)], 2)} kept from the wall, the {R_.prim.kind} ({len(R_.faces)} facets, {R_.rms / tol:.2f} of the tolerance) and they one B-spline")
        return n, back

    def _close_walls(self, regions):
        """
        ⚠️ UNDER A WINDOW THE COARSE WALL IS A FAN, NOT A CHORD. test17's
        47-gon wall (sides 2.85 mm, 0.047 deep) runs under each window's
        bottom round in a fan of thirty-odd slivers, from the polygon's
        corners and the points on its sides at the flange (down to 0.047
        inside) up to the round's foot, which the CAD put on the true circle.
        None is a chord - twisted up to 17 degrees, one corner on the circle
        or two - so _reclaim_chords leaves them, and the late stages cover
        them with cylinders r 5-25 and B-splines of three to seven facets: a
        dozen slivers of faces a window, and its round's lower contour cut
        into as many pieces. Here, once every stage has had its go, a coarse
        polygon cylinder (_deep_chords, half round at least) takes the
        groups of facets beside it that lie in its chords' band - no vertex
        outside, none deeper than its own deepest chord, one on it, the
        normal within 30 degrees of its own - each as long along the axis
        as 0.35 of the polygon's side (a round's rim facets at a window's
        arch are 0.3-0.6 mm: _reclaim_chords; at half the side, the pair of
        slivers where an arch's slope meets its knee, 1.34 and 2.46 mm,
        came apart and stayed two grey triangles), loose or of a small
        region (under 16 facets: below), in groups of two facets or more.
        Without a refit; if the engine refuses the wall, the wall as it was
        is tried (bare).
        """
        topo = self.topo
        tol = self.tol_fit
        owner = {i: k for k, R in enumerate(regions) for i in R.faces}
        cmin = math.cos(math.radians(30.0))
        n_take = n_regs = 0
        self._walls_cut = []  # the regions left with the rest of their facets
        rims = {}  # the rows of a round kept from the walls (_rim_of_other)
        if not hasattr(self, "_rim_back"):
            self._rim_back = set()
        for w, R in enumerate(regions):
            p = R.prim
            if p is None or p.kind != AXIAL or abs(p.slope) >= 1e-9 or len(R.faces) < 50:
                continue
            C = np.array([topo.cents[i] for i in R.faces]) - p.center
            ex, ey = ortho_frame(p.axis)
            th = np.floor((np.arctan2(C @ ey, C @ ex) + math.pi) / (2.0 * math.pi) * 36.0).astype(int)
            if len(set(th.tolist())) < 18 or not self._deep_chords(R.faces, p, ring=False):
                continue
            wf = set(R.faces)
            deep = abs(p.r0) * (1.0 - math.cos(0.5 * math.radians(CHORD_MAX_DEG))) + tol
            sag_w = 0.0
            for i in wf:
                V = topo.verts[i]
                if topo.planar[i] and len(V) >= 3:
                    sag_w = max(sag_w, -float(p.dist(V).min()))
            sag_w = min(sag_w, deep)
            side = 2.0 * math.sqrt(2.0 * abs(p.r0) * sag_w)
            if side <= 0.0:
                continue
            memo = {}

            def band(j):
                if j in memo:
                    return memo[j]
                ok = False
                k = owner.get(j)
                V = topo.verts[j]
                if (k is None or (k != w and (len(regions[k].faces) < 16 or (getattr(regions[k].prim, "chords", False) and not getattr(regions[k].prim, "rim", False) and len(regions[k].faces) < 40)))) and topo.planar[j] and len(V) >= 3:
                    d = p.dist(V)
                    za = V @ p.axis
                    ok = (
                        float(d.max()) <= tol
                        and float(d.min()) >= -(sag_w + tol)
                        and int((np.abs(d) <= tol).sum()) >= 1
                        and float(za.max() - za.min()) >= 0.35 * side
                        and abs(float(p.normal_at(topo.cents[j][None, :])[0] @ topo.norms[j])) >= cmin
                    )
                    if ok and j not in self._rim_back:
                        q_ = self._rim_of_other([j], w, regions, owner)
                        if q_ is not None:
                            rims.setdefault(q_, set()).add(j)
                            ok = False
                memo[j] = ok
                return ok

            cand = set()
            st = [j for i in wf for j in topo.adj[i] if j not in wf and band(j)]
            cand |= set(st)
            while st:
                x = st.pop()
                for y in topo.adj[x]:
                    if y not in cand and y not in wf and band(y):
                        cand.add(y)
                        st.append(y)
            # ⚠️ A REGION'S PART IN THE BAND, IF THE REST HOLDS TOGETHER. Taken
            # only whole, test17's walls left the fans' end facets: a 5 mm2
            # sliver beside a window, held between the wall and a torus r 11
            # made of four fan facets and four of the side round's, stayed a
            # face of its own, and a cylinder r 22 of three fan facets and ten
            # of a bottom's rim ran down under another. A small region gives
            # the facets it has in the band if what's left stays in one piece -
            # keeping its surface, or loose under min_faces (the late merges
            # and _close_free have it next) - and the group is still reached
            # from the wall through the others.
            while True:
                part = {}
                for j in cand:
                    if j in owner:
                        part.setdefault(owner[j], set()).add(j)
                bad = set()
                for k, G in part.items():
                    rest = [i for i in regions[k].faces if i not in G]
                    if len(rest) >= self.min_faces and len(largest_component(rest, topo.adj)) != len(rest):
                        bad.add(k)
                if not bad:
                    break
                cand = {j for j in cand if owner.get(j) not in bad}
                reach = {j for j in cand if any(q in wf for q in topo.adj[j])}
                st = list(reach)
                while st:
                    x = st.pop()
                    for y in topo.adj[x]:
                        if y in cand and y not in reach:
                            reach.add(y)
                            st.append(y)
                cand = reach
            add = set()
            for g in _face_groups(cand, topo.adj):
                if len(g) >= 2:
                    add |= set(g)
            if not add:
                continue
            hit = {owner[j] for j in add if j in owner}
            R2 = describe_region(p, topo, sorted(wf | add))
            R2.note, R2.repeated, R2.fallback = R.note, R.repeated, R.fallback
            R2.bare = R.bare if R.bare is not None else R
            regions[w] = R2
            for kb in hit:
                B = regions[kb]
                rest = [i for i in B.faces if i not in add]
                if len(rest) >= self.min_faces:
                    B2 = describe_region(B.prim, topo, rest)
                    B2.note, B2.repeated, B2.fallback = B.note, B.repeated, B.fallback
                    regions[kb] = B2
                    self._walls_cut.append(B2)
                else:
                    regions[kb] = Region(prim=B.prim, faces=[])
                    n_regs += 1
            for j in add:
                owner[j] = w
            n_take += len(add)
        _, back = self._rims_to_rounds(rims, regions, owner)
        if back and not self._rim_back:
            # (the rows no B-spline holds with their round: the walls take
            # them as before, in a pass of their own)
            cut1 = self._walls_cut
            self._rim_back = back
            try:
                regions = self._close_walls([R for R in regions if R.faces])
            finally:
                self._rim_back = set()
            self._walls_cut = cut1 + self._walls_cut
            return regions
        if n_take:
            Log.debug(f"Coarse walls closed: {n_take} facets of their fans taken back ({n_regs} small regions on them dissolved, {len(self._walls_cut)} cut)")
        return [R for R in regions if R.faces]

    def _grow_free(self, pr, faces, busy, check_tol: float, rounds: int = 3):
        """
        A free-form patch takes the loose facets next to it that lie near its
        surface (vertices within tol_grow, normals within 10 degrees, inside
        the spline's domain), then is refitted on the union with the same
        checks (vertices within tol_fit); if the refit fails the patch stays
        as it was.

        ⚠️ SECTIONS STOP AT THE TEXTURE, A FILTERED FRAGMENT DOESN'T. On
        test0 four facets at the end of a chamfer band had been taken by a
        spurious torus in a section of their own: once the torus is
        dropped (see _fragment) they are loose, the band's section doesn't
        include them, and they stayed a two-triangle wedge between the
        band's B-spline and the next chamfer plane.
        """
        topo = self.topo
        fs = set(faces)
        cmax = math.cos(math.radians(10.0))
        for _ in range(rounds):
            ff = pr.free
            cand = {j for i in fs for j in topo.adj[i] if j not in fs and j not in busy}
            add = []
            for j in cand:
                V = topo.verts[j]
                if not V.size:
                    continue
                u, v = ff.uv(V)
                if u.min() < ff.ku[0] or u.max() > ff.ku[-1] or v.min() < ff.kv[0] or v.max() > ff.kv[-1]:
                    continue
                # nominated at the GROWTH tolerance (the spline is extrapolated
                # there); the refit on the union is what must hold tol_fit
                if float(np.abs(ff.dist(V)).max()) > self.tol_grow:
                    continue
                if float(np.min(ff.normal_at(V) @ topo.norms[j])) < cmax:
                    continue
                add.append(j)
            if not add:
                break
            union = sorted(fs | set(add))
            P = np.vstack([topo.verts[i] for i in union])
            N = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in union])
            chk = sag_points(topo, union)
            p2 = fit_free(P, N, self.tol_fit, check=sag_points(topo, union, long=True), check_tol=check_tol, soft=chk)
            if p2 is None:
                break
            pr, fs = p2, set(union)
        return pr, sorted(fs)

    def _fill_islands(self, faces, owner, max_frac: float = 0.25):
        """UNCLAIMED facets fully surrounded by the patch: they belong to
        it. Without this, the new face's contour would have interior rings
        of four triangles and OpenCascade rejects it (UnorientableShape)."""
        topo = self.topo
        gs = set(faces)
        seen, comps = set(), []
        for s0 in range(topo.nF):
            if s0 in gs or s0 in seen:
                continue
            stack = [s0]
            seen.add(s0)
            c = []
            while stack:
                x = stack.pop()
                c.append(x)
                for y in topo.adj[x]:
                    if y not in gs and y not in seen:
                        seen.add(y)
                        stack.append(y)
            comps.append(c)
        if len(comps) <= 1:
            return sorted(gs)
        comps.sort(key=len, reverse=True)
        cap = max(4, int(max_frac * len(gs)))
        # ⚠️ AN ISLAND STANDING ACROSS THE PATCH IS ANOTHER SURFACE. The wall
        # of a small hole or boss through a free-form face is enclosed by it
        # too: taken in, its facets stand at 90-150 degrees from the patch
        # and the height field folds (test12: a 175 mm2 B-spline bent by 18
        # degrees at most, refused at 113 because of the walls inside it).
        # Such an island stays out - the face gets an inner ring there.
        W = np.array([max(topo.areas[i], 1e-12) for i in gs])
        nb = (np.array([topo.norms[i] for i in gs]) * W[:, None]).sum(axis=0)
        nb = nb / max(float(np.linalg.norm(nb)), 1e-12)
        cos_wall = math.cos(math.radians(75.0))
        for c in comps[1:]:
            if len(c) > cap:
                continue
            if any(i in owner for i in c):
                continue  # the island is a real region: leave it
            if any(float(topo.norms[i] @ nb) < cos_wall for i in c):
                continue
            gs |= set(c)
        return sorted(gs)

    def _belongs(self, p, i, base) -> bool:
        """
        Facet i lies on surface p, or is at least an island inside base.

        ⚠️ VERTEX NOISE ISN'T THE SAME AS CHORD SAG. face_tol widens the
        threshold when the facet is COARSE, but a long, thin strip has
        almost no sag and stays at the bare micron: on test6 the ø4
        fillet's strips have vertices 1.3 microns outside the cylinder
        (tol_fit allows 0.63) and dozens stayed outside, one next to the
        other, like flat slivers in the middle of a cylindrical face. That
        1.3 micron is the noise the tessellator wrote the vertices with,
        not a different surface.
        For these, and ONLY during recovery, topology counts: if the facet
        is surrounded by the region (at least two neighbors inside), faces
        the same way within 5 degrees, and is within the GROWTH tolerance,
        it's theirs. Three conditions together: close, parallel and closed
        in.
        """
        V = self.topo.verts[i]
        if V.size == 0:
            return False
        d = float(np.abs(p.dist(V)).max())
        if d <= self.face_tol(p, i):
            return True
        if d > self.tol_grow or base is None:
            return False
        if sum(1 for j in self.topo.adj[i] if j in base) < 2:
            return False
        nd = normal_deviation(p, V, np.tile(self.topo.norms[i], (len(V), 1)))
        return bool(np.isfinite(nd) and nd <= 5.0)

    def _wedged(self, found):
        """
        Islands of unclaimed facets fully surrounded by rebuilt surfaces.

        ⚠️ ON A TANGENT JOINT THE MESH SITS ON NEITHER SIDE. Where a ø4
        fillet meets a ø8 cylinder it's tangent to, the tessellator puts a
        strip with one edge on the fillet and the other on the cylinder: it
        doesn't sit EXACTLY on either one (on test6 it's 1.4 microns off
        from both, and the tolerance allows 0.63). Neither region claims
        it, and it stays a long, thin flat sliver between two analytic
        faces - the defect you see on test6 and test2 near a hole, chamfer
        and fillet.
        Here, GROUPS of facets left unclaimed that don't touch any other
        unclaimed facet (so they're an island surrounded by already-rebuilt
        surfaces), small ones, are picked up and handed to whichever
        neighboring region explains them best - as long as it explains them
        within the growth tolerance and with normals within 5 degrees.
        Choosing "one or the other" doesn't matter beyond a micron; leaving
        them unclaimed does.
        """
        topo = self.topo
        owner = {}
        for k, (_, rf) in enumerate(found):
            for i in rf:
                owner[i] = k
        loose = [i for i in range(topo.nF) if i not in owner and topo.verts[i].size]
        if not loose:
            return found
        lset = set(loose)
        par = {i: i for i in loose}

        def find(a):
            while par[a] != a:
                par[a] = par[par[a]]
                a = par[a]
            return a

        for i in loose:
            for j in topo.adj[i]:
                if j in lset:
                    a, b = find(i), find(j)
                    if a != b:
                        par[a] = b
        comps = defaultdict(list)
        for i in loose:
            comps[find(i)].append(i)
        add = defaultdict(list)
        enclosed_add = defaultdict(list)
        for g in comps.values():
            if len(g) > 12:
                continue
            nbrs = {owner[j] for i in g for j in topo.adj[i] if j in owner}
            if not nbrs:
                continue
            # ⚠️ AN ISLAND INSIDE ONE REGION IS A HOLE IN ITS FACE. Left out,
            # it becomes an inner wire of the new face - and when it touches
            # the outer boundary at a vertex, the face is valid in memory
            # but "IntersectingWires" once written to STEP and read back
            # (test13: one 0.04 mm2 triangle 1.5 microns off a torus, its
            # normal 5.3 degrees off where 5 was the limit). There's no
            # other surface it could go to: within the growth tolerance and
            # 15 degrees it's taken, as it is, without a refit.
            enclosed = len(nbrs) == 1
            nd_max = 15.0 if enclosed else 5.0
            a_g = sum(topo.areas[i] for i in g)
            best, best_d = None, None
            for k in nbrs:
                pk, rf = found[k]
                if pk is None or a_g > 0.25 * sum(topo.areas[i] for i in rf):
                    continue
                dmax = 0.0
                ok = True
                for i in g:
                    V = topo.verts[i]
                    d = float(np.abs(pk.dist(V)).max())
                    nd = normal_deviation(pk, V, np.tile(topo.norms[i], (len(V), 1)))
                    if d > self.tol_grow or not np.isfinite(nd) or nd > nd_max:
                        ok = False
                        break
                    dmax = max(dmax, d)
                if ok and (best_d is None or dmax < best_d):
                    best, best_d = k, dmax
            if best is not None:
                (enclosed_add if enclosed else add)[best] += g
        for k, g in enclosed_add.items():
            found[k] = (found[k][0], sorted(set(found[k][1]) | set(g)))
        if enclosed_add:
            Log.debug(f"Islands enclosed by one region taken in: +{sum(len(g) for g in enclosed_add.values())}")
        if not add:
            return found
        n_add = 0
        for k, g in add.items():
            p0, rf = found[k]
            union = sorted(set(rf) | set(g))
            p2 = refit_exact(union, topo.verts, topo.norms, topo.areas, p0.kind, init=p0)
            if p2 is None or prim_radius(p2) > self.max_radius:
                continue
            if any(not self.within(p2, i) for i in rf):
                continue
            if abs(p2.slope) < 1e-9:
                p2.slope = 0.0
            found[k] = (p2, union)
            n_add += len(g)
        if n_add:
            Log.debug(f"Wedged slivers recovered: +{n_add}")
        return found

    def _reseed(self, found, drop):
        """
        Seeds again on the facets still unclaimed, on the final map.

        ⚠️ A SEED THAT FAILED ON A CROWDED MAP MAY HOLD ON THE FINAL ONE.
        On test13 a short R2 fillet (a fan of 18 triangles with vertices on
        its two rims only) was taken, seed after seed, by small random
        spheres fitted on five or seven of its triangles plus a few of the
        corner sphere's: the filters then threw the spheres away and the
        fillet stayed a fan, while a seed on the same triangles, once the
        neighbours are claimed, finds the cylinder at once (r 2.0000, 25
        facets). Only clusters of loose facets are tried (the big planar
        faces are real planes), and what they give must be a strong region
        and pass the same filters as the first round (drop).
        """
        topo = self.topo
        nF = topo.nF
        taken = [False] * nF
        for _, rf in found:
            for i in rf:
                taken[i] = True
        big = 20.0 * float(np.median([topo.areas[i] for i in range(nF)]))
        loose = [i for i in range(nF) if not taken[i] and topo.planar[i] and topo.verts[i].size and topo.areas[i] <= big]
        lset = set(loose)
        loose = [i for i in loose if sum(1 for j in topo.adj[i] if j in lset) >= 1]
        if len(loose) < self.min_faces:
            return found
        saved = self.taken
        self.taken = taken
        try:
            # (on the workers like the first round, with its in-order replay:
            # test15's 2,770 seeds here took 100 s on one core)
            order_ = sorted(loose, key=lambda i: -topo.areas[i])
            pool = _seed_pool(self.threads) if len(loose) >= 400 else None
            if pool is not None:
                new, tried = self._seed_loop_parallel(order_, [0] * nF, pool)
            else:
                new, tried = self._seed_loop(order_, [0] * nF)
        finally:
            self.taken = saved
        # ⚠️ ONLY WHAT SITS ON THE MESH LIKE A CAD SURFACE. On test9 the same
        # round found twenty 5-to-12-facet cylinders and cones (rms 3e-4 to
        # 1e-3) on the strips of the extruded letters, and took them away from
        # the extrusion bands: +13 faces. The fan on test13 fits at 6e-7.
        strong = lambda R: R.rms <= _exact_lim(R, self.tol_fit) and len(R.faces) >= 8
        new = [(p, rf) for p, rf in new if (lambda R: strong(R) and not drop(R))(describe_region(p, topo, rf))]
        if new:
            Log.debug(f"Second round of seeds on {len(loose)} loose facets ({tried} tried): {len(new)} regions, {sum(len(rf) for _, rf in new)} facets")
            if Log.level <= 10:
                for p_, rf_ in new:
                    R_ = describe_region(p_, topo, rf_)
                    Log.debug(f"    {R_.label()} r {p_.r0:.4f} rms {R_.rms:.1e} at {np.round(np.mean([topo.cents[i] for i in rf_], axis=0), 2)}")
        return found + new

    def _absorb_free(self, found):
        """
        Facets left unclaimed that lie on a region's surface.

        ⚠️ WHOEVER GROWS FIRST WINS, AND THAT ISN'T NECESSARILY THE BEST
        ONE. Seed order decides who claims what, and with multiple
        processes the seeds start from a SNAPSHOT of the facets already
        claimed: two seeds on the SAME surface grow in parallel, the
        smaller one gets rejected at commit and its facets stay orphaned.
        On test2 the ø1 fillet's band came out with 92 facets instead of
        117, and the 25 orphans turned into flat strips around the holes -
        the "hole + chamfer + fillet" defect. Here, with the map frozen,
        every region tries again to grow onto the facets STILL unclaimed:
        only additions, never removals, and the refitted primitive must
        keep explaining all the starting facets.
        """
        topo = self.topo
        taken = [False] * topo.nF
        for _, rf in found:
            for i in rf:
                taken[i] = True
        n_add = 0
        for k in range(len(found)):
            p, rf = found[k]
            if p is None or not rf:
                continue
            reg2, _ = grow_region(rf, p, topo.adj, taken, topo.verts, topo.norms, topo.areas, self.tol_grow, self.cos_ang, refit=False)
            base = set(rf)
            add = [i for i in reg2 if i not in base and not taken[i] and self._belongs(p, i, base)]
            if not add:
                continue
            union = sorted(base | set(add))
            p2 = refit_exact(union, topo.verts, topo.norms, topo.areas, p.kind, init=p)
            if p2 is None or prim_radius(p2) > self.max_radius:
                continue
            # ⚠️ the STARTING facets must stay explained by the refitted
            # primitive: recovery can only add, never make things worse.
            if any(not self.within(p2, i) for i in rf):
                continue
            keep = set(largest_component([i for i in union if self._belongs(p2, i, base)], topo.adj))
            if len(keep) <= len(rf) or not base <= keep:
                continue
            if abs(p2.slope) < 1e-9:
                p2.slope = 0.0
            n_add += len(keep) - len(rf)
            found[k] = (p2, sorted(keep))
            for i in keep:
                taken[i] = True
        if n_add:
            Log.debug(f"Unclaimed facets recovered: +{n_add}")
        return found

    def _refit_all(self, items) -> list:
        """refit_exact(faces, init=prim) for every (faces, prim) - on the
        workers when there are enough: a pure function of the facets, the
        same result as here (relabel refits every region after each round:
        22 s of test15 on one core)."""
        topo = self.topo
        parts = None
        if self.threads > 1 and len(items) >= 32:
            order = sorted(range(len(items)), key=lambda k: -len(items[k][0]))
            m = min(len(items), 3 * max(1, _POOL_N or self.threads))
            parts = self._parallel(_worker_refit, [[(k, items[k][0], items[k][1]) for k in order[q::m]] for q in range(m)])
        if parts is None:
            return [refit_exact(rf, topo.verts, topo.norms, topo.areas, p.kind, init=p) for rf, p in items]
        out: list = [None] * len(items)
        for part in parts:
            for k, p2 in part:
                out[k] = p2
        return out

    def relabel(self, found):
        """
        Competitive reassignment of boundary facets.

        ⚠️ Two TANGENT surfaces (a corner sphere and a fillet) are
        indistinguishable near the joint: the sphere's row of thin little
        triangles is within tolerance of the cylinder too, and the first
        region to grow there claims it. The boundary between the two
        regions shifts by one row and the joint curve is no longer the
        exact circle. Here every boundary facet goes to the region whose
        primitive explains it BEST (lowest residual), then it's refitted.
        """
        topo = self.topo
        if len(found) < 2:
            return found
        prims = [p for p, _ in found]
        sets = [set(rf) for _, rf in found]
        owner = {}
        for k, s in enumerate(sets):
            for i in s:
                owner[i] = k
        moved_total = 0
        for _ in range(4):
            moved = 0
            for i in list(owner):
                a = owner[i]
                nb_regions = {owner[j] for j in topo.adj[i] if j in owner and owner[j] != a}
                if not nb_regions:
                    continue
                V = topo.verts[i]
                ra = float(np.abs(prims[a].dist(V)).max())
                best, rb = a, ra
                for b in nb_regions:
                    r_ = float(np.abs(prims[b].dist(V)).max())
                    if r_ <= self.tol_fit and r_ < 0.5 * rb:
                        best, rb = b, r_
                if best != a:
                    sets[a].discard(i)
                    sets[best].add(i)
                    owner[i] = best
                    moved += 1
            if not moved:
                break
            moved_total += moved
            ks = [k for k in range(len(found)) if len(sets[k]) >= 3]
            for k, p2 in zip(ks, self._refit_all([(sorted(sets[k]), prims[k]) for k in ks])):
                if p2 is not None:
                    if abs(p2.slope) < 1e-9:
                        p2.slope = 0.0
                    prims[k] = p2
        if moved_total:
            Log.debug(f"Reassigned {moved_total} boundary facets between tangent regions")
        out = []
        for k in range(len(found)):
            rf = largest_component(sorted(sets[k]), topo.adj)
            if len(rf) >= self.min_faces:
                out.append((prims[k], rf))
        return out


# =============================================================================
# 8b-bis. PARALLEL SEEDS
#
# ⚠️ WHY PROCESSES AND NOT THREADS. The calls into OpenCascade and this
# script's numpy code hold the GIL (measured: eight volume computations on
# four threads cost as much as in sequence), so threads gain nothing. The
# only pieces that are truly parallelizable are the ones working purely on
# numpy arrays: the primitive search from the seeds, which is the biggest
# slice of Phases B and C. The in-solid replacements stay sequential: they
# modify a shared OCC structure and must be checked one at a time.
# =============================================================================


class TopoLite:
    """Only the topology fields the segmentation needs: numpy and lists,
    so it can be shipped to another process."""

    __slots__ = ("nF", "verts", "pverts", "cents", "norms", "areas", "nverts", "planar", "adj")
    # ⚠️ cents too: face_tol and _concave read it. Without it face_tol fell
    # into its except and returned the bare tol_fit IN EVERY WORKER - the
    # multi-process runs (the default) judged coarse facets more strictly
    # than -j 1 - and phase B's concavity test raised on every seed and
    # found nothing at all.

    def __init__(self, topo):
        n = topo.nF
        self.nF = n
        self.verts = [topo.verts[i] for i in range(n)]
        self.pverts = [topo.pverts[i] for i in range(n)]
        self.cents = [topo.cents[i] for i in range(n)]
        self.norms = [topo.norms[i] for i in range(n)]
        self.areas = [topo.areas[i] for i in range(n)]
        self.nverts = [topo.nverts[i] for i in range(n)]
        self.planar = [topo.planar[i] for i in range(n)]
        # ⚠️ SAME ORDER AS THE SET: growth visits the neighbors in adj's
        # order, and with a sorted list the workers grew 1% of the regions
        # differently from a single-process run - the result depended on -j.
        self.adj = [list(topo.adj[i]) for i in range(n)]

    def __getstate__(self):
        return {k: getattr(self, k) for k in self.__slots__}

    def __setstate__(self, st):
        for k, v in st.items():
            setattr(self, k, v)


_POOL = None
_POOL_N = 0
_W_KEY = None
_W_SEG = None


def _seed_pool(threads: int, want: Optional[int] = None):
    """
    Process pool, created once and reused by every phase.

    ⚠️ HOW MANY PROCESSES: -j, whatever the part. It used to be scaled to
    the work at hand (an interpreter importing OpenCascade costs nearly a
    second: test3.stl took 4.2 s with four processes, 6.1 s with
    twenty-two), but it's sized ONCE, at the start, for every phase that
    follows: test15 got seven, from its face count, and the arcs and the
    second round of seeds - far more work than the count foresaw - ran on
    those seven. The processes boot while Phase A runs (warm_pool).
    (want: kept for the callers, no longer used)
    """
    if threads is None or threads < 2:
        return None
    if _POOL is not None:
        return _POOL
    k = int(threads)
    try:
        from concurrent.futures import ProcessPoolExecutor

        _set_state(_POOL=ProcessPoolExecutor(max_workers=k, initializer=_end_with_parent), _POOL_N=k)
    except Exception as ex:
        Log.warn(f"no multiprocessing available ({type(ex).__name__}: {ex}): using a single core")
        _set_state(_POOL=None, _POOL_N=0)
    return _POOL


def _worker_boot():
    return os.getpid()


def _end_with_parent() -> None:
    """
    A worker holds both ends of its own queue, so it never sees that a killed
    parent is gone: 22 of them sat on 9.6 GB for two hours.
    """
    import threading
    from multiprocessing import connection, parent_process

    def wait():
        connection.wait([parent_process().sentinel])
        os._exit(1)

    threading.Thread(target=wait, daemon=True).start()


def warm_pool(threads: int, n_faces: int = 0) -> None:
    """
    Starts the worker processes BEFORE they're needed.

    ⚠️ Every worker process is a fresh interpreter that has to import
    OpenCascade: nearly a second. Starting them when needed means paying
    that second all at once, and on a small part it eats the gain. Started
    here, they boot up while Phase A works on a single core.
    """
    pool = _seed_pool(threads, want=n_faces // 5000)
    if pool is None:
        return
    try:
        for _ in range(_POOL_N):
            pool.submit(_worker_boot)
    except Exception:
        pass
    Log.debug(f"Worker processes started: {_POOL_N}")


def close_pool() -> None:
    if _POOL is not None:
        try:
            _POOL.shutdown(wait=False, cancel_futures=True)
        except Exception:
            pass
    _set_state(_POOL=None, _POOL_N=0)


def _worker_seeds(task):
    """
    Tries a list of seeds, EACH against the same snapshot of the claimed
    facets (nothing is marked here: see _seed_loop_parallel). Returns
    (seed, prim, faces, dead facets, facets used) per seed.
    """
    import pickle

    global _W_KEY, _W_SEG
    key, path, taken_b, seeds = task
    if _W_KEY != key or _W_SEG is None:
        with open(path, "rb") as fh:
            lite, kw, digits = pickle.load(fh)
        _set_state(MESH_DIGITS=digits)
        _W_SEG = Segmenter(lite, **kw)
        _W_KEY = key
    seg = _W_SEG
    seg.taken = (taken_b != 0).tolist() if isinstance(taken_b, np.ndarray) else [b != 0 for b in taken_b]
    out = []
    for s in seeds:
        seg._used = set()
        try:
            res, why = seg.try_seed(s)
        except Exception:
            res = None
            seg.last_dead = []
        used = sorted(seg._used)
        seg._used = None
        if res is None:
            out.append((s, None, [], [int(i) for i in seg.last_dead], used))
        else:
            out.append((s, res[0], res[1], [], used))
    return out


def _worker_seeds_v(task):
    """_worker_seeds with the claimed facets bit-packed and a version
    number carried along (see Segmenter._seed_loop_parallel)."""
    key, path, (pk, nF), seeds, ver = task
    tb = np.unpackbits(np.frombuffer(pk, dtype=np.uint8), count=nF)
    out = _worker_seeds((key, path, tb, seeds))
    return [(r[0], ver) + tuple(r[1:]) for r in out]


def _w_segmenter(key, path) -> "Segmenter":
    """The worker's copy of the Segmenter (see Segmenter._parallel)."""
    import pickle

    global _W_KEY, _W_SEG
    if _W_KEY != key or _W_SEG is None:
        with open(path, "rb") as fh:
            lite, kw, digits = pickle.load(fh)
        _set_state(MESH_DIGITS=digits)
        _W_SEG = Segmenter(lite, **kw)
        _W_KEY = key
    return _W_SEG


def _w_capture() -> int:
    """A worker task's log lines are kept, not printed: they go back to the
    main process (see _w_replay), so the -v log and the report read the
    same whatever -j. Returns the level to put back."""
    lvl = Log.level
    Log.level = 100
    Log._sink = []
    return lvl


def _w_lines(lvl: Optional[int] = None) -> List[str]:
    out = Log._sink
    Log._sink = []
    if lvl is not None:
        Log.level = lvl
    return out


def _w_replay(lines: List[str]) -> None:
    for t in lines:
        lvl = t[1:6].strip()
        if lvl in _LEVELS:
            Log._emit(lvl, t[8:])


def _worker_review(task):
    """_review_type on a slice of the regions (see Segmenter._review_all):
    (region, new prim or None, its log lines)."""
    key, path, (exact, items) = task
    seg = _w_segmenter(key, path)
    seg._exact_mesh = exact
    lvl = _w_capture()
    out = []
    try:
        for k, pp, rf in items:
            try:
                q = seg._review_type(pp, rf)
            except Exception:
                q = pp
            out.append((k, None if q is pp else q, _w_lines()))
    finally:
        _w_lines(lvl)
    return out


def _worker_consensus(task):
    """_exact_consensus on a slice of the regions (see
    Segmenter._consensus_all): (region, new prim or None, debug lines)."""
    key, path, items = task
    seg = _w_segmenter(key, path)
    out = []
    for k, pp, rf, bkeys in items:
        notes: list = []
        try:
            q = seg._exact_consensus(pp, rf, bkeys, notes.append)
        except Exception:
            q = pp
        out.append((k, None if q is pp else q, notes))
    return out


def _worker_refit(task):
    """refit_exact on a slice of the regions (see Segmenter._refit_all)."""
    key, path, items = task
    lite = _w_segmenter(key, path).topo
    out = []
    for k, rf, p in items:
        try:
            q = refit_exact(rf, lite.verts, lite.norms, lite.areas, p.kind, init=p)
        except Exception:
            q = None
        out.append((k, q))
    return out


def _worker_promote(task):
    """_promote_fit on a slice of the neighbouring pairs (see
    Segmenter._merge_promote): (pair, prim or None)."""
    key, path, items = task
    seg = _w_segmenter(key, path)
    out = []
    for pair, pa, ra, pb, rb in items:
        try:
            q = seg._promote_fit(pa, ra, pb, rb, sorted(ra | rb))
        except Exception:
            q = None
        out.append((pair, q))
    return out


def segment_curved(
    topo: Topo,
    tol_fit: float,
    tol_grow: float,
    diag: float,
    min_faces: int = 4,
    grow_angle: float = 35.0,
    seed_smooth: float = 20.0,
    seed_smooth_wide: float = 32.0,
    allow_sphere: bool = True,
    allow_cone: bool = True,
    allow_torus: bool = True,
    allow_free: bool = True,
    only_cyl: bool = False,
    threads: int = 1,
) -> List[Region]:
    seg = Segmenter(
        topo,
        tol_fit,
        tol_grow,
        diag,
        min_faces=min_faces,
        grow_angle=grow_angle,
        seed_smooth=seed_smooth,
        seed_smooth_wide=seed_smooth_wide,
        allow_sphere=allow_sphere,
        allow_cone=allow_cone,
        allow_torus=allow_torus,
        allow_free=allow_free,
        only_cyl=only_cyl,
        threads=threads,
    )
    path = _seg_cache_path(seg)
    if path is not None:
        regs = _seg_cache_load(path)
        if regs is not None:
            Log.debug(f"Segmentation from the cache: {len(regs)} regions ({os.path.basename(path)})")
            return regs
    regs = seg.run()
    if path is not None:
        _seg_cache_save(path, regs)
    return regs


# ⚠️ THE SEGMENTATION IS CACHED BETWEEN RUNS. It is a pure function of the
# facets it is handed, of the Segmenter's settings and of this file (the
# result doesn't depend on -j): the key is a hash of exactly those - the
# TopoLite the workers get, plus the edge tables, the settings, the
# module's simple upper-case globals (MESH_DIGITS, HINTS...) and the
# source. Anything different is another key: a stale entry can't be read.
# Converting the same mesh again with other output options (-o, --pcurves,
# --report, -j) skips the 100 s of test15's segmentation. REFIT_CACHE=0
# turns it off, REFIT_CACHE=<dir> moves it (default: the temp folder).
# The source counts by its syntax tree, without comments and docstrings:
# editing a note doesn't throw the entries away (an edit of the code
# does). The versions of numpy, scipy, numba and OpenCascade count too, and
# whether numba is in use (the compiled kernels agree with numpy only to
# the last bits). The folder is kept under REFIT_CACHE_MB megabytes
# (default 1024): when a new entry is written the ones read longest ago go
# first, and anything older than 30 days.
_CODE_HASH = None


def _code_hash() -> str:
    import ast
    import hashlib

    here = os.path.dirname(os.path.abspath(__file__))
    src = b""  # every module: the segmentation calls most of them
    for name in sorted(os.listdir(here)):
        if name.endswith(".py") and name not in ("contours.py", "deps.py"):
            with open(os.path.join(here, name), "rb") as fh:
                src += fh.read() + b"\n"
    try:
        tree = ast.parse(src)
        for node in ast.walk(tree):
            body = getattr(node, "body", None)
            if isinstance(body, list):
                for s in body:
                    if isinstance(s, ast.Expr) and isinstance(s.value, ast.Constant) and isinstance(s.value.value, str):
                        s.value.value = ""
        txt = ast.dump(tree).encode()
    except Exception:
        txt = src
    h = hashlib.sha256(txt)
    vers = [f"py{sys.version_info[:3]}", f"np{np.__version__}", f"numba{_ss_eval_nb is not None}{_ff_height_nb is not None}"]
    for mod in ("scipy", "numba", "OCP", "OCC"):
        m = sys.modules.get(mod)
        vers.append(f"{mod}{getattr(m, '__version__', None) if m is not None else '-'}")
    h.update(repr(vers).encode())
    return h.hexdigest()


def _seg_cache_dir() -> Optional[str]:
    v = os.environ.get("REFIT_CACHE", "")
    if v == "0":
        return None
    if v:
        return v
    import tempfile

    return os.path.join(tempfile.gettempdir(), "refit-cache")


def _seg_cache_path(seg) -> Optional[str]:
    global _CODE_HASH
    d = _seg_cache_dir()
    if d is None:
        return None
    try:
        import hashlib
        import pickle

        if _CODE_HASH is None:
            _CODE_HASH = _code_hash()
        topo = seg.topo
        h = hashlib.sha256()
        h.update(_CODE_HASH.encode())
        h.update(pickle.dumps(TopoLite(topo), protocol=pickle.HIGHEST_PROTOCOL))
        for name in ("f_edges", "e_faces", "e_verts"):
            x = getattr(topo, name, None)
            try:
                h.update(pickle.dumps([x[i] for i in range(len(x))], protocol=pickle.HIGHEST_PROTOCOL))
            except Exception:
                h.update(repr(type(x)).encode())
        h.update(repr(sorted(seg._kw.items())).encode())
        g = globals()
        simple = (int, float, str, bool, type(None), tuple, list, dict, frozenset)
        # (the private ones are caches - _VOL_MEMO, _ALIVE - and anything
        # printed with a memory address would change the key at every run)
        # ⚠️ NOT THE HINTS: the segmentation never reads them (apply_hints
        # works on its regions after it), and with them in the key the second
        # conversion of --contours made test9's again for nothing
        gl = sorted((k, repr(g[k])) for k in g if k.isupper() and not k.startswith("_") and k != "HINTS" and isinstance(g[k], simple))
        h.update(repr([kv for kv in gl if " at 0x" not in kv[1]]).encode())
        return os.path.join(d, h.hexdigest()[:32] + ".seg.pkl")
    except Exception as ex:
        Log.debug(f"segmentation cache unavailable: {type(ex).__name__}: {ex}")
        return None


def _seg_cache_load(path: str):
    import pickle

    try:
        with open(path, "rb") as fh:
            regs = pickle.load(fh)
        os.utime(path)
        return regs
    except Exception:
        return None


def _seg_cache_save(path: str, regs) -> None:
    import pickle

    try:
        d = os.path.dirname(path)
        os.makedirs(d, exist_ok=True)
        tmp = path + f".{os.getpid()}.tmp"
        with open(tmp, "wb") as fh:
            pickle.dump(regs, fh, protocol=pickle.HIGHEST_PROTOCOL)
        os.replace(tmp, path)
        now = time.time()
        try:
            cap = float(os.environ.get("REFIT_CACHE_MB", "1024")) * 1e6
        except ValueError:
            cap = 1024e6
        ents = []
        for fn in os.listdir(d):
            p = os.path.join(d, fn)
            try:
                if fn.endswith(".seg.pkl") or (fn.endswith(".tmp") and now - os.path.getmtime(p) > 86400):
                    st_ = os.stat(p)
                    ents.append((st_.st_mtime, st_.st_size, p))
            except OSError:
                pass
        ents.sort(reverse=True)  # the last read first
        tot = 0.0
        for mt, sz, p in ents:
            tot += sz
            if p != path and (now - mt > 30 * 86400 or tot > cap or p.endswith(".tmp")):
                try:
                    os.unlink(p)
                except OSError:
                    pass
    except Exception as ex:
        Log.debug(f"segmentation cache not written: {type(ex).__name__}: {ex}")

