# 11ter. KNOWN FACES (--contours, an STL whose triangles are in the exporter's order)
# =============================================================================
#
# ⚠️ THE SEGMENTATION GUESSES WHAT THE FILE SAYS. Autodesk's exporter writes the triangles CAD face by CAD face, in a
# walk that can be replayed (tools/stl_order.py): the faces are known, 95-100% of them whole, before anything is
# fitted. They used to serve as hints for a second conversion, only where the first had cut one of them in many pieces
# - and the first had merged tangent faces, taken rows from the neighbours, left strips: of test19's 1,385 CAD faces
# 735 came out whole, 885 of test20's 1,081. Now they are the regions: Phase A merges nothing across the border of two
# of them, Phase K converts each as the one face it is, on the surface its vertices lie on, and the segmentation is
# left with what the engine refused, one known face at a time (test19: 1,303, test20: 1,024; test12 1,075 -> 1,289 of
# 1,328, in half the time).

from refit import *  # noqa: F401,F403
KNOWN = False  # HINTS are the CAD's faces, all of them, one each (see known_faces)
KNOWN_NEAR = 5e-3  # mm: the vertices of a face on a plane, cylinder, cone, sphere or torus (its edges are toleranced), or 4 MESH_ERR
KNOWN_FEW = 8  # a face of so few vertices takes any quadric holding them within twice the tolerance: they can't tell which


def known_faces(topo, lab: np.ndarray, rows: Optional[np.ndarray], given: Sequence["Hint"] = ()) -> List["Hint"]:
    """
    One Hint per face of the CAD: lab, a face number per facet of the input (refit/contours.py, file_faces), rows, what
    each lies on (stl_order.surfaces). given: hand fixes - the facets the user picked are one face more, of the type
    chosen, whatever the file says; one refused by an earlier try (see _FixRefused) takes none.
    """
    from scipy.spatial import cKDTree

    n = topo.nF
    C = np.array([topo.cents[i] for i in range(n)])
    A = np.array([topo.areas[i] for i in range(n)])
    lab = np.asarray(lab).astype(np.int64).copy()
    first = int(lab.max()) + 1
    given = [copy.copy(h) for h in given]  # (the conversion may be done again without the known faces)
    for h in given:
        h.known, h.areas, h.tris = True, np.zeros(0), np.zeros((0, 3, 3))
    out: List[Hint] = list(given)
    for k, h in enumerate(given):
        if h.result and not h.done:
            h.points = np.zeros((0, 3))
            continue
        h.done, h.result = False, ""
        d, j = cKDTree(C).query(h.points)
        lab[j[d < 1e-6 * max(float(np.ptp(C, axis=0).max()), 1.0)]] = first + k
        h.points = np.zeros((0, 3))  # (until its triangles come below: none if a later pick has them all)
    order = np.argsort(lab, kind="stable")
    for ts in np.split(order, np.flatnonzero(np.diff(lab[order])) + 1):
        l = int(lab[ts[0]])
        V = np.array([topo.verts[i][:3] for i in ts.tolist()])
        back = np.einsum("ij,ij->i", np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), np.array([topo.norms[i] for i in ts.tolist()])) < 0.0
        V[back] = V[back][:, ::-1]
        if l >= first:
            h = given[l - first]
            h.points, h.areas, h.tris = C[ts], A[ts], V
        else:
            out.append(Hint("auto", C[ts], areas=A[ts], max_dev=2.0, known=True, tris=V, row=None if rows is None else rows[l]))
    return out


class _FixRefused(Exception):
    """a hand fix over faces the file tells was refused (no surface holds it, or the engine didn't build it): the conversion
    starts again without it, its triangles the file's faces again. Left to the segmentation, three old ones of test15's
    made 608 faces of its 88"""


def known_owner(faces, verts, normals, areas) -> np.ndarray:
    """per planar face of a shape made of the input's facets, the known face it is part of (its index in HINTS); -1"""
    from scipy.spatial import cKDTree

    out = np.full(len(faces), -1)
    pl = [i for i in range(len(faces)) if normals[i] is not None and len(verts[i]) >= 3]
    if not pl:
        return out
    pts = np.vstack([h.points for h in HINTS])
    gid = np.repeat(np.arange(len(HINTS)), [len(h.points) for h in HINTS])
    diag = float(np.linalg.norm(np.ptp(pts, axis=0)))
    cents = np.array([np.asarray(verts[i]).mean(axis=0) for i in pl])
    d, j = cKDTree(pts).query(cents)
    one = np.array([len(verts[i]) == 3 for i in pl]) & (d < 1e-9 * diag)  # (a triangle of the input as it was)
    out[np.array(pl)[one]] = gid[j[one]]
    sel = [i for i, x in zip(pl, one) if not x]
    if sel:
        c = cents[~one]
        rad = np.array([float(np.linalg.norm(np.asarray(verts[i]) - q, axis=1).max()) for i, q in zip(sel, c)])
        own = _hint_owner(len(sel), lambda q: [np.asarray(verts[sel[q]])] if len(verts[sel[q]]) == 3 else _poly_rings(faces[sel[q]]), c, rad,
                          [normals[i] for i in sel], 2e-5 * diag, np.array([areas[i] for i in sel]))
        for q, g in own.items():
            out[sel[q]] = g
    return out


def _topo_owner(topo) -> np.ndarray:
    # (pverts, the polygons as they are: in verts a vertex on a chord is the chord's far end - see Topo._chord_verts - and
    # a triangle of test0 so stretched over the plane beside it went to that)
    n = topo.nF
    return known_owner(topo.faces, [topo.pverts[i] for i in range(n)], [topo.norms[i] if topo.planar[i] else None for i in range(n)], topo.areas)


def _known_prim(row: np.ndarray, P: np.ndarray) -> Optional[Prim]:
    """the plane, cylinder, cone, sphere or torus of a row of stl_order.surfaces, set again on the vertices P it holds
    to the file's precision (the others are on an edge the CAD approximated)"""
    k = int(row[0])
    if k < 0:
        return None
    a, r = row[1:4].copy(), row[4:9]
    if k == 0:
        p = Prim(PLANE, a * r[0], a)
    elif k == 2:
        p = Prim(SPHERE, a, None, float(r[0]))
    elif k == 1:
        p = Prim(AXIAL, r[0:3].copy(), a, float(r[3]), float(r[4]))
    else:
        p = Prim(TORUS, r[0:3].copy(), a, float(r[3]), 0.0, float(r[4]))
    eps = max(coord_eps(float(np.abs(P).max())), MESH_ERR)
    near = max(KNOWN_NEAR, 4.0 * eps)
    on = P[np.abs(p.dist(P)) <= 3.0 * eps]
    if len(on) < 4:
        on = P
    if k == 0:
        q = fit_plane(on)
        return q if q is not None and _worst(q, on) <= max(_worst(p, on), eps) else p
    if k == 1:
        # ⚠️ A CYLINDER WHOSE RIMS THE CAD APPROXIMATED READS AS A CONE, its taper their noise (test12: 112 of them), and
        # its radius a hundredth off (test0's r 3 read 3.016): the cylinder wherever it holds the vertices about as
        # well, then the round radius that does.
        t = (P - p.center) @ p.axis
        m = 0.5 * float(t.max() + t.min())
        r = float(p.r0 + p.slope * m)
        c = lm_refine(Prim(AXIAL, p.center + m * p.axis, p.axis, r, 0.0), P, stall=True) if r > 0.0 else None
        if c is not None and _worst(c, P) <= min(near, max(1.7 * _worst(p, P), 3.0 * eps)):
            w = _worst(c, P)
            for g in (1.0, 0.5, 0.25, 0.1, 0.05) if w > 3.0 * eps else ():
                r = g * round(c.r0 / g)
                if not (0.0 < abs(r - c.r0) <= 0.02 * c.r0 and r > 0.0):
                    continue
                q = lm_refine(c, P, fix_r=r, stall=True)
                if q is None:
                    continue
                if _worst(q, P) <= 1.25 * w:
                    return q
                # (or the one most vertices are on to the file's precision, the rest within an edge's tolerance)
                for _ in range(8):
                    d = np.abs(q.dist(P))
                    q = lm_refine(q, P[d <= max(float(np.quantile(d, 0.6)), eps)], fix_r=r, stall=True) or q
                d = np.abs(q.dist(P))
                if int((d <= 3.0 * eps).sum()) >= max(7, 0.4 * len(P)) and float(d.max()) <= near:
                    return q
            return c
    try:
        q = lm_refine(p, on, stall=True)
    except Exception:
        q = None
    return q if q is not None and _worst(q, on) <= max(_worst(p, on), eps) else p


def _known_chains(g: int, P: np.ndarray, T: np.ndarray, across, prims: Dict[int, Prim], turn: float = 25.0) -> list:
    """the border of known face g (its points P, triangles T) as _rim_points wants it: cut where the neighbour changes
    (across: of the side a -> b of g, the face beyond) and at corners.
    ⚠️ NOT ROUND A SPOT _one_sheet LEFT OUT: beyond it is g itself, and curves through its sides bent the sheets of
    test27's two ribbons 0.1 mm off"""
    out = []
    for L in _tri_loops(T) or []:
        m = len(L)
        Q = P[L]
        nb = across(Q, np.roll(Q, -1, axis=0))
        D = np.roll(Q, -1, axis=0) - Q
        D = D / np.maximum(np.linalg.norm(D, axis=1), 1e-300)[:, None]
        cut = [k for k in range(m) if nb[k] != nb[k - 1] or float(D[k] @ D[k - 1]) < math.cos(math.radians(turn))]
        if not cut and nb[0] != g:
            out.append((L + [L[0]], True, prims.get(int(nb[0]))))
        for i, k in enumerate(cut):
            if nb[k] == g:
                continue
            e = cut[(i + 1) % len(cut)]
            e = e if e > k else e + m
            out.append(([L[j % m] for j in range(k, e + 1)], False, prims.get(int(nb[k]))))
    return out


def _sheet_task(h: "Hint", topo, G: List[int], tol_fit: float, chains=None) -> tuple:
    """
    What _worker_sheet wants for the known face h, now the facets G of topo; chains: (P, T) -> its border.
    ⚠️ LOOKED AT ON ITS TRIANGLES. Phase A has merged the flat ones into polygons, and the mean of a crescent's vertices
    is not on it: a face of test19 (3 mm2, a strip about a corner) was refused a sheet that passes 0.0003 from all of it.
    """
    P, k = np.unique(np.round(h.tris.reshape(-1, 3), 9), axis=0, return_inverse=True)
    T = k.reshape(-1, 3)
    T = T[(T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 2] != T[:, 0])]
    whole = P[T]
    if _tri_loops(T) is None:
        T = _one_sheet(T)
        P, k = P[np.unique(T)], np.unique(T, return_inverse=True)[1]
        T = k.reshape(-1, 3)
    ch = chains(P, T) if chains is not None else []
    Q = whole  # (all of it, what _one_sheet left out too)
    at = np.vstack([Q.mean(axis=1), *(0.5 * (Q[:, j] + Q[:, (j + 1) % 3]) for j in range(3))])
    return (P, T, tol_fit, at, max(_hint_check_tol(tol_fit), 1.5 * _chord_sag(topo, G)), _rim_points(P, ch, tol_fit),
            np.array([c[0] for c in ch if len(c[0]) == 2], int).reshape(-1, 2))


def _sheet_cap(cap: float, sag: float) -> float:
    """how far off its facets a known face's sheet can stand: cap, or what chords of their turn sag (_chord_sag) up to 2.5 of them"""
    return max(cap, min(2.5 * cap, 1.5 * sag))


def _merge_known_cones(regions: List[Region], topo: Topo, tol_fit: float, diag: float) -> List[Region]:
    """
    Neighbouring faces of the file that are pieces of one cone, made into one: axis, slope and apex the same to fitting
    precision, and one cone within a hundredth of the tolerance on the vertices of both. The pieces stay in its
    fallback, each with its own hint: converted one by one if the whole is refused. ⚠️ NOT THE HAND FIXES: two groups
    the user marked are two faces.
    """
    regs: List[Optional[Region]] = list(regions)
    owner = {i: k for k, R in enumerate(regs) if R.forced.row is not None and R.prim.kind == AXIAL and abs(R.prim.slope) > 1e-9 for i in R.faces}
    pairs = set()
    for fs in topo.e_faces if len(set(owner.values())) > 1 else ():
        ks = sorted({owner[i] for i in fs if i in owner})
        pairs.update(zip(ks, ks[1:]))
    tol = min(max(2.0 * tol_fit, 1e-5 * diag), max(1e-5, 0.01 * tol_fit))

    def one(ra, rb):
        pa, pb = ra.prim, rb.prim
        dot = float(pa.axis @ pb.axis)
        if dot < 0.0:  # (the same cone, its axis the other way)
            pb = Prim(AXIAL, pb.center, -pb.axis, pb.r0, -pb.slope)
        if abs(dot) < math.cos(math.radians(0.05)) or abs(pa.slope - pb.slope) > max(1e-5, 0.02 * tol_fit):
            return None
        apex = [p.center - p.axis * (p.r0 / p.slope) for p in (pa, pb)]
        if float(np.linalg.norm(apex[0] - apex[1])) > max(1e-5, 1e-5 * diag):
            return None
        union = sorted(set(ra.faces) | set(rb.faces))
        P = np.vstack([topo.verts[i] for i in union])
        # (a short sector's own apex is poorly told: the cone of both first, then either one's)
        fits = [refit_exact(union, topo.verts, topo.norms, topo.areas, AXIAL, init=pa), *sorted((pa, pb), key=lambda p: _worst(p, P))]
        p = next((p for p in fits if p is not None and _worst(p, P) <= tol), None)
        if p is None:
            return None
        R = describe_region(p, topo, union)
        R.closed_u = _boundary_winds(p, topo, union)  # (as for any face of the file: see known_regions)
        R.coverage = 1.0 if R.closed_u else min(R.coverage, 0.97)
        R.forced, R.repeated, R.note = ra.forced, True, "pieces of one cone, as the file tells them"
        R.fobjs = [topo.faces[i] for i in union]
        R.fallback = [q for r in (ra, rb) for q in r.fallback or [r]]
        return R

    refused = set()
    while pairs - refused:
        a, b = min(pairs - refused)
        R = one(regs[a], regs[b])
        if R is None:
            refused.add((a, b))
            continue
        regs[a], regs[b] = R, None
        pairs = {tuple(sorted(a if k == b else k for k in q)) for q in pairs if q != (a, b)}
        refused = {q for q in refused if a not in q and b not in q}
    return [R for R in regs if R is not None]


def known_regions(topo, own: np.ndarray, tol_fit: float, max_edge_tol: float, eng, min_faces: int, allow_free: bool, threads: int, measure) -> List[Region]:
    """
    Phase K's regions: each known face still in two facets or more, whole, on the surface it lies on. In turn the exact
    one its vertices tell (stl_order), the simplest quadric within twice the tolerance where the
    vertices are few, one free-form sheet on its triangles (fit_sheet). What none holds is left to the segmentation. measure: called with the quadrics' regions,
    before the sheets (the mesh's chord sag is read off them).
    """
    groups: Dict[int, List[int]] = defaultdict(list)
    for i, g in enumerate(own.tolist()):
        if g >= 0:
            groups[g].append(i)
    cap = 2.0 * max_edge_tol
    out: List[Region] = []
    loose = []

    def region(g, pr, G):
        R = describe_region(pr, topo, G)
        # (the whole face is there: it goes round if its border does, however few the facets)
        if pr.kind in (AXIAL, TORUS):
            R.closed_u = _boundary_winds(pr, topo, G)
            R.coverage = 1.0 if R.closed_u else min(R.coverage, 0.97)
        R.forced, R.repeated, R.note = HINTS[g], True, "a face the file tells"
        R.fobjs = [topo.faces[i] for i in G]
        return R

    refused = False
    for g in sorted(groups):  # (the hand fixes come first: see known_faces)
        h, G = HINTS[g], groups[g]
        if refused and h.row is not None:
            raise _FixRefused
        if h.done or len(G) < 2:
            continue
        P = np.unique(np.round(h.tris.reshape(-1, 3), 9), axis=0)
        if h.row is None:  # (a hand fix: the type is the user's)
            got = [region(g, pr, F) for pr, F in fit_hint(h.kind, topo, G, tol_fit, min_faces, allow_free)]
            worst = max((R.max_res for R in got), default=math.inf)
            if worst <= HINT_MAX_DEV * max_edge_tol:
                out += got
            else:
                h.result = f"no {h.kind} fits its {len(G)} facets" if not got else (
                    f"its {h.kind} stands {worst:.2g} mm off the facets, past {HINT_MAX_DEV * max_edge_tol:.2g} mm")
                refused = True
            continue
        pr = _known_prim(h.row, P)
        if pr is not None and _worst(pr, P) > max(2.0 * KNOWN_NEAR, 4.0 * MESH_ERR):  # (twice: see stl_order._nearly)
            pr = None
        if pr is None and h.row[9] <= KNOWN_FEW:
            pr = fit_hint_quadric("auto", topo.verts, topo.norms, topo.areas, G, tol_fit)
        if pr is None:
            loose.append((g, G))
            continue
        pr.rms = float(np.sqrt(np.mean(pr.dist(P) ** 2)))
        R = region(g, pr, G)
        # (a dome: all round the axis and closed on it, with one rim - a sheet lies over it, a torus has a pole there)
        if pr.kind == TORUS and R.closed_u and not _is_ring(topo, G):
            loose.append((g, G))
            continue
        out.append(R)
    measure(out)
    # (a surface through the vertices the facets aren't chords of is not theirs: no deeper than the mesh's chords elsewhere
    # - see apply_hints - nor, past an edge's ceiling, than their own turn makes them: three facets of test14, all but
    # flat, on a cylinder r 0.7 half a turn round, an edge 0.7 mm off)
    keep = []
    for R in out:
        lim = math.inf
        if R.prim.kind != PLANE and R.forced.row is not None:
            c_ = eng.facet_cap(R)[0]
            lim = HINT_FACET_SLACK * c_ if c_ is not None else math.inf
            if R.sag > cap:
                lim = min(lim, max(cap, 1.5 * _chord_sag(topo, R.faces)))
        if R.sag > lim:
            Log.debug(f"  {R.label()}: its facets sag {R.sag:.1e}, chords of it would {lim:.1e} at most: not its surface")
            loose.append((HINTS.index(R.forced), list(R.faces)))
        else:
            keep.append(R)
    diag = float(np.linalg.norm(topo.vpos.max(axis=0) - topo.vpos.min(axis=0)))
    out = _merge_known_cones(keep, topo, tol_fit, diag)
    if len(out) < len(keep):
        Log.info(f'Known cone coalescing: {len(keep)} -> {len(out)} regions')
    if loose and allow_free:
        loose.sort(key=lambda x: -len(HINTS[x[0]].tris))
        # (each side of every triangle, by its two ends, and the known face it is of)
        V = np.vstack([h.tris for h in HINTS])
        ids = np.unique(np.round(V.reshape(-1, 3), 9), axis=0, return_inverse=True)
        pts, k = ids[0], np.asarray(ids[1]).reshape(-1, 3)
        gid = np.repeat(np.arange(len(HINTS)), [len(h.tris) for h in HINTS])
        key = np.concatenate([k[:, j] * len(pts) + k[:, (j + 1) % 3] for j in range(3)])
        order = np.argsort(key, kind="stable")
        key, side = key[order], np.tile(gid, 3)[order]
        at = {q: i for i, q in enumerate(map(tuple, pts.tolist()))}

        def across(A, B):
            a, b = (np.array([at[q] for q in map(tuple, np.round(X, 9).tolist())]) for X in (A, B))
            want = b * len(pts) + a
            j = np.minimum(np.searchsorted(key, want), len(key) - 1)
            return np.where(key[j] == want, side[j], -1)

        prims = {HINTS.index(q.forced): R.prim for R in out for q in R.fallback or [R]}
        for g in range(len(HINTS)):  # (the flat faces that are one facet already)
            row = HINTS[g].row
            if g not in prims and row is not None and row[0] == 0:
                prims[g] = Prim(PLANE, row[1:4] * row[4], row[1:4].copy())
        tasks = [_sheet_task(HINTS[g], topo, G, tol_fit, lambda P, T, g=g: _known_chains(g, P, T, across, prims)) for g, G in loose]
        pool = _seed_pool(threads) if len(tasks) > 1 else None
        for (g, G), task, pr in zip(loose, tasks, map(_worker_sheet, tasks) if pool is None else pool.map(_worker_sheet, tasks)):
            R = region(g, pr, G) if pr is not None else None
            if R is not None:
                R.sag = float(np.abs(pr.dist(task[3])).max())
            worst = max(R.max_res, R.sag) if R is not None else math.inf
            if worst > _sheet_cap(cap, _chord_sag(topo, G)):
                pr = fit_hint_quadric("auto", topo.verts, topo.norms, topo.areas, G, tol_fit)
                R = region(g, pr, G) if pr is not None else None
                if R is not None and R.sag <= cap:
                    out.append(R)
                    continue
                Log.debug(f"  known face {g + 1}: no surface holds its {len(G)} facets" + ("" if R is None else f" ({worst:.1e} mm)"))
                continue
            out.append(R)
    return out


def run_phase(
    shape,
    which: str,
    tol: Optional[float],
    max_edge_tol: Optional[float],
    min_faces: int,
    allow_sphere: bool,
    allow_cone: bool,
    allow_torus: bool,
    allow_free: bool = True,
    validate: bool = False,
    threads: int = 1,
) -> PhaseResult:
    """which = 'B' (holes only), 'C' (all curved features) or 'K' (the known faces, each as it is: see known_regions)."""
    is_b, is_k = which == "B", which == "K"
    Log.banner("PHASE B — circular holes" if is_b else "PHASE K — the CAD's faces, as the file tells them" if is_k else "PHASE C — fillets, chamfers, countersinks, spheres, bosses")
    t_all = time.perf_counter()
    res = PhaseResult(shape=shape)
    res.faces_before = count_sub(shape, TopAbs_FACE)
    res.free_before = count_free_edges(shape)
    res.vol_before = shape_volume(shape)

    topo = Topo(shape)
    # ⚠️ THE ENGINE'S TOPO IS OF THE SAME SHAPE: the pairs of vertices whose
    # chord each vertex lies on (_chord_pairs, a third of a Topo: 4 s of
    # test18's) are the same, vertex by vertex - the map is filled by the
    # constructor, and a change of the mesh gives the Topo a new one, never
    # touches this one.
    chord_pairs = topo._cp_cache
    diag = float(np.linalg.norm(topo.vpos.max(axis=0) - topo.vpos.min(axis=0)))
    tol_fit = tol if (tol and tol > 0) else auto_tol(diag)
    tol_grow = min(10.0 * tol_fit, 1e-3 * diag)
    if max_edge_tol is None or max_edge_tol <= 0:
        max_edge_tol = edge_ceiling(tol_fit, diag)
    Log.info(f"Faces {topo.nF:,} · diagonal {diag:.1f} mm · vertex-surface tolerance {tol_fit:.1e} mm · edge tolerance ceiling {max_edge_tol:.1e} mm")

    t0 = time.perf_counter()
    if KNOWN:  # (no region goes past the border of a known face: the facets beyond it aren't its neighbours)
        own = _topo_owner(topo)
        topo.adj = [{j for j in a if own[j] == own[i]} for i, a in enumerate(topo.adj)]
        if is_k:  # (every vertex of a known face is on it, a chord's or not)
            topo.verts = dict(topo.pverts)
    regions = [] if is_k else segment_curved(
        topo, tol_fit, tol_grow, diag, min_faces=min_faces, allow_sphere=allow_sphere, allow_cone=allow_cone, allow_torus=allow_torus, allow_free=allow_free, only_cyl=is_b, threads=threads
    )
    for R in regions:
        R.fobjs = [topo.faces[i] for i in R.faces]
    # ⚠️ REPETITION = FEATURE. A weird radius that shows up ONCE among four
    # facets is noise from a fillet zone; the same radius showing up twelve
    # times across the part is a repeated feature (a mill pass repeated,
    # a series of grooves) and should be rebuilt even if it sits amid loose
    # facets.
    sig = defaultdict(int)
    for R in regions:
        sig[_prim_signature(R.prim)] += 1
    for R in regions:
        R.repeated = sig[_prim_signature(R.prim)] >= 3
    if is_b:
        regions = [R for R in regions if R.closed_u and R.concave]
        Log.info(f"Candidate holes (cylinders closed 360 degrees, concave): {len(regions)}")
    Log.debug(f"Segmentation in {time.perf_counter() - t0:.2f}s")
    if not regions and not is_k:
        Log.info("No region to convert.")
        res.shape = shape
        res.faces_after = res.faces_before
        res.free_after = res.free_before
        res.vol_after = res.vol_before
        res.max_tol = max_tolerance(shape)
        res.seconds = time.perf_counter() - t_all
        return res

    eng = Engine(shape, tol_fit, diag, max_edge_tol, allow_polyline=not is_b, verbose=(Log.level <= 10), chord_pairs=chord_pairs)
    # ⚠️ A FACET IS A CHORD OF ITS SURFACE, NEVER MORE. A disc planed flat on
    # top of a test14 boss (r2.5, ringed by a torus fillet) has vertices only
    # on its rim: a r21 sphere goes through all of them and through the
    # fillet's first row, and stands 0.13 mm above the flat top in the
    # middle. The edge ceiling lets it through - it widens with the region's
    # own sag, for coarse meshes - but no exporter leaves a 0.13 mm chord
    # where its exact surfaces sag 0.045 at most: those facets aren't chords
    # of that sphere. Measured once, on the first curved phase's regions.

    def measure(regions):
        if MESH_SAG is None:
            # (the known faces lie on theirs: exact is as near as the vertices are. With none exact there is no measure,
            # and a cone 0.35 mm off four facets of test10, cut to 0.001 mm, was let through)
            err = 1.5 * MESH_ERR if is_k else 0.0
            _set_state(MESH_SAG=_measure_mesh_sag(regions, tol_fit, err))
            _set_state(MESH_TURN=_measure_mesh_turn(regions, tol_fit, err))
            if MESH_SAG is not None:
                Log.info(f"Mesh chord sag (on its exact regions): {MESH_SAG:.1e} mm"
                         + (f", {MESH_TURN[0]:.1e} per mm of radius up to r {MESH_TURN[1]:.1f}" if MESH_TURN is not None and MESH_TURN[0] is not None else ""))
        eng.sag_cap = None if MESH_SAG is None else 2.0 * MESH_SAG + 2.0 * tol_fit
        eng.sag_turn = MESH_TURN if MESH_SAG is not None else None

    eng.min_faces_hint = min_faces
    if is_k:
        regions = known_regions(topo, own, tol_fit, max_edge_tol, eng, min_faces, allow_free, threads, measure)
        kinds = Counter(R.prim.label().lower() for R in regions)
        Log.info(f"{len(set(own[own >= 0].tolist()))} known faces · {len(regions)} in more facets than one, each on its surface: "
                 + ", ".join(f"{n} {k}" for k, n in kinds.most_common()) + f"   [{time.perf_counter() - t0:.1f}s]")
    else:
        measure(regions)
    # (the hand fixes: regions of their own, converted first - see apply_hints)
    if HINTS and not is_b and not KNOWN:
        regions = apply_hints(regions, topo, tol_fit, max_edge_tol, min_faces, allow_free, eng=eng)
    # order: large regions first (more analytic boundary for the following ones)
    order = sorted(range(len(regions)), key=lambda k: (getattr(regions[k], "forced", None) is None, -sum(topo.areas[i] for i in regions[k].faces)))
    pending = list(order)
    split_parts: List[Region] = []
    # ⚠️ two passes: a region rejected only because a neighbor was still
    # tessellated can succeed once the neighbor has been converted.
    for round_ in range(2):
        again = []
        for k in pending:
            R = regions[k]
            ok, why = eng.convert(R, strict_hole=is_b)

            # (a fillet rejected with the leftover facets it took at its
            # corners: as it was without them, at once, before its neighbours
            # are converted against a boundary still tessellated)
            if not ok and R.bare is not None:
                B = R.bare
                B.fobjs = [topo.faces[i] for i in B.faces]
                B.status, B.note = "", ""
                ok, why = eng.convert(B, strict_hole=is_b)
                if ok:
                    regions[k] = B
            # (a surface going (almost) all the way round whose boundary isn't
            # two rings, or whose seam can't be laid - test17's bowl, its
            # rims cut in 40 and 47 sides with no vertex in line: in two
            # pieces around the axis, see angular_pieces)
            split_now = "ambiguous angular coverage" in why or "region closed 360 degrees" in why or (round_ == 1 and R.closed_u and "seam" in why)
            # (the facets a torus left out for not being its chords - test16's
            # hanging hole, whose wall the barrel through its end rounds had
            # taken - as the cylinder or cone they lie on, at once)
            if ok and getattr(R, "left_fobjs", None):
                n_w = _left_out_walls(eng, R, min_faces, is_b, split_parts)
                if n_w:
                    Log.debug(f"  {R.label()}: the facets it left out converted as {n_w} axial faces")
            # (a filled piece the engine refused - a wire crossing itself once
            # trimmed, test17's 147-facet corner - in two halves, each filled
            # again and converted at once, down to min_faces facets)
            if not ok and getattr(R.prim, "fill", None) is not None:
                n_p, n_q = _refill(eng, R, min_faces, is_b, split_parts)
                if n_q:
                    Log.debug(f"  {R.label()} filled again in {n_q} pieces: {n_p} converted")
            # ⚠️ A QUADRIC THAT IS NOT THE SURFACE SAGS BY WHAT IT MISSES. The
            # r 2.1 rounds at the root of test15's arm change radius along
            # their edge: the seeds made cylinders of them, 66 and 67 facets
            # over 50 degrees (too many and too wide for the merges of weak
            # regions), 3-4 tolerances off their vertices, and the engine
            # refused them for facets sagging 5.1e-3 and 5.6e-3 where the
            # mesh's chords may sag 4.8e-3 - the misfit, not the chords: 133
            # facets left as strips. A cylinder, cone, torus or sphere that
            # isn't exact and is refused for that is filled instead on its
            # own facets (one patch, by interpolation or on the facets), held
            # to that same cap, and converted at once.
            if (not ok and allow_free and not is_b and "the facets sag" in why and R.prim.kind in (AXIAL, TORUS, SPHERE) and eng.sag_cap is not None
                    and getattr(R, "forced", None) is None and R.rms > _exact_lim(R, eng.tol_fit) and len(R.fobjs) >= 2 * min_faces):
                rf_ = [topo.face_index(f) for f in R.fobjs]
                if all(i >= 0 for i in rf_):
                    # (one patch or none - on the facets themselves if need be: a
                    # round's vertices come in rows - not pieces of it)
                    fl_ = PatchFiller(topo, eng.tol_fit, min_faces)
                    a_ = fl_.whole_args(sorted(rf_))
                    pr_ = fit_fill(*a_, eng.sag_cap, chords="rim") if a_ is not None else None
                    got_ = [(pr_, [topo.faces[i] for i in sorted(rf_)])] if fl_.whole_ok(sorted(rf_), pr_, eng.sag_cap, eng.sag_cap) else []
                    n_p = 0
                    for pr, fo in got_:
                        tp_ = eng.topo
                        G = [tp_.face_index(f) for f in fo]
                        if any(i < 0 for i in G):
                            continue
                        Q = describe_region(pr, tp_, G)
                        Q.fobjs = fo
                        Q.repeated = R.repeated
                        Q.note = "filled in place of a quadric off its facets"
                        if eng.convert(Q, strict_hole=is_b)[0]:
                            n_p += 1
                        split_parts.append(Q)
                    Log.debug(f"  {R.label()} filled on its facets instead: {'no patch holds' if not got_ else 'converted' if n_p else 'refused'}")
            # ⚠️ A MERGED PATCH REFUSED AT ITS COARSE EDGE: HALVES BEFORE PIECES.
            # test17's bore-floor corners meet the floor's exact circle along
            # facets 3.7 mm long, the circle a chord's sag (0.13) off the patch
            # between their vertices: refused, each came back as the twenty
            # pieces it was merged from, tori and cylinders of 4-30 facets and
            # the loose facets between them. On the last pass such a patch is
            # cut in halves first and each filled again (_refill); if one goes
            # in, the halves stay - a half refused in turn stays mesh, as the
            # strip along that edge does.
            if not ok and round_ == 1 and getattr(R.prim, "merged", None) is not None and R.fallback and "polygonal edge tolerance" in why:
                R.prim.fill = R.prim.merged
                n_p, n_q = _refill(eng, R, min_faces, is_b, split_parts)
                R.prim.fill = None
                if n_p:
                    R.fallback = []
                    Log.debug(f"  {R.label()} filled again in {n_q} pieces instead of its own: {n_p} converted")
            if not ok and not is_b and split_now:
                parts = angular_pieces(R, topo, min_faces)
                if parts:
                    n_p = 0
                    for Q in parts:
                        Q.fobjs = [topo.faces[i] for i in Q.faces]
                        Q.repeated = R.repeated
                        if eng.convert(Q, strict_hole=is_b)[0]:
                            n_p += 1
                        Q.note = (Q.note + " · " if Q.note else "") + "piece of a surface going round"
                    # (a hand fix's surface in pieces is still that fix, built if all of them are: test17's r 25.2 bore,
                    # a hint of 571 facets closed with one ring, went in as 8 pieces and was reported rejected)
                    if getattr(R, "forced", None) is not None:
                        for Q in parts:
                            Q.forced = R.forced
                        if n_p == len(parts):
                            R.superseded = True
                    split_parts.extend(parts)
                    Log.debug(f"  {R.label()} in {len(parts)} pieces around the axis: {n_p} converted")
            # ⚠️ "amid tessellated facets" depends on WHEN you look: if the
            # neighbors get converted in the meantime, the boundary is no
            # longer a field of loose facets and the region should be
            # retried.
            if not ok and round_ == 0 and ("polygonal" in why or "tolerance" in why or "seam" in why or "tessellated" in why):
                again.append(k)
        if not again:
            break
        pending = again
        Log.info(f"Second pass on {len(pending)} regions rejected for polygonal boundaries")
    # a rejected swept face or free-form patch: what it had replaced, as it was
    # (and a rejected piece's own pieces in turn: a late fill merged into a
    # merged patch - _fill_late)
    backs = []
    todo = [R for R in regions if R.fallback and R.status.startswith("rejected")]
    while todo:
        R = todo.pop(0)
        for Q in R.fallback:
            if any(Q is B for B in backs):
                continue
            Q.fobjs = [topo.faces[i] for i in Q.faces]
            Q.status, Q.note = "", ""
            eng.convert(Q, strict_hole=is_b)
            Q.note = (Q.note + " · " if Q.note else "") + "in place of a rejected swept face"
            backs.append(Q)
            if Q.fallback and Q.status.startswith("rejected"):
                todo.append(Q)
    # (a known face refused - on its quadric, a side of it too far off: eleven facets of test18 on a cone, three of
    # test20's, so few vertices can't tell which; on a sheet held at its border's curves, two of them crossing at a corner
    # 0.01 mm wide - as one sheet held at its vertices alone)
    for R in regions + backs if is_k and allow_free else ():
        # (a cone of several faces refused: each of them is in backs, on its own)
        if not R.status.startswith("rejected") or R.forced.row is None or R.fallback:
            continue
        tp_ = eng.topo
        G = [tp_.face_index(f) for f in R.fobjs]
        pr = _worker_sheet(_sheet_task(R.forced, tp_, G, tol_fit)) if G and min(G) >= 0 else None
        if pr is None:
            continue
        Q = describe_region(pr, tp_, G)
        Q.sag = float(np.abs(pr.dist(R.forced.tris.mean(axis=1))).max())
        if Q.sag > _sheet_cap(2.0 * max_edge_tol, _chord_sag(tp_, G)):  # (four long facets of test10, 0.1 mm off)
            Log.debug(f"  {R.label()}: a sheet by its vertices alone would stand {Q.sag:.1e} off its facets: they stay")
            continue
        Q.forced, Q.repeated, Q.note, Q.fobjs = R.forced, True, "one sheet, by its vertices alone", [tp_.faces[i] for i in G]
        if eng.convert(Q, strict_hole=False)[0]:
            R.superseded = True
            split_parts.append(Q)
    regions = regions + backs + split_parts
    # (one line per hand fix: a ring cut in two is one fix, built if all its pieces are)
    by_hint: Dict[int, List[Region]] = defaultdict(list)
    for R in regions:
        if getattr(R, "forced", None) is not None and not getattr(R, "superseded", False):
            if is_k and R.fallback:  # (a cone of several faces of the file: all of them, or none - they are in backs)
                for q in R.fallback if R.status == "OK" else ():
                    by_hint[HINTS.index(q.forced)].append(R)
                continue
            by_hint[HINTS.index(R.forced)].append(R)
    for g, Rs in sorted(by_hint.items()):
        h = HINTS[g]
        tag = f"Hand fix {g + 1} ({h.kind}{', ' + h.label if h.label else ''})"
        bad = [R for R in Rs if R.status != "OK"]
        if h.row is not None:  # (a face of the file, not a hand fix)
            h.done = not bad
            continue
        if not bad:
            h.done = True
            kinds = "/".join(sorted({R.prim.label().lower() for R in Rs}))
            what = f"one {kinds} face" if len(Rs) == 1 else f"{len(Rs)} {kinds} faces (a ring, or a patch with a hole, cut in {len(Rs)})"
            h.result = f"{what}, {sum(len(R.faces) for R in Rs)} facets, vertices within {max(R.max_res for R in Rs):.1e} mm"
            Log.ok(f"{tag}: {h.result}")
        else:
            h.result = bad[0].status if len(Rs) == 1 else f"{len(Rs) - len(bad)} of {len(Rs)} pieces built - {bad[0].status}"
            Log.warn(f"{tag}: {h.result}" + (" - what the segmentation made of it converted instead" if any(R.fallback for R in bad) else ""))
            if is_k:
                raise _FixRefused

    res.shape = eng.shape
    # ⚠️ EVERY REPLACEMENT IS CHECKED, THE SUM ISN'T ALWAYS. On test12 four
    # faces came out of Phase C with an invalid edge (two small clusters: a
    # cone and a sliver plane, a torus and a sphere), each fine when its
    # region went in and broken by a neighbour's later; the final Phase A,
    # which rolls back only from a VALID start, spread them to 52 faces and
    # the STEP writer wrote an EMPTY file. Repaired on a copy, kept only if
    # it leaves fewer invalid faces, the same faces, no new free edge and the
    # same volume.
    _CHECKED_VALID[0] = None
    if is_valid(res.shape):
        _CHECKED_VALID[0] = res.shape  # (for the Phase A after: see _valid_handed_over)
    else:
        nbad = lambda sh: sum(1 for f in explore(sh, TopAbs_FACE) if check_detail(td_Face(f)))
        b0, f0, v0 = nbad(res.shape), count_free_edges(res.shape), shape_volume(res.shape)

        def keeps(fx):
            return (fx is not None and not fx.IsNull() and nbad(fx) < b0 and count_sub(fx, TopAbs_FACE) == count_sub(res.shape, TopAbs_FACE)
                    and count_free_edges(fx) <= f0 and abs(shape_volume(fx) - v0) <= 1e-5 * max(abs(v0), 1e-9))

        # first the edges of the invalid faces alone (SameParameter and the
        # vertices' tolerance: on test12 that was all of it); ShapeFix on the
        # whole solid mended them too, but opened two free edges
        fx = None
        try:
            fx = copy_shape(res.shape)
            for f in explore(fx, TopAbs_FACE):
                f = td_Face(f)
                if check_detail(f):
                    for e in explore(f, TopAbs_EDGE):
                        _ShapeFix.ShapeFix_Edge().FixSameParameter(td_Edge(e), f)
                        _ShapeFix.ShapeFix_Edge().FixVertexTolerance(td_Edge(e), f)
        except Exception as e:
            Log.debug(f"edge repair failed: {e}")
            fx = None
        if not keeps(fx):
            try:
                sf = ShapeFix_Shape(copy_shape(res.shape))
                sf.SetPrecision(1e-7)
                sf.SetMaxTolerance(max_edge_tol)
                sf.Perform()
                fx = sf.Shape()
            except Exception as e:
                Log.debug(f"ShapeFix failed: {e}")
                fx = None
        if keeps(fx):
            Log.info(f"Invalid faces after the replacements: {b0} -> {nbad(fx)} (edges repaired)")
            res.shape = fx
        else:
            Log.warn(f"{b0} invalid faces after the replacements, not mended")
    res.regions = regions
    res.n_ok = sum(1 for R in regions if R.status == "OK")
    res.n_fail = len(regions) - res.n_ok
    res.faces_after = count_sub(res.shape, TopAbs_FACE)
    res.free_after = count_free_edges(res.shape)
    res.vol_after = shape_volume(res.shape)
    res.max_tol = max_tolerance(res.shape)
    res.seconds = time.perf_counter() - t_all
    if res.max_tol > max_edge_tol:
        Log.warn("Maximum tolerance beyond the ceiling: " + worst_tolerance_entity(res.shape))
    _print_regions(regions, "Regions:")
    Log.ok(
        f"Converted {res.n_ok}/{len(regions)} regions · faces {res.faces_before:,} -> "
        f"{res.faces_after:,} · free edges {res.free_before} -> {res.free_after} · "
        f"volume {res.vol_before:.3f} -> {res.vol_after:.3f} mm3 "
        f"({100 * (res.vol_after - res.vol_before) / max(abs(res.vol_before), 1e-9):+.4f}%) · "
        f"max tolerance {res.max_tol:.1e} mm   [{res.seconds:.1f}s]"
    )
    if res.free_after != res.free_before:
        Log.error("The number of free edges changed: this should NOT happen, please report it.")
    if validate:
        ok = is_valid(res.shape)
        (Log.ok if ok else Log.warn)(f"BRepCheck: {'OK' if ok else 'NOT valid'}")
    return res

