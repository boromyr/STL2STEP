# 10. LOCAL REPLACEMENT ENGINE (one region at a time, with rollback)
# =============================================================================
#
# For each region:
#   1. boundary -> chains (consecutive edges with the same neighbor);
#   2. each chain: if the neighbor is analytic and the vertices lie on the
#      exact intersection curve -> ONE new analytic edge between the
#      EXISTING vertices; otherwise the polygonal edges are kept as they
#      are (shared with the tessellated neighbor, pcurve added in place);
#   3. new face = surface + wire (+ seam if closed 360 degrees);
#   4. checks on the face (validity, area);
#   5. BRepTools_ReShape: region's faces -> new face, chains -> new edges in
#      the neighbors too;
#   6. checks on the solid (free edges unchanged, valid neighboring faces,
#      consistent orientation, volume within the chords' slack);
#   7. if a check fails: the shape stays as it was before.


from refit import *  # noqa: F401,F403
@dataclass
class Chain:
    edges: List[int]  # edge indices (Topo), in traversal order
    fwd: List[bool]  # True = traversed from FirstVertex to LastVertex
    verts: List[int]  # vertices in order (len = edges+1; closed: first==last)
    nb: int  # neighboring face (Topo index), -1 = free boundary
    closed: bool = False


@dataclass
class Loop:
    chains: List[Chain]


class Engine:
    def __init__(self, shape, tol_fit: float, diag: float, max_edge_tol: float, allow_polyline: bool = True, verbose: bool = False, chord_pairs: Optional[dict] = None):
        self.shape = shape
        self.tol_fit = tol_fit
        self.tol_curve = 2.0 * tol_fit  # (what the arcs' phase asks too: ARC_TOL_FACTOR; see _curve_tol)
        self.diag = diag
        self.max_edge_tol = max_edge_tol
        self.allow_polyline = allow_polyline
        self.verbose = verbose
        self.registry = TopTools_IndexedMapOfShape()  # analytic curved faces
        self.analytic: Dict[int, "Prim"] = {}  # registry id -> Prim
        self.topo = Topo(shape, chord_pairs=chord_pairs)
        self.free0 = count_free_edges(shape)
        self.vol0 = shape_volume(shape)
        self.n_ok = 0
        self.n_fail = 0
        self.sag_cap: Optional[float] = None  # the mesh's chords sag no more (run_phase)
        self.sag_turn = None  # (sag per mm of radius, largest radius, [(radius, sag)]): _measure_mesh_turn
        self.min_faces_hint = 4  # the segmentation's min_faces (run_phase)
        self.log: List[str] = []
        self._in_line, self._seam_skip, self._seam_used = False, set(), None  # (see _other_seams)

    # --- analytic primitives of the neighbors ---------------------------------
    def prim_of_face(self, i: int) -> Optional["Prim"]:
        f = self.topo.faces[i]
        k = self.registry.FindIndex(f)
        if k > 0 and k in self.analytic:
            return self.analytic[k]
        return plane_prim_of_face(self.topo, i)

    def _register(self, face, prim):
        k = self.registry.Add(face)
        self.analytic[k] = prim

    # --- boundary chains ---------------------------------------------------------
    def region_loops(self, rf: List[int]) -> Tuple[Optional[List[Loop]], str]:
        topo = self.topo
        rset = set(rf)
        bnd: Dict[int, int] = {}  # edge -> region face
        for i in rf:
            for k in topo.f_edges[i]:
                fs = topo.e_faces[k]
                inside = [f for f in fs if f in rset]
                if len(fs) < 2:
                    return None, "free boundary of the mesh"
                if len(inside) == 1:
                    bnd[k] = i
        if not bnd:
            return None, "no boundary"

        def walk(topological: bool):
            """(dir_edge, loops) or None if a loop doesn't close."""
            dir_edge: Dict[int, Tuple[int, int]] = {}
            out_v: Dict[int, List[int]] = defaultdict(list)
            if topological:
                # ⚠️ THE CENTROID CAN SIT ON THE WRONG SIDE. Phase A's merged
                # faces are non-convex polygons, and their centroid can fall
                # outside them: the side test below then reverses an edge and
                # the walk stops (test12: 24 regions, a 360-degree o6 hole
                # among them, all manifold, no pinch). The B-Rep says it
                # exactly: the edge's orientation in its face's wire.
                for k, i in bnd.items():
                    o = None
                    for e in explore(topo.faces[i], TopAbs_EDGE):
                        if topo.emap.FindIndex(e) - 1 == k:
                            o = e.Orientation()
                            break
                    if o is None:
                        return None
                    a, b = topo.e_verts[k]
                    if o == TopAbs_REVERSED:
                        a, b = b, a
                    dir_edge[k] = (a, b)
                    out_v[a].append(k)
            else:
                # direction of travel: the face's interior to the left relative
                # to the outward normal (independent of OCC's orientation
                # conventions)
                undecided: List[int] = []
                for k, i in bnd.items():
                    a, b = topo.e_verts[k]
                    A, B = topo.vpos[a], topo.vpos[b]
                    n = topo.norms[i]
                    inward = np.cross(n, B - A)
                    s_ = float((topo.cents[i] - 0.5 * (A + B)) @ inward)
                    # ⚠️ A COLLAPSED FACET (two coincident vertices, area 4e-13
                    # on test10) has its centroid ON the edge: s = 0 and no
                    # side to tell. Its direction is taken from the boundary's
                    # continuity instead - with a coin toss, one chamfer in two
                    # was left as mesh ("boundary can't be closed").
                    if abs(s_) <= 1e-9 * max(float((B - A) @ (B - A)), 1e-30):
                        undecided.append(k)
                        continue
                    if s_ < 0:
                        a, b = b, a
                    dir_edge[k] = (a, b)
                    out_v[a].append(k)
                for k in undecided:
                    a, b = topo.e_verts[k]
                    n_in_a = sum(1 for e in dir_edge.values() if e[1] == a)
                    if n_in_a <= len(out_v.get(a, [])):
                        a, b = b, a
                    dir_edge[k] = (a, b)
                    out_v[a].append(k)

            # traversal by rotating around the vertex (handles degree-4 nodes)
            def next_edge(k_in: int) -> Optional[int]:
                a, b = dir_edge[k_in]
                cands = out_v.get(b, [])
                if len(cands) == 1:
                    return cands[0]
                if not cands:
                    return None
                f = bnd[k_in]
                seen = set()
                for _ in range(64):
                    es_at_b = [e for e in topo.f_edges[f] if b in topo.e_verts[e] and e != k_in]
                    es_at_b = [e for e in es_at_b if e not in seen]
                    if not es_at_b:
                        return None
                    e = es_at_b[0]
                    seen.add(e)
                    if e in bnd:
                        return e if bnd[e] == f and dir_edge[e][0] == b else None
                    nxt = [g for g in topo.e_faces[e] if g in rset and g != f]
                    if not nxt:
                        return None
                    f, k_in = nxt[0], e
                return None

            used = set()
            loops: List[List[int]] = []
            for k0 in sorted(bnd):
                if k0 in used:
                    continue
                seq, k = [], k0
                while k is not None and k not in used:
                    used.add(k)
                    seq.append(k)
                    k = next_edge(k)
                if k != k0 and (not seq or dir_edge[seq[-1]][1] != dir_edge[seq[0]][0]):
                    return None
                loops.append(seq)
            return dir_edge, loops

        walked = walk(False)
        # (only for a conversion: the segmentation's own checks - a strip, a
        # fillet's rail joining a region - keep the stricter answer, or they
        # grow regions the engine then rejects: test8 479 -> 488 faces)
        # and not where the boundary pinches: there the engine trims the
        # pinched facets and converts the rest, which works better than a
        # walk through the pinch (test8: a 79-facet patch then rejected)
        if walked is None and getattr(self, "shape", None) is not None and not self._pinch_vertices(rf):
            walked = walk(True)
        if walked is None:
            return None, "boundary can't be closed"
        dir_edge, loops = walked

        # chains: split where the neighbor changes
        out: List[Loop] = []
        for seq in loops:
            nbs = []
            for k in seq:
                fs = [f for f in topo.e_faces[k] if f not in rset]
                nbs.append(fs[0] if fs else -1)
            n = len(seq)
            starts = [j for j in range(n) if nbs[j] != nbs[j - 1]]
            chains: List[Chain] = []
            if not starts:
                ch = Chain([], [], [dir_edge[seq[0]][0]], nbs[0], closed=True)
                for k in seq:
                    ch.edges.append(k)
                    ch.fwd.append(dir_edge[k][0] == topo.e_verts[k][0])
                    ch.verts.append(dir_edge[k][1])
                chains.append(ch)
            else:
                for si, s in enumerate(starts):
                    e_ = starts[(si + 1) % len(starts)]
                    idxs = list(range(s, e_)) if e_ > s else list(range(s, n)) + list(range(0, e_))
                    ch = Chain([], [], [dir_edge[seq[idxs[0]]][0]], nbs[s])
                    for j in idxs:
                        k = seq[j]
                        ch.edges.append(k)
                        ch.fwd.append(dir_edge[k][0] == topo.e_verts[k][0])
                        ch.verts.append(dir_edge[k][1])
                    chains.append(ch)
            out.append(Loop(chains))
        return out, ""

    # --- converting a region -----------------------------------------------------
    def _safe(self, *a, **k) -> Tuple[bool, str]:
        """
        _convert() with the safety net.
        ⚠️ NOTHING DIES HERE. The engine works on a COPY (self.shape only
        changes after validation), so a region that blows up halfway
        through is simply a discarded region: the part stays as it was and
        the run continues. Without this, a single sick primitive used to
        throw away all the work already done - on test9 with --tol 0.0005
        it was a cone degenerated by the refinement (see LM_MAX_SLOPE) and
        the script died after twenty minutes of Phase C.
        The only things the engine touches IN PLACE are the tolerances of
        shared vertices and edges, and those have a backup: they're
        restored here.
        """
        try:
            return self._convert(*a, **k)
        except KeyboardInterrupt:
            raise
        except Exception as ex:
            try:
                self._restore_all(getattr(self, "_vtol_backup", None) or {})
            except Exception:
                pass
            self._vtol_backup = {}
            import traceback

            Log.debug(f"    !! exception during conversion: {type(ex).__name__}: {ex}" + traceback.format_exc()[-700:].replace("\n", " | "))
            return False, f"exception {type(ex).__name__}"

    def _chord_cap(self, R: Region) -> Optional[float]:
        """
        ⚠️ A REGULAR POLYGON SAGS AS DEEP AS ITS SIDES, AT ANY RADIUS.
        The mesh's chord sag is measured once, on the regions that fit
        exactly (MESH_SAG, MESH_TURN), and OpenSCAD's sides are a fixed
        number per circle: test17's exact regions are r 1.5-2.5 rounds
        sagging 0.015, and its r 21.5 boss wall - 47 flat sides, every
        corner on the circle to a float - sags 0.048 and was refused at
        0.035, four times over, left as planes, fans and swept bands.
        The region proves its own sag when the vertices are the CAD's
        (three in ten on the surface to a few float roundings), its flat
        facets are chords (chord_depth; on a torus, every vertex on it) and
        at least three of them are the widest around the axis, all as wide:
        the sides of a polygon, not one flat a surface happens to pass the
        rims of. Then it may sag 1.5 times what a chord that wide sags (on
        a torus, the turn around its axis at the outer radius plus the turn
        around the tube: the rim's 49 sides and 10-degree profile, 0.044).
        None otherwise.
        """
        topo = self.topo
        p = R.prim
        ix = [topo.face_index(f) for f in R.fobjs]
        if not ix or any(i < 0 for i in ix):
            return None
        P = np.unique(np.round(np.vstack([topo.verts[i] for i in ix]), 9), axis=0)
        eps = coord_eps(float(np.abs(P).max()))
        if int((np.abs(p.dist(P)) <= 10.0 * eps).sum()) < 0.3 * len(P):
            return None
        u, v = ortho_frame(p.axis)
        lim = math.radians(CHORD_MAX_DEG)

        def turn(ang):
            ang = np.angle(np.exp(1j * (ang - ang[0])))
            return float(ang.max() - ang.min())

        ext, deep = [], 0.0
        for i in ix:
            V = topo.verts[i]
            if not topo.planar[i]:
                continue
            D = V - p.center
            A = turn(np.arctan2(D @ v, D @ u))
            if p.kind == AXIAL:
                if chord_depth(p, V, self.tol_fit) is None:
                    continue
                t = D @ p.axis
                rho = float(np.max(np.abs(p.r0 + p.slope * t)))
                dep = rho * (1.0 - math.cos(0.5 * A)) / math.hypot(1.0, p.slope)
            else:
                if float(np.abs(p.dist(V)).max()) > self.tol_fit:
                    continue
                t = D @ p.axis
                rad = D - np.outer(t, p.axis)
                rho_v = np.linalg.norm(rad, axis=1)
                B = turn(np.arctan2(t, rho_v - p.r0))
                if B > lim:
                    continue
                dep = float(rho_v.max()) * (1.0 - math.cos(0.5 * A)) + p.r1 * (1.0 - math.cos(0.5 * B))
            if A > lim:
                continue
            ext.append(A)
            deep = max(deep, dep)
        if not ext:
            return None
        A = max(ext)
        if sum(1 for e in ext if e >= 0.75 * A) < 3:
            return None
        return 1.5 * deep + 2.0 * self.tol_fit

    def _rescue_axial(self, R: Region, ix: List[int], good: List[int], cap: float):
        """(cylinder or cone, positions in ix of the facets it holds) for a
        region whose surface misses the facets that are its chords (see
        convert): fitted on them, the facets off it let go, the largest
        connected part kept and fitted again, three times. (None, None) if
        it ends up holding fewer than the engine's minimum."""
        topo = self.topo
        cur = [ix[j] for j in good]
        pos = {i: j for j, i in enumerate(ix)}
        q = None
        for _ in range(3):
            try:
                q = refit_exact(cur, topo.verts, topo.norms, topo.areas, AXIAL)
            except Exception:
                q = None
            if q is None:
                return None, None
            keep = []
            for j in good:
                i = ix[j]
                V = topo.verts[i]
                if float(np.abs(q.dist(V)).max()) <= self.tol_fit and float(np.abs(q.normal_at(V) @ topo.norms[i]).min()) > 0.9:
                    keep.append(i)
            if len(keep) < max(3, self.min_faces_hint):
                return None, None
            comps = sorted(_face_groups(set(keep), topo.adj), key=lambda g: (-len(g), min(g)))
            nxt = sorted(comps[0])
            if nxt == sorted(cur):
                break
            cur = nxt
        if len(cur) < max(3, self.min_faces_hint) or region_sag(q, topo, cur) > cap:
            return None, None
        P = np.vstack([topo.verts[i] for i in cur])
        if float(np.abs(q.dist(P)).max()) > self.tol_fit:
            return None, None
        return q, sorted(pos[i] for i in cur)

    def _refresh_fobjs(self, R: Region) -> None:
        """
        ⚠️ A FACET REBUILT BY A NEIGHBOUR'S CONVERSION IS STILL THE REGION'S. ReShape rebuilds every face over a
        vertex or edge it replaced, not only the converted region's: a facet across a corner of it comes back a new
        TShape, same vertices, same place, and the region holding it read "region's faces no longer present" - test9's
        coarse cones r 270 (three facets of 34 mm2, a hint each, vertices within 7e-7 mm) rejected twice on the
        viewer's options (-a 0.005), three planes each. The missing facet is found again by its vertices.
        """
        topo = self.topo
        miss = [j for j, f in enumerate(R.fobjs) if topo.face_index(f) < 0]
        if not miss:
            return
        # (no memo of the centres: the Topo is updated in place, faces come and
        # go, and a stale array indexed past the face list - test14 crashed)
        C = np.array([topo.cents[i] for i in range(len(topo.faces))]).reshape(-1, 3)
        eps = 1e-6 * max(float(self.diag), 1.0)
        fo = list(R.fobjs)
        for j in miss:
            V = np.unique(face_vertices(fo[j]).round(9), axis=0)
            if not len(V) or not len(C):
                return
            d = np.linalg.norm(C - V.mean(axis=0), axis=1)
            hit = None
            for k in np.argsort(d)[:3].tolist():
                if d[k] > eps:
                    break
                W = np.unique(face_vertices(topo.faces[k]).round(9), axis=0)
                if len(W) == len(V) and np.abs(W - V).max() <= eps:
                    hit = k
                    break
            if hit is None:
                # ⚠️ ...AND A KNOWN FACE'S BY THE FACE THEY ARE OF: a neighbour's rim made an arc took vertices from a
                # merged facet of test12's planes, and it was no longer found by them
                h = getattr(R, "forced", None)
                if h is not None and h.known:
                    lo, hi = h.tris.reshape(-1, 3).min(axis=0) - eps, h.tris.reshape(-1, 3).max(axis=0) + eps
                    near = [i for i in np.flatnonzero(np.all((C >= lo) & (C <= hi), axis=1)).tolist() if topo.planar[i]]
                    own = known_owner([topo.faces[i] for i in near], [topo.pverts[i] for i in near], [topo.norms[i] for i in near], [topo.areas[i] for i in near])
                    g = HINTS.index(h)
                    G = [i for i, k in zip(near, own.tolist()) if k == g]
                    if sum(topo.areas[i] for i in G) >= 0.98 * float(h.areas.sum()):
                        R.faces, R.fobjs = G, [topo.faces[i] for i in G]
                        return
                # (not a plane's: its outline is then the neighbour's curve and the facet's sides at once, and test23's
                # end faces crossed themselves, a blend's 12 mm border beside them in five pieces)
                if R.prim.kind != PLANE:
                    hit = self._less_vertices(V, face_area(fo[j]), C, eps)
                if hit is None:
                    return
            fo[j] = topo.faces[hit]
        R.fobjs = fo

    def _less_vertices(self, V: np.ndarray, area: float, C: np.ndarray, eps: float) -> Optional[int]:
        """
        The planar face on the vertices V but for some of them, its area within 2% of `area`; None if there isn't one.
        ⚠️ A NEIGHBOUR'S RIM MADE ONE CURVE TAKES THE VERTICES ALONG IT: a facet of test17's knob lost some to a blend's,
        and the knob, 442 facets, was turned away for that one: two cylinders and 32 flats.
        """
        topo = self.topo
        lo, hi = V.min(axis=0) - eps, V.max(axis=0) + eps
        for k in np.flatnonzero(np.all((C >= lo) & (C <= hi), axis=1)).tolist():
            if not topo.planar[k] or abs(topo.areas[k] - area) > 0.02 * area:
                continue
            W = np.unique(face_vertices(topo.faces[k]).round(9), axis=0)
            if 3 <= len(W) < len(V) and all(np.abs(V - w).max(axis=1).min() <= eps for w in W):
                return k
        return None

    def facet_cap(self, R: Region):
        """(how deep R's facets may sag below its surface - the mesh's chords elsewhere, see run_phase - or None,
        whether its rows of facets are uneven)"""
        cap = self.sag_cap
        # (an exporter that limits the ANGLE between chords sags deeper on a
        # bigger radius: see _measure_mesh_turn)
        uneven = _tube_rows_uneven(R, self.topo)
        if cap is not None and self.sag_turn is not None and not uneven:
            rho = _region_radius(R)
            if rho is not None:
                k_, r_max, pairs = self.sag_turn
                if k_ is not None:
                    cap = max(cap, 1.5 * min(rho, 4.0 * r_max) * k_ + 2.0 * self.tol_fit)
                near = [x for r_, x in pairs if 0.5 * rho <= r_ <= 2.0 * rho]
                if near:
                    cap = max(cap, 1.5 * max(near) + 2.0 * self.tol_fit)
        # (a thread's surfaces are proven by the screw, turn after turn: their
        # facets may sag as deep as their own sides do on the helix -
        # test17's root, r 12.6 at OpenSCAD's 9-degree steps, sags 0.04)
        if cap is not None and getattr(R.prim, "chord_ok", None) is not None:
            cap = max(cap, float(R.prim.chord_ok))
        if cap is not None and R.sag > cap and R.prim.kind in (AXIAL, TORUS) and not uneven:
            cc = self._chord_cap(R)
            if cc is not None:
                cap = max(cap, cc)
        return cap, uneven

    def convert(self, R: Region, strict_hole: bool = False) -> Tuple[bool, str]:
        self._refresh_fobjs(R)
        self._known = getattr(R, "forced", None) is not None and R.forced.known
        cap, uneven = self.facet_cap(R)
        # (a hand fix: the user chose the surface, its facets all go in)
        if cap is not None and R.sag > cap and getattr(R, "forced", None) is None:
            # the facets that aren't chords stay tessellated, if the surface
            # holds the others within the tolerance: the boss's own r2 torus,
            # found once the sphere is gone, only had the flat top in it (its
            # rim on the torus' crest) and sits on the rest to 6e-4; the r21
            # sphere misses the fillet's first row by 1.3e-2, it's the
            # surface that's wrong
            ix = [self.topo.face_index(f) for f in R.fobjs]
            good = [j for j, i in enumerate(ix) if i >= 0 and region_sag(R.prim, self.topo, [i]) <= cap]
            dev = float(np.abs(R.prim.dist(np.vstack([self.topo.verts[ix[j]] for j in good]))).max()) if good else math.inf
            # ⚠️ THE WRONG SURFACE THROUGH THE RIGHT FACETS. test17's flange
            # wall, a cylinder r 50 two millimetres tall, came out of the
            # seeds as an r 50 sphere through its two rings (two coaxial
            # circles lie on a sphere as well), with the foot's whole flat face
            # and two rows of the round above it: past the foot it still
            # missed the round's rows, and the wall stayed 72 planar strips.
            # On what's left the simplest surface is fitted again, the facets
            # it doesn't hold let go, and again: the wall is a cylinder.
            # ⚠️ AND WHEN ALMOST NO FACET IS A CHORD OF IT: test18's short band
            # of an r 16 cylinder (303 degrees, 169 strips, on it within 4e-6)
            # took two faces more from a neighbouring hint and came out of the
            # seeds an r 16.28 sphere through its two rings: every strip sags
            # 0.29 below it, none was left to fit on, and the band stayed 171
            # planar faces. Then the cylinder is looked for on all of them.
            low = len(good) < max(3, self.min_faces_hint)
            if (low or dev > self.tol_fit) and len(ix) >= max(3, self.min_faces_hint):
                q_, good_ = self._rescue_axial(R, ix, [j for j, i in enumerate(ix) if i >= 0] if low else good, cap)
                if q_ is not None:
                    Log.debug(f"  {R.label()} sags {R.sag:.1e} and misses {dev:.1e}: {q_.label()} on {len(good_)} of its {len(ix)} facets instead")
                    R2_ = describe_region(q_, self.topo, [ix[j] for j in good_])
                    R.prim, R.rms, R.max_res = q_, R2_.rms, R2_.max_res
                    R.coverage, R.closed_u, R.concave, R.t_lo, R.t_hi = R2_.coverage, R2_.closed_u, R2_.concave, R2_.t_lo, R2_.t_hi
                    good = good_
                    dev = float(np.abs(q_.dist(np.vstack([self.topo.verts[ix[j]] for j in good]))).max())
            if len(good) < max(3, self.min_faces_hint) or dev > self.tol_fit:
                self.n_fail += 1
                R.status = f"rejected: the facets sag {R.sag:.1e} below it, the mesh's chords at most {cap:.1e}"
                Log.debug(f"  {R.label()} -> {R.status}")
                return False, R.status[10:]
            R.left_out = f"{len(ix) - len(good)} facets that aren't chords of it left out"
            gs_ = set(good)
            R.left_fobjs = [R.fobjs[j] for j in range(len(ix)) if j not in gs_]
            R.faces = [R.faces[j] for j in good]
            R.fobjs = [R.fobjs[j] for j in good]
            R.sag = region_sag(R.prim, self.topo, [ix[j] for j in good])
        mt0 = max_tolerance(self.shape) if self.verbose else 0.0
        ok, why = self._safe(R, strict_hole)
        if not ok and self.verbose:
            Log.debug(f"    first strategy: {why}")
        if not ok and self._known and R.closed_u and R.prim.kind == AXIAL and abs(R.prim.slope) > 1e-9 and ("twice" in why or "invalid face" in why or "mesh" in why):
            ok, why = self._other_seams(R, strict_hole, why)
        # ⚠️ SECOND STRATEGY: if the planar neighbor rebuilt with the exact
        # arc comes out invalid (or the orientation doesn't work out, which
        # is the same case seen from the other attempt), retry leaving the
        # boundaries with the planes POLYGONAL: the analytic face still
        # converts, the boundary stays the mesh's.
        retry = "neighbor" in why or "orientation" in why or "volume" in why
        if not ok and not strict_hole and retry:
            ok2, why2 = self._safe(R, strict_hole, analytic_planes=False)
            if ok2:
                ok, why = ok2, why2
                R.note += " · boundaries with the planes left polygonal"
            elif "neighbor" in why2 or "orientation" in why2 or "volume" in why2:
                # ⚠️ THIRD STRATEGY: no new edge, anywhere. Needed when the
                # neighbor is a CLOSED analytic face (an already-converted
                # hole, with its own seam): rebuilding its boundary breaks
                # it ("wire:NotConnected"). This way the region still
                # becomes an exact surface and the contour stays IDENTICAL
                # to the mesh: no neighbor is touched, no new sliver.
                ok3, why3 = self._safe(R, strict_hole, analytic_planes=False, analytic_curved=False)
                if ok3:
                    ok, why = ok3, why3
                    R.note += " · contour left polygonal"
        # ⚠️ FOURTH STRATEGY: no curves "stretched through the vertices".
        # When the exact intersection doesn't exist, the code falls back
        # to a circle (or a line) passing through the chain's vertices.
        # That circle sits within a tenth of the tolerance of the surface,
        # but does NOT lie on it: projected in (u,v) it pokes a couple of
        # tenths of a millimeter outside the contour and the wire comes
        # out self-intersecting. It costs little to retry leaving that
        # chain polygonal: the analytic face still converts and it's much
        # better than a tessellated region.
        if not ok and not strict_hole and ("SelfIntersecting" in why or "Intersecting" in why):
            ok4, why4 = self._safe(R, strict_hole, fitted_curves=False)
            if ok4:
                ok, why = ok4, why4
                R.note += " · approximated boundaries left polygonal"
        # ⚠️ FIFTH STRATEGY: A FACE THE MESHER CAN'T LAY IS ITS CONTOUR'S
        # FAULT. A corner patch of test17's window at -20 degrees (184
        # facets) met the window's side round along a generic intersection
        # standing 0.017 off the chain's vertices - inside its loose
        # yardstick, twice the chain's segments - and BRepMesh gave up on
        # the face: 56 planes of mesh where its two twins, polygonal there,
        # came out whole. The same region with no new edge anywhere (the
        # third strategy's contour) before it's left as mesh.
        if not ok and not strict_hole and "triangulate" in why:
            ok5, why5 = self._safe(R, strict_hole, analytic_planes=False, analytic_curved=False)
            if ok5:
                ok, why = ok5, why5
                R.note += " · contour left polygonal (the mesher refused it)"
        # ⚠️ SIXTH STRATEGY: A REGION IN PIECES IS ITS LARGEST PIECE. test9's
        # tube of 25 facets lost one to the cylinder rescued beside it and fell
        # in two parts: one face with two outer wires apart is invalid
        # (InvalidImbricationOfWires), and all 25 stayed planes. The largest
        # connected part is tried on its own, the rest left tessellated.
        if not ok and not strict_hole and ("Imbrication" in why or "Unorientable" in why):
            ix_ = [self.topo.face_index(f) for f in R.fobjs]
            if all(i >= 0 for i in ix_):
                comps_ = sorted(_face_groups(set(ix_), self.topo.adj), key=lambda g: (-len(g), min(g)))
                if len(comps_) > 1 and len(comps_[0]) >= max(3, self.min_faces_hint):
                    was_ = (R.faces, R.fobjs, getattr(R, "left_fobjs", None), R.sag, R.left_out)
                    keep_ = [j for j, i in enumerate(ix_) if i in comps_[0]]
                    ks_ = set(keep_)
                    R.left_fobjs = list(was_[2] or []) + [R.fobjs[j] for j in range(len(ix_)) if j not in ks_]
                    R.faces = [R.faces[j] for j in keep_]
                    R.fobjs = [R.fobjs[j] for j in keep_]
                    R.sag = region_sag(R.prim, self.topo, [ix_[j] for j in keep_])
                    R.left_out = f"{len(ix_) - len(keep_)} facets apart from the rest left out"
                    ok6, why6 = self._safe(R, strict_hole)
                    if ok6:
                        ok, why = ok6, why6
                    else:
                        R.faces, R.fobjs, R.sag, R.left_out = was_[0], was_[1], was_[3], was_[4]
                        if was_[2] is None:
                            del R.left_fobjs
                        else:
                            R.left_fobjs = was_[2]
        if self.verbose:
            mt1 = max_tolerance(self.shape)
            if mt1 > max(mt0 * 1.5, self.max_edge_tol):
                Log.debug(f"    !! max tolerance rose from {mt0:.1e} to {mt1:.1e} ({'accepted' if ok else 'discarded'})")
        if ok:
            self.n_ok += 1
            R.status = "OK"
        else:
            self.n_fail += 1
            R.status = "rejected: " + why
        if self.verbose or not ok:
            Log.debug(f"  {R.label()} -> {R.status}")
        return ok, why

    def _convert(self, R: Region, strict_hole: bool, analytic_planes: bool = True, analytic_curved: bool = True, fitted_curves: bool = True) -> Tuple[bool, str]:
        topo = self.topo
        prim = R.prim
        rf = [topo.face_index(f) for f in R.fobjs]
        if any(i < 0 for i in rf):
            return False, "region's faces no longer present"
        # ⚠️ ONE FACE, ONE PIECE. A region whose facets aren't all joined by
        # their sides (others took the ones between, or a merge joined them
        # across a vertex) closes into an outer ring and a second one beside
        # it, not inside: read as a hole, InvalidImbricationOfWires. A
        # 223-facet patch of test15, holding every vertex to 4e-4, was
        # refused for a 3-facet island 0.07 mm off it and stayed strips. The
        # largest piece is the region and the others are left to whoever
        # comes next - of a patch only, and if they are a twentieth of it at
        # most: a surface of revolution closed on itself comes here in
        # pieces by right (test16: three regions of 226, 295 and 102 facets,
        # 129 faces more and 8 circles fewer when halved this way).
        if len(rf) >= 4 and prim.kind == FREE:
            big_ = largest_component(sorted(rf), topo.adj)
            if len(big_) < len(rf) and 20 * (len(rf) - len(big_)) <= len(rf) and len(big_) >= max(3, self.min_faces_hint):
                bs_ = set(big_)
                if self.verbose:
                    Log.debug(f"    in {len(_face_groups(set(rf), topo.adj))} pieces: the largest, {len(big_)} of {len(rf)} facets, converted")
                R.left_fobjs = list(getattr(R, "left_fobjs", None) or []) + [f for f, i in zip(R.fobjs, rf) if i not in bs_]
                R.fobjs = [f for f, i in zip(R.fobjs, rf) if i in bs_]
                rf = [i for i in rf if i in bs_]
                R.faces = list(rf)
        rset = set(rf)
        self._rset = rset
        self._rf = rf
        loops, why = self.region_loops(rf)
        # ⚠️ BOUNDARY CAN'T BE CLOSED: almost always a pinch vertex, where
        # two stretches of the same region's boundary touch (sliver
        # facets). The facets passing through those vertices are removed,
        # the largest component is kept and it's retried: the bulk of the
        # region converts, the slivers stay tessellated.
        # ⚠️ ...AND RINGS THAT TOUCH. An island of other facets inside the
        # region whose rim reaches the region's own at one vertex closes into
        # two rings sharing that vertex: valid in memory (the vertex's
        # tolerance), IntersectingWires once written - STEP carries no
        # tolerance (test14: 13 faces like that, 9 of them invalid in the
        # file, the whole part with them). Same remedy: the facets at the
        # shared vertex go.
        # (a ring meeting the same vertex twice, a figure eight, reads back
        # fine: test14's two r6 cones do - but not on a torus: test17's
        # bore floor round, R8.5 r2, went round a window blend's island
        # that way, and the file split the ring at the vertex into an outer
        # wire and a hole touching it - InvalidImbricationOfWires, the part
        # invalid. Off the axial surfaces a figure eight counts as touching.)
        def rings_touch(loops_):
            eight_ok = prim.kind in (PLANE, AXIAL, FREE) and not getattr(R, "_no_eight", False)
            if loops_ is None or (len(loops_) < 2 and eight_ok):
                return False
            pinch_ = self._pinch_vertices(rf)
            if not pinch_:
                return False
            seen_ = defaultdict(set)
            twice = False
            for n_, L in enumerate(loops_):
                seq = []
                for ch in L.chains:
                    for v in ch.verts:
                        if not seq or seq[-1] != v:
                            seq.append(v)
                if len(seq) > 1 and seq[0] == seq[-1]:
                    seq.pop()
                for v in seq:
                    if v in pinch_:
                        seen_[v].add(n_)
                if not eight_ok:
                    cnt = Counter(v for v in seq if v in pinch_)
                    twice = twice or any(c > 1 for c in cnt.values())
            return twice or any(len(x) > 1 for x in seen_.values())

        for _ in range(3):
            if loops is not None and not rings_touch(loops):
                break
            pinch = self._pinch_vertices(rf)
            if not pinch:
                break
            keep_ = [i for i in rf if not (set(topo.e_verts[k][0] for k in topo.f_edges[i]) | set(topo.e_verts[k][1] for k in topo.f_edges[i])) & pinch]
            keep_ = largest_component(keep_, topo.adj)
            if len(keep_) < max(4, len(rf) // 2):
                break
            rf = keep_
            rset = set(rf)
            self._rset = rset
            self._rf = rf
            R.faces = [i for i in rf]
            R.fobjs = [topo.faces[i] for i in rf]
            loops, why = self.region_loops(rf)
        if loops is None:
            return False, why
        if rings_touch(loops):
            return False, "the boundary touches itself at a vertex"
        if strict_hole:
            if not (prim.kind == AXIAL and abs(prim.slope) < 1e-12 and R.closed_u and R.concave):
                return False, "not a through/blind cylindrical hole"
            if len(loops) != 2 or any(len(L.chains) != 1 or not L.chains[0].closed for L in loops):
                desc = "; ".join(
                    f"ring {k}: {len(L.chains)} chains, neighbors "
                    + ",".join(("plane" if (ch.nb >= 0 and topo.planar[ch.nb] and topo.nverts[ch.nb] > 4) else f"facet{topo.nverts[ch.nb] if ch.nb >= 0 else ''}") for ch in L.chains[:6])
                    for k, L in enumerate(loops)
                )
                return False, f"the hole's boundary isn't made of two simple rings ({desc})"
            for L in loops:
                nb = L.chains[0].nb
                if nb < 0 or not topo.planar[nb]:
                    return False, "the hole doesn't end on planar faces"
                if abs(abs(float(topo.norms[nb] @ prim.axis)) - 1.0) > 1e-4:
                    return False, "opening face not orthogonal to the axis"
        # ⚠️ A FACE GOING ROUND CAN HAVE HOLES TOO. Besides its two rings
        # (each going once round the axis) test17's 47-gon wall, once its
        # chords were all its own (_reclaim_chords), closed round the window
        # blends' feet and a few loose facets: four to ten loops, refused,
        # the wall cut in three pieces around the axis. The loops that go
        # round are the rings, the others holes - their own wires, the seam
        # kept clear of them (_seam_clearance looks at every loop).
        if R.closed_u and len(loops) > 2:
            rings = [L for L in loops if abs(self._loop_turns(L, prim)) > 0.5]
            if len(rings) == 2:
                loops = rings + [L for L in loops if all(L is not q for q in rings)]
        if R.closed_u and (len(loops) < 2 or sum(abs(self._loop_turns(L, prim)) > 0.5 for L in loops[:2]) != 2 or any(abs(self._loop_turns(L, prim)) > 0.5 for L in loops[2:])):
            return False, f"region closed 360 degrees with {len(loops)} rings (expected 2)"
        if not R.closed_u and prim.kind in (AXIAL, TORUS) and R.coverage > 0.97:
            return False, "ambiguous angular coverage"

        # --- surface: frame chosen away from the seam ----------------------------
        C = np.array([topo.cents[i] for i in rf])
        W = np.array([max(topo.areas[i], 1e-12) for i in rf])
        ref = None
        pole_axis = None
        if prim.kind == SPHERE:
            d = C - prim.center
            d = d / np.maximum(np.linalg.norm(d, axis=1), 1e-12)[:, None]
            m = (d * W[:, None]).sum(axis=0) / W.sum()
            if float(np.linalg.norm(m)) < 0.2:
                return False, "sphere: region too wide (more than a hemisphere)"
            ref = m / np.linalg.norm(m)
            # polar axis: orthogonal to the mean direction, as far as
            # possible from the region's points (poles outside the face)
            u_, v_ = ortho_frame(ref)
            phi = np.linspace(0.0, math.pi, 91)
            A = np.cos(phi)[:, None] * u_ + np.sin(phi)[:, None] * v_
            worst = np.abs(A @ d.T).max(axis=1)
            kbest = int(np.argmin(worst))
            if worst[kbest] > math.cos(math.radians(20.0)):
                return False, "sphere: pole too close to the region"
            pole_axis = A[kbest]
        elif prim.kind in (AXIAL, TORUS):
            d = C - prim.center
            d = d - np.outer(d @ prim.axis, prim.axis)
            nn = np.linalg.norm(d, axis=1)
            good = nn > 1e-9
            if good.any():
                m = ((d[good] / nn[good, None]) * W[good, None]).sum(axis=0) / W[good].sum()
                if float(np.linalg.norm(m)) > 1e-6:
                    ref = m / np.linalg.norm(m)
            # ⚠️ THE CUT OF u WHERE THE FACE ISN'T. u is unwrapped from the
            # principal angle, cut at -X: X on the facets' mean direction
            # puts the cut behind the face's middle, which is right while
            # the face is an arc - but round a ring that is almost closed
            # the mean is a short vector the facets' unevenness points
            # anywhere: test12's 3.5 hole (349 degrees, 124 facets) and
            # test14's R2.5 r2 torus (237) had the cut inside, a pcurve came
            # back a turn off - "wire not closed in parameter space, du
            # 6.283" - and stayed 84 and 118 planes. When the face covers
            # more than half a turn, the cut goes in the middle of the
            # widest gap between its vertices.
            if not R.closed_u and R.coverage > 0.5:
                e1_, e2_ = ortho_frame(prim.axis)
                Vr = np.array([p_ for i in rf for p_ in topo.verts[i]]) - prim.center
                Vr = Vr - np.outer(Vr @ prim.axis, prim.axis)
                rr_ = np.linalg.norm(Vr, axis=1)
                Vr = Vr[rr_ > max(1e-3 * float(rr_.max()), 1e-9)]
                ang = np.sort(np.arctan2(Vr @ e2_, Vr @ e1_))
                if len(ang) >= 3:
                    gaps = np.diff(np.r_[ang, ang[0] + 2.0 * math.pi])
                    kg = int(np.argmax(gaps))
                    cut = float(ang[kg] + 0.5 * gaps[kg])
                    ref = -(math.cos(cut) * e1_ + math.sin(cut) * e2_)
        sp = SurfParam(prim, ref, pole_axis)
        surf = _keep(sp.geom())
        if R.closed_u:
            why = self._align_closed_chains(loops, sp)
            if why:
                return False, why
        self._split_pinned(loops, rotate=not R.closed_u)

        # --- chains -> edges -----------------------------------------------------
        new_edges: Dict[int, Tuple[object, bool]] = {}  # id(chain) -> (edge, fwd)
        replaced: List[Tuple[Chain, object, bool]] = []
        n_analytic = n_poly = n_reused = 0
        vtol_backup: Dict[int, float] = {}
        self._vtol_backup = vtol_backup  # same dict: _safe() needs it
        self._ring_vertex: Dict[int, tuple] = {}  # (see _ring_in_line)

        def vertex_obj(j):
            return td_Vertex(topo.vmap.FindKey(j + 1))

        def bump_vertex(j, dist):
            V = vertex_obj(j)
            if j not in vtol_backup:
                vtol_backup[j] = float(bt_Tolerance(V))
            grow_vertex_tolerance(V, dist)

        med_area = float(np.median([topo.areas[i] for i in rf]))
        new_curves: List[Tuple["_Curve", object, int, int]] = []
        len_tot = len_debris = 0.0
        for L in loops:
            for ch in L.chains:
                Lc = float(sum(edge_length(topo.edges[k]) for k in ch.edges))
                len_tot += Lc
                if ch.nb >= 0 and topo.nverts[ch.nb] <= 4 and topo.areas[ch.nb] < 3.0 * med_area:
                    len_debris += Lc
        # ⚠️ FRAGMENT-REGION AMID TESSELLATION. A primitive fitted on four
        # or five facets, with its boundary resting almost entirely on
        # other loose facets, isn't a real feature of the part: it's the
        # noise of a fillet zone. Converting it produces exactly the
        # "lots of irregularly shaped faces" (random radii, ø1.4589,
        # ø2.0204...) that clutter the model. Better to leave the mesh
        # there: it gets cleaned up by hand.
        # ⚠️ ...BUT NOT A SURFACE THE VERTICES SIT ON TO THE FLOAT. The noise
        # of a fillet zone fits its few facets to a fraction of the
        # tolerance (rms 1-2e-4 on test3); a coarse export of a real face
        # has few facets too - OpenCascade at 28 degrees gave test4's r5.6
        # cylinder 7 strips, 16 vertices on it to 1.3e-7, and it was left
        # as mesh. On the surface to a thousandth of the tolerance, with
        # three vertices or more per parameter of the primitive (three
        # facets of anything fit "exactly"), it is a face of the part.
        dof = {AXIAL: 6 if abs(prim.slope) > 1e-12 else 5, SPHERE: 4, TORUS: 7}.get(prim.kind)
        exact_few = dof is not None and R.rms <= 1e-3 * self.tol_fit and len({tuple(np.round(p_, 9)) for i in rf for p_ in topo.verts[i]}) >= 3 * dof
        if not strict_hole and len(rf) < 12 and not R.repeated and not exact_few and getattr(R, "forced", None) is None and len_debris > 0.6 * max(len_tot, 1e-9):
            return False, (f"small region isolated among tessellated facets ({len(rf)} faces, {100.0 * len_debris / max(len_tot, 1e-9):.0f}% of the boundary): left as mesh")
        for L in loops:
            for ch in L.chains:
                if ch.nb < 0:
                    return False, "free boundary"
                if len(ch.edges) == 1 and not ch.closed:
                    # ⚠️ CHAMFER NEXT TO A FILLET. A single edge is usually
                    # already good and gets reused as is. But when the
                    # neighbor is a wide band tessellated with a single
                    # chord (the end of a chamfer, the 10 mm-tall quad of a
                    # vertical fillet), that chord CUTS through the new
                    # surface: half a hundredth of a millimeter below the
                    # sphere. The face then gets rejected for tolerance,
                    # and the tessellation stays in its place. Here we
                    # check how far the edge really is from the surface:
                    # if it's more than the fit tolerance, we go on and try
                    # to rebuild it with the exact curve (sphere x plane =
                    # circle), which lies both on the new face and on the
                    # neighbor's plane.
                    _dv = self._edge_dev(ch.edges[0], prim)
                    if self.verbose:
                        Log.debug(
                            f"    spigolo singolo L={edge_length(topo.edges[ch.edges[0]]):.4f} "
                            f"scarto dalla superficie {_dv:.2e} (tol_fit {self.tol_fit:.2e}) "
                            f"vicino f{ch.nb} area {topo.areas[ch.nb]:.3f}"
                        )
                    if _dv <= self.tol_fit:
                        n_reused += 1
                        continue
                if len(ch.edges) == 1 and ch.closed and edge_is_analytic(topo.edges[ch.edges[0]]):
                    n_reused += 1
                    continue
                nbp = self.prim_of_face(ch.nb)
                if nbp is not None and nbp.kind == FREE:
                    nbp = None  # no exact curves against a free-form shape
                if not analytic_curved and nbp is not None and nbp.kind != PLANE:
                    nbp = None
                # ⚠️ a planar neighbor as small as a single facet isn't a
                # real plane of the part: it's a scrap of curved surface
                # flattened by Phase A. Replacing its boundary with an
                # exact arc makes it self-intersect: the polyline is kept.
                if nbp is not None and nbp.kind == PLANE and (not analytic_planes or topo.areas[ch.nb] < 20.0 * med_area):
                    nbp = None
                cv = None
                P = topo.vpos[ch.verts]
                if nbp is not None:
                    # ⚠️ HOW FAR THE ARC CAN STICK OUT. The yardstick is the
                    # mesh's sag in the region: the boundary's polyline is a
                    # chord of the true curve, so it deviates the way the
                    # facets deviate from the surface. With a wider
                    # yardstick even the wrong curve passes: on a 0.65 mm
                    # boundary, a radius-0.36 arc sticking out by 0.2 mm
                    # (almost a semicircle) was being accepted, the pcurves
                    # crossed and the face came out "SelfIntersectingWire".
                    cands = surf_surf_curves(prim, nbp, self.tol_fit)
                    tc = _curve_tol(P[:-1] if ch.closed else P, self.tol_curve)
                    cv = choose_curve(cands, P, tc, scale=self.diag, arc_tol=max(tc, 2.0 * R.sag))
                    # ⚠️ TANGENT SURFACES (fillet-plane, sphere-fillet): the
                    # exact intersection curve is poorly conditioned, a
                    # vertex 1e-6 from both surfaces can be 3e-3 from the
                    # curve. So the curve passing through the mesh's
                    # vertices is taken instead: it's consistent with the
                    # input, and the edge's tolerance measures its true
                    # deviation.
                    # (not for a round refitted with the row the wall had
                    # taken: see below - against the wall it's tangent to)
                    rim_ = getattr(prim, "rim", False)
                    if cv is None and fitted_curves and len(ch.verts) >= 4 and not rim_:
                        Pq = P[:-1] if ch.closed else P
                        cv = fit_curve(Pq, tc, arc_tol=max(tc, 2.0 * R.sag))
                        if cv is not None and self._known and not ch.closed:
                            cv = _through_ends(cv, P, tc)
                    # ⚠️ CURVED neighbor already converted and no analytic
                    # curve: generic intersection of the two surfaces (B-spline)
                    # ⚠️ NOT FOR A ROUND REFITTED WITH ITS ROW. Tangent to the
                    # wall along its whole side (Segmenter._rim_of_other), a
                    # curve through the chain's vertices or the surfaces'
                    # intersection lands anywhere within its yardstick: on
                    # test17's 140-degree window a circle r 3.24 through the
                    # four vertices on the wall ended 0.004 off the corner, a
                    # gap only the vertex's tolerance closed - read back from
                    # STEP, which carries none, the face got a degenerated
                    # edge there and meshed at nothing finer than 0.05 mm (a
                    # hole in qa's mesh, 0.99 mm off). The mesh's own edges
                    # are the contour the face was made for.
                    if cv is None and nbp.kind != PLANE and not ch.closed and len(ch.verts) >= 3 and not rim_:
                        # ⚠️ the mesh's boundary between two regions is a
                        # STAIRCASE of facets: interior vertices sit up to
                        # a facet away from the true curve. Only the
                        # ENDPOINTS matter (which stay as vertices):
                        # interior vertices disappear along with the curve.
                        try:
                            sn = bt_Surface(topo.faces[ch.nb], TopLoc_Location())
                            gen = [g for g in intersection_curves(surf, sn, self.tol_fit) if not cusped(g, P)]
                            seg_len = float(np.median(np.linalg.norm(np.diff(P, axis=0), axis=1)))
                            loose = max(self.tol_curve, 2.0 * seg_len, 2.0 * R.sag)
                            cv = choose_curve(gen, P, loose, arc_tol=loose)
                            if self.verbose:
                                Log.debug(
                                    f"    IntSS: {len(gen)} curves, deviations "
                                    f"{[f'{float(np.abs(g.dist(P)).max()):.1e}/{arc_deviation(g, P):.1e}' for g in gen]} "
                                    f"tol {loose:.1e} -> {None if cv is None else 'ok'}"
                                )
                            if cv is not None:
                                d_ends = float(np.abs(cv.dist(P[[0, -1]])).max())
                                if d_ends > self.max_edge_tol:
                                    cv = None
                        except Exception as ex:
                            Log.debug(f"generic intersection: {ex}")
                if self.verbose:
                    _c = surf_surf_curves(prim, nbp, self.tol_fit) if nbp is not None else []
                    _d = [f"{c.label()}:{float(np.abs(c.dist(P)).max()):.1e}/{arc_deviation(c, P):.1e}" for c in _c]
                    _f = fit_curve(P[:-1] if ch.closed else P, self.tol_curve, arc_tol=max(self.tol_curve, 2.0 * R.sag))
                    Log.debug(
                        f"    chain {len(ch.edges)} edges, neighbor {'-' if nbp is None else nbp.label()}"
                        f"{'' if nbp is None or nbp.kind != PLANE else f' area {topo.areas[ch.nb]:.2f}'}: "
                        f"candidates {_d} fit {None if _f is None else _f.label()} "
                        f"-> {None if cv is None else cv.label()}  (tol {self.tol_curve:.1e}, arc {max(self.tol_curve, 4.0 * R.sag):.1e})"
                    )
                if cv is None:
                    if strict_hole:
                        return False, "the hole's boundary isn't a circle"
                    if not self.allow_polyline:
                        return False, "polygonal boundary not convertible"
                    if len(ch.edges) == 1:
                        n_reused += 1  # the mesh's edge stays
                    else:
                        n_poly += 1
                    continue
                if ch.closed and cv.period is None:
                    n_poly += 1
                    continue
                # ⚠️ A CLOSED RING ON AN ELLIPSE WITHIN A TENTH OF A MICRON OF ITS
                # MEAN CIRCLE IS A CIRCLE: a plane cutting a cone 1e-5 off
                # square gave test12's countersink a ring with axes 3.29547 and
                # 3.29531, and BRepMesh laid a triangle 1.55 mm across the hole
                # (its twin, ringed by a circle, meshed clean). Only a closed
                # ring: an OPEN arc made a circle strays off its surface by that
                # much and crosses its neighbours at narrow corners (two o3.4
                # holes of test12 came out SelfIntersectingWire).
                if ch.closed and isinstance(cv, CEllipse) and cv.a - cv.b <= 2e-4:
                    cv = CCircle(cv.c, cv.n, cv.u, cv.v, 0.5 * float(cv.a + cv.b))
                j1, j2 = ch.verts[0], ch.verts[-1]
                V1, V2 = vertex_obj(j1), vertex_obj(j2)
                X1, X2 = topo.vpos[j1], topo.vpos[j2]
                if ch.closed and R.closed_u and len(L.chains) == 1:
                    X_ = self._ring_in_line(cv, j1, sp, loops, rf)
                    if X_ is not None:
                        X1 = X2 = X_
                        V1 = V2 = self._ring_vertex[j1][0]
                if j1 not in self._ring_vertex:
                    for j in (j1, j2):
                        bump_vertex(j, float(np.abs(cv.dist(topo.vpos[j][None, :]))[0]))
                Pmid = topo.vpos[ch.verts[len(ch.verts) // 2]] if len(ch.verts) > 2 else None
                Pnext = topo.vpos[ch.verts[1]] if len(ch.verts) > 1 else None
                e, fwd_is_v1 = make_edge_on_curve(cv, V1, V2, X1, X2, Pmid, ch.closed, Pnext)
                if e is None:
                    self._restore_vertices(vtol_backup)
                    return False, f"MakeEdge failed on {cv.label()}"
                e = td_Edge(e)
                # ⚠️ if the neighbor is an already-converted CURVED analytic
                # face, the new edge needs the pcurve on ITS surface too,
                # and needs it RIGHT AWAY: BRepCheck on the rebuilt
                # neighboring face, without the pcurve, answers
                # "UnorientableShape".
                # ⚠️ even a PLANAR neighbor needs the pcurve when the new
                # edge isn't a line/circle/ellipse: OCC's plane projection
                # can't compute a hyperbola's on its own, and the
                # neighboring face comes out "UnorientableShape".
                if nbp is not None and (nbp.kind != PLANE or isinstance(cv, CHyperbola)):
                    why = self._pcurve_on_neighbor(e, ch.nb, nbp)
                    if why:
                        self._restore_vertices(vtol_backup)
                        return False, why
                # tangent junctions at the two ends (see tangent_gap):
                # against every edge that stays at those vertices
                # ⚠️ AND THE TOLERANCE HAS TO BE TRUE. A planar neighbor gets
                # no stored pcurve (OCC projects on the fly), so nothing
                # measured how far the new curve is from that plane: the
                # edge declared 1e-7 while standing 3-5e-5 off it. Measured
                # here, against the face's own plane.
                need = 0.0
                if topo.planar[ch.nb]:
                    try:
                        c3, a3, b3 = edge_curve(e)
                        Q3, _ = curve_points(c3, a3, b3, 33)
                        need = float(np.abs((Q3 - face_plane_point(topo.faces[ch.nb])) @ topo.norms[ch.nb]).max())
                    except Exception:
                        need = 0.0
                own = set(ch.edges) | getattr(ch, "ring", set())
                for j in {j1, j2} - set(self._ring_vertex):
                    for k in topo.v_edges.get(j, ()):
                        if k not in own:
                            need = max(need, tangent_gap(cv, topo.edges[k], topo.vpos[j]))
                if need > 0.0:
                    if 1.2 * need + 1e-7 > self.max_edge_tol:
                        self._restore_vertices(vtol_backup)
                        return False, f"new edge {cv.label()} stands {need:.1e} off its neighbor"
                    BRep_Builder().UpdateEdge(e, float(1.2 * need + 1e-7))
                    for j in {j1, j2}:
                        bump_vertex(j, need)
                new_curves.append((cv, e, j1, j2))
                new_edges[id(ch)] = (e, fwd_is_v1)
                replaced.append((ch, e, fwd_is_v1))
                n_analytic += 1

        # two NEW edges meeting tangentially (two fillet arcs, arc and line)
        for a_ in range(len(new_curves)):
            for b_ in range(len(new_curves)):
                cva, _, ja1, ja2 = new_curves[a_]
                _, eb, jb1, jb2 = new_curves[b_]
                if a_ == b_:
                    continue
                for j in {ja1, ja2} & {jb1, jb2}:
                    g = tangent_gap(cva, eb, topo.vpos[j])
                    if 0.0 < g and 1.2 * g + 1e-7 <= self.max_edge_tol:
                        BRep_Builder().UpdateEdge(new_curves[a_][1], float(1.2 * g + 1e-7))
                        bump_vertex(j, g)
        if self.verbose:
            Log.debug(f"    BOUNDARY {R.label()[:34]}: {len_tot:.2f} mm, of which {len_debris:.2f} mm ({100.0 * len_debris / max(len_tot, 1e-9):.0f}%) against tessellated facets")
        # --- seam for closed regions --------------------------------------------------
        seam = None
        if not R.closed_u:
            self._seam_path = None
        if R.closed_u:
            seam, why = self._make_seam(R, sp, loops, new_edges, bump_vertex)
            if seam is None:
                self._restore_vertices(vtol_backup)
                return False, why

        # --- wire and face -----------------------------------------------------------
        bb = BRep_Builder()
        F = TopoDS_Face()
        bb.MakeFace(F, surf, 1e-7)
        # wire direction: counterclockwise relative to the surface's
        # NATURAL normal. The mesh's traversal is counterclockwise relative
        # to the OUTWARD normal: if the surface is concave (a hole) it must
        # be flipped.
        flip = R.concave
        self._etol_backup = {}
        self._own_edges = []
        wires = self._build_wires(F, sp, loops, new_edges, seam, flip)
        if isinstance(wires, str):
            self._restore_all(vtol_backup)
            return False, wires
        for w, _, _ in wires:
            bb.Add(F, w)
        # ⚠️ THE CEILING MUST BE MEASURED AGAINST THE MESH, NOT THE PART. A
        # boundary left as it was deviates from the new surface by exactly
        # the mesh's chord sag: on a coarse tessellation (an R1.5 fillet
        # split into four 22-degree facets) that's three hundredths, and an
        # absolute ceiling rejects all of them. But those three hundredths
        # are already in the input: rejecting the region gains no
        # precision, it only loses the exact surface and the facets
        # remain. So the ceiling is the wider of the absolute one and the
        # region's sag, which is exactly the deviation the mesh carries
        # with it. ...but with a limit: on a botched fit (a 143 mm
        # "cylinder" stretched over four huge facets) the sag is
        # millimeter-sized, and without a hard ceiling the region would
        # pass through, deforming the part.
        tol_cap = max(self.max_edge_tol, min(2.0 * R.sag, 5.0 * self.max_edge_tol))
        # ⚠️ ...AND AGAINST THE MESH EVEN WHERE THIS REGION DOESN'T SAG. The
        # absolute ceiling comes from the part's size (2e-4 of its
        # diagonal), what an edge left as it was stands off a surface from
        # the exporter's chords: a facet may sag sag_cap below the surface
        # it is converted to (twice the mesh's chord sag and twice the
        # tolerance), and its sides are where it sags. On a small part, or
        # a coarse mesh, the first falls under the second: the hexagonal
        # hole of test12 cut out on its own (69 mm across, ceiling 1.4e-2,
        # chords sagging 8.8e-3) had two 80-facet patches refused for one
        # 11.8 mm side at 1.45e-2 and a cylinder for 2.2e-2 against 2.0e-2,
        # where the whole part (ceiling 3.1e-2) takes them. Same hard limit.
        # ⚠️ ...FOR THE MESH'S OWN SIDES ONLY. A circle or a spline fitted
        # along the boundary is not a chord left as it was: it sags nothing,
        # and what it stands off the surface is the surface missing its own
        # rim. On test17 (chords sagging 6.3e-2: the ceiling went from 3e-2
        # to 1.5e-1) a 177-facet patch was taken with an r 8.5 arc 0.11 off
        # it - its border a hump 0.1 mm high where the mesh has a straight
        # line - where before it was refused and fitted again to its edges.
        # With a curved edge over the ceiling above, that ceiling stands.
        if self.sag_cap is not None:
            cap_s = max(tol_cap, min(1.2 * self.sag_cap, 5.0 * self.max_edge_tol))
            if not any(ln <= 0.0 and t > tol_cap for t, ln, _ in self._own_edges):
                tol_cap = cap_s
        # (a hand fix: its boundary stands off the surface the user chose by
        # what that surface misses the facets by - reported when it was fitted)
        if getattr(R, "forced", None) is not None:
            tol_cap = max(tol_cap, 1.5 * (R.max_res + R.sag) + self.tol_fit)
        worst_edge_tol = max(t for _, _, t in wires) if wires else 0.0
        # ⚠️ ...AND A LONG STRAIGHT EDGE BY ITS OWN LENGTH. Where a finely
        # tessellated round ends against a nearly flat face cut in big
        # triangles, its end is one of their sides: the 387-facet round at
        # the root of test15's arm ends on mesh edges 4.7 and 2.1 mm long,
        # 0.05 off a patch that holds every facet of its own to 5e-4 - the
        # sag of a chord that long, which an exporter holding its chords to
        # an angle leaves (see Segmenter._own_chords: on that part they turn
        # 2.9 degrees; 4.7 mm at 1.5 times that is 0.045 deep) - and was
        # refused for it, its facets left as strips. A straight edge may
        # stand off by 1.5 times the sag of a chord of its length turning
        # 1.5 times what the exact regions' chords turn, within the same
        # hard limit; the others, and all of them with no such angle
        # measured, by the ceiling above.
        if worst_edge_tol > tol_cap and self.sag_turn is not None and self.sag_turn[0] is not None and self.sag_turn[0] > 0.0 and self._own_edges:
            a_ref_ = 2.0 * math.acos(max(-1.0, 1.0 - min(float(self.sag_turn[0]), 1.0)))
            lim_ = lambda ln: max(tol_cap, min(1.2 * 1.5 * ln * 1.5 * a_ref_ / 8.0, 5.0 * self.max_edge_tol))
            if all(t <= lim_(ln) for t, ln, _ in self._own_edges) and worst_edge_tol <= max(t for t, _, _ in self._own_edges) + 1e-12:
                tol_cap = worst_edge_tol
        over_edges = [k for t, _, k in self._own_edges if k >= 0 and t > tol_cap]
        if worst_edge_tol > tol_cap:
            bnd = self._wire_samples(F) if prim.kind == FREE and not getattr(R, "_bnd_refit", False) else None
            bnd_chk = self._wire_samples(F, 0.1, 17, 257) if bnd is not None else None
            self._restore_all(vtol_backup)
            if bnd is not None:
                self._trimmed = None
                pr2 = self._refit_to_boundary(R, rf, bnd, tol_cap, bnd_chk)
                if pr2 is not None:
                    R.prim, R._bnd_refit = pr2, True
                    # (the facets the refit let go: see _refit_to_boundary)
                    was_ = (R.faces, R.fobjs, getattr(R, "left_fobjs", None))
                    trim_ = self._trimmed
                    self._trimmed = None
                    if trim_ is not None:
                        gs_ = [j for j, i in enumerate(rf) if i in trim_]
                        gset_ = set(gs_)
                        R.left_fobjs = list(was_[2] or []) + [R.fobjs[j] for j in range(len(rf)) if j not in gset_]
                        R.faces = [R.faces[j] for j in gs_]
                        R.fobjs = [R.fobjs[j] for j in gs_]
                    ok2, why2 = self._convert(R, strict_hole, analytic_planes, analytic_curved, fitted_curves)
                    R._bnd_refit = False
                    if self.verbose:
                        Log.debug(f"    refitted to its edges{'' if trim_ is None else f' ({len(rf) - len(trim_)} facets let go)'}: {'ok' if ok2 else why2}")
                    if ok2:
                        return ok2, why2
                    R.prim = prim
                    if trim_ is not None:
                        R.faces, R.fobjs = was_[0], was_[1]
                        if was_[2] is None:
                            try:
                                del R.left_fobjs
                            except AttributeError:
                                pass
                        else:
                            R.left_fobjs = was_[2]
            # ⚠️ ONE SHORT EDGE IS NOT THE PATCH. A 264-facet patch of test18
            # held every facet to 8e-4 and was refused for one edge 0.86 mm
            # long, 0.023 off it at a corner (ceiling 0.020); no refit moved
            # it, and 264 facets stayed strips. The facets of the region on
            # the edges over the ceiling are let go (a twentieth of it at
            # most, the rest in one piece) and the rest converted - three
            # times at most: without that facet the same patch had the next
            # edge along at 0.0201.
            if prim.kind == FREE and over_edges and getattr(R, "_edge_trim", 0) < 3:
                try:
                    drop_ = {i for k in over_edges for i in topo.e_faces[k] if i in rset}
                except Exception:
                    drop_ = set()
                keep_ = [j for j, i in enumerate(rf) if i not in drop_]
                if drop_ and 20 * len(drop_) <= len(rf) and len(keep_) >= max(3, self.min_faces_hint) and len(largest_component([rf[j] for j in keep_], topo.adj)) == len(keep_):
                    was_ = (R.faces, R.fobjs, getattr(R, "left_fobjs", None))
                    ks_ = set(keep_)
                    R.left_fobjs = list(was_[2] or []) + [R.fobjs[j] for j in range(len(rf)) if j not in ks_]
                    R.faces = [R.faces[j] for j in keep_]
                    R.fobjs = [R.fobjs[j] for j in keep_]
                    R._edge_trim = getattr(R, "_edge_trim", 0) + 1
                    ok2, why2 = self._convert(R, strict_hole, analytic_planes, analytic_curved, fitted_curves)
                    R._edge_trim -= 1
                    if self.verbose:
                        Log.debug(f"    without the {len(drop_)} facets on its {len(over_edges)} edges over the ceiling: {'ok' if ok2 else why2}")
                    if ok2:
                        return ok2, why2
                    R.faces, R.fobjs = was_[0], was_[1]
                    if was_[2] is None:
                        try:
                            del R.left_fobjs
                        except AttributeError:
                            pass
                    else:
                        R.left_fobjs = was_[2]
            return False, (f"polygonal edge tolerance {worst_edge_tol:.1e} > ceiling {tol_cap:.1e}")

        det = check_detail(F)
        if det == ["face:SelfIntersectingWire"] and self._ease_corners(F, bump_vertex):
            det = check_detail(F)
        if det:
            if self.verbose:
                self._dump_face(F)
            self._restore_all(vtol_backup)
            # ⚠️ ...AND A FIGURE EIGHT THAT DOESN'T HOLD. On test19 a 740-facet
            # B-spline patch whose rim met one vertex twice was invalid with
            # every wire, edge and vertex of it valid, and its facets stayed
            # planes (+120 faces). It is tried again as rings that touch are:
            # without the facets at the shared vertex.
            if prim.kind in (PLANE, AXIAL, FREE) and not getattr(R, "_no_eight", False) and self._pinch_vertices(rf):
                was_ = (R.faces, R.fobjs)
                R._no_eight = True
                ok2, why2 = self._convert(R, strict_hole, analytic_planes, analytic_curved, fitted_curves)
                R._no_eight = False
                if self.verbose:
                    Log.debug(f"    without the facets where its rim meets itself ({len(rf)} -> {len(R.faces)}): {'ok' if ok2 else why2}")
                if ok2:
                    return ok2, why2
                R.faces, R.fobjs = was_
            return False, "invalid face: " + ", ".join(det)
        mt = max_tolerance(F)
        # the face can carry along the tolerance the edges already had:
        # we're not the ones who put it there
        if mt > max(tol_cap, max((t for _, t, _ in wires), default=0.0)):
            if self.verbose:
                Log.debug("    worst entity: " + worst_tolerance_entity(F))
            self._restore_all(vtol_backup)
            return False, f"tolerance {mt:.1e} on the new face beyond the ceiling {tol_cap:.1e}"
        # (a noisy mesh's closed face can pass all this with its seam out of line, and be a hole in any viewer)
        if MESH_ERR > 0.0 and R.closed_u and not _face_meshes(copy_shape(F), 2e-5 * self.diag, 0.1):
            self._restore_all(vtol_backup)
            return False, "the closed face doesn't mesh"
        # (nor does a cone's, at times, over a seam a millionth of a radian off its ends: see _other_seams)
        if self._known and R.closed_u and prim.kind == AXIAL and abs(prim.slope) > 1e-9 and not all(_face_meshes(copy_shape(F), 2e-4 * self.diag, a) for a in (0.1, 0.3)):
            self._restore_all(vtol_backup)
            return False, "the closed face doesn't mesh"
        a_mesh = float(sum(topo.areas[i] for i in rf))
        a_new = face_area(F)
        perim = sum(edge_length(topo.edges[k]) for L in loops for ch in L.chains for k in ch.edges)
        if abs(a_new - a_mesh) > 0.03 * a_mesh + 2.0 * R.sag * perim + 1e-9:
            self._restore_all(vtol_backup)
            return False, f"inconsistent area: {a_new:.4f} against the mesh's {a_mesh:.4f} mm2"

        # --- replacement in the solid --------------------------------------------
        # neighbors' wires BEFORE the replacement: a neighbor that ends up
        # with more of them has a spurious ring (old edges left + new arc = notch)
        self._nb_wires = {}
        for ch, _, _ in replaced:
            if ch.nb not in self._nb_wires:
                self._nb_wires[ch.nb] = (topo.faces[ch.nb], count_sub(topo.faces[ch.nb], TopAbs_WIRE))
        for attempt in range(2):
            Fo = F if attempt == 0 else td_Face(F.Reversed())
            rs = BRepTools_ReShape()
            # keys always FORWARD: ReShape composes the new orientation with
            # the RELATIVE one between the key and its occurrence in the solid
            rs.Replace(td_Face(topo.faces[rf[0]].Oriented(TopAbs_FORWARD)), Fo)
            for i in rf[1:]:
                rs.Remove(td_Face(topo.faces[i].Oriented(TopAbs_FORWARD)))
            for ch, e, fwd_is_v1 in replaced:
                first = topo.edges[ch.edges[0]]
                # e FORWARD goes from V1 to V2 if fwd_is_v1; the chain
                # traverses first in direction ch.fwd[0]. The new edge's
                # orientation relative to the old one: the same if both go
                # the same way.
                same = fwd_is_v1 == ch.fwd[0]
                rs.Replace(first, e if same else td_Edge(e.Reversed()))
                for k in ch.edges[1:]:
                    rs.Remove(topo.edges[k])
            try:
                new_shape, rs = self._apply_local(rs, rf, replaced)
            except Exception as ex:
                self._restore_all(vtol_backup)
                return False, f"ReShape: {type(ex).__name__}: {ex}"
            gone, born = self._reshaped(rs, rf, replaced)
            ok, why = self._validate(new_shape, Fo, rf, replaced, R, a_mesh, sp, gone, born)
            if self.verbose:
                Log.debug(f"    attempt {attempt + 1} (Fo {Fo.Orientation()}): {'ok' if ok else why}")
            if ok:
                break
            # ⚠️ when NO boundary was replaced (all chains polygonal) the
            # orientation check has no new edges to look at and says
            # nothing: the error only shows up on the VOLUME. Even in that
            # case the flipped face has to be tried.
            if attempt == 1 or ("orient" not in why and "volume" not in why):
                self._restore_all(vtol_backup)
                return False, why
        # --- accepted --------------------------------------------------------------
        # ⚠️ and the backups are thrown away: the inflated tolerances are
        # now final, and their keys are edges and vertices of the OLD
        # topology. If they stayed there, _safe()'s emergency rollback on
        # the next region would bring them back and break this face.
        self._etol_backup = {}
        self._vtol_backup = {}
        self._carry_registry(rs, new_shape, gone)
        self._register(Fo, prim)
        self.shape = new_shape
        if not (INCREMENTAL_TOPO and self.topo.update(new_shape, gone, born)):
            self.topo = Topo(new_shape, prev=self.topo) if not INCREMENTAL_TOPO else Topo(new_shape)
        R.note = f"{n_analytic} analytic edges · {n_reused} reused · {n_poly} polygonal" + (f" · {R.left_out}" if R.left_out else "")
        return True, ""

    def _seam_path_search(self, targets_a: set, targets_b: set, sp: SurfParam, r_eff: float, avoid: Optional[set] = None):
        """
        (avoid: vertices the path may end on, not go through.)
        A path of edges INTERNAL to the region (both faces inside the
        region) from a vertex of the first ring to one of the second, as
        "vertical" as possible (cost = u deviation x radius). Returns
        (A, B, [(edge index, fwd), ...]) or None.
        """
        import heapq

        topo = self.topo
        rset = self._rset
        internal = [k for i in self._rf for k in topo.f_edges[i] if len(topo.e_faces[k]) == 2 and all(f in rset for f in topo.e_faces[k])]
        internal = sorted(set(internal))
        if not internal:
            return None
        adjv: Dict[int, List[Tuple[int, int]]] = defaultdict(list)
        for k in internal:
            a, b = topo.e_verts[k]
            adjv[a].append((b, k))
            adjv[b].append((a, k))
        best = None
        for A in targets_a:
            if A not in adjv:
                continue
            uA = float(sp.uv(topo.vpos[A][None, :])[0][0])
            dist = {A: 0.0}
            prev: Dict[int, Tuple[int, int]] = {}
            heap = [(0.0, A)]
            found = None
            while heap:
                d, v = heapq.heappop(heap)
                if d > dist.get(v, math.inf):
                    continue
                if v in targets_b and v != A:
                    found = v
                    break
                for w, k in adjv[v]:
                    if avoid is not None and w in avoid and w not in targets_b:
                        continue
                    uw = float(sp.uv(topo.vpos[w][None, :])[0][0])
                    du = abs(float(np.angle(np.exp(1j * (uw - uA)))))
                    nd = d + du * r_eff + 1e-6
                    if nd < dist.get(w, math.inf):
                        dist[w] = nd
                        prev[w] = (v, k)
                        heapq.heappush(heap, (nd, w))
            if found is None:
                continue
            if best is None or dist[found] < best[0]:
                edges = []
                v = found
                while v != A:
                    pv, k = prev[v]
                    edges.append((k, topo.e_verts[k][0] == pv))
                    v = pv
                edges.reverse()
                best = (dist[found], A, found, edges)
        if best is None:
            return None
        _, A, B, edges = best
        # the maximum u deviation along the path must stay small
        uA = float(sp.uv(topo.vpos[A][None, :])[0][0])
        for k, _ in edges:
            for j in topo.e_verts[k]:
                uj = float(sp.uv(topo.vpos[j][None, :])[0][0])
                # the path's edges are REAL mesh edges, they lie on the
                # surface: a deviation in u isn't an error, the path just
                # must not go all the way around (a quarter turn at most)
                if abs(float(np.angle(np.exp(1j * (uj - uA))))) > math.pi / 4:
                    return None
        return A, B, edges

    def _edge_dev(self, k: int, prim: "Prim") -> float:
        """How far the edge (its 3D curve, not just the endpoints) strays
        from the region's surface."""
        try:
            curve, t0, t1 = edge_curve(self.topo.edges[k])
            if curve is None:
                return 0.0
            P, _ = curve_points(curve, t0, t1, 7)
            return float(np.abs(prim.dist(P)).max())
        except Exception:
            return 0.0

    def _pinch_vertices(self, rf: List[int]) -> set:
        """Vertices touched by more than two of the region's boundary edges."""
        topo = self.topo
        rset = set(rf)
        cnt: Dict[int, int] = defaultdict(int)
        for i in rf:
            for k in topo.f_edges[i]:
                fs = topo.e_faces[k]
                if len(fs) == 2 and sum(1 for f in fs if f in rset) == 1:
                    for j in topo.e_verts[k]:
                        cnt[j] += 1
        return {j for j, c in cnt.items() if c > 2}

    def _pinned(self, ch: "Chain") -> List[int]:
        """
        Vertices of a CLOSED chain that the neighbor needs as they are.

        ⚠️ A RING BECOMES ONE CLOSED EDGE, WITH ONE VERTEX: WHICH ONE MATTERS.
        When the neighbor is an already-converted closed face (the hole's
        cylinder, before its countersink), its seam lands on the ring at a
        precise vertex. The circle replacing the ring must keep a vertex
        THERE: otherwise the neighbor's wire has the seam ending on a vertex
        that no longer exists ("face:NotConnected"), the conversion falls
        back to the third strategy and the rim of every countersunk hole
        stayed a 45-segment polygon (test0, test10). Forcing the ring to
        START at the pin isn't the answer either: on a 360-degree region the
        start is where the region's own seam lands, and moving it off the
        aligned vertex leaves a seam made of the mesh's chords (test2:
        1.8e-2 of tolerance). _split_pinned cuts the circle into arcs.
        Here: the ring's vertices where the neighbor has another edge.
        """
        topo = self.topo
        own = set(ch.edges)
        return [j for j in ch.verts[:-1] if any(k not in own and ch.nb in topo.e_faces[k] for k in topo.v_edges[j])]

    def _split_pinned(self, loops, rotate: bool) -> None:
        """
        A closed chain that the neighbor pins (see _pinned) can't become ONE
        closed edge unless its single vertex is the pin: it becomes arcs
        instead, split at the pins and at its current start (which, on a
        360-degree region, is where the region's own seam lands). The
        neighbor keeps its vertex, the seam keeps its alignment, and the
        arcs all lie on the same exact circle.
        """
        for L in loops:
            out = []
            for ch in L.chains:
                pins = self._pinned(ch) if ch.closed else []
                if not pins:
                    out.append(ch)
                    continue
                if rotate:
                    self._rotate_chain(ch, pins[0])
                keep = set(pins) | {ch.verts[0]}
                idx = [k for k, v in enumerate(ch.verts[:-1]) if v in keep]
                if len(idx) < 2:
                    out.append(ch)  # the start IS the only pin: one closed edge
                    continue
                ring = set(ch.edges)
                for a, b in zip(idx, idx[1:] + [len(ch.edges)]):
                    sub = Chain(ch.edges[a:b], ch.fwd[a:b], ch.verts[a : b + 1], ch.nb, closed=False)
                    sub.ring = ring  # the sibling arcs get replaced too: not a junction to check
                    out.append(sub)
            L.chains = out

    @staticmethod
    def _rotate_chain(ch: "Chain", j: int) -> bool:
        """Closed chain: makes vertex j its start (and end)."""
        if not ch.closed or j not in ch.verts[:-1]:
            return False
        s = ch.verts.index(j)
        ch.edges = ch.edges[s:] + ch.edges[:s]
        ch.fwd = ch.fwd[s:] + ch.fwd[:s]
        core = ch.verts[:-1]
        core = core[s:] + core[:s]
        ch.verts = core + [core[0]]
        return True

    def _seam_overhang(self, loops, sp: SurfParam, A: int, B: int) -> float:
        """
        How far (radians) the two rings, unrolled from A and from B, reach
        past the one turn between the seam and itself.
        ⚠️ A SEAM IN THE CLEAR CAN STILL SIT UNDER A TONGUE. test20's
        countersink is a whole ring at the top and a lobe 3/4 of a turn wide
        below, its upper rim slanting: from the vertex picked for its margin
        the lobe went 0.62 radians back past the seam - a face 1.1 turns long
        in u, valid, that BRepMesh gets wrong at 0.1 rad. From a vertex clear
        of the lobe the same face is one turn exactly.
        """
        worst = 0.0
        for L, S in ((loops[0], A), (loops[1], B)):
            vs = [v for ch in L.chains for v in ch.verts[:-1]]
            if S not in vs or len(vs) < 3:
                continue
            k = vs.index(S)
            u, _ = sp.uv(self.topo.vpos[np.array(vs[k:] + vs[:k] + [S])])
            run = np.concatenate([[0.0], np.cumsum(np.angle(np.exp(1j * np.diff(u))))])
            if run[-1] < 0:
                run = -run
            worst = max(worst, float(-run.min()), float(run.max() - run[-1]))
        return worst if worst > 0.02 else 0.0

    def _seam_clearance(self, loops, sp: SurfParam, A: int, B: int, r_eff: float) -> float:
        """
        ⚠️ THE SEAM MUST RUN INSIDE THE REGION, CLEAR OF ITS BOUNDARY. A
        bore crossed by another hole (test13) is a full ring at one end and
        two tongues elsewhere: the vertex pair best aligned in u sat on a
        window's edge, the window's boundary ran alongside the seam and
        crossed it, and the face came out "SelfIntersectingWire". This is
        the margin, in u (as a length), between the seam line from A to B
        and every boundary vertex lying between its two ends: the widest
        wins, and the seam goes where the surface spans the whole band.
        """
        topo = self.topo
        # (by the loops themselves, not their id: a later region's got the id of an earlier one's, and test2's countersink
        # was now and then judged on another hole's rims - one face or two halves, from one run to the next)
        cache = getattr(self, "_clear_cache", None)
        if cache is None or cache[0] is not loops:
            allv = sorted({j for L in loops for ch in L.chains for j in ch.verts})
            U_, V_ = sp.uv(topo.vpos[allv])
            pos = {j: n for n, j in enumerate(allv)}
            segs = np.array([(pos[a], pos[b]) for L in loops for ch in L.chains for a, b in zip(ch.verts[:-1], ch.verts[1:])], dtype=int).reshape(-1, 2)
            cache = (loops, U_, V_, segs, np.array(allv))
            self._clear_cache = cache
        _, Ub, Vb, segs, allv = cache
        (ua,), (va,) = sp.uv(topo.vpos[A][None, :])
        (_,), (vb,) = sp.uv(topo.vpos[B][None, :])
        if sp.periodic_v:
            rel = np.angle(np.exp(1j * (Vb - va)))
            tgt = float(np.angle(np.exp(1j * (vb - va))))
        else:
            rel = Vb - va
            tgt = float(vb - va)
        lo, hi = (0.0, tgt) if tgt >= 0 else (tgt, 0.0)
        # a boundary segment crossing the seam line: no seam there
        if len(segs):
            du = np.angle(np.exp(1j * (Ub - ua)))
            d1, d2 = du[segs[:, 0]], du[segs[:, 1]]
            opp = (d1 * d2 < 0) & (np.abs(d1) < math.pi / 2) & (np.abs(d2) < math.pi / 2)
            ends = np.isin(allv[segs[:, 0]], (A, B)) | np.isin(allv[segs[:, 1]], (A, B))
            opp &= ~ends
            if opp.any():
                r1, r2 = rel[segs[opp, 0]], rel[segs[opp, 1]]
                w = d1[opp] / (d1[opp] - d2[opp])
                vc = r1 + (r2 - r1) * w
                if np.any((vc > lo + 1e-9) & (vc < hi - 1e-9)):
                    return -1.0
        m = (rel > lo + 1e-9) & (rel < hi - 1e-9)
        if not m.any():
            return math.inf
        return float(np.abs(np.angle(np.exp(1j * (Ub[m] - ua)))).min()) * r_eff

    def _align_closed_chains(self, loops, sp: SurfParam) -> str:
        """
        Region closed 360 degrees: the seam will run from vertex A of the
        first ring to vertex B of the second, at the SAME u. A closed chain
        that will become a circle has just ONE vertex (the starting one):
        here it's chosen so the two rings line up, BEFORE the edges are
        created.
        """
        topo = self.topo
        rotate = self._rotate_chain

        def candidates(L: Loop) -> List[int]:
            out = []
            for ch in L.chains:
                out.extend(ch.verts[:-1] if ch.closed else [ch.verts[0], ch.verts[-1]])
            return sorted(set(out))

        L1, L2 = loops[:2]
        # A: if the first ring is a closed chain, any of its vertices will
        # do: the one that aligns best with the second ring is picked
        c1, c2 = candidates(L1), candidates(L2)
        if not c1 or not c2:
            return "rings with no vertices"
        u1, _ = sp.uv(topo.vpos[c1])
        u2, _ = sp.uv(topo.vpos[c2])
        D = np.abs(np.angle(np.exp(1j * (u2[None, :] - u1[:, None]))))
        ia, ib = np.unravel_index(int(np.argmin(D)), D.shape)
        r_eff = max(prim_radius(sp.prim), 1e-6)
        # ⚠️ the offset is a length at the VERTICES' radius: on a
        # countersink the wide rim is 10% further out than r_eff (test10:
        # 9.5e-3 by r_eff, 1.26e-2 on the vertex, over the ceiling)
        if sp.prim.kind in (AXIAL, TORUS):
            def rad(J):
                d_ = topo.vpos[J] - sp.prim.center
                return np.linalg.norm(d_ - np.outer(d_ @ sp.prim.axis, sp.prim.axis), axis=1)
            r1v, r2v = rad(c1), rad(c2)
            Dm = D * np.maximum(r1v[:, None], r2v[None, :])
        else:
            Dm = D * r_eff
        # among the aligned pairs (each A with its best B), the seam with
        # the widest margin from the boundary (see _seam_clearance) - up to
        # a margin that is safe anyway, past which the better aligned wins:
        # the misalignment becomes the vertices' tolerance
        pairs = [(a, int(np.argmin(D[a]))) for a in range(len(c1))]
        pairs = [(a, b) for a, b in pairs if Dm[a, b] <= self.max_edge_tol]
        if self._seam_skip:  # (see _other_seams)
            pairs = [(a, b) for a, b in pairs if c1[a] not in self._seam_skip] or pairs
        crossing = False
        if pairs:
            cap = 10.0 * self.max_edge_tol
            scored = []
            for a, b in pairs:
                cl = min(self._seam_clearance(loops, sp, c1[a], c2[b], r_eff), cap)
                scored.append((cl >= 0, -self._seam_overhang(loops, sp, c1[a], c2[b]), cl, -D[a, b], a, b))
            _, _, cl, _, ia, ib = max(scored)
            crossing = cl < 0  # every aligned seam cuts the boundary: a path of mesh edges instead
        A, B = c1[ia], c2[ib]
        self._seam_used = A
        # ⚠️ THE SEAM OF A WHOLE FACE LANDS WHERE ITS RIMS' VERTICES FACE EACH OTHER. The chains' ends are where the
        # neighbours change, and need not: test12's two o3.4 holes, their bottom rim cut at the four quarters by the
        # neighbours and the top one at the two ends of the slope that cuts it, had none in line, and the path of mesh
        # edges between two of those went down to the bottom rim and up again twice - a wire crossing itself, 51 flats
        # for every hole since October. The vertices along the chains do face each other, one strip after the other
        # (the CAD's own seam is on one of them): the chain is cut there.
        exact = self._in_line  # (see _line_up_rims)
        if (Dm[ia, ib] > self.max_edge_tol or crossing or exact) and getattr(self, "_known", False):
            v1_, v2_ = (sorted({v for ch in L.chains for v in ch.verts}) for L in (L1, L2))
            a1, a2 = sp.uv(topo.vpos[v1_])[0], sp.uv(topo.vpos[v2_])[0]
            D_ = np.abs(np.angle(np.exp(1j * (a2[None, :] - a1[:, None])))) * r_eff
            near = [(float(D_[a, b]), v1_[a], v2_[b]) for a in range(len(v1_)) for b in [int(np.argmin(D_[a]))] if D_[a, b] <= (1e-6 if exact else self.max_edge_tol)]
            near = [(self._seam_clearance(loops, sp, a, b, r_eff) >= 0, -self._seam_overhang(loops, sp, a, b), -d, a, b) for d, a, b in near]
            # (or, no two of them in line, a side of the mesh from one rim to the other, its ends alone on them: test11's
            # o5.4 bore, a ring with two tongues, the rim between them cut at other angles)
            rims_ = {v for L in loops for ch in L.chains for v in ch.verts}
            go = max(near)[2:] if near and max(near)[0] else None
            path = None
            if go is None:
                path = self._seam_path_search(set(v1_), set(v2_), sp, r_eff, avoid=rims_)
                go = (0.0, path[0], path[1]) if path is not None else None
            if go is not None:
                d_, A, B = go
                for L, v in ((L1, A), (L2, B)):
                    for ch in list(L.chains):
                        if ch.closed:
                            rotate(ch, v)
                        elif v in ch.verts[1:-1]:
                            j, at = ch.verts.index(v), L.chains.index(ch)
                            two = [Chain(ch.edges[:j], ch.fwd[:j], ch.verts[: j + 1], ch.nb, closed=False), Chain(ch.edges[j:], ch.fwd[j:], ch.verts[j:], ch.nb, closed=False)]
                            for q in two:
                                q.ring = set(ch.edges)
                            L.chains[at : at + 1] = two
                self._seam_path = path
                if self.verbose:
                    Log.debug(f"    seam {A}->{B}: the rims cut where " + (f"their vertices face each other ({-d_:.1e} mm)" if path is None else f"{len(path[2])} sides of the mesh join them"))
                return ""
        # ⚠️ HOLES WITH MULTIPLE ROWS OF FACETS: the two rings' vertices
        # aren't aligned (deviation up to 0.1 mm) and a straight seam
        # doesn't exist. Then the seam is a PATH of mesh edges internal to
        # the region, from A to a vertex of the second ring: real edges, on
        # the surface, with both pcurves computed the same way as any other
        # edge.
        self._seam_path = None
        self._seam_ends = (A, B)
        if Dm[ia, ib] > self.max_edge_tol or crossing:
            path = self._seam_path_search(set(c1), set(c2), sp, r_eff)
            if path is None:
                if crossing:
                    return "seam: every aligned seam crosses the region's boundary"
                return f"seam: no aligned vertex on the second ring (deviation {Dm[ia, ib]:.1e} mm)"
            A, B, edges = path
            self._seam_path = (A, B, edges)
        if self.verbose:
            Log.debug(f"    seam {A}->{B}: u offset {D[ia, ib]:.2e} rad ({Dm[ia, ib]:.1e} mm), {len(pairs)} aligned pairs{', path of mesh edges' if self._seam_path else ''}")
        for ch in L1.chains:
            if ch.closed:
                rotate(ch, A)
        for ch in L2.chains:
            if ch.closed:
                rotate(ch, B)
        return ""

    def _ease_corners(self, F, bump_vertex) -> bool:
        """
        ⚠️ TWO EDGES CROSSING BESIDE THE VERTEX THEY SHARE. One of test17's five equal r 8.5 / r 2 fillets was refused
        as SelfIntersectingWire: the pcurve of a mesh side started 7e-7 mm under the arc it meets (the float32 noise of
        the STL) and crossed it 1e-6 mm from their vertex, whose tolerance was 9.7e-7. Every such vertex is given some
        more room, up to the fit's tolerance (True: something was changed, the face is to be checked again).
        """
        done = False
        for w in explore(F, TopAbs_WIRE):
            for _ in range(8):
                a, b = TopoDS_Edge(), TopoDS_Edge()
                if "NoError" in str(BRepCheck_Wire(td_Wire(w)).SelfIntersect(td_Face(F), a, b, False)) or a.IsNull() or b.IsNull():
                    break
                both = [v for v in explore(a, TopAbs_VERTEX) if any(v.IsSame(x) for x in explore(b, TopAbs_VERTEX))]
                grown = False
                for v in both:
                    j = self.topo.vmap.FindIndex(v) - 1
                    t = 4.0 * float(bt_Tolerance(td_Vertex(v)))
                    if j >= 0 and t <= self.tol_fit:
                        bump_vertex(j, t)
                        grown = done = True
                if not grown:
                    break
        return done

    def _dump_face(self, F) -> None:
        """Diagnostics: pcurve of every edge of every wire (endpoints in u,v)."""
        cos_ = _st(BRep_Tool, "CurveOnSurface")
        for wi, w in enumerate(explore(F, TopAbs_WIRE)):
            Log.debug(f"    wire {wi} orient {w.Orientation()} closed3d={_st(BRep_Tool, 'IsClosed')(w) if hasattr(BRep_Tool, 'IsClosed_s') else '?'}")
            ex = TopExp_Explorer(w, TopAbs_EDGE)
            while ex.More():
                e = td_Edge(ex.Current())
                try:
                    c2d = cos_(e, F, 0.0, 0.0)
                    t0, t1 = bt_Range(e)
                    a, b = c2d.Value(t0), c2d.Value(t1)
                    Pa, Pb = edge_endpoints(e)
                    Log.debug(f"      edge {e.Orientation()} tol={bt_Tolerance(e):.1e} uv({a.X():+.4f},{a.Y():+.4f})->({b.X():+.4f},{b.Y():+.4f}) 3d {np.round(Pa, 3)}->{np.round(Pb, 3)}")
                except Exception as ex_:
                    Log.debug(f"      edge {e.Orientation()}: no pcurve ({ex_})")
                ex.Next()

    def _restore_all(self, vbackup: Dict[int, float]) -> None:
        """Rolls back the tolerances inflated in place (shared vertices and edges)."""
        self._restore_vertices(vbackup)
        for e, t in getattr(self, "_etol_backup", {}).values():
            set_tolerance(e, t)
        self._etol_backup = {}

    def _restore_vertices(self, backup: Dict[int, float]) -> None:
        for j, t in backup.items():
            set_tolerance(td_Vertex(self.topo.vmap.FindKey(j + 1)), t)

    # --- seam ----------------------------------------------------------------------
    def _loop_turns(self, L: "Loop", prim) -> float:
        """how many times a loop goes round the prim's axis (signed)"""
        vs = [v for ch in L.chains for v in ch.verts]
        if len(vs) < 3:
            return 0.0
        d = self.topo.vpos[np.array(vs)] - prim.center
        ex, ey = ortho_frame(prim.axis)
        th = np.arctan2(d @ ey, d @ ex)
        return float(np.sum(np.angle(np.exp(1j * np.diff(np.append(th, th[0])))))) / (2.0 * math.pi)

    def _ring_in_line(self, cv, j: int, sp: SurfParam, loops, rf) -> Optional[np.ndarray]:
        """
        Where the vertex j of a rim that is one whole circle cv must be for the seam to run straight to the other rim's,
        and a vertex made there (self._ring_vertex); None where j is in line already, or stays for somebody else.
        ⚠️ A SEAM OFF ITS VERTEX IS NO SEAM ON A CONE. OpenCascade finds the next edge of a wire by where it starts in
        (u, v), and on a cone, whose radius it doesn't know, it allows a hundredth of the vertex's tolerance: test20's
        countersink, its two rims cut at other angles, 0.02 mm at the closest, stayed 58 flats. The circle's vertex is
        nobody's but the seam's: it can be anywhere on it.
        """
        topo, ends = self.topo, getattr(self, "_seam_ends", None)
        if ends is None or j not in ends or sp.prim.kind != AXIAL or not isinstance(cv, CCircle) or getattr(self, "_seam_path", None) is not None:
            return None
        o = ends[1] if j == ends[0] else ends[0]
        if o in self._ring_vertex:
            return None
        (u, uo), (v, _) = sp.uv(topo.vpos[[j, o]])
        if abs(math.remainder(float(uo - u), 2.0 * math.pi)) * prim_radius(sp.prim) <= 1e-6:
            return None
        ring = {k for L in loops[:2] for ch in L.chains if j in ch.verts for k in ch.edges}
        if any(not set(topo.e_faces[k]) <= set(rf) for k in topo.v_edges.get(j, ()) if k not in ring):
            return None
        c = sp.iso_u_curve(float(uo))
        if c is None:
            return None
        q = _keep(c).Value(float(v))
        t = float(np.ravel(cv.param(np.array([[q.X(), q.Y(), q.Z()]])))[0])
        at = lambda t: np.asarray(cv.point(np.array([t])), float).reshape(3)
        off = lambda t: math.remainder(float(sp.uv(at(t)[None, :])[0][0] - uo), 2.0 * math.pi)
        # (a circle not quite around the cone's own axis, a noisy mesh's, has its point of that u a little further on)
        for _ in range(8):
            if abs(off(t)) <= 1e-12:
                break
            t -= off(t) * 1e-4 / (math.remainder(off(t + 1e-4) - off(t), 2.0 * math.pi) or 1e-4)
        X = at(t)
        if abs(off(t)) > 1e-9:
            return None
        V = TopoDS_Vertex()
        BRep_Builder().MakeVertex(V, gp_Pnt(*map(float, X)), 1e-7)
        self._ring_vertex[j] = (V, X)
        return X

    def _other_seams(self, R: Region, strict_hole: bool, why: str) -> Tuple[bool, str]:
        """
        A cone all the way round, refused for its seam: from another vertex, else from one put there for it.
        ⚠️ ONE SEAM IN TWENTY-ODD DOESN'T MESH: a chamfer of test26 (r 2, 45 degrees), sound to BRepCheck, was a hole in
        any viewer at one deflection and not at the next, from the vertices' float32 rounding alone.
        """
        self._seam_skip = set()
        try:
            for _ in range(6):
                if "mesh" not in why or self._seam_used is None or self._seam_used in self._seam_skip:
                    break
                self._seam_skip.add(self._seam_used)
                ok, why = self._safe(R, strict_hole)
                if ok:
                    return ok, why
            self._refresh_fobjs(R)
            if self._line_up_rims(R):
                self._in_line, self._seam_skip = True, set()
                ok, why = self._safe(R, strict_hole)
                if self.verbose:
                    Log.debug(f"    a vertex more on a rim, for the seam: {'ok' if ok else why}")
                return ok, why
            return False, why
        finally:
            self._in_line, self._seam_skip = False, set()

    def _line_up_rims(self, R: Region) -> bool:
        """
        A cone all the way round whose rims have no two vertices at one angle: a vertex put on a side of one rim, over one
        of the other's. False where there is nothing to do.
        ⚠️ SEE _ring_in_line: a cone's seam a thousandth of a radian off one of its ends is a wire OpenCascade can't
        follow, and one that slants from vertex to vertex is more than a turn wide, which BRepMesh never lays (half the
        face missing). Where neither rim is a whole circle no vertex can move, and six cones of test27 (130 to 380 mm2)
        and two of test24 came out in two halves. A side of the mesh is a chord: a vertex more on it changes nothing.
        """
        topo, prim = self.topo, R.prim
        rf = [topo.face_index(f) for f in R.fobjs]
        if any(i < 0 for i in rf):
            return False
        loops, _ = self.region_loops(rf)
        rings = [L for L in loops or [] if abs(self._loop_turns(L, prim)) > 0.5]
        if len(rings) != 2:
            return False
        loops = rings + [L for L in loops if all(L is not q for q in rings)]
        sp = SurfParam(prim)
        r_eff = max(prim_radius(prim), 1e-6)
        best = None
        for one, other in (rings, rings[::-1]):
            sides = [(k, a, b) for ch in other.chains for k, a, b in zip(ch.edges, ch.verts[:-1], ch.verts[1:])]
            Pa, Pb = (topo.vpos[np.array(ix)] - prim.center for ix in ([a for _, a, _ in sides], [b for _, _, b in sides]))
            for A in sorted({v for ch in one.chains for v in ch.verts}):
                d = topo.vpos[A] - prim.center
                d = d - (d @ prim.axis) * prim.axis
                w = np.cross(prim.axis, d)
                sa, sb = Pa @ w, Pb @ w
                with np.errstate(divide="ignore", invalid="ignore"):
                    t = sa / (sa - sb)
                X = Pa + t[:, None] * (Pb - Pa)
                hit = np.flatnonzero((sa * sb < 0.0) & (X @ d > 0.0))
                if len(hit) != 1 or ((sa * sb == 0.0) & ((Pa + Pb) @ d > 0.0)).any():
                    continue  # (a vertex there already, or a rim that turns back)
                q = int(hit[0])
                k, a, b = sides[q]
                room = min(float(t[q]), 1.0 - float(t[q])) * float(np.linalg.norm(Pb[q] - Pa[q]))
                B = a if t[q] < 0.5 else b
                pair = (A, B) if one is rings[0] else (B, A)
                clear = self._seam_clearance(loops, sp, *pair, r_eff)
                if clear < 0.0 or room < 1e-3:
                    continue
                key = (-self._seam_overhang(loops, sp, *pair), min(clear, 10.0 * self.max_edge_tol), room)
                if best is None or key > best[0]:
                    best = (key, k, X[q] + prim.center)
        return best is not None and self._split_side(best[1], best[2], R)

    def _split_side(self, k: int, X: np.ndarray, R: Region) -> bool:
        """the straight edge k of the shape cut in two at X, in the faces on its two sides; R holds them as they are now"""
        topo = self.topo
        e = td_Edge(topo.edges[k].Oriented(TopAbs_FORWARD))
        curve, t0, t1 = edge_curve(e)
        if curve is None:
            return False
        P, Q = edge_endpoints(e)
        f = float((X - P) @ (Q - P)) / max(float((Q - P) @ (Q - P)), 1e-300)
        at = curve.Value(t0 + f * (t1 - t0))
        if not 0.0 < f < 1.0 or float(np.linalg.norm(np.array([at.X(), at.Y(), at.Z()]) - X)) > 1e-6:
            return False
        bb = BRep_Builder()
        V = TopoDS_Vertex()
        bb.MakeVertex(V, at, max(float(bt_Tolerance(e)), 1e-7))
        ends = {str(v.Orientation()): v for v in explore(e, TopAbs_VERTEX)}
        if len(ends) != 2:
            return False
        two = []
        for (a, b), (v0, v1) in (((t0, t0 + f * (t1 - t0)), (ends[str(TopAbs_FORWARD)], V)), ((t0 + f * (t1 - t0), t1), (V, ends[str(TopAbs_REVERSED)]))):
            h = td_Edge(e.EmptyCopied())
            bb.Add(h, v0.Oriented(TopAbs_FORWARD))
            bb.Add(h, v1.Oriented(TopAbs_REVERSED))
            bb.Range(h, a, b)
            two.append(h)
        rs2, gone = BRepTools_ReShape(), sorted(topo.e_faces[k])
        for i in gone:
            key = td_Face(topo.faces[i].Oriented(TopAbs_FORWARD))
            side = next(x for x in explore(key, TopAbs_EDGE) if x.IsSame(e))
            w = _TopoDS.TopoDS_Wire()
            bb.MakeWire(w)
            for h in two if side.Orientation() == TopAbs_FORWARD else two[::-1]:  # (in the turn of the face's wire)
                bb.Add(w, h)
            rs = BRepTools_ReShape()
            rs.Replace(e, w)
            rs2.Replace(key, rs.Apply(key))
        new = rs2.Apply(self.shape, TopAbs_FACE)
        now = {i: td_Face(rs2.Value(topo.faces[i])) for i in gone}
        if count_sub(new, TopAbs_FACE) != topo.nF or any(count_sub(now[i], TopAbs_EDGE) != count_sub(topo.faces[i], TopAbs_EDGE) + 1 for i in gone):
            return False
        R.fobjs = [now.get(topo.face_index(f), f) for f in R.fobjs]
        self._carry_registry(rs2, new, gone)
        self.shape = new
        if not (INCREMENTAL_TOPO and topo.update(new, gone, [now[i] for i in gone])):
            self.topo = Topo(new)
        return True

    def _make_seam(self, R: Region, sp: SurfParam, loops, new_edges, bump_vertex):
        """
        Region closed 360 degrees: needs a seam edge from vertex A of the
        first ring to vertex B of the second, at the SAME u.
        """
        topo = self.topo

        def surviving_vertices(L: Loop) -> List[int]:
            out = []
            for ch in L.chains:
                if id(ch) in new_edges:
                    out.append(ch.verts[0])
                else:
                    out.extend(ch.verts[:-1])
            return out

        L1, L2 = loops[:2]
        moved = self._ring_vertex
        at = lambda J: np.array([moved[j][1] if j in moved else topo.vpos[j] for j in J])
        path = getattr(self, "_seam_path", None)
        if path is not None:
            A, B, edges = path
            seam_edges = [(topo.edges[k], fwd) for k, fwd in edges]
            return (seam_edges, A, B, True), ""
        v1 = surviving_vertices(L1)
        v2 = surviving_vertices(L2)
        if not v1 or not v2:
            return None, "rings with no vertices"
        # A: L1's first surviving vertex (forced if L1 is a closed circle);
        # B: the one in L2 with the closest u
        u1, _ = sp.uv(at(v1))
        u2, _ = sp.uv(at(v2))
        cands = []
        for ia, ja in enumerate(v1):
            du = np.abs(np.angle(np.exp(1j * (u2 - u1[ia]))))
            ib = int(np.argmin(du))
            cands.append((float(du[ib]), ja, v2[ib]))
            if id(L1.chains[0]) in new_edges and L1.chains[0].closed:
                break  # A is forced
        cands.sort(key=lambda c: c[0])
        r_eff = prim_radius(R.prim)

        # (a vertex put on a rim for the seam: that pair, not one with more room and a hundredth of a radian off)
        ok = [c for c in cands if c[0] * r_eff <= (1e-6 if self._in_line else self.max_edge_tol)]
        def margin(c):
            cl = self._seam_clearance(loops, sp, c[1], c[2], r_eff)
            return (cl >= 0, -self._seam_overhang(loops, sp, c[1], c[2]), cl, -c[0])

        best = max(ok, key=margin) if len(ok) > 1 else (ok[0] if ok else cands[0])
        du, A, B = best
        if du * r_eff > self.max_edge_tol:
            return None, f"seam: no aligned vertex on the second ring (deviation {du * r_eff:.1e} mm)"
        # (on the vertex where several edges meet, and off the whole circle's, where they aren't in line)
        on = B if A in moved or (len(L1.chains) == 1 and L1.chains[0].closed and len(L2.chains) > 1) else A
        uA = float(sp.uv(at([on]))[0][0])
        vA = float(sp.uv(at([A]))[1][0])
        vB = float(sp.uv(at([B]))[1][0])
        if sp.periodic_v:
            vB = vA + float(np.angle(np.exp(1j * (vB - vA))))
        curve = sp.iso_u_curve(uA)
        if curve is None:
            return None, "seam not available for this surface"
        curve = _keep(curve)
        # real distances of the vertices from the seam curve
        for j, t in ((A, vA), (B, vB)):
            q = curve.Value(t)
            far = float(np.linalg.norm(at([j])[0] - np.array([q.X(), q.Y(), q.Z()])))
            if j not in moved:
                bump_vertex(j, far)
            elif far > 5e-8:  # (on its circle, which on a noisy mesh isn't quite on this surface)
                grow_vertex_tolerance(moved[j][0], far)
        VA, VB = (moved[j][0] if j in moved else td_Vertex(topo.vmap.FindKey(j + 1)) for j in (A, B))
        if vB > vA:
            me = _keep(BRepBuilderAPI_MakeEdge(curve, VA, VB, vA, vB))
            fwd_from_A = True
        else:
            me = _keep(BRepBuilderAPI_MakeEdge(curve, VB, VA, vB, vA))
            fwd_from_A = False
        if not me.IsDone():
            return None, "seam's MakeEdge failed"
        return ([(td_Edge(me.Edge()), fwd_from_A)], A, B, True), ""

    # --- wire ----------------------------------------------------------------------
    def _wire_samples(self, F, step: float = 0.5, nmin: int = 3, nmax: int = 65) -> Optional[np.ndarray]:
        """Points along every edge of the face's wires, about step mm apart
        (nmin to nmax on each)."""
        out = []
        try:
            for e in explore(F, TopAbs_EDGE):
                c, a, b = edge_curve(td_Edge(e))
                if c is None:
                    continue
                n = min(nmax, max(nmin, int(math.ceil(edge_length(td_Edge(e)) / step)) + 1))
                out.append(curve_points(c, a, b, n)[0])
        except Exception:
            return None
        return np.vstack(out) if out else None

    def _refit_to_boundary(self, R: Region, rf, bnd: np.ndarray, tol_cap: float, bnd_chk: Optional[np.ndarray] = None) -> Optional[Prim]:
        """
        ⚠️ A B-SPLINE PATCH KNOWS ITS FACETS, NOT ITS EDGES. The fit holds
        the vertices and the facets' interior, but the face is bounded by
        the mesh's own polyline and by the arcs and intersections already
        made against its neighbours, and nothing held the spline along
        them: between two vertices of a 17 mm edge of test14's twisted
        fillet (CAD face 650) it bulged 0.07-0.15 mm off a chord that lies
        ON the CAD surface (0.004 off it), and an r 13.35 arc against a
        floor runs outside the facets' footprint, where the spline is only
        extrapolated - polygonal edge tolerance over the ceiling, the patch
        refused, the facets left as a mosaic of planes. Refitted once with
        points along the very edges it was refused on as data of their own
        (weights 0.15 to 0.6, a vertex weighing 1): taken only if the
        vertices stay within the tolerance, the interior no further than
        a quarter beyond the first fit and the edges under the ceiling.
        """
        topo = self.topo
        old = R.prim.free
        try:
            P = np.vstack([topo.verts[i] for i in rf])
            N = np.vstack([np.tile(topo.norms[i], (len(topo.verts[i]), 1)) for i in rf])
            chk = sag_points(topo, rf, long=True)
            ctol = max(1.25 * float(np.abs(old.dist(chk)).max()), 2.0 * self.tol_fit)
            # (or what the patch was held to when it was made, if that is
            # more: it is what the facets it replaced sag - test12's wall,
            # 0.018 by the first and no grid within it and the edges)
            m_ = getattr(R.prim, "merged", None)
            ctol0 = ctol
            if m_ is not None and m_[0] is not None:
                ctol0 = max(ctol, float(m_[0]))
        except Exception:
            return None
        # ⚠️ ...AND JUDGED WHERE THE EDGES WILL BE MEASURED. The points it
        # is fitted on, 0.5 mm apart and three on a short edge, said nothing
        # of the spline between them: on test14's refused patches the
        # boundary stood up to five times further off between them (0.005
        # at the samples, 0.027 in between), and test17's slot patches
        # passed here to be refused right after (0.058-0.072 against
        # 0.037). Checked every 0.1 mm, at least 17 points an edge, as the
        # pcurves will be: a fit that fails there makes way for the next
        # weight.
        # ⚠️ FIRST WITH ITS OWN FACETS' SIDES, ALL OF THEM (rim_points; weight
        # 0: the edges' points not yet). The edges it was refused on are
        # mostly sides of its facets, chords a sag off the surface: as data
        # of weight 0.15 and up they pull it off the vertices, and at a
        # tight tolerance no fit holds both (test12's hole on its own, a
        # wall of 403 facets: None at every weight); as weak data like the
        # rest of the facets' points they just keep it from swinging.
        Q = bnd if bnd_chk is None else bnd_chk
        soft_ = rim_points(topo, rf, sag_points(topo, rf))
        for w in (0.0, 0.15, 0.3, 0.6):
            pr = fit_free(P, N, self.tol_fit, check=chk, check_tol=(ctol0 if w == 0.0 else ctol), soft=soft_, bnd=bnd, bnd_w=w, pull=(w == 0.0), edge=(Q if w == 0.0 else None), edge_tol=(0.9 * tol_cap - 1e-7) / 1.2)
            if pr is None:
                continue
            if 1.2 * float(np.abs(pr.free.dist(Q)).max()) + 1e-7 > 0.9 * tol_cap:
                continue
            p2 = copy.copy(R.prim)
            p2.free, p2.center, p2.axis, p2.rms = pr.free, pr.center, pr.axis, pr.rms
            return p2
        # ⚠️ AND, LAST, FITTED ON THE FACETS THEMSELVES. A height field has
        # 14x23 poles at most on such a wall, and at a tight tolerance every
        # grid that held its vertices stood 0.030-0.041 off its edges
        # (ceiling 0.029), with or without their points. The filled patch
        # (fit_fill on the facets, their sides included: chords) has the
        # poles it needs and is held everywhere a facet is: the same wall
        # at 29x32, its vertices at 6.6e-4 and its facets at 1.2e-2.
        try:
            a_ = PatchFiller(topo, self.tol_fit, 3).whole_args(sorted(rf))
            pr = fit_fill(*a_, ctol0, chords="force") if a_ is not None else None
        except Exception:
            pr = None
        if pr is not None and 1.2 * float(np.abs(pr.free.dist(Q)).max()) + 1e-7 <= 0.9 * tol_cap:
            p2 = copy.copy(R.prim)
            p2.free, p2.center, p2.axis, p2.rms = pr.free, pr.center, pr.axis, pr.rms
            return p2
        # ⚠️ ...WITHOUT THE FEW FACETS THAT AREN'T THE PATCH'S. That fit held
        # all of the wall's 228 vertices but four, 0.02 mm apart in the corner
        # where the round to the next wall begins, 1.4e-3 off whatever the
        # grid (a bend of 0.7 mm radius: the round's, not the wall's) - and
        # its edges at 0.014. Fitted at two tolerances to find them (at four
        # a 7x9 grid would do, and miss 25 facets for its own reasons), the
        # facets through the vertices it misses are let go (a twentieth of
        # the region at most, the rest in one piece) and it is fitted again
        # on the others: self._trimmed tells _convert which stay.
        self._trimmed = None
        try:
            if a_ is None or pr is not None:
                return None
            lo_ = fit_fill(a_[0], a_[1], a_[2], a_[3], 2.0 * self.tol_fit, a_[5], ctol0, chords="force")
            if lo_ is None:
                return None
            srt = sorted(rf)
            bad = [i for i in srt if float(np.abs(lo_.free.dist(topo.verts[i])).max()) > self.tol_fit]
            if not bad or 20 * len(bad) > len(srt):
                return None
            keep = [i for i in srt if i not in set(bad)]
            if len(largest_component(keep, topo.adj)) != len(keep):
                return None
            a2 = PatchFiller(topo, self.tol_fit, 3).whole_args(keep)
            pr = fit_fill(*a2, ctol0, chords="force") if a2 is not None else None
        except Exception:
            pr = None
        if pr is None:
            return None
        self._trimmed = set(keep)
        p2 = copy.copy(R.prim)
        p2.free, p2.center, p2.axis, p2.rms = pr.free, pr.center, pr.axis, pr.rms
        return p2

    def _build_wires(self, F, sp: SurfParam, loops, new_edges, seam, flip: bool):
        """
        Builds the face's wires with the pcurves unwrapped along the traversal.
        Returns [(wire, max edge tolerance)] or an error string.
        """
        topo = self.topo
        bb = BRep_Builder()

        def chain_items(ch: Chain):
            """[(edge, fwd, is_new)] in the chain's direction of travel."""
            if id(ch) in new_edges:
                e, fwd_is_v1 = new_edges[id(ch)]
                return [(e, fwd_is_v1, True)]
            return [(topo.edges[k], f, False) for k, f in zip(ch.edges, ch.fwd)]

        def loop_items(L: Loop, start_vertex: Optional[int] = None):
            items = []
            for ch in L.chains:
                items.extend(chain_items(ch))
            if start_vertex is not None:
                # rotate so the first edge starts at start_vertex
                for s in range(len(items)):
                    e, f, _ = items[s]
                    v0 = te_FirstVertex(td_Edge(e)) if f else te_LastVertex(td_Edge(e))
                    if topo.vmap.FindIndex(v0) - 1 == start_vertex or v0.IsSame(topo.vmap.FindKey(start_vertex + 1)) or (
                            start_vertex in self._ring_vertex and v0.IsSame(self._ring_vertex[start_vertex][0])):
                        items = items[s:] + items[:s]
                        break
                else:
                    return None
            return items

        sequences = []
        if seam is None:
            for L in loops:
                it = loop_items(L)
                sequences.append(it)
        else:
            seam_edges, A, B, _ = seam
            L1, L2 = loops[:2]
            it1 = loop_items(L1, A)
            it2 = loop_items(L2, B)
            if it1 is None or it2 is None:
                return "seam: starting vertex not found on the ring"
            # [seam A->B, ring 2 from B to B, seam B->A, ring 1 from A to A]
            up = [(e, f, ("seam", k)) for k, (e, f) in enumerate(seam_edges)]
            down = [(e, not f, ("seam", k)) for k, (e, f) in reversed(list(enumerate(seam_edges)))]
            seq = up + it2 + down + it1
            sequences.append(seq)
            for L in loops[2:]:
                sequences.append(loop_items(L))

        out = []
        outer_u = None
        for n_seq, seq in enumerate(sequences):
            if seq is None:
                return "hole's loop can't be walked"
            if flip:
                seq = [(e, not f, tag) for e, f, tag in reversed(seq)]
            # ⚠️ NEVER START A WIRE WITH A CLOSED EDGE. A 360-degree region's
            # wire is [seam, ring, seam, ring] and a ring can be one closed
            # circle (one vertex, start = end). If that circle is the FIRST
            # edge, BRepCheck gets the wrap-around of the wire wrong and
            # reports "SelfIntersectingWire" on a face that is fine: the SAME
            # twelve edges, started from any other edge, are valid (checked
            # all twelve rotations on test2's R1.75-2.05 countersink). Which
            # edge came first depended on the edge numbering, so the region
            # converted or not depending on the order of earlier conversions.
            if len(seq) > 1:
                for s in range(len(seq)):
                    e0 = td_Edge(seq[s][0])
                    if not te_FirstVertex(e0).IsSame(te_LastVertex(e0)):
                        seq = seq[s:] + seq[:s]
                        break
            w = TopoDS_Wire()
            bb.MakeWire(w)
            u_prev = v_prev = None
            # (a hole in a face going round: its u inside the period the
            # rings' wire spans, or its pcurve lands a turn away -
            # InvalidImbricationOfWires)
            if seam is not None and n_seq > 0 and outer_u is not None and sp.periodic_u:
                e0, f0, _ = seq[0]
                c0, a0, b0 = edge_curve(td_Edge(e0))
                if c0 is not None:
                    q0 = c0.Value(a0 if f0 else b0)
                    uu0, vv0 = sp.uv(np.array([[q0.X(), q0.Y(), q0.Z()]]))
                    u0 = float(uu0[0])
                    u0 += 2.0 * math.pi * round((0.5 * (outer_u[0] + outer_u[1]) - u0) / (2.0 * math.pi))
                    u_prev, v_prev = u0, float(vv0[0])
            u_start = v_start = None
            us_ = []
            worst = worst_own = 0.0
            seam_pc = {}
            for e, fwd, tag in seq:
                e = td_Edge(e)
                curve, t0, t1 = edge_curve(e)
                if curve is None:
                    return "edge without a 3D curve"
                c2d, (u_end, v_end), dev = make_pcurve(sp, curve, t0, t1, fwd, u_prev, v_prev)
                if c2d is None:
                    return "pcurve can't be computed"
                if u_start is None:
                    uu, vv = sp.uv(np.array([[curve.Value(t0 if fwd else t1).X(), curve.Value(t0 if fwd else t1).Y(), curve.Value(t0 if fwd else t1).Z()]]))
                    u_start, v_start = float(c2d.Value(t0 if fwd else t1).X()), float(c2d.Value(t0 if fwd else t1).Y())
                u_prev, v_prev = u_end, v_end
                us_.append(u_end)
                t_old = float(bt_Tolerance(e))
                tol_e = max(t_old, 1.2 * dev + 1e-7)
                key = self.topo.emap.FindIndex(e)
                if key > 0 and key not in self._etol_backup:
                    self._etol_backup[key] = (e, t_old)  # shared edge: rollback
                if isinstance(tag, tuple) and tag[0] == "seam":
                    # every seam edge appears twice: one FORWARD and one
                    # REVERSED. UpdateEdge(E, C1, C2, F)'s first pcurve is
                    # the FORWARD use's, the second the REVERSED use's.
                    kk = tag[1]
                    seam_pc[(kk, bool(fwd))] = (c2d, tol_e)
                    if (kk, True) in seam_pc and (kk, False) in seam_pc:
                        c_f, t_f = seam_pc[(kk, True)]
                        c_r, t_r = seam_pc[(kk, False)]
                        bb.UpdateEdge(e, c_f, c_r, F, max(t_f, t_r))
                        worst = max(worst, t_f, t_r)
                        worst_own = max(worst_own, t_f, t_r)
                else:
                    bb.UpdateEdge(e, c2d, F, tol_e)
                    # ⚠️ what matters for the ceiling is the deviation WE
                    # ADD: if the edge already arrives with a high
                    # tolerance, the neighbor's conversion gave it that and
                    # it's already in the model. Rejecting this region too
                    # doesn't remove it, it only removes another exact
                    # surface.
                    worst_own = max(worst_own, 1.2 * dev + 1e-7)
                    # (each edge's own deviation and, if it is a straight
                    # one, its length: see convert's ceiling)
                    try:
                        ln_ = edge_length(e) if BRepAdaptor_Curve(e).GetType() == GeomAbs_Line else 0.0
                    except Exception:
                        ln_ = 0.0
                    self._own_edges.append((1.2 * dev + 1e-7, ln_, key - 1 if key > 0 else -1))
                    if self.verbose and tol_e > self.max_edge_tol:
                        Log.debug(
                            f"      edge beyond the ceiling: tol {tol_e:.2e} "
                            f"(pcurve deviation {dev:.2e}, pre-existing tolerance "
                            f"{t_old:.2e}, length {edge_length(e):.4f}, "
                            f"{'analytic' if edge_is_analytic(e) else 'polyline'})"
                        )
                    worst = max(worst, tol_e)
                bb.Add(w, e if fwd else td_Edge(e.Reversed()))
            # closure in (u,v) space
            if u_start is not None and u_prev is not None:
                gap = math.hypot(u_prev - u_start, v_prev - v_start)
                # deviation in parameters: the vertices lie on the surface
                # within the noise, so a small deviation is normal and the
                # tolerance covers it; a deviation of ~2pi is an unwrapping error
                # ⚠️ MEASURED WITH THE SURFACE'S OWN METRIC. (u, v) are
                # lengths on a plane or a free-form patch, angles elsewhere -
                # and on a torus v is the TUBE's angle: scaling it by the
                # major radius made a 2.4-micron gap on test8's rim fillet
                # (R14.75 r0.5) count as 0.07 mm, thirty times too much, and
                # the whole 131-facet torus was rejected.
                du, dv = u_prev - u_start, v_prev - v_start
                pk = sp.prim
                if pk.kind in (PLANE, FREE):
                    glen = math.hypot(du, dv)
                elif pk.kind == TORUS:
                    glen = math.hypot(du * (pk.r0 + pk.r1 * math.cos(v_start)), dv * pk.r1)
                elif pk.kind == SPHERE:
                    glen = pk.r0 * math.hypot(du * math.cos(v_start), dv)
                else:
                    rv = pk.r0 + (v_start * math.sin(sp.alpha) if abs(pk.slope) >= 1e-12 else 0.0)
                    glen = math.hypot(du * max(abs(rv), 1e-3), dv)
                if glen > 4.0 * self.max_edge_tol:
                    return f"wire not closed in parameter space (deviation {gap:.1e}, du {u_prev - u_start:+.3f} dv {v_prev - v_start:+.3f})"
            if n_seq == 0 and us_:
                outer_u = (min(us_), max(us_))
            out.append((w, worst, worst_own))
        return out

    # --- validation on the solid ---------------------------------------------------
    def _normal_ok(self, Fo, rf, sp: "SurfParam") -> bool:
        """
        The new face faces the same way as the facets it replaces.

        ⚠️ NEEDED WHEN THE VOLUME DOESN'T SPEAK. The classic orientation
        check looks at the NEW edges: if we haven't created any (boundary
        entirely from the mesh) it says nothing, and on an open shell
        there isn't even the volume to act as a safety net. Here the new
        face's normal (composed with its orientation) is evaluated at the
        point of the largest facet and compared against that facet's
        normal.
        """
        topo = self.topo
        try:
            i = max(rf, key=lambda j: topo.areas[j])
            n_mesh = topo.norms[i]
            if float(n_mesh @ n_mesh) < 0.5:
                return True
            u, v = sp.uv(topo.cents[i][None, :])
            bf = BRepGProp_Face(Fo)
            P, Vn = gp_Pnt(), gp_Vec()
            bf.Normal(float(u[0]), float(v[0]), P, Vn)
            n = np.array([Vn.X(), Vn.Y(), Vn.Z()])
            nn = float(np.linalg.norm(n))
            if nn < 1e-12:
                return True
            return float((n / nn) @ n_mesh) > 0.0
        except Exception as ex:
            Log.debug(f"    normal check failed: {type(ex).__name__}: {ex}")
            return True

    def _apply_local(self, rs, rf, replaced):
        """
        rs.Apply(self.shape), in two steps. ⚠️ ReShape walks the WHOLE
        shape down to the vertices looking for what to replace: 0.3 s on
        77k faces, twice per region. The edge-level requests only concern
        the region's faces and the neighbors across the replaced chains:
        they're applied to those faces alone, and the solid only gets
        face-for-face replacements, with the walk stopping at the faces
        (0.05 s). Returns the new shape and the face-level ReShape, whose
        Value() answers for the old faces as the single-step one did.
        """
        topo = self.topo
        cand = set(rf)
        for ch, _, _ in replaced:
            for k in ch.edges:
                cand.update(topo.e_faces[k])
        rs2 = BRepTools_ReShape()
        for i in sorted(cand):
            key = td_Face(topo.faces[i].Oriented(TopAbs_FORWARD))
            nf = rs.Apply(key)
            if nf.IsNull():
                rs2.Remove(key)
            elif not (nf.IsSame(key) and nf.Orientation() == key.Orientation()):
                rs2.Replace(key, nf)
        return rs2.Apply(self.shape, TopAbs_FACE), rs2

    def _reshaped(self, rs, rf, replaced):
        """
        Faces the replacement took out of the shape (indices) and the ones
        that took their place, as they sit in the new shape. ReShape only
        rebuilds the ancestors of what it replaced: the region's faces and
        the neighbors across the replaced chains.
        """
        topo = self.topo
        cand = set(rf)
        for ch, _, _ in replaced:
            for k in ch.edges:
                cand.update(topo.e_faces[k])
        gone, born = [], []
        for i in sorted(cand):
            old = topo.faces[i]
            nw = rs.Value(old)
            if not nw.IsNull() and nw.IsSame(old):
                continue
            gone.append(i)
            if not nw.IsNull() and not any(nw.IsSame(b) for b in born):
                born.append(td_Face(nw))
        return gone, born

    def _local_edge_map(self, new_shape, gone, born):
        """
        (change in free edges, edge -> faces map) computed on the touched
        faces and their neighbors only. None if the new shape doesn't have
        the expected face count (something else changed: global check).
        ⚠️ the whole-shape map was 0.5 s per attempt on 77k faces, for an
        answer that only depends on a few dozen of them.
        """
        topo = self.topo
        if count_sub(new_shape, TopAbs_FACE) != topo.nF - len(gone) + len(born):
            return None
        gs = set(gone)
        around = [topo.faces[j] for j in sorted({j for i in gone for j in topo.adj[i]} - gs)]

        def _map(faces):
            b = BRep_Builder()
            c = TopoDS_Compound()
            b.MakeCompound(c)
            for f in faces + around:
                b.Add(c, f)
            m = edge_face_map(c)
            own = TopTools_IndexedMapOfShape()
            for f in faces:
                te_MapShapes(f, TopAbs_EDGE, own)
            free = sum(1 for q in range(1, _size(own) + 1) if _size(m.FindFromKey(own.FindKey(q))) == 1 and not bt_Degenerated(td_Edge(own.FindKey(q))))
            return free, m

        f_new, m_new = _map(list(born))
        f_old, _ = _map([topo.faces[i] for i in gone])
        return f_new - f_old, m_new

    def _validate(self, new_shape, Fo, rf, replaced, R: Region, a_mesh: float, sp: "SurfParam" = None, gone=None, born=None):
        loc = self._local_edge_map(new_shape, gone, born) if gone is not None else None
        if loc is not None:
            fe = self.free0 + loc[0]
            emap = loc[1]
        else:
            fe = count_free_edges(new_shape)
            emap = None
        if fe != self.free0:
            return False, f"free edges {fe} (was {self.free0})"
        if emap is None:
            emap = edge_face_map(new_shape)
        # consistent orientation: every new edge must be traversed in
        # opposite directions by the two faces sharing it
        check_edges = [e for _, e, _ in replaced]
        for e in check_edges:
            if not emap.Contains(e):
                return False, "new edge absent from the solid"
            faces = list(_iter_list(emap.FindFromKey(e)))
            ors = []
            for f in faces:
                ors.extend(composed_edge_orientations(f, e))
            if len(ors) == 2 and ors[0] == ors[1]:
                if self.verbose:
                    Log.debug(
                        f"    new edge: faces {[str(f.Orientation()) for f in faces]} "
                        f"edge orientations {[str(o) for o in ors]} "
                        f"Fo={Fo.Orientation()} in faces={[f.IsSame(Fo) for f in faces]}"
                    )
                return False, "new face's orientation inconsistent with its neighbors"
        # rebuilt neighboring faces valid and without spurious rings
        touched = set()
        for ch, e, _ in replaced:
            for f in _iter_list(emap.FindFromKey(e)):
                if not f.IsSame(Fo):
                    touched.add(self.registry.Add(f))
                    rec = self._nb_wires.get(ch.nb)
                    if rec is not None and count_sub(f, TopAbs_WIRE) > rec[1]:
                        return False, "neighboring face with a spurious ring (notch)"
        for k in touched:
            f = self.registry.FindKey(k)
            det = check_detail(f)
            if det:
                if self.verbose:
                    Log.debug(f"    invalid neighbor: type {face_surface_type(f)} area {face_area(f):.4f} -> {det}")
                    self._dump_face(td_Face(f))
                return False, "invalid neighboring face: " + ", ".join(det)
            # ⚠️ AND STILL ONCE ROUND. test17's boss rim, a torus all the way
            # round with its seam a path of mesh edges slanting 0.29 rad, was
            # built sound; a fillet converted next to it rebuilt its notched
            # lower edge, the torus' pcurves were laid again and took the long
            # way round - a strip covered twice, valid to BRepCheck, its
            # tessellation 0.47 mm inside the part. A neighbour going round its
            # surface past the period is tessellated: off its surface, no.
            if _wide_periodic(td_Face(f)) and _face_strays(td_Face(f), max(2e-5 * self.diag, 1e-4)):
                return False, "a neighboring face would cover part of its surface twice"
        # the neighbors of reused polygonal chains also share edges with an
        # updated tolerance: the new face itself has already been validated
        # direction of the new face (also works without new edges)
        if sp is not None and not self._normal_ok(Fo, rf, sp):
            return False, "new face's orientation inconsistent with its neighbors"
        # ⚠️ OPEN SHELL: no volume check. With free edges, OpenCascade's
        # "volume" is the flux of a shell that doesn't close, and it
        # changes by tens of mm3 even when replacing a tenth-sized facet:
        # it used to reject almost everything on a non-closed mesh. The
        # other checks remain (free edges unchanged, valid faces,
        # consistent area, normal direction).
        # volume: triangulated flux of the faces that changed (see tri_flux)
        dev = max(R.sag, self.tol_fit)
        fo_in = None
        for e_ in explore(Fo, TopAbs_EDGE):
            if emap.Contains(e_):
                for f_ in _iter_list(emap.FindFromKey(e_)):
                    if f_.IsSame(Fo):
                        fo_in = f_
                        break
            if fo_in is not None:
                break
        # ⚠️ THE NEW FACE IS CHECKED BEFORE GOING IN, BUT FORWARD. When the
        # second attempt inserts it REVERSED, a wire that pinches at a vertex
        # (a figure eight: one lobe winds the other way) passes FORWARD and is
        # "face:Invalid" reversed - test12, an R0.57 cone of 0.023 mm2 with a
        # three-edge notch hanging off one vertex: accepted, and the finished
        # solid failed BRepCheck. It's checked again as it sits in the solid.
        if fo_in is not None:
            det = check_detail(fo_in)
            if det:
                return False, "new face invalid as oriented in the solid: " + ", ".join(det)
            # ⚠️ ONCE ROUND, NOT MORE. test17's boss rim, a torus R19 r2.5 all the
            # way round, its seam a path of mesh edges slanting 0.29 rad past
            # a window's notch, was sound on its own and, put in the solid with
            # its neighbours' edges, covered a strip of itself twice: valid to
            # BRepCheck, its tessellation 2.5 mm off the torus and 0.47 mm
            # inside the part. A face spanning more than its period is
            # tessellated as it sits: off its surface, it's built in pieces
            # round the axis (run_phase, angular_pieces).
            if _wide_periodic(td_Face(fo_in)) and _face_strays(td_Face(fo_in), max(2e-5 * self.diag, 1e-4)):
                return False, "region closed 360 degrees: the face covers part of its surface twice"
        old_f = [self.topo.faces[i] for i in rf] + [self.topo.faces[j] for j in {ch.nb for ch, _, _ in replaced}]
        new_f = [self.registry.FindKey(k) for k in touched] + [fo_in if fo_in is not None else Fo]
        defl = max(0.1 * dev, 1e-5)
        # ⚠️ NOT A HUNDRED TIMES FINER THAN THE MESH ON THE LARGEST FACES. test14's thread, one face of the CAD in 107,336
        # triangles sagging up to 0.055, was cut at 2.6e-4: over 50 minutes for this one check. At most about 400,000
        # triangles, by what the mesh needed for its own sag, and never coarser than what the check allows.
        if MESH_SAG is not None:
            defl = max(defl, min(dev, MESH_SAG * len(rf) / 4e5))
        v_new, v_old = tri_flux(new_f, defl), tri_flux(old_f, defl)
        if np.isfinite(v_new) and np.isfinite(v_old):
            a_touch = face_area(Fo) + sum(face_area(self.registry.FindKey(k)) for k in touched)
            # meshing error of the curved faces: at most area * deflection
            bound = max(10.0 * a_mesh, a_touch) * dev + 2.0 * a_touch * defl + 1e-9
            if abs(v_new - v_old) > bound:
                return False, f"volume changed by {v_new - v_old:+.5f} mm3 (limit {bound:.5f})"
            self.free0 = fe
            return True, ""
        # ⚠️ A FACE THE MESHER CAN'T TRIANGULATE IS A HOLE IN EVERY VIEWER.
        # test12's 55x26 patch over a blend (115 mm2) was valid to BRepCheck
        # and passed here on the global volume, the old faces meshing fine
        # and the new one not at all, at any deflection: tools/qa.py found
        # the part 3.3 mm off the mesh there. The old faces mesh, a new one
        # doesn't even ten times coarser: the region is refused.
        if np.isfinite(v_old) and not np.isfinite(v_new):
            if any(not np.isfinite(tri_flux([f], 10.0 * defl)) for f in new_f):
                return False, "new face doesn't triangulate"
        # no triangulation: the global volume (closed shells only) as before.
        # (self.vol0 isn't kept up to date by the path above: recomputed.)
        if self.free0 > 0:
            return True, ""
        v1 = shape_volume(new_shape)
        v0 = shape_volume(self.shape)
        # ⚠️ THE CEILING MUST ALSO COUNT THE NEIGHBORS. Replacing a region
        # doesn't just move its own face: the polygonal boundaries touching
        # it become curves, and the neighboring faces get rebuilt along
        # with them. With the ceiling computed on the region's area alone,
        # an R0.5 spherical cap of half a mm2 wedged between three faces of
        # 1, 5 and 12 mm2 overshot by a hair (+0.0555 against 0.0513) and
        # stayed tessellated - while two identical caps, elsewhere, passed.
        # On test8 the volume check was rejecting 66 conversions and NONE
        # of them by more than four times the ceiling: it wasn't catching
        # real errors anymore, only good conversions. The new ceiling is a
        # TRUE bound, not an estimate: if no face moves more than dev, the
        # enclosed volume can't change by more than the touched area times
        # dev. And it never tightens the previous one.
        dev = max(R.sag, self.tol_fit)
        a_touch = face_area(Fo) + sum(face_area(self.registry.FindKey(k)) for k in touched)
        bound = max(10.0 * a_mesh, a_touch) * dev + 1e-9 * abs(v0) + 2e-3
        if abs(v1 - v0) > bound:
            if self.verbose:
                Log.debug(
                    f"    volume: new face area {face_area(Fo):.4f} (mesh {a_mesh:.4f}); "
                    f"touched neighbors: " + ", ".join(f"{face_surface_type(self.registry.FindKey(k))!s:.12} {face_area(self.registry.FindKey(k)):.4f}" for k in touched)
                )
                for ch, e, _ in replaced:
                    Log.debug(
                        f"      chain -> neighbor area before {self.topo.areas[ch.nb]:.4f} "
                        f"nverts {self.topo.nverts[ch.nb]} edges {len(ch.edges)} "
                        f"closed={ch.closed} new edge length {edge_length(e):.4f}"
                    )
            return False, f"volume changed by {v1 - v0:+.4f} mm3 (limit {bound:.4f})"
        self.vol0 = v1
        self.free0 = fe
        return True, ""

    def _pcurve_on_neighbor(self, e, nb: int, prim: "Prim") -> str:
        """Pcurve of the new edge on the curved analytic neighboring face (in place)."""
        f = self.topo.faces[nb]
        try:
            spn = SurfParam(prim, self._frame_ref_of_face(f, prim), self._pole_axis_of_face(f))
            # ⚠️ THE PLANE HAS ITS OWN FRAME. For cylinders and cones the X
            # axis was enough, but a Geom_Plane also has an ORIGIN, and the
            # fitted primitive's has nothing to do with the already-built
            # face's: the pcurve would end up translated by millimeters and
            # the neighbor's wire would no longer close.
            # ⚠️ ...AND SO DOES THE SPHERE. SurfParam turns a sphere's X AWAY
            # from the ref it is given (the seam behind the face), and the
            # ref here was the built face's own X: the frame came out half a
            # turn round the pole, every pcurve laid on a sphere neighbour
            # sat on the far side of the sphere, pi off in u, and the
            # neighbour's wire no longer closed (BadOrientationOfSubshape).
            # All 219 refusals against a sphere in test9/12/13/14 were this:
            # test13's r2 rods went in only at the second try, a 10-edge
            # polyline against their round ends, and a free-form fillet of
            # test14 refitted to its edges was refused at x -199.
            if prim.kind in (PLANE, SPHERE):
                ad = BRepAdaptor_Surface(f, True)
                if ad.GetType() != (GeomAbs_Plane if prim.kind == PLANE else GeomAbs_Sphere):
                    return "the neighbor isn't a plane" if prim.kind == PLANE else "the neighbor isn't a sphere"
                pos = (ad.Plane() if prim.kind == PLANE else ad.Sphere()).Position()
                o, dx, dy, dz = pos.Location(), pos.XDirection(), pos.YDirection(), pos.Direction()
                spn.C = np.array([o.X(), o.Y(), o.Z()])
                spn.X = np.array([dx.X(), dx.Y(), dx.Z()])
                spn.Y = np.array([dy.X(), dy.Y(), dy.Z()])
                spn.Z = np.array([dz.X(), dz.Y(), dz.Z()])
            curve, t0, t1 = edge_curve(e)
            c2d, _, dev = make_pcurve(spn, curve, t0, t1, True, None, None)
            if c2d is None:
                return "pcurve on the neighbor can't be computed"
            # ⚠️ THE NEIGHBOR'S u RUNS BETWEEN ITS SEAMS. make_pcurve unwraps
            # from the start point's principal angle and follows the curve:
            # a closed rim traversed at decreasing u lands on [-4.15, 2.13]
            # while the hole's face lives on [2.13, 8.41], and its wire gets
            # a 2*pi hole ("face:Invalid"). The pcurve is shifted by whole
            # periods to sit in the middle of the face's own domain.
            # ⚠️ A TORUS GOES ROUND IN v TOO, and v is unwrapped the same way,
            # from the principal angle in (-pi, pi]: a tube face lying across
            # v = pi (test8's r0.5 corner, v 2.996 to 3.288) got its new arc
            # at v -2.996, a whole turn off its other edges - the wire open,
            # BadOrientationOfSubshape, the region refused (36 refusals
            # against a torus in test8/12/14). The same shift, in v.
            if prim.kind in (AXIAL, SPHERE, TORUS):
                try:
                    bounds = _st(_BRepTools.BRepTools, "UVBounds")(f)
                    a_, b_ = c2d.FirstParameter(), c2d.LastParameter()
                    pa_, pb_ = c2d.Value(a_), c2d.Value(b_)
                    shift = [0.0, 0.0]
                    for ax in (0, 1) if prim.kind == TORUS else (0,):
                        w_lo, w_hi = bounds[2 * ax], bounds[2 * ax + 1]
                        wa, wb = (pa_.X(), pb_.X()) if ax == 0 else (pa_.Y(), pb_.Y())
                        k_ = round((0.5 * (w_lo + w_hi) - 0.5 * (wa + wb)) / (2.0 * math.pi))
                        # ⚠️ ...BUT A SLANTED SEAM HAS A STRIP ON BOTH SIDES. A face
                        # whose seam is a path of mesh edges (test17's boss rim, its
                        # seam 0.29 rad aslant) spans more than a period: a strip of
                        # it has two u's, and an edge there put by the middle of the
                        # domain took the far one - its wire went the long way round,
                        # a strip covered twice. There the edge's own ends say: the
                        # u the face's edges already have at its two vertices.
                        if w_hi - w_lo > 2.0 * math.pi + 1e-3:
                            k_v = _shift_to_vertices(f, e, wa, wb, ax)
                            if k_v is not None:
                                k_ = k_v
                        if k_ != 0 and w_hi - w_lo < 4.0 * math.pi:
                            shift[ax] = 2.0 * math.pi * k_
                    if shift[0] != 0.0 or shift[1] != 0.0:
                        c2d.Translate(gp_Vec2d(shift[0], shift[1]))
                except Exception:
                    pass
            tol = max(float(bt_Tolerance(e)), 1.2 * dev + 1e-7)
            if tol > self.max_edge_tol:
                return f"pcurve on the neighbor: deviation {dev:.1e} beyond the ceiling"
            BRep_Builder().UpdateEdge(e, c2d, f, tol)
        except Exception as ex:
            return f"pcurve on the neighbor: {type(ex).__name__}: {ex}"
        return ""

    def _pole_axis_of_face(self, f):
        ad = BRepAdaptor_Surface(f, True)
        try:
            if ad.GetType() == GeomAbs_Sphere:
                d = ad.Sphere().Position().Direction()
                return np.array([d.X(), d.Y(), d.Z()])
        except Exception:
            pass
        return None

    def _frame_ref_of_face(self, f, prim):
        """Frame of the already-built surface: X from the face's Geom_Surface."""
        ad = BRepAdaptor_Surface(f, True)
        t = ad.GetType()
        try:
            if t == GeomAbs_Cylinder:
                pos = ad.Cylinder().Position()
            elif t == GeomAbs_Cone:
                pos = ad.Cone().Position()
            elif t == GeomAbs_Sphere:
                pos = ad.Sphere().Position()
            elif t == GeomAbs_Torus:
                pos = ad.Torus().Position()
            else:
                return None
            d = pos.XDirection()
            x = np.array([d.X(), d.Y(), d.Z()])
            # the primitive's axis might be opposite to the built surface's:
            # SurfParam derives Y = Z x X, so X and a consistent axis are
            # enough. The prim's axis is aligned to the face's.
            dz = pos.Direction()
            z = np.array([dz.X(), dz.Y(), dz.Z()])
            if prim.kind != SPHERE and prim.axis is not None and float(prim.axis @ z) < 0:
                prim.axis = -prim.axis
                if prim.kind == AXIAL:
                    prim.slope = -prim.slope
            return x
        except Exception:
            return None

    def _carry_registry(self, rs, new_shape, gone: Optional[List[int]] = None) -> None:
        """Analytic faces rebuilt by ReShape keep their primitive."""
        upd = {}
        if gone is not None:
            # only the faces the replacement touched can have been rebuilt
            keys = [self.registry.FindIndex(self.topo.faces[i]) for i in gone]
            items = [(k, self.analytic[k]) for k in keys if k in self.analytic]
        else:
            items = list(self.analytic.items())
        for k, prim in items:
            old = self.registry.FindKey(k)
            try:
                if rs.IsRecorded(old):
                    new = rs.Value(old)
                    if new is not None and not new.IsNull() and not new.IsSame(old):
                        upd[self.registry.Add(new)] = prim
            except Exception:
                pass
        self.analytic.update(upd)

