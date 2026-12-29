# 7. TOPOLOGY INDEX of the current shape
# =============================================================================


# ⚠️ Topo.update (incremental, ~40 times cheaper per conversion on a 77k-face
# part) is equivalent to the full rebuild UP TO THE NUMBERING: verified face
# by face and edge by edge on ~600 conversions. The numbering used to matter:
# on test2 a closed cone (R1.75-2.05) got its wire started on the closed
# circle and BRepCheck called it self-intersecting (see _build_wires). Fixed
# there; the suite comes out with the same faces and edges either way.
from refit import *  # noqa: F401,F403
INCREMENTAL_TOPO = True


class _LazyAreas(dict):
    """Topo.areas: a face's area is computed (BRepGProp) the first time it is
    read. ⚠️ Profiled on test15 (-j 22): computing ALL the areas at every
    Topo() was 400 s of CPU - every arcs worker rebuilds Topo on each pass,
    14 times the same B-spline integrations - and most areas are never
    read. Same value as before, only later."""

    __slots__ = ("faces",)

    def __init__(self, faces):
        super().__init__()
        self.faces = faces

    def __missing__(self, i):
        a = face_area(self.faces[i])
        self[i] = a
        return a


class Topo:
    """
    Faces, edges, vertices of the shape with integer indices stable as long
    as the shape doesn't change. Rebuilt (costs ~0.1 s on 5,000 faces)
    after every accepted replacement.
    """

    __slots__ = ("shape", "faces", "fmap", "nF", "verts", "norms", "areas", "cents", "nverts", "edges", "emap", "nE", "e_faces", "f_edges", "e_verts", "v_edges", "vmap", "nV", "vpos", "adj", "planar", "pverts", "_tol_v", "_cp_cache")

    def __init__(self, shape, prev: Optional["Topo"] = None, chord_pairs: Optional[dict] = None):
        self.shape = shape
        fmap = TopTools_IndexedMapOfShape()
        te_MapShapes(shape, TopAbs_FACE, fmap)
        self.fmap = fmap
        self.nF = _size(fmap)
        self.faces = [td_Face(fmap.FindKey(i)) for i in range(1, self.nF + 1)]

        vmap = TopTools_IndexedMapOfShape()
        te_MapShapes(shape, TopAbs_VERTEX, vmap)
        self.vmap = vmap
        self.nV = _size(vmap)
        self.vpos = np.array([vpos(vmap.FindKey(j)) for j in range(1, self.nV + 1)], dtype=float).reshape(-1, 3)

        self.verts, self.cents, self.norms, self.nverts, self.planar = {}, {}, {}, {}, {}
        self.areas = _LazyAreas(self.faces)
        self.pverts = {}
        self._tol_v = None
        # (chord_pairs: those of another Topo of this very shape - the
        # vertices are numbered alike, see run_phase)
        self._cp_cache: Dict[int, List[Tuple[int, int]]] = dict(chord_pairs) if chord_pairs else {}
        fresh: Dict[int, list] = {}
        for i, f in enumerate(self.faces):
            # ⚠️ faces untouched by the last replacement are the same
            # (IsSame): their data is copied from the previous index
            if prev is not None:
                k = prev.fmap.FindIndex(f) - 1
                if k >= 0 and prev.faces[k].Orientation() == f.Orientation():
                    self.verts[i] = prev.verts[k]
                    self.pverts[i] = prev.pverts[k]
                    self.nverts[i] = prev.nverts[k]
                    self.cents[i] = prev.cents[k]
                    if k in prev.areas:
                        self.areas[i] = prev.areas[k]
                    self.planar[i] = prev.planar[k]
                    self.norms[i] = prev.norms[k]
                    continue
            m = TopTools_IndexedMapOfShape()
            te_MapShapes(f, TopAbs_VERTEX, m)
            idx = [vmap.FindIndex(m.FindKey(k)) - 1 for k in range(1, _size(m) + 1)]
            idx = [j for j in idx if j >= 0]
            V = self.vpos[idx] if idx else np.zeros((0, 3))
            self.verts[i] = self.pverts[i] = V
            self.nverts[i] = len(idx)
            self.cents[i] = V.mean(axis=0) if len(V) else np.zeros(3)
            self.areas.pop(i, None)
            n = face_plane_normal(f)
            self.planar[i] = n is not None
            self.norms[i] = n if n is not None else np.zeros(3)
            fresh[i] = idx

        ef, _, e_faces = face_edges_map(shape)
        self.emap = ef
        self.nE = _size(ef)
        # ⚠️ the map returns every edge with the orientation of the FIRST
        # use encountered: here they're normalized to FORWARD, so "fwd"
        # always means "from FirstVertex to LastVertex" and Reversed() does
        # what it says.
        self.edges = [td_Edge(ef.FindKey(k).Oriented(TopAbs_FORWARD)) for k in range(1, self.nE + 1)]
        self.e_faces = [sorted(fs) for fs in e_faces]
        self.f_edges = [[] for _ in range(self.nF)]
        for k, fs in enumerate(self.e_faces):
            for i in fs:
                self.f_edges[i].append(k)
        self.e_verts = []
        self.v_edges: Dict[int, List[int]] = defaultdict(list)
        for k, e in enumerate(self.edges):
            a = vmap.FindIndex(te_FirstVertex(e)) - 1
            b = vmap.FindIndex(te_LastVertex(e)) - 1
            self.e_verts.append((a, b))
            self.v_edges[a].append(k)
            if b != a:
                self.v_edges[b].append(k)
        self.adj = [set() for _ in range(self.nF)]
        for fs in self.e_faces:
            for a in range(len(fs)):
                for b in range(a + 1, len(fs)):
                    self.adj[fs[a]].add(fs[b])
                    self.adj[fs[b]].add(fs[a])
        for i, idx in fresh.items():
            self.verts[i] = self._chord_verts(i, idx)

    def _onward(self, a: int, v: int):
        """The mesh's polyline at the chord's end a, coming from v: the
        edge of a that goes on straightest, as (turning angle in radians,
        unit direction), or None."""
        # (sqrt(x.dot(x)): what np.linalg.norm does with a vector, the same
        # bits without its checks - 350,000 calls on test16's Topo)
        pa = self.vpos[a]
        d = pa - self.vpos[v]
        n = math.sqrt(float(d.dot(d)))
        if n <= 0.0:
            return None
        d /= n
        best = None
        for k in self.v_edges.get(a, ()):
            x, y = self.e_verts[k]
            w = y if x == a else x
            if w == v:
                continue
            e = self.vpos[w] - pa
            m = math.sqrt(float(e.dot(e)))
            if m <= 0.0:
                continue
            e = e / m
            ang = math.acos(max(-1.0, min(1.0, float(e @ d))))
            if best is None or ang < best[0]:
                best = (ang, e)
        return best

    def _chord_pairs(self, v: int) -> List[Tuple[int, int]]:
        """The pairs of v's mesh neighbours (a, b) whose straight line v lies
        on, strictly between them, within a float rounding - in the order
        _chord_verts tries them; computed once per vertex (it was once per
        facet, a numpy cross product per pair: 26 of the 240 s of a 15,000-
        triangle section of test14; once per vertex it is 4-6 times faster).
        The cache goes with every change of the mesh (update, _add_edge...)."""
        cache = self._cp_cache
        out = cache.get(v)
        if out is not None:
            return out
        out = []
        pv = self.vpos[v]
        ends = [y if x == v else x for x, y in (self.e_verts[k] for k in self.v_edges.get(v, ()))]
        ends = [a for a in dict.fromkeys(ends) if a != v]
        # (the very same numpy operations as before, to the last bit: a
        # vertex on a straight CAD edge sits at the float threshold, and the
        # same sums in another order moved test5's volume by 1e-3 mm3)
        # ⚠️ ...BUT NOT THE SAME CALLS. np.cross and np.stack on three
        # numbers were 13 s of test18's 17 s of Topo (call overhead): the
        # cross product is written out as numpy's own cross does it (each
        # product rounded, then the difference: no fused multiply-add in
        # Python either), its norm is linalg.norm's own sqrt(x.dot(x)), the
        # largest coordinate a max of the same nine numbers - the same bits.
        av = [abs(x) for x in pv.tolist()]
        for qa in range(len(ends)):
            for qb in range(qa + 1, len(ends)):
                a, b = ends[qa], ends[qb]
                pa, pb = self.vpos[a], self.vpos[b]
                ab = pa - pb
                L2 = float(ab @ ab)
                if L2 <= 0.0:
                    continue
                w = pv - pb
                t = float(w @ ab) / L2
                if not 0.0 < t < 1.0:
                    continue
                w0, w1, w2 = w.tolist()
                b0, b1, b2 = ab.tolist()
                c = np.array((w1 * b2 - w2 * b1, w2 * b0 - w0 * b2, w0 * b1 - w1 * b0))
                m = max(max(abs(x) for x in pa.tolist()), max(abs(x) for x in pb.tolist()), max(av))
                if math.sqrt(float(c.dot(c))) > 4.0 * coord_eps(m) * math.sqrt(L2):
                    continue
                out.append((a, b))
        cache[v] = out
        return out

    def _chord_verts(self, i: int, idx: List[int]) -> np.ndarray:
        """
        The vertices a facet is CHECKED and FITTED with (verts): its own,
        except the ones that only sit on a chord of the mesh. pverts keeps
        the facet as it is.

        ⚠️ A T-VERTEX IS NOT A SAMPLE OF THE SURFACE. Where two faces of the
        CAD meet, some exporters tessellate the shared edge twice (each
        face its own steps) and make the mesh conform by dropping one
        side's points onto the other side's chords: test16's handle, a r4
        round along its edge, has every one of its 55 mm strips ending on
        such a point, 0.005-0.012 mm inside the round (the 9-degree chord's
        sag) - a facet with a vertex there looked off its own cylinder by
        six times the tolerance, and the seeds' least squares, on points
        alternating between the round and its chords, found r 3.5 for r 4:
        the round came out as 13 planes and 2 wrong cylinders. Such a
        vertex is on the straight line from one of the facet's sides to
        the next vertex of the mesh, within a float rounding (504 of them on
        test16, all within half a float step, then a gap): here it is
        replaced by that next vertex - the chord's far end, a true sample
        of the edge; where the facet only touches the chord at that vertex
        (the strips' other ends, on the round's border with the blend at
        the handle's root), by the chord's two ends. A vertex on the line
        between two of the facet's own vertices is left out (nothing in it
        the other two don't say). Only planar facets: a surface face's
        vertices are its own.
        ⚠️ THE FACET'S SHAPE IS STILL ITS OWN. The side midpoints the growth
        measures the sag on (face_tol, sag_points) run along the chords -
        on test16's strips that is what lets the round grow (with the
        facet's own polygon, 1,256 faces instead of 813) - but the regions'
        last check (region_sag) measures a free-form patch on the facets as
        they are: on the chords test15's thread patch, 5,700 facets, sagged
        6.3e-3 its facets don't have and was refused (545 faces -> 809).
        """
        V = self.vpos[idx] if idx else np.zeros((0, 3))
        if len(idx) < 3 or not self.planar.get(i, False):
            return V
        nb: Dict[int, List[int]] = defaultdict(list)
        for k in self.f_edges[i]:
            a, b = self.e_verts[k]
            if a != b:
                nb[a].append(b)
                nb[b].append(a)
        own = set(idx)
        # (the tolerance the phases will use, as run_phase sets it)
        if self._tol_v is None:
            self._tol_v = auto_tol(float(np.linalg.norm(self.vpos.max(axis=0) - self.vpos.min(axis=0)))) if len(self.vpos) else 2e-4
        tol_v = self._tol_v
        rows: List[np.ndarray] = []
        changed = False
        for v in idx:
            pv = self.vpos[v]
            # (the pair along one of the facet's own sides first, else the
            # first pair in line; which pairs are in line is the vertex's
            # own business, worked out once - a vertex has six facets or so)
            nbv = nb.get(v, ())
            hit = None
            for a, b in self._chord_pairs(v):
                if a in nbv or b in nbv:
                    hit = (a, b)
                    break
                if hit is None:
                    hit = (a, b)
            # ⚠️ ONLY ON A CHORD OF A CURVE: on a straight edge of the CAD
            # (a plane's side, a cylinder's generator) the vertex is ON the
            # surface like the others, and leaving it out only moved the
            # fits - test11's 45-degree chamfer came out at 44.5. The edge's
            # polyline has to bend at both ends of the chord as an arc's does
            # (the same way, by alike angles, no wider than 30 degrees: a
            # plane's corner bends any way at all) - and by enough: on a
            # chord of an arc that turns phi at its ends the vertex is off
            # the arc by about L*phi/8 * 4t(1-t) (t its place along the
            # chord); within the tolerance it is as good a sample as the
            # others, and replacing it only moved the fits again (test4: a
            # B-spline corner in 20 little cylinders, 49 faces -> 87).
            if hit is not None:
                pa, pb = self.vpos[hit[0]], self.vpos[hit[1]]
                d_, w_ = pa - pb, pv - pb
                L = math.sqrt(float(d_.dot(d_)))
                t = math.sqrt(float(w_.dot(w_))) / max(L, 1e-30)
                oa, ob = self._onward(hit[0], v), self._onward(hit[1], v)
                arc = oa is not None and ob is not None
                if arc:
                    u = (pa - pb) / max(L, 1e-30)
                    lo, hi = sorted((oa[0], ob[0]))
                    arc = math.radians(0.5) < lo and hi < math.radians(30.0) and hi < 3.0 * lo and float(np.cross(u, oa[1]) @ np.cross(-ob[1], u)) > 0.0
                if not arc or 0.25 * L * (oa[0] + ob[0]) * t * (1.0 - t) <= tol_v:
                    hit = None
            if hit is None:
                rows.append(pv)
                continue
            changed = True
            a, b = hit
            if b in nb.get(v, ()) or a in nb.get(v, ()):
                far = a if b in nb.get(v, ()) else b
                if far not in own:
                    rows.append(self.vpos[far])
                # (on the line between two of its own vertices: nothing to add)
                continue
            # the facet touches the chord at this vertex only: its two ends
            prev = rows[-1] if rows else self.vpos[idx[-1]]
            pa, pb = self.vpos[a], self.vpos[b]
            if float(np.linalg.norm(pb - prev)) < float(np.linalg.norm(pa - prev)):
                pa, pb = pb, pa
            rows.extend((pa, pb))
        if not changed or len(rows) < 3:
            return V
        return np.array(rows)

    # ⚠️ INCREMENTAL UPDATE. The rebuild above walks the WHOLE shape: on a
    # 108k-triangle part (77k faces after phase A) it's 3.5 s, and phase C
    # does it after every accepted region - 2,400 of them, over two hours
    # of pure bookkeeping for replacements that each touch a few dozen
    # faces. A replacement only removes faces (the region's, the rebuilt
    # neighbors') and adds their replacements: here only those are touched.
    # Removal works like the OCC indexed maps' RemoveFromIndex - the LAST
    # element moves into the freed slot - so fmap/emap/vmap stay aligned
    # with the lists, and every other index stays put.
    def update(self, shape, gone: List[int], born: List) -> bool:
        """
        In place: `gone` = indices of the faces no longer in the shape
        (removed or rebuilt), `born` = the faces that took their place, as
        they sit in the new shape. False if a new face is already there
        (the replacement wasn't what the caller described): the Topo is
        then unusable and must be rebuilt. The equivalence with a full
        rebuild was checked face by face, edge by edge, on ~600 conversions
        of five parts.
        """
        self._cp_cache = {}  # (the chord pairs are the mesh's as it was: see _chord_pairs)
        gs = set(gone)
        cand_e = sorted({k for i in gone for k in self.f_edges[i]})
        for k in cand_e:
            self.e_faces[k] = [f for f in self.e_faces[k] if f not in gs]
        for i in gone:
            for j in self.adj[i]:
                if j not in gs:
                    self.adj[j].discard(i)
        for i in sorted(gs, reverse=True):
            self._drop_face(i)
        # new faces, their new edges, their new vertices
        new_idx = []
        for f in born:
            if self.fmap.FindIndex(f) > 0:
                return False
            i = self.fmap.Add(f) - 1
            self.faces.append(td_Face(f))
            self.f_edges.append([])
            self.adj.append(set())
            self.nF += 1
            ks = set()
            ex = TopExp_Explorer(f, TopAbs_EDGE)
            while ex.More():
                e = ex.Current()
                k = self.emap.FindIndex(e) - 1
                if k < 0:
                    k = self._add_edge(e)
                ks.add(k)
                ex.Next()
            self.f_edges[i] = sorted(ks)
            for k in ks:
                self.e_faces[k] = sorted(self.e_faces[k] + [i])
            new_idx.append(i)
        # edges nobody uses any more, then vertices nobody uses any more
        dead_e = [k for k in cand_e if not self.e_faces[k]]
        dead_v = set()
        for k in dead_e:
            for v in set(self.e_verts[k]):
                self.v_edges[v] = [x for x in self.v_edges.get(v, []) if x != k]
                if not self.v_edges[v]:
                    dead_v.add(v)
        for k in sorted(dead_e, reverse=True):
            self._drop_edge(k)
        for v in sorted(dead_v, reverse=True):
            self._drop_vertex(v)
        for i in new_idx:
            f = self.faces[i]
            m = TopTools_IndexedMapOfShape()
            te_MapShapes(f, TopAbs_VERTEX, m)
            idx = [j for j in (self.vmap.FindIndex(m.FindKey(q)) - 1 for q in range(1, _size(m) + 1)) if j >= 0]
            V = self.vpos[idx] if idx else np.zeros((0, 3))
            self.pverts[i] = V
            self.nverts[i] = len(idx)
            self.cents[i] = V.mean(axis=0) if len(V) else np.zeros(3)
            self.areas.pop(i, None)
            n = face_plane_normal(f)
            self.planar[i] = n is not None
            self.norms[i] = n if n is not None else np.zeros(3)
            self.verts[i] = self._chord_verts(i, idx)
            for k in self.f_edges[i]:
                for j in self.e_faces[k]:
                    if j != i:
                        self.adj[i].add(j)
                        self.adj[j].add(i)
        self.shape = shape
        return True

    def _add_edge(self, e) -> int:
        self._cp_cache = {}  # (the chord pairs are the mesh's as it was: see _chord_pairs)
        e = td_Edge(e.Oriented(TopAbs_FORWARD))
        k = self.emap.Add(e) - 1
        self.edges.append(e)
        self.e_faces.append([])
        self.nE += 1
        ab = []
        for v in (te_FirstVertex(e), te_LastVertex(e)):
            j = self.vmap.FindIndex(v) - 1
            if j < 0:
                j = self.vmap.Add(v) - 1
                self.vpos = np.vstack([self.vpos, vpos(v)[None]])
                self.nV += 1
            ab.append(j)
        a, b = ab
        self.e_verts.append((a, b))
        self.v_edges[a].append(k)
        if b != a:
            self.v_edges[b].append(k)
        return k

    def _drop_face(self, i: int) -> None:
        """Face i, already unreferenced, leaves; the last one takes its index."""
        self._cp_cache = {}  # (the chord pairs are the mesh's as it was: see _chord_pairs)
        last = self.nF - 1
        if i != last:
            self.faces[i] = self.faces[last]
            for d in (self.verts, self.pverts, self.cents, self.norms, self.nverts, self.planar):
                d[i] = d[last]
            if last in self.areas:
                self.areas[i] = self.areas[last]
            else:
                self.areas.pop(i, None)
            for k in self.f_edges[last]:
                self.e_faces[k] = sorted(i if x == last else x for x in self.e_faces[k])
            self.f_edges[i] = self.f_edges[last]
            for j in self.adj[last]:
                self.adj[j].discard(last)
                self.adj[j].add(i)
            self.adj[i] = self.adj[last]
        for d in (self.verts, self.pverts, self.cents, self.norms, self.areas, self.nverts, self.planar):
            d.pop(last, None)
        self.fmap.RemoveFromIndex(i + 1)
        self.faces.pop()
        self.f_edges.pop()
        self.adj.pop()
        self.nF -= 1

    def _drop_edge(self, k: int) -> None:
        """Edge k, already unreferenced, leaves; the last one takes its index."""
        self._cp_cache = {}  # (the chord pairs are the mesh's as it was: see _chord_pairs)
        last = self.nE - 1
        if k != last:
            self.edges[k] = self.edges[last]
            self.e_faces[k] = self.e_faces[last]
            self.e_verts[k] = self.e_verts[last]
            for i in self.e_faces[last]:
                self.f_edges[i] = sorted(k if x == last else x for x in self.f_edges[i])
            for v in set(self.e_verts[last]):
                self.v_edges[v] = sorted(k if x == last else x for x in self.v_edges.get(v, []))
        self.emap.RemoveFromIndex(k + 1)
        self.edges.pop()
        self.e_faces.pop()
        self.e_verts.pop()
        self.nE -= 1

    def _drop_vertex(self, j: int) -> None:
        """Vertex j, already unused, leaves; the last one takes its index."""
        self._cp_cache = {}  # (the chord pairs are the mesh's as it was: see _chord_pairs)
        last = self.nV - 1
        moved = self.v_edges.pop(last, [])
        self.v_edges.pop(j, None)
        if j != last:
            self.vpos[j] = self.vpos[last]
            for k in moved:
                a, b = self.e_verts[k]
                self.e_verts[k] = (j if a == last else a, j if b == last else b)
            if moved:
                self.v_edges[j] = moved
        self.vmap.RemoveFromIndex(j + 1)
        self.vpos = self.vpos[:-1]
        self.nV -= 1

    def face_index(self, face) -> int:
        return self.fmap.FindIndex(face) - 1

    def edge_index(self, edge) -> int:
        return self.emap.FindIndex(edge) - 1

    def vertex_index(self, v) -> int:
        return self.vmap.FindIndex(v) - 1


def plane_prim_of_face(topo: Topo, i: int) -> Optional["Prim"]:
    if not topo.planar[i]:
        return None
    return Prim(PLANE, face_plane_point(topo.faces[i]), topo.norms[i].copy())

