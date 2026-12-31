"""
contours.py - the CAD's edges read from the mesh alone.

An STL still in the order its exporter wrote it (Autodesk's and the like) tells its faces by that order:
stl_order.py reads them, 95-100% of the CAD's whole. For any other mesh, what follows.

Every interior edge of the mesh is scored from the tessellation itself - no surface is fitted:
  strong  a crease (over 20 degrees), a jump in facet size (4x, turning half a degree at least),
          a flat patch much wider than what is across the edge (a plane beside a round's strip:
          3x for 4+ triangles, 4x for 3, 5x and 1 degree for a quad), two flat patches turning 2
          degrees where the strips beside don't turn alike (two planes - not a cylinder's quads);
  weak    a change of tessellation pattern (long facets meeting at an angle, long against round,
          a size change, over 10 degrees where neither side's next strip turns alike);
  hint    a weak edge, or a strip turning less for its width than the next one across it (one in
          five is a CAD edge: only where a loose end may go on).
  flat    under 0.05 degrees, or coplanar to float32: never a contour.
A strong contour that stops in the middle goes on along hint edges (over one short unmarked one at
most) to the next contour; then the weak ones join, an edge where nothing changes (under 3 degrees,
alike triangles on both sides: Mesh.tess) is dropped, and the network is pruned of its loose ends
(creases stay). The triangles between the kept edges are grouped into faces; a face of one or two
triangles and under a quarter of its neighbour's area joins the neighbour it shares the flattest
side with. Last, faces next to each other that are one plane, one cylinder or cone, or one torus or sphere, together
(every vertex within 5 microns of the surface fitted to both) become one: the exporter's vertices lie
on the CAD's surfaces, whatever its slivers between them do. And the other way round: a face no plane,
cylinder or cone fits is split where one grown from its triangles stops, if every part then fits one
(a cylinder and the narrow plane tangent to it, two tangent cylinders), or fits and the rest is
free-form with the triangles changing across the border (a narrow round at a B-spline wall's corner;
cylinders and cones refined by least squares on the vertices); or where single mesh edges from
border to border, the triangles changing across, cut off a piece that fits one; tori and spheres join
again about the faces the splits changed. Then the border rows go to the neighbour whose surface holds
them, a strip of facets on its neighbours' surfaces goes to them, needles and crumbs join a neighbour,
and two free-form faces parted along a staircase across the triangles become one; a single triangle
poking out of a regular border goes across. What is left are the mesh's
contours: the lines where the exporter's tessellation says one CAD face ends and another begins - also
between tangent faces, where no angle shows it.
Measured (08/12/2026, against the true CAD aligned by ICP), CAD faces whole by area / CAD edges' length caught /
false contours: test4 97/98%/4 mm, test0 99/98%/6 mm, test10 98/99%/2 mm, test13 97/87%/61 mm, test12 91/88%/0.68 m,
test14 91/90%/2.8 m (the version before 18/11/2026: 28-35% whole, 47-92% caught, 6.4 and 19.8 m false on 12 and 14).
Every threshold was tried on all six: what helped four and hurt test12/14 was left out.

  python -m refit.contours MESH.stl                       the network and its faces
  python -m refit.contours MESH.stl --cad ORIG.step       measured against the true CAD (aligned by
                                                          ICP): edges caught / false, faces whole /
                                                          split / merged with another
  python -m refit.contours MESH.stl --step OUT.step       does a conversion's every edge lie on a mesh
                                                          contour? An edge off them is a face boundary
                                                          in the wrong place (a row of facets given to
                                                          the neighbour: test17's arches, 13/11); a
                                                          strong contour no edge covers is a face
                                                          across a crease. Worst ones listed with
                                                          where they are and the faces they part.
  python -m refit.contours MESH.stl --step OUT.step --hints H.json
                                                          the faces found here whole that the
                                                          conversion cut into pieces, as refit's
                                                          hints (refit.py --hints H.json; all three
                                                          steps: tools/refit_contours.py)
  --png FILE [--at X,Y,Z] [--dir DX,DY,DZ] [--span MM]    picture: the contours red (strong thick,
                                                          weak thin), and with --step the output's
                                                          faces by kind (plane grey, cylinder blue,
                                                          cone orange, sphere violet, torus red,
                                                          B-spline green), its edges black
  --near X,Y,Z,R                                          reports restricted to a ball
  --on MM                                                 how close an edge must lie to a contour to
                                                          be on it (default 5 x refit's automatic
                                                          tolerance for the mesh's size)
  --save FILE.npy                                         per triangle: centroid x, y, z, face label
  --json FILE                                             everything measured, for scripts
  (the second positional argument, if a .step, is --cad: the old usage)

As a module:
  from refit import contours as C
  c = C.Contours.from_file("part.stl")      # or C.Contours(topo, "part.stl") on a refit.Topo of it
  c.labels                                  # face label per triangle (c.by_order: told by the file's order)
  c.polylines()                             # the contours as chains of mesh vertices
  c.faces()                                 # per face: triangles, area, flat or curved
  c.follow(shape)                           # a B-Rep's edges against the contours
  c.hints(shape)                            # refit's hints where the B-Rep cut a face found here
"""
import sys, os, math, json, argparse
import numpy as np
from collections import defaultdict, Counter

_TOOLS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "tools")
if _TOOLS not in sys.path:
    sys.path.insert(0, _TOOLS)
import refit as R


# --- the scores ---------------------------------------------------------------------------------

SHARP = 20.0                    # degrees: an edge turning this much is a contour by itself
FLAT = 0.05                     # degrees: under this two triangles are one plane - never a contour
DSIZE, DSIZE_ANG = 2.0, 0.5     # triangles 2^DSIZE times bigger across the edge, turning by DSIZE_ANG degrees at least
STEP_K, STEP_MIN = 0.7, 0.1     # an edge turning, for its width, less than STEP_K x the next edge across the strip (itself STEP_MIN degrees at least)
PAR, PAR_LEN = 0.94, 0.5        # the edge across the strip: within 20 degrees of this one, and no shorter than half of it (or longer than twice)
TESS_WEAK, TESS_WEAK_ANG = 5.0, 1.0 # weak too: the triangles change this much across (Mesh.tess), turning degrees least
CREASE_ALIKE = 0.45             # a weak crease (over 10 degrees): neither side's next edge across turns within 45% of as much
WIDE = 3.0                      # one side's flat patch (4+ triangles) this many times wider than the other's, from the edge
WIDE3 = 4.0                     # ... for a patch of just 3 triangles (3: a strip of test13's hole parted it, 76% -> 90% whole)
PLANE2_RATIO, PLANE2_ANG = 5.0, 1.0  # ... of 2 triangles (a quad): this much wider, and turning this many degrees
PLANE2_FAR, PLANE2_FAR_ANG = 50.0, 0.3  # ... or this much wider, turning this many
FF_ANG, FF_ALIKE = 2.0, 0.6     # two flat patches turning this much, neither side's next edge across within 60% of it
FF_OFF = 4.0                    # ... or their vertices off any one cylinder or cone by this x FIT_TOL
GAP_EDGES, GAP_TURN = 1, 0.5    # a loose end goes on over this many unmarked mesh edges at most, each within 60 degrees of the last
                                # (2: 0.7 m more false contours on the six measured, nothing more caught; 0: test13's rounds lost)
GAP_COST = 4.0                  # an unmarked edge costs this many times a weak one of its length
GAP_LEN = 2.0                   # ... and is no longer than this many times the edge whose end goes on
SAME_TESS, SAME_ANG = 0.2, 3.0  # an edge whose triangles change less than this (Mesh.tess), turning less, is never kept
ABSORB_TRIS, ABSORB_FRAC = 3, 0.25  # a face of fewer triangles joins its neighbour - if this much smaller than it
FIT_TOL = 5e-3                  # mm: two faces next to each other are one surface if all their vertices are this close to it
PLANE_NANG = 0.1                # ... a plane: and each face's mean normal within this many degrees of the plane's
AXIAL_TRIS = 4                  # ... a cylinder or cone: and each face of this many triangles at least
ROUND_PASSES = 4               # merge_fitted(): tori and spheres again while faces join, this many times at most
GROW_ANG, GROW_OFF = 10.0, 0.05  # grow_axial(): a neighbour's triangles turn from the surface by this many degrees at
                                #   most - all but this share of its area
SMALL_TOL, SMALL_FOLD, SMALL_VERTS = 1e-3, 5.0, 8   # ... small faces together on one cylinder or cone: mm, degrees, vertices
SCAN_VERTS = 400                # _axial_fit(): the cone's axis scanned (the normals can't tell it) on this many vertices at most
SPLIT_TOL = 1.5e-3              # mm: a face no one surface fits is split if each part fits one this closely
SPLIT_TRIS, SPLIT_SEEDS = 4, 24  # ... a face of this many triangles at least; surfaces grown from this many of its triangles
CHORD_TESS, CHORD_NEAR, CHORD_TRIS = 3.0, 2.0, 4  # split_chords: tess across a chord; its ends not this x its length apart
                                # along the border; the piece cut off of this many triangles at least
SPLIT_TRY = 1                   # ... grown parts tried, biggest first (2: 19 faces more whole, 85 mm more false; 4: 25, 192 mm)
FREE_TESS, FREE_TOL = 1.0, 1e-3  # ... or, the rest fitting nothing (free-form), the part this closely - and the triangles changing
                                # across its border (Mesh.tess, mean by length) this much at least
TAKE_TESS = 0.5                 # grow_axial(): a free-form neighbour's part on the surface joins it if the triangles change
                                #   this much across (test13's rolling-ball blends on their cylinders: 0.4-0.7)
TAKE_ANG = 5.0                  # ... or if the rest of the neighbour turns away this many degrees across
TAKE_GROW, TAKE_EXACT, TAKE_TURN = 2.0, 1e-4, 4.0  # ... a part this many times the face's triangles: the union within
                                #   TAKE_EXACT (mm), unless the rest turns away TAKE_TURN degrees at least
SPLIT_TRIVIAL, SPLIT_NEAR = 6, 2.0  # ... not if every part has this many vertices or fewer (two strips: three rulings, a
                                # cylinder through any) and the whole face is on one cylinder or cone within this x FIT_TOL
FAR_PATCH_ALIKE = 0.05          # Mesh._far_patch: the edge across a polygon's side turns, and the sides are, this alike
CHORD_RULINGS, CHORD_RULE_DEG = 5, 0.5  # _chord_axial: its corners on this many rulings at least (degrees apart)
SETTLE_CORE, SETTLE_OFF, SETTLE_PASSES, SETTLE_KEEP = 4, 2.0, 4, 0.8  # settle_borders: core triangles, off its own
                                # surface (x tol), rows moved at most, share of the area a surface on all the face holds
SETTLE_NEAR, SETTLE_FLOOR = 10.0, 1e-4  # ... or this many times nearer the neighbour's surface than its own, if off
                                # its own by this much (mm): a tangent border
SETTLE_ON, SETTLE_ON_FLOOR = 10.0, 1e-5  # ... and on the neighbour's surface as its own face is: within this many times
                                # that face's fit, or this much (mm)
STRIP_TURN = 90                 # ... a strip of facets: as its neighbour's facets turn, this percentile
SETTLE_WORST = 0.5              # ... a needle only if off its own by this share of its own face's fit at least
NEEDLE_TRIS, NEEDLE_EL = 2, 300.0  # ... a face of this many triangles this elongated (longest side / width) is a needle
ISLAND_SHARE = 0.9              # ... that goes to the face holding this share of its border, or to the one whose surface
                                #   holds it if wider than tol (test14's true faces of one triangle: elongation 100-120)
CRUMB_ANALYTIC = 0.34          # ... unless more than this share of its sides borders an analytic face
COPY_AREA, COPY_SPREAD = 0.02, 0.03  # merge_copies(): two free-form faces as large as one elsewhere, as spread (inertia)
COPY_TOL, COPY_IN = 1e-2, 0.95  # ... and moved onto it, this share of either's vertices within this of the other's triangles
COPY_SMALL = 0.25               # ... by mirror images too, a face on a surface of its own this much of the union at most
UNION_TOL, UNION_IN = 2e-2, 0.9  # spline_unions(): a face is the moved union's if this share of its area lies this close (mm)
CRUMB_OWN = 4                   # ... nor if it fits a plane, cylinder or cone itself, of this many triangles
CRUMB_SAME, CRUMB_SIZE = 1.1, 1.5  # ... unless it turns from the free-form face by this x the face's own turns beside it,
                                #   its triangles as large within this ratio (then it is a piece of the face's facets)
CRUMB_TRIS = 8                  # absorb_crumbs(): a face of fewer triangles joins its free-form neighbour
ENCLOSED_SHARE, ENCLOSED_AREA, ENCLOSED_ANG = 0.5, 1e-2, 1.0  # absorb_enclosed(): a face with this share of its border on
                                #   one face, this fraction of its area at most, turning less (degrees, mean by length)
ENCLOSED_FREE, ENCLOSED_EXACT, ENCLOSED_TRIS = 0.1, 1e-3, 50  # ... or this fraction, if on no surface within this
                                #   (mm) and of this many triangles at most
BAND_TRIS, BAND_HOST, BAND_EXACT, BAND_SLIVER = 20, 50, 1e-4, 0.05  # absorb_bands(): faces of fewer triangles, joined
                                #   with each other across any edge, go to a neighbour of this many triangles at least
                                #   whose own surface holds all their vertices within this (mm) - if they aren't flat,
                                #   or are slivers no higher than this fraction of the neighbour's median side
STAIR_TURN, STAIR_SHARE = 20.0, 0.3  # merge_stairs(): border vertices turning this many degrees, each the other way
                                #   from the next, on this share of the border (0.2: test12 -1 face whole; 0.15: test14
                                #   -0.3% area whole)
TOOTH_SPIKE, TOOTH_REG, TOOTH_SLACK = 60.0, 20.0, 5.0  # smooth_teeth(): a border folding back this many degrees round
                                #   a tooth, turning at most TOOTH_REG beside it and within TOOTH_SLACK of that without it
TOOTH_CORNER, TOOTH_TANGENT, TOOTH_EDGE = (30.0, 120.0), 0.5, 5.0  # ... a corner tooth's kink (degrees), its bends to
                                #   its own face and the one it goes to (at most), to the third (at least)
ROUND_MIN = 6                   # split_fitted leak(): a seed's patch of this many triangles at least
LEAK_TRIS, LEAK_SEEDS, LEAK_RINGS = 300, 24, 4  # ... on a face of this many triangles, from this many seeds, rings around
LEAK_TRIS_MIN, LEAK_SHARE = 100, 0.3  # ... the torus or sphere this many triangles, its border inside the face this share at most
LEAK_SHARE_TESS = 0.7           # ... or this share if the triangles change along it (Mesh.tess, mean by length,
                                #   FREE_TESS at least)
CHORD_ON, CHORD_STEP = 0.5, 12.0  # grow_axial: a polygon's facets cut by another face (_chord_axial): share on, degrees
SPLIT_BIG, SPLIT_LOOSE_TESS = 100, 2.0  # ... a free-form rest's part within tol (not FREE_TOL) if this many triangles, the tess across x this
SPLIT_SEED_PER = 10             # ... and on a face of over this x SPLIT_SEEDS triangles, as many more seeds by area
SPLIT_PART = 0.05              # ... the grown part between this fraction of the face's area and 1 minus it
EXTRUDE_ANG, EXTRUDE_SHARE, EXTRUDE_AXIS, CARVE_MAX, CARVE_TRIS, CARVE_FACE, CARVE_APART, CARVE_RATIO, CARVE_FREE = 0.3, 0.8, 1.0, 12, 2, 2000, 0.02, 30.0, 0.5  # ... an extrusion (this share of the area's
                                #   normals this many degrees at most off one plane): its rest carved into this many parts at
                                #   most, each fitting its own surface swept along the same direction (degrees), but for
                                #   one free-form part of at most CARVE_FREE of the area
WALL_IN = 0.9                   # whole_walls(): the share of a new face's area that lies in the older one
BACK_TRIS, BACK_SHARE, BACK_BEND = 2, 0.7, 3.0  # give_back(): the sliver's triangles; the share of the two faces one
BACK_FRAC, BACK_THIN, BACK_HUG = 0.05, 0.2, 0.35  # ... before; its bend (degrees), area, width and border with the other
STEP_TRIS, STEP_THIN, STEP_FRAC = 4, 0.05, 0.02  # drop_steps(): the sliver's triangles, width and area ...
STEP_BEND, STEP_RUN = 8.0, 20.0  # ... its bend with the face it goes to, the other's border's turn past it (degrees)
POINT_CAP, POINT_RUN, POINT_TIP = 30.0, 20.0, 60.0  # pointed_ends(): the turn into the border a face ends at, its sides'
POINT_EDGES, POINT_TRIS, POINT_FRAC = 4, 8, 0.2  # ... own past it, the point's angle (degrees); its edges, triangles, area
WALL_END, WALL_OFF = 0.06, 0.015  # _wall_but_an_end(): the area left out at most, how far off what holds the rest (mm)
HINT_COVER = 0.95               # hints(): a conversion's face holding this share of ours leaves it alone
HINT_BITE, BITE_LEFT = 0.8, 0.985  # ... a free-form face one B-spline of the conversion's own holds between these shares of ...
BITE_FACE, BITE_TRIS = 50, 3    # ... the face's triangles at least, and those it lost at its border to the faces beside
BITE_HOST = 20.0                # ... but not to one this many times as large, that keeps them
ROUND_REDUNDANT = 0.75          # ... a same-kind round already covering this much needs no whole-round hint
HINT_FRAG, HINT_LOOSE = 15, 0.03  # ... a free-form / torus / sphere face only if cut into this many (mm: torus, sphere)
HINT_TRIS = 6
HINT_AXIAL = 3.0                # ... a cylinder or cone within this x FIT_TOL before a torus or sphere within HINT_LOOSE
HINT_EXACT = 1e-3               # ... less the conversion's cylinders, cones, tori its facets' vertices lie on within this (mm)
HINT_SPLINE = 1e-5              # ... a face in a B-spline of the conversion: a cylinder or cone its 7+ vertices lie on within this (mm)
HINT_ROUND, HINT_TURN = 1e-4, 45.0  # ... or that B-spline itself: a cylinder or cone within this (mm) but for its ends, turning this many degrees
ROUND_END, ROUND_OFF = 0.15, 0.02  # ... its ends: the area at most, how far off it (mm)
NECK, NECK_HUG = 0.1, 0.4       # strip_ends(): an end's border with its own face at most, with the cylinder's strip at least (shares)
NECK_BEND = 5.0                 # ... or whatever its border, bent this many times as much towards its own face as towards the strip
NECK_HOST = 50.0                # ... a strip this many times as large at most: not the wall it ends on
HINT_PART = 0.25                # ... those less than this share of a face with copies are its own triangles, not a piece
HINT_DEV = 2.0                  # refit's "max_dev": edge tolerance ceilings the hint's surface may stand off vertices and facets


class Mesh:
    """per-triangle and per-edge features of a refit.Topo (triangles only)"""

    def __init__(self, topo):
        self.topo = topo
        nF = topo.nF
        P = topo.vpos
        self.N = np.array([topo.norms[i] for i in range(nF)])
        # (the triangles' vertices by number, from their edges)
        tv = np.zeros((nF, 3), dtype=int)
        for i in range(nF):
            vs = []
            for k in topo.f_edges[i]:
                for v in topo.e_verts[k]:
                    if v not in vs:
                        vs.append(v)
            tv[i] = (vs + vs[:1] * 3)[:3]
        self.tv = tv
        V = P[tv]
        e = np.roll(V, -1, axis=1) - V
        L = np.linalg.norm(e, axis=2)
        area = 0.5 * np.linalg.norm(np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), axis=1)
        self.area = area
        self.cent = V.mean(axis=1)
        lmax = L.max(axis=1)
        self.lmax = lmax
        j = L.argmax(axis=1)
        self.size = np.median(L, axis=1)
        self.elong = lmax / np.maximum(2.0 * area / np.maximum(lmax, 1e-12), 1e-12)
        self.dir = e[np.arange(nF), j] / np.maximum(lmax, 1e-12)[:, None]
        self.E = [k for k, fs in enumerate(topo.e_faces) if len(fs) == 2]
        self.ef = np.array([topo.e_faces[k] for k in self.E]).reshape(-1, 2)
        self.ev = np.array([topo.e_verts[k] for k in self.E]).reshape(-1, 2)
        a, b = self.ef[:, 0], self.ef[:, 1]
        self.ang = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", self.N[a], self.N[b]), -1, 1)))
        self.dsize = np.abs(np.log2(np.maximum(self.size[a], 1e-300) / np.maximum(self.size[b], 1e-300)))
        self.cosd = np.abs(np.einsum("ij,ij->i", self.dir[a], self.dir[b]))
        # how much the triangles themselves change across the edge: size, elongation, smallest angle, and the way the
        # longest side points. Along one CAD face the exporter cuts alike triangles; between two, often not
        cosv = np.einsum("tij,tij->ti", e, -np.roll(e, 1, axis=1)) / np.maximum(L * np.roll(L, 1, axis=1), 1e-300)
        amin = np.arccos(np.clip(cosv, -1, 1)).min(axis=1)
        lel = np.log2(np.maximum(self.elong, 1.0))
        self.tess = (self.dsize + np.abs(lel[a] - lel[b]) + np.abs(amin[a] - amin[b]) / 0.5 + (1.0 - self.cosd))
        self.el_a, self.el_b = self.elong[a], self.elong[b]
        d = P[self.ev[:, 1]] - P[self.ev[:, 0]]
        self.len = np.linalg.norm(d, axis=1)
        self.edir = d / np.maximum(self.len, 1e-300)[:, None]

        # the vertex of each side's triangle that isn't on the edge
        def third(t):
            T = tv[t]
            on = (T == self.ev[:, :1]) | (T == self.ev[:, 1:2])
            return T[np.arange(len(t)), np.argmin(on, axis=1)]

        self.opp = np.column_stack([third(a), third(b)])
        # how wide each side's triangle is from the edge (its third vertex's distance from the edge's line)
        def height(o):
            w = P[o] - P[self.ev[:, 0]]
            return np.linalg.norm(w - np.einsum("ij,ij->i", w, self.edir)[:, None] * self.edir, axis=1)

        self.wid = np.column_stack([height(self.opp[:, 0]), height(self.opp[:, 1])])
        # the turning per unit of width: a strip's chord turns by its width over the radius, half at each side - so
        # inside a face this is the curvature across the edge whatever the strips' widths, and at a tangent edge less
        self.curv = self.ang / np.maximum(self.wid.sum(axis=1), 1e-300)
        # one plane: no angle to speak of, or neither far vertex off the other's plane by more than float32 can tell
        eps = 4.0 * float(np.spacing(np.float32(np.abs(P).max()))) if len(P) else 0.0
        ha = np.abs(np.einsum("ij,ij->i", P[self.opp[:, 1]] - P[self.ev[:, 0]], self.N[a]))
        hb = np.abs(np.einsum("ij,ij->i", P[self.opp[:, 0]] - P[self.ev[:, 0]], self.N[b]))
        self.flat = (self.ang < FLAT) | ((np.maximum(ha, hb) < eps) & (self.ang < SHARP))
        # vertices on the mesh's own border (an open or non-manifold edge): a contour may end there
        self.rim = np.zeros(topo.nV, dtype=bool)
        for k, fs in enumerate(topo.e_faces):
            if len(fs) != 2:
                self.rim[list(topo.e_verts[k])] = True
        self.t_edges = [[] for _ in range(nF)]
        for k in range(len(a)):
            self.t_edges[int(a[k])].append(k); self.t_edges[int(b[k])].append(k)
        self.by_verts = {(min(int(u), int(v)), max(int(u), int(v))): k for k, (u, v) in enumerate(self.ev)}
        (self.far_a, self.fcurv_a, fca), (self.far_b, self.fcurv_b, fcb) = self._far(0), self._far(1)
        self._patches()
        self._far_patch(fca, fcb)

    def _patches(self):
        """
        The flat patches (triangles in one plane, joined) and, per edge and side, how far that side's patch reaches from
        the edge's line: a plane's face is one patch, as wide as the face; a strip of a curved face is as wide as the
        strip - whatever the triangles each is cut into.
        """
        nF = self.topo.nF
        P = self.topo.vpos
        par = list(range(nF))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x

        for k in np.nonzero(self.flat)[0]:
            a, b = find(int(self.ef[k, 0])), find(int(self.ef[k, 1]))
            if a != b:
                par[a] = b
        self.patch = np.array([find(i) for i in range(nF)])
        cnt = np.bincount(self.patch, minlength=nF)
        self.pn = np.column_stack([cnt[self.patch[self.ef[:, 0]]], cnt[self.patch[self.ef[:, 1]]]])
        self.pwid = self.wid.copy()
        tris = defaultdict(list)
        for i in np.nonzero(cnt[self.patch] >= 2)[0]:
            tris[int(self.patch[i])].append(int(i))
        sides = defaultdict(list)
        for k in np.nonzero(~self.flat)[0]:
            for s_ in (0, 1):
                if self.pn[k, s_] >= 2:
                    sides[int(self.patch[self.ef[k, s_]])].append((int(k), s_))
        for p, es in sides.items():
            Q = P[np.unique(self.tv[tris[p]])]
            ks = np.array([k for k, _ in es]); ss = np.array([s_ for _, s_ in es])
            n = max(1, 2000000 // max(len(Q), 1))
            for c0 in range(0, len(ks), n):
                kk = ks[c0:c0 + n]
                w = Q[None, :, :] - P[self.ev[kk, 0]][:, None, :]
                t = np.einsum("enj,ej->en", w, self.edir[kk])
                self.pwid[kk, ss[c0:c0 + n]] = np.linalg.norm(w - t[:, :, None] * self.edir[kk][:, None, :], axis=2).max(axis=1)

    def _far(self, side):
        """
        The angle at the edge ACROSS the strip, per edge, from one of its two triangles: the triangle and a neighbour of
        it make a quadrilateral, whose side opposite the edge - the one most parallel to it - is where the surface turns
        next (a cylinder's next ruling, a grid's next line). -1 where there is none.
        """
        out = np.full(len(self.ef), -1.0)
        cur = np.zeros(len(self.ef))
        idx = np.full(len(self.ef), -1)
        ang, ev, ef, opp = self.ang, self.ev, self.ef, self.opp
        for k in range(len(ef)):
            t = int(ef[k, side])
            u, v = int(ev[k, 0]), int(ev[k, 1])
            best = PAR
            for d in self.t_edges[t]:
                if d == k or ang[d] >= SHARP:
                    continue
                s2 = 1 if int(ef[d, 0]) == t else 0          # the neighbour's side of d
                w = int(opp[d, s2])
                q = int(ev[d, 0]) if int(ev[d, 0]) not in (u, v) else int(ev[d, 1])
                if q in (u, v) or w in (u, v):
                    continue
                c = self.by_verts.get((min(q, w), max(q, w)))
                if c is None:
                    continue
                par = abs(float(self.edir[c] @ self.edir[k]))
                if par > best and PAR_LEN <= self.len[c] / max(self.len[k], 1e-300) <= 1.0 / PAR_LEN:
                    best = par; out[k] = ang[c]; cur[k] = self.curv[c]; idx[k] = c
        return out, cur, idx

    def _far_patch(self, fca, fcb):
        """
        Where the edge across the strip found by _far lies inside the strip's own flat patch (a diagonal: the strip cut
        into slivers), the patch's border edge most parallel to this one instead - where the surface turns next. test17's
        knob, an OpenSCAD 47-gon: each side one quad cut into 3-8 slivers fanning to where the flutes cut it, the edge
        across read 0 degrees, the sides apart at 7.7 - every side a face of its own.
        """
        for side, fc, far, fcurv in ((0, fca, self.far_a, self.fcurv_a), (1, fcb, self.far_b, self.fcurv_b)):
            ks = np.nonzero((fc >= 0) & ~self.flat & (self.pn[:, side] >= 2))[0]
            ks = ks[self.flat[fc[ks]]]
            if not len(ks):
                continue
            pat = self.patch[self.ef[ks, side]]
            border = defaultdict(list)          # patch -> its edges that turn
            for k in np.nonzero(~self.flat)[0]:
                for s_ in (0, 1):
                    if self.pn[k, s_] >= 2:
                        border[int(self.patch[self.ef[k, s_]])].append(int(k))
            for p in np.unique(pat):
                kk = ks[pat == p]
                bb = np.array(border[int(p)])
                cs = np.abs(self.edir[kk] @ self.edir[bb].T)
                ratio = self.len[bb][None, :] / np.maximum(self.len[kk][:, None], 1e-300)
                cs[(bb[None, :] == kk[:, None]) | (ratio < PAR_LEN) | (ratio > 1.0 / PAR_LEN) | (cs <= PAR)] = -1.0
                j = cs.argmax(axis=1)
                ok = cs[np.arange(len(kk)), j] > 0
                # (only a run of equal steps on equal strips - a polygon's: test12's planes 7-17 mm wide meeting at
                # 12.4 and 15.7 degrees, two CAD faces each, went one with the 5-15% of FF_ALIKE)
                c = bb[j]
                lo_, hi_ = self.pwid[kk].min(axis=1), self.pwid[kk].max(axis=1)
                ok &= (np.abs(self.ang[c] - self.ang[kk]) <= FAR_PATCH_ALIKE * self.ang[kk]) & (hi_ <= (1 + FAR_PATCH_ALIKE) * lo_)
                far[kk[ok]] = self.ang[c[ok]]
                fcurv[kk[ok]] = self.curv[c[ok]]


def score(m):
    """strong / weak marks per interior mesh edge (and m.hint: where a loose end may go on)"""
    # (a crease is a contour whatever turns beside it: "not if the strips on both sides turn as much" - a round in a
    # few strips - took faces away on test10/12/14 and no false contour: test14's false creases at 90-179 degrees are
    # the truth's, slivers along a crease given to the face across)
    sharp = m.ang >= SHARP
    m.sharp = sharp
    strong = sharp | ((m.dsize > DSIZE) & (m.ang > DSIZE_ANG))

    def alike(far, tol):
        """the edge across the strip (on that side) turns within tol x this one's angle: one more step of a run"""
        return (far >= 0) & (np.abs(far - m.ang) <= tol * m.ang)

    # a plane's face beside a strip, or a grid's row: one flat patch much wider than what is across the edge
    lo, hi = m.pwid.min(axis=1), m.pwid.max(axis=1)
    i = np.argmax(m.pwid, axis=1)
    pn_big = m.pn[np.arange(len(i)), i]
    pn_max = m.pn.max(axis=1)
    strong |= (hi >= WIDE * np.maximum(lo, 1e-300)) & (pn_max >= 4)
    strong |= (hi >= WIDE3 * np.maximum(lo, 1e-300)) & (pn_max == 3)
    # ... a plane of just two triangles too (a quad), if wider still and turning from what is across: a round's first
    # strip beside it - test12/14's tangent planes (the six measured: 2762 -> 2839 faces whole, caught 86.4 -> 87.6%,
    # 100 mm more false. The strip's elongation, tried too, told nothing more)
    strong |= (pn_big == 2) & (hi >= PLANE2_RATIO * np.maximum(lo, 1e-300)) & (m.ang > PLANE2_ANG)
    # (a fine mesh's plane is often one quad beside a round cut into strips 50-400 times narrower, its first strip
    # turning 0.8-1 degree: synthetic parts meshed by BRepMesh at 0.005 mm, ribs and blended corners whole 71 -> 100%,
    # 84 -> 97%. The six measured: the same)
    strong |= (pn_big == 2) & (hi >= PLANE2_FAR * np.maximum(lo, 1e-300)) & (m.ang > PLANE2_FAR_ANG)
    # two flat patches meeting at a few degrees - two planes - unless either side's next edge turns about as much: a
    # cylinder's quads, or a chord wall's planes, turn alike at every strip (the six measured: 614 mm caught, 82 false,
    # mostly test12/14's planes 3-10 degrees apart, under the crease rules)
    strong |= (m.pn.min(axis=1) >= 2) & (m.ang > FF_ANG) & ~(alike(m.far_a, FF_ALIKE) | alike(m.far_b, FF_ALIKE))
    # ... and where the next edge does turn alike, if the two patches' vertices lie on no one cylinder or cone - not
    # a polygon's sides but two faces: test14's planes 15 degrees apart along one edge 133 mm long, a step of a
    # coarse round beside them. Kept after the gaps are closed, not a lead for them (test10 lost a gap's 4.9 mm)
    poly = (m.pn.min(axis=1) >= 2) & (m.ang > FF_ANG) & ~strong & ~m.flat
    m.poly_off = np.zeros(len(m.ef), bool)
    if poly.any():
        pt = defaultdict(list)
        for i, p_ in enumerate(m.patch.tolist()):
            pt[p_].append(i)
        off = {}
        for k in np.flatnonzero(poly).tolist():
            key = tuple(sorted((int(m.patch[m.ef[k, 0]]), int(m.patch[m.ef[k, 1]]))))
            if key not in off:
                off[key] = min(r for r, _ in _surfaces(m, np.array(pt[key[0]] + pt[key[1]]))) >= FF_OFF * FIT_TOL
            m.poly_off[k] = off[key]
    both = (m.el_a >= 3.0) & (m.el_b >= 3.0)
    mixed = ((m.el_a >= 4.0) & (m.el_b < 2.0)) | ((m.el_b >= 4.0) & (m.el_a < 2.0))
    # (over 10 degrees - unless the edge across the strip, on either side, turns about as much: a coarse round turns
    # alike at every strip. Measured on test4/0/10/12/13/14: 21 -> 5.6 m of false contours, 3000 faces whole of 5438
    # (2700 without). "Over 1.5x the next" lost more of test10's chord walls; "alike on both sides" made 4.3 m more
    # false contours on test12/14)
    crease = (m.ang > 10.0) & ~(alike(m.far_a, CREASE_ALIKE) | alike(m.far_b, CREASE_ALIKE))
    weak = (both & (m.cosd < 0.9)) | mixed | (m.dsize > 1.0) | crease
    # (the triangles change wholly across - Mesh.tess TESS_WEAK - the surface turning a degree at least, the long sides
    # not along each other: test13's rolling-ball blends against their cylinders and tori, 3-7 degrees, alike in size.
    # Without the angle test10's flat fans came apart; without the direction test12 had 4 faces more, 31 mm false more)
    weak |= (m.tess >= TESS_WEAK) & (m.ang >= TESS_WEAK_ANG) & (m.cosd < 0.99)

    # (a face's first strip turns from its tangent neighbour by half a step - or by half of each one's step: less, for
    # its width, than the strip turns on its other side. ONLY A HINT: where the strips are cut into triangles between
    # rails that don't match, the angles inside a face are as uneven - measured against the true CAD of test4, test0,
    # test10 and test13, one such edge in five is a CAD edge. It shows a loose end where to go on, and no more)
    def step(far, fcurv):
        return (far >= STEP_MIN) & (far < SHARP) & (m.curv < STEP_K * fcurv)

    strong &= ~m.flat
    m.strong = strong
    weak &= ~strong & ~m.flat
    m.hint = (weak | step(m.far_a, m.fcurv_a) | step(m.far_b, m.fcurv_b)) & ~m.flat
    return strong, weak


def _degrees(m, keep):
    deg = np.zeros(m.topo.nV, dtype=int)
    np.add.at(deg, m.ev[keep, 0], 1); np.add.at(deg, m.ev[keep, 1], 1)
    return deg


def close_gaps(m, keep, lead, hint):
    """
    A contour that stops in the middle of the mesh goes on, along the mesh's edges, to the nearest contour ahead: along
    `hint` edges, over a couple of unmarked ones at most, none of them across a plane, each within 60 degrees of the
    one before. Only the ends of `lead` edges are continued. Returns the edges added.
    A flat edge whose triangles change across it (Mesh.tess >= TESS_WEAK) is a tangent CAD border, not a plane: the
    contour may cross it like an unmarked edge (test4: a cylinder tangent to a B-spline, its chain of strong edges
    ending on one flat edge of 0.03 degrees, was pruned whole).
    """
    import heapq
    P = m.topo.vpos
    keep = keep.copy()
    added = np.zeros(len(keep), dtype=bool)
    at = defaultdict(list)
    for k in np.nonzero(~m.flat | (m.tess >= TESS_WEAK))[0]:
        at[int(m.ev[k, 0])].append(int(k)); at[int(m.ev[k, 1])].append(int(k))
    deg = _degrees(m, keep)
    for v0 in [int(v) for v in np.nonzero((deg == 1) & ~m.rim)[0]]:
        if deg[v0] != 1:
            continue
        k0 = next((k for k in at[v0] if keep[k]), None)
        if k0 is None or not lead[k0]:
            continue
        o = int(m.ev[k0, 0]) if int(m.ev[k0, 1]) == v0 else int(m.ev[k0, 1])
        d0 = P[v0] - P[o]; L0 = float(np.linalg.norm(d0)); d0 = d0 / max(L0, 1e-300)
        # (Dijkstra over the vertices; the direction kept at each is the one of the cheapest way in)
        best = {v0: 0.0}
        heap = [(0.0, 0, v0, tuple(d0))]
        prev = {}
        hit = None
        while heap:
            c, n, v, dv = heapq.heappop(heap)
            if c > best.get(v, np.inf):
                continue
            if v != v0 and (deg[v] >= 1 or m.rim[v]):
                hit = v
                break
            for k in at[v]:
                if keep[k]:
                    continue
                w = int(m.ev[k, 0]) if int(m.ev[k, 1]) == v else int(m.ev[k, 1])
                if w == o:
                    continue
                d = P[w] - P[v]; L = float(np.linalg.norm(d)); d = d / max(L, 1e-300)
                turn = float(d @ np.asarray(dv))
                if turn < GAP_TURN:
                    continue
                n2 = n + (0 if hint[k] else 1)
                # (an unmarked step is a short one: not a cylinder's whole ruling)
                if n2 > GAP_EDGES or (not hint[k] and L > GAP_LEN * L0):
                    continue
                c2 = c + L * (2.0 - turn) * (1.0 if hint[k] else GAP_COST)
                if c2 < best.get(w, np.inf):
                    best[w] = c2; prev[w] = (v, k)
                    heapq.heappush(heap, (c2, n2, w, tuple(d)))
        if hit is None:
            continue
        v = hit
        while v != v0:
            v, k = prev[v]
            keep[k] = True; added[k] = True
            deg[int(m.ev[k, 0])] += 1; deg[int(m.ev[k, 1])] += 1
    return added


def close_network(m, keep, fixed):
    """edges stay only where they are part of a network with no loose ends (pruned until none is left); `fixed` ones stay"""
    keep = keep.copy()
    deg = _degrees(m, keep) + 2 * m.rim
    at = defaultdict(list)
    for k in np.nonzero(keep)[0]:
        at[int(m.ev[k, 0])].append(int(k)); at[int(m.ev[k, 1])].append(int(k))
    stack = [int(k) for k in np.nonzero(keep & ~fixed)[0] if deg[m.ev[k, 0]] == 1 or deg[m.ev[k, 1]] == 1]
    while stack:
        k = stack.pop()
        if not keep[k] or fixed[k]:
            continue
        v0, v1 = int(m.ev[k, 0]), int(m.ev[k, 1])
        if deg[v0] != 1 and deg[v1] != 1:
            continue
        keep[k] = False
        for v in (v0, v1):
            deg[v] -= 1
            if deg[v] == 1:
                stack.extend(j for j in at[v] if keep[j] and not fixed[j])
    return keep


def faces_of(m, cut):
    """triangles grouped across every interior edge that isn't cut"""
    nF = m.topo.nF
    par = list(range(nF))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    for k in np.nonzero(~cut)[0]:
        a, b = find(int(m.ef[k, 0])), find(int(m.ef[k, 1]))
        if a != b:
            par[a] = b
    return np.array([find(i) for i in range(nF)])


def absorb_small(m, lab, cut, min_tris=ABSORB_TRIS, max_frac=ABSORB_FRAC):
    """
    A face of a few triangles goes, whole, to the neighbour it shares the flattest side with. (Triangle by triangle, the
    two of one face went to two neighbours - and the diagonal between them, in a plane, was a contour)
    Not a big one: a plane of two triangles is a face (test13's 441 mm2 side went into its round) - only one under
    `max_frac` of the neighbour's area goes (56 faces of test4/0/10/13 back whole). ⚠️ min_tris 8 took 100 mm of false
    contours away there (the rings where a mesh's density changes) - and lost 64 faces and 2.5% of the CAD edges' length
    of test12, which it wasn't tuned on: 3 stays.
    """
    lab = lab.copy()
    members = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        members[l].append(i)
    area = m.area
    farea = defaultdict(float)
    for l, ts in members.items():
        farea[l] = float(area[ts].sum())
    small = sorted((l for l, ts in members.items() if len(ts) < min_tris), key=lambda l: m.size[members[l]].sum())
    for l in small:
        ts = members.get(l)
        if not ts or len(ts) >= min_tris:
            continue
        best = None
        for i in ts:
            for k in m.t_edges[i]:
                j = int(m.ef[k, 1]) if int(m.ef[k, 0]) == i else int(m.ef[k, 0])
                # (across a strong mark last: a coarse round's crumbs went, by its flattest side, to the cylinder it
                # is tangent to - the round's first strip turns least - and the two faces were one. The six measured:
                # 10 faces more whole, 7 mm more false)
                key = (bool(m.strong[k]), m.ang[k])
                if lab[j] != l and (best is None or key < best[0]):
                    best = (key, int(lab[j]))
        if best is None or best[0][1] >= SHARP or farea[l] > max_frac * farea[best[1]]:
            continue
        to = best[1]
        lab[ts] = to
        members[to].extend(ts)
        farea[to] += farea.pop(l)
        del members[l]
    return lab


def settle_borders(m, lab, tol=FIT_TOL):
    """
    A border row given to the wrong one of two analytic faces: its triangles off their own face's surface (by more
    than SETTLE_OFF x tol) and on the neighbour's (within tol) go across, row by row. Each surface is fitted on its
    face's triangles away from every border - its core. test17's flange (OpenSCAD, a 7.7-degree polygon): the torus'
    first row, 0.027 mm under the top plane, stayed with the plane along 18 mm - the contour a step down there.
    """
    P = m.topo.vpos
    a, b = m.ef[:, 0], m.ef[:, 1]
    lab = lab.copy()
    tris = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        tris[l].append(i)
    onb = np.zeros(len(lab), bool)
    k = lab[a] != lab[b]
    onb[a[k]] = True
    onb[b[k]] = True
    surf = {}
    surf_r = {}
    for l, ts in tris.items():
        ts = np.asarray(ts)
        if len(ts) < SETTLE_CORE:
            continue
        core = ts[~onb[ts]]
        # (a fan's triangles all reach the border - test17's top plane: all of them, trimmed of what is off)
        for g in ((core,) if len(core) >= SETTLE_CORE else ()) + (ts,):
            V = P[np.unique(m.tv[g])]
            fs = [(r, f) for r, f in _surfaces(m, g)]
            rr, p = _round_prim(m, g, V, centred=True)
            if p is not None:
                fs.append((rr, lambda X, p=p: np.abs(p.dist(X))))
            fs = [x for x in fs if np.isfinite(x[0])]
            if not fs:
                continue
            r, f = min(fs, key=lambda x: x[0])
            if r >= tol and g is ts:
                on = f(P[m.tv[ts]].reshape(-1, 3)).reshape(-1, 3).max(axis=1) < tol
                if float(m.area[ts][on].sum()) < SETTLE_KEEP * float(m.area[ts].sum()) or on.sum() < SETTLE_CORE:
                    continue
                g2 = ts[on]
                fs = [(r2, f2) for r2, f2 in _surfaces(m, g2)]
                rr, p = _round_prim(m, g2, P[np.unique(m.tv[g2])], centred=True)
                if p is not None:
                    fs.append((rr, lambda X, p=p: np.abs(p.dist(X))))
                fs = [x for x in fs if np.isfinite(x[0])]
                if not fs:
                    continue
                r, f = min(fs, key=lambda x: x[0])
            if r < tol:
                surf[l] = f
                surf_r[l] = r
                break
    for _ in range(SETTLE_PASSES):
        k = np.nonzero(lab[a] != lab[b])[0]
        cand = defaultdict(set)
        for j in k.tolist():
            x, y = int(lab[a[j]]), int(lab[b[j]])
            if x in surf and y in surf:
                cand[int(a[j])].add(y)
                cand[int(b[j])].add(x)
        moves = {}
        for t, ys in cand.items():
            Q = P[m.tv[t]]
            x = int(lab[t])
            own = float(surf[x](Q).max())
            need = tol
            if own <= SETTLE_OFF * tol:
                # (or much nearer the neighbour's surface than its own - SETTLE_NEAR times, if off its own by
                # SETTLE_FLOOR: a tangent border. p08's corner torus R 3 r 2, its first rows within tol of the
                # cylinder r 2 they meet, went with it; test4 and the synthetic rounds lost 90 mm of false contours.
                # test13's sphere corners take a row each the ICP truth gives the cylinders, wrongly: on the sphere
                # within 4e-7, 5e-4 off a cylinder its face holds to 5e-7, the truth's own residual 0.015)
                # (a needle only if it is what spoils its own face's fit, SETTLE_WORST of it: near a line, its vertices
                # are on any surface through it - test18's, 20 mm long and 5 microns wide, on a plane within 8e-6 and
                # 4e-4 off the cylinder its face holds to 4e-3; test6's, 28 mm long, the worst of a face of 4 needles)
                if own <= SETTLE_FLOOR or (m.elong[t] >= NEEDLE_EL and own < SETTLE_WORST * surf_r[x]):
                    continue
                need = own / SETTLE_NEAR
            for y in sorted(ys):
                dy = float(surf[y](Q).max())
                # (and on it as its own face is: test0's row 1.6e-4 off a plane its face fits to 4e-7 - a blend's)
                if dy < need and (need >= tol or dy <= max(SETTLE_ON * surf_r[y], SETTLE_ON_FLOOR)):
                    moves[t] = y
                    break
        if not moves:
            break
        for t, y in moves.items():
            lab[t] = y
    # a needle face (NEEDLE_TRIS, NEEDLE_EL) is no face: its normal is noise, and the angles at its sides with it.
    # (Also a face of a few triangles on two neighbours' surfaces, given to the one with the longer border - a ledge:
    # test17 lost 11 analytic faces whole and 48 mm of true edges, the flange's notches 0.05 mm wide going the wrong way)
    tris = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        tris[l].append(i)
    k = np.nonzero(lab[a] != lab[b])[0]
    side = defaultdict(lambda: defaultdict(float))
    for j in k.tolist():
        x, y = int(lab[a[j]]), int(lab[b[j]])
        side[x][y] += m.len[j]
        side[y][x] += m.len[j]
    for l, ts in list(tris.items()):
        if not ts or not side[l]:
            continue
        if float(m.elong[ts].min()) < NEEDLE_EL or len(ts) > NEEDLE_TRIS:
            # a small face, not a needle, all its vertices on the one neighbour's surface (as that face is, see
            # SETTLE_ON - within SPLIT_TOL at most), is that face's: p04's foot torus R 15 r 3 kept 10 lone triangles
            # 2.5-5 times its others' size, turning 3-8 degrees at all three sides, from the flood on (their
            # neighbours then pieces of the torus too small to take them). A true face of a triangle or two has a
            # vertex off each neighbour - its corners are where two of them meet - or a crease between
            if len(ts) >= ABSORB_TRIS or float((2.0 * m.area[ts] / np.maximum(m.lmax[ts], 1e-300)).max()) <= tol:
                continue
            # (nor across a crease: p06's flat of two triangles on a bar, its four corners on the cylinder, 50 degrees
            # off it)
            creased = {int(lab[m.ef[k, 1]] if lab[m.ef[k, 0]] == l else lab[m.ef[k, 0]])
                       for i in ts for k in m.t_edges[i] if lab[m.ef[k, 0]] != lab[m.ef[k, 1]] and m.sharp[k]}
            V = P[np.unique(m.tv[ts])]
            on = [y for y in side[l] if y in surf and y not in creased and len(tris[y]) > SETTLE_CORE
                  and float(surf[y](V).max()) < min(SPLIT_TOL, max(SETTLE_ON * surf_r[y], SETTLE_ON_FLOOR))]
            if len(on) == 1:
                lab[ts] = on[0]
                tris[on[0]] += ts
                tris[l] = []
            continue
        # an island - all its border but the ends on one face - is that face's: test17's knob, a needle 31 mm long and
        # under a micron wide standing 31 degrees off the cylinder all its vertices lie on, a crease on both sides
        to = max(side[l], key=side[l].get)
        if side[l][to] >= ISLAND_SHARE * sum(side[l].values()) and tris[to]:
            lab[ts] = to
            tris[to] += ts
            tris[l] = []
            continue
        # else, wider than tol, the one neighbour's whose surface holds it: test17's bore, a chord 22 mm long and 0.04
        # wide from a slot's arch to the rim, tilted 29 degrees, every vertex on the cylinder. (Narrower, its vertices
        # are on any surface near: test14's true faces of one triangle 1-8 microns wide)
        if float((2.0 * m.area[ts] / np.maximum(m.lmax[ts], 1e-300)).max()) <= tol:
            continue
        V = P[np.unique(m.tv[ts])]
        on = [y for y in side[l] if y in surf and len(tris[y]) > SETTLE_CORE and float(surf[y](V).max()) < tol]
        if len(on) == 1:
            lab[ts] = on[0]
            tris[on[0]] += ts
            tris[l] = []
    # a strip - one row of facets, no vertex inside it - each of whose triangles lies on the surface of a face beside
    # it (as that face does, SETTLE_ON) and turns from it no more than that face's facets turn from each other there
    # (CRUMB_SAME x the STRIP_TURN percentile): a row of the tessellation, one plane where its vertices are - p18's
    # bent tube r 3, its top row one plane over both bends and both straights, 70 triangles 66 mm long. (A true face's
    # triangles have a vertex off the surface beside, or turn more than its facets)
    k = np.nonzero(lab[a] != lab[b])[0]
    bv = np.zeros(len(P), bool)
    bv[m.ev[k].ravel()] = True
    tris = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        tris[l].append(i)
    turns = {}
    for l, ts in list(tris.items()):
        if l not in surf or not bv[m.tv[ts]].all():
            continue
        go = {}
        for t in ts:
            Q = P[m.tv[t]]
            for j in m.t_edges[t]:
                u = int(m.ef[j, 1] if m.ef[j, 0] == t else m.ef[j, 0])
                y = int(lab[u])
                if y == l or y not in surf or len(tris[y]) <= SETTLE_CORE:
                    continue
                if float(surf[y](Q).max()) >= min(SPLIT_TOL, max(SETTLE_ON * surf_r[y], SETTLE_ON_FLOOR)):
                    continue
                if y not in turns:
                    e = np.flatnonzero((lab[a] == y) & (lab[b] == y))
                    turns[y] = float(np.percentile(m.ang[e], STRIP_TURN)) if len(e) else 0.0
                if m.ang[j] <= CRUMB_SAME * turns[y]:
                    go[t] = y
                    break
            if t not in go:
                break
        if len(go) == len(ts):
            for t, y in go.items():
                lab[t] = y
    return lab


def _stair_share(m, k, deg=STAIR_TURN):
    """
    Length share of the border edges k whose two ends both turn over deg degrees, opposite ways (about the surface's
    normal): a staircase across the triangles. A CAD edge is a smooth curve the mesher samples - a circle of few sides
    turns every vertex the same way.
    """
    P = m.topo.vpos
    ev = m.ev[k]
    nb = defaultdict(list)
    for j, (u, v) in enumerate(ev.tolist()):
        nb[u].append((j, v))
        nb[v].append((j, u))
    t = {}
    for v, x in nb.items():
        if len(x) != 2:
            continue
        (j1, u1), (j2, u2) = x
        d1, d2 = P[v] - P[u1], P[u2] - P[v]
        cr = np.cross(d1, d2)
        n = m.N[m.ef[k[j1]]].sum(axis=0) + m.N[m.ef[k[j2]]].sum(axis=0)
        ang = math.degrees(math.atan2(float(np.linalg.norm(cr)), float(d1 @ d2)))
        t[v] = ang if float(cr @ n) >= 0.0 else -ang
    z = sum(float(m.len[k[j]]) for j, (u, v) in enumerate(ev.tolist())
            if u in t and v in t and t[u] * t[v] < 0.0 and min(abs(t[u]), abs(t[v])) > deg)
    return z / max(float(m.len[k].sum()), 1e-12)


def merge_stairs(m, lab, tol=FIT_TOL):
    """
    Two free-form faces (no plane, cylinder, cone, torus or sphere holds either within tol) whose border is a
    staircase - STAIR_SHARE of it turning back and forth - are one: test17's slot ends (OpenSCAD), each bowl parted
    down the middle along the ring and radial edges in turn: 3 of its 5 bowls whole, the six and the synthetic parts
    the same but p09 coarse (30 mm false less). (Free-form pairs in general, closed: test13's true borders between
    B-spline blends carry the same marks - but run straight)
    """
    a, b = m.ef[:, 0], m.ef[:, 1]
    P = m.topo.vpos
    members = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        members[l].append(i)
    free = {}

    def is_free(l):
        if l not in free:
            ts = np.array(members[l])
            free[l] = (len(ts) >= CRUMB_TRIS and min(r for r, _ in _surfaces(m, ts)) >= tol
                       and _round_fit(m, ts, P[np.unique(m.tv[ts])]) >= tol)
        return free[l]

    bord = defaultdict(list)
    for k in np.nonzero(lab[a] != lab[b])[0].tolist():
        x, y = int(lab[a[k]]), int(lab[b[k]])
        bord[(min(x, y), max(x, y))].append(k)
    par = {}

    def find(x):
        while par.get(x, x) != x:
            x = par[x]
        return x

    for (x, y), ks in sorted(bord.items()):
        ks = np.array(ks)
        if m.sharp[ks].any() or not (is_free(x) and is_free(y)) or _stair_share(m, ks) < STAIR_SHARE:
            continue
        rx, ry = find(x), find(y)
        if rx != ry:
            par[max(rx, ry)] = min(rx, ry)
    if not par:
        return lab
    return np.array([find(int(x)) for x in lab.tolist()])


def _closest_on_tris(X, T, k=16):
    """(distance, closest point) from each point X to the triangles T (n x 3 x 3), among the k whose centroids are
    nearest - an upper bound where a needle's centroid lies further than k others"""
    from scipy.spatial import cKDTree
    kk = min(k, len(T))
    _, j = cKDTree(T.mean(axis=1)).query(X, kk)
    j = np.asarray(j).reshape(len(X), kk)
    A, B, Cc = T[j, 0], T[j, 1], T[j, 2]
    p = X[:, None, :]
    ab, ac, ap = B - A, Cc - A, p - A
    d1, d2 = (ab * ap).sum(-1), (ac * ap).sum(-1)
    bp = p - B
    d3, d4 = (ab * bp).sum(-1), (ac * bp).sum(-1)
    cp = p - Cc
    d5, d6 = (ab * cp).sum(-1), (ac * cp).sum(-1)
    va = d3 * d6 - d5 * d4
    vb = d5 * d2 - d1 * d6
    vc = d1 * d4 - d3 * d2
    den = np.where(np.abs(va + vb + vc) > 1e-300, va + vb + vc, 1e-300)
    v, w = vb / den, vc / den
    Q = A + ab * v[..., None] + ac * w[..., None]           # inside the face
    with np.errstate(divide="ignore", invalid="ignore"):
        e_ab = np.clip(np.nan_to_num(d1 / (d1 - d3)), 0, 1)
        e_ac = np.clip(np.nan_to_num(d2 / (d2 - d6)), 0, 1)
        e_bc = np.clip(np.nan_to_num((d4 - d3) / ((d4 - d3) + (d5 - d6))), 0, 1)
    out = (va <= 0) | (vb <= 0) | (vc <= 0)
    cands = [A + ab * e_ab[..., None], A + ac * e_ac[..., None], B + (Cc - B) * e_bc[..., None]]
    De = np.stack([np.linalg.norm(p - q, axis=-1) for q in cands])
    Qe = np.stack(cands)
    ie = De.argmin(axis=0)
    Qo = np.take_along_axis(Qe, ie[None, ..., None].repeat(3, -1), 0)[0]
    Q = np.where(out[..., None], Qo, Q)
    D = np.linalg.norm(p - Q, axis=-1)
    i = D.argmin(axis=1)
    r = np.arange(len(X))
    return D[r, i], Q[r, i]


def _inertia(m, ts):
    """(area, centroid, spread - eigenvalues of the area-weighted centroids' covariance -, their axes)"""
    w = m.area[ts]
    X = m.cent[ts]
    A = float(w.sum())
    mu = (X * w[:, None]).sum(axis=0) / A
    D = X - mu
    ev, evec = np.linalg.eigh((D * w[:, None]).T @ D / A)
    return A, mu, ev, evec


def _copy_share(m, u, z, iu, iz, iters=30, pose=False, mirror=False):
    """the share of vertices within COPY_TOL of the other's triangles - the least of both ways - with the triangles u
    moved onto z: their principal axes matched (the four turns), then ICP. pose: (share, R, t), u moved by x R^T + t.
    mirror: u's image in the plane x = 0 instead"""
    P = m.topo.vpos
    Xu, Xz = P[np.unique(m.tv[u])], P[np.unique(m.tv[z])]
    Tu, Tz = P[m.tv[u]], P[m.tv[z]]
    if mirror:
        F = np.array([-1.0, 1.0, 1.0])
        Xu, Tu, iu = Xu * F, Tu * F, (iu[0], iu[1] * F, iu[2], iu[3] * F[:, None])
    best, best_pose = 0.0, (np.eye(3), np.zeros(3))
    for sg in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)):
        Rm = iz[3] @ np.diag(sg) @ iu[3].T
        if np.linalg.det(Rm) < 0:
            Rm = iz[3] @ np.diag((-sg[0], -sg[1], -sg[2])) @ iu[3].T
        t = iz[1] - Rm @ iu[1]
        for _ in range(iters):
            _, Q = _closest_on_tris(Xu @ Rm.T + t, Tz)
            mx, mq = Xu.mean(axis=0), Q.mean(axis=0)
            U, _, Vt = np.linalg.svd((Xu - mx).T @ (Q - mq))
            Dg = np.diag([1.0, 1.0, float(np.sign(np.linalg.det(Vt.T @ U.T)))])
            Rm = Vt.T @ Dg @ U.T
            t = mq - Rm @ mx
        d1, _ = _closest_on_tris(Xu @ Rm.T + t, Tz)
        d2, _ = _closest_on_tris((Xz - t) @ Rm, Tu)
        sh = min(float((d1 < COPY_TOL).mean()), float((d2 < COPY_TOL).mean()))
        if sh > best:
            best, best_pose = sh, (Rm, t)
    return (best,) + best_pose if pose else best


def merge_copies(m, lab, tol=FIT_TOL, mirror=False):
    """
    Two free-form faces (no plane, cylinder, cone, torus or sphere holds either within tol) whose union is a copy of
    one free-form face elsewhere - as large (COPY_AREA), as spread (COPY_SPREAD), and moved onto it COPY_IN of either's
    vertices within COPY_TOL of the other's triangles - are one: a patterned feature, however its copies were cut
    into triangles. test17's slot ends, OpenSCAD hulls, one in two halves where the triangles turned 6 times finer
    (4 of its 5 alike); test14's two faces of 47 triangles, two halves of 21 and 28-30 each. The six, the synthetic
    parts: the unions that matched another face's size and spread, 0.84 of the vertices within at most.
    mirror: its mirror image too (test17's slots: the blend on one side whole, the other in two), and one of the two,
    COPY_SMALL of the union at most, on any surface (a quarter of a blend lies on a cylinder within tol)
    """
    a, b = m.ef[:, 0], m.ef[:, 1]
    P = m.topo.vpos
    members = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        members[l].append(i)
    free = sorted(l for l, ts in members.items() if len(ts) >= CRUMB_TRIS
                  and min(r for r, _ in _surfaces(m, np.array(ts))) >= tol
                  and _round_fit(m, np.array(ts), P[np.unique(m.tv[ts])]) >= tol)
    if len(free) < 3:
        return lab
    inv = {l: _inertia(m, np.array(members[l])) for l in free}
    fs = set(free)
    bord = defaultdict(list)
    for k in np.nonzero(lab[a] != lab[b])[0].tolist():
        x, y = int(lab[a[k]]), int(lab[b[k]])
        if (x in fs and y in fs) or (mirror and (x in fs or y in fs) and min(len(members[x]), len(members[y])) >= CRUMB_TRIS):
            bord[(min(x, y), max(x, y))].append(k)
    par = {}

    def find(x):
        while par.get(x, x) != x:
            x = par[x]
        return x
    for (x, y), ks in sorted(bord.items()):
        if m.sharp[ks].any() or find(x) == find(y):
            continue
        u = np.array(sorted(members[x] + members[y]))
        iu = _inertia(m, u)
        if any(l not in fs and m.area[members[l]].sum() > COPY_SMALL * iu[0] for l in (x, y)):
            continue
        for z in free:
            if z in (x, y):
                continue
            iz = inv[z]
            if abs(iz[0] - iu[0]) > COPY_AREA * iu[0] or np.any(np.abs(iz[2] - iu[2]) > COPY_SPREAD * iu[2].max()):
                continue
            if any(_copy_share(m, u, np.array(members[z]), iu, iz, mirror=q) >= COPY_IN for q in ((False, True) if mirror else (False,))):
                rx, ry = find(x), find(y)
                par[max(rx, ry)] = min(rx, ry)
                break
    if not par:
        return lab
    return np.array([find(int(x)) for x in lab.tolist()])


def _wall_but_an_end(m, ts, tol=FIT_TOL, end=WALL_END, off=WALL_OFF):
    """
    _surfaces() of the triangles ts less a few at an end - the worst vertex's, one after the other, WALL_END of the area
    (end) at most - where a plane, cylinder or cone holds the rest within tol, and those within off; None otherwise.
    test17's nine strips between two blends: cylinders within 6e-5, 7-12 microns off at the last row, where the wall
    they end on is a polygon.
    """
    P, area = m.topo.vpos, float(m.area[ts].sum())
    V, on = P[np.unique(m.tv[ts])], np.asarray(ts)
    while len(on) >= HINT_TRIS:
        s = _surfaces(m, on, scan=True)
        r, f = min(s[:2], key=lambda x: x[0])
        if r < tol:
            return s if float(np.abs(f(V)).max()) <= off else None
        at = np.unique(m.tv[on])
        on = on[~(m.tv[on] == at[int(np.argmax(np.abs(f(P[at]))))]).any(axis=1)]
        if m.area[on].sum() < (1.0 - end) * area:
            return None
    return None


def fused_faces(labels, sf, spline, areas, told=None):
    """
    The faces the conversion fused: where whole faces of ours, two or more, make up one B-spline of it (sf: its face per
    triangle), all of them but the largest, which is what the hints leave. ⚠️ On the parts with their CAD none of those
    B-splines was one face of it, and ours nearly all were: test4's chamfer has a strip of 0.69 mm2 on each side, parted
    from it where the first conversion had cut the strip, lost in it on the other. One that lost its border rows to
    others (HINT_BITE) is one of them: test17's fifth slot, its strip in one B-spline with a blend short of a row - the largest too then.
    told(l), a face with copies elsewhere (_repeated): the part of one that B-spline holds counts as well. test17's slot at
    120 degrees: a B-spline over a blend, its floor and 42% of the other blend - neither hinted, a corner lost to the floor.
    """
    on, part = defaultdict(list), defaultdict(float)
    for l in np.unique(labels).tolist():
        ts = np.nonzero(labels == l)[0]
        q = sf[ts]
        p = int(np.bincount(q[q >= 0]).argmax()) if (q >= 0).any() else -1
        A = float(areas[ts].sum())
        there = float(areas[ts[q == p]].sum()) if p >= 0 and spline[p] else 0.0
        if there >= HINT_BITE * A > 0.0:
            on[p].append((there, l, there < HINT_COVER * A))
        elif told is not None and len(ts) >= CRUMB_TRIS and told(l):
            for p in np.unique(q[q >= 0]).tolist():
                if spline[p]:
                    part[p] += float(areas[ts[q == p]].sum())
    out = []
    for p, ls in on.items():
        if len(ls) > 1 and sum(A for A, _, _ in ls) + part[p] >= HINT_COVER * float(areas[sf == p].sum()):
            ls.sort()
            out += [l for _, l, _ in ls[:-1]] + [l for _, l, short in ls[-1:] if short]
    return out


def complete_copies(m, lab, tol=FIT_TOL):
    """
    A free-form face with a piece missing, where its copies are whole: the moves that carry the copies of a face onto
    each other carry them on to the next place of the pattern as well, and the triangles found there are the face's,
    whichever faces hold them - where one face lies whole inside, the main part of it. test17's slots stand 40 degrees
    apart; the one at 160 opens on a large torus, and 22 triangles of its 98-triangle wall were the torus's, 10 a
    cylinder's in the conversion, one a flat by itself.
    """
    P = m.topo.vpos
    big = np.flatnonzero(np.bincount(lab) >= CRUMB_TRIS).tolist()
    members = {l: np.flatnonzero(lab == l) for l in big}
    free = [l for l, ts in members.items() if min(r for r, _ in _surfaces(m, ts)) >= tol
            and _round_fit(m, ts, P[np.unique(m.tv[ts])]) >= tol]
    inv = {l: _inertia(m, members[l]) for l in free}
    alike = lambda i, j: abs(i[0] - j[0]) <= COPY_AREA * i[0] and not np.any(np.abs(i[2] - j[2]) > COPY_SPREAD * i[2].max())
    # (the main part of a face: on a surface of its own as well, no copy of anything. Those tell which faces to look at
    # at all - a pattern of free-form faces has every pair to match)
    alone = [l for l in free if not any(z != l and alike(inv[z], inv[l]) for z in free)]
    fams = []
    for l in sorted(free, key=lambda l: -inv[l][0]) if alone else ():
        if l in alone or not any(0.5 * inv[l][0] < inv[y][0] < inv[l][0] for y in alone):
            continue
        for fam in fams:
            i, j = inv[fam[0][0]], inv[l]
            if not alike(i, j):
                continue
            sh, Rm, t = _copy_share(m, members[fam[0][0]], members[l], i, j, pose=True)
            if sh >= COPY_IN:
                fam.append((l, Rm, t))
                break
        else:
            fams.append([(l, np.eye(3), np.zeros(3))])
    fams = [f for f in fams if len(f) > 1]
    if not fams:
        return lab
    diag = float(np.linalg.norm(P.max(axis=0) - P.min(axis=0)))
    out = lab.copy()
    for fam in fams:
        # (the move of each copy onto each other one, once: test22's 170 copies make 29,000)
        Rs, ts = np.array([x[1] for x in fam]), np.array([x[2] for x in fam])
        Rms = np.einsum("bij,akj->abik", Rs, Rs).reshape(-1, 3, 3)
        tms = np.repeat(ts[None], len(fam), axis=0).reshape(-1, 3) - np.einsum("nij,nj->ni", Rms, np.repeat(ts, len(fam), axis=0))
        _, k = np.unique(np.round(np.c_[Rms.reshape(-1, 9), tms / diag], 3), axis=0, return_index=True)
        k = np.sort(k)
        Rms, tms = Rms[k], tms[k]
        at = [inv[l][1] for l, _, _ in fam]
        for l, _, _ in fam:
            A, mu = inv[l][0], inv[l][1]
            T = P[m.tv[members[l]]]
            rad = float(np.linalg.norm(T - mu, axis=2).max())
            cs = Rms @ mu + tms
            hit = np.zeros(len(cs), bool)
            for y in alone:
                hit |= np.linalg.norm(cs - inv[y][1], axis=1) < rad
            for Rm, t, c in zip(Rms[hit], tms[hit], cs[hit]):
                if min(float(np.linalg.norm(c - q)) for q in at) < 0.1 * rad:
                    continue      # (a copy is there)
                ys = [y for y in alone if 0.5 * A < inv[y][0] < A and np.linalg.norm(inv[y][1] - c) < rad]
                if not ys:
                    continue
                Tm = T @ Rm.T + t
                near = np.flatnonzero(np.linalg.norm(m.cent - c, axis=1) < 1.05 * rad)
                V, k = np.unique(m.tv[near], return_inverse=True)
                dv, _ = _closest_on_tris(P[V], Tm)
                on = dv[k.reshape(-1, 3)].max(axis=1) < COPY_TOL
                near = near[on]
                if not len(near):
                    continue
                dc, _ = _closest_on_tris(m.cent[near], Tm)
                G = near[dc < COPY_TOL]
                if abs(float(m.area[G].sum()) - A) > COPY_AREA * A:
                    continue
                y = int(np.bincount(out[G]).argmax())
                ty = np.flatnonzero(out == y)
                if y in ys and float(m.area[ty[np.isin(ty, G)]].sum()) >= (1.0 - COPY_AREA) * float(m.area[ty].sum()):
                    out[G] = y
                    alone.remove(y)
                    at.append(c)
    return out


def _repeated(m, lab):
    """a function telling whether a face of lab (CRUMB_TRIS triangles or more) has a copy or a mirror image elsewhere in
    lab: a face by itself, however smoothly it runs on into the ones beside"""
    members = {l: np.flatnonzero(lab == l) for l in np.flatnonzero(np.bincount(lab) >= CRUMB_TRIS).tolist()}
    inv, known = {l: _inertia(m, ts) for l, ts in members.items()}, {}

    def told(l):
        if l not in known:
            i = inv.get(l)
            known[l] = i is not None and any(
                z != l and abs(j[0] - i[0]) <= COPY_AREA * i[0] and not np.any(np.abs(j[2] - i[2]) > COPY_SPREAD * i[2].max())
                and any(_copy_share(m, members[l], members[z], i, j, mirror=q) >= COPY_IN for q in (False, True))
                for z, j in inv.items())
        return known[l]
    return told


def spline_unions(m, lab, sf, spline, tol=FIT_TOL):
    """
    Free-form faces that one B-spline of a conversion holds whole (each HINT_COVER of its area on it) are one face:
    the conversion fitted them together within its tolerance. And so are their copies elsewhere - a copy of the union's
    largest member (as in merge_copies) gives the move, the faces the moved union covers (UNION_IN of their area within
    UNION_TOL) are the copy's, kept if the union moved onto them is a copy (COPY_IN). test17's nine sockets at the bore's
    floor, OpenSCAD hulls cut into 4-6 faces by size jumps of 2-3 degrees: one came as one B-spline, the others in
    4-12 faces, plane slivers and facets. Returns (labels, the copies' roots) - only the copies need a hint.
    Not faces that have copies of their own (_repeated), two or more: five sockets of test17 read alike, a floor between
    two blends each, are that, whatever B-spline the conversion laid over some of them.
    """
    told = _repeated(m, lab)
    P = m.topo.vpos
    members = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        members[l].append(i)
    members = {l: np.array(ts) for l, ts in members.items()}
    area = {l: float(m.area[ts].sum()) for l, ts in members.items()}
    free_c = {}

    def free(l):
        if l not in free_c:
            ts = members[l]
            free_c[l] = len(ts) < CRUMB_TRIS or (min(r for r, _ in _surfaces(m, ts)) >= tol and _wall_but_an_end(m, ts, tol) is None)
        return free_c[l]
    on = defaultdict(list)
    for l, ts in members.items():
        f = sf[ts]
        p = int(np.bincount(f[f >= 0]).argmax()) if (f >= 0).any() else -1
        if p >= 0 and spline[p] and m.area[ts[f == p]].sum() >= HINT_COVER * area[l]:
            on[p].append(l)
    unions = []
    for p, ls in on.items():
        if len(ls) >= 2 and all(free(l) for l in ls) and sum(len(members[l]) >= CRUMB_TRIS for l in ls) >= 2:
            u = np.concatenate([members[l] for l in ls])
            # (no crease between them - a crumb's own may turn: test17's socket, 5 triangles at 20-22 degrees)
            big = [l for l in ls if len(members[l]) >= CRUMB_TRIS]
            ks = np.nonzero(np.isin(lab[m.ef[:, 0]], big) & np.isin(lab[m.ef[:, 1]], big) & (lab[m.ef[:, 0]] != lab[m.ef[:, 1]]))[0]
            if not m.sharp[ks].any() and sum(told(l) for l in big) < 2:
                unions.append((sum(area[l] for l in ls), ls, u))
    par, copies = {}, set()

    def find(x):
        while par.get(x, x) != x:
            x = par[x]
        return x
    from scipy.spatial import cKDTree
    kd = cKDTree(m.cent)
    for A, ls, u in sorted(unions, key=lambda x: -x[0]):
        for l in ls:
            par[find(l)] = find(ls[0])
        iu = _inertia(m, u)
        Tu = P[m.tv[u]]
        rad = float(np.linalg.norm(Tu - Tu.mean(axis=(0, 1)), axis=2).max())
        done = set(ls)
        for x in sorted((l for l in ls if len(members[l]) >= CRUMB_TRIS), key=lambda l: -area[l])[:2]:
            ix = _inertia(m, members[x])
            for z in sorted(members, key=lambda l: -area[l]):
                if z in done or len(members[z]) < CRUMB_TRIS or abs(area[z] - area[x]) > COPY_AREA * area[x]:
                    continue
                iz = _inertia(m, members[z])
                if np.any(np.abs(iz[2] - ix[2]) > COPY_SPREAD * ix[2].max()):
                    continue
                sh, Rm, t = _copy_share(m, members[x], members[z], ix, iz, pose=True)
                if sh < COPY_IN:
                    continue
                Tm = Tu @ Rm.T + t
                near = np.unique(lab[kd.query_ball_point(Tm.mean(axis=(0, 1)), rad)])
                got = []
                for l in near.tolist():
                    if l in done or find(l) in copies:
                        continue
                    d, _ = _closest_on_tris(m.cent[members[l]], Tm)
                    if m.area[members[l]][d < UNION_TOL].sum() >= UNION_IN * area[l]:
                        got.append(l)
                if not got or not all(free(l) for l in got):
                    continue
                g = np.concatenate([members[l] for l in got])
                ig = _inertia(m, g)
                if abs(ig[0] - A) > COPY_AREA * A or _copy_share(m, u, g, iu, ig) < COPY_IN:
                    continue
                for l in got:
                    par[find(l)] = find(got[0])
                copies.add(find(got[0]))
                done.update(got)
    if not par:
        return lab, set()
    out = np.array([find(int(x)) for x in lab.tolist()])
    return out, {find(r) for r in copies}


def absorb_crumbs(m, lab, tol=FIT_TOL):
    """
    A crumb - under CRUMB_TRIS triangles, under ABSORB_FRAC of the neighbour's area - joins the free-form neighbour (no
    plane, cylinder, cone, torus or sphere holds it within tol) it shares the longest side with, over any mark but a
    crease. test17's blends (OpenSCAD hulls, every edge turning 3-7 degrees with the triangles fanning across): 1-7
    triangles each between two halves of a slot's end, a dozen per blend. (Toward an analytic neighbour, closed: the
    crumbs of a true small face have their vertices on the neighbour's surface too - test12's lost faces)
    """
    lab = lab.copy()
    a, b = m.ef[:, 0], m.ef[:, 1]
    P = m.topo.vpos
    members = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        members[l].append(i)
    free = {}

    def is_free(l):
        if l not in free:
            ts = np.array(members[l])
            free[l] = (len(ts) >= CRUMB_TRIS and min(r for r, _ in _surfaces(m, ts)) >= tol
                       and _round_fit(m, ts, P[np.unique(m.tv[ts])]) >= tol)
        return free[l]

    cross = (lab[a] != lab[b]) & ~m.sharp
    side = defaultdict(lambda: defaultdict(float))
    for k in np.nonzero(cross)[0]:
        la, lb = int(lab[a[k]]), int(lab[b[k]])
        side[la][lb] += m.len[k]
        side[lb][la] += m.len[k]
    crumbs = sorted((l for l, ts in members.items() if len(ts) < CRUMB_TRIS), key=lambda l: float(m.area[members[l]].sum()))
    tnb = defaultdict(list)
    for x, y in zip(a.tolist(), b.tolist()):
        tnb[x].append(y)
        tnb[y].append(x)
    ein = {}                         # (triangle, triangle) -> edge

    def edge(x, y):
        if not ein:
            for k, (u, v) in enumerate(zip(a.tolist(), b.tolist())):
                ein[(u, v)] = ein[(v, u)] = k
        return ein[(x, y)]

    def off_chords(l, o):
        """o a coarse polygon's wall (_chord_axial) and the crumb l not on it, its chords' sag allowed: test17's
        knob and the first row of a slot's blend, tilted 6.8 degrees, a vertex 62 microns inside (the sag 48)"""
        ts = np.array(members[o])
        s = _surfaces(m, ts)
        if len(s) < 2:
            return False
        q = _chord_axial(m, ts, P[np.unique(m.tv[ts])], s[1][1].prim)
        if q is None:
            return False
        d = q[0].dist(P[np.unique(m.tv[members[l]])])
        return float(d.max()) >= tol or float(d.min()) <= -(tol + q[1])

    def like_inside(l, o):
        """the crumb turns from o by no more than o's triangles turn from each other beside it (CRUMB_SAME x their
        median): a piece of o's facets, whatever cylinder its few vertices fit - test17's slot blends, hulls turning
        5 degrees at every edge, a crumb of 6 triangles at each"""
        mo = set(members[o])
        ml = set(members[l])
        ring = {y for t in ml for y in tnb[t] if y in mo}
        if not ring:
            return False
        cross = [(float(m.ang[edge(t, y)]), float(m.len[edge(t, y)])) for t in ml for y in tnb[t] if y in mo]
        inner = [float(m.ang[edge(t, y)]) for t in ring for y in tnb[t] if y in mo]
        if not inner:
            return False
        ac = sum(x * w for x, w in cross) / max(sum(w for _, w in cross), 1e-12)
        # (and alike triangles: a true small face is finer than the face around it - p09's loft, the crumb's
        # triangles 9-16 times smaller, test12's 2-4 times)
        r = float(np.median(m.area[sorted(ring)])) / max(float(np.median(m.area[sorted(ml)])), 1e-300)
        return ac <= CRUMB_SAME * float(np.median(inner)) and 1.0 / CRUMB_SIZE <= r <= CRUMB_SIZE
    par = {}

    def find(x):
        while par.get(x, x) != x:
            x = par[x]
        return x

    for l in crumbs:
        A = float(m.area[members[l]].sum())
        # (not a crumb among analytic faces: a true small face beside a cylinder or plane - test12's 20 faces)
        tot = sum(side[l].values())
        ana = sum(ln for o, ln in side[l].items() if len(members[find(o)]) >= CRUMB_TRIS and not is_free(find(o)))
        if ana > CRUMB_ANALYTIC * tot:
            continue
        best = None
        for o, ln in side[l].items():
            o = find(o)
            if o == l or len(members[o]) < CRUMB_TRIS or A > ABSORB_FRAC * float(m.area[members[o]].sum()):
                continue
            if (best is None or ln > best[0]) and is_free(o) and not off_chords(l, o):
                best = (ln, o)
        if best is None:
            continue
        o = best[1]
        # (nor a crumb that is a plane or a cylinder itself, of CRUMB_OWN triangles at least: test12's planes of 5-7)
        if len(members[l]) >= CRUMB_OWN:
            s = _surfaces(m, np.array(members[l]))
            if s[0][0] < tol or (min(r for r, _ in s) < tol and not like_inside(l, o)):
                continue
        par[l] = o
        members[o].extend(members[l])
        for x, ln in side[l].items():
            if find(x) != o:
                side[o][find(x)] += ln
    if not par:
        return lab
    return np.array([find(int(x)) for x in lab.tolist()])



def absorb_enclosed(m, lab, share=ENCLOSED_SHARE, area=ENCLOSED_AREA, ang=ENCLOSED_ANG):
    """
    A face all but enclosed by one other (ENCLOSED_SHARE of its border), a speck beside it (ENCLOSED_AREA of its area)
    and hardly turning from it (under ENCLOSED_ANG degrees along that border, mean by length) is that face's: the
    exporter's density changes inside a B-spline ring a few triangles off, and absorb_crumbs leaves them - 4 to 7
    triangles fit a plane. test12 -23 mm false, the synthetics -30 mm (p09's fine loft 41 -> 28 faces), test18's
    needle fans of 19-28 triangles at the legs' tops, test15 7 faces less; nothing lost. (Up to 5% of the area:
    test15 lost a torus of 1259 triangles at 0.6 degrees. From 1 degree: test12's true faces of 4-6 triangles inside
    B-splines, 1.0-1.5 degrees)
    """
    a, b = m.ef[:, 0], m.ef[:, 1]
    lab = lab.copy()
    k = np.nonzero(lab[a] != lab[b])[0]
    side = defaultdict(lambda: defaultdict(float))
    turn = defaultdict(lambda: defaultdict(float))
    for j in k.tolist():
        x, y = int(lab[a[j]]), int(lab[b[j]])
        for p, q in ((x, y), (y, x)):
            side[p][q] += m.len[j]
            turn[p][q] += m.len[j] * m.ang[j]
    A = defaultdict(float)
    tris = defaultdict(list)
    for i, (l, ar) in enumerate(zip(lab.tolist(), m.area.tolist())):
        A[l] += ar
        tris[l].append(i)
    P = m.topo.vpos

    def exact(l):
        """on a plane, cylinder, cone, torus or sphere to the mesh's own precision: a CAD face's"""
        g = np.array(tris[l])
        rs = [r for r, _ in _surfaces(m, g)]
        rr = _round_prim(m, g, P[np.unique(m.tv[g])], centred=True)[0]
        return min(rs + [rr if rr is not None and np.isfinite(rr) else np.inf]) < ENCLOSED_EXACT
    to_of = {}
    for l, sd in side.items():
        to = max(sd, key=sd.get)
        # (bigger - up to ENCLOSED_FREE - if on no surface within FREE_TOL and small: a strip of 13 long triangles
        # inside test12's B-splines of 427, 6% of the area, on a cylinder within 2-4 microns, its density changed at
        # 0.7 degrees. Within 1e-4 test15 lost two faces of 10-18 triangles at 6-7e-4; past ENCLOSED_TRIS a torus of
        # 1268 triangles, 3.3e-3 off its torus)
        if (sd[to] >= share * sum(sd.values()) and turn[l][to] / sd[to] < ang
                and (A[l] <= area * A[to]
                     or (A[l] <= ENCLOSED_FREE * A[to] and len(tris[l]) <= ENCLOSED_TRIS and not exact(l)))):
            to_of[l] = to
    def root(x):
        seen = set()
        while x in to_of and x not in seen:
            seen.add(x)
            x = to_of[x]
        return x
    for l in to_of:
        r = root(l)
        if r != l:
            lab[lab == l] = r
    return lab

def absorb_bands(m, lab, small=BAND_TRIS, host=BAND_HOST, exact=BAND_EXACT, sliver=BAND_SLIVER):
    """
    A band of needles on one exact surface, cut into crumbs by its own facets. Where BRepMesh thins a round out
    (synthetic p25: an r 0.8 rim torus, 3-degree columns of needles along the tangent line with the top plane) the
    facets turn 27-42 degrees from each other while every vertex lies on the torus within 1e-6: every edge in the
    band is sharp, so nothing merges across it, and 300 crumbs of 1-20 triangles stayed. The faces of fewer than
    `small` triangles are joined with each other across ANY edge; such a group goes to a neighbour of `host`
    triangles at least whose own surface (plane, cylinder, cone, torus or sphere, fitted on it alone within `exact`)
    holds all the group's vertices within `exact` too. ⚠️ NOT A FLAT POLYGON ON ITS RIM: a disc triangulated without
    inner vertices has all of them on the circle its round starts from - so the group must not fit a plane within
    `exact`, unless its triangles are slivers (no higher than `sliver` times the neighbour's median side), whose own
    normal means nothing.
    """
    lab = lab.copy()
    P = m.topo.vpos
    a, b = m.ef[:, 0], m.ef[:, 1]
    mem = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        mem[l].append(i)
    tiny = {l for l, ts in mem.items() if len(ts) < small}
    if not tiny:
        return lab
    par = {l: l for l in tiny}

    def root(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    nbs = defaultdict(set)
    for k in np.nonzero(lab[a] != lab[b])[0]:
        la, lb = int(lab[a[k]]), int(lab[b[k]])
        if la in tiny and lb in tiny:
            par[root(la)] = root(lb)
        nbs[la].add(lb)
        nbs[lb].add(la)
    groups = defaultdict(list)
    for l in tiny:
        groups[root(l)].append(l)
    surf = {}

    def surface(h):
        """the distance function of h's own surface within `exact`, or None"""
        if h not in surf:
            ts = np.array(mem[h])
            V = P[np.unique(m.tv[ts])]
            best = (exact, None)
            for d, f in _surfaces(m, ts):
                if d < best[0]:
                    best = (d, f)
            if best[1] is None:
                p = _exact_round(m, ts, exact, _nb_axes(m, mem, nbs, h, exact))
                if p is not None:
                    best = (0.0, lambda X, p=p: np.abs(p.dist(X)))
            surf[h] = best[1]
        return surf[h]
    h_tri = 2.0 * m.area / np.maximum(m.lmax, 1e-12)
    owner = {}      # tiny face -> the host it went to
    sag = {}        # host -> how far its own facets' middles stand off its surface

    def place(g):
        """the faces g, together, to a host that holds them; True if they went"""
        ts = np.array([i for l in g for i in mem[l]])
        V = P[np.unique(m.tv[ts])]
        hosts = sorted({owner.get(x, x) for l in g for x in nbs[l]} - set(g), key=lambda x: -len(mem[x]))
        hosts = [x for x in hosts if x not in tiny and len(mem[x]) >= host]
        if not hosts:
            return False
        ctr = V.mean(axis=0)
        flat = len(V) < 4 or float(np.abs((V - ctr) @ np.linalg.svd(V - ctr, full_matrices=False)[2][2]).max()) < exact
        for x in hosts:
            f = surface(x)
            if f is None or float(f(V).max()) >= exact:
                continue
            if flat and float(h_tri[ts].max()) > sliver * float(np.median(m.size[mem[x]])):
                continue
            # ⚠️ ...NOR A FACE WITH NO VERTEX INSIDE. On a coarse mesh a true small face has all its vertices on its
            # border, so on its neighbour's surface too: p06's crossed holes, 59 walls and strips of 1-19 triangles
            # into the cylinders around them, 68 -> 9 faces, 98 -> 36% of the area whole. Their middles stand off it;
            # the needles' middles no further than the host's own facets' (its chords' sag).
            if x not in sag:
                sag[x] = float(f(m.cent[np.asarray(mem[x])]).max())
            if float(f(m.cent[ts]).max()) > 1.5 * sag[x] + exact:
                continue
            lab[ts] = x
            for l in g:
                owner[l] = x
            return True
        return False
    # (a group that mixes two surfaces' needles - the tangent line's - fails whole: then face by face, until none
    # moves, each now beside the hosts its neighbours went to)
    left = []
    for g in groups.values():
        if not place(g):
            left += [l for l in g]
    moved = True
    while moved and left:
        moved = False
        for l in list(left):
            if place([l]):
                left.remove(l)
                moved = True
    # ⚠️ ...AND THE PIECES OF THE ROUND THE BAND PARTED ARE ONE FACE. p25's top rim torus came out in four faces of
    # 3573, 1361, 92 and 92 triangles, all on it within 1.3e-6: merge_fitted's "round" turns them away, the needles
    # turning from it over 5% of the area. Two neighbours of `host` triangles at least, neither flat nor on a plane,
    # cylinder or cone within `exact`, join if one torus or sphere holds all their vertices within `exact`.
    mem = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        mem[l].append(i)
    big = {l for l, ts in mem.items() if len(ts) >= host}
    nbs = defaultdict(set)
    pairs = set()
    for k in np.nonzero(lab[a] != lab[b])[0]:
        la, lb = int(lab[a[k]]), int(lab[b[k]])
        nbs[la].add(lb)
        nbs[lb].add(la)
        if la in big and lb in big:
            pairs.add((min(la, lb), max(la, lb)))
    rnd, axes = {}, {}

    def round_face(x):
        if x not in rnd:
            ts = np.array(mem[x])
            V = P[np.unique(m.tv[ts])]
            ctr = V.mean(axis=0)
            axes[x] = _nb_axes(m, mem, nbs, x, exact)
            if float(np.abs((V - ctr) @ np.linalg.svd(V - ctr, full_matrices=False)[2][2]).max()) < exact or \
                    min(d for d, _ in _surfaces(m, ts)) < exact:
                rnd[x] = None
            else:
                rnd[x] = _exact_round(m, ts, exact, axes[x])
        return rnd[x]
    par = {}

    def top(x):
        while par.get(x, x) != x:
            x = par[x]
        return x
    for la, lb in sorted(pairs, key=lambda t: -len(mem[t[0]]) - len(mem[t[1]])):
        ra, rb = top(la), top(lb)
        if ra == rb or round_face(la) is None or round_face(lb) is None:
            continue
        ts = np.array(sorted(set(mem[ra]) | set(mem[rb])))
        if _exact_round(m, ts, exact, axes[la] + axes[lb]) is None:
            continue
        par[ra] = rb
        mem[rb] = ts.tolist()
    if par:
        lab = np.array([top(int(l)) for l in lab.tolist()])
    return lab


def _nb_axes(m, mem, nbs, x, exact):
    """the axes the faces around face x give a torus on x: a cylinder's or cone's (direction, point) and a plane's
    normal (direction, None) - each one's own surface within `exact`"""
    P = m.topo.vpos
    out = []
    for y in nbs.get(x, ()):
        ts = np.asarray(mem[y])
        if len(ts) < AXIAL_TRIS:
            continue
        for d, f in _surfaces(m, ts):
            if d >= exact:
                continue
            p = getattr(f, "prim", None)
            if p is not None and getattr(p, "axis", None) is not None:
                out.append((np.asarray(p.axis, float), np.asarray(p.center, float)))
            elif p is None:
                V = P[np.unique(m.tv[ts])]
                out.append((np.linalg.svd(V - V.mean(axis=0), full_matrices=False)[2][2], None))
    return out


def _exact_round(m, ts, exact, axes=()):
    """
    The torus or sphere that holds all the vertices of the triangles ts within `exact` (mm), or None - fitted straight
    on them, without _round_prim's check of the facets: absorb_bands looks for the needles turning 30 degrees from it.
    The axis read off the normals with the slivers weighed down, as _axial_fit does, then scanned - and then the axes
    of the faces around (`axes`, _nb_axes): a CAD round is coaxial with the cylinder or cone it runs along, or turns
    about the normal of the plane it is tangent to. p25's top rim torus is needles only (triangle quality 0.09-0.3):
    no axis off its normals at all, while its cylinder r 30 next to it gives it within 1.4e-6.
    """
    ts = np.asarray(ts)
    memo = m.__dict__.setdefault("_round_memo", {})
    key = (float(exact), ts.tobytes(), len(axes))
    if key in memo:
        return memo[key]
    P = m.topo.vpos
    V = P[np.unique(m.tv[ts])]
    T = P[m.tv[ts]]
    e2 = sum(np.einsum("ij,ij->i", T[:, i] - T[:, j], T[:, i] - T[:, j]) for i, j in ((0, 1), (1, 2), (2, 0)))
    q = np.clip(4.0 * math.sqrt(3.0) * m.area[ts] / np.maximum(e2, 1e-300), 0.0, 1.0)
    Wq = m.area[ts] * q * q
    if Wq.sum() <= 1e-12 * max(m.area[ts].sum(), 1e-300):
        Wq = m.area[ts]

    def on_axis(ax):
        a_, c_ = ax
        a_ = a_ / max(np.linalg.norm(a_), 1e-300)
        if c_ is None:      # (a plane's normal: the axis through the centre of the vertices' circles across it)
            u_ = np.cross(a_, [1.0, 0.0, 0.0] if abs(a_[0]) < 0.9 else [0.0, 1.0, 0.0])
            u_ /= np.linalg.norm(u_)
            w_ = np.cross(a_, u_)
            try:
                cx, cy, _ = R.taubin_circle(V @ u_, V @ w_)
            except Exception:
                return []
            c_ = cx * u_ + cy * w_
        return [R._torus_on_axis(V, (a_, np.asarray(c_, float)))]
    out = None
    fits = [lambda: [R.fit_torus(m.cent[ts], m.N[ts], Wq)], lambda: [R.fit_sphere(V)],
            lambda: list(_torus_scan(m.cent[ts], m.N[ts], Wq, V))]
    fits += [lambda ax=ax: on_axis(ax) for ax in axes]
    for f_ in fits:
        try:
            ps = f_()
        except Exception:
            continue
        for p in ps:
            try:
                p = R.lm_refine(p, V, stall=True) if p is not None else None
                d = np.abs(p.dist(V)) if p is not None else None
            except Exception:
                d = None
            if d is not None and np.isfinite(d).all() and float(d.max()) < exact:
                out = p
                break
        if out is not None:
            break
    memo[key] = out
    return out


def merge_fitted(m, lab, kind, tol=FIT_TOL, only=None, around=True):
    """
    Faces next to each other that are one plane ("plane"), one cylinder or cone ("axial") or one torus or sphere
    ("round", see _round_fit) together - every vertex of
    both within `tol` of the surface fitted to them - become one face: the exporter's vertices lie ON the CAD's surface,
    what the triangles between them do doesn't matter. A plane cut into flat patches with slivers between (their far
    vertex a micron off the plane, turning a degree) was parted at every sliver: test12, a 558 mm2 plane in 8 faces.
    A plane: each face's own mean normal within PLANE_NANG of the plane's too (without it a narrow round's strip, which
    fits a plane, went into its neighbour: faces lost). A cylinder or cone: both faces of AXIAL_TRIS triangles at least
    (any one or two facets fit a cylinder). The six measured, from 4941 mm of false contours: planes -355 mm, nothing
    caught lost, 10 faces more whole (test10 79 -> 84% of the area, test12 73 -> 76%); cylinders and cones -323 mm
    more, 0.2% of the CAD edges' length lost, test10 99 -> 106 faces whole. (Spheres: 1 face less, 170 mm false less;
    a looser tol, or no minimum of triangles, lost 20-60 faces. A height-field polynomial for the free-form faces of
    test12/14, degree 2-4: 180 mm false less, but test12 0.7% of the area whole less, test4 3 faces with degree 4)
    `only`: pairs with one of these faces; `around`: a torus' axis scanned over the faces around too, if the pair's
    own fit finds none.
    """
    P = m.topo.vpos
    a, b = m.ef[:, 0], m.ef[:, 1]
    tris = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        tris[l].append(i)
    verts = {l: np.unique(m.tv[ts]) for l, ts in tris.items()}

    def tilt(x, n):
        ts = np.array(tris[x])
        nm = (m.N[ts] * m.area[ts][:, None]).sum(axis=0)
        nm /= max(np.linalg.norm(nm), 1e-300)
        return math.degrees(math.acos(min(1.0, abs(float(nm @ n)))))

    def fit(la, lb, vs):
        """the largest distance of the vertices from the surface fitted to both faces (inf: not one surface)"""
        V = P[vs]
        if kind == "plane":
            ctr = V.mean(axis=0)
            n = np.linalg.svd(V - ctr, full_matrices=False)[2][2]
            r = float(np.abs((V - ctr) @ n).max())
            return r if r < tol and tilt(la, n) <= PLANE_NANG and tilt(lb, n) <= PLANE_NANG else math.inf
        ts = np.array(tris[la] + tris[lb])
        if kind == "round":
            r = _round_fit(m, ts, V)
            if math.isinf(r) and around:
                ctx = np.array(sorted(set().union(*(tris[x] for x in ring[la] | ring[lb] | {la, lb}))))
                r = _round_fit(m, ts, V, ctx)
            return r
        try:
            p = R.fit_axial(V, m.N[ts], m.area[ts], shallow=True)
            if p is not None:
                p = R.lm_refine(p, V, stall=True)
        except Exception:
            p = None
        return float(np.abs(p.dist(V)).max()) if p is not None else math.inf

    small = 1 if kind == "plane" else AXIAL_TRIS
    ring = defaultdict(set)     # the faces across a smooth edge
    for k in np.nonzero((lab[a] != lab[b]) & ~m.sharp)[0]:
        ring[int(lab[a[k]])].add(int(lab[b[k]])); ring[int(lab[b[k]])].add(int(lab[a[k]]))
    pairs = set()
    for k in np.nonzero((lab[a] != lab[b]) & ~m.sharp)[0]:
        la, lb = int(lab[a[k]]), int(lab[b[k]])
        if min(len(tris[la]), len(tris[lb])) >= small and (only is None or la in only or lb in only):
            pairs.add((min(la, lb), max(la, lb)))
    cand = []
    for la, lb in pairs:
        r = fit(la, lb, np.union1d(verts[la], verts[lb]))
        if r < tol:
            cand.append((r, la, lb))
    if not cand:
        return lab
    cand.sort()     # (the closest fits first; each merge fitted again on the faces as they are by then)
    par = {}

    def find(x):
        while par.get(x, x) != x:
            x = par[x]
        return x

    for _, la, lb in cand:
        ra, rb = find(la), find(lb)
        if ra == rb:
            continue
        vs = np.union1d(verts[ra], verts[rb])
        if fit(ra, rb, vs) >= tol:
            continue
        par[ra] = rb
        verts[rb] = vs
        tris[rb] = tris[rb] + tris[ra]
    if not par:
        return lab
    return np.array([find(int(l)) for l in lab.tolist()])


def _chord_axial(m, ts, V, p, tol=FIT_TOL):
    """
    (cylinder or cone, sag) if the vertices V of the triangles ts lie on one within tol but for some inside it by its
    chords' sag at most - else None. A coarse mesh's cylinder is a polygon: its corners on the surface, and where
    another face cuts its facets the new vertices are on the chords, inside: test17's knob, an OpenSCAD 47-gon r 21.5
    cut by its flutes and its fillet, vertices 45 microns in - in 50 faces. Fitted again without the vertices inside,
    CHORD_ON of them on it; the sag from the facets' widest chord across the axis, the polygon's step no more than
    CHORD_STEP degrees.
    """
    try:
        for _ in range(3):
            d = p.dist(V)
            on = d > -tol
            if on.all() or on.mean() < CHORD_ON:
                break
            p = R.lm_refine(p, V[on], stall=True)
            if p is None or getattr(p, "kind", None) != "axial":
                return None
    except Exception:
        return None
    d = p.dist(V)
    on = np.abs(d) < tol
    if not np.isfinite(d).all() or on.mean() < CHORD_ON or float(d.max()) >= tol:
        return None
    sg = _chord_sag(m, ts, p)
    if sg <= 0 or float(d.min()) <= -(sg + tol):
        return None
    # (the corners on CHORD_RULINGS rulings at least: two planes at 15 degrees have their three edges on a cylinder
    # and the rest inside it - test12's, two CAD faces each)
    u = np.cross(p.axis, [1.0, 0.0, 0.0] if abs(p.axis[0]) < 0.9 else [0.0, 1.0, 0.0])
    u /= np.linalg.norm(u)
    w = np.cross(p.axis, u)
    X = V[on] - p.center
    th = np.degrees(np.arctan2(X @ w, X @ u))
    return (p, sg) if len(np.unique(np.round(th / CHORD_RULE_DEG))) >= CHORD_RULINGS else None


def _chord_sag(m, ts, p):
    """how far inside the cylinder or cone p the chords of the triangles ts may lie: c^2 / 8r of the widest across the
    axis - 0 if that is a step of over CHORD_STEP degrees (a polygon of a few sides: planes)"""
    T = m.topo.vpos[m.tv[np.asarray(ts)]]
    E = np.concatenate([T[:, 1] - T[:, 0], T[:, 2] - T[:, 1], T[:, 0] - T[:, 2]])
    c = float(np.linalg.norm(E - np.outer(E @ p.axis, p.axis), axis=1).max())
    rad = max(float(p.r0), 1e-9)
    return 0.0 if c / rad > math.radians(CHORD_STEP) else c * c / (8.0 * rad)


def _round_fit(m, ts, V, ctx=None):
    """
    The largest distance of the vertices V from the torus or sphere fitted to the triangles ts (inf: neither) - and the
    facets turning from it by GROW_ANG at most, all but GROW_OFF of their area: a plane triangulated without inner
    vertices has them all on its border (a bar's top disc, on the circle its rim's round starts from, fitted that
    round's torus within 2e-6 mm). A round's strips are cut where the exporter's density changes: BRepMesh left a boss's
    tori in 40-52 faces, coarse lathe and slot rounds in 10-30 (synthetic parts: 1820 mm of false contours less of
    2240, the six measured the same). ctx: refit's axis failed, try _torus_scan's too - on the faces' own facets and
    on those of the faces around them (a coarse round's facets turn 20 degrees from its surface: their axis is off).
    With ROUND_PASSES, synthetic parts 1795 -> 1224 mm false, a coarse lathe round 87 -> 100% whole; the six the same
    but test12 5 mm false less and two tiny cylinders (1 and 0.2 mm2) in one torus, 8 s more on test12, 11 on test14.
    """
    return _round_prim(m, ts, V, ctx)[0]


def _round_prim(m, ts, V, ctx=None, centred=False):
    """(largest distance of V, the torus or sphere) - _round_fit's best surface; (inf, None) if none. centred: the
    axis read on the points centred too (_revolution_axis; settle_borders only - everywhere, a crossed hole's saddle
    fitted a torus and kept its crumbs: p06 34 mm false more)"""
    best = (math.inf, None)
    fits = [lambda: R.fit_torus(m.cent[ts], m.N[ts], m.area[ts]), lambda: R.fit_sphere(V)]
    if centred:
        fits.append(lambda: R._torus_on_axis(m.cent[ts], _revolution_axis(m.cent[ts], m.N[ts], m.area[ts])))
    if ctx is not None:     # (refit's axis failed: scan, on the faces' own facets and with the faces around)
        for x in (ts, ctx):
            fits += [lambda p=p: p for p in _torus_scan(m.cent[x], m.N[x], m.area[x], V)]
    for f_ in fits:
        try:
            p = f_()
            if p is None:
                continue
            p = R.lm_refine(p, V, stall=True)
            d = np.abs(p.dist(V))
            if not np.isfinite(d).all():
                continue
            off = np.abs(np.einsum("ij,ij->i", p.normal_at(m.cent[ts]), m.N[ts])) < math.cos(math.radians(GROW_ANG))
            if float(m.area[ts][off].sum()) <= GROW_OFF * float(m.area[ts].sum()) and float(d.max()) < best[0]:
                best = (float(d.max()), p)
        except Exception:
            pass
    return best


def _revolution_axis(P, N, W):
    """
    refit.revolution_axis on the points centred and scaled: its system mixes p x n (tens of mm) with n (one), and
    the smallest singular vector leans to the big column. test17's flange round (R 47, r 3, around the z axis 18 mm
    under the points' mean) came 15 degrees off - no torus; centred, within 2e-6 mm
    """
    w = np.maximum(W, 1e-12)
    ctr = (P * w[:, None]).sum(axis=0) / w.sum()
    s = float(np.sqrt((w * ((P - ctr) ** 2).sum(axis=1)).sum() / w.sum()))
    if not s > 0:
        return None
    q = R.revolution_axis((P - ctr) / s, N, W)
    return None if q is None else (q[0], q[1] * s + ctr)


def _torus_scan(P, N, W, V, steps=90):
    """
    A narrow sector of a torus is nearly a cylinder: refit's revolution_axis() then takes the sector's own generator
    for the axis (p05's coarse lathe round, 12 degree sectors: no torus). The true axis lies in the span of the two
    least singular vectors of the same system: the three whose tori fit the vertices V best, best first.
    """
    A = np.column_stack([np.cross(P, N), -N]) * np.sqrt(np.maximum(W, 1e-12))[:, None]
    try:
        Vt = np.linalg.svd(A, full_matrices=False)[2]
    except np.linalg.LinAlgError:
        return []
    if len(Vt) < 4:         # (fewer facets than unknowns: any axis)
        return []
    out = []
    for t in np.linspace(0.0, math.pi, steps, endpoint=False):
        v = math.cos(t) * Vt[-1] + math.sin(t) * Vt[-2]
        mm, g = v[:3], v[3:]
        nm = float(np.linalg.norm(mm))
        if nm < 1e-9:
            continue
        a = mm / nm
        p = R._torus_on_axis(V, (a, -np.cross(a, g / nm)))
        if p is not None:
            out.append((p.rms, t, p))
    out.sort(key=lambda x: x[0])
    keep = []     # the three best minima, 10 degrees apart at least
    for _, t, p in out:
        if all(min(abs(t - u), math.pi - abs(t - u)) > math.radians(10) for u, _ in keep):
            keep.append((t, p))
        if len(keep) == 3:
            break
    return [p for _, p in keep]


def _join_small(m, lab, tol=SMALL_TOL, fold=SMALL_FOLD, min_verts=SMALL_VERTS):
    """
    Faces too small to fit on their own (under AXIAL_TRIS triangles), next to each other across folds of `fold`
    degrees at most, become one face where together they are one cylinder or cone - `min_verts` vertices at least,
    all within `tol` - and no plane: a coarse band of quads and fans, each its own flat (test9: 3 faces of 3
    triangles, 192 mm2, on a cylinder within 5e-7 mm).
    """
    P = m.topo.vpos
    a, b = m.ef[:, 0], m.ef[:, 1]
    cnt = defaultdict(int)
    for l in lab.tolist():
        cnt[l] += 1
    small = {l for l, n in cnt.items() if n < AXIAL_TRIS}
    k = np.nonzero((lab[a] != lab[b]) & ~m.sharp & (m.ang < fold))[0]
    par = {l: l for l in small}

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for x, y in zip(lab[a[k]].tolist(), lab[b[k]].tolist()):
        if x in small and y in small:
            par[find(x)] = find(y)
    groups = defaultdict(list)
    for l in small:
        groups[find(l)].append(l)
    lab = lab.copy()
    for r, ls in groups.items():
        if len(ls) < 2:
            continue
        g = np.nonzero(np.isin(lab, ls))[0]
        if len(np.unique(m.tv[g])) < min_verts:
            continue
        s = _surfaces(m, g, scan=True)
        if s[0][0] >= FIT_TOL and len(s) > 1 and s[1][0] < tol:
            lab[g] = r
    return lab


def grow_axial(m, lab, tol=FIT_TOL, ang=GROW_ANG):
    """
    A curved face grows over its neighbours on ITS OWN cylinder or cone: the face of AXIAL_TRIS triangles or more
    that one holds within `tol` (and no plane), the largest first, takes each neighbour - of any size - whose
    vertices all lie on that surface within `tol` and whose triangles turn from it by `ang` degrees at most; the
    surface fitted again on what it grew to, from where it was. ⚠️ NOT merge_fitted's pairs: that fits each two
    faces again, the axis read off their normals - on a coarse wall the facets' normals span a few degrees, and the
    axis came out wrong (test9's lettered wall, r 271 mm: one face of 437 mm2 in 31, single fans of 1-90 triangles
    between the letters, each pair "a" cylinder r 444 tilted 18 degrees, or none). The surface of the largest one
    holds them all within 2e-5 mm.
    """
    P = m.topo.vpos
    a, b = m.ef[:, 0], m.ef[:, 1]
    lab = _join_small(m, lab)
    tris = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        tris[l].append(i)
    nb = defaultdict(set)
    k = np.nonzero((lab[a] != lab[b]) & ~m.sharp)[0]
    for x, y in zip(lab[a[k]].tolist(), lab[b[k]].tolist()):
        nb[x].add(y)
        nb[y].add(x)
    cos_ang = math.cos(math.radians(ang))
    sag = {}                         # id(surface) -> how far inside its chords may lie (_chord_axial)

    def surface(ts, start=None):
        V = P[np.unique(m.tv[ts])]
        try:
            p = start if start is not None else R.fit_axial(V, m.N[ts], m.area[ts], shallow=True)
            p = R.lm_refine(p, V, stall=True) if p is not None else None
        except Exception:
            return None
        if p is None or getattr(p, "kind", None) != "axial":
            return None
        d = np.abs(p.dist(V))
        if np.isfinite(d).all() and float(d.max()) < tol:
            sag[id(p)] = _chord_sag(m, ts, p)
            return p
        q = _chord_axial(m, ts, V, p, tol)
        if q is not None:
            sag[id(q[0])] = q[1]
            return q[0]
        return None

    def lies_on(p, ts):
        ts = np.asarray(ts)
        d = p.dist(P[np.unique(m.tv[ts])])
        if float(d.max()) >= tol or float(d.min()) <= -(tol + sag.get(id(p), 0.0)):
            return False
        # (by area: a sliver between a letter's outline and a far vertex has its three vertices on the surface and
        # any plane at all around its long side - test9's fans, hundreds of them, kept two faces of one r 404 wall)
        n = p.normal_at(P[m.tv[ts]].mean(axis=1))
        off = np.abs(np.einsum("ij,ij->i", n, m.N[ts])) < cos_ang
        return float(m.area[ts][off].sum()) <= GROW_OFF * float(m.area[ts].sum())

    tnb = defaultdict(list)          # triangle -> its neighbours across edges no crease marks
    for x, y in zip(a[~m.sharp].tolist(), b[~m.sharp].tolist()):
        tnb[x].append(y)
        tnb[y].append(x)

    def take_part(l, p, mine, x):
        """the triangles of a free-form neighbour x (no plane, cylinder or cone holds it within SPLIT_TOL) that lie on
        the surface p within FREE_TOL, joined to the face l, if the triangles change across where they part from the
        rest of x (TAKE_TESS; split_fitted asks FREE_TESS of its free-form rest): test9's rim over the lettering, six coarse facets of
        the r 404 wall in one face with the lip's chord wall beside them, 5.4 degrees apart"""
        ts = tris[x]
        if len(ts) < SPLIT_TRIS or fits_any(ts, SPLIT_TOL):
            return None
        ts = np.asarray(ts)
        vs = np.unique(m.tv[ts])
        ok = np.zeros(len(P), bool)
        ok[vs[np.abs(p.dist(P[vs])) < FREE_TOL]] = True
        n = p.normal_at(P[m.tv[ts]].mean(axis=1))
        on = ok[m.tv[ts]].all(axis=1) & (np.abs(np.einsum("ij,ij->i", n, m.N[ts])) >= cos_ang)
        cand = set(ts[on].tolist())
        if not cand or len(cand) == len(ts):
            return None
        mineset = set(mine)
        st = [t for t in cand if any(y in mineset for y in tnb[t])]
        part = set(st)
        while st:
            for y in tnb[st.pop()]:
                if y in cand and y not in part:
                    part.add(y)
                    st.append(y)
        # (even most of x: test17's knob, a band of needles round each slot with the slot's blends - the cylinder
        # part the most of it, 31 mm long)
        if not part:
            return None
        inP = np.zeros(len(lab), bool)
        inP[list(part)] = True
        inX = lab == x
        bd = (inP[a] != inP[b]) & inX[a] & inX[b]
        tb = float((m.tess[bd] * m.len[bd]).sum() / m.len[bd].sum()) if bd.any() else 0.0
        # (or alike triangles, but the rest turning away at once: test17's chord walls, every vertex on the cylinder,
        # the slot's blend beside them 7.8 degrees off)
        if tb < TAKE_TESS and not (bd.any() and float((m.ang[bd] * m.len[bd]).sum() / m.len[bd].sum()) >= TAKE_ANG):
            return None
        # (alike triangles across - under FREE_TESS - only if x is no torus or sphere either: a box's corner sphere
        # lies on its edge rounds' cylinders within a micron along the seam, and gave them a strip)
        if tb < FREE_TESS and _round_fit(m, ts, P[vs]) < tol:
            return None
        # (and what the part cuts off from the rest of x, if it lies on the surface too: test17's knob, a facet of two
        # needles 37 mm tall left in a slot's wall when the knob took the triangle that tied them - a vertex 4 microns
        # inside, on a chord - and beyond them the knob's foot by that slot, out of reach)
        rest = set(ts.tolist()) - part
        pieces = []
        while rest:
            st = [rest.pop()]
            c = [st[0]]
            while st:
                for y in tnb[st.pop()]:
                    if y in rest and lab[y] == x:
                        rest.discard(y)
                        st.append(y)
                        c.append(y)
            pieces.append(c)
        if len(pieces) > 1:
            pieces.sort(key=len)
            for c in pieces[:-1]:
                if lies_on(p, c):
                    part |= set(c)
        # (a part TAKE_GROW times the face's triangles or more: only if the union is a cylinder or cone within
        # TAKE_EXACT, or the rest turns away TAKE_TURN degrees. A fragment of a free-form face, a few rulings any
        # cylinder fits, took the face it came from: p19's extruded B-spline, r 20 +- 0.15, 4-7 triangles taking
        # 44-369 of it within FREE_TOL of r 18-19, the union within 1.5e-4..1.1e-3. Without TAKE_TURN test14 lost a
        # B-spline of 82 triangles that a fragment of 7 carved out of a merged face, its rest 4.8 degrees off.
        # Measured: synthetic parts 884 -> 847 mm false, p19 fine whole, test14 2803 -> 2786 mm; the rest the same)
        if len(part) >= TAKE_GROW * len(mine) and not (bd.any() and float((m.ang[bd] * m.len[bd]).sum() / m.len[bd].sum()) >= TAKE_TURN):
            u = np.asarray(list(mine) + sorted(part))
            V = P[np.unique(m.tv[u])]
            q2 = _axial_fit(m, u, V)
            if q2 is None or float(np.abs(q2.dist(V)).max()) >= TAKE_EXACT:
                return None
        return sorted(part)

    def holds(ts):
        """a fit of its own holds the triangles ts too - what _surfaces will read, the hints' kind: test10's face of
        14 triangles took 3 more within 5e-3 of its cylinder, read on its own at 5.5e-3 it went a sphere"""
        u = np.asarray(ts)
        V = P[np.unique(m.tv[u])]
        q2 = _axial_fit(m, u, V)
        if q2 is None:
            return False
        # (or a polygon's, its chords inside by their sag: _chord_axial)
        return float(np.abs(q2.dist(V)).max()) < tol or _chord_axial(m, u, V, q2, tol) is not None

    def fits_any(ts, t):
        return any(r < t for r, _ in _surfaces(m, np.asarray(ts)))

    seeds = []
    for l, ts in tris.items():
        if len(ts) < AXIAL_TRIS or not nb[l]:
            continue
        s = _surfaces(m, ts)
        if s[0][0] < tol:
            continue        # (a plane: merge_fitted's)
        p = surface(ts)
        if p is not None:
            seeds.append((-float(m.area[ts].sum()), l, p))
    seeds.sort(key=lambda q: q[:2])
    par = {}

    def find(x):
        while par.get(x, x) != x:
            x = par[x]
        return x

    for _, l, p in seeds:
        if find(l) != l:
            continue
        mine = list(tris[l])
        todo = set(nb[l])
        seen = {l}
        late, retried = [], False
        while todo or (late and not retried):
            if not todo:
                # ⚠️ ONCE MORE, THE ONES ITS OWN FIT REFUSED, ON ALL IT GREW TO: on part of an arc the axis read off the
                # normals can be anywhere (test9's r 271 wall: a 34 mm2 facet, vertices on it to 1e-5, refused at
                # 1669 triangles - the fit 6.4 mm off - and fine at 2102). Which neighbour came first decided it.
                todo, retried = {x for x in late if find(x) == x}, True
                seen -= todo
            x = todo.pop()
            if x in seen or find(x) != x:
                continue
            seen.add(x)
            if not lies_on(p, tris[x]):
                part = take_part(l, p, mine, x)
                if part and not holds(mine + part):
                    late.append(x)      # (the same partial-arc axis as below: once more at the end)
                elif part:
                    mine += part
                    pset = set(part)
                    tris[x] = [t for t in tris[x] if t not in pset]
                    lab[part] = l
                    # (and the faces the part touches, on the far side of x: theirs to try too)
                    todo |= {find(int(lab[y])) for t in part for y in tnb[t]} - seen
                continue
            q = surface(mine + tris[x], start=p)
            if q is None:
                continue
            if not holds(mine + tris[x]):
                late.append(x)
                continue
            p = q
            par[x] = l
            mine += tris[x]
            todo |= nb[x] - seen
    if not par:
        return lab
    return np.array([find(int(x)) for x in lab.tolist()])


def _axial_fit(m, g, V, tol=FIT_TOL):
    """
    The cylinder or cone through the triangles g's vertices V (refit's fit_axial, refined on V), or None.
    ⚠️ THE NORMALS WEIGHED BY THE TRIANGLE'S SHAPE TOO: a sliver between a letter's outline and a far vertex has
    any plane at all around its long side - test9's r 404 wall, 770 triangles mostly slivers, read as nothing
    (0.22 mm) though its vertices lie on the cylinder within 2e-4. ⚠️ AND WHERE THE NORMALS CAN'T TELL THE AXIS,
    SCANNED: a cone band of a few facets has its normals on a short arc, and the cone's axis is anywhere in the
    plane of their mean and of the axis across their spread (the cylinder's); a few dozen axes in that plane, the
    closest refined (test9's coarse 45-degree chamfers, 19 facets of 147 mm2: 2.5e-2 mm read, 4e-7 scanned).
    Only on a few hundred vertices: the coarse faces it is for.
    """
    T = m.topo.vpos[m.tv[g]]
    e2 = sum(np.einsum("ij,ij->i", T[:, i] - T[:, j], T[:, i] - T[:, j]) for i, j in ((0, 1), (1, 2), (2, 0)))
    q = np.clip(4.0 * math.sqrt(3.0) * m.area[g] / np.maximum(e2, 1e-300), 0.0, 1.0)
    W = m.area[g] * q * q
    if W.sum() <= 1e-12 * max(m.area[g].sum(), 1e-300):
        W = m.area[g]

    def done(p):
        try:
            p = R.lm_refine(p, V, stall=True) if p is not None else None
        except Exception:
            return None, math.inf
        if p is None or getattr(p, "kind", None) != "axial":
            return None, math.inf
        d = np.abs(p.dist(V))
        return (p, float(d.max())) if np.isfinite(d).all() else (None, math.inf)
    try:
        best, r = done(R.fit_axial(V, m.N[g], W, shallow=True))
    except Exception:
        best, r = None, math.inf
    if r < tol or len(V) < 6 or len(V) > SCAN_VERTS:
        return best
    w = W / max(W.sum(), 1e-300)
    N = m.N[g]
    nb = (N * w[:, None]).sum(axis=0)
    D = N - nb
    sp = np.linalg.eigh((D * w[:, None]).T @ D)[1][:, 2]
    a0 = np.cross(nb, sp)
    if np.linalg.norm(nb) < 0.5 or np.linalg.norm(a0) < 1e-9:
        return best
    a0 /= np.linalg.norm(a0)
    u = nb / np.linalg.norm(nb)
    scan = []
    for beta in np.radians(np.linspace(-80.0, 80.0, 33)):
        ax = math.cos(beta) * a0 + math.sin(beta) * u
        try:
            p = R._axial_on_axis(V, ax / np.linalg.norm(ax), False, 3.0)
        except Exception:
            p = None
        if p is not None:
            scan.append((p.rms, p))
    for _, p in sorted(scan, key=lambda s: s[0])[:2]:
        p, rr = done(p)
        if rr < r:
            best, r = p, rr
    return best


def _surfaces(m, g, scan=False):
    """[(largest distance of the triangles g's vertices, distance function)]: the plane and the cylinder or cone
    fitted to them (`scan`: by _axial_fit - slivers weighed down, the cone's axis scanned where the normals can't
    tell it; for the coarse faces and the hints only. split_fitted's seeds read so parted test10's blend
    otherwise, a "sphere" hint of 17 triangles came out of it)"""
    g = np.asarray(g)
    memo = m.__dict__.setdefault("_surf_memo", {})
    key = (bool(scan), g.tobytes())     # (the same triangle sets come back from merge/split/hints: 1.4 of 8 s on test12)
    if key not in memo:
        memo[key] = _surfaces_fit(m, g, scan)
    return memo[key]


def _surfaces_fit(m, g, scan):
    P = m.topo.vpos
    V = P[np.unique(m.tv[g])]
    ctr = V.mean(axis=0)
    n = np.linalg.svd(V - ctr, full_matrices=False)[2][2]
    out = [(float(np.abs((V - ctr) @ n).max()), lambda X, c=ctr, n=n: np.abs((X - c) @ n))]
    if len(g) >= 3:
        if scan:
            p = _axial_fit(m, g, V)
        else:
            try:
                p = R.fit_axial(V, m.N[g], m.area[g], shallow=True)
                if p is not None:     # (fit_axial reads the axis off the normals: on a narrow strip microns off)
                    p = R.lm_refine(p, V, stall=True)
            except Exception:
                p = None
        if p is not None:
            d = np.abs(p.dist(V))
            if np.isfinite(d).all():
                f = lambda X, p=p: np.abs(p.dist(X))
                f.prim = p
                out.append((float(d.max()), f))
    return out


def split_fitted(m, lab, tol=FIT_TOL, part_tol=SPLIT_TOL):
    """
    The other way round from merge_fitted: a face that no plane, cylinder or cone fits (within part_tol) holds two
    CAD faces with no edge marked between them - a cylinder and the narrow plane tangent to it, two tangent cylinders
    of different radius, a cone and its plane. From SPLIT_SEEDS of its triangles a plane and a cylinder or cone are
    fitted to the seed's two rings of neighbours, and grown over every connected triangle whose vertices are within
    `tol` of them; the biggest, fitted again on all it took until it stops growing. If the rest's connected pieces
    each fit a surface too, every triangle goes to the part whose surface its vertices are closest to (the grown
    part's border was a row off where the other surface is close to it: a cone's last facets went to the plane
    beside), the parts fitted again, three times; the face is split if each part then fits its surface within
    part_tol, and the parts are tried again. The six measured, from 4263 mm of false contours: 84 faces more whole,
    0.6% more of the CAD edges' length caught, 22 mm false more (test0 86 -> 96% of the area whole, test10 86 -> 96%,
    test12 76 -> 79%). part_tol = tol: 16 faces more, but 237 mm false (test14's B-splines, flat on one side, fit a
    plane and a cone within 5 microns); the parts not settled by the closest surface: 19 faces less, 80 mm more
    false; the rest not required to fit: 2.6 m false.
    A free-form rest (a B-spline wall and the narrow round at its corner: test12's hexagonal hole, the round one row
    of facets as long as the wall is deep) is split off too if the grown part fits within FREE_TOL and the triangles
    change across its border (FREE_TESS) - unsettled, the rest's surface fits nothing to settle by. With the cylinders
    and cones refined by least squares on the vertices (lm_refine: fit_axial reads the axis off the normals, microns
    off on a strip - the true cylinders of test12 fitted to 1.2 microns median, refined to 0.09), here and in
    merge_fitted: 3087 -> 3144 faces whole, 88.8 -> 89.6% caught, 4285 -> 4224 mm false (test12 79 -> 85% of the
    area whole). (Seeds on the most elongated triangles as well: 7 faces less)
    """
    P = m.topo.vpos
    a, b = m.ef[:, 0], m.ef[:, 1]
    nb = defaultdict(list)          # triangle -> its neighbours in the same face
    for x, y in zip(a.tolist(), b.tolist()):
        if lab[x] == lab[y]:
            nb[x].append(y)
            nb[y].append(x)
    tris = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        tris[l].append(i)
    lab = lab.copy()
    nxt = int(lab.max()) + 1

    def fits(g, t):
        return any(r < t for r, _ in _surfaces(m, g))

    def chord_wall(ts):
        """one cylinder or cone but for vertices inside it by its chords' sag (_chord_axial): a coarse polygon's
        facets where another face cuts them - test17's knob came apart in its 47 sides"""
        s = _surfaces(m, ts)
        return len(s) > 1 and _chord_axial(m, ts, P[np.unique(m.tv[ts])], s[1][1].prim) is not None

    def trivial(g):
        """a part any surface fits: a strip or two of a coarse wall, as few vertices as the surface has unknowns"""
        return len(np.unique(m.tv[np.asarray(list(g))])) <= SPLIT_TRIVIAL

    def one_wall(ts, parts):
        """the whole face on one cylinder or cone within SPLIT_NEAR x tol (its axis scanned), and nothing changes across
        where the parts meet: alike triangles (Mesh.tess under SAME_TESS, mean by length)"""
        pid = np.full(len(lab), -1)
        for j, c in enumerate(parts):
            pid[list(c)] = j
        bd = (pid[a] >= 0) & (pid[b] >= 0) & (pid[a] != pid[b])
        if not bd.any() or float((m.tess[bd] * m.len[bd]).sum() / m.len[bd].sum()) >= SAME_TESS:
            return False
        s = _surfaces(m, ts, scan=True)
        return len(s) > 1 and s[1][0] < SPLIT_NEAR * tol

    def trivial_split(ts, parts):
        # ⚠️ A FEW STRIPS OF A COARSE WALL FIT A CYLINDER EACH, ALWAYS: test9's rim, one facet tall in strips 5.7 mm
        # wide, on a cylinder r 130 within 5.6e-3 (past tol), came apart in two and two strips - three rulings, three
        # unknowns. Only where the triangles don't change across: test12's tangent planes and cylinders of 5-6 coarse
        # triangles, as few vertices, part where they do (tess 0.65-2.1) - kept split, 4 of its 6 such faces right
        return all(trivial(c) for c in parts) and one_wall(ts, parts)

    def comps(sel):
        """the connected pieces of the triangles sel"""
        sel = set(sel)
        out = []
        while sel:
            s = sel.pop()
            st, c = [s], [s]
            while st:
                for y in nb[st.pop()]:
                    if y in sel:
                        sel.remove(y)
                        st.append(y)
                        c.append(y)
            out.append(c)
        return out

    def piece(s, sel):
        """the connected piece of the triangles sel holding s"""
        sel.discard(s)
        st, c = [s], [s]
        while st:
            for y in nb[st.pop()]:
                if y in sel:
                    sel.remove(y)
                    st.append(y)
                    c.append(y)
        return c

    def grow(seed, ts, vs, reg, only=None, within=None):
        """(area, triangles, which surface) - the connected triangles on the seed's side of a surface fitted to
        reg, within tol (or `within`); the biggest of the plane's and the axial's"""
        t_ = tol if within is None else within
        best = None
        for j, (r, f) in enumerate(_surfaces(m, reg)):
            if r >= t_ or (only is not None and j != only):
                continue
            ok = np.zeros(len(P), bool)
            ok[vs[f(P[vs]) < t_]] = True
            if not ok[m.tv[seed]].all():
                continue
            c = piece(seed, set(ts[ok[m.tv[ts]].all(axis=1)].tolist()))
            ar = float(m.area[c].sum())
            if best is None or ar > best[0]:
                best = (ar, c, j)
        return best

    def settle(ts, groups, iters=3):
        """each triangle to the group whose surface its vertices are closest to, the groups fitted again; their
        connected pieces"""
        ts = np.array(ts)
        cur = np.zeros(len(ts), int)
        pos = {t: i for i, t in enumerate(ts.tolist())}
        for j, g in enumerate(groups):
            for t in g:
                cur[pos[t]] = j
        X = P[m.tv[ts]].reshape(-1, 3)
        for _ in range(iters):
            D = np.full((len(ts), len(groups)), np.inf)
            for j in range(len(groups)):
                if (cur == j).any():
                    f = min(_surfaces(m, ts[cur == j]), key=lambda x: x[0])[1]
                    D[:, j] = f(X).reshape(-1, 3).max(axis=1)
            nw = D.argmin(axis=1)
            if (nw == cur).all():
                break
            cur = nw
        out = [c for j in range(len(groups)) for c in comps(ts[cur == j].tolist())]
        return sorted(out, key=lambda c: -float(m.area[c].sum()))

    def attempt(l, ts, vs, A, best):
        """the face's parts if the part grown `best` parts it (else None)"""
        for _ in range(3):      # fitted again on all it took, until it stops growing
            g = grow(best[3], ts, vs, np.array(best[1]), best[2])
            if g is None or g[0] <= best[0] + 1e-12:
                break
            best = g + (best[3],)
        if not SPLIT_PART * A <= best[0] <= (1 - SPLIT_PART) * A:
            return None
        S = set(best[1])
        rest = comps([t for t in ts.tolist() if t not in S])
        if all(fits(c, tol) for c in rest):
            groups = settle(ts, [sorted(S)] + rest)
            if trivial_split(ts, groups):
                return None
            return groups if all(fits(c, part_tol) for c in groups) else None
        d = extruded(ts) if len(ts) <= CARVE_FACE else None
        if d is not None:
            # (a coarse extrusion, its profile arcs of several radii: test12's walls along y, cylinders r 24.1, 24.3,
            # 28.7 and 2 met at 0.5-4.7 degrees, no mark between them, the triangles alike across - carved anew
            # within part_tol, not from the part grown within tol. test12 87.3 -> 89.0% of the area whole, the rest
            # identical. Carved within tol and settled: B-spline profiles in strips, test14 +200 mm false, test9's
            # letters in 8-11 pieces; without CARVE_APART test12 +55 mm, test14 +120 mm. The synthetic ribs' rounds
            # and their 0.2 mm plane, 2 facets: 96 -> 100%. The parts off the axis or loose joined into one free-form
            # part, at most CARVE_FREE of the area: test12's B-spline among four cylinders, 89.0 -> 90.1%; without the
            # cap test14 +34 mm false, a face 3/4 free-form with a few exact strips)
            parts = carve(ts, np.random.default_rng(len(ts)))
            parts, free = (None, 0) if parts is None else off_axis(*parts, d)
            if (parts is not None and len(parts) > 1 and min(len(c) for c in parts) >= CARVE_TRIS
                    and sum(trivial(c) for c in parts) <= 1 and along(parts[free:], d)
                    and sum(float(m.area[c].sum()) for c in parts[:free]) <= CARVE_FREE * A):
                return sorted(parts, key=lambda c: -float(m.area[c].sum()))
        # (a big part - SPLIT_BIG triangles - within tol: test18's cylinder of 322 triangles in a loft's face of 9600,
        # its vertices up to 2.4 microns off, past FREE_TOL)
        loose = not fits(np.array(sorted(S)), FREE_TOL)
        if loose and (len(S) < SPLIT_BIG or not fits(np.array(sorted(S)), tol)):
            return None
        inS = np.zeros(len(lab), bool)
        inS[list(S)] = True
        inF = lab == l
        bd = (inS[a] != inS[b]) & inF[a] & inF[b]
        if not bd.any() or float((m.tess[bd] * m.len[bd]).sum() / m.len[bd].sum()) < FREE_TESS * (SPLIT_LOOSE_TESS if loose else 1):
            return None
        return None if trivial_split(ts, [sorted(S)] + rest) else [sorted(S)] + rest

    def extruded(ts):
        """the direction most facets' normals are square to (EXTRUDE_SHARE of the area within EXTRUDE_ANG), else
        None: a profile swept along it (a facet across non-adjacent rulings tilts)"""
        N = m.N[ts]
        d = np.linalg.svd(N * np.sqrt(m.area[ts])[:, None], full_matrices=False)[2][-1]
        ok = np.abs(N @ d) < np.sin(np.radians(EXTRUDE_ANG))
        return d if float(m.area[ts][ok].sum()) >= EXTRUDE_SHARE * float(m.area[ts].sum()) else None

    def along(groups, d):
        """every group's own surface swept along d: a cylinder's or cone's axis, a plane square to it"""
        lim = np.sin(np.radians(EXTRUDE_AXIS))
        for g in groups:
            r, f = min(_surfaces(m, np.array(g)), key=lambda x: x[0])
            p = getattr(f, "prim", None)
            if p is None:
                n = np.linalg.svd(P[np.unique(m.tv[g])] - P[np.unique(m.tv[g])].mean(0), full_matrices=False)[2][2]
                if abs(float(n @ d)) > lim:
                    return False
            elif float(np.linalg.norm(np.cross(np.asarray(p.axis, float), d))) > lim:
                return False
        return True

    def off_axis(parts, n, d):
        """(parts, k): carve's parts (n[j] carved pieces in parts[j]) with those off d or fitting past FREE_TOL joined
        where they touch, first, k of them joins of two pieces or more - one free-form face between a profile's arcs,
        carved in strips"""
        off = [j for j, g in enumerate(parts)
               if n[j] > 1 or not along([g], d) or min(r for r, _ in _surfaces(m, np.array(sorted(g)))) > FREE_TOL]
        pid = {t: j for j in off for t in parts[j]}
        up = {j: j for j in off}

        def root(x):
            while up[x] != x:
                x = up[x]
            return x
        for t, j in pid.items():
            for y in nb[t]:
                k = pid.get(y)
                if k is not None and root(k) != root(j):
                    up[root(k)] = root(j)
        joined = defaultdict(list)
        for j in off:
            joined[root(j)].append(j)
        many = {r for r, js in joined.items() if sum(n[j] for j in js) > 1}
        free = [sum((parts[j] for j in joined[r]), []) for r in many]
        return free + [g for j, g in enumerate(parts) if j not in up or root(j) not in many], len(free)

    def carve(c, rng):
        """(parts, n): the triangles c in parts each fitting a plane, cylinder or cone within tol - the biggest grown
        from seeds first, then the pieces left over, CARVE_MAX at most - and how many pieces each part joins (two
        fitting one surface within tol); None if a piece grows nothing"""
        parts, work, bits = [], [np.array(sorted(c))], []
        while work:
            g = work.pop()
            if len(g) < CARVE_TRIS:
                bits.append(g.tolist())
                continue
            if fits(g, part_tol):
                parts.append(g.tolist())
                continue
            if len(parts) + len(work) + 2 > CARVE_MAX:
                return None
            vs_g = np.unique(m.tv[g])
            inG = set(g.tolist())
            best = None
            for s in (g if len(g) <= SPLIT_SEEDS else rng.choice(g, SPLIT_SEEDS, replace=False)).tolist():
                reg = {s}
                fr = [s]
                for _ in range(2):
                    fr = [y for x in fr for y in nb[x] if y in inG and y not in reg and not reg.add(y)]
                if len(reg) < 3:
                    continue
                q = grow(s, g, vs_g, np.array(sorted(reg)), within=part_tol)
                if q is not None and (best is None or q[0] > best[0]):
                    best = q + (s,)
            if best is None:          # (nothing grows on it: leftovers for the parts beside)
                bits.append(g.tolist())
                continue
            for _ in range(3):
                q = grow(best[3], g, vs_g, np.array(best[1]), best[2], within=part_tol)
                if q is None or q[0] <= best[0] + 1e-12:
                    break
                best = q + (best[3],)
            S_ = set(best[1])
            if len(S_) == len(g):
                parts.append(g.tolist())
                continue
            parts.append(sorted(S_))
            work += [np.array(sorted(x)) for x in comps([t for t in g.tolist() if t not in S_])]
        # (leftovers of a triangle or two to the part beside them along the longest border, if it still fits: the
        # last facets of an arc whose part grew a row short)
        pid = {t: j for j, c_ in enumerate(parts) for t in c_}
        own_bits = set()
        for bit in bits:
            share = defaultdict(float)
            for t in bit:
                for e in m.t_edges[t]:
                    o = int(a[e]) if int(b[e]) == t else int(b[e])
                    if o in pid:
                        share[pid[o]] += m.len[e]
            j = max(share, key=share.get) if share else None
            if j is None or not fits(np.array(sorted(parts[j] + bit)), tol):
                if len(bit) >= CARVE_TRIS and fits(np.array(sorted(bit)), tol):
                    parts.append(bit)       # (a narrow face of its own: test12's cylinder r 50.8, 3 facets)
                    own_bits.add(len(parts) - 1)
                    for t in bit:
                        pid[t] = len(parts) - 1
                    continue
                return None
            if not fits(np.array(sorted(parts[j] + bit)), tol):
                return None
            parts[j] = parts[j] + bit
            for t in bit:
                pid[t] = j
        # (each two grown parts side by side far apart as one surface - CARVE_APART, or CARVE_RATIO times their own
        # fit: a B-spline profile carved greedily into arcs within part_tol has neighbours that fit one surface just
        # past it, test14 0.007-0.027 mm; the true arcs of test12 and test14 0.026-0.4, and the synthetic ribs' two
        # exact rounds with the 0.2 mm plane between them) - unless one surface fits both within tol: one part, the
        # strips of a B-spline carved into arcs, test12 0.002-0.003 mm)
        seen_, up = set(), list(range(len(parts)))

        def root(x):
            while up[x] != x:
                up[x] = up[up[x]]
                x = up[x]
            return x
        for t, j in pid.items():
            for e in m.t_edges[t]:
                o = int(a[e]) if int(b[e]) == t else int(b[e])
                k = pid.get(o)
                if k is None or k == j or j in own_bits or k in own_bits or (min(j, k), max(j, k)) in seen_:
                    continue
                seen_.add((min(j, k), max(j, k)))
                u_ = min(r for r, _ in _surfaces(m, np.array(sorted(parts[j] + parts[k]))))
                own = max(min(r for r, _ in _surfaces(m, np.array(sorted(parts[x])))) for x in (j, k))
                if u_ < tol:
                    up[root(j)] = root(k)       # (one surface: a B-spline profile's arcs together again, free-form)
                elif u_ < CARVE_APART and u_ < CARVE_RATIO * own:
                    return None
        out, n = defaultdict(list), defaultdict(int)
        for j, c_ in enumerate(parts):
            out[root(j)] += c_
            n[root(j)] += 1
        return list(out.values()), [n[r] for r in out]

    def leak(l, ts, vs, A, rng):
        """
        A torus or sphere that leaked into the face where it meets it tangentially - its parts that are the face's
        rest; else None. test18's tori of 556 and 570 triangles, 4% of a loft's face: the contours all round them
        but for 4-6 mm where they turn into the loft at 1-3 degrees, as on either side. From LEAK_SEEDS seeds the
        LEAK_RINGS rings around, the torus fitted with its axis scanned (_round_prim's ctx: a patch's own fit is
        anywhere) and grown, fitted again on what it took; kept if LEAK_TRIS_MIN triangles at least and its border
        inside the face is at most LEAK_SHARE of all its border - the rest already contours. Whatever its share of
        the face and of the border, if the rest is planes, cylinders or cones (a bent tube's bend between straights).
        """
        inF = lab == l
        done = np.zeros(len(lab), bool)
        for s in rng.choice(ts, min(LEAK_SEEDS, len(ts)), replace=False).tolist():
            if done[s]:
                continue
            reg = {s}
            fr = [s]
            for _ in range(LEAK_RINGS):
                fr = [y for x in fr for y in nb[x] if y not in reg and not reg.add(y)]
            cur = np.array(sorted(reg))
            if len(cur) < ROUND_MIN or any(r < tol for r, _ in _surfaces(m, cur)):
                continue
            best = None
            for _ in range(4):
                p = _round_prim(m, cur, P[np.unique(m.tv[cur])], cur)[1]
                if p is None:
                    break
                ok = np.zeros(len(P), bool)
                ok[vs[np.abs(p.dist(P[vs])) < tol]] = True
                if not ok[m.tv[s]].all():
                    break
                c = np.array(sorted(piece(s, set(ts[ok[m.tv[ts]].all(axis=1)].tolist()))))
                if best is None or len(c) > len(best):
                    best = c
                if len(c) <= len(cur):
                    break
                cur = c
            if best is None:
                continue
            done[best] = True
            # (trimmed to part_tol: the loft turns away from the torus so slowly that a row or two beside it lies
            # within tol too - test18's tori took 110 triangles of it)
            p = _round_prim(m, best, P[np.unique(m.tv[best])], best)[1]
            if p is None:
                continue
            ok = np.zeros(len(P), bool)
            ok[vs[np.abs(p.dist(P[vs])) < part_tol]] = True
            if not ok[m.tv[s]].all():
                continue
            best = np.array(sorted(piece(s, set(best[ok[m.tv[best]].all(axis=1)].tolist()))))
            if len(best) < LEAK_TRIS_MIN:
                continue
            # (nearly all the face, or inside it all round, if what is left is planes, cylinders or cones of more
            # than SPLIT_TRIVIAL vertices: p18's short cylinder between two bends, 0.6 mm of a tube r 3, 4.6% of its
            # face; the fine p18's bend between the straight and the short cylinder, both in its face)
            S = set(best.tolist())
            rest = comps([t for t in ts.tolist() if t not in S])
            exact = bool(rest) and all(not trivial(c) and fits(np.asarray(c), part_tol) for c in rest)
            if float(m.area[best].sum()) > (1 - SPLIT_PART) * A and not exact:
                continue
            inS = np.zeros(len(lab), bool)
            inS[best] = True
            bd = inS[a] != inS[b]
            inner = bd & inF[a] & inF[b]
            sh = float(m.len[inner].sum()) / max(float(m.len[bd].sum()), 1e-300)
            # (or more of it, LEAK_SHARE_TESS, if the triangles change all along it: where the CAD mesher's faces
            # meet, not a fit inside one. p08's fillet r 2 round a pocket: a corner torus between two straight
            # cylinders of the same r, its border a third inside the face - 2r / (r + 2R), the corner R 5. test18's
            # legs: the tori split off on all four alike, 558 -> 104 triangles off its 180-degree symmetry)
            if not exact and sh > LEAK_SHARE and (sh > LEAK_SHARE_TESS or
                                    float((m.tess[inner] * m.len[inner]).sum() / m.len[inner].sum()) < FREE_TESS):
                continue
            return [best.tolist()] + rest
        return None

    work = [l for l, ts in tris.items() if len(ts) >= SPLIT_TRIS]
    while work:
        l = work.pop()
        ts = np.array(tris[l])
        if fits(ts, part_tol) or chord_wall(ts):
            continue
        vs = np.unique(m.tv[ts])
        A = float(m.area[ts].sum())
        rng = np.random.default_rng(len(ts))
        seeds = ts if len(ts) <= SPLIT_SEEDS else rng.choice(ts, SPLIT_SEEDS, replace=False)
        rounds = [seeds]
        if len(ts) > SPLIT_SEED_PER * SPLIT_SEEDS:
            # (then, if those part nothing, as many by area: test18's cylinder, 37% of a face of 9600 triangles by area,
            # 3% by count. Not with the first: their biggest part came before the one that parted test12's hole)
            rounds.append(rng.choice(ts, SPLIT_SEEDS, replace=False, p=m.area[ts] / m.area[ts].sum()))
        groups, seen = None, set()
        for seeds in rounds:
            cands = []
            for s in seeds:
                s = int(s)
                reg = {s}
                fr = [s]
                for _ in range(2):
                    fr = [y for x in fr for y in nb[x] if y not in reg and not reg.add(y)]
                if len(reg) < 3:
                    continue
                g = grow(s, ts, vs, np.array(sorted(reg)))
                if g is not None and frozenset(g[1]) not in seen:
                    seen.add(frozenset(g[1]))
                    cands.append(g + (s,))
            cands.sort(key=lambda x: -x[0])
            for best in cands[:SPLIT_TRY]:  # the biggest part first; the next if it doesn't part the face
                groups = attempt(l, ts, vs, A, best)
                if groups is not None:
                    break
            if groups is not None:
                break
        if groups is None and len(ts) >= LEAK_TRIS:
            groups = leak(l, ts, vs, A, rng)
        if groups is None:
            continue
        for i, c in enumerate(groups):
            k = l if i == 0 else nxt
            if i:
                nxt += 1
            lab[c] = k
            tris[k] = c
            if i and len(c) >= SPLIT_TRIS:
                work.append(k)
        for t in ts.tolist():
            nb[t] = [y for y in nb[t] if lab[y] == lab[t]]
    return lab


def split_chords(m, lab, tol=FIT_TOL):
    """
    A face's own mesh edges that join two vertices of its border (not CHORD_NEAR x their length apart along it) with
    the triangles changing across (Mesh.tess at least CHORD_TESS) are cut; a piece they cut off that fits a plane,
    cylinder or cone within `tol` - CHORD_TRIS triangles at least, and not one surface with a piece across a chord -
    becomes a face, and what is left its connected pieces. A narrow round tessellated as one row of facets as long as
    the wall is deep, tangent to B-spline walls on both sides (test12's hexagonal hole): its two long sides are each
    ONE mesh edge from the ring of contours in front to the one behind, unmarked (0.5-3 degrees), and its vertices -
    all on the boundary curves, approximated - lie on the cylinder only within 1.3-3.8 microns, too loose for
    split_fitted to grow it apart from the walls' slivers. The six measured: 14 faces more whole, 6 mm more false
    (test12 85 -> 87% of the area whole, its hole's six rounds all whole). (The chords as contours of their own: right
    one time in four, 0.3-0.6 m false; the piece not checked against its neighbour: a cylinder cut in strips by chords
    that all fit it, 0.3 m false)
    """
    import heapq
    a, b = m.ef[:, 0], m.ef[:, 1]
    bd = lab[a] != lab[b]
    on = np.zeros(m.topo.nV, bool)
    on[m.ev[bd].ravel()] = True
    on |= m.rim
    cand = ~bd & on[m.ev[:, 0]] & on[m.ev[:, 1]] & (m.tess >= CHORD_TESS) & ~m.flat
    if not cand.any():
        return lab
    adj = defaultdict(list)             # the border, vertex -> (vertex, length)
    for k in np.nonzero(bd)[0]:
        x, y = int(m.ev[k, 0]), int(m.ev[k, 1])
        adj[x].append((y, float(m.len[k])))
        adj[y].append((x, float(m.len[k])))

    def near(u, v, lim):
        """u reaches v along the border within lim"""
        d = {u: 0.0}
        h = [(0.0, u)]
        while h:
            du, x = heapq.heappop(h)
            if x == v:
                return True
            if du > d.get(x, math.inf):
                continue
            for y, L in adj[x]:
                if du + L <= lim and du + L < d.get(y, math.inf):
                    d[y] = du + L
                    heapq.heappush(h, (du + L, y))
        return False

    byface = defaultdict(list)
    for k in np.nonzero(cand)[0]:
        if not near(int(m.ev[k, 0]), int(m.ev[k, 1]), CHORD_NEAR * m.len[k]):
            byface[int(lab[a[k]])].append(int(k))
    if not byface:
        return lab
    lab = lab.copy()
    nxt = int(lab.max()) + 1

    def pieces(ts, links):
        nb = defaultdict(list)
        for x, y in links:
            nb[x].append(y)
            nb[y].append(x)
        left, out = set(ts), []
        while left:
            s = left.pop()
            st, c = [s], [s]
            while st:
                for y in nb[st.pop()]:
                    if y in left:
                        left.remove(y)
                        st.append(y)
                        c.append(y)
            out.append(c)
        return out

    for l, ks in byface.items():
        ts = np.nonzero(lab == l)[0].tolist()
        inF = np.nonzero((lab[a] == l) & (lab[b] == l))[0]
        cut = set(ks)
        comps = pieces(ts, [(int(a[k]), int(b[k])) for k in inF if k not in cut])
        if len(comps) < 2:
            continue
        cid = {t: i for i, c in enumerate(comps) for t in c}
        across = defaultdict(set)
        for k in ks:
            i, j = cid[int(a[k])], cid[int(b[k])]
            if i != j:
                across[i].add(j)
                across[j].add(i)

        def fits(g):
            return any(r < tol for r, _ in _surfaces(m, np.array(g)))

        off = [i for i, c in enumerate(comps) if len(c) >= CHORD_TRIS and fits(c)
               and not any(fits(c + comps[j]) for j in across[i])]
        if not off or len(off) == len(comps):
            continue
        gone = set()
        for i in off:
            lab[comps[i]] = nxt
            nxt += 1
            gone.update(comps[i])
        rest = [t for t in ts if t not in gone]
        left = pieces(rest, [(int(a[k]), int(b[k])) for k in inF if int(a[k]) not in gone and int(b[k]) not in gone])
        for c in sorted(left, key=lambda c: -float(m.area[c].sum()))[1:]:
            lab[c] = nxt
            nxt += 1
    return lab


def smooth_teeth(m, lab, spike=TOOTH_SPIKE, reg=TOOTH_REG, slack=TOOTH_SLACK):
    """
    A tooth - a triangle with one side on its own face and two on others - that kinks a border otherwise regular goes
    across. A spike: both sides on one neighbour, the border folding back round it by `spike` degrees or more, and
    turning, once it goes, within `slack` of the turning beside it (at most `reg`) - test17's dashes at the bottom
    corners of the slots' top blend: one triangle of the wall, 0.08 x 0.04 mm, poking into the blend. A corner: one
    side on each neighbour, smooth with its own face and with one of them (bends under TOOTH_TANGENT, so their
    surfaces can't tell) and on an edge (TOOTH_EDGE) with the other; it goes to the smooth one if that one's border
    then runs on as regularly, the kink between TOOTH_CORNER's bounds - test17's slot walls, a triangle of the U blend
    below on the wall's cylinder, the border a step down at the corner. (The six against the CAD: 6 spikes moved
    right, 3 to neither face, none wrong; no corner on them. Unbounded, the corner moved a needle of test14 wrong:
    the border folding back 179 degrees round it)
    """
    P = m.topo.vpos
    a, b = m.ef[:, 0], m.ef[:, 1]
    cut = np.flatnonzero(lab[a] != lab[b])
    if not len(cut):
        return lab
    te = defaultdict(list)
    for k, (x, y) in enumerate(m.ef.tolist()):
        te[x].append(k)
        te[y].append(k)
    pair = lambda x, y: (min(x, y), max(x, y))
    nb = defaultdict(set)                   # (two faces, vertex) -> the next vertices along their border
    for k in cut.tolist():
        pr, (u, v) = pair(int(lab[a[k]]), int(lab[b[k]])), m.ev[k].tolist()
        nb[pr, u].add(v)
        nb[pr, v].add(u)

    def nxt(pr, v, not_):
        s = nb.get((pr, v), set()) - {not_}
        return next(iter(s)) if len(s) == 1 else None

    def turn(u, v, w):
        d1, d2 = P[v] - P[u], P[w] - P[v]
        c = float(d1 @ d2) / max(float(np.linalg.norm(d1) * np.linalg.norm(d2)), 1e-300)
        return float(np.degrees(np.arccos(min(max(c, -1.0), 1.0))))

    def beside(pr, u, v):
        """border pr's turning at v, coming from u"""
        w = nxt(pr, v, u)
        return None if w is None else turn(u, v, w)

    moves = {}
    for t in np.unique(np.concatenate([a[cut], b[cut]])).tolist():
        L = int(lab[t])
        own = [k for k in te[t] if lab[a[k]] == lab[b[k]]]
        oth = [k for k in te[t] if lab[a[k]] != lab[b[k]]]
        if len(own) != 1 or len(oth) != 2:
            continue
        va, vb = m.ev[own[0]].tolist()
        vc = next(v for v in m.tv[t].tolist() if v != va and v != vb)
        side = [int(lab[b[k]] if a[k] == t else lab[a[k]]) for k in oth]
        if side[0] == side[1]:
            pr = pair(L, side[0])
            p, q = nxt(pr, va, vc), nxt(pr, vb, vc)
            if p is None or q is None:
                continue
            rg = [r for r in (beside(pr, va, p), beside(pr, vb, q)) if r is not None]
            if (rg and max(rg) <= reg
                    and max(turn(p, va, vc), turn(va, vc, vb), turn(vc, vb, q)) >= spike
                    and max(turn(p, va, vb), turn(va, vb, q)) <= max(rg) + slack):
                moves[t] = side[0]
            continue
        if m.ang[own[0]] >= TOOTH_TANGENT:
            continue
        for (kM, M), (kK, K) in ((tuple(zip(oth, side))), tuple(zip(oth, side))[::-1]):
            if m.ang[kM] >= TOOTH_TANGENT or m.ang[kK] < TOOTH_EDGE:
                continue
            x = next(v for v in m.ev[kM].tolist() if v != vc)
            y = vb if x == va else va
            p = nxt(pair(L, M), x, vc)
            if p is None:
                continue
            rg = beside(pair(L, M), x, p)
            q, r = nxt(pair(L, K), y, vc), nxt(pair(M, K), vc, y)
            before = max([turn(p, x, vc)] + ([turn(vc, y, q)] if q is not None else []))
            after = max([turn(p, x, y)] + ([turn(r, vc, y)] if r is not None else []))
            if (rg is not None and rg <= reg and TOOTH_CORNER[0] <= before <= TOOTH_CORNER[1]
                    and after <= rg + slack):
                moves[t] = M
                break
    if moves:
        lab = lab.copy()
        for t, y in moves.items():
            lab[t] = y
    return lab


def _ellipse_wall(m, ts, d, tol=SPLIT_TOL):
    """the ellipse swept along d that the triangles ts lie on within tol, None if none"""
    ts = np.asarray(ts)
    Z = (m.N[ts] * m.area[ts][:, None]).sum(axis=0)
    Z = Z - (Z @ d) * d
    z = float(np.linalg.norm(Z))
    if z < 1e-9:
        return None
    Z /= z
    if float((m.N[ts] @ Z).min()) <= math.cos(math.radians(100.0)):
        return None
    return R._fit_ellipse_wall(m.topo.vpos[m.tv[ts]].reshape(-1, 3), np.repeat(m.N[ts], 3, axis=0), d, np.cross(d, Z), Z, tol, None, None)


def ellipse_walls(m, lab, tol=SPLIT_TOL, turn=30.0):
    """
    The wall of an ellipse swept straight, whole: a face whose strips lie on one exactly (R._fit_ellipse_wall, not a
    cylinder) takes the strips beside it that do too, whatever face had them. ⚠️ FOUR RULINGS ARE ALWAYS ON A CYLINDER:
    a slot's flat side and the first strip of each of its rounded ends, as wide one as the other, fitted an r 12 one
    exactly - 99 of the 135 hints of shovel4 (a SketchUp part: its circles stretched), all refused, 0.29 mm off.
    """
    tris = defaultdict(list)
    for i, l in enumerate(lab.tolist()):
        tris[l].append(i)
    nb = defaultdict(list)
    for (x, y), an in zip(m.ef.tolist(), m.ang.tolist()):
        nb[x].append((y, an)); nb[y].append((x, an))
    out, sin1 = lab.copy(), math.sin(math.radians(1.0))

    done = set()
    for l, ts in sorted(tris.items(), key=lambda x: -len(x[1])):
        ts = [t for t in ts if t not in done]
        if len(ts) < 8:
            continue
        w, U = np.linalg.eigh(m.N[ts].T @ m.N[ts] / len(ts))
        d = U[:, 0]
        if w[1] < 1e-3 or float(np.abs(m.N[ts] @ d).max()) > sin1 or _ellipse_wall(m, ts, d, tol) is None or _surfaces(m, np.array(ts))[1][0] < FIT_TOL:
            continue
        have, front = set(ts), list(ts)
        while front:
            for u, an in nb[front.pop()]:
                if u in have or u in done or an > turn or abs(float(m.N[u] @ d)) > sin1:
                    continue
                strip, st = {u}, [u]      # (the whole flat strip, of one face)
                while st:
                    for v, a2 in nb[st.pop()]:
                        if a2 < 0.3 and v not in strip and v not in have and lab[v] == lab[u]:
                            strip.add(v); st.append(v)
                if _ellipse_wall(m, sorted(have | strip), d, tol) is not None:
                    have |= strip; front += strip
        done |= have
        if len(have) > len(ts):
            out[sorted(have)] = l
    if (out == lab).all():
        return lab
    # (what is left of the faces it took them from may be in pieces)
    k = m.ef[out[m.ef[:, 0]] == out[m.ef[:, 1]]]
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    c = connected_components(coo_matrix((np.ones(len(k)), (k[:, 0], k[:, 1])), shape=(len(out),) * 2), directed=False)[1]
    cut, new = set(lab[out != lab].tolist()), int(out.max()) + 1
    for l in cut:
        for q in np.unique(c[out == l])[1:]:
            out[(out == l) & (c == q)] = new
            new += 1
    return out


def extract(m):
    """(labels, strong, weak, kept) - the whole pipeline on a Mesh"""
    strong, weak = score(m)
    keep = strong.copy()
    # (weak ends too: a tangent CAD border is strong in the middle of its chain and weak at its ends - test4's cylinder
    # against a B-spline, its last edge weak and flat, the chain pruned whole)
    keep |= close_gaps(m, keep, strong | weak, m.hint)
    keep |= weak
    strong = strong | (m.poly_off & ~m.flat)
    m.strong = strong
    keep |= strong
    # nothing changes across: hardly an angle, and alike triangles on both sides - not a contour, whatever marked it
    # (the six measured: 0.66 m of false contours less - mostly in test12/14's free-form faces - for 0.3% of the CAD
    # edges' length. As a mark of its own "the triangles change here" was right one time in five: the exporter's own
    # density changes inside a B-spline face look the same)
    keep &= ~((m.tess < SAME_TESS) & (m.ang < SAME_ANG) & ~m.sharp)
    cut = close_network(m, keep, m.sharp)
    lab = faces_of(m, cut)
    lab = absorb_small(m, lab, cut)
    lab = merge_fitted(m, lab, "plane")
    lab = merge_fitted(m, lab, "axial")
    grown = None
    for _ in range(ROUND_PASSES):   # (a crumb pairs with a face that fixes the surface only once its strips are one)
        new = merge_fitted(m, lab, "round", only=grown)
        grown = set(np.unique(new[new != lab]).tolist())
        lab = new
        if not grown:
            break
    lab = grow_axial(m, lab)
    before = lab
    lab = split_fitted(m, lab)
    lab = split_chords(m, lab)
    # (again: a piece split_fitted parted from a face no surface held is on its neighbour's own surface - test9's
    # r 404 wall, 79 triangles of a mixed face of 117 beside the 691 of the rest)
    lab = grow_axial(m, lab)
    # (tori and spheres again about the faces the splits changed - within their SPLIT_TOL, on the pair's own fit: a
    # mixed face held no torus, so its crumbs stayed. p18's two bends and the short cylinder between them, one face
    # until split_fitted, 25 crumbs of 4-26 triangles. With the axis scanned over the faces around, the synthetic
    # ribs' parted rounds - two cylinders r 1.4 - were one torus)
    n = int(max(lab.max(), before.max())) + 1
    grown = set(np.flatnonzero(np.bincount(lab, minlength=n) != np.bincount(before, minlength=n)).tolist())
    for _ in range(ROUND_PASSES):
        new = merge_fitted(m, lab, "round", tol=SPLIT_TOL, only=grown, around=False)
        grown = set(np.unique(new[new != lab]).tolist())
        lab = new
        if not grown:
            break
    lab = settle_borders(m, lab)
    lab = absorb_crumbs(m, lab)
    lab = absorb_enclosed(m, lab)
    lab = absorb_bands(m, lab)
    lab = merge_stairs(m, lab)
    lab = merge_copies(m, lab)
    lab = smooth_teeth(m, lab)
    lab = ellipse_walls(m, lab)
    return lab, strong, weak, cut


def give_back(m, old, lab, tris=BACK_TRIS):
    """
    A sliver of one or two triangles the learned borders leave as a face, back to the neighbour it was one face of in
    old: nearly all of both (BACK_SHARE), bent less than BACK_BEND from it, BACK_FRAC of its area at most, BACK_THIN of
    its length wide, BACK_HUG of its border along it. test17's slots: ten, on the strips and blends of their tops.
    On the parts with their CAD: 29 moved, 15 mm of false contours less, 25 mm of true ones and one face of 4,900 lost
    (any three triangles to the flattest neighbour: 40 faces of test12 lost)
    """
    old, lab = (np.unique(x, return_inverse=True)[1] for x in (old, lab))
    n, area, was = np.bincount(lab), np.bincount(lab, m.area), np.bincount(old, m.area)
    a, b = m.ef[:, 0], m.ef[:, 1]
    P = m.topo.vpos
    out = lab.copy()
    for l in np.flatnonzero(n <= tris).tolist():
        ts = np.flatnonzero(lab == l)
        o = int(old[ts[0]])
        T = P[m.tv[ts]]
        long_ = float(np.linalg.norm(T - np.roll(T, 1, axis=1), axis=2).max())
        if (old[ts] != o).any() or 2.0 * area[l] > BACK_THIN * long_ ** 2:
            continue
        ks = np.flatnonzero((lab[a] == l) != (lab[b] == l))
        to = np.where(lab[a[ks]] == l, lab[b[ks]], lab[a[ks]])
        L = np.linalg.norm(P[m.ev[ks, 0]] - P[m.ev[ks, 1]], axis=1)
        for q in np.unique(to).tolist():
            of = float(m.area[(lab == q) & (old == o)].sum())
            if (n[q] > len(ts) and of >= BACK_SHARE * area[q] and of >= BACK_SHARE * (was[o] - area[l])
                    and area[l] <= BACK_FRAC * area[q] and m.ang[ks[to == q]].min() < BACK_BEND
                    and L[to == q].sum() >= BACK_HUG * L.sum()):
                out[ts] = q
    return out


def drop_steps(m, lab):
    """
    A sliver of STEP_TRIS triangles at most, STEP_THIN of its length wide and STEP_FRAC of the area of the face it is
    flattest with, goes to it when that leaves the border of the face on its other side without a step: the border runs
    on, turning STEP_RUN degrees at most, past both ends of the sliver. test17's slots: the last row of the strip
    between the two blends of a slot's bottom, 1.13 x 0.036 mm, four of five a face of their own. One more on the parts
    with their CAD, one face of test12 lost.
    """
    P, (a, b) = m.topo.vpos, m.ef.T
    L = np.linalg.norm(P[m.ev[:, 0]] - P[m.ev[:, 1]], axis=1)
    n, area = np.bincount(lab), np.bincount(lab, m.area)
    at = defaultdict(list)
    for k in np.flatnonzero(lab[a] != lab[b]).tolist():
        for v in m.ev[k].tolist():
            at[v].append(k)
    out = lab.copy()
    for l in np.flatnonzero((n > 0) & (n <= STEP_TRIS)).tolist():
        ks = np.flatnonzero((lab[a] == l) != (lab[b] == l))
        to = np.where(lab[a[ks]] == l, lab[b[ks]], lab[a[ks]])
        long_ = sorted((float(np.average(m.ang[ks[to == q]], weights=L[ks[to == q]])), q) for q in np.unique(to).tolist()
                       if L[ks[to == q]].sum() >= BACK_HUG * L[ks].sum())
        if len(long_) != 2 or long_[0][0] >= STEP_BEND:
            continue
        F, G = long_[0][1], long_[1][1]
        side = ks[to == G]
        e = float(L[side].sum())
        if area[l] > STEP_THIN * e * e or area[l] > STEP_FRAC * area[F]:
            continue
        vs, c = np.unique(m.ev[side], return_counts=True)
        ends = vs[c == 1].tolist()

        def runs_on(v):
            k0 = next(k for k in side.tolist() if v in m.ev[k])
            d0 = P[v] - P[int(m.ev[k0].sum()) - v]
            for k in at[v]:
                pr = {int(lab[a[k]]), int(lab[b[k]])}
                d1 = P[int(m.ev[k].sum()) - v] - P[v]
                if G in pr and not pr & {l, F} and d0 @ d1 >= math.cos(math.radians(STEP_RUN)) * np.linalg.norm(d0) * np.linalg.norm(d1):
                    return True
            return False
        if len(ends) == 2 and all(runs_on(v) for v in ends):
            out[lab == l] = F
    return out


def pointed_ends(m, lab):
    """
    A face cut short of its point: its two sides run on, straight, to one corner past the short border it ends at, and
    the few triangles between belong to the face beside. test17's sockets: the blends between a socket's wall and its
    floor narrow to nothing at the bore, the floor's face had their last 2-6 triangles (a hull's flat facets, bent
    alike from both).
    The side on that face alone runs on along one mesh edge, the other along the border of a third face, both turning
    POINT_RUN degrees at most, to where that border ends; the border they leave turned POINT_CAP or more; the point is
    POINT_TIP degrees at most, POINT_TRIS triangles and POINT_FRAC of the face's area.
    """
    P, (a, b) = m.topo.vpos, m.ef.T
    pair = lambda x, y: (min(x, y), max(x, y))
    at, inner = defaultdict(set), defaultdict(dict)      # (two faces, vertex) -> the next along their border; vertex -> {vertex: edge} inside a face
    round_ = defaultdict(set)                            # vertex -> the faces of the borders there
    la, lb = lab[a], lab[b]
    for k in np.flatnonzero(la != lb).tolist():
        pr, (u, v) = pair(int(la[k]), int(lb[k])), m.ev[k].tolist()
        at[pr, u].add(v)
        at[pr, v].add(u)
        round_[u].update(pr)
        round_[v].update(pr)
    for k in np.flatnonzero(la == lb).tolist():
        u, v = m.ev[k].tolist()
        if u in round_ and v in round_:
            inner[u][v] = inner[v][u] = k
    te = defaultdict(list)
    for k, (x, y) in enumerate(m.ef.tolist()):
        te[x].append(k)
        te[y].append(k)

    def turn(u, v, w):
        d1, d2 = P[v] - P[u], P[w] - P[v]
        c = float(d1 @ d2) / max(float(np.linalg.norm(d1) * np.linalg.norm(d2)), 1e-300)
        return float(np.degrees(np.arccos(min(max(c, -1.0), 1.0))))

    def run(pr, u, v, most):
        """border pr on from the edge u-v to where it ends, None past `most` edges"""
        out = [u, v]
        while len(round_[out[-1]]) == 2 and len(out) <= most:
            on = at[pr, out[-1]] - {out[-2]}
            if len(on) != 1:
                return None
            out.append(next(iter(on)))
        return out if len(round_[out[-1]]) > 2 else None

    def ends(F, G, c, p, q):
        """the triangles of G past the end of F that starts at c, its side coming from p, the border leaving to q"""
        cap = run(pair(F, G), c, q, POINT_EDGES)
        if cap is None:
            return None
        e = cap[-1]
        for H in round_[e] - {F, G}:
            back, on = at.get((pair(F, H), e), ()), at.get((pair(G, H), e), ())
            if len(back) != 1 or len(on) != 1:
                continue
            side = run(pair(G, H), e, next(iter(on)), POINT_EDGES)
            if side is None or turn(next(iter(back)), e, side[1]) > POINT_RUN:
                continue
            V = side[-1]
            k0 = inner[c].get(V)
            if (k0 is None or int(la[k0]) != G or turn(p, c, V) > POINT_RUN or 180.0 - turn(c, V, e) > POINT_TIP
                    or any(turn(*side[i:i + 3]) > POINT_RUN for i in range(len(side) - 2))):
                continue
            # (what lies between: from the border left, not across c-V)
            got, front = set(), [int(a[k] if la[k] == G else b[k]) for k in te_cap(F, G, cap)]
            while front and len(got) <= POINT_TRIS:
                t = front.pop()
                if t in got:
                    continue
                got.add(t)
                front += [x for k in te[t] if k != k0 for x in (int(a[k]), int(b[k])) if x != t and lab[x] == G]
            if len(got) <= POINT_TRIS and m.area[list(got)].sum() <= POINT_FRAC * min(area[F], area[G]):
                return sorted(got)
        return None

    def te_cap(F, G, cap):
        """the mesh edges of the border path cap"""
        on = {pair(u, v) for u, v in zip(cap, cap[1:])}
        return [k for k in ks_of[pair(F, G)] if pair(*m.ev[k].tolist()) in on]

    ks_of = defaultdict(list)
    for k in np.flatnonzero(la != lb).tolist():
        ks_of[pair(int(la[k]), int(lb[k]))].append(k)
    area = defaultdict(float, enumerate(np.bincount(lab, m.area).tolist()))
    out = lab.copy()
    for (pr, c), nx in list(at.items()):
        if len(nx) != 2 or len(round_[c]) != 2 or c not in inner:
            continue
        p, q = sorted(nx)
        if turn(p, c, q) < POINT_CAP:
            continue
        for F, G in (pr, pr[::-1]):
            for x, y in ((p, q), (q, p)):
                ts = ends(F, G, c, x, y)
                if ts:
                    out[ts] = F
    return out


def strip_ends(m, lab):
    """
    The last two triangles of a cylinder's strip, a face of their own or hung by a short edge on the blend beside: back
    to the strip. test17's slots: where a strip r 1.5 ends on the bore, a polygon, its last vertices are 15 microns off
    the cylinder, and one side of each slot lost them while its mirror image had them.
    A pair: NECK of its border at most with the rest of its own face - or bent NECK_BEND times as much from it, on
    average along the border, as from the strip: at 5 of test17's slots the pair lay in the bore along half its border,
    0.6 degrees from the strip and 6 from the bore, and the slot's corner came out with a step - NECK_HUG at least with a face of CRUMB_TRIS
    triangles or more on a cylinder or cone within HINT_ROUND, NECK_HOST times as large at most, off which its vertices
    are ROUND_OFF at most.
    """
    P, (a, b) = m.topo.vpos, m.ef.T
    L = np.linalg.norm(P[m.ev[:, 0]] - P[m.ev[:, 1]], axis=1)
    te = defaultdict(list)
    for k, (x, y) in enumerate(m.ef.tolist()):
        te[x].append(k)
        te[y].append(k)
    n, area, fits, out = np.bincount(lab), np.bincount(lab, m.area), {}, lab.copy()

    def strip(q):
        if q not in fits:
            s = _surfaces(m, np.flatnonzero(lab == q), scan=True) if n[q] >= CRUMB_TRIS else ()
            fits[q] = s[1][1] if len(s) > 1 and s[0][0] >= FIT_TOL and s[1][0] < HINT_ROUND else None
        return fits[q]
    for k in np.flatnonzero(lab[a] == lab[b]).tolist():
        t, u = int(a[k]), int(b[k])
        l = int(lab[t])
        ks = [x for x in te[t] + te[u] if x != k]
        to = [int(lab[a[x]] if a[x] not in (t, u) else lab[b[x]]) for x in ks]
        if len(ks) != 4:
            continue
        own = [x for x, q in zip(ks, to) if q == l]
        hung = L[own].sum() <= NECK * L[ks].sum()
        for q in set(to) - {l}:
            on = [x for x, o in zip(ks, to) if o == q]
            if not hung and (m.ang[own] @ L[own]) / L[own].sum() < NECK_BEND * (m.ang[on] @ L[on]) / L[on].sum():
                continue
            if (L[[x for x, o in zip(ks, to) if o == q]].sum() < NECK_HUG * L[ks].sum()
                    or area[q] > NECK_HOST * m.area[[t, u]].sum() or strip(q) is None):
                continue
            if float(strip(q)(P[np.unique(m.tv[[t, u]])]).max()) <= ROUND_OFF:
                out[[t, u]] = q
                break
    return out


def learned_faces(m, lab):
    """the faces again by what the borders of parts with their CAD beside them look like in a mesh (edge_model.py), which
    reads extract()'s among the rest; as they are without numba or the model's file"""
    V = m.topo.vpos[m.tv]
    turned = np.einsum("ij,ij->i", np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0]), m.N) < 0
    V[turned] = V[turned][:, ::-1]
    try:
        import edge_model
        found = edge_model.faces(V, lab, R.MESH_ERR)
    except (ImportError, OSError):
        return lab
    if found is None:
        return lab
    # (the points twice: a blend in two pieces is no copy of the whole one without its tip, and one made whole by its
    # copies has its own tip to take)
    new = pointed_ends(m, give_back(m, lab, whole_walls(m, lab, found)))
    new = pointed_ends(m, complete_copies(m, merge_copies(m, new, mirror=True)))
    return strip_ends(m, drop_steps(m, smooth_teeth(m, new)))


def whole_walls(m, old, lab):
    """
    The faces lab, but for the walls of old that one rule tells whole whatever their facets look like: those on one
    exact plane, a coarse polygon's (_chord_axial with vertices on its chords: test17's knob, learned from meshes that
    have none, came in strips) and an ellipse's (test22's 125 slots: strips turning 20 degrees). The faces of lab lying
    in one of them (WALL_IN of their area) are one.
    On the eight parts with their CAD: 0.2 m of false contours less, 0.06 m of true ones - faces on one plane - lost.
    """
    old, lab = (np.unique(x, return_inverse=True)[1] for x in (old, lab))
    P, n = m.topo.vpos, int(old.max()) + 1
    order = np.argsort(old, kind="stable")
    at = np.searchsorted(old[order], np.arange(n + 1))
    eps = 3.0 * max(float(np.spacing(np.float32(np.abs(P).max()))), R.MESH_ERR)
    sin1 = math.sin(math.radians(1.0))
    keep = np.zeros(n, dtype=bool)
    a, b = m.ef[:, 0], m.ef[:, 1]
    for k in np.unique(old[a[(old[a] == old[b]) & (lab[a] != lab[b])]]):
        ts = order[at[k]:at[k + 1]]
        V, s = P[np.unique(m.tv[ts])], _surfaces(m, ts)
        if s[0][0] <= FIT_TOL:
            keep[k] = s[0][0] <= eps
            continue
        if len(s) > 1:
            wall = _chord_axial(m, ts, V, s[1][1].prim)
            if wall is not None and float(wall[0].dist(V).min()) < -FIT_TOL:
                keep[k] = True
                continue
        w, U = np.linalg.eigh(m.N[ts].T @ m.N[ts] / len(ts))
        d = U[:, 0]
        if len(ts) >= 8 and w[1] > 1e-3 and float(np.abs(m.N[ts] @ d).max()) <= sin1 and (len(s) < 2 or s[1][0] >= FIT_TOL):
            keep[k] = _ellipse_wall(m, ts, d) is not None
    N = int(lab.max()) + 1
    uq, inv = np.unique(lab.astype(np.int64) * n + old, return_inverse=True)
    A, (l, k) = np.bincount(inv, m.area), divmod(uq, n)
    into, first = np.arange(N), {}
    for x, y in zip(*(q[keep[k] & (A >= WALL_IN * np.bincount(lab, m.area, N)[l])].tolist() for q in (l, k))):
        into[x] = first.setdefault(y, x)
    return into[lab]


def file_tells(path):
    """whether the order of the triangles in the STL at path tells the CAD's faces (see file_faces)"""
    try:
        import stl_order
        return stl_order.faces(stl_order.read(path)) is not None
    except (ImportError, OSError, ValueError):
        return False


def in_the_file(m, tris):
    """
    Which of the file's triangles each of the mesh's is, by its corners (OCC's reader numbers them its own way). One the
    reader changed - a triangle of no area is flipped with the neighbour on its long side - is on one the mesh no longer
    has: that one, among those with an area. By the neighbour it turns least from, all in one plane there, 146 triangles
    of test24, up to 63 mm long, went to the wrong side of 1,000 mm of borders. -1 where there is none.
    """
    n = 3 * len(tris)
    _, v = np.unique(np.r_[tris.reshape(-1, 3), m.topo.vpos.astype(np.float32)] + np.float32(0), axis=0, return_inverse=True)
    v = v.ravel().astype(np.int64)
    N = int(v.max()) + 1
    key = [(t[:, 0] * N + t[:, 1]) * N + t[:, 2] for t in (np.sort(v[:n].reshape(-1, 3), axis=1), np.sort(v[n:][m.tv], axis=1))]
    k = np.argsort(key[0], kind="stable")
    at = np.minimum(np.searchsorted(key[0], key[1], sorter=k), len(k) - 1)
    at = np.where(key[0][k[at]] == key[1], k[at], -1)
    new = np.nonzero(at < 0)[0]
    if len(new):
        from icp import _pt_tri
        old = np.setdiff1d(np.arange(len(tris)), at)
        T = np.asarray(tris, float)[old]
        L = np.linalg.norm(T - np.roll(T, 1, axis=1), axis=2).max(axis=1)
        h = np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1) / np.maximum(L, 1e-300)
        old, T = old[h > 1e-6 * L], T[h > 1e-6 * L]
        C = m.topo.vpos[m.tv[new]].mean(axis=1)
        for i, x in zip(new.tolist() if len(old) else (), C):
            d = _pt_tri(np.broadcast_to(x, (len(T), 3)), T[:, 0], T[:, 1], T[:, 2])[0]
            j = int(np.argmin(d))
            if d[j] < 1e-3:                     # (mm)
                at[i] = old[j]
    return at


def file_faces(m, path, surfaces=False):
    """the faces told by the order of the triangles in the STL the Mesh was read from (stl_order.py), None when it is
    in no exporter's order it knows

    On the seven parts with their CAD, 95-100% of the CAD's faces come out whole; by the pipeline above, 39-91%.
    surfaces: also what each face lies on, a row per face number (stl_order.surfaces)."""
    if not path or not str(path).lower().endswith(".stl"):
        return None
    try:
        import stl_order
        tris = stl_order.read(path)
        if tris is not None and R.UNIT != 1.0:  # (as refit reads the mesh)
            tris = tris * np.float32(R.UNIT)
        found, way = stl_order.faces_and_way(tris, eps=R.MESH_ERR)
        if way:                                 # (a walk that tells less: the mesh's look with it)
            import edge_model
            found = np.unique(edge_model.faces(tris, found, R.MESH_ERR, edge_model.TRUST[way]), return_inverse=True)[1]
    except (ImportError, OSError, ValueError):
        return None
    if found is None:
        return None
    at = in_the_file(m, tris)
    lab = np.where(at >= 0, found[at], -1)
    if (lab < 0).mean() > 0.01:
        return None
    n_faces = int(found.max()) + 1
    # (a triangle the reader changed: as the neighbour it turns least from)
    a, b = m.ef[:, 0], m.ef[:, 1]
    order = np.argsort(m.ang, kind="stable")
    while (lab < 0).any():
        e = order[(lab[a[order]] < 0) != (lab[b[order]] < 0)]
        if not len(e):
            lab[lab < 0] = lab.max() + 1
            break
        for i in e.tolist():
            x, y = (a[i], b[i]) if lab[a[i]] < 0 else (b[i], a[i])
            if lab[x] < 0:
                lab[x] = lab[y]
    if not surfaces:
        return lab
    rows = stl_order.surfaces(tris, found, R.MESH_ERR)
    more = int(lab.max()) + 1 - n_faces
    return lab, np.vstack([rows, np.full((max(more, 0), rows.shape[1]), -1.0)])


# --- the result -----------------------------------------------------------------------------------

def _seg_dist(P, A, B):
    """distance of each point P[i] from the segment A[i]-B[i]"""
    ab = B - A
    L2 = np.maximum(np.einsum("ij,ij->i", ab, ab), 1e-300)
    t = np.clip(np.einsum("ij,ij->i", P - A, ab) / L2, 0.0, 1.0)
    return np.linalg.norm(P - (A + t[:, None] * ab), axis=1)


class Contours:
    """the contours of a triangle mesh (a refit.Topo of it)"""

    def __init__(self, topo, path=None):
        """path: the STL the topo was read from, for the faces its order tells"""
        self.topo = topo
        m = self.m = Mesh(topo)
        self.labels = file_faces(m, path)
        self.by_order = self.labels is not None
        if self.by_order:
            self.strong, self.weak = score(m)
            self.kept = self.labels[m.ef[:, 0]] != self.labels[m.ef[:, 1]]
        else:
            self.labels, self.strong, self.weak, self.kept = extract(m)
            self.labels = learned_faces(m, self.labels)
        # the contours are where the faces part (after the small ones went to their neighbours)
        self.border = self.labels[m.ef[:, 0]] != self.labels[m.ef[:, 1]]
        self.P0 = topo.vpos[m.ev[:, 0]]
        self.P1 = topo.vpos[m.ev[:, 1]]
        self.areas = m.area      # (the facets' own: OCC's per-face area took a third of the time)
        self.cents = np.array([topo.cents[i] for i in range(topo.nF)])
        V = topo.vpos
        self.diag = float(np.linalg.norm(V.max(axis=0) - V.min(axis=0)))
        self._kd = None

    @classmethod
    def from_file(cls, path):
        sh = R.read_input(path)[0]
        return cls(R.Topo(sh), path)

    # (what it found)
    def summary(self):
        b = self.border
        L = np.linalg.norm(self.P1 - self.P0, axis=1)
        return dict(triangles=int(self.topo.nF), edges=int(len(self.m.E)), strong=int(self.strong.sum()), weak=int(self.weak.sum()),
                    kept=int(self.kept.sum()), faces=int(len(set(self.labels.tolist()))), contour_edges=int(b.sum()),
                    contour_length=float(L[b].sum()), strong_length=float(L[b & self.strong].sum()))

    def polylines(self, near=None):
        """the contours as chains of mesh edges between junctions (a vertex where other than two contour edges meet):
        [{"verts": [...], "points": array, "length", "strong": fraction of the length on strong edges,
          "angle": the mean dihedral angle (degrees), "closed"}]"""
        m = self.m
        ks = np.nonzero(self.border)[0]
        if near is not None:
            c, r = np.asarray(near[:3], float), float(near[3])
            mid = 0.5 * (self.P0[ks] + self.P1[ks])
            ks = ks[np.linalg.norm(mid - c, axis=1) <= r]
        at = defaultdict(list)
        for k in ks:
            at[int(m.ev[k, 0])].append(int(k)); at[int(m.ev[k, 1])].append(int(k))
        used = set()
        out = []

        def walk(v, k):
            vs, es = [v], []
            while True:
                used.add(k); es.append(k)
                a, b = int(m.ev[k, 0]), int(m.ev[k, 1])
                v = b if a == v else a
                vs.append(v)
                if len(at[v]) != 2:
                    return vs, es, False
                nxt = [k2 for k2 in at[v] if k2 != k]
                if not nxt or nxt[0] in used:
                    return vs, es, vs[0] == vs[-1]
                k = nxt[0]

        starts = [v for v in at if len(at[v]) != 2]
        for v in starts:
            for k in at[v]:
                if k not in used:
                    out.append(walk(v, k))
        for k in ks:  # rings with no junction
            if int(k) not in used:
                out.append(walk(int(m.ev[k, 0]), int(k)))
        res = []
        for vs, es, closed in out:
            P = self.topo.vpos[vs]
            Ls = np.linalg.norm(self.P1[es] - self.P0[es], axis=1)
            res.append(dict(verts=vs, points=P, length=float(Ls.sum()), closed=bool(closed),
                            strong=float(Ls[self.strong[es]].sum() / max(Ls.sum(), 1e-300)),
                            angle=float(np.average(m.ang[es], weights=Ls) if Ls.sum() > 0 else 0.0)))
        return res

    def faces(self):
        """per face label: triangles, area, centroid, normal spread (degrees: under 1, flat)"""
        out = {}
        groups = defaultdict(list)
        for i, l in enumerate(self.labels.tolist()):
            groups[l].append(i)
        for l, ix in groups.items():
            ix = np.array(ix)
            w = self.areas[ix]
            n = (self.m.N[ix] * w[:, None]).sum(axis=0)
            n /= max(np.linalg.norm(n), 1e-300)
            spread = float(np.degrees(np.arccos(np.clip(self.m.N[ix] @ n, -1, 1))).max())
            out[int(l)] = dict(triangles=int(len(ix)), area=float(w.sum()), centroid=((self.cents[ix] * w[:, None]).sum(axis=0) / max(w.sum(), 1e-300)).tolist(),
                               spread=spread, flat=spread < 1.0)
        return out

    # (against a B-Rep)
    def _dense(self, step):
        """the contour segments sampled every `step` mm: points, and the segment each came from"""
        ks = np.nonzero(self.border)[0]
        A, B = self.P0[ks], self.P1[ks]
        L = np.linalg.norm(B - A, axis=1)
        n = np.maximum(1, np.ceil(L / step).astype(int))
        seg = np.repeat(ks, n + 1)
        t = np.concatenate([np.linspace(0.0, 1.0, k + 1) for k in n])
        P = np.repeat(A, n + 1, axis=0) + t[:, None] * np.repeat(B - A, n + 1, axis=0)
        return P, seg

    def contour_dist(self, P, step, with_seg=False):
        """the distance of each point from the nearest contour segment (and, with_seg, that segment's index)"""
        from scipy.spatial import cKDTree
        if self._kd is None or self._kd[0] != step:
            D, seg = self._dense(step)
            self._kd = (step, cKDTree(D), seg)
        _, kd, seg = self._kd
        if not len(P):
            return (np.zeros(0), np.zeros(0, dtype=int)) if with_seg else np.zeros(0)
        _, j = kd.query(P, k=min(4, kd.n))
        j = np.atleast_2d(j)
        if j.shape[0] != len(P):
            j = j.T
        d = np.full(len(P), np.inf)
        best = np.zeros(len(P), dtype=int)
        for c in range(j.shape[1]):
            k = seg[j[:, c]]
            dk = _seg_dist(P, self.P0[k], self.P1[k])
            better = dk < d
            d = np.where(better, dk, d)
            best = np.where(better, k, best)
        return (d, best) if with_seg else d

    def follow(self, shape, on=None, near=None, n_worst=15):
        """
        Every edge of the B-Rep sampled and measured from the contours (on: within `on` mm), and every strong contour
        edge from the B-Rep's edges. Returns a dict: per edge (length, max distance, fraction on, midpoint, the kinds of
        the faces it parts), the totals, the worst edges, the strong contours no edge covers.
        """
        from scipy.spatial import cKDTree
        from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
        on = float(on) if on else 5.0 * R.auto_tol(self.diag)
        step = 0.5 * on
        emap = R.edge_face_map(shape)
        fidx = {}
        for n_, f in enumerate(R.explore(shape, R.TopAbs_FACE)):
            fidx.setdefault(f.__hash__(), []).append((f, n_ + 1))

        def face_no(f):
            for f2, n_ in fidx.get(f.__hash__(), ()):
                if f2.IsSame(f):
                    return n_
            return 0

        kinds = {}

        def kind(f):
            n_ = face_no(f)
            if n_ not in kinds:
                kinds[n_] = str(BRepAdaptor_Surface(R.td_Face(f)).GetType()).split("_")[-1].replace("Surface", "")
            return kinds[n_]

        c_near = None if near is None else (np.asarray(near[:3], float), float(near[3]))
        edges, samples = [], []
        for i in range(1, R._size(emap) + 1):
            e = R.td_Edge(emap.FindKey(i))
            if R.bt_Degenerated(e):
                continue
            try:
                cv = BRepAdaptor_Curve(e)
                t0, t1 = cv.FirstParameter(), cv.LastParameter()
                P = np.array([[q.X(), q.Y(), q.Z()] for q in (cv.Value(float(t)) for t in np.linspace(t0, t1, 9))])
                L = float(np.linalg.norm(np.diff(P, axis=0), axis=1).sum())
                n = int(min(400, max(9, math.ceil(L / step) + 1)))
                if n > 9:
                    P = np.array([[q.X(), q.Y(), q.Z()] for q in (cv.Value(float(t)) for t in np.linspace(t0, t1, n))])
                ctype = str(cv.GetType()).split("_")[-1]
            except Exception:
                continue
            if c_near is not None and np.linalg.norm(P - c_near[0], axis=1).min() > c_near[1]:
                continue
            fl = emap.FindFromIndex(i)
            fs = []
            it = R.TopTools_ListIteratorOfListOfShape(fl) if hasattr(R, "TopTools_ListIteratorOfListOfShape") else None
            try:
                fs = [R.td_Face(x) for x in fl]
            except Exception:
                fs = []
                if it is not None:
                    while it.More():
                        fs.append(R.td_Face(it.Value())); it.Next()
            seams = len(fs) == 2 and fs[0].IsSame(fs[1])
            edges.append(dict(curve=ctype, length=L, faces=[face_no(f) for f in fs], kinds=[kind(f) for f in fs], seam=bool(seams), mid=P[len(P) // 2].tolist()))
            samples.append(P)
        # (off a contour by less than a facet: a contour runs alongside and the edge isn't on it - a boundary moved by a
        # row of facets; further: no contour there at all, which may be the detector's miss - long facets meeting at a
        # tangent edge often show nothing)
        facet = float(np.median(np.linalg.norm(self.P1 - self.P0, axis=1)))
        for E, P in zip(edges, samples):
            # ⚠️ THE CONTOUR'S VERTICES ON THE EDGE, NOT ITS CHORDS. An exact curve runs through the mesh's vertices and
            # between two of them stands off their chord by its sag (test17's r 21.5 circles, 0.047 off the 47-gon's
            # sides; a thread's helix more): measured from the chords, every exact edge looked moved. So each sample is
            # matched to its nearest contour segment, and that segment's ends are measured from the edge - ends beyond
            # the edge's own ends left out (the next contour along).
            d, k = self.contour_dist(P, step, with_seg=True)
            Pd = P if len(P) >= 2 else np.vstack([P, P])
            A_, B_ = Pd[:-1], Pd[1:]

            def to_edge(Q):
                """distance of each point from the sampled edge, and whether its nearest point is one of the edge's ends"""
                dd = np.full(len(Q), np.inf)
                tt = np.zeros(len(Q))
                for s_ in range(len(A_)):
                    ab = B_[s_] - A_[s_]
                    L2 = max(float(ab @ ab), 1e-300)
                    t = np.clip(((Q - A_[s_]) @ ab) / L2, 0.0, 1.0)
                    ds = np.linalg.norm(Q - (A_[s_] + t[:, None] * ab), axis=1)
                    better = ds < dd
                    dd = np.where(better, ds, dd)
                    tt = np.where(better, s_ + t, tt)
                end = (tt <= 1e-9) | (tt >= len(A_) - 1e-9)
                return dd, end

            ku = np.unique(k)
            e0, x0 = to_edge(self.P0[ku])
            e1, x1 = to_edge(self.P1[ku])
            # (an end past the edge's own ends doesn't count; one that is a contour going off sideways - its other end
            # on the edge, it is far - is another contour meeting the edge, not this one's)
            e0 = np.where(x0 & (e0 > on), 0.0, e0)
            e1 = np.where(x1 & (e1 > on), 0.0, e1)
            side = (np.minimum(e0, e1) <= on) & (np.maximum(e0, e1) > on)
            off_k = dict(zip(ku.tolist(), np.where(side, 0.0, np.maximum(e0, e1)).tolist()))
            dv = np.array([off_k[int(x)] for x in k])
            dv = np.where(d > facet, np.maximum(dv, d), dv)
            seg_l = np.linalg.norm(np.diff(P, axis=0), axis=1)
            ok = (dv[:-1] <= on) & (dv[1:] <= on)
            d = dv
            E["max"] = float(d.max())
            E["on"] = float(seg_l[ok].sum() / max(seg_l.sum(), 1e-300))
            E["class"] = "on" if E["on"] >= 0.999 else ("moved" if E["max"] <= facet else "unseen")
        real = [E for E in edges if not E["seam"]]
        L_all = sum(E["length"] for E in real)
        L_on = sum(E["length"] * E["on"] for E in real)
        L_moved = sum(E["length"] * (1.0 - E["on"]) for E in real if E["class"] == "moved")
        L_unseen = sum(E["length"] * (1.0 - E["on"]) for E in real if E["class"] == "unseen")
        # (the moved ones first, the longest stretch off first; a closed curve's seam is apart)
        worst = sorted([E for E in real if E["on"] < 0.999], key=lambda E: (E["class"] != "moved", -(1.0 - E["on"]) * E["length"]))[:n_worst]
        # the strong contours no edge of the B-Rep covers
        ks = np.nonzero(self.border & self.strong)[0]
        if c_near is not None:
            mid = 0.5 * (self.P0[ks] + self.P1[ks])
            ks = ks[np.linalg.norm(mid - c_near[0], axis=1) <= c_near[1]]
        unc_len = 0.0
        unc = []
        if len(ks) and samples:
            kd = cKDTree(np.vstack([np.vstack([P[:-1], 0.5 * (P[:-1] + P[1:])]) for P in samples]))
            for k in ks:
                Q = self.P0[k] + np.linspace(0.0, 1.0, 5)[:, None] * (self.P1[k] - self.P0[k])
                dd, _ = kd.query(Q)
                if float(dd.max()) > on + step:
                    Lk = float(np.linalg.norm(self.P1[k] - self.P0[k]))
                    unc_len += Lk
                    unc.append(dict(mid=(0.5 * (self.P0[k] + self.P1[k])).tolist(), length=Lk, angle=float(self.m.ang[k])))
        strong_len = float(np.linalg.norm(self.P1[ks] - self.P0[ks], axis=1).sum()) if len(ks) else 0.0
        unc.sort(key=lambda u: -u["length"])
        return dict(on=on, facet=facet, edges=len(real), seams=len(edges) - len(real), length=L_all, length_on=L_on,
                    length_moved=L_moved, length_unseen=L_unseen,
                    edges_moved=sum(1 for E in real if E["class"] == "moved"), edges_unseen=sum(1 for E in real if E["class"] == "unseen"),
                    edges_off=sum(1 for E in real if E["on"] < 0.999), worst=worst, all=edges,
                    strong_length=strong_len, strong_uncovered=unc_len, uncovered=unc[:n_worst])

    def step_faces(self, shape, defl=0.01, margin=0.03):
        """per triangle: the face of `shape` (a conversion of this mesh, in its frame) it lies on - of the faces within
        `margin` the one whose normal is the triangle's own, then the nearest; -1 off every face"""
        from align import tri_of
        from icp import tri_index
        tA, fA, _, _ = tri_of(shape, defl)
        idx = tri_index(tA)
        nA = np.cross(tA[:, 1] - tA[:, 0], tA[:, 2] - tA[:, 0])
        nA /= np.maximum(np.linalg.norm(nA, axis=1), 1e-300)[:, None]
        pi, ti, d, _ = idx.near(self.cents, margin)
        f = fA[ti]
        o = np.lexsort((d, f, pi)); pi, ti, d, f = pi[o], ti[o], d[o], f[o]
        first = np.r_[True, (pi[1:] != pi[:-1]) | (f[1:] != f[:-1])]; pi, ti, d, f = pi[first], ti[first], d[first], f[first]
        ang = np.degrees(np.arccos(np.clip(np.abs(np.einsum("ij,ij->i", self.m.N[pi], nA[ti])), 0.0, 1.0)))
        o = np.lexsort((d, np.round(ang / 0.2), pi)); pi, f = pi[o], f[o]
        first = np.r_[True, pi[1:] != pi[:-1]]
        out = np.full(len(self.labels), -1); out[pi[first]] = f[first]
        return out

    def hints(self, shape, frag=HINT_FRAG, loose=HINT_LOOSE, min_tris=HINT_TRIS):
        """
        refit's hints (refit.py --hints) where the conversion `shape` cut one of these faces into pieces: the face that
        one plane, cylinder or cone holds within FIT_TOL always (refit fits it again: a wrong one goes back); one only
        a torus or sphere holds within `loose` mm, or none (one free-form patch), only if the conversion cut it into
        `frag` faces or more. ⚠️ ONLY WHERE THE CONVERSION CUT: where its face is larger than ours, ours is the one cut
        (test0: 14 of 14 such faces were halves of a whole CAD face). ⚠️ NOT ON A FEW PIECES: a tangent torus, sphere
        and cylinder this file sees as one face, the conversion parts right into 2-12 analytic faces (test13: 9 free-
        form hints, 57 -> 48 whole faces); a free-form wall it leaves as mesh comes in 15-76 (test12_foro). ⚠️ LESS ITS
        EXACT CURVED PIECES: a free-form patch over the whole face took test18's tube bends - 27 of 104 cylinders and 7
        of 21 tori gone into B-splines, the largest tolerance doubled. The conversion's cylinders, cones, tori whose
        facets' vertices lie on them within HINT_EXACT stay; the hint is what is left, each connected piece still cut
        in two or more. (Not the curved share as a test: test12's B-spline walls, one CAD face each, come in strips of
        cylinders 12-78% of the area, and without those hints its false contours went 2960 -> 4417 mm.)
        Returns [{"type", "label", "points" (centroids), "areas"}].
        """
        sf = self.step_faces(shape)
        from OCP.BRepAdaptor import BRepAdaptor_Surface
        stype = [str(BRepAdaptor_Surface(R.td_Face(f)).GetType()).split("_")[-1] for f in R.explore(shape, R.TopAbs_FACE)]
        curved = [t in ("Cylinder", "Cone", "Torus", "Sphere") for t in stype]
        spline = [t in ("BSplineSurface", "BezierSurface") for t in stype]
        m = self.m
        P = m.topo.vpos
        exact = {}

        def is_exact(p):
            """the conversion's face p is a cylinder, cone, torus or sphere its facets' vertices lie on"""
            if p < 0 or not curved[p]:
                return False
            if p not in exact:
                g = np.nonzero(sf == p)[0]
                ok = False
                if len(g) >= 4:
                    V = P[np.unique(m.tv[g])]
                    ok = min(r for r, _ in _surfaces(m, g)) < HINT_EXACT
                    if not ok:
                        try:
                            q = R.fit_torus(self.cents[g], m.N[g], m.area[g])
                            q = R.lm_refine(q, V, stall=True) if q is not None else None
                            ok = q is not None and float(np.abs(q.dist(V)).max()) < HINT_EXACT
                        except Exception:
                            ok = False
                exact[p] = ok
            return exact[p]

        def kind_of(g):
            """a cylinder or cone within HINT_AXIAL x FIT_TOL, a torus or sphere within `loose`, else freeform"""
            V = P[np.unique(m.tv[g])]
            # ⚠️ THE CYLINDER BEFORE THE SPHERE: a wall one facet tall, a few strips on a cylinder within 5.6e-3 (test9's
            # rim) is a "sphere" within `loose` too - and refit made it one
            ax = _surfaces(m, g, scan=True)
            if len(ax) > 1 and ax[1][0] < HINT_AXIAL * FIT_TOL:
                return "cylinder" if abs(float(ax[1][1].prim.slope)) < 1e-3 else "cone"
            if ax[0][0] < FIT_TOL:     # (a flat piece is a "sphere" r 9000 within `loose` - refit has no radius cap)
                return "plane"
            for k, fit in (("torus", lambda: R.fit_torus(self.cents[g], m.N[g], m.area[g])), ("sphere", lambda: R.fit_sphere(V))):
                try:
                    q = fit()
                    q = R.lm_refine(q, V, stall=True) if q is not None else None
                except Exception:
                    q = None
                if q is not None and float(np.abs(q.dist(V)).max()) < loose:
                    return k
            return "freeform"

        told = _repeated(m, self.labels)      # (self.labels: spline_unions makes them one in lab)

        def own_round(l, ts):
            """⚠️ A B-SPLINE THAT IS OUR FACE, BUT A CYLINDER, TORUS OR SPHERE: test17's slots, copies of each other, came
            some torus and some B-spline, their strips r 1.5 all B-splines but one. The round's hint where its vertices
            tell it: a cylinder or cone within HINT_ROUND but for its ends, HINT_TURN degrees of turn (test9's walls of 6
            facets, r 403-569, turn a few: cylinder and cone alike) and a copy elsewhere (test12's true B-splines lie on
            a cylinder within 7e-5..9e-4) - else None"""
            if len(ts) < CRUMB_TRIS or len(np.unique(m.tv[ts])) <= 7:
                return None
            s = _wall_but_an_end(m, ts, HINT_ROUND, ROUND_END, ROUND_OFF)
            if s is None:
                return round_hint(l, ts)
            if s[0][0] < FIT_TOL or len(s) < 2 or not told(l):
                return None
            ax = np.asarray(s[1][1].prim.axis, float)
            N = m.N[ts] - np.outer(m.N[ts] @ ax, ax)
            N /= np.maximum(np.linalg.norm(N, axis=1), 1e-300)[:, None]
            return auto_hint(l, ts, s) if float((N @ N.T).min()) <= math.cos(math.radians(HINT_TURN)) else None

        def pieces(sel):
            """the connected pieces of the triangles sel (across the mesh's edges)"""
            on = np.zeros(len(self.labels), bool); on[sel] = True
            a, b = m.ef[:, 0], m.ef[:, 1]
            k = on[a] & on[b]
            par = {int(t): int(t) for t in sel}

            def find(x):
                while par[x] != x:
                    par[x] = par[par[x]]; x = par[x]
                return x
            for x, y in zip(a[k].tolist(), b[k].tolist()):
                rx, ry = find(x), find(y)
                if rx != ry:
                    par[rx] = ry
            comp = defaultdict(list)
            for t in sel:
                comp[find(int(t))].append(int(t))
            return [np.array(c) for c in comp.values()]
        def coarse_exact(ts, tol=SMALL_TOL):
            """...but a curved face of a few large facets, SMALL_VERTS vertices on a cylinder or cone within
            `tol` and on no plane, is one surface whatever its count (test9: a wall r 403 mm, 236 mm2 in 5
            triangles, cut in 5 flats)"""
            if len(ts) < 3 or len(np.unique(m.tv[ts])) < SMALL_VERTS - 1:
                return False
            s = _surfaces(m, ts, scan=True)
            return s[0][0] >= FIT_TOL and len(s) > 1 and s[1][0] < tol

        def auto_hint(l, g, s):
            h = dict(type="auto", label=f"contours face {l}", points=self.cents[g].tolist(), areas=self.areas[g].tolist(), max_dev=HINT_DEV)
            if len(s) > 1 and getattr(s[1][1], "prim", None) is not None:
                p = s[1][1].prim      # (refit's start where the facets' normals can't tell the axis - see fit_hint)
                h["surface"] = dict(kind="axial", center=np.asarray(p.center, float).tolist(), axis=np.asarray(p.axis, float).tolist(),
                                    r0=float(p.r0), slope=float(p.slope))
            return h
        out = []
        lab, copied = spline_unions(m, self.labels, sf, spline)
        groups = defaultdict(list)
        for i, l in enumerate(lab.tolist()):
            groups[l].append(i)
        nbs = defaultdict(set)
        a_, b_ = m.ef[:, 0], m.ef[:, 1]
        for k in np.nonzero(lab[a_] != lab[b_])[0]:
            nbs[int(lab[a_[k]])].add(int(lab[b_[k]])); nbs[int(lab[b_[k]])].add(int(lab[a_[k]]))

        on_step = np.bincount(sf[sf >= 0], self.areas[sf >= 0], len(stype))

        def hosts(A):
            """the conversion's faces a blend of area A takes nothing from"""
            return np.flatnonzero(on_step > BITE_HOST * A)

        def less_hosts(l, ts):
            """ts less what lies on those faces - all of a face with copies: test17's blends of 207 triangles, eight
            alike, one short of 24 the wall had taken - 6 of them came out a face of their own"""
            return ts if told(l) else ts[~np.isin(sf[ts], hosts(float(self.areas[ts].sum())))]

        def round_hint(l, g):
            """⚠️ A WHOLE ROUND THE CONVERSION CUT: the face one torus or sphere holds within BAND_EXACT (its axis also
            from the faces around - _exact_round), as one hint with that surface for refit to start from. p25's rim
            tori, needles whose normals give refit no axis: hinted "freeform" piece by piece, they came back B-splines
            or nothing"""
            if len(g) < BAND_HOST:
                return None
            p = _exact_round(m, g, BAND_EXACT, _nb_axes(m, groups, nbs, l, BAND_EXACT))
            if p is None:
                return None
            if p.kind == R.TORUS:
                s = dict(kind="torus", center=np.asarray(p.center, float).tolist(), axis=np.asarray(p.axis, float).tolist(),
                         r0=float(p.r0), r1=float(p.r1))
            else:
                s = dict(kind="sphere", center=np.asarray(p.center, float).tolist(), r0=float(p.r0))
            return dict(type="auto", label=f"contours face {l}", points=self.cents[g].tolist(), areas=self.areas[g].tolist(),
                        max_dev=HINT_DEV, surface=s)
        for l, ts in groups.items():
            ts = np.asarray(ts)
            # (within FIT_TOL as any hint: test9's rim, 5 triangles on a cone within 2.3e-3 cut in 4 flats)
            if len(ts) < min_tris and not coarse_exact(ts, FIT_TOL):
                continue
            A = float(self.areas[ts].sum())
            pf = np.unique(sf[ts])
            share = np.array([self.areas[ts[sf[ts] == p]].sum() for p in pf])
            if l in copied and share.max() < HINT_COVER * A:
                # (a copy of faces one B-spline holds elsewhere: one free-form face, however the conversion cut it)
                out.append(dict(type="freeform", label=f"contours face {l}", points=self.cents[ts].tolist(),
                                areas=self.areas[ts].tolist(), max_dev=HINT_DEV))
                continue
            # ⚠️ A BLEND WITH ITS BORDER ROWS ON THE FACES BESIDE: test17's ten arches over the slots, B-splines whole but
            # for 5-13 triangles the walls' cylinders took a tooth at a time - and the smooth curve through the teeth waved
            # 0.2 mm off the rim. One free-form face, all of it, the conversion's own B-spline lying wholly in it.
            # ⚠️ BUT WHAT A WALL FAR LARGER HAS (BITE_HOST): three triangles taken from its r 21.5 knob, a polygon of 47
            # strips, and the knob came in two cylinders and 32 flats.
            top = int(pf[share.argmax()])
            if (len(ts) >= BITE_FACE and top >= 0 and spline[top] and HINT_BITE * A <= share.max() <= BITE_LEFT * A
                    and share.max() >= HINT_COVER * float(self.areas[sf == top].sum())):
                bites = [q for q in pf.tolist() if q >= 0 and q != top and float(self.areas[ts[sf[ts] == q]].sum()) < 0.5 * float(self.areas[sf == q].sum())]
                if (int(np.isin(sf[ts], bites).sum()) >= BITE_TRIS and min(r for r, _ in _surfaces(m, ts, scan=True)[:2]) >= FIT_TOL
                        and round_hint(l, ts) is None):
                    g = less_hosts(l, ts)
                    out.append(dict(type="freeform", label=f"contours face {l}", points=self.cents[g].tolist(),
                                    areas=self.areas[g].tolist(), max_dev=HINT_DEV))
                    continue
            # ⚠️ SLIVERS ARE A CUT TOO: test17's elbow, 16 mm2 one free-form face holds within 1.4e-3, came as a B-spline
            # over 96% of it, a 13-facet one and two loose triangles - past HINT_COVER, no hint, the slivers left. Flats
            # and B-splines of the conversion lying wholly in our face, beside the large B-spline. Only where no plane,
            # cylinder or cone holds ours: a cylinder 4e-3 off for a B-spline the conversion had right left four slivers of
            # 0.18 mm2 for two of 0.015 (test17)
            slivers = [q for q, a_q in zip(pf.tolist(), share.tolist()) if top >= 0 and spline[top] and q >= 0 and q != top
                       and (spline[q] or stype[q] == "Plane") and a_q >= HINT_COVER * float(self.areas[sf == q].sum())]
            if share.max() >= HINT_COVER * A and not (slivers and min(x[0] for x in _surfaces(m, ts, scan=True)[:2]) >= FIT_TOL):
                # ⚠️ ...UNLESS THAT ONE FACE IS A B-SPLINE OVER AN EXACT CYLINDER OR CONE: test9's floor and walls
                # (r 77, r 249, within 1e-6) and test12/14's cylinders r 0.4-8 came as pieces of B-splines.
                # Not where ours is that B-spline (holds HINT_COVER of it): the conversion drew the same face and
                # chose the B-spline - test9's walls of 6 facets (cylinder and cone both within 1e-6, mirror halves
                # came r 569 cylinder and r 403 cone, rim circles -> ellipses) and its r 271 wall under the letters
                # (16 ellipses of their blends lost).
                p = int(pf[share.argmax()])
                if p >= 0 and spline[p] and A < HINT_COVER * float(self.areas[sf == p].sum()):
                    s = _surfaces(m, ts, scan=True)
                    # ⚠️ EXACT ONLY, AND 8 VERTICES AT LEAST (a cone fits 6 always, a true B-spline of test12 fit 7
                    # within 6e-6): test12/14's true CAD cylinders within 4.3e-6, its true B-splines a cylinder within
                    # 7e-5..9e-4 - 22 of 37 within HINT_EXACT were B-splines (test15's thread alike: cut into 14
                    # cylinder pieces, +28 false circles)
                    if s[0][0] >= FIT_TOL and len(s) > 1 and s[1][0] < HINT_SPLINE and len(np.unique(m.tv[ts])) > 7:
                        out.append(auto_hint(l, ts, s))
                        continue
                # (or that round, short of triangles its copies have: test17's strips, one a cylinder with four of the blends')
                h = own_round(l, ts) if p >= 0 and (spline[p] or (curved[p] and share.max() < BITE_LEFT * A and told(l))) else None
                if h is not None:
                    out.append(h)
                continue
            s = _surfaces(m, ts, scan=True)
            kind = "plane" if s[0][0] < FIT_TOL else "auto" if len(s) > 1 and s[1][0] < FIT_TOL else None
            if kind is None:
                h = round_hint(l, ts)
                if h is not None:
                    # Do not force a whole round again when the conversion
                    # already made that kind of round as its dominant face.
                    # The remaining facets may be real neighbours, not slivers
                    # of a face the second pass has to rebuild.
                    wanted = h.get("surface", {}).get("kind")
                    if (top >= 0 and wanted and stype[top].lower() == wanted
                            and share.max() >= ROUND_REDUNDANT * A):
                        continue
                    out.append(h)
                    continue
                # ⚠️ ...BUT A FREE-FORM FACE IN FREE-FORM PIECES IS CUT, HOWEVER FEW: test9's chamfer and blend
                # patches came in 2-12 B-spline pieces, its coarse blends (6-60 triangles, 25-90 mm2) in planes
                # of a facet or two - 840 mm2, no hint. The conversion's own patches and flats, not the analytic
                # faces test13's tangent fillets part into: those few pieces only if all
                # B-splines or planes, less the exact ones.
                few = len(pf) < frag
                flat_or_free = lambda p: p >= 0 and (spline[int(p)] or stype[int(p)] == "Plane")
                ex = np.array([is_exact(int(p)) for p in sf[ts]])
                # (a few triangles of a face with copies happen to lie on a cylinder: test17's blend, less 6 of its 100,
                # lost its corner as well, cut off by them - a flat by itself)
                whole = told(l) and sum(a_p for p, a_p in zip(pf.tolist(), share.tolist()) if p >= 0 and curved[p]) < HINT_PART * A
                keep = ts if whole else ts[~ex]
                ps = [int(p) for p in np.unique(sf[keep])]
                # ⚠️ AN ANALYTIC FACE THAT ONLY REACHES INTO OURS IS NOT A PIECE OF IT: most of it lies past our border,
                # on a surface ours leaves. test17's blend under a rod, 18 triangles up to 0.04 mm off the cylinder
                # above it, went half to that cylinder and half to a patch of 7.
                reach = [(a_p, a_p < 0.5 * on_step[p]) for p, a_p in zip(pf.tolist(), share.tolist()) if p >= 0 and curved[p]]
                if few and len(ts) >= CRUMB_TRIS and all(q for _, q in reach) and sum(a_p for a_p, _ in reach) >= HINT_PART * A:
                    out.append(dict(type="freeform", label=f"contours face {l}", points=self.cents[ts].tolist(),
                                    areas=self.areas[ts].tolist(), max_dev=HINT_DEV))
                    continue
                if few and not whole and not all(flat_or_free(p) for p in ps):
                    # ⚠️ ...LESS THOSE ANALYTIC PIECES, NOT THE WHOLE FACE, WHERE FLATS OF A FACET OR THREE ARE LEFT:
                    # test9's top rims (12-47 mm2) in B-splines and single-facet flats beside one cone or cylinder
                    # the vertices miss by 2.6e-3 - no hint, the flats left. With no such flat the analytic pieces
                    # are the face's (test13's fillet: B-splines, a torus and cylinders - hinted, 59 -> 67 faces)
                    if not any(p >= 0 and stype[p] == "Plane" and int((sf == p).sum()) <= 3 for p in ps):
                        continue
                    big = {p for p in ps if not flat_or_free(p) and int((sf == p).sum()) >= 4}
                    keep = keep[~np.isin(sf[keep], list(big))] if big else keep
                for g in pieces(keep):
                    if len(np.unique(sf[g])) < 2:
                        continue
                    if len(g) >= min_tris:
                        # (a face with copies is what they are: test17's five bridges, a torus within 7e-3 on two of them)
                        kind = kind_of(g)
                        out.append(dict(type="freeform" if kind in ("torus", "sphere") and told(l) else kind, label=f"contours face {l}", points=self.cents[g].tolist(), areas=self.areas[g].tolist(), max_dev=HINT_DEV))
                    elif coarse_exact(g, FIT_TOL):
                        # ⚠️ ...AND A FEW COARSE FLATS ONE CYLINDER OR CONE HOLDS: test9's top rim, five single-
                        # triangle flats (7 vertices on a cone within 2.1e-3) an exact cylinder parted from its
                        # B-spline - too few for a patch, left as triangles
                        out.append(auto_hint(l, g, _surfaces(m, g, scan=True)))
                continue
            out.append(auto_hint(l, ts, s) if kind == "auto" else
                       dict(type=kind, label=f"contours face {l}", points=self.cents[ts].tolist(), areas=self.areas[ts].tolist(), max_dev=HINT_DEV))
        hinted = {tuple(q) for h in out for q in h["points"]}
        for l in fused_faces(self.labels, sf, spline, self.areas, told):
            ts = np.nonzero(self.labels == l)[0]
            if len(ts) < min_tris or any(tuple(q) in hinted for q in self.cents[ts].tolist()):
                continue
            s = _surfaces(m, ts, scan=True)
            if s[0][0] < FIT_TOL:
                out.append(dict(type="plane", label=f"contours face {l}", points=self.cents[ts].tolist(), areas=self.areas[ts].tolist(), max_dev=HINT_DEV))
            elif len(s) > 1 and s[1][0] < FIT_TOL:
                out.append(auto_hint(l, ts, s))
            else:
                s = _wall_but_an_end(m, ts)
                if s is not None and s[0][0] >= FIT_TOL:
                    out.append(auto_hint(l, ts, s))
                elif s is None and told(l):
                    ts = less_hosts(l, ts)
                    out.append(dict(type="freeform", label=f"contours face {l}", points=self.cents[ts].tolist(), areas=self.areas[ts].tolist(), max_dev=HINT_DEV))
        return out


# --- against the true CAD -------------------------------------------------------------------------

def evaluate(m, lab, of, areas):
    """the faces lab against the CAD's of (ground_truth); the triangles with no CAD face (-1) left out"""
    known = (of[m.ef] >= 0).all(axis=1)
    a, b = m.ef[known, 0], m.ef[known, 1]
    true = of[a] != of[b]
    pred = lab[a] != lab[b]
    smooth = m.ang[known] < 10.0
    L = m.len[known]
    out = dict(off_cad=int((of < 0).sum()), edges=len(a), cad=int(true.sum()), caught=float((pred & true).sum() / max(true.sum(), 1)), false=float((pred & ~true).sum() / max((~true).sum(), 1)),
               smooth_cad=int((true & smooth).sum()), smooth_caught=float((pred & true & smooth).sum() / max((true & smooth).sum(), 1)))
    # faces: a CAD face is whole if 95% of its area is in one predicted face, and that face is 95% its own
    A_tp = defaultdict(float); A_t = defaultdict(float); A_p = defaultdict(float)
    for i in np.nonzero(of >= 0)[0]:
        A_tp[(int(of[i]), int(lab[i]))] += areas[i]; A_t[int(of[i])] += areas[i]; A_p[int(lab[i])] += areas[i]
    whole = split = merged = 0
    whole_area = 0.0
    best = {}
    for (t, p), ar in A_tp.items():
        if ar > best.get(t, (0, None))[0]:
            best[t] = (ar, p)
    for t, (ar, p) in best.items():
        comp = ar / A_t[t]; pur = ar / A_p[p]
        if comp >= 0.95 and pur >= 0.95:
            whole += 1; whole_area += A_t[t]
        elif comp < 0.95:
            split += 1
        else:
            merged += 1
    out.update(cad_faces=len(A_t), pred_faces=len(A_p), whole=whole, split=split, merged=merged, area=float(sum(A_t.values())), whole_area=whole_area,
               cad_len=float(L[true].sum()), caught_len=float(L[pred & true].sum()), false_len=float(L[pred & ~true].sum()),
               smooth_len=float(L[true & smooth].sum()), smooth_caught_len=float(L[pred & true & smooth].sum()))
    return out


def surf_sig(shA):
    """one id per underlying surface: two CAD faces on the same plane / cylinder / cone / sphere / torus are one surface"""
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    sig, ids = [], {}
    for n, f in enumerate(R.explore(shA, R.TopAbs_FACE)):
        s_ = BRepAdaptor_Surface(R.td_Face(f)); t = str(s_.GetType()).split("_")[-1]
        r = lambda x, d=3: round(float(x), d) + 0.0
        try:
            if t == "Plane":
                p = s_.Plane(); n_ = p.Axis().Direction(); o = p.Location()
                v = np.array([n_.X(), n_.Y(), n_.Z()]); d = float(v @ np.array([o.X(), o.Y(), o.Z()]))
                if v[np.argmax(np.abs(v))] < 0: v, d = -v, -d
                key = (t, r(v[0], 4), r(v[1], 4), r(v[2], 4), r(d))
            elif t in ("Cylinder", "Cone", "Sphere", "Torus"):
                g = getattr(s_, t)(); ax = g.Position() if t != "Sphere" else None
                if t == "Sphere":
                    o = g.Location(); key = (t, r(o.X()), r(o.Y()), r(o.Z()), r(g.Radius()))
                else:
                    dd = ax.Direction(); o = ax.Location(); v = np.array([dd.X(), dd.Y(), dd.Z()]); p0 = np.array([o.X(), o.Y(), o.Z()])
                    if v[np.argmax(np.abs(v))] < 0: v = -v
                    q = p0 - (p0 @ v) * v if t == "Cylinder" else p0
                    rad = (g.Radius(),) if t == "Cylinder" else ((g.RefRadius(), g.SemiAngle()) if t == "Cone" else (g.MajorRadius(), g.MinorRadius()))
                    key = (t, r(v[0], 4), r(v[1], 4), r(v[2], 4), r(q[0]), r(q[1]), r(q[2])) + tuple(r(x) for x in rad)
            else:
                key = ("face", n)
        except Exception:
            key = ("face", n)
        sig.append(ids.setdefault(key, len(ids)))
    return np.array(sig)


CAD_DEFL = 0.002    # mm: the CAD's tessellation the triangles are measured against
CAD_OFF = 0.1       # mm: a triangle farther than this from the CAD: the two files disagree there, nothing to measure against


def _in_file_order(face, pi, f, cost, out=2.5, step=1.2, back=12.0, bad=0.05):
    """
    The CAD face of each triangle where the file goes through the CAD's faces one after the other (Fusion's do: 0 steps
    back in four of the parts with their CAD): the cheapest way through the faces, each triangle at the cost of
    being on its own (out where it is not near it), a step to another face at the cost `step`, `back` more where it goes
    back (test20: the file and the CAD hold its bodies in another order). Along a tangent border the
    distances alone are a coin's toss, the runs are not. pi: triangles in the file's order, sorted, f their candidate
    faces, cost. None where over `bad` of the triangles end off every face near them: not such a file.
    """
    n, nf = len(face), int(max(f.max(), face.max())) + 1
    at = np.searchsorted(pi, np.arange(n + 1))
    F = np.full(nf, step); F[0] = 0.0
    came = np.full(len(pi), -1)
    base = 0.0
    for i in range(n):
        s, e = at[i], at[i + 1]
        base += out
        if s == e:
            continue
        k = f[s:e]
        new = F[k].copy()
        any_ = int(np.argmin(F))
        for q in range(e - s):
            j = int(np.argmin(F[:k[q]])) if k[q] else any_
            c = F[j] + step + (back if k[q] == 0 else 0.0)
            if F[any_] + step + back < c:
                j, c = any_, F[any_] + step + back
            if c < new[q]:
                new[q] = c; came[s + q] = j
        F[k] = new + cost[s:e] - out
    got = np.empty(n, dtype=int)
    k = int(np.argmin(F)); off = 0
    for i in range(n - 1, -1, -1):
        got[i] = k
        s, e = at[i], at[i + 1]
        q = s + np.nonzero(f[s:e] == k)[0]
        if len(q) == 0:
            off += 1
        elif came[q[0]] >= 0:
            k = int(came[q[0]])
    return got if off <= bad * n else None


def cad_faces(step, shB, topo, m, defl=CAD_DEFL, margin=0.03, stl=None):
    """
    Per triangle of the mesh: the face of the true CAD it was cut from (the CAD aligned by ICP), and how far its
    centroid is from it. ⚠️ NOT THE NEAREST FACE: beside a tangent edge both faces are within a chord's sag of the
    centroid, and the nearest one is a coin's toss (the truth of 12/11 was noisy exactly where it mattered). Of the faces
    within `margin` of the nearest, the one all three corners are on (the next face ends at the edge: the corner on
    the far side is a strip's width from it); then the one whose normal there is the triangle's own - a facet in a plane
    has the plane's normal, the first strip of the round beside it is half a step away; by distance only where the
    normals agree (two patches of one smooth surface). Against exact distances, the triangles on the wrong face: 28
    of test13's 9926 (3389 without the corners), 309 of test12's 53968 (13495).
    stl: the file, for its order (_in_file_order). Returns (face index per triangle, distance per triangle, the CAD shape).
    """
    from align import tri_of
    from icp import align, tri_index
    shA = R.read_input(step)[0]
    tA, fA, _, _ = tri_of(shA, defl)
    idx = tri_index(tA)
    # (often the two are in one frame already, and the ICP is most of the time)
    P = topo.vpos[np.linspace(0, len(topo.vpos) - 1, min(len(topo.vpos), 2500)).astype(int)]
    d = idx.closest(P)[0]
    if np.median(d) <= defl and np.quantile(d, 0.9) <= 10 * defl:
        toA = lambda X: np.asarray(X, float)
    else:
        toA, _, _, tA, fA, _, _ = align(shA, shB, defl=defl)
        idx = tri_index(tA)
    nA = np.cross(tA[:, 1] - tA[:, 0], tA[:, 2] - tA[:, 0])
    nA /= np.maximum(np.linalg.norm(nA, axis=1), 1e-300)[:, None]
    PA = toA(topo.vpos)
    V = PA[m.tv]
    C0 = V.mean(axis=1)                  # (not topo.cents: those of a few long triangles are up to 0.45 mm away)
    nM = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
    nM /= np.maximum(np.linalg.norm(nM, axis=1), 1e-300)[:, None]
    pi, ti, d, _ = idx.near(C0, margin)
    f = fA[ti]
    # per (triangle, CAD face): the closest of the face's triangles
    o = np.lexsort((d, f, pi))
    pi, ti, d, f = pi[o], ti[o], d[o], f[o]
    first = np.r_[True, (pi[1:] != pi[:-1]) | (f[1:] != f[:-1])]
    pi, ti, d, f = pi[first], ti[first], d[first], f[first]
    ang = np.degrees(np.arccos(np.clip(np.abs(np.einsum("ij,ij->i", nM[pi], nA[ti])), 0.0, 1.0)))
    # the farthest of the three corners from the face (its tessellation is within defl of it)
    nf = int(fA.max()) + 1
    vi, wi, dv, _ = idx.near(PA, margin)
    key = vi.astype(np.int64) * nf + fA[wi]
    o = np.lexsort((dv, key))
    key, dv = key[o], dv[o]
    first = np.r_[True, key[1:] != key[:-1]]
    key, dv = key[first], dv[first]
    far = np.zeros(len(pi))
    for j in range(3):
        want = m.tv[pi, j].astype(np.int64) * nf + f
        at = np.minimum(np.searchsorted(key, want), len(key) - 1)
        far = np.maximum(far, np.where(key[at] == want, dv[at], 10 * margin))
    # (corners to within twice the tessellation's own error, the normals to within 0.2 degrees, then the distance)
    o = np.lexsort((d, np.round(ang / 0.2), np.where(far <= 2 * defl, 0, np.round(far / defl)), pi))
    pi, d, f = pi[o], d[o], f[o]
    first = np.r_[True, pi[1:] != pi[:-1]]
    cand = pi, f, np.minimum(1.0, far[o] / 0.01) + np.minimum(1.0, ang[o] / 12.0)
    face = np.zeros(topo.nF, dtype=int); dist = np.full(topo.nF, np.inf)
    face[pi[first]] = f[first]; dist[pi[first]] = d[first]
    if stl is not None:
        import stl_order
        tris = stl_order.read(stl)
        if tris is not None and R.UNIT != 1.0:
            tris = tris * np.float32(R.UNIT)
        at = in_the_file(m, tris) if tris is not None else np.full(topo.nF, -1)
        if (at >= 0).mean() > 0.99:
            # (one the reader changed: after the neighbour it turns least from)
            a, b = m.ef[:, 0], m.ef[:, 1]
            for e in np.argsort(m.ang, kind="stable").tolist() if (at < 0).any() else ():
                for x, y in ((a[e], b[e]), (b[e], a[e])):
                    if at[x] < 0 <= at[y]:
                        at[x] = at[y]
            k = np.argsort(at, kind="stable")
            rank = np.empty(topo.nF, dtype=int); rank[k] = np.arange(topo.nF)
            p = rank[cand[0]]
            w = np.lexsort((cand[1], p))
            got = _in_file_order(face[k], p[w], cand[1][w], cand[2][w])
            if got is not None:
                face[k] = got
                return face, dist, shA
    # a CAD face is in one piece: a scrap of it elsewhere (slivers, whose normal is noise, on two faces' corners) is the
    # neighbour's across its longest side
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    a, b = m.ef[:, 0], m.ef[:, 1]
    for _ in range(6):
        same = face[a] == face[b]
        n, piece = connected_components(coo_matrix((np.ones(int(same.sum())), (a[same], b[same])), shape=(topo.nF,) * 2), directed=False)
        area = np.bincount(piece, m.area, minlength=n)
        own = np.zeros(n, dtype=int); own[piece] = face
        o = np.lexsort((-area, own))
        scrap = np.ones(n, bool); scrap[o[np.r_[True, own[o][1:] != own[o][:-1]]]] = False
        out = scrap[piece]
        if not out.any():
            break
        for x, y in ((a, b), (b, a)):
            k = np.nonzero(out[x] & ~out[y])[0]
            k = k[np.argsort(m.len[k], kind="stable")]           # (the longest last: it stays)
            face[x[k]] = face[y[k]]
    return face, dist, shA


def ground_truth(step, shB, topo, m, stl=None):
    """per triangle: the CAD face it came from, -1 where the CAD is not (CAD_OFF). Faces on one surface that touch counted
    as one: the mesh does not tell them apart - but the order of the file stl does, where its faces were read in it"""
    face, dist, shA = cad_faces(step, shB, topo, m, stl=stl)
    if stl is not None:
        return np.where(dist > CAD_OFF, -1, face)
    sg = surf_sig(shA)[face]
    par = list(range(topo.nF))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x

    for k in range(len(m.ef)):
        a_, b_ = int(m.ef[k, 0]), int(m.ef[k, 1])
        if sg[a_] == sg[b_]:
            ra, rb = find(a_), find(b_)
            if ra != rb: par[ra] = rb
    return np.where(dist > CAD_OFF, -1, np.array([find(i) for i in range(topo.nF)]))


# --- the picture ----------------------------------------------------------------------------------

def render(c, png, at=None, view=(1.0, 1.0, 1.0), span=None, shape=None, size=(1400, 1100)):
    """the contours red (strong thick, weak thin) on the mesh - or on the B-Rep's faces by kind with its edges black"""
    import pyvista as pv
    topo = c.topo
    at = np.asarray(at, float) if at is not None else 0.5 * (topo.vpos.max(axis=0) + topo.vpos.min(axis=0))
    span = float(span) if span else 0.5 * c.diag
    d = np.asarray(view, float); d /= np.linalg.norm(d)
    pl = pv.Plotter(off_screen=True, window_size=size); pl.set_background("white")
    near = lambda P: np.linalg.norm(P - at, axis=1).min() <= 2.5 * span
    if shape is None:
        sel = np.nonzero(np.linalg.norm(c.cents - at, axis=1) <= 2.5 * span)[0]
        V = np.vstack([topo.verts[i] for i in sel]); F = np.hstack([[3, 3 * j, 3 * j + 1, 3 * j + 2] for j in range(len(sel))])
        pl.add_mesh(pv.PolyData(V, F), color="#c8c8c8", show_edges=True, edge_color="#999999", line_width=0.5)
    else:
        from OCP.BRepMesh import BRepMesh_IncrementalMesh
        from OCP.BRep import BRep_Tool
        from OCP.TopLoc import TopLoc_Location
        from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
        col = {"Plane": "#c8c8c8", "Cylinder": "#6aa0e0", "Cone": "#e0b050", "Sphere": "#d070d0", "Torus": "#e06070"}
        BRepMesh_IncrementalMesh(shape, max(1e-3, 1e-3 * span), False, 0.2, True)
        for f in R.explore(shape, R.TopAbs_FACE):
            loc = TopLoc_Location(); tr = R._st(BRep_Tool, "Triangulation")(R.td_Face(f), loc)
            if tr is None:
                continue
            V = np.array([[q.X(), q.Y(), q.Z()] for q in (tr.Node(i).Transformed(loc.Transformation()) for i in range(1, tr.NbNodes() + 1))])
            if not near(V):
                continue
            F = np.array([[3] + [x - 1 for x in tr.Triangle(i).Get()] for i in range(1, tr.NbTriangles() + 1)])
            k = str(BRepAdaptor_Surface(R.td_Face(f)).GetType()).split("_")[-1]
            pl.add_mesh(pv.PolyData(V, F.ravel()), color=col.get(k, "#70c070"), smooth_shading=True)
        for e in R.explore(shape, R.TopAbs_EDGE):
            try:
                a = BRepAdaptor_Curve(R.td_Edge(e))
                P = np.array([[q.X(), q.Y(), q.Z()] for q in (a.Value(float(t)) for t in np.linspace(a.FirstParameter(), a.LastParameter(), 40))])
            except Exception:
                continue
            if near(P):
                pl.add_mesh(pv.lines_from_points(P), color="black", line_width=2)
    for strong, w in ((False, 1.5), (True, 3.5)):
        ks = np.nonzero(c.border & (c.strong == strong))[0]
        if not len(ks):
            continue
        mid = 0.5 * (c.P0[ks] + c.P1[ks])
        ks = ks[np.linalg.norm(mid - at, axis=1) <= 2.5 * span]
        if not len(ks):
            continue
        P = np.empty((2 * len(ks), 3)); P[0::2] = c.P0[ks]; P[1::2] = c.P1[ks]
        L = pv.PolyData(P); L.lines = np.hstack([[2, 2 * i, 2 * i + 1] for i in range(len(ks))])
        pl.add_mesh(L, color="red", line_width=w)
    up = (0, 0, 1) if abs(d[2]) < 0.9 else (0, 1, 0)
    pl.camera_position = [tuple(at + d * 3 * span), tuple(at), up]
    pl.camera.view_angle = 2.0 * math.degrees(math.atan(1.0 / 3.0))
    pl.screenshot(png)


# --- command line ---------------------------------------------------------------------------------

def _vec(s, n):
    v = [float(x) for x in s.replace(";", ",").split(",")]
    if len(v) != n:
        raise argparse.ArgumentTypeError(f"{n} numbers, comma-separated")
    return v


def main(argv=None):
    ap = argparse.ArgumentParser(description="The CAD's edges read from the mesh alone (see the docstring).", formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mesh", help=".stl, or a .step born from a mesh")
    ap.add_argument("orig", nargs="?", help="(old usage) the true CAD, as --cad")
    ap.add_argument("--cad", help="the true CAD (.step): edges and faces measured against it")
    ap.add_argument("--step", help="a conversion (.step): do its edges lie on the contours?")
    ap.add_argument("--on", type=float, help="mm: an edge within this of a contour is on it (default 5 x refit's automatic tolerance)")
    ap.add_argument("--near", type=lambda s: _vec(s, 4), help="X,Y,Z,R: reports restricted to a ball")
    ap.add_argument("--png", help="picture of the contours (and of the --step's faces)")
    ap.add_argument("--at", type=lambda s: _vec(s, 3), help="X,Y,Z: centre of the picture (default: the --near ball's, or the part's)")
    ap.add_argument("--dir", type=lambda s: _vec(s, 3), default=[1.0, 1.0, 1.0], help="DX,DY,DZ: looking from there")
    ap.add_argument("--span", type=float, help="mm: half the picture's height (default: the --near radius, or half the part)")
    ap.add_argument("--hints", help="with --step: refit's hints file (refit.py --hints) for the faces the conversion cut into pieces")
    ap.add_argument("--save", help=".npy: per triangle centroid x, y, z and face label")
    ap.add_argument("--json", help="everything measured")
    ap.add_argument("--worst", type=int, default=15, help="how many edges off the contours to list")
    a = ap.parse_args(argv)
    R.Log.level = 100               # (only what is measured here is printed)
    if a.orig and not a.cad:
        if not a.orig.lower().endswith((".step", ".stp")):
            ap.error("the second argument is the true CAD, a .step")
        a.cad = a.orig
    shB = R.read_input(a.mesh)[0]
    topo = R.Topo(shB)
    c = Contours(topo, a.mesh)
    s = c.summary()
    rep = dict(mesh=os.path.abspath(a.mesh), summary=s)
    print(f"{os.path.basename(a.mesh)}: {s['triangles']} triangles, {s['edges']} edges; strong {s['strong']}, weak {s['weak']}, kept {s['kept']}; "
          f"faces {s['faces']}; contours {s['contour_length']:.1f} mm ({s['strong_length']:.1f} strong)")
    if a.near:
        pls = c.polylines(near=a.near)
        print(f"  near {a.near[:3]} r {a.near[3]}: {len(pls)} contour lines, {sum(p['length'] for p in pls):.2f} mm")
        rep["near_polylines"] = [dict(length=p["length"], strong=p["strong"], angle=p["angle"], closed=p["closed"], ends=[p["points"][0].tolist(), p["points"][-1].tolist()]) for p in pls]
    if a.cad:
        of = ground_truth(a.cad, shB, topo, c.m, a.mesh if c.by_order else None)
        r = evaluate(c.m, c.labels, of, c.areas)
        Lc = max(r["cad_len"], 1e-300)
        print(f"  CAD borders {r['cad_len']:.1f} mm: caught {100*r['caught_len']/Lc:.2f}%  false {100*r['false_len']/Lc:.2f}%"
              + (f"  ({r['off_cad']} triangles over {CAD_OFF} mm off the CAD left out)" if r["off_cad"] else ""))
        print(f"  CAD edges caught {100*r['caught']:.1f}%  false {100*r['false']:.2f}%  | smooth CAD edges ({r['smooth_cad']}) caught {100*r['smooth_caught']:.1f}%")
        print(f"  CAD faces {r['cad_faces']}: whole {r['whole']}, split {r['split']}, merged with another {r['merged']}  (predicted faces {r['pred_faces']})")
        rep["cad"] = r
    shape = None
    if a.step:
        shape = R.read_input(a.step)[0]
        f = c.follow(shape, on=a.on, near=a.near, n_worst=a.worst)
        Lt = max(f['length'], 1e-300)
        print(f"  {os.path.basename(a.step)}: {f['edges']} edges ({f['seams']} seams apart), {f['length']:.1f} mm; on the contours (within {f['on']:.4f} mm) "
              f"{100 * f['length_on'] / Lt:.1f}% of the length")
        print(f"    moved (a contour within a facet, {f['facet']:.3f} mm, and the edge not on it): {f['edges_moved']} edges, {f['length_moved']:.2f} mm ({100 * f['length_moved'] / Lt:.2f}%)")
        print(f"    unseen (no contour there - the detector's miss, or a boundary where the mesh shows none): {f['edges_unseen']} edges, {f['length_unseen']:.2f} mm ({100 * f['length_unseen'] / Lt:.2f}%)")
        if f["strong_length"] > 0:
            print(f"  strong contours no edge covers: {f['strong_uncovered']:.2f} of {f['strong_length']:.1f} mm ({100 * f['strong_uncovered'] / f['strong_length']:.2f}%)")
        if f["worst"]:
            print("  edges off the contours (moved first, the longest stretch off first):")
            for E in f["worst"]:
                print(f"    {E['class']:6s} {E['curve']:12s} L {E['length']:7.3f}  off {100 * (1 - E['on']):5.1f}%  max {E['max']:.4f}  at {np.round(E['mid'], 2).tolist()}  "
                      f"faces {E['faces']} {'/'.join(E['kinds'])}")
        if f["uncovered"]:
            print("  strong contours no edge covers (longest first):")
            for u in f["uncovered"][:a.worst]:
                print(f"    L {u['length']:.3f}  angle {u['angle']:5.1f}  at {np.round(u['mid'], 2).tolist()}")
        rep["follow"] = {k: v for k, v in f.items() if k != "all"}
    if a.hints:
        if shape is None:
            ap.error("--hints needs --step (the conversion to compare)")
        hs = c.hints(shape)
        with open(a.hints, "w", encoding="utf-8") as fh:
            json.dump({"refit_hints": 1, "groups": hs}, fh)
        print(f"  hints: {len(hs)} faces the conversion cut ({', '.join(f'{k} {n}' for k, n in Counter(h['type'] for h in hs).items()) or 'none'}) -> {a.hints}")
    if a.png:
        at = a.at or (a.near[:3] if a.near else None)
        span = a.span or (a.near[3] if a.near else None)
        render(c, a.png, at=at, view=a.dir, span=span, shape=shape)
        print(f"  picture: {a.png}")
    if a.save:
        np.save(a.save, np.column_stack([c.cents, c.labels]))
    if a.json:
        with open(a.json, "w", encoding="utf-8") as fh:
            json.dump(rep, fh, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    return 0


if __name__ == "__main__":
    sys.exit(main())
