"""
test_geometry.py - seconds-long checks of refit.py's pure geometry the batteries only see as "arcs lost".

    python tools/test_geometry.py
"""
import os, sys, math, json, tempfile, unittest
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import refit as R

PA = sys.modules["refit.phase_a"]  # (R.phase_a is the function)


def cylinder(r, axis=(0.0, 0.0, 1.0), center=(0.0, 0.0, 0.0)):
    a = np.asarray(axis, float)
    return R.Prim(R.AXIAL, np.asarray(center, float), a / np.linalg.norm(a), float(r), 0.0)


class MeetSpline(unittest.TestCase):
    def test_cylinder_and_tilted_plane(self):
        # the meet is an ellipse: (10 cos t, 10 sin t, 0.5 x + 3)
        cyl = cylinder(10.0)
        n = np.array([-0.5, 0.0, 1.0])
        pl = R.Prim(R.PLANE, np.array([0.0, 0.0, 3.0]), n / np.linalg.norm(n))
        e = lambda t: np.array([10 * math.cos(t), 10 * math.sin(t), 5 * math.cos(t) + 3])
        cv = R._meet_spline(cyl, pl, e(0.2), e(1.0), 1e-3)
        self.assertIsNotNone(cv)
        c = cv.c
        Q = cv.point(np.linspace(float(c.FirstParameter()), float(c.LastParameter()), 41))
        self.assertLess(float(np.abs(cyl.dist(Q)).max()), 1e-3)
        self.assertLess(float(np.abs(pl.dist(Q)).max()), 1e-3)

    def test_end_off_the_meet_refused(self):
        # an end 0.5 mm off the cylinder: walked onto both it moves past tol - not a meet between these ends
        cyl = cylinder(10.0)
        pl = R.Prim(R.PLANE, np.array([0.0, 0.0, 3.0]), np.array([0.0, 0.0, 1.0]))
        P0, P1 = np.array([10.0, 0.0, 3.0]), np.array([0.0, 10.5, 3.0])
        self.assertIsNone(R._meet_spline(cyl, pl, P0, P1, 1e-3))


class NearCoaxCircle(unittest.TestCase):
    def test_axes_apart_by_a_hair(self):
        # a cylinder and a cone r 271 on axes 0.012 mm apart: the circle about the axis between, through both ends
        cyl = cylinder(271.0)
        cone = R.Prim(R.AXIAL, np.array([0.012, 0.0, 0.0]), np.array([0.0, 0.0, 1.0]), 271.0, 1.0)
        P0 = np.array([271 * math.cos(0.1), 271 * math.sin(0.1), 0.0])
        P1 = np.array([271 * math.cos(0.16), 271 * math.sin(0.16), 0.0])
        c = R._near_coax_circle(cyl, cone, P0, P1, 1e-3)
        self.assertIsNotNone(c)
        self.assertAlmostEqual(c.r, 271.0, delta=0.02)
        self.assertLess(float(c.dist(np.vstack([P0, P1])).max()), 1e-9)

    def test_crossed_axes_refused(self):
        tilt = np.array([0.0, math.sin(math.radians(5)), math.cos(math.radians(5))])
        P0, P1 = np.array([10.0, 0, 0]), np.array([0.0, 10.0, 0])
        self.assertIsNone(R._near_coax_circle(cylinder(10.0), cylinder(10.0, axis=tilt), P0, P1, 1e-3))


class SettleNotches(unittest.TestCase):
    def settle(self, r_a, r_b):
        """A capped r 5 cylinder of 24 x 10 quads, rows 0-4 region A and 5-9 region B, one quad of row 5 left to A."""
        n, m = 24, 10
        p = lambda i, j: (5 * math.cos(2 * math.pi * i / n), 5 * math.sin(2 * math.pi * i / n), 1.3 * j)
        T = [t for j in range(m) for i in range(n) for t in ((p(i, j), p(i + 1, j), p(i + 1, j + 1)), (p(i, j), p(i + 1, j + 1), p(i, j + 1)))]
        T += [t for i in range(n) for t in (((0, 0, 0), p(i + 1, 0), p(i, 0)), ((0, 0, 1.3 * m), p(i, m), p(i + 1, m)))]
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "c.stl")
            with open(f, "w") as h:
                h.write("solid c\n" + "".join("facet normal 0 0 0\nouter loop\n" + "".join("vertex %r %r %r\n" % v for v in t) + "endloop\nendfacet\n" for t in T) + "endsolid c\n")
            topo = R.Topo(R.read_input(f)[0])
        A, B, bump = [], [], []
        for i in range(topo.nF):
            x, y, z = topo.cents[i]
            if abs(topo.norms[i][2]) > 0.5:
                continue
            row, col = int(z // 1.3), int((math.atan2(y, x) % (2 * math.pi)) // (2 * math.pi / n))
            if row == 5 and col == 3:
                bump.append(i)
            (A if row < 5 or i in bump else B).append(i)
        self.assertEqual(len(bump), 2)
        seg = R.types.SimpleNamespace(topo=topo, tol_fit=1e-3, face_tol=lambda p, i: 2e-2, _chords_cap=lambda regions: math.inf)
        out = R.Segmenter._settle_notches(seg, [R.describe_region(cylinder(r_a), topo, A), R.describe_region(cylinder(r_b), topo, B)])
        return set(bump) & set(out[0].faces)

    def test_exact_region_keeps_its_facets(self):
        # B holds the bump within its own worst point, 1e-2 worse than A's exact surface
        self.assertEqual(len(self.settle(5.0, 5.01)), 2)

    def test_bump_goes_to_a_surface_as_exact(self):
        self.assertEqual(len(self.settle(5.0, 5.0)), 0)


class LoadHints(unittest.TestCase):
    def test_contours_fields(self):
        doc = {"refit_hints": 1, "pass2": [1, 2], "groups": [
            {"type": "auto", "points": [[0, 0, 0], [1, 0, 0]], "areas": [1, 1], "max_dev": 2.0,
             "surface": {"kind": "axial", "center": [0, 0, 0], "axis": [0, 0, 2], "r0": 5.0, "slope": 0.0}},
            {"type": "plane", "points": [[0, 0, 0]], "surface": {"kind": "axial", "axis": [0, 0, 1]}}]}
        with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False, encoding="utf-8") as fh:
            json.dump(doc, fh)
        try:
            h = R.load_hints(fh.name)
        finally:
            os.remove(fh.name)
        self.assertEqual(len(h), 2)
        self.assertEqual(h[0].max_dev, 2.0)
        self.assertAlmostEqual(float(np.linalg.norm(h[0].surface.axis)), 1.0)
        self.assertIsNone(h[1].max_dev)
        self.assertIsNone(h[1].surface)     # (a broken surface: dropped, the group kept)


def plane_mesh(noisy_from=None, noise=0.01, n=41, size=40.0):
    """A flat n x n grid of shared vertices, z noise (fixed seed) where x >= noisy_from."""
    x, y = np.meshgrid(np.linspace(0.0, size, n), np.linspace(0.0, size, n), indexing="ij")
    P = np.column_stack([x.ravel(), y.ravel(), np.zeros(n * n)])
    if noisy_from is not None:
        m = P[:, 0] >= noisy_from
        P[m, 2] = np.random.default_rng(12345).uniform(-noise, noise, int(m.sum()))
    i = np.arange(n - 1)[:, None] * n + np.arange(n - 1)[None, :]
    a, b, c, d = i.ravel(), i.ravel() + n, i.ravel() + n + 1, i.ravel() + 1
    return P, np.vstack([np.column_stack([a, b, c]), np.column_stack([a, c, d])])


class MeshTurn(unittest.TestCase):
    def test_one_region_alone_does_not_tell_the_sag_of_a_radius(self):
        # test22: its r 5 cylinders, two r 4.8 ones, and a torus r 3 of 12 facets that sags half again what they do
        reg = lambda r, sag: SimpleNamespace(prim=SimpleNamespace(kind=R.AXIAL, center=np.zeros(3), r0=r, slope=0.0), rms=1e-7, sag=sag, faces=list(range(12)), t_lo=0.0, t_hi=1.0)
        cyl = [reg(5.0, 0.0428)] * 4 + [reg(4.815, 0.0114)] * 2
        self.assertAlmostEqual(R._measure_mesh_turn(cyl, 1e-3)[0], 0.0428 / 5.0)
        self.assertAlmostEqual(R._measure_mesh_turn(cyl + [reg(2.995, 0.0387)], 1e-3)[0], 0.0428 / 5.0)
        self.assertAlmostEqual(R._measure_mesh_turn(cyl + [reg(2.995, 0.0387)] * 2, 1e-3)[0], 0.0387 / 2.995)


class FusedFaces(unittest.TestCase):
    def test_all_but_the_largest(self):
        # B-spline 0 is faces 5 and 6, whole; plane 2 is faces 8 and 9
        lab = np.array([5, 5, 5, 6, 8, 9, 3])
        sf = np.array([0, 0, 0, 0, 2, 2, -1])
        self.assertEqual(R.contours.fused_faces(lab, sf, [True, True, False], np.ones(7)), [6])

    def test_the_largest_too_short_of_a_row(self):
        # B-spline 0 is face 5 but for a row of it, that plane 1 took, and face 6
        lab = np.array([5, 5, 5, 6, 8])
        sf = np.array([0, 0, 1, 0, 1])
        self.assertEqual(R.contours.fused_faces(lab, sf, [True, False], np.array([6.0, 3, 1, 1, 9])), [6, 5])

    def test_not_where_whole_faces_dont_make_it_up(self):
        # B-spline 1 holds face 7 whole and a part of face 4, most of which is on plane 0
        lab = np.array([7, 4, 4])
        sf = np.array([1, 1, 0])
        self.assertEqual(R.contours.fused_faces(lab, sf, [False, True], np.array([1.0, 5, 9])), [])

    def test_part_of_a_face_with_copies_counts(self):
        # B-spline 0 is face 5, face 6 and a third of face 7, most of which is on B-spline 1
        lab = np.array([5] * 8 + [6] * 8 + [7] * 9)
        sf = np.array([0] * 19 + [1] * 6)
        area = np.array([2.0] * 8 + [1.0] * 17)
        fused = lambda told: R.contours.fused_faces(lab, sf, [True, True], area, told)
        self.assertEqual(fused(lambda l: False), [])
        self.assertEqual(fused(lambda l: l == 7), [6])


class CompleteCopies(unittest.TestCase):
    def mesh(self, places, bump=0.0):
        """a free-form patch of 72 triangles at each of these angles round z, labels 0, 1...; the last one bent by bump"""
        x, y = np.meshgrid(np.linspace(0.0, 3.0, 7), np.linspace(0.0, 2.0, 7), indexing="ij")
        x, y = x.ravel(), y.ravel()
        i = (np.arange(6)[:, None] * 7 + np.arange(6)[None, :]).ravel()
        tri = np.vstack([np.c_[i, i + 7, i + 8], np.c_[i, i + 8, i + 1]])
        Ps, tv = [], []
        for k, a in enumerate(np.radians(places)):
            z = 0.3 * np.sin(1.3 * x) * y + 0.05 * y ** 3 + (bump * x ** 2 if k == len(places) - 1 else 0.0)
            Ps.append(np.c_[x + 8.0, y, z] @ np.array([[np.cos(a), np.sin(a), 0.0], [-np.sin(a), np.cos(a), 0.0], [0.0, 0.0, 1.0]]))
            tv.append(tri + 49 * k)
        P, tv = np.vstack(Ps), np.vstack(tv)
        on = {}
        for t, q in enumerate(tv.tolist()):
            for j in range(3):
                on.setdefault(tuple(sorted((q[j], q[j - 1]))), []).append(t)
        ks = [(e, f) for e, f in on.items() if len(f) == 2]
        X = np.cross(P[tv[:, 1]] - P[tv[:, 0]], P[tv[:, 2]] - P[tv[:, 0]])
        A = np.linalg.norm(X, axis=1)
        m = SimpleNamespace(topo=SimpleNamespace(vpos=P), tv=tv, cent=P[tv].mean(axis=1), area=0.5 * A, N=X / A[:, None],
                            ev=np.array([e for e, _ in ks]), ef=np.array([f for _, f in ks]))
        return m, np.repeat(np.arange(len(places)), 72)

    def test_the_missing_piece_comes_home(self):
        m, lab = self.mesh([0.0, 40.0, 80.0])
        cut = lab.copy()
        cut[[144, 145, 180, 181]] = 9
        self.assertEqual(R.contours.complete_copies(m, cut).tolist(), lab.tolist())

    def test_not_a_face_of_another_shape(self):
        m, lab = self.mesh([0.0, 40.0, 80.0], bump=0.1)
        lab[[144, 145, 180, 181]] = 9
        self.assertEqual(R.contours.complete_copies(m, lab).tolist(), lab.tolist())


def flat_mesh(P, faces):
    """what contours' rules read of a Mesh, of the triangles faces = {label: [(i, j, k)...]} on the points P: (mesh, labels)"""
    tv = np.array([t for ts in faces.values() for t in ts])
    P = np.c_[np.asarray(P, float), np.zeros(len(P))]
    on = {}
    for t, tri in enumerate(tv.tolist()):
        for i in range(3):
            on.setdefault(tuple(sorted((tri[i], tri[i - 1]))), []).append(t)
    ks = [(e, ts) for e, ts in on.items() if len(ts) == 2]
    X = P[tv]
    m = SimpleNamespace(topo=SimpleNamespace(vpos=P), tv=tv, ev=np.array([e for e, _ in ks]), ef=np.array([ts for _, ts in ks]),
                        area=0.5 * np.linalg.norm(np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), axis=1), ang=np.zeros(len(ks)))
    return m, np.array([l for l, ts in faces.items() for _ in ts])


class StripEnds(unittest.TestCase):
    def labels(self, bend):
        """strip_ends() on a strip r 1.5 of 12 rows, the pair that goes on with it in the wall's face (1), the wall
        bent from the pair by so many degrees, and a triangle past each end of the pair (2, 3)"""
        from refit import contours as C
        t = np.radians(3.0 * np.arange(14))
        X = np.stack([1.5 * np.cos(t), 1.5 * np.sin(t)], 1)
        d = math.radians(3.0 * 12.5 + 90.0 + bend)
        X = np.vstack([X, X[-1] + 2.0 * np.array([math.cos(d), math.sin(d)])])
        P = np.vstack([np.c_[X, np.zeros(15)], np.c_[X, np.full(15, 3.0)], [[0.5, 1.5, -1.0], [0.5, 1.5, 4.0]]])
        tv = [x for i in range(14) for x in ((i, i + 1, i + 16), (i, i + 16, i + 15))] + [(13, 12, 30), (27, 28, 31)]
        lab = np.array([0] * 24 + [1] * 4 + [2, 3])
        tv, on = np.array(tv), {}
        for k, x in enumerate(tv.tolist()):
            for i in range(3):
                on.setdefault(tuple(sorted((x[i], x[i - 1]))), []).append(k)
        ev, ef = zip(*((e, f) for e, f in on.items() if len(f) == 2))
        N = np.cross(P[tv[:, 1]] - P[tv[:, 0]], P[tv[:, 2]] - P[tv[:, 0]])
        A = np.linalg.norm(N, axis=1)
        N, ef = N / A[:, None], np.array(ef)
        m = SimpleNamespace(topo=SimpleNamespace(vpos=P), tv=tv, ev=np.array(ev), ef=ef, N=N, area=0.5 * A,
                            ang=np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", N[ef[:, 0]], N[ef[:, 1]]), -1.0, 1.0))))
        return C.strip_ends(m, lab)[24:28].tolist()

    def test_a_pair_bent_from_the_wall_goes_home(self):
        self.assertEqual(self.labels(30.0), [0, 0, 1, 1])

    def test_a_pair_as_flat_with_the_wall_stays(self):
        self.assertEqual(self.labels(6.0), [1, 1, 1, 1])


class Cusped(unittest.TestCase):
    def curve(self, spike):
        t = np.linspace(0.0, 1.0, 401)
        y = 0.2 * np.sin(np.pi * t) + spike * np.maximum(0.0, 1.0 - np.abs(t - 0.5) / 0.05)
        Q = np.stack([4.0 * t, y, 0.0 * t], 1)
        at = lambda u: np.stack([np.interp(u, t, Q[:, i]) for i in range(3)], -1)
        return SimpleNamespace(param=lambda P: P[:, 0] / 4.0, point=at, period=None), at(np.linspace(0.0, 1.0, 11)[[0, 1, 2, 3, 4, 6, 7, 8, 9, 10]])

    def test_a_spike_between_the_vertices(self):
        self.assertTrue(R.cusped(*self.curve(0.3)))

    def test_a_smooth_arc(self):
        self.assertFalse(R.cusped(*self.curve(0.0)))


class LearnedFaces(unittest.TestCase):
    """the learned borders put right: test17's slots and sockets"""

    def test_a_blend_reaches_its_point(self):
        # a wedge (0) between a floor (1) and a wall (2), cut short at x = 8 of the corner at x = 10; (3) past it
        P = [(0, 0), (8, 0), (8, 0.8), (0, 4), (10, 0), (10, 8), (0, 8), (0, -4), (10, -4), (14, 0)]
        faces = {0: [(0, 1, 2), (0, 2, 3)], 1: [(1, 4, 2), (2, 4, 5), (2, 5, 3), (3, 5, 6)],
                 2: [(0, 7, 1), (7, 8, 1), (1, 8, 4)], 3: [(4, 8, 9), (4, 9, 5)]}
        m, lab = flat_mesh(P, faces)
        want = lab.copy()
        want[2] = 0
        self.assertEqual(R.contours.pointed_ends(m, lab).tolist(), want.tolist())
        # (its side bent at the cut: that is where it ends)
        P[2] = (8, 2.4)
        m, lab = flat_mesh(P, faces)
        self.assertEqual(R.contours.pointed_ends(m, lab).tolist(), lab.tolist())

    def test_a_sliver_goes_where_it_leaves_no_step(self):
        # a strip (0), the sliver on its end (1), the blends on its sides (2, 3) and the wall past them (4)
        h = 1.015
        for top, moved in ((h, True), (1.0, False)):
            P = [(0, 0), (1, 0), (1, 1), (0, 1), (0, h), (1, h), (-1, 0), (-1, top), (2, 0), (2, top), (0.5, 3)]
            left, right = (4, 5) if moved else (3, 2)
            faces = {0: [(0, 1, 2), (0, 2, 3)], 1: [(3, 2, 5), (3, 5, 4)], 2: [(6, 0, 3), (6, 3, 7)], 3: [(1, 8, 2), (8, 9, 2)],
                     4: [(7, left, 10), (4, 5, 10), (right, 9, 10)]}
            if moved:
                faces[2].append((7, 3, 4))
                faces[3].append((2, 9, 5))
            else:
                faces[4] += [(3, 4, 10), (5, 2, 10)]
            m, lab = flat_mesh(P, faces)
            pair = [set(x) for x in lab[m.ef].tolist()]
            m.ang[:] = [12.0 if x == {1, 4} else 6.0 if x == {0, 1} else 0.0 for x in pair]
            want = np.where(lab == 1, 0, lab) if moved else lab
            self.assertEqual(R.contours.drop_steps(m, lab).tolist(), want.tolist())

    def test_a_sliver_back_to_the_face_it_was_of(self):
        P = [(0, 0), (4, 0), (4, 1), (0, 1), (0, 1.2), (0, 3), (4, 3)]
        m, lab = flat_mesh(P, {0: [(0, 1, 2), (0, 2, 3)], 1: [(3, 2, 4)], 2: [(4, 2, 6), (4, 6, 5)]})
        one = np.array([0, 0, 0, 2, 2])
        self.assertEqual(R.contours.give_back(m, one, lab).tolist(), lab.tolist())     # (a tenth of it: a face)
        m.area[2] = 0.1
        self.assertEqual(R.contours.give_back(m, one, lab).tolist(), one.tolist())
        self.assertEqual(R.contours.give_back(m, lab, lab).tolist(), lab.tolist())

    def test_a_wall_but_its_last_row(self):
        # a strip round a cylinder r 5, its last row narrow, that row's end 0.012 mm off it - or 0.04
        a = np.radians(np.r_[np.linspace(0, 170, 18), 172])
        T = np.array([t for i in range(18) for t in ((2 * i, 2 * i + 1, 2 * i + 3), (2 * i, 2 * i + 3, 2 * i + 2))])
        C = R.contours
        for off, held in ((0.012, True), (0.04, False)):
            r = np.r_[np.full(18, 5.0), 5.0 + off]
            V = np.array([(q * math.cos(t), y, q * math.sin(t)) for q, t in zip(r, a) for y in (0.0, 1.0)])
            X = V[T]
            c = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
            L = np.linalg.norm(c, axis=1)
            m = SimpleNamespace(topo=SimpleNamespace(vpos=V), tv=T, N=c / L[:, None], area=0.5 * L)
            ts = np.arange(len(T))
            self.assertGreater(min(q for q, _ in C._surfaces(m, ts, scan=True)[:2]), C.FIT_TOL)
            s = C._wall_but_an_end(m, ts)
            self.assertEqual(s is not None, held)
            if held:
                self.assertAlmostEqual(s[1][1].prim.r0, 5.0, places=3)

    def test_a_mirror_image_is_a_copy(self):
        x, y = np.meshgrid(np.arange(6.0), np.arange(4.0))
        P = np.c_[x.ravel(), y.ravel(), (0.1 * x * x + 0.05 * x * y).ravel()]
        T = np.array([t for i in range(3) for j in range(5) for t in ((6 * i + j, 6 * i + j + 1, 6 * i + j + 7), (6 * i + j, 6 * i + j + 7, 6 * i + j + 6))])
        V = np.r_[P, P * [-1, 1, 1] + [30, 0, 0]]
        tv = np.r_[T, T + len(P)]
        X = V[tv]
        m = SimpleNamespace(topo=SimpleNamespace(vpos=V), tv=tv, cent=X.mean(axis=1),
                            area=0.5 * np.linalg.norm(np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]), axis=1))
        u, z = np.arange(len(T)), np.arange(len(T), 2 * len(T))
        C = R.contours
        share = lambda q: C._copy_share(m, u, z, C._inertia(m, u), C._inertia(m, z), mirror=q)
        self.assertLess(share(False), C.COPY_IN)
        self.assertEqual(share(True), 1.0)


class LostVertices(unittest.TestCase):
    def test_a_facet_short_of_a_vertex_is_found(self):
        # the sides' vertices at x = 5 gone with a neighbour's rim; a face as large elsewhere, one far smaller here
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon

        def face(Q):
            w = BRepBuilderAPI_MakePolygon()
            for x, y in Q:
                w.Add(R.gp_Pnt(float(x), float(y), 0.0))
            w.Close()
            return BRepBuilderAPI_MakeFace(w.Wire(), True).Face()
        V = np.array([(0, 0, 0), (5, 0, 0), (10, 0, 0), (10, 4, 0), (0, 4, 0)], float)
        faces = [face([(0, 9), (10, 9), (10, 13), (0, 13)]), face([(0, 0), (5, 0), (10, 4)]), face([(0, 0), (10, 0), (10, 4), (0, 4)])]
        topo = SimpleNamespace(faces=faces, planar=[True] * 3, areas=[R.face_area(f) for f in faces])
        C = np.array([R.face_vertices(f).mean(axis=0) for f in faces])
        find = lambda n: R.Engine._less_vertices(SimpleNamespace(topo=topo), V, 40.0, C[:n], 1e-6)
        self.assertEqual(find(3), 2)
        self.assertIsNone(find(2))


class NeedleOnARim(unittest.TestCase):
    def test_cut_off_at_its_base(self):
        # two faces of one plane, a thorn 2 x 0.1 of the upper one in the lower
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_Sewing

        def face(Q):
            w = BRepBuilderAPI_MakePolygon()
            for x, y in Q:
                w.Add(R.gp_Pnt(float(x), float(y), 0.0))
            w.Close()
            return BRepBuilderAPI_MakeFace(w.Wire(), True).Face()
        for wide, cut in ((0.1, 1), (0.6, 0)):
            rim = [(10, 5), (5 + wide / 2, 5), (5, 3), (5 - wide / 2, 5), (0, 5)]
            sew = BRepBuilderAPI_Sewing(1e-6)
            sew.Add(face([(0, 0), (10, 0)] + rim))
            sew.Add(face(rim[::-1] + [(10, 9), (0, 9)]))
            sew.Perform()
            sh = sew.SewedShape()
            new, n = R.collapse_spikes(sh)
            self.assertEqual(n, cut)
            self.assertEqual(R.count_sub(new, R.TopAbs_EDGE), R.count_sub(sh, R.TopAbs_EDGE) - cut)
            self.assertEqual(R.count_free_edges(new), R.count_free_edges(sh))
            self.assertTrue(all(not R.check_detail(R.td_Face(f)) for f in R.explore(new, R.TopAbs_FACE)))
            self.assertAlmostEqual(sum(R.face_area(R.td_Face(f)) for f in R.explore(new, R.TopAbs_FACE)), 90.0, places=6)


class SideFile(unittest.TestCase):
    def test_in_temp_beside_the_output(self):
        with tempfile.TemporaryDirectory() as d:
            p = R.side_file(os.path.join(d, "a.b.step"), "_pass1.step", make=False)
            self.assertEqual(p, os.path.join(os.path.abspath(d), "temp", "a.b_pass1.step"))
            self.assertFalse(os.path.isdir(os.path.dirname(p)))
            self.assertTrue(os.path.isdir(os.path.dirname(R.side_file(os.path.join(d, "a.step"), ".contours.json"))))


class AnalyzeMesh(unittest.TestCase):
    def test_clean_plane(self):
        info = R.analyze_mesh(*plane_mesh())
        self.assertEqual(info["rough"], 0.0)
        self.assertEqual(info.get("noisy", 0.0), 0.0)

    def test_noise_on_half_is_read_there(self):
        # (half clean: the flattest quarter alone would read 0 - test10_m5's case)
        info = R.analyze_mesh(*plane_mesh(noisy_from=20.0))
        self.assertGreaterEqual(info["noisy"], R.NOISY_ZONE_MIN)
        self.assertLess(info["noisy"], 0.75)
        self.assertGreater(info["rough"], 1e-3)

    def test_little_noise_left_out(self):
        info = R.analyze_mesh(*plane_mesh(noisy_from=37.0))
        self.assertLess(info.get("noisy", 0.0), R.NOISY_ZONE_MIN)
        self.assertEqual(info["rough"], 0.0)


class MeshError(unittest.TestCase):
    """how far off its surface the mesh says a vertex is (read_stl): coordinates cut to a few decimals"""

    TEST0 = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "test", "test0.stl")

    def read(self, tris):
        import mkmix
        with tempfile.TemporaryDirectory() as d:
            mkmix.write(os.path.join(d, "a.stl"), np.asarray(tris, float))
            R.read_stl(os.path.join(d, "a.stl"))
        return R.MESH_ERR, R.MESH_INFO

    def setUp(self):
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        self.level, R.Log.level = R.Log.level, 100

    def tearDown(self):
        R.Log.level = self.level

    def test_rounded_coordinates(self):
        import mkmix
        T = mkmix.read(self.TEST0)
        err, info = self.read(T)
        self.assertEqual((err, info["tol_from"]), (0.0, "size"))
        err, info = self.read(np.round(T, 3))
        self.assertAlmostEqual(err, 3e-4)
        self.assertEqual(info["tol_from"], "coordinate grid")
        self.assertAlmostEqual(info["tol"], 1.2e-3)

    def test_flat_faces_at_round_sizes(self):
        # (on a grid of 0.5 mm, and exact)
        P = np.array([[x, y, z] for x in (0, 40.5) for y in (0, 30) for z in (0, 12)], float)
        Q = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
        self.assertEqual(R._decimal_grid(P), 0.1)
        self.assertEqual(self.read([P[[q[0], q[i], q[i + 1]]] for q in Q for i in (1, 2)])[0], 0.0)


class Units(unittest.TestCase):
    def test_a_power_of_two_into_the_range(self):
        self.assertEqual([R._unit_for(d) for d in (49.2, 20.0, 1000.0, 1.937, 0.0492, 2617.0, 0.0)], [1.0, 1.0, 1.0, 16.0, 512.0, 0.25, 1.0])

    def test_hints(self):
        g = {"type": "auto", "points": [[1, 2, 3]], "areas": [2.0], "max_dev": 2.0, "surface": {"kind": "axial", "center": [1, 0, 0], "axis": [0, 0, 1], "r0": 5.0, "slope": 0.1}}
        h = R._hint_units([g], 4.0)[0]
        self.assertEqual((h["points"], h["areas"], h["max_dev"]), ([[4.0, 8.0, 12.0]], [32.0], 2.0))
        self.assertEqual((h["surface"]["center"], h["surface"]["axis"], h["surface"]["r0"], h["surface"]["slope"]), ([4.0, 0.0, 0.0], [0, 0, 1], 20.0, 0.1))
        self.assertEqual(R._hint_units([h], 0.25)[0]["points"], [[1.0, 2.0, 3.0]])

    def test_a_part_in_metres_comes_back_its_size(self):
        import mkmix
        T = mkmix.read(MeshError.TEST0) * 1e-3
        with tempfile.TemporaryDirectory() as d:
            mkmix.write(os.path.join(d, "m.stl"), T)
            try:
                self.assertEqual(R.main([os.path.join(d, "m.stl"), "-a", "-j", "1", "--quiet"]), 0)
                self.assertEqual(R.UNIT, 512.0)
            finally:
                R.UNIT, R.UNIT_AUTO, os.environ["REFIT_UNIT"], R.Log.level = 1.0, False, "1.0", 20
            sh = R.read_step(os.path.join(d, "m_phaseA.step"))[0]
        V = R.Topo(sh).vpos
        self.assertLess(float(np.abs(np.ptp(V, axis=0) - np.ptp(T.reshape(-1, 3), axis=0)).max()), 1e-7)
        self.assertTrue(R.is_valid(sh))


class CurveTol(unittest.TestCase):
    def arc(self, r, chord, n=8):
        a = np.arange(n) * 2.0 * math.asin(0.5 * chord / r)
        return np.c_[r * np.cos(a), r * np.sin(a), np.zeros(n)]

    def test_twice_only_far_under_the_chords_sag(self):
        self.assertEqual(R._curve_tol(self.arc(23.5, 2.0), 1.4e-3), 2.8e-3)     # sag 0.021
        self.assertEqual(R._curve_tol(self.arc(0.725, 0.12), 1.4e-3), 1.4e-3)   # sag 0.0025: test8's letters
        self.assertEqual(R._curve_tol(np.eye(3), 1.4e-3), 1.4e-3)


class LongFacetPoints(unittest.TestCase):
    def test_flat_triangle_gets_a_grid(self):
        # sides 10, 5, 5.01: a vertex on a chord, compact against its SHORTEST side
        h = math.sqrt(5.01 ** 2 - 25.0)
        V = np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [5.0, h, 0.0]])
        self.assertEqual(len(R._long_facet_points(V)), 42)   # n = nmax = 8: 45 grid points less the 3 vertices

    def test_compact_triangle_none(self):
        V = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.5, math.sqrt(3.0) / 2.0, 0.0]])
        self.assertEqual(len(R._long_facet_points(V)), 0)


class Folds(unittest.TestCase):
    TET = [[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]]

    def test_fold_goes_whole(self):
        # side 0-1 of the tetrahedron opened by a fold through a vertex of its own (4)
        T, n = R._cancel_folds(np.array(self.TET + [[0, 1, 4], [1, 0, 4]]))
        self.assertEqual((n, T.tolist()), (2, self.TET))

    def test_touching_bodies_stay(self):
        # two tetrahedra on the same triangle 0-1-2
        two = np.array(self.TET + [[0, 1, 2], [1, 0, 4], [2, 1, 4], [0, 2, 4]])
        T, n = R._cancel_folds(two)
        self.assertEqual((n, len(T)), (0, 8))


class Needles(unittest.TestCase):
    def test_too_low_for_occ(self):
        # a tetrahedron with a vertex 1e-8 off the middle of side 0-1, closed by a triangle that low: MakeShapeOnMesh drops it
        P = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [0.5, 1e-8, 0.0]])
        T = np.array([[0, 2, 4], [4, 2, 1], [0, 4, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]])
        T2, n = R._flip_needles(P, T)
        self.assertEqual((n, len(T2), R._open_edges(T2), len(R._needles(P, T2))), (1, 6, 0, 0))


class TouchingBodies(unittest.TestCase):
    BOX = np.array([[0, 1, 3], [0, 3, 2], [4, 6, 7], [4, 7, 5], [0, 4, 5], [0, 5, 1], [2, 3, 7], [2, 7, 6], [0, 2, 6], [0, 6, 4], [1, 5, 7], [1, 7, 3]])

    def boxes(self, *at, turned=False):
        # unit cubes, their corners in common one vertex; turned: the second one's face at x = 1 cut along the other diagonal
        P = np.vstack([np.array([[x, y, z] for x in (0, 1) for y in (0, 1) for z in (0, 1)], float) + o for o in at])
        T = [self.BOX + 8 * i for i in range(len(at))]
        if turned:
            T[1][:2] = [[8, 9, 10], [9, 11, 10]]
        P, k = np.unique(P, axis=0, return_inverse=True)
        return P, np.asarray(k).ravel()[np.vstack(T)]

    def check(self, P, T, volumes):
        E = np.sort(T[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
        self.assertEqual(set(np.unique(E, axis=0, return_counts=True)[1].tolist()), {2})
        c = R.mesh_census(P, T)
        self.assertEqual(c["same_direction_edges"], 0)
        np.testing.assert_allclose(c["component_volumes"], volumes, atol=1e-9)

    def test_a_wall_between_two_goes(self):
        for turned in (False, True):
            P, T, wall, _ = R._part_touching(*self.boxes((0, 0, 0), (1, 0, 0), turned=turned))
            self.assertEqual(wall, 4)
            self.check(P, T, [2.0])

    def test_two_on_an_edge_come_apart(self):
        P, T, wall, n = R._part_touching(*self.boxes((0, 0, 0), (1, 1, 0)))
        self.assertEqual((wall, n), (0, 1))
        self.check(P, T, [1.0, 1.0])

    def test_an_edge_alone_gets_a_vertex(self):
        # two cubes on an edge, joined round both its ends by others: its four triangles stay on the same two vertices
        P, T = self.boxes((0, 0, 1), (1, 1, 1), (0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 0, 2), (1, 0, 2), (1, 1, 2))
        P2, T2, _, _ = R._part_touching(P, T)
        self.check(P2, T2, [8.0])
        self.assertTrue((np.abs(P2 - [1.0, 1.0, 1.5]).max(axis=1) < 1e-12).any())

    def test_a_wall_of_other_vertices_goes(self):
        # a bar 1 x 2 x 1 on two unit cubes side by side: no side of its face in common with theirs
        P, T = self.boxes((0, 0, 0), (0, 1, 0), (1, 0, 0))
        k = np.unique(T[24:])
        bar = P[k] * [1.0, 2.0, 1.0]
        P = np.vstack([P, bar])
        T = np.vstack([T[:24], np.searchsorted(k, T[24:]) + len(P) - 8])
        P, m = np.unique(P, axis=0, return_inverse=True)
        T, n = R._match_touching(P, np.asarray(m).ravel()[T])
        self.assertGreater(n, 0)
        P2, T2, wall, _ = R._part_touching(P, T)
        self.assertGreater(wall, 0)
        self.check(P2, T2, [4.0])

    def test_a_wall_crossing_the_others_goes(self):
        # a bar 4 x 1 on a 4 x 4 plate: its foot's far rim crosses the diagonal of the plate's top
        P, T = self.boxes((0, 0, 0), (0, 0, 1))
        k = np.unique(T[:12])
        P2 = np.vstack([P[k] * [4.0, 4.0, 1.0], (P[k] + [0.0, 0.0, 1.0]) * [4.0, 1.0, 1.0]])
        t = np.searchsorted(k, T[:12])
        P, m = np.unique(P2, axis=0, return_inverse=True)
        T = np.asarray(m).ravel()[np.vstack([t, t + len(k)])]
        T, _ = R._match_touching(P, T)
        T, n = R._drop_flat_walls(P, T)
        self.assertGreater(n, 0)
        P2, T2, _, _ = R._part_touching(P, T)
        self.check(P2, T2, [20.0])

    def test_loops_filled(self):
        sq = lambda x, y, r: [[x, y], [x + r, y], [x + r, y + r], [x, y + r]]
        ring = lambda k, back=False: [(k + (j + 1) % 4, k + j) if back else (k + j, k + (j + 1) % 4) for j in range(4)]

        def area(X, t):
            a, b, c = X[np.array(t)].transpose(1, 0, 2)
            return 0.5 * float(((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0]).sum())

        X = np.array(sq(0, 0, 4) + sq(1, 1, 1) + sq(6, 0, 1), float)
        t = R._fill_loops(X, ring(0) + ring(4, True) + ring(8, True))   # a hole, and a region the other way round
        self.assertAlmostEqual(area(X, t), 16.0 - 1.0 - 1.0)
        self.assertIsNone(R._fill_loops(np.array(sq(0, 0, 2) + sq(1, 1, 2), float), ring(0) + ring(4)))   # crossing
        # two squares with a corner in common
        X = np.array(sq(0, 0, 1) + [[2, 1], [2, 2], [1, 2]], float)
        t = R._fill_loops(X, ring(0) + [(2, 4), (4, 5), (5, 6), (6, 2)])
        self.assertAlmostEqual(area(X, t), 2.0)

    def test_no_weld_past_the_shortest_side(self):
        # two cubes that touch, a third 5e-5 away: welded, unless the mesh has sides that short itself
        P, T = self.boxes((0, 0, 0), (1, 0, 0), (0, 1.00005, 0))
        self.assertEqual(R._weld(P, T)[2], 4)
        P2 = np.vstack([P, [[5.0, 5.0, 5.0], [5.00004, 5.0, 5.0], [5.0, 6.0, 5.0], [5.0, 5.0, 6.0]]])
        T2 = np.vstack([T, np.array([[0, 2, 1], [0, 1, 3], [1, 2, 3], [2, 0, 3]]) + len(P)])
        self.assertEqual(R._weld(P2, T2)[2], 0)

    def test_whole_check_of_a_damaged_one(self):
        # a rim a rounding off, and nothing for pymeshlab to do
        P, T = self.boxes((0, 0, 0), (1, 0, 0))
        far = np.flatnonzero((P == [1.0, 1.0, 1.0]).all(axis=1))[0]
        T2 = T.copy()
        T2[12:][T2[12:] == far] = len(P)
        P2, T2, c = R.mesh_precheck(np.vstack([P, P[far] + 5e-7]), T2)
        self.check(P2, T2, [2.0])

    def test_nothing_to_do(self):
        P, T = self.boxes((0, 0, 0), (3, 0, 0))
        self.assertIs(R._weld(P, T)[1], T)
        self.assertIs(R._part_touching(P, T)[1], T)


class EllipseWall(unittest.TestCase):
    def strips(self, a, b, n=12, h=2.0, mid=False):
        # half an ellipse in n strips swept along z: (one row per corner, its strip's normal, the strips' middles)
        t = np.linspace(0.0, math.pi, n + 1)
        q = np.c_[a * np.cos(t), b * np.sin(t)]
        P, N, M = [], [], []
        for k in range(n):
            u, v = q[k], q[k + 1]
            m = np.array([v[1] - u[1], u[0] - v[0]]) / np.linalg.norm(v - u)
            row = [u, v] + ([0.5 * (u + v)] if mid and k == 0 else [])
            P += [[*r, z] for r in row for z in (0.0, h)]
            N += [[*m, 0.0]] * (2 * len(row))
            M.append([*(0.5 * (u + v)), 0.5 * h])
        return np.array(P), np.array(N), np.array(M)

    def test_a_half_turn(self):
        # shovel4's slot ends; with a vertex on the first chord too
        for mid in (False, True):
            P, N, M = self.strips(3.113, 2.042, mid=mid)
            p = R.fit_extrusion(P, N, np.array([0.0, 0.0, 1.0]), 2.3e-3, check=M, check_tol=0.046)
            t = np.linspace(0.0, math.pi, 200)
            on = np.c_[3.113 * np.cos(t), 2.042 * np.sin(t), np.full(200, 0.7)]
            self.assertEqual(p.kind, R.FREE)
            self.assertLess(float(np.abs(p.dist(on)).max()), 1e-4)

    def test_not_a_circle_nor_another_curve(self):
        d, Z, X = np.array([0.0, 0.0, 1.0]), np.array([0.0, 1.0, 0.0]), np.array([-1.0, 0.0, 0.0])
        P, N, M = self.strips(2.0, 2.0)
        self.assertIsNone(R._fit_ellipse_wall(P, N, d, X, Z, 2.3e-3, M, 0.046))
        P, N, M = self.strips(3.0, 2.0)
        P[:, 1] += 0.01 * np.sin(5.0 * P[:, 0])
        self.assertIsNone(R._fit_ellipse_wall(P, N, d, X, Z, 2.3e-3, M, 0.046))


class NoTaper(unittest.TestCase):
    def test_slope_of_noise_is_a_cylinder(self):
        HF = sys.modules["refit.hand_fixes"]
        z = np.array([0.0, 4.0])
        P = np.stack([1.5 * np.ones(2), np.zeros(2), z], 1)
        axis, c = np.array([0.0, 0.0, 1.0]), np.zeros(3)
        q = HF._no_taper(R.Prim(R.AXIAL, c, axis, 1.5, 6e-6), P, 1.5e-3)
        self.assertEqual(q.slope, 0.0)
        self.assertAlmostEqual(q.r0, 1.5 + 2 * 6e-6, 12)   # its radius halfway up
        self.assertEqual(HF._no_taper(R.Prim(R.AXIAL, c, axis, 1.5, 1e-2), P, 1.5e-3).slope, 1e-2)


class EaseCorners(unittest.TestCase):
    def test_sound_face_untouched(self):
        # nothing crosses: no vertex is given any room
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
        box = R.explore(BRepPrimAPI_MakeBox(1.0, 1.0, 1.0).Shape(), R.TopAbs_FACE)
        eng = SimpleNamespace(topo=None, tol_fit=1e-3)
        self.assertFalse(R.Engine._ease_corners(eng, list(box)[0], None))


class HintSheet(unittest.TestCase):
    def test_a_coarse_wall_between_two_rails(self):
        # shovel4's neck: every vertex on one of the two rims, 25 mm apart
        t = np.linspace(0.0, 1.2, 12)
        low = np.c_[20.0 * np.cos(t), 20.0 * np.sin(t), 3.0 * t]
        top = np.c_[24.0 * np.cos(t), 24.0 * np.sin(t), 25.0 + 2.0 * t]
        P = np.vstack([low, top])
        T = np.array([q for i in range(11) for q in ([i, i + 1, i + 12], [i + 1, i + 13, i + 12])])
        mk = R._BRepBuilderAPI.BRepBuilderAPI_MakeShapeOnMesh(R._tri_from_arrays(P, T))
        mk.Build()
        topo = R.Topo(mk.Shape())
        p = R._hint_sheet(topo, list(range(topo.nF)), 2e-3)
        self.assertLess(p.max_res, 2e-3)
        u = np.linspace(0.02, 1.18, 60)
        mid = 0.5 * (np.c_[20.0 * np.cos(u), 20.0 * np.sin(u), 3.0 * u] + np.c_[24.0 * np.cos(u), 24.0 * np.sin(u), 25.0 + 2.0 * u])
        self.assertLess(float(np.abs(p.dist(mid)).max()), 0.15)   # (the chords' sag is 0.03-0.1)


class SeamOverhang(unittest.TestCase):
    def overhang(self, low, A, B):
        # rings on a unit cylinder: a circle at z 1 (vertex 0 at u 0), the lower ring at the angles `low`
        up = np.radians(np.arange(0.0, 360.0, 20.0))
        u = np.concatenate([up, np.radians(low)])
        eng = object.__new__(R.Engine)
        eng.topo = SimpleNamespace(vpos=np.column_stack([np.cos(u), np.sin(u), np.repeat([1.0, 0.0], [len(up), len(low)])]))
        sp = SimpleNamespace(uv=lambda P: (np.arctan2(P[:, 1], P[:, 0]), P[:, 2]))
        ring = lambda a, n: SimpleNamespace(chains=[SimpleNamespace(verts=[*range(a, a + n), a])])
        return eng._seam_overhang([ring(0, len(up)), ring(len(up), len(low))], sp, A, len(up) + B)

    def test_plain_rings_none(self):
        self.assertEqual(self.overhang(np.arange(0.0, 360.0, 20.0), 0, 0), 0.0)

    def test_tongue_reaching_back_past_the_seam(self):
        # the lower ring turns back 40 degrees before going round (test20's countersink)
        low = [0.0, -20.0, -40.0, -20.0, 0.0, 20.0, *np.arange(40.0, 320.0, 20.0)]
        self.assertAlmostEqual(self.overhang(low, 0, 0), math.radians(40.0), places=6)
        self.assertEqual(self.overhang(low, 5, 9), 0.0)  # from u 100, clear of the tongue: one turn


class RingInLine(unittest.TestCase):
    def moved(self, u_top, u_low, kind=R.AXIAL, off=0.0):
        # a cone's two rims, the top one a whole circle cut at u_top, the other one's vertex at u_low
        eng = object.__new__(R.Engine)
        cone = R.Prim(kind, np.zeros(3), np.array([0.0, 0.0, 1.0]), 3.0, 1.0)
        sp = R.SurfParam(cone)
        at = lambda u, z: [(3.0 + z) * math.cos(u), (3.0 + z) * math.sin(u), z]
        eng.topo = SimpleNamespace(vpos=np.array([at(u_top, 0.5), at(u_low, 0.0)]), v_edges={0: [0], 1: [1]}, e_faces=[[0, 1], [0, 2]])
        eng._seam_ends, eng._seam_path, eng._ring_vertex = (0, 1), None, {}
        loops = [SimpleNamespace(chains=[SimpleNamespace(verts=[i, i], edges=[i])]) for i in (0, 1)]
        cv = R.CCircle(np.array([0.0, off, 0.5]), np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), 3.5)
        return eng._ring_in_line(cv, 0, sp, loops, [0]), eng

    def test_the_circles_vertex_goes_over_the_others(self):
        X, eng = self.moved(0.0066, 0.0)
        self.assertLess(float(np.linalg.norm(X - [3.5, 0.0, 0.5])), 1e-9)
        self.assertIn(0, eng._ring_vertex)

    def test_a_circle_off_the_cones_axis(self):
        # (a noisy mesh's: 2 microns aside, the nearest point of it is not at the other's angle)
        X, _ = self.moved(0.0066, 0.0, off=2e-3)
        self.assertLess(abs(math.atan2(X[1], X[0])), 1e-9)
        self.assertLess(abs(math.hypot(X[0], X[1] - 2e-3) - 3.5), 1e-9)

    def test_in_line_already(self):
        self.assertIsNone(self.moved(0.3, 0.3)[0])


class SheetFootPoints(unittest.TestCase):
    """SplineSurf.uv and uv_along"""

    def sheet(self, f, nu=12, nv=12):
        ku, kv = R._bs_knots(0.0, 1.0, nu), R._bs_knots(0.0, 1.0, nv)
        g, h = (np.array([k[i + 1: i + 4].mean() for i in range(n)]) for k, n in ((ku, nu), (kv, nv)))
        return R.SplineSurf(np.stack(f(*np.meshgrid(g, h, indexing="ij")), axis=2), ku, kv, local=True)

    def test_never_further_off_than_the_nearest_node(self):
        # a sheet that folds over itself at one side, as one may past its face's border: Newton left it by 6 mm
        S = self.sheet(lambda u, v: (10.0 * (u + 0.5 * v), 2.0 * v * (0.1 + u * u), 0.0 * u), 7, 7)
        w = np.random.default_rng(0).random((3000, 2)) * 0.98 + 0.01
        P = S.point(w[:, 0], w[:, 1])
        node = np.array([np.linalg.norm(S._gp - p, axis=1).min() for p in P])
        self.assertTrue((np.linalg.norm(S.point(*S.uv(P)) - P, axis=1) <= node + 1e-9).all())

    def test_odd_points_found_again_in_turn(self):
        S = self.sheet(lambda u, v: (10.0 * u ** 3, v, 0.0 * u), 12, 4)
        P = np.c_[np.linspace(2.0, 6.0, 25), np.full(25, 0.4), np.zeros(25)]
        u, v = S.uv(P)
        u1, v1 = u.copy(), v.copy()
        u1[[3, 5, 7]], v1[[3, 5, 7]] = 0.0, 1.0
        u2, v2 = S.uv_along(P, u1, v1)
        self.assertLess(float(np.abs(np.r_[u2 - u, v2 - v]).max()), 1e-6)


class PoolEnds(unittest.TestCase):
    def test_a_killed_parent_leaves_no_worker(self):
        import subprocess, time
        code = ("import sys, time; sys.path.insert(0, %r)\nimport refit as R\nif __name__ == '__main__':\n"
                "    print(R._seed_pool(2).submit(R._worker_boot).result(), flush=True); time.sleep(60)\n") % os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        with tempfile.TemporaryDirectory() as d:
            f = os.path.join(d, "parent.py")
            with open(f, "w") as fh:
                fh.write(code)
            p = subprocess.Popen([sys.executable, f], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
            try:
                pid = int(p.stdout.readline())
            finally:
                p.kill()
                p.communicate()

            def alive():
                try:
                    os.kill(pid, 0) if os.name != "nt" else subprocess.run(["tasklist", "/FI", f"PID eq {pid}", "/NH"], capture_output=True, text=True, errors="replace", check=True).stdout.index(str(pid))
                    return True
                except (OSError, ValueError):
                    return False
            end = time.time() + 10
            while alive() and time.time() < end:
                time.sleep(0.2)
            self.assertFalse(alive())


class JoinArcEnds(unittest.TestCase):
    def test_crossing_arcs_of_a_lens(self):
        # two arcs r 400 and r 82 between (0, 0) and (9.6, 0), one end each 6e-4 off, the wrong way round
        from OCP.gp import gp_Pnt, gp_Pln
        from OCP.GC import GC_MakeArcOfCircle
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeVertex
        V = [BRepBuilderAPI_MakeVertex(gp_Pnt(x, 0.0, 0.0)).Vertex() for x in (0.0, 9.6)]
        b = R.BRep_Builder()
        for v in V:
            b.UpdateVertex(v, 2e-2)
        E = []
        for h, off in ((9.6 ** 2 / 3200, 6e-4), (9.6 ** 2 / 656, 0.0)):
            c = GC_MakeArcOfCircle(gp_Pnt(0.0, off, 0.0), gp_Pnt(4.8, h, 0.0), gp_Pnt(9.6, 0.0, 0.0)).Value()
            E.append(BRepBuilderAPI_MakeEdge(c, V[0], V[1]).Edge())
        w = BRepBuilderAPI_MakeWire(E[0], E[1]).Wire()
        f = BRepBuilderAPI_MakeFace(gp_Pln(), w).Face()
        self.assertEqual(R._join_arc_ends([f]), 2)
        ends = []
        for e in R.explore(f, R.TopAbs_EDGE):
            c, t0, t1 = R.edge_curve(e)
            ends.append([[c.Value(t).X(), c.Value(t).Y()] for t in (t0, t1)])
        A, B = np.array(ends[0]), np.array(ends[1])
        if np.linalg.norm(A[0] - B[0]) > 1.0:
            B = B[::-1]
        self.assertLess(float(np.abs(A - B).max()), 1e-7)
        self.assertAlmostEqual(float(A[0][1] if A[0][0] < 1 else A[1][1]), 3e-4, places=6)



class StlOrder(unittest.TestCase):
    """the CAD's faces from the order of the triangles (tools/stl_order.py; the first run compiles it, a minute)"""

    PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "test", "test0.stl")

    def setUp(self):
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import stl_order
        if stl_order.nb is None:
            self.skipTest("no numba")
        self.so = stl_order
        self.tris = stl_order.read(self.PATH)

    def test_every_face_whole(self):
        lab = self.so.faces(self.tris)
        self.assertEqual(int(lab.max()) + 1, 82)
        # (runs: a face's triangles are one after the other)
        self.assertTrue((np.diff(lab) >= 0).all())

    def test_grids_two_triangles_at_a_time(self):
        # (7,671 faces as an Autodesk file, most of them a square of a face's grid)
        path = os.path.join(os.path.dirname(self.PATH), "test23.stl")
        if not os.path.exists(path):
            self.skipTest("no test23")
        tris = self.so.read(path)
        self.assertEqual(self.so.Order(tris).way, 3)
        self.assertEqual(self.so.Order(self.tris).way, 0)
        lab = self.so.faces(tris)
        self.assertLess(int(lab.max()) + 1, 160)
        # a row per face, whichever runs it is in
        self.assertEqual(len(self.so.surfaces(tris, lab)), int(lab.max()) + 1)
        o = self.so.Order(tris)
        k = (lab[o.p] == lab[o.q]) & ~o.unsure
        self.assertLess(o.ang[k & (o.ang > 60)].size, 20)

    def test_a_shallow_cylinder(self):
        # (test27's: r 42 seen for 8 degrees, 22 vertices on it to the float, was taken for free-form)
        a = np.radians(np.linspace(-4.0, 4.0, 11))
        P = np.array([[42.0 * math.sin(x) + 18.0, 42.0 * math.cos(x) - 75.0, z] for z in (0.0, 9.7) for x in a])
        c, s = math.cos(0.6), math.sin(0.6)
        P = (P @ np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])).astype(np.float32)
        T = np.array([t for i in range(10) for t in ((i, i + 1, i + 11), (i + 1, i + 12, i + 11))])
        row = self.so.surfaces(P[T], np.zeros(len(T), int))[0]
        self.assertEqual(int(row[0]), 1)
        self.assertLess(abs(row[7] - 42.0), 0.05)
        self.assertLess(abs(row[8]), 1e-3)

    def test_another_order_refused(self):
        mixed = self.tris[np.random.default_rng(0).permutation(len(self.tris))]
        self.assertIsNone(self.so.faces(mixed))

    def written_again(self, way):
        """test0's faces, each written in another exporter's walk: 1 the flat ones in strips that stop anywhere, 2 all of
        them in strips that turn on either side"""
        o, lab = self.so.Order(self.tris), self.so.faces(self.tris)
        rng, out = np.random.default_rng(1), []
        for f in range(int(lab.max()) + 1):
            ts = np.flatnonzero(lab == f)
            if way == 1 and (len(ts) < 5 or not o.flat[ts].all()):
                out += o.tri[ts].tolist()
                continue
            left, face = set(ts.tolist()), set(ts.tolist())
            while left:
                t = min(left, key=lambda x: (all(h in face for h in o.nbr[x]), rng.random() if way == 1 else x))
                j = next((j for j in range(3) if o.nbr[t, j] not in face), 0)
                v, odd = [int(o.tri[t, (j + i) % 3]) for i in range(3)], False
                while True:
                    left.discard(t)
                    out.append(v)
                    one, two = (next((int(h) for h in o.nbr[t] if h in left and {v[i], v[(i + 1) % 3]} <= set(o.tri[h].tolist())), None) for i in (1, 2))
                    new = lambda h: next(k for k in o.tri[h].tolist() if k not in v)
                    if way == 1 and rng.random() < 0.15:
                        break
                    if not odd and one is not None:
                        t, v, odd = one, [v[2], v[1], new(one)], True
                    elif odd and two is not None:
                        t, v, odd = two, [v[0], v[2], new(two)], False
                    elif way == 2 and one is not None:
                        t, v, odd = one, [v[1], new(one), v[2]], False
                    elif way == 2 and two is not None:
                        t, v = two, [v[2], new(two), v[0]]
                    else:
                        break
        return o.u[np.array(out)].astype(np.float32), lab

    def test_the_other_walks(self):
        for way, least in ((1, 75), (2, 70)):
            tris, lab = self.written_again(way)
            o = self.so.Order(tris)
            self.assertEqual(o.way, 2 if way == 2 else 0)
            got = self.so.faces(tris)
            self.assertIsNotNone(got, f"way {way}")
            runs = lambda l: set(np.flatnonzero(np.r_[True, l[1:] != l[:-1]]).tolist())
            self.assertGreaterEqual(len(runs(got) & runs(lab)), least, f"way {way}")

    def test_a_shallow_cylinder(self):
        # a wall of test9, r 404.5 mm over 3 degrees, whose triangles' normals hardly tell the axis
        tris = self.so.read(self.PATH.replace("test0", "test9"))[10924:10978]
        row = self.so.surfaces(tris, np.zeros(len(tris), int))[0]
        self.assertEqual(int(row[0]), 1)
        self.assertAlmostEqual(float(row[7]), 404.5, delta=0.5)

    def test_on_the_mesh_read_by_occ(self):
        C = R.contours
        m = C.Mesh(R.Topo(R.read_input(self.PATH)[0]))
        lab = C.file_faces(m, self.PATH)
        self.assertEqual(len(np.unique(lab)), 82)
        # (one of its plane faces: all its triangles in one plane)
        k = np.argmax(np.bincount(lab, m.area * (m.N[:, 2] > 0.999), minlength=lab.max() + 1))
        self.assertLess(np.ptp(m.cent[lab == k][:, 2]), 1e-4)

    def test_only_an_stl(self):
        C = R.contours
        self.assertIsNone(C.file_faces(None, "part.step"))


class PackageState(unittest.TestCase):
    """the modules of refit/ each have their own globals: what one changes and another reads goes through _set_state alone"""
    DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "refit")

    def test_cli_mesh_options_reach_the_io_module(self):
        from unittest import mock
        import refit.io as io
        names = ("MESH_REPAIR", "MESH_CLOSE_HOLES", "MESH_SAG", "MESH_TURN", "MESH_DIGITS", "MESH_INFO", "MESH_ERR",
                 "TOL_FACTOR", "UNIT", "UNIT_AUTO", "SEAMS", "HINTS", "KNOWN")
        old, log = {k: getattr(R, k) for k in names}, (R.Log.level, R.Log.no_color)
        try:
            with mock.patch.dict(os.environ):   # (main sets the workers' variables too)
                self.assertEqual(R.main(["--no-mesh-repair", "--close-holes", "0", "--check", "--no-color"]), 0)
            self.assertFalse(io.MESH_REPAIR)
            self.assertEqual(io.MESH_CLOSE_HOLES, 0)
        finally:
            R._set_state(**old)
            R.Log.level, R.Log.no_color = log

    def test_shared_run_state_updates_consumers(self):
        import importlib

        io = importlib.import_module("refit.io")
        phase_a = importlib.import_module("refit.phase_a")
        segmentation = importlib.import_module("refit.segmentation")
        phases = importlib.import_module("refit.phases")

        old = R.TOL_FACTOR, R.MESH_DIGITS, R.MESH_ERR
        try:
            R._set_state(TOL_FACTOR=1.7, MESH_DIGITS=5, MESH_ERR=2e-4)
            self.assertEqual((phase_a.TOL_FACTOR, segmentation.MESH_DIGITS, phases.MESH_DIGITS), (1.7, 5, 5))
            self.assertEqual((io.MESH_ERR, R.MESH_ERR), (2e-4, 2e-4))
        finally:
            R._set_state(TOL_FACTOR=old[0], MESH_DIGITS=old[1], MESH_ERR=old[2])

    def test_shared_globals_change_through_set_state_only(self):
        import ast
        state, stores, reads = set(), [], {}
        for name in sorted(os.listdir(self.DIR)):
            if not name.endswith(".py") or name in ("__init__.py", "deps.py"):
                continue
            with open(os.path.join(self.DIR, name), encoding="utf-8") as fh:
                tree = ast.parse(fh.read())
            for n in ast.walk(tree):
                if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load):
                    reads.setdefault(n.id, set()).add(name)
                if isinstance(n, ast.Call) and getattr(n.func, "id", "") == "_set_state":
                    state |= {k.arg for k in n.keywords}
                if isinstance(n, ast.FunctionDef):
                    told = {x for g in ast.walk(n) if isinstance(g, ast.Global) for x in g.names}
                    stores += [(name, n.name, x.id, x.id in told) for x in ast.walk(n) if isinstance(x, ast.Name) and isinstance(x.ctx, ast.Store)]
        self.assertIn("MESH_ERR", state)
        self.assertEqual([x for x in sorted(state) if not hasattr(R, x)], [])
        # (without `global` too: a local of that name, and nobody sees the change)
        self.assertEqual([w for w in stores if w[2] in state or w[3] and reads.get(w[2], set()) - {w[0]}], [])

    def test_the_cache_key_reads_every_module(self):
        from unittest import mock
        import refit.segmentation as seg
        seen, real = [], open
        with mock.patch("builtins.open", side_effect=lambda p, *a, **k: (seen.append(os.path.basename(str(p))), real(p, *a, **k))[1]):
            seg._code_hash()
        self.assertLessEqual({"segmentation.py", "primitives.py", "engine.py", "io.py"}, set(seen))

    def test_one_blas_thread(self):
        self.assertTrue(os.environ.get("OPENBLAS_NUM_THREADS"))


class EdgeModel(unittest.TestCase):
    """the CAD's faces from what their borders look like (tools/edge_model.py; the first run compiles it, a minute)"""

    HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

    def setUp(self):
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import stl_order
        if stl_order.nb is None:
            self.skipTest("no numba")
        self.ct, self.so = R.contours, stl_order

    def test_every_face_of_a_mesh_in_no_order(self):
        # (test4's triangles are in no exporter's order; its CAD has 51 faces, extract() alone finds 48)
        c = self.ct.Contours.from_file(os.path.join(self.HERE, "test", "test4.stl"))
        self.assertFalse(c.by_order)
        self.assertEqual(len(set(c.labels.tolist())), 51)

    def test_the_order_of_the_triangles_does_not_matter(self):
        import edge_model
        tris = self.so.read(os.path.join(self.HERE, "test", "test0.stl"))
        lab = self.so.faces(tris)
        k = np.random.default_rng(1).permutation(len(tris))
        a, b = edge_model.faces(tris, lab)[k], edge_model.faces(tris[k], lab[k])
        n = len(set(a.tolist()))
        self.assertEqual(len(set(zip(a.tolist(), b.tolist()))), n)
        self.assertEqual(len(set(b.tolist())), n)

    def test_an_exact_plane_stays_whole(self):
        m = self.ct.Mesh(R.Topo(R.read_input(os.path.join(self.HERE, "test", "test0.stl"))[0]))
        old = self.ct.file_faces(m, os.path.join(self.HERE, "test", "test0.stl"))
        flat = [l for l in range(old.max() + 1) if (old == l).sum() > 20 and self.ct._surfaces(m, np.flatnonzero(old == l))[0][0] < 1e-6]
        self.assertTrue(flat)
        lab = old.copy()
        t = np.flatnonzero(old == flat[0])
        lab[t[:len(t) // 2]] = old.max() + 1
        got = self.ct.whole_walls(m, old, lab)
        self.assertEqual(len(set(zip(old.tolist(), got.tolist()))), old.max() + 1)

    def halved(self, rim):
        # A slab with the half ring rim (x, y) for a wall, its flat back, floor and top; old: each one face, lab: the wall
        # cut in two at its middle. How many faces whole_walls makes of the wall.
        n = len(rim)
        P = np.vstack([np.c_[rim, np.full(n, z)] for z in (0.0, 4.0)] + [[[0.0, 0.0, 0.0], [0.0, 0.0, 4.0]]])
        T = [t for i in range(n - 1) for t in ((i, i + 1, n + i + 1), (i, n + i + 1, n + i))]
        T += [t for i in range(n - 1) for t in ((2 * n, i + 1, i), (2 * n + 1, n + i, n + i + 1))]
        T += [(2 * n, 0, n), (2 * n, n, 2 * n + 1), (n - 1, 2 * n, 2 * n + 1), (n - 1, 2 * n + 1, 2 * n - 1)]
        r = np.zeros(len(T), np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
        r["v"] = P[np.array(T)]
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "a.stl")
            with open(p, "wb") as f:
                f.write(b"slab".ljust(80) + np.uint32(len(T)).tobytes() + r.tobytes())
            m = self.ct.Mesh(R.Topo(R.read_input(p)[0]))
        C = m.topo.vpos[m.tv].mean(axis=1)
        wall = (np.abs(m.N[:, 2]) < 0.5) & (C[:, 1] > 1e-6)
        old = np.where(wall, 0, np.where(m.N[:, 2] > 0.5, 1, np.where(m.N[:, 2] < -0.5, 2, 3)))
        lab = np.where(wall & (C[:, 0] < 0), 4, old)
        self.assertEqual(len(set(lab[wall].tolist())), 2)
        return len(set(self.ct.whole_walls(m, old, lab)[wall].tolist()))

    def test_an_elliptic_wall_stays_whole(self):
        a = np.radians(np.linspace(0.0, 180.0, 11))  # (test22's slots)
        self.assertEqual(self.halved(np.c_[10.0 * np.cos(a), 5.0 * np.sin(a)]), 1)
        # (a wall on no such surface goes as the model says)
        self.assertEqual(self.halved(np.c_[10.0 * np.cos(a), 5.0 * np.sin(a) + 0.6 * np.sin(2 * a)]), 2)

    def test_a_coarse_polygon_stays_whole(self):
        a = np.radians(np.linspace(0.0, 180.0, 25))  # (test17's knob: some vertices on its chords)
        c = 10.0 * np.c_[np.cos(a), np.sin(a)]
        self.assertEqual(self.halved(np.insert(c, [3, 9], [(c[2] + c[3]) / 2, (c[8] + c[9]) / 2], axis=0)), 1)

    def test_the_file_of_another_exporter(self):
        # (stl_order's way 1: its faces go through the model, trusting their borders)
        p = os.path.join(self.HERE, "test", "test12_foro.stl")
        self.assertEqual(self.so.faces_and_way(self.so.read(p))[1], 1)
        c = self.ct.Contours.from_file(p)
        self.assertTrue(c.by_order)
        self.assertEqual(len(set(c.labels.tolist())), 140)

    def test_the_truth_runs_in_the_files_order(self):
        # (three faces, ten triangles each; near the borders the distances take one for the face before or after)
        true = np.repeat([0, 1, 2], 10)
        pi = np.repeat(np.arange(30), 3)
        f = np.tile([0, 1, 2], 30)
        cost = np.where(f == true[pi], 0.1, 0.9)
        for i, k in ((8, 1), (12, 0), (21, 1), (25, 0)):
            cost[3 * i + true[i]], cost[3 * i + k] = 0.4, 0.2
        nearest = f.reshape(-1, 3)[np.arange(30), cost.reshape(-1, 3).argmin(axis=1)]
        self.assertEqual(int((nearest != true).sum()), 4)
        self.assertEqual(self.ct._in_file_order(nearest, pi, f, cost).tolist(), true.tolist())
        # (a file that goes back is another walk: no answer rather than a wrong one)
        k = np.tile([2, 0, 1], 10)
        self.assertIsNone(self.ct._in_file_order(k, np.arange(30), k, np.full(30, 0.1)))

    def test_a_flipped_needle_keeps_its_face(self):
        # (a box, its top two CAD faces, one either side of a diagonal: a vertex half way along it is of the second alone,
        # and a triangle of no area closes the crack. The reader flips it with the first's)
        P = np.array([[0, 0, 0], [8, 0, 0], [8, 8, 0], [0, 8, 0], [0, 0, 5], [8, 0, 5], [8, 8, 5], [0, 8, 5], [4, 4, 5]], float)
        T = [(4, 5, 6), (4, 6, 8), (4, 8, 7), (8, 6, 7), (0, 2, 1), (0, 3, 2), (0, 1, 5), (0, 5, 4), (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6),
             (3, 0, 4), (3, 4, 7)]
        r = np.zeros(len(T), np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
        r["v"] = P[np.array(T)]
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "a.stl")
            with open(p, "wb") as f:
                f.write(b"box".ljust(80) + np.uint32(len(T)).tobytes() + r.tobytes())
            m = self.ct.Mesh(R.Topo(R.read_input(p)[0]))
        self.assertGreater(float(m.area.min()), 1.0)
        at = self.ct.in_the_file(m, r["v"])
        C = m.topo.vpos[m.tv].mean(axis=1)
        top = C[:, 2] > 4.999
        first = top & (C[:, 0] > C[:, 1])
        self.assertEqual((int(top.sum()), int(first.sum())), (4, 2))
        self.assertEqual(set(at[first].tolist()), {0})
        self.assertEqual(set(at[top & ~first].tolist()), {2, 3})

    def test_no_marks_where_the_cad_is_not(self):
        m = self.ct.Mesh(R.Topo(R.read_input(os.path.join(self.HERE, "test", "test4.stl"))[0]))
        of = np.arange(len(m.area)) % 5
        lab = of.copy()
        lab[:50] = 99
        of[:50] = -1
        r = self.ct.evaluate(m, lab, of, m.area)
        self.assertEqual((r["whole"], r["cad_faces"], r["false_len"], r["off_cad"]), (5, 5, 0.0, 50))
        self.assertEqual(r["caught_len"], r["cad_len"])

    def test_without_the_models_file(self):
        import edge_model
        from unittest import mock
        m = self.ct.Mesh(R.Topo(R.read_input(os.path.join(self.HERE, "test", "test4.stl"))[0]))
        lab = np.arange(m.topo.nF) % 7
        with mock.patch.dict(edge_model._MODEL, clear=True), mock.patch.object(edge_model.np, "load", side_effect=FileNotFoundError):
            self.assertIs(self.ct.learned_faces(m, lab), lab)


class KnownFaces(StlOrder):
    """the faces told by the file as refit's regions (refit.known_faces)"""

    def known(self):
        C = R.contours
        sh = R.read_input(self.PATH)[0]
        topo = R.Topo(sh)
        return sh, topo, *C.file_faces(C.Mesh(topo), self.PATH, surfaces=True)

    test_every_face_whole = test_another_order_refused = test_on_the_mesh_read_by_occ = test_only_an_stl = None

    def test_what_each_lies_on(self):
        # test0's CAD: 40 planes, 18 cylinders and 10 cones, 14 B-splines
        rows = self.known()[3]
        self.assertEqual([int((rows[:, 0] == k).sum()) for k in (0, 1, 2, 3, -1)], [40, 28, 0, 0, 14])

    def test_nothing_merges_across_a_border(self):
        sh, topo, lab, rows = self.known()
        R.HINTS, R.KNOWN = R.known_faces(topo, lab, rows), True
        try:
            t = R.Topo(R.phase_a(sh)[0])
            own = R._topo_owner(t)
            self.assertTrue((own >= 0).all())
            A = np.bincount(own, [t.areas[i] for i in range(t.nF)], minlength=len(R.HINTS))
            self.assertLess(float(np.abs(A - [h.areas.sum() for h in R.HINTS]).max()), 1e-4)
        finally:
            R.HINTS, R.KNOWN = None, False

    def test_a_hand_fix_is_a_face_more(self):
        _, topo, lab, rows = self.known()
        a = np.argsort(-np.bincount(lab))[:2]                 # (two faces picked as one)
        ts = np.flatnonzero(np.isin(lab, a))
        pick = R.Hint("freeform", np.array([topo.cents[i] for i in ts]))
        h = R.known_faces(topo, lab, rows, [pick])
        self.assertEqual(len(h), 82 - 2 + 1)
        self.assertEqual((h[0].kind, len(h[0].tris), h[0].row), ("freeform", len(ts), None))
        self.assertFalse(pick.known)
        # picked twice: the later one has the triangles, the first none
        h = R.known_faces(topo, lab, rows, [pick, R.Hint("plane", pick.points)])
        self.assertEqual([len(x.tris) for x in h[:2]], [0, len(ts)])
        self.assertEqual(len(np.vstack([x.points for x in h])), topo.nF)
        # refused: its triangles are the file's two faces again
        h[1].result = "no surface"
        h = R.known_faces(topo, lab, rows, [x for x in h if x.row is None][1:])
        self.assertEqual((len(h), len(h[0].tris), h[0].result), (82 + 1, 0, "no surface"))
        self.assertEqual(len(np.vstack([x.points for x in h])), topo.nF)


class KnownPrim(unittest.TestCase):
    def test_the_round_cylinder_through_a_rough_rim(self):
        # a quarter of a cylinder r 3, one rim up to 1e-3 off it, read as a cone r 3.005
        a = np.linspace(0.0, math.pi / 2, 13)
        off = np.random.default_rng(3).uniform(-1e-3, 1e-3, 13) * (np.arange(13) % 3 > 0)
        rim = lambda r, z: np.c_[r * np.cos(a), r * np.sin(a), np.full(13, z)]
        P = np.vstack([rim(3.0, 0.0), rim(3.0 + off, 2.0)])
        p = R._known_prim(np.array([1, 0.001, 0, 1, 0.004, 0, 0, 3.005, 0.002, 26, 8, 0, 0, 1, 0, 1.0]), P)
        self.assertEqual((p.slope, p.r0), (0.0, 3.0))
        self.assertLess(float(np.abs(p.dist(P)).max()), 1.5e-3)

    def test_nothing_it_lies_on(self):
        self.assertIsNone(R._known_prim(np.full(16, -1.0), np.eye(3)))

    def test_a_cylinder_with_the_meshs_own_noise(self):
        # (0.002 mm of it, vertices up to 0.007 off: past KNOWN_NEAR, a cylinder only for a mesh known to have it)
        a, g = np.linspace(0.0, math.pi, 60), np.random.default_rng(1)
        P = np.vstack([np.c_[3.0 * np.cos(a), 3.0 * np.sin(a), np.full(60, z)] for z in (0.0, 2.0)])
        P = P + g.normal(0.0, 2e-3, P.shape)
        row = np.array([1, 0.001, 0, 1, 0.004, 0, 0, 3.005, 0.002, 120, 8, 0, 0, 1, 0, 1.0])
        old, R.MESH_ERR = R.MESH_ERR, 2e-3
        try:
            p = R._known_prim(row, P)
        finally:
            R.MESH_ERR = old
        self.assertEqual(p.slope, 0.0)
        self.assertLess(abs(p.r0 - 3.0), 2e-3)


class FitSheet(unittest.TestCase):
    def test_a_ribbon_round_three_sides(self):
        # (test27's strip: 1 mm wide, a hundred long; no flat layout has poles to spare for its bends)
        n = 160
        s = np.linspace(-1.0, 1.0, n)
        x, y = 30.0 * np.tanh(3.0 * s), 25.0 * np.abs(s) ** 6
        w = 0.7 * np.linspace(0.0, 1.0, 4)
        P = np.array([[x[i], y[i] + 0.3 * h * math.sin(4.0 * s[i]), 3.0 * s[i] ** 2 + h] for h in w for i in range(n)])
        T = np.array([q for k in range(3) for i in range(n - 1) for q in ((k * n + i, k * n + i + 1, k * n + n + i), (k * n + i + 1, k * n + n + i + 1, k * n + n + i))])
        uv = R._ribbon_uv(P, T, R._tri_loops(T)[0])
        A = uv[T]
        side = (A[:, 1, 0] - A[:, 0, 0]) * (A[:, 2, 1] - A[:, 0, 1]) - (A[:, 1, 1] - A[:, 0, 1]) * (A[:, 2, 0] - A[:, 0, 0])
        self.assertTrue((side > 0).all() or (side < 0).all())  # (nothing folded over)
        self.assertGreater(np.ptp(uv[:, 0]), 40.0 * np.ptp(uv[:, 1]))
        T = np.array([q for k in range(3) for i in range(3) for q in ((4 * k + i, 4 * k + i + 1, 4 * k + i + 4), (4 * k + i + 1, 4 * k + i + 5, 4 * k + i + 4))])
        self.assertIsNone(R._ribbon_uv(np.array([[i, k, 0.0] for k in range(4) for i in range(4)]), T, R._tri_loops(T)[0]))  # (a square)

    def fit(self, P, T, **k):
        c, n = P[T].mean(axis=1), np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
        pr = R.fit_sheet(P, T, 1e-3, c, 0.05, **k)
        self.assertIsNotNone(pr)
        self.assertLess(float(np.abs(pr.dist(P)).max()), 1e-3)
        self.assertGreater(float(((pr.normal_at(c) * n).sum(axis=1) / np.linalg.norm(n, axis=1)).min()), 0.9)
        return pr

    def grid(self, X, keep=lambda i, j: True):
        """the points X (n x m x 3) as quads cut in two"""
        n, m = X.shape[:2]
        T = [t for i in range(n - 1) for j in range(m - 1) if keep(i, j) for a in [i * m + j] for t in ((a, a + m, a + m + 1), (a, a + m + 1, a + 1))]
        u, T = np.unique(T, return_inverse=True)
        return X.reshape(-1, 3)[u], T.reshape(-1, 3)

    def test_a_saddle_with_a_hole_is_one_sheet(self):
        x, y = np.meshgrid(np.linspace(-5, 5, 16), np.linspace(-5, 5, 16), indexing="ij")
        pr = self.fit(*self.grid(np.stack([x, y, 0.02 * (x ** 2 - y ** 2)], axis=2), lambda i, j: not (5 <= i < 9 and 6 <= j < 10)))
        Q = np.random.default_rng(1).uniform(-4.9, 4.9, (50, 2))
        Q = Q[np.abs(Q).max(axis=1) > 2.5]
        self.assertLess(float(np.abs(pr.dist(np.c_[Q, 0.02 * (Q[:, 0] ** 2 - Q[:, 1] ** 2)])).max()), 2e-3)

    def test_a_thread_turn_after_turn(self):
        # three turns of a flank: laid flat it covers itself
        t, r = np.meshgrid(np.linspace(0.0, 6 * math.pi, 109), np.linspace(4.0, 5.0, 5), indexing="ij")
        self.fit(*self.grid(np.stack([r * np.cos(t), r * np.sin(t), 1.5 * t / (2 * math.pi) + 0.3 * (r - 4.0)], axis=2)))

    def test_thread_keeps_known_uv_when_projection_picks_another_turn(self):
        t, r = np.meshgrid(np.linspace(0.0, 6 * math.pi, 109), np.linspace(4.0, 5.0, 5), indexing="ij")
        P, T = self.grid(np.stack([r * np.cos(t), r * np.sin(t), 1.5 * t / (2 * math.pi) + 0.3 * (r - 4.0)], axis=2))
        original_uv = R.SplineSurf.uv
        first = [True]

        def wrong_projection(self, points, iters=12):
            u, v = original_uv(self, points, iters)
            if first[0]:
                first[0] = False
                return u[::-1], v  # a different turn, not the supplied layout
            return u, v

        R.SplineSurf.uv = wrong_projection
        try:
            self.fit(P, T, fine=True)
        finally:
            R.SplineSurf.uv = original_uv

    def test_a_fillet_along_a_spiral(self):
        # (test21's: a round 1 mm wide, its radius from 21 to 19 in a turn: the profile's way followed the spiral and folded)
        t, g = np.meshgrid(np.linspace(0.0, 6.6, 220), np.linspace(-0.6, 0.9, 13), indexing="ij")
        r = 21.0 - 0.3 * t - 0.7 * np.cos(g)
        self.fit(*self.grid(np.stack([r * np.cos(t), r * np.sin(t), 0.4 * t + 0.7 * np.sin(g)], axis=2)))

    def test_rim_points_on_the_circle_through_the_rim(self):
        a = np.linspace(0.0, 1.2, 7)
        P = np.c_[5 * np.cos(a), 5 * np.sin(a), np.zeros(7)]
        ea, eb, t, X, chain = R._rim_points(P, [(list(range(7)), False, R.Prim(R.PLANE, np.zeros(3), np.array([0.0, 0.0, 1.0])))], 1e-3)
        self.assertEqual((len(X), ea.tolist()[:4], eb.tolist()[:4]), (18, [0, 0, 0, 1], [1, 1, 1, 2]))
        self.assertLess(float(np.abs(np.linalg.norm(X, axis=1) - 5.0).max()), 1e-9)


class ConeSeam(unittest.TestCase):
    def test_a_vertex_put_over_the_other_rims(self):
        # a cone's side in 24 strips, its rims 0.01 radians out of line: no straight seam from vertex to vertex
        n, off = 24, 0.01
        u = 2.0 * math.pi * np.arange(n) / n
        P = np.vstack([np.c_[3.0 * np.cos(u), 3.0 * np.sin(u), np.zeros(n)], np.c_[4.0 * np.cos(u + off), 4.0 * np.sin(u + off), np.full(n, 5.0)], [[0, 0, 0], [0, 0, 5.0]]])
        T = [q for i in range(n) for q in ((i, (i + 1) % n, n + i), ((i + 1) % n, n + (i + 1) % n, n + i), ((i + 1) % n, i, 2 * n), (n + i, n + (i + 1) % n, 2 * n + 1))]
        rec = np.zeros(len(T), np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]))
        rec["v"] = P[np.array(T)]
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "a.stl")
            with open(p, "wb") as f:
                f.write(b"cone".ljust(80) + np.uint32(len(T)).tobytes() + rec.tobytes())
            shape = R.read_input(p)[0]
        eng = R.Engine(shape, 1e-3, 10.0, 0.05)
        side = [i for i in range(eng.topo.nF) if abs(eng.topo.norms[i][2]) < 0.9]
        cone = R.Prim(R.AXIAL, np.zeros(3), np.array([0.0, 0.0, 1.0]), 3.0, 0.2)
        reg = R.Region(cone, side)
        reg.fobjs = [eng.topo.faces[i] for i in side]
        faces, edges = eng.topo.nF, len(eng.topo.edges)
        self.assertTrue(eng._line_up_rims(reg))
        self.assertEqual((eng.topo.nF, len(eng.topo.edges)), (faces, edges + 1))
        self.assertTrue(all(eng.topo.face_index(f) >= 0 for f in reg.fobjs))
        self.assertEqual((R.check_detail(eng.shape), R.count_free_edges(eng.shape)), ([], 0))
        X = eng.topo.vpos
        a, low = np.arctan2(X[:, 1], X[:, 0]), X[:, 2] < 2.5
        rim = np.hypot(X[:, 0], X[:, 1]) > 1.0
        gap = np.abs(np.angle(np.exp(1j * (a[low & rim][:, None] - a[~low & rim][None, :]))))
        self.assertLess(float(gap.min()), 1e-7)


class SeamPath(unittest.TestCase):
    def test_not_through_a_rim(self):
        # 0 and 1 on one rim, 2 on the other: from 0 the way is by 1
        eng = object.__new__(R.Engine)
        eng.topo = SimpleNamespace(vpos=np.array([[1.0, 0, 0], [math.cos(0.2), math.sin(0.2), 0], [math.cos(0.3), math.sin(0.3), 1.0]]),
                                   e_verts=[(0, 1), (1, 2)], e_faces=[(0, 1), (0, 1)], f_edges=[[0, 1], [0, 1]])
        eng._rset, eng._rf = {0, 1}, [0, 1]
        sp = SimpleNamespace(uv=lambda P: (np.arctan2(P[:, 1], P[:, 0]), P[:, 2]))
        self.assertEqual(eng._seam_path_search({0}, {2}, sp, 1.0)[2], [(0, True), (1, True)])
        self.assertIsNone(eng._seam_path_search({0}, {2}, sp, 1.0, avoid={0, 1, 2}))
        self.assertEqual(eng._seam_path_search({0, 1}, {2}, sp, 1.0, avoid={0, 1, 2})[:2], (1, 2))


class StepWriting(unittest.TestCase):
    def test_the_file_declares_a_precision_of_the_part_s_size(self):
        import re
        import tempfile

        from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox

        with tempfile.TemporaryDirectory() as d:
            for size, want in ((100.0, 1e-2), (10.0, 1e-3 * 3 ** 0.5)):
                path = os.path.join(d, "box.step")
                R.write_step(BRepPrimAPI_MakeBox(size, size, size).Shape(), path)
                with open(path) as f:
                    got = re.search(r"UNCERTAINTY_MEASURE_WITH_UNIT\(LENGTH_MEASURE\(([^)]*)\)", f.read())
                self.assertAlmostEqual(float(got[1]), want, delta=0.2 * want)

    def test_pcurves_crossing_before_a_cusp_are_uncrossed(self):
        from OCP.BRep import BRep_Builder
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
        from OCP.Geom import Geom_Plane
        from OCP.gp import gp_Dir, gp_Pnt

        io = sys.modules["refit.io"]
        w = BRepBuilderAPI_MakePolygon(gp_Pnt(0, 0, 0), gp_Pnt(10, 0.5, 0), gp_Pnt(10, -0.5, 0), True).Wire()
        f = R.td_Face(BRepBuilderAPI_MakeFace(Geom_Plane(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), w, True).Face())
        self.assertEqual(io._next_crossings(f), [])
        # (the two long edges' pcurves swapped over the first millimetre from the tip, 0.05 off at most)
        from OCP.BRepAdaptor import BRepAdaptor_Curve2d

        for e in [R.td_Edge(e) for e in R.explore(f, R.TopAbs_EDGE)]:
            if R.edge_length(e) < 2.0:
                continue
            c = BRepAdaptor_Curve2d(e, f)
            t = np.linspace(c.FirstParameter(), c.LastParameter(), 200)
            U = np.array([(q.X(), q.Y()) for q in (c.Value(x) for x in t)])
            near = np.abs(U[:, 0]) < 1.0
            U[near, 1] *= -1.0
            P, K, M = R.TColgp_Array1OfPnt2d(1, 200), R.TColStd_Array1OfReal(1, 200), R.TColStd_Array1OfInteger(1, 200)
            for k in range(200):
                P.SetValue(k + 1, R.gp_Pnt2d(*map(float, U[k])))
                K.SetValue(k + 1, float(t[k]))
                M.SetValue(k + 1, 2 if k in (0, 199) else 1)
            BRep_Builder().UpdateEdge(e, R.Geom2d_BSplineCurve(P, K, M, 1), f, 0.11)
        hits = io._next_crossings(f)
        self.assertEqual(len(hits), 1)
        for e, g, a, b in hits:
            self.assertTrue(io._straighten_pcurve(f, e, min(1.0, 1.3 * a), True, 0.22))
            self.assertTrue(io._straighten_pcurve(f, g, min(1.0, 1.3 * b), False, 0.22))
        self.assertEqual(io._next_crossings(f), [])
        self.assertTrue(R.is_valid(f))

    @staticmethod
    def _spiked(back=0.01, tol=0.05, short_first=False, swapped=False):
        """a 10 x 10 square whose top side runs `back` past a vertex and comes back to it (swapped: the edge coming back
        drawn forward, its ends the wrong way round, as the STEP reader leaves it)"""
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
        from OCP.gp import gp_Pln, gp_Pnt

        x = (5.0, 5.0 + back) if short_first else (5.0 - back, 5.0)
        w = BRepBuilderAPI_MakePolygon()
        for q in ((0, 0), (10, 0), (10, 10), (x[0], 10), (x[1], 10), (0, 10)):
            w.Add(gp_Pnt(*map(float, q), 0.0))
        w.Close()
        f = R.td_Face(BRepBuilderAPI_MakeFace(gp_Pln(), w.Wire(), True).Face())
        for v in R.explore(f, R.TopAbs_VERTEX):
            if 4.0 < R.vpos(R.td_Vertex(v))[0] < 6.0:
                R.BRep_Builder().UpdateVertex(R.td_Vertex(v), tol)
        if swapped:
            from OCP.Geom import Geom_Line
            from OCP.gp import gp_Dir

            e = min((R.td_Edge(e) for e in R.explore(f, R.TopAbs_EDGE)), key=R.edge_length)
            c, a, b = R.edge_curve(e)
            P, Q = c.Value(b), c.Value(a)
            R.BRep_Builder().UpdateEdge(e, Geom_Line(P, gp_Dir(Q.X() - P.X(), 0.0, 0.0)), tol)
            R.BRep_Builder().Range(e, 0.0, back)
        return f

    def test_a_side_turning_back_on_itself_is_unfolded(self):
        io = sys.modules["refit.io"]
        for short_first, swapped in ((False, False), (True, False), (False, True), (True, True)):
            f = self._spiked(short_first=short_first, swapped=swapped)
            self.assertFalse(R.is_valid(f))
            self.assertEqual(io._unfold_spikes(f, [f]), 1)
            self.assertTrue(R.is_valid(f), R.check_detail(f))
            self.assertAlmostEqual(R.face_area(f), 100.0, places=6)
            self.assertEqual(R.count_sub(f, R.TopAbs_EDGE), 6)
            self.assertAlmostEqual(sum(R.edge_length(R.td_Edge(e)) for e in R.explore(f, R.TopAbs_EDGE)), 40.0, places=6)

    def test_a_turn_longer_than_the_tolerance_stays(self):
        io = sys.modules["refit.io"]
        f = self._spiked(back=0.2)
        self.assertEqual(io._unfold_spikes(f, [f]), 0)

    def test_an_open_part_s_invalid_face_is_told(self):
        # four sides and a bottom: an open shell, not valid as a part, its faces all right
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
        from OCP.TopoDS import TopoDS_Solid

        io = sys.modules["refit.io"]
        sh = R.explore(BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape(), R.TopAbs_FACE)[:5]

        def solid(faces):
            b, s, S = R.BRep_Builder(), R.TopoDS_Shell(), TopoDS_Solid()
            b.MakeShell(s)
            for f in faces:
                b.Add(s, f)
            b.MakeSolid(S)
            b.Add(S, s)
            return S

        good, bad = solid(sh), solid(sh[:4] + [self._spiked()])
        self.assertTrue(io._faces_valid(good))
        self.assertFalse(io._faces_valid(bad))
        self.assertEqual(io._read_back_check(good, bad, set(), 1e-3)[0][0], 1)
        self.assertEqual(io._read_back_check(good, good, set(), 1e-3)[0], (0, 0, 0))

    def test_a_face_the_wrong_way_round_is_told(self):
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox

        cli = sys.modules["refit.cli"]
        box = BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape()
        self.assertEqual(cli._broken_faces(box), [])
        F = R.explore(box, R.TopAbs_FACE)
        b, s = R.BRep_Builder(), R.TopoDS_Shell()
        b.MakeShell(s)
        for f in [F[0].Reversed()] + F[1:]:
            b.Add(s, f)
        S = R.ensure_solid(s)
        self.assertFalse(R.is_valid(S))
        got = cli._broken_faces(S)
        self.assertTrue(any(g.IsSame(F[0]) for g in got))
        self.assertEqual(len(got), 5)

    def test_a_part_with_a_cavity_without_its_pcurves(self):
        # a torus hollow inside: the writer finds no outer shell, and writes nothing
        from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeTorus
        part = BRepAlgoAPI_Cut(BRepPrimAPI_MakeTorus(20.0, 6.0).Shape(), BRepPrimAPI_MakeTorus(20.0, 3.0).Shape()).Shape()
        self.assertEqual((R._outer_shell(part), R._outer_shell(R._without_pcurves(part, set()))), (0, -1))
        with tempfile.TemporaryDirectory() as d:
            R.write_step(R._strip_pcurves(part, set()), os.path.join(d, "a.step"), pcurves=True)
            back, _ = R.read_step(os.path.join(d, "a.step"))
        self.assertEqual((R.count_sub(back, R.TopAbs_FACE), R.count_sub(back, R.TopAbs_SHELL)), (2, 2))


class Slivers(unittest.TestCase):
    """faces thinner than the tolerance that the STEP breaks (_flat_slivers), and the turns of _arcs_saved"""

    TOL = 1e-3

    def plate(self):
        # 10 x 10 and half a tolerance thick: four sides thinner than it, two broad faces
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
        part = BRepPrimAPI_MakeBox(10.0, 10.0, 0.5 * self.TOL).Shape()
        faces = [R.td_Face(f) for f in R.explore(part, R.TopAbs_FACE)]
        return part, [f for f in faces if R._thinner(f, self.TOL)], [f for f in faces if not R._thinner(f, self.TOL)]

    def broken(self, P):
        # the face through these four corners, crossing itself
        from OCP.gp import gp_Pnt
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace
        w = BRepBuilderAPI_MakePolygon()
        for k in (0, 1, 2, 3):
            w.Add(gp_Pnt(*map(float, P[k])))
        w.Close()
        f = BRepBuilderAPI_MakeFace(w.Wire(), True).Face()
        self.assertFalse(R.is_valid(f))
        return f

    def turns(self, part, back, path=""):
        """what _arcs_saved gives for a part whose file always comes back as `back`, and how many times it made it"""
        n = []
        arcs, save, unfold = R._arcs, R._save, R._unfold_slivers
        R._arcs, R._save, R._unfold_slivers = lambda s, a, skip=(): s, lambda *a: n.append(1) or back, lambda s, a, tol: s
        try:
            out = R._arcs_saved(part, SimpleNamespace(tol=self.TOL, no_arcs=False), path, None, None, [])
        finally:
            R._arcs, R._save, R._unfold_slivers = arcs, save, unfold
        return out, len(n)

    def test_thin_sides_flat_again(self):
        part, thin, broad = self.plate()
        self.assertEqual((len(thin), len(broad)), (4, 2))
        new, n = R._flat_slivers(part, [R.face_vertices(f) for f in thin], self.TOL)
        self.assertEqual((n, R.count_sub(new, R.TopAbs_FACE), R.is_valid(new), R.count_free_edges(new)), (4, 10, True, 0))
        self.assertAlmostEqual(R.shape_volume(new), R.shape_volume(part), places=9)
        self.assertEqual(R._flat_slivers(part, [R.face_vertices(f) for f in broad], self.TOL)[1], 0)

    def test_a_polygon_that_crosses_itself(self):
        # two rims a hair apart, at x = 3 the lower one above the other
        x = np.arange(6.0)
        P = np.vstack([np.c_[x, np.full(6, -1e-2)], np.c_[x[::-1], np.full(6, 1e-2)]])
        P[3, 1], P[8, 1] = 2e-2, -2e-2
        cut = R._flat_cut(np.c_[P, np.zeros(12)], P)
        used = {}
        for t in cut:
            for a, b in ((t[0], t[1]), (t[1], t[2]), (t[0], t[2])):
                used[frozenset((a, b))] = used.get(frozenset((a, b)), 0) + 1
        self.assertEqual(len(cut), 10)
        self.assertTrue(all(n == (1 if max(e) - min(e) in (1, 11) else 2) for e, n in used.items()))

    def test_never_the_same_turn_twice(self):
        # a broad face broken whatever is done: the arcs once more without its border's, no more, and that file kept
        part = self.plate()[0]
        back = self.broken([(0, 0, 0), (10, 0, 0), (10, 10, 0), (4, -3, 0)])
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "a.step")
            with open(path, "w") as fh:
                fh.write("the file")
            self.assertEqual(self.turns(part, back, path), (None, 2))
            self.assertTrue(os.path.isfile(os.path.join(d, "temp", "a_known.step")))

    def test_slivers_alone_dont_lose_the_part(self):
        # a sliver that stays broken as flat triangles too: the part is kept
        part, thin, _ = self.plate()
        P = R.face_vertices(thin[0])
        a = P[0]
        far = max(P, key=lambda q: float(np.linalg.norm(q - a)))
        b, d = [q for q in P if not np.allclose(q, a) and not np.allclose(q, far)]
        out, n = self.turns(part, self.broken([a, far, b, d]))
        self.assertEqual((R.count_sub(out, R.TopAbs_FACE), n), (7, 2))


class SecondC(unittest.TestCase):
    """the default sequence's second Phase C, only after a first one that refused regions (_convert_all)"""

    def ran(self, refused, *flags, known=False):
        out = []

        def phase_a(shape, *a, **k):
            out.append("A")
            return shape, {}, {}

        def run_phase(shape, which, *a, **k):
            out.append(which)
            return R.PhaseResult(shape, n_fail=refused.get(which, 0))

        args = R.parse_args(["part.stl", *flags])
        seq = list(getattr(args, "sequence", None) or R.DEFAULT_SEQUENCE)
        if known:
            seq.insert(1, ("K", None))
        old = R.phase_a, R.run_phase, R.collapse_spikes
        R.phase_a, R.run_phase, R.collapse_spikes = phase_a, run_phase, lambda s: (s, 0)
        try:
            R._convert_all("part", args, seq, {}, "part", False, [], arcs=False)
        finally:
            R.phase_a, R.run_phase, R.collapse_spikes = old
        return "".join(out)

    def test_only_where_the_first_refused(self):
        self.assertEqual(self.ran({}), "ACA")
        self.assertEqual(self.ran({"C": 2}), "ACACA")               # (once, though the second refuses too)
        self.assertEqual(self.ran({"K": 1}, known=True), "AKCA")
        self.assertEqual(self.ran({"C": 1}, known=True), "AKCACA")

    def test_a_sequence_written_runs_as_written(self):
        self.assertEqual(self.ran({"C": 2}, "-a", "-c", "-a", "0.005"), "ACA")


class ConeCosurfaceMerge(unittest.TestCase):
    def test_adjacent_conic_pieces_keep_a_shared_support_when_refit_fails(self):
        # A 0.2 mm axial shift of the independently fitted apex still leaves
        # both regions on the same conic support within the growth tolerance.
        z, a = np.meshgrid(np.linspace(0.0, 2.0, 5), np.linspace(-0.8, 0.8, 17), indexing="ij")
        P = np.stack([(10.0 + 0.5 * z) * np.cos(a), (10.0 + 0.5 * z) * np.sin(a), z], axis=2).reshape(-1, 3)
        def region(j0, j1):
            return np.array([i * 17 + j for i in range(4) for j in range(j0, j1 + 1)], int)
        p0 = R.Prim(R.AXIAL, np.zeros(3), np.array([0.0, 0.0, 1.0]), 10.0, 0.5, 0.0)
        p1 = R.Prim(R.AXIAL, np.array([0.0, 0.0, 2e-4]), np.array([0.0, 0.0, 1.0]), 10.0, 0.5, 0.0)
        class Engine:
            def __init__(self):
                self.topo = SimpleNamespace(verts={0: P[region(0, 8)], 1: P[region(8, 16)]}, adj=[{1}, {0}], norms={}, areas={}, f_edges=[[], []], e_faces=[], e_verts=[])
                self.tol_fit, self.tol_grow, self.diag, self.only_cyl = 1e-6, 1e-3, 20.0, False
            def _worth_merging(self, *args): return True
            def _pinch_count(self, *args): return 0
            def _snap_cylinder(self, p, union): return p
        eng = R.Segmenter.__new__(R.Segmenter)
        eng.__dict__.update(Engine().__dict__)
        old = R.refit_exact
        try:
            R.refit_exact = lambda *args, **kwargs: None
            merged = R.Segmenter._merge_cosurface(eng, [(p0, [0]), (p1, [1])])
            self.assertEqual(len(merged), 1)
            self.assertLessEqual(float(np.abs(merged[0][0].dist(P)).max()), eng.tol_grow)
            eng.topo.verts[1] = P[region(8, 16)] + np.array([0.0, 0.0, 5e-4])
            merged = R.Segmenter._merge_cosurface(eng, [(p0, [0]), (p1, [1])])
            self.assertEqual(len(merged), 2)
        finally:
            R.refit_exact = old

    def known(self, prims, told=(), fit=None):
        # Faces of two facets each up the cone r = 10 + z/2, on the surfaces given, each with its own hint (told: the
        # file's, all of them by default); fit: the cone of a union, None if the refit fails.
        P = np.array([[r, 0.0, z] if k == 0 else [0.0, r, z] for z in range(2 * len(prims)) for k in range(2) for r in [10.0 + 0.5 * z]])
        n = 2 * len(prims)
        topo = SimpleNamespace(verts={i: P[2 * i:2 * i + 2] for i in range(n)}, norms={}, areas={}, e_faces=[[i, i + 1] for i in range(n - 1)], faces=list(range(n)))
        regs = [R.Region(q, [2 * i, 2 * i + 1]) for i, q in enumerate(prims)]
        for i, reg in enumerate(regs):
            reg.forced = SimpleNamespace(row=[1] if not told or told[i] else None)
        old = R.refit_exact, R.describe_region, R._boundary_winds
        try:
            R.refit_exact = lambda *a, **k: fit
            R.describe_region = lambda prim, topo, faces: R.Region(prim, list(faces))
            R._boundary_winds = lambda *a: False
            return regs, R._merge_known_cones(list(regs), topo, 1e-3, 20.0)
        finally:
            R.refit_exact, R.describe_region, R._boundary_winds = old

    Z = np.array([0.0, 0.0, 1.0])

    def test_known_cones_in_one(self):
        # (the second with its slope a fit's noise off, the third with its axis the other way: one cone all three)
        s = 0.500015
        p, q, r = R.Prim(R.AXIAL, np.zeros(3), self.Z, 10.0, 0.5), R.Prim(R.AXIAL, (10.0 / s - 20.0) * self.Z, self.Z, 10.0, s), R.Prim(R.AXIAL, 2.0 * self.Z, -self.Z, 11.0, -0.5)
        regs, got = self.known([p, q, r], fit=p)
        self.assertEqual([g.faces for g in got], [[0, 1, 2, 3, 4, 5]])
        self.assertEqual([id(g) for g in got[0].fallback], [id(g) for g in regs])  # (each with its hint, if it's refused)
        self.assertEqual([len(self.known([a, b])[1]) for a, b in ((p, p), (p, r), (r, p))], [1, 1, 1])  # (no refit: either one's)

    def test_known_cones_apart(self):
        p, q = (R.Prim(R.AXIAL, z * self.Z, self.Z, 10.0, 0.5) for z in (0.0, 1e-2))
        self.assertEqual([g.faces for g in self.known([p, p, q], fit=p)[1]], [[0, 1, 2, 3], [4, 5]])  # (a step beside it)
        flip = R.Prim(R.AXIAL, np.zeros(3), -self.Z, 10.0, 0.5)  # (narrowing where the other widens)
        self.assertEqual(len(self.known([p, flip], fit=p)[1]), 2)
        self.assertEqual(len(self.known([p, p], told=(True, False), fit=p)[1]), 2)  # (a hand fix is a face of its own)


class EmptySurfaceCurves(unittest.TestCase):
    def rewritten(self, text):
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "a.step")
            with open(p, "w", encoding="utf-8", newline="") as f:
                f.write(text)
            n = R._drop_empty_surface_curves(p)
            with open(p, encoding="utf-8", newline="") as f:
                return n, f.read()

    def test_each_edge_gets_its_own_curve(self):
        # (#1 and #12 against #123: an id is replaced whole, never as the start of another)
        kept = "#123 = SURFACE_CURVE('',#7,(#8,#9),.PCURVE_S1.);\r\n"
        text = ("#1 = SURFACE_CURVE('',#5,(),.PCURVE_S1.);\r\n#12 = SURFACE_CURVE('',#6,(),.PCURVE_S1.);\r\n" + kept
                + "#20 = EDGE_CURVE('',#2,#3,#1,.T.);\r\n#21 = EDGE_CURVE('',#2,\r\n  #3,#12,.T.);\r\n#22 = EDGE_CURVE('',#2,#3,#123,.F.);\r\n")
        self.assertEqual(self.rewritten(text), (2, kept + "#20 = EDGE_CURVE('',#2,#3,#5,.T.);\r\n#21 = EDGE_CURVE('',#2,\r\n  #3,#6,.T.);\r\n"
                                                   "#22 = EDGE_CURVE('',#2,#3,#123,.F.);\r\n"))

    def test_a_reference_elsewhere_leaves_the_file(self):
        text = "#1 = SURFACE_CURVE('',#5,(),.PCURVE_S1.);\n#2 = EDGE_CURVE('',#3,#4,#1,.T.);\n#9 = TRIMMED_CURVE('',#1,(),(),.T.);\n"
        self.assertEqual(self.rewritten(text), (0, text))

    def test_a_long_accented_name(self):
        # (OCC folds its header at 72 bytes, through a letter: the file isn't UTF-8, and nothing in it may change or stop us)
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
        with tempfile.TemporaryDirectory() as d:
            p = os.path.join(d, "a.step")
            R.write_step(BRepPrimAPI_MakeBox(1.0, 2.0, 3.0).Shape(), p, src="\u00e8" * 40 + ".stl")
            self.assertEqual(R._drop_empty_surface_curves(p), 0)
            self.assertAlmostEqual(R.shape_volume(R.read_input(p)[0]), 6.0)
            with open(p, "rb") as f:
                head = f.read()
            self.assertRaises(UnicodeDecodeError, head.decode, "utf-8")
            with open(p, "wb") as f:
                f.write(head + b"#900001 = SURFACE_CURVE('',#5,(),.PCURVE_S1.);\n#900002 = EDGE_CURVE('',#3,#4,#900001,.T.);\n")
            self.assertEqual(R._drop_empty_surface_curves(p), 1)
            with open(p, "rb") as f:
                self.assertEqual(f.read(), head + b"#900002 = EDGE_CURVE('',#3,#4,#5,.T.);\n")


class Reseam(unittest.TestCase):
    """the seam of a closed face moved off its place (_reseam_face): the rims cut in the faces next door too"""
    def part(self):
        # a cone on a cylinder (a rim between two closed faces), a hole through its side
        from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder
        from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt
        both = BRepAlgoAPI_Fuse(BRepPrimAPI_MakeCylinder(5.0, 4.0).Shape(), BRepPrimAPI_MakeCone(gp_Ax2(gp_Pnt(0, 0, 4), gp_Dir(0, 0, 1)), 5.0, 3.0, 6.0).Shape()).Shape()
        return BRepAlgoAPI_Cut(both, BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 7), gp_Dir(0, 1, 0)), 0.8, 20.0).Shape()).Shape()

    def closed(self, shape):
        faces = [R.td_Face(f) for f in R.explore(shape, R.TopAbs_FACE)]
        return [i for i, f in enumerate(faces) if any(R._st(R.BRep_Tool, "IsClosed")(R.td_Edge(e), f) for e in R.explore(f, R.TopAbs_EDGE))]

    def test_moved_and_nothing_else(self):
        shape = self.part()
        faces = [R.td_Face(f) for f in R.explore(shape, R.TopAbs_FACE)]
        todo = self.closed(shape)
        self.assertGreaterEqual(len(todo), 2)
        for i in todo:
            new = R._reseam_face(shape, faces[i])
            self.assertTrue(R.is_valid(new) and R.is_valid(shape))
            self.assertEqual((R.count_free_edges(new), R.count_sub(new, R.TopAbs_FACE)), (0, len(faces)))
            self.assertAlmostEqual(R.shape_volume(new), R.shape_volume(shape), places=4)
            G = R.td_Face(R.explore(new, R.TopAbs_FACE)[i])
            self.assertTrue(i in self.closed(new) and R._face_meshes(R.copy_shape(G), 0.01, 0.1))
            self.assertGreater(R.count_sub(G, R.TopAbs_VERTEX), R.count_sub(faces[i], R.TopAbs_VERTEX))


class OneSheet(unittest.TestCase):
    """triangles an exporter wrote over others (_one_sheet)"""
    def strip(self, n=150):
        i = np.arange(n)[:, None]
        return np.vstack([np.c_[2 * i, 2 * i + 2, 2 * i + 1], np.c_[2 * i + 1, 2 * i + 2, 2 * i + 3]])

    def test_written_twice(self):
        T = self.strip()
        D = np.vstack([T, T[70][[1, 2, 0]]])
        self.assertIsNone(R._tri_loops(D))
        out = R._one_sheet(D)
        self.assertEqual((len(out), len(R._tri_loops(out))), (len(T), 1))

    def test_a_flap(self):
        # (a band three cells wide, a triangle more on a side of its border)
        i, j = (x.ravel() for x in np.meshgrid(np.arange(60), np.arange(3), indexing="ij"))
        q = 4 * i + j
        T = np.vstack([np.c_[q, q + 4, q + 1], np.c_[q + 1, q + 4, q + 5]])
        a, b = T[90, :2].tolist()  # (j = 0: on the border)
        D = np.vstack([T, [[a, b, int(T.max()) + 1]]])
        self.assertIsNone(R._tri_loops(D))
        out = R._one_sheet(D)
        self.assertEqual(len(R._tri_loops(out)), 1)
        self.assertGreaterEqual(len(out), len(T) - 4)

    def test_never_in_two(self):
        T = self.strip()  # (one triangle wide: without the spot it's two strips)
        a, b, _ = T[70].tolist()
        D = np.vstack([T, [[a, b, int(T.max()) + 1]]])
        self.assertEqual(len(R._one_sheet(D)), len(D))

    def test_too_many_stay(self):
        T = self.strip()
        D = np.vstack([T, np.c_[T[:20, :2], np.arange(20) + int(T.max()) + 1]])
        self.assertEqual(len(R._one_sheet(D)), len(D))


class PhaseAMoves(unittest.TestCase):
    """phase A hands the part back as it was when the merge makes it another one (test20: 800 times the volume)"""

    @staticmethod
    def box(*size):
        from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox

        return BRepPrimAPI_MakeBox(*size).Shape()

    def test_blown_up(self):
        a = self.box(10.0, 10.0, 10.0)
        self.assertFalse(PA._blown_up(self.box(10.0, 10.0, 10.0), a, 1e-3))
        self.assertTrue(PA._blown_up(self.box(10.0, 10.0, 900.0), a, 1e-3))  # (out of its box)
        self.assertTrue(PA._blown_up(self.box(10.0, 10.0, 9.0), a, 1e-3))  # (inside it, the volume gone)

    def test_an_open_part_s_volume_moves_with_its_vertices(self):
        # a box without its lid, one wall with 40 vertices more along its foot: the same part, another mean of the vertices
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon
        from OCP.gp import gp_Pnt

        def tray(n):
            w = BRepBuilderAPI_MakePolygon()
            for x in np.linspace(0.0, 10.0, n + 2):
                w.Add(gp_Pnt(float(x), 0.0, 0.0))
            w.Add(gp_Pnt(10.0, 0.0, 10.0))
            w.Add(gp_Pnt(0.0, 0.0, 10.0))
            w.Close()
            b, s = R.BRep_Builder(), R.TopoDS_Shell()
            b.MakeShell(s)
            for f in R.explore(self.box(10.0, 10.0, 10.0), R.TopAbs_FACE):
                c = R.face_vertices(R.td_Face(f)).mean(axis=0)
                if c[2] < 9.0 and c[1] > 1.0:
                    b.Add(s, f)
            b.Add(s, BRepBuilderAPI_MakeFace(w.Wire(), True).Face())
            return s

        many, few = tray(40), tray(0)
        v = abs(R.shape_volume(many))
        self.assertGreater(abs(abs(R.shape_volume(few)) - v), PA.MOVED_VOLUME * v)
        self.assertLess(abs(abs(R.shape_volume(few)) - v), 0.5 * v)
        old, PA.MOVED_OPEN = PA.MOVED_OPEN, 0.5
        try:
            self.assertFalse(PA._blown_up(few, many, 1e-3))
        finally:
            PA.MOVED_OPEN = old

    def fixed_as(self, other, part):
        class Fix:
            def __init__(self, shape): pass
            def SetPrecision(self, x): pass
            def SetMaxTolerance(self, x): pass
            def Perform(self): pass
            def Shape(self): return other

        old = PA.ShapeFix_Shape
        PA.ShapeFix_Shape = Fix
        try:
            return R.phase_a(part)[0]
        finally:
            PA.ShapeFix_Shape = old

    def test_shapefix_that_moves_the_part_is_discarded(self):
        out = self.fixed_as(self.box(10.0, 10.0, 900.0), self.box(10.0, 10.0, 10.0))
        self.assertAlmostEqual(R.shape_volume(out), 1000.0, places=4)
        self.assertTrue(R.is_valid(out))


if __name__ == "__main__":
    unittest.main()
