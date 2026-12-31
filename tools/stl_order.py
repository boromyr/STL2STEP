"""
stl_order.py - the CAD's faces read from the order of the triangles in the STL.

Autodesk's exporter (Fusion, Inventor...) writes an STL face by face: each CAD face is a run of
consecutive triangles, and the triangles of a run follow a walk that can be replayed:
  - strips: from a triangle (0,1,2) the next is (2,1,new), then (0,2,new), then (2,1,new)... for as
    long as the side to cross leads to a triangle of the face not yet written. A strip that meets the
    face's border there turns about its vertex and goes on;
  - seeds: the next strip starts at the next border edge, around the face's loop, whose triangle is
    still free - from that triangle or, where the fan at the edge's first vertex has just one more
    free triangle, from that one; the way it lies depends on which of its sides are free;
  - when no border triangle is left, the inside, in an order of the exporter's own.
99% of the CAD's faces (seven parts, 5036 faces) replay without one step out of place, and a run
that is not one whole face hardly ever does. So the faces are the best cutting of the file's order
into runs, each scored by the walk replayed on it, by the angles at the edges inside it, by the
seed it starts from and by what an exact surface (plane, cylinder or cone, sphere, torus) explains
of its vertices: a semi-Markov model whose weights (stl_order.json) come from parts with their CAD
beside them.

Three more exporters write face by face, in walks of their own (Order.way), read with the same weights
less what their walk doesn't say:
  1 an older one of Autodesk's: the same walk, but the flat faces, and some of the others, are
    triangulated another way, whose strips stop one time in seven though they could go on;
  2 "<stl unit=MM>": a strip that meets the border turns on either side, the triangle after the turn
    begun from another corner, and where the next one starts isn't known.
  3 a mesher of grids ("base", test23): the inside of a face two triangles at a time, a square of its grid, in an order
    not known. Only that a face is a run counts: its angles and its surface tell it.

  import stl_order
  lab = stl_order.faces(stl_order.read("part.stl"))     # a face number per triangle of the file,
                                                         # None when the file is not in that order

Needs numba (compiled once, the first time it runs).
"""
import os
import json
import heapq

from math import log2

import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

try:
    import numba as nb
except Exception:                 # (missing or broken: no faces from the order)
    nb = None


def _jit(**kw):
    # (numpy's division: a zero gives inf, not an exception from inside a thread)
    return nb.njit(cache=True, error_model="numpy", **kw) if nb is not None else (lambda f: f)


_range = nb.prange if nb is not None else range


def spare_cores():
    """numba's threads: two cores left to the rest"""
    if "NUMBA_NUM_THREADS" not in os.environ:
        nb.set_num_threads(max(1, min(nb.config.NUMBA_NUM_THREADS, (os.cpu_count() or 4) - 2)))


# classes: angles in degrees (the last one: an edge of a sliver, whose angle is float32's noise), the
# ratio of two areas (log2), angles for the pair of them
ANGLES = np.array([0, .01, .05, .2, .5, 1, 2, 4, 7, 12, 20, 30, 60, 181.])
RATIOS = np.array([0, .5, 1, 2, 3, 5, 1e9])
PAIR_ANGLES = np.array([0, .05, 1, 5, 20, 181.])
NA = len(ANGLES)

# the columns of a run: its seed (each side border, free or used; one triangle or more), whether it starts
# and ends inside a strip, its inner edges by angle (between strips, inside one) and by angle and areas,
# one, its size, the walk's events, the free triangles at the inside seeds, the creases by angle and depth,
# a walk out of place and how many times more by size, the edges by the next parallel ones
SEED, INSIDE, ANGLE = 0, 54, 56
STRIP = ANGLE + NA
TESS = STRIP + NA
ONE = TESS + 36
SIZE = ONE + 1
EVENT = SIZE + 9
FREE = EVENT + 14
CREASE = FREE + 1
BROKEN = CREASE + 31
MORE = BROKEN + 6
NEXT = MORE + 6
N_COLS = NEXT + 82

# the file is in an exporter's order when most of its triangles go on with a strip, turned as strips are (of 22 files:
# .92-1 of the triangles that touch the one before, the shuffled ones' .1-.5), and few steps are out of place in the
# faces found (.01 at most)
MIN_STRIPS, MIN_TURNED, MAX_BROKEN = .45, .9, .02
GRID = .2               # (triangles in strips of just two, smooth on their four sides: .33 where grids are written so, .12 at most)
TURNS = .05             # (the steps begun from another corner: .20 of them where the strips turn so, .02 by chance)
FOLD = 40.              # (way 3: no face goes round an edge sharper than this)
SAW, SAW_SIDES, SAW_SMOOTH = 30., 5, 4.     # (nor ends at a saw's edge: its median turn, its sides, the angle across it)
MAX_LOOSE = .2          # (what the older exporter does at times: .12 of the triangles)


# --- the file --------------------------------------------------------------------------------------

def read(path):
    """the triangles of an STL as they are written: (n, 3, 3) float32, None for another kind of file"""
    if not str(path).lower().endswith(".stl"):
        return None
    with open(path, "rb") as fh:
        data = fh.read()
    if len(data) >= 84:
        n = int(np.frombuffer(data, "<u4", 1, 80)[0])
        if len(data) >= 84 + 50 * n > 84:
            rec = np.frombuffer(data, np.dtype([("n", "<f4", 3), ("v", "<f4", (3, 3)), ("a", "<u2")]), n, 84)
            return rec["v"].astype(np.float32)
    words = [ln.split()[1:4] for ln in data.decode("latin-1").splitlines() if ln.lstrip().startswith("vertex")]
    v = np.array(words, dtype=np.float64).astype(np.float32)
    return v.reshape(-1, 3, 3) if len(v) and len(v) % 3 == 0 else None


class Order:
    """the triangles in the file's order: vertices by number, strips, neighbours, inner edges"""

    def __init__(self, v32, eps=0.0):
        v = np.asarray(v32, np.float32)
        u, inv = np.unique(v.reshape(-1, 3) + 0.0, axis=0, return_inverse=True)
        self.u = u = u.astype(float)
        self.tri = tri = inv.reshape(-1, 3).astype(np.int64)
        self.n = n = len(tri)
        # which vertex of the triangle before each vertex is: a strip goes on as (2,1,new), then (0,2,new)
        same = np.full((max(n - 1, 0), 3), -1)
        for j in range(3):
            for i in range(3):
                same[tri[1:, j] == tri[:-1, i], j] = i
        def step(*k):
            return np.r_[(same == k).all(axis=1), False]
        self.pa = step(2, 1, -1) + 2 * step(1, -1, 2)       # (2: over the same side, begun from another corner)
        self.pb = step(0, 2, -1) + 2 * step(2, -1, 0)
        self.way = 2 if ((self.pa == 2) | (self.pb == 2)).sum() > TURNS * n else 0
        if self.way == 0:
            self.pa, self.pb = self.pa * (self.pa == 1), self.pb * (self.pb == 1)
        self.st = _strips(self.pa, self.pb)
        sid = np.searchsorted(self.st, np.arange(n), side="right") - 1
        self.starts = np.zeros(n + 1, bool)
        self.starts[self.st] = True
        self.starts[n] = True
        # the inner edges p < q, by q; the triangle beyond side j = (v_j, v_j+1)
        e = np.sort(np.stack([tri, np.roll(tri, -1, axis=1)], axis=2).reshape(-1, 2), axis=1)
        own, side = np.repeat(np.arange(n), 3), np.tile(np.arange(3), n)
        k = np.lexsort((own, e[:, 1], e[:, 0]))
        e, own, side = e[k], own[k], side[k]
        m = np.flatnonzero((e[1:] == e[:-1]).all(axis=1) & (own[1:] != own[:-1]))
        self.nbr = np.full((n, 3), -1, np.int64)
        self.nbr[own[m], side[m]] = own[m + 1]
        self.nbr[own[m + 1], side[m + 1]] = own[m]
        m = m[np.argsort(own[m + 1], kind="stable")]
        self.p, self.q, self.jp, self.jq = p, q, jp, jq = own[m], own[m + 1], side[m], side[m + 1]
        self.ptr = np.searchsorted(q, np.arange(n + 1))
        # facets
        V = u[tri]
        N = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
        L = np.linalg.norm(N, axis=1)
        self.N = N = N / np.maximum(L, 1e-300)[:, None]
        self.area = L / 2
        self.longest = np.max([np.linalg.norm(V[:, (j + 1) % 3] - V[:, j], axis=1) for j in range(3)], axis=0)
        self.eps = max(float(np.spacing(np.float32(np.abs(u).max()))), eps)     # (eps: the vertices' own error, if more)
        tilt = np.degrees(np.arctan2(2 * self.eps, np.maximum(2 * self.area / np.maximum(self.longest, 1e-300), 1e-300)))
        self.ok = tilt < 3                                  # (its normal means something)
        # edges
        length = np.maximum(np.linalg.norm(u[e[m, 0]] - u[e[m, 1]], axis=1), 1e-300)
        ang = self.ang = np.degrees(np.arccos(np.clip((N[p] * N[q]).sum(axis=1), -1, 1)))
        self.unsure = unsure = tilt[p] + tilt[q] > np.maximum(ang / 3, .02)
        self.in_strip = (q == p + 1) & (sid[p] == sid[q])
        self.angle = np.where(unsure, NA - 1, np.digitize(ang, ANGLES) - 1)
        r = np.abs(np.log2(np.maximum(self.area[p], 1e-300) / np.maximum(self.area[q], 1e-300)))
        self.tess = 6 * np.where(unsure, 5, np.digitize(ang, PAIR_ANGLES) - 1) + np.digitize(r, RATIOS) - 1
        depth = np.sin(np.radians(np.minimum(ang, 90))) * np.minimum(2 * self.area[p] / length, 2 * self.area[q] / length)
        self.crease = np.where((ang > 4) & ~unsure, 1 + 5 * np.digitize(ang, [7, 12, 20, 30, 60]) + np.digitize(depth, [1e-4, 1e-3, 1e-2, .1]), 0)
        A = np.full((n, 3), -1.0)
        A[p, jp] = ang
        A[q, jq] = ang
        U = np.zeros((n, 3), bool)
        U[p, jp] = unsure
        U[q, jq] = unsure
        # the triangles of a flat stretch: more than the two of a quadrilateral
        k = ~unsure & (ang < .01)
        _, c = connected_components(sp.coo_matrix((np.ones(k.sum()), (p[k], q[k])), shape=(n, n)), directed=False)
        self.flat = np.bincount(c)[c] > 2
        r = _next_ratio(p, q, jp, jq, ang, unsure, tri, self.nbr, u, A, U)
        c = np.where(r < 0, 8, np.digitize(r, [.3, .45, .55, .8, 1.25, 1.8, 2.2]))
        lo, hi = c.min(axis=1), c.max(axis=1)
        self.next = np.where((lo == 8) & (hi == 8), 0, 1 + 9 * lo + hi)
        k = self.st[np.diff(np.r_[self.st, n]) == 2]
        a = np.where(U, 0.0, np.where(A < 0, 180.0, A))
        if self.way == 0 and 2 * (np.stack([a[k, 0], a[k, 2], a[k + 1, 1], a[k + 1, 2]]) < 12).all(axis=0).sum() > GRID * n:
            self.way = 3
        # vertices: how many triangles, the first and the last
        t = np.repeat(np.arange(n), 3)
        self.count = np.bincount(tri.ravel(), minlength=len(u)).astype(float)
        self.first, self.last = np.full(len(u), n), np.full(len(u), -1)
        np.minimum.at(self.first, tri.ravel(), t)
        np.maximum.at(self.last, tri.ravel(), t)

    def edge_weights(self, w):
        return (np.where(self.in_strip, w[STRIP + self.angle], w[ANGLE + self.angle] + w[TESS + self.tess])
                + np.where(self.crease > 0, w[CREASE + self.crease], 0) + np.where(self.next > 0, w[NEXT + self.next], 0))

    def per_side(self, w, rest):
        """edge values w as a table by triangle and side"""
        out = np.full((self.n, 3), float(rest))
        out[self.p, self.jp] = w
        out[self.q, self.jq] = w
        return out


@_jit()
def _strips(pa, pb):
    """where each strip starts"""
    out = [0]
    odd = False
    turns = pa.max() == 2 or pb.max() == 2
    for i in range(len(pa) - 1):
        if (not odd and pa[i] == 1) or (odd and pb[i] == 1):
            odd = not odd
        elif turns and (pa[i] > 0 or pb[i] == 1 or (pb[i] == 2 and not odd)):
            odd = odd and pa[i] == 1            # (a fan about one vertex, or as from a seed)
        else:
            out.append(i + 1)
            odd = False
    return np.array(out)


@_jit()
def _next_ratio(p, q, jp, jq, ang, unsure, tri, nbr, u, A, U):
    """for each edge, on either side: its angle over that of the next edge parallel to it, across the flat diagonal

    Inside a face of even curvature the ratio is one; at the edge where a plane runs into a round tangent to it, a
    half: a chord's facet turns half its step from the surface's normal at its ends."""
    m = len(p)
    out = np.full((m, 2), -1.0)
    for k in range(m):
        if unsure[k] or ang[k] < .15 or ang[k] > 40:
            continue
        for sd in range(2):
            t = p[k] if sd == 0 else q[k]
            j = jp[k] if sd == 0 else jq[k]
            d = u[tri[t, (j + 1) % 3]] - u[tri[t, j]]
            d = d / (np.sqrt((d ** 2).sum()) + 1e-300)
            diag = -1
            longest = 0.0
            for i in (1, 2):
                x = (j + i) % 3
                if nbr[t, x] < 0 or (A[t, x] > .12 * ang[k] and not U[t, x]):
                    continue
                w = u[tri[t, (x + 1) % 3]] - u[tri[t, x]]
                L = np.sqrt((w ** 2).sum())
                if L > longest:
                    longest = L
                    diag = x
            if diag < 0:
                continue
            h = nbr[t, diag]
            best = .75
            r = -1
            for x in range(3):
                if nbr[h, x] == t:
                    continue
                w = u[tri[h, (x + 1) % 3]] - u[tri[h, x]]
                c = abs((w * d).sum()) / (np.sqrt((w ** 2).sum()) + 1e-300)
                if c > best:
                    best = c
                    r = x
            if r < 0 or nbr[h, r] < 0:
                continue
            a = 0.0 if U[h, r] else A[h, r]
            out[k, sd] = ang[k] / max(a, 1e-3)
    return out


# --- the exporter's walk ----------------------------------------------------------------------------

@_jit()
def _next_border(tri, nbr, t, j, s, e):
    """the border edge after side j of t around the run [s,e)"""
    w = tri[t, (j + 1) % 3]
    x = t
    k = (j + 1) % 3
    for _ in range(400):
        y = nbr[x, k]
        if y < s or y >= e:
            return x, k
        k = 0 if tri[y, 0] == w else 1 if tri[y, 1] == w else 2
        x = y
    return x, k


@_jit()
def _walk(way, s, e, tri, nbr, pa, pb, flat, ev):
    """the exporter's walk replayed over the run [s,e) as if it were a face; ev counts what the file does:

    0 the strip goes on as it must, 1 it does not; 2 it turns at the border as it must, 3 it does not;
    a seed as it must be: 4 the border triangle, start side on the border, 5 the other way round,
    6 with no free side, 7 with two, 8 from the triangle before it; 9 the right one, lying another way;
    10 another triangle; 11 on another loop; 12 inside, no border triangle left; 13 inside, too early.
    Returns the sum of the log of the free triangles at the inside seeds. A pole (the exporter leaves
    the triangles of no area out of the file, and the strip breaks there) and a border triangle passed
    over count once.
    The other ways: 1 a flat stretch is in an order of its own; 2 a strip may turn on either side, or
    end, and the seeds go round the border by a rule not known (13 what this exporter does at times)."""
    n = e - s
    if way == 3:
        return 0.0
    ct = -1
    cj = 0
    odd = 0
    left = 0
    free = 0.0
    poles = np.empty(16, np.int64)
    n_poles = 0
    skipped = np.empty(16, np.int64)
    n_skip = 0
    for t in range(s, e):
        for j in range(3):
            if nbr[t, j] < s or nbr[t, j] >= e:
                left += 1
                break
    # the seed's own border edge (both 2 and 0 on the border: the walk came by the first of them)
    for j in (2, 1, 0):
        if nbr[s, j] < s or nbr[s, j] >= e:
            ct = s
            cj = j
    if ct == s and (nbr[s, 2] < s or nbr[s, 2] >= e) and (nbr[s, 0] < s or nbr[s, 0] >= e):
        cj = 2
    for t in range(s, e - 1):
        now = t + 1
        for j in range(3):
            if nbr[t, j] < s or nbr[t, j] >= e:
                left -= 1
                break
        for i in range(n_skip):
            if skipped[i] == t:
                n_skip -= 1
                skipped[i] = skipped[n_skip]
                break
        h1 = nbr[t, 1]
        h2 = nbr[t, 2]
        free1 = h1 >= now and h1 < e
        free2 = h2 >= now and h2 < e
        miss = False
        a = -1
        b = -1
        # the other ways: the side to go over, as it must or, on way 2, turning; and whether it does
        over1 = way > 0 and free1 and (odd == 0 or not free2)
        over2 = way > 0 and free2 and not over1 and (odd == 1 or way == 2)
        goes = (over1 and pa[t] > 0) or (over2 and pb[t] > 0)
        if way == 2 and (over1 or over2):
            miss = over1 == (odd == 0)
            if goes:
                ev[0 if miss else 2] += 1
                odd = 1 if pa[t] == 1 else 0
                continue
            if miss:
                a = tri[t, 1 if odd == 0 else 2]
                b = tri[t, 2 if odd == 0 else 0]
            else:
                ev[13] += 1
        elif way == 1 and flat[t] and (over1 or over2) and not goes:
            ev[13] += 1
            odd = 0
            continue
        elif odd == 0 and free1:
            if pa[t]:
                ev[0] += 1
                odd = 1
                continue
            miss = True
            a = tri[t, 1]
            b = tri[t, 2]
        elif odd == 1 and free2:
            if pb[t]:
                ev[0] += 1
                odd = 0
                continue
            miss = True
            a = tri[t, 2]
            b = tri[t, 0]
        elif odd == 1 and free1 and (h2 < s or h2 >= e):
            if pa[t]:
                ev[2] += 1
                continue
            miss = True
            ev[3] += 1
        odd = 0
        if a >= 0:
            known = False
            for i in range(n_poles):
                known = known or poles[i] == a or poles[i] == b
            if not known:
                ev[1] += 1
                if n_poles < 15:
                    poles[n_poles] = a
                    poles[n_poles + 1] = b
                    n_poles += 2
        # a seed
        hb = -1
        for j in range(3):
            if nbr[now, j] < s or nbr[now, j] >= e:
                hb = j
        if left <= n_skip:
            if not miss:
                ev[12] += 1
            free += np.log(e - now)
            continue
        if way == 2 or (way == 1 and flat[now]):
            if not miss:
                ev[4 if hb >= 0 else 11] += 1
            if hb >= 0:
                ct = now
                cj = hb
            continue
        x = ct
        k = cj
        found = False
        if ct >= 0:
            for _ in range(3 * n + 3):          # (a loop through a vertex met twice may never come back to its start)
                x, k = _next_border(tri, nbr, x, k, s, e)
                if x >= now:
                    found = True
                    for i in range(n_skip):
                        found = found and skipped[i] != x
                    if found:
                        break
                if x == ct and k == cj:
                    break
        if not found:
            if not miss:
                ev[11 if hb >= 0 else 13] += 1
            ct = now if hb >= 0 else -1         # (that loop has none left: not to be gone round again)
            cj = hb
            continue
        n1 = nbr[x, (k + 1) % 3]
        n2 = nbr[x, (k + 2) % 3]
        f1 = n1 >= now and n1 < e
        want = x
        turn = 0
        jy = 0
        good = 4 if f1 else 6
        if n2 >= now and n2 < e:
            for j in range(3):
                if nbr[n2, j] == x:
                    jy = j
            z = nbr[n2, (jy + 2) % 3]           # (the fan at the edge's first vertex: does it go on past n2?)
            if (z >= now and z < e) or n1 < s or n1 >= e:
                turn = 2
                good = 7 if f1 else 5
            else:
                want = n2
                turn = -1
                good = 8
        right = now == want
        if not miss:
            ev[10 if not right else good if (turn < 0 and jy == 1) or turn == k else 9] += 1
        if right:
            ct = x
            cj = k
        else:
            if n_skip < 16:
                skipped[n_skip] = x
                n_skip += 1
            if hb >= 0:
                ct = now
                cj = hb
    if way == 1:                                # (one step in fifty out of place, or one in seven)
        v = ev[1] + ev[3] + ev[9] + ev[10]
        c = min(3 + 3.9 * v + .02 * ev[0], 3 + 1.9 * v + .16 * ev[0])
        if c < 7 * v:
            ev[13] += c / 2.5
            for i in (1, 3, 9, 10):
                ev[i] = 0
    return free


@_jit()
def _size(n):
    z = 0
    while n > 1 and z < 8:
        n //= 2
        z += 1
    return z


@_jit()
def _size6(n):
    return 0 if n <= 8 else 1 if n <= 20 else 2 if n <= 60 else 3 if n <= 200 else 4 if n <= 1000 else 5


@_jit()
def _seed(s, e, nbr, pa):
    c = 0
    mu = 1
    for j in range(3):
        g = nbr[s, j]
        c += mu * (0 if (g < s or g >= e) else 1 if g > s else 2)
        mu *= 3
    return c + (27 if s + 1 < e and pa[s] else 0)


@_jit()
def _find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


@_jit(parallel=True)
def _scan(C, KM, LM, VM, way, tri, nbr, pa, pb, flat, starts, p, q, ptr, we, w):
    """the score of every run in one piece between two of the cuts C, up to KM cuts and LM triangles on"""
    m = len(C) - 1
    R = np.full((m, KM + 1), -1e30, np.float32)
    for i in _range(m):
        s = C[i]
        top = min(i + KM, m)
        par = np.arange(max(min(C[top], s + LM), C[i + 1]) - s + 1)
        pieces = 0
        W = 0.0
        bad = 0
        for k in range(1, top - i + 1):
            a0 = C[i + k - 1]
            e = C[i + k]
            if (e - s > LM and k > 1) or e - s > len(par):
                break
            pieces += e - a0
            for x in range(ptr[a0], ptr[e]):
                if p[x] < s:
                    continue
                W += we[x]
                a = _find(par, p[x] - s)
                b = _find(par, q[x] - s)
                if a != b:
                    par[a] = b
                    pieces -= 1
            if pieces != 1:
                continue
            ev = np.zeros(14)
            free = _walk(way, s, e, tri, nbr, pa, pb, flat, ev)
            v = ev[1] + ev[3] + ev[9] + ev[10]
            if v > VM:
                bad += 1
                if bad > 12:
                    break
                continue
            bad = 0
            z = W + free * w[FREE] + w[ONE] + w[SIZE + _size(e - s)] + w[SEED + _seed(s, e, nbr, pa)]
            if not starts[s]:
                z += w[INSIDE]
            if not starts[e]:
                z += w[INSIDE + 1]
            for x in range(14):
                z += ev[x] * w[EVENT + x]
            if v > 0:
                z += w[BROKEN + _size6(e - s)] + min(v - 1, 10) * w[MORE + _size6(e - s)]
            R[i, k] = z
    return R


@_jit(parallel=True)
def _columns(S, E, way, tri, nbr, pa, pb, flat, starts, p, ptr, angle, in_strip, tess, crease, nxt):
    """a row of columns for each run"""
    m = len(S)
    F = np.zeros((m, N_COLS), np.float32)
    for b in _range(m):
        s = S[b]
        e = E[b]
        f = F[b]
        f[SEED + _seed(s, e, nbr, pa)] = 1
        f[INSIDE] = not starts[s]
        f[INSIDE + 1] = not starts[e]
        f[ONE] = 1
        f[SIZE + _size(e - s)] = 1
        ev = np.zeros(14)
        f[FREE] = _walk(way, s, e, tri, nbr, pa, pb, flat, ev)
        f[EVENT:EVENT + 14] = ev
        v = ev[1] + ev[3] + ev[9] + ev[10]
        if v > 0:
            f[BROKEN + _size6(e - s)] = 1
            f[MORE + _size6(e - s)] = min(v - 1, 10)
        for k in range(ptr[s], ptr[e]):
            if p[k] >= s:
                f[(STRIP if in_strip[k] else ANGLE) + angle[k]] += 1
                if crease[k] > 0:
                    f[CREASE + crease[k]] += 1
                if nxt[k] > 0:
                    f[NEXT + nxt[k]] += 1
                if not in_strip[k]:
                    f[TESS + tess[k]] += 1
    return F


@_jit(parallel=True)
def _pieces(S, E, p, q, ptr):
    """into how many pieces, edge to edge, each run falls"""
    out = np.empty(len(S), np.int64)
    for i in _range(len(S)):
        s = S[i]
        e = E[i]
        par = np.arange(e - s)
        c = e - s
        for k in range(ptr[s], ptr[e]):
            if p[k] < s:
                continue
            a = _find(par, p[k] - s)
            b = _find(par, q[k] - s)
            if a != b:
                par[a] = b
                c -= 1
        out[i] = c
    return out


# --- cuttings ---------------------------------------------------------------------------------------

@_jit()
def _table_margins(R):
    """forward and backward over a table of scores (start, how many cuts on): each run's probability"""
    m, K = R.shape
    al = np.full(m + 1, -1e300)
    be = np.full(m + 1, -1e300)
    al[0] = 0
    be[m] = 0
    for j in range(1, m + 1):
        a = -1e300
        for k in range(1, min(K - 1, j) + 1):
            if R[j - k, k] > -1e29:
                a = max(a, al[j - k] + R[j - k, k])
        if a > -1e299:
            t = 0.0
            for k in range(1, min(K - 1, j) + 1):
                if R[j - k, k] > -1e29:
                    t += np.exp(al[j - k] + R[j - k, k] - a)
            al[j] = a + np.log(t)
    for i in range(m - 1, -1, -1):
        a = -1e300
        for k in range(1, min(K - 1, m - i) + 1):
            if R[i, k] > -1e29:
                a = max(a, be[i + k] + R[i, k])
        if a > -1e299:
            t = 0.0
            for k in range(1, min(K - 1, m - i) + 1):
                if R[i, k] > -1e29:
                    t += np.exp(be[i + k] + R[i, k] - a)
            be[i] = a + np.log(t)
    M = np.zeros((m, K), np.float32)
    for i in range(m):
        for k in range(1, min(K - 1, m - i) + 1):
            if R[i, k] > -1e29:
                M[i, k] = np.exp(al[i] + R[i, k] + be[i + k] - al[m])
    return M


@_jit()
def _table_path(R):
    m, K = R.shape
    v = np.full(m + 1, -1e300)
    v[0] = 0
    back = np.ones(m + 1, np.int64)
    for j in range(1, m + 1):
        for k in range(1, min(K - 1, j) + 1):
            if R[j - k, k] > -1e29 and v[j - k] + R[j - k, k] > v[j]:
                v[j] = v[j - k] + R[j - k, k]
                back[j] = k
    out = [m]
    j = m
    while j > 0:
        j -= back[j]
        out.append(j)
    return np.array(out[::-1])


@_jit()
def list_margins(I, J, s, n):
    """the same over a list of runs I -> J (sorted by I), and log Z"""
    al = np.full(n + 1, -1e300)
    be = np.full(n + 1, -1e300)
    al[0] = 0.0
    be[n] = 0.0
    m = len(I)
    order = np.argsort(J, kind="mergesort")
    k = 0
    for j in range(1, n + 1):
        a = -1e300
        k0 = k
        while k < m and J[order[k]] == j:
            a = max(a, al[I[order[k]]] + s[order[k]])
            k += 1
        if a > -1e299:
            t = 0.0
            for x in range(k0, k):
                t += np.exp(al[I[order[x]]] + s[order[x]] - a)
            al[j] = a + np.log(t)
    k = m - 1
    for i in range(n - 1, -1, -1):
        a = -1e300
        k0 = k
        while k >= 0 and I[k] == i:
            a = max(a, be[J[k]] + s[k])
            k -= 1
        if a > -1e299:
            t = 0.0
            for x in range(k + 1, k0 + 1):
                t += np.exp(be[J[x]] + s[x] - a)
            be[i] = a + np.log(t)
    mg = np.empty(m)
    for x in range(m):
        mg[x] = np.exp(al[I[x]] + s[x] + be[J[x]] - al[n])
    return al[n], mg


@_jit()
def list_path(I, J, s, n):
    """the runs of the best cutting"""
    v = np.full(n + 1, -1e300)
    v[0] = 0.0
    back = np.full(n + 1, -1)
    order = np.argsort(J, kind="mergesort")
    for x in range(len(I)):
        k = order[x]
        c = v[I[k]] + s[k]
        if c > v[J[k]]:
            v[J[k]] = c
            back[J[k]] = k
    out = []
    j = n
    while j > 0:
        out.append(back[j])
        j = I[back[j]]
    return np.array(out[::-1])


@_jit()
def _edge_cutting(n, p, q, w, cost):
    """the cuts that keep the most edge weight inside the runs, each cut at its cost (a segment tree over the starts)"""
    size = 1
    while size < n + 1:
        size *= 2
    mx = np.full(2 * size, -1e18)
    lz = np.zeros(2 * size)
    F = np.zeros(n + 1)
    back = np.zeros(n + 1, np.int64)
    j = 0
    m = len(p)
    mx[size] = 0.0
    i = size // 2
    while i:
        mx[i] = max(mx[2 * i], mx[2 * i + 1]) + lz[i]
        i //= 2
    for e in range(1, n + 1):
        while j < m and q[j] == e - 1:
            ww = w[j]
            a = size
            b = size + p[j] + 1
            last = b
            j += 1
            while a < b:
                if a & 1:
                    mx[a] += ww
                    lz[a] += ww
                    a += 1
                if b & 1:
                    b -= 1
                    mx[b] += ww
                    lz[b] += ww
                a //= 2
                b //= 2
            i = size // 2
            while i:
                mx[i] = max(mx[2 * i], mx[2 * i + 1]) + lz[i]
                i //= 2
            i = (last - 1) // 2
            while i:
                mx[i] = max(mx[2 * i], mx[2 * i + 1]) + lz[i]
                i //= 2
        F[e] = mx[1]
        i = 1
        while i < size:
            i = 2 * i if mx[2 * i] >= mx[2 * i + 1] else 2 * i + 1
        back[e] = i - size
        if e < n:
            i = size + e
            s = 0.0
            k = i // 2
            while k:
                s += lz[k]
                k //= 2
            mx[i] = F[e] - cost[e] - s
            lz[i] = 0.0
            i //= 2
            while i:
                mx[i] = max(mx[2 * i], mx[2 * i + 1]) + lz[i]
                i //= 2
    out = []
    e = n
    while e > 0:
        e = back[e]
        out.append(e)
    return np.array(out[::-1])


def _loose(o, B):
    """the cuts B and every place no edge inside a run crosses"""
    run = np.zeros(o.n, int)
    run[B[1:]] = 1
    run = np.cumsum(run)
    m = run[o.p] == run[o.q]
    c = np.zeros(o.n + 1, int)
    np.add.at(c, o.p[m] + 1, 1)
    np.add.at(c, o.q[m] + 1, -1)
    return np.flatnonzero(np.cumsum(c)[:o.n] == 0)


@_jit(parallel=True)
def _tight(S, back, LM, is_cut, nbr, w, top, lmin):
    """for each cut S the few other ends (after it, or before it) where the run's outline, in edges and in how smooth
    they are, is at its least for its size - where the inside of a large face is complete"""
    n = len(nbr)
    R = np.full((len(S), top * 5), -1)
    G = np.zeros((len(S), top * 5))
    for i in _range(len(S)):
        a = S[i]
        X = 0.0
        pick = np.full(top, -1)
        lim = min(n - a, LM) if not back else min(a, LM)
        E = np.empty(lim + 1, np.int64)
        Q = np.empty(lim + 1)
        m = 0
        for k in range(lim):
            t = a + k if not back else a - 1 - k
            for j in range(3):
                h = nbr[t, j]
                inner = (h >= a and h < t) if not back else (h > t and h < a)
                X += -w[t, j] if inner else w[t, j]
            z = t + 1 if not back else t
            if is_cut[z]:
                E[m] = z
                Q[m] = X / np.sqrt(k + 1)
                m += 1
        # local minima, over a stretch that grows with the length
        val = np.full(top, 1e300)
        for k in range(m):
            L = abs(E[k] - a)
            if L < lmin:
                continue
            r = max(4, min(L // 25, 150))
            ok = True
            x = k - 1
            while x >= 0 and abs(E[k] - E[x]) <= r and ok:
                ok = Q[x] > Q[k]
                x -= 1
            x = k + 1
            while ok and x < m and abs(E[x] - E[k]) <= r:
                ok = Q[x] >= Q[k]
                x += 1
            if not ok:
                continue
            c = int(np.argmax(val))
            if Q[k] < val[c]:
                val[c] = Q[k]
                pick[c] = k
        for c in range(top):                    # the cuts next to them too
            if pick[c] >= 0:
                for d in range(5):
                    x = pick[c] + d - 2
                    if x >= 0 and x < m:
                        R[i, 5 * c + d] = E[x]
                        G[i, 5 * c + d] = Q[x]
    return R, G


def _long_runs(o, S, we, LM=150000, per=10):
    """runs of over 400 triangles between cuts of S, the tightest from either end; the few best for each other end"""
    w = o.per_side(1 + np.maximum(we, 0), 1)
    is_cut = np.zeros(o.n + 1, bool)
    is_cut[S] = True
    S = np.asarray(S, np.int64)
    out = []
    for back in (False, True):
        R, G = _tight(S, back, LM, is_cut, o.nbr, w, 2, 400)
        i, j = np.nonzero(R >= 0)
        a, b, g = S[i], R[i, j], G[i, j]
        k = np.lexsort((g, b))
        a, b = a[k], b[k]
        ok = np.arange(len(b)) - np.searchsorted(b, b) < per
        a, b = a[ok], b[ok]
        out.append(np.c_[a, b] if not back else np.c_[b, a])
    return np.unique(np.concatenate(out), axis=0)


# --- exact surfaces -----------------------------------------------------------------------------------
# kinds: 0 plane (normal, offset), 1 cylinder or cone (axis, a point, radius, slope), 2 sphere (centre, radius),
# 3 torus (axis, centre, major and minor radius); in coordinates centred on the vertices and scaled to one

CAP = 100                                       # a fit looks at so many vertices (it is judged on all of them)
TURNED = float(np.cos(np.radians(15.0)))        # a facet further than this from the surface's normal is not on it
SPAN = .06                                      # nor one whose centroid is so far off for its size: 40 degrees of a round
NEAR = 5e-3                                     # mm: how far a border vertex of a toleranced edge may be
DOF = np.array([3.0, 6.0, 4.0, 7.0])


# (small systems by hand: numpy's go through LAPACK, whose lock all the threads would wait for)

@_jit()
def _solve(A, b):
    """A x = b by elimination with pivots; A and b are spoiled, b comes back as x"""
    n = len(b)
    for i in range(n):
        p = i
        for r in range(i + 1, n):
            if abs(A[r, i]) > abs(A[p, i]):
                p = r
        if p != i:
            for c in range(i, n):
                t = A[i, c]
                A[i, c] = A[p, c]
                A[p, c] = t
            t = b[i]
            b[i] = b[p]
            b[p] = t
        d = A[i, i] if A[i, i] != 0 else 1e-300
        for r in range(i + 1, n):
            f = A[r, i] / d
            for c in range(i, n):
                A[r, c] -= f * A[i, c]
            b[r] -= f * b[i]
    for i in range(n - 1, -1, -1):
        t = b[i]
        for c in range(i + 1, n):
            t -= A[i, c] * b[c]
        b[i] = t / (A[i, i] if A[i, i] != 0 else 1e-300)
    return b


@_jit()
def _eigen3(M):
    """eigenvalues, smallest first, and eigenvectors (columns) of a symmetric 3x3 matrix, by Jacobi's rotations"""
    A = M.copy()
    U = np.eye(3)
    for _ in range(40):
        if A[0, 1] ** 2 + A[0, 2] ** 2 + A[1, 2] ** 2 <= 1e-40 * (A[0, 0] ** 2 + A[1, 1] ** 2 + A[2, 2] ** 2):
            break
        for i in range(3):
            p = 0 if i < 2 else 1
            q = 1 if i == 0 else 2
            if A[p, q] == 0:
                continue
            h = (A[q, q] - A[p, p]) / (2 * A[p, q])
            t = (1.0 if h >= 0 else -1.0) / (abs(h) + np.sqrt(h * h + 1))
            c = 1 / np.sqrt(t * t + 1)
            s = t * c
            for k in range(3):
                a = A[k, p]
                b = A[k, q]
                A[k, p] = c * a - s * b
                A[k, q] = s * a + c * b
            for k in range(3):
                a = A[p, k]
                b = A[q, k]
                A[p, k] = c * a - s * b
                A[q, k] = s * a + c * b
                a = U[k, p]
                b = U[k, q]
                U[k, p] = c * a - s * b
                U[k, q] = s * a + c * b
    w = np.array([A[0, 0], A[1, 1], A[2, 2]])
    k = np.argsort(w)
    return w[k], U[:, k]


@_jit()
def _distances(kind, x, P, r):
    n = len(P)
    if kind == 0:
        for i in range(n):
            r[i] = P[i, 0] * x[0] + P[i, 1] * x[1] + P[i, 2] * x[2] - x[3]
        return
    if kind == 2:
        for i in range(n):
            r[i] = np.sqrt((P[i, 0] - x[0]) ** 2 + (P[i, 1] - x[1]) ** 2 + (P[i, 2] - x[2]) ** 2) - x[3]
        return
    L = np.sqrt(x[0] ** 2 + x[1] ** 2 + x[2] ** 2) + 1e-300
    a0 = x[0] / L
    a1 = x[1] / L
    a2 = x[2] / L
    h = np.sqrt(1 + x[7] ** 2)
    for i in range(n):
        d0 = P[i, 0] - x[3]
        d1 = P[i, 1] - x[4]
        d2 = P[i, 2] - x[5]
        t = d0 * a0 + d1 * a1 + d2 * a2
        q = np.sqrt(max((d0 - t * a0) ** 2 + (d1 - t * a1) ** 2 + (d2 - t * a2) ** 2, 0.0))
        r[i] = (q - x[6] - x[7] * t) / h if kind == 1 else np.sqrt((q - x[6]) ** 2 + t * t) - x[7]


@_jit()
def _along_normal(kind, x, p, N):
    """N along the surface's normal at p"""
    if kind == 0:
        return x[0] * N[0] + x[1] * N[1] + x[2] * N[2]
    if kind == 2:
        a = p[0] - x[0]
        b = p[1] - x[1]
        c = p[2] - x[2]
        return (a * N[0] + b * N[1] + c * N[2]) / (np.sqrt(a * a + b * b + c * c) + 1e-300)
    L = np.sqrt(x[0] ** 2 + x[1] ** 2 + x[2] ** 2) + 1e-300
    a0 = x[0] / L
    a1 = x[1] / L
    a2 = x[2] / L
    d0 = p[0] - x[3]
    d1 = p[1] - x[4]
    d2 = p[2] - x[5]
    t = d0 * a0 + d1 * a1 + d2 * a2
    d0 -= t * a0
    d1 -= t * a1
    d2 -= t * a2
    q = np.sqrt(d0 * d0 + d1 * d1 + d2 * d2) + 1e-300
    out = (d0 * N[0] + d1 * N[1] + d2 * N[2]) / q
    up = a0 * N[0] + a1 * N[1] + a2 * N[2]
    if kind == 1:
        return (out - x[7] * up) / np.sqrt(1 + x[7] ** 2)
    return ((q - x[6]) * out + t * up) / (np.sqrt((q - x[6]) ** 2 + t * t) + 1e-300)


@_jit()
def _refine(kind, x, P, eps, robust, iters, free=8):
    """Levenberg-Marquardt; free: only the first so many of x move (7: a cylinder stays one)"""
    m = min(len(x), free)
    n = len(P)
    r = np.empty(n)
    r1 = np.empty(n)
    J = np.empty((n, m))
    w = np.ones(n)
    _distances(kind, x, P, r)
    lam = 1e-3
    if robust:
        s = max(1.5 * np.median(np.abs(r)), eps)
        w = 1 / (1 + (r / s) ** 2)
    f = (w * r * r).sum()
    for _ in range(iters):
        for j in range(m):
            h = 1e-7
            y = x.copy()
            y[j] += h
            _distances(kind, y, P, r1)
            for i in range(n):
                J[i, j] = (r1[i] - r[i]) / h
        A = np.zeros((m, m))
        g = np.zeros(m)
        for i in range(n):
            for j in range(m):
                q = w[i] * J[i, j]
                g[j] += q * r[i]
                for k in range(j + 1):
                    A[j, k] += q * J[i, k]
        for j in range(m):
            for k in range(j):
                A[k, j] = A[j, k]
        ok = False
        f1 = f
        for _try in range(7):
            B = A.copy()
            for j in range(m):
                B[j, j] += lam * (A[j, j] + 1e-6)
            y = x.copy()
            y[:m] -= _solve(B, g.copy())
            _distances(kind, y, P, r1)
            f1 = (w * r1 * r1).sum()
            if f1 < f:
                ok = True
                lam = max(lam * .2, 1e-9)
                break
            lam *= 6
        if not ok:
            break
        d = f - f1
        x = y
        r[:] = r1
        f = f1
        if kind != 2:
            x[:3] /= np.sqrt((x[:3] ** 2).sum()) + 1e-300
        if robust:
            s = max(1.5 * np.median(np.abs(r)), eps)
            w = 1 / (1 + (r / s) ** 2)
            f = (w * r * r).sum()
        elif d < 1e-6 * f or f < n * (.1 * eps) ** 2:
            break
    return x, r


@_jit()
def _plane(P, eps):
    """robust: one vertex off must not tilt it"""
    n = len(P)
    c = np.zeros(3)
    for i in range(n):
        c += P[i]
    c /= n
    X = P - c
    K = np.zeros((3, 3))
    for i in range(n):
        for j in range(3):
            for k in range(3):
                K[j, k] += X[i, j] * X[i, k]
    _, q = _eigen3(K)
    nn = q[:, 0].copy()
    r = X[:, 0] * nn[0] + X[:, 1] * nn[1] + X[:, 2] * nn[2]
    d = (nn * c).sum()
    for _ in range(8):
        s = max(1.5 * np.median(np.abs(r)), eps)
        w = 1 / (1 + (r / s) ** 2)
        cw = np.zeros(3)
        for i in range(n):
            cw += w[i] * P[i]
        cw /= w.sum()
        X = P - cw
        K = np.zeros((3, 3))
        for i in range(n):
            for j in range(3):
                for k in range(3):
                    K[j, k] += w[i] * X[i, j] * X[i, k]
        _, q = _eigen3(K)
        nn = q[:, 0].copy()
        r = X[:, 0] * nn[0] + X[:, 1] * nn[1] + X[:, 2] * nn[2]
        d = (nn * cw).sum()
    return nn, d


@_jit()
def _profile_circle(a, p, P, ridge, out):
    """the torus about the axis (a, p): the circle of its vertices' (radius, height)"""
    B = np.zeros((3, 3))
    d = np.zeros(3)
    v = np.empty(3)
    for i in range(len(P)):
        w = P[i] - p
        t = (w * a).sum()
        w = w - t * a
        rho = np.sqrt((w ** 2).sum())
        v[0] = rho
        v[1] = t
        v[2] = 1
        for j in range(3):
            d[j] += v[j] * (rho * rho + t * t)
            for k in range(3):
                B[j, k] += v[j] * v[k]
    for j in range(3):
        B[j, j] += ridge
    z = _solve(B, d)
    out[:3] = a
    out[6] = z[0] / 2
    out[7] = np.sqrt(max(z[2] + out[6] ** 2 + z[1] ** 2 / 4, 1e-12))
    out[3:6] = p + a * z[1] / 2


@_jit()
def _about_axis(kind, a, P, out):
    """a cylinder or cone, or a torus, about the direction a: centre and radii by linear least squares"""
    u = np.array([1.0, 0, 0]) if abs(a[0]) < .6 else np.array([0, 1.0, 0])
    e = np.cross(a, u)
    e /= np.sqrt((e ** 2).sum())
    g = np.cross(a, e)
    n = len(P)
    A = np.zeros((5, 5))
    b = np.zeros(5)
    q = np.empty(5)
    for i in range(n):
        x = (P[i] * e).sum()
        y = (P[i] * g).sum()
        t = (P[i] * a).sum()
        q[0] = x
        q[1] = y
        q[2] = 1
        q[3] = t
        q[4] = t * t if kind == 3 else 0.0
        for j in range(5):
            b[j] += q[j] * (x * x + y * y)
            for k in range(5):
                A[j, k] += q[j] * q[k]
    for j in range(5):
        A[j, j] += 1e-9
    z = _solve(A, b)
    cx = z[0] / 2
    cy = z[1] / 2
    r = np.sqrt(max(z[2] + cx * cx + cy * cy, 1e-12))
    c = cx * e + cy * g
    out[:3] = a
    out[3:6] = c
    if kind == 1:
        out[6] = r
        out[7] = z[3] / (2 * r)
        return
    _profile_circle(a, c, P, 1e-9, out)


@_jit()
def _revolution_axes(Q, N, W):
    """the two axes the facets' normals point at best: a.(q x n) + m.n = 0 for the axis (a, m = p x a)"""
    M = np.zeros((6, 6))
    h = np.empty(6)
    for i in range(len(Q)):
        q = Q[i]
        n = N[i]
        h[0] = q[1] * n[2] - q[2] * n[1]
        h[1] = q[2] * n[0] - q[0] * n[2]
        h[2] = q[0] * n[1] - q[1] * n[0]
        h[3:] = n
        for j in range(6):
            for k in range(6):
                M[j, k] += W[i] * h[j] * h[k]
    M /= W.sum() + 1e-300
    C = M[3:, 3:].copy()
    for j in range(3):
        C[j, j] += 1e-9
    X = np.empty((3, 3))                        # (m = -X a: the best moment for a direction)
    for k in range(3):
        X[:, k] = _solve(C.copy(), M[k, 3:].copy())
    S = np.empty((3, 3))
    for i in range(3):
        for j in range(3):
            S[i, j] = M[i, j] - (M[i, 3] * X[0, j] + M[i, 4] * X[1, j] + M[i, 5] * X[2, j])
    S = (S + S.T) / 2
    _, U = _eigen3(S)
    A = np.empty((2, 3))
    T = np.empty((2, 3))
    m = np.empty(3)
    for k in range(2):
        A[k] = U[:, k]
        for i in range(3):
            m[i] = -(X[i, 0] * A[k, 0] + X[i, 1] * A[k, 1] + X[i, 2] * A[k, 2])
        T[k] = np.cross(A[k], m)
    return A, T


@_jit()
def _judge(kind, x, A, inner, Q, N, ok, span, eps, near, K):
    """what the surface leaves out - K: 0 inner vertices off it, 1 border ones, 2 beyond near, 3 the largest distance,
    4 facets turned away or spanning too much, 5 what the vertices off it cost (1: a coordinate of their own),
    6 the centroids' mean distance, 7 +-1 the facets' side"""
    n = len(A)
    r = np.empty(n)
    _distances(kind, x, A, r)
    K[:] = 0.0
    L = np.log(1 + 1 / eps)
    for i in range(n):
        a = abs(r[i])
        K[3] = max(K[3], a)
        if a > 3 * eps:
            K[5] += min(1.0, np.log(1 + a / eps) / L)
            if inner[i]:
                K[0] += 1
            else:
                K[1] += 1
            if a > near:
                K[2] += 1
    m = len(Q)
    r = np.empty(m)
    _distances(kind, x, Q, r)
    d = np.empty(m)
    z = 0.0
    for i in range(m):
        K[6] += abs(r[i]) / m
        d[i] = _along_normal(kind, x, Q[i], N[i])
        z += d[i] if ok[i] else 0.0
    K[7] = 1.0 if z >= 0 else -1.0
    for i in range(m):
        if (ok[i] and d[i] * K[7] < TURNED) or abs(r[i]) > max(SPAN * span[i], 4 * eps):
            K[4] += 1


@_jit()
def _fit(V, inner, Q, N, ok, span, W, eps0, only, K, X, frame):
    """per kind (or just one) the best surface of the vertices V and the facets (centroid Q, normal N, longest side,
    area W): X in the coordinates (v - frame[:3]) / frame[3], K as _judge, K[kind, 8] = 1 where there is one"""
    n = len(V)
    K[:] = 0.0
    c = np.zeros(3)
    for i in range(n):
        c += V[i]
    c /= n
    A = V - c
    sc = np.sqrt((A ** 2).sum() / n) + 1e-300
    A = A / sc
    eps = eps0 / sc
    near = max(min(NEAR / sc, 4e-3), 4 * eps)
    frame[:3] = c
    frame[3] = sc
    P = A
    if n > CAP:
        P = np.empty((CAP, 3))
        for i in range(CAP):
            P[i] = A[(i * (n - 1)) // (CAP - 1)]
    Q1 = (Q - c) / sc
    span1 = span / sc
    k9 = np.empty(8)
    if only < 0 or only == 0:
        nn, d = _plane(P, eps)
        X[0, :3] = nn
        X[0, 3] = d
        _judge(0, X[0], A, inner, Q1, N, ok, span1, eps, near, k9)
        K[0, :8] = k9
        K[0, 8] = 1
        if k9[0] + k9[1] + k9[4] == 0 and only < 0:
            return
    if n < 5:
        return
    if only < 0 or only == 2:
        x = np.zeros(8)
        M = np.zeros((4, 4))
        b4 = np.zeros(4)
        q = np.ones(4)
        for i in range(len(P)):
            q[:3] = P[i]
            pp = (P[i] ** 2).sum()
            for j in range(4):
                b4[j] += q[j] * pp
                for k in range(4):
                    M[j, k] += q[j] * q[k]
        for j in range(4):
            M[j, j] += 1e-9
        z4 = _solve(M, b4)
        x4 = np.empty(4)
        x4[:3] = z4[:3] / 2
        x4[3] = np.sqrt(max(z4[3] + (x4[:3] ** 2).sum(), 1e-12))
        for it in (0, 1):
            x4, _ = _refine(2, x4, P, eps, it == 1, 12)
            x[:4] = x4
            _judge(2, x, A, inner, Q1, N, ok, span1, eps, near, k9)
            if it == 0 or k9[5] + k9[4] < K[2, 5] + K[2, 4]:
                K[2, :8] = k9
                K[2, 8] = 1
                X[2] = x
    if n <= 6:
        return
    # directions to try: the least spread of the normals, square to them, the next
    h = max(len(N) // 1500, 1)
    m = (len(N) + h - 1) // h
    Ns = N[::h]
    Ws = W[::h] * ok[::h]
    Qs = Q1[::h]
    sw = Ws.sum()
    if sw <= 0:
        return
    nm = np.zeros(3)
    C = np.zeros((3, 3))
    for i in range(m):
        nm += Ns[i] * Ws[i] / sw
    for i in range(m):
        d3 = Ns[i] - nm
        for j in range(3):
            for k in range(3):
                C[j, k] += d3[j] * d3[k] * Ws[i] / sw
    _, U = _eigen3(C)
    ax = np.zeros((3, 3))
    ax[0] = U[:, 0]
    z = np.cross(nm, U[:, 2])
    L = np.sqrt((z ** 2).sum())
    ax[1] = z / L if L > 1e-6 else U[:, 1]
    ax[2] = U[:, 1]
    for kind in (1, 3):
        if (only >= 0 and only != kind) or (kind == 3 and n <= 8):
            continue
        if kind == 3 and K[1, 8] == 1 and K[1, 0] + K[1, 1] + K[1, 4] == 0:
            return
        ns = 3 if kind == 1 else 5
        F = np.full(ns, 1e300)
        Y = np.zeros((ns, 8))
        RA = np.zeros((2, 3))
        RP = np.zeros((2, 3))
        if kind == 3:
            RA, RP = _revolution_axes(Qs, Ns, Ws)
        for k in range(ns):
            x = np.zeros(8)
            if k < 3:
                _about_axis(kind, ax[k], P, x)
            else:
                _profile_circle(RA[k - 3], RP[k - 3], P, 1e-10, x)
            x, r1 = _refine(kind, x, P, eps, False, 15)
            Y[k] = x
            F[k] = (r1 ** 2).sum()
            if F[k] < len(P) * eps * eps:
                break
        for k in np.argsort(F)[:2]:
            x = Y[k].copy()
            for it in (0, 1):
                x, _ = _refine(kind, x, P, eps, it == 1, 12)
                _judge(kind, x, A, inner, Q1, N, ok, span1, eps, near, k9)
                if K[kind, 8] == 0 or k9[5] + k9[4] < K[kind, 5] + K[kind, 4]:
                    K[kind, :8] = k9
                    K[kind, 8] = 1
                    X[kind] = x
            if K[kind, 0] + K[kind, 1] + K[kind, 4] == 0:
                break


@_jit()
def _shallow(V, inner, Q, N, ok, span, eps0, K, X, frame):
    """a cylinder or cone looked for again, from the directions the vertices lie along and with the patience a shallow arc
    takes: its normals hardly tell the axis (test9's walls: r 404 mm, 3 degrees, 833 vertices on it to the micron)"""
    n = len(V)
    A = (V - frame[:3]) / frame[3]
    eps = eps0 / frame[3]
    near = max(min(NEAR / frame[3], 4e-3), 4 * eps)
    P = A
    if n > CAP:
        P = np.empty((CAP, 3))
        for i in range(CAP):
            P[i] = A[(i * (n - 1)) // (CAP - 1)]
    M = np.zeros((3, 3))
    for i in range(len(P)):
        for j in range(3):
            for k in range(3):
                M[j, k] += P[i, j] * P[i, k]
    _, U = _eigen3(M)
    Q1 = (Q - frame[:3]) / frame[3]
    k9 = np.empty(8)
    for d in (2, 1):
        x = np.zeros(8)
        _about_axis(1, U[:, d].copy(), P, x)
        x, _ = _refine(1, x, P, eps, False, 100)
        _judge(1, x, A, inner, Q1, N, ok, span / frame[3], eps, near, k9)
        if K[1, 8] == 0 or k9[5] + k9[4] < K[1, 5] + K[1, 4]:
            K[1, :8] = k9
            K[1, 8] = 1
            X[1] = x


@_jit()
def _deep(V, inner, Q, N, ok, span, W, eps0, K, X, frame):
    """
    a cylinder, a cone or a torus looked for once more, from every direction there is to try and until it moves no more.
    A valley long and flat stops _refine after a few steps: a cylinder r 42 seen for 8 degrees with its 22 vertices on it
    to the micron, tori R 30 r 13, a cylinder r 9.2 with 603 vertices of 608 (test24, 26, 27), all taken for free-form.
    """
    n = len(V)
    A = (V - frame[:3]) / frame[3]
    eps = eps0 / frame[3]
    near = max(min(NEAR / frame[3], 4e-3), 4 * eps)
    P = A
    if n > CAP:
        P = np.empty((CAP, 3))
        for i in range(CAP):
            P[i] = A[(i * (n - 1)) // (CAP - 1)]
    Q1 = (Q - frame[:3]) / frame[3]
    M = np.zeros((3, 3))
    C = np.zeros((3, 3))
    nm = np.zeros(3)
    w = W * ok
    sw = w.sum()
    if sw <= 0:
        return
    for i in range(len(P)):
        for j in range(3):
            for k in range(3):
                M[j, k] += P[i, j] * P[i, k]
    for i in range(len(N)):
        nm += N[i] * w[i] / sw
    for i in range(len(N)):
        for j in range(3):
            for k in range(3):
                C[j, k] += (N[i, j] - nm[j]) * (N[i, k] - nm[k]) * w[i] / sw
    _, U1 = _eigen3(C)
    _, U2 = _eigen3(M)
    RA, RP = _revolution_axes(Q1, N, w)
    k9 = np.empty(8)
    for kind in (1, 3):
        if kind == 3 and (n <= 9 or K[1, 8] == 1 and K[1, 0] + K[1, 1] + K[1, 4] == 0):
            break
        for d in range(8 if kind == 3 else 6):
            x = np.zeros(8)
            if d < 6:
                _about_axis(kind, (U1[:, d] if d < 3 else U2[:, d - 3]).copy(), P, x)
            else:
                _profile_circle(RA[d - 6], RP[d - 6], P, 1e-10, x)
            f = 1e300
            for it in range(25):
                x, q = _refine(kind, x, P, eps, it % 4 == 3, 40)
                g = np.minimum(np.abs(q), 10 * eps).sum()
                if g <= .5 * eps * len(P) or (it > 4 and g > .999 * f and it % 4 != 3):
                    break
                f = min(f, g)
            _judge(kind, x, A, inner, Q1, N, ok, span / frame[3], eps, near, k9)
            if np.isfinite(k9).all() and (K[kind, 8] == 0 or k9[5] + k9[4] < K[kind, 5] + K[kind, 4]):
                K[kind, :8] = k9
                K[kind, 8] = 1
                X[kind] = x
            if K[kind, 0] + K[kind, 1] + K[kind, 4] == 0:
                break
            if kind == 1:
                # (as a cylinder: a shallow arc's cone wanders off, its slope for its radius)
                x[7] = 0.0
                f = 1e300
                for it in range(25):
                    x, q = _refine(1, x, P, eps, it % 4 == 3, 40, 7)
                    g = np.minimum(np.abs(q), 10 * eps).sum()
                    if g <= .5 * eps * len(P) or (it > 4 and g > .999 * f and it % 4 != 3):
                        break
                    f = min(f, g)
                _judge(1, x, A, inner, Q1, N, ok, span / frame[3], eps, near, k9)
                if np.isfinite(k9).all() and k9[5] + k9[4] <= K[1, 5] + K[1, 4] + 1:
                    K[1, :8] = k9
                    X[1] = x


@_jit()
def _best_kind(K):
    """the kind that says the most with the least; between equals the one the facets lie closest to"""
    J = np.full(4, 1e300)
    for k in range(4):
        if K[k, 8] == 1:
            J[k] = DOF[k] + K[k, 5] + K[k, 4]
    b = int(np.argmin(J))
    for k in range(4):
        if K[k, 8] == 1 and J[k] <= J[b] + 3 and K[k, 2] + K[k, 4] == 0 and K[k, 6] < K[b, 6] * .5:
            b = k
    return b


@_jit()
def _vertices(tri, s, e):
    """the vertices of the triangles [s,e), and how many of these each has"""
    v = np.sort(tri[s:e].copy().reshape(-1))
    m = 1
    for i in range(1, len(v)):
        m += v[i] != v[i - 1]
    ids = np.empty(m, np.int64)
    c = np.zeros(m)
    k = -1
    for i in range(len(v)):
        if i == 0 or v[i] != v[i - 1]:
            k += 1
            ids[k] = v[i]
        c[k] += 1
    return ids, c


@_jit()
def _centroids(tri, u, s, e):
    Q = np.empty((e - s, 3))
    for t in range(s, e):
        Q[t - s] = (u[tri[t, 0]] + u[tri[t, 1]] + u[tri[t, 2]]) / 3
    return Q


@_jit(parallel=True)
def _explain(S, E, tri, nbr, u, N, W, ok, span, first, last, count, eps0):
    """what the best surface explains of each run: 0 vertices, 1 inner ones, 2 triangles, 3 kind, 4-11 as _judge,
    12 its border's length, 13 the part with a triangle of the same surface beyond, 14 and 15 the same in edges,
    16 facets whose normal means something, 17 those not along one direction (an extrusion), 18 how flat it is,
    19 the coordinates saved: one a vertex on the surface, less the surface's own"""
    m = len(S)
    R = np.zeros((m, 20))
    for b in _range(m):
        s = S[b]
        e = E[b]
        f = R[b]
        ids, cnt = _vertices(tri, s, e)
        n = len(ids)
        V = np.empty((n, 3))
        inner = np.empty(n, np.bool_)
        share = np.empty(n)
        for i in range(n):
            V[i] = u[ids[i]]
            inner[i] = first[ids[i]] >= s and last[ids[i]] < e
            share[i] = cnt[i] / count[ids[i]]
        K = np.zeros((4, 9))
        X = np.zeros((4, 8))
        fr = np.zeros(4)
        _fit(V, inner, _centroids(tri, u, s, e), N[s:e], ok[s:e], span[s:e], W[s:e], eps0, -1, K, X, fr)
        k = _best_kind(K)
        x = X[k]
        sc = fr[3]
        f[0] = n
        f[1] = inner.sum()
        f[2] = e - s
        f[3] = k
        f[4:12] = K[k, :8]
        f[7] *= sc
        f[10] *= sc
        # the border: how much of it has a triangle of the same surface beyond
        shared = np.zeros(n, np.bool_)
        P = np.empty((3, 3))
        r = np.empty(3)
        q = np.empty(3)
        eps = eps0 / sc
        for t in range(s, e):
            for j in range(3):
                h = nbr[t, j]
                if h >= s and h < e:
                    continue
                va = tri[t, j]
                vb = tri[t, (j + 1) % 3]
                L = np.sqrt(((u[va] - u[vb]) ** 2).sum())
                f[12] += L
                f[14] += 1
                if h < 0:
                    continue
                for i in range(3):
                    for d in range(3):
                        P[i, d] = (u[tri[h, i], d] - fr[d]) / sc
                for d in range(3):
                    q[d] = (P[0, d] + P[1, d] + P[2, d]) / 3
                _distances(k, x, P, r)
                if np.abs(r).max() <= 3 * eps and (not ok[h] or _along_normal(k, x, q, N[h]) * K[k, 7] >= TURNED):
                    f[13] += L
                    f[15] += 1
                    shared[np.searchsorted(ids, va)] = True
                    shared[np.searchsorted(ids, vb)] = True
        # (a vertex on the border with more of the same surface counts for its share: a face cut in two saves nothing)
        rv = np.empty(n)
        _distances(k, x, (V - fr[:3]) / sc, rv)
        lg = np.log(1 + 1 / eps)
        z = -DOF[k] - f[8]
        for i in range(n):
            off = abs(rv[i])
            z += (share[i] if shared[i] else 1.0) * (1 - (min(1.0, np.log(1 + off / eps) / lg) if off > 3 * eps else 0.0))
        f[19] = z
        # an extrusion: every facet along one direction
        M = np.zeros((3, 3))
        sure = 0
        for t in range(s, e):
            if ok[t]:
                sure += 1
                for i in range(3):
                    for j in range(3):
                        M[i, j] += N[t, i] * N[t, j] * W[t]
        if sure >= 3:
            w, U = _eigen3(M)
            for t in range(s, e):
                if ok[t]:
                    f[16] += 1
                    f[17] += abs(N[t, 0] * U[0, 0] + N[t, 1] * U[1, 0] + N[t, 2] * U[2, 0]) > 4e-3
            f[18] = np.sqrt(max(w[1], 0) / max(w[2], 1e-300))
    return R


@_jit()
def _grow_one(s, step, n, tri, u, N, W, ok, span, eps0, out):
    """the runs from s on (step 1) or up to s (step -1) that lie on one surface: where they end"""
    c = 0
    goals = np.array([9, 16, 40])
    a = s
    e = s
    seen = 0
    last = 0
    for g in range(3):
        # the first triangles with so many vertices
        while True:
            more = max(1, (goals[g] - seen) // 2)
            if step > 0:
                e = min(e + more, n)
            else:
                a = max(a - more, 0)
            seen = len(np.unique(tri[a:e].copy().reshape(-1)))
            if seen >= goals[g] or (step > 0 and e >= n) or (step < 0 and a <= 0):
                break
        if e - a == last or seen < 7:
            continue
        last = e - a
        ids = np.unique(tri[a:e].copy().reshape(-1))
        V = np.empty((len(ids), 3))
        for i in range(len(ids)):
            V[i] = u[ids[i]]
        K = np.zeros((4, 9))
        X = np.zeros((4, 8))
        fr = np.zeros(4)
        _fit(V, np.zeros(len(ids), np.bool_), _centroids(tri, u, a, e), N[a:e], ok[a:e], span[a:e], W[a:e], eps0, -1, K, X, fr)
        hit = False
        for k in range(4):
            if K[k, 8] != 1 or K[k, 2] + K[k, 4] > 0 or K[k, 1] > .3 * len(ids) or len(ids) < DOF[k] + 2:
                continue
            hit = True
            x = X[k].copy()
            f2 = fr.copy()
            side = K[k, 7]
            a1 = a
            e1 = e
            P = np.empty((3, 3))
            r = np.empty(3)
            q = np.empty((1, 3))
            rq = np.empty(1)
            for rnd in range(4):
                sc = f2[3]
                near = max(min(NEAR / sc, 4e-3), 4 * eps0 / sc)
                before = e1 - a1
                while True:
                    t = e1 if step > 0 else a1 - 1
                    if t < 0 or t >= n:
                        break
                    for i in range(3):
                        for j in range(3):
                            P[i, j] = (u[tri[t, i], j] - f2[j]) / sc
                    for j in range(3):
                        q[0, j] = (P[0, j] + P[1, j] + P[2, j]) / 3
                    _distances(k, x, P, r)
                    if np.abs(r).max() > near or (ok[t] and _along_normal(k, x, q[0], N[t]) * side < TURNED):
                        break
                    _distances(k, x, q, rq)
                    if abs(rq[0]) > max(SPAN * span[t] / sc, 4 * eps0 / sc):
                        break
                    if step > 0:
                        e1 += 1
                    else:
                        a1 -= 1
                if (e1 - a1) < 1.3 * before or rnd == 3:
                    break
                # again on what it has grown to
                h = max((e1 - a1) // 400, 1)
                id2 = np.unique(tri[a1:e1:h].copy().reshape(-1))
                V2 = np.empty((len(id2), 3))
                for i in range(len(id2)):
                    V2[i] = u[id2[i]]
                K2 = np.zeros((4, 9))
                X2 = np.zeros((4, 8))
                fr2 = np.zeros(4)
                _fit(V2, np.zeros(len(id2), np.bool_), _centroids(tri, u, a1, e1)[::h].copy(), N[a1:e1:h].copy(), ok[a1:e1:h].copy(),
                     span[a1:e1:h].copy(), W[a1:e1:h].copy(), eps0, k, K2, X2, fr2)
                if K2[k, 8] != 1 or K2[k, 2] + K2[k, 4] > .05 * len(id2):
                    break
                x = X2[k].copy()
                f2 = fr2.copy()
                side = K2[k, 7]
            z = e1 if step > 0 else a1
            if c < len(out) and not (out[:c] == z).any():
                out[c] = z
                c += 1
        if hit and g > 0:
            break


@_jit(parallel=True)
def _grow(S, step, n, tri, u, N, W, ok, span, eps0):
    R = np.full((len(S), 8), -1)
    for i in _range(len(S)):
        _grow_one(S[i], step, n, tri, u, N, W, ok, span, eps0, R[i])
    return R


def _surface_runs(o, S):
    """runs on one surface, from each cut on and up to each cut"""
    S = np.asarray(S, np.int64)
    out = []
    for step, T in ((1, S[S < o.n]), (-1, S[S > 0])):
        R = _grow(T, step, o.n, o.tri, o.u, o.N, o.area, o.ok, o.longest, o.eps)
        i, j = np.nonzero(R >= 0)
        out.append(np.c_[T[i], R[i, j]] if step > 0 else np.c_[R[i, j], T[i]])
    return np.unique(np.concatenate(out), axis=0)


def explain(o, S, E):
    return _explain(np.asarray(S, np.int64), np.asarray(E, np.int64), o.tri, o.nbr, o.u, o.N, o.area, o.ok, o.longest, o.first, o.last, o.count, o.eps)


@_jit()
def _which(K, X, n, m, inside, across, sc):
    """the simplest kind that all n vertices are on; else the simplest within an edge's tolerance of all of them: most of
    them on it, or off it by a hundredth of what they are off a plane, or all by a thousandth (of 5,036 CAD faces' types,
    98% of the analytic ones by area; of the free-form ones 5% taken for one). -1 for none. m: its triangles, inside: its
    vertices off the border, across: its facets that don't run along the one direction"""
    for q in range(8):
        j = q % 4
        on = n - K[j, 0] - K[j, 1]
        # (a strip along one direction is no sphere; a torus whose tube is past its axis no CAD kernel takes)
        if K[j, 8] == 0 or n <= DOF[j] or (j > 1 and (n <= 6 or across == 0)) or (j == 3 and X[j, 6] <= 0):
            continue
        if q < 4:
            # (two rims are on a sphere, and on a torus, whatever goes through them: only a vertex inside proves one)
            if on == n and K[j, 4] == 0 and (j < 2 or inside > 0):
                return j
        else:
            far = K[j, 3] * sc
            if (far <= NEAR and K[j, 4] <= .05 * m
                    and ((on >= DOF[j] + 2 and on >= .6 * n) or (on >= .2 * n and far <= (1e-3 if j == 0 else .01 * K[0, 3] * sc))
                         or (n >= DOF[j] + 4 and (j == 1 or (j > 1 and inside > 0)) and far <= .001 * K[0, 3] * sc))):
                return j
    return -1


@_jit()
def _nearly(K, X, n, m, inside, sc):
    """after _deep, the simplest kind the face is all but on: every vertex, with some facets of more than 40 degrees; or
    seven in ten to the float, the others on an edge the CAD approximated; or all within a four-hundredth of what they are
    off a plane (of the faces nothing else explained in eight parts with their CAD, 24 analytic ones, 1,930 mm2, and 84
    of 3,858 free-form ones, 1% of their area, the largest a micron off its cylinder). -1 for none"""
    for j in range(1, 4):
        off = K[j, 0] + K[j, 1]
        if K[j, 8] == 0 or (j == 3 and X[j, 6] <= 0) or (j > 1 and inside == 0) or n < DOF[j] + 2:
            continue
        far = K[j, 3] * sc
        few = K[j, 4] <= .15 * m
        if ((off == 0 and K[j, 4] <= .25 * m) or (few and off <= .3 * n and n - off >= DOF[j] + 4 and far <= 2 * NEAR)
                or (few and n >= DOF[j] + 4 and far <= min(2 * NEAR, .0025 * K[0, 3] * sc))):
            return j
    return -1


@_jit(parallel=True)
def _face_surfaces(S, E, tri, u, N, W, ok, span, first, last, eps0):
    """each run's surface: 0 kind (-1 none it lies on), 1-8 its parameters in the file's coordinates - the plane's normal
    and distance, the sphere's centre and radius, else the axis, a point on it, the radius (at the point, or the
    major one) and the slope (or the minor one) - 9 its vertices, 10 those off it, 11-13 the one direction all its
    facets run along, 14 how many facets don't, 15 how flat it is"""
    m = len(S)
    R = np.zeros((m, 16))
    for b in _range(m):
        s = S[b]
        e = E[b]
        f = R[b]
        f[0] = -1
        ids, cnt = _vertices(tri, s, e)
        n = len(ids)
        V = np.empty((n, 3))
        inner = np.empty(n, np.bool_)
        for i in range(n):
            V[i] = u[ids[i]]
            inner[i] = first[ids[i]] >= s and last[ids[i]] < e
        K = np.zeros((4, 9))
        X = np.zeros((4, 8))
        fr = np.zeros(4)
        _fit(V, inner, _centroids(tri, u, s, e), N[s:e], ok[s:e], span[s:e], W[s:e], eps0, -1, K, X, fr)
        if n >= 8 and K[0, 3] * fr[3] > NEAR and (K[1, 8] == 0 or K[1, 0] + K[1, 1] + K[1, 4] > 0):
            _shallow(V, inner, _centroids(tri, u, s, e), N[s:e], ok[s:e], span[s:e], eps0, K, X, fr)
        sc = fr[3]
        M = np.zeros((3, 3))
        for t in range(s, e):
            if ok[t]:
                for i in range(3):
                    for j in range(3):
                        M[i, j] += N[t, i] * N[t, j] * W[t]
        w, U = _eigen3(M)
        f[11:14] = U[:, 0]
        for t in range(s, e):
            if ok[t]:
                f[14] += abs(N[t, 0] * U[0, 0] + N[t, 1] * U[1, 0] + N[t, 2] * U[2, 0]) > 4e-3
        f[15] = np.sqrt(max(w[1], 0) / max(w[2], 1e-300))
        f[9] = inner.sum()
        k = _which(K, X, n, e - s, f[9], f[14], sc)
        if k < 0 and n >= 8:
            _deep(V, inner, _centroids(tri, u, s, e), N[s:e], ok[s:e], span[s:e], W[s:e], eps0, K, X, fr)
            k = _which(K, X, n, e - s, f[9], f[14], sc)
            if k < 0:
                k = _nearly(K, X, n, e - s, f[9], sc)
        f[0] = k
        f[9] = n
        if k < 0:
            continue
        x = X[k]
        f[10] = K[k, 0] + K[k, 1]
        if k == 0:
            f[1:4] = x[:3]
            f[4] = x[3] * sc + (x[:3] * fr[:3]).sum()
        elif k == 2:
            f[1:4] = x[:3] * sc + fr[:3]
            f[4] = x[3] * sc
        else:
            f[1:4] = x[:3] / (np.sqrt((x[:3] ** 2).sum()) + 1e-300)
            f[4:7] = x[3:6] * sc + fr[:3]
            f[7] = x[6] * sc
            f[8] = x[7] if k == 1 else x[7] * sc
    return R


# (the next two are edge_model.py's. They stay here, by the functions they call: numba's cache on disk looks only at the
# file a function is in, and from there they went on running the old _fit after a change to it)

@_jit(parallel=True)
def _surfaces(P, T, tri, u, N, W, ok, span, Q, count, eps0):
    """the best surface of each set of triangles T[P[i]:P[i+1]]: 0 its vertices, 1 the inner ones,
    2 triangles, 3 kind, 4-11 as stl_order._judge, 12 vertices on it less the surface's own numbers, 13 area, 14 facets
    not along one direction, 15 how flat, 16 off its plane; and the surface itself, with the frame it is in"""
    m = len(P) - 1
    R, X_ = np.zeros((m, 17)), np.zeros((m, 12))
    for b in _range(m):
        ts = T[P[b]:P[b + 1]]
        f = R[b]
        ids, c = _vertices(tri[ts], 0, len(ts))
        n = len(ids)
        V, inner = np.empty((n, 3)), np.empty(n, np.bool_)
        for i in range(n):
            V[i] = u[ids[i]]
            inner[i] = c[i] == count[ids[i]]
        K, X, fr = np.zeros((4, 9)), np.zeros((4, 8)), np.zeros(4)
        _fit(V, inner, Q[ts], N[ts], ok[ts], span[ts], W[ts], eps0, -1, K, X, fr)
        k = _best_kind(K)
        f[0] = n
        f[1] = inner.sum()
        f[2] = len(ts)
        f[3] = k
        f[4:12] = K[k, :8]
        f[7] *= fr[3]
        f[10] *= fr[3]
        f[12] = n - DOF[k] - f[4] - f[5]
        f[13] = W[ts].sum()
        M, sure = np.zeros((3, 3)), 0
        for t in ts:
            if ok[t]:
                sure += 1
                for i in range(3):
                    for j in range(3):
                        M[i, j] += N[t, i] * N[t, j] * W[t]
        if sure >= 3:
            w, U = _eigen3(M)
            o = 0
            for t in ts:
                if ok[t]:
                    o += abs(N[t, 0] * U[0, 0] + N[t, 1] * U[1, 0] + N[t, 2] * U[2, 0]) > 4e-3
            f[14] = o / sure
            f[15] = np.sqrt(max(w[1], 0) / max(w[2], 1e-300))
        f[16] = K[0, 3] * fr[3] if K[0, 8] == 1 else np.nan
        X_[b, :8] = X[k]
        X_[b, 8:] = fr
    return R, X_


@_jit(parallel=True)
def _beside(E, lab, R, X, tri, u, N, Q, ok, span, eps):
    """per edge, the two regions beside it (the better explained first): what their surfaces are, how the triangle
    across lies on them"""
    m = len(E)
    C = np.full((m, 23), np.nan, np.float32)
    for i in _range(m):
        t, q = E[i, 0], E[i, 2]
        C[i, 0] = lab[t] == lab[q]
        S, P, r = np.zeros((2, 11)), np.empty((4, 3)), np.empty(4)
        for sd in range(2):
            g, o = (lab[t], q) if sd == 0 else (lab[q], t)
            f, x, s = R[g], X[g], S[sd]
            k = int(f[3])
            for d in range(3):
                for c in range(3):
                    P[c, d] = (u[tri[o, c], d] - x[8 + d]) / x[11]
                P[3, d] = (Q[o, d] - x[8 + d]) / x[11]
            _distances(k, x, P, r)
            off = max(abs(r[0]), max(abs(r[1]), abs(r[2]))) * x[11]
            s[0] = log2(f[2])
            s[1] = min(max(f[12], -9.0), 200.0)
            s[2] = f[4] + f[5]
            s[3] = f[8]
            s[4] = k
            s[5] = log2(max(f[7], 1e-300) / eps)
            s[6] = f[14]
            s[7] = f[1]
            s[8] = log2(max(off, 1e-300) / eps)
            s[9] = 1 - _along_normal(k, x, P[3], N[o]) * f[11] if ok[o] else 0.0
            s[10] = log2(max(off, 1e-300) / span[o])
        w = 0 if S[0, 1] >= S[1, 1] else 1
        for y in range(11):
            C[i, 1 + y] = S[w, y]
            C[i, 12 + y] = S[1 - w, y]
    return C


def surfaces(tris, lab, eps=0.0):
    """what each face of faces() lies on, a row per face: see _face_surfaces. eps: as for faces()"""
    if (np.diff(lab) < 0).any():                        # (faces in several runs: way 3)
        k = np.argsort(lab, kind="stable")
        tris, lab = tris[k], lab[k]
    o = Order(tris, eps)
    S = np.flatnonzero(np.r_[True, lab[1:] != lab[:-1]])
    return _face_surfaces(S, np.r_[S[1:], o.n], o.tri, o.u, o.N, o.area, o.ok, o.longest, o.first, o.last, o.eps)


# --- the model ----------------------------------------------------------------------------------------

def columns(o, S, E):
    """the runs' columns, by the order and the angles"""
    S, E = np.asarray(S, np.int64), np.asarray(E, np.int64)
    return sp.vstack([sp.csr_matrix(_columns(S[a:a + 20000], E[a:a + 20000], o.way, o.tri, o.nbr, o.pa, o.pb, o.flat, o.starts, o.p, o.ptr, o.angle,
                                             o.in_strip, o.tess, o.crease, o.next))
                      for a in range(0, max(len(S), 1), 20000)], format="csr")


def _one_hot(k, n):
    return sp.csr_matrix((np.ones(len(k)), (np.arange(len(k)), k)), shape=(len(k), n))


def surface_columns(R):
    """the runs' columns, by what a surface explains of them"""
    nv, k, off, far, turned = R[:, 0], R[:, 3].astype(int), R[:, 4] + R[:, 5], R[:, 6], R[:, 8]
    saved = np.maximum(R[:, 19], 0)
    flat, spare, share = k == 0, nv - DOF[k] - 1, off / nv
    # exact but for a few: a face with a scrap of another
    scrap = (nv - off >= DOF[k] + 4) & (nv - off >= .7 * nv)
    # 0 nothing to tell, 1 exact, 2 toleranced border, 3 border further off, 4 a few out, 5 half, 6 not that surface
    fit = np.select([spare <= 0, off + turned == 0, (far + turned == 0) & (share < .5), (R[:, 4] + turned == 0) & (share < .5),
                     far + turned <= .05 * nv, share < .5], [0, 1, 2, 3, 4, 5], 6)
    size = np.digitize(spare, [3, 6, 11, 26, 81])
    on = R[:, 13] / np.maximum(R[:, 12], 1e-300)
    beyond = np.where(on <= 0, 0, np.digitize(on, [.1, .3, .6]) + 1)
    out = R[:, 17] / np.maximum(R[:, 16], 1)
    along = np.where(R[:, 16] < 3, 4, np.where(R[:, 17] == 0, 0, np.where(out <= .05, 1, np.where(out <= .3, 2, 3))))
    edges = np.minimum(R[:, 15], 20) * (saved > 1.5) / 5
    a, b = saved * flat, saved * ~flat
    lin = np.c_[np.minimum(a, 100) / 10, np.minimum(b, 100) / 10, np.minimum(a, 1), np.minimum(b, 1), np.minimum(a, 3) / 2, np.minimum(b, 3) / 2,
                np.minimum(a, 8) / 4, np.minimum(b, 8) / 4, edges * flat, edges * ~flat,
                scrap * (far > 0), scrap * (turned > 0), scrap * np.minimum(far, 5) / 2,
                np.where((R[:, 17] == 0) & (fit >= 4), np.minimum(R[:, 16], 30), 0) / 10, np.where((out > 0) & (out <= .05) & (fit >= 4), 1, 0)]
    return sp.hstack([_one_hot(np.where(fit == 0, 0, 1 + 6 * (fit - 1) + size), 37), _one_hot(7 * k + fit, 28),
                      _one_hot(np.where(fit == 0, 0, 1 + 5 * (2 * np.minimum(fit - 1, 2) + (k > 0)) + beyond), 31),
                      _one_hot(np.where(fit < 4, 0, 1 + 6 * along + size), 31), sp.csr_matrix(lin)]).tocsr()


def first_cuts(o, hints):
    """where a face may start: at the strips, a triangle before them (its first one goes on with the strip of the face
    before), and inside them at a crease or where the angles tell a jump in curvature"""
    k = ((o.ang > 12) & ~o.unsure) | np.isin(o.next, hints)
    return np.unique(np.r_[0, o.st, o.st[1:] - 1, o.q[o.in_strip & k], o.n])


def candidates(o, w, hints, true=None, surfaces=True):
    """the runs worth a closer look, (start, end), by the order and the angles alone (weights w) and by where surfaces
    end; true: the true cuts, for the training"""
    we = o.edge_weights(w).astype(float)
    out = []

    def look(C, KM, LM, VM):
        KM = min(KM, max(60, int(4e8 / len(C))))        # (the table: 1.6 GB at most)
        R = _scan(np.asarray(C, np.int64), KM, LM, VM, o.way, o.tri, o.nbr, o.pa, o.pb, o.flat, o.starts, o.p, o.q, o.ptr, we, w)
        M = _table_margins(R)
        i, k = np.nonzero(M > 1e-6)
        out.append(np.c_[C[i], C[i + k]])
        return C[_table_path(R)], M.sum(axis=1)

    C = first_cuts(o, hints)
    if true is not None:
        C = np.union1d(C, true)
    best, likely = look(C, 200, 1200, 3)
    cuts = C[:-1][likely > 1e-4]
    S = best
    # the faces of thousands of strips: coarser and coarser cuttings by the edges alone
    for lam in (0, 6, 15, 35, 80, 200):
        cost = np.full(o.n + 1, lam + 8.0)
        cost[o.st] = lam + 4.0
        B = np.r_[_loose(o, _edge_cutting(o.n, o.p, o.q, we, cost)), o.n]
        S = np.union1d(S, B)
        for g in (1, 2, 3):
            out.append(np.c_[B[:-g], B[g:]])
    out.append(_long_runs(o, best, we))
    # and again and again on the cuts found
    for _ in range(10 if true is None else 6):
        if true is not None:
            S = np.union1d(S, true)
        # (the squares of a grid hold together only when all of them are there)
        S1, _likely = look(S, 60 if o.way < 3 else 600, 10 ** 6, 10 ** 9)
        if len(S1) == len(S):
            break
        S = S1
    if true is not None:
        cuts = np.union1d(cuts, true)
        out.append(np.c_[true, np.r_[true[1:], o.n]])
    if surfaces:
        Q = _surface_runs(o, np.r_[cuts, o.n])
        out.append(Q)
        look(np.union1d(np.r_[cuts, o.n], Q), 1500, 2500, 3)
    return np.unique(np.concatenate(out), axis=0)


class Lattice:
    """runs between cuts C (starts C[I], ends C[J], by I then J) and their columns X"""

    def __init__(self, o, runs, w, least, true=None):
        ok = _pieces(runs[:, 0].copy(), runs[:, 1].copy(), o.p, o.q, o.ptr) == 1
        key = None
        if true is not None:
            key = true * (o.n + 1) + np.r_[true[1:], o.n]
            ok |= np.isin(runs[:, 0] * (o.n + 1) + runs[:, 1], key)
        runs = runs[ok]
        self.o, self.C = o, np.unique(runs)
        self.n = len(self.C) - 1
        self.I, self.J = np.searchsorted(self.C, runs[:, 0]), np.searchsorted(self.C, runs[:, 1])
        self.X = columns(o, runs[:, 0], runs[:, 1])
        self.true = None if true is None else np.searchsorted(runs[:, 0] * (o.n + 1) + runs[:, 1], key)
        self.keep(w, least)

    def keep(self, w, least):
        """only the runs of some likelihood"""
        s = self.X @ w
        _, g = list_margins(self.I, self.J, s, self.n)
        k = g > least
        k[list_path(self.I, self.J, s, self.n)] = True
        if self.true is not None:
            k[self.true] = True
            self.true = (np.cumsum(k) - 1)[self.true]
        self.I, self.J, self.X = self.I[k], self.J[k], self.X[k]

    def add_surfaces(self):
        R = explain(self.o, self.C[self.I], self.C[self.J])
        self.saved = np.maximum(R[:, 19], 0)
        self.X = sp.hstack([self.X, surface_columns(R)]).tocsr()

    def cuts(self, w, more=0.0):
        """the starts of the runs most likely right (rather than of the most likely cutting: more faces whole); more: for
        each coordinate its surface saves a run, on top of the weights"""
        _, g = list_margins(self.I, self.J, self.X @ w + more * self.saved, self.n)
        return self.C[self.I[list_path(self.I, self.J, g + .1 * np.log(g + 1e-30), self.n)]]


_MODEL = None


def model():
    """the weights by the order and the angles alone, those with the surfaces, the classes of first_cuts"""
    global _MODEL
    if _MODEL is None:
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "stl_order.json"), encoding="utf-8") as fh:
            d = json.load(fh)
        _MODEL = np.array(d["scan"]), np.array(d["full"]), np.array(d["hints"])
    return _MODEL


def _joined(o, B):
    """the runs that go on on the surface of the one before are one face with it: where the walk says less, a cut inside a
    face costs next to nothing"""
    out = [0]
    for b, e in zip(B[1:], np.r_[B[2:], o.n]):
        s = np.array([out[-1]])
        r = explain(o, s, np.array([e]))[0]
        if r[0] < DOF[int(r[3])] + 4 or r[6] + r[8] > 0 or _pieces(s, np.array([e]), o.p, o.q, o.ptr)[0] > 1:
            out.append(b)
    return np.array(out)


def _round_whole(o, B, w, least=-2.2):
    """a cut between two runs on one round surface goes where one face scores nearly as well as two (weights w): the
    vertices of a rim the CAD approximated are off it, and half a bore was a face for a tenth of a point (test24, 339
    mm2). Of the pairs like that in ten parts with their CAD seven cuts of the eight above `least` were wrong, and none of
    the hundred below but one"""
    B = np.r_[B, o.n]
    while len(B) > 2:
        S, E, m = B[:-2], B[2:], B[1:-1]
        i = np.flatnonzero((E - S < 3000) & (_pieces(S.copy(), E.copy(), o.p, o.q, o.ptr) == 1))
        if not len(i):
            break
        R, R1, R2 = (explain(o, x[i], y[i]) for x, y in ((S, E), (S, m), (m, E)))
        k = (R[:, 3] > 0) & (R[:, 4] + R[:, 5] <= .75 * R[:, 0]) & (R[:, 6] + R[:, 8] == 0) & (np.minimum(R1[:, 0], R2[:, 0]) >= 6)
        i, R, R1, R2 = i[k], R[k], R1[k], R2[k]
        if not len(i):
            break
        one, a, b = (sp.hstack([columns(o, x[i], y[i]), surface_columns(q)]).tocsr() @ w for x, y, q in ((S, E, R), (S, m, R1), (m, E, R2)))
        gain = one - a - b
        j = int(np.argmax(gain))
        if gain[j] <= least:
            break
        B = np.delete(B, i[j] + 1)
    return B[:-1]


def _gathered(o, B, we, small=60):
    """the triangles in an order where each small run comes next to the one it goes on into: runs joined two by two, the
    smoothest border first (edges we), one of the two small; those that never meet a small one stay as they were"""
    m = len(B)
    own = np.searchsorted(B, np.arange(o.n), side="right") - 1
    a, b = own[o.p], own[o.q]
    k = a != b
    lo, hi = np.minimum(a, b)[k], np.maximum(a, b)[k]
    W = [dict() for _ in range(m)]
    for x, y, v in zip(lo.tolist(), hi.tolist(), we[k].tolist()):
        W[x][y] = W[y][x] = W[x].get(y, 0.0) + v
    size = np.diff(np.r_[B, o.n]).tolist()
    leaves = [[i] for i in range(m)]
    heap = [(-v, x, y, 0) for x in range(m) for y, v in W[x].items() if x < y and v > 0]
    heapq.heapify(heap)
    while heap:
        v, x, y, _ = heapq.heappop(heap)
        if W[x] is None or W[y] is None or W[x].get(y) != -v or min(size[x], size[y]) > small:
            continue
        if size[x] < size[y]:
            x, y = y, x
        # (its place in the file: before or after)
        leaves[x] = leaves[y] + leaves[x] if leaves[y][0] < leaves[x][0] else leaves[x] + leaves[y]
        size[x] += size[y]
        for z, u in W[y].items():
            del W[z][y]
            if z != x:
                W[x][z] = W[z][x] = W[x].get(z, 0.0) + u
                if W[x][z] > 0:
                    heapq.heappush(heap, (-W[x][z], min(x, z), max(x, z), 0))
        W[y], leaves[y] = None, []
    E = np.r_[B[1:], o.n]
    order = [i for l in leaves for i in l]
    return np.concatenate([np.arange(B[i], E[i]) for i in order]), np.r_[0, np.cumsum((E - B)[order])]


def _cut_at_folds(o, lab):
    """no face goes round a sharp edge: a flat wall and the band beside it, meeting along one side of a triangle, were
    one to the score (test23, and the sheet over both stood 0.18 mm off)"""
    k = (lab[o.p] == lab[o.q]) & (o.unsure | (o.ang < FOLD))
    return connected_components(sp.coo_matrix((np.ones(k.sum()), (o.p[k], o.q[k])), shape=(o.n, o.n)), directed=False)[1]


def _sawn_joined(o, lab):
    """faces as one where the smooth border between them is a saw's edge, up and down the squares of the grid: no CAD edge
    is (test23: 55-69 degrees from a side to the next, 5.5 at most along the others)"""
    a, b = lab[o.p], lab[o.q]
    k = np.flatnonzero(a != b)
    key = np.minimum(a, b)[k] * (int(lab.max()) + 1) + np.maximum(a, b)[k]
    order = np.argsort(key, kind="stable")
    par = np.arange(int(lab.max()) + 1)
    for e in np.split(k[order], np.flatnonzero(np.diff(key[order])) + 1):
        if len(e) < SAW_SIDES or np.median(o.ang[e]) > SAW_SMOOTH:
            continue
        at = {}
        for x, y in zip(o.tri[o.p[e], o.jp[e]].tolist(), o.tri[o.p[e], (o.jp[e] + 1) % 3].tolist()):
            at.setdefault(x, []).append(y)
            at.setdefault(y, []).append(x)
        v = np.array([(c[0], x, c[1]) for x, c in at.items() if len(c) == 2]).reshape(-1, 3)
        if len(v) < SAW_SIDES - 1:
            continue
        d, g = o.u[v[:, 1]] - o.u[v[:, 0]], o.u[v[:, 2]] - o.u[v[:, 1]]
        turn = np.degrees(np.arctan2(np.linalg.norm(np.cross(d, g), axis=1), (d * g).sum(axis=1)))
        if np.median(turn) > SAW:
            par[_find(par, int(lab[o.p[e[0]]]))] = _find(par, int(lab[o.q[e[0]]]))
    return np.unique(np.array([_find(par, i) for i in range(len(par))])[lab], return_inverse=True)[1].ravel()


def _put_together(tris, eps, B, scan, full, more, window=150):
    """a face number per triangle, from the runs B: this exporter writes some triangles of a face away from the rest, so
    the runs, in an order where such pieces are beside their face, are chosen again among the unions of them"""
    perm = np.arange(len(tris))
    for _ in range(6):
        o = Order(tris[perm], eps)
        o.way = 3
        k, C = _gathered(o, B, o.edge_weights(scan))
        perm, was = perm[k], len(B)
        o = Order(tris[perm], eps)
        o.way = 3
        i, j = np.triu_indices(len(C), 1)
        k = j - i <= window
        L = Lattice(o, np.c_[C[i[k]], C[j[k]]], scan, 0.0)
        L.add_surfaces()
        B = L.cuts(full, more)
        if len(B) >= was:
            break
    lab = np.zeros(len(tris), int)
    lab[B[1:]] = 1
    out = np.empty(len(tris), int)
    out[perm] = np.cumsum(lab)
    o = Order(tris, eps)
    return _sawn_joined(o, _cut_at_folds(o, out))


def faces(tris, weights=None, eps=0.0):
    """the CAD face of each triangle of the file, None when it is not in the exporter's order (or there is no numba).
    eps: how far off its surface a vertex is, where the file has more than float32's step (noise, rounded coordinates)"""
    return faces_and_way(tris, weights, eps)[0]


def faces_and_way(tris, weights=None, eps=0.0):
    """faces(), and which exporter's walk it was read in (Order.way)"""
    if nb is None or tris is None or len(tris) < 4:
        return None, None
    o = Order(tris, eps)
    strips = int(((o.pa | o.pb) > 0).sum())
    if strips < MIN_STRIPS * o.n or strips < MIN_TURNED * int((o.nbr[1:] == np.arange(o.n - 1)[:, None]).any(axis=1).sum()):
        return None, None
    spare_cores()
    scan, full, hints = weights or model()
    while True:
        if o.way:
            # (the walk says less there: sharp edges and surfaces more, and a face costs less. Of the 2,746 faces of five
            # parts with their CAD, written again in these orders, 92% and 73% come out whole, 86% and 67% without)
            scan, full = scan.copy(), full.copy()
            for w in (scan, full):
                w[[CREASE + 21 + 5 * i + j for i in (0, 1) for j in (2, 3, 4)]] -= 6
                w[ONE] += 1
                if o.way == 3:
                    w[SEED:INSIDE + 2] = 0
        least = 1e-9 if o.way == 0 else 1e-30       # (nor is a run dropped before its surface has spoken)
        L = Lattice(o, candidates(o, scan, hints), scan, least)
        if o.way == 0:
            L.keep(scan, 1e-6)
        L.add_surfaces()
        B = L.cuts(full, .4 if o.way else 0.0)
        ev = columns(o, B, np.r_[B[1:], o.n])[:, EVENT:EVENT + 14].sum(axis=0)
        if ev[0, 1] + ev[0, 3] + ev[0, 9] + ev[0, 10] <= MAX_BROKEN * o.n and ev[0, 13] <= MAX_LOOSE * o.n:
            if o.way == 3:
                return _put_together(tris, eps, B, scan, full, .4), o.way
            B = _joined(o, B) if o.way else _round_whole(o, B, full)
            lab = np.zeros(o.n, int)
            lab[B[1:]] = 1
            return np.cumsum(lab), o.way
        if o.way:
            return None, None
        o.way = 1
