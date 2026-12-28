"""
edge_model.py - the CAD's faces read from a mesh whose file doesn't tell them.

stl_order.py reads the faces from the order of the triangles; contours.extract() finds them with rules written by hand.
This learns, from parts with their CAD beside them, what a border between two CAD faces looks like in a mesh:
  1 each edge gets columns that don't depend on the part's size: the angle, the next parallel edges on both sides (their
    angles, widths, how alike the triangles are), the edges it goes on with at both ends, whether the two sides' grids
    go on across it, the line it belongs to and where that ends; and what extract()'s faces beside it say;
  2 a forest of trees says how likely the edge is a border; a second one says it again knowing the first's answers
    around, at which level the two sides join and what surfaces the regions beside it lie on;
  3 the triangles are joined into regions, the pair with the lowest mean answer along its border first, while that is
    very low; then a third forest looks at two regions at a time (their border, their surfaces, the surface of both as
    one) and says whether they are one face: each joins its best, till none is.
The forests are in edge_model.npz.

Where the file's order does tell the faces but not all of them (stl_order's ways 1 to 3), it reads them again from those,
trusting their borders by TRUST.

  import edge_model
  lab = edge_model.faces(tris, lab0)      # tris (n, 3, 3), lab0 the faces of contours.extract(): a number per triangle

Needs numba (compiled once, the first time it runs).
"""
import os
import heapq
from math import acos, atan2, degrees, log2, sqrt

import numpy as np

import stl_order as SO
from stl_order import _jit, _range, nb

START, LEAST, SURE = .05, .8, .9    # joined by the mean answer up to here; by pairs from here on; not only with its best
TRUST = {1: 8., 2: 3., 3: 3.}       # by stl_order's way. Of the 4,074 faces of six parts with their CAD, written again in
                                    # ways 1 and 2, whole by the order alone 3,823 and 3,241, with this 3,839 and 3,376
LEVELS = (.01, .08, .3)             # the regions the second forest looks at: joined up to these mean answers
SHARP = 20.                         # (degrees: a line of edges ends where one this sharp goes by)
CAP = 1500                          # (triangles of a region looked at for the surface of two as one)
NG, NS, NV, NW, NC = 13, 22, 16, 7, 28      # columns: the edge's own, a side's, an end's, a line's means, the grids'


# --- the mesh ----------------------------------------------------------------------------------------

class Tris:
    """the triangles, their neighbours, the edges between two of them"""

    def __init__(self, tris, eps=0.0):
        v = np.asarray(tris, np.float32)
        u, inv = np.unique(v.reshape(-1, 3) + np.float32(0), axis=0, return_inverse=True)
        self.u = u = u.astype(float)
        self.tri = tri = inv.reshape(-1, 3).astype(np.int64)
        self.n = n = len(tri)
        V = u[tri]
        N = np.cross(V[:, 1] - V[:, 0], V[:, 2] - V[:, 0])
        L = np.linalg.norm(N, axis=1)
        self.area, self.N = L / 2, N / np.maximum(L, 1e-300)[:, None]
        self.Q = V.mean(axis=1)
        e = np.sort(np.stack([tri, np.roll(tri, -1, axis=1)], axis=2).reshape(-1, 2), axis=1)
        own, side = np.repeat(np.arange(n), 3), np.tile(np.arange(3), n)
        k = np.lexsort((own, e[:, 1], e[:, 0]))
        e, own, side = e[k], own[k], side[k]
        new = np.r_[True, (e[1:] != e[:-1]).any(axis=1)]
        first = np.flatnonzero(new)[np.bincount(np.cumsum(new) - 1) == 2]
        first = first[own[first] != own[first + 1]]
        self.E = E = np.stack([own[first], side[first], own[first + 1], side[first + 1]], axis=1)
        self.m = m = len(E)
        self.nbr, self.eid = np.full((n, 3), -1, np.int64), np.full((n, 3), -1, np.int64)
        self.nbr[E[:, 0], E[:, 1]], self.nbr[E[:, 2], E[:, 3]] = E[:, 2], E[:, 0]
        self.eid[E[:, 0], E[:, 1]] = self.eid[E[:, 2], E[:, 3]] = np.arange(m)
        self.eps = max(float(np.spacing(np.float32(np.abs(u).max()))), eps)
        self.size = float(np.linalg.norm(u.max(axis=0) - u.min(axis=0)))
        self.count = np.bincount(tri.ravel(), minlength=len(u)).astype(np.int64)
        self.span = np.max([np.linalg.norm(V[:, (j + 1) % 3] - V[:, j], axis=1) for j in range(3)], axis=0)
        # (whether a facet's normal means something)
        self.ok = np.degrees(np.arctan2(2 * self.eps, np.maximum(2 * self.area / np.maximum(self.span, 1e-300), 1e-300))) < 3
        self.ang, self.sgn, self.len, self.dir, self.noise, self.high = _edges(u, tri, self.N, self.area, E, self.eps)


@_jit()
def _edges(u, tri, N, area, E, eps):
    """per edge: angle, +1 convex -1 concave, length, direction, what the vertices' error makes of the angle, the two
    triangles' heights on it"""
    m = len(E)
    ang, sgn, ln, D, noise, H = np.zeros(m), np.zeros(m), np.zeros(m), np.zeros((m, 3)), np.zeros(m), np.zeros((m, 2))
    for i in range(m):
        t, j, q, k = E[i]
        a, b = tri[t, j], tri[t, (j + 1) % 3]
        d = u[b] - u[a]
        L = sqrt((d * d).sum())
        ln[i] = L
        D[i] = d / max(L, 1e-300)
        c = np.cross(N[t], N[q])
        ang[i] = degrees(atan2(sqrt((c * c).sum()), (N[t] * N[q]).sum()))
        sgn[i] = -1.0 if ((u[tri[q, (k + 2) % 3]] - u[a]) * N[t]).sum() > 0 else 1.0
        H[i, 0] = 2 * area[t] / max(L, 1e-300)
        H[i, 1] = 2 * area[q] / max(L, 1e-300)
        for r in (t, q):
            lg = 0.0
            for z in range(3):
                w = u[tri[r, (z + 1) % 3]] - u[tri[r, z]]
                lg = max(lg, sqrt((w * w).sum()))
            noise[i] += degrees(atan2(2 * eps, 2 * area[r] / max(lg, 1e-300)))
    return ang, sgn, ln, D, noise, H


# --- the edges' columns ------------------------------------------------------------------------------

@_jit()
def _far(t, j, u, tri, nbr, eid, ang, N):
    """from the side j of triangle t across the strip, the next edge parallel to it: its triangle, its side there, the
    width, how parallel"""
    a = tri[t, j]
    e = u[tri[t, (j + 1) % 3]] - u[a]
    e = e / max(sqrt((e * e).sum()), 1e-300)
    mid = (u[a] + u[tri[t, (j + 1) % 3]]) / 2
    into = np.cross(N[t], e)
    best, bt, bj, bw = -1.0, -1, -1, 0.0
    for s in ((j + 1) % 3, (j + 2) % 3):
        q = nbr[t, s]
        # the triangle's own side, for a sliver
        c = u[tri[t, (s + 1) % 3]] - u[tri[t, s]]
        w = (((u[tri[t, s]] + u[tri[t, (s + 1) % 3]]) / 2 - mid) * into).sum()
        sc = abs((c * e).sum()) / max(sqrt((c * c).sum()), 1e-300) - .15
        if sc > best:
            best, bt, bj, bw = sc, t, s, w
        if q < 0 or ang[eid[t, s]] > 25:
            continue
        for z in range(3):
            if nbr[q, z] == t:
                continue
            c = u[tri[q, (z + 1) % 3]] - u[tri[q, z]]
            w = (((u[tri[q, z]] + u[tri[q, (z + 1) % 3]]) / 2 - mid) * into).sum()
            sc = abs((c * e).sum()) / max(sqrt((c * c).sum()), 1e-300) - .004 * ang[eid[t, s]]
            if w > 0 and sc > best:
                best, bt, bj, bw = sc, q, z, w
    return bt, bj, bw, best


@_jit()
def _side(eid, t, e):
    return 0 if eid[t, 0] == e else (1 if eid[t, 1] == e else 2)


@_jit()
def _around(T, z, v, tri, nbr, eid):
    """round the vertex v: from triangle T over its side z, the next triangle and its other side at v"""
    f, Tn = eid[T, z], nbr[T, z]
    c = 0 if tri[Tn, 0] == v else (1 if tri[Tn, 1] == v else 2)
    return Tn, (c if eid[Tn, c] != f else (c + 2) % 3)


@_jit()
def _lg(a, b):
    return log2(max(a, 1e-300) / max(b, 1e-300))


@_jit(parallel=True)
def _columns(u, tri, N, area, nbr, eid, E, ang, sgn, ln, D, noise, H):
    """per edge: its own columns, the two sides' (the one that curves less first), the two ends' (the straighter way on
    first); and the edge each end goes on with, how much it turns there"""
    m = len(E)
    X = np.full((m, NG + 2 * NS + 2 * NV), np.nan, np.float32)
    nxt, trn = np.full((m, 2), -1), np.full((m, 2), 180.0)
    for i in _range(m):
        t, j, q, k = E[i]
        g = X[i]
        a0, e0 = ang[i], .02 + noise[i]
        S = np.full((2, NS), np.nan)
        K, W1, A1 = np.zeros(2), np.zeros(2), np.zeros(2)
        for sd in range(2):
            T, z = (t, j) if sd == 0 else (q, k)
            s = S[sd]
            p0, p1, p2 = tri[T, z], tri[T, (z + 1) % 3], tri[T, (z + 2) % 3]
            s[0] = _lg(H[i, sd], ln[i])
            s[1] = abs(((u[p2] - u[p0]) * D[i]).sum() * (1.0 if sd == 0 else -1.0) / max(ln[i], 1e-300) - .5)
            e1, e2 = eid[T, (z + 1) % 3], eid[T, (z + 2) % 3]
            x1 = ang[e1] if e1 >= 0 else 180.0
            x2 = ang[e2] if e2 >= 0 else 180.0
            s[2] = min(x1, x2)
            s[3] = max(x1, x2)
            # the next three parallel edges on this side
            f, fz, w, s[4] = _far(T, z, u, tri, nbr, eid, ang, N)
            fe = eid[f, fz] if f >= 0 else -1
            if fe >= 0:
                s[5] = ang[fe]
                s[6] = sgn[fe] * sgn[i]
                W1[sd] = w
                A1[sd] = ang[fe]
                s[7] = log2(ln[fe] / max(ln[i], 1e-300))
                s[8] = _lg(w, ln[i])
                f2 = nbr[f, fz]
                if f2 >= 0:
                    s[9] = _lg(area[f2], area[f])
                    f3, z3, w3, sc3 = _far(f2, _side(eid, f2, fe), u, tri, nbr, eid, ang, N)
                    fe3 = eid[f3, z3] if f3 >= 0 else -1
                    s[10] = _lg(w3, w)
                    K[sd] = ang[fe] / max((w + w3) / 2, 1e-300)
                    if fe3 >= 0:
                        s[11] = ang[fe3]
                        s[12] = sgn[fe3] * sgn[i]
                        s[13] = log2((ang[fe3] + e0) / (ang[fe] + e0))
                        s[14] = sc3
                        f4 = nbr[f3, z3]
                        if f4 >= 0:
                            f5, z5, w5, sc5 = _far(f4, _side(eid, f4, fe3), u, tri, nbr, eid, ang, N)
                            fe5 = eid[f5, z5] if f5 >= 0 else -1
                            s[15] = _lg(w5, w)
                            if fe5 >= 0:
                                s[16] = ang[fe5]
                s[17] = log2((a0 + e0) / (ang[fe] + e0))
            r1 = _lg(area[T], area[nbr[T, (z + 1) % 3]]) if e1 >= 0 else 0.0
            r2 = _lg(area[T], area[nbr[T, (z + 2) % 3]]) if e2 >= 0 else 0.0
            s[18] = min(r1, r2)
            s[19] = max(r1, r2)
            lm = max(ln[i], max(sqrt(((u[p2] - u[p1]) ** 2).sum()), sqrt(((u[p2] - u[p0]) ** 2).sum())))
            s[20] = log2(lm * lm / max(2 * area[T], 1e-300))
            ex = e1 if x1 >= x2 else e2
            s[21] = sgn[ex] * sgn[i] if ex >= 0 else 0.0
        o = 0
        if K[0] > K[1] or (K[0] == K[1] and (A1[0] > A1[1] or (A1[0] == A1[1] and S[0, 0] > S[1, 0]))):
            o = 1
        w = (W1[0] + W1[1]) / 2
        ke, kk = a0 / max(w, 1e-300), e0 / max(w, 1e-300)
        g[0] = a0
        g[1] = sgn[i]
        g[2] = noise[i]
        g[3] = _lg(area[t], area[q]) * (1 if o else -1)
        g[4] = _lg(H[i, 1 - o], H[i, o])
        g[5] = log2((a0 + e0) / ((A1[0] + A1[1]) / 2 + e0))
        g[6] = a0 - (A1[0] + A1[1]) / 2
        g[7] = log2((ke + kk) / (K[o] + kk))
        g[8] = log2((ke + kk) / (K[1 - o] + kk))
        g[9] = log2((K[1 - o] + kk) / (K[o] + kk))
        g[10] = log2((ke + kk) / ((K[0] + K[1]) / 2 + kk))
        g[11] = _lg(W1[1 - o], W1[o])
        g[12] = a0 / e0
        for y in range(NS):
            g[NG + y] = S[o, y]
            g[NG + NS + y] = S[1 - o, y]
        P = np.full((2, NV), np.nan)
        for en in range(2):
            v = tri[t, j] if en == 0 else tri[t, (j + 1) % 3]
            so = -1.0 if en == 0 else 1.0
            c = P[en]
            bs, bf, bpos, mx, mx2, sharp, seen, opened = -2.0, -1, 0, 0.0, 0.0, 0, 0, 0
            T, z = t, ((j + 2) % 3 if en == 0 else (j + 1) % 3)
            angs = np.zeros(64)
            while seen < 64:
                f = eid[T, z]
                if f < 0:
                    opened = 1
                    break
                if f == i:
                    break
                d = u[tri[T, z] if tri[T, z] != v else tri[T, (z + 1) % 3]] - u[v]
                cs = so * (d[0] * D[i, 0] + d[1] * D[i, 1] + d[2] * D[i, 2]) / max(sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]), 1e-300)
                af = ang[f]
                angs[seen] = af
                seen += 1
                if af > mx:
                    mx2 = mx
                    mx = af
                elif af > mx2:
                    mx2 = af
                sharp += af > 20
                if cs > bs:
                    bs, bf, bpos = cs, f, seen
                T, z = _around(T, z, v, tri, nbr, eid)
            nxt[i, en] = bf
            trn[i, en] = degrees(acos(min(1.0, max(-1.0, bs))))
            c[0] = trn[i, en]
            c[1] = seen
            c[2] = mx
            c[3] = mx2
            c[4] = sharp
            c[5] = opened
            if bf >= 0:
                c[6] = ang[bf]
                c[7] = log2((a0 + e0) / (ang[bf] + e0))
                c[8] = sgn[bf] * sgn[i]
                c[9] = _lg(ln[i], ln[bf])
                # the edges round the vertex on either side of the way on
                na, nz = bpos - 1, seen - bpos
                sa = sz = xa = xz = 0.0
                for y in range(seen):
                    if y < bpos - 1:
                        sa += angs[y]
                        xa = max(xa, angs[y])
                    elif y > bpos - 1:
                        sz += angs[y]
                        xz = max(xz, angs[y])
                if o == 1:
                    na, nz, sa, sz, xa, xz = nz, na, sz, sa, xz, xa
                c[10] = na
                c[11] = nz
                c[12] = sa / max(na, 1)
                c[13] = sz / max(nz, 1)
                c[14] = xa
                c[15] = xz
        r = 0 if P[0, 0] <= P[1, 0] else 1
        for y in range(NV):
            g[NG + 2 * NS + y] = P[r, y]
            g[NG + 2 * NS + NV + y] = P[1 - r, y]
    return X, nxt, trn


@_jit()
def _end(tri, E, i, w):
    """the first (w 0) or second vertex of the edge i"""
    return tri[E[i, 0], E[i, 1]] if w == 0 else tri[E[i, 0], (E[i, 1] + 1) % 3]


@_jit(parallel=True)
def _lines(V, nxt, trn, ang, E, tri):
    """the means of the columns V along the straightest way on, both ways, 2, 5 and 12 edges far; the least and the
    greatest angle, the turns"""
    m, F = V.shape
    C = np.full((m, 3 * F + 7), np.nan, np.float32)
    for i in _range(m):
        s = V[i].copy()
        lo, hi, cnt, turn, mt, row = ang[i], ang[i], 1, 0.0, 0.0, 0
        cur = np.array([i, i])
        frm = np.array([_end(tri, E, i, 0), _end(tri, E, i, 1)])
        live = np.array([True, True])
        for step in range(1, 13):
            for w in range(2):
                if not live[w]:
                    continue
                c = cur[w]
                en = 0 if _end(tri, E, c, 0) == frm[w] else 1
                f = nxt[c, en]
                if f < 0 or trn[c, en] > 50 or f == i:
                    live[w] = False
                    continue
                turn += trn[c, en]
                mt = max(mt, trn[c, en])
                frm[w] = _end(tri, E, f, 1) if _end(tri, E, f, 0) == frm[w] else _end(tri, E, f, 0)
                cur[w] = f
                cnt += 1
                for y in range(F):
                    s[y] += V[f, y]
                lo = min(lo, ang[f])
                hi = max(hi, ang[f])
            if step == 2 or step == 5 or step == 12:
                for y in range(F):
                    C[i, row + y] = s[y] / cnt
                row += F
                if step == 2:
                    C[i, 3 * F] = lo
                    C[i, 3 * F + 1] = hi
                    C[i, 3 * F + 2] = mt
        C[i, 3 * F + 3] = lo
        C[i, 3 * F + 4] = hi
        C[i, 3 * F + 5] = cnt
        C[i, 3 * F + 6] = turn / max(cnt - 1, 1)
    return C


@_jit(parallel=True)
def _grids(u, tri, nbr, eid, E, ang, ln, D, nxt, trn, sharp):
    """per edge: whether the edges of one side go straight on in the other, at both ends (0-13); where its line ends -
    at a sharp edge, in the middle of nothing, closed - how long it is and how much of it is out of line with the
    grids (14-27)"""
    m = len(E)
    C = np.full((m, NC), np.nan, np.float32)
    top = np.zeros(len(u))                  # the sharpest edge at each vertex
    for i in range(m):
        for w in range(2):
            v = _end(tri, E, i, w)
            top[v] = max(top[v], ang[i])
    for i in _range(m):
        t, j = E[i, 0], E[i, 1]
        oe, od, row = np.zeros(64, np.int64), np.zeros((64, 3)), np.full((2, 7), np.nan)
        for en in range(2):
            v = _end(tri, E, i, en)
            so = -1.0 if en == 0 else 1.0
            r = row[en]
            r[6] = top[v]
            T, z = t, ((j + 2) % 3 if en == 0 else (j + 1) % 3)
            c, opened = 0, False
            while c < 64:
                f = eid[T, z]
                if f < 0:
                    opened = True
                if f < 0 or f == i:
                    break
                d = u[tri[T, z] if tri[T, z] != v else tri[T, (z + 1) % 3]] - u[v]
                od[c] = d / max(sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]), 1e-300)
                oe[c] = f
                c += 1
                T, z = _around(T, z, v, tri, nbr, eid)
            if opened or c < 1:
                continue
            # the way straight on parts them in two sides
            b, bs = 0, -2.0
            for x in range(c):
                s = so * (od[x, 0] * D[i, 0] + od[x, 1] * D[i, 1] + od[x, 2] * D[i, 2])
                if s > bs:
                    bs, b = s, x
            best, ba, bb, n = -2.0, -1, -1, 0
            for x in range(b):
                mx = -2.0
                for y in range(b + 1, c):
                    s = -(od[x, 0] * od[y, 0] + od[x, 1] * od[y, 1] + od[x, 2] * od[y, 2])
                    mx = max(mx, s)
                    if s > best:
                        best, ba, bb = s, oe[x], oe[y]
                n += mx > .97
            r[0] = degrees(acos(min(1.0, max(-1.0, best)))) if best > -2 else 180.0
            r[1] = n
            r[2] = min(b, c - b - 1)
            r[3] = max(b, c - b - 1)
            if ba >= 0:
                r[4] = abs(_lg(ln[ba], ln[bb]))
                r[5] = abs(ang[ba] - ang[bb])
        w = 0 if row[0, 0] <= row[1, 0] else 1
        for y in range(7):
            C[i, y] = row[w, y]
            C[i, 7 + y] = row[1 - w, y]
    near = C[:, :5].copy()
    for i in _range(m):
        s0 = s1 = s2 = s3 = 0.0
        cnt, L, closed = 0, ln[i], 0
        ends = np.full((2, 3), np.nan)
        for w in range(2):
            c = np.int64(i)
            v = _end(tri, E, c, w)
            steps = 0
            for _ in range(60):
                if top[v] > sharp:
                    ends[w, 0] = 1
                    break
                en = 0 if _end(tri, E, c, 0) == v else 1
                f = nxt[c, en]
                if f < 0 or trn[c, en] > 45:
                    ends[w, 0] = 0
                    break
                if f == i:
                    ends[w, 0] = 2
                    closed = 1
                    break
                v = _end(tri, E, f, 1) if _end(tri, E, f, 0) == v else _end(tri, E, f, 0)
                c = f
                steps += 1
                L += ln[f]
                x = near[f, 0] if near[f, 0] == near[f, 0] else 180.0
                s0 += x
                s1 += x > 12
                s2 += near[f, 4] if near[f, 4] == near[f, 4] else 0.0
                s3 += ang[f]
                cnt += 1
            ends[w, 1] = steps
            ends[w, 2] = top[v]
        o = 0 if ends[0, 1] <= ends[1, 1] else 1
        for y in range(3):
            C[i, 14 + y] = ends[o, y]
            C[i, 17 + y] = ends[1 - o, y]
        C[i, 20] = cnt
        C[i, 21] = L / max(ln[i], 1e-300)
        if cnt:
            C[i, 22] = s0 / cnt
            C[i, 23] = s1 / cnt
            C[i, 24] = s2 / cnt
            C[i, 25] = s3 / cnt
        C[i, 26] = closed
        C[i, 27] = (ends[0, 0] > 0) + (ends[1, 0] > 0)
    return C


def edge_columns(b):
    X, nxt, trn = _columns(b.u, b.tri, b.N, b.area, b.nbr, b.eid, b.E, b.ang, b.sgn, b.len, b.dir, b.noise, b.high)
    V = np.nan_to_num(np.stack([X[:, 0], b.sgn, X[:, 5], X[:, 9], X[:, 10], np.abs(X[:, 4]), np.abs(X[:, 11])], axis=1).astype(float))
    return np.hstack([X, _lines(V, nxt, trn, b.ang, b.E, b.tri), _grids(b.u, b.tri, b.nbr, b.eid, b.E, b.ang, b.len, b.dir, nxt, trn, SHARP)])


# --- regions -----------------------------------------------------------------------------------------

@_jit()
def _joined(n, a, b, w, s, stop):
    """n triangles, edges a-b of length w and answer s: the two regions with the least mean answer along their border
    first, up to stop. Each one's region, and per edge the level its two sides joined at (inf: never)"""
    par = np.arange(n)
    key = nb.typed.Dict.empty(nb.int64, nb.int64)
    PA = []
    PB = []
    W = []
    S = []
    ver = []
    adj = [nb.typed.List.empty_list(nb.int64) for _ in range(n)]
    for i in range(len(a)):
        x, y = min(a[i], b[i]), max(a[i], b[i])
        k = x * n + y
        if k not in key:
            key[k] = len(PA)
            adj[x].append(len(PA))
            adj[y].append(len(PA))
            PA.append(x)
            PB.append(y)
            W.append(0.0)
            S.append(0.0)
            ver.append(0)
        j = key[k]
        W[j] += w[i]
        S[j] += w[i] * s[i]
    heap = [(S[j] / max(W[j], 1e-300), j, 0) for j in range(len(PA))]
    heapq.heapify(heap)
    into, lev, node, new = np.full(2 * n, -1), np.zeros(2 * n), np.arange(n), n         # (the tree of the joins)
    while len(heap):
        v, j, r = heapq.heappop(heap)
        if v > stop:
            break
        if r != ver[j] or PA[j] < 0:
            continue
        x, y = PA[j], PB[j]
        if len(adj[x]) < len(adj[y]):
            x, y = y, x
        into[node[x]] = new
        into[node[y]] = new
        lev[new] = v
        node[x] = new
        new += 1
        par[y] = x
        PA[j] = -1
        for t in adj[y]:
            if PA[t] < 0:
                continue
            o = PB[t] if PA[t] == y else PA[t]
            k, old = min(x, o) * n + max(x, o), min(y, o) * n + max(y, o)
            if key.get(old, -1) == t:
                del key[old]
            if k in key and PA[key[k]] >= 0:
                z = key[k]
                W[z] += W[t]
                S[z] += S[t]
                PA[t] = -1
            else:
                key[k] = t
                PA[t], PB[t] = min(x, o), max(x, o)
                adj[x].append(t)
                z = t
            ver[z] += 1
            heapq.heappush(heap, (S[z] / max(W[z], 1e-300), z, ver[z]))
        adj[y].clear()
    for i in range(n):
        r = i
        while par[r] != r:
            r = par[r]
        while par[i] != r:
            par[i], i = r, par[i]
    for v in range(n, new):                 # (a join's level: no lower than those under it)
        if into[v] >= 0:
            lev[into[v]] = max(lev[into[v]], lev[v])
    out = np.full(len(a), np.inf)
    for i in range(len(a)):
        x, y = a[i], b[i]
        if par[x] != par[y]:
            continue
        while x != y:
            if x < y:
                x = into[x]
            else:
                y = into[y]
        out[i] = lev[x]
    return par, out


def joined(b, p, stop):
    lab, lev = _joined(b.n, b.E[:, 0], b.E[:, 2], b.len, p, stop)
    return np.unique(lab, return_inverse=True)[1], lev


def _groups(lab):
    k = np.argsort(lab, kind="stable")
    return np.searchsorted(lab[k], np.arange(lab.max() + 2)), k


def surfaces(b, P, T):
    return SO._surfaces(np.asarray(P, np.int64), np.asarray(T, np.int64), b.tri, b.u, b.N, b.area, b.ok, b.span, b.Q, b.count, b.eps)


def beside(b, lab):
    R, X = surfaces(b, *_groups(lab))
    return SO._beside(b.E, lab, R, X, b.tri, b.u, b.N, b.Q, b.ok, b.span, b.eps)


@_jit(parallel=True)
def _answers(z, u, tri, nbr, eid, E, ang, D, N):
    """what the first forest says around each edge (z, log odds): at the next parallel edges and the triangles' own other
    sides (0-7), along the line it goes on with (8-19), at its ends (20-27)"""
    m = len(E)
    C = np.full((m, 28), np.nan, np.float32)
    nxt, trn = np.full((m, 2), -1), np.full((m, 2), 180.0)
    for i in _range(m):
        t, j, q, k = E[i]
        row = 20
        for en in range(2):
            v = _end(tri, E, i, en)
            so = -1.0 if en == 0 else 1.0
            T, y = t, ((j + 2) % 3 if en == 0 else (j + 1) % 3)
            seen, bs, bf, bt, top, top2 = 0, -1e9, -1, 180.0, -99.0, -99.0
            while seen < 64:
                f = eid[T, y]
                if f < 0 or f == i:
                    break
                d = u[tri[T, y] if tri[T, y] != v else tri[T, (y + 1) % 3]] - u[v]
                cs = so * (d[0] * D[i, 0] + d[1] * D[i, 1] + d[2] * D[i, 2]) / max(sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]), 1e-300)
                turn = degrees(acos(min(1.0, max(-1.0, cs))))
                seen += 1
                if z[f] > top:
                    top2 = top
                    top = z[f]
                elif z[f] > top2:
                    top2 = z[f]
                if turn < 80 and min(z[f], 6.0) - turn / 15.0 > bs:
                    bs, bf, bt = min(z[f], 6.0) - turn / 15.0, f, turn
                T, y = _around(T, y, v, tri, nbr, eid)
            nxt[i, en] = bf
            trn[i, en] = bt
            C[i, row] = z[bf] if bf >= 0 else np.nan
            C[i, row + 1] = bt
            C[i, row + 2] = top
            C[i, row + 3] = top2
            row += 4
        if C[i, 20] < C[i, 24]:
            for y in range(4):
                C[i, 20 + y], C[i, 24 + y] = C[i, 24 + y], C[i, 20 + y]
        S = np.full((2, 4), np.nan)
        for sd in range(2):
            T, y = (t, j) if sd == 0 else (q, k)
            a, b = eid[T, (y + 1) % 3], eid[T, (y + 2) % 3]
            za = z[a] if a >= 0 else 9.0
            zb = z[b] if b >= 0 else 9.0
            S[sd, 0] = max(za, zb)
            S[sd, 1] = min(za, zb)
            f, fz, w, sc = _far(T, y, u, tri, nbr, eid, ang, N)
            fe = eid[f, fz] if f >= 0 else -1
            if fe >= 0:
                S[sd, 2] = z[fe]
                f2 = nbr[f, fz]
                f3, z3, w3, sc3 = _far(f2, _side(eid, f2, fe), u, tri, nbr, eid, ang, N)
                fe3 = eid[f3, z3] if f3 >= 0 else -1
                if fe3 >= 0:
                    S[sd, 3] = z[fe3]
        o = 0 if not (S[0, 2] < S[1, 2]) else 1
        for y in range(4):
            C[i, y] = S[o, y]
            C[i, 4 + y] = S[1 - o, y]
    for i in _range(m):
        s, lo, hi, c, turn, row = z[i], z[i], z[i], 1, 0.0, 8
        cur = np.array([i, i])
        frm = np.array([_end(tri, E, i, 0), _end(tri, E, i, 1)])
        live = np.array([True, True])
        for step in range(1, 25):
            for w in range(2):
                if not live[w]:
                    continue
                x = cur[w]
                en = 0 if _end(tri, E, x, 0) == frm[w] else 1
                f = nxt[x, en]
                if f < 0 or f == i:
                    live[w] = False
                    continue
                turn += trn[x, en]
                frm[w] = _end(tri, E, f, 1) if _end(tri, E, f, 0) == frm[w] else _end(tri, E, f, 0)
                cur[w] = f
                c += 1
                s += min(max(z[f], -6.0), 6.0)
                lo = min(lo, z[f])
                hi = max(hi, z[f])
            if step == 1 or step == 3 or step == 8 or step == 24:
                C[i, row] = s / c
                C[i, row + 1] = lo
                C[i, row + 2] = hi if step != 24 else turn / max(c - 1, 1)
                row += 3
    return C


# --- the forests ---------------------------------------------------------------------------------------

@_jit(parallel=True)
def _forest(X, feat, thr, left, right, val, start, base):
    out = np.empty(len(X))
    for i in _range(len(X)):
        s, x = base, X[i]
        for k in range(len(start) - 1):
            r = start[k]
            m = r
            while feat[m] >= 0:             # (a missing column goes left)
                m = r + (right[m] if x[feat[m]] > thr[m] else left[m])
            s += val[m]
        out[i] = s
    return out


_MODEL = {}


def forest(name, X):
    """the answers of a forest of edge_model.npz: log odds"""
    if not _MODEL:
        with np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "edge_model.npz")) as f:
            for k in ("edge", "again", "pair"):
                _MODEL[k] = ([f[k + "_" + a].astype(t) for a, t in (("feat", np.int64), ("thr", np.float32), ("left", np.int64),
                              ("right", np.int64), ("val", float), ("start", np.int64))], float(f[k + "_base"]))
    trees, base = _MODEL[name]
    return _forest(np.asarray(X, np.float32), *trees, base)


def _odds(p):
    p = np.clip(p, 1e-6, 1 - 1e-6)
    return np.log(p / (1 - p))


def _share(z):
    return 1 / (1 + np.exp(-z))


# --- pairs of regions --------------------------------------------------------------------------------

# the edges' columns averaged over a border
OVER = [0, 1, 4, 5, 7, 8, 9, 10, 11] + [NG + 2 * NS + 2 * NV + 3 * NW + 7 + j for j in (0, 1, 4, 5, 7, 8, 11, 12, 22, 23, 24, 25)]


def _region_stats(b, z, lab, ids, memo):
    """per region its surface, and its inner edges: how many, their mean answer and angle, the greatest of both, the
    border's length. memo: the surfaces known, by ids"""
    ptr, T = _groups(lab)
    K = len(ptr) - 1
    new = np.array([k for k, i in enumerate(ids.tolist()) if i not in memo], int)
    if len(new):
        R, _ = surfaces(b, np.r_[0, np.cumsum(ptr[new + 1] - ptr[new])], np.concatenate([T[ptr[k]:ptr[k + 1]] for k in new]))
        memo.update(zip(ids[new].tolist(), R))
    R = np.array([memo[i] for i in ids.tolist()])
    x, y, w = lab[b.E[:, 0]], lab[b.E[:, 2]], b.len
    m = x == y
    L = np.maximum(np.bincount(x[m], w[m], K), 1e-300)
    top, sharp = np.full(K, -14.), np.zeros(K)
    np.maximum.at(top, x[m], z[m])
    np.maximum.at(sharp, x[m], b.ang[m])
    rim = np.bincount(np.r_[x[~m], y[~m]], np.r_[w[~m], w[~m]], K)
    return R, np.stack([np.bincount(x[m], minlength=K), np.bincount(x[m], (w * z)[m], K) / L, np.bincount(x[m], (w * b.ang)[m], K) / L, top, sharp, rim], axis=1)


def _pairs(b, X, z, lab, lab0, R, I, only):
    """the pairs of touching regions, one of them in the mask only, and their columns"""
    E, K = b.E, len(R)
    x, y = lab[E[:, 0]], lab[E[:, 2]]
    e = np.flatnonzero((x != y) & (only[x] | only[y]))
    uq, inv = np.unique(np.minimum(x[e], y[e]).astype(np.int64) * K + np.maximum(x[e], y[e]), return_inverse=True)
    P = np.c_[uq // K, uq % K]
    n, w, ze, an = len(P), b.len[e], z[e], b.ang[e]
    W = np.bincount(inv, w, n)
    W1 = np.maximum(W, 1e-300)
    cnt = np.bincount(inv, minlength=n)

    def mean(v):
        return np.bincount(inv, w * v, n) / W1

    def least(v):
        r = np.full(n, 1e9)
        np.minimum.at(r, inv, v)
        return r

    def most(v):
        r = np.full(n, -1e9)
        np.maximum.at(r, inv, v)
        return r

    # the border: its answers, angles, columns
    c = [cnt, np.log2(W1 / b.size), mean(ze), least(ze), most(ze), mean(ze > 0), mean(ze > -2), mean(an), least(an), most(an), mean(b.sgn[e])]
    # its shape: how it turns at its vertices, how many ends
    v = np.r_[b.tri[E[e, 0], E[e, 1]], b.tri[E[e, 0], (E[e, 1] + 1) % 3]]
    pe, dr = np.r_[inv, inv], np.r_[b.dir[e], -b.dir[e]]
    k = np.lexsort((v, pe))
    s = (pe[k][1:] == pe[k][:-1]) & (v[k][1:] == v[k][:-1])
    i0, i1 = k[:-1][s], k[1:][s]
    turn = np.degrees(np.arccos(np.clip(-(dr[i0] * dr[i1]).sum(axis=1), -1, 1)))
    cn = np.bincount(pe[i0], minlength=n)
    c += [np.where(cn, np.bincount(pe[i0], turn, n) / np.maximum(cn, 1), -1), np.where(cn, np.bincount(pe[i0], turn > 25, n) / np.maximum(cn, 1), -1), 2 * cnt - 2 * cn]
    c += [mean(lab0[E[e, 0]] == lab0[E[e, 2]])]
    k = np.lexsort((ze, inv))
    st = np.searchsorted(inv[k], np.arange(n))
    c += [ze[k][st + (cnt * f).astype(int)] for f in (.25, .5, .75)]
    c += list(np.array([mean(q) for q in np.nan_to_num(X[e][:, OVER].astype(float), posinf=20, neginf=-20).T]))
    # the two sides, the one a surface explains better first
    a, d = P[:, 0], P[:, 1]
    sw = R[a, 12] < R[d, 12]
    a, d = np.where(sw, d, a), np.where(sw, a, d)

    def lg(q):
        return np.log2(np.maximum(q, 1e-12) / b.eps)

    for r in (a, d):
        f, off = R[r], R[r, 4] + R[r, 5]
        c += [np.log2(f[:, 2]), f[:, 1], np.clip(f[:, 12], -9, 300), off, off / f[:, 0], f[:, 8], f[:, 3], lg(f[:, 7]), f[:, 14], f[:, 15], lg(f[:, 16]),
              I[r, 0], I[r, 1], I[r, 2], I[r, 3], I[r, 4], W / np.maximum(I[r, 5], 1e-300)]
    # both as one: from at most CAP triangles of each
    ptr, T = _groups(lab)
    size = np.diff(ptr)
    if (size > CAP).any():
        T = np.concatenate([T[ptr[k]:ptr[k + 1]] if size[k] <= CAP else T[ptr[k] + (np.arange(CAP) * int(size[k])) // CAP] for k in range(K)])
        size = np.minimum(size, CAP)
        ptr = np.r_[0, np.cumsum(size)]
    n0, n1 = size[P[:, 0]], size[P[:, 1]]
    pu = np.r_[0, np.cumsum(n0 + n1)]
    k, rep = np.arange(pu[-1]) - np.repeat(pu[:-1], n0 + n1), n0 + n1
    U, _ = surfaces(b, pu, T[np.where(k < np.repeat(n0, rep), np.repeat(ptr[P[:, 0]], rep) + k, np.repeat(ptr[P[:, 1]] - n0, rep) + k)])
    off = U[:, 4] + U[:, 5]
    c += [np.clip(U[:, 12], -9, 300), off, off / U[:, 0], U[:, 8], U[:, 3], lg(U[:, 7]), U[:, 14], U[:, 15], lg(U[:, 16]),
          np.clip(U[:, 12] - np.maximum(R[a, 12], 0) - np.maximum(R[d, 12], 0), -99, 99), np.clip(U[:, 12] - R[a, 12], -99, 99),
          off - (R[a, 4] + R[a, 5]) - (R[d, 4] + R[d, 5]), U[:, 8] - R[a, 8] - R[d, 8], R[a, 3] == R[d, 3], U[:, 3] == R[a, 3],
          np.log2(np.maximum(R[a, 13], 1e-300) / np.maximum(R[d, 13], 1e-300)), np.log2(np.maximum(R[d, 13], 1e-300)) - 2 * np.log2(b.size),
          (mean(an) + .02) / (np.maximum(I[a, 2], I[d, 2]) + .02), mean(ze) - np.maximum(I[a, 1], I[d, 1]), U[:, 6], U[:, 10] / b.eps,
          np.log2(np.maximum(U[:, 7], b.eps) / np.maximum(np.maximum(R[a, 7], R[d, 7]), b.eps))]
    return P, np.stack(c, axis=1).astype(np.float32)


def join_pairs(b, X, z, lab, lab0, rounds=60):
    """joins the regions the third forest says are one face: each with its best, where that is the best of both or the
    answer nearly certain"""
    ids = np.arange(lab.max() + 1)          # (a name per region, new when it changes)
    top, said, known = len(ids), {}, {}
    for _ in range(rounds):
        K = len(ids)
        x, y = lab[b.E[:, 0]], lab[b.E[:, 2]]
        m = x != y
        if not m.any():
            break
        R, I = _region_stats(b, z, lab, ids, known)
        uq = np.unique(np.minimum(x[m], y[m]).astype(np.int64) * K + np.maximum(x[m], y[m]))
        P = np.c_[uq // K, uq % K]
        key = [tuple(k) for k in np.sort(ids[P], axis=1).tolist()]
        new = np.array([k not in said for k in key])
        if new.any():
            only = np.zeros(K, bool)
            only[P[new].ravel()] = True
            Pn, C = _pairs(b, X, z, lab, lab0, R, I, only)
            said.update(zip([tuple(k) for k in np.sort(ids[Pn], axis=1).tolist()], _share(forest("pair", C)).tolist()))
        q = np.array([said[k] for k in key])
        o = np.argsort(q, kind="stable")
        first, best = np.full(K, -1), np.full(K, -1)
        first[P[o, 0]] = o
        best[:] = first
        best[P[o, 1]] = o
        best = np.where((first >= 0) & (q[first] > q[best]), first, best)
        par = np.arange(K)

        def root(i):
            while par[i] != i:
                par[i] = par[par[i]]
                i = par[i]
            return i

        n = 0
        for i in np.unique(best[best >= 0])[::-1]:
            u, v = P[i]
            if q[i] < LEAST or not (q[i] >= SURE or (best[u] == i and best[v] == i)):
                continue
            u, v = root(u), root(v)
            if u != v:
                par[v] = u
                n += 1
        if not n:
            break
        par = np.array([root(i) for i in range(K)])
        ch = np.zeros(K, bool)
        ch[par[par != np.arange(K)]] = True
        ids = ids.copy()
        ids[ch] = np.arange(top, top + ch.sum())
        top += int(ch.sum())
        keep = np.unique(par)
        ids, lab = ids[keep], np.searchsorted(keep, par[lab])
    return lab


def faces(tris, lab0, eps=0.0, trust=0.0):
    """a face number per triangle. lab0: the faces found before, contours.extract()'s or stl_order's; trust: how much
    their borders count by themselves too (log odds); eps: the vertices' own error, if more than float32's. None
    without numba"""
    if nb is None or not len(tris):
        return None
    SO.spare_cores()
    b = Tris(tris, eps)
    if not b.m:
        return None
    lab0 = np.unique(lab0, return_inverse=True)[1]
    X, B0 = edge_columns(b), beside(b, lab0)
    p = _share(forest("edge", np.hstack([X, B0])))
    z = _odds(p)
    _, lev = joined(b, p, 2.0)
    A = [X, z[:, None], _answers(z, b.u, b.tri, b.nbr, b.eid, b.E, b.ang, b.dir, b.N), np.minimum(lev, 2.0)[:, None], B0]
    A += [beside(b, joined(b, p, th)[0]) for th in LEVELS]
    z = (z + _odds(_share(forest("again", np.hstack([a.astype(np.float32) for a in A]))))) / 2
    if trust:
        z = z + np.where(lab0[b.E[:, 0]] != lab0[b.E[:, 2]], trust, -trust)
    return join_pairs(b, X, z, joined(b, _share(z), START)[0], lab0)
