#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
refit.py
=============================================================================
"Soft" reconversion of a mesh (STL, or STEP born from a mesh) into an analytic B-Rep.

The principle is a single one: EVERY change to the geometry is local, is
verified immediately (solid still closed, faces valid, consistent
orientation, area and volume consistent with the mesh) and if it fails the
check it is DISCARDED. Whatever can't be converted stays tessellated as it
was: the output file is always consistent with the input one, at worst it's
just less "clean". Nothing is sewn (Sewing) and nothing is rebuilt globally.

PHASE A (-a) : merging of coplanar faces and collinear edges.
               Two faces merge only if ALL the vertices of the combined
               group lie within the linear tolerance of the common plane.
PHASE B (-b) : CIRCULAR HOLES. Cylindrical walls closed 360 degrees, concave,
               opening onto two planar faces orthogonal to the axis, with
               both boundaries being exact circles -> an analytic cylinder
               with two circles. Nothing else: it's the cautious phase.
PHASE C (-c) : fillets, chamfers, countersinks, counterbores, corner spheres,
               bosses: every region of facets lying on a cylinder / cone /
               sphere / torus is replaced by the analytic surface, one
               region at a time, with the same check and the same tolerance.
               What Phase B rejects (counterbored holes, holes opening onto
               a curved face) passes here, with the boundaries left
               polygonal where no exact curve describes them.
               Where NO quadric describes the surface - a chamfer running
               along a curved edge, a three-way fillet at a corner - the
               region is rebuilt with a B-spline (see "CURVED FILLETS"
               below). Disabled with --no-free.
               A fillet along a curved edge cut by the tessellator into
               strips (each one alone passes for a cylinder or a cone) is
               merged back into one torus (Segmenter._merge_promote), and
               the walls of an extruded outline - a spline sketch, embossed
               text - become one surface swept along the extrusion
               direction: a cylinder on a circular profile, otherwise a
               B-spline profile (Segmenter._extrusion_bands), cut where the
               outline's curvature jumps and taking back the cylinders the
               seeds had found on it.
               Every facet must be a chord of its surface: a region whose
               facets sag below it further than the mesh's own chords do
               (MESH_SAG, measured on the regions that fit exactly) has the
               wrong surface and is rejected, or only the facets that
               aren't chords of it are left out.
               A constant-radius fillet between two curved walls - a hole
               meeting another hole, a round meeting a bore - is neither a
               torus nor a cylinder: its width changes all along. It's
               rebuilt from the two walls and the ball rolling between them
               (RollingBall, Segmenter._rolling_fillets) as one B-spline
               face, the ball's radius measured on the mesh. Its rails are
               trimmed to the ball's contact lines (the walls' facets inside
               them change hands), and the straight or circular pieces of the
               chain - a torus where the ball runs along a face, a few loose
               facets between two fillets - become the exact cylinder or
               torus the ball sweeps there. A fillet ends where its ball
               leaves a wall's actual facets: what lies past that is the next
               face of the chain, however tangent (test13: all 57 faces of
               its CAD, one to one).

PHASE K       : (an STL in the order its exporter wrote it)
               the file tells the CAD's faces (tools/stl_order.py): each is
               converted as the one face it is, on the surface its vertices
               lie on - plane, cylinder, cone, sphere, torus or one B-spline
               sheet, holes and all - and no phase merges or grows anything
               across the border of two of them. Phase C is left with what the
               engine refused (see KNOWN FACES). test0 comes out its CAD's 82
               faces, every one of its own type.

THE PHASES RUN IN THE ORDER THEY'RE WRITTEN, and none pulls another one in.
Without flags the sequence is A C A(0.005) (see DEFAULT_SEQUENCE), with C
A(0.005) once more only where that C refused regions. It always goes with the
CAD's faces read off the mesh (--contours): Phase K before the C where the
file tells them, otherwise the C and the A once more, with the faces the first
ones cut into pieces as hints. You can write whatever you need:
  refit.py x.stl -c                 only Phase C, on the raw mesh
  refit.py x.stl -a -b -c           holes first, without the final re-merge
  refit.py x.stl --no-contours      the phases alone
It's also useful for finding where a defect comes from: if '-c' alone shows
it, it's not Phase A's fault.
⚠️ The 0.005 mm re-merge doesn't move anything: measured on all the test
files, the maximum distance from the starting part is the same as with the
tight default, while the face count collapses (test6 200 -> 99, test9
1757 -> 1116).

HOW TO READ THE REPORT (--report)
----------------------------------
One line per region, with the primitive type, the angular coverage, the
facet count, the vertex-to-surface deviation (rms and max) and the outcome:

  [N analytic edges . N reused . N polygonal]
      analytic = boundaries rebuilt with the exact curve (circle, ellipse,
                 intersection of the two surfaces);
      reused   = boundaries already good, taken from the mesh untouched;
      polygonal= boundaries left as the mesh's polyline because no exact
                 curve describes them within tolerance.
  "boundaries with the neighboring planes left polygonal" = second attempt:
      the face is analytic but the boundaries with the neighboring planes
      stay the mesh's.
  "contour left polygonal"               = third attempt: no new edge at
      all, the contour stays identical to the mesh (needed when the
      neighbor is an already-closed analytic face, with its own seam, that
      must not be touched).
  "rejected: ..." explains why: the region stays tessellated. In
      particular "small region isolated among tessellated facets" means it
      was a primitive fitted on noise (random radii in a fillet zone): it's
      left to the mesh, to be cleaned up by hand.

THE CAD's EDGES ARE ALREADY IN THE MESH

A tessellator works one CAD face at a time: inside a face the texture is
uniform, across a CAD edge it changes abruptly, because the two sides were
tessellated by two independent passes with two different curvatures (the
plane in big triangles, the fillet in thin strips). It's visible to the eye
looking at the mesh, and it's measurable: on test4 the facet-size jump is
0.00 (median, in log2) inside a planar face and 1.48 (p90) across different
faces.
Those edges are recognized and used twice.
1. PROTECTED: Phase A never merges across one of them. The rule is
   "texture jump > 1.5 (i.e. almost threefold) AND angle > 0.2 degrees":
   the second condition is what makes it safe, because inside a real
   planar face the facets are coplanar to within 0.04 degrees (p99
   measured) and a texture jump alone, there, is just Delaunay
   triangulation. On test4: zero false cuts, 573 CAD edges protected.
2. AS WORKING BOUNDARIES: cutting the mesh where there's a sharp edge
   (dihedral > 30 degrees) or a texture jump yields the SECTIONS, which
   are the original CAD's faces. Checked against test4's original STEP
   file: the sections cut out exactly the countersink's cone (26.99 mm2),
   the cylinders (105.52 and 60.31) and the free-form surfaces (5.21 and
   5.21) that the quadric fit was covering with five spheres and a torus.
   It's on those sections that the free-form surface is attempted.
   WHAT IT'S WORTH, in numbers, still on test4 against the real CAD: of
   8,523 mesh edges, 1,323 are CAD edges; the rule finds 1,285 of them
   (97.1%) with 18 false positives out of 7,200 internal ones (0.25%).
   Tried and DISCARDED: the triangle-elongation jump (41% caught but 2.8%
   false) and the cosine between dominant directions, which looked very
   strong (inside a face it's 1.000 up to the p99) but brings 4% false
   positives, and the chain filter doesn't remove them because the false
   ones sit in chains too.
3. AND THE BRIDGES. The 38 CAD edges that escape ALL have a single mesh
   edge: they're corner contacts, where two faces touch almost at a point
   (dihedral 1-3 degrees, same texture: geometrically invisible). But
   topologically they're obvious - they're BRIDGES of the facet graph - and
   are found with Tarjan. Without cutting them, twenty CAD faces ended up
   in a single section. Only a bridge separating two parts of at least four
   facets is cut: a sliver attached on one side only isn't a face, and
   detaching it would leave loose mesh around.
   ⚠️ A face's "size" must be measured as the median distance between ALL
   its vertices, not as the length of its sides: a large planar face with a
   finely segmented outline (a plate's shaped edge) has sides as short as a
   facet's and would look as fine as one.
This mostly matters for TANGENT edges (plane-fillet), where the dihedral is
nearly zero and no angular criterion sees them: those are exactly the ones
a loose-tolerance Phase A used to erase, flattening the fillet into the
plane and taking away from Phase C the surface to recognize. Measured
damage, on test4 with Phase A alone at -a 0.005 and then -b -c: 171 faces
without the barrier, 138 with it. Disabled with --no-cad-edges.
Known limit: the signal is texture DENSITY, so it doesn't see a tangent
edge between two curved faces tessellated at the same rate (for those you
need geometry, i.e. the segmenter).

CURVED FILLETS, COUNTERSINKS AND OTHER CONICAL GEOMETRIES

A chamfer along a STRAIGHT edge is a plane, along an ARC it's a cone: both
are recognized. But along an arbitrary edge - a plate's shaped border, the
point where two fillets meet - it's neither one nor the other: it's a
blending surface that the CAD writes as a B-spline, and it's also
recognizable from the tessellation, which there is ten times denser. A
quadric fit can't help but split it into dozens of ten-degree osculating
little cylinders, each with a different radius and a jagged outline: those
are the "faces with too many sides" you see in the finished part. Those
fragments are recognized, grouped by contact and replaced by ONE free-form
surface.
The fit doesn't lower precision, it raises it: a B-spline has as many
degrees of freedom as it needs, and on these patches it reaches a tenth of
the tolerance the little cylinders were barely passing with. The check is
twofold: deviation on the mesh's VERTICES, and deviation on probe points,
i.e. the facet centroids projected onto the primitives of the fragments
being replaced (these are points that lie on the real surface, and are the
only way to look into the gaps BETWEEN vertices, where a spline with too
many poles wobbles). The sparsest pole grid that passes both tests wins; if
none passes, the patch stays tessellated.

CHAMFERS AROUND A TILTED WALL: THE FAN-TESSELLATED BAND
A chamfer between the floor and a corner whose wall axis is tilted against
it (test0: walls at 13 degrees, R3 corners) is a RULED surface - the CAD
writes it as a B-spline, straight in one direction - and the tessellator
covers it with a FAN of long triangles, vertices only on the two rails. It
used to stay exactly like that in the output (the "fans" between the
chamfer planes). Four things were in the way:
 1. the quadric fit breaks the band into 5-11 fragments (cones and tori
    R4-5 over 8-16 degrees); the filters drop every one of them as noise,
    and the free-form pass only looked at sections containing SURVIVING
    fragments. The dropped ones now count too - they are exactly what the
    patch replaces - and two pieces are enough when both are weak fits;
 2. a height-field spline over the band's bounding rectangle has no data
    across the band: the facets' interior points are now used as WEAK
    data (1/20 of a vertex), which holds the spline across without pulling
    it off the vertices; with them, 20 vertices are enough (was 30);
 3. a fragment with no more distinct vertices than its primitive has
    unknowns (a torus through 7 points) passes "exactly" through them
    whatever they are: it's dropped, and the band grows over its facets;
 4. the rails, which have no analytic form either, become interpolating
    B-spline curves in the final step instead of 16-segment polylines.
test0 ('-a -b -c -a 0.01'): 158 -> 79 faces, 474 -> 198 edges, the six
bands one B-spline each, same deviation from the mesh.

WHAT AN EXACT MESH TELLS YOU (test0, test10 and the STEP they came from)
--------------------------------------------------------------------------
A mesh exported by a CAD has its vertices ON the surfaces, to the float32
rounding of the coordinates - except those on edges the CAD itself only
approximated (a B-spline intersection written with a tolerance of 2-4e-3).
Compared face by face with the original STEP, that explained most of what
was still off:
  - the wrong RADII (R3.015 and R3.0074 on R3 walls): least squares shares
    the few off vertices' error among all of them. The surface through the
    most exact vertices (a RANSAC consensus) is taken instead - only when it
    turns a non-round radius into a round one within 1%, and the off
    vertices sit on the region's boundary, where the edge tolerance takes
    them as it does in the CAD. Facets left out by the drifted fit are then
    picked up by the corrected surface.
  - SPHERES WHERE THE CAD HAS CONES: a chamfer band with two rims of
    vertices fits both at 1e-6. The rims are joined by the cone's rulings,
    whose midpoints lie on the cone and a whole sag below the sphere: the
    surface the chords sag less from wins.
  - chamfers of 3-6 facets left as mesh: too few points for a free cone,
    enough for a cone COAXIAL with the cylinder they run along (2 unknowns),
    and on an exact mesh their vertices land on it at 1e-6.
  - the rims of countersunk holes left as 45-segment polygons: the hole's
    cylinder, converted first, has its seam landing on the rim at one
    vertex, and the circle replacing the rim started elsewhere. The rim is
    now split into arcs at that vertex, and the circle's pcurve on the
    cylinder is shifted by whole turns into the face's own u range.
  - a collapsed facet (two coincident vertices) made a boundary impossible
    to close: its direction now comes from the boundary's continuity.
The STEP also carries the input's name (product, solid, header) instead of
"Open CASCADE STEP translator 8.0 1".

HOW CLOSE IT GETS TO THE STARTING CAD (test4, measured)
The original part has 51 faces: 25 planes, 17 cylinders, 6 B-splines, 3
cones. With 'refit.py test4.stl -a -b -c -a 0.005' you get 54 faces: 28
planes, 18 cylinders, 4 B-splines, 4 cones, and the correspondence is
almost always one to one. What still doesn't match are the EDGES: 1,028
against 129, because boundaries that don't come from an exact intersection
stay the mesh's polyline (in the CAD they are 79 lines, 34 circles, 11
B-splines and 5 ellipses). Recognizing that a chain of segments is ONE CAD
curve is the next step.

The cone, moreover, is no longer a second-class surface. Its exact
intersections with what's around it - the counterbore that flares out
(coaxial cylinder), the fillet that closes it off (coaxial torus), the wall
that cuts it (plane: circle, ellipse or hyperbola depending on the tilt) -
are all there now. Without them, a countersink's boundary stayed the mesh's
polyline and, worse, the "circle through the vertices" fallback invented
one that doesn't actually lie on the surface: the pcurves crossed, the face
came out SelfIntersectingWire and the whole countersink went back to being
fully tessellated.

HOW COARSE THE MESH IS (and why it matters)
---------------------------------------------
Tolerances aren't an absolute number: they're scaled to what the mesh
itself can actually tell you.
  - the ACCEPTANCE threshold of a facet (--tol) is the wider of the
    absolute value and HALF the facet's sag, i.e. how far its chord lifts
    off the surface found; it never exceeds the growth tolerance. A facet
    cutting an R1.5 fillet in 22-degree steps is already two hundredths
    below the real surface: demanding its vertices land within a micron
    would be asking the mesh for a precision it doesn't have, and the
    result would be leaving every coarsely-tessellated fillet in strips.
    Above that limit, though, the facet does NOT lie on the surface and
    the region is rejected: that's the boundary between "reconstructing"
    and "deforming".
  - the seed's neighborhood crosses nearly-smooth edges (20 degrees). If
    nothing is found at that threshold, or a primitive is found resting on
    fewer than six facets, the neighborhood reopens up to 32 degrees:
    between two facets of the SAME fillet the angle is just the
    tessellation step, and on a coarse mesh it exceeds 20 degrees. The
    ceiling stays under the 45 degrees of chamfers, which is the case the
    tight threshold guards against.
  - in Phase A two twin strips (the two triangles of a warped
    quadrilateral, coplanar to within a tenth of a micron but separated by
    a few thousandths of a degree) get merged: without this, every
    tessellated fillet comes out with double the faces.
  - once the search is done, two RECOVERY passes put back what the seed
    order left behind: every region tries again to grow onto the facets
    still unclaimed, and clusters of loose facets fully surrounded by
    already-rebuilt surfaces are handed to whichever neighboring region
    explains them best. These are the slivers you used to see next to a
    hole, chamfer or fillet.

SPEED (-j N)
------------
-j N worker PROCESSES (default: the machine's cores minus two, capped at
22), started at once and used by every phase that follows. Not threads:
both OpenCascade and the numpy code hold the GIL and threads gain nothing.
On the workers: the seeds of Phases B and C (both rounds), the type review,
the exact consensus and the refits of the segmentation, the fits of the
promoted merges, and the arcs' checks. Phase A and the in-solid
replacements stay on one core: they work on a shared OpenCascade
structure and must be checked one at a time.
THE RESULT DOESN'T DEPEND ON -j. The workers compute against a snapshot,
and the main process replays their answers in the sequential order,
taking one only where nothing it depended on has changed since (otherwise
it computes it again itself): the same regions, the same arcs, the same
file as -j 1 (checked on test15, test16 and test17).
On large, mostly doubly-curved parts (a 107k-triangle part of spheres and
B-splines) the time went into seeds that could never succeed: Phase B now
skips at once the neighborhoods whose normals span three directions (no
cylinder there), and the LM fits stop when they crawl instead of running
80 iterations on a patch that has no primitive; the Jacobian is computed in
one numpy pass. Phase B on that part: about 12 times faster.

ONE CAD FACE, ONE FACE OF OURS
-------------------------------
Growth starts from different seeds, and a long wall often ends up as two or
three regions with the exact same surface: in the file they become two or
three faces separated by edges that don't exist in the CAD, with the
facets neither one claimed left in between - the "slivers". That's why
neighboring regions lying on the SAME surface are merged and refitted.
⚠️ THREE THINGS THAT LOOK LIKE DETAILS AND AREN'T.
 1. The merge runs TWICE: after the seeds, and again at the end. Two pieces
    separated by a few loose facets don't even touch, and pass the first
    round unscathed: they only become neighbors after the loose facets are
    recovered.
 2. Comparing the two primitives is a FILTER, not the verdict. Requiring
    axes within 0.05 degrees makes no sense for two pieces of the same
    wall: a cylinder fitted on ten facets spanning twenty degrees has a
    poorly conditioned fit (radius and center trade off against each
    other) and an axis uncertain by a few tenths of a degree. It's widened
    to one degree and 2% of the radius, and the union's refit, measured
    with the tol_grow yardstick - already the definition of "close" that
    the regions grew by - has the final say. A real step between two bores
    (two hundredths) blows through it sixfold and stays two faces.
 3. The union must not PINCH: if the merged boundary has an inner ring
    touching the outer one at a vertex, BRepCheck accepts it in memory but
    after the STEP write the face becomes "IntersectingWires" and the part
    is no longer valid. Those are left separate.
Measured on test4 against the real CAD file: the R=3 cylinder came out
split into two faces of 10.5 and 2.4 mm2 with three planar slivers in
between, where the CAD has ONE face of 13.697 mm2. Now it's one face of
13.722 and the slivers are gone (55 faces against the CAD's 51, it used to
be 59).

THE VOLUME CEILING ALSO COUNTS THE NEIGHBORS
-----------------------------------------------
Every replacement goes through a volume check. The ceiling used to be
computed on the region's area alone, but replacing a region doesn't just
move its own face: the polygonal boundaries touching it become curves and
the neighboring faces get rebuilt along with them. A spherical cap R0.5 of
half a mm2 wedged between three faces of 1, 5 and 12 mm2 overshot by a
hair (+0.0555 against 0.0513) and stayed tessellated - while two IDENTICAL
caps, elsewhere, passed. That's exactly the "identical geometry, different
results" you see when you open the file.
⚠️ On test8 the check was rejecting 66 conversions and NONE of them by more
than four times the ceiling: it wasn't catching real errors anymore, only
good conversions. The new ceiling is a TRUE bound, not an estimate - if no
face moves more than dev, the enclosed volume can't change by more than
the touched area times dev - and it never tightens the previous one.
⚠️ AND THE VOLUME ITSELF WAS WRONG. BRepGProp's analytic volume is fine on a
whole solid, but its CHANGE across one replacement - faces trimmed by
interpolated B-spline pcurves - is off by 20-100 times the real one: an
R17.7 cap swapped for its own 25 facets (same area to the fourth digit,
vertices at 2e-7) "moved" 5.4e-3 mm3 against a true 4e-5; test8's thirty
R0.3 fillets and test9's rejections were mostly this. The change is now
measured as the flux of x.n/3 over a TRIANGULATION of just the faces that
changed, before and after (BRepMesh shares every edge's discretization
between its two faces, so the triangulated shell is watertight). It's
exact to the meshing deflection, a tenth of the tolerance, and it works on
an open shell too (the global volume had to be skipped there).

AND THEN THE ARCS (last step, --no-arcs to turn it off)
----------------------------------------------------------
Once the phases are done, the FINISHED B-Rep is examined and every chain
of straight segments is asked: are you sitting on a circle? This is needed
because the engine only rebuilds with the exact curve the boundaries whose
intersection it can compute, and leaves everything else as it was - on
test8, 4,862 boundaries reused against 328 rebuilt. So a cylinder and the
plane it emerges from were still touching along a six-segment polyline.
Measured on test8: of the 249 replaceable chains (interior vertices of
degree 2, always the same two faces on either side) 110 sit on a circle to
within a MICRON, and the radii are the ones from the drawing - R0.5 fifty-
three times, R0.3 eighteen, R0.8 eight. It's not an approximation: it's the
CAD's real edge that the tessellation had split up, and putting it back
brings the part closer to the original.
Every arc is checked on BOTH faces touching it before being accepted, and
at the end the whole part is rechecked: if it doesn't hold up, all of them
are given up at once.
  part     edges             arcs    volume
  test8    5,962 -> 5,687     51     +0.0003%   (circles from 277 to 328)
  test4   1,039 ->   819     16     +0.0033%
  test1      666 ->   548     19     +0.0038%
  test5    1,106 ->   927     10     -0.0015%
  test2    1,203 -> 1,106      6     -0.0074%
No face moves, fidelity doesn't change (test8: mean deviation from the mesh
0.00082 mm before and after, maximum 0.044).
⚠️ TWO TRAPS, both of which cost hours. (1) The SVD's frame isn't
necessarily right-handed: gp_Ax2(P, N, X) measures the angle from X toward
N x X, so using vt[1] as the Y axis, half the arcs come out mirrored. (2)
MakeEdge(circle, V1, V2) takes the arc going from V1 to V2 at INCREASING
parameter: swapping the two vertices without also flipping the circle
takes the COMPLEMENTARY arc - 300 degrees instead of 60 - which in (u,v)
exits on the other side of the surface and produces "UnorientableShape".
Since September 2026 the step asks first for the EXACT curve: when both
faces are analytic, their intersection (circle, ellipse, hyperbola, line)
is computed from the surfaces and the edge lies on both to within rounding,
not to within the mesh's noise. Only when that fails does it fall back to a
circle through the vertices - lying in the planar face's own plane, when
there is one. Rings closed on themselves (a hole's rim left polygonal
because, when the hole was converted, the plane around it was still loose
facets) become a single closed edge. Each edge's tolerance is the measured
deviation, no longer the blanket --arc-tol; each face may gain or lose at
most the crescent between the polyline and the curve; and a part that was
already invalid before this step no longer makes every arc get thrown away.
Since October 2026 a chain that takes no single curve gets a second try in
pieces (_chain_pieces): cut at its corners, then around its longest run of
vertices on an exact intersection. test13's R11.75 round met the plane along
57 segments on the exact tangent circle but for the last two at each end
(where the round meets the fillets): the whole circle was refused, and the
57 stayed. With the pieces test13 goes from 695 to about 340 edges. A piece
may not halve a face either: a lens-shaped planar sliver squashed by a
fitted circle passes BRepCheck in memory and fails it once read back.
Along a rail between two TANGENT faces (a rolling-ball fillet and its
wall) the spline leaves out the vertices where the faces' normals part by
over 1.5 degrees (_tangent_strays): a row of the fillet's facets left with
the wall puts them 30-50 microns inside the fillet, and the spline through
them waved. test13's four bore rails went from 47-66 microns off the CAD's
edges to 6, and from two pieces each to one. Should the pcurves or the
faces refuse that curve, the spline through every vertex is tried.
Since November 2026, last of all, THE SEAMS BETWEEN TWO FACES THAT AGREE
(--no-seams to turn it off). Two patches of one loft, a round and the wall
it is tangent to: both surfaces hold the facets on either side of their
border, so it runs wherever the segmentation left it - along the mesh's
edges, a tooth a facet. On test18 that was 650 mm of polyline against 100
along true creases. Those chains get the smooth curve halfway between the
two surfaces (_seam_curve), kept only where the surfaces are within the
replaced edges' tolerance of each other over all that changes face
(_seam_agree). These passes run after the last one that found an exact
curve: in the same pass a smooth curve took a run the second pass would
have made a circle of. In them the pieces a split chain left behind are
joined too (_seam_runs: line, spline, line between the same two faces -> one
curve), and a circle of 10 degrees or more is tried over the pieces beside
it (arcs_over); a circle or an ellipse is never replaced. A closed section
of test18: 785 -> 539 edges, lines 611 -> 286, 118 circles and 3 ellipses
before and after, 0.023 from the mesh before and after.

THE STEP FILE: NO PCURVES (--pcurves to write them)
----------------------------------------------------
A segment of the mesh left on a curved face has no straight image in (u,v),
so OCC writes its 2D curve as a 20-30 pole B-spline: on test13 1,160 of
them, 90% of a 3.5 MB file whose CAD original weighs 179 KB and carries no
pcurve at all. They're now left out, as CAD systems do, and the reader
rebuilds them by projection: read back by OCC and imported into Autodesk
Fusion, the parts come out with the same faces, edges, vertices and volume,
in files 3-7 times smaller. But not always: test10 read back a seam as two
free edges, and test2's four countersink cones came back valid, with the
right area, and triangulating into holes and spikes (the projected pcurves
wrapped the wrong way). So the output is read back, checked (validity,
free edges, and every face triangulated at 2e-5 x diagonal against its own
area, at two mesher settings: the answer depends on them) and, if anything
came back worse than in memory, written again with the pcurves kept on just
the faces that went wrong - all of them only if that isn't enough. Where
pcurves don't help either (test5's 4 free edges come back whatever is
written) the smaller file is kept.
The arcs step runs again while it finds something: a chain is judged with
its neighbors as they are, and passes once theirs have become curves
(test9: 42 more exact intersections on the second pass).

TANGENT JUNCTIONS AND TRUE TOLERANCES
---------------------------------------
Most edges of a machined part are TANGENT junctions: a wall running into a
corner fillet, a fillet into the floor. Three things went wrong there.
  - The circle "plane x cylinder" was built with the CYLINDER's axis as its
    normal. A fitted axis is off orthogonal by theta, so the circle stood
    r*theta off the plane (3-5e-5 mm on test5's corners) while the edge
    declared 1e-7. It's now built in the plane (off the cylinder by
    r*theta^2/2: nothing); the same for the tangency lines and the torus.
  - Nobody measured the new edge against a PLANAR neighbor (OCC projects
    the pcurve on the fly, so no deviation ever came out): now it's
    measured and the edge carries it.
  - At a G1 junction the fitted arc and the straight edge are tangent up to
    the fit's noise: the vertex sits 3e-5 off the arc, and the two curves
    cross for real sqrt(2 R gap) further on - 13 microns, far outside the
    vertex. BRepCheck says SelfIntersectingWire. The edge's tolerance now
    covers the gap over that stretch, as any CAD does (tangent_gap).
Result: "boundaries with the planes left polygonal" went from 3-38 regions
per part to ZERO; the analytic edges are the exact ones on the first try.

OPENCASCADE 8 (cadquery-ocp 8.x)
--------------------------------
Two things changed under the script's feet. The collection typedefs
(TopTools_IndexedMapOfShape, TColgp_Array1OfPnt2d, ...) are gone: only the
template names in OCP.collections remain, and the import died. Worse, and
silent: BRepCheck_Result.Status() raises TypeError, and check_detail()
swallowed it returning [] - which every caller reads as "valid". The engine
stopped rejecting broken faces, and test0, test2 and test4 came out invalid
with holes up to 1.6 mm deep against the mesh. The statuses are now read
from the single checkers (BRepCheck_Face, BRepCheck_Wire), and an invalid
shape can never come back as [] again. Both OCP 7.x and 8.x work.
Note: cadquery-ocp 8.0.1 requires vtk==9.6.2; with a newer vtk the OCP DLL
doesn't load at all ("DLL load failed").

THE TWO TOLERANCES, WHICH DON'T TALK TO EACH OTHER
------------------------------------------------------
There are two, independent, and they govern different things. Confusing
them is the easiest way to get a worse result while believing you've
improved it.

1. PHASE A'S TOLERANCE - the number after -a, or --lin-tol.
   How far the vertices of two faces can be from the common plane for them
   to be MERGED INTO ONE. It only concerns geometry that's already planar:
   it changes no fit. Default of the initial pass: 2e-6 x diagonal.

2. PHASES B AND C's TOLERANCE - --tol.
   How far a mesh vertex can be from the surface for the primitive to be
   ACCEPTED. It's the only tolerance of the two curved phases: all the
   others derive from it.
       region growth                  10 x tol   (never beyond 1e-3 x diagonal)
       curves on a region's border     2 x tol   (4 where the chords are long)
       "same surface as the neighbor" 50 x tol
       edge-tolerance ceiling         20 x tol   (--max-edge-tol)
   Default: 1e-5 x diagonal, minimum 2e-4 (1.5e-3 on a part with a 148 mm
   diagonal), and more on a mesh that is less exact than that: noise,
   coordinates cut to a few decimals (see mesh_tolerance). The ceiling is
   then 5 x tol: noise doesn't deepen the chords.

THE UNIT. An STL has none, and the lengths in this file are millimetres of
parts 30-300 mm across. A part under 20 or over 1000 across (inches, metres)
is worked on a power of two larger or smaller and written back at its own
size; the lengths you give are always the file's.
   ⚠️ WIDENING IT DOESN'T RECOGNIZE MORE: IT RECOGNIZES LESS.
   It's the opposite of what intuition says, and it's measured. test9, a
   coarse mesh (26,384 triangles over 112 mm), always
   'refit.py test9.stl -a -b -c -a 0.05', changing only --tol:

     --tol     C regions  cylinders  spheres  faces  >8 sides  mean dev    max
     0.02          97        41       15   2,444    112      0.00121 mm  0.496
     0.0015 (def) 390       304       39   1,281    139      0.00131 mm  0.150
     0.0005       413       346       20   1,594     95      0.00104 mm  0.150
     0.0002       389       342        7   1,881     94      0.00084 mm  0.053

   (dev = distance of the output's points from the mesh, over 20,000 samples.)
   At 0.02 the cylinders collapse from 304 to 41: with a wide threshold the
   curved band passes the PLANE test, gets taken as flat and never becomes
   a curved region. And the few that remain overrun past the CAD edge,
   pull in facets that don't belong to them and then the fit doesn't
   close: the whole region is lost. Peak recognition sits AROUND 5e-4, and
   below that you only lose what was fitted on noise (spheres from 39 down
   to 7, while the maximum deviation drops from 15 to 5 hundredths of a
   millimeter). You widen --tol only to accept a deliberate deformation,
   never to "catch more stuff".

WHEN A CURVE ISN'T RECOGNIZED, IT'S OFTEN THE MESH
------------------------------------------------------
On test9, 25% of the area still comes out tessellated. Looking at where:
619 of the 887 remaining faces are under half a square millimeter and add
up to 0.6% of the area (they're the engraved lettering, and there's
nothing to recognize there). The real area sits in a few large walls with
very little curvature, and there the problem is the mesh's step: a 520 mm2
band covering 11 degrees of wall is made of SIX chords and has seven
distinct vertices in cross-section. The best cylinder passes 8.3e-02 mm
from the vertices, the best cross-section circle (R 287) at 6.3e-02: the
cross-section isn't an arc, and with seven points it's indistinguishable
from anything else. Catching it would require raising --tol to 0.02-0.05,
i.e. accepting moving the wall by five to eight hundredths. This isn't
done by default: a tessellated wall in the right spot beats a smooth wall
that's been moved.

USAGE
-----
    python refit.py part.stl                  # A C A(0.005) with the CAD's faces, the default
    python refit.py part.stl --report         # the same, with a .txt report
    python refit.py part.stl -a               # Phase A only
    python refit.py part.stl -a 0.01          # Phase A only, 10-micron merge
    python refit.py part.stl -a -b            # A + holes only
    python refit.py part.stl --no-contours    # the phases alone, without the CAD's faces (refit/contours.py)
    python refit.py part.stl -a -b -c -a 0.01 # holes first, final merge at 10 um
    python refit.py part.stl -b -c -i 2       # two B/C cycles before saving
    python refit.py part.stl -j 22            # 22 worker processes
    python refit.py part.stl -j 1             # everything on one core (same result, slower)
    python refit.py part.step -o out.step     # STEP input
    python refit.py part.stl --hints part.hints.json  # with the hand fixes picked in the viewer
    python refit.py --check                   # check the environment

DEPENDENCIES
------------
    pip install cadquery-ocp numpy       (OCP, recommended on Windows)
    or conda install -c conda-forge pythonocc-core numpy

This file is only the command; the code, and what `import refit` gives, is the refit/ package.
"""
from refit.cli import run

if __name__ == "__main__":
    raise SystemExit(run())
