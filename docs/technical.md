# How Refit works — technical notes

The full technical reference (phases, tolerances, mesh repair, output details). For the short version go back to the [README](../README.md).

"Soft" reconversion of a mesh (STL, or a STEP born from a mesh) into an analytic B-Rep using OpenCascade.

The principle is a single one: **every change to the geometry is local**, is verified right away
(solid still closed, faces valid, consistent orientation, area and volume consistent with the mesh)
and is discarded if it doesn't pass the check. Whatever can't be converted stays tessellated as it
was: the output file is always consistent with the input one, at worst it's just less "clean". There
is no global Sewing and nothing is rebuilt globally.

## Getting started

### Requirements

- Python 3.14 (on Windows `refit.py` downloads it into `.deps/`: any Python 3.10+ is enough to start it)
- [OpenCascade bindings](https://github.com/CadQuery/OCP) (`cadquery-ocp`), `numpy`, `scipy`
- `numba`, `pymeshlab`, `pywebview`; `refit.py` installs whatever is missing on the first start

```bash
pip install cadquery-ocp numpy scipy numba pymeshlab pywebview
```

Works with OCP 7.x and 8.x. `refit.py` (and so the viewer) keeps `cadquery-ocp` and the exact `vtk`
it links against in `.deps/` inside the repo: downloaded on first start, updated to PyPI's latest
(checked once a day), so upgrading the system's packages cannot break `import OCP`.
`REFIT_NO_AUTOINSTALL=1` turns downloads off.

### First run

```bash
python refit.py part.stl
```

This runs the default phase sequence (`A C A(0.005)`, with the CAD's faces: see below) and writes `part.step`
next to the input. A few of the bundled test meshes are a good first try:

```bash
python refit.py test/test0.stl
```

Then check the result against the input mesh:

```bash
python tools/qa.py test/test0.stl test/test0.step
```

and, for the test files that ship with their original CAD (`test0`, `test4`, `test10`, `test12`,
`test13`), compare face-by-face against the ground truth:

```bash
python tools/cadcmp.py test/test0_original.step test/test0.step -v
```

See the docstring at the top of [`refit.py`](../refit.py) for the full guide (every flag, how to read
the report, the final arc-snapping step).

### Viewer

```bash
python viewer/server.py              # or double-click "Refit Viewer.pyw" in the repo root
python viewer/server.py part.stl     # with part.stl already open
```

opens a desktop window (pywebview: a normal Windows window drawn by the system's WebView2, the way
Tauri apps are; three.js comes from a CDN) where you pick a mesh, set the tolerances, run `refit.py` with its log streamed live, and look at
the result: input mesh, converted STEP and, when there is one, the `<name>_original.step` CAD
(beside the mesh or in an `_original` folder there), side by side. Faces are coloured by surface type (the triangles still left from the mesh in yellow), the
B-Rep edges can be coloured by curve type, "Triangles" draws on a conversion the triangles of the .stl it was made from,
hovering a face shows its type, radius or angles and
area, and the panel compares face and edge counts with the original CAD. The command it runs is
shown in the page and is exactly what you'd type; the line under it warns when the output file
already exists and will be overwritten. `--browser` shows the same page in the default browser
instead (that's also the fallback without pywebview), `--serve` only runs the local server; in the
browser, files dropped on the view are copied into `viewer_uploads/`.

**Hand fixes.** Where a face came out in pieces - a round rolling along a curved edge in strips of
cylinders, tori and little B-splines, a loft, a blend no rule found whole - the user can say what
it is. **Fix faces** (E) on the STEP (a STEP opened on its own hands over to the mesh beside it,
the STEP as that one's output): a click picks the face under the cursor and grows across edges
where the faces are tangent (within 30°) into the pieces like it: faces of a similar curvature
(within 2.5x: the round's strips, not the wall or the bore it rounds), the mesh triangles left
between them, never a face twenty times bigger than the pieces so far; from a plane, only the
pieces of that plane. Shift+click adds or removes a single face, Shift+drag paints them in (or out,
from a face already picked); while picking only the pick is coloured, the menu docked under the
toolbar. Then one of Auto, Plane, Cylinder,
Cone, Torus, Sphere, Tube or Free-form: the page previews the quadric's size and how far the
triangles' corners stand off it, and the choice goes to `<name>.hints.json` beside the mesh -
`{"refit_hints": 1, "groups": [{"type": "torus", "points": [[x, y, z], ...], "areas": [...]}]}`,
one point per input triangle under the picked faces (its centroid) and that triangle's area, so it
holds for every later conversion of that mesh, not just the one it was picked on. A few triangles
of another face left inside the pick (at most 5% of its triangles and 2% of its area) go with it.
**Build** runs the conversion with `--hints`: each Phase C takes the facets the group covers (half
of each facet's area at least: Phase A merges a plane's triangles into one facet, and a lone
triangle of a plane in the pick isn't the whole plane), fits them as the type chosen (Auto: the
simplest quadric holding the vertices within twice the tolerance, else free-form; Free-form and
Tube widen the tolerances step by step until one patch holds; a closed ring - a round all round a
hole - doesn't lay flat in one sheet, so a free-form patch or a tube on it is fitted on each half
of the ring, two faces, while a quadric goes round whole) and converts it first, its facets taken
from the regions the seeds made - what those kept outside the group stays theirs, in pieces if the
pick cut them. The engine's sag and polygonal-edge limits follow the surface the user chose, up to
5 edge tolerance ceilings off the facets (`HINT_MAX_DEV`; the page warns before Build): past that
the group is refused - better tessellated than deformed (a torus picked over 27 faces of `test15`
missed them by 6 mm). Validity, closure and volume are checked as for any face, and a group the
engine refuses goes back to what the segmentation had made of it. On an STL that tells its CAD's
faces a hand fix is one face more, over what the file says; a refused one gives its triangles back to
the file's faces and the conversion starts over (five old fixes of `test15`, three of them refused,
made 608 faces of its 88 when their triangles were left to the segmentation). The log ends with one line per
hand fix, and the page shows them built or refused. On a closed section of `test18`'s window, the
r 1.2 round along the bottom of the window (17 faces, 2,008 triangles) picked as Free-form: one
B-spline face, its vertices within 2.5e-3 mm, and 228 faces in all instead of 235 (qa 0.047 mm).
The whole round all round the window (one click: 26 faces, 4,150 triangles) as Free-form: two
B-spline faces, 211 faces in all (qa 0.049 mm) - but the round's straight runs were exact
cylinders and one bend an exact torus, and their circles went into the B-splines with them (99
circles -> 60): what is already exact is better left out of the pick (Shift+click).

## Mesh check (STL input)

Before anything else the mesh is checked: triangles with a repeated vertex or zero area, duplicate
triangles, holes, non-manifold edges and vertices, inconsistent winding, self-intersections, separate
pieces (bodies, or internal cavities: a piece of negative volume inside the body becomes a void of
the solid, as in the CAD's `BREP_WITH_VOIDS`). The defects that would break the conversion are
repaired with [MeshLab](https://www.meshlab.net/) through `pymeshlab`, one filter per defect and never
by remeshing, so the vertices of a CAD export stay exact:

- zero-area triangles with a vertex on their side: flipped with the neighbor (no crack); strips of
  them (a zero-width sliver the exporter tessellated as a fan of flat triangles, which flipping
  can't take away) removed and the crack zipped, the triangles on both sides split at each
  other's vertices (`test14`: 441 free edges → 11);
- triangles so thin that OpenCascade drops them from the shape without a word (the sine of their second
  corner below 1e-7): treated as zero-area ones, or each leaves a hole of 3 edges;
- bodies that touch (an edge shared by four triangles, as in the SketchUp model of a shovel whose ribs rest on
  its blade): the wall between them removed, both its sides, and the rest joined into one solid; bodies
  touching along an edge only come apart. In such a mesh, vertices a rounding apart are made one first, then
  those within 1e-4 diagonals (never farther than its shortest side is long), and a side with another body's
  vertex on it is split there, both its triangles: the two sides of a wall needn't share their vertices (the
  shovel's faces after Phase A: 7,433 → 4,051). Where their triangles cross as well, both sides go and what one
  has past the other is cut anew between the vertices there are, its rim untouched (its last 123
  self-intersecting triangles → 0, the two round corners at the back exact cylinders again).
  Removing one triangle of each pair, as before, left 162 open edges in a mesh that has none;
- duplicate triangles left: removed; a pair folded onto its own reverse goes whole (`test20`: taking one of
  the two left a hole of 4 edges), while two bodies that touch on a triangle both keep theirs;
- non-manifold edges and vertices left: vertices split (nothing moves);
- inconsistent winding: re-oriented coherently;
- holes up to `--close-holes N` boundary edges (default 10): closed; bigger ones stay open;
- self-intersections: only reported (repairing them would move the surface).

`--no-mesh-repair` only checks. Without `pymeshlab` the check still runs (numpy) and the defects
are reported but left in.

## Phases

- **Phase A** (`-a`): merging of coplanar faces and collinear edges.
- **Phase B** (`-b`): circular holes — cylindrical walls closed 360°, concave, with edges that are
  exact circles.
- **Phase K** (an STL whose triangles are in the order its exporter wrote them): the file tells the CAD's
  faces (`tools/stl_order.py`, below), and each is converted as the one face it is instead of being
  looked for. No phase merges or grows anything across the border of two of them. A face goes on the
  plane, cylinder, cone, sphere or torus its vertices lie on, to the file's precision, or within 5 µm
  where the CAD approximated its edges: a cylinder rather than a cone whose taper is the rims' noise,
  at the round radius that holds the vertices as well. Any other face is one B-spline sheet over its own
  triangles, holes and all (`fit_sheet`: laid out on its mean plane, by the screw that sweeps a
  thread, conformally, on a rectangle, or by the screw less the drift of its profile, for a fillet along a
  spiral (`test21`: one in 69 pieces → 1, the part 645 → 574 faces), fitted by least squares on ever finer grids); the curves of its border
  between the vertices are data too, the same ones for the face across, so that its edges come out as
  curves, and so are the long sides of its triangles where it would leave them (a fillet of `test15`, 22 mm
  long, 0.14 → 0.014 mm). A face refused on its quadric, or on such a sheet, is tried once more on one held
  at its vertices alone. Phase C is left with what the engine refused. The seam of a face going round lands where
  the vertices of its two rims face each other, not only where a neighbour ends (`test12`'s two ø3.4
  holes and `test11`'s ø5.4 bore, planes until then). At the end a border with no corner on it is
  taken too, a straight one in pieces becomes a line, a fitted circle passes through its two ends (or
  the STEP reader closes the gap with an edge a micron long, and the face can't be triangulated). A
  file that reads back with a broken face gets its arcs again without the ones on that face; not valid
  even so, the faces are looked for in the geometry, as for any other mesh. Against the CAD, before
  (the faces the first conversion had cut hinted to a second one) and now:

  | part | CAD faces whole | output faces | visible polylines | time |
  | --- | --- | --- | --- | --- |
@@TABLE@@
- **Phase C** (`-c`): fillets, chamfers, countersinks, spotfaces, corner spheres, bosses — every
  region of facets that sits on a cylinder / cone / sphere / torus gets replaced by the analytic
  surface. Where no quadric describes the surface, the region is rebuilt with a B-spline.
  A fillet along a curved edge that the tessellator cut into strips (each strip alone looks like a
  cylinder or a cone) is merged back into one torus when the torus explains the strips better
  than their own cylinders did. The walls of an extruded outline — a sketch with splines, embossed
  or engraved text — become one surface swept along the extrusion direction: a cylinder when the
  profile is a circular arc, otherwise a B-spline profile. Half an exact ellipse, standing up where it
  meets a straight side, goes whole too (a SketchUp shovel's 130 slot ends, 7 facets or more each: with the
  walls above, 1,285 → 680 faces in one pass). A band that doesn't take one profile is
  cut where its curvature jumps (the end of a fillet, the corner between two curves), and a spline
  wall the seeds had already cut into a few osculating cylinders is taken whole again when one
  profile holds it (`test9` 1,062 → 954 faces, `test8` 479 → 468). Stretches tessellated so
  coarsely that the mesh doesn't say where the curve runs stay planar, and so does a face Phase A
  already made planar that meets a couple of slivers of the round along its rim: a merged polygon
  carrying twenty times the area of all the other strips together is the face, and the band is
  tried without it (`test14`'s 485 mm² side, a plane in the CAD, had become an 8×4 B-spline; any
  strip four times bigger took ten good bands off `test9`'s spline walls). Where a free-form band runs
  into a round it's tangent to, the facets along the contact line sit on both: one with more sides
  on its neighbour than on its own region, and on the neighbour's surface, goes over to it (`test4`:
  no more notches at the ends of the chamfer bands, edges 137 → 126). Every facet is a chord of
  the surface under it: a region whose facets sag below its surface further than the mesh's own
  chords ever do (measured on the regions that fit exactly) has the wrong surface - a sphere
  standing over a flat disc - and is rejected, or only the facets that don't belong are left out.
  Some exporters cap the angle between chords rather than their sag, and there a bigger radius sags
  deeper: the sag per mm of radius is measured too, on the exact regions of the largest radii, one standing
  alone half again above the others left out
  (`test16`: 10° chords, its r 18 rounds sag 0.07 mm where its fillets sag 0.01; 1,581 → 1,170
  faces), and a region may also sag 1.5 times what the exact regions of a similar radius do, cones
  included (`test17`, from OpenSCAD, whose chords have a fixed length: 3,078 → 2,643 faces). A band swept along a direction checks its fit inside every big planar polygon it takes
  in, not just at its centre (`test16`'s 25 mm handle underside came out a wavy B-spline, 0.4 mm
  between its checks, and read back broken). A constant-radius fillet between two
  curved walls (a hole meeting another hole, whose width changes all along) is rebuilt from the
  two walls and the ball rolling between them, as one B-spline face whose edges follow the ball's
  contact lines; the straight and circular pieces of the same chain become the exact cylinders and
  tori the ball sweeps there, and each fillet ends where its ball leaves the walls' facets. A facet
  left over at a fillet's corner, wedged among faces already found, joins the fillet when its
  vertices are on it and its middle sags no deeper than a chord of the ball does; a fillet that then
  fails to convert is converted without it (`test13` reproduces all 57 faces of its CAD one to one, and has no others; `test8` 468 → 463
  faces).
  A thread is a profile swept by a screw motion, which no quadric and no extrusion describes: its
  flanks used to come out as hundreds of small cylinders, spheres and loose triangles. The screw is
  found from the facets' normals (a screw's velocity is tangent to every surface it sweeps onto
  itself, so one least-squares eigenvector gives axis, point and pitch), refined on how the
  vertices of every turn fall onto one profile, and each straight piece of that profile becomes
  one face: a B-spline swept along the helix for a flank, cylinders cut into pieces of at most
  300° for a crest or a root (`test15`: an internal thread of 4.4 turns, pitch 2.14 mm, two faces
  where there were 190 regions and 3,400 triangles, 1,431 → 795 faces; `test17`: the lid's 1/8"
  thread, 2,642 → 1,730 faces). A rounded crest or root is a circular arc of the profile, swept the
  same way; a flank takes the triangles wedged in its rim whose corners are all on its sweep (taking
  only those standing on a row left a sawtooth rim that touched itself at every vertex, and the face
  was invalid); a 300° piece of crest or root cylinder that is refused (a helical band went 354°
  round with its facets' width: "ambiguous angular coverage") gives way to its halves (`test14`'s M10 nut, pitch 0.907 mm, 42,000 triangles: on the hole cut
  out of the part, 5,515 → 3,735 faces, its flanks from none to almost all converted).
  The profile is then cut once for the whole thread, not strip by strip: in screw coordinates every
  vertex of every turn falls on one curve, the radius a periodic function of the position along the
  pitch, and the fewest straight pieces and arcs that hold it within `tol_fit` are its faces - the
  way the CAD drew it. Each stretch of the pitch is represented by its densest row of vertices (the
  turns pile up on it, strays from a run-out or another feature don't), arcs go up to a fifth of the
  pitch (a wider "arc" is a line and a rounding taken together), a line is preferred to an arc, a
  piece takes the tangent rows it shares with its neighbours, and two pieces with no row between
  them are joined by the straight piece between their ends (a flat crest has rows only on its edges).
  Cut strip by strip, `test14`'s G1/8 Whitworth thread lost half of every root to the flank's
  strip, where straight segments took it as chords; cut once, its six pieces come out as in its
  CAD (crest arcs r 0.1249, flat crest, flanks at 27.5°, root arc r 0.1245 - 0.137 of the pitch,
  Whitworth's). A piece of a turn is a band too (from 45°): the profile is proven by the whole
  thread, and this one runs into a pocket for eight turns, 0.24 to 0.83 of each left. The cut once
  is kept when it puts more facets in the thread's bands than the strips do (`test15`'s V thread:
  the same two flanks either way). On a closed 4-turn section of `test14`'s thread: 1,183 → 245
  faces, polyline edges 2,887 → 697, mean distance from the CAD 0.0049 → 0.0036 mm (maximum
  unchanged, 0.038), valid.
  A tube that is no quadric - a loft narrowing along its axis, its sections ellipses on tilted
  planes - used to come out as dozens of osculating cylinders and cones, each a strip of a few
  degrees. Strips that touch, with nearly parallel axes and similar radii, going round a common
  axis, are rebuilt as one B-spline in the tube's own coordinates (the angle around the axis and
  the height along it), every facet it keeps held within its own threshold: refitted while the
  facets it can't hold are let go, then grown over the ones around it it does hold (`test15`: the
  sharpener's guide arm, 140 strips and 5,600 facets, one face; 795 → 545 faces, deviation from
  the mesh 0.018 → 0.010 mm).
  OpenSCAD writes circles as regular polygons, every corner exactly on the circle: the flat sides
  are chords, and where another body cuts them its vertices lie on the chord, under the circle. A
  flat facet whose plane holds two generators of a cylinder or cone, with its two extreme vertices
  on it, none outside, at most 15° wide and none deeper than such a chord sags, belongs to it. A
  region whose vertices are exact and whose widest facets are several and all as wide proves its
  own sag, and may sag half as much again (tori too, around their axis and around the tube). An
  ASCII STL is exact only to its digits - OpenSCAD writes six, 21.4919 - and that is the precision
  the exact-vertex tests use there. A surface going (almost) all the way round whose boundary isn't
  two rings, or whose seam finds no vertices in line on both rims, is converted in pieces around
  its axis, and torus strips found only late are merged once more at the end (`test17`: the boss
  wall, its rounded rim, the bore and the bowl; 1,730 → 940 faces).
  Some exporters tessellate an edge shared by two faces twice, each face with its own steps, and
  make the mesh conform by dropping one side's points onto the other side's chords: those
  T-vertices lie on a straight line between two neighbours, inside the curve by the chord's sag.
  Where that line is the chord of an arc (the polyline bends the same way at both its ends) and the
  vertex stands off the arc by more than the tolerance, the fits and the vertex checks take the
  chord's far end in its place; the facet's own shape is still used to measure a free-form patch's
  sag (`test16`: the r 4 round along the handle, 55 mm strips all ending on such points, was 13
  planes and 2 cylinders of the wrong radius, now one face; 1,202 → 813 faces. `test15`: 545 → 390,
  `test17`: 940 → 931). A sphere's seam is put behind the face rather than through its middle, and
  an arc that would cross a neighbouring edge just past their shared vertex - a needle between two
  nearly tangent arcs, hidden in memory by the vertex's tolerance - is left a polyline: both came
  back invalid from the STEP file. On a curved face the pcurves are asked the same in (u, v): on
  `test18`'s window the r 1.2 round, once merged, ends in a needle between a cylinder and a patch it
  meets almost tangent, and the curve where they cross wandered over the needle's other edge 1.6 mm
  from their vertex - valid in memory and read back, but the mesher, given a wire crossing itself,
  left a corner of the round uncovered at the patch's far end, 0.50 mm off the part. Refused, the
  chain is cut and its pieces away from the needle still become curves. There a crossing inside
  the vertex's tolerance doesn't count: `test8`'s ellipses on r 0.5 rounds meet a line at both
  ends, nearly tangent, and cross 3e-4 from the vertex (tolerance 9.6e-3) - read back valid and
  meshed; refused, 7 of its 17 ellipses went.
  Where rounds of different radii meet (`test16`'s r 4 along the handle running into the r 2 along
  the scoop's rim), the CAD fills the corners between them with patches of its own: free-form,
  folding over 90°, bounded by a dozen pieces of round, their facets on none of their neighbours. A
  group of loose facets no single B-spline holds is filled the way a plate is, once everything
  else has taken its facets: flattened (onto its mean plane, or conformally when it folds), a
  coarse spline through its vertices, the rest a polyharmonic interpolation (r⁵), sampled densely
  and fitted by the sparsest B-spline keeping the vertices within the tolerance, the facets within
  what the rounds around them sag and the engine's cap on the sag, and the normals with the
  facets; a group that doesn't hold is cut in two across its length and each half tried again,
  and a piece the engine still refuses is cut again there. A free-form patch over a whole smooth
  section that the engine refuses gives way to the regions it had replaced (`test16`: 788 → 660
  faces; `test17`: 866 → 733; `test15`: 388 → 390 faces, deviation from the mesh 0.014 → 0.010 mm).
  Weak regions - not exact (a surface exported exactly sits on its vertices to a few hundredths of
  the tolerance), small or a few degrees wide, or free-form already - that meet across a smooth
  edge are merged when one such filled B-spline holds them all: the strips of osculating
  cylinders, cones and little B-splines a loft, a variable-radius round or a round rolling between
  two lofts break into become one face, and a junction where the curvature jumps stays as it was
  (a merged face the engine refuses gives way to its pieces). Where the vertices come in rows - a
  CAD tessellates a round along a gently curved edge with its cross-section cut finely and the rows
  millimetres apart, long facets between them - the interpolation doesn't follow the facets: across
  a 3.5 mm gap between two rows of `test18`'s r 1.2 window rounds it swung 0.16 mm off facets that
  sag 0.009, and two strips of the same round, each an osculating cylinder, never became one face.
  There, when no interpolation holds, the spline is fitted to the vertices and, with a twentieth of
  their weight in all, to points spread over the facets themselves, kept on the same terms
  (vertices within the tolerance, the facets' inner points within what they sag, normals with the
  facets); a patch that held already is the same. Only there: slices of one round - quadrics all,
  their section radii within a twenty-fifth of their median (a cylinder's radius, a cone's where
  its facets are, a torus' tube, a sphere's; `test18`'s within 2.2%, while within a tenth
  `test11`'s exact r 3 cylinder and a 4-facet r 3.35 piece beside it made a patch and three
  ellipses went) - whose vertices come in rows (the widest gap from a facet's
  inner point to the nearest vertex six times the vertices' spacing or more: 6 to 14 on those
  rounds, 1.5 for the median region). Such unions come last, after every merge the interpolation
  holds: tried from the first step, they took pieces that were no round's - `test17`'s fans under
  the slots (cylinders r 10 and r 22-24 of three to thirteen facets on the r 21.5 wall) and the
  r 2 slices at a slot's end before its U round had gathered them - and each became a B-spline of
  its own: the U in two faces, the slot's lower contour in a dozen slivers (348 faces on 3/11, 380
  after; 284 with the order restored, deviation unchanged, the 13-part suite identical). Everywhere, it held unions the interpolation had refused for
  good reason - a round against a flat, the curvature jumping across - and exact pieces went
  (`test8`: 452 → 384 faces, but 38 more polylines, 33 circles and 7 ellipses fewer; `test6` 4 mm³
  of volume). And the rows no farther apart than sixteen spacings: the gap between a round's rows
  grows as the square root of its spine's radius, and past that the spine is straight - a CAD's
  exact cylinders along straight or polygonal edges, their vertices on their end circles
  (`test4`'s r 3 and r 5; `test8`'s r 0.5 pieces, 19 to 95 spacings apart; `test16`'s r 1 ones, 100
  to 680), which went into patches otherwise (`test8`: 9 ellipses gone; `test16`: a sphere beside
  them refused, 801 → 837 faces). On a closed section of `test18`'s window (11,164
  triangles): 260 → 235 faces, valid, polylines 995 → 926 mm in all (between curved faces 300 →
  309, between a curved face and a plane 320 → 290), 0.050 and 0.048 mm from the mesh (0.019 and
  0.057 before, the worst now where a merged patch meets the section's cut); 9 short edges a
  quadric piece met as a circle are polylines along a patch now, 4 of them on the cut. A face
  going all the way round whose seam is a path of mesh edges, slanting, can cover a strip of its
  surface twice once its neighbours' edges are in: valid to BRepCheck, its tessellation inside the
  part; it is tessellated as it sits and, if it strays, built in pieces round the axis; a
  neighbour's new edge gets its
  pcurve on such a face by the face's own u at the edge's two vertices. A torus whose vertex rows
  round its tube have one gap far wider than the others (two rounds at the ends of a wall, read as
  one barrel through both) gets no allowance for a big radius's sag, and the facets it isn't the
  chord surface of are converted as the cylinder or cone they lie on (`test16`, Autodesk exporter:
  995 → 874 faces, deviation 0.39 → 0.058 mm; `test17`, TurboCAD: 1,195 → 1,131 faces, 0.54 →
  0.095 mm; `test18`: 1,307 → 1,212; `test9` 931 → 896, `test15` 390 → 381).
  A big polygon from Phase A has all its vertices on its rim, and lies on any surface through
  that rim: a facet of five vertices or more whose normal is 45° off the surface's at its vertices
  is no chord of it. A region whose surface misses the facets it keeps once those that aren't its
  chords are left out is fitted again as a cylinder or cone on them, the facets it doesn't hold let
  go, three times (`test17`'s flange wall, an r 50 cylinder two millimetres tall, came out of the
  seeds as the r 50 sphere through its two rings, with the foot's whole flat face in it). And every
  group of loose facets left at the end that is curved - small polygons whose vertices are off one
  plane - is filled too, held to the mesh's own chord sag, not only those of the smooth sections no
  single B-spline holds (`test17`'s eight windows blend into the bore's floor round in sections a
  plane owns: 200 loose triangles). `test17`: 1,131 → 657 faces; `test18`: 1,212 → 766; `test16`
  874 → 864; `test8` 457 → 452.
  The automatic tolerance is the mesh's, not only the bounding box's. Before anything is fitted
  `analyze_mesh` measures the mesh read (`read_stl`, one log line): its diagonal, the median side of
  its triangles (density), what its coordinates round to (`coord_eps`), the share of its smooth area
  that is cut flat, and its roughness - how far a facet's far vertex stands off the plane of the
  facet next to it over the flattest quarter of that area (zero on a CAD mesh: 35-80% of the test
  parts is flat; 0.6 times the noise on a noisy one). `mesh_tolerance` starts from the size's
  (`size_tol`: 1e-5 of the diagonal, the 0.2 micron floor no more than 1e-4 of it, so a file in
  metres is the same part) and corrects it: up to 5 times the roughness (within 5 times the
  size's), down to an eighth of the median side, and never below 4 times the coordinate rounding.
  The factor (`TOL_FACTOR`, passed to the workers in `REFIT_TOL_FACTOR`) applies to every automatic
  tolerance (`auto_tol`; `--tol` overrides it). On the test meshes it is exactly 1: on nine parts
  read off the geometry 0.7, 1.4 and 2 times as much reproduce 293, 294 and 294 CAD faces where 1
  reproduces 298, so a clean CAD mesh keeps the size's.
  A file can also have cut its coordinates to a few decimals, binary ones too, and then its curved
  faces are off by that much while the flat ones along the axes stay exact: no roughness to read.
  `_decimal_grid` finds the step (all the vertices lie on it: at most 31% do on the test meshes).
  From either, noise or rounding, comes `MESH_ERR`, how far off its surface a vertex is, and where
  the file tells the CAD's faces each is recognized by it. Before, a cylinder with 0.5 microns of
  noise was never one within float32 and came out a B-spline. The edges' ceiling is then 5
  tolerances instead of 20: noise doesn't deepen the mesh's chords. CAD faces reproduced one to one,
  before → now, on copies of `test0` (82 faces), `test10` (142) and `test13` (57):

  | copy | `test0` | `test10` | `test13` |
  |---|---|---|---|
  | noise 5e-4 mm | 37 → 68 | 75 → 132 | 20 → 53 |
  | noise 2e-3 mm | 34 → 49 | 64 → 84 | |
  | 3 decimals | 56 → 66 | 108 → 134 | 39 → 55 |
  | 2 decimals | 39 → 48 | 49 → 83 | |
  | in metres | 48 → 82 | 92 → 132 | 21 → 55 |

  On other seeds of the same noise 452 of 505 against 240, in half the time, `test10` standing at
  most 0.004 mm off the mesh instead of 0.027. Where the file doesn't tell its faces (the triangles
  shuffled, `test4`; three seeds each) 693 of 825 against 680, in 905 faces instead of 1,173.
  The last row is the unit. An STL has none, and the lengths in `refit.py` are millimetres of parts
  30-300 mm across: in metres the last Phase A's 0.005 is 5 mm. A part less than 20 or more than
  1000 across is worked on `UNIT` times its size, a power of two (exact in float32), and written
  back at its own; the lengths given on the command line and in a hints file are the file's.
  A line or a circle put on a region's border has to hold its vertices within twice the tolerance,
  what the arcs' phase asks too (it was four times): the mesh has them on the true curve to float32,
  and the wider yardstick made a hundred arcs of odd radii, 2-6 microns off, out of spline outlines
  (`test8`'s letters, `test2`, and on `test9` a "circle" lying on a wall of r 404). It stays four
  times where that is under a fifth of the chords' own sag (`_curve_tol`): there the alternative is
  the polyline. On 25 parts the same 6,677 faces in the same time, 221 polyline segments fewer;
  edges more than a micron off the CAD's: `test0` 10 → 4, `test10` 5 → 2, `test13` 15 → 13.
  What the mesh is exact to, and how deep its chords sag, doesn't depend on the tolerance asked.
  The tapered hexagonal hole of `test12` cut out on its own (`test/test12_foro.stl`, 69 mm across)
  gets by default a tolerance of 6.9e-4 mm where the whole part has 1.55e-3, and came out with 1,103
  faces where the same triangles inside the part give 449: a twentieth of that tolerance is two
  steps of the STL's float32 at those coordinates, so the part's exact cylinders no longer counted
  as exact. "Exact" is now a twentieth of the tolerance or four float steps at the surface's
  coordinates, whichever is more, wherever the script asks. The mesh's chord sag is measured on
  those regions, and an exporter holds its chords to a sag *and* to an angle: the hole's r 0.2
  rounds turn 15° a facet and sag 1.7e-3, its one r 5.2 cylinder turns 6.7° and sags 8.8e-3 - the
  chord tolerance, which only a large enough radius can show. Among a dozen small rounds that one
  region was dropped as an outlier (three times the 90th percentile) whenever one round more
  counted as exact, and the reference fell fivefold; a sag is now kept whenever its chord turns
  less than the others do (an outlier is a facet that isn't a chord, and turns more). An edge left
  as the mesh has it may stand off its new surface by what a facet may sag below it, even when
  the part's size gives a lower ceiling (small part, coarse mesh). A B-spline patch the engine
  refuses at its edges - a wall of fine strips ending on a rim cut in 2.6 mm chords took 14×23
  poles to hold its vertices to 6.9e-4 and swung 0.08 mm off the rim's chords, which lie 0.013
  off the wall - is fitted again held, weakly, along every side of its facets, at points no
  farther apart than the facets' own spacing (the first fit sees three midpoints a facet), then
  on the facets themselves, and last without the few facets whose vertices that fit can't reach:
  eight of 403 in the corner where the round to the next wall begins, a bend of 0.7 mm radius
  that isn't the wall's (only then: given to every fit, the side points changed which pieces were
  left around the patches of `test16`, and two exact r 1 tori went into a patch - four circles
  fewer, 0.036 mm from the mesh for 0.024). And the band of big triangles a coarsely tessellated wall ends
  in along its rim - two rows of vertices 3 mm apart, which no seed, fill or merge can take on
  their own - is fitted in one patch with the free-form face it lies along, by interpolation or on
  the facets themselves; that fit, once the facets have given the shape, is done again with their
  points moved onto the surface found, so that the vertices pull it within the tolerance (9.6e-4
  → 5.7e-4 at 15×21 poles). A small cylinder or cone (under 12 facets) is fitted again with the
  loose facets around it that lie near it, and keeps those the new surface holds: the sixth of
  the hole's r 4.5 corner rounds had started as a cylinder exact on four long facets, the five
  beside it 5e-3 off that cylinder stayed out, and the engine refused a region of four facets
  among loose ones (`test8`: 452 → 446 faces, same circles and ellipses). The hole alone, default
  tolerances: 1,103 → 505 faces, its six walls one B-spline each and its six corner rounds one
  face each, 0.027 mm from the mesh before and after.
  A swept band also runs through a sphere or torus that isn't exact, one facet wide and made of
  flat strips only: the inner walls of `test15`'s engraved "8" and degree sign, closed loops of
  strips 1 mm tall, had been read as the spheres through their two rims (r 1.93 for rims of r
  1.87), 0.065 mm off the strips halfway up and refused at their edges - three loops in seventy
  planes. `test15`: 299 → 232 faces, small planes 105 → 39, 0.008 mm from the mesh before and
  after.
  Only the facets the patch would take can make a plane own a section: on `test17`'s slots the
  section of a shoulder (where the slot's r 1.5 round turns) held three big triangles of the r 21.5
  wall it is tangent to, the biggest 26% of the section - "a plane" - and the shoulder was left to
  tori merged late into a stepped spline, while its mirror twin, whose triangle was 25%, became
  one patch. The wall's cylinder straddles the section and the patch leaves its triangles out.
  A piece of a chord is still under the circle: a flat facet with two vertices on a cylinder and
  the others inside it, each ten tolerances deep at least and no deeper than a quarter of what the
  cylinder drops over its distance to the nearest vertex on it (L²/4r), is a chord of it - a round
  tangent to the cylinder drops far faster and keeps its rows. `test17`'s 47-sided r 21.5 wall
  meets the flange in a ring broken by the window blends' feet, 0.02-0.045 inside the circle; its
  windowed half was left to tilted "cylinders" r 16-31 across three strips and a B-spline. Where a
  cylinder region has three such chords - beside it, or past the facets the growth stops at - it
  grows through vertices as deep as its widest chord sags, and is fitted on the vertices of its
  chords that lie on it (with the chords' inner points the r 21.5 wall came out r 21.4989-21.4997
  from pass to pass, its corners a tolerance outside, and the region swung between 67 and 258
  facets). The mesh's chord-sag reference leaves a big sag out only if it also stands alone, half
  again the next one down: `test17`'s two big rounds, 0.050 and 0.063, sat just under three times
  the 90th percentile, and two small spheres more or less put the reference at 0.023 and the part
  at 989 faces. `test17`: 657 → 619 faces (deviation 0.096 → 0.067 mm); `test18`: 766 → 623 (0.028
  → 0.025); `test16` 864 → 863; `test15` 383 → 391; the CAD comparisons unchanged.
- **Filled patches on thin strips.** `test18`'s leg rounds come out of the seeds as strips of
  osculating cylinders (r 1.2 to 6, 20-80° each) whose facets run 1.6 mm along the leg and 0.07
  across, and no merge held: the filled patch's grid, its margin and its sampling step were sized
  by the median edge, 1.6 mm across a band 0.86 wide, and the samples off the band, where the
  interpolation runs wild, outweighed the data (3e-2 off at a tolerance of 7.7e-4). Past a 3:1
  spread the grid now follows the facets' spacing in each direction, and a strip that still doesn't
  hold on its mean plane, where it lies bent, is laid out conformally and tried again (2.8e-4).
  `test18`: 623 → 549 faces; `test17`: 619 → 589 (deviation 0.095 → 0.057 mm); `test16` 863 → 855;
  `test15` 391 → 383; `test9` 896 → 891; the rest and the CAD comparisons unchanged.
- **A coarse wall's notches, its holes.** At the flange, `test17`'s 47-gon wall ends in fans of
  long strips running down to the window blends' feet a few hundredths inside the circle, too
  shallow for a partial chord: the seeds covered them with three- and four-facet cylinders r 10 to
  27 and tori, or left them loose. On a cylinder that is a coarse polygon and goes half round at
  least, a neighbouring facet, loose or of a region under 16 facets, with no vertex outside, none
  deeper than the widest chord, two on it, its normal the wall's at its middle, and two sides or
  more on the wall already (a notch), goes over to it, without a refit. Taken one side at a time,
  the facets ran up the window blends' rims: 50 faces fewer, but some forty circles and ellipses of
  the wall's boundary became staircases of chords, and the boundary matters more than the count. A
  face going round can also have holes besides its two rings (the loops that go once round the axis
  are the rings, the others holes, their pcurves unwrapped into the rings' period). (Tried: a
  free-form patch's rim ceiling raised to the mesh's chord sag - 33 faces fewer, 9 circles fewer.)
  `test17`: 589 → 571 faces, the most circles and the fewest polyline edges between curved faces of
  any version; the rest unchanged.
  Nor a round's facet: a round leaving the wall tangentially has facets a few hundredths inside it
  with the wall's normal, and the top of a window arch lost two of its blend's to the wall, a knee
  of another one a third - notches in the arches' contours. A chord of an extruded wall runs along
  it (the one this is for, 37.6 mm), a round's facet doesn't (0.27-0.56 mm): a facet is taken only
  if it spans along the axis at least as far as the widest chord is wide. `test17` 489 → 480, the
  arches smooth again, the rest unchanged.
- **Latitude bands of a coarse round.** `test17`'s bore floor round (R8.5 r2, OpenSCAD's
  rotate_extrude in 47 sectors) came out as four spheres r 10.5-14, each exact through its two
  rings, and the strips between them: with 18 degrees between bands they don't meet tangentially,
  and two spheres were only merged when they were the same sphere. Two spheres with different
  centres are now tried as one torus, its axis the line through the centres, and kept only if the
  torus holds every vertex to a tenth of the tolerance (spheres r 29 and 40 osculating a free-form
  blend made tori within the tolerance and 0.09 off the part between the vertices). The torus then
  went round a window blend's island in a figure eight, and the file split the ring at the vertex
  into an outer wire and a hole touching it (InvalidImbricationOfWires): off the planes, axial
  surfaces and free-form patches a figure eight counts as rings touching, and the facets at the
  vertex go. `test17` 571 → 537, `test18` 549 → 517, `test16` 855 → 809 (deviation 0.053 → 0.024),
  `test15` 383 → 360 (0.012 → 0.008), `test6` 90 → 88; fewer polyline edges between curved faces
  everywhere, the CAD comparisons unchanged.
- **Slits and holes in free-form patches.** `test17`'s window bottoms came out as B-splines with
  thirteen holes in them (planar triangles of 0.01-0.1 mm2, and two B-splines of 0.3 mm2) and
  edges notched facet by facet, two patches meeting along a saw-tooth: loose facets their stage
  never handed them. Last of all, each free-form patch takes the loose facets with two sides on it,
  the loose islands beside it (bounded otherwise by big quadrics only: three rim facets between a
  window bottom and the wall, one side on each, stayed a grey triangle; bounded by any region, a
  bore-floor plane came out unmeshable) and the small patches (40 facets at most) it encloses,
  and the facets of the
  free-form patch next to it with two sides on it, if that one stays in one piece; only where its
  surface as fitted already holds them (every vertex within tol_fit, the normal within 20 degrees,
  the sag no deeper than the patch's own or the mesh's chords). Nothing is refitted; if the engine
  refuses the patch, the patch as it was is tried. `test17` 537 → 489 faces (holes in B-splines 13
  → 1, polyline edges between curved faces and planes 528 → 419), `test18` 517 → 489 (8 → 2, 460 →
  382), `test15` 360 → 354, `test16` 809 → 808, the rest unchanged. (Tried: the vertices as close
  as the patch's own worst one - `test15`'s thread patches 0.0089 off the mesh, 0.008 before, and no
  hole closed; the wall below the windows taking facets one side at a time where no other exact
  curved region touches them - 90 polyline edges more, 5 circles and 4 ellipses fewer; the strips
  under the windows are the circle's, finer than the 47-gon's sides, with one corner on the window
  bottom's rim 0.04 inside it.)
- **A window bottom in one piece.** `test17`'s window bottoms are one round wrapped 180 degrees
  round the slot's end, exported as corners and a middle whose seams carry vertex pairs 0.01 mm
  apart. A 180-degree bend has no mean plane, so the union of a bottom's halves is laid out
  conformally - and there each pair's offset comes out a few percent off its 3D one: the
  interpolation through the points, exact at them, swung 2.2 mm off the facets between them, and no
  grid held (3e-2 off at 42x23). When the conformal layout fails, it is smoothed (least squares of
  (u, v) on a quadratic in the points' coordinates) and tried again, if every triangle then turns
  the way it faces in 3D, with one more grid between 0.5 and 0.35 facets a span (everywhere, that
  grid made a strip under another window a face the readers couldn't mesh). A merge takes the loose
  islands its union encloses (40 facets at most): left out, the spline over them was held by
  nothing, and the late fill made each a patch of its own. And the late fill's patches - the wedge
  at a slot's corner, the row where the side round hands over - get the merges once more, after the
  walls have taken their fans back; two free-form patches only if the union needs no more than half
  again their poles (`test15`'s 6-facet corner made a 5x11 thread patch 18x48, and four faces more
  after it), a quadric's piece always (held to it, a torus r 23 osculating one of `test16`'s blends
  stayed, 0.032 off between its vertices). The small pieces the first merges left (40 facets at
  most, free-form or a quadric off its facets - an exact one stays) and what the walls cut get that
  pass too, each union with the loose facets in its notches: a merge is tried against the patch as
  it is at that moment, and a 23-facet strip along a slot edge that failed against the half-bottom
  it met first fits the whole bottom. A rejected merge gives way to its pieces, and a rejected
  piece to its own - except where the engine refused it for an edge left polygonal beyond the
  ceiling: `test17`'s bore-floor corners meet the floor's exact circle along facets 3.7 mm long,
  the circle a chord's sag (0.13) off the patch between their vertices, and each came back as the
  twenty tori, cylinders and loose facets it was made of. On the last pass such a patch (a merge or
  a section's) is cut in halves first and each filled again; if one goes in, the halves stay, and a
  half refused in turn stays mesh. (The halves were filled on facet indices that converting the
  first one renumbered: each is now held by its faces.)
- **A free-form patch held at its rim.** A B-spline patch is fitted to its facets' vertices and sag
  points, so along a long edge nothing holds it between two vertices: `test14`'s variable blend by
  the frame's front edge (CAD face 650) has a 17 mm edge whose polyline lies on the CAD to 0.004,
  while the spline bulged 0.07-0.15 off it, and a neighbour's arc r 13.35 ran outside the vertices'
  footprint, where the spline is only extrapolated - refused for an edge polygonal beyond the
  ceiling. Such a patch is now fitted once more with points along its edges every 0.5 mm as data of
  their own (weight 0.15, 0.3, then 0.6, the grid widened to cover them), kept only if the vertices
  stay within the tolerance, the interior no more than a quarter beyond the first fit and every edge
  under the ceiling, and the face is built again; if that fails too, the first fit's refusal stands.
  And an edge's tolerance on a free-form patch was measured to its vertical foot on the height
  field, not to the nearest point - on a steep flank 2-3 times the distance (`test17`'s slot ends,
  0.05-0.085 against a ceiling of 0.035): the pcurve now goes through the orthogonal foot (Newton,
  five steps). Between them, a 0.001 mm2 triangle beside a `test17` slot patch kept two edges, an
  arc and a chord 0.29 mm long a few microns apart: valid in memory, one edge once the STEP reader
  had merged them, and the part read back invalid. A face that would be left with two edges and is
  thinner than twice the tolerance keeps its polyline. `test17` 322 → 306 faces (deviation 0.067 →
  0.057), `test12` 3083 → 3046, `test14` 4240 → 4188 (0.274 → 0.260), the rest unchanged. Face 650
  itself is still mostly facets: the analytic edges of a 37-facet piece of it stand 0.3-0.5 off the
  patch, and fitted to them the spline folds (the face's (u, v) loop crosses itself) - the rollback
  leaves the mesh.
- **Spheres and tori as neighbours.** A new edge against a neighbour already built on a curved
  surface gets its pcurve there in a frame rebuilt from that face, and on the two closed surfaces
  the frame was wrong. A sphere is built with its X axis turned away from the reference it is
  given, so that its seam runs behind the face; rebuilt from the face's own X, the frame came out
  half a turn round the pole, every pcurve on a sphere neighbour sat on the far side of the
  sphere, π off in u, and the neighbour's wire no longer closed (`BadOrientationOfSubshape`,
  `Invalid`): all 219 refusals against a sphere in `test9`, `test12`, `test13` and `test14`. A
  torus goes round in v as well, and the new pcurve's v was left where the unwrapping put it, in
  (−π, π]: a tube face lying across v = π (`test8`'s r 0.5 corners, v 3.0 to 3.3) got its arc a
  whole turn away (36 refusals in `test8`, `test12` and `test14`). Those regions went in at a later
  try with every edge of their contour left a polyline, or not at all (`test14`: 94 and 3 refused,
  `test12`: 17, `test13`: 8, `test8`: 6, `test9`: 1). The sphere's frame is now read from the face
  as it is, like a plane's, and v is shifted into the face's own domain as u already was.
  And the patch refitted to its rim was judged only at the points it was fitted on, 0.5 mm apart
  and three on a short edge: on `test14`'s refused patches the boundary stood up to five times
  further off between them (0.005 at the samples, 0.027 in between), and `test17`'s slot patches
  passed to be refused right after; it is now judged every 0.1 mm, at least 17 points an edge.
  `test13`: still 57 of 57 CAD faces, no refusal against a sphere (16 before) and no region left
  with a polygonal contour (8), edge tolerance at most 0.0044 (0.0054); `test8`: no refusal
  against a torus (12), polygonal contours 8 → 2, the same 452 faces; `test9`: no refusal against a
  sphere (2), polyline edges 1,853 → 1,850, the same 886 faces.
- **Where u is cut.** A cylinder's or torus's u is unwrapped from the principal angle, so it is cut
  at −X, and X was the facets' mean direction: right while the face is an arc, but round a ring that
  is almost closed the mean is a short vector the facets' unevenness points anywhere. A face that
  covers more than half a turn now has its cut in the middle of the widest gap between its vertices.
  And a ring tessellated in uneven strips (`test12`'s 3.5 mm hole, 124 facets) has its widest gap
  between vertices under one strip - 11°, "covered" 0.969 - so it was taken for an open face and
  the cut fell under that strip: "wire not closed in parameter space, du 6.283". Whether the
  boundary goes round the axis was asked only above 0.97 of coverage; it is now asked from 0.9, and
  that hole goes in as a closed face. It is still refused there, by the plane whose contour runs
  along its rim, but no longer by its own parametrization.
- **A few facets on the surface to the float are a face.** A cylinder, cone, sphere or torus of
  fewer than 12 facets whose boundary lies mostly against loose facets is left as mesh: it is the
  noise of a fillet zone, fitted to a fraction of the tolerance (rms 1-2e-4 on the suite). A coarse
  export of a real face has few facets too: OpenCascade at 28° gave `test4`'s r 5.6 cylinder 7
  strips, 16 vertices on it to 1.3e-7, and it was left as mesh. A region whose vertices sit on its
  surface within a thousandth of the tolerance, three of them or more for every parameter of the
  primitive (three facets of anything fit "exactly"), now goes in (`test4` tessellated by
  OpenCascade at 0.05 mm / 28°: 117 → 111 faces; the 13-part suite unchanged).
- **Under a window the coarse wall is a fan.** Below each window bottom the 47-gon wall runs in a
  fan of thirty-odd slivers, from the polygon's sides at the flange (down to 0.047 inside) up to the
  round's foot on the true circle: twisted up to 17 degrees, one corner on the circle or two, never
  a chord, so the seeds covered them with cylinders r 5-25 and B-splines of three to seven facets.
  Once every stage has had its go, a coarse polygon cylinder takes the groups beside it that lie in
  its chords' band - no vertex outside, none deeper than its own deepest chord, one on it, the normal
  within 30 degrees, each facet as long along the axis as half the polygon's side (a round's rim
  facets at an arch are 0.3-0.6 mm; at half the side the pair of slivers where an arch's slope meets
  its knee came apart and stayed two grey triangles, at 0.35 it goes) - loose, or the part of a
  small region in the band if the rest holds together (taken only whole, a sliver beside a window
  stayed between the wall and a torus r 11 of four fan facets and four of the side round's), or of
  a patch fitted on the facets as slices of a round (under 40 facets), two facets or more. The
  wall then met the flange along the cutters' points, between the polygon and the circle: the exact
  circle stood off them and 105 segments stayed polylines. Last of all, on three segments or more,
  an exact curve may stand off the vertices as far as the edges it replaces stand off the faces
  (tried first, or on two segments, it took the place of the circles beside the arches and failed
  their pcurves).
  The two together: `test17` 480 → 329 faces (each window bottom one B-spline, the skirts under
  them and the slivers beside the arches gone, the bore floor's corners in a few pieces; polyline
  edges between curved faces 765 → 495, between curved faces and planes 405 → 266, between planes
  129 → 78), `test18` 489 → 316 (382 → 254 between curved faces and planes, 196 → 158 between
  planes; deviation 0.025 → 0.024), `test16` 808 → 801, `test9` 890 → 884, the rest and the CAD
  comparisons unchanged. (Tried: a patch taking the teeth of a quadric next to it, as it takes a
  free-form one's - the steps where a window's side round meets its bottom - 25 polyline edges
  fewer between curved faces, but the bore floor's last merges then left a plane bounded by two
  lines on top of each other, a face no reader meshes; a big patch taking a cylinder's teeth only,
  `test16` 801 → 833.)
- **A round's first row is the round's, not the wall's.** Along the slanted sides of `test17`'s
  window arches the r 1.5 round leaves the 47-gon wall tangentially, and it is no cylinder: a
  rolling ball along a slope on a curved wall, its ends on the cylinder to 1e-4, the middle of its
  wall side 0.012 off. So the cylinder held every row but the first - two slivers the side's length,
  one vertex 0.011 inside the wall - and that row lay in the wall's chord band: the wall took it, as
  a strip in `-c`, as a fan after Phase A (`_close_walls`), and the round's edge with the wall ran
  diagonally across the row, 0.09 mm off the mesh's contour at mid-length, where no hand fix could
  move it (the row was the wall's). A chord's points inside the circle are on no other surface; the
  row's are on the round's cylinder to 1e-4. Now a group of facets whose vertices off a coarse
  wall all lie on a curved region beside it that holds its facets without being exact (within the
  tolerance, over the exact threshold: a vertical side round exported exactly, its fan facets
  touching it, stays the wall's - kept from it, 14 faces more) isn't the wall's: the round and the
  row are refitted as one B-spline (on the facets: the rows are full-length facets with no vertex
  inside), flagged so the walls leave it alone, the round as it was its fallback; a row no B-spline
  holds with its round goes back to the wall as before (left loose, the top's rim came out a dozen
  planes of mesh). Such a patch keeps the mesh's edges against the wall: tangent there, a curve
  through the chain's vertices or the surfaces' intersection lands anywhere within its yardstick -
  on the window at 140 degrees a circle r 3.24 ended 0.004 off the corner, a gap only the vertex's
  tolerance closed, and the face read back from STEP got a degenerated edge there and meshed at
  nothing finer than 0.05 mm (a hole in `tools/qa.py`'s mesh, 0.99 mm off). And a region whose new
  face the mesher refuses tries once more with no new edge anywhere (a corner patch of the window
  at -20 degrees, 184 facets, met the side round along a generic intersection 0.017 off the chain:
  56 planes of mesh, its twins whole). `test17`: default sequence 284 → 234 faces (window rows of
  mesh gone), `-a -c -a 0.005` 488 → 488, `-c` unchanged, deviation 0.0615/0.0562 → 0.0591/0.0562,
  circles 185 → 171 (the slanted rounds' end arcs, now B-spline sections); edge length off the mesh's
  contours by up to a facet (`refit/contours.py --step`) 267.7 → 250.8 mm, at each window about
  halved; the 13-part suite unchanged.
- **Five windows, one bottom each.** `test17`'s five windows are copies of one mesh, and their
  bottoms still came out three ways. On two of them a strip one facet wide across the bottom fitted
  a sphere to 2.3e-5 (r 2.08 on one, 2.45 on the other, a torus on the rest): every vertex on one
  of its two long sides, and two samples across say nothing of the curvature across. Such a sphere
  or torus, no vertex inside its region, is no longer exact for the merges (a cylinder's band of
  full-length facets is held by its two circles and stays). On the window at -20 degrees, three
  rows of the bottom's middle had come out a tube patch (`_tube_patches`, three strips a quarter
  turn round the slot, 0.45 of the tolerance off its facets), and a tube never merged: the bottom
  stayed in three faces. A tube merges now, unless it holds its facets as a CAD's own tube does,
  within a fifth of the tolerance (`test9`'s pipes, 0.01-0.1 of it: merged with the pieces around
  them they were refused at their coarse edge, and the pieces given back last left 22 planes of mesh
  beside them). And a patch takes the teeth of an exact quadric next to it, as it takes a free-form
  one's (an arch leg's cylinder, on its vertices to 1e-7, grown a facet past its seam into the
  knee), now that the final Phase A can't leave a face two edges: two segments in line between the
  same two faces are one line only if each face keeps three edges, wherever every face around it is
  curved (beside a plane the lens still collapses, as the raw mesh's needles should: held there too,
  `test17` came out with a hundred faces more). Not a noisy quadric's: `test16` gave 50 facets and
  came out with 32 faces more. `test17` 329 → 323 (each of the five bottoms one B-spline; polyline
  edges between curved faces 495 → 461), `test18` 316 → 312 (between curved faces 1044 → 1007, curved
  and planes 254 → 240; deviation 0.024 → 0.023), `test15` 354 → 353, the rest and the CAD
  comparisons unchanged. (Tried: halving a refused merge only when it was made of four pieces or
  more - `test17` 329 → 338, a bore-floor corner of three came back as its pieces.) Still stepped:
  each window's knee where the arch leg's side wall meets it - Phase A merged the first triangles of
  the knee's round into that plane, within its tolerance, and the plane is a single facet to the
  segmenter; the right knee at 140 degrees is meshed coarser than its twins and keeps the exact torus
  and cylinder its facets lie on.

Once the regions are settled, their borders are tidied. Up to 12 facets - loose, or a region of
their own - go to the neighbour whose surface holds them as well as it holds its own; so do islands
of up to 40 facets that no exact surface claims, within the fit tolerance, and the chords of a
coarse wall go back to the wall. A free-form neighbour takes them only if no other free-form patch
touches the group. Then the notches: facets wedged into the region beside them, and bumps of up to
4 facets that lengthen the border by a tenth, change side where the other surface holds them
(`test17`'s arch legs). An exact region gives up a facet only to a surface
that holds it just as exactly.

Phase A keeps ShapeFix's tolerances in check: on `test19` it gave a circle between a torus and a
B-spline 6.45 mm - valid, the volume 4.5% short - so when a tolerance explodes only the invalid faces
are fixed. And when the merge opens the shell (`test20`: a 0.05 × 0.001 mm face dropped, 4 free
edges down to the file) it is done again leaving that sliver alone.

The phases run in the order they're written on the command line. With no flags the sequence is `A C
A(0.005)`, and `C A(0.005)` once more only where that C refused regions. Whatever the sequence,
unless it is Phase A alone, the CAD's faces are read off the mesh too (`--contours`, on by default;
`--no-contours` runs the phases alone): where the file tells them Phase K goes before the first C,
`A K C A(0.005)`; otherwise the C and the A run once more, with the faces the first ones cut into
pieces as hints. The sequences, every one run on all the test parts:

- Phase B before C adds nothing (Phase C finds the holes itself) and costs time;
- re-merging the planar faces at 0.005 mm leaves the part exactly as close to the mesh as the tight
  default, with far fewer faces;
- a second Phase C after that re-merge finds what the first one couldn't when the phases run alone,
  because the merged planes give the curved regions their true boundaries (`test2` 96 → 82 faces,
  `test6` 98 → 89). With the CAD's faces it changed three parts of 25, `test19` (2,066 → 1,822
  faces), `test17` (185 → 183) and a synthetic one (10 → 9): the only ones where the first one had
  refused regions. So the default runs it only then, for 6% more time on the lot instead of 20%
  (`-a -c -a 0.005 -c -a 0.005` always runs it: a sequence you write runs as written);
- a wide first Phase A flattens fillets into planes before Phase C can see them.

```bash
python refit.py part.stl                     # the default: A C A(0.005) with the CAD's faces
python refit.py part.stl --no-contours       # the phases alone
python refit.py part.stl -a -b -c -a 0.005   # holes first, the previous recipe
```

### Speed and `-j`

`-j N` starts N worker processes at once (default: 8, or the machine's cores minus two if fewer) and
every phase that follows uses them: the seeds of the curved phases (both rounds), the type review,
the exact consensus and the refits of the segmentation, the fits of the promoted merges and the
checks of the arcs. Phase A and the in-solid replacements stay on one core: they change a shared
OpenCascade structure and are checked one at a time. The result doesn't depend on `-j`: the workers
compute against a snapshot and the main process replays their answers in the sequential order,
taking one only where nothing it depended on has changed since, otherwise computing it again
itself (the same regions with `-j 1` and `-j 22` on `test15`, `test16` and `test17`). On a
24-core machine, against the previous version: `test16` 2,055 → 409 s, `test15` 1,414 → 900 s,
`test17` 546 → 228 s, each with the very same file, and `test14` 1,971 → 1,486 s; the 13-part
suite comes out identical, in about half the time. More than eight only cost: alone on that
machine, now that most of a conversion is in the main process, `test17` takes 466 s with 22 workers,
448 with 12 and 399 with 8 (9.9, 6.1 and 4.5 GB in all), `test18` 145 and 141, and 135 with 6, and
the parts that take a minute don't tell 6 from 22. With `-v` the log lists where each segmentation spent its time
(`Segmentation steps: ...`).
The merges of weak regions into one B-spline try a group's neighbours in turn until one union
holds - a fit of 0.1-0.3 s each, 766 of them on the closed section of `test18`'s window, 618 that
didn't hold. Nothing a union reads changes until a merge, which ends the step, so all of a step's
unions are built first, fitted on the workers together and read in the same order: the first that
holds is the merge, the fits after it are dropped unread. The same merges as on one core (the
section's regions compared facet by facet), 175 → 65 s; each facet's polygon is walked once per
merge pass instead of once per union.
The mesh's topology is rebuilt at every phase and for every engine, and each build looks for the
vertices that sit on a chord of the mesh (T-vertices, see the curved phases): that search tried
every pair of a vertex's neighbours once per facet, with a numpy cross product each, so every vertex
six times over. It is now done once per vertex and kept, with the facet's own preference applied
after, with the very same numpy operations (redone in plain Python, the sums in another order moved
`test5`'s volume by a thousandth of a mm³: a vertex on a straight CAD edge sits at the float
threshold); the cache goes with every change of the mesh. The same vertices to the last bit
(`test16`, `test5`, `test4`, `test11`, `test0` and a section of `test14` compared facet by facet),
the topology built 4-6 times faster (`test16` 20.0 → 4.8 s, a 15,000-triangle section of `test14`
13.4 → 2.4 s).

## Output file

After the phases, the edges that are still polylines of the mesh get the curve they really sit
on: the exact intersection of the two faces, a circle, or a spline through its vertices (checked on
both faces). A chain that doesn't take one curve as a whole is cut at its corners, or halved when
it has none (a short one loses its last or first segment), and tried again in pieces, and the step
repeats while it finds something. A chain of only two segments gets the circle through its three
vertices when that circle lies on both faces (where a rolling-ball fillet hands over to the
cylinder its ball sweeps next, the two meet along the ball's own section). Between two tangent
faces the spline leaves out the vertices where the two faces' normals part by more than 1.5°:
they're off the line of contact, a row of the fillet's facets left with the wall, and the spline
through them waved (`test13`: its fillets' rails within 6 µm of the CAD's edges instead of 67).
Before that, a needle triangle left on a rim - two edges between the same two faces running out to
a tip and back - is collapsed, so the rim runs through as one chain (`test13`: edges 163 → 139, no
more kinks at the fillets' corners). One too wide for its two ends to be one point (up to a tenth of its
length, and lying on both faces) is cut off at its base (`test17`: a thorn 0.36 mm long at four of its slots).

Last come the seams between two faces that agree: two patches of one loft, a round and the wall
it is tangent to. Both surfaces hold the facets on either side of such a border, so it runs
wherever the segmentation left it - along the mesh's edges, a tooth per facet, turning 60° at
every vertex: no spline goes through it, and cut at its corners nothing is left. Those chains get
a smooth curve instead: the chain is smoothed with its ends fixed, points along it are dropped
onto the two surfaces in turn, and the curve goes through the points halfway between the two
feet. It is kept only where the two surfaces stand within the tolerance of the edges it replaces,
both along the curve and over everything that changes face between the chain and the curve;
where the surfaces part, the facets say which face is which and the polyline stays. These passes
run after the last one that found an exact curve, so a smooth curve never takes a chain a circle
could still have had. In them, what a chain taken in pieces left behind - a line or two between
two curves, never a chain again - is joined with its neighbouring splines into one curve, and a
circle of at least 10° is tried over the pieces beside it while they stay near it; circles and
ellipses are never replaced. On the closed section of `test18`'s window: 785 → 539 edges, straight
ones 611 → 286, the same 118 circles and 3 ellipses, 0.023 mm from the mesh before and after;
the 13 short parts keep every circle and ellipse (`test16` 2,515 → 2,361 straight edges, `test8`
808 → 733 with the seams alone). `--no-seams` turns these passes off.

If the finished part has a broken face, only the arcs on it are refused and the pass is run again, up
to three times (`test19`'s second pass used to lose all its 959 arcs to one face), and an arc that
leaves a B-spline face the mesher can no longer triangulate is refused too.

The STEP file is written without pcurves (the edges' 2D curves on the faces), as CAD systems do:
the reader rebuilds them, and the file is 3-7 times smaller. The output is read back right away
and checked (validity, free edges, every face triangulated against its own area); the faces that
come back worse get their pcurves written after all. `--pcurves` always writes them all.

STEP keeps no tolerances, so a face that was valid in memory only thanks to a vertex's tolerance
(two edges reaching their vertex at a narrow angle and crossing just past it, or a lens-shaped
sliver whose ring touches the face's rim) can read back invalid with or without pcurves. When that
happens the part as read back is mended — the vertex moved to the edges' crossing, the sliver
covered by the face around it — and written again, kept only if it reads back better and with the
same volume, also when the reader has cut a face in two. On a planar face the crossing is looked
for in the face's own (u, v), at any angle and between two straight edges too: two skew lines never
meet in space, but `test12`'s 5.3 and 13.8 mm edges at a right-angled corner touched in a T 2.1e-4
from their vertex once read back. A hole may be filled by two or three slivers together (an
ellipse, its chord and a 0.03 mm edge): they go as one. `test12`, whose file read back with one or
three invalid faces, now reads back valid. Two arcs running into a narrow tip can cross before it:
`test9`'s lens, 9.6 mm long and 0.11 wide between an r 400 and an r 82 arc, had them end 6.6e-4 mm
apart, the wrong way round, and cross 0.014 mm from the vertex. Ending them at the crossing broke
the face beside; they are redrawn through common ends and their own midpoints instead - two circles
through the same two points meet nowhere else - and the file is written, read back and mended again
until it holds (three times at most).
The reader's own pcurves can also break a face the part had whole: `test12`'s 55×26 patch over a
blend (115 mm²) has an edge 6.7e-3 off its surface, its projected pcurve came back ending 0.003
off its neighbours' in (u, v), the reader closed both gaps with degenerate edges and no mesher
could triangulate the face — a hole in any viewer, 3.3 mm off the mesh. Since the part read back
invalid too and was mended on what the reader made of it, the broken face had become the reference
and the file passed as faithful. Before writing, every B-spline face is now written alone without
pcurves and read back (0.04 s each); those that come back unable to mesh carry their pcurves in
every file written (`test12`: 1 face, valid, 0.055 mm from the mesh, 12.4 → 16.5 MB). And a
region whose new face the mesher can't triangulate at all is refused in the engine, instead of
passing on the global volume. The file declares as its precision 1e-4 of the part's size, 0.01 mm at most, not OpenCascade's default,
the mean tolerance: the reader closes every wider gap between two pcurves with a degenerate edge, and
on a part of many small exact faces the mean is 0.001 while the fillets' edges are 0.005 off (area
that doesn't triangulate: `test12` 171 → 0.6 mm², `test19` 8.5 → 0.08).
A gap in (u, v) that a vertex's tolerance covers in memory can also
read back as a pole: on the section of `test18`'s window a 41×36 patch met a circle 7e-3 off it
whose pcurve ended 0.001 in (u, v) from the next line's - 1.2 µm on the surface, under the 5e-3 the
file declared as its precision - and the reader closed it with a degenerate edge, a hole of 16 mm²
with pcurves or without. When the pcurves don't help, the faces to blame have their pcurves' ends
moved onto one point at each vertex, on a copy (a face left invalid gets its pcurves back), and the
copy is written if it reads back faithful. The same is done up front for every face, of any type, that
the file read back can't triangulate at one of five settings: each is tried alone in a file of its
own, and written so if it meshes at more of them (`test19`: 3 faces that were holes at the viewer's
settings → 0, `test20`: 5 over 0.03 mm² → 2). A face going all the way round is also cut open where its
border stays within the one turn: `test20`'s countersink had its seam under a lobe of its rim, spanned
1.1 turns and came out of the mesher five times its size, its hole capped (2.09 → 0.15 mm from the
mesh). A
degenerate edge on a surface that has no pole there (a plane, a cylinder, a torus with R > r) is
dropped before writing: the reader made a wire of its own out of one, and a 0.33 mm² face of a
`test14` spindle torus came back as the whole torus, 36,342 mm².

With the faces known (Phase K), a face narrower than the tolerance can't cost the conversion. Where
`test19`'s triangles fold on themselves a B-spline sheet had been laid on 44 of them, 0.5 mm long and
3e-4 wide: its rims cross, and neither pcurves nor other arcs around it make it valid once read back.
The curved slivers that a trial file breaks go back to flat triangles before the arcs, and so does one
that breaks later; the arcs are made again, without those on a broken face's border, only while there is
something to change. Slivers that stay broken all the same are left in the file, and the log says so.
Before, the part was converted again by the geometry: `test19` with `-a -c -a` took 36 minutes and
rebuilt 536 of the CAD's 1,385 faces whole, now 9 minutes and 1,313. If a broader face stays broken that
still happens, but the file with the known faces is kept beside, as `temp/<OUT>_known.step`.

## Repository layout

- [`refit.py`](../refit.py) — the main tool, run directly from the repo root; its docstring is the full guide.
- [`refit/`](../refit) — the code behind it, one module per stage. [`refit/contours.py`](../refit/contours.py) also
  runs by itself (`python -m refit.contours ...`), described with the tools below.
- [`Refit Viewer.pyw`](../Refit%20Viewer.pyw) — double-click launcher for the viewer (no console).
- [`viewer/`](../viewer) — the local viewer (`python viewer/server.py`, see above).
- [`tools/`](../tools) — QA, analysis and debug scripts, all run from the repo root
  (e.g. `python tools/qa.py ...`); each imports `refit` by locating it relative to its own path,
  so the repo can be moved around freely as long as this layout is kept:
  - [`tools/qa.py`](../tools/qa.py) — checks an output against its input mesh: exact two-sided deviation
    (output → mesh and mesh → output, so holes in the output show up too), validity, free edges,
    face and edge types, tolerances. `python tools/qa.py part.stl part.step`
  - [`tools/verify.py`](../tools/verify.py) — measures the deviation between an output and the starting
    mesh (one-sided, sampled).
  - [`tools/archi.py`](../tools/archi.py) — counts how many of the mesh's polylines are actually
    circular arcs.
  - [`tools/tassellate.py`](../tools/tassellate.py) — estimates how much curvature is left tessellated
    in the output.
  - [`tools/cadcmp.py`](../tools/cadcmp.py) — compares an output face by face with the CAD file the mesh
    came from: faces reproduced one to one, split or of the wrong type, radii and angles, mesh left
    over, polylines where the CAD has a curve. `python tools/cadcmp.py test/test10_original.step test/test10.step -v`
  - [`refit/contours.py`](../refit/contours.py) — the CAD's edges read from the mesh alone (creases,
    jumps in facet size, changes of the tessellation's pattern: also between tangent faces, where no
    angle shows), closed into a network, the triangles between them grouped into faces. With
    `--cad ORIG.step` measured against the true CAD; with `--step OUT.step` it checks that a
    conversion's every edge lies on a contour - "moved" (a contour within a facet, the edge not on
    it: a row of facets given to the neighbour) or "unseen" (no contour there) - and lists the strong
    contours no edge covers (a face across a crease); `--near X,Y,Z,R`, `--png` (contours red on the
    mesh or on the output's faces by kind), `--json`. Importable: `Contours(topo, path)`, `.polylines()`,
    `.faces()`, `.follow(shape)`. Where the STL is in its exporter's order the faces come from there
    instead (`stl_order.py`, below; `.by_order` tells). A coarse curved wall (a few large facets, each its own flat) is put back
    together by `grow_axial`: the largest face on a cylinder or cone takes every neighbour whose vertices
    lie on that same surface, and faces too small to fit alone join when together they are one
    cylinder or cone (test9's lettered wall, r 271 mm: 35 faces → 1).
    `python -m refit.contours test/test17.STL --step test/test17.step --near 20.2,-7.35,7.5,4 --png c.png`
    With `--step OUT.step --hints H.json` it writes refit's hints for the faces it finds whole that the
    conversion cut into pieces (`Contours.hints`): a face one plane, cylinder or cone holds within 5 µm
    always (of 6 triangles at least, or fewer large ones whose 7+ vertices lie on the cylinder or cone
    within 1 µm); a free-form, torus or sphere face only if cut into 15 faces or more, less the conversion's
    cylinders, cones and tori its vertices lie on within 1 µm. Each group carries `"max_dev": 2`: its
    surface may stand off the vertices and the facets by two edge tolerance ceilings (hand fixes: five,
    vertices only).
    A free-form group nothing holds gets a second try in pieces, cut by where its normals point,
    then where they start to turn faster (a round tangent to a free-form wall): kept only if the
    pieces are fewer than the regions of the automatic segmentation they replace, and never where
    one of those already has 70% of the group. `test18` 247 → 228 faces, 23 → 21 arcs left as
    polylines; the synthetic round along a spline edge 46 → 36 faces. `test15` and `test17` stay as they were.
  - [`tools/stl_order.py`](../tools/stl_order.py) — the CAD's faces read from the order of the triangles.
    Autodesk's exporter (Fusion, Inventor; the header says `STLB ATF`) writes an STL face by face, and
    each face's triangles by a walk that can be replayed: strips, started one after the other around
    the face's border, then the inside. 99% of the CAD's faces replay without a step out of place,
    a wrong grouping hardly ever, so the faces are the best cutting of the file into runs - scored
    by the walk, by the angles at the inner edges (at a tangent edge half the turn of the rounds
    beside) and by the exact surface each run lies on, with weights (`stl_order.json`) learned from
    seven parts with their CAD beside them. Whole faces, each part judged by weights learned on the
    other six, against exact distances from the CAD (before: the network of contours above):
    `test0` 76 → 99%, `test10` 91 → 98%, `test13` 74 → 100%, `test12` 72 → 97%, `test14` 66 → 97%,
    `test19` 39 → 92%, `test20` 74 → 96%. 1-10 s a part, 27 s for test14's 189 thousand triangles;
    a minute once, to compile. Two more exporters are read with the same weights: an older one of
    Autodesk's (`test15`), which triangulates flat faces, and some others, out of its walk, and the one
    whose header says `<stl unit=MM>` (`test9`), whose strips turn on either side of the border. Five parts
    with their CAD, written again in these two orders: 92% and 73% of 2,746 faces whole. `test15`
    150 → 88 faces, its thread one helical face, `test9` its letters' floors and walls whole, both in less
    than half the time. A third (`test23`) writes the inside of a face two triangles at a time, a square
    of its grid, and some of them away from the rest: there only the angles and the surfaces tell the faces,
    and the pieces are put together across the file's order (read as Autodesk's, each square was a face:
    7,669 faces in the output, 151 now, 337 → 132 s). It needs numba, and gives way to the contours above for a file in
    another order (`test4`, `test5`, `test17`) or re-written by another program.
    `surfaces` tells what each face lies on: the simplest of plane, cylinder or cone, sphere and torus
    that holds every vertex to the file's precision, else within 5 µm with most vertices on it, or off
    it by a hundredth of what they are off a plane, or all by a thousandth (the CAD's own type for 94-100% of the analytic area,
    2-12% of the free-form one taken for a quadric it is within microns of). refit's Phase K converts them.
    `python -c "import sys; sys.path.insert(0, 'tools'); import stl_order as s; print(s.faces(s.read('test/test0.stl')).max() + 1)"`
  - [`tools/edge_model.py`](../tools/edge_model.py) — the CAD's faces from what their borders look like.
    Where the order of the triangles tells nothing, `contours.py` gives the faces it found to forests of
    decision trees (`edge_model.npz`) learned from parts with their CAD beside them: is this edge a
    border, are these two regions one face. Walls one rule tells whole (an exact plane, a coarse
    polygon, an ellipse) stay whole. Each part judged by a model that never saw its CAD, eight parts:
    3,230 → 4,012 whole faces of 5,087, missed contours 4.7 → 2.0 m, false ones 6.7 → 2.6 m; `test4`
    all of its 51. The files of the other exporters read by `stl_order.py` go through it too, trusting the
    borders found there. It needs numba, and a minute once to compile; without it the contours are as before.
    Then, on a file in no known order, what it leaves askew: a sliver goes back to the face it was one with (`give_back`)
    or to the one that leaves no step in the border past it (`drop_steps`), a face stopping short of the corner its two
    sides run to takes its point (`pointed_ends`), and two pieces that make a copy, or the mirror image, of a whole face
    elsewhere are one (`merge_copies`). A face with a piece missing takes it back where its copies have it
    (`complete_copies`). `test17`: 208 → 181 faces, its five slots and their sockets alike.
  - `contours.py --cad` and the viewer's Check: the CAD face of each triangle is the one it lies on, and where the
    file goes through the CAD's faces one after the other the runs settle the tangent borders. Triangles over 0.1 mm off
    the CAD are left out. Ten parts with their CAD: 99.5-100% of the borders' length caught, 0-0.6% false.
  - [`tools/refit_contours.py`](../tools/refit_contours.py) — refit helped by contours. A mesh whose
    triangles tell the CAD's faces: one conversion with them (Phase K above). Any other: convert, take the
    hints above, convert again (the first output kept as `temp/<OUT>_pass1.step`). On test12 whole CAD faces
    943 → 969 and false edges 5.1 → 3.1 m at the same largest tolerance; test12_foro 503 → 278 faces;
    test18, test15 a few faces fewer with their cylinders and tori kept; test0, 4, 13 untouched; test9
    1041 → 526 (its coarse r 250-400 mm cylinders and chamfer cones, three strips each, one face each -
    a contours hint needs two facets, not `--min-faces`; an analytic one isn't judged by its chords' sag,
    the simplest plane/cylinder/cone within 5 µm goes before a B-spline, and the vertices refine a few
    facets' axis only within a degree of what their normals read). A free-form face is hinted when cut in
    15 pieces or more, or in fewer when they are all B-splines or flats (test9's chamfer and blend
    patches) - where flats of 1-3 triangles sit beside one, a cone or cylinder piece of 4+ triangles
    the vertices miss is left out, not the whole face (with no such flat the face is skipped: test13's
    fillet, hinted, went 59 → 67); a piece too small for a patch (or a face of under 6 triangles) that one cylinder or cone holds
    within 5 µm goes as an `auto` hint (test9's top rims: single-triangle flats 19 → 0). A free-form
    hint may stand off its facets by up to 1.5× what the chords themselves sag (L·φ/6 on each edge,
    within 2.5 caps): test9's coarse rim blend, 0.061 mm against a 0.059 cap, chords 0.05; its fine
    faces' wiggly patches (0.07-0.1 mm on chords of 0.002) stay out. A hint facet that a neighbour's
    conversion rebuilt (ReShape) is found again by its vertices (`Engine._refresh_fobjs`: test9's
    coarse cones, "region's faces no longer present" 9 → 0), or by the vertices a curve along its border left it
    (`test17`'s knob, turned away whole for one facet of 442). A free-form face with its border rows on the faces
    beside is hinted whole, less what a wall 20 times as large has (`test17`'s arches over the slots: borders waving
    0.19 mm off the mesh's own → straight), and so are the faces one B-spline fused, where a wall but for its last row
    (`_wall_but_an_end`) or a copy elsewhere tells them: `test17` 129 → 156 of the 181 faces contours reads, circles
    165 → 189. test9 with one Phase C (`-a -c -a
    0.005`): 1041 → 563 faces, largest tolerance 0.15 mm. The
    coarse rims those faces leave - one 16 mm chord per neighbor, 0.08-0.12 mm off both exact surfaces -
    become arcs at the end (`snap_arcs` takes a single chord whose tolerance is past twice its own: the
    exact intersection, the circle about two near-coaxial axes through its ends, or between two analytic
    surfaces with no closed-form meet the spline through their meet walked by Newton - not
    GeomAPI_IntSS, which hung for 35 minutes on one chord).
    `python tools/refit_contours.py test/test12.stl -o out.step -j 20`, the same as `python refit.py
    test/test12.stl -o out.step -j 20`: one process, the mesh read and the first Phase A made
    once, the second conversion's first segmentation taken from the cache, the same output byte for byte.
    A second conversion that doesn't read back valid, or has a tenth more faces, isn't kept: the first stays.
    `--from FIRST.step` starts from a conversion already made (steps 2-3 only, half the time; not used
    where the file tells the faces). In the viewer every conversion is with contours but **Only A**;
    **Refine with contours** shows under the Convert button for one that was made without.
  - other scripts (`align.py`, `cadfit.py`, `cadinfo.py`, `extra.py`, `icp.py`, `leak.py`,
    `mancanti.py`, `mkmix.py`, `rbrep.py` (needs matplotlib), `segnali.py`) — analysis and debug tools
    used during development.
- [`test/`](../test) — `test0.stl` … `test18.stl`, the test meshes (`test0` the simplest). `test0`, `test4`, `test10`,
  `test12`, `test13` and `test14` come with the CAD file they were exported from
  (`testN_original.step`): the reference for `tools/cadcmp.py`. `test12` is the hardest one: 1,328
  CAD faces (169 free-form), six internal cavities. `test13` has rolling-ball fillets between two
  crossing holes. `test14` is the biggest (189k triangles, 965 CAD faces, most of its 229 B-spline
  faces extruded spline walls); its `_original.step` is the part alone, a surface model left in the
  assembly's frame (`cadcmp.py` aligns it).

## Branches

- `main` — documentation and comments in English.
- `ita` — documentation and comments in Italian (original development language).

## License

MIT — see [LICENSE](../LICENSE).
