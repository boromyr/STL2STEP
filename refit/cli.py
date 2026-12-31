# 13. CLI
# =============================================================================


from refit import *  # noqa: F401,F403


def default_threads() -> int:
    """
    Eight, two cores left free for the system.
    ⚠️ MORE IS SLOWER. Alone on a 24-core machine test17 took 466 s with 22
    processes, 448 with 12 and 399 with 8 (9.9, 6.1 and 4.5 GB in all), test18
    145 and 141, 135 with 6; the parts that take a minute don't tell 6 from
    22. Every one more takes memory and memory bandwidth, and there is no more
    for it to do.
    """
    return max(1, min(8, (os.cpu_count() or 2) - 2))


# ⚠️ THE DEFAULT SEQUENCE IS MEASURED, NOT GUESSED (13 test parts, four with
# the CAD they came from, every sequence run on all of them):
#  - Phase B before C adds nothing: Phase C finds the holes itself, and with
#    B first two parts came out slightly worse (test4 one CAD face fewer
#    reproduced one to one, test6 one face more) for 10-30% more time;
#  - the re-merge at 0.005 mm leaves the part as close to the mesh as the
#    tight default and merges far more (test6 200 -> 99, test9 1757 -> 1116);
#  - a SECOND Phase C after it was worth it with the phases alone: the merged
#    planes give the curved regions their true boundaries (test2 96 -> 82,
#    test6 98 -> 89). With the CAD's faces (--contours) it changed three parts
#    of 25, test19 (2066 -> 1822 faces), test17 (185 -> 183) and a synthetic
#    one (10 -> 9), the only ones where the first had refused regions: it is
#    run only then (SECOND_C), for 6% more time on the lot instead of 20%;
#  - a wide FIRST Phase A (0.005) flattens fillets into planes before Phase C
#    sees them (test13 58 -> 1770 faces); no final A leaves the planes split
#    by the replacements (test9 1813).
# And the tolerances, swept one at a time around it (CAD faces reproduced one
# to one on test0/4/10/13, out of 332; mean distance from the mesh):
#  - first A at 2e-6 x diagonal: 1e-6 or 4e-6 x diag, 1e-5 or 3e-4 mm all
#    reproduce fewer CAD faces (315-325), and test8 can come out invalid;
#  - Phase C at 1e-5 x diagonal: 5e-6 or 2e-5 x diag, 306 and 318;
#  - middle A at 0.005: 0.002 the same with more faces, 0.01 and 0.02 move
#    the part further from the mesh (one and three parts worse);
#  - last A at 0.005: 0.002 the same with 18 more faces; 0.01 the same CAD
#    faces and worst distances with 107 faces fewer, but 0.7% further on
#    average - the cleaner option, not the more faithful; 0.02 moves three
#    parts away (test10 0.0025 -> 0.0138 mm).
DEFAULT_SEQUENCE = (("A", None), ("C", None), ("A", 0.005))
SECOND_C = (("C", None), ("A", 0.005))  # what the default sequence goes on with when its C refused regions


class _PhaseArg(argparse.Action):
    """
    ⚠️ PHASES RUN IN THE ORDER THEY'RE WRITTEN. argparse only gives the
    final values, not the order: this action records every -a/-b/-c into a
    list as it appears. This way '-c' alone means ONLY Phase C (useful for
    figuring out whether a defect comes from an earlier phase), and
    '-a -b -c -a 0.005' means exactly what's written.
    """

    def __call__(self, parser, ns, values, option_string=None):
        seq = list(getattr(ns, "sequence", None) or [])
        # con nargs=0 argparse passa una lista vuota, non None
        val = None if isinstance(values, (list, tuple)) else values
        seq.append((option_string.lstrip("-")[0].upper(), val))
        ns.sequence = seq


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog="refit.py",
        description=(
            "Soft reconversion of a mesh (STL, or STEP born from a mesh) into an analytic B-Rep.\n"
            "\n"
            "  Phase A (-a)  merging of coplanar faces and collinear edges.\n"
            "  Phase B (-b)  through or blind circular holes: a cylinder closed 360\n"
            "                degrees, concave, opening onto two planes orthogonal to\n"
            "                the axis with two circular boundaries. Only those: it's\n"
            "                the cautious phase.\n"
            "  Phase C (-c)  fillets, chamfers, countersinks, counterbores, corner\n"
            "                spheres, bosses: cylinders, cones, spheres and tori (even\n"
            "                partial), with boundaries left polygonal where no exact\n"
            "                curve exists.\n"
            "\n"
            "Every region is replaced on its own and checked immediately (solid still\n"
            "closed, faces valid, consistent orientation, area and volume consistent\n"
            "with the mesh): if a check fails it's rolled back and that piece stays\n"
            "tessellated. The output is always consistent with the input, at worst\n"
            "it's less clean. Without -a/-b/-c the sequence is A C A(0.005), and C A(0.005) "
            "once more only if that C refused regions."
        ),
        epilog=(
            "examples\n"
            "  python refit.py part.stl                  default sequence A C A(0.005), with the CAD's faces\n"
            "  python refit.py part.stl --report         the same, with a .txt report\n"
            "  python refit.py part.stl -a               only merging coplanar faces\n"
            "  python refit.py part.stl -a 0.01          same, merging up to 10 microns\n"
            "  python refit.py part.stl --no-contours    the phases alone, without the CAD's faces\n"
            "  python refit.py part.stl -a -b -c -a 0.01 holes first, final merge at 10 microns\n"
            "  python refit.py part.stl -b -c -i 2       two B/C cycles before saving\n"
            "  python refit.py part.step -o out.step     STEP input\n"
            "  python refit.py part.stl -j 1             everything sequential (reproducible)\n"
            "\n"
            "report notes (--report), one line per region\n"
            "  [N analytic . N reused . N polygonal]  boundaries rebuilt with the exact\n"
            "      curve; boundaries already good taken from the mesh; boundaries left as a polyline.\n"
            "  boundaries with the planes left polygonal  the face is exact, the\n"
            "      boundaries with the neighboring planes stay the mesh's (second attempt).\n"
            "  contour left polygonal                no new edge at all: the contour\n"
            "      stays identical to the mesh (third attempt, to avoid breaking an\n"
            "      already-closed analytic neighbor).\n"
            "  rejected: ...                         why the region stays tessellated.\n"
            "      'region too small amid tessellated facets' means a primitive fitted\n"
            "      on a fillet zone's noise: better to leave the mesh and finish by hand.\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("input", nargs="?", help=".stl or .step/.stp file")
    p.add_argument("-o", "--output", metavar="FILE", help="output STEP file (default: <name>.step, or <name>_phaseA.step with Phase A alone)")
    p.add_argument("--check", action="store_true", help="check the environment (OpenCascade, numpy, required functions) and exit")

    g = p.add_argument_group("phases (none = A C A 0.005, and C A 0.005 again only if that C refused regions)")
    g.add_argument(
        "-a",
        nargs="?",
        const=-1.0,
        type=float,
        default=None,
        dest="ph_a",
        metavar="TOL",
        action=_PhaseArg,
        help="Phase A: merge coplanar faces. Optional value = max distance of "
        "the vertices from the common plane, in mm (e.g. -a 0.01 merges "
        "faces with deviations up to 10 microns). Without a value: 2e-6 x "
        "diagonal. Can be repeated: 'refit.py x.stl -a -b -c -a 0.005' "
        "does a tight A, B, C and a wide final re-merge",
    )
    g.add_argument("-b", nargs=0, dest="ph_b", action=_PhaseArg, help="Phase B: only through/blind circular holes")
    g.add_argument("-c", nargs=0, dest="ph_c", action=_PhaseArg, help="Phase C: fillets, chamfers, countersinks, spheres, tori, free-form shapes")
    g.add_argument("-i", "--iterations", type=int, default=1, metavar="N", help="repeat the whole phase sequence N times before saving (default 1)")
    g.add_argument("--keep-a", action="store_true", help="also save the shape after the first Phase A, temp/<output name>_phaseA.step")

    g = p.add_argument_group("Phase A")
    g.add_argument(
        "--lin-tol",
        type=float,
        default=None,
        help="max distance of the vertices from the common plane to merge two "
        "faces (mm): this is the INITIAL Phase A's tolerance, the one -a "
        "only changes for the final pass. Default: 2e-6 x diagonal, "
        "minimum 1e-5",
    )
    g.add_argument("--no-cad-edges", action="store_true", help="[A] don't protect the CAD edges recognized by the mesh's texture change (see the note in the source)")
    g.add_argument("--ang-tol", type=float, default=0.005, help="angular tolerance for the classic merge of non-triangular STEP (degrees)")

    g = p.add_argument_group("Phases B and C")
    g.add_argument(
        "--tol",
        type=float,
        default=None,
        help="max distance between a mesh vertex and the surface for the "
        "primitive to be accepted (mm). It's the ONLY tolerance of phases "
        "B and C: all the others derive from it - region growth 10x (and "
        "never beyond 1e-3 x diagonal), the curves on a region's border 2x, "
        "'is it the same surface as the neighbor?' 50x, edge-tolerance "
        "ceiling 20x (see --max-edge-tol). SMALLER = the part stays "
        "closer to the mesh and regions don't overrun past the CAD's "
        "edges, but what the mesh doesn't support stays tessellated. "
        "LARGER = more faces recognized, but the region widens past the "
        "true edge and the part deforms. Does NOT touch Phase A, which "
        "has --lin-tol and the value after -a. Default: 1e-5 x diagonal, "
        "minimum 2e-4 (on a part with a 150 mm diagonal: 1.5e-3), more on a "
        "mesh with noise or with its coordinates cut to a few decimals",
    )
    g.add_argument(
        "--max-edge-tol",
        type=float,
        default=None,
        help="edge tolerance ceiling: a polygonal boundary left on an analytic "
        "face that deviates more than this makes the region get rejected "
        "(mm). Default: 20 x --tol (5 x where the mesh's own error raised "
        "it), and in any case at least 2e-4 x diagonal",
    )
    g.add_argument("--no-seams", action="store_true", help="don't smooth the zigzag seams between faces that meet smoothly (they stay polylines along the mesh's edges)")
    g.add_argument(
        "--no-arcs",
        action="store_true",
        help="don't promote to an exact arc the polylines that sit on a circle "
        "(it's the last step, after all phases: on test8 it removes 288 "
        "edges without moving a single face)",
    )
    g.add_argument(
        "--pcurves",
        action="store_true",
        help="write the edges' 2D curves on the faces too (pcurves). Off by "
        "default, as in the CAD's own files: the reader rebuilds them, and "
        "the file is 5-7 times smaller",
    )
    g.add_argument(
        "--arc-tol",
        type=float,
        default=None,
        help="how far a polyline's vertices can be from the circle for it to "
        "become an arc (mm). Default: 2 x --tol, and failing that 2 x the automatic tolerance",
    )
    g.add_argument(
        "--min-faces",
        type=int,
        default=4,
        help="minimum facets for a group to become a region (default 4). "
        "Besides this, Phase C rejects regions under 12 facets that have "
        "more than 60%% of their boundary resting on other tessellated "
        "facets: those are primitives fitted on noise",
    )
    g.add_argument("--no-sphere", action="store_true", help="[C] don't recognize spheres")
    g.add_argument("--no-cone", action="store_true", help="[C] don't recognize cones")
    g.add_argument("--no-torus", action="store_true", help="[C] don't recognize tori")
    g.add_argument("--no-free", action="store_true", help="[C] don't rebuild free-form fillet patches (B-spline): they stay tessellated or split into little cylinders")
    g.add_argument(
        "--hints",
        metavar="FILE",
        help="[A C] hand fixes (<name>.hints.json, written by the viewer): groups of the input's triangles, each converted as ONE face "
        "of the type given (auto, plane, cylinder, cone, sphere, torus, tube, freeform)",
    )
    g.add_argument(
        "--contours",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="[C] with the CAD's faces read off the mesh by refit/contours.py. An STL in Autodesk's order tells them: converted "
        "once, each as the one face it is. Any other mesh: convert, find the faces the conversion cut into pieces, convert "
        "again with them as hints (temp/<out>.contours.json; the first kept as temp/<out>_pass1.step) - in one process, the mesh read, "
        "the first Phase A and its segmentation made once",
    )

    g = p.add_argument_group("mesh input (STL)")
    g.add_argument(
        "--no-mesh-repair",
        action="store_true",
        help="only CHECK the mesh (holes, non-manifold edges, winding, duplicates, self-intersections) without repairing it. "
        "By default the defects that would break the conversion are repaired with MeshLab (pip install pymeshlab), "
        "one filter per defect, without moving any vertex",
    )
    g.add_argument(
        "--close-holes",
        type=int,
        default=10,
        metavar="N",
        help="close holes of up to N boundary edges (default 10: cracks, a missing triangle). Bigger holes stay open: "
        "no geometry is invented. 0 = never close",
    )

    g = p.add_argument_group("system / output")
    g.add_argument(
        "-j",
        "--threads",
        type=int,
        default=default_threads(),
        metavar="N",
        help="worker processes for the segmentation of Phases B and C and "
        f"for the arcs (default {default_threads()} on this machine, 1 = "
        "everything sequential). Phase A and the in-solid replacements stay "
        "on a single core. The result is the same whatever -j",
    )
    g.add_argument("--validate", action="store_true", help="full BRepCheck at the end of every phase (slow on large shapes)")
    g.add_argument("--report", action="store_true", help="write temp/<output name>_report.txt, beside the output, with the outcome of every region")
    g.add_argument("--log", metavar="FILE", help="write the log to a file (a name without a folder: in temp/, beside the output)")
    g.add_argument("-v", "--verbose", action="store_true", help="per-region detail: curves tried, attempts, rejection reasons")
    g.add_argument("--quiet", action="store_true", help="only warnings and errors")
    g.add_argument("--no-color", action="store_true", help="no ANSI colors")
    return p.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    _enable_vt_windows()
    try:
        sys.stdout.reconfigure(errors="replace")
    except Exception:
        pass
    Log.no_color = args.no_color or not sys.stdout.isatty()
    Log.level = 10 if args.verbose else (30 if args.quiet else 20)
    _set_state(
        MESH_REPAIR=not args.no_mesh_repair, MESH_CLOSE_HOLES=max(0, int(args.close_holes)),
        MESH_SAG=None, MESH_TURN=None, MESH_DIGITS=None, MESH_INFO=None, TOL_FACTOR=1.0, MESH_ERR=0.0,
        UNIT=1.0, UNIT_AUTO=True, SEAMS=SEAMS and not getattr(args, "no_seams", False), HINTS=None, KNOWN=False,
    )
    os.environ["REFIT_TOL_FACTOR"] = "1.0"
    os.environ["REFIT_NO_SEAMS"] = "" if SEAMS else "1"

    if args.check:
        Log.banner("Environment check")
        Log.ok(f"OpenCascade  : {_NS}")
        try:
            import importlib.metadata
            import OCP  # noqa

            Log.ok(f"cadquery-ocp : {importlib.metadata.version('cadquery-ocp')}")
        except Exception:
            pass
        Log.ok(f"numpy        : {np.__version__}")
        try:
            import importlib.metadata

            Log.ok(f"pymeshlab    : {importlib.metadata.version('pymeshlab')} (STL check and repair)")
        except Exception:
            Log.warn("pymeshlab    : not installed - STL defects are reported but not repaired (pip install pymeshlab)")
        Log.ok(f"python       : {sys.version.split()[0]} ({sys.platform})")
        for name, fn in (
            ("BRep_Tool.Pnt", bt_Pnt),
            ("TopExp.FirstVertex", te_FirstVertex),
            ("BRepTools_ReShape", BRepTools_ReShape),
            ("MakeShapeOnMesh", getattr(_BRepBuilderAPI, "BRepBuilderAPI_MakeShapeOnMesh", None)),
            ("UnifySameDomain.KeepShape", getattr(ShapeUpgrade_UnifySameDomain, "KeepShape", None)),
        ):
            (Log.ok if fn is not None else Log.error)(f"{name:<28}: {'ok' if fn is not None else 'MISSING'}")
        return 0

    if not args.input:
        Log.error("Missing input file (.stl or .step). Use -h for help.")
        return 2

    if args.hints:
        try:
            _set_state(HINTS=load_hints(args.hints))
        except (OSError, ValueError) as ex:
            Log.error(f"Hand fixes: can't read {args.hints}: {ex}")
            return 2
        Log.info(f"Hand fixes: {len(HINTS)} group{'s' if len(HINTS) != 1 else ''} from {os.path.basename(args.hints)} ("
                 + ", ".join(f"{h.kind} on {len(h.points)} triangles" for h in HINTS) + ")")

    # phase sequence, in the order written. No flags: DEFAULT_SEQUENCE.
    seq = list(getattr(args, "sequence", None) or [])
    if not seq:
        seq = list(DEFAULT_SEQUENCE)
    stem, _ = os.path.splitext(args.input)
    only_a = all(w == "A" for w, _ in seq)
    out_path = args.output or (f"{stem}_phaseA.step" if only_a else f"{stem}.step")
    # ⚠️ with a STEP input, <name>.step IS the input: the default name would
    # overwrite the file being converted
    if not args.output and os.path.abspath(out_path).lower() == os.path.abspath(args.input).lower():
        out_path = f"{stem}_refit.step"
    t_start = time.perf_counter()

    shape, before = read_input(args.input)
    if UNIT != 1.0:  # (the lengths given are the file's)
        if HINTS:
            _set_state(HINTS=load_hints(args.hints))
        for k in ("tol", "lin_tol", "max_edge_tol", "arc_tol"):
            setattr(args, k, UNIT * getattr(args, k) if getattr(args, k) else None)
        if getattr(args, "sequence", None):
            seq = [(w, v if v is None or v <= 0 else UNIT * v) for w, v in seq]
    # the Phase B/C worker processes are started right away: they take
    # about a second to spin up, and they do it while the first phase runs
    if (not only_a) and args.threads > 1:
        warm_pool(args.threads, before["faces"])

    Log.info("Sequence: " + " ".join(w + ("" if v is None or v <= 0 else f"({v:g})") for w, v in seq))
    contours = bool(getattr(args, "contours", False)) and not only_a
    if not only_a and not getattr(args, "sequence", None):
        Log.info("(C A once more where Phase C refuses regions" + ("; all of it a second time if the contours find faces it cut)" if contours else ")"))
    first_a: List = []
    mesh = shape if contours else None  # (the mesh as read, for contours.py: not read a second time)
    known = _known_pass(shape, args, seq, before, stem, out_path) if contours else None
    if known is None:
        shape, results, after_a = _convert_all(shape, args, seq, before, stem, only_a, first_a, keep=contours)
    if known is not None:
        shape, results, after_a = known
    elif contours:
        shape, results, after_a = _contours_pass(shape, results, after_a, args, seq, before, stem, out_path, first_a, mesh)
        if shape is None:
            return 1
    else:
        _save(shape, out_path, args, before, after_a, results)

    Log.banner("Done")
    st = shape_stats(shape)
    Log.ok(
        f"{before['faces']:,} input faces -> {st['faces']:,} output faces · "
        f"free edges {count_free_edges(shape)} · max tolerance {max_tolerance(shape) / UNIT:.1e} mm "
        f"· {time.perf_counter() - t_start:.1f}s"
    )
    for name, r in results:
        Log.ok(f"Phase {name}: {r.n_ok}/{len(r.regions)} regions converted")
    # (one line per hand fix, the viewer reads them: "Hand fix N: ...")
    for k, h in enumerate(h for h in HINTS or [] if h.row is None):
        (Log.ok if h.done else Log.warn)(f"Hand fix {k + 1} ({h.kind}): " + (h.result or "its triangles weren't found among the facets"))
    close_pool()
    return 0


def run() -> Optional[int]:
    """the command (refit.py, python -m refit): main(), the worker processes closed whatever happens"""
    try:
        return main()
    except KeyboardInterrupt:
        print("\nInterrupted.")
    finally:
        close_pool()


def _save(shape, out_path: str, args, before, after_a, results):
    """write the STEP (read back and mended, see write_step_checked), the report, the log; the shape read back"""
    Log.banner("Saving")
    # ⚠️ THE LAST WORD BEFORE WRITING. Every conversion validates itself,
    # but the checks are local: if something slipped through, this is where it shows.
    if not is_valid(shape):
        Log.warn("the finished part doesn't pass BRepCheck: " + ", ".join(check_detail(shape, 4)))
    _ri = write_step_checked(shape, out_path, src=args.input, pcurves=args.pcurves)
    if is_valid(shape) and not is_valid(_ri):
        Log.warn("valid in memory but not after the STEP write: " + ", ".join(check_detail(_ri, 4)))
    if args.report:
        write_report(side_file(out_path, "_report.txt"), args.input, before, after_a, results)
    if args.log:
        Log.dump(args.log if os.path.dirname(args.log) else os.path.join(os.path.dirname(side_file(out_path, "")), args.log))
    return _ri


# the second conversion with contours.py's hints may have so many times the first one's faces: its hints are faces the
# first one cut, so more of them means a hint spoiled its neighbours (test11, before its faces were read off the file:
# two cones beside a cylinder refused, 105 facets left as they were, 357 -> 460 faces)
CONTOURS_MORE = 1.1


def _save_hints(out_path, groups, **more) -> str:
    """temp/<out>.contours.json, written after the output: the hints in it, an earlier run's gone. The viewer tells by it that
    the output was made with contours"""
    import json

    hf = side_file(out_path, ".contours.json")
    with open(hf, "w", encoding="utf-8") as fh:
        json.dump({"refit_hints": 1, "groups": groups, **more}, fh)
    return hf


def _known_pass(shape, args, seq, before, stem, out_path):
    """
    --contours on an STL whose triangles tell the CAD's faces (tools/stl_order.py): one conversion, each of them one
    face from the start (see known_faces), saved. None when they don't tell them, or when the part isn't valid once
    written: then the faces are looked for in the geometry (_contours_pass).
    """
    t0 = time.perf_counter()
    _set_state(KNOWN=False)
    try:
        from . import contours as ct

        topo = Topo(shape)
        got = ct.file_faces(ct.Mesh(topo), args.input, surfaces=True)
    except (Exception, SystemExit) as ex:
        Log.warn(f"contours.py failed ({type(ex).__name__}: {ex}): the faces are looked for in the geometry")
        return None
    if got is None:
        return None
    given = HINTS
    _set_state(HINTS=known_faces(topo, got[0], got[1], given or []), KNOWN=True)
    Log.info(f"The order of the file's triangles tells the CAD's faces: {sum(len(h.points) > 0 for h in HINTS):,}   [{time.perf_counter() - t0:.1f}s]")
    k = next((i for i, (w, _) in enumerate(seq) if w != "A"), len(seq))
    while True:
        try:
            part, results, after_a = _convert_all(copy_shape(shape), args, seq[:k] + [("K", None)] + seq[k:], before, stem, False, [], arcs=False)
            break
        except _FixRefused:  # (one less at every turn)
            fixes = [h for h in HINTS if h.row is None]
            n = sum(bool(h.result) and not h.done for h in fixes)
            Log.warn(f"{n} of the {len(fixes)} hand fixes refused: their triangles are the file's faces again, the conversion starts over")
            _set_state(HINTS=known_faces(topo, got[0], got[1], fixes), MESH_SAG=None, MESH_TURN=None)
        except Exception as ex:  # (the mesh can still be converted the other way)
            Log.warn(f"The conversion with them failed ({type(ex).__name__}: {ex}): the faces are looked for in the geometry")
            _set_state(HINTS=given, KNOWN=False, MESH_SAG=None, MESH_TURN=None)
            return None
    out = _arcs_saved(part, args, out_path, before, after_a, results)
    if out is not None:
        _save_hints(out_path, [])
        return out, results, after_a
    Log.warn("Not valid once written: converted again, its faces looked for in the geometry")
    _set_state(HINTS=given, KNOWN=False, MESH_SAG=None, MESH_TURN=None)
    return None


def _contours_pass(shape, results, after_a, args, seq, before, stem, out_path, first_a, mesh=None):
    """
    --contours by the geometry: the conversion saved, refit/contours.py's hints for the faces it cut (Contours.hints, on
    the STEP as read back), the conversion again with them - from the first Phase A kept in memory, whose segmentation
    the cache hands back. What tools/refit_contours.py did with two refit.py processes, the same files:
    <out>.contours.json (the --hints groups first; "pass2" = the output's size and mtime once made), <out>_pass1.step,
    in temp/ (side_file).

    A second conversion not valid once written (the first one being so), or with many more faces (CONTOURS_MORE), isn't
    kept; nor is anything changed with nothing to hint or contours.py failing. None on a failure of the second. mesh:
    the input as read (its facets, untouched by the phases), read again from the file if missing or not as many faces as
    the file had.
    """
    import json
    import shutil

    first = shape, results, after_a
    n1, valid1 = count_sub(shape, TopAbs_FACE), is_valid(_save(shape, out_path, args, before, after_a, results))
    p1 = side_file(out_path, "_pass1.step")
    Log.banner("Contours · the faces the conversion cut")
    try:
        from . import contours as ct

        same = mesh is not None and count_sub(mesh, TopAbs_FACE) == before["faces"]
        hs = ct.Contours(ct.R.Topo(mesh if same else ct.R.read_input(args.input)[0])).hints(ct.R.read_input(out_path)[0])
        hs = _hint_units(hs, 1.0 / UNIT)
    except (Exception, SystemExit) as ex:  # (the first conversion is saved: a failure here costs only the second; read_input exits)
        Log.warn(f"contours.py failed ({type(ex).__name__}: {ex}): the conversion stays")
        return first
    given = []
    if args.hints:
        with open(args.hints, encoding="utf-8") as fh:
            given = json.load(fh).get("groups", [])
    hf = _save_hints(out_path, given + hs)
    if not hs:
        Log.info("None: the conversion stays")
        return first
    kinds: Dict[str, int] = defaultdict(int)
    for h in hs:
        kinds[h["type"]] += 1
    Log.info(f"{len(hs)} faces ({', '.join(f'{k} {n}' for k, n in kinds.items())}) -> {os.path.basename(hf)}")
    shutil.copyfile(out_path, p1)
    Log.info(f"The first conversion kept as {os.path.basename(p1)}")
    # (fresh hints - the --hints ones too: the first conversion marked theirs done - and the chord sag measured again,
    # on the second conversion's first Phase C, as a second refit.py process would)
    _set_state(HINTS=load_hints(hf), MESH_SAG=None, MESH_TURN=None)
    Log.banner("Conversion with them")
    again = None
    if same and seq[0][0] == "A":
        lt = seq[0][1] if seq[0][1] is not None and seq[0][1] > 0 else args.lin_tol
        over = facets_over_borders(mesh, lt, not args.no_cad_edges)
        if over:
            Log.info(f"{over} facets of the first Phase A lie across the faces' borders: made again within them")
            again = copy_shape(mesh)
    shape, results, after_a = _convert_all(again, args, seq, before, stem, False, first_a if again is None else [], keep=False, hinted=again is not None)
    if shape is None:
        return shape, results, after_a
    n2 = count_sub(shape, TopAbs_FACE)
    if n2 > CONTOURS_MORE * n1:
        Log.warn(f"{n2} faces with the hints, {n1} without: the first conversion stays")
    elif is_valid(_save(shape, out_path, args, before, after_a, results)) or not valid1:
        st = os.stat(out_path)
        _save_hints(out_path, given + hs, pass2=[st.st_size, st.st_mtime_ns])
        return shape, results, after_a
    else:
        Log.warn("Not valid once written with the hints: the first conversion stays")
    _save(first[0], out_path, args, before, first[2], first[1])  # (over the second one's, the report too)
    _save_hints(out_path, given)
    return first


ARC_TURNS = 5  # times the arcs are made and saved, each without those that broke the file before


def _unfold_slivers(part, args, tol: float):
    """the curved slivers of the part that a file of it, written and read back before the arcs, breaks: flat again (see
    _flat_slivers). Nothing is written for a part with none"""
    if not any(face_surface_type(td_Face(f)) != GeomAbs_Plane and _thinner(td_Face(f), tol) for f in explore(part, TopAbs_FACE)):
        return part
    import tempfile

    lvl, Log.level = Log.level, 100
    try:
        with tempfile.TemporaryDirectory() as d:
            write_step(part, os.path.join(d, "part.step"), src=args.input)
            back = read_step(os.path.join(d, "part.step"))[0]
    except (Exception, SystemExit):  # (read_step exits on a bad file: the arcs' turns will tell)
        return part
    finally:
        Log.level = lvl
    broken = [face_vertices(td_Face(f)) for f in explore(back, TopAbs_FACE)
              if face_surface_type(td_Face(f)) != GeomAbs_Plane and check_detail(td_Face(f))]
    part, n = _flat_slivers(part, broken, tol)
    if n:
        Log.info(f"{n} sliver{'s' if n != 1 else ''} thinner than the tolerance, broken once written: flat triangles again")
    return part


def _broken_faces(back) -> list:
    """the faces of a file read back that make it invalid: those invalid themselves or, with none, those that go along
    an edge the same way as the face across it. ⚠️ The reader turned round a hole of a 0.01 mm2 sphere of test19, 0.15 mm
    long and 0.004 wide: every face valid, the shell not, and with no face to mend the whole conversion was thrown away"""
    F = [td_Face(f) for f in explore(back, TopAbs_FACE)]
    bad = [f for f in F if check_detail(f)]
    if bad or is_valid(back):
        return bad
    edges, along = TopTools_IndexedMapOfShape(), {}
    for i, f in enumerate(F):
        for e in explore(f, TopAbs_EDGE):
            if not bt_Degenerated(td_Edge(e)):
                along.setdefault((edges.Add(e), e.Orientation() == TopAbs_FORWARD), set()).add(i)
    return [F[i] for i in sorted({i for s in along.values() if len(s) > 1 for i in s})]


def _arcs_saved(part, args, out_path, before, after_a, results):
    """
    The arcs on the part, and the file: the shape written, None if it can't be valid once read back.
    ⚠️ WHAT THE FILE BREAKS ARE SLIVERS, AND ARCS ON THEM. Valid in memory, a few faces of test19 under 0.001 mm2 came
    back from the STEP crossing themselves; for them the whole part was converted again the other way: 36 minutes, 536
    CAD faces whole where the file thrown away had 1,312. The slivers go back to flat triangles, and the arcs are made
    again without those on the border of a face that came back broken.
    ⚠️ NEVER THE SAME TURN TWICE: with neither to do nothing changes, and test19 did it twice more, three minutes each.
    And slivers alone are no reason to lose the rest: the file is kept with them.
    """
    from scipy.spatial import cKDTree

    tol = _fit_tol(part, args)
    part = _unfold_slivers(part, args, tol)
    bad: List[np.ndarray] = []
    for turn in range(ARC_TURNS):
        out = _arcs(copy_shape(part), args, bad) if not args.no_arcs else part
        back = _save(out, out_path, args, before, after_a, results)
        if is_valid(back):
            return out
        broken = _broken_faces(back)
        new = [face_vertices(f) for f in broken]
        n = 0
        if turn < ARC_TURNS - 1 and new:
            # (one whose border was already left alone gains nothing from it: flat triangles, if it's narrow)
            had = cKDTree(np.vstack(bad)) if bad else None
            again = [V for V in new if args.no_arcs or had is not None and (had.query(V)[0] < 1e-5).mean() >= 0.8]
            part, n = _flat_slivers(part, new, tol, again)
            new = [V for V in new if not any(V is A for A in again)]
        if turn == ARC_TURNS - 1 or not (n or new):
            break
        bad += new
        Log.warn(f"{len(broken)} face{'s' if len(broken) != 1 else ''} not valid once written: "
                 + (f"{n} sliver{'s' if n != 1 else ''} flat triangles again, " if n else "")
                 + ("the file made again" if args.no_arcs else "the arcs made again without those on the border"))
    # (every face right: only the shell isn't - open like its mesh, or a sliver's hole the wrong way round)
    if (not any(check_detail(td_Face(f)) for f in explore(back, TopAbs_FACE)) and count_free_edges(back) <= count_free_edges(out)
            and abs(shape_volume(back) - shape_volume(out)) <= 1e-3 * abs(shape_volume(out))):
        Log.warn("the file's faces are all valid, its shell isn't: kept")
        return out
    # (as they were in the part: the area of a broken face is no measure)
    was = _came_back(out, [face_vertices(f) for f in broken], tol)
    if was and all(f is not None and _thinner(f, tol) for f in was):
        Log.warn(f"{len(was)} sliver{'s' if len(was) != 1 else ''} not valid once written ({sum(map(face_area, was)):.1g} mm2 in all): the file kept with "
                 + ("them" if len(was) != 1 else "it"))
        return out
    # (what comes out the other way may be worse, and goes over it: this file stays beside)
    if os.path.isfile(out_path):
        import shutil

        kept = side_file(out_path, "_known.step")
        shutil.copyfile(out_path, kept)
        Log.info(f"The conversion with the file's faces kept as {os.path.basename(kept)}")
    return None


def _convert_all(shape, args, seq, before, stem, only_a, first_a: List, keep: bool = False, arcs: bool = True, hinted: bool = False):
    """
    The phases of `seq` (args.iterations times), the needles, the arcs. first_a: the first Phase A's
    (shape, before, after) - kept there when `keep` (a deep copy: the phases after it build on its faces), used
    instead of running it again when there (shape None). A sequence not opening with Phase A keeps the input instead.
    arcs: False stops before them (see _arcs). hinted: the first Phase A keeps to the borders of contours' hints.
    """
    if keep and seq[0][0] != "A":
        first_a[:] = [None, copy_shape(shape)]
    if shape is None and first_a and first_a[0] is None:
        shape = first_a[1]
    results: List[Tuple[str, PhaseResult]] = []
    after_a = before
    n_a = 0
    for it in range(max(1, args.iterations)):
        tag = f" (cycle {it + 1})" if args.iterations > 1 else ""
        todo = list(seq)
        for w, val in todo:  # (SECOND_C is added while it runs)
            if w == "A":
                n_a += 1
                lt = val if (val is not None and val > 0) else args.lin_tol
                titolo = "PHASE A — merging coplanar faces" if n_a == 1 else "PHASE A — re-merging faces"
                if n_a == 1 and first_a and first_a[0] is not None and not keep:
                    shape, bef_a, after_a = first_a[0]
                    Log.info(f"Phase A{tag}: the first conversion's ({count_sub(shape, TopAbs_FACE):,} faces)")
                    continue
                shape, bef_a, after_a = phase_a(shape, lt, args.ang_tol, validate=args.validate, title=titolo + tag, use_barrier=not args.no_cad_edges, hinted=hinted and n_a == 1)
                # ⚠️ 'before' stays the FILE's count, not the first Phase A's:
                # with Phase A not first in sequence (e.g. -b -c -a) otherwise the
                # report would say "994 input faces" instead of 5,682.
                if n_a == 1:
                    if keep and it == 0 and seq[0][0] == "A":
                        first_a[:] = [(copy_shape(shape), bef_a, after_a)]
                    if args.keep_a and not only_a:
                        write_step(shape, side_file(args.output or f"{stem}.step", "_phaseA.step"), src=args.input)
            elif w == "B":
                rb = run_phase(shape, "B", args.tol, args.max_edge_tol, args.min_faces, True, True, True, validate=args.validate, threads=args.threads)
                shape = rb.shape
                results.append(("B" + tag, rb))
            else:
                rc = run_phase(
                    shape,
                    w,
                    args.tol,
                    args.max_edge_tol,
                    args.min_faces,
                    not args.no_sphere,
                    not args.no_cone,
                    not args.no_torus,
                    allow_free=not args.no_free,
                    validate=args.validate,
                    threads=args.threads,
                )
                shape = rc.shape
                results.append((w + tag, rc))
                if w == "C" and rc.n_fail and len(todo) == len(seq) and not getattr(args, "sequence", None):
                    Log.info(f"{rc.n_fail} regions refused: Phase C once more, after the re-merge")
                    todo += SECOND_C
    # a needle triangle left on a rim (see collapse_spikes) goes before the
    # arcs: the rail it interrupted is then one chain
    if not only_a:
        shape, _nn = collapse_spikes(shape)
        if _nn:
            Log.info(f"Needles on the faces' rims collapsed: {_nn}")
    # (!) LAST STEP: polylines that are actually CAD arcs turn back into arcs.
    # This runs at the end because it needs the finished B-Rep: an edge becomes
    # a replaceable chain only once the faces on both its sides are in place.
    if arcs and not (only_a or args.no_arcs):
        shape = _arcs(shape, args)
    return shape, results, after_a


def _fit_tol(shape, args) -> float:
    """the fit's tolerance: --tol, or the part's own"""
    if args.tol and args.tol > 0:
        return args.tol
    V = Topo(shape).vpos
    return auto_tol(float(np.linalg.norm(V.max(axis=0) - V.min(axis=0))) if len(V) else 1.0)


def _arcs(shape, args, skip: Sequence[np.ndarray] = ()):
    """the arcs' passes (snap_arcs), then the seams'; skip: vertices of faces whose borders stay as they are"""
    Log.banner("Arcs · the polylines that used to be CAD curves")
    # ⚠️ TWICE THE FIT TOLERANCE (matrix of 28/11/2026, 18 meshes, -j 1):
    # 2x turns +174 polylines into arcs (-98 B-spline edges) with the
    # same faces, deviation and CAD comparison; 1x leaves them broken,
    # 3x starts to move the output (test16 max deviation +38%)
    _tolA = args.arc_tol if args.arc_tol and args.arc_tol > 0 else ARC_TOL_FACTOR * _fit_tol(shape, args)
    # ⚠️ AGAIN, while it finds something: a chain is judged with its
    # neighbors as they are, and once theirs have become curves it can
    # pass (a second pass: test9 -118 edges, 42 of them exact
    # intersections; test13 351 -> 283; a third finds nothing)
    _memo: set = set()
    for _pass in range(3):
        shape, _n = snap_arcs(shape, _tolA, skip=skip, title="Arcs" if _pass == 0 else f"Arcs (pass {_pass + 1})", memo=_memo, threads=args.threads)
        if not _n:
            break
    # ⚠️ THE ZIGZAGS ONLY ONCE THE EXACT CURVES HAVE HAD EVERY PASS. A
    # seam's smooth curve takes whatever chain it fits, and in the same
    # pass as the others it took, the first time round, runs that the
    # second pass would have made a circle of (a section of test18: a
    # 0.3 mm arc between two patches, 118 circles -> 117). So the seams
    # get passes of their own, after the last one that found an exact
    # curve; the exact curves are still tried first in these too.
    if SEAMS:
        for _pass in range(3):
            shape, _n = snap_arcs(shape, _tolA, skip=skip, title="Arcs (seams)" if _pass == 0 else f"Arcs (seams, pass {_pass + 1})", memo=_memo, threads=args.threads, seams=True)
            if not _n:
                break
    return shape
