# 1. IMPORT OpenCascade (cadquery's OCP or pythonocc's OCC.Core)
# =============================================================================


import importlib
import sys

def _load_occ():
    for ns in ("OCP", "OCC.Core"):
        try:
            importlib.import_module(ns + ".gp")
            return ns
        except ImportError:
            continue
    return None


_NS = _load_occ()
if _NS is None:
    print("\n[X] OpenCascade not found.\n    pip install cadquery-ocp   (or conda install -c conda-forge pythonocc-core)\n", file=sys.stderr)
    sys.exit(2)


def _m(name: str):
    return importlib.import_module(f"{_NS}.{name}")


def _st(cls, name: str):
    """
    STATIC method of an OCC class, whatever the binding:
      OCP        : BRep_Tool.Pnt_s
      pythonocc  : BRep_Tool.Pnt   (or brep_tool.Pnt / BRep_Tool_Pnt)
    """
    for nm in (name + "_s", name):
        f = getattr(cls, nm, None)
        if callable(f):
            return f
    mod = sys.modules.get(cls.__module__)
    for nm in (f"{cls.__name__}_{name}",):
        f = getattr(mod, nm, None) if mod else None
        if callable(f):
            return f
    low = getattr(mod, cls.__name__.lower(), None) if mod else None
    f = getattr(low, name, None) if low is not None else None
    if callable(f):
        return f
    raise AttributeError(f"{cls.__name__}.{name} not available in {_NS}")


_gp = _m("gp")
_Geom = _m("Geom")
_Geom2d = _m("Geom2d")
_TopAbs = _m("TopAbs")
_TopoDS = _m("TopoDS")
_TopExp = _m("TopExp")
_TopTools = _m("TopTools")
_BRep = _m("BRep")
_BRepAdaptor = _m("BRepAdaptor")
_BRepBuilderAPI = _m("BRepBuilderAPI")
_BRepGProp = _m("BRepGProp")
_GProp = _m("GProp")
_GeomAbs = _m("GeomAbs")
_ShapeUpgrade = _m("ShapeUpgrade")
_ShapeFix = _m("ShapeFix")
_BRepCheck = _m("BRepCheck")
_STEPControl = _m("STEPControl")
_IFSelect = _m("IFSelect")
_Interface = _m("Interface")
_BRepTools = _m("BRepTools")
_ShapeAnalysis = _m("ShapeAnalysis")
_BRepClass3d = _m("BRepClass3d")
_TColgp = _m("TColgp")
_TColStd = _m("TColStd")
_Geom2dAPI = _m("Geom2dAPI")
_TopLoc = _m("TopLoc")
_BRepMesh = _m("BRepMesh")
try:
    _Coll = _m("collections")
except ImportError:
    _Coll = None


def _cls(mod, old: str, *new: str):
    """
    Collection class by its classic typedef name, or by the template name.
    ⚠️ OCP 8 (OpenCascade 8) no longer exports the typedefs: in place of
    TopTools_IndexedMapOfShape there is only OCP.collections.
    IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher, and the script died on
    import. Both spellings are looked up, the old one first.
    """
    c = getattr(mod, old, None)
    if c is not None:
        return c
    for nm in new:
        c = getattr(_Coll, nm, None) if _Coll is not None else None
        if c is not None:
            return c
    raise AttributeError(f"{old} not available in {_NS}")

gp_Pnt, gp_Dir, gp_Vec, gp_Ax2, gp_Ax3, gp_Pnt2d = (_gp.gp_Pnt, _gp.gp_Dir, _gp.gp_Vec, _gp.gp_Ax2, _gp.gp_Ax3, _gp.gp_Pnt2d)
gp_Vec2d = _gp.gp_Vec2d
Poly_Triangulation = _m("Poly").Poly_Triangulation
Poly_Triangle = _m("Poly").Poly_Triangle
TopAbs_FACE = _TopAbs.TopAbs_FACE
TopAbs_WIRE = _TopAbs.TopAbs_WIRE
TopAbs_EDGE = _TopAbs.TopAbs_EDGE
TopAbs_VERTEX = _TopAbs.TopAbs_VERTEX
TopAbs_SOLID = _TopAbs.TopAbs_SOLID
TopAbs_SHELL = _TopAbs.TopAbs_SHELL
TopAbs_REVERSED = _TopAbs.TopAbs_REVERSED
TopAbs_FORWARD = _TopAbs.TopAbs_FORWARD
TopAbs_OUT = _TopAbs.TopAbs_OUT
TopAbs_IN = _TopAbs.TopAbs_IN
TopExp_Explorer = _TopExp.TopExp_Explorer
TopTools_IndexedMapOfShape = _cls(_TopTools, "TopTools_IndexedMapOfShape", "IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher", "IndexedMap_TopoDS_Shape")
TopTools_IndexedDataMapOfShapeListOfShape = _cls(_TopTools, "TopTools_IndexedDataMapOfShapeListOfShape", "IndexedDataMap_TopoDS_Shape_List_TopoDS_Shape_TopTools_ShapeMapHasher")
TColgp_Array2OfPnt = _cls(_TColgp, "TColgp_Array2OfPnt", "Array2_gp_Pnt")
TColgp_Array1OfPnt2d = _cls(_TColgp, "TColgp_Array1OfPnt2d", "Array1_gp_Pnt2d")
TColgp_HArray1OfPnt2d = _cls(_TColgp, "TColgp_HArray1OfPnt2d", "HArray1_gp_Pnt2d")
TColgp_HArray1OfPnt = _cls(_TColgp, "TColgp_HArray1OfPnt", "HArray1_gp_Pnt")
TColStd_Array1OfReal = _cls(_TColStd, "TColStd_Array1OfReal", "Array1_double")
TColStd_Array1OfInteger = _cls(_TColStd, "TColStd_Array1OfInteger", "Array1_int")
TColStd_HArray1OfReal = _cls(_TColStd, "TColStd_HArray1OfReal", "HArray1_double")
BRep_Tool = _BRep.BRep_Tool
BRep_Builder = _BRep.BRep_Builder
BRepAdaptor_Surface = _BRepAdaptor.BRepAdaptor_Surface
BRepAdaptor_Curve = _BRepAdaptor.BRepAdaptor_Curve
GeomAbs_Plane = _GeomAbs.GeomAbs_Plane
GeomAbs_Cylinder = _GeomAbs.GeomAbs_Cylinder
GeomAbs_Cone = _GeomAbs.GeomAbs_Cone
GeomAbs_Sphere = _GeomAbs.GeomAbs_Sphere
GeomAbs_Torus = _GeomAbs.GeomAbs_Torus
GeomAbs_Line = _GeomAbs.GeomAbs_Line
GeomAbs_Circle = _GeomAbs.GeomAbs_Circle
GeomAbs_Ellipse = _GeomAbs.GeomAbs_Ellipse
GProp_GProps = _GProp.GProp_GProps
BRepCheck_Analyzer = _BRepCheck.BRepCheck_Analyzer
BRepCheck_Wire = _BRepCheck.BRepCheck_Wire
TopoDS_Compound = _TopoDS.TopoDS_Compound
TopoDS_Shell = _TopoDS.TopoDS_Shell
TopoDS_Face = _TopoDS.TopoDS_Face
TopoDS_Wire = _TopoDS.TopoDS_Wire
TopoDS_Edge = _TopoDS.TopoDS_Edge
TopoDS_Vertex = _TopoDS.TopoDS_Vertex
ShapeUpgrade_UnifySameDomain = _ShapeUpgrade.ShapeUpgrade_UnifySameDomain
ShapeFix_Shape = _ShapeFix.ShapeFix_Shape
ShapeFix_Solid = _ShapeFix.ShapeFix_Solid
STEPControl_Reader = _STEPControl.STEPControl_Reader
STEPControl_Writer = _STEPControl.STEPControl_Writer
STEPControl_AsIs = _STEPControl.STEPControl_AsIs
IFSelect_RetDone = _IFSelect.IFSelect_RetDone
BRepBuilderAPI_MakeEdge = _BRepBuilderAPI.BRepBuilderAPI_MakeEdge
BRepBuilderAPI_MakeWire = _BRepBuilderAPI.BRepBuilderAPI_MakeWire
BRepBuilderAPI_MakeFace = _BRepBuilderAPI.BRepBuilderAPI_MakeFace
BRepBuilderAPI_MakeSolid = _BRepBuilderAPI.BRepBuilderAPI_MakeSolid
BRepTools_ReShape = _BRepTools.BRepTools_ReShape
BRepClass3d_SolidClassifier = _BRepClass3d.BRepClass3d_SolidClassifier
ShapeAnalysis_ShapeTolerance = _ShapeAnalysis.ShapeAnalysis_ShapeTolerance
Geom_Plane = _Geom.Geom_Plane
Geom_CylindricalSurface = _Geom.Geom_CylindricalSurface
Geom_ConicalSurface = _Geom.Geom_ConicalSurface
Geom_SphericalSurface = _Geom.Geom_SphericalSurface
Geom_ToroidalSurface = _Geom.Geom_ToroidalSurface
Geom_Line = _Geom.Geom_Line
Geom_Circle = _Geom.Geom_Circle
Geom_Ellipse = _Geom.Geom_Ellipse
Geom_Hyperbola = _Geom.Geom_Hyperbola
Geom2d_BSplineCurve = _Geom2d.Geom2d_BSplineCurve
Geom_BSplineSurface = _Geom.Geom_BSplineSurface
TopLoc_Location = _TopLoc.TopLoc_Location


# --- cast TopoDS_Shape -> subtype -------------------------------------------
def _cast(kind: str):
    holder = getattr(_TopoDS, "topods", None)
    if holder is not None and hasattr(holder, kind):
        return getattr(holder, kind)
    fn = getattr(_TopoDS, "topods_" + kind, None)
    if fn is not None:
        return fn
    cls = getattr(_TopoDS, "TopoDS", None)
    if cls is not None:
        for nm in (kind + "_s", kind):
            f = getattr(cls, nm, None)
            if callable(f):
                return f
    raise AttributeError(f"cast TopoDS -> {kind} not available in {_NS}")


td_Face, td_Edge, td_Vertex = _cast("Face"), _cast("Edge"), _cast("Vertex")
td_Shell, td_Wire, td_Solid = _cast("Shell"), _cast("Wire"), _cast("Solid")

# --- static methods used everywhere -----------------------------------------
bt_Pnt = _st(BRep_Tool, "Pnt")
bt_Tolerance = _st(BRep_Tool, "Tolerance")
bt_Range = _st(BRep_Tool, "Range")
bt_Curve = _st(BRep_Tool, "Curve")
bt_Surface = _st(BRep_Tool, "Surface")
bt_Degenerated = _st(BRep_Tool, "Degenerated")
bt_Triangulation = _st(BRep_Tool, "Triangulation")
te_FirstVertex = _st(_TopExp.TopExp, "FirstVertex")
te_LastVertex = _st(_TopExp.TopExp, "LastVertex")
te_MapShapes = _st(_TopExp.TopExp, "MapShapes")
te_MapAncestors = _st(_TopExp.TopExp, "MapShapesAndAncestors")
gp_Surface = _st(_BRepGProp.BRepGProp, "SurfaceProperties")
gp_Volume = _st(_BRepGProp.BRepGProp, "VolumeProperties")
gp_Linear = _st(_BRepGProp.BRepGProp, "LinearProperties")
brt_OuterWire = _st(_BRepTools.BRepTools, "OuterWire")


def _iface_set(key: str, val: str) -> None:
    IS = _Interface.Interface_Static
    for fn in ("SetCVal_s", "SetCVal"):
        if hasattr(IS, fn):
            try:
                getattr(IS, fn)(key, val)
                return
            except Exception:
                pass

