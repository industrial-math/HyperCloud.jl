"""Loading CAD models (STEP, IGES, BREP, build123d scripts, STL), units, face names, and writing named STEP files.

Internally a B-rep is kept in its *model units*: millimetres for STEP and IGES (OpenCASCADE converts the file's unit
to millimetres when it reads them), the declared ``--units`` for BREP files, build123d scripts and STL files.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import os
import runpy
import sys
from dataclasses import dataclass, field

import numpy as np

# metres per unit
UNITS = {"m": 1.0, "dm": 0.1, "cm": 1e-2, "mm": 1e-3, "um": 1e-6, "in": 0.0254, "ft": 0.3048}


class Cad2SurfError(Exception):
    """An input the converter refuses, or a mesh that fails a check. The message says what to change."""


@contextlib.contextmanager
def quiet():
    """Silences OpenCASCADE's messages on stdout (STEP statistics) for the duration of the block."""
    import ctypes

    libc = ctypes.CDLL(None)
    sys.stdout.flush()
    libc.fflush(None)
    try:
        saved = os.dup(1)
    except OSError:
        yield
        return
    devnull = os.open(os.devnull, os.O_WRONLY)
    try:
        os.dup2(devnull, 1)
        yield
    finally:
        libc.fflush(None)
        os.dup2(saved, 1)
        os.close(saved)
        os.close(devnull)


def unit_name(metres: float) -> str | None:
    for k, v in UNITS.items():
        if abs(v - metres) <= 1e-12 * v:
            return k
    return None


def metres_per_unit(name: str) -> float:
    try:
        return UNITS[name]
    except KeyError:
        raise Cad2SurfError(f"unknown unit {name!r}; known: {', '.join(UNITS)}") from None


def sha256(path: str) -> str:
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


@dataclass
class Model:
    """A loaded input. ``shape`` is a TopoDS_Shape (B-rep inputs) or None (STL, then ``triangles`` holds the soup)."""

    source: str
    kind: str                     # "step", "iges", "brep", "script", "stl"
    model_unit_m: float           # metres per model unit (the unit of the coordinates in `shape`)
    source_unit: str              # the file's own length unit (as declared or read)
    shape: object = None
    faces: list = field(default_factory=list)          # TopoDS_Face, unique, in first-seen order
    face_names: list = field(default_factory=list)     # name per face ("" if none)
    name_origin: str = "default"
    stl: tuple | None = None      # (X (n, 3), triangles (m, 3)) for STL input


def unique_subshapes(shape, typ):
    """Sub-shapes of a type, each once, in the order TopExp_Explorer first meets them (as TopExp::MapShapes)."""
    from OCP.TopExp import TopExp_Explorer

    ex = TopExp_Explorer(shape, typ)
    out, seen = [], {}
    while ex.More():
        c = ex.Current()
        bucket = seen.setdefault(hash(c), [])
        if not any(c.IsSame(o) for o in bucket):
            bucket.append(c)
            out.append(c)
        ex.Next()
    return out


def _faces(shape):
    from OCP.TopAbs import TopAbs_FACE
    from OCP.TopoDS import TopoDS

    return [TopoDS.Face(f) for f in unique_subshapes(shape, TopAbs_FACE)]


def _check_one_solid(shape, source):
    from OCP.TopAbs import TopAbs_SOLID, TopAbs_SHELL
    from OCP.BRepCheck import BRepCheck_Analyzer

    solids = unique_subshapes(shape, TopAbs_SOLID)
    if len(solids) != 1:
        shells = unique_subshapes(shape, TopAbs_SHELL)
        raise Cad2SurfError(
            f"{source}: {len(solids)} solids ({len(shells)} shells); cad2surf converts exactly one solid. Assemblies "
            "and multi-body parts are not supported: fuse the bodies into one solid in the CAD program, or export "
            "the fluid region as one solid")
    if not BRepCheck_Analyzer(shape).IsValid():
        raise Cad2SurfError(f"{source}: the solid is not valid (BRepCheck_Analyzer); repair it in the CAD program")
    return solids[0]


def _read_step(path):
    from OCP.STEPControl import STEPControl_Reader
    from OCP.IFSelect import IFSelect_RetDone

    rd = STEPControl_Reader()
    with quiet():
        if rd.ReadFile(path) != IFSelect_RetDone:
            raise Cad2SurfError(f"{path}: not a readable STEP file")
        rd.TransferRoots()
    local_mm = _step_length_unit(path) * 1e3                 # millimetres per file unit
    shape = rd.OneShape()
    if rd.SystemLengthUnit() != 1.0:
        raise Cad2SurfError(f"{path}: unexpected OpenCASCADE system unit {rd.SystemLengthUnit()} mm")
    tr = rd.WS().TransferReader()
    # (while the reader is alive: its transfer map is gone with it)
    return shape, local_mm, [_entity_name(tr.EntityFromShapeResult(f, 1)) for f in _faces(shape)]


_SI_PREFIX = {"$": 1.0, ".KILO.": 1e3, ".DECI.": 0.1, ".CENTI.": 1e-2, ".MILLI.": 1e-3, ".MICRO.": 1e-6,
              ".NANO.": 1e-9}
_CONVERSION = {"INCH": 0.0254, "FOOT": 0.3048, "MILLIMETRE": 1e-3, "METRE": 1.0, "CENTIMETRE": 1e-2}


def _step_length_unit(path):
    """Metres per length unit of a STEP file, from its LENGTH_UNIT entities (OCC converts to mm when reading but does
    not report the unit it converted from)."""
    import re

    text = open(path, encoding="latin-1").read()
    found = set()
    for ent in re.findall(r"\(\s*LENGTH_UNIT\s*\(\s*\)[^;]*;|\([^;]*LENGTH_UNIT\s*\(\s*\)[^;]*;", text):
        si = re.search(r"SI_UNIT\s*\(\s*([^,\s]+)\s*,\s*\.METRE\.\s*\)", ent)
        cb = re.search(r"CONVERSION_BASED_UNIT\s*\(\s*'([^']*)'", ent)
        if si and si.group(1) in _SI_PREFIX:
            found.add(_SI_PREFIX[si.group(1)])
        elif cb and cb.group(1).upper() in _CONVERSION:
            found.add(_CONVERSION[cb.group(1).upper()])
        else:
            raise Cad2SurfError(f"{path}: unknown STEP length unit {ent.strip()[:120]!r}")
    if not found:
        raise Cad2SurfError(f"{path}: no LENGTH_UNIT in the STEP file")
    if len(found) > 1:
        raise Cad2SurfError(f"{path}: several length units in one STEP file ({sorted(found)} m); not supported")
    return found.pop()


def _entity_name(ent):
    if ent is None:
        return ""
    try:
        n = ent.Name()
        return "" if n is None else n.ToCString().strip()
    except AttributeError:
        return ""


def _read_iges(path):
    from OCP.IGESControl import IGESControl_Reader
    from OCP.IFSelect import IFSelect_RetDone

    rd = IGESControl_Reader()
    with quiet():
        if rd.ReadFile(path) != IFSelect_RetDone:
            raise Cad2SurfError(f"{path}: not a readable IGES file")
        rd.TransferRoots()
    return rd.OneShape()


def _read_brep(path):
    from OCP.BRep import BRep_Builder
    from OCP.BRepTools import BRepTools
    from OCP.TopoDS import TopoDS_Shape

    s = TopoDS_Shape()
    if not BRepTools.Read_s(s, path, BRep_Builder()):
        raise Cad2SurfError(f"{path}: not a readable BREP file")
    return s


def _read_script(path):
    """A build123d part script: runs it and takes `part` (and optionally `face_names`, `units`)."""
    ns = runpy.run_path(path, run_name="cad2surf_part")
    if "part" not in ns:
        raise Cad2SurfError(f"{path}: a part script must define `part` (a build123d Part/Solid or a TopoDS_Shape)")
    part = ns["part"]
    shape = getattr(part, "wrapped", part)
    return shape, ns.get("face_names"), ns.get("units")


def _read_stl(path):
    from OCP.RWStl import RWStl

    with quiet():
        tri = RWStl.ReadFile_s(path)
    if tri is None or tri.NbTriangles() == 0:
        raise Cad2SurfError(f"{path}: no triangles read")
    X = np.array([[tri.Node(i).X(), tri.Node(i).Y(), tri.Node(i).Z()] for i in range(1, tri.NbNodes() + 1)])
    T = np.array([tri.Triangle(j).Get() for j in range(1, tri.NbTriangles() + 1)], dtype=np.int64) - 1
    return X, T


def load(path: str, units: str | None = None, names: str | dict | None = None) -> Model:
    """Reads a CAD model. ``units`` is required for BREP, STL and part scripts without a `units` variable; for STEP it
    must agree with the file's unit if given. ``names``: a mapping file (path) or dict, see `assign_names`."""
    if not os.path.isfile(path):
        raise Cad2SurfError(f"no file {path!r}")
    ext = os.path.splitext(path)[1].lower()
    step_names = None
    if ext in (".step", ".stp"):
        shape, local_mm, step_names = _read_step(path)
        file_m = local_mm * 1e-3
        src_unit = unit_name(file_m) or f"{file_m:g} m"
        if units is not None and abs(metres_per_unit(units) - file_m) > 1e-12 * file_m:
            raise Cad2SurfError(f"{path}: --units {units} contradicts the file's length unit ({src_unit}); "
                                "STEP files carry their unit, leave --units out")
        m = Model(path, "step", 1e-3, src_unit, shape)
    elif ext in (".iges", ".igs"):
        shape = _read_iges(path)
        # OpenCASCADE converts IGES coordinates to millimetres using the file's global section.
        m = Model(path, "iges", 1e-3, units or "mm", shape)
    elif ext in (".brep", ".brp"):
        if units is None:
            raise Cad2SurfError(f"{path}: a BREP file has no units; give --units (e.g. --units mm)")
        m = Model(path, "brep", metres_per_unit(units), units, _read_brep(path))
    elif ext == ".py":
        shape, script_names, script_units = _read_script(path)
        u = units or script_units
        if u is None:
            raise Cad2SurfError(f"{path}: give --units or define `units = \"mm\"` in the part script")
        m = Model(path, "script", metres_per_unit(u), u, shape)
        if names is None and script_names is not None:
            names = script_names
    elif ext == ".stl":
        if units is None:
            raise Cad2SurfError(f"{path}: STL files have no units; --units is required (e.g. --units mm)")
        m = Model(path, "stl", metres_per_unit(units), units, stl=_read_stl(path))
        if names is not None:
            raise Cad2SurfError("--names needs a B-rep input (STEP, IGES, BREP, part script); an STL file is one patch")
        m.face_names = ["stl"]
        return m
    else:
        raise Cad2SurfError(f"{path}: unknown input type {ext!r}; expected .step/.stp, .iges/.igs, .brep, .py "
                            "(build123d part script) or .stl")
    _check_one_solid(m.shape, path)
    m.faces = _faces(m.shape)
    if step_names is not None:
        got = step_names
        if any(got):
            m.face_names, m.name_origin = got, "step"
    if not m.face_names:
        m.face_names = [""] * len(m.faces)
    if names is not None:
        assign_names(m, names)
    m.face_names = [n or f"face{k + 1}" for k, n in enumerate(m.face_names)]
    return m


def assign_names(m: Model, names):
    """Face names from a mapping: a JSON file or dict, either ``{"1": "inlet", ...}`` (CAD face numbers in cad2surf's
    order, see the sidecar) or ``{"inlet": [x, y, z], "walls": [[x, y, z], ...]}`` (each point selects the CAD face
    nearest to it; points in the units of the input file). Unnamed faces keep their STEP name or get ``face<k>``."""
    if isinstance(names, str):
        with open(names) as f:
            names = json.load(f)
    if not isinstance(names, dict) or not names:
        raise Cad2SurfError("--names must be a non-empty JSON object")
    out = list(m.face_names)
    by_index = all(isinstance(v, str) for v in names.values())
    if by_index:
        for k, v in names.items():
            try:
                i = int(k)
            except ValueError:
                raise Cad2SurfError(f"--names: key {k!r} is not a face number (values are names, so keys must be "
                                    "1-based face numbers)") from None
            if not 1 <= i <= len(m.faces):
                raise Cad2SurfError(f"--names: face {i} does not exist (the part has {len(m.faces)} faces)")
            out[i - 1] = v
    else:
        to_model = _source_to_model(m)
        diag = bbox_diagonal(m.shape)
        for name, pts in names.items():
            pts = np.asarray(pts, dtype=float)
            if pts.ndim == 1:
                pts = pts[None, :]
            if pts.shape[1] != 3:
                raise Cad2SurfError(f"--names: {name!r} needs a point [x, y, z] or a list of points")
            for p in pts:
                k, d = nearest_face(m.faces, p * to_model)
                if d > 1e-6 * diag:
                    raise Cad2SurfError(f"--names: the point {list(p)} for {name!r} is {d / to_model:g} away from the "
                                        "nearest face; give a point on the face")
                out[k] = name
    m.face_names = out
    m.name_origin = "mapping"


def _source_to_model(m: Model) -> float:
    if m.kind == "step":
        return metres_per_unit(m.source_unit) / m.model_unit_m if m.source_unit in UNITS else 1.0
    return 1.0


def nearest_face(faces, p):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.gp import gp_Pnt

    v = BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float, p))).Vertex()
    best = (None, np.inf)
    for k, f in enumerate(faces):
        d = BRepExtrema_DistShapeShape(v, f)
        d.Perform()
        if d.IsDone() and d.Value() < best[1]:
            best = (k, d.Value())
    return best


def bbox(shape):
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib

    b = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, b, False, False)
    lo = b.CornerMin()
    hi = b.CornerMax()
    return np.array([lo.X(), lo.Y(), lo.Z()]), np.array([hi.X(), hi.Y(), hi.Z()])


def bbox_diagonal(shape):
    lo, hi = bbox(shape)
    return float(np.linalg.norm(hi - lo))


def write_step(part, path: str, face_names: dict | None = None, units: str = "mm"):
    """Writes a solid (build123d object or TopoDS_Shape) to STEP with the face names in the file
    (``ADVANCED_FACE('inlet', ...)``), where cad2surf (and most CAD programs) read them back. ``face_names`` maps a
    name to a point (or a list of points) on the face(s), in the part's units. Coordinates are written as they are,
    declared in ``units``."""
    from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs
    from OCP.STEPConstruct import STEPConstruct
    from OCP.TCollection import TCollection_HAsciiString
    from OCP.Interface import Interface_Static
    from OCP.IFSelect import IFSelect_RetDone

    shape = getattr(part, "wrapped", part)
    faces = _faces(shape)
    names = [""] * len(faces)
    for name, pts in (face_names or {}).items():
        pts = np.asarray(pts, dtype=float)
        for p in (pts[None, :] if pts.ndim == 1 else pts):
            k, d = nearest_face(faces, p)
            if d > 1e-6 * bbox_diagonal(shape):
                raise Cad2SurfError(f"write_step: the point {list(p)} for {name!r} is not on a face")
            names[k] = name
    unit = {"mm": "MM", "m": "M", "cm": "CM", "in": "INCH", "um": "UM", "ft": "FT", "dm": "DM"}[units]
    with quiet():
        # the shape's coordinates are in `units`: the session unit and the file unit are both `units` (no rescaling)
        w = STEPControl_Writer()
        w.Model().SetLocalLengthUnit(UNITS[units] * 1e3)
        w.Model().SetWriteLengthUnit(UNITS[units] * 1e3)
        Interface_Static.SetCVal_s("write.step.unit", unit)
        w.Transfer(shape, STEPControl_AsIs)
        fp = w.WS().TransferWriter().FinderProcess()
        for f, n in zip(faces, names):
            if n:
                ent = STEPConstruct.FindEntity_s(fp, f)
                if ent is None:
                    raise Cad2SurfError("write_step: face not found in the STEP model")
                ent.SetName(TCollection_HAsciiString(n))
        ok = w.Write(path)
        Interface_Static.SetCVal_s("write.step.unit", "MM")
    if ok != IFSelect_RetDone:
        raise Cad2SurfError(f"write_step: writing {path} failed")
