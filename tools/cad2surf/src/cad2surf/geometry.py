"""Loading CAD models (STEP, IGES, BREP, build123d scripts, STL), units, face names, and writing named STEP files.

Internally a B-rep is kept in its *model units*: millimetres for STEP and IGES (OpenCASCADE converts the file's unit
to millimetres when it reads them), the declared ``--units`` for BREP files, build123d scripts and STL files.
"""

from __future__ import annotations

import contextlib
import hashlib
import json
import math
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
    source_unit_m: float | None = None   # exact file unit for STEP and IGES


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
    if not BRepCheck_Analyzer(solids[0]).IsValid():
        raise Cad2SurfError(f"{source}: the solid is not valid (BRepCheck_Analyzer); repair it in the CAD program")
    return solids[0]


def _read_step(path):
    from OCP.STEPControl import STEPControl_Reader
    from OCP.IFSelect import IFSelect_RetDone

    rd = STEPControl_Reader()
    with quiet():
        if rd.ReadFile(path) != IFSelect_RetDone:
            raise Cad2SurfError(f"{path}: not a readable STEP file")
        file_m = _step_length_unit(rd.StepModel(), path)
        rd.SetSystemLengthUnit(1.0)   # model coordinate unit: mm
        rd.TransferRoots()
    shape = rd.OneShape()
    if rd.SystemLengthUnit() != 1.0:
        raise Cad2SurfError(f"{path}: unexpected OpenCASCADE system unit {rd.SystemLengthUnit()} mm")
    shape = _check_one_solid(shape, path)
    tr = rd.WS().TransferReader()
    # (while the reader is alive: its transfer map is gone with it)
    return shape, file_m, [_entity_name(tr.EntityFromShapeResult(f, 1)) for f in _faces(shape)]


def _step_length_unit(step, path):
    """Resolve the length units assigned to STEP contexts, in metres."""
    from OCP.STEPConstruct import STEPConstruct_UnitContext
    from OCP.StepBasic import (StepBasic_ConversionBasedUnitAndLengthUnit, StepBasic_LengthUnit,
                               StepBasic_SiUnitAndLengthUnit, StepBasic_sunMetre)

    def metres(unit, seen):
        if unit in seen:
            raise Cad2SurfError(f"{path}: cyclic STEP length unit conversion")
        if isinstance(unit, StepBasic_ConversionBasedUnitAndLengthUnit):
            factor = unit.ConversionFactor()
            return factor.ValueComponent() * metres(factor.UnitComponent().NamedUnit(), seen | {unit})
        if isinstance(unit, StepBasic_SiUnitAndLengthUnit) and unit.Name() == StepBasic_sunMetre:
            return STEPConstruct_UnitContext.ConvertSiPrefix_s(unit.Prefix()) if unit.HasPrefix() else 1.0
        raise Cad2SurfError(f"{path}: unsupported STEP length unit ({type(unit).__name__})")

    length_types = (StepBasic_ConversionBasedUnitAndLengthUnit, StepBasic_SiUnitAndLengthUnit, StepBasic_LengthUnit)
    factors = []
    for i in range(1, step.NbEntities() + 1):
        context = step.Value(i)
        if hasattr(context, "UnitsValue") and hasattr(context, "NbUnits"):
            for j in range(1, context.NbUnits() + 1):
                unit = context.UnitsValue(j)
                if isinstance(unit, length_types):
                    factors.append(metres(unit, set()))
    if not factors:
        raise Cad2SurfError(f"{path}: no STEP length unit assigned to a representation context")
    if any(not (f > 0 and math.isfinite(f)) for f in factors):
        raise Cad2SurfError(f"{path}: invalid STEP length unit conversion factor")
    if any(not math.isclose(f, factors[0], rel_tol=1e-12) for f in factors):
        raise Cad2SurfError(f"{path}: several length units in one STEP file ({sorted(set(factors))} m); not supported")
    return factors[0]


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
        header = rd.IGESModel().GlobalSection()
        if header.Scale() != 1 or header.CascadeUnit() != 1:
            raise Cad2SurfError(f"{path}: unsupported IGES scale or OpenCASCADE system unit")
        # UnitValue returns millimetres per file unit (e.g. 25.4 for INCH).
        if not 1 <= header.UnitFlag() <= 11 or header.UnitFlag() == 3:
            raise Cad2SurfError(f"{path}: unknown IGES length unit (flag {header.UnitFlag()})")
        file_m = header.UnitValue() * 1e-3
        rd.TransferRoots()
    return rd.OneShape(), file_m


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
    from OCP.TopoDS import TopoDS_Shape

    ns = runpy.run_path(path, run_name="cad2surf_part")
    if "part" not in ns:
        raise Cad2SurfError(f"{path}: a part script must define `part` (a build123d Part/Solid or a TopoDS_Shape)")
    part = ns["part"]
    shape = getattr(part, "wrapped", part)
    if not isinstance(shape, TopoDS_Shape) or shape.IsNull():
        raise Cad2SurfError(f"{path}: `part` must hold a non-null CAD shape "
                            f"(a build123d Part/Solid or a TopoDS_Shape), got {type(shape).__name__}")
    return shape, ns.get("face_names"), ns.get("units")


def _read_stl(path):
    # Read the facet soup directly: OCC's STL reader merges close vertices.
    with open(path, "rb") as stream:
        data = stream.read()
    count = int.from_bytes(data[80:84], "little")
    if len(data) == 84 + 50 * count:
        record = np.dtype({"names": ["vertices"], "formats": [("<f4", (3, 3))], "offsets": [12], "itemsize": 50})
        X = np.frombuffer(data, dtype=record, offset=84)["vertices"].astype(float).reshape(-1, 3)
    else:
        X = _ascii_stl_vertices(data, path)
    if not len(X):
        raise Cad2SurfError(f"{path}: no triangles read")
    if not np.isfinite(X).all():
        raise Cad2SurfError(f"{path}: STL facet coordinates must be finite")
    return X, np.arange(len(X), dtype=np.int64).reshape(-1, 3)


def _ascii_stl_vertices(data, path):
    lines = ((i, line.lower().split()) for i, line in enumerate(data.splitlines(), 1) if line.strip())
    points = []
    number = 1

    def read(prefix, size):
        nonlocal number
        number, words = next(lines)
        if words[:len(prefix)] != prefix or len(words) != size:
            raise ValueError
        return words

    try:
        for number, words in lines:
            if words[0] != b"solid":
                raise ValueError
            while True:
                number, words = next(lines)
                if words[0] == b"endsolid":
                    break
                if len(words) != 5 or words[:2] != [b"facet", b"normal"]:
                    raise ValueError
                read([b"outer", b"loop"], 2)
                for _ in range(3):
                    points.append([float(v) for v in read([b"vertex"], 4)[1:]])
                read([b"endloop"], 1)
                read([b"endfacet"], 1)
    except (StopIteration, ValueError):
        raise Cad2SurfError(f"{path}:{number}: malformed ASCII STL facet or invalid binary STL size") from None
    return np.asarray(points, dtype=float)


def load(path: str, units: str | None = None, names: str | dict | None = None) -> Model:
    """Reads a CAD model. ``units`` is required for BREP, STL and part scripts without a `units` variable; for STEP
    and IGES it must agree with the file's unit if given. ``names``: a mapping file (path) or dict, see `assign_names`."""
    if not os.path.isfile(path):
        raise Cad2SurfError(f"no file {path!r}")
    ext = os.path.splitext(path)[1].lower()
    step_names = None
    if ext in (".step", ".stp", ".iges", ".igs"):
        kind = "step" if ext in (".step", ".stp") else "iges"
        if kind == "step":
            shape, file_m, step_names = _read_step(path)
        else:
            shape, file_m = _read_iges(path)
        src_unit = unit_name(file_m) or f"{file_m:g} m"
        if units is not None and not math.isclose(metres_per_unit(units), file_m, rel_tol=1e-12):
            raise Cad2SurfError(f"{path}: --units {units} contradicts the file's length unit ({src_unit}); "
                                "leave --units out to use the file's declaration")
        m = Model(path, kind, 1e-3, src_unit, shape, source_unit_m=file_m)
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
    if m.kind != "step":
        m.shape = _check_one_solid(m.shape, path)
    m.faces = _faces(m.shape)
    if step_names is not None:
        got = step_names
        if any(got):
            m.face_names, m.name_origin = got, "step"
    if not m.face_names:
        m.face_names = [""] * len(m.faces)
    if names is not None:
        assign_names(m, names)
    explicit = set(m.face_names) - {""}
    for k, name in enumerate(m.face_names):
        if not name:
            generated = f"face{k + 1}"
            if generated in explicit:
                raise Cad2SurfError(f"{path}: explicit patch name {generated!r} collides with the generated name "
                                    f"for CAD face {k + 1}. Name that face explicitly or use another patch name")
            m.face_names[k] = generated
    return m


def _unique_json_object(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"duplicate key {key!r}")
        obj[key] = value
    return obj


def assign_names(m: Model, names):
    """Face names from a mapping: a JSON file or dict, either ``{"1": "inlet", ...}`` (CAD face numbers in cad2surf's
    order, see the sidecar) or ``{"inlet": [x, y, z], "walls": [[x, y, z], ...]}`` (each point selects the CAD face
    nearest to it; points in the units of the input file). Unnamed faces keep their STEP name or get ``face<k>``."""
    if isinstance(names, (str, os.PathLike)):
        path = names
        try:
            with open(path, encoding="utf-8") as f:
                names = json.load(f, object_pairs_hook=_unique_json_object)
        except (OSError, ValueError) as e:
            raise Cad2SurfError(f"--names: cannot read mapping {path!s}: {e}") from None
    if not isinstance(names, dict) or not names:
        raise Cad2SurfError("--names must be a non-empty JSON object")
    by_index = all(isinstance(v, str) for v in names.values())
    if by_index:
        selected = {}
        for k, v in names.items():
            try:
                i = int(k)
            except (TypeError, ValueError):
                raise Cad2SurfError(f"--names: key {k!r} is not a face number (values are names, so keys must be "
                                    "1-based face numbers)") from None
            if not 1 <= i <= len(m.faces):
                raise Cad2SurfError(f"--names: face {i} does not exist (the part has {len(m.faces)} faces)")
            _select_name(selected, i - 1, v, "--names")
    else:
        selected = _point_names(m, names, "--names")
    for k, name in selected.items():
        m.face_names[k] = name
    m.name_origin = "mapping"


def _select_name(selected, k, name, context):
    if k in selected and selected[k] != name:
        raise Cad2SurfError(f"{context}: conflicting selections for CAD face {k + 1}: {selected[k]!r} and {name!r}")
    selected[k] = name


def _point_names(model, names, context):
    from OCP.Precision import Precision

    to_model = _source_to_model(model)
    diag = bbox_diagonal(model.shape)
    tie_tol = max(Precision.Confusion_s(), 1e-9 * diag)
    selected = {}
    for name, pts in names.items():
        error = f"{context}: {name!r} needs a finite point [x, y, z] or a list of points"
        try:
            pts = np.asarray(pts, dtype=float)
        except (OverflowError, TypeError, ValueError):
            raise Cad2SurfError(error) from None
        if pts.ndim == 1:
            pts = pts[None, :]
        if pts.ndim != 2 or pts.shape[1] != 3 or not len(pts) or not np.isfinite(pts).all():
            raise Cad2SurfError(error)
        for p in pts:
            distances = _face_distances(model.faces, p * to_model)
            d = distances.min()
            if d > 1e-6 * diag:
                raise Cad2SurfError(f"{context}: the point {list(p)} for {name!r} is {d / to_model:g} away from the "
                                    "nearest face; give a point on the face")
            candidates = np.flatnonzero(distances <= d + tie_tol)
            if len(candidates) != 1:
                labels = ", ".join(f"{k + 1} ({model.face_names[k] or f'face{k + 1}'})" for k in candidates)
                raise Cad2SurfError(f"{context}: ambiguous point {list(p)} for {name!r} matches CAD faces "
                                    f"{labels}. Give a point in the interior of a single face")
            _select_name(selected, candidates[0], name, context)
    return selected


def _source_to_model(m: Model) -> float:
    return m.source_unit_m / m.model_unit_m if m.source_unit_m is not None else 1.0


def nearest_face(faces, p):
    distances = _face_distances(faces, p)
    if not np.isfinite(distances).any():
        return None, np.inf
    k = int(distances.argmin())
    return k, distances[k]


def _face_distances(faces, p):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.gp import gp_Pnt

    v = BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float, p))).Vertex()
    distances = np.full(len(faces), np.inf)
    for k, f in enumerate(faces):
        d = BRepExtrema_DistShapeShape(v, f)
        d.Perform()
        if d.IsDone():
            distances[k] = d.Value()
    return distances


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

    step_units = {"mm": "MM", "m": "M", "cm": "CM", "in": "INCH", "um": "UM", "ft": "FT"}
    if units not in step_units:
        raise Cad2SurfError(f"write_step: unsupported STEP writer unit {units!r}; use one of {', '.join(step_units)}")
    shape = getattr(part, "wrapped", part)
    faces = _faces(shape)
    names = [""] * len(faces)
    if face_names:
        model = Model(path, "step", UNITS[units], units, shape=shape, faces=faces, face_names=names)
        for k, name in _point_names(model, face_names, "write_step").items():
            names[k] = name
    with quiet():
        # the shape's coordinates are in `units`: the session unit and the file unit are both `units` (no rescaling)
        w = STEPControl_Writer()
        w.Model().SetLocalLengthUnit(UNITS[units] * 1e3)
        w.Model().SetWriteLengthUnit(UNITS[units] * 1e3)
        previous = Interface_Static.CVal_s("write.step.unit")
        try:
            if not Interface_Static.SetCVal_s("write.step.unit", step_units[units]):
                raise Cad2SurfError(f"write_step: OpenCASCADE refused the length unit {units!r}")
            if w.Transfer(shape, STEPControl_AsIs) != IFSelect_RetDone:
                raise Cad2SurfError("write_step: transfer to the STEP model failed")
            if not math.isclose(_step_length_unit(w.Model(), path), UNITS[units], rel_tol=1e-12):
                raise Cad2SurfError(f"write_step: the writer did not declare the requested unit {units!r}")
            fp = w.WS().TransferWriter().FinderProcess()
            for f, n in zip(faces, names):
                if n:
                    ent = STEPConstruct.FindEntity_s(fp, f)
                    if ent is None:
                        raise Cad2SurfError("write_step: face not found in the STEP model")
                    ent.SetName(TCollection_HAsciiString(n))
            ok = w.Write(path)
        finally:
            Interface_Static.SetCVal_s("write.step.unit", previous)
    if ok != IFSelect_RetDone:
        raise Cad2SurfError(f"write_step: writing {path} failed")
