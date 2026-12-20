"""The conversion: CAD model -> tagged MSH + JSON sidecar (+ preview PNG)."""

from __future__ import annotations

import json
import os
import time
from contextlib import ExitStack, contextmanager
from itertools import combinations
from tempfile import TemporaryDirectory

import numpy as np

from . import __version__
from .geometry import UNITS, Cad2SurfError, Model, _source_to_model, bbox, load, metres_per_unit, sha256, unit_name
from .msh import validate_digits, write_msh


def _patches(names_per_face):
    """One tag per distinct name, numbered in the order of the CAD faces."""
    tag_of_name = {}
    for n in names_per_face:
        tag_of_name.setdefault(n, len(tag_of_name) + 1)
    return [tag_of_name[n] for n in names_per_face], {t: n for n, t in tag_of_name.items()}


def _stats(a):
    a = np.asarray(a)
    if a.size == 0:
        return None
    return dict(p50=float(np.percentile(a, 50)), p95=float(np.percentile(a, 95)), max=float(a.max()), n=int(a.size))


def _check_paths(**paths):
    resolved = {}
    for role, path in paths.items():
        if path is None:
            continue
        try:
            st = os.stat(path)
            identity = (st.st_dev, st.st_ino)
        except FileNotFoundError:
            identity = None
        except OSError as e:
            raise Cad2SurfError(f"cannot access {role} path {path!r}: {e.strerror}") from None
        resolved[role] = (os.path.realpath(path), identity)
    for (a, (pa, ia)), (b, (pb, ib)) in combinations(resolved.items(), 2):
        if pa == pb or (ia is not None and ia == ib):
            raise Cad2SurfError(f"path collision: {a} ({paths[a]}) and {b} ({paths[b]}) refer to the same file")


@contextmanager
def _cad_operation(message):
    try:
        yield
    except Exception as e:
        # OCP's translated Standard_* exceptions are separate Python classes.
        if type(e).__module__.startswith("OCP."):
            raise Cad2SurfError(f"{message}: OpenCASCADE {type(e).__name__}: {e}") from None
        raise


@contextmanager
def _stage_outputs(*outputs):
    """Complete every write before publishing any destination."""
    with ExitStack() as cleanup:
        staged = {}
        try:
            for path in outputs:
                if path is not None:
                    dest = os.path.realpath(path)
                    if os.path.exists(dest) and not os.path.isfile(dest):
                        raise Cad2SurfError(f"output path {path!s} must be a regular file")
                    folder = cleanup.enter_context(TemporaryDirectory(prefix=".cad2surf-", dir=os.path.dirname(dest)))
                    staged[path] = (os.path.join(folder, os.path.basename(path)), dest)
            yield [staged[path][0] if path is not None else None for path in outputs]
            for temporary, dest in staged.values():
                os.replace(temporary, dest)
        except OSError as e:
            raise Cad2SurfError(f"cannot write conversion outputs: {e}") from None


def convert(src: str, out: str, h: float, *, units: str | None = None, out_units: str | None = None,
            names=None, section: str | None = None, deflection: float | None = None, angle: float = 18.0,
            split: str = "curved", cad_data: bool = True, preview: str | None = None, digits: int = 10,
            check_normals: bool = True) -> dict:
    """Converts `src` (STEP, IGES, BREP, build123d part script, STL) to the MSH file `out` and the sidecar
    `out` with the extension `.json`. `h` (target edge length) and `deflection` (default h/50) are in the output
    units (`out_units`, default the unit of the input). `section` ('z=0', ...) writes the 2-D cut instead of the
    surface. Returns the sidecar dict; raises Cad2SurfError if the input or the mesh fails a check."""
    t0 = time.time()
    validate_digits(digits)
    sidecar = os.path.splitext(out)[0] + ".json"
    _check_paths(input=src, mapping=names if isinstance(names, (str, os.PathLike)) else None,
                 MSH=out, sidecar=sidecar, preview=preview)
    if preview is not None and os.path.splitext(preview)[1].lower() != ".png":
        raise Cad2SurfError("--preview requires a .png path")
    if not (np.isfinite(h) and h > 0):
        raise Cad2SurfError("--h must be finite and positive")
    defl = h / 50 if deflection is None else deflection
    if not (np.isfinite(defl) and defl > 0):
        raise Cad2SurfError("--deflection must be finite and positive")
    if not 0 < angle <= 180:
        raise Cad2SurfError("--angle must be in (0, 180]")
    with _cad_operation(f"{src}: loading CAD geometry"):
        model = load(src, units=units, names=names)
    ou = out_units or model.source_unit
    if ou not in UNITS:
        raise Cad2SurfError(f"the input's unit {model.source_unit!r} has no name; give --out-units")
    scale = model.model_unit_m / metres_per_unit(ou)                 # model units -> output units
    model_unit = unit_name(model.model_unit_m) or f"{model.model_unit_m:g} m"
    h_model, defl_model = h / scale, defl / scale
    setting = f"--deflection {defl:g} {ou} ({defl_model:g} {model_unit} in CAD model units)"
    if model.kind != "stl" and section is None:
        from OCP.Precision import Precision

        minimum = Precision.Confusion_s()
        if defl_model < minimum:
            raise Cad2SurfError(f"{setting} is below OpenCASCADE's minimum of {minimum:g} {model_unit} for 3-D meshing")
    meta = dict(tool="cad2surf", version=__version__, source=os.path.basename(src), source_sha256=sha256(src),
                input=model.kind, units=dict(source=model.source_unit, output=ou, metres_per_output_unit=UNITS[ou],
                                             scale_model_to_output=scale),
                h=h, deflection=defl, angle_deg=angle, split=split, name_origin=model.name_origin)
    with _stage_outputs(out, sidecar, preview) as (mesh_tmp, json_tmp, preview_tmp):
        operation = "cutting the CAD section" if section is not None else "meshing CAD geometry"
        with _cad_operation(f"{src}: {operation} with {setting}, --h {h:g} {ou} and --angle {angle:g}"):
            if model.kind == "stl":
                if section is not None:
                    raise Cad2SurfError("--section needs a B-rep input (STEP, IGES, BREP, part script), not STL")
                meta.update(_stl(model, mesh_tmp, scale, preview_tmp))
            elif section is not None:
                meta.update(_section(model, mesh_tmp, section, h_model, defl_model, angle, scale,
                                     cad_data, preview_tmp, digits))
            else:
                meta.update(_surface(model, mesh_tmp, h_model, defl_model, angle, split, scale,
                                     cad_data, preview_tmp, digits, check_normals))
        meta["time_s"] = round(time.time() - t0, 3)
        with open(json_tmp, "w") as f:
            json.dump(meta, f, indent=1)
    return meta


def _face_table(model, cad_areas, mesh_areas, counts, types, tag_of_face, scale):
    rows = []
    for k in range(len(model.faces)):
        ca, ma = cad_areas[k] * scale ** 2, mesh_areas[k] * scale ** 2
        rows.append(dict(face=k + 1, name=model.face_names[k], tag=tag_of_face[k], type=types[k], cad_area=ca,
                         mesh_area=ma, area_rel_err=abs(ma - ca) / ca if ca > 0 else None, n_elements=int(counts[k])))
    return rows


def _surface(model: Model, out, h, defl, angle, split, scale, cad_data, preview, digits, check_normals):
    from .surface import (cad_face_areas, cad_volume, check_closed_outward, facet_normals, normal_errors,
                          tessellate, triangle_areas)

    mesh, fd = tessellate(model, h, defl, angle, split, cad_data)
    checks = check_closed_outward(mesh.X, mesh.tris, model.source)
    X = mesh.X * scale
    if scale != 1:
        checks = check_closed_outward(X, mesh.tris, f"{model.source} in output units")
    volume = checks.pop("signed_volume")
    if cad_data:
        fn = facet_normals(mesh.X, mesh.tris)
        corner_dot = np.einsum("ij,icj->ic", fn, mesh.normals)
        bad_corners = ~(corner_dot > 0)
        bad_triangles = bad_corners.any(axis=1)
        checks["triangles_against_cad_normal"] = int(bad_triangles.sum())
        checks["corners_against_cad_normal"] = int(bad_corners.sum())
        checks["corner_normal_fallback"] = mesh.info["corner_normal_fallback"]
        if bad_corners.any():
            bad = sorted({model.face_names[k] for k in mesh.face[bad_triangles]})
            raise Cad2SurfError(f"{model.source}: {bad_corners.sum()} corner normals oppose their incident facet "
                                f"(faces {bad}): the B-rep's face orientation is inconsistent")
    tag_of_face, names = _patches(model.face_names)
    tags = np.array([tag_of_face[k] for k in mesh.face])
    areas = triangle_areas(mesh.X, mesh.tris)
    mesh_areas = np.bincount(mesh.face, weights=areas, minlength=len(model.faces))
    counts = np.bincount(mesh.face, minlength=len(model.faces))
    cad_areas = cad_face_areas(model.faces)
    vol_cad = cad_volume(model.shape) * scale ** 3
    # edge lengths per kind of face
    e = np.stack([mesh.tris[:, [0, 1]], mesh.tris[:, [1, 2]], mesh.tris[:, [2, 0]]], 1)
    L = np.linalg.norm(mesh.X[e[:, :, 0]] - mesh.X[e[:, :, 1]], axis=2).max(1)
    planar = np.array([fd.planar[k] for k in mesh.face])
    face_types = np.array(fd.types)[mesh.face]
    checks.update(
        volume_rel_err=abs(volume - vol_cad) / vol_cad,
        area_rel_err_max=float(np.max(np.abs(mesh_areas - cad_areas) / cad_areas)),
        max_edge_over_h_curved=float(L[~planar].max() / h) if (~planar).any() else None,
        max_edge_over_h_planar=float(L[planar].max() / h) if planar.any() else None,
        max_edge_by_face_type={kind: float(L[face_types == kind].max() * scale) for kind in sorted(set(face_types))},
        n_split=mesh.n_split)
    if cad_data and check_normals:
        interp, facet = normal_errors(mesh, fd)
        checks["normal_err_deg_interpolated"] = _stats(interp)
        checks["normal_err_deg_facet"] = _stats(facet)
    curv = None
    if cad_data:
        curv = mesh.curv.copy()
        curv[:, :, :2] /= scale
    write_msh(out, X, mesh.tris, tags, names, mesh.normals if cad_data else None, curv, digits)
    lo, hi = bbox(model.shape)
    if preview:
        from .preview import preview_3d
        preview_3d(preview, X, mesh.tris, tags, names)
    return dict(mode="3d", bbox=[*(lo * scale).tolist(), *(hi * scale).tolist()], cad_volume=vol_cad,
                mesh_volume=volume, cad_area=float(cad_areas.sum()) * scale ** 2,
                mesh_area=float(areas.sum()) * scale ** 2,
                patches={str(t): n for t, n in names.items()},
                faces=_face_table(model, cad_areas, mesh_areas, counts, fd.types, tag_of_face, scale),
                cad_data=("cad_normal and cad_principal_curvatures per triangle corner (kappa1 kappa2 d1 d2, "
                          "kappa > 0 convex), evaluated on the corner's own CAD face" if cad_data else "none"),
                checks=checks)


def _section(model: Model, out, text, h, defl, angle, scale, cad_data, preview, digits):
    from .section import cad_section_area, check_polyline, cut, parse_plane

    origin, normal, xdir = parse_plane(text, _source_to_model(model))
    pl, _ = cut(model, origin, normal, xdir, h, defl, angle)
    checks = check_polyline(pl.X, pl.segs, model.source)
    X3 = np.zeros((len(pl.X), 3))
    X3[:, :2] = pl.X * scale
    if scale != 1:
        checks = check_polyline(X3[:, :2], pl.segs, f"{model.source} in output units")
    tag_of_face, all_names = _patches(model.face_names)
    tags = np.array([tag_of_face[k] for k in pl.face])
    names = {t: all_names[t] for t in sorted(set(tags.tolist()))}
    delta = pl.X[pl.segs[:, 1]] - pl.X[pl.segs[:, 0]]
    right = np.c_[delta[:, 1], -delta[:, 0]]
    dots = np.einsum("ij,icj->ic", right, pl.normals)
    bad = ~(np.isfinite(dots) & (dots > 0))
    if bad.any():
        i, end = np.argwhere(bad)[0]
        k = pl.face[i]
        raise Cad2SurfError(f"{model.source}: endpoint normal undefined or opposes its directed segment "
                            f"(segment {i + 1}, endpoint {end + 1}, face {k + 1} ({model.face_names[k]}))")
    seglen = np.linalg.norm(delta, axis=1)
    area_cad = cad_section_area(model, origin, normal, xdir) * scale ** 2
    checks.update(area_rel_err=abs(checks["area"] - area_cad) / area_cad, max_edge_over_h=float(seglen.max() / h))
    lengths = {}
    for t, L in zip(tags, seglen):
        lengths[names[t]] = lengths.get(names[t], 0.0) + float(L) * scale
    nrm = np.zeros((len(pl.segs), 2, 3))
    nrm[:, :, :2] = pl.normals
    write_msh(out, X3, pl.segs, tags, names, nrm if cad_data else None,
              (pl.curv / scale)[:, :, None] if cad_data else None, digits)
    if preview:
        from .preview import preview_2d
        preview_2d(preview, X3, pl.segs, tags, names)
    lo, hi = X3.min(0), X3.max(0)
    return dict(mode="2d", section=text, plane={k: (np.asarray(v) * (scale if k == "origin" else 1)).tolist()
                                                for k, v in pl.plane.items()},
                bbox=[*lo[:2].tolist(), *hi[:2].tolist()], cad_section_area=area_cad,
                patches={str(t): n for t, n in names.items()}, patch_lengths=lengths,
                cut_faces=sorted({model.face_names[int(k)] for k in pl.face}),
                cad_data=("cad_normal (in-plane) and cad_principal_curvatures (kappa, > 0 convex) per segment end, "
                          "from the cut CAD face. Normals use the one-sided section tangent at singular endpoints"
                          if cad_data else "none"),
                checks=checks)


def _stl(model: Model, out, scale, preview):
    from .surface import check_closed_outward

    X, T = model.stl
    # exact welding: equal coordinates are one vertex (OCC-made STLs repeat them bitwise)
    Xu, inv = np.unique(X + 0.0, axis=0, return_inverse=True)
    T = inv.reshape(-1)[T]
    T = T[(T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 0] != T[:, 2])]
    used = np.unique(T)
    remap = -np.ones(len(Xu), dtype=np.int64)
    remap[used] = np.arange(len(used))
    Xu, T = Xu[used], remap[T]
    checks = check_closed_outward(Xu, T, model.source)
    X = Xu * scale
    if scale != 1:
        checks = check_closed_outward(X, T, f"{model.source} in output units")
    volume = checks.pop("signed_volume")
    tags = np.ones(len(T), dtype=np.int64)
    names = {1: "stl"}
    write_msh(out, X, T, tags, names)
    if preview:
        from .preview import preview_3d
        preview_3d(preview, X, T, tags, names)
    lo, hi = X.min(0), X.max(0)
    return dict(mode="3d", bbox=[*lo.tolist(), *hi.tolist()], mesh_volume=volume,
                patches={"1": "stl"}, cad_data="none (STL: facets only)", checks=checks)
