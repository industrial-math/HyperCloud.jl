"""cad2surf tests (offline): the example parts in 3-D and 2-D, CAD curvature signs, names, units, refused inputs.

Run from tools/cad2surf: `uv run pytest`.
"""

import json
import math
import os
from pathlib import Path

import numpy as np
import pytest

from cad2surf import Cad2SurfError, convert, write_step
from cad2surf.cli import main
from cad2surf.msh import read_msh
from cad2surf.section import check_polyline
from cad2surf.surface import check_closed_outward, facet_normals

EX = os.path.join(os.path.dirname(__file__), "..", "examples")
CHANNEL = os.path.join(EX, "cylinder_channel.step")
VESSEL = os.path.join(EX, "vessel.step")
TOL = 5e-3


def faces_by_name(meta):
    return {f["name"]: f for f in meta["faces"]}


def assert_common_3d(meta, out):
    c = meta["checks"]
    assert c["closed"] and c["oriented"] and c["outward"]
    assert c["open_edges"] == c["nonmanifold_edges"] == c["misoriented_edges"] == 0
    assert c["duplicate_vertices"] == c["unused_vertices"] == c["degenerate_triangles"] == 0      # welded
    assert c["triangles_against_cad_normal"] == 0
    assert c["volume_rel_err"] < TOL
    assert c["area_rel_err_max"] < TOL
    assert c["normal_err_deg_interpolated"]["p95"] < 1.0
    assert c["max_edge_over_h_curved"] <= 1.0 + 1e-9
    m = read_msh(out)
    # the file again: closed and outward, the tags and names as in the sidecar
    rep = check_closed_outward(m["X"], m["elems"], out)
    assert rep["signed_volume"] == pytest.approx(meta["mesh_volume"], rel=1e-9)
    assert m["names"] == {int(t): n for t, n in meta["patches"].items()}
    assert set(np.unique(m["tags"])) == set(m["names"])
    n = m["data"]["cad_normal"]
    assert n.shape == (len(m["elems"]), 3, 3)
    assert np.allclose(np.linalg.norm(n, axis=2), 1, atol=1e-7)
    assert np.all(np.einsum("ij,icj->ic", facet_normals(m["X"], m["elems"]), n) > 0)
    assert m["data"]["cad_principal_curvatures"].shape == (len(m["elems"]), 3, 8)
    return m


def kappas(m, tag):
    k = m["data"]["cad_principal_curvatures"][m["tags"] == tag][:, :, :2]
    return k.reshape(-1, 2)


def test_channel_3d(tmp_path):
    out = str(tmp_path / "channel.msh")
    meta = convert(CHANNEL, out, h=0.1)
    m = assert_common_3d(meta, out)
    r = 0.125
    assert meta["cad_volume"] == pytest.approx(4 - math.pi * r ** 2, rel=1e-12)
    assert meta["mesh_volume"] == pytest.approx(meta["cad_volume"], rel=TOL)
    f = faces_by_name(meta)
    assert set(f) == {"inlet", "outlet", "top", "bottom", "front", "back", "cylinder"}      # names from the STEP file
    assert meta["name_origin"] == "step"
    assert f["inlet"]["cad_area"] == pytest.approx(1) and f["top"]["cad_area"] == pytest.approx(4)
    assert f["cylinder"]["type"] == "Cylinder" and f["cylinder"]["mesh_area"] == pytest.approx(2 * math.pi * r, rel=TOL)
    assert meta["units"]["source"] == "m" and meta["units"]["output"] == "m"
    assert meta["bbox"] == pytest.approx([0, 0, -0.5, 4, 1, 0.5], abs=1e-9)
    # the cylinder wall bounds the fluid from outside: concave, kappa = -1/r around, 0 along the axis; outward = out
    # of the fluid = towards the axis
    tag = {n: int(t) for t, n in meta["patches"].items()}["cylinder"]
    k = kappas(m, tag)
    assert np.allclose(np.sort(k, axis=1), [[-1 / r, 0]] * len(k), atol=1e-6)
    tri = m["elems"][m["tags"] == tag]
    x = m["X"][tri].reshape(-1, 3)
    nrm = m["data"]["cad_normal"][m["tags"] == tag].reshape(-1, 3)
    radial = (x - [1, 0.5, 0]) * [1, 1, 0]
    assert np.all(np.einsum("ij,ij->i", nrm, radial) < 0)
    assert_channel_principal_directions(m, tag)
    # the flat faces: zero curvature
    assert np.all(kappas(m, tag_of(meta, "top")) == 0)


def assert_channel_principal_directions(mesh, tag):
    data = mesh["data"]["cad_principal_curvatures"][mesh["tags"] == tag].reshape(-1, 8)
    order = np.argsort(data[:, :2], axis=1)
    dirs = data[:, 2:].reshape(-1, 2, 3)[np.arange(len(data))[:, None], order]
    points = mesh["X"][mesh["elems"][mesh["tags"] == tag]].reshape(-1, 3)
    around = np.cross([0, 0, 1], points - [1, 0.5, 0]) / 0.125
    assert data[np.arange(len(data)), order[:, 0]] == pytest.approx(-8)
    assert data[np.arange(len(data)), order[:, 1]] == pytest.approx(0)
    assert np.abs(np.einsum("ij,ij->i", dirs[:, 0], around)) == pytest.approx(1, abs=1e-6)
    assert np.abs(dirs[:, 1, 2]) == pytest.approx(1, abs=1e-6)


def tag_of(meta, name):
    return {n: int(t) for t, n in meta["patches"].items()}[name]


def test_vessel_3d(tmp_path):
    out = str(tmp_path / "vessel.msh")
    meta = convert(VESSEL, out, h=0.05)
    m = assert_common_3d(meta, out)
    for sign in (-1, 1):
        pole = np.argmax(sign * m["X"][:, 0])
        normals = m["data"]["cad_normal"][m["elems"] == pole]
        assert len(normals) > 0 and np.all(sign * normals[:, 0] > 0.99)
    report = meta["checks"]["corner_normal_fallback"]
    assert report["n_vertices"] == 2 and report["n_raw_opposing_corners"] > 0
    assert report["raw_max_angle_deg_against_facet"] > 170
    assert "incident facets" in report["method"]
    assert meta["checks"]["normal_err_deg_interpolated"]["max"] < 1.0
    f = faces_by_name(meta)
    assert set(f) == {"shell", "knuckle_left", "knuckle_right", "crown_left", "crown_right"}
    assert f["shell"]["cad_area"] == pytest.approx(2 * math.pi * 0.5 * 1.0)
    # convex everywhere (fluid inside): shell (2, 0), crowns (1, 1), knuckles (1/0.15, between 0 and 1/0.15)
    assert np.allclose(np.sort(kappas(m, tag_of(meta, "shell")), axis=1), [0, 2], atol=1e-6)
    assert np.allclose(kappas(m, tag_of(meta, "crown_left")), 1, atol=1e-6)
    kk = kappas(m, tag_of(meta, "knuckle_right"))
    assert np.allclose(kk.max(1), 1 / 0.15, atol=1e-6) and np.all(kk.min(1) > 0)
    # the knuckle radius is >= 3 h (the example's fillet rule)
    assert 0.15 >= 3 * 0.05 - 1e-12


def test_sections(tmp_path):
    out = str(tmp_path / "channel_2d.msh")
    meta = convert(CHANNEL, out, h=0.02, section="z=0")
    c = meta["checks"]
    assert c["closed"] and c["outward"] and c["loops"] == 2 and c["max_edge_over_h"] <= 1 + 1e-9
    r = 0.125
    assert meta["cad_section_area"] == pytest.approx(4 - math.pi * r ** 2, rel=1e-9)
    assert c["area"] == pytest.approx(meta["cad_section_area"], rel=TOL)
    assert set(meta["patches"].values()) == {"inlet", "outlet", "top", "bottom", "cylinder"}
    assert meta["patch_lengths"]["top"] == pytest.approx(4) and meta["patch_lengths"]["inlet"] == pytest.approx(1)
    assert meta["patch_lengths"]["cylinder"] == pytest.approx(2 * math.pi * r, rel=TOL)
    m = read_msh(out)
    assert np.all(m["X"][:, 2] == 0)                    # HyperCloud reads 2-node lines as 2-D when z = 0 everywhere
    assert m["elems"].shape[1] == 2
    # the hole runs clockwise: its segments' outward normals (right of a -> b) point to the centre
    tag = tag_of(meta, "cylinder")
    seg = m["elems"][m["tags"] == tag]
    a, b = m["X"][seg[:, 0], :2], m["X"][seg[:, 1], :2]
    right = np.c_[(b - a)[:, 1], -(b - a)[:, 0]]
    assert np.all(np.einsum("ij,ij->i", right, (a + b) / 2 - [1, 0.5]) < 0)
    k = m["data"]["cad_principal_curvatures"][m["tags"] == tag]
    assert np.allclose(k, -1 / r, atol=1e-6)            # concave from the fluid
    n = m["data"]["cad_normal"][m["tags"] == tag]
    assert np.all(n[:, :, 2] == 0) and np.allclose(np.linalg.norm(n, axis=2), 1)
    inward = ([1, 0.5] - m["X"][seg, :2]) / r
    assert np.einsum("ijk,ijk->ij", n[:, :, :2], inward) == pytest.approx(1, abs=1e-8)

    out = str(tmp_path / "vessel_2d.msh")
    meta = convert(VESSEL, out, h=0.02, section="z=0")
    assert meta["checks"]["loops"] == 1
    assert meta["checks"]["area"] == pytest.approx(meta["cad_section_area"], rel=TOL)
    assert set(meta["patches"].values()) == {"shell", "knuckle_left", "knuckle_right", "crown_left", "crown_right"}
    assert meta["patch_lengths"]["shell"] == pytest.approx(2.0)       # both sides of the profile


def test_sphere_signs_and_script_input(tmp_path):
    """A ball from a build123d part script: outward normals, kappa = +1/r (convex), units from the script."""
    script = tmp_path / "ball.py"
    script.write_text("from build123d import Sphere\npart = Sphere(2.0)\nunits = 'mm'\n")
    out = str(tmp_path / "ball.msh")
    meta = convert(str(script), out, h=0.25)          # (h = r/8: at r/4 the deflection h/50 gives a 7e-3 volume error)
    assert meta["checks"]["volume_rel_err"] < TOL and meta["units"]["output"] == "mm"
    m = read_msh(out)
    k = m["data"]["cad_principal_curvatures"][:, :, :2]
    assert np.allclose(k, 0.5, atol=1e-6)
    x = m["X"][m["elems"]].reshape(-1, 3)
    assert np.all(np.einsum("ij,ij->i", m["data"]["cad_normal"].reshape(-1, 3), x) > 0)
    # the same ball in metres: coordinates / 1000, curvature * 1000
    meta = convert(str(script), out, h=0.00025, out_units="m")
    m = read_msh(out)
    assert meta["bbox"] == pytest.approx([-0.002] * 3 + [0.002] * 3, rel=1e-6)
    assert np.allclose(m["data"]["cad_principal_curvatures"][:, :, :2], 500, rtol=1e-6)


@pytest.mark.parametrize(("unit", "mm"), [("mm", 1.0), ("m", 1000.0), ("in", 25.4), ("ft", 304.8)])
def test_units_read_from_step(tmp_path, unit, mm):
    from build123d import Box

    p = str(tmp_path / "box.step")
    write_step(Box(4, 2, 1), p, units=unit)
    meta = convert(p, tmp_path / "box.msh", h=1.0)
    assert meta["units"]["source"] == unit
    assert meta["cad_volume"] == pytest.approx(8.0)
    meta = convert(p, tmp_path / "section.msh", h=mm, section="x=0.5", out_units="mm",
                   names={"bottom": [0.5, 0, -0.5]})
    assert meta["plane"]["origin"] == pytest.approx([0.5 * mm, 0, 0])
    assert meta["cad_section_area"] == pytest.approx(2 * mm ** 2)
    assert "bottom" in meta["patches"].values()


def test_step_output_units(tmp_path):
    from build123d import Box

    p = str(tmp_path / "box_m.step")
    write_step(Box(4, 2, 1), p, units="m")
    with pytest.raises(Cad2SurfError, match="contradicts"):
        convert(p, tmp_path / "x.msh", h=1.0, units="mm")
    meta = convert(p, tmp_path / "x.msh", h=100.0, out_units="cm")
    assert meta["cad_volume"] == pytest.approx(8e6)


@pytest.mark.parametrize("section", [None, "z=0.5"], ids=["surface", "section"])
def test_output_scaling_rejects_collapsed_cad_nodes(tmp_path, monkeypatch, section):
    src, out = tmp_path / "thin.py", tmp_path / "thin.msh"
    offset = 1080000000000.0001
    position = offset if section is None else 0
    src.write_text("from build123d import Align, Box, Pos\n"
                   "units = 'mm'\n"
                   f"part = Pos({position}, 0, 0) * Box(2**-13, 1, 1, align=(Align.MIN,)*3)\n")
    if section is not None:
        from cad2surf import section as section_module

        cut = section_module.cut

        def translated_cut(*args):
            # Inject the planar coordinates after the OCC cut, which fails at this offset.
            polyline, faces = cut(*args)
            polyline.X[:, 0] += offset
            return polyline, faces

        monkeypatch.setattr(section_module, "cut", translated_cut)
    assert convert(str(src), out, h=1, section=section)["checks"]["closed"]
    outputs = [out, out.with_suffix(".json")]
    original = [path.read_bytes() for path in outputs]
    with pytest.raises(Cad2SurfError, match="output units.*duplicate vertices"):
        convert(str(src), out, h=1, section=section, out_units="m")
    assert [path.read_bytes() for path in outputs] == original


def test_step_writer_refuses_decimetres(tmp_path):
    from build123d import Box

    p = tmp_path / "box_dm.step"
    with pytest.raises(Cad2SurfError, match="unsupported STEP writer unit 'dm'"):
        write_step(Box(4, 2, 1), str(p), units="dm")
    assert not p.exists()


@pytest.mark.parametrize(("names", "diagnostic"), [
    ({"b": [1, 0, 0], "c": [1, .5, 0]}, "conflicting selections"),
    ({"edge": [1, 1, 0]}, "ambiguous point"),
    ({"invalid": [1, 0]}, "needs a finite point"),
    ({"away": [2, 0, 0]}, "away from the nearest face"),
])
def test_step_writer_checks_name_points(tmp_path, names, diagnostic):
    from build123d import Box

    dst = tmp_path / "box.step"
    with pytest.raises(Cad2SurfError, match=f"write_step.*{diagnostic}"):
        write_step(Box(2, 2, 2), str(dst), names)
    assert not dst.exists()


def test_names_mapping(tmp_path):
    p = str(tmp_path / "plain.step")
    from build123d import Align, Box

    write_step(Box(4, 1, 1, align=(Align.MIN, Align.MIN, Align.MIN)), p, units="m")
    meta = convert(p, str(tmp_path / "a.msh"), h=1.0)
    assert sorted(f["name"] for f in meta["faces"]) == [f"face{k}" for k in range(1, 7)]       # no names: face<k>
    names = tmp_path / "names.json"
    names.write_text(json.dumps({"inlet": [0, 0.5, 0.5], "walls": [[2, 0, 0.5], [2, 1, 0.5]]}))
    meta = convert(p, str(tmp_path / "b.msh"), h=1.0, names=str(names))
    got = [f["name"] for f in meta["faces"]]
    assert got.count("inlet") == 1 and got.count("walls") == 2
    # one tag per name: the two wall faces are one patch
    assert list(meta["patches"].values()).count("walls") == 1
    meta = convert(p, str(tmp_path / "c.msh"), h=1.0, names={"1": "first"})
    assert meta["faces"][0]["name"] == "first"
    with pytest.raises(Cad2SurfError, match="away from the nearest face"):
        convert(p, str(tmp_path / "d.msh"), h=1.0, names={"x": [2, 0.5, 0.5]})
    with pytest.raises(Cad2SurfError, match="does not exist"):
        convert(p, str(tmp_path / "d.msh"), h=1.0, names={"9": "x"})


def test_refused_inputs(tmp_path):
    from build123d import Box, Location, export_stl

    two = Box(1, 1, 1) + Box(1, 1, 1).moved(Location((3, 0, 0)))
    p = str(tmp_path / "two.step")
    write_step(two, p)
    with pytest.raises(Cad2SurfError, match="exactly one solid"):
        convert(p, str(tmp_path / "two.msh"), h=0.5)
    stl = str(tmp_path / "box.stl")
    export_stl(Box(2, 2, 2), stl)
    with pytest.raises(Cad2SurfError, match="--units is required"):
        convert(stl, str(tmp_path / "box.msh"), h=1.0)
    meta = convert(stl, str(tmp_path / "box.msh"), h=1.0, units="mm")
    assert meta["mesh_volume"] == pytest.approx(8.0) and meta["patches"] == {"1": "stl"}
    with pytest.raises(Cad2SurfError, match="section needs a B-rep"):
        convert(stl, str(tmp_path / "box2.msh"), h=1.0, units="mm", section="z=0")
    with pytest.raises(Cad2SurfError, match="contains the CAD face"):
        convert(CHANNEL, str(tmp_path / "s.msh"), h=0.1, section="z=0.5")
    with pytest.raises(Cad2SurfError, match="does not cut"):
        convert(CHANNEL, str(tmp_path / "s.msh"), h=0.1, section="z=3")


@pytest.mark.parametrize(("expression", "type_name"), [("None", "NoneType"), ("42", "int")])
def test_script_rejects_invalid_part(tmp_path, expression, type_name):
    src = tmp_path / "invalid_part.py"
    src.write_text(f"part = {expression}\nunits = 'm'\n")
    with pytest.raises(Cad2SurfError, match=rf"invalid_part\.py:.*`part`.*{type_name}"):
        convert(str(src), tmp_path / "invalid.msh", h=1)


def test_mesh_checks():
    X = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]])
    T = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    assert check_closed_outward(X, T)["outward"]
    with pytest.raises(Cad2SurfError, match="points inward"):
        check_closed_outward(X, T[:, ::-1])
    with pytest.raises(Cad2SurfError, match="not watertight"):
        check_closed_outward(X, T[:3])
    T2 = T.copy()
    T2[0] = T2[0, ::-1]
    with pytest.raises(Cad2SurfError, match="same direction"):
        check_closed_outward(X, T2)
    X2 = np.vstack([X, X[3]])                           # a duplicate vertex used by one triangle
    T3 = T.copy()
    T3[3] = [1, 2, 4]
    with pytest.raises(Cad2SurfError, match="not watertight|duplicate"):
        check_closed_outward(X2, T3)


def test_cli(tmp_path, capsys):
    out = str(tmp_path / "cli.msh")
    png = str(tmp_path / "cli.png")
    assert main([CHANNEL, out, "--h", "0.2", "--preview", png]) == 0
    assert os.path.isfile(out) and os.path.isfile(png) and os.path.isfile(out[:-4] + ".json")
    assert "closed and outward" in capsys.readouterr().out
    assert main([CHANNEL, str(tmp_path / "s.msh"), "--h", "0.05", "--section", "z=0", "--no-cad-data"]) == 0
    assert "cad_normal" not in read_msh(str(tmp_path / "s.msh"))["data"]
    assert main([str(tmp_path / "missing.step"), out, "--h", "1"]) == 2
    assert "error" in capsys.readouterr().err


def test_brep_and_iges_inputs(tmp_path):
    from build123d import Cylinder
    from OCP.BRepTools import BRepTools
    from OCP.IGESControl import IGESControl_Writer

    from cad2surf.geometry import quiet

    c = Cylinder(1.0, 2.0)
    brep = str(tmp_path / "cyl.brep")
    BRepTools.Write_s(c.wrapped, brep)
    with pytest.raises(Cad2SurfError, match="give --units"):
        convert(brep, str(tmp_path / "b.msh"), h=0.2)
    meta = convert(brep, str(tmp_path / "b.msh"), h=0.2, units="mm")
    assert meta["checks"]["volume_rel_err"] < TOL and meta["cad_volume"] == pytest.approx(2 * math.pi)
    iges = str(tmp_path / "cyl.igs")
    with quiet():
        w = IGESControl_Writer("MM", 1)              # (faces as B-rep entities)
        w.AddShape(c.wrapped)
        w.ComputeModel()
        assert w.Write(iges)
    meta = convert(iges, str(tmp_path / "i.msh"), h=0.2)
    assert meta["input"] == "iges" and meta["units"]["source"] == "mm"
    assert meta["checks"]["volume_rel_err"] < TOL and meta["cad_volume"] == pytest.approx(2 * math.pi, rel=1e-6)


@pytest.mark.parametrize("units", [None, "in"])
def test_iges_inch_plane_and_names(tmp_path, units):
    from build123d import Box
    from OCP.IGESControl import IGESControl_Writer

    from cad2surf.geometry import quiet

    src, out = tmp_path / "box.igs", tmp_path / "box.msh"
    with quiet():
        writer = IGESControl_Writer("INCH", 1)
        writer.AddShape(Box(50.8, 25.4, 25.4).wrapped)
        writer.ComputeModel()
        assert writer.Write(str(src))
    report = convert(str(src), out, h=0.5, units=units, section="x=0.5", names={"wall": [0.5, 0, -0.5]})
    assert report["units"]["source"] == report["units"]["output"] == "in"
    assert report["plane"]["origin"] == pytest.approx([0.5, 0, 0])
    assert report["cad_section_area"] == pytest.approx(1.0)
    assert report["patch_lengths"]["wall"] == pytest.approx(1.0)
    with pytest.raises(Cad2SurfError, match="contradicts"):
        convert(str(src), out, h=1, units="mm")


@pytest.mark.parametrize("collision", ["mapping_sidecar", "input_msh", "input_preview", "mapping_preview",
                                      "preview_msh", "preview_sidecar", "msh_sidecar", "symlink", "hardlink"])
def test_path_collision_preserves_files(tmp_path, capsys, collision):
    src = tmp_path / "box.step"
    src.write_bytes(Path(CHANNEL).read_bytes())
    names = tmp_path / "names.json"
    names.write_text('{"1": "wall"}')
    out = tmp_path / "out.msh"
    preview = tmp_path / "preview.png"
    if collision == "mapping_sidecar":
        out = names.with_suffix(".msh")
    elif collision == "input_msh":
        out = src
    elif collision == "input_preview":
        preview = src
    elif collision == "mapping_preview":
        preview = names
    elif collision == "preview_msh":
        preview = out
    elif collision == "preview_sidecar":
        preview = out.with_suffix(".json")
    elif collision == "msh_sidecar":
        out = out.with_suffix(".json")
    elif collision == "symlink":
        preview.symlink_to(out.with_suffix(".json"))
    elif collision == "hardlink":
        out.hardlink_to(src)
    before = {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()}
    assert main([str(src), str(out), "--names", str(names), "--preview", str(preview), "--h", "1"]) == 2
    assert "path collision" in capsys.readouterr().err
    assert {p: p.read_bytes() for p in tmp_path.iterdir() if p.is_file()} == before


@pytest.mark.parametrize(("contents", "message"), [
    (None, "cannot read mapping"), ("{", "cannot read mapping"), ('{"wall": 1}', "needs a finite point"),
    ('{"wall": [[1, 2, 3], [4]]}', "needs a finite point"), ('{"wall": [1, 2, NaN]}', "needs a finite point"),
    (json.dumps({"1": 'wall"left', "2": "wall'left"}), "invalid MSH patch name"),
    (json.dumps({"1": "wall\nleft"}), "invalid MSH patch name"),
])
def test_cli_mapping_errors(tmp_path, capsys, contents, message):
    names, out = tmp_path / "names.json", tmp_path / "out.msh"
    if contents is not None:
        names.write_text(contents)
    assert main([CHANNEL, str(out), "--names", str(names), "--h", "0.5"]) == 2
    assert message in capsys.readouterr().err
    assert not out.exists() and not out.with_suffix(".json").exists()


@pytest.mark.parametrize("x", [6.5, 10.0, 1e8])
def test_translated_section(tmp_path, x):
    from build123d import Box, Location

    src = tmp_path / "translated.step"
    write_step(Box(2, 2, 2).moved(Location((x, 0, 0))), str(src))
    report = convert(str(src), tmp_path / "translated.msh", h=1, section="z=0")
    assert report["cad_section_area"] == pytest.approx(4)
    assert report["checks"]["area"] == pytest.approx(4)
    assert report["bbox"] == pytest.approx([x - 1, -1, x + 1, 1])


def test_coplanar_channel_outlet(tmp_path):
    with pytest.raises(Cad2SurfError, match=r"contains the CAD face .*\(outlet\)"):
        convert(CHANNEL, tmp_path / "outlet.msh", h=0.1, section="x=4")


def test_reference_section_requires_positive_area():
    from cad2surf.geometry import load
    from cad2surf.section import cad_section_area, parse_plane

    model = load(CHANNEL)
    with pytest.raises(Cad2SurfError, match="no positive area"):
        cad_section_area(model, *parse_plane("z=1000"))


def test_adaptive_oblique_section(tmp_path):
    from build123d import Cylinder

    src, out = tmp_path / "cylinder.step", tmp_path / "ellipse.msh"
    write_step(Cylinder(1, 30), str(src))
    section = "point=(0,0,0) normal=(10,0,1)"
    report = convert(str(src), out, h=0.5, section=section)
    m = read_msh(out)
    assert report["checks"]["max_edge_over_h"] <= 1 + 1e-9
    semiaxes = np.array([1.0, math.sqrt(101)])
    assert semiaxes[1] - np.abs(m["X"][:, 1]).max() <= 0.01
    a, b = m["X"][m["elems"], :2].transpose(1, 0, 2)
    mid = (a + b) / semiaxes
    mid = semiaxes * mid / np.linalg.norm(mid, axis=1)[:, None]
    d, q = b - a, mid - a
    deviation = np.abs(d[:, 0] * q[:, 1] - d[:, 1] * q[:, 0]) / np.linalg.norm(d, axis=1)
    assert deviation.max() <= 0.01
    n = m["data"]["cad_normal"]
    turning = np.degrees(np.arccos(np.clip(np.einsum("ij,ij->i", n[:, 0], n[:, 1]), -1, 1)))
    assert turning.max() <= 18


def test_section_rejects_crossing_loops(tmp_path):
    from build123d import Axis, Cylinder

    src = tmp_path / "annulus.step"
    write_step(Cylinder(1, 1) - Cylinder(0.999, 2).rotate(Axis.Z, 4.5), str(src))
    with pytest.raises(Cad2SurfError, match="segments .* cross"):
        convert(str(src), tmp_path / "annulus.msh", h=0.2, section="z=0")


def test_section_rejects_self_crossing():
    points = np.array([[0, 0], [3, 0], [0, 2], [1, -1]])
    segments = np.array([[0, 1], [1, 2], [2, 3], [3, 0]])
    with pytest.raises(Cad2SurfError, match="segments .* cross"):
        check_polyline(points, segments)


TET_POINTS = np.vstack([np.zeros((1, 3)), np.eye(3)])
TET_FACES = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])


def test_pinched_vertex():
    points = np.vstack([TET_POINTS, -TET_POINTS[1:]])
    faces = np.vstack([TET_FACES, np.array([0, 4, 5, 6])[TET_FACES[:, ::-1]]])
    with pytest.raises(Cad2SurfError, match="pinched vertex .* disconnected triangle fan"):
        check_closed_outward(points, faces)


@pytest.mark.parametrize("cavity", [False, True], ids=["disjoint", "nested"])
def test_shell_orientations(cavity):
    offset = [0.1, 0.1, 0.1] if cavity else [3, 0, 0]
    points = np.vstack([TET_POINTS, 0.5 * TET_POINTS + offset])
    outward = np.vstack([TET_FACES, TET_FACES + 4])
    inward = np.vstack([TET_FACES, TET_FACES[:, ::-1] + 4])
    good, bad = (inward, outward) if cavity else (outward, inward)
    message = "shell 2 at nesting depth 1 must point inward" if cavity else "shell 2 at nesting depth 0 points inward"
    with pytest.raises(Cad2SurfError, match=message):
        check_closed_outward(points, bad)
    report = check_closed_outward(points, good)
    assert report["n_shells"] == 2
    assert report["signed_volume"] == pytest.approx((1 + (-1 if cavity else 1) / 8) / 6)


def test_translated_cube_volume(tmp_path):
    from build123d import Box, Location

    src = tmp_path / "cube.step"
    write_step(Box(2, 2, 2).moved(Location((1e8, 1e8, 1e8))), str(src))
    report = convert(str(src), tmp_path / "cube.msh", h=1)
    assert report["mesh_volume"] == pytest.approx(8)
    assert report["cad_volume"] == pytest.approx(8)


def test_one_opposing_corner_is_refused(tmp_path, monkeypatch):
    from cad2surf import surface

    tessellate = surface.tessellate

    def bad_corner(*args, **kwargs):
        mesh, fd = tessellate(*args, **kwargs)
        mesh.normals[0, 0] *= -1
        return mesh, fd

    monkeypatch.setattr(surface, "tessellate", bad_corner)
    with pytest.raises(Cad2SurfError, match="1 corner normals oppose"):
        convert(CHANNEL, tmp_path / "corner.msh", h=0.2)


def test_default_split_reports_longest_edge_by_face_type(tmp_path):
    out = tmp_path / "channel.msh"
    report = convert(CHANNEL, out, h=0.05)
    assert report["split"] == "curved"
    mesh = read_msh(out)
    points = mesh["X"][mesh["elems"]]
    lengths = np.linalg.norm(points - np.roll(points, 1, axis=1), axis=2).max(1)
    by_tag = {f["tag"]: f["type"] for f in report["faces"]}
    curved = np.array([by_tag[t] == "Cylinder" for t in mesh["tags"]])
    assert lengths[curved].max() <= 0.05
    assert lengths[~curved].max() > 4
    assert report["checks"]["max_edge_by_face_type"] == pytest.approx({
        "Cylinder": lengths[curved].max(), "Plane": lengths[~curved].max(),
    })


@pytest.mark.parametrize(("split", "longest"), [("all", 0.5), ("curved", math.sqrt(8)), ("none", math.sqrt(8))])
def test_split_modes_on_planar_faces(tmp_path, split, longest):
    from build123d import Box

    src, out = tmp_path / "cube.step", tmp_path / "cube.msh"
    write_step(Box(2, 2, 2), str(src))
    report = convert(str(src), out, h=0.5, split=split)
    mesh = read_msh(out)
    points = mesh["X"][mesh["elems"]]
    lengths = np.linalg.norm(points - np.roll(points, 1, axis=1), axis=2)
    assert lengths.max() == pytest.approx(longest)
    assert report["checks"]["max_edge_by_face_type"]["Plane"] == pytest.approx(longest)


def test_intersecting_cavity_shell_is_refused(tmp_path):
    from build123d import Axis, Sphere

    src = str(tmp_path / "thin_shell.step")
    out = tmp_path / "thin_shell.msh"
    write_step(Sphere(1) - Sphere(0.999).rotate(Axis.Z, 4.5), src)
    with pytest.raises(Cad2SurfError, match=r"shells 1 and 2 intersect or touch .*finer deflection"):
        convert(src, out, h=0.2)
    assert not out.exists()


@pytest.mark.parametrize("coplanar", [False, True])
def test_intersecting_shells_without_containing_bounds(coplanar):
    if coplanar:
        other = TET_POINTS * [1, 1, -1] + [0.1, 0.1, 0]
        other_faces = TET_FACES[:, ::-1]
    else:
        other = TET_POINTS + [0.6, 0.1, 0.1]
        other_faces = TET_FACES
    faces = np.vstack([TET_FACES, other_faces + 4])
    with pytest.raises(Cad2SurfError, match="shells 1 and 2 intersect or touch"):
        check_closed_outward(np.vstack([TET_POINTS, other]), faces)
    # The boxes still overlap but the triangles are separated by a diagonal plane.
    report = check_closed_outward(np.vstack([TET_POINTS, other + [0.2, 0.65, 0]]), faces)
    assert report["n_shells"] == 2


@pytest.mark.parametrize("radii", [(1, 0), (0, 1)])
def test_section_apex_normals_follow_each_side(tmp_path, radii):
    from build123d import Cone

    src, out = str(tmp_path / "cone.step"), tmp_path / "cone.msh"
    write_step(Cone(*radii, 2), src)
    convert(src, out, h=0.1, section="y=0")
    mesh = read_msh(out)
    points = mesh["X"][mesh["elems"], :2]
    side = points[:, 1] - points[:, 0]
    right = np.c_[side[:, 1], -side[:, 0]] / np.linalg.norm(side, axis=1)[:, None]
    apex = np.isclose(points[:, :, 0], radii[0] - radii[1])
    rows, ends = np.nonzero(apex)
    assert len(rows) == 2
    assert mesh["data"]["cad_normal"][rows, ends, :2] == pytest.approx(right[rows], abs=1e-8)


def test_one_opposing_section_endpoint_is_refused(tmp_path, monkeypatch):
    from cad2surf import section

    cut = section.cut

    def bad_endpoint(*args, **kwargs):
        polyline, fd = cut(*args, **kwargs)
        polyline.normals[0, 0] *= -1
        return polyline, fd

    monkeypatch.setattr(section, "cut", bad_endpoint)
    with pytest.raises(Cad2SurfError, match="endpoint normal.*oppose.*directed segment"):
        convert(CHANNEL, tmp_path / "section.msh", h=0.2, section="z=0")


@pytest.mark.parametrize("section", [None, "z=0"], ids=["surface", "section"])
@pytest.mark.parametrize("extension", ["brep", "step"])
def test_loose_shell_does_not_contribute(tmp_path, section, extension):
    from build123d import Box, Compound, Location
    from OCP.BRepTools import BRepTools

    src = str(tmp_path / f"loose.{extension}")
    solid = Box(2, 2, 2).solids()[0]
    loose = Box(1, 1, 1).moved(Location((4, 0, 0))).shells()[0]
    if extension == "step":
        from OCP.IFSelect import IFSelect_RetDone
        from OCP.STEPConstruct import STEPConstruct
        from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
        from OCP.TCollection import TCollection_HAsciiString

        from cad2surf.geometry import _faces, nearest_face, quiet

        # Transfer as independent roots to retain the STEP names of both shapes.
        writer = STEPControl_Writer()
        with quiet():
            for shape, point, name in [(solid, [-1, 0, 0], "inlet"), (loose, [4.5, 0, 0], "extra")]:
                assert writer.Transfer(shape.wrapped, STEPControl_AsIs) == IFSelect_RetDone
                faces = _faces(shape.wrapped)
                k, _ = nearest_face(faces, point)
                fp = writer.WS().TransferWriter().FinderProcess()
                STEPConstruct.FindEntity_s(fp, faces[k]).SetName(TCollection_HAsciiString(name))
            assert writer.Write(src) == IFSelect_RetDone
    else:
        part = Compound(children=[solid, loose])
        assert BRepTools.Write_s(part.wrapped, src)
    report = convert(src, tmp_path / "solid.msh", h=0.2, units="mm", section=section)
    if extension == "step":
        assert "inlet" in report["patches"].values() and "extra" not in report["patches"].values()
    if section is None:
        assert report["cad_volume"] == pytest.approx(8)
        assert report["mesh_volume"] == pytest.approx(8)
        assert len(report["faces"]) == 6 and report["checks"]["n_shells"] == 1
        assert report["bbox"] == pytest.approx([-1, -1, -1, 1, 1, 1])
    else:
        assert report["cad_section_area"] == pytest.approx(4)
        assert report["checks"]["area"] == pytest.approx(4)
        assert len(report["cut_faces"]) == 4 and report["checks"]["loops"] == 1


@pytest.mark.parametrize("rotation", [0, 90])
def test_section_rejects_shared_edge_with_distinct_tags(tmp_path, rotation):
    from build123d import Axis, Box

    src = str(tmp_path / "box.step")
    labels = {"xmin": [-1, 0, 0], "xmax": [1, 0, 0], "ymin": [0, -1, 0], "ymax": [0, 1, 0]}
    write_step(Box(2, 2, 2).rotate(Axis.Z, rotation), src, face_names=labels)
    plane = "point=(0,0,0) normal=(1,1,0)"
    out = tmp_path / "box.msh"
    with pytest.raises(Cad2SurfError, match="ambiguous section edge") as error:
        convert(src, out, h=0.2, section=plane)
    message = str(error.value)
    assert (("xmin" in message and "ymax" in message) or ("xmax" in message and "ymin" in message))
    assert not out.exists()

    # With one name for all four lateral faces, choosing one of the two faces preserves the patch.
    report = convert(src, out, h=0.2, section=plane, names={"wall": list(labels.values())})
    assert report["checks"]["area"] == pytest.approx(4 * math.sqrt(2))
    assert report["patch_lengths"]["wall"] == pytest.approx(4)


def test_section_allows_single_face_periodic_seam(tmp_path):
    from build123d import Cylinder

    src = str(tmp_path / "cylinder.step")
    write_step(Cylinder(1, 2), src, face_names={"wall": [1, 0, 0]})
    report = convert(src, tmp_path / "cylinder.msh", h=0.2, section="y=0")
    assert report["patch_lengths"]["wall"] == pytest.approx(4)


def test_section_checks_nested_loop_orientation():
    points = np.array([[0, 0], [4, 0], [4, 4], [0, 4], [1, 1], [2, 1], [2, 2], [1, 2]])
    segments = np.array([[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4]])
    with pytest.raises(Cad2SurfError, match="loop 2 at nesting depth 1 must run clockwise"):
        check_polyline(points, segments)
    segments[4:] = segments[4:, ::-1]
    assert check_polyline(points, segments)["area"] == pytest.approx(15)


@pytest.mark.parametrize(("option", "value"), [
    ("--section", "z=."),
    ("--section", ""),
    ("--section", "z=1e999"),
    ("--section", "point=(0,0,0) normal=(1,q,0)"),
    ("--section", "point=(0,0,0) normal=(inf,1,0)"),
    ("--digits", "-1"),
])
def test_invalid_options_preserve_output_files(tmp_path, capsys, option, value):
    out = tmp_path / "out.msh"
    sidecar = out.with_suffix(".json")
    preview = tmp_path / "preview.png"
    for path in (out, sidecar, preview):
        path.write_bytes(b"existing output")
    try:
        assert main([CHANNEL, str(out), "--h", "0.2", "--preview", str(preview), option, value]) == 2
        assert f"cad2surf: error: {option}" in capsys.readouterr().err
    finally:
        for path in (out, sidecar, preview):
            assert path.read_bytes() == b"existing output"


def test_section_sidecar_describes_section_data(tmp_path):
    out = tmp_path / "channel.msh"
    report = convert(CHANNEL, out, h=0.2, section="z=0")
    assert report == json.loads(out.with_suffix(".json").read_text())
    assert "faces" not in report and "normal_err_deg_facet" not in report["checks"]
    assert report["cut_faces"] == sorted(report["patch_lengths"])
    assert "one-sided section tangent at singular endpoints" in report["cad_data"]


def torus_section_curvature(points, origin, axis, plane_normal, major_radius, minor_radius):
    """Implicit torus F = (rho - R)^2 + z^2 - r^2, differentiated in world coordinates."""
    rel = points - origin
    z = rel @ axis
    radial = rel - z[:, None] * axis
    rho = np.linalg.norm(radial, axis=1)
    radial /= rho[:, None]
    azimuth = np.cross(axis, radial)
    # The sampled OCC section is approximate. Snap to the analytic meridian
    # circle so the reference evaluates at the corresponding point on the torus.
    radial_offset = rho - major_radius
    factor = minor_radius / np.hypot(radial_offset, z)
    rho = major_radius + factor * radial_offset
    z *= factor
    gradient = 2 * ((rho - major_radius)[:, None] * radial + z[:, None] * axis)
    in_plane = gradient - (gradient @ plane_normal)[:, None] * plane_normal
    length = np.linalg.norm(in_plane, axis=1)
    tangent = np.cross(plane_normal, in_plane) / length[:, None]
    rad = np.einsum("ij,ij->i", radial, tangent)
    azi = np.einsum("ij,ij->i", azimuth, tangent)
    return 2 * (rad ** 2 + (rho - major_radius) / rho * azi ** 2 + (tangent @ axis) ** 2) / length


def section_world_points(mesh, report, rows):
    frame = report["plane"]
    basis = np.array([frame["xdir"], frame["ydir"]])
    return mesh["X"][mesh["elems"][rows], :2].reshape(-1, 2) @ basis + frame["origin"]


def test_offset_knuckle_curvature(tmp_path):
    out = tmp_path / "knuckle.msh"
    report = convert(VESSEL, out, h=0.1, section="y=0.1")
    mesh = read_msh(out)
    for name, x in [("knuckle_right", 0.5), ("knuckle_left", -0.5)]:
        rows = mesh["tags"] == tag_of(report, name)
        points = section_world_points(mesh, report, rows)
        expected = torus_section_curvature(points, [x, 0, 0], np.array([1, 0, 0]), [0, 1, 0], 0.35, 0.15)
        assert len(expected) and expected.min() > 6
        actual = mesh["data"]["cad_principal_curvatures"][rows].ravel()
        assert actual == pytest.approx(expected, rel=2e-6)


@pytest.mark.parametrize(("section", "hole"), [
    ("x=0.2", False),
    ("point=(0,0,0) normal=(0.2,0,1)", True),
], ids=["offset", "oblique-with-hole"])
def test_torus_section_curvature(tmp_path, section, hole):
    from build123d import Torus

    src, out = tmp_path / "torus.step", tmp_path / "torus.msh"
    write_step(Torus(2, 1), str(src))
    report = convert(str(src), out, h=0.1, section=section)
    mesh = read_msh(out)
    points = section_world_points(mesh, report, slice(None))
    expected = torus_section_curvature(points, [0, 0, 0], np.array([0, 0, 1]), report["plane"]["normal"], 2, 1)
    assert report["checks"]["loops"] == 2
    assert np.any(expected < 0) == hole
    assert mesh["data"]["cad_principal_curvatures"].ravel() == pytest.approx(expected, rel=2e-6)


def test_missing_cad_section_curvature_is_refused(tmp_path, monkeypatch):
    from cad2surf.surface import _Faces

    props = _Faces.props

    def normal_only(self, k, uv):
        n, principal = props(self, k, uv)
        return n, principal if self.planar[k] else None

    monkeypatch.setattr(_Faces, "props", normal_only)
    with pytest.raises(Cad2SurfError, match="cannot evaluate section curvature.*cylinder"):
        convert(CHANNEL, tmp_path / "section.msh", h=0.1, section="z=0")


def test_thin_cup_rejects_crossing_triangles_in_one_shell(tmp_path):
    from build123d import Axis, Box, Pos, Sphere

    cup = Sphere(1) - Sphere(0.999).rotate(Axis.Z, 4.5) - Pos(0, 0, 1.8) * Box(4, 4, 2)
    src, out = tmp_path / "cup.step", tmp_path / "cup.msh"
    write_step(cup, str(src))
    with pytest.raises(Cad2SurfError, match=r"shell 1 self-intersects.*\(triangles \d+ and \d+\)"):
        convert(str(src), out, h=0.1)
    assert not out.exists()


def write_ascii_stl(path, facets):
    blocks = ["solid test"]
    for tri in facets:
        blocks.extend(["facet normal 0 0 0", "outer loop"])
        blocks.extend(f"vertex {x:.17g} {y:.17g} {z:.17g}" for x, y, z in tri)
        blocks.extend(["endloop", "endfacet"])
    path.write_text("\n".join([*blocks, "endsolid test", ""]))


def test_stl_rejects_crossing_triangles_with_shared_vertices(tmp_path):
    src, out = tmp_path / "crossing.stl", tmp_path / "crossing.msh"
    points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [.2, .2, 2], [2, .2, 1]])
    faces = np.array([[0, 1, 3], [1, 2, 3], [2, 0, 3], [1, 0, 4], [2, 1, 4], [0, 2, 4]])
    # Edge AE pierces the interior of BCD, which shares B with BAE and C with ACE.
    write_ascii_stl(src, points[faces])
    with pytest.raises(Cad2SurfError, match="shell 1 self-intersects"):
        convert(str(src), out, units="mm", h=1)
    assert not out.exists()


@pytest.mark.parametrize("shared_edge", [False, True], ids=["vertex", "edge"])
def test_coplanar_triangle_overlap_at_shared_boundary(shared_edge):
    from cad2surf.surface import _check_shell_intersections

    points = np.array([[0, 0, 0], [2, 0, 0], [0, 2, 0], [1, .5, 0], [.5, 1, 0]])
    faces = np.array([[0, 1, 2], [1 if shared_edge else 4, 0, 3]])
    with pytest.raises(Cad2SurfError, match="shell 1 self-intersects"):
        _check_shell_intersections(points, faces, [[0, 1]], "coplanar mesh")
    # Moving the second triangle to the other side leaves only the shared feature.
    points[3:, 1] *= -1
    _check_shell_intersections(points, faces, [[0, 1]], "coplanar mesh")


@pytest.mark.parametrize(("apex", "diagnostic"), [
    ((0, 0), "duplicate vertices"),
    ((.25, .25), "self-intersects"),
], ids=["duplicate-nodes", "distinct-nodes-zero-volume"])
def test_output_scaling_rejects_flattened_stl(tmp_path, apex, diagnostic):
    src, out = tmp_path / "thin.stl", tmp_path / "thin.msh"
    points = TET_POINTS * [2**-13, 1, 1] + [1080000000000.0001, 0, 0]
    points[1, 1:] = apex
    write_ascii_stl(src, points[TET_FACES])
    with pytest.raises(Cad2SurfError, match=f"output units.*{diagnostic}"):
        convert(str(src), out, units="mm", out_units="m", h=1)
    assert not out.exists()


def test_section_rejects_unresolved_bevel(tmp_path):
    from build123d import Polygon, export_brep, extrude

    a = 5e-6
    part = extrude(Polygon((0, 0), (2, 0), (2, 2 - a), (2 - a, 2), (0, 2), align=None), amount=1e7)
    src, out = tmp_path / "beveled.brep", tmp_path / "section.msh"
    export_brep(part, str(src))
    with pytest.raises(Cad2SurfError, match=r"(shorter|too short).*face 3 \(bevel\)"):
        convert(str(src), out, h=0.5, units="mm", section="z=1", names={"3": "bevel"})
    assert not out.exists()


@pytest.mark.parametrize("shift", [0, 1_000_000])
@pytest.mark.parametrize("encoding", ["ascii", "binary"])
def test_stl_exact_welding_is_translation_invariant(tmp_path, shift, encoding):
    import struct

    src, out = tmp_path / "tetra.stl", tmp_path / "tetra.msh"
    facets = TET_POINTS[TET_FACES] + [shift, 0, 0]

    def write_facets():
        if encoding == "ascii":
            write_ascii_stl(src, facets)
        else:
            # Binary headers may begin with 'solid'. Its record length identifies it.
            records = [struct.pack("<12fH", 0, 0, 0, *tri.ravel(), 0) for tri in facets]
            src.write_bytes(b"solid tetra".ljust(80, b" ") + struct.pack("<I", len(facets)) + b"".join(records))

    write_facets()
    assert convert(str(src), out, units="mm", h=1)["mesh_volume"] == pytest.approx(1 / 6)
    facets[0, 0, 0] += 0.03 if encoding == "ascii" else 0.0625  # representable in binary float32 at 1e6
    write_facets()
    with pytest.raises(Cad2SurfError, match="4 open"):
        convert(str(src), out, units="mm", h=1)


@pytest.mark.parametrize(("names", "diagnostic"), [
    ({"inlet": [0, 0, 0.1], "floor": [0, 0, 0.2]}, r"ambiguous point.*CAD faces(?=.*inlet)(?=.*bottom)"),
    ({"left": [0, 0.2, 0.1], "right": [0, 0.3, 0.2]}, r"conflicting selections.*left.*right"),
])
def test_mapping_refuses_ambiguous_or_conflicting_points(tmp_path, names, diagnostic):
    with pytest.raises(Cad2SurfError, match=diagnostic):
        convert(CHANNEL, tmp_path / "channel.msh", h=0.2, names=names)


@pytest.mark.parametrize("mapping", [
    '{"1":"inlet","1":"outlet"}',
    '{"inlet":[0,0.2,0.1],"inlet":[0,0.3,0.2]}',
])
def test_mapping_refuses_duplicate_json_keys(tmp_path, mapping):
    path, out = tmp_path / "names.json", tmp_path / "channel.msh"
    path.write_text(mapping)
    with pytest.raises(Cad2SurfError, match=r"names\.json.*duplicate key"):
        convert(CHANNEL, out, h=0.2, section="z=0", names=path)
    assert not out.exists()


def test_mapping_refuses_generated_name_collision(tmp_path):
    from build123d import Box

    src, out = tmp_path / "box.step", tmp_path / "box.msh"
    write_step(Box(2, 2, 2), str(src))
    with pytest.raises(Cad2SurfError, match="explicit patch name 'face2' collides with the generated name"):
        convert(str(src), out, h=1, names={"1": "face2"})
    report = convert(str(src), out, h=1, names={"1": "face2", "2": "face2"})
    assert [face["tag"] for face in report["faces"][:2]] == [1, 1]


def test_preview_format_is_validated_early(tmp_path, monkeypatch, capsys):
    import importlib

    conversion = importlib.import_module("cad2surf.convert")
    monkeypatch.setattr(conversion, "load", lambda *args, **kwargs: pytest.fail("loaded CAD before validating preview"))
    out, preview = tmp_path / "old.msh", tmp_path / "image.bad"
    for path in (out, out.with_suffix(".json"), preview):
        path.write_text("original")
    assert main([CHANNEL, str(out), "--h", "0.1", "--section", "z=0", "--preview", str(preview)]) == 2
    assert "--preview requires a .png path" in capsys.readouterr().err
    assert all(path.read_text() == "original" for path in (out, out.with_suffix(".json"), preview))


@pytest.mark.parametrize("failure", ["preview", "sidecar"])
def test_failed_output_write_preserves_the_output_set(tmp_path, monkeypatch, failure):
    from cad2surf import preview

    out, png = tmp_path / "old.msh", tmp_path / "old.png"
    files = (out, out.with_suffix(".json"), png)
    for path in files:
        path.write_text("original")

    def fail_preview(path, *_):
        Path(path).write_text("partial")
        raise OSError("preview writer failed")

    def fail_sidecar(report, stream, **kwargs):
        stream.write("partial")
        raise OSError("sidecar writer failed")

    if failure == "preview":
        monkeypatch.setattr(preview, "preview_2d", fail_preview)
    else:
        monkeypatch.setattr(json, "dump", fail_sidecar)
    try:
        with pytest.raises(Cad2SurfError, match=f"{failure} writer failed"):
            convert(CHANNEL, out, h=0.1, section="z=0", preview=png)
    finally:
        assert all(path.read_text() == "original" for path in files)
        assert set(tmp_path.iterdir()) == set(files)


def test_deflection_below_occt_minimum(tmp_path, capsys):
    from build123d import Box

    src, out = tmp_path / "box.step", tmp_path / "box.msh"
    write_step(Box(1, 1, 1), str(src))
    assert main([str(src), str(out), "--h", "1", "--deflection", "1e-8"]) == 2
    diagnostic = capsys.readouterr().err
    assert "--deflection 1e-08 mm (1e-08 mm in CAD model units)" in diagnostic
    assert "below OpenCASCADE's minimum" in diagnostic
    assert not out.exists()


def test_occ_errors_include_meshing_settings(tmp_path, monkeypatch, capsys):
    from OCP import BRepMesh
    from OCP.Standard import Standard_NumericError

    def fail(*args):
        raise Standard_NumericError("test OCCT diagnostic")

    out = tmp_path / "channel.msh"
    monkeypatch.setattr(BRepMesh, "BRepMesh_IncrementalMesh", fail)
    assert main([CHANNEL, str(out), "--h", "0.1", "--deflection", "0.001"]) == 2
    diagnostic = capsys.readouterr().err
    assert "--deflection 0.001 m (1 mm in CAD model units)" in diagnostic
    assert "OpenCASCADE Standard_NumericError: test OCCT diagnostic" in diagnostic
    assert not out.exists()


@pytest.mark.parametrize("deflection", [float("nan"), -1])
def test_invalid_deflection_is_rejected_before_loading(tmp_path, deflection):
    with pytest.raises(Cad2SurfError, match="--deflection must be finite and positive"):
        convert(tmp_path / "missing.step", tmp_path / "out.msh", h=1, deflection=deflection)


def triangle_adjacency(tris):
    adjacency = {}
    for ti, tri in enumerate(tris):
        for a, b in zip(tri, tri[1:] + tri[:1]):
            adjacency.setdefault(frozenset((a, b)), []).append(ti)
    return adjacency


def test_flip_reconstructs_adjacency_and_preserves_winding():
    from cad2surf.surface import _flip

    points = np.array([[-1, 0, 0], [1, 0, 0], [0, 0.1, 0], [0, -0.2, 0], [0, 0.3, 0]])
    tris = [[0, 1, 2], [1, 0, 3], [2, 1, 4]]
    adjacency = triangle_adjacency(tris)
    edge = frozenset((0, 1))
    result = _flip(edge, points, tris, [0, 0, 0], adjacency)
    assert result is not None
    diagonal, outer = result
    assert diagonal == frozenset((2, 3))
    assert set(outer) == {frozenset((i, j)) for i in (0, 1) for j in (2, 3)}
    assert edge not in adjacency
    assert {e: set(ids) for e, ids in adjacency.items()} == {
        e: set(ids) for e, ids in triangle_adjacency(tris).items()
    }
    assert np.all(facet_normals(points, np.array(tris))[:, 2] > 0)


@pytest.mark.parametrize("reason", ["winding", "tags", "existing-diagonal", "fold"])
def test_flip_refuses_invalid_quad(reason):
    from cad2surf.surface import _flip

    points = np.array([[-1, 0, 0], [1, 0, 0], [0, 0.1, 0], [0, -0.2, 0], [0, 0, 1]])
    tris, tags = [[0, 1, 2], [1, 0, 3]], [0, 0]
    if reason == "winding":
        tris[1] = [0, 1, 3]
    elif reason == "tags":
        tags[1] = 1
    elif reason == "existing-diagonal":
        tris.append([2, 3, 4])
        tags.append(0)
    else:
        points[3, 2] = 0.2
    adjacency = triangle_adjacency(tris)
    original = [t.copy() for t in tris]
    assert _flip(frozenset((0, 1)), points, tris, tags, adjacency) is None
    assert tris == original and adjacency == triangle_adjacency(original)


def test_refinement_rejects_inconsistently_wound_input():
    from cad2surf.surface import _split

    tris = TET_FACES.copy()
    tris[0] = tris[0, ::-1]
    with pytest.raises(Cad2SurfError, match="BRepMesh triangulation has inconsistent orientation"):
        _split(TET_POINTS, tris, [0] * len(tris), None, 2, False, {})
