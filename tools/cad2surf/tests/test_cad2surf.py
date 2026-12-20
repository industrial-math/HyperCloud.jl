"""cad2surf tests (offline): the example parts in 3-D and 2-D, CAD curvature signs, names, units, refused inputs.

Run from tools/cad2surf: `uv run pytest`.
"""

import json
import math
import os

import numpy as np
import pytest

from cad2surf import Cad2SurfError, convert, write_step
from cad2surf.cli import main
from cad2surf.msh import read_msh
from cad2surf.surface import check_closed_outward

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
    # the flat faces: zero curvature
    assert np.all(kappas(m, tag_of(meta, "top")) == 0)


def tag_of(meta, name):
    return {n: int(t) for t, n in meta["patches"].items()}[name]


def test_vessel_3d(tmp_path):
    out = str(tmp_path / "vessel.msh")
    meta = convert(VESSEL, out, h=0.05)
    m = assert_common_3d(meta, out)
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


def test_units_read_from_step(tmp_path):
    from build123d import Box

    b = Box(4, 2, 1)
    for u, scale in (("mm", 1.0), ("m", 1.0)):
        p = str(tmp_path / f"box_{u}.step")
        write_step(b, p, units=u)
        meta = convert(p, str(tmp_path / f"box_{u}.msh"), h=1.0)
        assert meta["units"]["source"] == u
        assert meta["cad_volume"] == pytest.approx(8.0)                 # the numbers in the file's own unit
    with pytest.raises(Cad2SurfError, match="contradicts"):
        convert(str(tmp_path / "box_m.step"), str(tmp_path / "x.msh"), h=1.0, units="mm")
    meta = convert(str(tmp_path / "box_m.step"), str(tmp_path / "x.msh"), h=100.0, out_units="cm")
    assert meta["cad_volume"] == pytest.approx(8e6)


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
