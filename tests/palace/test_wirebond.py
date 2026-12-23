"""Tests for 3D wirebond geometry and Palace mesh/config integration."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import gdsfactory as gf
import gmsh
import meshio
import numpy as np
import pytest

from gsim.common.stack import Layer, LayerStack
from gsim.palace import DrivenSim, ElectrostaticSim, WirebondAnchor, WirebondConfig
from gsim.palace.mesh.generator import generate_mesh
from gsim.palace.mesh.geometry import extract_geometry
from gsim.palace.mesh.nets import extract_nets
from gsim.palace.mesh.wirebond import (
    add_wirebond_occ,
    check_sheet_landings,
    lookup_conductivity,
    resolve_wirebond,
    resolve_wirebonds,
    skin_depth_um,
    wirebond_bounds,
    wirebond_surface_mesh,
    wirebond_waypoints_2d,
)
from gsim.palace.models import CrossSectionPlaneConfig, DrivenConfig


def _stack(*, thickness: float = 20.0) -> LayerStack:
    return LayerStack(
        layers={
            "m1": Layer(
                name="m1",
                gds_layer=(1, 0),
                zmin=0.0,
                zmax=1.0,
                thickness=1.0,
                material="aluminum",
                layer_type="conductor",
            )
        },
        materials={
            "aluminum": {"type": "conductor", "conductivity": 3.77e7},
            "gold": {"type": "conductor", "conductivity": 4.1e7},
            "sio2": {"type": "dielectric", "permittivity": 3.9},
            "air": {"type": "dielectric", "permittivity": 1.0},
        },
        dielectrics=[
            {"name": "ox", "zmin": -thickness, "zmax": 0.0, "material": "sio2"}
        ],
    )


def _pads_component() -> gf.Component:
    gf.gpdk.PDK.activate()
    component = gf.Component()
    component.add_polygon([(-50, -50), (100, -50), (100, 50), (-50, 50)], layer=(1, 0))
    component.add_polygon([(400, -50), (550, -50), (550, 50), (400, 50)], layer=(1, 0))
    component.add_port(
        name="p1",
        center=(0, 0),
        width=30,
        orientation=180,
        layer=(1, 0),
        port_type="electrical",
    )
    component.add_port(
        name="p2",
        center=(500, 0),
        width=30,
        orientation=0,
        layer=(1, 0),
        port_type="electrical",
    )
    return component


def _wirebond(**overrides) -> WirebondConfig:
    defaults = {
        "name": "signal",
        "start": WirebondAnchor(0.0, 0.0, gds_layer=(1, 0)),
        "end": WirebondAnchor(500.0, 0.0, gds_layer=(1, 0)),
        "profile": "jedec4",
        "height": 100.0,
        "conductor_model": "surface_impedance",
    }
    defaults.update(overrides)
    return WirebondConfig(**defaults)


def _mesh(
    tmp_path: Path,
    wirebonds: list[WirebondConfig],
    *,
    simulation_type: str = "driven",
    fmin: float = 10e9,
    planar_conductors: bool = False,
):
    stack = _stack()
    driven = (
        DrivenConfig(fmin=fmin, fmax=max(fmin * 2, 20e9), num_points=3)
        if simulation_type == "driven"
        else None
    )
    return generate_mesh(
        _pads_component(),
        stack,
        [],
        tmp_path,
        simulation_type=simulation_type,
        driven_config=driven,
        wirebonds=wirebonds,
        refined_mesh_size=6.0,
        max_mesh_size=40.0,
        margin_x=100.0,
        margin_y=100.0,
        airbox_z_above=200.0,
        airbox_z_below=0.0,
        airbox_margin_x=100.0,
        airbox_margin_y=100.0,
        planar_conductors=planar_conductors,
        verbosity=0,
    )


def test_jedec_waypoint_profiles():
    jedec4 = wirebond_waypoints_2d(500, 100, profile="jedec4", stub_length=25.0)
    assert np.allclose(jedec4[0], (0, 0))
    assert np.allclose(jedec4[-1], (500, 0))
    assert np.isclose(jedec4[:, 1].max(), 100.0)
    assert np.allclose(jedec4[1], (0, 100))
    assert np.allclose(jedec4[2], (500 / 8, 100))

    jedec5 = wirebond_waypoints_2d(
        500, 150, profile="jedec5", beta_deg=25.0, stub_length=31.25
    )
    assert len(jedec5) == 7
    assert np.allclose(jedec5[1], (0, 31.25))
    assert np.isclose(jedec5[:, 1].max(), 150.0)
    assert np.allclose(jedec5[-1], (500, 0))
    # knee sits on the landing line to the top of the end stub
    z_knee = jedec5[4, 1]
    assert np.isclose(z_knee, 31.25 + 250 * np.tan(np.radians(25.0)))

    low = wirebond_waypoints_2d(500, 80, profile="low", stub_length=25.0)
    assert len(low) == 6
    assert np.isclose(low[:, 1].max(), 80.0)


def test_jedec5_clamps_to_low_profile_when_knee_exceeds_apex(caplog):
    with caplog.at_level("WARNING"):
        points = wirebond_waypoints_2d(
            1000, 100, profile="jedec5", beta_deg=25.0, stub_length=25.0
        )
    assert len(points) == 6
    assert "low-profile" in caplog.text
    assert np.isclose(points[:, 1].max(), 100.0)


def test_low_profile_rejects_impossible_apex():
    with pytest.raises(ValueError, match="height is too large"):
        wirebond_waypoints_2d(400, 200, profile="low", beta_deg=25.0, stub_length=31.25)


def test_custom_waypoints_must_meet_anchors():
    with pytest.raises(ValueError, match="start at"):
        wirebond_waypoints_2d(
            500,
            profile="custom",
            waypoints=[(1, 0), (500, 0)],
        )


@pytest.mark.parametrize(
    ("sizing", "factor"),
    [
        ("inscribed", 1.0),
        ("equal_area", 0.5 / np.sqrt((6 / (2 * np.pi)) * np.sin(2 * np.pi / 6)) / 0.5),
        (
            "equal_perimeter",
            0.5 / ((6 / np.pi) * np.sin(np.pi / 6)) / 0.5,
        ),
    ],
)
def test_polygon_section_sizing(sizing, factor):
    stack = _stack()
    wirebond = resolve_wirebond(
        _wirebond(sizing=sizing, diameter=25.0), stack, simulation_type="driven"
    )
    assert wirebond.cross_section_radius == pytest.approx(12.5 * factor)


def test_circle_ribbon_and_octagon_sections():
    stack = _stack()
    circle = resolve_wirebond(
        _wirebond(cross_section="circle"), stack, simulation_type="driven"
    )
    assert circle.cross_section_radius == pytest.approx(12.5)
    assert circle.n_facets is None

    octagon = resolve_wirebond(
        _wirebond(cross_section="oct"), stack, simulation_type="driven"
    )
    expected_oct = 12.5 / np.sqrt((8 / (2 * np.pi)) * np.sin(2 * np.pi / 8))
    assert octagon.cross_section_radius == pytest.approx(expected_oct)
    assert octagon.n_facets == 8

    ribbon = resolve_wirebond(
        _wirebond(
            cross_section="ribbon",
            ribbon_width=50.0,
            ribbon_thickness=25.0,
        ),
        stack,
        simulation_type="driven",
    )
    assert ribbon.cross_section_radius == pytest.approx(12.5)
    assert ribbon.ribbon_width == 50.0
    assert ribbon.ribbon_thickness == 25.0


def test_fillet_radius_validation():
    stack = _stack()
    config = _wirebond(fillet_radius=5.0)
    with pytest.raises(ValueError, match="below the minimum"):
        resolve_wirebond(config, stack, simulation_type="driven")

    tight = _wirebond(
        profile="low",
        height=25.0,
        fillet_radius=25.0,
        stub_length=10.0,
    )
    with pytest.raises(ValueError, match=r"does not fit|too tight"):
        resolve_wirebond(tight, stack, simulation_type="driven")


def test_auto_conductor_model_uses_skin_depth():
    stack = _stack()
    delta = skin_depth_um(10e9, 4.1e7)
    assert 12.5 / delta >= 8.0

    high = resolve_wirebond(
        _wirebond(conductor_model="auto", profile="jedec4", height=100.0),
        stack,
        simulation_type="driven",
        driven_config=DrivenConfig(fmin=10e9, fmax=20e9, num_points=2),
    )
    assert high.conductor_model == "surface_impedance"

    low = resolve_wirebond(
        _wirebond(conductor_model="auto", profile="jedec4", height=100.0),
        stack,
        simulation_type="driven",
        driven_config=DrivenConfig(fmin=0.1e9, fmax=1e9, num_points=2),
    )
    assert low.conductor_model == "solve_inside"


def test_pec_and_electrostatic_models():
    stack = _stack()
    pec = resolve_wirebond(_wirebond(conductor_model="pec", material="pec"), stack)
    assert pec.conductor_model == "pec"

    electrostatic = resolve_wirebond(
        _wirebond(conductor_model="auto"), stack, simulation_type="electrostatic"
    )
    assert electrostatic.conductor_model == "surface_impedance"
    with pytest.raises(ValueError, match="electrostatic"):
        resolve_wirebond(
            _wirebond(conductor_model="solve_inside"),
            stack,
            simulation_type="electrostatic",
        )


def test_failed_wirebond_readd_keeps_existing():
    sim = DrivenSim()
    sim.set_geometry(_pads_component())
    sim.set_stack(_stack())
    sim.add_wirebond("p1", "p2", height=80.0, profile="jedec4", name="bond")
    with pytest.raises(ValueError):
        sim.add_wirebond("p1", "p2", height=0.0, profile="jedec4", name="bond")
    assert [wb.name for wb in sim._wirebonds] == ["bond"]
    assert sim._wirebonds[0].height == 80.0

    sim.add_wirebond("p1", "p2", height=90.0, profile="jedec4", name="bond")
    assert [wb.name for wb in sim._wirebonds] == ["bond"]
    assert sim._wirebonds[0].height == 90.0


def test_anchor_height_from_port_and_layer():
    component = _pads_component()
    sim = DrivenSim()
    sim.set_geometry(component)
    sim.set_stack(_stack())
    name = sim.add_wirebond("p1", "p2", height=80.0, profile="jedec4")
    assert name == "wirebond_0"
    assert sim._wirebonds[0].start.z is None
    assert sim._wirebonds[0].start.gds_layer == (1, 0)
    resolved = resolve_wirebond(sim._wirebonds[0], sim._resolve_stack())
    assert resolved.start[2] == pytest.approx(1.0)
    assert resolved.start_layer == "m1"


def test_duplicate_wirebond_names_raise():
    stack = _stack()
    with pytest.raises(ValueError, match="Duplicate wirebond names"):
        resolve_wirebonds([_wirebond(), _wirebond()], stack)


@pytest.mark.parametrize(
    ("profile", "height"),
    [("jedec4", 150.0), ("jedec5", 100.0), ("low", 80.0)],
)
def test_occ_solid_has_flat_feet(kernel, profile, height):
    stack = _stack()
    wirebond = resolve_wirebond(
        _wirebond(profile=profile, height=height), stack, simulation_type="driven"
    )
    volumes = add_wirebond_occ(kernel, wirebond)
    assert len(volumes) == 1
    bbox = kernel.getBoundingBox(3, volumes[0])
    assert bbox[2] == pytest.approx(1.0)
    assert bbox[5] > 1.0 + height
    assert kernel.getMass(3, volumes[0]) > 0


def test_surface_impedance_wirebond_mesh_and_config(tmp_path):
    result = _mesh(tmp_path, [_wirebond()])
    assert result.mesh_stats["sicn"]["invalid"] == 0
    assert "signal" in result.groups["wirebond_surfaces"]
    info = result.groups["wirebond_surfaces"]["signal"]
    assert info["conductor_model"] == "surface_impedance"
    assert "signal" not in result.groups["volumes"]

    config = json.loads(result.config_path.read_text())
    conductivity = config["Boundaries"]["Conductivity"]
    wire_entry = next(
        entry for entry in conductivity if info["phys_group"] in entry["Attributes"]
    )
    assert wire_entry["Conductivity"] == pytest.approx(4.1e7)
    assert "Thickness" not in wire_entry

    mesh = meshio.read(str(result.mesh_path))
    assert "wirebond_signal" in mesh.field_data
    assert "signal" in result.groups["wirebond_surfaces"]


def test_pec_wirebond_config(tmp_path):
    result = _mesh(tmp_path, [_wirebond(conductor_model="pec")])
    config = json.loads(result.config_path.read_text())
    pg = result.groups["wirebond_surfaces"]["signal"]["phys_group"]
    assert pg in config["Boundaries"]["PEC"]["Attributes"]
    assert all(
        pg not in entry["Attributes"]
        for entry in config["Boundaries"].get("Conductivity", [])
    )


def test_solve_inside_wirebond_adds_volume_material(tmp_path):
    result = _mesh(tmp_path, [_wirebond(conductor_model="solve_inside")])
    assert "wirebond_signal" in result.groups["volumes"]
    volume_info = result.groups["volumes"]["wirebond_signal"]
    assert volume_info["is_wirebond"] is True
    assert result.groups.get("wirebond_surfaces") is None

    config = json.loads(result.config_path.read_text())
    material = next(
        entry
        for entry in config["Domains"]["Materials"]
        if volume_info["phys_group"] in entry["Attributes"]
    )
    assert material["Conductivity"] == pytest.approx(4.1e7)
    assert material["Permittivity"] == pytest.approx(1.0)
    assert all(
        volume_info["phys_group"] not in entry["Attributes"]
        for entry in config["Boundaries"].get("Conductivity", [])
    )


def test_wirebond_outside_domain_raises(tmp_path):
    with pytest.raises(ValueError, match="outside the simulation domain"):
        _mesh(tmp_path, [_wirebond(height=500.0)])


def test_wirebond_bounds_include_loop_height():
    stack = _stack()
    wirebond = resolve_wirebond(_wirebond(height=100.0), stack)
    bounds = wirebond_bounds(wirebond)
    assert bounds[2] == pytest.approx(1.0)
    assert bounds[5] > 101.0


def test_electrostatic_nets_join_wirebond_anchors():
    component = _pads_component()
    stack = _stack()
    geometry = __import__(
        "gsim.palace.mesh.geometry", fromlist=["extract_geometry"]
    ).extract_geometry(component, stack)
    ports = [p for p in component.ports if p.port_type == "electrical"]
    plain = extract_nets(geometry, stack, ports)
    assert len(plain) == 2

    linked = extract_nets(
        geometry,
        stack,
        ports,
        wirebond_links=[(0.0, 0.0, 1.0, 500.0, 0.0, 1.0, "m1", "m1")],
    )
    assert len(linked) == 1
    assert set(linked.nets[0].ports) == {"p1", "p2"}


def test_electrostatic_wirebond_terminal_assignment(tmp_path):
    component = _pads_component()
    component.add_polygon([(-50, -50), (550, -50), (550, 50), (-50, 50)], layer=(2, 0))
    stack = _stack()
    stack.layers["m2"] = Layer(
        name="m2",
        gds_layer=(2, 0),
        zmin=5.0,
        zmax=6.0,
        thickness=1.0,
        material="aluminum",
        layer_type="conductor",
    )
    stack.dielectrics[0]["zmax"] = 10.0
    sim = ElectrostaticSim()
    sim.set_output_dir(tmp_path)
    sim.set_geometry(component)
    sim.set_stack(stack)
    sim.set_airbox(margin_x=50, margin_y=50, z_above=120, z_below=0)
    sim.add_wirebond("p1", "p2", height=100.0, diameter=15.0, profile="jedec4")
    sim.add_terminal("SIGNAL", net="p1")
    sim.add_terminal("TOP", layer="m2")
    assert len(sim.nets()) == 2

    sim.mesh(refined_mesh_size=6.0, max_mesh_size=40.0)
    sim.write_config()
    config = json.loads((tmp_path / "config.json").read_text())
    wire_pg = sim.mesh_groups["wirebond_surfaces"]["wirebond_0"]["phys_group"]
    terminal_attrs = {
        entry["Index"]: entry["Attributes"]
        for entry in config["Boundaries"]["Terminal"]
    }
    assert wire_pg in terminal_attrs[1]
    assert wire_pg not in terminal_attrs[2]

    mesh = meshio.read(str(tmp_path / "palace.msh"))
    tets = mesh.cells_dict["tetra"]
    tet_faces = {
        tuple(sorted((int(t[a]), int(t[b]), int(t[c]))))
        for t in tets
        for a, b, c in ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))
    }
    triangles = mesh.cells_dict["triangle"]
    triangle_groups = mesh.cell_data["gmsh:physical"][0]
    wire_tag = int(mesh.field_data["wirebond_wirebond_0"][0])
    wire_faces = triangles[triangle_groups == wire_tag]
    assert len(wire_faces) > 0
    assert all(
        tuple(sorted(int(node) for node in face)) in tet_faces for face in wire_faces
    )


def test_a_wire_that_enters_its_pad_leaves_no_face_without_a_volume(tmp_path):
    # The piece of the pad face inside the wire has no saved tetrahedron beside
    # it, and Palace refuses a mesh with such a face.
    sim = DrivenSim()
    sim.set_output_dir(tmp_path)
    sim.set_geometry(_pads_component())
    sim.set_stack(_stack())
    sim.set_airbox(margin_x=100, margin_y=100, z_above=200, z_below=0)
    sim.add_wirebond(
        "p1",
        "p2",
        height=80.0,
        profile="jedec4",
        conductor_model="surface_impedance",
        embed_depth=0.5,
    )
    sim.mesh(refined_mesh_size=6, max_mesh_size=40)
    mesh = meshio.read(str(tmp_path / "palace.msh"))
    faces = {
        tuple(sorted(int(tet[i]) for i in corners))
        for tet in mesh.cells_dict["tetra"]
        for corners in ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))
    }
    alone = [
        tri
        for tri in mesh.cells_dict["triangle"]
        if tuple(sorted(int(node) for node in tri)) not in faces
    ]
    assert not alone
    assert "wirebond_0" in sim.mesh_groups["wirebond_surfaces"]


def test_driven_sim_add_wirebond_passes_to_mesh(tmp_path):
    component = _pads_component()
    sim = DrivenSim()
    sim.set_output_dir(tmp_path)
    sim.set_geometry(component)
    sim.set_stack(_stack())
    sim.set_airbox(margin_x=100, margin_y=100, z_above=200, z_below=0)
    sim.add_wirebond(
        "p1",
        "p2",
        height=80.0,
        profile="jedec4",
        conductor_model="surface_impedance",
    )
    sim.mesh(refined_mesh_size=6, max_mesh_size=40)
    assert "wirebond_0" in sim.mesh_groups["wirebond_surfaces"]


def test_preview_surface_matches_occ_volume(kernel):
    stack = _stack()
    wirebond = resolve_wirebond(
        _wirebond(profile="jedec5", height=100.0, diameter=20.0), stack
    )
    volumes = add_wirebond_occ(kernel, wirebond)
    occ_volume = kernel.getMass(3, volumes[0])
    vertices, faces = wirebond_surface_mesh(wirebond)
    a, b, c = vertices[faces[:, 0]], vertices[faces[:, 1]], vertices[faces[:, 2]]
    preview_volume = float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)
    assert preview_volume > 0
    assert preview_volume == pytest.approx(occ_volume, rel=0.01)
    assert len(vertices) == len(np.unique(vertices, axis=0))


def test_preview_bend_resolution_controls_faceting():
    stack = _stack()
    wirebond = resolve_wirebond(
        _wirebond(profile="low", height=80.0, diameter=25.0), stack
    )
    coarse_v, coarse_f = wirebond_surface_mesh(wirebond, bend_resolution=4)
    fine_v, fine_f = wirebond_surface_mesh(wirebond, bend_resolution=8)
    assert len(fine_v) > len(coarse_v)
    assert len(fine_f) > len(coarse_f)
    with pytest.raises(ValueError, match="bend_resolution"):
        wirebond_surface_mesh(wirebond, bend_resolution=0)


def _preview_sim(tmp_path: Path) -> DrivenSim:
    component = _pads_component()
    sim = DrivenSim()
    sim.set_output_dir(tmp_path / "sim")
    sim.set_geometry(component)
    sim.set_stack(_stack())
    sim.add_wirebond(
        "p1",
        "p2",
        height=100.0,
        diameter=15.0,
        conductor_model="surface_impedance",
    )
    return sim


@pytest.mark.skipif(
    sys.platform.startswith("win"),
    reason="PyVista off-screen rendering is unstable on Windows CI",
)
def test_wirebond_preview_plot(tmp_path):
    sim = _preview_sim(tmp_path)
    image = tmp_path / "wirebonds.png"
    sim.plot_wirebonds_3d(
        output=image,
        show_dielectrics=True,
        mode="static",
    )
    assert image.exists()
    assert image.stat().st_size > 0


def test_wirebond_preview_exports(tmp_path):
    sim = _preview_sim(tmp_path)
    stl = sim.export_wirebonds_3d(tmp_path / "wirebonds.stl")
    assert stl.exists()
    assert stl.stat().st_size > 0

    trimesh = pytest.importorskip("trimesh")
    glb = sim.export_wirebonds_3d(tmp_path / "wirebonds.glb")
    assert glb.exists()
    scene = trimesh.load(glb)
    assert scene.geometry


def test_export_gmsh_geometry_brep(tmp_path):
    component = _pads_component()
    sim = DrivenSim()
    sim.set_output_dir(tmp_path / "sim")
    sim.set_geometry(component)
    sim.set_stack(_stack())
    sim.add_wirebond(
        "p1",
        "p2",
        height=100.0,
        diameter=15.0,
        conductor_model="surface_impedance",
    )
    path = sim.export_gmsh_geometry(tmp_path / "geometry.brep")
    assert path.exists()
    assert path.stat().st_size > 0

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    try:
        gmsh.open(str(path))
        volumes = gmsh.model.getEntities(3)
        assert len(volumes) == 2  # substrate slab and one wirebond
    finally:
        gmsh.finalize()


def test_explicit_z_anchor_resolves_layer_and_net():
    component = _pads_component()
    component.add_polygon(
        [(-100, -100), (600, -100), (600, 100), (-100, 100)], layer=(2, 0)
    )
    stack = _stack()
    stack.layers["m2"] = Layer(
        name="m2",
        gds_layer=(2, 0),
        zmin=5.0,
        zmax=6.0,
        thickness=1.0,
        material="aluminum",
        layer_type="conductor",
    )
    config = WirebondConfig(
        name="signal",
        start=WirebondAnchor(0.0, 0.0, z=1.0),
        end=WirebondAnchor(500.0, 0.0, z=1.0),
        profile="jedec4",
        height=100.0,
        conductor_model="pec",
    )
    resolved = resolve_wirebond(config, stack)
    assert resolved.start_layer == "m1"
    assert resolved.end_layer == "m1"

    from gsim.palace.mesh.geometry import extract_geometry

    geometry = extract_geometry(component, stack)
    ports = [p for p in component.ports if p.port_type == "electrical"]
    plain = extract_nets(geometry, stack, ports)
    assert len(plain.nets) == 3
    linked = extract_nets(
        geometry,
        stack,
        ports,
        wirebond_links=[
            (0.0, 0.0, 1.0, 500.0, 0.0, 1.0, resolved.start_layer, resolved.end_layer)
        ],
    )
    assert len(linked.nets) == 2
    merged = linked.find("p1")[0]
    assert {layer for layer, _ in merged.members} == {"m1"}


def test_electrostatic_explicit_z_anchor_attaches_to_anchor_layer(tmp_path):
    component = _pads_component()
    component.add_polygon([(-50, -50), (550, -50), (550, 50), (-50, 50)], layer=(2, 0))
    stack = _stack()
    stack.layers["m2"] = Layer(
        name="m2",
        gds_layer=(2, 0),
        zmin=5.0,
        zmax=6.0,
        thickness=1.0,
        material="aluminum",
        layer_type="conductor",
    )
    stack.dielectrics[0]["zmax"] = 10.0
    sim = ElectrostaticSim()
    sim.set_output_dir(tmp_path)
    sim.set_geometry(component)
    sim.set_stack(stack)
    sim.set_airbox(margin_x=50, margin_y=50, z_above=120, z_below=0)
    sim.add_wirebond(
        (0.0, 0.0, 1.0),
        (500.0, 0.0, 1.0),
        height=100.0,
        diameter=15.0,
        profile="jedec4",
        conductor_model="pec",
    )
    sim.add_terminal("SIGNAL", net="p1")
    sim.add_terminal("TOP", layer="m2")
    sim.mesh(refined_mesh_size=6.0, max_mesh_size=40.0)
    sim.write_config()
    config = json.loads((tmp_path / "config.json").read_text())
    wire_pg = sim.mesh_groups["wirebond_surfaces"]["wirebond_0"]["phys_group"]
    terminal_attrs = {
        entry["Index"]: entry["Attributes"]
        for entry in config["Boundaries"]["Terminal"]
    }
    assert wire_pg in terminal_attrs[1]
    assert wire_pg not in terminal_attrs[2]


def test_wirebond_net_name_in_net_mode(tmp_path):
    component = _pads_component()
    component.add_polygon([(-50, -50), (550, -50), (550, 50), (-50, 50)], layer=(2, 0))
    stack = _stack()
    stack.layers["m2"] = Layer(
        name="m2",
        gds_layer=(2, 0),
        zmin=5.0,
        zmax=6.0,
        thickness=1.0,
        material="aluminum",
        layer_type="conductor",
    )
    stack.dielectrics[0]["zmax"] = 10.0
    sim = ElectrostaticSim()
    sim.set_output_dir(tmp_path)
    sim.set_geometry(component)
    sim.set_stack(stack)
    sim.set_airbox(margin_x=50, margin_y=50, z_above=120, z_below=0)
    sim.add_wirebond(
        "p1",
        "p2",
        height=100.0,
        diameter=15.0,
        profile="jedec4",
        conductor_model="pec",
        net="p1",
    )
    sim.add_terminal("SIGNAL", net="p1")
    sim.add_terminal("TOP", layer="m2")
    sim.mesh(refined_mesh_size=6.0, max_mesh_size=40.0)
    sim.write_config()
    config = json.loads((tmp_path / "config.json").read_text())
    wire_pg = sim.mesh_groups["wirebond_surfaces"]["wirebond_0"]["phys_group"]
    terminal_attrs = {
        entry["Index"]: entry["Attributes"]
        for entry in config["Boundaries"]["Terminal"]
    }
    assert wire_pg in terminal_attrs[1]


def test_wirebond_terminal_name_is_rejected_in_net_mode(tmp_path):
    component = _pads_component()
    stack = _stack()
    sim = ElectrostaticSim()
    sim.set_output_dir(tmp_path)
    sim.set_geometry(component)
    sim.set_stack(stack)
    sim.set_airbox(margin_x=50, margin_y=50, z_above=120, z_below=0)
    sim.add_wirebond(
        "p1",
        "p2",
        height=100.0,
        diameter=15.0,
        profile="jedec4",
        conductor_model="pec",
        net="SIGNAL",
    )
    sim.add_terminal("SIGNAL", net="p1")
    sim.add_terminal("SIGNAL2", net="p2")
    result = sim.validate_config()
    assert not result.valid
    assert any("does not name a net or port" in error for error in result.errors)


def test_wirebond_net_name_in_layer_mode_uses_anchor_layers(tmp_path):
    component = _pads_component()
    component.add_polygon([(-50, -50), (550, -50), (550, 50), (-50, 50)], layer=(2, 0))
    stack = _stack()
    stack.layers["m2"] = Layer(
        name="m2",
        gds_layer=(2, 0),
        zmin=5.0,
        zmax=6.0,
        thickness=1.0,
        material="aluminum",
        layer_type="conductor",
    )
    stack.dielectrics[0]["zmax"] = 10.0
    sim = ElectrostaticSim()
    sim.set_output_dir(tmp_path)
    sim.set_geometry(component)
    sim.set_stack(stack)
    sim.set_airbox(margin_x=50, margin_y=50, z_above=120, z_below=0)
    sim.add_wirebond(
        "p1",
        "p2",
        height=100.0,
        diameter=15.0,
        profile="jedec4",
        conductor_model="pec",
        net="p1",
    )
    sim.add_terminal("SIGNAL", layer="m1")
    sim.add_terminal("TOP", layer="m2")
    sim.mesh(refined_mesh_size=6.0, max_mesh_size=40.0)
    sim.write_config()
    config = json.loads((tmp_path / "config.json").read_text())
    wire_pg = sim.mesh_groups["wirebond_surfaces"]["wirebond_0"]["phys_group"]
    terminal_attrs = {
        entry["Index"]: entry["Attributes"]
        for entry in config["Boundaries"]["Terminal"]
    }
    assert wire_pg in terminal_attrs[1]
    assert wire_pg not in terminal_attrs[2]


def test_horizontal_custom_profile_builds_occ_solid(kernel):
    config = _wirebond(
        profile="custom",
        height=None,
        waypoints=[(0.0, 0.0), (500.0, 0.0)],
        conductor_model="pec",
    )
    resolved = resolve_wirebond(config, _stack())
    volumes = add_wirebond_occ(kernel, resolved)
    assert kernel.getMass(3, volumes[0]) > 0
    vertices, faces = wirebond_surface_mesh(resolved)
    assert np.isfinite(vertices).all()
    assert len(faces) > 0


def test_embed_depth_needs_vertical_end_segment():
    config = _wirebond(
        profile="custom",
        height=None,
        waypoints=[(0.0, 0.0), (0.0, 100.0), (400.0, 100.0), (500.0, 0.0)],
        embed_depth=10.0,
        conductor_model="pec",
    )
    with pytest.raises(ValueError, match="vertical landing segment at both anchors"):
        resolve_wirebond(config, _stack())


def test_wirebond_bounds_follow_custom_waypoint_dips():
    config = _wirebond(
        profile="custom",
        height=None,
        diameter=1.0,
        waypoints=[
            (0.0, 0.0),
            (100.0, -50.0),
            (250.0, 100.0),
            (400.0, -50.0),
            (500.0, 0.0),
        ],
        conductor_model="pec",
    )
    resolved = resolve_wirebond(config, _stack())
    bounds = wirebond_bounds(resolved)
    assert bounds[2] < resolved.start[2] - 49.0
    assert bounds[5] > resolved.start[2] + 99.0


def test_magnetostatic_wirebond_is_pec_and_rejects_lossy_models():
    stack = _stack()
    resolved = resolve_wirebond(
        _wirebond(conductor_model="auto"), stack, simulation_type="magnetostatic"
    )
    assert resolved.conductor_model == "pec"
    with pytest.raises(ValueError, match="perfect conductors"):
        resolve_wirebond(
            _wirebond(conductor_model="surface_impedance"),
            stack,
            simulation_type="magnetostatic",
        )


def test_validate_config_reports_bad_wirebonds_before_meshing(tmp_path):
    sim = DrivenSim()
    sim.set_output_dir(tmp_path)
    sim.set_geometry(_pads_component())
    sim.set_stack(_stack())
    sim.add_wirebond("p1", "p2", height=0.1, profile="jedec4", conductor_model="pec")
    result = sim.validate_config()
    assert not result.valid
    assert any("Wirebonds:" in error for error in result.errors)

    sim2 = DrivenSim()
    sim2.set_output_dir(tmp_path / "domain")
    sim2.set_geometry(_pads_component())
    sim2.set_stack(_stack())
    sim2.set_airbox(margin_x=100.0, margin_y=100.0, z_above=50.0, z_below=0.0)
    sim2.add_wirebond("p1", "p2", height=500.0, profile="jedec4", conductor_model="pec")
    domain_result = sim2.validate_config()
    assert not domain_result.valid
    assert any(
        "outside the simulation domain" in error for error in domain_result.errors
    )


@pytest.mark.parametrize(
    ("cross_section", "extra"),
    [
        ("circle", {}),
        ("ribbon", {"ribbon_width": 30.0, "ribbon_thickness": 10.0}),
    ],
)
def test_preview_surface_matches_occ_volume_for_circle_and_ribbon(
    kernel, cross_section, extra
):
    stack = _stack()
    wirebond = resolve_wirebond(
        _wirebond(
            profile="jedec5",
            height=100.0,
            diameter=20.0,
            cross_section=cross_section,
            **extra,
        ),
        stack,
    )
    volumes = add_wirebond_occ(kernel, wirebond)
    occ_volume = kernel.getMass(3, volumes[0])
    vertices, faces = wirebond_surface_mesh(wirebond)
    a, b, c = vertices[faces[:, 0]], vertices[faces[:, 1]], vertices[faces[:, 2]]
    preview_volume = float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)
    assert preview_volume == pytest.approx(occ_volume, rel=0.02)


@pytest.mark.parametrize(
    ("conductor_model", "group"),
    [
        ("surface_impedance", "wirebond_surfaces"),
        ("solve_inside", "volumes"),
    ],
)
def test_wirebond_conductivity_tracks_current_material(
    tmp_path, conductor_model, group
):
    sim = DrivenSim()
    sim.set_output_dir(tmp_path)
    sim.set_geometry(_pads_component())
    sim.set_stack(_stack())
    sim.set_airbox(margin_x=100, margin_y=100, z_above=200, z_below=0)
    sim.add_wirebond(
        "p1",
        "p2",
        height=80.0,
        profile="jedec4",
        conductor_model=conductor_model,
    )
    sim.mesh(refined_mesh_size=6, max_mesh_size=40)
    sim.set_material("gold", material_type="conductor", conductivity=5.0e7)
    config = json.loads(sim.write_config(validate_mesh=False).read_text())

    if group == "wirebond_surfaces":
        info = sim.mesh_groups["wirebond_surfaces"]["wirebond_0"]
        entries = config["Boundaries"]["Conductivity"]
    else:
        info = sim.mesh_groups["volumes"]["wirebond_wirebond_0"]
        entries = config["Domains"]["Materials"]
    entry = next(
        entry for entry in entries if info["phys_group"] in entry["Attributes"]
    )
    assert entry["Conductivity"] == pytest.approx(5.0e7)


@pytest.mark.parametrize("conductor_model", ["surface_impedance", "solve_inside"])
def test_wirebond_conductivity_falls_back_to_builtin_material(
    tmp_path, conductor_model
):
    stack = _stack()
    del stack.materials["gold"]
    sim = DrivenSim()
    sim.set_output_dir(tmp_path)
    sim.set_geometry(_pads_component())
    sim.set_stack(stack)
    sim.set_airbox(margin_x=100, margin_y=100, z_above=200, z_below=0)
    sim.add_wirebond(
        "p1",
        "p2",
        height=80.0,
        profile="jedec4",
        conductor_model=conductor_model,
    )
    assert sim.validate_config().valid
    sim.mesh(refined_mesh_size=6, max_mesh_size=40)
    config = json.loads(sim.write_config(validate_mesh=False).read_text())

    if conductor_model == "surface_impedance":
        info = sim.mesh_groups["wirebond_surfaces"]["wirebond_0"]
        entries = config["Boundaries"]["Conductivity"]
    else:
        info = sim.mesh_groups["volumes"]["wirebond_wirebond_0"]
        entries = config["Domains"]["Materials"]
    entry = next(
        entry for entry in entries if info["phys_group"] in entry["Attributes"]
    )
    assert entry["Conductivity"] == pytest.approx(4.1e7)


def _at(z: float) -> dict:
    """Anchors of both ends at the height ``z``."""
    return {
        "start": WirebondAnchor(0.0, 0.0, z=z, gds_layer=(1, 0)),
        "end": WirebondAnchor(500.0, 0.0, z=z, gds_layer=(1, 0)),
    }


def _flat_wire(z: float) -> WirebondConfig:
    """A horizontal wire of 8 um from one pad to the other."""
    return _wirebond(
        profile="custom",
        waypoints=[(0.0, 0.0), (500.0, 0.0)],
        height=None,
        diameter=8.0,
        **_at(z),
    )


def _check_landings(config: WirebondConfig, stack: LayerStack | None = None, **kwargs):
    stack = stack or _stack()
    polygons = extract_geometry(_pads_component(), stack).polygons
    check_sheet_landings(resolve_wirebonds([config], stack), stack, polygons, **kwargs)


def _shared_edges_on_pads(mesh_path: Path) -> list[int]:
    """Mesh edges that the wire and the metal share, on the left and right pad."""
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Verbosity", 0)
        gmsh.open(str(mesh_path))
        edges: dict[str, set] = {"wire": set(), "metal": set()}
        for dim, tag in gmsh.model.getPhysicalGroups(2):
            name = gmsh.model.getPhysicalName(dim, tag)
            kind = "wire" if "wirebond" in name else "metal" if "m1" in name else None
            if kind is None:
                continue
            for entity in gmsh.model.getEntitiesForPhysicalGroup(dim, tag):
                _, _, nodes = gmsh.model.mesh.getElements(2, entity)
                for corner in np.concatenate(nodes).reshape(-1, 3):
                    for pair in ((0, 1), (1, 2), (2, 0)):
                        edges[kind].add(frozenset(int(corner[k]) for k in pair))
        middles = [
            np.mean([gmsh.model.mesh.getNode(node)[0][0] for node in edge])
            for edge in edges["wire"] & edges["metal"]
        ]
        return [sum(x < 250.0 for x in middles), sum(x >= 250.0 for x in middles)]
    finally:
        gmsh.finalize()


def _planar_mesh(tmp_path: Path, config: WirebondConfig) -> list[int]:
    result = _mesh(tmp_path, [config], planar_conductors=True)
    return _shared_edges_on_pads(Path(result.mesh_path))


def test_a_wire_above_the_sheet_of_a_planar_conductor_is_rejected(tmp_path):
    """The sheet is at the bottom of the layer and the wire lands on its top."""
    with pytest.raises(ValueError, match=r"start of the wire is 1 um above it"):
        _planar_mesh(tmp_path, _wirebond())


@pytest.mark.parametrize(
    "config",
    [
        pytest.param(_wirebond(**_at(0.0)), id="anchor-at-the-sheet"),
        pytest.param(_wirebond(embed_depth=1.0), id="embedded"),
        pytest.param(_flat_wire(1.0), id="flat-axis-above"),
        pytest.param(_flat_wire(-1.0), id="flat-axis-below"),
    ],
)
def test_a_wire_that_touches_the_sheet_is_connected_in_the_mesh(tmp_path, config):
    left, right = _planar_mesh(tmp_path, config)
    assert left > 0
    assert right > 0


@pytest.mark.parametrize(
    ("config", "message"),
    [
        (_flat_wire(-7.0), r"start of the wire is 2\.6\d* um below it"),
        (_flat_wire(6.0), r"start of the wire is 1\.6\d* um above it"),
        (
            _wirebond(start=_at(0.0)["start"]),
            "end of the wire is 1 um above it",
        ),
        (
            _wirebond(
                start=WirebondAnchor(-80.0, 0.0, z=0.0, gds_layer=(1, 0)),
                end=_at(0.0)["end"],
            ),
            "start of the wire crosses it outside the pad",
        ),
    ],
)
def test_a_wire_that_misses_the_sheet_is_rejected(config, message):
    with pytest.raises(ValueError, match=message):
        _check_landings(config, planar_conductors=True)


def test_a_wire_that_only_grazes_the_sheet_is_rejected():
    radius = resolve_wirebond(_flat_wire(0.0), _stack()).cross_section_radius
    with pytest.raises(ValueError, match="start of the wire only grazes it"):
        _check_landings(_flat_wire(radius), planar_conductors=True)
    _check_landings(_flat_wire(0.9 * radius), planar_conductors=True)


def test_a_layer_too_thin_for_a_volume_is_a_sheet_too():
    stack = _stack()
    stack.layers["m1"].zmax = 0.01
    stack.layers["m1"].thickness = 0.01
    with pytest.raises(ValueError, match=r"0\.01 um thick") as error:
        _check_landings(_wirebond(), stack)
    assert "planar_conductors" not in str(error.value)
    _check_landings(_wirebond(**_at(0.0)), stack)
    # the metal of 1 um is a volume, so the wire lands on its top
    _check_landings(_wirebond())


def test_electrostatic_cross_section_rejects_wirebonds(tmp_path):
    with pytest.raises(ValueError, match="not supported in 2D cross-section meshes"):
        generate_mesh(
            _pads_component(),
            _stack(),
            [],
            tmp_path,
            simulation_type="electrostatic",
            cross_section=CrossSectionPlaneConfig(axis="x", value=0),
            wirebonds=[_wirebond()],
            planar_conductors=True,
        )


def test_diagonal_conductivity_of_a_wire_is_rejected():
    materials = {
        "wire": {"conductivity": [1e7, 2e7, 3e7]},
        "equal": {"conductivity": [1e7, 1e7, 1e7]},
    }
    with pytest.raises(ValueError, match="diagonal conductivity"):
        lookup_conductivity("wire", materials=materials)
    assert lookup_conductivity("equal", materials=materials) == 1e7


@pytest.mark.parametrize(
    ("conductor_model", "simulation_type"),
    [("pec", "driven"), ("auto", "magnetostatic")],
)
def test_a_perfect_conductor_wire_takes_a_diagonal_conductivity(
    conductor_model, simulation_type
):
    stack = _stack()
    stack.materials["gold"]["conductivity"] = [1e7, 2e7, 3e7]
    config = _wirebond(conductor_model=conductor_model)
    wire = resolve_wirebond(config, stack, simulation_type=simulation_type)
    assert wire.conductor_model == "pec"
    with pytest.raises(ValueError, match="diagonal conductivity"):
        resolve_wirebond(_wirebond(conductor_model="solve_inside"), stack)
