"""A 2D electrostatic section against nets, unassigned conductors and main features.

No solver runs here. A closed form for the capacitance needs Palace, so these
tests check what gsim hands to it: the groups of the mesh file, the attributes of
``config.json``, the domain of the section, and how the section meets the
superconducting layers, the static solver diagnostics and the resource estimate.
"""

from __future__ import annotations

import json
import math
from collections import Counter
from pathlib import Path

import gdsfactory as gf
import numpy as np
import pytest
from gdsfactory.technology import LayerLevel, LogicalLayer

from gsim.palace import ElectrostaticSim, MeshGrading
from gsim.palace._superconductor import SuperconductorConfig
from gsim.palace.base import _cell_count, _estimate_dofs, _recommend_parallel
from gsim.palace.results import load_static_solver_metrics
from tests._electrode_layouts import physical_names
from tests.palace.test_electrostatic_sections import sheet_sim

MESH = {"planar_conductors": True, "refined_mesh_size": 0.5, "max_mesh_size": 5}

# A line element of the mesh file: length, sorted node pair, geometric entity.
Piece = tuple[float, tuple[int, int], int]


def _rotate(sim: ElectrostaticSim) -> None:
    """Turn the layout by 90 degrees, so that ``y=2`` cuts the metal ``x=2`` did."""
    rotated = gf.Component()
    reference = rotated.add_ref(sim.component)
    reference.drotate(90)
    rotated.add_ports(reference.ports)
    sim.set_geometry(rotated)


def _c_shaped_electrode(sim: ElectrostaticSim) -> None:
    """Join a second prong to the lower electrode, so that ``x=2`` cuts it twice.

    The prongs span y in [-5, -3] and [-2, 0]; a bar at x in [0, 1] joins them
    outside the cut, so the two pieces of the section are one net.
    """
    component = sim.component
    assert component is not None
    component.add_polygon([(0, -2), (4, -2), (4, 0), (0, 0)], layer=(1, 0))
    component.add_polygon([(0, -5), (1, -5), (1, 0), (0, 0)], layer=(1, 0))


def _meshed(sim: ElectrostaticSim, axis: str = "x", **section) -> tuple[Path, dict]:
    """Mesh a section of ``sim`` and return its ``.msh`` and its ``config.json``."""
    if axis == "y":
        _rotate(sim)
    sim.set_cross_section(f"{axis}=2", **section)
    result = sim.mesh(**MESH, verbose=False)
    config = json.loads(sim.write_config().read_text())
    return Path(result.mesh_path), config


def _line_elements(msh_path: Path) -> dict[str, list[Piece]]:
    """Line elements per physical group: ``(length, node pair, entity tag)``.

    Reads the text mesh (format 2.2) as Palace gets it. The mesh coordinates are
    the section's own: x along the cut, y the height.
    """
    names = physical_names(msh_path, dim=1)
    nodes = _node_xy(msh_path)
    lines = Path(msh_path).read_text().splitlines()
    start = lines.index("$Elements")
    count = int(lines[start + 1])
    found: dict[str, list[Piece]] = {}
    for line in lines[start + 2 : start + 2 + count]:
        fields = [int(value) for value in line.split()]
        _, kind, n_tags = fields[:3]
        if kind != 1:
            continue
        group, entity = fields[3], fields[4]
        a, b = fields[3 + n_tags :]
        length = math.dist(nodes[a], nodes[b])
        found.setdefault(names[group], []).append(
            (length, (min(a, b), max(a, b)), entity)
        )
    return found


def _node_xy(msh_path: Path) -> dict[int, tuple[float, float]]:
    """The section coordinates of the nodes of a text mesh, by node tag."""
    lines = Path(msh_path).read_text().splitlines()
    start = lines.index("$Nodes")
    count = int(lines[start + 1])
    return {
        int(line.split()[0]): (float(line.split()[1]), float(line.split()[2]))
        for line in lines[start + 2 : start + 2 + count]
    }


def _triangle_count(msh_path: Path) -> int:
    """The number of triangles in a text mesh."""
    lines = Path(msh_path).read_text().splitlines()
    start = lines.index("$Elements")
    count = int(lines[start + 1])
    return sum(
        1 for line in lines[start + 2 : start + 2 + count] if line.split()[1] == "2"
    )


def _group_length(elements: list[Piece]) -> float:
    """The total length of the line elements of one group."""
    return sum(length for length, _, _ in elements)


def _tag_names(msh_path: Path) -> dict[int, str]:
    """The names of the line groups of a text mesh, by physical tag."""
    return physical_names(msh_path, dim=1)


def _attributes(config: dict) -> list[list[int]]:
    """The attribute lists of the terminals, then of the ground when there is one."""
    boundaries = config["Boundaries"]
    groups = [entry["Attributes"] for entry in boundaries["Terminal"]]
    if "Ground" in boundaries:
        groups.append(boundaries["Ground"]["Attributes"])
    return groups


# ----- 2. one net, several pieces in the cut -------------------------------------


@pytest.mark.parametrize("axis", ["x", "y"])
def test_a_net_cut_into_two_pieces_stays_one_terminal(
    tmp_path: Path, axis: str
) -> None:
    sim = sheet_sim(tmp_path)
    _c_shaped_electrode(sim)
    assert len(sim.nets()) == 3  # the C, the upper electrode and the frame
    resolved = {terminal.name: terminal for terminal in sim.resolve_terminals()}
    assert [len(resolved[name].nets) for name in ("T1", "T2")] == [1, 1]

    msh, config = _meshed(sim, axis)
    terminals = config["Boundaries"]["Terminal"]
    assert [len(entry["Attributes"]) for entry in terminals] == [1, 1]

    names = _tag_names(msh)
    elements = _line_elements(msh)
    first = names[terminals[0]["Attributes"][0]]
    pieces = {entity for _, _, entity in elements[first]}
    assert len(pieces) >= 2  # two curves in one physical group
    assert _group_length(elements[first]) == pytest.approx(4.0)

    # The gap between the prongs is empty: the section shows the pieces apart.
    gap = (-3.0, -2.0) if axis == "x" else (2.0, 3.0)
    xy = _node_xy(msh)
    inside = [
        node
        for _, pair, _ in elements[first]
        for node in pair
        if gap[0] + 1e-6 < xy[node][0] < gap[1] - 1e-6
    ]
    assert inside == []
    covered = sorted(
        {round(xy[node][0], 6) for _, pair, _ in elements[first] for node in pair}
    )
    low, high = (-5.0, 0.0) if axis == "x" else (0.0, 5.0)
    assert covered[0] == pytest.approx(low)
    assert covered[-1] == pytest.approx(high)

    second = names[terminals[1]["Attributes"][0]]
    assert _group_length(elements[second]) == pytest.approx(2.0)


def test_the_other_electrode_is_not_pulled_into_the_net(tmp_path: Path) -> None:
    sim = sheet_sim(tmp_path)
    _c_shaped_electrode(sim)
    nets = sim.nets()
    owner = {name: k for k, net in enumerate(nets) for name in net.ports}
    assert owner["lower"] != owner["upper"]


# ----- 3. unassigned conductors --------------------------------------------------


def test_an_unassigned_conductor_is_grounded_by_default(tmp_path: Path) -> None:
    sim = sheet_sim(tmp_path)
    assert sim.unassigned_conductors == "ground"
    assert [t.name for t in sim.resolve_terminals()] == ["T1", "T2"]
    msh, config = _meshed(sim)
    names = _tag_names(msh)
    ground = config["Boundaries"]["Ground"]["Attributes"]
    assert [names[tag] for tag in ground] == ["metal@net3"]
    assert _group_length(_line_elements(msh)["metal@net3"]) == pytest.approx(34.0)
    assert len(config["Boundaries"]["Terminal"]) == 2


def _write_run(path: Path, maxwell: np.ndarray) -> Path:
    """A result folder of an invented Maxwell matrix, to test the plumbing only."""
    path.mkdir(parents=True, exist_ok=True)
    n = len(maxwell)
    mutual = -(maxwell - np.diag(np.diag(maxwell))) + np.diag(maxwell.sum(axis=1))
    for name, matrix, label in (
        ("terminal-C.csv", maxwell, "C"),
        ("terminal-Cm.csv", mutual, "C_m"),
    ):
        header = ",".join(["i"] + [f"{label}[i][{j + 1}] (F)" for j in range(n)])
        rows = [
            ",".join([f"{i + 1}"] + [f"{v:+.12e}" for v in row])
            for i, row in enumerate(matrix)
        ]
        (path / name).write_text("\n".join([header, *rows]) + "\n", encoding="utf-8")
    return path


@pytest.mark.parametrize("axis", ["x", "y"])
def test_a_floating_unassigned_conductor_is_an_extra_terminal(
    tmp_path: Path, axis: str
) -> None:
    sim = sheet_sim(tmp_path)
    sim.set_unassigned_conductors("floating")
    names = [t.name for t in sim.resolve_terminals()]
    assert names == ["T1", "T2", "net3"]

    msh, config = _meshed(sim, axis)
    boundaries = config["Boundaries"]
    assert [entry["Index"] for entry in boundaries["Terminal"]] == [1, 2, 3]
    assert "Ground" not in boundaries
    tag_names = _tag_names(msh)
    last = boundaries["Terminal"][2]["Attributes"]
    assert [tag_names[tag] for tag in last] == ["metal@net3"]
    assert sim._terminal_labels() == (["T1", "T2", "net3"], ["net3"])
    saved = json.loads((tmp_path / "terminals.json").read_text(encoding="utf-8"))
    assert [(entry["name"], entry["floating"]) for entry in saved] == [
        ("T1", False),
        ("T2", False),
        ("net3", True),
    ]

    # An invented matrix: the floating frame is eliminated, T1 and T2 stay.
    maxwell = np.array([[3.0, -1.0, -1.0], [-1.0, 3.0, -1.0], [-1.0, -1.0, 4.0]])
    cap = sim.load_capacitance(_write_run(tmp_path / "run", maxwell * 1e-15))
    assert cap.terminals == ("T1", "T2")
    # Schur complement: -C12 becomes -1 - (-1)(-1) / 4, so the coupling is 1.25.
    assert cap.between("T1", "T2") == pytest.approx(1.25e-15)


def test_the_unassigned_mode_can_change_after_meshing(tmp_path: Path) -> None:
    """The mesh has one group per net, so the mode only changes the config."""
    sim = sheet_sim(tmp_path)
    _, config = _meshed(sim)
    assert "Ground" in config["Boundaries"]
    sim.set_unassigned_conductors("floating")
    config = json.loads(sim.write_config().read_text())
    assert len(config["Boundaries"]["Terminal"]) == 3
    assert "Ground" not in config["Boundaries"]


# ----- 4. config and mesh --------------------------------------------------------


def test_the_section_config_and_mesh_agree(tmp_path: Path) -> None:
    sim = sheet_sim(tmp_path)
    window, window_z = (-12.0, 12.0), (-6.0, 9.0)
    msh, config = _meshed(sim, window=window, window_z=window_z)

    # Each terminal and the ground have their attributes once.
    groups = _attributes(config)
    flat = [tag for group in groups for tag in group]
    assert len(flat) == len(set(flat))
    assert all(len(group) == len(set(group)) for group in groups)
    names = _tag_names(msh)
    assert [[names[tag] for tag in group] for group in groups] == [
        ["metal@lower"],
        ["metal@upper"],
        ["metal@net3"],
    ]

    # The outer wall carries no boundary condition of its own here.
    wall = [tag for tag, name in names.items() if name == "absorbing"]
    assert set(wall).isdisjoint(flat)
    assert "Absorbing" not in config["Boundaries"]

    # No boundary element is in two groups.
    elements = _line_elements(msh)
    pairs = Counter(pair for group in elements.values() for _, pair, _ in group)
    assert max(pairs.values()) == 1

    # The sheets are clipped to the window: the frame shows 4 um at each end.
    assert _group_length(elements["metal@net3"]) == pytest.approx(8.0)
    xy = _node_xy(msh)
    for name in ("metal@lower", "metal@upper", "metal@net3"):
        for _, pair, _ in elements[name]:
            for node in pair:
                h, z = xy[node]
                assert window[0] - 1e-9 <= h <= window[1] + 1e-9
                assert z == pytest.approx(0.0)

    # The domain is the window asked for.
    bbox = sim._last_mesh_result.mesh_stats["bbox"]
    assert [bbox[key] for key in ("xmin", "xmax", "ymin", "ymax")] == pytest.approx(
        [*window, *window_z]
    )
    assert config["Model"]["L0"] == pytest.approx(1e-6)
    assert config["Model"]["Lc"] == 1


def test_a_per_side_airbox_margin_sets_the_section_domain(tmp_path: Path) -> None:
    sim = sheet_sim(tmp_path)
    sim.set_airbox(margin_x=0, margin_y=(3, 5), z_above=7, z_below=0)
    sim.set_cross_section("x=2")
    result = sim.mesh(**MESH, verbose=False)
    bbox = result.mesh_stats["bbox"]
    # The frame spans y in [-25, 25]; silicon reaches down to z = -25.
    assert [bbox[key] for key in ("xmin", "xmax", "ymin", "ymax")] == pytest.approx(
        [-28.0, 30.0, -25.0, 7.0]
    )


def test_a_sheet_on_the_window_wall_is_refused_not_written_twice(
    tmp_path: Path,
) -> None:
    sim = sheet_sim(tmp_path)
    sim.set_cross_section("x=2", window_z=(0.0, 10.0))
    with pytest.raises(ValueError, match="more than one physical group"):
        sim.mesh(**MESH, verbose=False)


def test_the_documented_calls_make_a_config(tmp_path: Path) -> None:
    sim = sheet_sim(tmp_path)
    sim.set_cross_section("x=2")
    sim.mesh(planar_conductors=True, refined_mesh_size=0.4, max_mesh_size=20.0)
    config = json.loads(sim.write_config().read_text())
    assert config["Problem"]["Type"] == "Electrostatic"
    assert config["Model"]["L0"] == pytest.approx(1e-6)
    assert config["Model"]["Lc"] == 1


# ----- main features on a section ------------------------------------------------


def test_set_superconductor_is_refused_on_a_section(tmp_path: Path) -> None:
    sim = sheet_sim(tmp_path)
    sim.set_cross_section("x=2")
    with pytest.raises(ValueError, match="do not apply to electrostatic"):
        sim.set_superconductor("metal", london_depth=0.1)
    assert sim.superconductors == {}


def test_a_superconductor_set_by_hand_is_refused_in_the_config(
    tmp_path: Path,
) -> None:
    sim = sheet_sim(tmp_path)
    sim.set_cross_section("x=2")
    sim.mesh(**MESH, verbose=False)
    sim.superconductors["metal"] = SuperconductorConfig(london_depth=0.1)
    with pytest.raises(ValueError, match="Superconducting layers"):
        sim.write_config()


def test_the_section_config_has_the_residual_output_the_metrics_need(
    tmp_path: Path,
) -> None:
    sim = sheet_sim(tmp_path)
    sim.solver.linear.initial_guess = False
    _, config = _meshed(sim)
    assert config["Problem"]["Verbose"] >= 2
    log = (
        "It 1/2: Index = 1, V = 1.0e+00 V\n"
        "  0 KSP residual norm ||r||_B = 3e2\n"
        "  7 KSP residual norm ||r||_B = 1.5e-7\n"
        "CG solver converged in 7 iterations\n"
        "Updating solution error estimates\n"
        "  0 KSP residual norm ||r||_B = 1.0e+00\n"
        "  3 KSP residual norm ||r||_B = 1.0e-04\n"
        "PCG solver converged in 3 iterations\n"
    )
    # An invented log in the format of a 3D run: no 2D run log is stored.
    metrics = load_static_solver_metrics(log)
    assert [item["index"] for item in metrics] == [1]
    assert metrics[0]["iterations"] == 7


def test_the_resource_estimate_of_a_section_is_unavailable_with_a_reason(
    tmp_path: Path,
) -> None:
    sim = sheet_sim(tmp_path)
    _meshed(sim)
    estimate = sim.estimate_resources()
    assert not estimate.available
    assert estimate.reason is not None
    assert "Electrostatic" in estimate.reason


def test_the_unknowns_of_a_section_are_counted_on_its_triangles(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture
) -> None:
    sim = sheet_sim(tmp_path)
    msh, _ = _meshed(sim)
    stats = sim._last_mesh_result.mesh_stats
    triangles = _triangle_count(msh)
    assert stats.get("tetrahedra") is None
    assert stats["elements"] > triangles  # lines and points are in the total
    assert _cell_count(stats) == triangles
    # order 2: 6 ND and 6 H1 unknowns per triangle
    assert _estimate_dofs(stats) == 12 * triangles

    sim.print_mesh_stats()
    printed = capsys.readouterr().out
    assert f"Est. total DOFs:                  ~{12 * triangles:,}" in printed

    monkeypatch.setattr("gsim.palace.base._count_physical_cpus", lambda: 8)
    assert _recommend_parallel(stats, "electrostatic", None, None) == (1, 8)


def test_the_cell_count_keeps_the_total_without_a_type_table() -> None:
    assert _cell_count({"elements": 50_000}) == 50_000
    assert _cell_count({"elements": 9, "tetrahedra": 5}) == 9
    by_type = {"Line 2": 4, "Triangle 6": 7, "Point": 1}
    assert _cell_count({"elements": 12, "elements_by_type": by_type}) == 7
    assert _cell_count({"elements": 5, "elements_by_type": {"Line 2": 5}}) == 5


def test_mesh_grading_is_refused_for_a_section(tmp_path: Path) -> None:
    sim = sheet_sim(tmp_path)
    sim.set_cross_section("x=2")
    with pytest.raises(ValueError, match="mesh_grading is not supported"):
        sim.mesh(**MESH, mesh_grading=MeshGrading(growth_per_um=0.25), verbose=False)


def test_a_refinement_box_splits_the_sheet_it_touches(tmp_path: Path) -> None:
    """The sheet inside the box gets its size, the other one keeps the default."""
    sim = sheet_sim(tmp_path)
    sim.set_cross_section("x=2")
    # The lower electrode spans y in [-5, -3] at z = 0
    result = sim.mesh(
        **MESH, refinement_boxes=[(-4.0, -2.0, -0.5, 0.5, 0.05)], verbose=False
    )
    config = json.loads(sim.write_config().read_text())
    msh_path = Path(result.mesh_path)
    names, elements = _tag_names(msh_path), _line_elements(msh_path)
    lower, upper = (
        max(length for length, _, _ in elements[names[entry["Attributes"][0]]])
        for entry in config["Boundaries"]["Terminal"]
    )
    assert lower == pytest.approx(0.05)
    assert upper == pytest.approx(0.5)


def test_a_section_sheet_of_a_boolean_layer_is_the_evaluated_one(
    tmp_path: Path,
) -> None:
    """Metal minus a mask gives two sheets with the masked part left out."""
    sim = sheet_sim(tmp_path)
    component = sim.component
    assert component is not None
    mask = (2, 0)
    # Takes y in [-4.5, -3.5] out of the lower electrode, at the cut only
    component.add_polygon([(1, -4.5), (3, -4.5), (3, -3.5), (1, -3.5)], layer=mask)
    metal = LogicalLayer(layer=(1, 0)) - LogicalLayer(layer=mask)
    level = LayerLevel(
        layer=metal,
        derived_layer=LogicalLayer(layer=(10, 0)),
        thickness=0,
        zmin=0,
        material="aluminum",
    )
    assert sim.stack is not None
    sim.stack.layers["metal"].set_derived_source(level)

    msh_path, config = _meshed(sim)

    nodes = _node_xy(msh_path)
    first = config["Boundaries"]["Terminal"][0]["Attributes"][0]
    pieces = _line_elements(msh_path)[_tag_names(msh_path)[first]]
    assert _group_length(pieces) == pytest.approx(1.0)
    assert not any(
        -4.5 + 1e-6 < nodes[tag][0] < -3.5 - 1e-6
        for _, pair, _ in pieces
        for tag in pair
    )


def test_a_section_cannot_share_its_mesh(tmp_path: Path) -> None:
    sim = sheet_sim(tmp_path / "a")
    other = sheet_sim(tmp_path / "b")
    other.set_cross_section("x=2")
    with pytest.raises(ValueError, match="cannot reuse a mesh"):
        sim.reuse_mesh(other)
