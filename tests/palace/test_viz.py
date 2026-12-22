"""Tests for Palace's shared interactive Gmsh viewer integration."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest

from gsim.common.viz import MeshViewer
from gsim.palace import DrivenSim
from tests._viewer_js import (
    group_rules,
    node_positions,
    requires_node,
    surface_groups,
)

_TETRAHEDRON_MESH = """$MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
2
2 2 "P1"
3 3 "dielectric"
$EndPhysicalNames
$Nodes
4
1 0 0 0
2 10 0 0
3 0 10 0
4 0 0 10
$EndNodes
$Elements
2
1 2 2 2 1 1 2 3
2 4 2 3 1 1 2 3 4
$EndElements
"""


def test_plot_3d_uses_palace_units_and_footer(tmp_path: Path) -> None:
    simulation = DrivenSim()
    simulation.set_output_dir(tmp_path)
    (tmp_path / "palace.msh").write_text(_TETRAHEDRON_MESH, encoding="utf8")

    viewer = simulation.plot_3d(
        show_mesh=True,
        footer_title="Element statistics",
        cell_count_label="Palace cells",
        height=420,
    )

    assert isinstance(viewer, MeshViewer)
    assert '"mode":"mesh"' in viewer.html
    assert '"meshUnitUm":1.0' in viewer.html
    assert '"title":"GDSFactory Palace"' in viewer.html
    assert '"footerTitle":"Element statistics"' in viewer.html
    assert '"cellCountLabel":"Palace cells"' in viewer.html
    assert '"portGroupPrefixes":["P"]' in viewer.html
    assert '"includeInternalGroups":false' in viewer.html
    assert '"colorPalette":["#ff9d9d","#c0c0c0","#0ff","#00f"' in viewer.html
    assert '"groupOpacity":0.65' in viewer.html
    assert '"portColor":"#f4f7fb"' in viewer.html
    assert '"largestGroupColor":null' in viewer.html
    assert 'height="420"' in viewer._repr_html_()

    internal_viewer = simulation.plot_3d(include_internal_groups=True)
    assert '"includeInternalGroups":true' in internal_viewer.html

    custom_viewer = simulation.plot_3d(
        color_palette=("#123456", "gold"), group_opacity=0.3
    )
    assert '"colorPalette":["#123456","gold"]' in custom_viewer.html
    assert '"groupOpacity":0.3' in custom_viewer.html


_GROUPS = {
    "3_1": "metal1",
    "3_2": "dielectric",
    "2_3": "P1",
    "2_4": "metal1__dielectric",
    "2_5": "air__None",
    "2_6": "refinement_near_port",
    "2_7": "cpw_xy",
    "2_8": "cpw_z",
}


def _simulation(tmp_path: Path) -> DrivenSim:
    simulation = DrivenSim()
    simulation.set_output_dir(tmp_path)
    (tmp_path / "palace.msh").write_text(_TETRAHEDRON_MESH, encoding="utf8")
    return simulation


def test_plot_3d_reads_the_mesh_named_by_the_last_mesh_result(
    tmp_path: Path,
) -> None:
    simulation = _simulation(tmp_path)
    (tmp_path / "palace.msh").rename(tmp_path / "chip.msh")
    mesh_result: Any = SimpleNamespace(model_name="chip")
    simulation._last_mesh_result = mesh_result

    assert '"title":"GDSFactory Palace"' in simulation.plot_3d().html


def test_plot_3d_embeds_substring_matching_like_plot_mesh(tmp_path: Path) -> None:
    simulation = _simulation(tmp_path)

    html = simulation.plot_3d(show_groups=["metal", "P"], hide_groups=["cpw"]).html

    assert '"groupMatch":"substring"' in html
    assert '"showGroups":["metal","P"]' in html
    assert '"hideGroups":["cpw"]' in html
    assert '"showGroups":null' in simulation.plot_3d().html
    # An empty list shows every group, as in plot_mesh.
    assert '"showGroups":null' in simulation.plot_3d(show_groups=[]).html


@requires_node
def test_plot_3d_selects_groups_by_substring(tmp_path: Path) -> None:
    simulation = _simulation(tmp_path)

    default = group_rules(simulation.plot_3d().html, _GROUPS)
    by_text = group_rules(
        simulation.plot_3d(
            show_groups=["metal", "P"], include_internal_groups=True
        ).html,
        _GROUPS,
    )
    hidden = group_rules(simulation.plot_3d(hide_groups=["cpw"]).html, _GROUPS)

    # Internal groups are left out and the outer boundary starts hidden.
    assert {g for g, rule in default.items() if not rule["include"]} == {
        "2_4",
        "2_6",
    }
    assert {g for g, rule in default.items() if not rule["show"]} == {"2_5"}
    assert {g for g, rule in by_text.items() if rule["show"]} == {
        "3_1",
        "2_3",
        "2_4",
    }
    assert {g for g, rule in hidden.items() if not rule["show"]} == {
        "2_5",
        "2_7",
        "2_8",
    }
    # Surface variants share one control label.
    assert default["2_7"]["label"] == default["2_8"]["label"] == "cpw"


@requires_node
def test_plot_3d_places_the_mesh_in_micrometers(tmp_path: Path) -> None:
    viewer = _simulation(tmp_path).plot_3d()

    positions = node_positions(viewer.html, _TETRAHEDRON_MESH)

    assert positions == [[0, 0, 0], [10, 0, 0], [0, 10, 0], [0, 0, 10]]


def test_plot_3d_requires_generated_mesh(tmp_path: Path) -> None:
    simulation = DrivenSim()
    simulation.set_output_dir(tmp_path)

    with pytest.raises(ValueError, match=r"Call mesh\(\) first"):
        simulation.plot_3d()


@requires_node
def test_plot_3d_draws_a_material_covered_by_the_outer_boundary(tmp_path: Path) -> None:
    """The boundary group starts hidden, so the material keeps its own faces."""
    mesh = _TETRAHEDRON_MESH.replace('2 2 "P1"', '2 2 "dielectric__None"').replace(
        """2
1 2 2 2 1 1 2 3
2 4 2 3 1 1 2 3 4
""",
        """5
1 2 2 2 1 1 2 3
2 2 2 2 1 1 2 4
3 2 2 2 1 1 3 4
4 2 2 2 1 2 3 4
5 4 2 3 1 1 2 3 4
""",
    )
    simulation = DrivenSim()
    simulation.set_output_dir(tmp_path)
    (tmp_path / "palace.msh").write_text(mesh, encoding="utf8")

    html = simulation.plot_3d().html

    assert "3_3" in surface_groups(html, mesh)
    rules = group_rules(html, {"2_2": "dielectric__None", "3_3": "dielectric"})
    assert rules["2_2"]["show"] is False
    assert rules["3_3"]["show"] is True
