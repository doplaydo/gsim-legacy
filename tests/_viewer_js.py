"""Run the group-selection rules of the shared mesh viewer under Node."""

from __future__ import annotations

import json
import re
import shutil
import subprocess
from importlib.resources import files
from typing import Any

import pytest

requires_node = pytest.mark.skipif(
    shutil.which("node") is None, reason="Node runs the viewer JavaScript"
)

_SCRIPT = """
const options = INPUT_OPTIONS;
const names = INPUT_NAMES;
const mesh = { names: new Map(Object.entries(names)) };
RULES_CODE
const result = {};
for (const group of Object.keys(names)) {
  result[group] = {
    include: shouldInclude(mesh, group),
    show: shouldShow(mesh, group),
    label: displayGroupName(mesh, group),
  };
}
console.log(JSON.stringify(result));
"""


_PARSE_SCRIPT = """
const options = INPUT_OPTIONS;
const meshUnitUm = options.meshUnitUm;
const meshText = INPUT_MESH;
PARSER_CODE
const mesh = parseGmsh(meshText);
console.log(JSON.stringify([...mesh.nodes.values()]));
"""


def _run_node(script: str) -> Any:
    """Run a script under Node and return its JSON output."""
    node_path = shutil.which("node")
    assert node_path is not None
    result = subprocess.run(  # noqa: S603 -- Fixed runtime and repository-owned JS.
        [node_path, "-"],
        input=script,
        check=True,
        capture_output=True,
        text=True,
        timeout=20,
    )
    return json.loads(result.stdout)


def _template() -> str:
    """Return the shared viewer template."""
    asset = files("gsim.common.viz").joinpath("assets/mesh-viewer.html")
    return asset.read_text("utf8")


def _options_literal(html: str) -> str:
    """Return the JSON options object embedded in a viewer document."""
    options_match = re.search(r"const options = (.*);", html)
    assert options_match is not None
    return options_match.group(1)


def node_positions(html: str, mesh_text: str) -> list[list[float]]:
    """Return the node coordinates the viewer scene uses, in micrometers.

    Args:
        html: Viewer document built by ``plot_mesh_interactive``.
        mesh_text: The Gmsh file text embedded in that document.

    Returns:
        One ``[x, y, z]`` list per mesh node.
    """
    template = _template()
    parser = template[
        template.index("function faceKey(") : template.index("function addFace(")
    ]
    script = (
        _PARSE_SCRIPT.replace("INPUT_OPTIONS", _options_literal(html))
        .replace("INPUT_MESH", json.dumps(mesh_text))
        .replace("PARSER_CODE", parser)
    )
    return _run_node(script)


def surface_groups(html: str, mesh_text: str) -> list[str]:
    """Return the tags of the groups that the 3D view draws for a mesh.

    Args:
        html: Viewer document built by ``plot_mesh_interactive``.
        mesh_text: The Gmsh file text embedded in that document.

    Returns:
        The group tags, such as ``"3_1"``, in no particular order.
    """
    template = _template()
    helpers = re.findall(
        r"^      function .*?^      }", template, re.MULTILINE | re.DOTALL
    )
    script = "\n".join(
        [
            f"const options = {_options_literal(html)};",
            "const meshUnitUm = options.meshUnitUm;",
            *helpers,
            f"const mesh = parseGmsh({json.dumps(mesh_text)});",
            "console.log(JSON.stringify([...surfaceGroups(mesh).keys()]));",
        ]
    )
    return _run_node(script)


def group_rules(html: str, names: dict[str, str]) -> dict[str, dict[str, object]]:
    """Return what the viewer draws and shows initially for each group.

    Args:
        html: Viewer document built by ``plot_mesh_interactive``.
        names: Physical-group names keyed by ``"<dimension>_<tag>"``.

    Returns:
        For each key, whether the group is drawn (``include``), initially
        visible (``show``) and its control label (``label``).
    """
    template = _template()
    rules = template[
        template.index("function groupName(") : template.index(
            "function tetrahedronVolume("
        )
    ]
    script = (
        _SCRIPT.replace("INPUT_OPTIONS", _options_literal(html))
        .replace("INPUT_NAMES", json.dumps(names))
        .replace("RULES_CODE", rules)
    )
    return _run_node(script)
