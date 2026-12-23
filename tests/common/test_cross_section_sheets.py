"""Plane sections of zero-thickness conductors, as an electrostatic section uses them.

The native 2D electrostatic mesh takes its conductor sheets from
``extract_yz_rectangles`` and ``extract_xz_rectangles``. A sheet comes back as a
rectangle with ``zmin == zmax``, one per separate interval of the cut, and the
net of each interval is found later from the layout. These tests keep that
contract of the common module.
"""

from __future__ import annotations

import gdsfactory as gf
import pytest

from gsim.common.cross_section import (
    extract_plane_section,
    extract_xz_rectangles,
    extract_yz_rectangles,
)
from gsim.common.stack import Layer, LayerStack


def _stack(zmin: float = 0.0, zmax: float = 0.0) -> LayerStack:
    """A stack with one conductor layer; zero thick by default."""
    layer = Layer(
        name="metal",
        gds_layer=(1, 0),
        zmin=zmin,
        zmax=zmax,
        thickness=zmax - zmin,
        material="aluminum",
        layer_type="conductor",
    )
    return LayerStack(
        pdk_name="test",
        units="um",
        layers={"metal": layer},
        materials={},
        dielectrics=[],
        simulation={},
    )


def _c_shape() -> gf.Component:
    """Two prongs on (1, 0) that a bar on the left joins into one conductor."""
    component = gf.Component()
    for points in (
        [(0, -5), (4, -5), (4, -3), (0, -3)],  # prong 1
        [(0, -2), (4, -2), (4, 0), (0, 0)],  # prong 2
        [(0, -5), (1, -5), (1, 0), (0, 0)],  # bar
    ):
        component.add_polygon(points, layer=(1, 0))
    return component


def test_a_zero_thickness_conductor_gives_sheets_with_equal_heights() -> None:
    rects = extract_yz_rectangles(_c_shape(), _stack(), 2.0)
    assert [(r.y0, r.y1) for r in rects] == [(-5.0, -3.0), (-2.0, 0.0)]
    assert {r.layer_name for r in rects} == {"metal"}
    assert all(r.zmin == r.zmax == 0.0 for r in rects)


def test_a_cut_through_the_bar_gives_one_piece() -> None:
    rects = extract_yz_rectangles(_c_shape(), _stack(), 0.5)
    assert [(r.y0, r.y1) for r in rects] == [(-5.0, 0.0)]


def test_the_y_cut_gives_the_same_pieces_along_x() -> None:
    component = gf.Component()
    reference = component.add_ref(_c_shape())
    reference.drotate(90)
    rects = extract_xz_rectangles(component, _stack(), 2.0)
    assert len(rects) == 2
    spans = sorted((r.x0, r.x1) for r in rects)
    assert [edge for span in spans for edge in span] == pytest.approx([0, 2, 3, 5])
    assert all(r.zmin == r.zmax == 0.0 for r in rects)


def test_a_thick_conductor_keeps_its_heights() -> None:
    rects = extract_yz_rectangles(_c_shape(), _stack(1.0, 1.7), 2.0)
    assert {(r.zmin, r.zmax) for r in rects} == {(1.0, 1.7)}


def test_the_plane_dispatch_matches_the_axis_functions() -> None:
    component, stack = _c_shape(), _stack()
    assert extract_plane_section(
        component, stack, axis="x", value=2.0
    ) == extract_yz_rectangles(component, stack, 2.0)
    assert extract_plane_section(
        component, stack, axis="y", value=-4.0
    ) == extract_xz_rectangles(component, stack, -4.0)
