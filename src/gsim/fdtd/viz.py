"""FDTD configuration for the shared interactive Gmsh viewer."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from math import isfinite
from pathlib import Path

import meshio

from gsim.common.viz.gmsh import (
    DEFAULT_COLOR_PALETTE,
    Axis,
    MeshViewer,
    ViewerMode,
    plot_mesh_interactive,
)
from gsim.fdtd.display import GroupStyle, normalize_group_styles
from gsim.fdtd.metadata import estimate_cell_counts


def validate_slice(axis: Axis, position_um: float | None) -> None:
    """Reject invalid slice coordinates before resolving or meshing geometry.

    Args:
        axis: Slice normal axis.
        position_um: Slice position in micrometers, or ``None`` for the default.

    Raises:
        ValueError: If the axis is unknown or the position is not finite.
    """
    if axis not in {"x", "y", "z"}:
        raise ValueError(f"axis must be 'x', 'y', or 'z', got {axis!r}")
    if position_um is not None and not isfinite(position_um):
        raise ValueError("position_um must be finite when provided")


def plot_mesh(
    mesh_path: str | Path,
    *,
    mode: ViewerMode = "surface",
    axis: Axis = "z",
    position_um: float | None = None,
    show_groups: Sequence[str] | None = None,
    hide_groups: Sequence[str] = (),
    group_styles: Mapping[str, GroupStyle] | None = None,
    color_palette: Sequence[str] = DEFAULT_COLOR_PALETTE,
    group_opacity: float | None = None,
    port_color: str | None = "#f4f7fb",
    largest_group_color: str | None = "#b8b2b0",
    zoom_to_cursor: bool = True,
    cell_size_nm: float | None = None,
    pml_cells: int | None = None,
    grid_shape: Sequence[int] | None = None,
    footer_title: str = "Simulation estimate",
    cell_count_label: str = "Yee cells",
    height: int = 600,
) -> MeshViewer:
    """Build an interactive GDSFactory FDTD viewer for a Gmsh mesh.

    The mesh is embedded in the returned HTML, so the source ``.msh`` file is
    no longer needed once this function returns. Three.js is loaded from the
    same public CDN used by the original GDSFactory FDTD viewer. Every
    physical group is drawn, including mesh helpers and material interfaces.
    Names in ``show_groups`` and ``hide_groups`` must match exactly.

    Args:
        mesh_path: ASCII Gmsh ``.msh`` file to embed. Coordinates are in
            nanometers.
        mode: Surface, mesh-edge, slice, or mesh-edge slice view.
        axis: Slice normal axis.
        position_um: Initial slice position in micrometers.
        show_groups: Physical groups to show initially, or all when omitted.
        hide_groups: Physical groups to hide initially. This wins over
            ``show_groups`` and ``group_styles``.
        group_styles: Optional color, initial visibility and surface opacity
            by physical-group name. Explicit show/hide selections override
            visibility.
        color_palette: Ordered colors assigned cyclically to groups without a
            style color.
        group_opacity: Uniform opacity from 0 to 1 for groups without a style
            opacity. When omitted, only the largest material is translucent.
        port_color: Optional color shared by port groups.
        largest_group_color: Optional color for the largest material group.
        zoom_to_cursor: Zoom toward the pointer instead of the view center.
        cell_size_nm: Yee cell size. It sets the grid estimate from the mesh
            bounds when ``grid_shape`` is omitted.
        pml_cells: PML cells added to each side of the estimated grid.
        grid_shape: Grid dimensions from metadata, when available.
        footer_title: Heading for the statistics footer.
        cell_count_label: Label for the estimated cell count.
        height: Notebook iframe height in pixels.

    Returns:
        The embeddable viewer document.

    Raises:
        FileNotFoundError: If ``mesh_path`` is not a file.
        ValueError: If an option is out of range or has the wrong form.
    """
    path = Path(mesh_path)
    if not path.is_file():
        raise FileNotFoundError(f"Gmsh mesh not found: {path}")
    if path.suffix.casefold() != ".msh":
        raise ValueError(f"Expected a .msh file, got {path.name!r}")
    validate_slice(axis, position_um)
    if cell_size_nm is not None and (not isfinite(cell_size_nm) or cell_size_nm <= 0):
        raise ValueError("cell_size_nm must be positive and finite when provided")
    if pml_cells is not None and pml_cells < 0:
        raise ValueError("pml_cells must be nonnegative when provided")
    if height <= 0:
        raise ValueError("height must be positive")
    if grid_shape is None and cell_size_nm is not None:
        mesh = meshio.read(path)
        grid_shape = estimate_cell_counts(
            mesh.points.min(axis=0).tolist(),
            mesh.points.max(axis=0).tolist(),
            cell_size_nm,
            pml_cells or 0,
        )["total_cells_xyz"]

    return plot_mesh_interactive(
        path,
        mode=mode,
        axis=axis,
        position_um=position_um,
        show_groups=show_groups,
        hide_groups=hide_groups,
        color_palette=color_palette,
        group_opacity=group_opacity,
        port_color=port_color,
        largest_group_color=largest_group_color,
        zoom_to_cursor=zoom_to_cursor,
        mesh_unit_um=1e-3,
        title="GDSFactory FDTD",
        footer_title=footer_title,
        cell_count_label=cell_count_label,
        footer_tooltip=(
            "Yee-grid dimensions include aligned interiors, PML, and solver "
            "guard cells."
        ),
        port_group_prefixes=("port_",),
        cell_size_nm=cell_size_nm,
        pml_cells=pml_cells,
        grid_shape=grid_shape,
        group_styles=normalize_group_styles(group_styles or {}),
        group_match="exact",
        filter_internal_groups=False,
        merge_surface_variants=False,
        show_element_count=False,
        height=height,
    )


__all__ = ["Axis", "MeshViewer", "ViewerMode", "plot_mesh", "validate_slice"]
