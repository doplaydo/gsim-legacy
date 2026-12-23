"""Non-mesh 3D preview and export for Palace wirebonds.

The preview surface comes from the wirebond centerline and cross-section
definitions, not from the Gmsh FEM mesh.  It is meant for inspecting loop
shape, landing, and arrangement before meshing, and for export to glTF or
STL viewers such as the GDSFactory+ 3D viewer's external-file workflows.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

import numpy as np

from gsim.common.stack import LayerStack
from gsim.palace.mesh.wirebond import (
    ResolvedWirebond,
    resolve_wirebonds,
    wirebond_surface_mesh,
)

if TYPE_CHECKING:
    from gdsfactory.component import Component

RenderMode = Literal["auto", "live", "static"]

_MATERIAL_COLORS: dict[str, str] = {
    "gold": "#d4a017",
    "au": "#d4a017",
    "aluminum": "#9aa6b2",
    "al": "#9aa6b2",
    "copper": "#b87333",
    "cu": "#b87333",
    "pec": "#7f7f7f",
}


def _resolve_preview_wirebonds(sim: Any) -> list[ResolvedWirebond]:
    """The wirebonds of a simulation, placed on its stack."""
    configs = list(getattr(sim, "_wirebonds", []))
    if not configs:
        raise ValueError(
            "No wirebonds have been added. Call add_wirebond() before previewing."
        )
    stack = sim._resolve_stack()  # noqa: SLF001
    return resolve_wirebonds(
        configs,
        stack,
        simulation_type=sim.simulation_type,
        driven_config=sim._get_problem_settings("driven"),  # noqa: SLF001
        eigenmode_config=sim._get_problem_settings("eigenmode"),  # noqa: SLF001
    )


def _material_color(material: str) -> str:
    """Color for a material name, gold when it is not known."""
    key = material.lower().strip()
    if key in _MATERIAL_COLORS:
        return _MATERIAL_COLORS[key]
    for token, color in _MATERIAL_COLORS.items():
        if token in key:
            return color
    return "#d4a017"


def _pv_faces(faces: np.ndarray) -> np.ndarray:
    """Face array in the flat layout of PyVista, each face after its size."""
    return np.column_stack(
        [np.full(len(faces), faces.shape[1], dtype=np.int64), faces]
    ).ravel()


def _polydata(vertices: np.ndarray, faces: np.ndarray) -> Any:
    """PyVista surface from vertices and faces."""
    import pyvista as pv

    return pv.PolyData(np.asarray(vertices, dtype=float), _pv_faces(faces))


def _polydata_to_triangles(mesh: Any) -> tuple[np.ndarray, np.ndarray]:
    """Points and triangles of a PyVista surface."""
    triangulated = mesh.triangulate()
    points = np.asarray(triangulated.points, dtype=float)
    faces = np.asarray(triangulated.faces, dtype=np.int64)
    if faces.size == 0:
        return points, np.empty((0, 3), dtype=np.int64)
    if not np.all(faces[::4] == 3):
        triangulated = triangulated.triangulate()
        faces = np.asarray(triangulated.faces, dtype=np.int64)
        points = np.asarray(triangulated.points, dtype=float)
    if not np.all(faces[::4] == 3):
        raise ValueError("Could not triangulate preview mesh.")
    return points, faces.reshape(-1, 4)[:, 1:4]


def _layout_pv_meshes(
    component: Component | None,
    stack: LayerStack,
) -> dict[str, list[Any]]:
    """Prisms of the drawn conductors as PyVista meshes, by layer."""
    if component is None:
        return {}
    from shapely import Polygon  # type: ignore[import-untyped]

    from gsim.common.geometry_model import GeometryModel, Prism
    from gsim.common.viz.render3d_pyvista import _convert_prisms_to_meshes
    from gsim.palace.mesh.geometry import extract_geometry, get_layer_infos

    geometry = extract_geometry(component, stack)
    prisms: dict[str, list[Prism]] = {}
    for layernumber, xs, ys, holes in geometry.polygons:
        for info in get_layer_infos(stack, layernumber):
            if info["type"] not in ("conductor", "via"):
                continue
            layer = stack.layers[info["name"]]
            z_base = float(layer.zmin)
            z_top = float(layer.zmax)
            if z_top <= z_base:
                z_top = z_base + 0.001
            polygon = Polygon(
                list(zip(xs, ys, strict=True)),
                [list(zip(hx, hy, strict=True)) for hx, hy in holes],
            )
            exterior = list(polygon.exterior.coords)[:-1]
            prisms.setdefault(info["name"], []).append(
                Prism(
                    vertices=np.asarray(exterior, dtype=float),
                    z_base=z_base,
                    z_top=z_top,
                    layer_name=info["name"],
                    material=str(layer.material),
                    original_polygon=polygon,
                )
            )
    if not prisms:
        return {}
    xmin, ymin, xmax, ymax = geometry.bbox
    z_values = [z for layer in stack.layers.values() for z in (layer.zmin, layer.zmax)]
    if stack.dielectrics:
        z_values.extend(
            [float(d["zmin"]) for d in stack.dielectrics]
            + [float(d["zmax"]) for d in stack.dielectrics]
        )
    zmin, zmax = (min(z_values), max(z_values)) if z_values else (0.0, 0.0)
    model = GeometryModel(
        prisms=prisms,
        bbox=((float(xmin), float(ymin), zmin), (float(xmax), float(ymax), zmax)),
    )
    return _convert_prisms_to_meshes(model)


def _dielectric_boxes(
    component: Component | None,
    stack: LayerStack,
) -> list[tuple[str, Any]]:
    """Boxes of the bulk dielectrics over the layout, with their material."""
    if component is None:
        return []
    import pyvista as pv

    from gsim.palace.mesh.geometry import extract_geometry

    geometry = extract_geometry(component, stack)
    xmin, ymin, xmax, ymax = geometry.bbox
    boxes: list[tuple[str, Any]] = []
    for index, dielectric in enumerate(stack.dielectrics):
        zmin = float(dielectric["zmin"])
        zmax = float(dielectric["zmax"])
        name = str(dielectric.get("name", f"dielectric_{index}"))
        boxes.append(
            (
                name,
                pv.Box(
                    bounds=(
                        float(xmin),
                        float(xmax),
                        float(ymin),
                        float(ymax),
                        zmin,
                        zmax,
                    )
                ),
            )
        )
    return boxes


def _wirebond_entries(
    resolved: list[ResolvedWirebond],
    *,
    bend_resolution: int,
    circle_segments: int,
) -> list[tuple[str, ResolvedWirebond, np.ndarray, np.ndarray, str]]:
    """Name, wirebond, vertices, faces and color of each preview surface."""
    entries = []
    for wirebond in resolved:
        vertices, faces = wirebond_surface_mesh(
            wirebond,
            bend_resolution=bend_resolution,
            circle_segments=circle_segments,
        )
        entries.append(
            (
                wirebond.name,
                wirebond,
                vertices,
                faces,
                _material_color(wirebond.material),
            )
        )
    return entries


def plot_wirebonds_3d(
    sim: Any,
    *,
    output: str | Path | None = None,
    show_edges: bool = False,
    show_layout: bool = True,
    show_dielectrics: bool = False,
    interactive: bool | None = None,
    mode: RenderMode = "auto",
    bend_resolution: int = 6,
    circle_segments: int = 24,
    layout_opacity: float = 0.55,
) -> None:
    """Render wirebonds in non-mesh 3D with PyVista.

    The preview uses the same loop profile, fillets, and cross-section as the
    mesh builder but builds a lightweight display surface without Gmsh.
    Conductor shapes from the layout and optional dielectric slabs give
    context around the wirebonds.

    Args:
        sim: Palace simulation with one or more wirebonds added.
        output: Optional PNG path for a static render.
        show_edges: Draw mesh edges on the wirebond surface.
        show_layout: Draw conductor and via layout prisms from the component.
        show_dielectrics: Draw translucent dielectric slabs from the stack.
        interactive: Force interactive rendering when True, or a static image
            when False. None follows the session mode.
        mode: ``"auto"``, ``"live"``, or ``"static"``.
        bend_resolution: Straight facets per 90 degrees of bend in the
            preview. The exported OpenCASCADE geometry keeps exact arcs.
        circle_segments: Facets used for a circular cross-section preview.
        layout_opacity: Opacity of layout conductor prisms.
    """
    from gsim.common.viz._colors import generate_layer_colors
    from gsim.viz import _make_plotter, _show_or_screenshot

    resolved = _resolve_preview_wirebonds(sim)
    entries = _wirebond_entries(
        resolved,
        bend_resolution=bend_resolution,
        circle_segments=circle_segments,
    )
    plotter = _make_plotter(interactive, mode=mode)
    legend_entries: list[tuple[str, str]] = []
    for name, wirebond, vertices, faces, color in entries:
        plotter.add_mesh(
            _polydata(vertices, faces),
            color=color,
            show_edges=show_edges,
            smooth_shading=wirebond.n_facets is None and wirebond.ribbon_width is None,
            label=name,
            name=f"wirebond_{name}",
        )
        legend_entries.append((name, color))

    stack = sim._resolve_stack()  # noqa: SLF001
    component = sim.component
    if show_layout:
        layout_meshes = _layout_pv_meshes(component, stack)
        colors = generate_layer_colors(list(layout_meshes))
        for layer_name, meshes in layout_meshes.items():
            layer_color = colors[layer_name]
            for index, mesh in enumerate(meshes):
                plotter.add_mesh(
                    mesh,
                    color=layer_color,
                    opacity=layout_opacity,
                    show_edges=False,
                    name=f"layout_{layer_name}_{index}",
                )
    if show_dielectrics:
        for name, box in _dielectric_boxes(component, stack):
            plotter.add_mesh(
                box,
                color="#8fb8de",
                opacity=0.08,
                show_edges=True,
                edge_color="#6b8fae",
                name=f"dielectric_{name}",
            )
    if len(legend_entries) > 1:
        plotter.add_legend(legend_entries, bcolor="white", border=True)
    _show_or_screenshot(
        plotter,
        output=output,
        interactive=interactive,
        mode=mode,
    )


def export_wirebonds_3d(
    sim: Any,
    filename: str | Path,
    *,
    show_layout: bool = True,
    show_dielectrics: bool = False,
    bend_resolution: int = 6,
    circle_segments: int = 24,
) -> Path:
    """Export wirebond preview geometry to a non-mesh 3D file.

    Supports ``.glb`` and ``.gltf`` through trimesh, and ``.stl``, ``.obj``,
    ``.ply``, and ``.vtp`` through PyVista.

    Args:
        sim: Palace simulation with wirebonds added.
        filename: Destination path.
        show_layout: Include conductor and via layout prisms.
        show_dielectrics: Include translucent dielectric slabs in glTF export.
        bend_resolution: Straight facets per 90 degrees of bend in the
            preview. The exported OpenCASCADE geometry keeps exact arcs.
        circle_segments: Facets used for a circular cross-section preview.

    Returns:
        The written path.
    """
    path = Path(filename)
    path.parent.mkdir(parents=True, exist_ok=True)
    suffix = path.suffix.lower()
    resolved = _resolve_preview_wirebonds(sim)
    entries = _wirebond_entries(
        resolved,
        bend_resolution=bend_resolution,
        circle_segments=circle_segments,
    )
    meshes: list[tuple[str, np.ndarray, np.ndarray, str]] = [
        (name, vertices, faces, color)
        for name, _wirebond, vertices, faces, color in entries
    ]

    stack = sim._resolve_stack()  # noqa: SLF001
    component = sim.component
    if show_layout:
        from gsim.common.viz._colors import generate_layer_colors

        layout_meshes = _layout_pv_meshes(component, stack)
        colors = generate_layer_colors(list(layout_meshes))
        for layer_name, layer_meshes in layout_meshes.items():
            layer_color = colors[layer_name]
            for index, mesh in enumerate(layer_meshes):
                vertices, faces = _polydata_to_triangles(mesh)
                if len(faces):
                    hex_color = "#{:02x}{:02x}{:02x}".format(
                        *(round(255 * c) for c in layer_color)
                    )
                    meshes.append((f"{layer_name}_{index}", vertices, faces, hex_color))
    if show_dielectrics:
        for name, box in _dielectric_boxes(component, stack):
            vertices, faces = _polydata_to_triangles(box)
            if len(faces):
                meshes.append((f"dielectric_{name}", vertices, faces, "#8fb8de"))

    if suffix in (".glb", ".gltf"):
        try:
            import trimesh
        except ImportError as error:
            raise ImportError(
                "glTF export requires trimesh. Install with: pip install trimesh"
            ) from error
        scene = trimesh.Scene()
        for name, vertices, faces, color in meshes:
            mesh = trimesh.Trimesh(vertices=vertices, faces=faces, process=False)
            rgba = _hex_to_rgba(color, 200 if name.startswith("dielectric_") else 255)
            visual: Any = mesh.visual
            if visual is not None:
                visual.face_colors = np.tile(rgba, (len(faces), 1))
            scene.add_geometry(mesh, node_name=name, geom_name=name)
        scene.export(str(path))
        return path

    if suffix not in (".stl", ".obj", ".ply", ".vtp"):
        raise ValueError(
            f"Unsupported export format {suffix!r}. "
            "Use .glb, .gltf, .stl, .obj, .ply, or .vtp."
        )
    import pyvista as pv

    all_vertices: list[np.ndarray] = []
    all_faces: list[np.ndarray] = []
    offset = 0
    for _name, vertices, faces, _color in meshes:
        all_vertices.append(vertices)
        all_faces.append(faces + offset)
        offset += len(vertices)
    if not all_vertices:
        raise ValueError("No wirebond geometry to export.")
    combined = pv.PolyData(
        np.vstack(all_vertices),
        _pv_faces(np.vstack(all_faces)),
    )
    combined.save(str(path))
    return path


def export_gmsh_geometry(
    sim: Any,
    filename: str | Path,
    *,
    include_layout: bool = True,
    include_substrate: bool = True,
) -> Path:
    """Export the layout conductors and wirebond solids as Gmsh geometry.

    Writes an OpenCASCADE geometry file (for example ``.brep`` or ``.step``)
    that can be opened in Gmsh without generating the FEM mesh.  When
    ``include_layout`` is true, the component's planar conductor surfaces are
    included.  When ``include_substrate`` is true, non-air dielectric regions
    below the wirebonds are added as boxes.

    Args:
        sim: Palace simulation with wirebonds added.
        filename: Destination geometry file.
        include_layout: Include the component conductor surfaces.
        include_substrate: Include non-air dielectric slabs from the stack.

    Returns:
        The written path.
    """
    import gmsh

    from gsim.palace.mesh.geometry import (
        add_metals,
        extract_geometry,
        is_air_like_material,
    )
    from gsim.palace.mesh.wirebond import add_wirebond_occ

    path = Path(filename)
    path.parent.mkdir(parents=True, exist_ok=True)
    resolved = _resolve_preview_wirebonds(sim)
    stack = sim._resolve_stack()  # noqa: SLF001
    component = sim.component

    gmsh.initialize(readConfigFiles=False)
    gmsh.option.setNumber("General.Terminal", 0)
    try:
        gmsh.model.add("wirebonds")
        kernel = gmsh.model.occ
        conductor_surfaces: list[int] = []
        geometry = None
        if component is not None and (include_layout or include_substrate):
            geometry = extract_geometry(component, stack)

        if component is not None and include_layout and geometry is not None:
            metal_tags = add_metals(kernel, geometry, stack)
            for layer_name, info in metal_tags.items():
                if layer_name.startswith("__") and layer_name.endswith("__"):
                    continue
                conductor_surfaces.extend(info.get("surfaces_xy", []))
                conductor_surfaces.extend(info.get("surfaces_z", []))
        if include_substrate and geometry is not None:
            xmin, ymin, xmax, ymax = geometry.bbox
            for dielectric in stack.dielectrics:
                material = str(dielectric.get("material", ""))
                if is_air_like_material(stack, material):
                    continue
                kernel.addBox(
                    float(xmin),
                    float(ymin),
                    float(dielectric["zmin"]),
                    float(xmax - xmin),
                    float(ymax - ymin),
                    float(dielectric["zmax"] - dielectric["zmin"]),
                )

        if conductor_surfaces:
            gmsh.model.addPhysicalGroup(
                2, sorted(set(conductor_surfaces)), name="conductor"
            )
        for wirebond in resolved:
            volumes = add_wirebond_occ(kernel, wirebond)
            if volumes:
                gmsh.model.addPhysicalGroup(3, volumes, name=wirebond.name)
        kernel.synchronize()
        gmsh.write(str(path))
    finally:
        gmsh.finalize()
    return path


def _hex_to_rgba(color: str, alpha: int = 255) -> list[int]:
    """RGBA values of a six-digit hex color, gold when it is not one."""
    value = color.lstrip("#")
    if len(value) != 6:
        return [212, 160, 23, alpha]
    return [
        int(value[0:2], 16),
        int(value[2:4], 16),
        int(value[4:6], 16),
        alpha,
    ]


__all__ = ["export_gmsh_geometry", "export_wirebonds_3d", "plot_wirebonds_3d"]
