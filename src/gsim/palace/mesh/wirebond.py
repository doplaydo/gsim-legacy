"""3D wirebond geometry and resolution for Palace meshes.

The builder sweeps a polygonal, circular or ribbon cross-section along a
filleted centerline with an OpenCASCADE pipe.  Vertical landing stubs keep the
wire normal to the pads, which avoids grazing intersections besides the pad
surfaces.  The centerline profiles follow the JEDEC four-point, JEDEC five-point
and low-profile loop definitions in the vertical plane through the anchors.
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal

import numpy as np

from gsim.common.stack.materials import get_material_properties
from gsim.palace.mesh.geometry import get_layer_infos
from gsim.palace.models.wirebond import WirebondAnchor, WirebondConfig

if TYPE_CHECKING:
    from collections.abc import Sequence

    from gsim.common.stack import LayerStack

logger = logging.getLogger(__name__)

_MU0 = 4.0e-7 * math.pi
# Tangent points may use up to this fraction of a segment, leaving a tiny
# straight piece between neighbouring bends.
_FILLET_SEGMENT_MARGIN = 0.98
_SKIN_THRESHOLD = 8.0
# Corners shallower than this are merged away: their fillet arc would be a
# tiny sliver curve that ruins the surface mesh.
_MIN_FILLET_TURN_DEG = 10.0


@dataclass
class ResolvedWirebond:
    """A wirebond with resolved anchors, section and conductor model."""

    config: WirebondConfig
    start: np.ndarray
    end: np.ndarray
    start_layer: str | None
    end_layer: str | None
    waypoints_2d: np.ndarray
    fillet_radius: float
    stub_length: float
    material: str
    conductivity: float | None
    conductor_model: Literal["pec", "surface_impedance", "solve_inside"]
    n_facets: int | None
    cross_section_radius: float
    ribbon_width: float | None
    ribbon_thickness: float | None
    bend_extent: float
    feature_size: float
    embed_depth: float

    @property
    def name(self) -> str:
        """Wirebond name."""
        return self.config.name

    @property
    def mesh_size_target(self) -> float:
        """Element size requested near the wire surface, before the mesh preset."""
        return self.config.mesh_size or self.feature_size / 3.0

    @property
    def is_hollow(self) -> bool:
        """Whether the wire interior is excluded from the meshed material."""
        return self.conductor_model != "solve_inside"

    def group_metadata(self) -> dict[str, object]:
        """Metadata stored in the mesh groups for the config generator."""
        return {
            "name": self.name,
            "material": self.material,
            "conductivity": self.conductivity,
            "conductor_model": self.conductor_model,
            "feature_size": self.feature_size,
            "mesh_size": self.config.mesh_size,
            "mesh_size_target": self.mesh_size_target,
            "start": [float(v) for v in self.start],
            "end": [float(v) for v in self.end],
            "start_layer": self.start_layer,
            "end_layer": self.end_layer,
            "net": self.config.net,
        }


def _profile_waypoints(
    span: float,
    height: float,
    elevation_step: float,
    *,
    profile: str,
    alpha_deg: float,
    beta_deg: float,
    stub_length: float,
) -> tuple[np.ndarray, bool]:
    """Return local (s, z) waypoints and whether JEDEC-5 fell back to low."""
    if span <= 0:
        raise ValueError("Wirebond anchors must have a non-zero horizontal span.")
    rise_with_end = height + elevation_step
    min_rise = min(height, rise_with_end)
    if min_rise <= 0:
        raise ValueError(
            "Wirebond height must put the loop apex above both anchors "
            f"(height={height}, elevation step={elevation_step})."
        )
    stub = min(stub_length, 0.35 * min_rise)
    if stub <= 0:
        raise ValueError("Wirebond stub length must be positive.")

    if profile == "jedec4":
        points = [
            (0.0, 0.0),
            (0.0, height),
            (span / 8.0, height),
            (span, -elevation_step + stub),
            (span, -elevation_step),
        ]
        return np.asarray(points, dtype=float), False

    if profile not in ("jedec5", "low"):
        raise ValueError(f"Unknown wirebond profile {profile!r}.")

    tan_alpha = math.tan(math.radians(alpha_deg))
    tan_beta = math.tan(math.radians(beta_deg))
    s1 = 0.0 if alpha_deg >= 89.9 else (height - stub) / tan_alpha
    end_top = -elevation_step + stub

    if profile == "jedec5":
        s2 = s1 + span / 8.0
        s3 = span / 2.0
        z3 = end_top + (span - s3) * tan_beta
        if s2 < s3 and z3 < height:
            points = [
                (0.0, 0.0),
                (0.0, stub),
                (s1, height),
                (s2, height),
                (s3, z3),
                (span, end_top),
                (span, -elevation_step),
            ]
            return np.asarray(points, dtype=float), False
        logger.warning(
            "JEDEC-5 wirebond parameters put the knee above the apex or the "
            "top segment past the midpoint; using the low-profile loop instead."
        )

    s_land = span - (height - end_top) / tan_beta
    if s_land <= s1:
        raise ValueError(
            "Wirebond does not have a horizontal top at the requested height: "
            "height is too large for the span and launch/landing angles. "
            "Reduce height, increase span, or use a steeper launch/landing angle."
        )
    points = [
        (0.0, 0.0),
        (0.0, stub),
        (s1, height),
        (s_land, height),
        (span, end_top),
        (span, -elevation_step),
    ]
    return np.asarray(points, dtype=float), True


def wirebond_waypoints_2d(
    span: float,
    height: float | None = None,
    elevation_step: float = 0.0,
    *,
    profile: str = "jedec4",
    alpha_deg: float = 75.0,
    beta_deg: float = 25.0,
    stub_length: float = 20.0,
    waypoints: Sequence[Sequence[float]] | None = None,
) -> np.ndarray:
    """Return local ``(s, z)`` wirebond waypoints.

    The local origin is the start anchor, ``s`` runs horizontally toward the
    end anchor, and the end anchor sits at ``(span, -elevation_step)``.

    Args:
        span: Horizontal distance between the anchors (um).
        height: Loop apex above the start anchor (um).
        elevation_step: Start height minus end height (um).
        profile: ``"jedec4"``, ``"jedec5"``, ``"low"`` or ``"custom"``.
        alpha_deg: Launch angle from the horizontal for JEDEC-5 and low loops.
        beta_deg: Landing angle from the horizontal for JEDEC-5 and low loops.
        stub_length: Requested vertical landing stub length (um).
        waypoints: Explicit local waypoints for ``profile="custom"``.

    Returns:
        ``(n, 2)`` array of waypoints.
    """
    if profile == "custom":
        if waypoints is None or len(waypoints) < 2:
            raise ValueError("Custom wirebond profile needs at least two waypoints.")
        points = np.asarray(waypoints, dtype=float)
        if points.ndim != 2 or points.shape[1] != 2:
            raise ValueError("Custom wirebond waypoints must have shape (n, 2).")
        if not (
            np.allclose(points[0], (0.0, 0.0), atol=1e-6)
            and np.allclose(points[-1], (span, -elevation_step), atol=1e-6)
        ):
            raise ValueError(
                "Custom wirebond waypoints must start at (0, 0) and end at "
                f"({span:.6g}, {-elevation_step:.6g}) in the local (s, z) frame."
            )
        _check_waypoints(points)
        return points
    if height is None:
        raise ValueError(f"Profile {profile!r} requires a height.")
    points, _ = _profile_waypoints(
        span,
        height,
        elevation_step,
        profile=profile,
        alpha_deg=alpha_deg,
        beta_deg=beta_deg,
        stub_length=stub_length,
    )
    _check_waypoints(points)
    return points


def _check_waypoints(points: np.ndarray) -> None:
    """Reject zero-length segments and hidden vertical folds."""
    diffs = np.diff(points, axis=0)
    lengths = np.linalg.norm(diffs, axis=1)
    if np.any(lengths <= 1e-9):
        raise ValueError("Wirebond waypoints contain a zero-length segment.")


def _simplify_waypoints(points: np.ndarray) -> np.ndarray:
    """Merge waypoints whose direction change is below the fillet threshold.

    A sub-degree corner would otherwise produce an arc of a fraction of a
    micron and a sliver mesh at the wire surface.
    """
    current = np.asarray(points, dtype=float)
    while len(current) > 2:
        kept = [current[0]]
        removed = False
        for index in range(1, len(current) - 1):
            incoming = current[index] - kept[-1]
            outgoing = current[index + 1] - current[index]
            denom = float(np.linalg.norm(incoming) * np.linalg.norm(outgoing))
            if denom <= 1e-18:
                removed = True
                continue
            cosine = float(np.clip(np.dot(incoming, outgoing) / denom, -1.0, 1.0))
            turn = math.acos(cosine)
            if turn <= math.radians(_MIN_FILLET_TURN_DEG):
                removed = True
                continue
            kept.append(current[index])
        kept.append(current[-1])
        current = np.asarray(kept, dtype=float)
        if not removed:
            break
    _check_waypoints(current)
    return current


def _resolve_anchor(
    anchor: WirebondAnchor, stack: LayerStack, label: str
) -> tuple[float, str | None, float | None]:
    """Resolve anchor height and stack layer name.

    Returns ``(z, layer_name, layer_thickness)``.
    """
    layer_name = anchor.layer
    layer_obj = None
    if layer_name is not None:
        layer_obj = stack.layers.get(layer_name)
        if layer_obj is None:
            raise ValueError(
                f"Wirebond {label} layer {layer_name!r} is not in the stack. "
                f"Layers: {sorted(stack.layers)}."
            )
        z = anchor.z if anchor.z is not None else layer_obj.zmax
        return float(z), layer_name, float(layer_obj.zmax - layer_obj.zmin)

    if anchor.gds_layer is not None:
        infos = get_layer_infos(stack, anchor.gds_layer[0])
        if not infos:
            raise ValueError(
                f"Wirebond {label} sits on GDS layer {anchor.gds_layer}, which has "
                "no stack layer. Pass start_layer/end_layer or an explicit z."
            )
        connecting = [
            info for info in infos if info["type"] in ("conductor", "via")
        ] or infos
        info = max(connecting, key=lambda item: (item["zmax"], item["name"]))
        layer_name = info["name"]
        layer_obj = stack.layers.get(layer_name)
        z = anchor.z if anchor.z is not None else info["zmax"]
        return float(z), layer_name, float(info["zmax"] - info["zmin"])

    if anchor.z is None:
        raise ValueError(f"Wirebond {label} needs a z coordinate or a layer.")
    return float(anchor.z), None, None


def _lookup_conductivity(material: str, stack: LayerStack) -> float | None:
    """Return material conductivity from the stack or the built-in database."""
    if material.lower() == "pec":
        return None
    entry = None
    for name, props in (stack.materials or {}).items():
        if name.lower() == material.lower():
            entry = props
            break
    sigma: object = None
    if isinstance(entry, dict):
        sigma = entry.get("conductivity")
    elif entry is not None:
        sigma = getattr(entry, "conductivity", None)
    if isinstance(sigma, list):
        sigma = sigma[0] if sigma else None
    if sigma is None:
        material_props = get_material_properties(material)
        if material_props is not None:
            sigma = getattr(material_props, "conductivity_scalar", None) or getattr(
                material_props, "conductivity", None
            )
    if isinstance(sigma, bool) or not isinstance(sigma, (int, float)):
        return None
    return float(sigma) if sigma > 0 else None


def skin_depth_um(frequency_hz: float, conductivity: float) -> float:
    """Skin depth in um for a good conductor."""
    if frequency_hz <= 0 or conductivity <= 0:
        raise ValueError("Skin depth needs positive frequency and conductivity.")
    return math.sqrt(1.0 / (math.pi * frequency_hz * _MU0 * conductivity)) * 1e6


def _resolve_section(
    config: WirebondConfig,
) -> tuple[float, float, float, int | None, float | None, float | None, float]:
    """Resolve cross-section radii and bend extents.

    Returns ``(section_radius, nominal_radius, bend_extent, n_facets,
    ribbon_width, ribbon_thickness, feature_size)``.
    """
    if config.cross_section == "ribbon":
        if config.ribbon_width is None or config.ribbon_thickness is None:
            raise ValueError(
                "Ribbon cross-section needs ribbon_width and ribbon_thickness."
            )
        width = float(config.ribbon_width)
        thickness = float(config.ribbon_thickness)
        radius = 0.5 * thickness
        return radius, radius, radius, None, width, thickness, width

    nominal = 0.5 * float(config.diameter)
    if config.cross_section == "circle":
        return nominal, nominal, nominal, None, None, None, float(config.diameter)

    n_facets = (
        config.n_facets
        if config.n_facets is not None
        else (8 if config.cross_section == "oct" else 6)
    )
    if config.sizing == "equal_area":
        radius = nominal / math.sqrt(
            (n_facets / (2.0 * math.pi)) * math.sin(2.0 * math.pi / n_facets)
        )
    elif config.sizing == "equal_perimeter":
        radius = nominal / ((n_facets / math.pi) * math.sin(math.pi / n_facets))
    else:
        radius = nominal
    return radius, nominal, radius, n_facets, None, None, float(config.diameter)


def _plan_fillet_radius(
    points: np.ndarray,
    requested: float,
    minimum: float,
    min_straight: float = 0.0,
) -> float:
    """Return a fillet radius that fits all segments without self-intersection."""
    n = len(points)
    tangent_factor = np.zeros(n)
    for i in range(1, n - 1):
        v1 = points[i - 1] - points[i]
        v2 = points[i + 1] - points[i]
        l1 = float(np.linalg.norm(v1))
        l2 = float(np.linalg.norm(v2))
        if l1 <= 1e-9 or l2 <= 1e-9:
            raise ValueError("Wirebond centerline has a zero-length segment.")
        cos_theta = float(np.clip(np.dot(v1, v2) / (l1 * l2), -1.0, 1.0))
        theta = math.acos(cos_theta)
        turn = math.pi - theta
        if turn <= math.radians(_MIN_FILLET_TURN_DEG):
            continue
        if theta <= math.radians(0.05):
            raise ValueError(
                "Wirebond centerline reverses direction; the loop would "
                "intersect itself."
            )
        tangent_factor[i] = math.tan(turn / 2.0)

    feasible = requested
    segment_lengths = np.linalg.norm(np.diff(points, axis=0), axis=1)
    for i, length in enumerate(segment_lengths):
        used = tangent_factor[i] + tangent_factor[i + 1]
        if used <= 1e-12:
            continue
        available = _FILLET_SEGMENT_MARGIN * float(length) - min_straight
        feasible = 0.0 if available <= 0 else min(feasible, available / used)
    if feasible <= 0:
        raise ValueError("Wirebond centerline cannot hold a fillet radius.")
    if feasible < minimum - 1e-9:
        raise ValueError(
            "Wirebond loop is too tight for the requested cross-section: the "
            f"largest fillet radius that fits the segments is {feasible:.3g} um, "
            f"but at least {minimum:.3g} um is needed to avoid a self-intersecting "
            "sweep. Increase height, use a longer stub, or reduce the wire size."
        )
    if feasible < requested - 1e-6:
        logger.info(
            "Reduced wirebond fillet radius from %.3g to %.3g um to fit the loop.",
            requested,
            feasible,
        )
    return feasible


def _auto_conductor_model(
    frequency_hz: float | None,
    radius_um: float,
    conductivity: float | None,
    name: str,
) -> Literal["pec", "surface_impedance", "solve_inside"]:
    """Select the conductor interior model for the skin-depth regime."""
    if conductivity is None:
        return "pec"
    if frequency_hz is None or frequency_hz <= 0:
        logger.warning(
            "Wirebond %s: conductor_model='auto' has no frequency to compare "
            "against the skin depth; using surface_impedance.",
            name,
        )
        return "surface_impedance"
    delta = skin_depth_um(frequency_hz, conductivity)
    ratio = radius_um / delta
    if ratio >= _SKIN_THRESHOLD:
        return "surface_impedance"
    return "solve_inside"


def resolve_wirebond(
    config: WirebondConfig,
    stack: LayerStack,
    *,
    simulation_type: str = "driven",
    driven_config: object | None = None,
    eigenmode_config: object | None = None,
) -> ResolvedWirebond:
    """Resolve anchors, profile, fillets and conductor model of one wirebond."""
    z_start, start_layer, _ = _resolve_anchor(config.start, stack, "start")
    z_end, end_layer, _ = _resolve_anchor(config.end, stack, "end")
    start = np.array([config.start.x, config.start.y, z_start], dtype=float)
    end = np.array([config.end.x, config.end.y, z_end], dtype=float)
    dxy = end[:2] - start[:2]
    span = float(np.hypot(dxy[0], dxy[1]))
    if span <= 1e-9:
        raise ValueError(
            f"Wirebond {config.name!r} anchors have zero horizontal span; "
            "wirebonds must connect two distinct pad locations."
        )
    u_hat = np.array([dxy[0] / span, dxy[1] / span, 0.0])
    elevation_step = float(start[2] - end[2])

    (
        section_radius,
        nominal_radius,
        bend_extent,
        n_facets,
        ribbon_width,
        ribbon_thickness,
        feature_size,
    ) = _resolve_section(config)

    stub = (
        config.stub_length
        if config.stub_length is not None
        else max(2.5 * nominal_radius, 15.0)
    )
    if config.profile == "custom":
        waypoints = wirebond_waypoints_2d(
            span,
            elevation_step=elevation_step,
            profile="custom",
            waypoints=config.waypoints,
        )
    else:
        if config.height is None:
            raise ValueError(f"Profile {config.profile!r} needs a height.")
        waypoints, _ = _profile_waypoints(
            span,
            float(config.height),
            elevation_step,
            profile=config.profile,
            alpha_deg=config.alpha_deg,
            beta_deg=config.beta_deg,
            stub_length=stub,
        )
        _check_waypoints(waypoints)
    waypoints = _simplify_waypoints(waypoints)

    z_hat = np.array([0.0, 0.0, 1.0])
    points_3d = [start + s * u_hat + z * z_hat for s, z in waypoints]
    embed = float(config.embed_depth)
    if embed > 0:
        if (
            abs(points_3d[0][0] - points_3d[1][0]) > 1e-9
            or abs(points_3d[0][1] - points_3d[1][1]) > 1e-9
        ):
            raise ValueError(
                "embed_depth needs a vertical start segment; use a standard "
                "wirebond profile or a custom profile that starts vertically."
            )
        points_3d[0] = points_3d[0] - embed * z_hat
        points_3d[-1] = points_3d[-1] - embed * z_hat
    points_array = np.asarray(points_3d, dtype=float)

    minimum_fillet = max(1.5 * nominal_radius, 1.25 * bend_extent)
    requested_fillet = (
        float(config.fillet_radius)
        if config.fillet_radius is not None
        else max(2.0 * nominal_radius, 1.5 * bend_extent)
    )
    if requested_fillet < minimum_fillet - 1e-9:
        raise ValueError(
            f"Wirebond {config.name!r}: fillet_radius={requested_fillet:g} um is "
            f"below the minimum {minimum_fillet:g} um for this cross-section. "
            "A tighter bend makes the swept solid self-intersect."
        )
    feasible = _plan_fillet_radius(
        points_array,
        requested_fillet,
        minimum_fillet,
        min_straight=0.5 * nominal_radius,
    )
    if config.fillet_radius is not None and feasible < requested_fillet - 1e-6:
        raise ValueError(
            f"Wirebond {config.name!r}: fillet_radius={requested_fillet:g} um "
            f"does not fit the loop segments; the largest that fits is "
            f"{feasible:g} um. Increase height or use a longer stub."
        )

    conductivity = _lookup_conductivity(config.material, stack)
    requested_model = config.conductor_model
    model: Literal["pec", "surface_impedance", "solve_inside"]
    if requested_model == "auto":
        if simulation_type == "electrostatic":
            model = "surface_impedance" if conductivity is not None else "pec"
        else:
            frequency_hz: float | None = None
            if simulation_type == "driven" and driven_config is not None:
                frequency_hz = float(getattr(driven_config, "fmin", 0.0)) or None
            elif simulation_type == "eigenmode" and eigenmode_config is not None:
                target = getattr(eigenmode_config, "target", None)
                frequency_hz = float(target) if target else None
            model = _auto_conductor_model(
                frequency_hz, nominal_radius, conductivity, config.name
            )
            if model == "solve_inside":
                if frequency_hz is None or conductivity is None:
                    raise ValueError(
                        "solve_inside wirebond needs a frequency and a conductivity."
                    )
                ratio = nominal_radius / skin_depth_um(frequency_hz, conductivity)
                logger.info(
                    "Wirebond %s: r/delta=%.2f below %.1f at %.3g GHz; solving "
                    "inside the conductor volume.",
                    config.name,
                    ratio,
                    _SKIN_THRESHOLD,
                    float(frequency_hz) / 1e9,
                )
    else:
        model = requested_model
    if simulation_type == "electrostatic" and model == "solve_inside":
        raise ValueError(
            f"Wirebond {config.name!r}: electrostatic simulations use conductor "
            "surface boundaries; conductor_model='solve_inside' is not supported."
        )
    if model in ("surface_impedance", "solve_inside") and conductivity is None:
        raise ValueError(
            f"Wirebond {config.name!r}: material {config.material!r} has no "
            "conductivity for conductor_model="
            f"{model!r}. Use a conductor from the stack or material library, "
            "or set conductor_model='pec'."
        )

    return ResolvedWirebond(
        config=config,
        start=start,
        end=end,
        start_layer=start_layer,
        end_layer=end_layer,
        waypoints_2d=waypoints,
        fillet_radius=feasible,
        stub_length=stub,
        material=config.material,
        conductivity=conductivity,
        conductor_model=model,
        n_facets=n_facets,
        cross_section_radius=section_radius,
        ribbon_width=ribbon_width,
        ribbon_thickness=ribbon_thickness,
        bend_extent=bend_extent,
        feature_size=feature_size,
        embed_depth=embed,
    )


def resolve_wirebonds(
    configs: Sequence[WirebondConfig],
    stack: LayerStack,
    *,
    simulation_type: str = "driven",
    driven_config: object | None = None,
    eigenmode_config: object | None = None,
) -> list[ResolvedWirebond]:
    """Resolve all wirebond configs for one mesh."""
    resolved = [
        resolve_wirebond(
            config,
            stack,
            simulation_type=simulation_type,
            driven_config=driven_config,
            eigenmode_config=eigenmode_config,
        )
        for config in configs
    ]
    names = [wb.name for wb in resolved]
    duplicates = {name for name in names if names.count(name) > 1}
    if duplicates:
        raise ValueError(f"Duplicate wirebond names: {sorted(duplicates)}.")
    return resolved


def wirebond_points_3d(resolved: ResolvedWirebond) -> np.ndarray:
    """Return the 3D centerline waypoints of a resolved wirebond."""
    start = resolved.start
    end = resolved.end
    dxy = end[:2] - start[:2]
    span = float(np.hypot(dxy[0], dxy[1]))
    u_hat = np.array([dxy[0] / span, dxy[1] / span, 0.0])
    z_hat = np.array([0.0, 0.0, 1.0])
    points = np.asarray(
        [start + s * u_hat + z * z_hat for s, z in resolved.waypoints_2d],
        dtype=float,
    )
    if resolved.embed_depth > 0:
        points[0] = points[0] - resolved.embed_depth * z_hat
        points[-1] = points[-1] - resolved.embed_depth * z_hat
    return points


def wirebond_net_links(
    resolved: Sequence[ResolvedWirebond],
) -> list[tuple[float, float, float, float, str | None, str | None]]:
    """Endpoint connections used to merge electrical nets."""
    return [
        (
            float(wirebond.start[0]),
            float(wirebond.start[1]),
            float(wirebond.end[0]),
            float(wirebond.end[1]),
            wirebond.start_layer,
            wirebond.end_layer,
        )
        for wirebond in resolved
    ]


def wirebond_bounds(resolved: ResolvedWirebond) -> tuple[float, ...]:
    """Conservative axis-aligned bounds of a wirebond solid."""
    points = wirebond_points_3d(resolved)
    half_width = (resolved.ribbon_width or 0.0) / 2.0
    half_thickness = (resolved.ribbon_thickness or 0.0) / 2.0
    xy_extent = max(resolved.cross_section_radius, half_width, half_thickness)
    z_extent = max(resolved.cross_section_radius, half_thickness)
    xmin = float(points[:, 0].min() - xy_extent)
    ymin = float(points[:, 1].min() - xy_extent)
    xmax = float(points[:, 0].max() + xy_extent)
    ymax = float(points[:, 1].max() + xy_extent)
    zmin = float(min(resolved.start[2], resolved.end[2]) - resolved.embed_depth)
    zmax = float(points[:, 2].max() + z_extent)
    return (xmin, ymin, zmin, xmax, ymax, zmax)


def _rotate_vector(vector: np.ndarray, axis: np.ndarray, angle: float) -> np.ndarray:
    """Rotate ``vector`` around unit ``axis`` by ``angle``."""
    cosine = math.cos(angle)
    sine = math.sin(angle)
    return (
        vector * cosine
        + np.cross(axis, vector) * sine
        + axis * float(np.dot(axis, vector)) * (1.0 - cosine)
    )


def _centerline_samples(
    points: np.ndarray,
    radius: float,
    arc_segment_angle_deg: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Sample the filleted centerline as positions and unit tangents."""
    corners: dict[
        int, tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float] | None
    ] = {}
    count = len(points)
    for index in range(1, count - 1):
        a, b, c = points[index - 1], points[index], points[index + 1]
        v1, v2 = a - b, c - b
        l1, l2 = float(np.linalg.norm(v1)), float(np.linalg.norm(v2))
        t1, t2 = v1 / l1, v2 / l2
        theta = math.acos(float(np.clip(np.dot(t1, t2), -1.0, 1.0)))
        turn = math.pi - theta
        if turn <= math.radians(_MIN_FILLET_TURN_DEG) or theta < math.radians(0.05):
            corners[index] = None
            continue
        half = 0.5 * theta
        tangent = radius / math.tan(half)
        t1_point = b + tangent * t1
        t2_point = b + tangent * t2
        bisector = t1 + t2
        bisector = bisector / float(np.linalg.norm(bisector))
        center = b + (radius / math.sin(half)) * bisector
        r0 = t1_point - center
        r1 = t2_point - center
        axis_vector = np.cross(r0, r1)
        axis_norm = float(np.linalg.norm(axis_vector))
        if axis_norm <= 1e-12:
            corners[index] = None
            continue
        axis = axis_vector / axis_norm
        sweep = math.atan2(axis_norm, float(np.dot(r0, r1)))
        corners[index] = (t1_point, t2_point, center, axis, sweep)

    positions: list[np.ndarray] = []
    tangents: list[np.ndarray] = []

    def append(position: np.ndarray, tangent: np.ndarray) -> None:
        tangent_norm = float(np.linalg.norm(tangent))
        if tangent_norm <= 1e-15:
            return
        if positions and np.linalg.norm(position - positions[-1]) <= 1e-9:
            return
        positions.append(np.asarray(position, dtype=float))
        tangents.append(tangent / tangent_norm)

    current = points[0]
    for index in range(1, count - 1):
        corner = corners.get(index)
        if corner is None:
            continue
        t1_point, t2_point, center, axis, sweep = corner
        line = t1_point - current
        line_length = float(np.linalg.norm(line))
        if line_length > 1e-9:
            line_tangent = line / line_length
            append(current, line_tangent)
            append(t1_point, line_tangent)
        else:
            append(current, np.cross(axis, t1_point - center))
        r0 = t1_point - center
        segments = max(1, math.ceil(math.degrees(sweep) / arc_segment_angle_deg))
        for step in range(1, segments + 1):
            angle = sweep * step / segments
            vector = _rotate_vector(r0, axis, angle)
            append(center + vector, np.cross(axis, vector))
        current = t2_point

    end_line = points[-1] - current
    end_length = float(np.linalg.norm(end_line))
    if end_length > 1e-9:
        end_tangent = end_line / end_length
        append(current, end_tangent)
        append(points[-1], end_tangent)
    elif not positions:
        append(points[0], points[-1] - points[0])
    if len(positions) < 2:
        raise ValueError("Wirebond centerline is too short for a preview surface.")
    return np.asarray(positions), np.asarray(tangents)


def _preview_section(resolved: ResolvedWirebond, circle_segments: int) -> np.ndarray:
    """Return cross-section vertices in local (e1, e2) coordinates."""
    if resolved.ribbon_width is not None and resolved.ribbon_thickness is not None:
        half_t = 0.5 * resolved.ribbon_thickness
        half_w = 0.5 * resolved.ribbon_width
        return np.asarray(
            [
                (half_t, half_w),
                (-half_t, half_w),
                (-half_t, -half_w),
                (half_t, -half_w),
            ],
            dtype=float,
        )
    if resolved.n_facets is None:
        if circle_segments < 3:
            raise ValueError("circle_segments must be at least 3.")
        angles = np.linspace(0.0, 2.0 * math.pi, circle_segments, endpoint=False)
        radius = resolved.cross_section_radius
        return np.column_stack([radius * np.cos(angles), radius * np.sin(angles)])
    n_facets = resolved.n_facets
    angles = np.linspace(0.0, 2.0 * math.pi, n_facets, endpoint=False)
    radius = resolved.cross_section_radius
    return np.column_stack([radius * np.cos(angles), radius * np.sin(angles)])


def wirebond_surface_mesh(
    resolved: ResolvedWirebond,
    *,
    bend_resolution: int = 6,
    circle_segments: int = 12,
) -> tuple[np.ndarray, np.ndarray]:
    """Return a display-only triangle surface for a resolved wirebond.

    This mesh follows the same centerline, fillets and cross-section as the
    OpenCASCADE solid, but it is independent of Gmsh and the FEM mesh.  It is
    intended for non-mesh previews and glTF or STL export.  The OpenCASCADE
    geometry keeps exact circular arcs; ``bend_resolution`` only controls how
    many straight facets approximate each 90 degrees of bend in the preview.
    Four facets per 90 degrees is the HFSS 3D Layout default (22.5 degree
    normal deviation), six gives a smooth visual preview.

    Returns:
        ``(vertices, faces)`` with shape ``(n, 3)`` and ``(m, 3)``.
    """
    if bend_resolution < 1:
        raise ValueError("bend_resolution must be at least 1.")
    arc_segment_angle_deg = 90.0 / bend_resolution
    points = wirebond_points_3d(resolved)
    positions, tangents = _centerline_samples(
        points, resolved.fillet_radius, arc_segment_angle_deg
    )
    dxy = resolved.end[:2] - resolved.start[:2]
    span = float(np.hypot(dxy[0], dxy[1]))
    u_hat = np.array([dxy[0] / span, dxy[1] / span, 0.0])
    v_hat = np.array([-u_hat[1], u_hat[0], 0.0])
    section = _preview_section(resolved, circle_segments)

    rings: list[np.ndarray] = []
    for position, tangent in zip(positions, tangents, strict=True):
        e1 = np.cross(v_hat, tangent)
        norm = float(np.linalg.norm(e1))
        if norm <= 1e-12:
            raise ValueError("Wirebond tangent is parallel to the loop normal.")
        e1 = e1 / norm
        e2 = v_hat
        rings.append(
            position + section[:, 0:1] * e1[None, :] + section[:, 1:2] * e2[None, :]
        )

    ring_count = len(rings)
    section_count = len(section)
    vertices = np.vstack(rings)
    faces: list[tuple[int, int, int]] = []
    for ring_index in range(ring_count - 1):
        first = ring_index * section_count
        second = (ring_index + 1) * section_count
        for edge in range(section_count):
            next_edge = (edge + 1) % section_count
            a = first + edge
            b = first + next_edge
            c = second + edge
            d = second + next_edge
            faces.append((a, b, d))
            faces.append((a, d, c))
    last = (ring_count - 1) * section_count
    for edge in range(1, section_count - 1):
        faces.append((0, edge + 1, edge))
        faces.append((last, last + edge, last + edge + 1))
    return vertices, np.asarray(faces, dtype=int)


def _add_filleted_wire_occ(
    kernel, points_3d: np.ndarray, radius: float
) -> tuple[int, list[int]]:
    """Build an OCC wire of straight segments joined by tangent circular arcs."""
    n = len(points_3d)
    curves: list[int] = []
    prev_pt = kernel.addPoint(*points_3d[0].tolist())
    for i in range(1, n - 1):
        a, b, c = points_3d[i - 1], points_3d[i], points_3d[i + 1]
        v1, v2 = a - b, c - b
        l1, l2 = float(np.linalg.norm(v1)), float(np.linalg.norm(v2))
        t1, t2 = v1 / l1, v2 / l2
        theta = math.acos(float(np.clip(np.dot(t1, t2), -1.0, 1.0)))
        turn = math.pi - theta
        if turn <= math.radians(_MIN_FILLET_TURN_DEG) or theta < math.radians(0.05):
            mid = kernel.addPoint(*b.tolist())
            curves.append(kernel.addLine(prev_pt, mid))
            prev_pt = mid
            continue
        half = 0.5 * theta
        tangent = radius / math.tan(half)
        t1_point = b + tangent * t1
        t2_point = b + tangent * t2
        bisector = t1 + t2
        bisector = bisector / float(np.linalg.norm(bisector))
        center = b + (radius / math.sin(half)) * bisector
        pt_t1 = kernel.addPoint(*t1_point.tolist())
        pt_center = kernel.addPoint(*center.tolist())
        pt_t2 = kernel.addPoint(*t2_point.tolist())
        curves.append(kernel.addLine(prev_pt, pt_t1))
        curves.append(kernel.addCircleArc(pt_t1, pt_center, pt_t2))
        prev_pt = pt_t2
    end_pt = kernel.addPoint(*points_3d[-1].tolist())
    curves.append(kernel.addLine(prev_pt, end_pt))
    return kernel.addWire(curves), curves


def add_wirebond_occ(kernel, resolved: ResolvedWirebond) -> list[int]:
    """Create the wirebond solid in the active Gmsh OCC model.

    Returns the volume tags created.  The caller keeps them as geometry only
    (hollow conductor) or as a meshed conductor volume.
    """
    points = wirebond_points_3d(resolved)
    dxy = resolved.end[:2] - resolved.start[:2]
    span = float(np.hypot(dxy[0], dxy[1]))
    u_hat = np.array([dxy[0] / span, dxy[1] / span, 0.0])

    wire_tag, curves = _add_filleted_wire_occ(kernel, points, resolved.fillet_radius)
    first_tangent = points[1] - points[0]
    first_tangent = first_tangent / float(np.linalg.norm(first_tangent))
    e1 = u_hat - float(np.dot(u_hat, first_tangent)) * first_tangent
    norm_e1 = float(np.linalg.norm(e1))
    if norm_e1 < 1e-9:
        e1 = np.array([1.0, 0.0, 0.0])
        e1 = e1 - float(np.dot(e1, first_tangent)) * first_tangent
        norm_e1 = float(np.linalg.norm(e1))
    e1 = e1 / norm_e1
    e2 = np.cross(first_tangent, e1)

    c0 = points[0]
    if resolved.cross_section_radius <= 0:
        raise ValueError(f"Wirebond {resolved.name!r} has a zero cross-section.")
    if resolved.n_facets is None and resolved.ribbon_width is None:
        cs_face = kernel.addDisk(
            float(c0[0]),
            float(c0[1]),
            float(c0[2]),
            float(resolved.cross_section_radius),
            float(resolved.cross_section_radius),
            zAxis=first_tangent.tolist(),
            xAxis=e1.tolist(),
        )
    else:
        if resolved.ribbon_width is not None:
            half_t = 0.5 * float(resolved.ribbon_thickness or 0.0)
            half_w = 0.5 * resolved.ribbon_width
            corners = [
                c0 + half_t * e1 + half_w * e2,
                c0 - half_t * e1 + half_w * e2,
                c0 - half_t * e1 - half_w * e2,
                c0 + half_t * e1 - half_w * e2,
            ]
        else:
            n_facets = resolved.n_facets or 6
            radius = resolved.cross_section_radius
            corners = [
                c0
                + radius
                * (
                    math.cos(2.0 * math.pi * k / n_facets) * e1
                    + math.sin(2.0 * math.pi * k / n_facets) * e2
                )
                for k in range(n_facets)
            ]
        cs_points = [kernel.addPoint(*point.tolist()) for point in corners]
        cs_lines = [
            kernel.addLine(cs_points[i], cs_points[(i + 1) % len(cs_points)])
            for i in range(len(cs_points))
        ]
        cs_face = kernel.addPlaneSurface([kernel.addCurveLoop(cs_lines)])

    swept = kernel.addPipe([(2, cs_face)], wire_tag, "DiscreteTrihedron")
    volumes = [int(tag) for dim, tag in swept if dim == 3]
    kernel.remove(
        [(2, cs_face), (1, wire_tag)] + [(1, curve) for curve in curves],
        recursive=True,
    )
    kernel.synchronize()
    if not volumes:
        raise RuntimeError(f"Wirebond {resolved.name!r} sweep produced no solid.")
    for volume in volumes:
        mass = kernel.getMass(3, volume)
        if not math.isfinite(mass) or mass <= 0:
            raise RuntimeError(
                f"Wirebond {resolved.name!r} sweep produced a degenerate solid "
                f"(volume {mass}). Check the profile parameters and fillet radius."
            )
    return volumes


__all__ = [
    "ResolvedWirebond",
    "add_wirebond_occ",
    "resolve_wirebond",
    "resolve_wirebonds",
    "skin_depth_um",
    "wirebond_bounds",
    "wirebond_net_links",
    "wirebond_points_3d",
    "wirebond_surface_mesh",
    "wirebond_waypoints_2d",
]
