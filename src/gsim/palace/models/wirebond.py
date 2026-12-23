"""Wirebond configuration models for 3D Palace simulations.

A wirebond is a 3D conductor arched between two landing pads.  The model
describes the anchors, loop profile, cross-section and conductor treatment;
:mod:`gsim.palace.mesh.wirebond` turns it into an OpenCASCADE solid and
:mod:`gsim.palace.mesh.generator` meshes that solid with the rest of the
stack.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator


@dataclass(frozen=True)
class WirebondAnchor:
    """A resolved-in-plan landing point for a wirebond end.

    The height is either explicit (``z``) or inferred from the top surface of
    a stack layer named by ``layer`` or selected by its GDS layer tuple.
    """

    x: float
    y: float
    z: float | None = None
    layer: str | None = None
    gds_layer: tuple[int, int] | None = None


class WirebondConfig(BaseModel):
    """Configuration of one 3D wirebond.

    Coordinates are in microns.  The profile is defined in the vertical plane
    through the two anchors: ``height`` is the loop apex above the start
    anchor, and ``alpha_deg`` and ``beta_deg`` are the launch and landing
    angles for the JEDEC-5 and low-profile loops.  The default hexagonal
    cross-section uses equal-area scaling so its DC resistance matches a round
    wire of ``diameter``; ``sizing="equal_perimeter"`` matches the
    high-frequency surface resistance instead.
    """

    model_config = ConfigDict(validate_assignment=True)

    name: str = Field(description="Unique wirebond name, also used in mesh groups.")
    start: WirebondAnchor
    end: WirebondAnchor

    profile: Literal["jedec4", "jedec5", "low", "custom"] = "jedec5"
    height: float | None = Field(
        default=None,
        gt=0,
        description=(
            "Loop apex above the start anchor (um). Required unless profile='custom'."
        ),
    )
    alpha_deg: float = Field(default=75.0, gt=0, le=90)
    beta_deg: float = Field(default=25.0, gt=0, lt=90)
    waypoints: list[tuple[float, float]] | None = Field(
        default=None,
        description=(
            "Custom (s, z) centerline waypoints in the local wirebond frame "
            "for profile='custom'."
        ),
    )

    cross_section: Literal["hex", "oct", "circle", "ribbon"] = "hex"
    diameter: float = Field(default=25.0, gt=0)
    n_facets: int | None = Field(default=None, ge=3)
    sizing: Literal["equal_area", "equal_perimeter", "inscribed"] = "equal_area"
    ribbon_width: float | None = Field(default=None, gt=0)
    ribbon_thickness: float | None = Field(default=None, gt=0)

    material: str = Field(default="gold", min_length=1)
    conductor_model: Literal["auto", "pec", "surface_impedance", "solve_inside"] = (
        "auto"
    )
    embed_depth: float = Field(default=0.0, ge=0)
    stub_length: float | None = Field(default=None, gt=0)
    fillet_radius: float | None = Field(default=None, gt=0)
    mesh_size: float | None = Field(
        default=None, gt=0, description="Target element size on the wire surface (um)."
    )
    net: str | None = Field(
        default=None,
        description=(
            "Optional electrical net or port name for electrostatic extraction. "
            "By default the wirebond follows the nets at its anchors."
        ),
    )

    @field_validator("name")
    @classmethod
    def validate_name(cls, value: str) -> str:
        """Keep names usable as physical-group and file identifiers."""
        if not value.replace("_", "").isalnum() or not (
            value[0].isalpha() or value[0] == "_"
        ):
            raise ValueError(
                "Wirebond name must start with a letter or underscore and contain "
                "only letters, digits and underscores."
            )
        return value

    @model_validator(mode="after")
    def validate_profile_and_section(self) -> WirebondConfig:
        """Check the fields that the chosen profile and cross-section need."""
        if self.profile == "custom":
            if self.waypoints is None or len(self.waypoints) < 2:
                raise ValueError(
                    "profile='custom' requires waypoints with at least two "
                    "(s, z) points."
                )
        else:
            if self.height is None:
                raise ValueError(
                    f"profile={self.profile!r} requires height (loop apex above the "
                    "start anchor)."
                )
            if self.waypoints is not None:
                raise ValueError("waypoints are only used with profile='custom'.")
        if self.cross_section == "ribbon" and (
            self.ribbon_width is None or self.ribbon_thickness is None
        ):
            raise ValueError(
                "cross_section='ribbon' requires ribbon_width and ribbon_thickness."
            )
        return self


__all__ = ["WirebondAnchor", "WirebondConfig"]
