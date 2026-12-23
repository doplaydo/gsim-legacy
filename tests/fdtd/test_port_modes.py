"""Per-port output modes: inject one mode at a port, read another at an output."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from pydantic import ValidationError

from gsim import fdtd
from gsim.common.materials import resolve_material_snapshot
from gsim.fdtd.config import FDTDConfig, build_fdtd_config
from tests.fdtd.test_config import _manifest

TM_Z = {"kind": "tm_like", "te_axis": "z"}
TE_Z = {"kind": "te_like", "te_axis": "z"}


def _build(**options) -> FDTDConfig:
    snapshots = {
        name: resolve_material_snapshot(name, 1.55, {}) for name in ("Si", "SiO2")
    }
    return build_fdtd_config(
        _manifest(),
        snapshots,
        background_material="SiO2",
        center_wavelength_nm=1550,
        wavelength_halfspan_nm=50,
        num_wavelengths=3,
        default_port="o1",
        nanometers_per_cell=31.25,
        pml_cells=16,
        max_timesteps=None,
        energy_decay_fraction=1e-6,
        max_wall_seconds=3600,
        dispersion=True,
        **options,
    )


def _written(simulation: fdtd.Simulation, directory: Path) -> dict:
    artifacts = simulation.write(directory)
    return json.loads(artifacts.config_path.read_text(encoding="utf8"))


def _simulation(pdk, component: str, **source) -> fdtd.Simulation:
    simulation = fdtd.Simulation(pdk=pdk)
    simulation.geometry(component, mesh_size_nm=750)
    simulation.source(**source)
    return simulation


def test_config_without_port_mode_is_unchanged() -> None:
    config = _build()
    explicit_none = _build(port_modes={})

    expected_port = {"phys_group": 23, "layer": "core", "normal": [-1, 0, 0]}
    for document in (
        config.model_dump(mode="json"),
        json.loads(config.model_dump_json(exclude_none=True)),
    ):
        assert document["geometry"]["ports"] == {"o1": expected_port}
    assert config.model_dump_json(indent=2, exclude_none=True) == (
        explicit_none.model_dump_json(indent=2, exclude_none=True)
    )


def test_config_port_mode_round_trips() -> None:
    config = _build(port_modes={"o1": TM_Z})

    text = config.model_dump_json(exclude_none=True)
    document = json.loads(text)

    assert document["geometry"]["ports"]["o1"]["mode"] == TM_Z
    assert FDTDConfig.model_validate_json(text) == config
    assert FDTDConfig.model_validate(config.model_dump(mode="json")) == config


def test_config_rejects_port_mode_for_an_undeclared_port() -> None:
    with pytest.raises(fdtd.FDTDConfigError, match=r"unknown guided ports \['o9'\]"):
        _build(port_modes={"o9": TM_Z})


@pytest.mark.parametrize("entrypoint", ["mapping", "json"])
def test_runtime_schema_rejects_port_mode_axis_longitudinal_to_its_port(
    entrypoint: str,
) -> None:
    document = _build().model_dump(mode="json")
    document["geometry"]["ports"]["o1"]["mode"] = {"kind": "te_like", "te_axis": "x"}
    validate = (
        FDTDConfig.model_validate_json
        if entrypoint == "json"
        else FDTDConfig.model_validate
    )

    with pytest.raises(ValidationError, match=r"te_axis.*'x'.*'o1'"):
        validate(json.dumps(document) if entrypoint == "json" else document)


def test_te_in_tm_out_writes_the_output_port_mode(
    tmp_path: Path, fdtd_pdk_module
) -> None:
    simulation = _simulation(
        fdtd_pdk_module, "straight", port="o1", mode=TE_Z, port_modes={"o2": TM_Z}
    )

    document = _written(simulation, tmp_path)

    assert document["excitation"]["mode"] == TE_Z
    assert document["geometry"]["ports"]["o2"]["mode"] == TM_Z
    assert "mode" not in document["geometry"]["ports"]["o1"]


def test_source_without_port_modes_writes_no_port_mode(
    tmp_path: Path, fdtd_pdk_module
) -> None:
    simulation = _simulation(fdtd_pdk_module, "straight", port="o1", mode=TE_Z)

    document = _written(simulation, tmp_path)

    assert simulation.source.port_modes == {}
    assert all("mode" not in port for port in document["geometry"]["ports"].values())


def test_port_modes_survive_constructing_a_simulation_from_a_source(
    tmp_path: Path, fdtd_pdk_module
) -> None:
    source = fdtd.PortSource(port="o1", port_modes={"o2": TM_Z})
    simulation = fdtd.Simulation(pdk=fdtd_pdk_module, source=source)
    simulation.geometry("straight", mesh_size_nm=750)

    document = _written(simulation, tmp_path)

    assert document["geometry"]["ports"]["o2"]["mode"] == TM_Z


def test_port_mode_axis_only_has_to_be_transverse_to_its_own_port(
    tmp_path: Path, fdtd_pdk_module
) -> None:
    # On the bend, o1 faces x and o2 faces y, so "y" suits only o1.
    simulation = _simulation(
        fdtd_pdk_module,
        "bend",
        port="o1",
        port_modes={"o1": {"kind": "te_like", "te_axis": "y"}},
    )
    assert _written(simulation, tmp_path)["geometry"]["ports"]["o1"]["mode"] == {
        "kind": "te_like",
        "te_axis": "y",
    }

    simulation.source(port_modes={"o2": {"kind": "te_like", "te_axis": "y"}})
    with pytest.raises(fdtd.FDTDConfigError, match=r"te_axis.*'y'.*'o2'"):
        simulation.write(tmp_path / "rejected")
    assert not (tmp_path / "rejected" / "config.json").exists()


def test_port_mode_axis_longitudinal_to_its_port_is_rejected(
    tmp_path: Path, fdtd_pdk_module
) -> None:
    simulation = _simulation(
        fdtd_pdk_module,
        "straight",
        port="o1",
        port_modes={"o2": {"kind": "tm_like", "te_axis": "x"}},
    )

    with pytest.raises(fdtd.FDTDConfigError, match=r"te_axis must be transverse"):
        simulation.write(tmp_path)
    assert not (tmp_path / "config.json").exists()


def test_port_mode_for_a_missing_port_is_rejected(
    tmp_path: Path, fdtd_pdk_module
) -> None:
    simulation = _simulation(
        fdtd_pdk_module, "straight", port="o1", port_modes={"o3": TM_Z}
    )

    with pytest.raises(fdtd.FDTDConfigError, match="'o3' is not present"):
        simulation.write(tmp_path)


def test_port_mode_requires_a_guided_output_port(
    tmp_path: Path, fdtd_pdk_module
) -> None:
    simulation = _simulation(
        fdtd_pdk_module, "vertical_coupler", port="o1", port_modes={"o2": TM_Z}
    )

    with pytest.raises(fdtd.FDTDConfigError, match="'o2' is vertical"):
        simulation.write(tmp_path)


def test_a_gaussian_beam_source_reads_a_chosen_mode_at_a_guided_port(
    tmp_path: Path, fdtd_pdk_module
) -> None:
    # Fiber in (Gaussian beam at the vertical port o2), TM read at the guided o1.
    simulation = _simulation(
        fdtd_pdk_module, "vertical_coupler", port="o2", port_modes={"o1": TM_Z}
    )

    config = _written(simulation, tmp_path)

    assert config["excitation"]["type"] == "gaussian_beam"
    assert "mode" not in config["excitation"]
    assert config["geometry"]["ports"]["o1"]["mode"] == {
        "kind": "tm_like",
        "te_axis": "z",
    }


@pytest.mark.parametrize(
    ("mode", "message"),
    [
        ({"kind": "tm_like"}, "te_axis is required"),
        ({"kind": "mode_order"}, "mode_order is required"),
    ],
)
def test_port_mode_is_validated_when_set(
    fdtd_pdk_module, mode: dict, message: str
) -> None:
    simulation = _simulation(fdtd_pdk_module, "straight", port="o1")

    with pytest.raises(ValidationError, match=message):
        simulation.source(port_modes={"o2": mode})
    assert simulation.source.port_modes == {}
