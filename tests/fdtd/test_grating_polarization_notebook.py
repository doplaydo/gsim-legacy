"""Check the polarization notebook's setup up to the cloud runs."""

from __future__ import annotations

import copy
import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import matplotlib.pyplot as plt
import nbformat
import numpy as np
import pytest

NOTEBOOK_PATH = (
    Path(__file__).resolve().parents[2]
    / "nbs"
    / "fdtd_grating_coupler_polarization.ipynb"
)
TE_Y = {"kind": "te_like", "te_axis": "y"}
TM_Y = {"kind": "tm_like", "te_axis": "y"}


def _cells() -> list[Any]:
    notebook = nbformat.read(NOTEBOOK_PATH, as_version=4)
    return [cell for cell in notebook.cells if cell.cell_type == "code"]


def _run(cell: Any, namespace: dict[str, Any]) -> None:
    exec(compile(cell.source, str(NOTEBOOK_PATH), "exec"), namespace)  # noqa: S102


@pytest.fixture(scope="module")
def configs(tmp_path_factory) -> dict[str, Any]:
    """Execute the checked-in setup and write both simulations' configs."""
    cells = _cells()
    stop = next(
        index
        for index, cell in enumerate(cells)
        if cell.source.strip() == "te_simulation.plot_3d()"
    )
    namespace: dict[str, Any] = {"__name__": "__polarization_notebook_setup__"}
    # Stop before plotting or running; only the checked-in setup is executed.
    for cell in cells[:stop]:
        _run(cell, namespace)

    documents = {}
    for name in ("te", "tm"):
        simulation = namespace[f"{name}_simulation"]
        # Export at a coarse tetrahedron size; the FDTD grid is unaffected.
        simulation.geometry.mesh_size_nm = 1000.0
        artifacts = simulation.write(tmp_path_factory.mktemp(name))
        documents[name] = json.loads(artifacts.config_path.read_text(encoding="utf8"))
    return {
        "namespace": namespace,
        "documents": documents,
        "cells": cells,
        "tmp": tmp_path_factory.mktemp("reverse"),
    }


def test_both_runs_launch_the_same_fiber_beam_and_read_different_modes(configs):
    te = copy.deepcopy(configs["documents"]["te"])
    tm = copy.deepcopy(configs["documents"]["tm"])

    assert te["excitation"]["type"] == "gaussian_beam"
    assert te["geometry"]["ports"]["o1"]["mode"] == TE_Y
    assert tm["geometry"]["ports"]["o1"]["mode"] == TM_Y
    # Everything else, source included, is identical.
    for document in (te, tm):
        del document["geometry"]["ports"]["o1"]["mode"]
    assert te == tm


def test_fiber_beam_has_both_polarizations_and_a_5um_waist(configs):
    beam = configs["documents"]["te"]["excitation"]["gaussian_beam"]

    assert beam["e_polarization"] == pytest.approx([-np.sqrt(0.5), np.sqrt(0.5), 0])
    assert beam["propagation_direction"] == [0, 0, -1]
    assert beam["waist_radius"] == pytest.approx(5000)


def test_te_axis_is_transverse_to_the_waveguide_port(configs):
    port = configs["documents"]["tm"]["geometry"]["ports"]["o1"]

    assert port["normal"] == [-1, 0, 0]
    assert port["mode"]["te_axis"] != "x"


def test_reverse_runs_read_the_fiber_mode_of_the_forward_beam(configs):
    namespace = configs["namespace"]
    beam = configs["documents"]["te"]["excitation"]["gaussian_beam"]
    for mode in (TE_Y, TM_Y):
        simulation = namespace["configure"](launch_mode=mode)
        simulation.geometry.mesh_size_nm = 1000.0
        document = json.loads(
            simulation.write(Path(configs["tmp"]) / mode["kind"]).config_path.read_text(
                encoding="utf8"
            )
        )

        assert document["excitation"]["type"] == "eigenmode"
        assert document["excitation"]["default_port"] == "o1"
        assert document["excitation"]["mode"] == mode
        (fiber,) = [m for m in document["monitors"] if m["name"] == "o2"]
        # Same aperture, polarization, focus and waist as the forward beam.
        assert fiber["region_min"] == beam["region_min"]
        assert fiber["region_max"] == beam["region_max"]
        mode_fields = fiber["fiber_mode"]
        np.testing.assert_allclose(
            mode_fields["e_polarization"], beam["e_polarization"]
        )
        np.testing.assert_allclose(mode_fields["focal_point"], beam["focal_point"])
        assert mode_fields["waist_radius"] == pytest.approx(beam["waist_radius"])
        assert mode_fields["propagation_direction"] == [0, 0, 1]


WAVELENGTH_UM = np.linspace(1.504, 1.604, 101)
VALID = np.ones(101, dtype=bool)


def _reverse_result(efficiency: float, *, converged: bool = True) -> SimpleNamespace:
    trace = SimpleNamespace(magnitude=np.full(101, np.sqrt(efficiency)), valid=VALID)
    monitor = SimpleNamespace(
        name="o2", wavelength_um=WAVELENGTH_UM, coupling_efficiency=trace
    )
    return SimpleNamespace(
        monitors={"o2": monitor}, convergence={"converged": converged}
    )


def _stub_reverse_runs(configs, monkeypatch, results: dict[str, Any]) -> dict[str, Any]:
    """Return the notebook namespace with `configure` giving stored reverse results."""

    class Reverse:
        def __init__(self, mode):
            self.mode = mode

        def run(self, **_):
            return results[self.mode["kind"]]

    namespace = configs["namespace"]
    monkeypatch.setitem(
        namespace, "configure", lambda *_, launch_mode=None, **__: Reverse(launch_mode)
    )
    monkeypatch.setattr(plt, "show", lambda: None)
    return namespace


def _cell(configs, text: str) -> Any:
    return next(cell for cell in configs["cells"] if text in cell.source)


def test_comparison_cells_need_no_source_normalization(configs, monkeypatch, capsys):
    namespace = _stub_reverse_runs(
        configs,
        monkeypatch,
        {"te_like": _reverse_result(0.25), "tm_like": _reverse_result(2.5e-4)},
    )

    def forward(modal_power: float) -> SimpleNamespace:
        trace = SimpleNamespace(valid=VALID, modal_power=np.full(101, modal_power))
        return SimpleNamespace(
            wavelength_um=WAVELENGTH_UM, valid=VALID, port_outputs={"o1": trace}
        )

    monkeypatch.setitem(namespace, "te_result", forward(3.0))
    monkeypatch.setitem(namespace, "tm_result", forward(3e-3))
    try:
        _run(_cell(configs, "extinction_db = "), namespace)
        _run(_cell(configs, "te_reverse = "), namespace)
        out = capsys.readouterr().out
        assert "TE: -6.0 dB, TM: -36.0 dB" in out
        assert "fiber launch: 30.0 dB" in out
        assert "reciprocal:   30.0 dB" in out
    finally:
        plt.close("all")


@pytest.mark.parametrize("unconverged", ["te_like", "tm_like"])
def test_an_unconverged_reverse_run_gives_no_efficiency(
    configs, monkeypatch, capsys, unconverged
):
    results = {
        kind: _reverse_result(0.25, converged=kind != unconverged)
        for kind in ("te_like", "tm_like")
    }
    namespace = _stub_reverse_runs(configs, monkeypatch, results)

    with pytest.raises(AssertionError, match="Increase run duration"):
        _run(_cell(configs, "te_reverse = "), namespace)
    assert capsys.readouterr().out == ""
