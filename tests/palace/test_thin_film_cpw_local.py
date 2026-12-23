"""Palace boundary-mode thin-film CPW against an independent reference.

A zero-thickness CPW on silicon (eps_r 11.45, 500 um) is solved with
``add_sheet_impedance`` on every metal sheet at 6 GHz. The reference numbers are
the quasi-TEM values of ``test_thin_film_cpw_reference.py``: ``L'`` from an
integral equation for the sheet currents and ``C'`` from conformal mapping. That
module says how they are made and makes them again on every test run.

Palace at commit 295645f (November 2026, before v0.20.0) with this geometry and
mesh gave, on 36475 triangles of order 2 for the first case:

=================  ==============  ========  ================  ========
case               Z0 (ohm)        error     n_eff             error
=================  ==============  ========  ================  ========
10/6, geometric    50.52 (50.91)   -0.8 %    2.4949 (2.4951)   -0.01 %
10/6, 23.2 pH/sq   134.76 (135.20) -0.3 %    6.6464 (6.6262)   +0.3 %
4/2.5, 23.2 pH/sq  200.66 (201.72) -0.5 %    9.8224 (9.7717)   +0.5 %
=================  ==============  ========  ================  ========

The reference is in brackets, and Z0 is ``Z_PV``, from power and voltage.

Marked ``palace_local`` because each case launches Palace. Run with::

    pytest tests/palace/test_thin_film_cpw_local.py -m palace_local
"""

from __future__ import annotations

import gdsfactory as gf
import pytest

from gsim.common.stack.extractor import Layer, LayerStack
from gsim.palace import BoundaryModeSim
from gsim.palace.line_impedance import line_impedance_paths
from gsim.palace.runtime import resolve_palace_binary
from tests.palace.test_thin_film_cpw_reference import (
    CASES,
    EPS_SI,
    GROUND_UM,
    SUBSTRATE_UM,
)

pytestmark = pytest.mark.palace_local

FREQ = 6e9
HALF_UM = 2000.0
AIR_UM = 1000.0
FILM_UM = 0.004
MESH_UM = 0.25
# The search aims at the geometric n_eff. With kinetic inductance the CPW mode
# is a higher one of the three, so the case picks the mode nearest the reference.
SEARCH_N_EFF = 2.4951
Z0_RTOL = 0.015
N_EFF_RTOL = 0.01


def _binary_available() -> bool:
    try:
        return resolve_palace_binary(download_if_missing=False) is not None
    except Exception:
        return False


if not _binary_available():  # pragma: no cover - environment dependent
    pytest.skip("No runnable Palace binary", allow_module_level=True)


def _cpw(width: float, gap: float) -> gf.Component:
    gf.gpdk.PDK.activate()
    component = gf.Component()
    component.add_polygon(
        [(-50, -width / 2), (50, -width / 2), (50, width / 2), (-50, width / 2)],
        layer=(1, 0),
    )
    lo, hi = width / 2 + gap, width / 2 + gap + GROUND_UM
    for a, b in ((lo, hi), (-hi, -lo)):
        component.add_polygon([(-50, a), (50, a), (50, b), (-50, b)], layer=(1, 0))
    return component


def _stack() -> LayerStack:
    stack = LayerStack(pdk_name="cpw", units="um")
    stack.materials = {"si": {"permittivity": EPS_SI}, "film": {"conductivity": 0.0}}
    stack.layers = {
        "film": Layer(
            name="film",
            gds_layer=(1, 0),
            zmin=0.0,
            zmax=FILM_UM,
            thickness=FILM_UM,
            material="film",
            layer_type="conductor",
        )
    }
    stack.dielectrics = [
        {"name": "si", "zmin": -SUBSTRATE_UM, "zmax": 0.0, "material": "si"}
    ]
    return stack


@pytest.mark.parametrize("case", CASES)
def test_thin_film_cpw_matches_the_reference(tmp_path, case):
    width, gap, ls_ph, z0_ref, n_eff_ref = CASES[case]
    extent = width / 2 + gap + GROUND_UM
    sim = BoundaryModeSim()
    sim.set_output_dir(str(tmp_path))
    sim.set_geometry(_cpw(width, gap))
    sim.set_stack(_stack())
    sim.set_airbox(
        margin_x=10.0, margin_y=HALF_UM - extent, z_above=AIR_UM, z_below=0.0
    )
    sim.set_cross_section("x=0")
    sim.set_boundary_mode(freq=FREQ, num_modes=3, target=SEARCH_N_EFF)
    if ls_ph:
        sim.add_sheet_impedance("film", inductance=ls_ph * 1e-12)
    sim.mesh(preset="default", refined_mesh_size=MESH_UM, verbose=False)
    on_film = (0.0, 0.0)
    paths = line_impedance_paths(
        signal=((-width / 2, width / 2), on_film),
        ground=((width / 2 + gap, extent), on_film),
        domain=sim.mesh_extent,
        others=[((-extent, -width / 2 - gap), on_film)],
    )
    sim.add_impedance_path("cpw", voltage=paths.voltage, current=paths.current)

    results = sim.run_local()

    mode = min(
        results.modes,
        key=lambda m: abs(complex(results.modes[m]["n_eff"]).real - n_eff_ref),
    )
    n_eff = complex(results.modes[mode]["n_eff"]).real
    z0 = results.characteristic_impedance(index=1, mode=mode, quantity="Z_PV")
    assert n_eff == pytest.approx(n_eff_ref, rel=N_EFF_RTOL)
    assert z0 == pytest.approx(z0_ref, rel=Z0_RTOL)
