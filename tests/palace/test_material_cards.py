"""PDK RF cards and set_material overrides reach the Palace config."""

import json
from types import SimpleNamespace

import pytest
from gdsfactory.technology import LayerLevel
from gdsfactory.technology import LayerStack as GfLayerStack
from pdk_schema import MaterialCard, Permittivity, Provenance, Regime, ScalarValue

from gsim.common.stack import extract_from_pdk, load_stack_yaml
from gsim.common.stack.rf_materials import constant_rf_properties
from gsim.palace import DrivenSim
from gsim.palace.base import _resolve_layer_stack
from gsim.palace.materials import resolve_palace_materials_at_frequency
from gsim.palace.mesh.config_generator import generate_palace_config
from gsim.palace.models import DrivenConfig, MaterialConfig


def _card(name, *, sigma=None, eps=None, eps_imag=None, sigma_diagonal=None):
    model = (
        None
        if eps is None
        else Permittivity(
            eps_real=ScalarValue(value=eps, unit=""),
            eps_imag=None if eps_imag is None else ScalarValue(value=eps_imag, unit=""),
            conductivity=None
            if sigma is None
            else ScalarValue(value=sigma, unit="S/m"),
            validity=None,
            variation=None,
        )
    )
    return MaterialCard(
        name=name,
        optical=None,
        info={},
        rf=Regime(
            temperature_ref=None,
            provenance=Provenance(
                source="user",
                label="test",
                maturity=None,
                citations=[],
                comment=None,
                url=None,
                data_url=None,
                info={},
            ),
            permittivity=model,
            conductivity=_conductivity(sigma, sigma_diagonal)
            if model is None
            else None,
            permeability=None,
            perturbations=[],
            info={},
        ),
    )


def _conductivity(sigma, sigma_diagonal):
    """A scalar conductivity, or a diagonal one when three values are given."""
    if sigma_diagonal is not None:
        return [ScalarValue(value=v, unit="S/m") for v in sigma_diagonal]
    return ScalarValue(value=sigma, unit="S/m")


def _pdk(eps=5.0, via_diagonal=None):
    return SimpleNamespace(
        name="test-pdk",
        material_cards={
            "metal": _card("metal", sigma=21.64e6),
            "via": _card("via", sigma=1.66e6, sigma_diagonal=via_diagonal),
            # Deliberately overlaps the legacy database; PDK must win.
            "sio2": _card("sio2", eps=eps),
            "silicon": _card("silicon", eps=11.9, sigma=2),
        },
        layer_stack=GfLayerStack(
            layers={
                "metal1": LayerLevel(
                    layer=(8, 0), zmin=1, thickness=0.42, material="metal"
                ),
                "via1": LayerLevel(
                    layer=(19, 0), zmin=1.42, thickness=0.54, material="via"
                ),
                "oxide": LayerLevel(
                    layer=(999, 0), zmin=0, thickness=2, material="sio2"
                ),
            }
        ),
    )


def test_pdk_card_precedence_and_isolation():
    first = extract_from_pdk(_pdk(5.0), include_substrate=True)
    second = extract_from_pdk(_pdk(6.0))
    assert first.materials["sio2"]["permittivity"] == 5
    assert second.materials["sio2"]["permittivity"] == 6
    assert first.materials["silicon"]["conductivity"] == 2
    resolved = resolve_palace_materials_at_frequency(first.materials, 50e9)
    assert resolved["sio2"]["permittivity"] == 5
    assert resolved["metal"]["conductivity"] == 21.64e6


def test_yaml_round_trip_keeps_dispersion_models_next_to_cards(tmp_path):
    pdk = _pdk()
    # Real PDKs mix RF cards with legacy models containing validity tuples.
    pdk.layer_stack.layers["nitride"] = LayerLevel(
        layer=(998, 0), zmin=2, thickness=0.4, material="sin"
    )
    module = SimpleNamespace(PDK=pdk, LAYER_STACK=pdk.layer_stack)
    stack = extract_from_pdk(module)
    path = tmp_path / "stack.yaml"
    stack.to_yaml(path)
    restored = load_stack_yaml(path)
    assert restored.materials == stack.materials
    assert restored.materials["sin"]["dispersion_models"]
    assert (
        resolve_palace_materials_at_frequency(restored.materials, 50e9)["sio2"][
            "permittivity"
        ]
        == 5
    )


def _config_materials(stack, tmp_path, *, simulation_type="driven", volumes=None):
    """Write a Palace config for a stack; return its domains and surfaces."""
    path = generate_palace_config(
        groups={
            "volumes": volumes
            or {
                "via1": {"phys_group": 10, "is_via": True},
                "sio2": {"phys_group": 11},
                "silicon": {"phys_group": 12},
            },
            "conductor_surfaces": {"metal1_xy": {"phys_group": 20}},
            "pec_surfaces": {},
            "port_surfaces": {},
            "boundary_surfaces": {},
        },
        ports=[],
        port_info=[],
        stack=stack,
        output_path=tmp_path,
        model_name="palace",
        fmax=50e9,
        simulation_type=simulation_type,
        driven_config=DrivenConfig(fmin=1e9, fmax=50e9)
        if simulation_type == "driven"
        else None,
        absorbing_boundary=False,
    )
    config = json.loads(path.read_text())
    materials = {m["Attributes"][0]: m for m in config["Domains"]["Materials"]}
    return materials, config["Boundaries"].get("Conductivity")


def _sim_stack(prebuilt, monkeypatch, overrides):
    """The stack a sim resolves, with ``overrides`` set through set_material."""
    sim = DrivenSim()
    if prebuilt:
        sim.set_stack(extract_from_pdk(_pdk(4.1), include_substrate=True))
    else:
        monkeypatch.setattr("gdsfactory.get_active_pdk", lambda: _pdk(4.1))
        sim.set_stack(include_substrate=True)
    for name, fields in overrides:
        sim.set_material(name, **fields)
    return sim, sim._resolve_stack()


@pytest.mark.parametrize("prebuilt", [True, False])
def test_explicit_material_override_wins(prebuilt, monkeypatch, tmp_path):
    _, stack = _sim_stack(prebuilt, monkeypatch, [("sio2", {"permittivity": 8.0})])
    resolved = resolve_palace_materials_at_frequency(stack.materials, 50e9)
    assert resolved["sio2"]["permittivity"] == 8
    materials, _ = _config_materials(stack, tmp_path)
    assert materials[11]["Permittivity"] == 8
    assert materials[12]["Permittivity"] == 11.9


@pytest.mark.parametrize("prebuilt", [True, False])
def test_loss_override_keeps_the_card_permittivity(prebuilt, monkeypatch, tmp_path):
    _, stack = _sim_stack(prebuilt, monkeypatch, [("sio2", {"loss_tangent": 0.01})])
    materials, _ = _config_materials(stack, tmp_path)
    assert materials[11]["Permittivity"] == 4.1
    assert materials[11]["LossTan"] == 0.01


@pytest.mark.parametrize("prebuilt", [True, False])
def test_permittivity_override_keeps_the_card_conductivity(
    prebuilt, monkeypatch, tmp_path
):
    _, stack = _sim_stack(prebuilt, monkeypatch, [("silicon", {"permittivity": 12.5})])
    materials, _ = _config_materials(stack, tmp_path)
    assert materials[12]["Permittivity"] == 12.5
    assert materials[12]["Conductivity"] == 2
    assert materials[11]["Permittivity"] == 4.1


@pytest.mark.parametrize("prebuilt", [True, False])
def test_a_loss_override_replaces_the_other_loss(prebuilt, monkeypatch, tmp_path):
    """Palace takes a conductivity or a loss tangent per material, not both."""
    _, stack = _sim_stack(
        prebuilt,
        monkeypatch,
        [("silicon", {"loss_tangent": 0.01}), ("sio2", {"conductivity": 5.0})],
    )
    assert "conductivity" not in stack.materials["silicon"]
    assert "loss_tangent" not in stack.materials["sio2"]
    materials, _ = _config_materials(stack, tmp_path)
    assert materials[12]["LossTan"] == 0.01
    assert "Conductivity" not in materials[12]
    assert materials[11]["Conductivity"] == 5.0
    assert "LossTan" not in materials[11]


def test_a_new_override_does_not_build_on_the_last_one(monkeypatch, tmp_path):
    """A prebuilt stack is reused in place; the old override must not leak."""
    sim, stack = _sim_stack(True, monkeypatch, [("sio2", {"permittivity": 8.0})])
    assert stack.materials["sio2"]["permittivity"] == 8
    sim.set_material("sio2", loss_tangent=0.01)
    stack = sim._resolve_stack()
    materials, _ = _config_materials(stack, tmp_path)
    assert materials[11]["Permittivity"] == 4.1
    assert materials[11]["LossTan"] == 0.01
    # Resolving again with the same override changes nothing.
    assert sim._resolve_stack().materials == stack.materials


def test_permittivity_override_replaces_dispersion_models(tmp_path):
    pdk = _pdk()
    pdk.layer_stack.layers["nitride"] = LayerLevel(
        layer=(998, 0), zmin=2, thickness=0.4, material="sin"
    )
    stack = extract_from_pdk(pdk)
    assert stack.materials["sin"]["dispersion_models"]
    _resolve_layer_stack(
        stack,
        {"_prebuilt": True},
        {"sin": MaterialConfig.dielectric(permittivity=4.0)},
    )
    assert "dispersion_models" not in stack.materials["sin"]
    materials, _ = _config_materials(
        stack, tmp_path, volumes={"sin": {"phys_group": 13}}
    )
    assert materials[13]["Permittivity"] == 4.0


@pytest.mark.parametrize("simulation_type", ["driven", "electrostatic", "eigenmode"])
def test_palace_config_uses_cards_for_domains_and_surfaces(tmp_path, simulation_type):
    stack = extract_from_pdk(_pdk(), include_substrate=True)
    materials, surfaces = _config_materials(
        stack, tmp_path, simulation_type=simulation_type
    )
    assert materials[10]["Conductivity"] == 1.66e6
    assert materials[11]["Permittivity"] == 5
    assert materials[12]["Permittivity"] == 11.9
    assert materials[12]["Conductivity"] == 2
    if simulation_type != "electrostatic":
        assert surfaces[0]["Conductivity"] == 21.64e6


def test_complex_permittivity_loss_conversion():
    properties = constant_rf_properties(_card("dielectric", eps=4, eps_imag=0.08))
    assert properties is not None
    assert properties["loss_tangent"] == pytest.approx(0.02)


def test_unsupported_rf_model_fails_instead_of_using_legacy_database():
    from gsim.common.materials.sio2_malitson import SIO2_MALITSON

    pdk = _pdk()
    assert SIO2_MALITSON.optical is not None
    pdk.material_cards["sio2"].rf.permittivity = SIO2_MALITSON.optical.permittivity
    with pytest.raises(ValueError, match="'sio2'"):
        extract_from_pdk(pdk)


def test_diagonal_conductivity_card_is_refused_by_name():
    pdk = _pdk(via_diagonal=[1e6, 2e6, 3e6])
    with pytest.raises(ValueError, match="'via'"):
        extract_from_pdk(pdk)


def test_diagonal_permittivity_card_is_refused_by_name():
    pdk = _pdk()
    card = pdk.material_cards["sio2"]
    card.rf.permittivity.eps_real = [ScalarValue(value=v, unit="") for v in [4, 5, 6]]
    with pytest.raises(ValueError, match="'sio2'"):
        extract_from_pdk(pdk)


def test_via_with_diagonal_conductivity_is_not_written_as_an_insulator(tmp_path):
    """A stack from YAML or code can carry a diagonal conductivity for a via."""
    stack = extract_from_pdk(_pdk(), include_substrate=True)
    stack.materials["via"] = {"conductivity": [1e6, 2e6, 3e6]}
    materials, _ = _config_materials(stack, tmp_path)
    assert materials[10] == {
        "Attributes": [10],
        "Permittivity": 1.0,
        "Conductivity": [1e6, 2e6, 3e6],
    }


def test_conductor_surface_with_diagonal_conductivity_names_the_material(tmp_path):
    stack = extract_from_pdk(_pdk(), include_substrate=True)
    stack.materials["metal"] = {"conductivity": [1e6, 2e6, 3e6]}
    with pytest.raises(ValueError, match="'metal'"):
        _config_materials(stack, tmp_path)


def test_ihp_cards_reach_palace_stack(tmp_path):
    ihp = pytest.importorskip("ihp")
    if not hasattr(ihp.PDK, "material_cards"):
        pytest.skip("requires IHP release with RF material cards")
    stack = extract_from_pdk(ihp, include_substrate=True)
    path = tmp_path / "ihp-stack.yaml"
    stack.to_yaml(path)
    restored = load_stack_yaml(path)
    assert restored.materials == stack.materials
    stack = restored
    resolved = resolve_palace_materials_at_frequency(stack.materials, 50e9)
    expected = {"metal1": 21.64e6, "via1": 1.66e6, "topmetal2": 30.3e6, "mim": 0.5e6}
    for layer, sigma in expected.items():
        name = stack.layers[layer].material
        assert resolved[name]["conductivity"] == sigma
    assert resolved["sio2"]["permittivity"] == 4.1
    assert resolved["silicon"]["conductivity"] == 2
