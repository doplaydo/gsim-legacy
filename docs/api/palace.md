# Palace guide

Use [`gsim.palace`][gsim.palace] for driven RF and microwave simulations, eigenmodes, electrostatics, magnetostatics, and
boundary modes.
This guide covers solver configuration, meshing, and result processing. Class and function links open the API reference.

## Solver settings

Numerical and problem-specific settings live under `sim.solver`. Each simulation
exposes its applicable problem group alongside the common controls:

```python
import gsim.palace as pa

sim = pa.EigenmodeSim()
sim.solver.order = 1
sim.solver.linear.tolerance = 1e-9
sim.solver.linear.max_iterations = 400
sim.solver.eigenmode.num_modes = 2
sim.solver.eigenmode.target = 4e9  # Hz; required before meshing/exporting
sim.solver.eigenmode.tolerance = 1e-9
sim.solver.eigenmode.save = 2
```

The linear tolerance controls each linear solve. The eigenmode tolerance controls
eigenvalue convergence. They are independent. All Palace simulation types default
to **GMRES with complex MUMPS multigrid**, field order **2**, **400** maximum linear
iterations, and `"CPU"`. The exception is `BoundaryModeSim`, which defaults
`mg_max_levels` to **1** (multigrid off) from 0.11.0: Palace's geometric multigrid
gives wrong losses for 2D boundary-mode problems with conductivity or impedance
boundaries ([awslabs/palace#1177](https://github.com/awslabs/palace/issues/1177)).
An explicit `mg_max_levels` is kept; see
[Boundary-mode multigrid default](#boundary-mode-multigrid-default-0110). Linear tolerance defaults to **1e-6**, except for
`EigenmodeSim`, whose linear and eigenvalue tolerances both default to **1e-9**.
`MagnetostaticSim` is the exception to the solver: its curl-curl operator is singular, so
it defaults to Palace's iterative choice, the **AMS** preconditioner with **conjugate
gradients** at a linear tolerance of **1e-8**, and refuses a direct `solver_type` or the
BoomerAMG preconditioner.
An omitted linear tolerance uses the simulation-specific default through grouped
dictionaries, settings models, and legacy `numerical` constructors or assignments.
An explicitly supplied tolerance, including `1e-6`, is preserved.

The configurable multigrid and error estimator controls live under `sim.solver.linear`:

| Setting | Default | Meaning |
| --- | --- | --- |
| `solver_type` | `"MUMPS"` | Coarse solver backend; `"Default"` asks Palace to choose. |
| `mg_max_levels` | `100` (`1` boundary mode) | Maximum multigrid levels; Palace uses the available hierarchy. Set 1 for a full-system solve. |
| `pc_mat_real` | `False` | Set True to use a real approximation of the preconditioner matrix. |
| `complex_coarse_solve` | `True` | Use a complex coarse solve for complex-valued problems. |
| `estimator_tolerance` | automatic: `1e-2` with AMR off, Palace's `1e-6` with AMR on | PCG tolerance of the error estimator (the AMR indicator). |
| `estimator_max_iterations` | automatic: Palace's `10000` | `0` skips the projection solve; the indicator is then meaningless, and with AMR on gsim warns; pass `estimator_disabled=True` to [`validate_solution`](../palace-validation.md). |
| `estimator_mg` | automatic: Palace's `False` | Multigrid preconditioner for the estimator; costs memory; worth it at field order 1. |
| `initial_guess` | Palace default | `False` starts each solve from zero. `None` retains Palace's default. |

The three estimator settings default to `None`, which means automatic: gsim
chooses their values by AMR state when it writes `config.json`. AMR is on when
the refinement `max_its`, set with `sim.set_refinement(max_its=...)`, is above
zero; the default 0 leaves it off. With AMR off, nothing reads the indicator
closely, so gsim writes `EstimatorTol` `1e-2`. With AMR on, the indicator decides
where to refine and when to stop, so gsim writes no estimator key and Palace's
defaults apply. Explicit values win key by key; assign `None` to return to
automatic. To restore Palace's own estimator with AMR off, set
`estimator_tolerance=1e-6`. With AMR off, the error estimator never affects the
S-parameters or other results. With AMR on, the indicator decides the refined
mesh, and so the results computed on it.
AMR-off runs compute the indicator to this loose tolerance, so the
`error_indicators` of a result can read slightly higher than with Palace's default.

Real-only problems such as electrostatics still solve real equations. The complex
controls do not turn materials or fields into complex quantities in those problems.
MUMPS no longer forces one Krylov iteration, disables multigrid, or disables the
mesh error estimator or divergence-free projection. Explicit settings are exported
without backend-specific overrides.

```python
sim.solver.linear.pc_mat_real = True
sim.solver.linear.complex_coarse_solve = False  # lower-memory real approximation
sim.solver.linear.mg_max_levels = 1  # full-system solve; can need much more RAM
```

`solver_type="SuperLU"`, `"STRUMPACK"`, and `"Default"` remain available.
`preconditioner="AMS"` or `"BoomerAMG"` applies when `solver_type="Default"`.
Use `pc_mat_real=True` and `complex_coarse_solve=False` to request a real
preconditioner with another backend. These settings can also be supplied to
`set_solver(...)` or in the constructor's `solver={"linear": ...}` group.

The defaults are a starting point. Check convergence and mesh resolution for each
problem, especially when extracting quality factors. Driven adaptive-sweep controls
are separate and retain their existing defaults.

You can also supply grouped settings at construction:

```python
sim = pa.EigenmodeSim(
    solver={
        "order": 1,
        "linear": {"tolerance": 1e-6, "max_iterations": 400},
        "eigenmode": {"num_modes": 2, "target": 4e9, "tolerance": 1e-8, "save": 2},
    }
)
```

Other simulation types expose their own problem group:

```python
driven = pa.DrivenSim(solver={"driven": {"fmin": 1e9, "fmax": 10e9, "num_points": 40}})
driven.solver.driven.adaptive_tol = 0.01

electrostatic = pa.ElectrostaticSim()
electrostatic.solver.electrostatic.save_fields = 2

boundary = pa.BoundaryModeSim()
boundary.solver.boundary_mode.freq = 5e9
boundary.solver.boundary_mode.num_modes = 2

magnetostatic = pa.MagnetostaticSim()
magnetostatic.solver.magnetostatic.save_fields = 1
```

All five share thirteen controls: `order`, `device`, and
`linear.{solver_type, preconditioner, tolerance, max_iterations, mg_max_levels,
pc_mat_real, complex_coarse_solve, estimator_tolerance, estimator_max_iterations,
estimator_mg, initial_guess}`.

| Simulation | Problem group | Problem settings | Total settings |
| --- | --- | --- | --- |
| DrivenSim | `solver.driven` | 13 | 26 |
| EigenmodeSim | `solver.eigenmode` | 8 | 21 |
| ElectrostaticSim | `solver.electrostatic` | 1 | 14 |
| BoundaryModeSim | `solver.boundary_mode` | 7 | 20 |
| MagnetostaticSim | `solver.magnetostatic` | 1 | 14 |

`sim.set_solver(...)` replaces the common controls using the same defaults as
the simulation constructor, including its linear tolerance, while preserving the problem-specific settings. Assign individual
attributes to retain other common values. The generated Palace JSON continues to
use `Solver.Order`, `Solver.Device`, `Solver.Linear`, and the applicable problem block.

### Existing code

`sim.numerical`, `NumericalConfig`, `set_numerical(...)`, the top-level problem
attributes, and legacy constructor arguments remain supported and emit
`DeprecationWarning` messages pointing to the grouped API. Problem-specific setters
such as `set_eigenmode(...)` remain available as convenience methods. Old serialized
inputs still load; simulation serialization uses the grouped `solver` field.
`NumericalConfig` retains its flat serialization format. Migrate direct access as follows:

| Previous access | Grouped access |
| --- | --- |
| `sim.numerical.order` | `sim.solver.order` |
| `sim.numerical.tolerance` | `sim.solver.linear.tolerance` |
| `sim.eigenmode.target` | `sim.solver.eigenmode.target` |
| `sim.driven.fmin` | `sim.solver.driven.fmin` |
| `sim.electrostatic.save_fields` | `sim.solver.electrostatic.save_fields` |
| `sim.boundary_mode.freq` | `sim.solver.boundary_mode.freq` |

### Boundary-mode path integration

Starting with gsim **0.9.0**, coordinate-path voltage and impedance postprocessing
omits `NSamples`. Element-wise integration was introduced in the cloud runtime with Palace commit
`0dd8d015034c0fc1f0cf4c9ff952b533f9cb91d5`, which provides element-wise line
integration and contains
[the removal](https://github.com/awslabs/palace/commit/565658498048fbca9499c80d54b56b6683fcdb25):

```python
from gsim.palace import BoundaryModeSim

sim = BoundaryModeSim()
sim.add_impedance_path("gap", voltage=[[0.0, 0.0], [1.0, 0.0]])
```

This omits `NSamples` from both `Boundaries.Postprocessing.Impedance` and
`Boundaries.Postprocessing.Voltage`. The paths, indices, and current loops are
unchanged. Palace controls the integration rule; no replacement sample count is
required.

Beginning in gsim **0.9.0**, `ModePath.nsamples` and the `nsamples=` argument to
`add_impedance_path`, `declare_impedance_paths`, and `declare_terminal_paths`
are deprecated. Existing calls still work, but an explicit count emits
`DeprecationWarning` and is ignored. Calls that omit the count do not warn.
Old saved `mode_paths` records also load with a warning for explicit `nsamples`
values; the field is omitted when saved again. Remove the field or argument to
migrate. No replacement setting is needed because Palace determines the
integration rule. The deprecated inputs will be retained for at least two
feature releases and roughly 12 months after the first released warning, then
removed only in a release designated for incompatible changes.

The local auto-download remains pinned to Palace **0.18.0**. It accepts these
configurations, but uses its old sampled integration with the default count of
**100**; gsim no longer exposes a control for that count. The local runtime does
not gain the cloud runtime's element-wise integration. There is no
version-dependent configuration switch.

The `nsamples` settings on local field-integration routines such as
`voltage_line_integral` remain available; they control Python-side quadrature,
which is separate from Palace's path declarations.

### Boundary-mode multigrid default (0.11.0)

Before 0.11.0, `BoundaryModeSim` wrote `MGMaxLevels` **100**, like every other
simulation type. The next feature release, 0.11.0, changes its default to **1**
(multigrid off). It does not target a 0.10.x patch release. This is shorter than
the usual warn-first transition because Palace's geometric multigrid gives wrong
losses for 2D boundary-mode problems with conductivity or impedance boundaries
([awslabs/palace#1177](https://github.com/awslabs/palace/issues/1177)), a
correctness problem.

Boundary-mode runs with lossy conductors or impedance boundaries can report
different losses than before. The full-system solve can also take more memory
and time. The new default applies on every path: `BoundaryModeSim`,
`BoundaryModeSolverConfig`, `sim.set_solver(...)`, and the low-level `generate_mesh(...)` and
`write_config(...)` with `simulation_type="boundarymode"` when no solver
configuration is given or the one given leaves `mg_max_levels` unset. Settings
that contain `mg_max_levels`, including saved ones, keep their value.

To keep the old value, set it explicitly:

```python
from gsim.palace import BoundaryModeSim

sim = BoundaryModeSim()
sim.solver.linear.mg_max_levels = 100  # the pre-0.11.0 value
```

### Complex boundary-mode impedance output

Palace [PR #1119](https://github.com/awslabs/palace/pull/1119) replaces the scalar
`Z_PV[i]` and `Z_VI[i]` columns in `mode-Z.csv` with real and imaginary components.
`load_text_results` reads both formats. Existing `characteristic_impedance(...)`
calls still return a float: the legacy scalar, or the real part of a newer value.
Use `complex_characteristic_impedance(...)` to retain the full complex value:

```python
from gsim.palace.results import load_text_results

results = load_text_results("path/to/palace/output")
z_pv = results.complex_characteristic_impedance(index=1, mode=1, quantity="Z_PV")
z_vi = results.complex_characteristic_impedance(index=1, mode=1, quantity="Z_VI")
```

Both components must be finite; missing or invalid components return `None`.
Legacy files return a complex number with zero imaginary part; their missing
phase cannot be recovered. Per-unit-length L/C columns remain real. New output
uses corrected lossy impedance definitions, so old lossy values are not numerical
equality references. The line-impedance workflow keeps using saved fields for
lossy conductors, and reads the complex tables for its mode diagnostic.

### MUMPS behavior change

Reloading a saved gsim settings model with `solver_type="MUMPS"` now uses the saved
iteration limit and the new multigrid defaults when multigrid controls are absent.
Previously, gsim forced `MaxIts=1` and `MGMaxLevels=1`, regardless of the saved
iteration limit. Old settings still load, but their generated Palace configuration
and solve behavior can change. Explicit saved tolerances are retained.

For a full-system solve, set `mg_max_levels=1`; set `max_iterations=1` to also
request the former iteration limit. This does not reproduce the entire old block:
gsim no longer writes the forced `EstimatorMaxIts=0`, `EstimatorTol=1e-6`,
`DivFreeMaxIts=0`, or `DivFreeTol=1e-6`. The error estimator controls are in the
`sim.solver.linear` table above; `estimator_max_iterations=0` reproduces the old
estimator behavior, at a cost: the indicator is meaningless, Palace prints solver
warnings, and gsim warns when AMR is on. The divergence-free projection controls
are not exposed by the settings API, so Palace applies its defaults. There is no
automatic legacy-mode fallback.

Calling `set_numerical()` without an explicit order now uses **2**, matching the
constructor and `set_solver()`. Pass `order=1` to retain the previous setter behavior.
Such calls emit a temporary `FutureWarning` explaining this change. Explicit-order
calls emit the usual API deprecation warning. The new grouped API emits neither.

Update individual controls directly to preserve other settings:

```python
sim.solver.order = 1
sim.solver.linear.tolerance = 1e-8
```

`sim.set_solver(...)` replaces the common controls with the supplied values and
their defaults, preserving the existing problem group, such as the eigenmode
target. Assigning `sim.solver = ...` replaces the entire solver configuration,
including its problem group; a new eigenmode group defaults to `target=None`.

`sim.numerical` is a deprecated alias for `sim.solver`, so its `model_dump()` uses
the grouped format. `NumericalConfig(**sim.numerical.model_dump())` accepts that
format and copies the nine common numerical controls into a flat legacy model.
For new code, use `sim.solver.model_copy(deep=True)` to copy all solver settings.

- [`SolverConfig`][gsim.palace.SolverConfig]
- [`LinearSolverConfig`][gsim.palace.LinearSolverConfig]
- [`DrivenConfig`][gsim.palace.DrivenConfig]
- [`EigenmodeConfig`][gsim.palace.EigenmodeConfig]
- [`ElectrostaticConfig`][gsim.palace.ElectrostaticConfig]
- [`BoundaryModeConfig`][gsim.palace.BoundaryModeConfig]
- [`MagnetostaticConfig`][gsim.palace.MagnetostaticConfig]
- [`MagnetostaticSolverConfig`][gsim.palace.MagnetostaticSolverConfig]

See [result validation](../palace-validation.md) for independent solver,
adaptive sampling, mode identity, wave-port mode continuity, and
provenance checks.

## Numeric wave-port boundaries

The default `waveport_boundary="inherit"` keeps finite conductivity, impedance
and absorbing boundaries in the port eigenproblem, so the port mode carries the
same loss as the 3D line. Choose `"pec"` to approximate those boundaries as PEC
**inside the port eigenproblem**:

```python
from gsim.palace import DrivenSim

sim = DrivenSim()
sim.set_driven(f=50e9, waveport_boundary="pec")
# After geometry/ports are configured and the mesh is generated:
# config = json.loads(sim.write_config().read_text())
# config["Boundaries"]["WavePortPEC"] lists those attributes
```

**Changed in gsim 0.11.0.** Before 0.11.0 the default was `"pec"`. With a lossy
3D line, a PEC port mode is a small impedance mismatch at each port: on the CPW
wave-port example it raised the largest reflection over the band to −35 dB,
against −42 dB with the lossy port solve, while transmission agreed to 0.002 dB (measurements in
[Wave ports in Palace](../palace_wave_ports.md#4-the-port-eigenproblem-waveport_boundary)).
Driven wave-port runs with conductivity, impedance or absorbing boundaries are
affected: their S-parameters, mostly the reflections, change slightly, the
port solve takes longer (about twice the run time on that example), and their
configuration differs, so earlier cached cloud results are not reused. To keep
the old behaviour, pass `waveport_boundary="pec"` to `set_driven()`. Saved
driven settings that store `"pec"` keep it; saved driven settings written
before the option existed have no `waveport_boundary` key and now load as
`"inherit"`, so add `"waveport_boundary": "pec"` to them to keep the old
results. A driven `write_config()` call without a `DrivenConfig` also uses
`"inherit"`. Eigenmode runs with wave ports have no driven settings and keep
the PEC approximation.

Only the generated `Boundaries.WavePortPEC` override changes. The physical 3D
conductivity, impedance and absorbing boundaries remain identical. Lumped ports
are unaffected. This controls a modeling approximation; it does not fix Palace
mode selection or establish lossy S-parameter normalization accuracy. Check the
port fields and solver convergence for the chosen Palace runtime.

The policies differ only when absorbing, conductivity or impedance boundaries
exist; without these Robin terms, both omit `WavePortPEC`. A later `set_driven()`
call rebuilds the driven settings, so repeat `waveport_boundary="pec"` when
updating other sweep options if you want to retain it.

With wave ports, `DrivenSim` makes the outer wall of the 3D domain PEC
(`Boundaries.PEC`, no `Absorbing`) unless you set `absorbing_boundary` yourself;
pass `absorbing_boundary=True` to keep the absorbing wall. Lumped-port-only runs
stay absorbing by default.

!!! note "Default change in 0.9.0"
    Earlier releases left an unset `absorbing_boundary` absorbing even with wave
    ports. The PEC default starts with 0.9.0. Saved
    configurations and notebooks that relied on the old behavior should pass
    `absorbing_boundary=True`.

The reason, the table of what each `absorbing_boundary` and `metallic_boundaries`
setting writes, and the other wave-port options are on
[Wave ports in Palace](../palace_wave_ports.md).

Material override precedence is separate; see [PR #277](https://github.com/gdsfactory/gsim/pull/277).

## Sheet impedance

A thin superconducting film, much thinner than the London depth, is meshed as a
zero-thickness sheet. `add_sheet_impedance` gives the sheets of a conductor layer
a surface impedance. They are written as a Palace `Impedance` boundary instead of
`PEC`. Values are per square and written unscaled: `inductance` is the sheet
inductance in H/sq (`Ls`), and `resistance` is the sheet resistance in ohm/sq
(`Rs`). Calling it again for the same layer replaces the values.

For a film described by its London depth and thickness use `set_superconductor`
(next section). `add_sheet_impedance` takes a known `Ls` and `Rs`. A layer cannot
use both: `write_config()` raises a `ValueError` that names the layer.

The two values are the parallel channels of Palace's `Impedance` boundary, with sheet
admittance `Y = 1/Rs + 1/(j w Ls)`. They are not the series surface impedance
`R_s + j w L_s`. For a two-fluid film, `resistance` is `1/(sigma_1 d)` and
`inductance` is `1/(w sigma_2 d)`, the kinetic inductance. For a superconductor well
below its critical temperature the inductance alone is the usual case.

A series `Z_s = R_s + j w L_s` given at one frequency converts through `Y = 1/Z_s`:
`resistance = 1/Re(Y)` and `inductance = -1/(w Im(Y))`.
`parallel_sheet_impedance` does this, and the two admittances agree at that frequency
only.

```python
from gsim.palace.models import parallel_sheet_impedance

values = parallel_sheet_impedance(inductance=20e-12, resistance=1e-3, frequency=6e9)
sim.add_sheet_impedance("nb", **values)
```

```python
from gsim.palace import DrivenSim

sim = DrivenSim()
sim.set_geometry(component)  # CPW drawn on the thin superconducting layer "nb"
sim.add_cpw_port("o1", layer="nb", s_width=10, gap_width=6)
sim.add_cpw_port("o2", layer="nb", s_width=10, gap_width=6)
sim.add_sheet_impedance("nb", inductance=20e-12)  # 20 pH/sq
sim.mesh(preset="fine")
```

Every sheet of the layer, signal and ground alike, takes the value. The layer must
be a conductor meshed as sheets, either thinner than 0.02 um or with
`planar_conductors=True`. A thick conductor is meshed as a volume, and its outer
faces would each carry the impedance, so the call raises an error. Electrostatic
and magnetostatic simulations raise, since Palace has no Impedance boundary there. In a
boundary-mode cross-section the sheets are curves on the dielectric interface,
and they take the impedance the same way.
The sheets are the line conductor, so they keep their impedance in the wave-port
eigenproblem under both `waveport_boundary` policies. They are not added to
`WavePortPEC`, which still takes the absorbing walls, finite-conductivity conductors
and other impedance boundaries.

Wave ports need care with kinetic inductance. Palace picks the port mode search
target itself, from the largest `eps_r * mu_r` on the port with a 10% margin, and has
no setting for it. Kinetic inductance raises `n_eff` well above the geometric value,
so the mode can lie above that target and be missed or mis-ordered. gsim does not
expose the target and logs a warning when a sheet impedance is used with wave ports.
Check `n_eff` and `Z0` of the port mode against a boundary-mode run, where
`set_boundary_mode(target=...)` sets the `n_eff` the search aims at, or use lumped or
CPW ports.

Palace 0.19 and later keep the sheet uncracked, so `inductance` is the film
value. Earlier versions split an interior sheet into two independent faces, which
models a film only when both faces carry the same current. Use Palace 0.19 or
later for thin films.

## Superconducting layers

`set_superconductor(layer, london_depth=..., thickness=None)` makes a conductor layer superconducting. Lengths are in um. `write_config()`
then writes a lossless `Boundaries.Impedance` entry with the London surface inductance `Ls` (H per square) on the layer's surfaces, in
place of its `Conductivity` or `PEC` entry. It applies to driven, eigenmode and boundary-mode simulations; electrostatic and
magnetostatic ones refuse it. `thickness` defaults to the thickness of the layer in the stack, and a layer with zero thickness in the
stack needs it. gsim has no table of London depths: use a value from a cited source. The depth in the example is only illustrative.

```python
import json
from pathlib import Path

import gdsfactory as gf
from gsim.palace import DrivenSim

gf.gpdk.PDK.activate()
layer = gf.gpdk.LAYER.M1
line = gf.Component()
for y, width in ((0.0, 10.0), (31.0, 40.0), (-31.0, 40.0)):  # signal, two grounds (gap 6 um)
    strip = line << gf.c.rectangle((300, width), centered=True, layer=layer)
    strip.move((0, y))
for name, x, orientation in (("o1", -150, 180), ("o2", 150, 0)):
    line.add_port(name=name, center=(x, 0), width=10, orientation=orientation, port_type="electrical", layer=layer)

sim = DrivenSim()
sim.set_output_dir("superconducting-cpw")
sim.set_geometry(line)
sim.set_stack(substrate_thickness=2.0)
sim.set_airbox(margin_x=0, margin_y=50.0, z_above=100.0, z_below=100.0)
sim.add_cpw_port("o1", layer="metal1", s_width=10, gap_width=6, length=5.0)
sim.add_cpw_port("o2", layer="metal1", s_width=10, gap_width=6, length=5.0)
sim.set_driven(fmin=1e9, fmax=100e9, num_points=5)
sim.set_superconductor("metal1", london_depth=0.1)  # lambda = 0.1 um, thickness from the stack
sim.mesh(preset="coarse")
config = json.loads(Path(sim.write_config()).read_text())  # nothing is solved or submitted
print(config["Boundaries"]["Impedance"])  # one entry per face group, "Ls" in H per square
```

The value depends on how the layer is meshed: a planar sheet (`planar_conductors=True`) gets `mu0 (lambda / 2) coth(t / 2 lambda)`, each
face of a 3D shell or of a 2D boundary-mode conductor gets `mu0 lambda coth(t / 2 lambda)`. Use the sheet for a film no thicker than
lambda and the shell for a film at least 4 lambda thick; in between, neither is validated. `sim.superconductors.pop("metal1")` makes the
layer normal metal again. The derivation, the comparison with a quasi-static London reference, the interaction with wave ports and
what was not verified are on [Conductor models in Palace](../palace_conductors.md#superconducting-layers-london-penetration-depth).
The same page lists the cloud runs that check the values against Palace.

- [`SuperconductorConfig`][gsim.palace.SuperconductorConfig]

## Result validation

- [`validation`][gsim.palace.validation]

## Simulation Classes

- [`DrivenSim`][gsim.palace.DrivenSim]
- [`EigenmodeSim`][gsim.palace.EigenmodeSim]
- [`ElectrostaticSim`][gsim.palace.ElectrostaticSim]
- [`BoundaryModeSim`][gsim.palace.BoundaryModeSim]
- [`MagnetostaticSim`][gsim.palace.MagnetostaticSim]

## Outer walls

`outer_boundary` sets the condition on the outer walls of the domain. `"absorbing"`
absorbs outgoing radiation and is the default for driven simulations without wave
ports, which default to `"pec"` (see above). `"pec"` closes the domain with a metal box.
`"pmc"` is Palace's natural condition and the default for eigenmode and boundary-mode
simulations. The generated config names the condition. A PMC wall is written
explicitly under `Boundaries.PMC` when no other wall condition is set. It is Palace's
natural condition, so the solve is the same, but `config.json` now differs from the one
earlier versions wrote, and so does its input hash. `absorbing_boundary=True` means
`outer_boundary="absorbing"`, and conflicting values raise an error. Magnetostatic
simulations take `"pec"` or `"pmc"`, like `metallic_boundaries`, and refuse `"absorbing"`.
Electrostatic simulations keep Palace's own outer condition, so they do not accept
`outer_boundary`.

```python
sim = pa.EigenmodeSim()
sim.outer_boundary = "pec"  # closed metal box instead of the PMC default
```

## Setup visualization

Palace meshes can be viewed with the shared, notebook-friendly Three.js
viewer. Every simulation class has `plot_3d()` for this viewer. The existing
`plot_mesh()` method remains available for PyVista rendering.

```python
sim.mesh()
sim.plot_3d()                    # generic-PDK colors, 65% opacity
sim.plot_3d(show_mesh=True)      # add mesh edges
sim.plot_3d(color_palette=("#ff9d9d", "#0ff"), group_opacity=0.4)
sim.plot_3d(show_groups=["metal", "P"])  # names that contain the text
```

Palace uses white for ports, assigns the unique generic-PDK layer colors to
other groups in their defined order, and renders every physical group
semi-transparently by default. Pass an ordered `color_palette` and a uniform
`group_opacity` from 0 to 1 to override the palette and opacity. The viewer
places the mesh in micrometers, the unit of the Palace mesh file.

`show_groups` and `hide_groups` take name patterns. A group matches when its
name contains the pattern, as in `plot_mesh(show_groups=...)`. An empty
`show_groups` shows every group. Autogenerated material interfaces and mesh
helper groups are left out unless `include_internal_groups=True`; they start
hidden even then.

The footer reports the exact number of highest-dimensional finite elements in
the Gmsh file. Its heading and count label can be customized with
`footer_title` and `cell_count_label`.

## Resource estimate

Peak memory and solve time of a driven or eigenmode run, from the generated mesh and `config.json`, before you submit.
See [Estimate memory and time before you submit](../getting_started_palace.md#estimate-memory-and-time-before-you-submit)
for what it covers and how accurate it is.

- [`estimate_resources`][gsim.palace.estimate_resources]
- [`ResourceEstimate`][gsim.palace.ResourceEstimate]

## Floquet eigenmodes

Set the signed cell phase in radians. The wave vector uses the measured donor-to-receiver mesh translation; the eigenvalue
search frequency does not determine the cell length. An optional `periodic_length` in mesh units (micrometers for generated
meshes) checks that the periodic faces have the expected separation:

```python
from gsim.palace import EigenmodeSim

sim = EigenmodeSim()
sim.set_eigenmode(target=40e9, floquet=True, phi_target=-0.4, periodic_length=100.0)
sim.solver.eigenmode.compute_floquet_wave_vector(periodic_axis="x")
# [-0.004, 0.0, 0.0] rad/um
```

After setting geometry and stack, `sim.mesh(periodic_axis="x")` records the actual translation. `sim.write_config()` writes
it as `Boundaries.Periodic.BoundaryPairs[0].Translation`, and computes `FloquetWaveVector` from that measured length. A length
mismatch raises `ValueError`; omit `periodic_length` to use the measured value without an expected-length check. Domain
padding can change the separation of periodic faces. Generated translations use the CAD face planes rather than the
tolerance-padded OCC bounding boxes.

Zero, negative phases, and the Brillouin-zone endpoints `+/-pi` are supported without wrapping. With
[Palace's phase convention](https://awslabs.github.io/palace/stable/guide/boundaries/#Periodic-boundary), the receiver field is
`exp(-1j * phi_target)` times the donor field. The GDS mesher supports periodic axes `x` and `y`; the wave-vector helper and
config generation also support `z` for supplied mesh metadata.

`n_eff_guess` is retained as a deprecated compatibility argument and no longer affects the result. Passing it explicitly to
`set_eigenmode()` emits a `DeprecationWarning`. Direct calls to
`compute_floquet_wave_vector()` now require an explicit length on the config or as a `periodic_length` argument; the old `l0`
argument and frequency-based length estimate are removed. Old mesh results without translation metadata must be regenerated.

## Electrostatic terminals

Static dataset runs can retain the solver log and read convergence for each
terminal separately from the auxiliary error-estimator solve:

```python
from pathlib import Path

from gsim.palace.results import load_static_solver_metrics

sim.solver.linear.initial_guess = False
sim.write_config()  # run_local() reuses the exported config.json
sim.run_local(log_path="run/solver.log", verbose=False)
metrics = load_static_solver_metrics(Path("run/solver.log").read_text())
```

`log_path` is resolved against the current working directory, not the simulation
directory, and the file is written as UTF-8. The parser reads electrostatic
logs; magnetostatic excitations are rejected
because their estimator solves have no separating marker, and a log with no
indexed electrostatic solve raises `ValueError` instead of returning an empty list. The log needs Palace's
per-iteration residual output, which `Problem.Verbose = 3` in the generated
config provides. Each metric contains
the terminal index, initial and final residual norms, their ratio, and the
iteration count. Repeated indices retain the mesh-pass order. The ratio is a
linear convergence measure, not a capacitance error bound. Without a zero
initial guess it need not be relative to the right-hand side.

The existing Gmsh pipeline supports zero-thickness conductor sheets. Use
`sim.mesh(planar_conductors=True)` to flatten finite-thickness conductors too.
Disconnected electrodes on one layer remain separate nets, and unassigned
conductors, including a surrounding ground frame with holes, can stay grounded.

Background substrate boxes follow the component footprint. An airbox margin
expands air only. If the substrate should extend beyond the metal, include its
outline on a dielectric layer declared in the stack.

An `ElectrostaticSim` terminal selects conductors by connected net, by region or by
layer. A net is the metal that touches on one layer plus the metal that vias join on
other layers, so two electrodes on one layer are two nets (see `sim.nets()`).

```python
sim.add_terminal("TOP", net="PLUS")  # net by port name, or by its name in sim.nets()
sim.add_terminal("LEFT", region=(0, 0, 20, 20), layer="m1")  # nets with an m1 shape in the box
sim.add_terminal("SHIELD", net="net3", floating=True)  # solved, then eliminated
sim.add_terminal("T1", layer="metal5")  # a whole layer, as before
sim.unassigned_conductors = "ground"  # the default; or "floating"
print(sim.resolve_terminals())  # check the selection before meshing
cap = sim.load_capacitance(sim.run())  # floating terminals are eliminated
cap.between("TOP", "LEFT")
cap.to_ground("LEFT")
cap.pairs()  # every pair and every terminal-to-ground value, as a table
```

- **Net names** are the names of the ports on the net joined by `+`, or `net<k>`
  (`k` counts from 1 in layout order). `net=` matches the whole name or any one port
  name; if several nets carry the same port name they all go into that terminal.
  `net<k>` changes when the layout is edited, so prefer port names or `region=`.
  GDS text labels are not used.
- **`region=`** is a box `(xmin, ymin, xmax, ymax)` or a list of at least three
  `(x, y)` points, in um. It selects every net with a conductor or via shape that
  overlaps the region, only on `layer` when that is given. It always selects whole
  nets, because part of a conductor cannot be at another potential.
- **`layer=` alone** keeps the old behaviour while no terminal uses `net`, `region` or
  `floating`: every shape on that layer, and vias by z-overlap. Once any terminal uses
  nets, `layer=` means every net with a shape on that layer, including the metal that
  vias join to it on other layers. `net=` cannot be combined with `region=` or `layer=`.
- **Conductors in no terminal** are grounded, as before. With
  `unassigned_conductors="floating"` each becomes an extra terminal named after its
  net. PEC blocks are always grounded. A net in two terminals is an error.
- **Floating conductors** are solved as terminals, one extra Palace excitation each,
  and `load_capacitance` removes them with a Schur complement of the Maxwell matrix,
  `C_tt - C_tf C_ff^-1 C_ft`, which is exact for electrostatics. Pass
  `eliminate_floating=False` to keep them. The rows are the terminals in the order
  they were added, then the automatic floating terminals in net order.
- **Vias and merging.** `mesh()` merges vias closer than `merge_via_distance` (2 um by
  default). If that would join the vias of two nets it raises a `ValueError` naming the
  via layer and the nets; set `merge_via_distance` below the gap between them.
  Merging also fills the gaps between vias, so their area grows; a warning names
  the layer and the area ratio when it grows by more than 5%. Pass
  `merge_via_distance=0` to keep every via as drawn.
  `mesh(clip_merged_vias=True)` keeps the merged volume inside the overlap of the metal
  directly above and below the via layer, and never drops a drawn cut. With no metal
  on one side (for example contacts on the substrate) the cuts stay as drawn. A slab
  that lies entirely between two continuous metals is unchanged by clipping, so
  `merge_via_distance=0` is still the way to mesh every cut there. With net terminals
  `mesh()` raises when a clipped via volume lies nearer to the vias of another net
  than to those of its own net; set `merge_via_distance` below the gap between them.
- **Changing the selection style.** A mesh made for layer terminals cannot serve net
  terminals and the other way round; `write_config()` raises and asks you to call
  `mesh()` again. In net mode `write_config()` also writes `terminals.json`, which
  `load_capacitance` reads when the simulation object is new.
- **Reading the results.** `cap.between(a, b)` is the capacitance between two
  electrodes and `cap.to_ground(a)` the one to ground; `cap.pairs()` lists both kinds
  apart. If no conductor is grounded, `to_ground` comes out near zero.

### Capacitance of a uniform line from a 2D section

For a uniform line, select an x or y plane before meshing. gsim then solves a 2D
electrostatic problem on the cut, with the same stack and the same net terminals:

```python
sim.set_cross_section("x=2")  # or "y=2"; window=(h0, h1) and window_z=(z0, z1) clip it
sim.mesh(planar_conductors=True, refined_mesh_size=0.4, max_mesh_size=20.0)
cap = sim.load_capacitance(sim.run())
farad_for_1um = cap.between("T1", "T2")  # F for 1 um of line
farad_per_m = farad_for_1um / 1e-6  # F/m
```

- **Unit.** The config of a section sets the mesh unit to 1 um (`Model.L0 = 1e-6`,
  `Model.Lc = 1`), so every value that `load_capacitance` returns is in F for
  1 um of line. Divide by `1e-6` (that is, multiply by 1e6) to get F/m. Multiply the
  F/m value by the length of the line in m to get its capacitance. The end effects of
  a finite line are not in this value.
- **Mesh.** The charge piles up at the edges of a sheet, so the capacitance comes out
  high on a coarse mesh. For two 4 um strips with a 4 um gap in air, the result is
  4.1 % above the closed form with `refined_mesh_size=0.2` and order 2, and 0.4 %
  above it with `0.05` and order 3.
- **Terminals follow the layout.** Terminals select nets of the full layout, as in 3D.
  A net that the cut shows as several separate pieces is still one terminal and one
  physical group. A conductor that is in no terminal follows
  `set_unassigned_conductors`: grounded by default, or, with `"floating"`, an extra
  terminal named after its net that `load_capacitance` eliminates.
- **Conductors.** Sheets (zero thickness) work, also at different heights.
  Finite-thickness conductors need `planar_conductors=True` and are flattened to
  sheets at their lower face. Vias raise a `ValueError`.
- **Window.** `window` (in-plane) and `window_z` (vertical) set the meshed domain
  exactly. Every terminal must keep a conductor inside it, or `write_config()` raises
  that the terminal has no surfaces. A sheet that lies on the edge of the window
  raises a `ValueError` about boundary elements in two groups; keep `window_z` clear
  of the heights of the sheets.
- **Refused.** Superconducting layers (`set_superconductor` raises, and a layer put in
  `sim.superconductors` by hand makes `write_config()` raise), symmetry planes,
  periodic axes, PEC blocks, `mesh_grading` and `reuse_mesh` with a section.
- **Resource estimate.** There is no fit for the electrostatic problem, 2D or 3D, so
  `sim.estimate_resources()` returns an estimate with `available=False` and the reason.
  The DOF figures that `print_mesh_stats()` prints count the triangles of the 2D mesh,
  not its line and point elements.
- **Solver log.** The config of a section writes the same `Problem.Verbose` as a 3D
  run, so `load_static_solver_metrics` reads its log as shown above. The parser has
  been checked against the log of a 3D run only.

## Capacitance

- [`CapacitanceMatrices`][gsim.palace.CapacitanceMatrices]
- [`load_capacitance`][gsim.palace.load_capacitance]

## Magnetostatic current sources

A [`MagnetostaticSim`][gsim.palace.MagnetostaticSim] drives a unit current around each
conductor loop in turn and returns the inductance matrix between the loops. Declare one
current source per loop between two ports on the same conductor:

```python
from gsim.palace import MagnetostaticSim

sim = MagnetostaticSim()  # PEC outer wall; metallic_boundaries=False for PMC
sim.set_geometry(transformer)  # ports P1/P2 and S1/S2
sim.set_stack()
sim.set_airbox(margin_x=100, margin_y=100, z_above=150, z_below=150)
sim.add_current_source("primary", plus_port="P1", minus_port="P2")
sim.add_current_source("secondary", plus_port="S1", minus_port="S2")
print(sim.resolve_current_sources())  # sheet, Direction and net, before meshing
sim.set_output_dir("./palace-sim")
sim.mesh(refined_mesh_size=1.0, max_mesh_size=30)
inductance = sim.load_inductance(sim.run())
inductance.mutual_inductance("primary", "secondary")  # in H, signed
inductance.coupling("primary", "secondary")
inductance.pairs()  # every self and mutual inductance, as a table
assert not inductance.problems()
```

- **Where the current enters.** gsim bridges the gap between the two port faces with a
  vertical sheet through the thickness of the conductor layer, which carries the source
  current. The ports either face each other across a gap (a cut in a trace), or are
  side-by-side leads that point the same way (the two leads of a coil); the sheet then
  spans the gap between the inner edges of the leads. Both ports sit on one conductor
  layer, inferred from their GDS layer unless `layer=` is given.
- **The gap is part of the loop.** The sheet takes the place of the metal across the
  gap, so the gap width changes the inductance. Keep it small against the loop.
- **Sign convention.** A unit current enters the conductor at `plus_port` and leaves it
  at `minus_port`. A mutual inductance is positive when the two loops' fluxes add.
  Swapping `plus_port` and `minus_port` of one source flips the sign of its row and
  column; the self inductances do not change. The rows follow the order the sources
  were added in.
- **Return path.** The drawn metal that joins the two ports closes the loop; it must be
  one connected net, or `resolve_current_sources()` reports an open loop. Every other
  conductor is a perfect conductor with no source, so a closed one (a ground ring, a
  patterned shield, an unconnected underpass) screens the field; `validate_config()`
  warns about each and the component should leave it out. The generic
  `gf.components.inductor` has an unconnected metal1 underpass that triggers this
  warning.
- **Net names.** `ResolvedCurrentSource.net` is the name `sim.nets()` gives that metal,
  so it is named by the electrical ports only, even when a source sits on optical ports.
- **External inductance.** Conductors are perfect conductors, as Palace's magnetostatic
  solver requires: the current flows on their surfaces, so the matrix is the
  high-frequency external inductance, without internal or kinetic inductance.
  Conductivities are not used. A perfect conductor crowds the current towards the
  inside of each loop, so filament formulas along the trace centrelines overestimate
  the |M| of nearby loops by about 10 %.
- **Outer wall.** The outer wall of the domain is a perfect electric conductor by
  default (`metallic_boundaries=True`). `metallic_boundaries=False` makes it a perfect
  magnetic conductor. The two runs bracket the open-space value: an energy bound for
  the self inductances, a first-order bracket for the mutual inductances. Their mean
  cancels the first-order wall error. An absorbing wall is refused, since Palace
  ignores it in a magnetostatic solve.
- **Airbox and mesh.** Keep every airbox extent (`margin_x`, `margin_y`, `z_above`,
  `z_below`) at least as large as the larger lateral side of the meshed conductors
  (for a `(low, high)` margin, each side);
  marker layers that are not meshed do not count. `validate_config()` warns
  otherwise. Set `refined_mesh_size` to at most half the trace width, or pass
  `auto_size=True`, and keep `max_mesh_size` coarse in the large airbox. `fmax` has no
  effect on a static solve.
- **Convergence.** A magnetostatic solve that did not converge still exits normally
  and writes a plausible matrix. `load_inductance` reads the run's `palace.log` and
  raises if a solve did not converge; `problems()` checks physics only (reciprocity,
  energy, |k| ≤ 1). Local runs keep `palace.log` next to the result tables.
- **Solver.** The linear solve is AMS-preconditioned conjugate gradients at a
  tolerance of 1e-8 (see [Solver settings](#solver-settings)).

See the [coupled-coil example](../nbs/palace_magnetostatic.md) for an IHP coil pair and
an analytic check.

## Inductance

- [`InductanceMatrix`][gsim.palace.InductanceMatrix]
- [`load_inductance`][gsim.palace.load_inductance]

## Saved fields and S-parameters

`load_fields` accepts a simulation directory, Palace output directory, or results
dictionary. Driven, BoundaryMode, and Eigenmode volume and boundary outputs are
supported. Enable field saving with `save_step >= 1` for driven simulations or
`save >= 1` for eigenmode simulations.

```python
from gsim.palace.results import load_fields

fields = load_fields("eigenmode_sim/output/palace", mode=1)
electric = fields["E_real"] + 1j * fields["E_imag"]
assert electric.shape == (fields.n_points, 3)
surface = load_fields("eigenmode_sim/output/palace", mode=1, boundary=True)
```

`mode=1` selects `Cycle000001` from Eigenmode or BoundaryMode output; a missing
mode or a mode containing only mesh metadata raises an error. Use `cycle=N` to
select an exact ParaView cycle instead, including metadata cycles. Omit both
selectors to load the last cycle containing solution fields, skipping final
`Indicator`, `Rank`, or `attribute` arrays. `mode` and `cycle` are mutually
exclusive. For driven output, `excitation=N` selects the excitation directory.
A missing excitation now raises `FileNotFoundError` instead of selecting another
excitation. Metadata-only output raises `ValueError` by default; explicit `cycle=N`
still permits inspecting that metadata. Mode/cycle selection was also checked
against saved Palace Floquet run `palace-552ac5e8`, in addition to synthetic tests.

`load_sparams` converts frequency, dB magnitude, and degree phase columns to
floating-point arrays. A whitespace-padded `-inf` dB value remains negative
infinity and converts to exact zero, without a magnitude floor:

```python
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from gsim.palace.results import load_sparams

with TemporaryDirectory() as directory:
    output = Path(directory)
    (output / "port-S.csv").write_text(
        "f (GHz), |S[2][1]| (dB), arg(S[2][1]) (deg.)\n"
        "1.0,   -inf   , 0.0\n"
    )
    parameters = load_sparams(output)
    assert np.isneginf(parameters.s21.db[0])
    assert parameters.s21.complex[0] == 0j
    assert parameters.to_skrf().s[0, 1, 0] == 0j
```

Malformed numeric cells reject the entire CSV, including otherwise valid rows.
Errors report the path, column and one-based **data row**, excluding the header
and blank lines. NaN, positive infinity and empty numeric cells raise `ValueError`;
phase and frequency must be finite, while dB magnitudes permit negative infinity.

## Wirebonds

3-D wirebonds bridge conductors that are separate on a 2-D layout layer, such as a
chip pad and a package lead or two ground planes across an etched lane. Add one with
`sim.add_wirebond(start, end, ...)`; the anchors can be ports, port names or `(x, y, z)` /
`(x, y)` coordinates. Port anchors take their height from the stack layer unless
`start_z` / `end_z` or `start_layer` / `end_layer` override it.

```python
sim = pa.DrivenSim()
sim.set_geometry(component)
sim.set_stack(stack)
sim.add_wirebond(
    "chip_signal",
    "package_signal",
    height=150.0,
    profile="jedec4",
    diameter=25.0,
    material="gold",
    conductor_model="auto",
)
sim.mesh()
```

The centerline follows `profile="jedec4"`, `"jedec5"`, `"low"` or `"custom"`
(with local `(s, z)` `waypoints`). Bends are tangent circular fillets and the ends
land vertically on the pads, so the loop keeps the requested `height` and the
sweep has no grazing-angle slivers. The cross-section defaults to an equal-area
hexagon; `cross_section="oct"`, `"circle"` or `"ribbon"` (with `ribbon_width` and
`ribbon_thickness`) are also available. Use `sizing="equal_perimeter"` when
high-frequency surface resistance matters more than DC resistance. See
[`WirebondConfig`][gsim.palace.WirebondConfig] for all fields and defaults.

`material` is looked up first in the current stack's `materials`, then in gsim's
built-in material database, so a stack override wins and the database supplies a
default conductivity when the stack does not list the metal.

`conductor_model` selects how Palace treats the wire:

- `"pec"` makes a hollow perfect-conductor boundary. The wire interior is excluded
  from the meshed material.
- `"surface_impedance"` makes a hollow skin with Palace's thick-wall impedance
  boundary (no `Thickness`), for frequencies where the wire shows a clear skin effect.
- `"solve_inside"` meshes the conductor volume with the material conductivity, for
  lower frequencies or surface-impedance comparisons.
- `"auto"` (the default) picks surface impedance when the wire radius exceeds 8
  skin depths at the lowest simulated frequency and `solve_inside` otherwise.
  Magnetostatic simulations force PEC and reject lossy models.

`"auto"` is resolved when the mesh is built, from the driven `fmin` or the
eigenmode target. It does not follow a later `set_driven()` on its own: change
`conductor_model` explicitly or rebuild the mesh after changing the sweep.

A wirebond whose anchors land on different nets joins them in electrostatic net
extraction; `net="terminal_name"` assigns it to a terminal explicitly.

Each wirebond becomes the physical group `wirebond_<name>` in the mesh, and
`sim.mesh_groups` records its surface or volume. Re-adding a wirebond with an
existing `name` replaces it; if the new declaration fails validation, the old
wirebond stays in place. `sim.plot_wirebonds_3d()` and
`sim.export_wirebonds_3d("preview.glb")` show the loop without meshing, and
`sim.export_gmsh_geometry("wirebonds.brep")` writes the layout conductors and
wirebond solids for inspection in Gmsh. See the [wirebond transitions
notebook](../nbs/palace_wirebond.md) and the [QPDK resonator with
wirebonds](../nbs/palace_qpdk_wirebonds.md) for worked examples.

## Mesh

Presets select mesh-size targets near conductors and in the bulk. Explicit
`refined_mesh_size` and `max_mesh_size` arguments override those targets.
`auto_size=True` only scales a preset when `refined_mesh_size` is omitted;
an explicit size is always preserved, even with `auto_size=True`.

Feature detection merges touching polygons on each conductor layer before
checking trace/neck widths and gaps, including notches and holes. Distances
below two layout database units are ignored as grid artifacts. Gap searches
for sizing stop at the smallest width already found (and at 500 um); larger
gaps cannot change the size. Cross-layer spacing and arbitrary tapered or
curved widths are not measured.

Resolution warnings compare the **effective** size with the detected conductor
feature divided by `cells_per_feature` (2 by default). They suggest a smaller
explicit size when an override is present. This feature-based rule is a heuristic;
mesh validation and a lack of warnings do not establish convergence of resonance
frequencies, Q, or S-parameters. Compare results across mesh refinements.

`sim.mesh()` also reports **Estimated Field DOFs** for tetrahedral 3D driven and
eigenmode problems, using the configured field order. For order 2, the estimate
is `2 * unique_edges + 2 * unique_triangular_faces`, counting interior and shared
entities once. Geometry order and field order are separate. This is the input
mesh count before Palace splits interior boundaries, applies periodic constraints
or refines the mesh; it is not a bound on the final solve size. Other problem
types and mixed/non-tetrahedral meshes have a `null` estimate.

Mesh results expose a JSON-compatible `result.metadata` dictionary, also written
to `metadata.json` beside the mesh and included in cloud input uploads:

```python
result = sim.mesh()
metadata = result.metadata
metadata["schema_version"]  # 1
metadata["mesh"]["topology"]  # edges and triangular_faces
metadata["mesh"]["field_dofs"]["estimated_field_dofs"]
metadata["mesh"]["kappa"]["max"]  # numerical distortion, not formatted text
```

`sim.write_config()` refreshes the file using the effective config's field order,
problem type, solver settings and refinement controls. The result object is a
snapshot from meshing. Consumers should accept additional metadata keys so new
measurements can be added. Allocation rules remain in DataLab; these are sizing
hints. gsim sends supported tetrahedron and field-DOF counts to DataLab before
upload, including with older SDK versions. See
[cloud sizing metadata](cloud.md#sizing-metadata) for the calibration assumptions.
The root-level `metadata.json` name is reserved for these diagnostics. It is
excluded from the Palace result-cache key so measurements can evolve without
rerunning identical mesh/config inputs. The full `compute_dir_digest()` includes
the metadata by default; the cache key is not a complete bundle-integrity hash.

`sim.mesh()` reports **Worst element distortion, κ** in its summary. The value is
also available in `result.mesh_stats["kappa"]["max"]` and `sim.print_mesh_stats()`.
It uses Palace/MFEM's normalized Jacobian condition number: 1 is an ideal
equilateral tetrahedron; larger values indicate greater distortion. Curved
elements are sampled at their centers, so this is not a bound over their interiors.
Use it alongside SICN's signed validity check and solution convergence; κ alone
does not measure simulation accuracy. A numerically singular center is displayed
as infinite and stored as `max=None` with a nonzero `singular_elements` count.

- [`MeshConfig`][gsim.palace.MeshConfig]
- [`generate_mesh`][gsim.palace.generate_mesh]

### Zero-thickness conductors in boundary mode

A boundary-mode cross-section treats a metal layer thinner than 0.02 um as a
zero-thickness conductor, the same planar threshold the 3D mesh uses. Its strip
and grounds become curves on the dielectric interface, shared by the dielectrics
above and below, and are written under `Boundaries.PEC` as `<layer>_pec`
whatever the layer's conductivity, since a sheet has no thickness to take a
surface impedance from. `add_sheet_impedance` replaces PEC with a sheet
impedance. Thicker metal keeps its outline as a hole, as before.
An impedance path around a sheet is a closed loop that encloses the sheet in the
dielectric.

### Feature-based sizing

Automatic sizing uses a same-layer geometry heuristic. Touching and overlapping
conductor polygons are merged before measuring widths and spacing. Nearly
parallel opposing edges reveal narrow traces and necks; spacing checks also
include notches and holes within one connected conductor. Polygon bounding boxes
provide a fallback for shapes without suitable opposing edges.

Zero distances and distances below two layout database units are ignored. Gap
searches are limited to 500 um; cross-layer gaps and arbitrary tapered or curved
widths are not measured. These limitations make the estimate useful for choosing
an initial mesh, rather than establishing simulation accuracy. Compare results
across refinements before relying on resonance frequencies, Q, or S-parameters.

### Reuse a mesh

An eigenmode solve and driven sweeps of the same device can run on one mesh, so
the resonances and the S-parameters come from the same discretization and Gmsh
runs once. Mesh one simulation, then call `reuse_mesh` on the others instead of
`mesh()`. Here `component` has lumped ports `o1` and `o2` on `topmetal2`, and
each driven sweep excites one of them:

```python
from gsim.palace import DrivenSim, EigenmodeSim

eigen = EigenmodeSim(absorbing_boundary=False)
eigen.set_output_dir("./eigen")
eigen.set_geometry(component)
eigen.set_stack(substrate_thickness=2.0)
eigen.add_port("o1", layer="topmetal2", length=5.0)
eigen.add_port("o2", layer="topmetal2", length=5.0)
eigen.set_eigenmode(num_modes=4, target=8e9)
eigen.mesh(preset="default")

for port in ("o1", "o2"):
    driven = DrivenSim(absorbing_boundary=False)
    driven.set_output_dir(f"./driven_{port}")
    driven.add_port(port, layer="topmetal2", length=5.0, excited=True)
    driven.reuse_mesh(eigen)  # copies the mesh; no Gmsh run
    driven.set_driven(fmin=7e9, fmax=10e9)
    driven.write_config()
```

The receiver copies the source's geometry, stack, airbox, PEC blocks, symmetry
plane and port declarations. It also takes the source's superconducting layers
(`set_superconductor`) as independent copies, like the material overrides; a
different setting of its own is replaced, with a logged warning. They are not a
mesh input, so changing them afterwards on either simulation never raises the
mesh-changed error. A port it declares itself, with the source's
geometry, keeps its own excitation, impedance and R/L/C; the other ports keep
the source's settings but are not excited, whatever the source excites. A
driven receiver needs at least one port it excites itself, declared with
`excited=True` or set on the copied port config. The
solver settings and the outer wall stay per simulation: with
`absorbing_boundary=False` the outer boundary is Palace's natural magnetic wall
(PMC), which reflects. Each simulation needs its own output directory, neither
the source's nor nested with it; `reuse_mesh` copies the `.msh` into it.

The copy is a snapshot. Re-meshing or editing the source does not reach the
receiver; call `reuse_mesh(source)` again to pick up the new mesh. The receiver's
layout is a flat copy of the source's: same polygons and ports, no instances.

The mesh fixes what it was built from: the layout polygons and component ports,
the stack layers and dielectric regions, which materials are air-like, the
airbox, PEC blocks, the symmetry plane and the port geometry (kind, layers,
length, offset). Each `write_config()` of a receiver checks these and raises
`ValueError` naming what changed. Undo the change, call `mesh()` on the
receiver to mesh its current state, or call `reuse_mesh(source)` again.
A stack from `set_stack(pdk_authoritative=True)` is rebuilt from the active PDK
at each check. Activating another PDK is refused if it changes any of these
inputs, or fails with the PDK's own error if the stack cannot be rebuilt. Its
material values are free, like any other material value, and reach the config.

A mesh made with `mesh(periodic_axis=...)` keeps its periodic faces out of the
absorbing boundary, and only a Floquet eigenmode solve conditions them. A receiver
with an absorbing outer wall (`absorbing_boundary=True`, or left unset without
wave ports) and no Floquet solve is refused at `write_config()`, because those
faces would reflect. Use `absorbing_boundary=False`, a Floquet
eigenmode, or `mesh()` on the receiver.
On a receiver that already holds a reused mesh, `reuse_mesh` takes the port
geometry and kind back from the source: each port the source declares keeps the
receiver's excitation, impedance and R/L/C, and ports the source lacks are
dropped. On a receiver without a reused mesh, a declared port that does not
match the source is refused instead.
Port settings, solver settings, mesh sizes and material values (permittivity,
loss tangent, conductor conductivity) stay free. The receiver's `mesh_config`
holds the settings the source's mesh was made with, after presets and
auto-sizing. The mesh was sized for the source's values, so check that it still resolves the new ones,
for example against a fresh `mesh()`.

Only driven and eigenmode simulations share meshes, in either direction.
`ElectrostaticSim` and `BoundaryModeSim` raise `ValueError`, and a mesh file or
`MeshResult` raises `TypeError`: a file alone has no physical-group or port
mappings. See
[`DrivenSim.reuse_mesh`][gsim.palace.driven.DrivenSim.reuse_mesh] and
[`EigenmodeSim.reuse_mesh`][gsim.palace.eigenmode.EigenmodeSim.reuse_mesh].

## Nets

- [`Nets`][gsim.palace.Nets]
- [`Net`][gsim.palace.Net]
- [`extract_nets`][gsim.palace.extract_nets]

## Stack

- [`LayerStack`][gsim.palace.LayerStack]
- [`Layer`][gsim.palace.Layer]

## Circuit Synthesis

- [`CircuitSynthesis`][gsim.palace.CircuitSynthesis]
- [`fit_rlc`][gsim.palace.fit_rlc]
- [`differential_impedance`][gsim.palace.differential_impedance]
- [`initial_guess_rlc`][gsim.palace.initial_guess_rlc]
- [`z_rlc`][gsim.palace.z_rlc]
- [`load_circuit_synthesis`][gsim.palace.load_circuit_synthesis]

## Fitting

- [`RLCFit`][gsim.palace.RLCFit]
- [`VectorFit`][gsim.palace.VectorFit]

## Parameter Conversions

- [`s_to_z`][gsim.palace.s_to_z]
- [`z_to_s`][gsim.palace.z_to_s]
- [`s_to_y`][gsim.palace.s_to_y]
- [`y_to_s`][gsim.palace.y_to_s]
- [`z_to_y`][gsim.palace.z_to_y]
- [`y_to_z`][gsim.palace.y_to_z]
- [`is_complete`][gsim.palace.is_complete]

## Transmission-line analysis

See [Transmission-line analysis](../transmission_line_analysis.md) for using
`load_sparams(...).to_skrf()` with scikit-rf's multiline TRL calibration,
physical impedance normalization and independent-length checks.

## Terminal S-parameters

See [Terminal (multi-pin) Wave Ports](../terminal_wave_ports.md) for the
conventions and a worked example.

::: gsim.palace.terminal
    options:
      show_source: false
