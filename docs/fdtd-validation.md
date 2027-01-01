# FDTD analytical validation

We tested GDSFactory+ FDTD on ten problems with known analytical solutions.
The tests cover reflection, guided modes, propagation in vacuum, cavity resonances and scattering.
The reported differences apply to the grids and sources listed under **Methods**.

The blue curve shows the 3D simulation. The dashed orange curve or marker shows the analytical prediction.
In the domain views, hatching marks the perfectly matched layer (PML) and purple marks the response monitor.
The field maps show the real part of the electric field on a linear scale, with negative values in blue and
positive values in red. Select a plot to open the full image.

<!-- markdownlint-disable MD033 -->

<style>
.md-typeset h2 .fdtd-icon {
  width: 3.8rem;
  margin: 0 .4rem 0 0;
  vertical-align: middle;
  border-radius: .35rem;
}
.fdtd-views {
  display: grid;
  grid-template-columns: minmax(0, 1fr) minmax(0, 1.24fr) minmax(0, 1fr);
  gap: .45rem;
  padding: .65rem .35rem;
  border: 1px solid var(--md-default-fg-color--lightest);
  border-radius: .5rem;
  background: white;
  color: #17243b;
  text-align: center;
  font-size: .68rem;
  line-height: 1.4;
}
.fdtd-views > div {
  display: grid;
  min-width: 0;
  grid-row: span 3;
  grid-template-rows: subgrid;
}
.fdtd-views > div + div { border-left: 1px solid #e5e7eb; padding-left: .4rem; }
.fdtd-views > div > span, .fdtd-views > div > strong { align-self: center; }
.fdtd-views small { font-size: .6rem; color: #475569; }
.fdtd-views a { display: block; cursor: zoom-in; }
.fdtd-views a img { display: block; width: 100%; margin: auto; }
.fdtd-spatial {
  display: grid;
  grid-template-columns: 1fr minmax(2.4rem, 27%);
  align-items: center;
  text-align: left;
  padding-inline: .15rem;
}
.fdtd-spatial img { grid-area: 1 / 2 / 3; width: 100%; margin: 0; }
.fdtd-key, .fdtd-scale {
  display: flex;
  flex-wrap: wrap;
  gap: .25rem .55rem;
  align-content: start;
  padding-inline: .15rem;
  color: #334155;
  font-size: .58rem;
}
.fdtd-key span { display: inline-flex; gap: .24rem; align-items: center; }
.fdtd-key span::before {
  content: "";
  width: .56rem;
  height: .56rem;
  border: 1px solid #345b972e;
  border-radius: 2px;
  background: var(--swatch);
}
.fdtd-key .pml::before { background: repeating-linear-gradient(135deg, #e1ecf7 0 2.5px, #89a8c8 2.5px 3.5px); }
.fdtd-key .line::before { width: .9rem; height: 0; border: 0; border-top: 2px dashed #6730ba; }
.fdtd-key .point::before { width: .38rem; height: .38rem; background: #6730ba; }
.fdtd-key .probe::before { border: 2px solid #6730ba; }
.fdtd-key .flux::before { border: 1.5px dashed #6730ba; }
.fdtd-scale { justify-content: center; align-items: center; gap: .25rem; }
.fdtd-scale i {
  width: 35%;
  height: .36rem;
  border-radius: 2px;
  background: linear-gradient(to right, #14459a, #f8f8f8, #c93523);
}
.fdtd-detail { display: block; background: white; max-width: 24rem; margin: auto; }
.fdtd-detail .fdtd-spatial { color: #17243b; padding: .35rem; grid-template-columns: 1fr 3rem; }
@media (max-width: 720px) {
  .fdtd-views { grid-template-columns: 1fr; gap: .65rem; }
  .fdtd-views > div { grid-row: auto; grid-template-rows: auto 1fr auto; gap: .35rem; }
  .fdtd-views > div + div { border: 0; border-top: 1px solid #e5e7eb; padding: .65rem 0 0; }
  .fdtd-views a img { max-width: 17rem; }
  .fdtd-views .fdtd-spatial { grid-template-columns: 1fr 3rem; }
  .fdtd-key { justify-content: center; }
}
</style>

## <img class="fdtd-icon" src="assets/fdtd-validation/icon-coating.png" alt=""> Quarter-wave coating

At **1550 nm**, destructive interference cancels the reflection in the analytical model.
The simulation gives **0.0026% reflectance** at this wavelength.

<div class="fdtd-views">
<div>
<div class="fdtd-spatial">
<strong>Simulation domain</strong>
<small>XZ (µm), y = 20 nm</small>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<span>
<a href="assets/fdtd-validation/coating-domain.png">
<img loading="lazy" src="assets/fdtd-validation/coating-domain.png"
     alt="Quarter-wave coating, simulation domain, XZ with PML and response monitor">
</a>
</span>
<div class="fdtd-key">
<span style="--swatch: #e9f3ff">Air</span>
<span style="--swatch: #83baf1">n = 1.55</span>
<span style="--swatch: #1c5896">n = 2.4025</span>
<span class="pml">PML</span>
<span class="line">Response monitor</span>
</div>
</div>
<div>
<strong>Reflectance</strong>
<span>
<a href="assets/fdtd-validation/coating-response.png">
<img loading="lazy" src="assets/fdtd-validation/coating-response.png"
     alt="Reflectance (%) versus Wavelength (nm). GDSF+ FDTD, Analytical">
</a>
</span>
<small>Normal incidence</small>
</div>
<div>
<div class="fdtd-spatial">
<strong>Re(Eₓ) · 1550 nm</strong>
<small>XZ (µm), y = 20 nm</small>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<span>
<a href="assets/fdtd-validation/coating-field-full.png">
<img loading="lazy" src="assets/fdtd-validation/coating-field.png"
     alt="Quarter-wave coating, XZ, linear scale, Re(Eₓ) at 1550 nm">
</a>
</span>
<div class="fdtd-scale" aria-label="Linear field scale">≤ −2400<i></i>≥ 2400</div>
</div>
</div>

<details>
<summary>Methods</summary>
<p><strong>FDTD</strong> A Gaussian beam (2.4 µm waist radius) starts 3.6 µm below a 250 nm coating (n = 1.55) on a
substrate (n = 2.4025) at normal incidence. We sum Eₓ over a 14 × 14 µm monitor 300 nm before the surface. A vacuum
run gives E₀ for R = |(E − E₀)/E₀|² at 201 wavelengths.</p>
<p><strong>Analytical</strong> Normal-incidence reflectance from the transfer matrix in
<a href="https://arxiv.org/pdf/1603.02720#page=7">Byrnes, Eqs. 13–15 and 23</a>.</p>
<p><strong>Grid</strong> 40 nm · 422 × 422 × 304 · 54,137,536 cells · 3D FDTD · Cloud</p>
<p><strong>CPML</strong> 30 / 30 / 32 cells per face along x / y / z</p>
<p><strong>Field</strong> Linear scale in solver units from −2400 to +2400.</p>
</details>

## <img class="fdtd-icon" src="assets/fdtd-validation/icon-mirror.png" alt=""> Multilayer dielectric mirror

Four pairs of alternating high- and low-index layers reflect **93.56%** of the incident power
at 1550 nm. The transfer matrix predicts **93.50%**.

<div class="fdtd-views">
<div>
<div class="fdtd-spatial">
<strong>Simulation domain</strong>
<small>XZ (µm), y = 15 nm</small>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<span>
<a href="assets/fdtd-validation/mirror-domain.png">
<img loading="lazy" src="assets/fdtd-validation/mirror-domain.png"
     alt="Multilayer dielectric mirror, simulation domain, XZ with PML and response monitor">
</a>
</span>
<div class="fdtd-key">
<span style="--swatch: #e9f3ff">Air</span>
<span style="--swatch: #1c5896">n = 2.5833</span>
<span style="--swatch: #83baf1">n = 1.55</span>
<span class="pml">PML</span>
<span class="line">Response monitor</span>
</div>
</div>
<div>
<strong>Reflectance</strong>
<span>
<a href="assets/fdtd-validation/mirror-response.png">
<img loading="lazy" src="assets/fdtd-validation/mirror-response.png"
     alt="Reflectance (%) versus Wavelength (nm). GDSF+ FDTD, Analytical">
</a>
</span>
<small>Normal incidence</small>
</div>
<div>
<div class="fdtd-spatial">
<strong>Re(Eₓ) · 1550 nm</strong>
<small>XZ (µm), y = 15 nm</small>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<span>
<a href="assets/fdtd-validation/mirror-field-full.png">
<img loading="lazy" src="assets/fdtd-validation/mirror-field.png"
     alt="Multilayer dielectric mirror, XZ, linear scale, Re(Eₓ) at 1550 nm">
</a>
</span>
<div class="fdtd-scale" aria-label="Linear field scale">≤ −2100<i></i>≥ 2100</div>
</div>
</div>

<details>
<summary>Methods</summary>
<p><strong>FDTD</strong> A Gaussian beam (2.4 µm waist radius) starts 3.6 µm below four pairs of 150 nm and 250 nm
layers (n = 2.5833 and 1.55) in air at normal incidence. We sum Eₓ over a 14 × 14 µm monitor 300 nm before the
surface. A vacuum run gives E₀ for R = |(E − E₀)/E₀|² at 201 wavelengths.</p>
<p><strong>Analytical</strong> Normal-incidence reflectance from the transfer matrix in
<a href="https://arxiv.org/pdf/1603.02720#page=7">Byrnes, Eqs. 13–15 and 23</a>.</p>
<p><strong>Grid</strong> 30 nm · 562 × 562 × 400 · 126,337,600 cells · 3D FDTD · Cloud</p>
<p><strong>CPML</strong> 40 / 40 / 48 cells per face along x / y / z</p>
<p><strong>Field</strong> Linear scale in solver units from −2100 to +2100.</p>
</details>

## <img class="fdtd-icon" src="assets/fdtd-validation/icon-interface.png" alt=""> Reflection at an angle

At **Brewster’s angle (56.31°)**, the Fresnel equations predict zero TM reflectance at the air–glass interface.
The simulation gives **0.00014% for TM** and **14.71% for TE**. Both curves come from the angular
components of one Gaussian beam centered at 24°.

<div class="fdtd-views">
<div>
<div class="fdtd-spatial">
<strong>Simulation domain</strong>
<small>YZ (µm), x = 16 nm</small>
<img src="assets/fdtd-validation/axes-yz.png" alt="y points right, z points up, x points out of the page">
</div>
<span>
<a href="assets/fdtd-validation/fresnel-domain.png">
<img loading="lazy" src="assets/fdtd-validation/fresnel-domain.png"
     alt="Reflection at an angle, simulation domain, YZ with PML and response monitor">
</a>
</span>
<div class="fdtd-key">
<span style="--swatch: #e9f3ff">Air</span>
<span style="--swatch: #1c5896">Glass n = 1.5</span>
<span class="pml">PML</span>
<span class="line">Response monitor</span>
</div>
</div>
<div>
<strong>TE and TM reflectance</strong>
<span>
<a href="assets/fdtd-validation/fresnel-te.png">
<img loading="lazy" src="assets/fdtd-validation/fresnel-te.png"
     alt="TE reflectance (%) versus Incidence angle from normal (°). GDSF+ FDTD, Analytical (Fresnel)">
</a>
<a href="assets/fdtd-validation/fresnel-tm.png">
<img loading="lazy" src="assets/fdtd-validation/fresnel-tm.png"
     alt="TM reflectance (%) versus Incidence angle from normal (°). GDSF+ FDTD, Analytical (Fresnel)">
</a>
</span>
<small>1550 nm</small>
</div>
<div>
<div class="fdtd-spatial">
<strong>Re(Eₓ) · 1550 nm</strong>
<small>YZ (µm), x = 16 nm</small>
<img src="assets/fdtd-validation/axes-yz.png" alt="y points right, z points up, x points out of the page">
</div>
<span>
<a href="assets/fdtd-validation/fresnel-field-full.png">
<img loading="lazy" src="assets/fdtd-validation/fresnel-field.png"
     alt="Reflection at an angle, YZ, linear scale, Re(Eₓ) at 1550 nm">
</a>
</span>
<div class="fdtd-scale" aria-label="Linear field scale">≤ −2000<i></i>≥ 2000</div>
</div>
</div>

<details>
<summary>Methods</summary>
<p><strong>FDTD</strong> A Gaussian beam (1550 nm, 2.1 µm waist radius) illuminates glass (n = 1.5) at 24°. The
source and 23.6 × 23.6 µm monitor sit 3.2 µm and 288 nm below the surface, respectively. We project Eₓ (TE) and Eᵧ
(TM) onto angles from 0° to 60° in the YZ plane and calculate R = |(E − E₀)/E₀|² using a vacuum run.</p>
<p><strong>Analytical</strong> Fresnel reflectance from
<a href="https://arxiv.org/pdf/1603.02720#page=5">Byrnes, Eqs. 6 and 23</a>.</p>
<p><strong>Grid</strong> 32 nm · 828 × 828 × 368 · 252,294,912 cells · 3D FDTD · Cloud</p>
<p><strong>CPML</strong> 38 / 38 / 48 cells per face along x / y / z · extra damping off</p>
<p><strong>Field</strong> Linear scale in solver units from −2000 to +2000.</p>
</details>

## <img class="fdtd-icon" src="assets/fdtd-validation/icon-slab.png" alt=""> Slab waveguide, TE₀

The phase of the electric field along the silicon slab gives an effective index of
**2.8586** at 1550 nm. The TE₀ dispersion relation gives **2.8577**.

<div class="fdtd-views">
<div>
<div class="fdtd-spatial">
<strong>Simulation domain</strong>
<small>XY (µm), z = 120 nm</small>
<img src="assets/fdtd-validation/axes-xy.png" alt="x points right, y points up, z points out of the page">
</div>
<span>
<a href="assets/fdtd-validation/slab-te-domain.png">
<img loading="lazy" src="assets/fdtd-validation/slab-te-domain.png"
     alt="Slab waveguide · TE₀, simulation domain, XY with PML and response monitor">
</a>
</span>
<div class="fdtd-key">
<span style="--swatch: #e9f3ff">Silica</span>
<span style="--swatch: #1c5896">Si 225 nm</span>
<span class="pml">PML</span>
<span class="line">Response monitor</span>
</div>
</div>
<div>
<strong>Effective index</strong>
<span>
<a href="assets/fdtd-validation/slab-te-response.png">
<img loading="lazy" src="assets/fdtd-validation/slab-te-response.png"
     alt="TE₀ effective index versus Wavelength (nm). GDSF+ FDTD, Analytical">
</a>
</span>
<small>TE₀</small>
</div>
<div>
<div class="fdtd-spatial">
<strong>Re(Eᵧ) · 1550 nm</strong>
<small>XY (µm), z = 120 nm</small>
<img src="assets/fdtd-validation/axes-xy.png" alt="x points right, y points up, z points out of the page">
</div>
<span>
<a href="assets/fdtd-validation/slab-te-field-full.png">
<img loading="lazy" src="assets/fdtd-validation/slab-te-field.png"
     alt="Slab waveguide · TE₀, XY, linear scale, Re(Eᵧ) at 1550 nm">
</a>
</span>
<div class="fdtd-scale" aria-label="Linear field scale">≤ −5.1<i></i>≥ 5.1</div>
</div>
</div>

<details>
<summary>Methods</summary>
<p><strong>FDTD</strong> A TE-like mode travels through an input guide 8.4 µm wide and enters the 10.8 µm wide slab
at x = 0.6 µm. The 225 nm silicon slab (n = 3.47) sits in silica (n = 1.44). We calculate the effective index from
the unwrapped Eᵧ phase change between the samples nearest x = 3 and 8 µm.</p>
<p><strong>Analytical</strong> We solve the TE₀ slab dispersion relation in
<a href="https://ocw.mit.edu/courses/res-6-002-electromagnetic-field-theory-a-problem-solving-approach-spring-2008/MITRES_6_002S08_chapter8.pdf#page=82">
Zahn, §8-7-2, Eq. 18</a> for silica cladding.</p>
<p><strong>Grid</strong> 15 nm · 857 × 830 × 320 · 227,619,200 cells · 3D FDTD · Cloud</p>
<p><strong>CPML</strong> 54 / 54 / 64 cells per face along x / y / z · extra damping off</p>
<p><strong>Field</strong> Linear scale in solver units from −5.1 to +5.1.</p>
<div class="fdtd-detail">
<div class="fdtd-spatial">
<strong>Cross-section through the port (XZ)</strong>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<a href="assets/fdtd-validation/slab-port.png">
<img loading="lazy" src="assets/fdtd-validation/slab-port.png"
     alt="XZ cross-section of the 225 nm silicon slab at the input port">
</a>
</div>
</details>

## <img class="fdtd-icon" src="assets/fdtd-validation/icon-slab.png" alt=""> Slab waveguide, TM₀

Switching the input polarization excites the fundamental TM mode in the same slab.
At 1550 nm, the simulated effective index is **2.0840** and the analytical value is **2.0864**.

<div class="fdtd-views">
<div>
<div class="fdtd-spatial">
<strong>Simulation domain</strong>
<small>XY (µm), z = 112.5 nm</small>
<img src="assets/fdtd-validation/axes-xy.png" alt="x points right, y points up, z points out of the page">
</div>
<span>
<a href="assets/fdtd-validation/slab-tm-domain.png">
<img loading="lazy" src="assets/fdtd-validation/slab-tm-domain.png"
     alt="Slab waveguide · TM₀, simulation domain, XY with PML and response monitor">
</a>
</span>
<div class="fdtd-key">
<span style="--swatch: #e9f3ff">Silica</span>
<span style="--swatch: #1c5896">Si 225 nm</span>
<span class="pml">PML</span>
<span class="line">Response monitor</span>
</div>
</div>
<div>
<strong>Effective index</strong>
<span>
<a href="assets/fdtd-validation/slab-tm-response.png">
<img loading="lazy" src="assets/fdtd-validation/slab-tm-response.png"
     alt="TM₀ effective index versus Wavelength (nm). GDSF+ FDTD, Analytical">
</a>
</span>
<small>TM₀</small>
</div>
<div>
<div class="fdtd-spatial">
<strong>Re(E<sub>z</sub>) · 1550 nm</strong>
<small>XY (µm), z = 112.5 nm</small>
<img src="assets/fdtd-validation/axes-xy.png" alt="x points right, y points up, z points out of the page">
</div>
<span>
<a href="assets/fdtd-validation/slab-tm-field-full.png">
<img loading="lazy" src="assets/fdtd-validation/slab-tm-field.png"
     alt="Slab waveguide · TM₀, XY, linear scale, Re(Ez) at 1550 nm">
</a>
</span>
<div class="fdtd-scale" aria-label="Linear field scale">≤ −3.5<i></i>≥ 3.5</div>
</div>
</div>

<details>
<summary>Methods</summary>
<p><strong>FDTD</strong> A TM-like mode travels through an input guide 8.4 µm wide and enters the 10.8 µm wide slab
at x = 0.6 µm. The 225 nm silicon slab (n = 3.47) sits in silica (n = 1.44). We calculate the effective index from
the unwrapped E<sub>z</sub> phase change between the samples nearest x = 3 and 8 µm.</p>
<p><strong>Analytical</strong> We solve the TM₀ slab dispersion relation in
<a href="https://ocw.mit.edu/courses/res-6-002-electromagnetic-field-theory-a-problem-solving-approach-spring-2008/MITRES_6_002S08_chapter8.pdf#page=80">
Zahn, §8-7-1, Eq. 8</a> for silica cladding.</p>
<p><strong>Grid</strong> 20 nm · 642 × 622 × 240 · 95,837,760 cells · 3D FDTD · Cloud</p>
<p><strong>CPML</strong> 40 / 40 / 48 cells per face along x / y / z · extra damping off</p>
<p><strong>Field</strong> Linear scale in solver units from −3.5 to +3.5.</p>
<div class="fdtd-detail">
<div class="fdtd-spatial">
<strong>Cross-section through the port (XZ)</strong>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<a href="assets/fdtd-validation/slab-port.png">
<img loading="lazy" src="assets/fdtd-validation/slab-port.png"
     alt="XZ cross-section of the 225 nm silicon slab at the input port">
</a>
</div>
</details>

## <img class="fdtd-icon" src="assets/fdtd-validation/icon-dipole.png" alt=""> Dipole in vacuum

The phase of a dipole field depends on the distance from the source.
Between probes at 1.2 and 2.4 µm, the optical path at 1550 nm is **1173.76 nm**
in the simulation and **1173.38 nm** in the dipole solution.

<div class="fdtd-views">
<div>
<div class="fdtd-spatial">
<strong>Simulation domain</strong>
<small>XZ (µm), y = 12.5 nm</small>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<span>
<a href="assets/fdtd-validation/dipole-domain.png">
<img loading="lazy" src="assets/fdtd-validation/dipole-domain.png"
     alt="Dipole in vacuum, simulation domain, XZ with PML and response monitor">
</a>
</span>
<div class="fdtd-key">
<span style="--swatch: #e9f3ff">Vacuum</span>
<span class="pml">PML</span>
<span class="point">Response monitor</span>
</div>
</div>
<div>
<strong>Optical path</strong>
<span>
<a href="assets/fdtd-validation/dipole-response.png">
<img loading="lazy" src="assets/fdtd-validation/dipole-response.png"
     alt="Optical path (nm) versus Wavelength (nm). GDSF+ FDTD, Analytical">
</a>
</span>
<small>2.4 µm from source</small>
</div>
<div>
<div class="fdtd-spatial">
<strong>Re(Eₓ) · 1550 nm</strong>
<small>XZ (µm), y = 12.5 nm</small>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<span>
<a href="assets/fdtd-validation/dipole-field-full.png">
<img loading="lazy" src="assets/fdtd-validation/dipole-field.png"
     alt="Dipole in vacuum, XZ, linear scale, Re(Eₓ) at 1550 nm">
</a>
</span>
<div class="fdtd-scale" aria-label="Linear field scale">≤ −0.02<i></i>≥ 0.02</div>
</div>
</div>

<details>
<summary>Methods</summary>
<p><strong>FDTD</strong> An x-directed electric dipole radiates in vacuum. We read Eₓ along a single line of grid
points and convert the unwrapped phase difference from the 1.2 µm probe into optical path. The spectrum uses the
probe at 2.4 µm.</p>
<p><strong>Analytical</strong> We evaluate the Hertzian dipole field at θ = 90° using
<a href="https://ocw.mit.edu/courses/6-013-electromagnetics-and-applications-spring-2009/MIT6_013S09_chap10.pdf#page=8">
Staelin, Eq. 10.2.6</a>.</p>
<p><strong>Grid</strong> 25 nm · 546 × 546 × 672 · 200,333,952 cells · 3D FDTD · Local</p>
<p><strong>CPML</strong> 80 cells per face · extra damping off</p>
<p><strong>Field</strong> Linear scale in solver units. Colors saturate at ±0.02.</p>
<p><strong>Distance sweep at 1550 nm</strong></p>
<div class="fdtd-detail">
<a href="assets/fdtd-validation/dipole-distance.png">
<img loading="lazy" src="assets/fdtd-validation/dipole-distance.png"
     alt="Optical path (nm) versus Distance from dipole (nm). GDSF+ FDTD, Analytical">
</a>
</div>
</details>

## <img class="fdtd-icon" src="assets/fdtd-validation/icon-sphere.png" alt=""> Field at the center of a dielectric sphere

A dipole outside the sphere excites a field inside it. At 1550 nm, the phase shift at the
center corresponds to **227.73 nm** of optical path relative to vacuum. Mie theory gives **227.11 nm**.

<div class="fdtd-views">
<div>
<div class="fdtd-spatial">
<strong>Simulation domain</strong>
<small>XZ (µm), y = 0 nm</small>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<span>
<a href="assets/fdtd-validation/sphere-domain.png">
<img loading="lazy" src="assets/fdtd-validation/sphere-domain.png"
     alt="Dielectric sphere, simulation domain, XZ with PML and response monitor">
</a>
</span>
<div class="fdtd-key">
<span style="--swatch: #e9f3ff">Vacuum</span>
<span style="--swatch: #1c5896">Dielectric n = 2</span>
<span class="pml">PML</span>
<span class="point">Response monitor</span>
</div>
</div>
<div>
<strong>Optical path</strong>
<span>
<a href="assets/fdtd-validation/sphere-response.png">
<img loading="lazy" src="assets/fdtd-validation/sphere-response.png"
     alt="Optical path (nm) versus Wavelength (nm). GDSF+ FDTD, Analytical">
</a>
</span>
<small>Sphere center</small>
</div>
<div>
<div class="fdtd-spatial">
<strong>Re(Eₓ) · 1550 nm</strong>
<small>XZ (µm), y = 0 nm</small>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<span>
<a href="assets/fdtd-validation/sphere-field-full.png">
<img loading="lazy" src="assets/fdtd-validation/sphere-field.png"
     alt="Dielectric sphere, XZ, linear scale, Re(Eₓ) at 1550 nm">
</a>
</span>
<div class="fdtd-scale" aria-label="Linear field scale">≤ −0.04<i></i>≥ 0.04</div>
</div>
</div>

<details>
<summary>Methods</summary>
<p><strong>FDTD</strong> An x-directed dipole sits 1.2 µm from the center of a sphere (radius 375 nm, n = 2). We
divide Eₓ at the center by the field in vacuum and convert the phase shift to an optical path.</p>
<p><strong>Analytical</strong> We use the phase of the internal Mie coefficient d₁ from
<a href="https://arxiv.org/pdf/1511.02931#page=3">Tribelsky &amp; Miroshnichenko, Eq. 2.6</a>, conjugated for the solver’s time convention.</p>
<p><strong>Grid</strong> 10 nm · 542 × 542 × 592 · 173,908,288 cells · 3D FDTD · Cloud</p>
<p><strong>CPML</strong> 90 / 90 / 96 cells per face along x / y / z</p>
<p><strong>Field</strong> Linear scale in solver units. Colors saturate at ±0.04.</p>
</details>

## <img class="fdtd-icon" src="assets/fdtd-validation/icon-cavity.png" alt=""> Rectangular cavity, TM₁₁₀

The simulated resonance peaks at **1536.4 nm**. The analytical wavelength for a cavity
with perfectly conducting walls is **1536.443 nm**.

<div class="fdtd-views">
<div>
<div class="fdtd-spatial">
<strong>Simulation domain</strong>
<small>XY (µm), z = 306.25 nm</small>
<img src="assets/fdtd-validation/axes-xy.png" alt="x points right, y points up, z points out of the page">
</div>
<span>
<a href="assets/fdtd-validation/cavity-110-domain.png">
<img loading="lazy" src="assets/fdtd-validation/cavity-110-domain.png"
     alt="Rectangular cavity · TM₁₁₀, simulation domain, XY with PML and response monitor">
</a>
</span>
<div class="fdtd-key">
<span style="--swatch: #e9f3ff">Vacuum</span>
<span style="--swatch: #153e71">PEC wall</span>
<span class="pml">PML</span>
<span class="probe">Response monitor</span>
</div>
</div>
<div>
<strong>Probe amplitude</strong>
<span>
<a href="assets/fdtd-validation/cavity-110-response.png">
<img loading="lazy" src="assets/fdtd-validation/cavity-110-response.png"
     alt="|Ez| (solver units) versus Wavelength (nm). GDSF+ FDTD, Analytical">
</a>
</span>
<small>TM₁₁₀</small>
</div>
<div>
<div class="fdtd-spatial">
<strong>Re(E<sub>z</sub>) · 1536.4 nm</strong>
<small>XY (µm), z = 306.25 nm</small>
<img src="assets/fdtd-validation/axes-xy.png" alt="x points right, y points up, z points out of the page">
</div>
<span>
<a href="assets/fdtd-validation/cavity-110-field-full.png">
<img loading="lazy" src="assets/fdtd-validation/cavity-110-field.png"
     alt="Rectangular cavity · TM₁₁₀, XY, linear scale, Re(Ez) at 1536.4 nm">
</a>
</span>
<div class="fdtd-scale" aria-label="Linear field scale">≤ −12<i></i>≥ 12</div>
</div>
</div>

<details>
<summary>Methods</summary>
<p><strong>FDTD</strong> A z-directed dipole at x = 0.6 µm excites a 1.2 × 1 × 0.6 µm vacuum cavity with
experimental perfect electric conductor (PEC) walls. At the 24,000-step limit we read |E<sub>z</sub>| at one
central grid point on the probe.</p>
<p><strong>Analytical</strong> The TM₁₁₀ resonance is 1536.443 nm from
<a href="https://ocw.mit.edu/courses/6-013-electromagnetics-and-applications-spring-2009/MIT6_013S09_chap09.pdf#page=34">
Staelin, Eq. 9.4.3</a> with mode indices (1, 1, 0).</p>
<p><strong>Grid</strong> 12.5 nm · 186 × 170 × 176 · 5,565,120 cells · 3D FDTD · Local · Fixed duration</p>
<p><strong>CPML</strong> 12 / 12 / 16 cells per face along x / y / z outside the PEC walls</p>
<p><strong>Field</strong> Linear scale in solver units. Colors saturate at ±12.</p>
</details>

## <img class="fdtd-icon" src="assets/fdtd-validation/icon-cavity.png" alt=""> Rectangular cavity, TM₂₁₀

Moving the dipole off center excites a mode with two lobes along x.
The peak is at **1029.1 nm**, compared with **1028.992 nm** from the cavity dimensions.

<div class="fdtd-views">
<div>
<div class="fdtd-spatial">
<strong>Simulation domain</strong>
<small>XY (µm), z = 306.25 nm</small>
<img src="assets/fdtd-validation/axes-xy.png" alt="x points right, y points up, z points out of the page">
</div>
<span>
<a href="assets/fdtd-validation/cavity-210-domain.png">
<img loading="lazy" src="assets/fdtd-validation/cavity-210-domain.png"
     alt="Rectangular cavity · TM₂₁₀, simulation domain, XY with PML and response monitor">
</a>
</span>
<div class="fdtd-key">
<span style="--swatch: #e9f3ff">Vacuum</span>
<span style="--swatch: #153e71">PEC wall</span>
<span class="pml">PML</span>
<span class="probe">Response monitor</span>
</div>
</div>
<div>
<strong>Probe amplitude</strong>
<span>
<a href="assets/fdtd-validation/cavity-210-response.png">
<img loading="lazy" src="assets/fdtd-validation/cavity-210-response.png"
     alt="|Ez| (solver units) versus Wavelength (nm). GDSF+ FDTD, Analytical">
</a>
</span>
<small>TM₂₁₀</small>
</div>
<div>
<div class="fdtd-spatial">
<strong>Re(E<sub>z</sub>) · 1029.1 nm</strong>
<small>XY (µm), z = 306.25 nm</small>
<img src="assets/fdtd-validation/axes-xy.png" alt="x points right, y points up, z points out of the page">
</div>
<span>
<a href="assets/fdtd-validation/cavity-210-field-full.png">
<img loading="lazy" src="assets/fdtd-validation/cavity-210-field.png"
     alt="Rectangular cavity · TM₂₁₀, XY, linear scale, Re(Ez) at 1029.1 nm">
</a>
</span>
<div class="fdtd-scale" aria-label="Linear field scale">≤ −12<i></i>≥ 12</div>
</div>
</div>

<details>
<summary>Methods</summary>
<p><strong>FDTD</strong> A z-directed dipole at x = 0.3 µm excites a 1.2 × 1 × 0.6 µm vacuum cavity with
experimental perfect electric conductor (PEC) walls. At the 24,000-step limit we read |E<sub>z</sub>| at one
central grid point on the probe.</p>
<p><strong>Analytical</strong> The TM₂₁₀ resonance is 1028.992 nm from
<a href="https://ocw.mit.edu/courses/6-013-electromagnetics-and-applications-spring-2009/MIT6_013S09_chap09.pdf#page=34">
Staelin, Eq. 9.4.3</a> with mode indices (2, 1, 0).</p>
<p><strong>Grid</strong> 12.5 nm · 186 × 170 × 176 · 5,565,120 cells · 3D FDTD · Local · Fixed duration</p>
<p><strong>CPML</strong> 12 / 12 / 16 cells per face along x / y / z outside the PEC walls</p>
<p><strong>Field</strong> Linear scale in solver units. Colors saturate at ±12.</p>
</details>

## <img class="fdtd-icon" src="assets/fdtd-validation/icon-scattering.png" alt=""> Total scattering by a sphere

The scattered power at 1550 nm is **15.75%** of the power the dipole radiates in vacuum.
The analytical dipole expansion gives **15.73%**.

<div class="fdtd-views">
<div>
<div class="fdtd-spatial">
<strong>Simulation domain</strong>
<small>XZ (µm), y = 0 nm</small>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<span>
<a href="assets/fdtd-validation/scattering-domain.png">
<img loading="lazy" src="assets/fdtd-validation/scattering-domain.png"
     alt="Total scattering by a sphere, simulation domain, XZ with PML and Flux surface">
</a>
</span>
<div class="fdtd-key">
<span style="--swatch: #e9f3ff">Vacuum</span>
<span style="--swatch: #1c5896">Dielectric n = 2</span>
<span class="pml">PML</span>
<span class="flux">Flux surface</span>
</div>
</div>
<div>
<strong>Scattered power</strong>
<span>
<a href="assets/fdtd-validation/scattering-response.png">
<img loading="lazy" src="assets/fdtd-validation/scattering-response.png"
     alt="Scattered power (% of P₀) versus Wavelength (nm). GDSF+ FDTD, Analytical">
</a>
</span>
<small>Closed flux surface</small>
</div>
<div>
<div class="fdtd-spatial">
<strong>Re(Eₓ) · 1550 nm</strong>
<small>XZ (µm), y = 0 nm</small>
<img src="assets/fdtd-validation/axes-xz.png" alt="x points right, z points up, y points into the page">
</div>
<span>
<a href="assets/fdtd-validation/scattering-field-full.png">
<img loading="lazy" src="assets/fdtd-validation/scattering-field.png"
     alt="Total scattering by a sphere, XZ, linear scale, Re(Eₓ) at 1550 nm">
</a>
</span>
<div class="fdtd-scale" aria-label="Linear field scale">≤ −0.04<i></i>≥ 0.04</div>
</div>
</div>

<details>
<summary>Methods</summary>
<p><strong>FDTD</strong> An x-directed dipole sits 1.2 µm from the center of a sphere (radius 375 nm, n = 2). We
subtract vacuum fields on six faces and divide the net scattered power by the vacuum dipole power. The map shows
total Eₓ.</p>
<p><strong>Analytical</strong> We retain only the scattered amplitudes in the tangential dipole expansion of
<a href="https://www.nature.com/articles/s41598-019-43545-4#Equ4">Gaponenko et al., Eqs. 4–5</a> and sum multipoles through order 24.</p>
<p><strong>Grid</strong> 20 nm · 272 × 272 × 368 · 27,226,112 cells · 3D FDTD · Cloud</p>
<p><strong>CPML</strong> 45 / 45 / 48 cells per face along x / y / z · peak conductivity factor 0.8 · extra damping off</p>
<p><strong>Field</strong> Linear scale in solver units. Colors saturate at ±0.04.</p>
</details>
