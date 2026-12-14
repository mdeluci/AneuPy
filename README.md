<p align="center">
  <img src="./Logo.png" alt="AneuPy logo" width="320">
</p>

<p align="center">
  <b>Parametric, simulation-ready geometries of abdominal aortic aneurysms with SALOME</b>
</p>

<p align="center">
  <a href="LICENSE.txt"><img src="https://img.shields.io/badge/license-GPLv3%2B-blue.svg" alt="License: GPL v3+"></a>
  <img src="https://img.shields.io/badge/SALOME-9.11-orange.svg" alt="SALOME 9.11">
  <img src="https://img.shields.io/badge/python-3.7%2B-blue.svg" alt="Python 3.7+">
  <img src="https://img.shields.io/badge/mesh-Gmsh-green.svg" alt="Gmsh">
  <img src="https://img.shields.io/badge/solver%20example-FEniCSx-purple.svg" alt="FEniCSx">
</p>

# AneuPy

AneuPy generates parametric, simulation-ready geometries of abdominal aortic aneurysms (AAA) with the
Python interface of the [SALOME platform](https://www.salome-platform.org/), meshes them conformally with
[Gmsh](https://gmsh.info/), and hands the meshes to a solver: the repository includes a hyperelastic,
layer-specific model of a pressurized aneurysm solved with [FEniCSx](https://fenicsproject.org/). The solids are
intended for finite element analysis (FEA), computational fluid dynamics (CFD) and fluid-structure interaction
(FSI) studies.

```text
parameters or 1D descriptors ──► SALOME CAD solids ──► Gmsh mesh ──► solver ──► ParaView
  (Python, JSON, CLI)            checked at run time    3 elements     FEniCSx      XDMF
                                 STEP, IGES, BREP...    per layer,     example
                                                        named groups
```

## Contents

- [What AneuPy is for](#what-aneupy-is-for)
- [Requirements](#requirements)
- [Quick start](#quick-start)
- [Conventions](#conventions)
- [Idealized models](#idealized-models)
- [Image-derived parametric models](#image-derived-parametric-models)
- [Output](#output)
- [Meshing and simulation](#meshing-and-simulation)
  - [Hyperelastic solve with FEniCSx](#hyperelastic-solve-with-fenicsx)
- [Checks and limits](#checks-and-limits)
- [Building your own pipeline](#building-your-own-pipeline)
- [Repository layout](#repository-layout)
- [Tests](#tests)
- [Citing AneuPy](#citing-aneupy)
- [License](#license)

## What AneuPy is for

AneuPy builds families of geometries in which each morphological variable can be changed on its own, for
example in sensitivity analyses, parametric studies or the verification of solvers and constitutive models.

| Capability | What you get | Section |
| --- | --- | --- |
| **Idealized models** | Healthy aortas, fusiform and saccular aneurysms from a few parameters (or the descriptors beta, gamma, chi), with a C2-continuous sac law | [Idealized models](#idealized-models) |
| **Multilayer wall** | Intima, media and adventitia as separate solids, each a normal offset of the vessel surface, so its thickness does not depend on asymmetry | [Idealized models](#idealized-models) |
| **Intraluminal thrombus** | A separate solid sharing its surfaces with the fluid and the intima, ending inside the sac, optionally eccentric | [Parameters](#parameters) |
| **Image-derived parametric models** | Curved models from a centerline and lumen and wall area profiles, with a smoothing filter of known cut-off | [Image-derived models](#image-derived-parametric-models) |
| **Run-time checks** | Every surface, layer and cut is compared with its prescription; invalid geometry stops with an error before it reaches a mesher | [Checks and limits](#checks-and-limits) |
| **CAD export** | STEP, IGES, BREP, STL and VTK, a SALOME study, and `solids.json` with the parameters and measured deviations | [Output](#output) |
| **Conformal meshing** | `python -m aneupy mesh`: shared interfaces, a prescribed number of elements across every wall layer (3 by default, prisms or tetrahedra), one physical volume per solid and named boundaries | [Meshing and simulation](#meshing-and-simulation) |
| **Solver integration** | A FEniCSx example that solves the pressurized aneurysm with anisotropic hyperelastic wall layers and a thrombus, writes XDMF for ParaView, and is verified against an exact solution | [Hyperelastic solve with FEniCSx](#hyperelastic-solve-with-fenicsx) |
| **Reproducibility** | Python API, JSON files and a command line; the article's listings, tables and figures are produced by scripts; continuous integration runs every test | [Tests](#tests) |

<p align="center">
  <img src="./figures/fig5_mesh_fenicsx.png" alt="Material regions, mesh and FEniCSx solution of an eccentric-thrombus aneurysm" width="800">
</p>
<p align="center"><sub>An aneurysm with an eccentric thrombus: material regions, one per solid (A), mesh with 3 prisms across
each wall layer (A'), and the FEniCSx solution with hyperelastic wall layers and thrombus under 16 kPa: displacement
magnitude (B) and Cauchy stress magnitude (C).</sub></p>

> [!IMPORTANT]
> **AneuPy is not a patient-specific modelling tool.** Circular sections keep the measured area but not the
> shape of a section, and the thrombus has no circumferential variation. To predict the stress of an individual
> patient from a segmentation, use a tool that keeps the segmented surface, such as
> [BioPARR](http://bioparr.mech.uwa.edu.au/).

## Requirements

- **SALOME 9.11**, which provides Python 3.6, NumPy, SciPy and the GEOM module. No installation is needed inside
  SALOME, because the examples add the repository to the Python path. The geometry module also supports the
  import layout of recent SALOME versions.
- The layers of `aneupy` other than `aneupy.geometry` need only NumPy and SciPy. `pip install` requires
  Python 3.7 or later.
- Optional, for meshing: Gmsh (`pip install -e .[mesh]`, which also installs scikit-fem for the small linear check).
- Optional, for the hyperelastic example: FEniCSx, installed with conda
  (`conda create -n aneupy-fenics -c conda-forge fenics-dolfinx mpich`).

## Quick start

```bash
git clone https://github.com/mdeluci/AneuPy.git
cd AneuPy/examples
export SALOME_ROOT_DIR=/path/to/SALOME-9.11.0
./run_in_salome.sh idealized_automatic.py
```

`run_in_salome.sh` runs a script with SALOME's Python, so the GEOM module is available. Replace
`/path/to/SALOME-9.11.0` with the folder where SALOME is installed. The generated solids are written to the
output folder of the example and can be opened in SALOME or in any CAD or meshing tool.

From geometry to a solved model (an aneurysm with an eccentric thrombus, meshed with 3 elements across each wall
layer and solved with FEniCSx):

```bash
./run_in_salome.sh idealized_automatic.py params_idealized_thrombus.json        # CAD and solids.json
python -m aneupy mesh output/idealized_automatic --size 2.0 --wall-size 1.0 --wall-elements tetra
mpirun -n 8 python solve_hyperelastic_fenicsx.py output/idealized_automatic/mesh.npz --pressure 0.016
```

Open `output/idealized_automatic/fenicsx_hgo/solution.xdmf` in ParaView.

## Conventions

| Item | Convention |
| --- | --- |
| Length, area | Millimetres, square millimetres |
| Coordinates | Right-handed Cartesian. The axis of an idealized model is global Z |
| Section | Defined in the XY plane of its local system, whose Z axis is the section normal |
| Circle seam | On the local X axis |
| Arc length | Measured along the processed centerline, from its first point |
| Exported files | STEP and IGES carry the physical size. STL, VTK and BREP store millimetres without units |

## Idealized models

<p align="center">
  <img src="./figures/fig3_idealized.png" alt="Idealized geometries generated with build_idealized_model" width="800">
</p>

<p align="center"><sub>
<b>Idealized geometries generated with <code>build_idealized_model</code>.</b>
(A) Healthy aorta. (B) Fusiform aneurysm. (C) Saccular aneurysm. (D) Cut view of (C) without intraluminal
thrombus (ILT). (E) Cut view of (C) with a 6 mm ILT. All models have a 10 mm neck diameter, a total length of
100 mm, and layers of 0.5, 0.3 and 0.7 mm. The dotted lines superimposed on the circular cross sections indicate
the non-dilated lumen.
</sub></p>

The radius and the centre shift follow one shape function. With `s = |z - zc| / (LAAA / 2)` and `zc` the
model mid-length:

```text
w = (1 - s^2)^3        inside the sac (s < 1), and 0 in the necks         (sac_shape = "c2", default)
w = cos^2(pi s / 2)    the law of version 1.1                              (sac_shape = "cos2")
```

`w` is 1 at the midsection. With the default law, value, slope and curvature of the surface are continuous where
the sac meets the necks; with `cos2` the curvature jumps there, which makes the hoop membrane stress jump.

**Thrombus.** The thrombus thickness is `ilt_thickness * g` with `g = (w - w_e) / (1 - w_e)` where `w > w_e`
(`w_e = ilt_end_weight`, 0.05 by default) and zero elsewhere. The thrombus therefore ends inside the sac and
meets the vessel wall at a finite angle, which keeps it meshable. `lumen_x_shift` and `lumen_y_shift` move the
lumen off-centre by `e`, so the thrombus thickness varies around the vessel between `ilt_thickness - e` and
`ilt_thickness + e`.

**Wall layers.** The intima, media and adventitia are normal offsets of the vessel surface: every point moves
along the surface normal by the accumulated layer thickness. Each layer therefore has its nominal thickness
everywhere, on the anterior and posterior sides of an asymmetric sac alike, so asymmetry and wall thickness can be
varied independently. The thickness is checked on the built surfaces. (Version 1.1 added the thickness to the
section radius, which thinned the layers where the surface is inclined: a 0.5 mm intima measured 0.31 to 0.43 mm.)

**Accuracy.** The lofted surfaces are compared with the law between sections; with the default spacing of 1 mm
they deviate by less than 0.001 mm on the models of the figure. A warning is given above 0.02 mm.

### Parameters

| Parameter | Meaning |
| --- | --- |
| `length` | Total model length, including both necks |
| `radius_nondilated` | Lumen radius of the necks |
| `radius_dilated` | Radius of the vessel lumen at the midsection, before any thrombus |
| `wall_thickness_intima`, `wall_thickness_media`, `wall_thickness_adventitia` | Layer thicknesses |
| `ilt_thickness` | Thrombus thickness at the midsection |
| `x_shift`, `y_shift` | Offset of the midsection centre from the Z axis |
| `sac_fraction` | `LAAA / length` |
| `section_spacing` | Largest axial distance between sections (1 mm by default) |
| `lumen_x_shift`, `lumen_y_shift` | Offset of the lumen from the vessel centre at the midsection (eccentric thrombus) |
| `sac_shape` | `"c2"` (default) or `"cos2"` (version 1.1) |
| `ilt_end_weight` | Value of `w` at the ends of the thrombus (0.05 by default) |

Setting `radius_dilated` equal to `radius_nondilated` gives a healthy aorta. Increasing it gives a fusiform
aneurysm, and adding `x_shift` or `y_shift` makes the sac asymmetric (saccular).

### From Python

The dimensionless descriptors can be used directly:

```python
from aneupy import IdealizedParameters, build_idealized_model, export_solids
from aneupy.geometry import Domain

parameters = IdealizedParameters.from_descriptors(beta=0.2, gamma=0.625, chi=2.5, neck_diameter=20.0)
domain = Domain()
names = build_idealized_model(domain, parameters)
export_solids(domain, names, "output")
```

### From the command line

Models defined by their dimensions are also available from the command line. Any parameter in the JSON file
can be overridden with a flag:

```bash
./run_in_salome.sh aneupy_cli.py idealized --config params_idealized_automatic.json --x_shift 0 --output-dir output
```

`examples/params_idealized_thrombus.json` describes a saccular aneurysm with an eccentric thrombus.

## Image-derived parametric models

<p align="center">
  <img src="./figures/fig1_workflow.png" alt="Workflow of the image-derived pipeline" width="800">
</p>

<p align="center"><sub>
<b>Workflow of the image-derived pipeline.</b> Inputs become checked sections, sections become a surface, and
surfaces become solids.
</sub></p>

### Input data

| File | Columns | Separator |
| --- | --- | --- |
| Centerline | X, Y, Z in mm, ordered along the vessel | Commas and/or whitespace |
| Wall area | Position along the vessel, area in mm2 enclosed by the outer wall | Commas and/or whitespace |
| Lumen area | Position along the vessel, lumen area in mm2 | Commas and/or whitespace |

**Position along the vessel.** How the first column is placed on the centerline is set by `abscissa`:

- `"scaled"` (default): the position may be in any unit, for example read from a published plot. The common
  range of the wall and lumen tables is mapped linearly onto the whole centerline, first position to first
  centerline point (or to the last with `flip_profiles`). The scale factor, in mm of arc length per unit, is
  reported as `profile_scale_factor_mm_per_unit`.
- `"arc_length"`: the position is the arc length in mm from the first centerline point, as measured by the
  *Cross-Section Analysis* of SlicerVMTK. It is used as it is.

AneuPy does not process images. A segmentation of lumen and outer wall is needed first. With
[3D Slicer](https://www.slicer.org/) and its
[SlicerVMTK extension](https://github.com/vmtk/SlicerExtension-VMTK), the *Extract Centerline* module provides
the centerline and the *Cross-Section Analysis* module measures the area along it. VMTK offers the same
operations from its own tools.

### Sample data

The files in `examples/data` illustrate the method; they are not the data of a patient. They were digitized
from figures published in:

- N. Kontopodis et al., Changes in geometric configuration and biomechanical parameters of a rapidly growing
  abdominal aortic aneurysm may provide insight in aneurysms natural history and rupture risk, *Theoretical
  Biology and Medical Modelling* 10 (2013) 67.
- N. Kontopodis et al., Aneurysm intraluminal thrombus compressibility estimated in vivo using
  electrocardiographically gated computed tomography: a feasibility study, *EJVES Extra* 26 (2013) 4–6.
- Z. Gao et al., Gender differences of morphological and hemodynamic characteristics of abdominal aortic
  aneurysm, *Biology of Sex Differences* 11 (2020) 41.

The first column of each area table is a position along the vessel in the units of its source.

| Example | Files | Positions | Centerline | Scale factor |
| --- | --- | --- | --- | --- |
| 1 | `centerline1.txt`, `Wall_Area.txt`, `Lumen_Area.txt` | -0.1 to 81.4 | 111.9 mm | 1.38 mm per unit |
| 2 | `centerline2.txt`, `Wall_Area2.txt`, `Lumen_Area2.txt` | -49.8 to 94.6 | 238.0 mm | 1.65 mm per unit |

Both use `abscissa = "scaled"`: the published positions do not cover the whole length of the centerline, so the
measured profiles are stretched along it by the factors above. The models are therefore parametric
illustrations, with realistic diameters and wall-and-thrombus thicknesses, and not reconstructions of the
published cases.

### Processing

1. The centerline is smoothed and reparameterized by arc length (`centerline_cutoff`).
2. Both area profiles become equivalent radii, `R = sqrt(A / pi)`, and map linearly onto arc length over their
   common abscissa range. `flip_profiles` selects which end corresponds to the first abscissa.
3. Both radii are smoothed (`profile_cutoff`). Oscillations of this wavelength in mm keep half of their amplitude.
4. All quantities are sampled at uniformly spaced sections (`n_sections`).
5. The limits in [Checks and limits](#checks-and-limits) are checked and, when they hold, lumen and `wall_ilt`
   solids are built.

Area profiles cannot separate wall from thrombus, so `wall_ilt` contains both.

### Processing parameters

| Parameter | Meaning |
| --- | --- |
| `centerline_cutoff` | Smoothing wavelength of the centerline, in mm |
| `profile_cutoff` | Smoothing wavelength of the radius profiles, in mm |
| `flip_profiles` | Reverses which end of the centerline the first abscissa of the area profiles corresponds to |
| `n_sections` | Number of uniformly spaced sections used to build the surfaces |

Larger cutoffs give smoother surfaces but remove more of the measured detail. The figure below shows the effect
of smoothing on two image-derived models.

<p align="center">
  <img src="./figures/fig4_image_derived.png" alt="Image-derived parametric models" width="800">
</p>

<p align="center"><sub>
<b>Image-derived parametric models.</b> (A, B) Outer wall radius and wall-and-ILT thickness vs. normalized arc
length: input data (thin lines) and sections after smoothing (thick lines). (C, D) Outer surfaces without
smoothing. (E, F) Outer surfaces with smoothing. (G, H) Cuts through the plane of the centerline, showing the
lumen, the wall and ILT, and the centerline (dash-dotted).
</sub></p>

## Output

| Model | Solids |
| --- | --- |
| Idealized | `aneurysm_fluid`, `ilt_solid` (with a thrombus), `intima_solid`, `media_solid`, `adventitia_solid` |
| Image-derived | `lumen` and `wall_ilt` (wall and thrombus together) |

Each solid is exported as a separate file in STEP, IGES, STL, VTK or BREP format. STEP and IGES carry the
physical size; STL, VTK and BREP store millimetres without units. `export_solids` also writes `solids.json`,
with the solid names in order and the measured diagnostics (surface deviation, layer thickness).

Adjacent solids share their interface surface exactly. Solids are exported separately, so their meshes become
conformal only after the solids are fragmented in the mesher, which `examples/mesh_gmsh.py` does.

## Meshing and simulation

`aneupy.mesh` turns an exported model into a conformal mesh with Gmsh (`pip install gmsh`; SALOME is not needed
for this step), with a prescribed number of elements across the thickness of every wall layer:

```bash
./run_in_salome.sh idealized_automatic.py params_idealized_thrombus.json   # CAD files and solids.json
python -m aneupy mesh output/idealized_automatic --size 1.0 --wall-size 0.5 --elements-per-layer 3
```

or, from Python, `aneupy.mesh.mesh_model("output/idealized_automatic", size=1.0, wall_size=0.5)`.

**Idealized models.** The fluid domain and the thrombus are meshed with tetrahedra; they are fragmented together,
so they share the triangles of the lumen surface. The wall is then built from the triangles of the vessel
surface: each node moves along the normal of the analytic vessel surface in steps of `thickness /
elements_per_layer`, and each triangle becomes a column of prisms. Every layer therefore has exactly
`elements_per_layer` elements across its thickness (3 by default) everywhere, the layer boundaries are the
normal offsets of the CAD model, and the wall shares its inner triangles with the fluid domain and the thrombus.
`--wall-elements tetra` splits each prism into three tetrahedra, conformally, for solvers that need them.

**Other models** (image-derived, or built by hand) are meshed with tetrahedra. The element size in each solid
layer is set to its smallest thickness divided by `--elements-per-layer`, and the layer is meshed again with a
smaller size until the estimated number of elements across it (thickness / median edge length) reaches that value.

Every solid becomes a named physical volume, and every boundary a named physical surface:

| Physical group | Meaning |
| --- | --- |
| `aneurysm_fluid`, `ilt_solid`, `intima_solid`, ... | One volume per solid (material region) |
| `inlet`, `outlet` | Ends of the fluid domain |
| `wall_end_1`, `wall_end_2` | Ends of all the solid layers |
| `<a>__<b>` | Interface between solids `a` and `b`, for example `aneurysm_fluid__intima_solid` (lumen surface) |
| `outer_wall` | Outer surface of the adventitia |

Settings used in the article:

| Setting | Value |
| --- | --- |
| `--size` (largest element, fluid and thrombus) | 1.0 to 1.5 mm |
| `--wall-size` (element size on the vessel surface, in-plane size of the wall elements) | 0.5 mm |
| `--elements-per-layer` | 3 |
| `--wall-elements` | `prism` (or `tetra`) |
| `--curvature-points` (elements per 2 pi of curvature) | 24 |
| Algorithms (fluid and thrombus) | Frontal-Delaunay (2D), Delaunay (3D), with optimization |

The mesh is written as `mesh.msh` (Gmsh 4.1, readable by most solvers and by `meshio`) and as `mesh.npz`.
`mesh_report.json` lists the settings, the number and quality of the elements of each region, the elements across
each layer, the distance of each layer boundary from its nominal offset, the chord error of the straight-sided
elements on the curved surface (about `wall_size^2 / (8 R)`), the elements with non-positive volume, and the
conformity of every interface (each interface triangle must be a face of one element on each side).

### Hyperelastic solve with FEniCSx

`examples/solve_hyperelastic_fenicsx.py` takes the mesh straight into FEniCSx (dolfinx) and solves a pressurized,
hyperelastic model. Each solid receives the material of its physical volume:

| Solid | Model | Parameters |
| --- | --- | --- |
| `intima_solid`, `media_solid`, `adventitia_solid` | Holzapfel-Gasser-Ogden, two dispersed fiber families at +-phi from the circumferential direction | Weisbecker et al. (2012), as in de Lucio et al. (2021) |
| `ilt_solid` | W = c1 (I1 - 3) + c2 (I1 - 3)^2 | luminal thrombus, Wang et al. (2001) |

The fibers lie in the tangent plane of the analytic vessel surface. A follower pressure acts on the lumen groups
(`aneurysm_fluid__*`), the wall ends (`wall_end_1`, `wall_end_2`) slide in their planes, and the pressure is
applied in load steps solved with Newton's method. Results are written as XDMF for ParaView (displacement,
Cauchy stress, maximum principal and hoop stress, region, J) with a JSON summary, and the two fiber directions of
every wall cell in `fibers.xdmf` (`--fibers-only` writes them without solving; in ParaView, apply Cell Centers and then
Glyph oriented by `fiber_family_1`). FEniCSx is installed with conda:

```bash
conda create -n aneupy-fenics -c conda-forge fenics-dolfinx mpich
cd examples
python -m aneupy mesh output/idealized_automatic --size 2.0 --wall-size 1.0 --wall-elements tetra
conda activate aneupy-fenics
mpirun -n 8 python solve_hyperelastic_fenicsx.py output/idealized_automatic/mesh.npz --pressure 0.016
```

For the model of the article's Fig. 3E (279,875 tetrahedra, 3 elements across each layer, linear elements), 16 kPa
are reached in 6 load steps of 4 to 5 Newton iterations each, in about 18 minutes on 8 cores. With
`--material neo-hookean --lame` and a small pressure, the same script compares the hoop stress of a healthy model
with the exact solution of a pressurized layered cylinder in plane strain, which checks the regions, groups and
loads. The example demonstrates the path from AneuPy to a solver; the material parameters come from the
literature, and residual stresses and patient data are not included.

`examples/solve_pressurized_wall.py` is a smaller, linear-elastic check of the same path with scikit-fem
(`pip install scikit-fem`); the test suite runs it against the layered-cylinder solution.

## Checks and limits

AneuPy stops with a `GeometryError`, or warns with a `GeometryWarning`, when the input approaches these limits:

| Limit | Check | Result |
| --- | --- | --- |
| Tight bends (image-derived models) | `curvature x radius < 1` along the centerline | Error, with a warning above 0.8 |
| Folded sections (all shells) | Discs of different sections must not intersect | Error |
| Section order (all shells) | Sections must advance monotonically along their normals | Error |
| Surface between sections (all shells) | Sampled surface against the radii interpolated between sections (monotone cubic) | Error above 25% of the radius; warning above 0.05 mm and 2% |
| Prescribed law (idealized models) | Sampled lumen and vessel surfaces against the law | Warning above 0.02 mm |
| Crossing boundaries (all nested solids) | Lumen inside the outer wall at every section | Error, with a warning below 0.1 mm |
| Failed surface fit (all solids from shells) | Solid volume against the volume implied by the sections | Warning above 1%, error above 5% |
| Cuts and layers (all) | One solid, with material, and the volume of the outer solid minus the inner one (within 1%); otherwise the boundaries cross between sections | Error |
| Layer thickness (idealized models) | Distance of sampled points of each offset surface to the analytic vessel surface | Error above 1% |
| Wall curvature (idealized models) | Total wall thickness below the smallest concave radius of curvature of the vessel | Error |
| Malformed tables | Columns and numbers (file and line); positive areas (file and row); sorted positions | Error or warning |
| Non-circular sections | Not supported: inputs provide only an area for each position | Not expressible |

### Common fixes

| Message about | Try |
| --- | --- |
| Tight bends or folded sections | Increase `centerline_cutoff`, or reduce `n_sections` so sections are further apart |
| Crossing boundaries | Increase `profile_cutoff`, or check that the wall and lumen files belong to the same vessel and orientation (`flip_profiles`) |
| Failed surface fit, or surface departs from the sections | Increase `n_sections` (or reduce `section_spacing`) so the surface follows the sections more closely |
| A cut removes the wrong volume | The two boundaries cross between sections: add sections, or keep the thickness between them constant |
| Malformed tables | Open the reported file at the reported line and check the column count, separators and units |

## Building your own pipeline

The ready-made builders are short functions over reusable blocks. `add_lofted_solid` turns a list of `Station`
into a solid, `add_layered_solids` adds layers lofted through their own sections, and `add_offset_layers` adds
layers of uniform normal thickness. `examples/custom_pipeline.py` runs an asymmetry
sweep with a user-defined two-layer wall. See [the API reference](docs/api.md).

## Repository layout

```text
AneuPy/
├── src/aneupy/          Python package (aneupy.geometry needs SALOME; the rest needs only NumPy and SciPy)
├── docs/api.md          API reference
├── examples/
│   ├── run_in_salome.sh     Runs a script with SALOME's Python
│   ├── idealized_automatic.py, idealized_manual.py, image_derived.py
│   ├── aneupy_cli.py        Command-line interface
│   ├── custom_pipeline.py   Asymmetry sweep with a user-defined wall
│   ├── mesh_gmsh.py         Same as python -m aneupy mesh
│   ├── solve_hyperelastic_fenicsx.py   Hyperelastic solve with FEniCSx (HGO wall, thrombus)
│   ├── solve_pressurized_wall.py   Linear-elastic check of the mesh (scikit-fem, used by the tests)
│   ├── listings/            The code listings of the article, run by the tests
│   └── data/                Sample centerline and area files
├── figures/             Figures used in this README (from the article)
├── tools/
│   ├── salome_shim/         OpenCASCADE implementation of GEOM operations, for tests
│   ├── salome_checks.py     Main geometric checks, runnable in SALOME
│   ├── shim_checks.json     Report of salome_checks.py on the shim, for comparison
│   ├── make_paper_figures.py    Figures of the article
│   ├── smoothing_table.py       Table of smoothing effects of the article
│   └── verify_revision.py       Checks of the geometry, the mesh and the solution, with figures
└── LICENSE.txt
```

## Tests

```bash
pip install -e .[test,mesh] "cadquery-ocp<8"
pytest
```

The mesh tests check that each wall layer has the requested number of elements across it, that every interface
is conformal, that no element is inverted, and that the prism split into tetrahedra is conformal.

Tests run without SALOME: `tools/salome_shim` implements the GEOM operations used by AneuPy with OpenCASCADE.
They cover the examples and the listings of the article as printed, the geometric checks, the meshing
(elements across each layer, conformity of every interface) and the solver example (against the Lamé solution). The continuous integration
fails if any test fails or is skipped.

The shim is a verification instrument. `tools/salome_checks.py` uses only AneuPy's API, so the same checks run
with the real GEOM module:

```bash
cd examples
./run_in_salome.sh ../tools/salome_checks.py salome_checks.json
```

`tools/shim_checks.json` is the report of the same script on the shim (`python ../tools/salome_checks.py
../tools/shim_checks.json`), for comparison with the report obtained in SALOME.

## Citing AneuPy

If you use AneuPy in your research, please cite the accompanying article:

```bibtex
@misc{delucio2025aneupyopensourcepython,
      title={AneuPy: An open source Python tool for creating simulation-ready geometries of abdominal aortic aneurysms}, 
      author={Mario de Lucio and Jacobo Diaz and Alberto de Castro and Luis E. Romera},
      year={2025},
      eprint={2504.15285},
      archivePrefix={arXiv},
      primaryClass={physics.med-ph},
      url={https://arxiv.org/abs/2504.15285}, 
}
```

## Contributing

Bug reports and suggestions are welcome through
[GitHub Issues](https://github.com/mdeluci/AneuPy/issues). Please include the AneuPy version, the SALOME
version and, if possible, the input files that reproduce the problem.

## License

AneuPy is released under the GNU General Public License, version 3 or later. See [LICENSE.txt](LICENSE.txt).