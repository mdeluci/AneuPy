# Changelog

## 1.2.0

Revision made in response to the peer review of the AneuPy article.

### Changed

- **Wall layers have uniform normal thickness.** The intima, media and adventitia of idealized models are now
  normal offsets of the vessel surface, lofted through rings of exactly offset points, instead of circles whose
  radius was increased by the thickness. In version 1.1 a 0.5 mm intima measured 0.31 to 0.43 mm along the normal
  where the surface is inclined, and differently on the two sides of an asymmetric sac, which coupled asymmetry
  and wall thickness. The thickness of every layer is now checked on the built surface against the analytic
  vessel surface (error above 1%).
- **The thrombus is a separate solid, `ilt_solid`.** It was merged with the intima in `aneurysm_intima_ILT`. It
  ends inside the sac and meets the wall at a finite angle (`ilt_end_weight`), and it can be eccentric
  (`lumen_x_shift`, `lumen_y_shift`). Fluid, thrombus and vessel share their surfaces exactly. Idealized models
  now give `aneurysm_fluid`, `ilt_solid` (with a thrombus), `intima_solid`, `media_solid` and `adventitia_solid`.
- **C2 sac law by default.** `w = (1 - s^2)^3` has continuous curvature where the sac meets the necks; the
  `cos^2` law of version 1.1, whose curvature (and hoop membrane resultant) jumps there, remains available with
  `sac_shape="cos2"`.
- **Finer default sections.** `section_spacing` is 1 mm (5 mm before). The lumen of the figure models now departs
  from the prescribed law by less than 0.001 mm (0.20 mm before).
- **Layers without Boolean operations.** Each layer is bounded by the surfaces of its neighbours and two planar
  rings (`Domain.add_solid_between`), so adjacent layers share their interface exactly.

### Fixed

- **Failed cuts were accepted with a warning.** A cut that leaves several solids, or does not remove the whole
  inner solid, now raises `GeometryError`. In the manual example of version 1.1 the lumen and outer surfaces
  crossed between sections, and the exported wall still filled the lumen (two solids).
- **Surfaces were not checked between sections.** Every lofted surface is now sampled and compared with the radii
  interpolated between its sections (error above 25% of the radius, warning above 0.05 mm and 2%). A surface that
  narrows far below its sections between them is rejected.
- **Manual example.** Its sections are now 2.5 mm apart and its wall has a constant thickness, so the lumen stays
  inside the wall everywhere; the test checks the geometry and not only that a file is written.
- **Continuous integration.** The lint step checked a folder that no longer existed, so the tests never ran. Lint
  now covers `src`, `tests`, `examples` and `tools`, and the job fails if a test fails or is skipped.
- **Area profiles.** The meaning of the first column of the area tables is now explicit (`abscissa="scaled"`
  or `"arc_length"`), and the scale factor of the mapping onto the centerline is reported.
- `tools/generate_api_docs.py` read the package from its former location.

### Added

- `aneupy.mesh` and `python -m aneupy mesh`: conformal meshes with Gmsh. In idealized models the wall is
  extruded from the vessel surface along its normals, with exactly `elements_per_layer` elements (3 by default)
  across every layer, as prisms or conformally split tetrahedra; the fluid domain and the thrombus are meshed with
  tetrahedra that share the interface triangles. Other models are meshed with tetrahedra whose size in each layer
  is refined until the layer has the requested number of elements across it. One physical volume per solid, named
  boundaries (`inlet`, `outlet`, `wall_end_1`, `wall_end_2`, interfaces `a__b`, `outer_wall`), and a report of
  settings, element quality, elements across each layer, layer thickness, chord error, inverted elements and
  conformity of every interface. `examples/mesh_gmsh.py` calls it.
- `examples/solve_hyperelastic_fenicsx.py`: hyperelastic solve of a pressurized model with FEniCSx: HGO wall
  layers (Weisbecker et al. 2012) with fibers in the tangent plane of the vessel surface, thrombus of Wang et al.
  (2001), follower pressure on the lumen groups, load steps with Newton's method, XDMF output for ParaView, and a
  neo-Hookean mode checked against the Lamé solution of a layered cylinder.
- `examples/solve_pressurized_wall.py`: smaller linear-elastic check with scikit-fem, run by the tests against
  the Lamé solution of a layered cylinder.
- `examples/listings/`: the listings of the article, run as printed by the tests.
- `export_solids` writes `solids.json` (solid names and measured diagnostics); `Domain.diagnostics` records the
  measured deviation from the sections and the law, and the layer thicknesses.
- `tools/smoothing_table.py` computes every value of the smoothing table of the article and its sensitivity to
  the interpolant; `tools/verify_revision.py` produces the figures that check this revision.
- Optional dependencies `mesh = ["gmsh", "scikit-fem"]`.

## 1.1.0

Revision made during the peer review of the AneuPy article.

### Fixed

- **Axial mapping of area profiles.** Radii were looked up with the global Z coordinate of each
  section instead of the arc length along the centerline, after a scaling that used only the maximum
  abscissa. On the example data this shifted the radii by up to 6.1 mm and left up to 40% of the measured
  profile unused. Profiles now map linearly onto arc length.
- **Centerline smoothing.** The documented smoothing was not applied: the spline was evaluated
  only at the input points, which returned them unchanged. The centerline is now smoothed.
- **Zero parameters.** `x_shift=0` silently became 4 mm, and zero wall thicknesses became 1 mm,
  because of truthiness tests. A straight, healthy aorta could not be requested.
- **Spurious lumen dilation.** When `radius_dilated == radius_nondilated`, the lumen neck was
  reduced by the intima thickness, which created a false dilation.
- **Length units.** STEP and IGES files were labelled in metres with millimetre values, so
  unit-aware software read a 100 mm model as 100 m. Both now carry the correct physical size.
- **Run scripts.** They contained personal absolute paths, `--use_tangent_normal` was always passed
  whatever the value of the setting, and `Idealized_automatic.py` could not import the geometry module.
- **Study file.** `SaveAs` received the study object as its multi-file flag, and the summary was
  named `*.hdf.cad`.
- **Input format.** Tables must be two or three columns separated by commas or whitespace. Malformed
  rows now give an error with the file and line.
- **Near-identity rotations.** Section rotations below 0.57 degrees were ignored.
- **Export formats.** `export_brep` was documented but missing.
- **Packaging.** `setup.py` found no package, and declared the MIT licence.
- **Licence.** The repository now states GPL-3.0-or-later everywhere.

### Added

- Library API separated from the example workflows, with `build_idealized_model`,
  `build_image_derived_model`, `add_lofted_solid` and `add_layered_solids`.
- Smoothing of centerlines and profiles with a physical cut-off wavelength.
- Runtime checks: positive radii, nested boundaries, `curvature x radius < 1`, intersecting section
  discs, section order, the volume of each solid against its sections, and material left by each cut.
- `IdealizedParameters.from_descriptors(beta, gamma, chi, ...)`.
- Rotation-minimizing section frames, which keep section seams aligned on non-planar centerlines.
- `python -m aneupy` command line, `diagnostics.json`, tests, continuous integration, and API documentation.

### Changed

- Idealized sections follow an analytic law, `R(z) = R0 + (Rsac - R0) cos^2(pi (z - zc) / LAAA)`. It passes
  through the former control sections and removes the oscillation of the previous global fit in the necks.
  Sections always include the sac ends and the midsection.
- The default surface method is `MakeThruSections`, because the `MakeFilling` fit failed for some section layouts.
- Output paths are made absolute before they reach SALOME.
- `Patient_specific.py` became the image-derived workflow, because circular sections from area profiles
  do not reproduce an individual anatomy.
- Names follow PEP 8: `add_circle2` was removed, `rotateX` became `rotate_x`, `OX_LCS` became `x_axis`,
  and `minBSplineDegree` became `min_degree`.
- The module `Geometry.py` became `aneupy/geometry.py`, and examples moved to `examples/`.
- `Domain.add_section` rejects duplicate names.
