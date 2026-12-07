"""Compute the table of smoothing effects of the article (Table 3) for the two image-derived examples.

Every value is computed here; nothing is copied. Definitions:

* The sections are those of :func:`aneupy.prepare_image_derived_stations` (one every 5 mm
  by default). "Raw" uses no smoothing (cut-off 0), "smoothed" the default 30 mm.
* Along the straightened axis, the outer-wall radius ``r(s)`` between sections is the cubic
  spline through the section radii with not-a-knot end conditions (the interpolant of
  ``expected_loft_volume``). With ``r' = dr/ds`` and ``r'' = d2r/ds2``:

  - meridional curvature ``k1 = -r'' / (1 + r'^2)^(3/2)`` (positive where convex),
  - circumferential curvature ``k2 = 1 / (r sqrt(1 + r'^2))``,
  - hoop membrane resultant of a pressurized shell of revolution,
    ``N_theta / (p rho) = (r2 / r) (1 - k1 r2 / 2)`` with ``r2 = r sqrt(1 + r'^2)`` and ``rho = r``.

  The largest principal curvature is ``max(|k1|, k2)``. All are evaluated on 20 points per
  section interval.
* Because second derivatives of noisy data depend on the interpolant, the raw ranges are
  also given for a natural cubic spline, PCHIP and Akima interpolants.
* Maximum diameter is twice the largest section radius of the outer wall. Volumes are those
  of the solids built with AneuPy (OpenCASCADE shim, or SALOME when run in it).
* ``kappa rho`` is the largest product of centerline curvature and outer radius, and the
  centerline shift is the largest distance between the smoothed and the input centerline.

Usage: python tools/smoothing_table.py [OUTPUT.json]
"""
import json
import os
import sys
import warnings

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(ROOT, "src"), os.path.join(ROOT, "tools", "salome_shim")]

import numpy as np  # noqa: E402
from scipy.interpolate import Akima1DInterpolator, CubicSpline, PchipInterpolator  # noqa: E402

from aneupy import build_image_derived_model, load_area_profile, prepare_image_derived_stations  # noqa: E402
from aneupy.centerline import Centerline  # noqa: E402
from aneupy.geometry import Domain  # noqa: E402
from aneupy.profiles import read_table  # noqa: E402

DATA = os.path.join(ROOT, "examples", "data")
CASES = {"Example 1": ("centerline1.txt", "Wall_Area.txt", "Lumen_Area.txt", True),
         "Example 2": ("centerline2.txt", "Wall_Area2.txt", "Lumen_Area2.txt", False)}
INTERPOLANTS = {
    "cubic spline, not-a-knot": lambda s, r: CubicSpline(s, r, bc_type="not-a-knot"),
    "cubic spline, natural": lambda s, r: CubicSpline(s, r, bc_type="natural"),
    "PCHIP": PchipInterpolator,
    "Akima": Akima1DInterpolator,
}


def shell_quantities(arc_length, radius, interpolant):
    """Return the largest principal curvature and the range of N_theta / (p rho)."""
    spline = INTERPOLANTS[interpolant](arc_length, radius)
    s = np.linspace(arc_length[0], arc_length[-1], 20 * (arc_length.size - 1) + 1)
    r, slope, second = spline(s), spline(s, 1), spline(s, 2)
    meridional = -second / (1.0 + slope ** 2) ** 1.5
    r2 = r * np.sqrt(1.0 + slope ** 2)
    circumferential = 1.0 / r2
    hoop = (r2 / r) * (1.0 - 0.5 * meridional * r2)
    return float(np.max(np.maximum(np.abs(meridional), circumferential))), [float(hoop.min()), float(hoop.max())]


def case(name, cutoff):
    """Return the quantities of one example with the given smoothing cut-off."""
    centerline_file, wall_file, lumen_file, flip = CASES[name]
    points = read_table(os.path.join(DATA, centerline_file), 3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        stations = prepare_image_derived_stations(
            points, load_area_profile(os.path.join(DATA, wall_file), "wall area"),
            load_area_profile(os.path.join(DATA, lumen_file), "lumen area"),
            centerline_cutoff=cutoff, profile_cutoff=cutoff, flip_profiles=flip)
        domain = Domain()
        build_image_derived_model(domain, stations)
    curvature, hoop = shell_quantities(stations.arc_length, stations.wall_radius, "cubic spline, not-a-knot")
    result = {
        "largest_principal_curvature_per_mm": curvature,
        "hoop_resultant_range": hoop,
        "hoop_resultant_range_by_interpolant": {key: shell_quantities(stations.arc_length, stations.wall_radius,
                                                                      key)[1] for key in INTERPOLANTS},
        "max_diameter_mm": 2.0 * float(stations.wall_radius.max()),
        "enclosed_volume_cm3": domain.solid_volume("wall_ilt_outer") / 1000.0,
        "lumen_volume_cm3": domain.solid_volume("lumen") / 1000.0,
        "largest_kappa_rho": stations.diagnostics["max_curvature_times_radius"],
        "largest_centerline_shift_mm": float(Centerline(points, cutoff_length=cutoff).deviation_from_input),
        "n_sections": stations.diagnostics["n_sections"],
        "section_spacing_mm": stations.diagnostics["section_spacing_mm"],
        "measured": domain.diagnostics,
    }
    return result


def main():
    """Compute and print the table."""
    table = {name: {"raw": case(name, 0.0), "smoothed": case(name, 30.0)} for name in CASES}
    rows = [("Largest principal curvature (mm$^{-1}$)", "largest_principal_curvature_per_mm", "{:.3f}"),
            ("Range of $N_\\theta/(p\\rho)$", "hoop_resultant_range", None),
            ("Maximum diameter (mm)", "max_diameter_mm", "{:.2f}"),
            ("Enclosed volume (cm$^3$)", "enclosed_volume_cm3", "{:.2f}"),
            ("Lumen volume (cm$^3$)", "lumen_volume_cm3", "{:.2f}"),
            ("Largest $\\kappa\\rho$", "largest_kappa_rho", "{:.2f}"),
            ("Largest centerline shift (mm)", "largest_centerline_shift_mm", "{:.2f}")]
    lines = []
    for label, key, fmt in rows:
        cells = []
        for name in CASES:
            for state in ("raw", "smoothed"):
                value = table[name][state][key]
                cells.append("${:.2f}$ to {:.2f}".format(*value) if fmt is None else fmt.format(value))
        lines.append(label + " & " + " & ".join(cells) + " \\\\")
    table["latex_rows"] = lines
    text = json.dumps(table, indent=2, default=float)
    print(text)
    print("\n".join(lines))
    if len(sys.argv) > 1:
        with open(sys.argv[1], "w") as handle:
            handle.write(text)


if __name__ == "__main__":
    main()
