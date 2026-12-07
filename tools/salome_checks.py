"""Check the main geometric results of the article with the real GEOM module of SALOME.

Uses only AneuPy's own API, so the same script runs in SALOME and, for comparison, on the
OpenCASCADE test shim. It builds the models of Fig. 3, the thrombus example and the manual
example, and reports for each: the solids, their volumes and number of solids, the deviation
of the lofted surfaces from the prescribed law, and the normal thickness of every wall layer
measured against the analytic vessel surface.

Usage (from ``examples``)::

    ./run_in_salome.sh ../tools/salome_checks.py salome_checks.json    # real GEOM
    python ../tools/salome_checks.py shim_checks.json                  # OpenCASCADE shim
"""
import json
import os
import runpy
import sys
import time
import warnings

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
try:
    import salome  # noqa: F401
    BACKEND = "SALOME GEOM"
except ImportError:
    sys.path.insert(1, os.path.join(ROOT, "tools", "salome_shim"))
    BACKEND = "OpenCASCADE shim"

import numpy as np  # noqa: E402

from aneupy import GeometryError, IdealizedParameters, build_idealized_model  # noqa: E402
from aneupy.geometry import Domain  # noqa: E402


def idealized(parameters):
    """Build an idealized model and return its checks."""
    started = time.time()
    domain = Domain()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        names = build_idealized_model(domain, parameters)
    report = {"solids": {}, "warnings": [str(item.message) for item in caught], "diagnostics": domain.diagnostics}
    for name in names:
        report["solids"][name] = {"volume_mm3": domain.solid_volume(name),
                                  "n_solids": domain.geompy.NumberOfSolids(domain.solids[name].geom)}
    for layer in ("intima_solid", "media_solid", "adventitia_solid"):
        points = np.asarray(domain.sample_surface(layer + "_outer", 120, 16), dtype=float)
        distance = parameters.distance_to_vessel_surface(points)
        report["solids"][layer]["outer_surface_distance_to_vessel_mm"] = [float(distance.min()),
                                                                          float(distance.max())]
    report["seconds"] = round(time.time() - started, 1)
    return report


def manual(sections, wall=None):
    """Build the lumen and wall of a manual model; return the result of the cut."""
    domain = Domain()
    for index, item in enumerate(sections):
        axial, outer, lumen = item if wall is None else (item[0], item[1] + wall, item[1])
        for kind, radius in (("outer", outer), ("lumen", lumen)):
            domain.add_section("{}_{}".format(kind, index), origin=[0.0, 0.0, axial])
            domain.sections["{}_{}".format(kind, index)].add_circle(radius)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for kind in ("outer", "lumen"):
            domain.add_shell(kind, ["{}_{}".format(kind, i) for i in range(len(sections))])
            domain.add_solid_from_shell(kind + "_solid", kind)
        try:
            domain.add_solid_from_cut("wall", ["outer_solid", "lumen_solid"])
            result = {"status": "built", "n_solids": domain.geompy.NumberOfSolids(domain.solids["wall"].geom),
                      "thickness_range_mm": list(domain.surface_gap("lumen_solid", "outer_solid"))}
        except GeometryError as error:
            result = {"status": "rejected", "message": str(error)}
    result["warnings"] = [str(item.message) for item in caught]
    return result


def main():
    """Run the checks and write the report."""
    output = sys.argv[1] if len(sys.argv) > 1 else "aneupy_checks.json"
    examples = os.path.join(ROOT, "examples")
    report = {"backend": BACKEND, "models": {}}
    models = {
        "fig3B_fusiform": IdealizedParameters.from_descriptors(beta=1.0, gamma=0.625, chi=2.5, neck_diameter=10.0),
        "fig3C_saccular": IdealizedParameters.from_descriptors(beta=0.25, gamma=0.625, chi=2.5, neck_diameter=10.0),
        "fig3E_eccentric_thrombus": IdealizedParameters.from_descriptors(
            beta=0.25, gamma=0.625, chi=2.5, neck_diameter=10.0, ilt_thickness=6.0, lumen_x_shift=-3.0),
    }
    for key, parameters in models.items():
        report["models"][key] = idealized(parameters)
        print(key, "done", flush=True)
    former = [(0., 5., 4.5), (10., 5., 4.5), (20., 5., 4.5), (30., 7., 6.7), (50., 12.5, 10.3),
              (70., 7., 6.7), (80., 5., 4.5), (90., 5., 4.5), (100., 5., 4.5)]
    report["manual_example_v1.1"] = manual(former)
    current = runpy.run_path(os.path.join(examples, "idealized_manual.py"), run_name="sections_only")
    report["manual_example_v1.2"] = manual(current["SECTIONS"], wall=current["WALL"])
    with open(output, "w") as handle:
        json.dump(report, handle, indent=2, default=float)
    print(json.dumps(report, indent=2, default=float))


if __name__ == "__main__":
    main()
