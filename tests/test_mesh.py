"""Meshing and solving examples, run on the OpenCASCADE shim when Gmsh and scikit-fem are installed."""
import os
import runpy
import warnings

import numpy as np
import pytest

from aneupy import IdealizedParameters, build_idealized_model, export_solids

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXAMPLES = os.path.join(ROOT, "examples")


def build_and_export(geometry, parameters, directory):
    domain = geometry.Domain()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        names = build_idealized_model(domain, parameters)
    export_solids(domain, names, str(directory), formats=("brep",))
    return names


def mesh(directory, *options):
    pytest.importorskip("gmsh")
    module = runpy.run_path(os.path.join(EXAMPLES, "mesh_gmsh.py"), run_name="mesh_example")
    return module["main"]([str(directory)] + list(options))


def test_thrombus_model_gives_a_conformal_mesh_with_named_groups(geometry, tmp_path):
    parameters = IdealizedParameters.from_descriptors(beta=0.25, gamma=0.625, chi=2.5, neck_diameter=10.0,
                                                      ilt_thickness=6.0, lumen_x_shift=-3.0, section_spacing=2.0)
    names = build_and_export(geometry, parameters, tmp_path)
    report = mesh(tmp_path, "--size", "2.0", "--wall-size", "1.0")
    assert list(report["regions"]) == names
    for region in report["regions"].values():
        assert region["tetrahedra"] > 0
        assert region["min_quality_minSICN"] > 0.0
    groups = set(report["surface_groups"])
    assert {"inlet", "outlet", "wall_end_1", "wall_end_2", "outer_wall", "aneurysm_fluid__ilt_solid",
            "aneurysm_fluid__intima_solid", "ilt_solid__intima_solid", "intima_solid__media_solid",
            "media_solid__adventitia_solid"} <= groups
    for interface in report["interfaces"].values():
        assert interface["triangles"] > 0 and interface["unmatched"] == 0


def test_solution_of_a_healthy_wall_matches_the_lame_solution(geometry, tmp_path):
    pytest.importorskip("skfem")
    parameters = IdealizedParameters(length=6.0, radius_nondilated=5.0, radius_dilated=5.0)
    build_and_export(geometry, parameters, tmp_path)
    mesh(tmp_path, "--size", "1.5", "--wall-size", "0.6", "--order", "2")
    solver = runpy.run_path(os.path.join(EXAMPLES, "solve_pressurized_wall.py"), run_name="solve_example")
    solver["main"]([str(tmp_path / "mesh.npz"), "--pressure", "0.016"])
    result = np.load(str(tmp_path / "solution.npz"))
    points = result["qp_points"]
    middle = np.abs(points[:, 2] - 3.0) < 1.5
    radius = np.hypot(points[middle, 0], points[middle, 1])
    young = [solver["YOUNG"][name] for name in ("intima_solid", "media_solid", "adventitia_solid")]
    _, hoop = solver["lame_layered_cylinder"]([5.0, 5.5, 5.8, 6.5], young, solver["POISSON"], 0.016, radius)
    error = np.linalg.norm(result["qp_hoop"][middle] - hoop) / np.linalg.norm(hoop)
    assert error < 0.03
