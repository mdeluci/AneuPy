"""Meshing (aneupy.mesh) and solving examples, run on the OpenCASCADE shim with Gmsh and scikit-fem."""
import os
import runpy
import warnings

import numpy as np
import pytest

from aneupy import IdealizedParameters, build_idealized_model, export_solids
from aneupy.mesh import split_prisms, split_quads
from aneupy.pipelines import add_layered_solids, stations_from_arrays

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXAMPLES = os.path.join(ROOT, "examples")
LAYERS = ("intima_solid", "media_solid", "adventitia_solid")


def build_and_export(geometry, parameters, directory):
    domain = geometry.Domain()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        names = build_idealized_model(domain, parameters)
    export_solids(domain, names, str(directory), formats=("brep",))
    return names


def mesh(directory, **options):
    pytest.importorskip("gmsh")
    from aneupy.mesh import mesh_model

    return mesh_model(str(directory), **options)


def test_prism_split_is_conformal_and_fills_the_prisms():
    nodes = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0],
                      [0, 0, 1], [1, 0, 1], [0, 1, 1], [1, 1, 1]], dtype=float)
    # Two prisms sharing the quadrilateral face (1, 2, 6, 5), with scrambled node numbers.
    order = np.array([5, 0, 7, 2, 4, 1, 6, 3])
    prisms = order[np.array([[0, 1, 2, 4, 5, 6], [1, 3, 2, 5, 7, 6]])]
    shuffled = np.empty_like(nodes)
    shuffled[order] = nodes
    tets = split_prisms(prisms, shuffled)
    corners = shuffled[tets]
    volume = np.einsum("ij,ij->i", np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]),
                       corners[:, 3] - corners[:, 0]) / 6.0
    assert np.all(volume > 0) and volume.sum() == pytest.approx(1.0)
    shared = {order[1], order[2], order[5], order[6]}
    faces = [tuple(sorted(face)) for tet in tets for face in (tet[[0, 1, 2]], tet[[0, 1, 3]], tet[[0, 2, 3]],
                                                              tet[[1, 2, 3]]) if set(face) <= shared]
    assert len(faces) == 4 and len(set(faces)) == 2
    quad = np.array([[order[1], order[2], order[6], order[5]]])
    assert {tuple(sorted(t)) for t in split_quads(quad)} == set(faces)


def test_thrombus_model_has_three_prisms_across_each_layer(geometry, tmp_path):
    parameters = IdealizedParameters.from_descriptors(beta=0.25, gamma=0.625, chi=2.5, neck_diameter=10.0,
                                                      ilt_thickness=6.0, lumen_x_shift=-3.0, section_spacing=2.0)
    names = build_and_export(geometry, parameters, tmp_path)
    report = mesh(tmp_path, size=2.5, wall_size=1.5)
    assert list(report["regions"]) == names
    assert report["elements_across_thickness"] == {name: 3 for name in LAYERS}
    # Bounded by the accuracy of the CAD surface lofted through sections 2 mm apart.
    assert report["layer_boundary_distance_error_mm"] < 1e-2
    assert report["vessel_surface_nodes_off_analytic_surface_mm"] < 1e-2
    assert 0.0 < report["chord_error_mm"] < 0.2
    for name in LAYERS:
        assert report["regions"][name]["prisms"] > 0
        assert report["regions"][name]["min_quality_minSICN_prisms"] > 0.0
    assert all(count == 0 for count in report["inverted_elements"].values())
    assert {"inlet", "outlet", "wall_end_1", "wall_end_2", "outer_wall", "aneurysm_fluid__ilt_solid",
            "aneurysm_fluid__intima_solid", "ilt_solid__intima_solid", "intima_solid__media_solid",
            "media_solid__adventitia_solid"} <= set(report["surface_groups"])
    for interface in report["interfaces"].values():
        assert interface["triangles"] > 0 and interface["unmatched"] == 0


def test_tetrahedral_wall_and_more_elements_per_layer(geometry, tmp_path):
    parameters = IdealizedParameters.from_descriptors(beta=0.25, gamma=0.625, chi=2.5, neck_diameter=10.0,
                                                      section_spacing=2.0)
    build_and_export(geometry, parameters, tmp_path)
    report = mesh(tmp_path, size=2.5, wall_size=1.5, elements_per_layer=4, wall_elements="tetra")
    assert report["elements_across_thickness"] == {name: 4 for name in LAYERS}
    assert all(count == 0 for count in report["inverted_elements"].values())
    for name in LAYERS:
        assert report["regions"][name]["tetrahedra"] > 0
    for interface in report["interfaces"].values():
        assert interface["unmatched"] == 0


def test_other_models_limit_the_element_size_to_a_third_of_the_layer(geometry, tmp_path):
    domain = geometry.Domain()
    z = np.linspace(0.0, 8.0, 5)
    centers = np.column_stack([np.zeros(5), np.zeros(5), z])
    add_layered_solids(domain, "lumen", stations_from_arrays(centers, np.full(5, 4.0)),
                       [("wall", stations_from_arrays(centers, np.full(5, 5.2)))])
    export_solids(domain, ["lumen", "wall"], str(tmp_path), formats=("brep",))
    report = mesh(tmp_path, size=1.5)
    assert report["elements_across_thickness"]["wall"] >= 3.0
    assert report["solid_element_size_mm"] <= 0.4 + 1e-9
    assert report["interfaces"]["lumen__wall"]["unmatched"] == 0


def test_solution_of_a_healthy_wall_matches_the_lame_solution(geometry, tmp_path):
    pytest.importorskip("skfem")
    parameters = IdealizedParameters(length=3.0, radius_nondilated=5.0, radius_dilated=5.0)
    build_and_export(geometry, parameters, tmp_path)
    report = mesh(tmp_path, size=1.5, wall_size=0.6, wall_elements="tetra")
    # Straight-sided elements cut the curved surface by about 0.009 mm, 3% of the 0.3 mm media.
    assert report["chord_error_mm"] < 0.012
    solver = runpy.run_path(os.path.join(EXAMPLES, "solve_pressurized_wall.py"), run_name="solve_example")
    solver["main"]([str(tmp_path / "mesh.npz"), "--pressure", "0.016"])
    result = np.load(str(tmp_path / "solution.npz"))
    points = result["qp_points"]
    middle = np.abs(points[:, 2] - 1.5) < 1.0
    radius = np.hypot(points[middle, 0], points[middle, 1])
    young = [solver["YOUNG"][name] for name in LAYERS]
    _, hoop = solver["lame_layered_cylinder"]([5.0, 5.5, 5.8, 6.5], young, solver["POISSON"], 0.016, radius)
    error = np.linalg.norm(result["qp_hoop"][middle] - hoop) / np.linalg.norm(hoop)
    assert error < 0.03
