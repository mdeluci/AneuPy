"""Static, linear-elastic solve of a pressurized AneuPy wall on the mesh of ``mesh_gmsh.py``.

This example shows that the named regions and boundaries of the mesh can drive a simulation
directly. It is a verification of the geometry-to-solver pipeline, not a model of aneurysm
mechanics: the wall of an aneurysm is strongly nonlinear, and the material values below are
illustrative. For a healthy (cylindrical) model the result is compared with the exact
solution of a pressurized layered cylinder in plane strain (Lamé).

The mesh must be tetrahedral (``--wall-elements tetra`` for idealized models).

Setup: the fluid domain is removed, the pressure acts on the lumen surface (the interface
between ``aneurysm_fluid`` and the first solid), the two wall ends slide in their planes
(zero axial displacement, generalized plane strain), and rigid motions in the end planes are
removed at three nodes. Quadratic tetrahedra (P2) are used for the displacement by default.

Requires scikit-fem (``pip install scikit-fem``). Example::

    python solve_pressurized_wall.py output/healthy/mesh.npz --pressure 0.016
"""
import argparse
import json
import os
import sys

import numpy as np

try:
    from skfem import (
        Basis,
        BilinearForm,
        ElementTetP1,
        ElementTetP2,
        ElementVector,
        FacetBasis,
        LinearForm,
        MeshTet,
        asm,
        condense,
        solve,
    )
    from skfem.helpers import ddot, dot, sym_grad, trace
except ImportError:  # pragma: no cover - depends on the environment
    sys.exit("This example needs scikit-fem: pip install scikit-fem")

#: Illustrative Young's moduli in MPa and Poisson's ratio. They are not AAA tissue properties.
YOUNG = {"ilt_solid": 0.1, "intima_solid": 1.0, "media_solid": 2.0, "adventitia_solid": 1.0,
         "wall_ilt": 1.0}
POISSON = 0.45


def parse_arguments(argv=None):
    """Return the command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("mesh", help="mesh.npz written by mesh_gmsh.py")
    parser.add_argument("--pressure", type=float, default=0.016, help="lumen pressure in MPa (default 0.016)")
    parser.add_argument("--axis-center", type=float, nargs=2, default=(0.0, 0.0),
                        help="X Y of the vessel axis, used for cylindrical stress components")
    parser.add_argument("--element", default="P2", choices=("P1", "P2"),
                        help="linear (P1) or quadratic (P2, default) tetrahedra for the displacement")
    parser.add_argument("--output", default=None, help="result .npz (default: next to the mesh)")
    return parser.parse_args(argv)


def solid_mesh(data):
    """Return the mesh of the solid regions, its region names and the node map."""
    names = [str(name) for name in data["region_names"]]
    fluid = names.index("aneurysm_fluid") if "aneurysm_fluid" in names else names.index("lumen")
    keep = data["tetrahedron_region"] != fluid
    tets = data["tetrahedra"][keep][:, :4]
    used = np.unique(tets)
    renumber = -np.ones(data["nodes"].shape[0], dtype=np.int64)
    renumber[used] = np.arange(used.size)
    mesh = MeshTet(data["nodes"][used].T, renumber[tets].T)
    return mesh, data["tetrahedron_region"][keep], names, renumber, fluid


def facets_of_group(mesh, data, renumber, group):
    """Return mesh facet indices of a named triangle group."""
    groups = [str(name) for name in data["group_names"]]
    triangles = data["triangles"][data["triangle_group"] == groups.index(group)][:, :3]
    triangles = np.sort(renumber[triangles], axis=1)
    table = {tuple(facet): index for index, facet in enumerate(np.sort(mesh.facets.T, axis=1))}
    return np.array([table[tuple(triangle)] for triangle in triangles])


def main(argv=None):
    """Solve and return a summary."""
    arguments = parse_arguments(argv)
    data = np.load(arguments.mesh)
    if "prisms" in data.files:
        sys.exit("This example needs a tetrahedral wall: mesh with --wall-elements tetra")
    mesh, regions, names, renumber, fluid = solid_mesh(data)
    groups = [str(name) for name in data["group_names"]]
    lumen_group = [group for group in groups if group.startswith(names[fluid] + "__")]
    end_groups = [group for group in groups if group.startswith("wall_end_")]

    young = np.array([YOUNG.get(names[region], 1.0) for region in regions])
    lam = young * POISSON / ((1.0 + POISSON) * (1.0 - 2.0 * POISSON))
    mu = young / (2.0 * (1.0 + POISSON))
    element = ElementTetP2() if arguments.element == "P2" else ElementTetP1()
    basis = Basis(mesh, ElementVector(element), intorder=4 if arguments.element == "P2" else 2)
    quadrature = basis.X.shape[1]

    @BilinearForm
    def stiffness(u, v, w):
        return 2.0 * w.mu * ddot(sym_grad(u), sym_grad(v)) + w.lam * trace(sym_grad(u)) * trace(sym_grad(v))

    matrix = asm(stiffness, basis, lam=np.repeat(lam[:, None], quadrature, 1), mu=np.repeat(mu[:, None], quadrature, 1))

    pressure = arguments.pressure
    load = np.zeros(basis.N)
    for group in lumen_group:
        facet_basis = FacetBasis(mesh, basis.elem, facets=facets_of_group(mesh, data, renumber, group), intorder=4)

        @LinearForm
        def traction(v, w):
            # The outward normal of the solid points into the lumen; the pressure pushes against it.
            return -pressure * dot(w.n, v)

        load += asm(traction, facet_basis)

    fixed = []
    for group in end_groups:
        fixed.append(basis.get_dofs(facets_of_group(mesh, data, renumber, group)).all("u^3"))
    nodes = mesh.p.T
    centre = np.array(arguments.axis_center)
    end_nodes = np.unique(np.concatenate([mesh.facets[:, facets_of_group(mesh, data, renumber, group)].ravel()
                                          for group in end_groups]))
    relative = nodes[end_nodes, :2] - centre
    plus_x, minus_x, plus_y = (end_nodes[np.argmax(relative[:, 0])], end_nodes[np.argmin(relative[:, 0])],
                               end_nodes[np.argmax(relative[:, 1])])
    fixed.append(basis.nodal_dofs[1, [plus_x, minus_x]])
    fixed.append(basis.nodal_dofs[0, [plus_y]])
    fixed = np.unique(np.concatenate(fixed))
    displacement = solve(*condense(matrix, load, D=fixed))

    # Stress at the quadrature points.
    field = basis.interpolate(displacement)
    strain = 0.5 * (field.grad + np.transpose(field.grad, (1, 0, 2, 3)))
    volumetric = strain[0, 0] + strain[1, 1] + strain[2, 2]
    stress = 2.0 * mu[None, None, :, None] * strain
    for index in range(3):
        stress[index, index] += lam[:, None] * volumetric
    points = basis.mapping.F(basis.X)
    radial_x, radial_y = points[0] - centre[0], points[1] - centre[1]
    radius = np.hypot(radial_x, radial_y)
    cos, sin = radial_x / radius, radial_y / radius
    hoop = (stress[0, 0] * sin ** 2 - 2.0 * stress[0, 1] * sin * cos + stress[1, 1] * cos ** 2)
    radial = (stress[0, 0] * cos ** 2 + 2.0 * stress[0, 1] * sin * cos + stress[1, 1] * sin ** 2)
    principal = np.linalg.eigvalsh(np.moveaxis(stress, (0, 1), (-2, -1)))[..., -1]
    weights = basis.dx
    element_principal = np.sum(principal * weights, axis=1) / np.sum(weights, axis=1)
    element_hoop = np.sum(hoop * weights, axis=1) / np.sum(weights, axis=1)

    output = arguments.output or os.path.join(os.path.dirname(arguments.mesh), "solution.npz")
    np.savez_compressed(output, nodes=nodes, tetrahedra=mesh.t.T, region=regions, region_names=np.array(names),
                        displacement=displacement[basis.nodal_dofs].T, element_max_principal=element_principal,
                        element_hoop=element_hoop, qp_points=points.reshape(3, -1).T, qp_hoop=hoop.ravel(),
                        qp_radial=radial.ravel())
    summary = {"dofs": int(basis.N), "elements": int(mesh.t.shape[1]), "element": arguments.element,
               "pressure_MPa": pressure,
               "max_displacement_mm": float(np.abs(displacement).max()),
               "max_principal_stress_MPa": float(element_principal.max()), "lumen_groups": lumen_group,
               "end_groups": end_groups, "output": output}
    print(json.dumps(summary, indent=2))
    return summary


def lame_layered_cylinder(radii, young, poisson, pressure, r):
    """Return radial and hoop stress of a pressurized layered cylinder in plane strain.

    Parameters
    ----------
    radii : sequence of float
        Inner radius followed by the outer radius of each layer.
    young : sequence of float
        Young's modulus of each layer.
    poisson : float
        Poisson's ratio of all layers.
    pressure : float
        Internal pressure.
    r : array_like
        Radii at which to evaluate.

    Returns
    -------
    tuple of numpy.ndarray
        Radial and hoop stress.
    """
    layers = len(young)
    lam = [e * poisson / ((1 + poisson) * (1 - 2 * poisson)) for e in young]
    mu = [e / (2 * (1 + poisson)) for e in young]
    system = np.zeros((2 * layers, 2 * layers))
    right = np.zeros(2 * layers)

    def sigma_r(i, rho):
        return np.array([2 * (lam[i] + mu[i]), -2 * mu[i] / rho ** 2])

    row = 0
    system[row, 0:2] = sigma_r(0, radii[0])
    right[row] = -pressure
    row += 1
    for i in range(layers - 1):
        rho = radii[i + 1]
        system[row, 2 * i:2 * i + 2] = [rho, 1 / rho]
        system[row, 2 * i + 2:2 * i + 4] = [-rho, -1 / rho]
        row += 1
        system[row, 2 * i:2 * i + 2] = sigma_r(i, rho)
        system[row, 2 * i + 2:2 * i + 4] = -sigma_r(i + 1, rho)
        row += 1
    system[row, 2 * layers - 2:] = sigma_r(layers - 1, radii[-1])
    coefficients = np.linalg.solve(system, right)
    r = np.asarray(r, dtype=float)
    layer = np.clip(np.searchsorted(radii, r) - 1, 0, layers - 1)
    a, b = coefficients[2 * layer], coefficients[2 * layer + 1]
    lam_r, mu_r = np.array(lam)[layer], np.array(mu)[layer]
    return 2 * (lam_r + mu_r) * a - 2 * mu_r * b / r ** 2, 2 * (lam_r + mu_r) * a + 2 * mu_r * b / r ** 2


if __name__ == "__main__":
    main()
