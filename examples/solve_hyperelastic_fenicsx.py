r"""Static, hyperelastic solve of a pressurized AneuPy model with FEniCSx (dolfinx).

The wall layers follow the anisotropic Holzapfel-Gasser-Ogden (HGO) model with two families of
dispersed collagen fibers and the layer-specific parameters of Weisbecker et al. (2012), as in de
Lucio et al. (2021); the thrombus follows the isotropic model of Wang et al. (2001) for its luminal
layer. Each solid of the mesh receives the material of its physical volume, and the fibers lie in
the tangent plane of the analytic vessel surface at +-phi from the circumferential direction.

Setup: the fluid domain is removed; a follower pressure acts on the lumen surface (the interfaces
between ``aneurysm_fluid`` and the solids); the two wall ends slide in their planes (zero axial
displacement); rigid motions in the end planes are removed at three nodes. Displacements are
linear by default (``--degree 2`` for quadratic). The pressure is applied in load steps, each solved
with Newton's method and a backtracking line search; the step grows when Newton converges quickly.

``--material neo-hookean`` replaces all materials with compressible neo-Hookean solids whose
small-strain limit is the linear material of ``solve_pressurized_wall.py``; with ``--lame`` and a
small pressure, the hoop stress of a healthy (cylindrical) model is compared with the exact
solution of a pressurized layered cylinder in plane strain. This verifies the mesh, the regions,
the boundary groups and the loads.

The mesh must be tetrahedral (``--wall-elements tetra``). Requires FEniCSx (dolfinx >= 0.8), for
example ``conda create -n aneupy-fenics -c conda-forge fenics-dolfinx mpich``. Examples::

    mpirun -n 8 python solve_hyperelastic_fenicsx.py output/idealized_automatic/mesh.npz --pressure 0.016
    python solve_hyperelastic_fenicsx.py output/healthy/mesh.npz --material neo-hookean \\
        --pressure 0.0001 --steps 1 --lame

Results are written as XDMF for ParaView: ``solution.xdmf`` (displacement, Cauchy stress, maximum
principal stress, hoop stress, region and J), ``fibers.xdmf`` (the two fiber directions of every wall
cell; ``--fibers-only`` writes it without solving) and a JSON summary.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "src"))

try:
    import basix.ufl
    import dolfinx
    import dolfinx.fem.petsc as fem_petsc
    import ufl
    from dolfinx import fem, io
    from dolfinx import mesh as dmesh
    from mpi4py import MPI
    from petsc4py import PETSc
except ImportError:  # pragma: no cover - depends on the environment
    sys.exit("This example needs FEniCSx: conda install -c conda-forge fenics-dolfinx mpich")

from aneupy.idealized import IdealizedParameters  # noqa: E402

#: HGO parameters of the layers (mu, k1 in MPa; k2, kappa dimensionless; phi in degrees from the
#: circumferential direction), Weisbecker et al. (2012), as used in de Lucio et al. (2021).
HGO_LAYERS = {
    "intima_solid": {"mu": 0.044, "k1": 10.14, "k2": 0.0, "phi": 40.5, "kappa": 0.25},
    "media_solid": {"mu": 0.028, "k1": 0.81, "k2": 12.42, "phi": 39.1, "kappa": 0.18},
    "adventitia_solid": {"mu": 0.010, "k1": 0.38, "k2": 3.35, "phi": 40.59, "kappa": 0.11},
    # single-layer wall of image-derived models: intact wall of the same study
    "wall_ilt": {"mu": 0.019, "k1": 5.15, "k2": 8.64, "phi": 38.8, "kappa": 0.24},
}
#: Thrombus, luminal layer, W = c1 (I1 - 3) + c2 (I1 - 3)^2 in MPa, Wang et al. (2001).
WANG_ILT = {"c1": 0.0337, "c2": 0.0347}
#: Bulk moduli of the volumetric penalty, MPa: nearly incompressible wall, thrombus with nu ~ 0.45.
BULK_WALL = 2.0
BULK_ILT = 0.65
#: Linear material of solve_pressurized_wall.py, used by --material neo-hookean.
YOUNG = {"ilt_solid": 0.1, "intima_solid": 1.0, "media_solid": 2.0, "adventitia_solid": 1.0, "wall_ilt": 1.0}
POISSON = 0.45
#: k2 = 0 makes the HGO fiber term k1/2 E^2; a tiny k2 gives the same energy without dividing by 0.
K2_FLOOR = 1e-6


def parse_arguments(argv=None):
    """Return the command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("mesh", help="mesh.npz written by aneupy.mesh (tetrahedral wall)")
    parser.add_argument("--pressure", type=float, default=0.016, help="lumen pressure in MPa (default 0.016)")
    parser.add_argument("--steps", type=int, default=20,
                        help="initial number of load steps; the step grows when Newton converges quickly (default 20)")
    parser.add_argument("--material", default="hgo", choices=("hgo", "neo-hookean"),
                        help="HGO wall and Wang thrombus (default), or the neo-Hookean check material")
    parser.add_argument("--bulk-wall", type=float, default=BULK_WALL, help="bulk modulus of the wall, MPa")
    parser.add_argument("--bulk-ilt", type=float, default=BULK_ILT, help="bulk modulus of the thrombus, MPa")
    parser.add_argument("--degree", type=int, default=1, choices=(1, 2),
                        help="displacement degree: linear (default) or quadratic tetrahedra")
    parser.add_argument("--linear-solver", default="mumps", choices=("mumps", "gamg"),
                        help="direct LU with MUMPS (default) or GMRES with algebraic multigrid (large models)")
    parser.add_argument("--lame", action="store_true",
                        help="compare the hoop stress with the layered-cylinder solution (healthy models)")
    parser.add_argument("--axis-center", type=float, nargs=2, default=(0.0, 0.0),
                        help="X Y of the vessel axis, for the hoop stress of non-idealized models")
    parser.add_argument("--output", default=None, help="output folder (default: next to the mesh)")
    parser.add_argument("--quiet", action="store_true", help="do not print the Newton iterations")
    parser.add_argument("--fibers-only", action="store_true",
                        help="write the fiber directions (fibers.xdmf) and stop, without solving")
    return parser.parse_args(argv)


# --------------------------------------------------------------------------------------------
# Mesh, regions and boundary groups
# --------------------------------------------------------------------------------------------
def read_mesh(path, comm):
    """Return the dolfinx mesh of the solids, the region of each local cell and the facet tags."""
    data = np.load(path)
    if "prisms" in data.files and len(data["prisms"]):
        sys.exit("This example needs a tetrahedral wall: mesh with --wall-elements tetra")
    names = [str(name) for name in data["region_names"]]
    groups = [str(name) for name in data["group_names"]]
    fluid = names.index("aneurysm_fluid") if "aneurysm_fluid" in names else names.index("lumen")
    keep = data["tetrahedron_region"] != fluid
    tets = data["tetrahedra"][keep][:, :4].astype(np.int64)
    used = np.unique(tets)
    renumber = -np.ones(data["nodes"].shape[0], dtype=np.int64)
    renumber[used] = np.arange(used.size)
    solid_region = data["tetrahedron_region"][keep]
    if comm.rank == 0:
        cells, points = renumber[tets], data["nodes"][used]
    else:
        cells, points = np.empty((0, 4), dtype=np.int64), np.empty((0, 3))
    domain = ufl.Mesh(basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)))
    msh = dmesh.create_mesh(comm, cells, x=points, e=domain)  # keywords: the order changed in dolfinx 0.11
    local_cells = msh.topology.index_map(3).size_local
    original = msh.topology.original_cell_index
    original = original[0] if isinstance(original, (list, tuple)) else original  # dolfinx >= 0.10
    cell_region = solid_region[np.asarray(original)[:local_cells]]

    # Boundary groups: match exterior facets with the named triangles through the input node numbers.
    lumen = [group for group in groups if group.startswith(names[fluid] + "__")]
    ends = [group for group in groups if group.startswith("wall_end_")]
    table = {}
    for tag, group in enumerate(lumen + ends, start=1):
        triangles = renumber[data["triangles"][data["triangle_group"] == groups.index(group)][:, :3]]
        for triangle in np.sort(triangles, axis=1):
            table[tuple(triangle)] = tag
    msh.topology.create_connectivity(2, 3)
    exterior = dmesh.exterior_facet_indices(msh.topology)
    geometry_nodes = dmesh.entities_to_geometry(msh, 2, exterior)
    original = np.asarray(msh.geometry.input_global_indices)[geometry_nodes]
    tags = np.array([table.get(tuple(row), 0) for row in np.sort(original, axis=1)], dtype=np.int32)
    marked = tags > 0
    facet_tags = dmesh.meshtags(msh, 2, exterior[marked].astype(np.int32), tags[marked])
    lumen_tags = list(range(1, len(lumen) + 1))
    end_tags = list(range(len(lumen) + 1, len(lumen) + len(ends) + 1))
    return msh, cell_region, names, facet_tags, lumen_tags, end_tags


def cell_centroids(msh):
    """Return the centroid of each local cell."""
    local_cells = msh.topology.index_map(3).size_local
    nodes = dmesh.entities_to_geometry(msh, 3, np.arange(local_cells, dtype=np.int32))
    return msh.geometry.x[nodes].mean(axis=1)


def cell_volumes(msh):
    """Return the volume of each local (tetrahedral) cell."""
    local_cells = msh.topology.index_map(3).size_local
    x = msh.geometry.x[dmesh.entities_to_geometry(msh, 3, np.arange(local_cells, dtype=np.int32))]
    return np.abs(np.einsum("ij,ij->i", np.cross(x[:, 1] - x[:, 0], x[:, 2] - x[:, 0]), x[:, 3] - x[:, 0])) / 6.0


def local_frames(centroids, model, axis_center):
    """Return outward normal, meridional and circumferential unit vectors at the centroids."""
    if model.get("type") == "idealized":
        parameters = IdealizedParameters(**{key: model["parameters"][key] for key in IdealizedParameters.FIELDS})
        _, normal, _ = parameters.closest_on_vessel_surface(centroids)
    else:
        normal = np.zeros_like(centroids)
        normal[:, :2] = centroids[:, :2] - np.asarray(axis_center)
        normal /= np.linalg.norm(normal, axis=1, keepdims=True)
    axial = np.array([0.0, 0.0, 1.0]) - normal[:, 2:3] * normal
    axial /= np.linalg.norm(axial, axis=1, keepdims=True)
    circumferential = np.cross(normal, axial)
    return normal, axial, circumferential


def write_fibers(path, msh, scalar_space, vector_space, cell_region, fields, phi, circumferential, axial):
    """Write the two fiber directions of every wall cell (zero in other cells) for ParaView."""
    in_wall = (fields["k1"] > 0.0)[:, None]
    functions = []
    for name, sign in (("fiber_family_1", 1.0), ("fiber_family_2", -1.0)):
        direction = (np.cos(phi) * circumferential + sign * np.sin(phi) * axial) * in_wall
        function = cell_function(vector_space, direction)
        function.name = name
        functions.append(function)
    region = cell_function(scalar_space, cell_region.astype(float))
    region.name = "region"
    with io.XDMFFile(msh.comm, path, "w") as xdmf:
        xdmf.write_mesh(msh)
        for function in functions + [region]:
            xdmf.write_function(function)


def cell_function(space, values):
    """Return a DG0 function with one value (scalar or vector) per local cell."""
    function = fem.Function(space)
    local_cells = values.shape[0]
    block = space.dofmap.index_map_bs
    dofs = np.asarray(space.dofmap.list)[:local_cells, 0]
    array = function.x.array.reshape(-1, block)
    array[dofs] = values.reshape(local_cells, block)
    function.x.scatter_forward()
    return function


def interpolation_points(space):
    """Return the interpolation points of a space (a method or a property, by dolfinx version)."""
    points = space.element.interpolation_points
    return points() if callable(points) else points


# --------------------------------------------------------------------------------------------
# Materials
# --------------------------------------------------------------------------------------------
def material_fields(names, cell_region, arguments):
    """Return per-cell material parameters as a dict of arrays."""
    count = cell_region.size
    fields = {key: np.zeros(count) for key in ("mu", "c2", "k1", "k2", "kappa", "phi", "bulk")}
    for index, name in enumerate(names):
        cells = cell_region == index
        if not cells.any():
            continue
        if arguments.material == "neo-hookean":
            young = YOUNG.get(name, 1.0)  # small-strain limit: E and nu of the linear example
            fields["mu"][cells] = young / (2.0 * (1.0 + POISSON))
            fields["bulk"][cells] = young / (3.0 * (1.0 - 2.0 * POISSON))
        elif name == "ilt_solid":
            fields["mu"][cells] = 2.0 * WANG_ILT["c1"]
            fields["c2"][cells] = WANG_ILT["c2"]
            fields["bulk"][cells] = arguments.bulk_ilt
        else:
            layer = HGO_LAYERS[name]
            for key in ("mu", "k1", "kappa", "phi"):
                fields[key][cells] = layer[key]
            fields["k2"][cells] = layer["k2"]
            fields["bulk"][cells] = arguments.bulk_wall
    fields["k2"] = np.maximum(fields["k2"], K2_FLOOR)
    return fields


def strain_energy(F, coefficients, fibers):
    """Return the strain-energy density: isochoric matrix, fibers and volumetric penalty."""
    mu, c2, k1, k2, kappa, bulk = (coefficients[key] for key in ("mu", "c2", "k1", "k2", "kappa", "bulk"))
    J = ufl.det(F)
    C_bar = J ** (-2.0 / 3.0) * F.T * F
    I1 = ufl.tr(C_bar)
    energy = 0.5 * mu * (I1 - 3.0) + c2 * (I1 - 3.0) ** 2
    for a in fibers:
        E = kappa * I1 + (1.0 - 3.0 * kappa) * ufl.inner(a, C_bar * a) - 1.0
        # Fibers do not carry compression. E = 0 belongs to the active branch, so that the fiber
        # stiffness (d2W/dE2 = k1 at E = 0) is present from the undeformed state on.
        E_plus = ufl.conditional(ufl.ge(E, -1e-12), E, 0.0)
        energy += k1 / (2.0 * k2) * (ufl.exp(k2 * E_plus ** 2) - 1.0)
    energy += 0.5 * bulk * (0.5 * (J ** 2 - 1.0) - ufl.ln(J))
    return energy


# --------------------------------------------------------------------------------------------
# Solver
# --------------------------------------------------------------------------------------------
def rigid_body_modes(space):
    """Return the orthonormalized rigid-body modes of a vector space (near null space for AMG)."""
    x = space.tabulate_dof_coordinates()
    modes = []
    for k in range(6):
        function = fem.Function(space)
        values = function.x.array.reshape(-1, 3)
        if k < 3:
            values[:, k] = 1.0
        else:
            i, j = [(0, 1), (1, 2), (2, 0)][k - 3]
            values[:, i], values[:, j] = -x[:, j], x[:, i]
        function.x.scatter_forward()
        modes.append(function.x.petsc_vec.copy())
    for i, vector in enumerate(modes):
        for previous in modes[:i]:
            vector.axpy(-vector.dot(previous), previous)
        vector.normalize()
    return PETSc.NullSpace().create(vectors=modes, comm=space.mesh.comm)


def set_bc(vector, bcs, x0, alpha):
    """Apply Dirichlet values to a residual vector (API differs across dolfinx versions)."""
    try:
        fem_petsc.set_bc(vector, bcs, x0, alpha)
    except (AttributeError, TypeError):  # pragma: no cover - newer dolfinx
        for bc in bcs:
            bc.set(vector.array_w, x0=x0.array_r, alpha=alpha)


def assemble_residual(b, u, residual, jacobian, bcs):
    """Assemble the residual F(u) with the Dirichlet rows, as in dolfinx's NewtonSolver; return its norm."""
    with b.localForm() as local:
        local.set(0.0)
    fem_petsc.assemble_vector(b, residual)
    fem_petsc.apply_lifting(b, [jacobian], [bcs], [u.x.petsc_vec], -1.0)
    b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
    set_bc(b, bcs, u.x.petsc_vec, -1.0)
    return b.norm()


def newton(u, residual, jacobian, bcs, ksp, null_space=None, verbose=True, tolerance=1e-8, max_iterations=30):
    """Solve residual(u) = 0 with Newton's method and a backtracking line search.

    Returns the number of iterations, or None if the iterations fail.
    """
    A = fem_petsc.create_matrix(jacobian)
    ksp.setOperators(A)
    b = u.x.petsc_vec.duplicate()
    du = fem.Function(u.function_space)
    start = u.x.array.copy()
    norm = assemble_residual(b, u, residual, jacobian, bcs)
    first = max(norm, 1e-300)
    rank0 = u.function_space.mesh.comm.rank == 0
    for iteration in range(1, max_iterations + 1):
        A.zeroEntries()
        fem_petsc.assemble_matrix(A, jacobian, bcs=bcs)
        A.assemble()
        if iteration == 1 and null_space is not None:
            A.setNearNullSpace(null_space)
        # J du = F(u); u <- u - alpha du, halving alpha until the residual decreases.
        ksp.solve(b, du.x.petsc_vec)
        if ksp.getConvergedReason() < 0:
            return None
        du.x.scatter_forward()
        base, alpha = u.x.array.copy(), 1.0
        while True:
            u.x.array[:] = base - alpha * du.x.array
            u.x.scatter_forward()
            new = assemble_residual(b, u, residual, jacobian, bcs)
            if np.isfinite(new) and (new < norm or alpha < 1.0 / 32):
                break
            alpha *= 0.5
        if verbose and rank0:
            print("  Newton {:2d}: |R| = {:.3e} -> {:.3e} (step {:g}), linear solver {} iterations".format(
                iteration, norm, new, alpha, ksp.getIterationNumber()), flush=True)
        if not np.isfinite(new):
            u.x.array[:] = start
            return None
        increment = alpha * du.x.petsc_vec.norm()
        norm = new
        if increment <= tolerance * max(u.x.petsc_vec.norm(), 1e-12) or norm <= 1e-9 * first:
            return iteration
    return None


def main(argv=None):
    """Solve and return a summary."""
    arguments = parse_arguments(argv)
    comm = MPI.COMM_WORLD
    started = time.time()
    msh, cell_region, names, facet_tags, lumen_tags, end_tags = read_mesh(arguments.mesh, comm)
    if comm.rank == 0:
        print("mesh read in {:.1f} s".format(time.time() - started), flush=True)
    model_file = os.path.join(os.path.dirname(os.path.abspath(arguments.mesh)), "solids.json")
    model = json.load(open(model_file)).get("model", {}) if os.path.exists(model_file) else {}
    centroids = cell_centroids(msh)
    normal, axial, circumferential = local_frames(centroids, model, arguments.axis_center)

    fields = material_fields(names, cell_region, arguments)
    S0 = fem.functionspace(msh, ("DG", 0))
    V0 = fem.functionspace(msh, ("DG", 0, (3,)))
    coefficients = {key: cell_function(S0, values) for key, values in fields.items() if key != "phi"}
    phi = np.radians(fields["phi"])[:, None]
    fibers = [cell_function(V0, np.cos(phi) * circumferential + sign * np.sin(phi) * axial) for sign in (1.0, -1.0)]
    if arguments.material == "neo-hookean":
        fibers = []

    output = arguments.output or os.path.join(os.path.dirname(os.path.abspath(arguments.mesh)),
                                              "fenicsx_" + arguments.material)
    os.makedirs(output, exist_ok=True)
    write_fibers(os.path.join(output, "fibers.xdmf"), msh, S0, V0, cell_region, fields, phi, circumferential, axial)
    if arguments.fibers_only:
        if comm.rank == 0:
            print("fiber directions written to", os.path.join(output, "fibers.xdmf"))
        return {"output": output}

    V = fem.functionspace(msh, ("Lagrange", arguments.degree, (3,)))
    u, v, w = fem.Function(V, name="displacement"), ufl.TestFunction(V), ufl.TrialFunction(V)
    F = ufl.variable(ufl.Identity(3) + ufl.grad(u))
    energy = strain_energy(F, coefficients, fibers)
    P = ufl.diff(energy, F)
    pressure = fem.Constant(msh, PETSc.ScalarType(0.0))
    ds = ufl.Measure("ds", domain=msh, subdomain_data=facet_tags)
    N = ufl.FacetNormal(msh)
    J = ufl.det(F)
    residual = ufl.inner(P, ufl.grad(v)) * ufl.dx
    for tag in lumen_tags:  # follower pressure: -p J F^-T N on the reference lumen surface
        residual += pressure * J * ufl.inner(ufl.inv(F).T * N, v) * ds(tag)
    jacobian = ufl.derivative(residual, u, w)
    residual_form, jacobian_form = fem.form(residual), fem.form(jacobian)

    # Ends slide in their planes; three nodes remove the rigid motions in those planes.
    end_facets = np.concatenate([facet_tags.find(tag) for tag in end_tags]).astype(np.int32)
    bcs = [fem.dirichletbc(PETSc.ScalarType(0.0), fem.locate_dofs_topological(V.sub(2), 2, end_facets), V.sub(2))]
    end_nodes = np.unique(dmesh.entities_to_geometry(msh, 2, end_facets).ravel())
    points = msh.geometry.x[end_nodes] if end_nodes.size else np.zeros((0, 3))
    center = np.asarray(arguments.axis_center)
    for component, along, use_max in ((1, 0, True), (1, 0, False), (0, 1, True)):
        values = points[:, along] - center[along]
        local = (values.max() if use_max else -values.min()) if values.size else -np.inf
        best = comm.allreduce(local, op=MPI.MAX)
        owner = comm.allreduce(comm.rank if values.size and np.isclose(local, best) else comm.size, op=MPI.MIN)
        mine = points[np.argmax(values) if use_max else np.argmin(values)] if comm.rank == owner else None
        target = comm.bcast(mine, root=owner)
        collapsed = V.sub(component).collapse()[0]
        dofs = fem.locate_dofs_geometrical(
            (V.sub(component), collapsed),
            lambda x, t=target: np.isclose(x[0], t[0]) & np.isclose(x[1], t[1]) & np.isclose(x[2], t[2]))
        bcs.append(fem.dirichletbc(fem.Function(collapsed), dofs, V.sub(component)))

    null_space = rigid_body_modes(V) if arguments.linear_solver == "gamg" else None
    if comm.rank == 0:
        print("problem set up in {:.1f} s, {} dofs".format(
            time.time() - started, V.dofmap.index_map.size_global * 3), flush=True)
    ksp = PETSc.KSP().create(comm)
    if arguments.linear_solver == "mumps":
        ksp.setType("preonly")
        ksp.getPC().setType("lu")
        ksp.getPC().setFactorSolverType("mumps")
    else:  # GMRES with smoothed-aggregation AMG; SOR smoothing (the tangent is not symmetric)
        ksp.setType("gmres")
        ksp.setGMRESRestart(200)
        ksp.getPC().setType("gamg")
        ksp.setTolerances(rtol=1e-8, max_it=2000)
        options = PETSc.Options()
        options["mg_levels_ksp_type"] = "richardson"
        options["mg_levels_pc_type"] = "sor"
        options["pc_gamg_coarse_eq_limit"] = 2000
    ksp.setFromOptions()

    history, done, step = [], 0.0, 1.0 / arguments.steps
    while done < 1.0 - 1e-12:
        target = min(1.0, done + step)
        previous = u.x.array.copy()
        pressure.value = target * arguments.pressure
        iterations = newton(u, residual_form, jacobian_form, bcs, ksp, null_space, verbose=not arguments.quiet)
        if iterations is None:
            u.x.array[:] = previous
            step *= 0.5
            if step < 1e-3:
                raise RuntimeError("Newton's method did not converge at {:.4f} MPa".format(target * arguments.pressure))
            continue
        done = target
        if iterations <= 6:
            step = min(step * 1.5, 1.0)
        history.append({"pressure_MPa": float(target * arguments.pressure), "newton_iterations": iterations})
        if comm.rank == 0:
            print("pressure {:.5f} MPa: {} Newton iterations".format(target * arguments.pressure, iterations),
                  flush=True)

    # Cauchy stress per cell (at the cell midpoint) and derived quantities.
    T0 = fem.functionspace(msh, ("DG", 0, (3, 3)))
    sigma = fem.Function(T0, name="cauchy_stress")
    sigma.interpolate(fem.Expression(P * F.T / J, interpolation_points(T0)))
    jac = fem.Function(S0, name="J")
    jac.interpolate(fem.Expression(J, interpolation_points(S0)))
    local_cells = cell_region.size
    stress = sigma.x.array.reshape(-1, 3, 3)[np.asarray(T0.dofmap.list)[:local_cells, 0]]
    stress = 0.5 * (stress + np.transpose(stress, (0, 2, 1)))
    principal = np.linalg.eigvalsh(stress)[:, -1]
    if model.get("type") == "idealized":
        hoop_dir = circumferential
    else:
        radial = centroids[:, :2] - center
        hoop_dir = np.column_stack([-radial[:, 1], radial[:, 0], np.zeros(len(radial))])
        hoop_dir /= np.linalg.norm(hoop_dir, axis=1, keepdims=True)
    hoop = np.einsum("ci,cij,cj->c", hoop_dir, stress, hoop_dir)
    principal_f, hoop_f = cell_function(S0, principal), cell_function(S0, hoop)
    principal_f.name, hoop_f.name = "max_principal_stress", "hoop_stress"
    region_f = cell_function(S0, cell_region.astype(float))
    region_f.name = "region"

    V1 = fem.functionspace(msh, ("Lagrange", 1, (3,)))
    u1 = fem.Function(V1, name="displacement")
    u1.interpolate(u)
    with io.XDMFFile(comm, os.path.join(output, "solution.xdmf"), "w") as xdmf:
        xdmf.write_mesh(msh)
        for function in (u1, sigma, principal_f, hoop_f, region_f, jac):
            xdmf.write_function(function)

    def global_max(values):
        return comm.allreduce(float(values.max()) if values.size else -np.inf, op=MPI.MAX)

    wall = np.isin(cell_region, [i for i, n in enumerate(names) if n not in ("ilt_solid",)])
    j_values = jac.x.array[np.asarray(S0.dofmap.list)[:local_cells, 0]]
    summary = {
        "dolfinx": dolfinx.__version__, "processes": comm.size, "material": arguments.material,
        "pressure_MPa": arguments.pressure, "degree": arguments.degree,
        "dofs": int(V.dofmap.index_map.size_global * V.dofmap.index_map_bs),
        "cells": int(msh.topology.index_map(3).size_global),
        "load_steps": history,
        "max_displacement_mm": global_max(np.linalg.norm(u1.x.array.reshape(-1, 3), axis=1)),
        "max_principal_stress_wall_MPa": global_max(principal[wall]),
        "max_principal_stress_ilt_MPa": global_max(principal[~wall]) if comm.allreduce(int((~wall).sum())) else None,
        "max_abs_J_minus_1": global_max(np.abs(j_values - 1.0)),
        "seconds": round(time.time() - started, 1), "output": output,
    }
    if arguments.lame:
        volumes = cell_volumes(msh)
        radius = np.linalg.norm(centroids[:, :2] - center, axis=1)
        radii, young = lame_radii(model, names), [YOUNG[n] for n in names if n in YOUNG and n != "ilt_solid"]
        _, exact = lame_layered_cylinder(radii, young, POISSON, arguments.pressure, radius)
        error = comm.allreduce(float(np.sum(volumes * (hoop - exact) ** 2)), op=MPI.SUM)
        norm = comm.allreduce(float(np.sum(volumes * exact ** 2)), op=MPI.SUM)
        summary["lame_relative_L2_error_hoop"] = (error / norm) ** 0.5
    if comm.rank == 0:
        with open(os.path.join(output, "summary.json"), "w") as handle:
            json.dump(summary, handle, indent=2)
        print(json.dumps(summary, indent=2))
    return summary


def lame_radii(model, names):
    """Return the inner radius and the outer radius of each wall layer of a healthy idealized model."""
    parameters = model["parameters"]
    radii = [parameters["radius_nondilated"]]
    for layer in model.get("wall_layers", []):
        radii.append(radii[-1] + layer["thickness_mm"])
    return radii


def lame_layered_cylinder(radii, young, poisson, pressure, r):
    """Return radial and hoop stress of a pressurized layered cylinder in plane strain (Lame)."""
    layers = len(young)
    lam = [e * poisson / ((1 + poisson) * (1 - 2 * poisson)) for e in young]
    mu = [e / (2 * (1 + poisson)) for e in young]
    system = np.zeros((2 * layers, 2 * layers))
    right = np.zeros(2 * layers)

    def sigma_r(i, rho):
        return np.array([2 * (lam[i] + mu[i]), -2 * mu[i] / rho ** 2])

    system[0, 0:2] = sigma_r(0, radii[0])
    right[0] = -pressure
    row = 1
    for i in range(layers - 1):
        rho = radii[i + 1]
        system[row, 2 * i:2 * i + 2] = [rho, 1 / rho]
        system[row, 2 * i + 2:2 * i + 4] = [-rho, -1 / rho]
        system[row + 1, 2 * i:2 * i + 2] = sigma_r(i, rho)
        system[row + 1, 2 * i + 2:2 * i + 4] = -sigma_r(i + 1, rho)
        row += 2
    system[row, 2 * layers - 2:] = sigma_r(layers - 1, radii[-1])
    coefficients = np.linalg.solve(system, right)
    r = np.asarray(r, dtype=float)
    layer = np.clip(np.searchsorted(radii, r) - 1, 0, layers - 1)
    a, b = coefficients[2 * layer], coefficients[2 * layer + 1]
    lam_r, mu_r = np.array(lam)[layer], np.array(mu)[layer]
    return 2 * (lam_r + mu_r) * a - 2 * mu_r * b / r ** 2, 2 * (lam_r + mu_r) * a + 2 * mu_r * b / r ** 2


if __name__ == "__main__":
    main()
