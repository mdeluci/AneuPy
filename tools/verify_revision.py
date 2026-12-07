"""Figures and numbers that check the changes made in response to the review of the article.

Builds the models with AneuPy on the OpenCASCADE test shim, meshes them with Gmsh, solves a
pressurized wall with scikit-fem, and writes PNG figures and ``summary.json`` to OUTPUT.
Requires pyvista, matplotlib, gmsh and scikit-fem.

Usage: python tools/verify_revision.py OUTPUT_DIRECTORY [--quick]
"""
import json
import os
import runpy
import sys
import time
import warnings

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(ROOT, "src"), os.path.join(ROOT, "tools", "salome_shim")]

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

from aneupy import IdealizedParameters, build_idealized_model, export_solids  # noqa: E402
from aneupy.geometry import Domain  # noqa: E402
from aneupy.pipelines import add_layered_solids, stations_from_arrays  # noqa: E402

EXAMPLES = os.path.join(ROOT, "examples")
COLORS = {"aneurysm_fluid": "#d9d4b8", "ilt_solid": "#c98b3c", "intima_solid": "#a33a3a", "media_solid": "#14578c",
          "adventitia_solid": "#4a9a82"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})


def distance_to_law(points, center_function, radius_function, length):
    """Exact distance from points to an idealized surface given by its centre and radius laws."""
    z = np.linspace(0.0, length, 4001)
    angle = np.linspace(0.0, 2.0 * np.pi, 721)
    centers, radius = center_function(z), radius_function(z)
    result = np.empty(len(points))
    for k, point in enumerate(points):
        near = np.abs(z - point[2]) < 3.0
        zz, aa = np.meshgrid(z[near], angle, indexing="ij")
        grid = np.stack([centers[near, 0][:, None] + radius[near][:, None] * np.cos(aa),
                         centers[near, 1][:, None] + radius[near][:, None] * np.sin(aa), zz], axis=-1)
        index = np.unravel_index(np.argmin(np.sum((grid - point) ** 2, axis=-1)), zz.shape)

        def squared(values, point=point):
            c, r = center_function([values[0]])[0], radius_function([values[0]])[0]
            return float(np.sum((np.array([c[0] + r * np.cos(values[1]), c[1] + r * np.sin(values[1]),
                                           values[0]]) - point) ** 2))

        best = minimize(squared, [zz[index], aa[index]], method="Nelder-Mead",
                        options={"xatol": 1e-10, "fatol": 1e-15, "maxiter": 4000})
        result[k] = np.sqrt(best.fun)
    return result


def radial_deviation(points, center_function, radius_function):
    """Distance of each point from the prescribed centre minus the prescribed radius, in its z plane."""
    centers = center_function(points[:, 2])
    return np.hypot(points[:, 0] - centers[:, 0], points[:, 1] - centers[:, 1]) - radius_function(points[:, 2])


def figure_law(output, summary):
    """Deviation of the lumen surface from Eq. (1): version 1.1 settings against version 1.2."""
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.0), sharey=False)
    cases = [("v1.1: cos$^2$ law, 5 mm spacing", dict(sac_shape="cos2", section_spacing=5.0)),
             ("v1.1 law with 80 sections (1.25 mm)", dict(sac_shape="cos2", section_spacing=1.25)),
             ("v1.2: C$^2$ law, 1 mm spacing (default)", dict())]
    for axis, beta in zip(axes, (1.0, 0.25)):
        for label, options in cases:
            parameters = IdealizedParameters.from_descriptors(beta=beta, gamma=0.625, chi=2.5, neck_diameter=10.0,
                                                              **options)
            domain = Domain()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                build_idealized_model(domain, parameters)
            points = np.array(domain.sample_surface("aneurysm_fluid", 1200, 24))
            deviation = radial_deviation(points, parameters.wall_center_at, parameters.wall_radius_at)
            order = np.argsort(points[:, 2])
            z = points[order, 2]
            values = np.abs(deviation[order])
            bins = np.linspace(0.0, parameters.length, 201)
            peak = [values[(z >= a) & (z < b)].max() if np.any((z >= a) & (z < b)) else np.nan
                    for a, b in zip(bins[:-1], bins[1:])]
            axis.semilogy(0.5 * (bins[1:] + bins[:-1]), np.maximum(peak, 1e-7), label=label, lw=1.2)
            summary.setdefault("deviation_from_law_mm", {})["beta={} {}".format(beta, label)] = float(values.max())
        axis.set_title("Lumen surface, $\\beta$ = {}".format(beta))
        axis.set_xlabel("z (mm)")
        axis.axvspan(30, 70, color="0.93", zorder=0)
    axes[0].set_ylabel("max |deviation from Eq. (1)| (mm)")
    axes[1].legend(frameon=False, fontsize=7, loc="lower center")
    fig.tight_layout()
    fig.savefig(os.path.join(output, "check1_deviation_from_law.png"), dpi=200)
    plt.close(fig)


def figure_thickness(output, summary):
    """Normal thickness of the intima along the anterior and posterior meridians."""
    parameters = IdealizedParameters.from_descriptors(beta=0.25, gamma=0.625, chi=2.5, neck_diameter=10.0)
    thickness = parameters.wall_thickness_intima
    z = np.linspace(20.0, 80.0, 61)
    fig, axis = plt.subplots(figsize=(5.5, 3.0))
    # Version 1.1: the layer was added to the section radius.
    for side, sign, style in (("anterior", 1.0, "-"), ("posterior", -1.0, "--")):
        centers = parameters.wall_center_at(z)
        outer = parameters.wall_radius_at(z) + thickness
        points = np.column_stack([centers[:, 0] + sign * outer, centers[:, 1], z])
        old = distance_to_law(points, parameters.wall_center_at, parameters.wall_radius_at, parameters.length)
        axis.plot(z, old, style, color="#b04a3a", label="v1.1 radial layer, {}".format(side))
        summary.setdefault("intima_normal_thickness_mm", {})["v1.1 " + side + " min"] = float(old.min())
    # Version 1.2: normal offset, measured on the CAD surface.
    domain = Domain()
    build_idealized_model(domain, parameters)
    points = np.array(domain.sample_surface("intima_solid_outer", 300, 36))
    keep = (points[:, 2] > 20.0) & (points[:, 2] < 80.0)
    points = points[keep][::5]
    new = distance_to_law(points, parameters.wall_center_at, parameters.wall_radius_at, parameters.length)
    axis.plot(points[:, 2], new, ".", ms=2, color="#14578c", label="v1.2 normal offset (all around)")
    summary["intima_normal_thickness_mm"]["v1.2 min"] = float(new.min())
    summary["intima_normal_thickness_mm"]["v1.2 max"] = float(new.max())
    axis.axhline(thickness, color="0.5", lw=0.6)
    axis.set_xlabel("z (mm)")
    axis.set_ylabel("intima thickness along the normal (mm)")
    axis.set_title("Fig. 3C model ($\\beta$ = 0.25), nominal 0.5 mm")
    axis.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(output, "check2_normal_thickness.png"), dpi=200)
    plt.close(fig)


def figure_manual(output, summary):
    """Lumen and outer wall of the manual example, version 1.1 against version 1.2."""
    old = [(0., 5., 4.5), (10., 5., 4.5), (20., 5., 4.5), (30., 7., 6.7), (50., 12.5, 10.3),
           (70., 7., 6.7), (80., 5., 4.5), (90., 5., 4.5), (100., 5., 4.5)]
    namespace = runpy.run_path(os.path.join(EXAMPLES, "idealized_manual.py"), run_name="manual")
    new = [(z, r + namespace["WALL"], r) for z, r in namespace["SECTIONS"]]
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.0))
    for axis, sections, title in ((axes[0], old, "v1.1 example"), (axes[1], new, "v1.2 example")):
        domain = Domain()
        z = np.array([item[0] for item in sections])
        centers = np.column_stack([np.zeros_like(z), np.zeros_like(z), z])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            message = "built"
            try:
                add_layered_solids(domain, "lumen", stations_from_arrays(centers, [item[2] for item in sections]),
                                   [("wall", stations_from_arrays(centers, [item[1] for item in sections]))])
            except Exception as error:  # noqa: BLE001
                message = "rejected: " + str(error).split(":")[0]
        profiles = {}
        for name in ("lumen", "wall_outer"):
            points = np.array(domain.sample_surface(name, 600, 4))
            order = np.argsort(points[:, 2])
            profiles[name] = (points[order, 2], np.hypot(points[order, 0], points[order, 1]))
        grid = np.linspace(0.5, 99.5, 991)
        gap = np.interp(grid, *profiles["wall_outer"]) - np.interp(grid, *profiles["lumen"])
        axis.plot(grid, gap, color="#14578c")
        axis.axhline(0.0, color="#b04a3a", lw=0.8)
        axis.plot(z, [item[1] - item[2] for item in sections], "o", ms=3, color="k", label="at the sections")
        axis.set_title("{}: {}".format(title, message), fontsize=8)
        axis.set_xlabel("z (mm)")
        summary.setdefault("manual_example", {})[title] = {"min_wall_minus_lumen_mm": float(gap.min()),
                                                           "status": message}
    axes[0].set_ylabel("outer radius - lumen radius (mm)")
    axes[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(output, "check3_manual_example.png"), dpi=200)
    plt.close(fig)


def mesh_model(parameters, directory, *options):
    """Build, export and mesh a model; return the mesh report."""
    domain = Domain()
    names = build_idealized_model(domain, parameters)
    export_solids(domain, names, directory, formats=("brep", "step"))
    module = runpy.run_path(os.path.join(EXAMPLES, "mesh_gmsh.py"), run_name="mesh")
    return module["main"]([directory] + list(options))


def render_mesh(npz, path, title, zoom=1.0, window=(1800, 900), close_up=None):
    """Render a mesh cut at y = 0, coloured by region, with element edges."""
    import pyvista as pv

    pv.OFF_SCREEN = True
    data = np.load(npz)
    names = [str(name) for name in data["region_names"]]
    blocks, types, regions = [], [], []
    for key, width, kind in (("tetrahedra", 4, pv.CellType.TETRA), ("prisms", 6, pv.CellType.WEDGE)):
        if key in data.files:
            cells_of = data[key][:, :width]
            if key == "prisms":
                # VTK orders the first triangle of a wedge the other way round.
                cells_of = cells_of[:, [0, 2, 1, 3, 5, 4]]
            blocks.append(np.hstack([np.full((cells_of.shape[0], 1), width), cells_of]).ravel())
            types.append(np.full(cells_of.shape[0], kind))
            regions.append(data[key + "_region"])
    grid = pv.UnstructuredGrid(np.concatenate(blocks), np.concatenate(types), data["nodes"])
    grid.cell_data["region"] = np.concatenate(regions)
    plotter = pv.Plotter(off_screen=True, window_size=list(window))
    plotter.set_background("white")
    half = grid.clip(normal=(0.0, 1.0, 0.0), origin=(0.0, 0.0, 0.0), crinkle=True)
    for number, name in enumerate(names):
        part = half.extract_cells(np.nonzero(half.cell_data["region"] == number)[0])
        if part.n_cells:
            plotter.add_mesh(part, color=COLORS.get(name, "#999999"), show_edges=True, edge_color="#333333",
                             line_width=0.4, label=name)
    plotter.add_legend(bcolor="white", size=(0.2, 0.25), face="rectangle")
    plotter.add_text(title, font_size=10, color="black")
    # The clip keeps y <= 0, so the cut face is seen from +y.
    focus = np.array(close_up if close_up is not None else half.center)
    plotter.camera.focal_point = tuple(focus)
    plotter.camera.position = tuple(focus + np.array([0.0, 300.0, 0.0]))
    plotter.camera.up = (0.0, 0.0, 1.0)
    if close_up is None:
        plotter.reset_camera()
    plotter.camera.zoom(zoom)
    plotter.screenshot(path)
    plotter.close()


def figure_solution(output, directory, summary):
    """Hoop stress of a pressurized healthy wall against the Lamé solution."""
    solver = runpy.run_path(os.path.join(EXAMPLES, "solve_pressurized_wall.py"), run_name="solve")
    solution = solver["main"]([os.path.join(directory, "mesh.npz"), "--pressure", "0.016"])
    result = np.load(solution["output"])
    points = result["qp_points"]
    middle = np.abs(points[:, 2] - 0.5 * (points[:, 2].min() + points[:, 2].max())) < 1.5
    radius = np.hypot(points[middle, 0], points[middle, 1])
    young = [solver["YOUNG"][name] for name in ("intima_solid", "media_solid", "adventitia_solid")]
    fine = np.linspace(5.0, 6.5, 400)
    exact_r, exact_t = solver["lame_layered_cylinder"]([5.0, 5.5, 5.8, 6.5], young, solver["POISSON"], 0.016, fine)
    _, at_points = solver["lame_layered_cylinder"]([5.0, 5.5, 5.8, 6.5], young, solver["POISSON"], 0.016, radius)
    error = float(np.linalg.norm(result["qp_hoop"][middle] - at_points) / np.linalg.norm(at_points))
    summary["lame_check"] = {"relative_L2_error_hoop": error, "dofs": solution["dofs"]}
    fig, axis = plt.subplots(figsize=(5.0, 3.0))
    axis.plot(radius, 1000.0 * result["qp_hoop"][middle], ".", ms=1.0, alpha=0.3, color="#14578c",
              label="AneuPy mesh + P2 FE (quadrature points)")
    axis.plot(fine, 1000.0 * exact_t, color="k", lw=1.0, label="Lamé, layered cylinder")
    axis.plot(fine, 1000.0 * exact_r, color="0.5", lw=0.8, ls="--", label="radial stress (Lamé)")
    axis.plot(radius, 1000.0 * result["qp_radial"][middle], ".", ms=1.0, alpha=0.3, color="0.6")
    for boundary in (5.5, 5.8):
        axis.axvline(boundary, color="0.85", lw=0.6)
    axis.set_xlabel("r (mm)")
    axis.set_ylabel("stress (kPa)")
    axis.set_title("Healthy wall, p = 16 kPa: relative L2 error {:.2%}".format(error), fontsize=8)
    axis.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(output, "check5_lame_verification.png"), dpi=200)
    plt.close(fig)


def render_stress(directory, path, summary):
    """Render the maximum principal stress of a solved aneurysm wall."""
    import pyvista as pv

    solver = runpy.run_path(os.path.join(EXAMPLES, "solve_pressurized_wall.py"), run_name="solve")
    solution = solver["main"]([os.path.join(directory, "mesh.npz"), "--pressure", "0.016", "--element", "P1"])
    summary["aneurysm_solution"] = solution
    result = np.load(solution["output"])
    tets = result["tetrahedra"]
    cells = np.hstack([np.full((tets.shape[0], 1), 4), tets]).ravel()
    grid = pv.UnstructuredGrid(cells, np.full(tets.shape[0], pv.CellType.TETRA), result["nodes"])
    grid.cell_data["max principal stress (kPa)"] = 1000.0 * result["element_max_principal"]
    plotter = pv.Plotter(off_screen=True, window_size=[1800, 900])
    plotter.set_background("white")
    plotter.add_mesh(grid.clip(normal=(0.0, 1.0, 0.0), origin=(0, 0, 0), crinkle=True),
                     scalars="max principal stress (kPa)", cmap="viridis", show_edges=False,
                     scalar_bar_args={"color": "black", "title": "max principal stress (kPa)"})
    plotter.add_text("Pressurized wall and thrombus (16 kPa), linear elastic, illustrative materials, P1",
                     font_size=10, color="black")
    clipped = grid.clip(normal=(0.0, 1.0, 0.0), origin=(0, 0, 0), crinkle=True)
    plotter.camera.focal_point = tuple(clipped.center)
    plotter.camera.position = tuple(np.array(clipped.center) + np.array([0.0, 300.0, 0.0]))
    plotter.camera.up = (0.0, 0.0, 1.0)
    plotter.reset_camera()
    plotter.camera.zoom(1.3)
    plotter.screenshot(path)
    plotter.close()


def main():
    """Write all figures."""
    output = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else "verification")
    os.makedirs(output, exist_ok=True)
    summary = {}
    started = time.time()
    steps = [("law", lambda: figure_law(output, summary)),
             ("thickness", lambda: figure_thickness(output, summary)),
             ("manual", lambda: figure_manual(output, summary))]
    thrombus = IdealizedParameters.from_json(os.path.join(EXAMPLES, "params_idealized_thrombus.json"))
    thrombus_dir = os.path.join(output, "model_thrombus")
    healthy = IdealizedParameters(length=4.0, radius_nondilated=5.0, radius_dilated=5.0)
    healthy_dir = os.path.join(output, "model_healthy")

    def mesh_thrombus():
        summary["mesh_thrombus"] = mesh_model(thrombus, thrombus_dir, "--size", "1.5", "--wall-size", "0.5")
        render_mesh(os.path.join(thrombus_dir, "mesh.npz"), os.path.join(output, "check4a_mesh_thrombus.png"),
                    "Eccentric thrombus model: conformal mesh, cut at y = 0", zoom=1.35)
        start = thrombus.thrombus_extent()[0]
        edge_x = thrombus.wall_center_at([start])[0, 0] + thrombus.wall_radius_at([start])[0]
        render_mesh(os.path.join(thrombus_dir, "mesh.npz"), os.path.join(output, "check4b_mesh_closeup.png"),
                    "Close-up: end of the thrombus; 3 prisms across each wall layer", zoom=9.0,
                    close_up=(edge_x, 0.0, start))
        neck = 0.5 * (thrombus.length - thrombus.aneurysm_length)
        render_mesh(os.path.join(thrombus_dir, "mesh.npz"), os.path.join(output, "check4c_wall_layers.png"),
                    "Wall in the neck: intima 0.5, media 0.3, adventitia 0.7 mm, 3 prisms each", zoom=40.0,
                    close_up=(thrombus.radius_nondilated + 0.75, 0.0, 0.5 * neck))

    def solve_healthy():
        summary["mesh_healthy"] = mesh_model(healthy, healthy_dir, "--size", "1.5", "--wall-size", "0.4",
                                             "--wall-elements", "tetra")
        figure_solution(output, healthy_dir, summary)

    steps += [("mesh", mesh_thrombus), ("lame", solve_healthy)]
    if "--quick" not in sys.argv:
        coarse_dir = os.path.join(output, "model_thrombus_p2")
        steps.append(("stress", lambda: (mesh_model(thrombus, coarse_dir, "--size", "2.5", "--wall-size", "0.8",
                                                    "--wall-elements", "tetra"),
                                         render_stress(coarse_dir, os.path.join(output, "check6_stress.png"),
                                                       summary))))
    only = [arg for arg in sys.argv[2:] if not arg.startswith("--")]
    for name, step in steps:
        if only and name not in only:
            continue
        begin = time.time()
        step()
        summary.setdefault("seconds", {})[name] = round(time.time() - begin, 1)
        with open(os.path.join(output, "summary.json"), "w") as handle:
            json.dump(summary, handle, indent=2, default=str)
        print(name, "done in", summary["seconds"][name], "s", flush=True)
    print("total", round(time.time() - started, 1), "s")


if __name__ == "__main__":
    main()
