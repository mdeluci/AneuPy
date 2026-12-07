"""Conformal tetrahedral mesh of an AneuPy model with named regions and boundaries.

Runs with any Python that has Gmsh (``pip install gmsh``); SALOME is not needed. The input is a
directory written by an AneuPy example, with one BREP or STEP file per solid and the manifest
``solids.json`` that :func:`aneupy.export_solids` writes.

The solids are fragmented together, so that adjacent solids share their interface and the
mesh is conformal across it. Every solid becomes a physical volume with its own name, and every
boundary surface a physical surface:

* ``inlet`` and ``outlet``: the two ends of the fluid domain;
* ``wall_end_1`` and ``wall_end_2``: the two ends of all the solid layers;
* ``<a>__<b>``: the interface between solids ``a`` and ``b``, for example
  ``aneurysm_fluid__intima_solid``;
* ``outer_wall``: the outer surface of the outermost layer.

Example::

    ./run_in_salome.sh idealized_automatic.py           # writes output/idealized_automatic
    python mesh_gmsh.py output/idealized_automatic --size 1.0 --wall-size 0.5

Mesh settings (all in mm) are written to ``mesh_report.json`` together with the number of
elements and the element quality of each region.
"""
import argparse
import json
import os
import sys

import numpy as np

try:
    import gmsh
except ImportError:  # pragma: no cover - depends on the environment
    sys.exit("This example needs Gmsh: pip install gmsh")


def parse_arguments(argv=None):
    """Return the command-line arguments."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("model_dir", help="directory with solids.json and one CAD file per solid")
    parser.add_argument("--size", type=float, default=1.0, help="largest element size in mm (default 1.0)")
    parser.add_argument("--wall-size", type=float, default=None,
                        help="element size on the surfaces of the solid layers in mm (default: --size)")
    parser.add_argument("--curvature-points", type=int, default=24,
                        help="elements per 2*pi of surface curvature (default 24; 0 disables)")
    parser.add_argument("--order", type=int, default=1, choices=(1, 2), help="element order (default 1)")
    parser.add_argument("--format", default="brep", choices=("brep", "step"), help="CAD files to read")
    parser.add_argument("--output", default=None, help="mesh file (default MODEL_DIR/mesh.msh)")
    parser.add_argument("--threads", type=int, default=0, help="threads for Gmsh (default: automatic)")
    return parser.parse_args(argv)


def import_solids(model_dir, file_format):
    """Import the solids listed in solids.json and return their names and volume tags."""
    with open(os.path.join(model_dir, "solids.json")) as handle:
        names = json.load(handle)["solids"]
    tags = []
    for name in names:
        path = os.path.join(model_dir, "{}.{}".format(name, file_format))
        entities = gmsh.model.occ.importShapes(path, highestDimOnly=True)
        volumes = [tag for dim, tag in entities if dim == 3]
        if len(volumes) != 1:
            raise RuntimeError("{} holds {} volumes instead of one".format(path, len(volumes)))
        tags.append(volumes[0])
    return names, tags


def fragment(names, tags):
    """Fragment all solids together and return the new volume tags of each named solid."""
    objects = [(3, tags[0])]
    tools = [(3, tag) for tag in tags[1:]]
    _, mapping = gmsh.model.occ.fragment(objects, tools)
    gmsh.model.occ.synchronize()
    regions = {}
    for name, children in zip(names, mapping):
        regions[name] = [tag for dim, tag in children if dim == 3]
        if not regions[name]:
            raise RuntimeError("The solid {} vanished in the fragmentation".format(name))
    owner = {tag: name for name, volumes in regions.items() for tag in volumes}
    if len(owner) != sum(len(volumes) for volumes in regions.values()):
        raise RuntimeError("Two solids overlap: a volume belongs to more than one of them")
    return regions, owner


def classify_surfaces(names, owner):
    """Return physical surface groups named by the solids that each surface bounds."""
    fluid = names[0]
    outermost = names[-1]
    groups = {}
    caps = []
    for _, surface in gmsh.model.getEntities(2):
        volumes = gmsh.model.getAdjacencies(2, surface)[0]
        solids = sorted({owner[tag] for tag in volumes}, key=names.index)
        if len(solids) == 2:
            key = "{}__{}".format(*solids)
        elif gmsh.model.getType(2, surface) == "Plane":
            caps.append((surface, solids[0]))
            continue
        elif solids[0] == outermost:
            key = "outer_wall"
        else:
            key = "free_surface_of_{}".format(solids[0])
        groups.setdefault(key, []).append(surface)
    # The two ends lie at the extremes of the longest dimension of the model.
    box = np.array(gmsh.model.getBoundingBox(-1, -1))
    axis = int(np.argmax(box[3:] - box[:3]))
    middle = 0.5 * (box[axis] + box[axis + 3])
    for surface, solid in caps:
        end = 1 if gmsh.model.occ.getCenterOfMass(2, surface)[axis] < middle else 2
        key = ("inlet" if end == 1 else "outlet") if solid == fluid else "wall_end_{}".format(end)
        groups.setdefault(key, []).append(surface)
    return groups


def set_sizes(regions, fluid, size, wall_size, curvature_points):
    """Set the mesh size options."""
    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.05 * min(size, wall_size))
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", curvature_points)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 1)
    if wall_size < size:
        field = gmsh.model.mesh.field
        surfaces = sorted({tag for name, volumes in regions.items() if name != fluid for volume in volumes
                           for dim, tag in gmsh.model.getBoundary([(3, volume)], combined=False, oriented=False)})
        distance = field.add("Distance")
        field.setNumbers(distance, "SurfacesList", surfaces)
        field.setNumber(distance, "Sampling", 60)
        threshold = field.add("Threshold")
        field.setNumber(threshold, "InField", distance)
        field.setNumber(threshold, "SizeMin", wall_size)
        field.setNumber(threshold, "SizeMax", size)
        field.setNumber(threshold, "DistMin", 0.0)
        field.setNumber(threshold, "DistMax", 4.0 * size)
        field.setAsBackgroundMesh(threshold)


def region_report(regions, order):
    """Return the number of tetrahedra and their quality in each region."""
    report = {}
    tet_type = 4 if order == 1 else 11
    for name, volumes in regions.items():
        tags = np.concatenate([gmsh.model.mesh.getElements(3, volume)[1][0] for volume in volumes])
        quality = gmsh.model.mesh.getElementQualities(tags, "minSICN")
        report[name] = {"tetrahedra": int(tags.size), "min_quality_minSICN": float(quality.min()),
                        "mean_quality_minSICN": float(quality.mean()),
                        "share_below_0.1": float(np.mean(quality < 0.1)), "element_type": tet_type}
    return report


def check_conformity(nodes_of_tets, tet_region, region_names, triangles, triangle_group, group_names):
    """Check that each interface triangle is a face of one tetrahedron on each side.

    Returns, for each interface, the number of triangles and the number of them that do not
    match a face of a tetrahedron in each of the two solids (zero for a conformal mesh).
    """
    corners = np.sort(nodes_of_tets[:, :4], axis=1)
    faces = np.vstack([corners[:, [0, 1, 2]], corners[:, [0, 1, 3]], corners[:, [0, 2, 3]], corners[:, [1, 2, 3]]])
    owners = np.tile(tet_region, 4)
    table = {}
    for face, owner in zip(map(tuple, faces), owners):
        table.setdefault(face, set()).add(int(owner))
    result = {}
    for number, name in enumerate(group_names):
        if "__" not in name:
            continue
        first, second = (list(region_names).index(part) for part in name.split("__"))
        selected = np.sort(triangles[triangle_group == number][:, :3], axis=1)
        missing = sum(1 for face in map(tuple, selected) if table.get(face, set()) != {first, second})
        result[name] = {"triangles": int(selected.shape[0]), "unmatched": int(missing)}
    return result


def export_arrays(path, regions, groups):
    """Write nodes, tetrahedra with region ids and boundary triangles with group ids to an .npz file."""
    node_tags, coordinates, _ = gmsh.model.mesh.getNodes()
    index = np.zeros(int(node_tags.max()) + 1, dtype=np.int64)
    index[node_tags.astype(np.int64)] = np.arange(node_tags.size)
    nodes = coordinates.reshape(-1, 3)
    region_names = list(regions)
    tets, tet_region = [], []
    for number, name in enumerate(region_names):
        for volume in regions[name]:
            types, _, connectivity = gmsh.model.mesh.getElements(3, volume)
            for kind, nodes_of in zip(types, connectivity):
                width = gmsh.model.mesh.getElementProperties(kind)[3]
                block = index[nodes_of.astype(np.int64)].reshape(-1, width)
                tets.append(block)
                tet_region.append(np.full(block.shape[0], number))
    group_names = sorted(groups)
    triangles, triangle_group = [], []
    for number, name in enumerate(group_names):
        for surface in groups[name]:
            types, _, connectivity = gmsh.model.mesh.getElements(2, surface)
            for kind, nodes_of in zip(types, connectivity):
                width = gmsh.model.mesh.getElementProperties(kind)[3]
                block = index[nodes_of.astype(np.int64)].reshape(-1, width)
                triangles.append(block)
                triangle_group.append(np.full(block.shape[0], number))
    arrays = dict(nodes=nodes, tetrahedra=np.vstack(tets), tetrahedron_region=np.concatenate(tet_region),
                  region_names=np.array(region_names), triangles=np.vstack(triangles),
                  triangle_group=np.concatenate(triangle_group), group_names=np.array(group_names))
    np.savez_compressed(path, **arrays)
    return arrays


def main(argv=None):
    """Mesh a model directory and return the report."""
    arguments = parse_arguments(argv)
    wall_size = arguments.wall_size or arguments.size
    output = arguments.output or os.path.join(arguments.model_dir, "mesh.msh")
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", arguments.threads)
        gmsh.model.add("aneupy")
        names, tags = import_solids(arguments.model_dir, arguments.format)
        regions, owner = fragment(names, tags)
        groups = classify_surfaces(names, owner)
        for name, volumes in regions.items():
            gmsh.model.setPhysicalName(3, gmsh.model.addPhysicalGroup(3, volumes), name)
        for name, surfaces in sorted(groups.items()):
            gmsh.model.setPhysicalName(2, gmsh.model.addPhysicalGroup(2, surfaces), name)
        set_sizes(regions, names[0], arguments.size, wall_size, arguments.curvature_points)
        gmsh.option.setNumber("Mesh.Algorithm", 6)
        gmsh.option.setNumber("Mesh.Algorithm3D", 1)
        gmsh.option.setNumber("Mesh.Optimize", 1)
        gmsh.option.setNumber("Mesh.ElementOrder", arguments.order)
        gmsh.option.setNumber("Mesh.SecondOrderLinear", 0)
        gmsh.model.mesh.generate(3)
        if arguments.order == 2:
            gmsh.model.mesh.optimize("HighOrder")
        gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
        gmsh.write(output)
        stem = os.path.splitext(output)[0]
        arrays = export_arrays(stem + ".npz", regions, groups)
        report = {
            "settings_mm": {"size": arguments.size, "wall_size": wall_size,
                            "curvature_points": arguments.curvature_points, "order": arguments.order,
                            "algorithm_2d": "Frontal-Delaunay (6)", "algorithm_3d": "Delaunay (1)", "optimize": True},
            "regions": region_report(regions, arguments.order),
            "surface_groups": {name: len(surfaces) for name, surfaces in sorted(groups.items())},
            "interfaces": check_conformity(arrays["tetrahedra"], arrays["tetrahedron_region"], arrays["region_names"],
                                           arrays["triangles"], arrays["triangle_group"], arrays["group_names"]),
            "nodes": int(gmsh.model.mesh.getNodes()[0].size),
            "files": [output, stem + ".npz"],
        }
        with open(os.path.join(os.path.dirname(output) or ".", "mesh_report.json"), "w") as handle:
            json.dump(report, handle, indent=2)
        print(json.dumps(report, indent=2))
        return report
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    main()
