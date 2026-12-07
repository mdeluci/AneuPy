"""Conformal meshes of AneuPy models, with a prescribed number of elements across each wall layer.

This module runs in any Python that has Gmsh (``pip install gmsh``); SALOME is not needed. It
reads a directory written by :func:`aneupy.export_solids` (one CAD file per solid and
``solids.json``).

**Idealized models** are meshed in two parts that share their interface exactly:

1. The fluid domain and the thrombus are meshed with tetrahedra by Gmsh, after the two solids
   are fragmented together, so they share the triangles of the lumen surface.
2. The wall is built from the triangles of the vessel surface (the outer boundary of the fluid
   domain and the thrombus). Every node of that surface is moved along the outward normal of the
   analytic vessel surface in steps of ``thickness / elements_per_layer`` for each layer, and
   each triangle is extruded into a column of prisms. Each layer therefore has exactly
   ``elements_per_layer`` elements across its thickness, everywhere, and its thickness is that of
   the CAD layer, which is a normal offset of the same surface. With ``wall_elements="tetra"``
   each prism is split into three tetrahedra, conformally (each quadrilateral face is split along
   the diagonal through its node of smallest index).

**Other models** (image-derived, or built by hand) are meshed with tetrahedra throughout. The
element size in each solid layer is limited to its smallest thickness divided by
``elements_per_layer``, and the report gives the resulting estimate of elements across it.

Physical groups: one volume per solid; ``inlet`` and ``outlet`` (ends of the fluid domain);
``wall_end_1`` and ``wall_end_2`` (ends of the solid layers); ``<a>__<b>`` for the interface
between solids ``a`` and ``b``; ``outer_wall``. The mesh is written as ``mesh.msh`` (Gmsh 4.1) and
``mesh.npz``; ``mesh_report.json`` gives the settings, the element counts and qualities, the
elements across each layer, the measured layer thicknesses and the conformity of each interface.
"""
import json
import os

import numpy as np

from .idealized import IdealizedParameters

GMSH_TETRA, GMSH_PRISM, GMSH_TRIANGLE, GMSH_QUAD = 4, 6, 2, 3


def _gmsh():
    """Import Gmsh or explain how to install it."""
    try:
        import gmsh
    except ImportError as error:  # pragma: no cover - depends on the environment
        raise ImportError("aneupy.mesh needs Gmsh: pip install gmsh") from error
    return gmsh


def read_manifest(model_dir):
    """Return the content of ``solids.json`` in a model directory."""
    with open(os.path.join(model_dir, "solids.json")) as handle:
        return json.load(handle)


def mesh_model(model_dir, size=1.0, wall_size=None, elements_per_layer=3, wall_elements="prism",
               file_format="brep", curvature_points=24, output=None, threads=0):
    """Mesh an exported AneuPy model.

    Parameters
    ----------
    model_dir : str
        Directory with ``solids.json`` and one CAD file per solid.
    size : float, optional
        Largest element size in mm.
    wall_size : float, optional
        Element size in mm on the vessel surface (the in-plane size of the wall elements) and,
        for other models, the largest size in the solid layers. Default: ``size``.
    elements_per_layer : int, optional
        Elements across the thickness of each wall layer, at least 1 (default 3).
    wall_elements : {"prism", "tetra"}, optional
        Element type of the structured wall of idealized models.
    file_format : {"brep", "step"}, optional
        CAD files to read.
    curvature_points : int, optional
        Elements per 2 pi of surface curvature (0 disables).
    output : str, optional
        Mesh file. Default: ``model_dir/mesh.msh``.
    threads : int, optional
        Threads for Gmsh (0: automatic).

    Returns
    -------
    dict
        The report also written to ``mesh_report.json``.
    """
    if int(elements_per_layer) < 1:
        raise ValueError("elements_per_layer must be at least 1")
    if wall_elements not in ("prism", "tetra"):
        raise ValueError("wall_elements must be 'prism' or 'tetra'")
    wall_size = float(wall_size or size)
    output = output or os.path.join(model_dir, "mesh.msh")
    manifest = read_manifest(model_dir)
    gmsh = _gmsh()
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", threads)
        settings = {"size_mm": size, "wall_size_mm": wall_size, "elements_per_layer": int(elements_per_layer),
                    "curvature_points": curvature_points, "algorithm_2d": "Frontal-Delaunay (6)",
                    "algorithm_3d": "Delaunay (1)", "optimize": True}
        if manifest.get("model", {}).get("type") == "idealized":
            settings["wall"] = "structured {}s along the vessel surface normals".format(wall_elements)
            mesh = _layered_mesh(gmsh, model_dir, manifest, size, wall_size, int(elements_per_layer),
                                 wall_elements, file_format, curvature_points)
        else:
            settings["wall"] = "tetrahedra, size limited to the smallest layer thickness / elements_per_layer"
            mesh = _free_mesh(gmsh, model_dir, manifest, size, wall_size, int(elements_per_layer), file_format,
                              curvature_points)
        report = _write(gmsh, mesh, output)
        report["settings"] = settings
        with open(os.path.join(os.path.dirname(os.path.abspath(output)), "mesh_report.json"), "w") as handle:
            json.dump(report, handle, indent=2)
        return report
    finally:
        gmsh.finalize()


# ----------------------------------------------------------------------------------------------
# Common steps
# ----------------------------------------------------------------------------------------------

def _import(gmsh, model_dir, names, file_format):
    """Import solids, fragment them together and return the volume tags of each solid."""
    tags = []
    for name in names:
        path = os.path.join(model_dir, "{}.{}".format(name, file_format))
        volumes = [tag for dim, tag in gmsh.model.occ.importShapes(path, highestDimOnly=True) if dim == 3]
        if len(volumes) != 1:
            raise RuntimeError("{} holds {} volumes instead of one".format(path, len(volumes)))
        tags.append(volumes[0])
    if len(tags) > 1:
        _, mapping = gmsh.model.occ.fragment([(3, tags[0])], [(3, tag) for tag in tags[1:]])
    else:
        mapping = [[(3, tags[0])]]
    gmsh.model.occ.synchronize()
    regions = {name: [tag for dim, tag in children if dim == 3] for name, children in zip(names, mapping)}
    owner = {}
    for name, volumes in regions.items():
        if not volumes:
            raise RuntimeError("The solid {} vanished in the fragmentation".format(name))
        for tag in volumes:
            if tag in owner:
                raise RuntimeError("{} and {} overlap".format(owner[tag], name))
            owner[tag] = name
    return regions, owner


def _surfaces(gmsh, names, owner):
    """Classify the surfaces of the imported volumes by the solids they bound."""
    shared, caps, free = {}, [], {}
    for _, surface in gmsh.model.getEntities(2):
        solids = sorted({owner[tag] for tag in gmsh.model.getAdjacencies(2, surface)[0]}, key=names.index)
        if len(solids) == 2:
            shared.setdefault("{}__{}".format(*solids), []).append(surface)
        elif gmsh.model.getType(2, surface) == "Plane":
            caps.append((surface, solids[0]))
        else:
            free.setdefault(solids[0], []).append(surface)
    return shared, caps, free


def _size_field(gmsh, surfaces, size, near_size, curvature_points, volumes=()):
    """Set the global size, a finer size near the given surfaces and, inside the given volumes, at most that size."""
    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.05 * min(size, near_size))
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", curvature_points)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    if near_size < size and surfaces:
        field = gmsh.model.mesh.field
        distance = field.add("Distance")
        field.setNumbers(distance, "SurfacesList", sorted(surfaces))
        field.setNumber(distance, "Sampling", 60)
        threshold = field.add("Threshold")
        field.setNumber(threshold, "InField", distance)
        field.setNumber(threshold, "SizeMin", near_size)
        field.setNumber(threshold, "SizeMax", size)
        field.setNumber(threshold, "DistMin", 0.0)
        field.setNumber(threshold, "DistMax", 4.0 * size)
        background = threshold
        if volumes:
            constant = field.add("Constant")
            field.setNumbers(constant, "VolumesList", sorted(volumes))
            field.setNumber(constant, "VIn", near_size)
            field.setNumber(constant, "VOut", size)
            field.setNumber(constant, "IncludeBoundary", 1)
            background = field.add("Min")
            field.setNumbers(background, "FieldsList", [threshold, constant])
        field.setAsBackgroundMesh(background)


class _Mesh:
    """Nodes and elements by region and boundary group, with 0-based node indices."""

    def __init__(self, nodes):
        self.nodes = np.asarray(nodes, dtype=float)
        self.cells = {}      # region -> {gmsh type: (m, k) int array}
        self.faces = {}      # group -> {gmsh type: (m, k) int array}
        self.checks = {}

    def add_cells(self, region, kind, block):
        if len(block):
            self.cells.setdefault(region, {}).setdefault(kind, []).append(np.asarray(block, dtype=np.int64))

    def add_faces(self, group, kind, block):
        if len(block):
            self.faces.setdefault(group, {}).setdefault(kind, []).append(np.asarray(block, dtype=np.int64))

    def finish(self):
        for table in (self.cells, self.faces):
            for name in table:
                for kind in table[name]:
                    if isinstance(table[name][kind], list):
                        table[name][kind] = np.vstack(table[name][kind])


def _gmsh_nodes(gmsh):
    """Return node coordinates and a map from Gmsh node tags to 0-based indices."""
    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    index = np.full(int(tags.max()) + 1, -1, dtype=np.int64)
    index[tags.astype(np.int64)] = np.arange(tags.size)
    return coordinates.reshape(-1, 3), index


def _elements(gmsh, dim, tag, index, kind):
    """Return the elements of one type on one entity, as 0-based node indices."""
    types, _, connectivity = gmsh.model.mesh.getElements(dim, tag)
    for found, nodes in zip(types, connectivity):
        if found == kind:
            width = gmsh.model.mesh.getElementProperties(kind)[3]
            return index[nodes.astype(np.int64)].reshape(-1, width)
    return np.zeros((0, gmsh.model.mesh.getElementProperties(kind)[3]), dtype=np.int64)


def _end_side(points, axis, middle):
    """Return 1 or 2 for the end of the model on which points lie."""
    return 1 if np.mean(points[:, axis]) < middle else 2


# ----------------------------------------------------------------------------------------------
# Idealized models: structured wall
# ----------------------------------------------------------------------------------------------

def _layered_mesh(gmsh, model_dir, manifest, size, wall_size, per_layer, wall_elements, file_format,
                  curvature_points):
    """Tetrahedra in the fluid and the thrombus, and a structured wall extruded from the vessel surface."""
    model = manifest["model"]
    parameters = IdealizedParameters(**{key: model["parameters"][key] for key in IdealizedParameters.FIELDS})
    inner = list(model["inner_solids"])
    layers = [(layer["name"], float(layer["thickness_mm"])) for layer in model["wall_layers"]]
    gmsh.model.add("aneupy")
    regions, owner = _import(gmsh, model_dir, inner, file_format)
    shared, caps, free = _surfaces(gmsh, inner, owner)
    vessel = [surface for name in inner for surface in free.get(name, [])]
    _size_field(gmsh, vessel, size, wall_size, curvature_points)
    gmsh.model.mesh.generate(3)
    nodes, index = _gmsh_nodes(gmsh)
    mesh = _Mesh(nodes)
    for name, volumes in regions.items():
        for volume in volumes:
            mesh.add_cells(name, GMSH_TETRA, _elements(gmsh, 3, volume, index, GMSH_TETRA))
    for key, surfaces in shared.items():
        for surface in surfaces:
            mesh.add_faces(key, GMSH_TRIANGLE, _elements(gmsh, 2, surface, index, GMSH_TRIANGLE))
    axis, middle = 2, 0.5 * parameters.length
    for surface, solid in caps:
        triangles = _elements(gmsh, 2, surface, index, GMSH_TRIANGLE)
        end = _end_side(nodes[triangles.ravel()], axis, middle)
        group = ("inlet" if end == 1 else "outlet") if solid == inner[0] else "wall_end_{}".format(end)
        mesh.add_faces(group, GMSH_TRIANGLE, triangles)
    # Base of the wall: triangles of the vessel surface, with the inner solid each one bounds.
    base, base_owner = [], []
    for name in inner:
        for surface in free.get(name, []):
            triangles = _elements(gmsh, 2, surface, index, GMSH_TRIANGLE)
            base.append(triangles)
            base_owner.extend([name] * len(triangles))
    base = np.vstack(base)
    base_owner = np.array(base_owner)
    _extrude_wall(mesh, parameters, base, base_owner, layers, per_layer, wall_elements, axis, middle)
    mesh.finish()
    return mesh


def _extrude_wall(mesh, parameters, base, base_owner, layers, per_layer, wall_elements, axis, middle):
    """Extrude the vessel surface triangles along the analytic normals into structured layers."""
    surface_nodes = np.unique(base)
    foot, normal, distance = parameters.closest_on_vessel_surface(mesh.nodes[surface_nodes])
    mesh.checks["vessel_surface_nodes_off_analytic_surface_mm"] = float(distance.max())
    # The elements are straight-sided: the midpoints of the surface edges lie inside the curved surface.
    edges = np.unique(np.sort(np.vstack([base[:, [0, 1]], base[:, [1, 2]], base[:, [2, 0]]]), axis=1), axis=0)
    midpoints = 0.5 * (mesh.nodes[edges[:, 0]] + mesh.nodes[edges[:, 1]])
    mesh.checks["chord_error_mm"] = float(parameters.distance_to_vessel_surface(midpoints).max())
    # Orient the base triangles so that their normal points outwards, along the extrusion.
    position = np.full(mesh.nodes.shape[0], -1, dtype=np.int64)
    position[surface_nodes] = np.arange(surface_nodes.size)
    corners = mesh.nodes[base]
    facet_normal = np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0])
    average = normal[position[base]].mean(axis=1)
    flip = np.sum(facet_normal * average, axis=1) < 0.0
    base[flip] = base[flip][:, [0, 2, 1]]
    # Node levels: level 0 is the vessel surface; each layer adds per_layer levels.
    steps = []
    for name, thickness in layers:
        steps.extend([(name, thickness / per_layer)] * per_layer)
    heights = np.concatenate([[0.0], np.cumsum([step for _, step in steps])])
    levels = [surface_nodes]
    new_nodes = []
    start = mesh.nodes.shape[0]
    for height in heights[1:]:
        count = surface_nodes.size
        levels.append(np.arange(start, start + count))
        new_nodes.append(mesh.nodes[surface_nodes] + height * normal)
        start += count
    mesh.nodes = np.vstack([mesh.nodes] + new_nodes)
    level_of = [np.full(mesh.nodes.shape[0], -1, dtype=np.int64) for _ in levels]
    for number, ids in enumerate(levels):
        level_of[number][surface_nodes] = ids
    # Prisms (or tetrahedra), level by level.
    columns = [level_of[number][base] for number in range(len(levels))]
    for number, (name, _) in enumerate(steps):
        prisms = np.hstack([columns[number], columns[number + 1]])
        if wall_elements == "prism":
            mesh.add_cells(name, GMSH_PRISM, prisms)
        else:
            mesh.add_cells(name, GMSH_TETRA, split_prisms(prisms, mesh.nodes))
    # Interfaces: base (inner solid -> first layer), between layers, and the outer surface.
    first = layers[0][0]
    for name in np.unique(base_owner):
        mesh.add_faces("{}__{}".format(name, first), GMSH_TRIANGLE, columns[0][base_owner == name])
    level = 0
    for (name, _), (following, _) in zip(layers[:-1], layers[1:]):
        level += per_layer
        mesh.add_faces("{}__{}".format(name, following), GMSH_TRIANGLE, columns[level])
    mesh.add_faces("outer_wall", GMSH_TRIANGLE, columns[-1])
    # Ends: the boundary edges of the vessel surface, extruded into quadrilaterals.
    edges = np.sort(np.vstack([base[:, [0, 1]], base[:, [1, 2]], base[:, [2, 0]]]), axis=1)
    unique, counts = np.unique(edges, axis=0, return_counts=True)
    boundary = unique[counts == 1]
    for number in range(len(steps)):
        top = number + 1
        quads = np.column_stack([level_of[number][boundary[:, 0]], level_of[number][boundary[:, 1]],
                                 level_of[top][boundary[:, 1]], level_of[top][boundary[:, 0]]])
        for side in (1, 2):
            selected = np.array([_end_side(mesh.nodes[quad], axis, middle) == side for quad in quads], dtype=bool)
            if wall_elements == "prism":
                mesh.add_faces("wall_end_{}".format(side), GMSH_QUAD, quads[selected])
            else:
                mesh.add_faces("wall_end_{}".format(side), GMSH_TRIANGLE, split_quads(quads[selected]))
    # Checks: elements across each layer, and the thickness of each layer along the analytic normals.
    across, thickness_error = {}, 0.0
    offset = 0.0
    for name, thickness in layers:
        across[name] = sum(1 for step_name, _ in steps if step_name == name)
        offset += thickness
        top_nodes = levels[sum(across.values())]
        measured = parameters.distance_to_vessel_surface(mesh.nodes[top_nodes])
        thickness_error = max(thickness_error, float(np.abs(measured - offset).max()))
    mesh.checks["elements_across_thickness"] = across
    mesh.checks["elements_across_thickness_basis"] = "structured: counted levels of the extrusion"
    mesh.checks["layer_boundary_distance_error_mm"] = thickness_error


def split_prisms(prisms, nodes):
    """Split prisms into three tetrahedra each, conformally between neighbouring prisms.

    Each quadrilateral face is split along the diagonal through its node of smallest index, which
    is the same choice from both prisms that share the face (Dompierre et al., 1999).

    Parameters
    ----------
    prisms : array_like, shape (m, 6)
        Node indices: bottom triangle (0, 1, 2) and top triangle (3, 4, 5), with vertical edges
        0-3, 1-4 and 2-5.
    nodes : array_like, shape (n, 3)
        Node coordinates, used to orient the tetrahedra.

    Returns
    -------
    numpy.ndarray
        Tetrahedra with shape ``(3 m, 4)`` and positive volume.
    """
    prisms = np.asarray(prisms, dtype=np.int64)
    rotations = {0: [0, 1, 2, 3, 4, 5], 1: [1, 2, 0, 4, 5, 3], 2: [2, 0, 1, 5, 3, 4],
                 3: [3, 5, 4, 0, 2, 1], 4: [4, 3, 5, 1, 0, 2], 5: [5, 4, 3, 2, 1, 0]}
    smallest = np.argmin(prisms, axis=1)
    result = np.empty((prisms.shape[0], 3, 4), dtype=np.int64)
    for vertex, order in rotations.items():
        selected = smallest == vertex
        if not np.any(selected):
            continue
        p = prisms[selected][:, order]
        # Vertex 0 has the smallest index. The face (1, 2, 5, 4) is split through its smallest node.
        through_1_5 = np.minimum(p[:, 1], p[:, 5]) < np.minimum(p[:, 2], p[:, 4])
        first = np.where(through_1_5[:, None], p[:, [0, 1, 2, 5]], p[:, [0, 1, 2, 4]])
        second = np.where(through_1_5[:, None], p[:, [0, 1, 5, 4]], p[:, [0, 4, 2, 5]])
        third = p[:, [0, 4, 5, 3]]
        result[selected] = np.stack([first, second, third], axis=1)
    tets = result.reshape(-1, 4)
    corners = np.asarray(nodes)[tets]
    volume = np.einsum("ij,ij->i", np.cross(corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]),
                       corners[:, 3] - corners[:, 0])
    tets[volume < 0.0] = tets[volume < 0.0][:, [0, 2, 1, 3]]
    return tets


def split_quads(quads):
    """Split quadrilaterals into two triangles along the diagonal through their node of smallest index."""
    quads = np.asarray(quads, dtype=np.int64)
    if not len(quads):
        return np.zeros((0, 3), dtype=np.int64)
    shift = np.argmin(quads, axis=1)
    rolled = np.stack([np.roll(quad, -k) for quad, k in zip(quads, shift)])
    return np.vstack([rolled[:, [0, 1, 2]], rolled[:, [0, 2, 3]]])


# ----------------------------------------------------------------------------------------------
# Other models: tetrahedra throughout
# ----------------------------------------------------------------------------------------------

def _free_mesh(gmsh, model_dir, manifest, size, wall_size, per_layer, file_format, curvature_points):
    """Tetrahedra in all solids, with the size in each solid layer limited by its thickness."""
    names = list(manifest["solids"])
    gmsh.model.add("aneupy")
    regions, owner = _import(gmsh, model_dir, names, file_format)
    shared, caps, free = _surfaces(gmsh, names, owner)
    thinnest = {}
    for name, record in manifest.get("diagnostics", {}).items():
        # Thicknesses are recorded on the outer boundary of a layer ("<layer>_outer") or on the layer.
        layer = name[:-len("_outer")] if name.endswith("_outer") and name[:-len("_outer")] in names else name
        for key, value in record.items():
            if key.startswith("thickness_from_"):
                thinnest[layer] = float(value[0])
            elif key == "normal_thickness_mm":
                thinnest[layer] = float(value)
    limits = [value / per_layer for value in thinnest.values() if value > 0.0]
    solid_size = min([wall_size] + limits)
    solid_surfaces = [tag for name in names[1:] for volume in regions[name]
                      for dim, tag in gmsh.model.getBoundary([(3, volume)], combined=False, oriented=False)]
    solid_volumes = [volume for name in names[1:] for volume in regions[name]]
    # Mesh, measure the elements across each layer and, if a layer has too few, refine and mesh again.
    for attempt in range(4):
        for field in gmsh.model.mesh.field.list():
            gmsh.model.mesh.field.remove(field)
        gmsh.model.mesh.clear()
        _size_field(gmsh, solid_surfaces, size, solid_size, curvature_points, volumes=solid_volumes)
        gmsh.model.mesh.generate(3)
        across, conservative = _estimate_across(gmsh, regions, names, thinnest)
        shortfall = min([value / per_layer for value in across.values()] + [1.0])
        if shortfall >= 1.0 or attempt == 3:
            break
        solid_size *= 0.97 * shortfall
    nodes, index = _gmsh_nodes(gmsh)
    mesh = _Mesh(nodes)
    for name, volumes in regions.items():
        for volume in volumes:
            mesh.add_cells(name, GMSH_TETRA, _elements(gmsh, 3, volume, index, GMSH_TETRA))
    for key, surfaces in shared.items():
        for surface in surfaces:
            mesh.add_faces(key, GMSH_TRIANGLE, _elements(gmsh, 2, surface, index, GMSH_TRIANGLE))
    box = np.array(gmsh.model.getBoundingBox(-1, -1))
    axis = int(np.argmax(box[3:] - box[:3]))
    middle = 0.5 * (box[axis] + box[axis + 3])
    for surface, solid in caps:
        triangles = _elements(gmsh, 2, surface, index, GMSH_TRIANGLE)
        end = _end_side(nodes[triangles.ravel()], axis, middle)
        group = ("inlet" if end == 1 else "outlet") if solid == names[0] else "wall_end_{}".format(end)
        mesh.add_faces(group, GMSH_TRIANGLE, triangles)
    for name, surfaces in free.items():
        group = "outer_wall" if name == names[-1] else "free_surface_of_{}".format(name)
        for surface in surfaces:
            mesh.add_faces(group, GMSH_TRIANGLE, _elements(gmsh, 2, surface, index, GMSH_TRIANGLE))
    mesh.finish()
    mesh.checks["elements_across_thickness"] = across
    mesh.checks["elements_across_thickness_basis"] = ("estimate: smallest thickness of the layer divided by the "
                                                      "median edge length of its tetrahedra")
    mesh.checks["elements_across_thickness_with_95th_percentile_edge"] = conservative
    mesh.checks["meshing_attempts"] = attempt + 1
    mesh.checks["solid_element_size_mm"] = solid_size
    return mesh


def _estimate_across(gmsh, regions, names, thinnest):
    """Estimate the elements across each solid layer from the edge lengths of its tetrahedra."""
    across, conservative = {}, {}
    nodes, index = _gmsh_nodes(gmsh)
    for name in names[1:]:
        if name not in thinnest:
            continue
        lengths = []
        for volume in regions[name]:
            corners = nodes[_elements(gmsh, 3, volume, index, GMSH_TETRA)]
            lengths.extend(np.linalg.norm(corners[:, a] - corners[:, b], axis=1)
                           for a in range(4) for b in range(a + 1, 4))
        lengths = np.concatenate(lengths)
        across[name] = round(thinnest[name] / float(np.median(lengths)), 2)
        conservative[name] = round(thinnest[name] / float(np.percentile(lengths, 95)), 2)
    return across, conservative


# ----------------------------------------------------------------------------------------------
# Output and checks
# ----------------------------------------------------------------------------------------------

def _write(gmsh, mesh, output):
    """Write the mesh with Gmsh and as arrays, and return the report."""
    gmsh.model.add("aneupy_output")
    node_tags = np.arange(1, mesh.nodes.shape[0] + 1)
    entity = 0
    report = {"regions": {}, "surface_groups": {}, "nodes": int(mesh.nodes.shape[0])}
    first = True
    element_tag = 1
    arrays = {"nodes": mesh.nodes}
    region_names = list(mesh.cells)
    for number, (name, blocks) in enumerate(mesh.cells.items()):
        entity += 1
        gmsh.model.addDiscreteEntity(3, entity)
        if first:
            gmsh.model.mesh.addNodes(3, entity, node_tags, mesh.nodes.ravel())
            first = False
        record = {}
        for kind, block in blocks.items():
            tags = np.arange(element_tag, element_tag + block.shape[0])
            element_tag += block.shape[0]
            gmsh.model.mesh.addElementsByType(entity, kind, tags, (block + 1).ravel())
            quality = gmsh.model.mesh.getElementQualities(tags, "minSICN")
            label = "tetrahedra" if kind == GMSH_TETRA else "prisms"
            record[label] = int(block.shape[0])
            record["min_quality_minSICN_" + label] = float(quality.min())
            record["mean_quality_minSICN_" + label] = float(quality.mean())
            arrays.setdefault(label, []).append(block)
            arrays.setdefault(label + "_region", []).append(np.full(block.shape[0], number))
        gmsh.model.setPhysicalName(3, gmsh.model.addPhysicalGroup(3, [entity]), name)
        report["regions"][name] = record
    group_names = sorted(mesh.faces)
    for number, name in enumerate(group_names):
        entity += 1
        gmsh.model.addDiscreteEntity(2, entity)
        count = 0
        for kind, block in mesh.faces[name].items():
            tags = np.arange(element_tag, element_tag + block.shape[0])
            element_tag += block.shape[0]
            gmsh.model.mesh.addElementsByType(entity, kind, tags, (block + 1).ravel())
            label = "triangles" if kind == GMSH_TRIANGLE else "quads"
            arrays.setdefault(label, []).append(block)
            arrays.setdefault(label + "_group", []).append(np.full(block.shape[0], number))
            count += block.shape[0]
        gmsh.model.setPhysicalName(2, gmsh.model.addPhysicalGroup(2, [entity]), name)
        report["surface_groups"][name] = int(count)
    gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
    gmsh.write(output)
    for key in list(arrays):
        if isinstance(arrays[key], list):
            arrays[key] = np.concatenate(arrays[key]) if key.endswith(("_region", "_group")) else np.vstack(arrays[key])
    arrays["region_names"] = np.array(region_names)
    arrays["group_names"] = np.array(group_names)
    # Backward compatible names used by the solver example.
    if "tetrahedra" in arrays:
        arrays["tetrahedron_region"] = arrays["tetrahedra_region"]
    arrays["triangle_group"] = arrays["triangles_group"]
    stem = os.path.splitext(output)[0]
    np.savez_compressed(stem + ".npz", **arrays)
    report["interfaces"] = check_conformity(mesh)
    report["inverted_elements"] = count_inverted(mesh)
    report.update(mesh.checks)
    report["files"] = [output, stem + ".npz"]
    return report


def _element_faces(kind, block):
    """Return the triangular faces of elements, as sorted node triples."""
    if kind == GMSH_TETRA:
        faces = [block[:, [0, 1, 2]], block[:, [0, 1, 3]], block[:, [0, 2, 3]], block[:, [1, 2, 3]]]
    else:
        faces = [block[:, [0, 1, 2]], block[:, [3, 4, 5]]]
    return [np.sort(face, axis=1) for face in faces]


def check_conformity(mesh):
    """Check that every interface triangle is a face of one element on each side.

    Returns, for each interface, the number of triangles and the number that do not match a face
    of an element in each of the two solids (zero for a conformal mesh).
    """
    table = {}
    for name, blocks in mesh.cells.items():
        for kind, block in blocks.items():
            for faces in _element_faces(kind, block):
                for face in map(tuple, faces):
                    table.setdefault(face, set()).add(name)
    result = {}
    for group, blocks in mesh.faces.items():
        if "__" not in group or GMSH_TRIANGLE not in blocks:
            continue
        expected = set(group.split("__"))
        triangles = np.sort(blocks[GMSH_TRIANGLE][:, :3], axis=1)
        unmatched = sum(1 for face in map(tuple, triangles) if table.get(face, set()) != expected)
        result[group] = {"triangles": int(triangles.shape[0]), "unmatched": int(unmatched)}
    return result


def count_inverted(mesh):
    """Return the number of elements with non-positive volume in each region."""
    result = {}
    for name, blocks in mesh.cells.items():
        count = 0
        for kind, block in blocks.items():
            corners = mesh.nodes[block]
            if kind == GMSH_TETRA:
                tets = [corners[:, :4]]
            else:
                tets = [corners[:, [0, 1, 2, 3]], corners[:, [1, 2, 0, 4]], corners[:, [2, 0, 1, 5]]]
            for tet in tets:
                volume = np.einsum("ij,ij->i", np.cross(tet[:, 1] - tet[:, 0], tet[:, 2] - tet[:, 0]),
                                   tet[:, 3] - tet[:, 0])
                count += int(np.sum(volume <= 0.0))
        result[name] = count
    return result


def main(argv=None):
    """Command-line entry point: ``python -m aneupy.mesh MODEL_DIR [options]``."""
    import argparse

    parser = argparse.ArgumentParser(description="Mesh an exported AneuPy model with Gmsh.")
    parser.add_argument("model_dir", help="directory with solids.json and one CAD file per solid")
    parser.add_argument("--size", type=float, default=1.0, help="largest element size in mm (default 1.0)")
    parser.add_argument("--wall-size", type=float, default=None,
                        help="element size on the vessel surface and in the wall, in mm (default: --size)")
    parser.add_argument("--elements-per-layer", type=int, default=3,
                        help="elements across the thickness of each wall layer (default 3)")
    parser.add_argument("--wall-elements", default="prism", choices=("prism", "tetra"),
                        help="element type of the structured wall of idealized models (default prism)")
    parser.add_argument("--curvature-points", type=int, default=24,
                        help="elements per 2*pi of surface curvature (default 24; 0 disables)")
    parser.add_argument("--format", default="brep", choices=("brep", "step"), help="CAD files to read")
    parser.add_argument("--output", default=None, help="mesh file (default MODEL_DIR/mesh.msh)")
    parser.add_argument("--threads", type=int, default=0, help="threads for Gmsh (default: automatic)")
    arguments = parser.parse_args(argv)
    report = mesh_model(arguments.model_dir, size=arguments.size, wall_size=arguments.wall_size,
                        elements_per_layer=arguments.elements_per_layer, wall_elements=arguments.wall_elements,
                        file_format=arguments.format, curvature_points=arguments.curvature_points,
                        output=arguments.output, threads=arguments.threads)
    print(json.dumps(report, indent=2))
    return report


if __name__ == "__main__":
    main()
