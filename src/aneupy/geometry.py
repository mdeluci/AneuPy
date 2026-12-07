"""SALOME layer: sections, shells and solids built with the GEOM module.

This is the only module that imports SALOME. Run it inside a SALOME environment, for
example with ``salome shell -- python3 script.py``.

Conventions
-----------
Lengths are in millimetres. A section is defined in the XY plane of its local coordinate
system (LCS), given by an origin and by local X and Y axes in global coordinates; its
normal is the local Z axis. The seam of a circle lies on the local X axis. Geometric
tolerances are in model units.
"""

import json
import math
import os

import numpy as np

try:
    # Layout of recent SALOME versions.
    from salome.kernel import GEOM, salome
except ImportError:
    # Layout of SALOME 9.11.
    import GEOM
    import salome
from salome.geom import geomBuilder

from .transforms import axis_angle_from_axes, orthonormal_axes
from .validation import (
    GeometryError,
    as_vector3,
    check_cut_volume,
    check_loft_volume,
    check_offset_solid,
    check_sections_do_not_intersect,
    check_surface_deviation,
    expected_loft_volume,
    require_positive,
    station_deviation,
)

#: Size of one model unit in metres. Exports use it because SALOME treats model units as metres.
MODEL_UNIT_IN_METRES = 1.0e-3


def _refresh_object_browser():
    """Refresh the SALOME object browser when a GUI session is available."""
    gui = getattr(salome, "sg", None)
    refresh = getattr(gui, "updateObjBrowser", None)
    if refresh is not None:
        refresh()


class Domain:
    """Container and factory of the sections, shells and solids of one model.

    Creating a domain initializes the SALOME study and the GEOM module.

    Attributes
    ----------
    sections, shells, solids : dict
        Created entities by name.
    diagnostics : dict
        Measured quality of each solid, filled by the pipelines.
    """

    def __init__(self):
        self.sections = {}
        self.shells = {}
        self.solids = {}
        self.info = {}
        #: Measured quality of each built solid (surface deviation, gaps, thicknesses), by name.
        self.diagnostics = {}
        #: Description of the model for meshing: ``{"type": "general"}`` or, for idealized models, the
        #: parameters, the inner solids and the wall layers.
        self.model = {"type": "general"}
        salome.salome_init()
        self.study = salome.myStudy
        self.geompy = geomBuilder.New()
        self.geompy.addToStudyAuto(0)

    def add_section(self, name, origin, x_axis=None, y_axis=None, folder=True):
        """Add a :class:`Section`. See that class for the arguments."""
        self._require_new(name, self.sections, "section")
        self.sections[name] = Section(name, origin, x_axis=x_axis, y_axis=y_axis, folder=folder)

    def add_shell(self, name, sections, check_surface=True, surface_tolerance=0.05, surface_ratio=0.02, **options):
        """Add a :class:`Shell` through the named sections, in the given order.

        The lofted surface is then sampled and compared with the radii interpolated between
        the sections (see :func:`aneupy.validation.station_deviation`). A surface that leaves
        them by more than a quarter of the radius, which happens when sections are too sparse
        or uneven, is rejected. A deviation above both ``surface_tolerance`` and
        ``surface_ratio`` times the radius gives a warning. The largest deviation is stored in
        :attr:`diagnostics`.

        Parameters
        ----------
        name : str
            Shell name.
        sections : sequence of str
            Names of existing sections.
        check_surface : bool, optional
            Compare the lofted surface with its sections.
        surface_tolerance : float, optional
            Deviation in mm admitted without a warning.
        surface_ratio : float, optional
            Deviation relative to the radius admitted without a warning.
        **options
            Options of :class:`Shell`.
        """
        self._require_new(name, self.shells, "shell")
        shell = Shell(name, [self._get(self.sections, section, "section") for section in sections], **options)
        if check_surface:
            members = shell.sections
            deviation, reference = station_deviation(
                self._sample_face(shell.face), [section.origin for section in members],
                [section.z_axis for section in members], [section.radius for section in members])
            largest = check_surface_deviation(deviation, reference, name, surface_tolerance,
                                              warn_ratio=surface_ratio)
            self.diagnostics.setdefault(name, {})["max_deviation_from_sections_mm"] = largest
        self.shells[name] = shell

    def add_shell_through_rings(self, name, rings, precision=1.0e-5, caps=(True, True)):
        """Add an open surface lofted through closed rings of points, such as offset curves.

        Each ring becomes a closed interpolating B-spline curve, and the surface passes through
        all of them. The first and last rings, where ``caps`` asks for a cap, must be planar;
        their planar faces become the caps of the surface.

        Parameters
        ----------
        name : str
            Shell name.
        rings : array_like, shape (n, m, 3)
            ``n`` rings of ``m`` points each, in axial order, all starting on the same side.
        precision : float, optional
            3D precision of ``MakeThruSections``.
        caps : tuple of bool, optional
            Whether to build the cap of the first and of the last ring.
        """
        self._require_new(name, self.shells, "shell")
        rings = np.asarray(rings, dtype=float)
        if rings.ndim != 3 or rings.shape[0] < 2 or rings.shape[1] < 4 or rings.shape[2] != 3:
            raise GeometryError("Shell '{}' needs at least two rings of at least four points".format(name))
        curves = []
        for ring in rings:
            vertices = [self.geompy.MakeVertex(*point) for point in ring]
            curves.append(self.geompy.MakeInterpol(vertices, True, False))
        face = self.geompy.MakeThruSections(curves, False, precision, False)
        faces = []
        for wanted, curve in zip(caps, (curves[0], curves[-1])):
            try:
                faces.append(self.geompy.MakeFaceWires([curve], True) if wanted else None)
            except Exception as error:  # noqa: BLE001 - GEOM raises plain exceptions
                raise GeometryError("The end rings of '{}' are not planar ({})".format(name, error))
        self.geompy.addToStudy(face, name)
        self.shells[name] = RingShell(name, face, faces)

    def add_solid_from_shell(self, name, shell, folder=False):
        """Add a solid bounded by the named closed shell, and check its volume against its sections."""
        self._require_new(name, self.solids, "solid")
        source = self._get(self.shells, shell, "shell")
        self.solids[name] = Solid(name, self.geompy.MakeSolid([source.geom]), folder=folder, lateral=[source.face],
                                  caps=source.caps)
        check_loft_volume(self.solid_volume(name), source.expected_volume, name)

    def add_solid_from_faces(self, name, shells, cap_sections=(), expected_volume=None, folder=False,
                             sewing_precision=1.0e-4):
        """Add a solid bounded by the surfaces of open shells and the discs of end sections.

        Solids built from the same open shell share that surface exactly, so a fluid domain
        and a thrombus, for example, meet without overlap or gap.

        Parameters
        ----------
        name : str
            Solid name.
        shells : sequence of str
            Names of open shells (built with ``closed=False``) that form the lateral surface.
        cap_sections : sequence of str or "own", optional
            Names of sections whose discs close the ends, or ``"own"`` for the first end face of
            the first shell and the last end face of the last shell, for shells built with
            :meth:`add_shell_through_rings`.
        expected_volume : float, optional
            Volume in cubic millimetres that the solid must have, within the tolerance of
            :func:`aneupy.validation.check_loft_volume`.
        folder : bool, optional
            If true, group the entity in a folder of the study.
        sewing_precision : float, optional
            Sewing tolerance.
        """
        self._require_new(name, self.solids, "solid")
        faces = [self._get(self.shells, shell, "shell").face for shell in shells]
        if cap_sections == "own":
            caps = [self._get(self.shells, shells[0], "shell").caps[0],
                    self._get(self.shells, shells[-1], "shell").caps[1]]
        else:
            caps = [self._get(self.sections, section, "section").bases["face"] for section in cap_sections]
        shell = self.geompy.MakeShell([self.geompy.MakeSewing(faces + caps, sewing_precision)])
        self.solids[name] = Solid(name, self.geompy.MakeSolid([shell]), folder=folder, lateral=faces, caps=caps)
        if expected_volume is not None:
            check_loft_volume(self.solid_volume(name), expected_volume, name)

    def add_solid_from_cut(self, name, solids, folder=False):
        """Add the Boolean difference ``solids[0] - solids[1]``.

        The second solid must lie inside the first one. The cut is rejected if it leaves no
        material, if it leaves more than one solid, or if it removes less than the volume of
        the second solid, which happens when the two boundaries cross.
        """
        self._require_new(name, self.solids, "solid")
        if len(solids) != 2:
            raise GeometryError("A cut needs exactly two solids, got {}".format(len(solids)))
        first = self._get(self.solids, solids[0], "solid").geom
        second = self._get(self.solids, solids[1], "solid").geom
        result = self.geompy.MakeCut(first, second, checkSelfInte=True)
        check_cut_volume(abs(self.geompy.BasicProperties(result)[2]), self.solid_volume(solids[0]),
                         self.solid_volume(solids[1]), name, self.geompy.NumberOfSolids(result))
        self.solids[name] = Solid(name, result, folder=folder)

    def add_solid_from_offset(self, name, solid, distance, folder=False, sewing_precision=1.0e-4):
        """Add the solid bounded by a normal offset of the lateral surface of another solid.

        Every point of the lateral surface of ``solid`` moves by ``distance`` along its outward
        normal; the two planar ends are closed again with planar caps. A layer of uniform
        thickness is then the cut of this solid and ``solid``. The ends of ``solid`` must meet
        its lateral surface at right angles, as in the straight necks of idealized models, so
        that the offset boundaries stay in the end planes.

        Parameters
        ----------
        name : str
            Name of the new solid.
        solid : str
            Name of the solid whose lateral surface is offset.
        distance : float
            Offset distance in mm, positive outwards.
        folder : bool, optional
            If true, group the entity in a folder of the study.
        sewing_precision : float, optional
            Sewing tolerance of the caps.

        Raises
        ------
        GeometryError
            If the offset fails, its boundary is not two planar closed curves, or the distance
            between the two surfaces differs from ``distance``.
        """
        self._require_new(name, self.solids, "solid")
        distance = require_positive(distance, "offset distance of '{}'".format(name))
        source = self._get(self.solids, solid, "solid")
        if not source.caps or len(source.caps) != 2:
            raise GeometryError("'{}' has no planar end caps to offset from".format(solid))
        surface = self.lateral_surface(solid)
        result = None
        for signed in (distance, -distance):
            offset = self.geompy.MakeOffset(surface, signed)
            if offset is None:
                raise GeometryError("The normal offset of '{}' by {} mm failed".format(solid, distance))
            success, closed, opened = self.geompy.GetFreeBoundary(offset)[:3]
            if not success or len(closed) != 2 or opened:
                raise GeometryError("The offset of '{}' does not end in two closed curves; its ends must be "
                                    "perpendicular to its surface".format(solid))
            caps = []
            for cap in source.caps:
                wire = min(closed, key=lambda item, cap=cap: self.geompy.MinDistance(item, cap))
                # The offset end curve surrounds the end disc at the offset distance, in its plane.
                if self.geompy.MinDistance(wire, cap) > abs(signed) + sewing_precision:
                    raise GeometryError("The offset of '{}' leaves the plane of its end; the ends must be "
                                        "perpendicular to its surface".format(solid))
                caps.append(self.geompy.MakeFaceFromSurface(cap, wire))
            shell = self.geompy.MakeShell([self.geompy.MakeSewing([offset] + caps, sewing_precision)])
            candidate = self.geompy.MakeSolid([shell])
            if abs(self.geompy.BasicProperties(candidate)[2]) > abs(self.geompy.BasicProperties(source.geom)[2]):
                result = (candidate, offset, caps)
                break
        if result is None:
            raise GeometryError("The offset of '{}' does not enclose it".format(solid))
        candidate, offset, caps = result
        thickness = self._distances(self._sample_face(offset, 48, 8), surface)
        check_offset_solid(volume=abs(self.geompy.BasicProperties(candidate)[2]),
                           source_volume=self.solid_volume(solid),
                           lateral_area=self.geompy.BasicProperties(surface)[1], distance=distance,
                           thickness_range=(min(thickness), max(thickness)), name=name)
        self.solids[name] = Solid(name, candidate, folder=folder, lateral=[offset], caps=caps)
        self.diagnostics.setdefault(name, {})["offset_distance_range_mm"] = [min(thickness), max(thickness)]

    def _distances(self, points, shape):
        """Return the distance from each point to a shape."""
        return [float(self.geompy.MinDistance(self.geompy.MakeVertex(*point), shape)) for point in points]

    def solid_volume(self, name):
        """Return the volume of a solid in cubic millimetres."""
        return abs(self.geompy.BasicProperties(self._get(self.solids, name, "solid").geom)[2])

    def add_solid_between(self, name, outer, inner, folder=False, sewing_precision=1.0e-4):
        """Add the layer between two nested solids, without a Boolean operation.

        The layer is bounded by the lateral faces of both solids and by two planar rings
        between their end caps, so it shares its inner surface exactly with ``inner`` and its
        outer surface with ``outer``. Both solids need lateral faces and two caps in the same
        order, as built by :meth:`add_solid_from_shell`, :meth:`add_solid_from_faces` and
        :meth:`add_solid_from_offset`.

        Raises
        ------
        GeometryError
            If the layer is not one solid with the volume ``V(outer) - V(inner)``, which means
            that the two surfaces cross.
        """
        self._require_new(name, self.solids, "solid")
        first = self._get(self.solids, outer, "solid")
        second = self._get(self.solids, inner, "solid")
        if not (first.caps and second.caps and len(first.caps) == len(second.caps) == 2):
            raise GeometryError("'{}' and '{}' need two end caps each".format(outer, inner))
        rings = []
        for outer_cap, inner_cap in zip(first.caps, second.caps):
            wires = [self.geompy.SubShapeAll(cap, self.geompy.ShapeType["WIRE"])[0] for cap in (outer_cap, inner_cap)]
            rings.append(self.geompy.MakeFaceWires(wires, True))
        faces = list(first.lateral) + list(second.lateral) + rings
        shell = self.geompy.MakeShell([self.geompy.MakeSewing(faces, sewing_precision)])
        result = self.geompy.MakeSolid([shell])
        check_cut_volume(abs(self.geompy.BasicProperties(result)[2]), self.solid_volume(outer),
                         self.solid_volume(inner), name, self.geompy.NumberOfSolids(result))
        self.solids[name] = Solid(name, result, folder=folder)

    def lateral_faces(self, solid):
        """Return the faces of the lateral surface of a solid.

        For solids built from shells or offsets these are the faces they were built from. For
        other solids, the face of largest area is returned.
        """
        entity = self._get(self.solids, solid, "solid")
        if entity.lateral:
            return list(entity.lateral)
        faces = self.geompy.SubShapeAll(entity.geom, self.geompy.ShapeType["FACE"])
        return [max(faces, key=lambda face: self.geompy.BasicProperties(face)[1])]

    def lateral_surface(self, solid, sewing_precision=1.0e-4):
        """Return the lateral surface of a solid as one face, or as a sewn shell of its faces."""
        faces = self.lateral_faces(solid)
        if len(faces) == 1:
            return faces[0]
        return self.geompy.MakeSewing(faces, sewing_precision)

    def surface_gap(self, inner, outer, n_along=60, n_around=12):
        """Return the local thickness between the lateral surfaces of two nested solids.

        The smallest and largest distances in mm are measured from points sampled on ``inner``
        to the surface of ``outer``.

        This is the local thickness between two nested surfaces. Crossing surfaces are detected
        by the checks of :meth:`add_solid_from_cut`.
        """
        distances = self._distances(self._sample_face(self.lateral_surface(inner), n_along, n_around),
                                    self.lateral_surface(outer))
        return min(distances), max(distances)

    def _sample_face(self, surface, n_along=200, n_around=16):
        """Return points of the faces of a surface (a face or a shell) on a uniform parameter grid.

        ``n_along`` values are taken in the parameter that runs along the vessel (across the
        sections) and ``n_around`` in the one that runs around it. The direction along the
        vessel is the parameter that moves a point farther, which is found on each face.
        """
        points = []
        for face in self.geompy.SubShapeAll(surface, self.geompy.ShapeType["FACE"]):
            def point(u, v, face=face):
                return np.array(self.geompy.PointCoordinates(self.geompy.MakeVertexOnSurface(face, u, v)))

            # Around a closed section, the start and the end of the parameter meet; along the vessel they do not.
            u_closed = np.linalg.norm(point(0.0, 0.5) - point(1.0, 0.5))
            v_closed = np.linalg.norm(point(0.5, 0.0) - point(0.5, 1.0))
            n_u, n_v = (n_around, n_along) if u_closed < v_closed else (n_along, n_around)
            for i in range(n_u):
                for j in range(n_v):
                    points.append(point((i + 0.5) / n_u, (j + 0.5) / n_v).tolist())
        return points

    def sample_surface(self, solid, n_along=200, n_around=16):
        """Return points of the lateral surface of a solid on a uniform parameter grid.

        Parameters
        ----------
        solid : str
            Solid name.
        n_along, n_around : int, optional
            Number of parameter values along the vessel, shared among the faces, and around it.

        Returns
        -------
        list of list of float
            Point coordinates in mm.
        """
        faces = self.lateral_faces(solid)
        count = max(8, n_along // len(faces))
        return [point for face in faces for point in self._sample_face(face, count, n_around)]

    def export_iges(self, solid, file):
        """Export a solid to IGES 5.3 with its physical size (SALOME writes metres)."""
        self.geompy.ExportIGES(self._in_metres(solid), os.path.abspath(file), theVersion="5.3")

    def export_step(self, solid, file):
        """Export a solid to STEP in millimetres with its physical size."""
        self.geompy.ExportSTEP(self._in_metres(solid), os.path.abspath(file), GEOM.LU_MILLIMETER)

    def export_brep(self, solid, file):
        """Export a solid to BREP. BREP stores plain model units (millimetres)."""
        self.geompy.ExportBREP(self._get(self.solids, solid, "solid").geom, os.path.abspath(file))

    def export_stl(self, solid, file, deflection=1.0e-4, relative=True, ascii_format=False):
        """Export a solid to STL. STL stores plain model units (millimetres).

        Parameters
        ----------
        solid : str
            Solid name.
        file : str
            Output path.
        deflection : float, optional
            Maximum chordal deviation of the facets.
        relative : bool, optional
            If true, ``deflection`` is relative to the size of the shape.
        ascii_format : bool, optional
            If true, write ASCII instead of binary.
        """
        self.geompy.ExportSTL(self._get(self.solids, solid, "solid").geom, os.path.abspath(file), ascii_format,
                              deflection, relative)

    def export_vtk(self, solid, file, deflection=1.0e-3):
        """Export a triangulated solid to VTK. VTK stores plain model units (millimetres)."""
        self.geompy.ExportVTK(self._get(self.solids, solid, "solid").geom, os.path.abspath(file), deflection)

    def save(self, file):
        """Save the SALOME study and a JSON summary of the entities.

        Parameters
        ----------
        file : str
            Path of the ``.hdf`` study file. The summary uses the same path with the
            extension ``.cad``.
        """
        file = os.path.abspath(file)
        stem = file[:-4] if file.endswith(".hdf") else file
        # Arguments of SaveAs: path, multi-file flag, ASCII flag.
        self.study.SaveAs(stem + ".hdf", False, False)
        self._get_cad_info()
        with open(stem + ".cad", "w") as output_file:
            json.dump(dict(self.info, diagnostics=self.diagnostics, model=self.model), output_file, indent=2,
                      sort_keys=True, default=str)

    def _in_metres(self, solid):
        """Return a copy of the solid scaled from millimetres to metres."""
        geometry = self._get(self.solids, solid, "solid").geom
        return self.geompy.MakeScaleTransform(geometry, None, MODEL_UNIT_IN_METRES)

    def _get_cad_info(self):
        """Collect length, area, volume, inertia and centre of gravity of each entity."""
        self.info = {"sections": {}, "shells": {}, "solids": {}}
        for kind, entities in (("sections", self.sections), ("shells", self.shells), ("solids", self.solids)):
            for name, entity in entities.items():
                if entity.geom is None:
                    continue
                length, area, volume = self.geompy.BasicProperties(entity.geom)[:3]
                inertia = self.geompy.Inertia(entity.geom)
                labels = ("I11", "I12", "I13", "I21", "I22", "I23", "I31", "I32", "I33", "Ix", "Iy", "Iz")
                record = dict(zip(labels, inertia))
                record.update(Length=length, Area=area, Volume=volume,
                              CDG=self.geompy.PointCoordinates(self.geompy.MakeCDG(entity.geom)))
                self.info[kind][name] = record

    @staticmethod
    def _require_new(name, entities, kind):
        """Raise :class:`GeometryError` if ``name`` is already used."""
        if name in entities:
            raise GeometryError("A {} named '{}' already exists".format(kind, name))

    @staticmethod
    def _get(entities, name, kind):
        """Return an entity by name, or raise :class:`GeometryError` listing valid names."""
        try:
            return entities[name]
        except KeyError:
            raise GeometryError("Unknown {} '{}'. Available: {}".format(kind, name, sorted(entities)))


class Section:
    """A planar cross-section in its local coordinate system.

    Parameters
    ----------
    name : str
        Section name.
    origin : sequence of float
        LCS origin in global coordinates, in mm.
    x_axis, y_axis : sequence of float, optional
        Local X and Y directions in global coordinates. By default, the global axes.
        ``y_axis`` is orthogonalized against ``x_axis``.
    folder : bool, optional
        If true, group the entities in a folder of the study.
    """

    def __init__(self, name, origin, x_axis=None, y_axis=None, folder=True):
        self.name = name
        self.origin = as_vector3(origin, "origin of section '{}'".format(name))
        self.bases = {}
        self.geom = None
        self.radius = None
        self.study = salome.myStudy
        self.geompy = geomBuilder.New()
        self.folder = self.geompy.NewFolder("section_" + name) if folder else None
        self.x_axis, self.y_axis, self.z_axis = orthonormal_axes(
            [1.0, 0.0, 0.0] if x_axis is None else x_axis,
            [0.0, 1.0, 0.0] if y_axis is None else y_axis)
        self.location = self.geompy.MakeVertex(*self.origin)
        self._publish(self.location, "_origin")
        self.lcs = self.geompy.MakeMarker(*(self.origin + self.x_axis + self.y_axis))
        self._publish(self.lcs, "_LCS")
        self.euler_axis, self.euler_angle = axis_angle_from_axes(self.x_axis, self.y_axis, self.z_axis)
        _refresh_object_browser()

    def add_circle(self, radius):
        """Add a circle centred at the origin, in the local XY plane.

        Parameters
        ----------
        radius : float
            Radius in mm.

        Raises
        ------
        GeometryError
            If the radius is not positive.
        """
        radius = require_positive(radius, "radius of section '{}'".format(self.name))
        self.radius = radius
        self.bases["edge"] = self.geompy.MakeCircleR(radius)
        self.bases["face"] = self.geompy.MakeFaceWires([self.bases["edge"]], isPlanarWanted=True)
        self.bases["shell"] = self.geompy.MakeShell([self.bases["face"]])
        self.geom = self.bases["face"]
        self._transform_bases_to_lcs()
        for key, base in self.bases.items():
            self._publish(base, "_base_" + key)
        _refresh_object_browser()

    def rotate_x(self, angle):
        """Rotate the section about an axis parallel to global X through its origin, in degrees."""
        self._rotate((1.0, 0.0, 0.0), angle)

    def rotate_y(self, angle):
        """Rotate the section about an axis parallel to global Y through its origin, in degrees."""
        self._rotate((0.0, 1.0, 0.0), angle)

    def rotate_z(self, angle):
        """Rotate the section about an axis parallel to global Z through its origin, in degrees."""
        self._rotate((0.0, 0.0, 1.0), angle)

    def _rotate(self, direction, angle):
        """Rotate the LCS and the bases about a global direction through the origin."""
        axis = self.geompy.MakeVectorDXDYDZ(*direction)
        axis = self.geompy.TranslateDXDYDZ(axis, *self.origin)
        self.geompy.Rotate(self.lcs, axis, math.radians(angle))
        self._transform_bases_to_gcs()
        position = self.geompy.GetPosition(self.lcs)
        z_axis, x_axis = list(position[3:6]), list(position[6:9])
        y_axis = [z_axis[1] * x_axis[2] - z_axis[2] * x_axis[1],
                  z_axis[2] * x_axis[0] - z_axis[0] * x_axis[2],
                  z_axis[0] * x_axis[1] - z_axis[1] * x_axis[0]]
        self.x_axis, self.y_axis, self.z_axis = orthonormal_axes(x_axis, y_axis)
        self.euler_axis, self.euler_angle = axis_angle_from_axes(self.x_axis, self.y_axis, self.z_axis)
        self._transform_bases_to_lcs()

    def _transform_bases_to_lcs(self):
        """Move all bases from the global to the local coordinate system."""
        for base in self.bases.values():
            if self.euler_axis is not None:
                axis = self.geompy.MakeVectorDXDYDZ(*self.euler_axis)
                self.geompy.Rotate(base, axis, self.euler_angle)
            self.geompy.TranslateDXDYDZ(base, *self.origin)

    def _transform_bases_to_gcs(self):
        """Move all bases from the local to the global coordinate system."""
        for base in self.bases.values():
            self.geompy.TranslateDXDYDZ(base, *[-value for value in self.origin])
            if self.euler_axis is not None:
                axis = self.geompy.MakeVectorDXDYDZ(*self.euler_axis)
                self.geompy.Rotate(base, axis, -self.euler_angle)

    def _publish(self, geometry, suffix):
        """Add an entity to the study and to the section folder."""
        self.geompy.addToStudy(geometry, self.name + suffix)
        if self.folder:
            self.geompy.PutToFolder(geometry, self.folder)


class Shell:
    """Surface through a sequence of circular sections, closed by end caps.

    Two surface methods are available:

    * ``"thru_sections"`` (default) uses GEOM's ``MakeThruSections``, which builds a smooth
      NURBS surface through the sections. It was the most robust method in our tests.
    * ``"filling"`` uses GEOM's ``MakeFilling``, the method of earlier versions. With
      ``approximation=True``, GEOM samples each section and fits a C2 non-rational B-spline
      surface to the grid of points. This fit is sensitive to the number of sections and
      can fail far from them, which the volume check of
      :meth:`Domain.add_solid_from_shell` detects.

    Parameters
    ----------
    name : str
        Shell name.
    sections : sequence of Section
        At least two sections with circles, in axial order.
    folder : bool, optional
        If true, group the entities in a folder of the study.
    closed : bool, optional
        If true, sew the first and last section faces as end caps.
    method : {"thru_sections", "filling"}, optional
        Surface method.
    precision : float, optional
        3D precision of ``"thru_sections"``.
    min_degree, max_degree : int, optional
        Range of the surface degree of ``"filling"``.
    approximation : bool, optional
        Use GEOM's approximation algorithm in ``"filling"``. When true, GEOM ignores
        ``tol_2d`` and ``max_iterations``.
    tol_2d, tol_3d : float, optional
        Tolerances of ``"filling"``.
    max_iterations : int, optional
        Iterations of ``"filling"`` when ``approximation`` is false.
    sewing_precision : float, optional
        Sewing tolerance of the end caps.
    """

    def __init__(self, name, sections, folder=False, closed=True, method="thru_sections", precision=1.0e-5,
                 min_degree=10, max_degree=20, approximation=True, tol_2d=1.0e-5, tol_3d=1.0e-5,
                 max_iterations=100, sewing_precision=1.0e-4):
        self.name = name
        self.sections = list(sections)
        if len(self.sections) < 2:
            raise GeometryError("Shell '{}' needs at least two sections".format(name))
        if method not in ("thru_sections", "filling"):
            raise GeometryError("Unknown surface method '{}'".format(method))
        if min_degree > max_degree:
            raise GeometryError("min_degree must not exceed max_degree")
        for section in self.sections:
            if "edge" not in section.bases:
                raise GeometryError("Section '{}' of shell '{}' has no circle".format(section.name, name))
        centers = [section.origin for section in self.sections]
        normals = [section.z_axis for section in self.sections]
        radii = [section.radius for section in self.sections]
        check_sections_do_not_intersect(centers, normals, radii, "Shell '{}': section".format(name))
        self.expected_volume = expected_loft_volume(centers, normals, radii)
        self.study = salome.myStudy
        self.geompy = geomBuilder.New()
        self.folder = self.geompy.NewFolder("shell_" + name) if folder else None
        self.edges = [section.bases["edge"] for section in self.sections]
        self.locations = [section.location for section in self.sections]
        self.compound = self.geompy.MakeCompound(self.edges)
        if method == "thru_sections":
            self.face = self.geompy.MakeThruSections(self.edges, False, precision, False)
        else:
            self.face = self.geompy.MakeFilling(self.compound, min_degree, max_degree, tol_2d, tol_3d,
                                                max_iterations, GEOM.FOM_Default, approximation)
        #: Discs of the first and last sections, which close the ends of a closed shell.
        self.caps = [self.sections[0].bases["face"], self.sections[-1].bases["face"]]
        if closed:
            caps = [self.sections[0].bases["shell"], self.sections[-1].bases["shell"]]
            self.geom = self.geompy.MakeShell([self.geompy.MakeSewing([self.face] + caps, sewing_precision)])
        else:
            self.geom = self.geompy.MakeShell([self.face])
        self.geompy.addToStudy(self.geom, self.name)
        self.geompy.addToStudy(self.compound, self.name + "_sections")
        if self.folder:
            self.geompy.PutToFolder(self.geom, self.folder)
            self.geompy.PutToFolder(self.compound, self.folder)
        _refresh_object_browser()


class RingShell:
    """An open surface lofted through rings of points, with planar caps at its ends.

    Attributes
    ----------
    face : GEOM object
        The lofted surface.
    caps : list of GEOM object
        Planar faces of the first and last rings.
    """

    def __init__(self, name, face, caps):
        self.name = name
        self.face = face
        self.geom = face
        self.caps = caps
        self.sections = []


class Solid:
    """A solid published in the SALOME study.

    Parameters
    ----------
    name : str
        Solid name.
    solid : GEOM object
        The solid geometry.
    folder : bool, optional
        If true, group the entity in a folder of the study.
    lateral, caps : list of GEOM object, optional
        Faces of the lateral surface and planar end caps, when the solid was built from them.
    """

    def __init__(self, name, solid, folder=False, lateral=None, caps=None):
        self.name = name
        self.geom = solid
        self.lateral = list(lateral) if lateral else None
        self.caps = list(caps) if caps else None
        self.study = salome.myStudy
        self.geompy = geomBuilder.New()
        self.folder = self.geompy.NewFolder("solid_" + name) if folder else None
        self.geompy.addToStudy(self.geom, self.name)
        if self.folder:
            self.geompy.PutToFolder(self.geom, self.folder)
        _refresh_object_browser()
