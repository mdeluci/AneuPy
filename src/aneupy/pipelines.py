"""Reusable building blocks and ready-made model pipelines.

A pipeline is a sequence of plain function calls on a :class:`aneupy.geometry.Domain`:
describe each boundary as a list of :class:`Station`, loft it into a solid with
:func:`add_lofted_solid`, and combine solids with Boolean cuts. The ready-made builders
below follow that pattern and can be copied or replaced. See
``examples/custom_pipeline.py``.

The functions accept any object with the ``Domain`` interface and do not import SALOME.
"""

import collections
import json
import os

import numpy as np

from .centerline import Centerline
from .idealized import IdealizedParameters
from .validation import (
    GeometryError,
    as_finite_array,
    check_nested_radii,
    check_offset_thickness,
    check_sections_do_not_intersect,
    check_strictly_increasing,
    check_surface_deviation,
    check_surface_gap,
    check_tube_curvature,
)

#: Largest axial distance in mm between the rings of a lofted offset surface in the sac.
RING_SPACING = 1.0

#: Names of the wall layers of idealized models, from the inside outwards.
WALL_LAYERS = ("intima_solid", "media_solid", "adventitia_solid")

#: One circular cross-section: centre, radius and local axes (the normal is X x Y).
Station = collections.namedtuple("Station", "center radius x_axis y_axis")

#: Formats written by default by :func:`export_solids`.
DEFAULT_FORMATS = ("step", "brep", "stl", "iges")

ImageDerivedStations = collections.namedtuple(
    "ImageDerivedStations", "arc_length centers normals x_axes y_axes wall_radius lumen_radius curvature "
                            "diagnostics")


def stations_from_arrays(centers, radii, x_axes=None, y_axes=None):
    """Return a list of :class:`Station` from arrays.

    Parameters
    ----------
    centers : array_like, shape (n, 3)
        Section centres in mm.
    radii : array_like, shape (n,)
        Section radii in mm.
    x_axes, y_axes : array_like, shape (n, 3), optional
        Local axes in global coordinates. By default they are the global X and Y axes.
    """
    centers = as_finite_array(centers, "centers", shape=(None, 3))
    radii = as_finite_array(radii, "radii", shape=(centers.shape[0],))
    if np.any(radii <= 0.0):
        raise GeometryError("Section radii must be positive")
    count = centers.shape[0]
    x_axes = np.tile([1.0, 0.0, 0.0], (count, 1)) if x_axes is None else np.asarray(x_axes, dtype=float)
    y_axes = np.tile([0.0, 1.0, 0.0], (count, 1)) if y_axes is None else np.asarray(y_axes, dtype=float)
    return [Station(centers[i].tolist(), float(radii[i]), x_axes[i].tolist(), y_axes[i].tolist())
            for i in range(count)]


def _record(domain, name, key, value):
    """Store a diagnostic value of a solid on the domain, if it keeps diagnostics."""
    diagnostics = getattr(domain, "diagnostics", None)
    if diagnostics is not None:
        diagnostics.setdefault(name, {})[key] = value


def add_lofted_solid(domain, name, stations, **shell_options):
    """Add sections, a closed shell and a solid through the given stations.

    The lofted surface is compared with the stations when the shell is built (see
    :meth:`aneupy.geometry.Domain.add_shell`).

    Parameters
    ----------
    domain : aneupy.geometry.Domain
        Target domain.
    name : str
        Solid name. Shell and sections use it as a prefix.
    stations : sequence of Station
        Cross-sections in axial order.
    **shell_options
        Options of :meth:`aneupy.geometry.Domain.add_shell` and :class:`aneupy.geometry.Shell`,
        for example ``surface_tolerance``.

    Returns
    -------
    str
        The solid name.
    """
    section_names = []
    for index, station in enumerate(stations):
        section_name = "{}_section_{}".format(name, index)
        domain.add_section(name=section_name, origin=station.center, x_axis=station.x_axis, y_axis=station.y_axis)
        domain.sections[section_name].add_circle(radius=station.radius)
        section_names.append(section_name)
    shell_name = "{}_shell".format(name)
    domain.add_shell(name=shell_name, sections=section_names, **shell_options)
    domain.add_solid_from_shell(name=name, shell=shell_name)
    return name


def add_layered_solids(domain, inner_name, inner_stations, layers, **shell_options):
    """Build an inner solid and the layers around it, each lofted through its own stations.

    Each layer is the cut of its outer solid and the previous boundary. Before each cut, the
    local thickness between the two surfaces is measured, and the cut is rejected if the
    surfaces cross anywhere, also between stations (see
    :meth:`aneupy.geometry.Domain.add_solid_from_cut`). The
    thickness of these layers is prescribed in the section planes; use
    :func:`add_offset_layers` for layers of uniform normal thickness.

    Parameters
    ----------
    domain : aneupy.geometry.Domain
        Target domain.
    inner_name : str
        Name of the solid inside the first layer, for example the fluid domain.
    inner_stations : sequence of Station
        Cross-sections of the inner solid.
    layers : sequence of tuple
        ``(layer_name, outer_stations)`` from the inside outwards. Each layer is the solid
        between its outer stations and the previous boundary.
    **shell_options
        Options of :func:`add_lofted_solid` and of :class:`aneupy.geometry.Shell`.

    Returns
    -------
    list of str
        Names of the inner solid and of every layer, from the inside outwards.
    """
    add_lofted_solid(domain, inner_name, inner_stations, **shell_options)
    names = [inner_name]
    previous = inner_name
    for layer_name, outer_stations in layers:
        boundary = "{}_outer".format(layer_name)
        add_lofted_solid(domain, boundary, outer_stations, **shell_options)
        _check_gap(domain, previous, boundary)
        domain.add_solid_from_cut(name=layer_name, solids=[boundary, previous])
        names.append(layer_name)
        previous = boundary
    return names


def _check_gap(domain, inner, outer):
    """Check that two nested lateral surfaces keep apart, and record the local thickness between them."""
    low, high = domain.surface_gap(inner, outer)
    check_surface_gap(low, inner, outer)
    _record(domain, outer, "thickness_from_{}_mm".format(inner), [low, high])


def add_offset_layers(domain, inner_name, layers, rings=None, distance_to_inner=None, tolerance=0.01):
    """Add layers of uniform normal thickness around a solid.

    Each layer boundary is the normal offset of the lateral surface of ``inner_name`` by the
    accumulated thickness, so the thickness of every layer, measured along the surface
    normal, equals its nominal value everywhere, including where the surface is inclined or
    asymmetric. Each layer shares its inner surface with the previous boundary, so adjacent
    layers meet without gap or overlap.

    Two constructions are available. With ``rings``, the offset surface is lofted through
    rings of exactly offset points (a B-spline surface, as the other surfaces of the model).
    Without it, GEOM's ``MakeOffset`` builds an offset surface; the ends of ``inner_name``
    must then be perpendicular to its surface.

    Parameters
    ----------
    domain : aneupy.geometry.Domain
        Target domain.
    inner_name : str
        Solid around which the layers are built.
    layers : sequence of tuple
        ``(layer_name, thickness)`` from the inside outwards, with thickness in mm.
    rings : callable, optional
        ``rings(distance)`` returns the offset rings at ``distance``: one array of shape
        ``(n, m, 3)``, or a list of such arrays for a surface lofted in pieces that share their
        end rings.
    distance_to_inner : callable, optional
        ``distance_to_inner(points)`` returns the exact distance of points to the inner surface.
        With ``rings``, it is used to check the thickness of each boundary.
    tolerance : float, optional
        Admissible relative error of the measured thickness.

    Returns
    -------
    list of str
        Names of the layers.
    """
    names = []
    previous = inner_name
    accumulated = 0.0
    for layer_name, thickness in layers:
        accumulated += float(thickness)
        boundary = "{}_outer".format(layer_name)
        if rings is None:
            domain.add_solid_from_offset(boundary, inner_name, accumulated)
        else:
            groups = rings(accumulated)
            groups = [groups] if isinstance(groups, np.ndarray) else list(groups)
            shells = []
            for number, group in enumerate(groups):
                shells.append("{}_shell_{}".format(boundary, number))
                domain.add_shell_through_rings(shells[-1], group, caps=(number == 0, number == len(groups) - 1))
            domain.add_solid_from_faces(boundary, shells, "own")
            if distance_to_inner is not None:
                measured = distance_to_inner(np.asarray(domain.sample_surface(boundary, 96, 12), dtype=float))
                check_offset_thickness(measured, accumulated, boundary, tolerance)
                _record(domain, boundary, "offset_distance_range_mm", [float(measured.min()), float(measured.max())])
        domain.add_solid_between(layer_name, boundary, previous)
        _record(domain, layer_name, "normal_thickness_mm", float(thickness))
        names.append(layer_name)
        previous = boundary
    return names


def _check_against_law(domain, name, center_function, radius_function, tolerance):
    """Compare a lofted idealized surface with its prescribed law and record the deviation."""
    points = np.asarray(domain.sample_surface(name), dtype=float)
    axial = points[:, 2]
    centers = center_function(axial)
    radial = np.hypot(points[:, 0] - centers[:, 0], points[:, 1] - centers[:, 1])
    reference = radius_function(axial)
    largest = check_surface_deviation(radial - reference, reference, name, tolerance,
                                      what="the prescribed law of the sac")
    _record(domain, name, "max_deviation_from_law_mm", largest)
    return largest


def _add_open_loft(domain, name, stations, **shell_options):
    """Add the sections and an open shell (lateral surface only) through stations."""
    section_names = []
    for index, station in enumerate(stations):
        section_name = "{}_section_{}".format(name, index)
        domain.add_section(name=section_name, origin=station.center, x_axis=station.x_axis, y_axis=station.y_axis)
        domain.sections[section_name].add_circle(radius=station.radius)
        section_names.append(section_name)
    domain.add_shell(name=name, sections=section_names, closed=False, **shell_options)
    return section_names


def build_idealized_model(domain, parameters, surface_tolerance=0.02, **shell_options):
    """Build the fluid domain, the thrombus and the wall layers of an idealized aneurysm.

    Every surface is lofted in pieces split at the ends of the sac and, with a thrombus, at the
    ends of the thrombus. The necks are then exact cylinders, and each piece of the sac is lofted
    through a moderate number of sections, which avoids the ripples that a single loft through
    many sections can develop. Adjacent pieces share their boundary circles. The fluid domain and
    the thrombus share the lumen surface, and the fluid domain and the vessel share the other
    pieces, so the solids meet without overlap. The lofted surfaces are compared with the
    prescribed law between sections.

    The intima, media and adventitia are normal offsets of the vessel surface, lofted through
    rings of exactly offset points (at most 1 mm apart), so each layer has its nominal thickness
    everywhere; the thickness is verified on the built surfaces against the analytic vessel
    surface.

    Parameters
    ----------
    domain : aneupy.geometry.Domain
        Target domain.
    parameters : IdealizedParameters
        Model parameters.
    surface_tolerance : float, optional
        Deviation from the prescribed law, in mm, above which a warning is emitted.
    **shell_options
        Options of :meth:`aneupy.geometry.Domain.add_shell`.

    Returns
    -------
    list of str
        ``aneurysm_fluid``, ``ilt_solid`` (only if there is a thrombus), ``intima_solid``,
        ``media_solid`` and ``adventitia_solid``.

    Raises
    ------
    GeometryError
        If the wall is thicker than the smallest concave radius of curvature of the vessel
        surface, where a normal offset would fold.
    """
    if not isinstance(parameters, IdealizedParameters):
        raise GeometryError("parameters must be an IdealizedParameters instance")
    positions = parameters.axial_positions()
    check_strictly_increasing(positions, "axial positions")
    concave = parameters.min_concave_radius()
    if parameters.total_wall_thickness >= 0.9 * concave:
        raise GeometryError("The wall ({:.2f} mm) is too thick for the smallest concave radius of curvature of the "
                            "vessel surface ({:.2f} mm): its normal offset would fold. Lengthen the sac or reduce "
                            "the dilation.".format(parameters.total_wall_thickness, concave))
    neck = 0.5 * (parameters.length - parameters.aneurysm_length)
    breaks = [0.0, neck, parameters.length - neck, parameters.length]
    thrombus = None
    if parameters.has_thrombus:
        thrombus = parameters.thrombus_extent()
        breaks[2:2] = list(thrombus)
    indices = [int(np.argmin(np.abs(positions - value))) for value in breaks]
    pieces = list(zip(indices[:-1], indices[1:]))
    wall = stations_from_arrays(parameters.centers(), parameters.wall_inner_radii())
    vessel_shells, fluid_shells = [], []
    first_section = last_section = None
    for number, (start, stop) in enumerate(pieces):
        name = "vessel_{}".format(number)
        sections = _add_open_loft(domain, name, wall[start:stop + 1], **shell_options)
        first_section = sections[0] if number == 0 else first_section
        last_section = sections[-1]
        vessel_shells.append(name)
        fluid_shells.append(name)
    caps = [first_section, last_section]
    names = ["aneurysm_fluid"]
    if thrombus is None:
        domain.add_solid_from_faces("aneurysm_fluid", vessel_shells, caps,
                                    expected_volume=sum(domain.shells[name].expected_volume for name in vessel_shells))
        vessel = "aneurysm_fluid"
    else:
        middle = 2
        start, stop = pieces[middle]
        lumen_centers = parameters.lumen_centers()
        centers = parameters.centers()
        eccentricity = np.hypot(*(lumen_centers[start + 1:stop, :2] - centers[start + 1:stop, :2]).T)
        check_nested_radii(parameters.lumen_radii()[start + 1:stop] + eccentricity,
                           parameters.wall_inner_radii()[start + 1:stop], "lumen", "vessel wall", warn_thickness=0.0)
        lumen = stations_from_arrays(lumen_centers, parameters.lumen_radii())
        _add_open_loft(domain, "lumen_thrombus", lumen[start:stop + 1], **shell_options)
        fluid_shells[middle] = "lumen_thrombus"
        total = sum(domain.shells[name].expected_volume for name in vessel_shells)
        thrombus_volume = domain.shells[vessel_shells[middle]].expected_volume - \
            domain.shells["lumen_thrombus"].expected_volume
        vessel = "vessel_surface"
        domain.add_solid_from_faces(vessel, vessel_shells, caps, expected_volume=total)
        domain.add_solid_from_faces("aneurysm_fluid", fluid_shells, caps, expected_volume=total - thrombus_volume)
        domain.add_solid_from_faces("ilt_solid", [vessel_shells[middle], "lumen_thrombus"],
                                    expected_volume=thrombus_volume)
        names.append("ilt_solid")
    _check_against_law(domain, vessel, parameters.wall_center_at, parameters.wall_radius_at, surface_tolerance)
    if thrombus is not None:
        _check_against_law(domain, "aneurysm_fluid", parameters.lumen_center_at, parameters.lumen_radius_at,
                           surface_tolerance)

    def rings(distance):
        """Offset rings of each piece: two for a cylindrical neck, at most 1 mm apart elsewhere."""
        result = []
        for start, stop in pieces:
            low, high = positions[start], positions[stop]
            if high <= neck + 1.0e-9 or low >= parameters.length - neck - 1.0e-9:
                axial = np.array([low, high])
            else:
                axial = np.linspace(low, high, max(int(np.ceil((high - low) / RING_SPACING)), 2) + 1)
            result.append(parameters.offset_rings(distance, axial))
        return result

    thicknesses = (parameters.wall_thickness_intima, parameters.wall_thickness_media,
                   parameters.wall_thickness_adventitia)
    inner = list(names)
    names.extend(add_offset_layers(domain, vessel, list(zip(WALL_LAYERS, thicknesses)), rings=rings,
                                   distance_to_inner=parameters.distance_to_vessel_surface))
    if hasattr(domain, "model"):
        # Read by aneupy.mesh: the wall is meshed in structured layers along the vessel surface normals.
        domain.model = {"type": "idealized", "parameters": parameters.to_dict(), "inner_solids": inner,
                         "wall_layers": [{"name": name, "thickness_mm": float(thickness)}
                                         for name, thickness in zip(WALL_LAYERS, thicknesses)]}
    return names


def prepare_image_derived_stations(centerline_points, wall_profile, lumen_profile, n_sections=None,
                                   centerline_cutoff=30.0, profile_cutoff=30.0, normal_mode="tangent",
                                   flip_profiles=False, abscissa="scaled"):
    """Compute and check the cross-sections of an image-derived parametric model.

    The steps are: smooth the centerline, map both area profiles onto its arc length,
    smooth them, sample all quantities at uniformly spaced stations, and check the limits.

    Parameters
    ----------
    centerline_points : array_like, shape (n, 3)
        Centerline points in mm.
    wall_profile, lumen_profile : aneupy.profiles.AreaProfile
        Area enclosed by the outer wall and by the lumen. Both are mapped with their
        common abscissa range.
    n_sections : int, optional
        Number of stations. By default, one every 5 mm of centerline, and at least 12.
    centerline_cutoff, profile_cutoff : float, optional
        Half-gain wavelengths of the smoothers in mm. Zero disables smoothing.
    normal_mode : {"tangent", "z"}, optional
        Section normals follow the centerline tangent or the global Z axis.
    flip_profiles : bool, optional
        If true, the first abscissa corresponds to the last centerline point.
    abscissa : {"scaled", "arc_length"}, optional
        Meaning of the first column of the area tables. ``"scaled"``: a position along the
        vessel in any unit; the common range of both tables is mapped linearly onto the
        whole centerline, and the scale factor (mm of arc length per unit) is reported in the
        diagnostics. ``"arc_length"``: the arc length in mm along the centerline from its
        first point (from its last point with ``flip_profiles``); positions are used as they
        are, and the tables must lie within the centerline.

    Returns
    -------
    ImageDerivedStations
        Arrays at the stations and a dictionary of diagnostics.

    Raises
    ------
    GeometryError
        If the input violates a limit of the method.
    """
    if normal_mode not in ("tangent", "z"):
        raise GeometryError("normal_mode must be 'tangent' or 'z', got '{}'".format(normal_mode))
    if abscissa not in ("scaled", "arc_length"):
        raise GeometryError("abscissa must be 'scaled' or 'arc_length', got '{}'".format(abscissa))
    centerline = Centerline(centerline_points, cutoff_length=centerline_cutoff)
    if n_sections is None:
        n_sections = max(12, int(round(centerline.length / 5.0)) + 1)
    if int(n_sections) < 4:
        raise GeometryError("At least four sections are needed")
    arc_length = centerline.stations(n_sections)
    first = min(wall_profile.abscissa_range[0], lumen_profile.abscissa_range[0])
    last = max(wall_profile.abscissa_range[1], lumen_profile.abscissa_range[1])
    if abscissa == "arc_length":
        if first < -1.0 or last > centerline.length + 1.0:
            raise GeometryError("With abscissa='arc_length' the area tables must lie within the centerline "
                                "(0 to {:.1f} mm); they span {:.1f} to {:.1f}".format(centerline.length, first, last))
        mapped = (0.0, centerline.length)
    else:
        mapped = (first, last)
    arguments = dict(length=centerline.length, cutoff_length=profile_cutoff, flip=flip_profiles,
                     abscissa_range=mapped)
    grid, wall_values = wall_profile.radius_on_arc_length(**arguments)
    _, lumen_values = lumen_profile.radius_on_arc_length(**arguments)
    wall_radius = np.interp(arc_length, grid, wall_values)
    lumen_radius = np.interp(arc_length, grid, lumen_values)
    thickness = check_nested_radii(lumen_radius, wall_radius, "lumen", "outer wall")
    centers = centerline.position(arc_length)
    curvature = centerline.curvature_at(arc_length)
    if normal_mode == "tangent":
        normals = centerline.tangent(arc_length)
        x_axes, y_axes = centerline.frames(arc_length)
        curvature_ratio = check_tube_curvature(centerline.curvature, np.interp(
            centerline.arc_length, grid, wall_values), "outer wall")
        check_sections_do_not_intersect(centers, normals, wall_radius, "Outer wall")
    else:
        steps = np.diff(centers[:, 2])
        if not (np.all(steps > 0.0) or np.all(steps < 0.0)):
            raise GeometryError("With normal_mode='z' the centerline must be monotonic in Z")
        normals = np.tile([0.0, 0.0, 1.0], (centers.shape[0], 1))
        x_axes = np.tile([1.0, 0.0, 0.0], (centers.shape[0], 1))
        y_axes = np.tile([0.0, 1.0, 0.0], (centers.shape[0], 1))
        curvature_ratio = None
    diagnostics = {
        "centerline_length_mm": centerline.length,
        "abscissa": abscissa,
        "profile_abscissa_range": [first, last],
        "profile_scale_factor_mm_per_unit": centerline.length / (mapped[1] - mapped[0]) if abscissa == "scaled"
        else 1.0,
        "centerline_deviation_mm": centerline.deviation_from_input,
        "n_sections": int(n_sections),
        "section_spacing_mm": centerline.length / (int(n_sections) - 1),
        "max_wall_diameter_mm": 2.0 * float(wall_values.max()),
        "min_wall_lumen_thickness_mm": thickness,
        "max_curvature_times_radius": curvature_ratio,
    }
    return ImageDerivedStations(arc_length, centers, normals, x_axes, y_axes, wall_radius, lumen_radius,
                                curvature, diagnostics)


def build_image_derived_model(domain, stations, **shell_options):
    """Build the lumen and the combined wall and thrombus solids.

    Parameters
    ----------
    domain : aneupy.geometry.Domain
        Target domain.
    stations : ImageDerivedStations
        Result of :func:`prepare_image_derived_stations`.
    **shell_options
        Options of :class:`aneupy.geometry.Shell`.

    Returns
    -------
    list of str
        ``lumen`` and ``wall_ilt``. Area profiles do not separate wall from thrombus, so
        ``wall_ilt`` holds both.
    """
    lumen = stations_from_arrays(stations.centers, stations.lumen_radius, stations.x_axes, stations.y_axes)
    wall = stations_from_arrays(stations.centers, stations.wall_radius, stations.x_axes, stations.y_axes)
    return add_layered_solids(domain, "lumen", lumen, [("wall_ilt", wall)], **shell_options)


def export_solids(domain, names, directory, formats=DEFAULT_FORMATS):
    """Export solids to a directory, one file per solid and format.

    Parameters
    ----------
    domain : aneupy.geometry.Domain
        Domain that holds the solids.
    names : sequence of str
        Solid names.
    directory : str
        Output directory, created if needed.
    formats : sequence of str, optional
        Any of ``step``, ``iges``, ``brep``, ``stl`` and ``vtk``.

    Returns
    -------
    list of str
        Paths of the written files.

    Notes
    -----
    The directory also receives ``solids.json``, which lists the solid names in order (the
    fluid domain first), the measured diagnostics of the domain and, for idealized models, the
    parameters and wall layers. :mod:`aneupy.mesh` reads it.
    """
    if not os.path.isdir(directory):
        os.makedirs(directory)
    manifest = {"solids": list(names), "formats": [str(item).lower() for item in formats],
                "units": "mm", "diagnostics": getattr(domain, "diagnostics", {}),
                "model": getattr(domain, "model", {"type": "general"})}
    with open(os.path.join(directory, "solids.json"), "w") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
    written = []
    for file_format in formats:
        exporter = getattr(domain, "export_{}".format(str(file_format).lower()), None)
        if exporter is None:
            raise GeometryError("Unsupported export format '{}'".format(file_format))
        for name in names:
            path = os.path.join(directory, "{}.{}".format(name, str(file_format).lower()))
            exporter(solid=name, file=path)
            written.append(path)
    return written
