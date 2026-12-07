"""Input validation and runtime checks of geometric limits.

All functions are pure and independent of SALOME. Violations that make a geometry
impossible raise :class:`GeometryError`. Conditions close to a known limit emit
:class:`GeometryWarning`.
"""

import math
import warnings

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

#: Curvature-radius product above which a warning is emitted.
CURVATURE_WARNING_RATIO = 0.8


class GeometryError(ValueError):
    """The requested geometry is invalid or cannot be built."""


class GeometryWarning(UserWarning):
    """The requested geometry is valid but close to a known limit."""


def as_finite_array(values, name, shape=None):
    """Return ``values`` as a float array after checking that it is finite.

    Parameters
    ----------
    values : array_like
        Input values.
    name : str
        Name used in error messages.
    shape : tuple of (int or None), optional
        Required shape. ``None`` entries match any length.

    Returns
    -------
    numpy.ndarray
        Array of floats.

    Raises
    ------
    GeometryError
        If the values are not numeric, not finite, or have the wrong shape.
    """
    try:
        array = np.asarray(values, dtype=float)
    except (TypeError, ValueError) as error:
        raise GeometryError("{} must contain only numbers: {}".format(name, error))
    if shape is not None:
        matches = array.ndim == len(shape) and all(
            expected is None or size == expected for size, expected in zip(array.shape, shape))
        if not matches:
            raise GeometryError("{} must have shape {}, got {}".format(name, shape, array.shape))
    if not np.all(np.isfinite(array)):
        raise GeometryError("{} contains NaN or infinite values".format(name))
    return array


def as_vector3(values, name):
    """Return a finite three-component vector as a list of floats."""
    return [float(value) for value in as_finite_array(values, name, shape=(3,))]


def as_direction(values, name):
    """Return a unit vector, raising :class:`GeometryError` for a null vector."""
    vector = np.array(as_vector3(values, name))
    norm = float(np.linalg.norm(vector))
    if norm < 1.0e-12:
        raise GeometryError("{} must be a non-zero vector".format(name))
    return (vector / norm).tolist()


def require_positive(value, name):
    """Return ``value`` as a float after checking that it is finite and positive."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise GeometryError("{} must be a positive number, got {}".format(name, value))
    if not math.isfinite(number) or number <= 0.0:
        raise GeometryError("{} must be a positive number, got {}".format(name, value))
    return number


def require_non_negative(value, name):
    """Return ``value`` as a float after checking that it is finite and not negative."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise GeometryError("{} must be zero or positive, got {}".format(name, value))
    if not math.isfinite(number) or number < 0.0:
        raise GeometryError("{} must be zero or positive, got {}".format(name, value))
    return number


def check_nested_radii(inner, outer, inner_name="lumen", outer_name="wall", warn_thickness=0.1):
    """Check that the outer boundary encloses the inner one at every station.

    Parameters
    ----------
    inner, outer : array_like
        Radii in millimetres at the same stations.
    inner_name, outer_name : str
        Names used in messages.
    warn_thickness : float, optional
        Thickness in millimetres below which a warning is emitted.

    Returns
    -------
    float
        The minimum thickness ``outer - inner``.

    Raises
    ------
    GeometryError
        If a radius is not positive or the boundaries touch or cross.
    """
    inner = as_finite_array(inner, inner_name, shape=(None,))
    outer = as_finite_array(outer, outer_name, shape=(inner.size,))
    if np.any(inner <= 0.0):
        raise GeometryError("{} radius must be positive at every station".format(inner_name))
    thickness = outer - inner
    minimum = float(thickness.min())
    if minimum <= 0.0:
        station = int(thickness.argmin())
        raise GeometryError(
            "{} radius must exceed {} radius; station {} has thickness {:.3f} mm".format(
                outer_name, inner_name, station, minimum))
    if minimum < warn_thickness:
        warnings.warn(
            "Minimum thickness between {} and {} is {:.3f} mm; Boolean operations and meshing "
            "may fail".format(inner_name, outer_name, minimum), GeometryWarning, stacklevel=2)
    return minimum


def check_tube_curvature(curvature, radii, name="section"):
    """Check that sections normal to the centerline do not fold onto each other.

    A tube of radius ``r`` around a curve of curvature ``kappa`` is free of local
    self-intersection only if ``kappa * r < 1``. Tight bends, as in the aortic arch,
    violate this bound for large radii.

    Parameters
    ----------
    curvature, radii : array_like
        Curvature in 1/mm and radius in mm at the same stations.
    name : str, optional
        Name used in messages.

    Returns
    -------
    float
        The maximum of ``kappa * r``.

    Raises
    ------
    GeometryError
        If ``kappa * r >= 1`` at any station.
    """
    curvature = as_finite_array(curvature, "curvature", shape=(None,))
    radii = as_finite_array(radii, "radii", shape=(curvature.size,))
    ratio = curvature * radii
    maximum = float(ratio.max())
    if maximum >= 1.0:
        station = int(ratio.argmax())
        raise GeometryError(
            "Centerline too curved for {} radius at station {}: curvature x radius = {:.2f} "
            "(must stay below 1). Increase the centerline smoothing or use fewer, more widely "
            "spaced stations only after checking the geometry.".format(name, station, maximum))
    if maximum > CURVATURE_WARNING_RATIO:
        warnings.warn(
            "Curvature x radius reaches {:.2f} for {}; the limit is 1 and the surface may "
            "degrade near it".format(maximum, name), GeometryWarning, stacklevel=2)
    return maximum


def find_intersecting_sections(centers, normals, radii):
    """Return index pairs of circular sections whose discs intersect.

    Parameters
    ----------
    centers, normals : array_like, shape (n, 3)
        Disc centres and unit normals.
    radii : array_like, shape (n,)
        Disc radii.

    Returns
    -------
    list of tuple of int
        Pairs ``(i, j)`` with ``i < j``.
    """
    centers = as_finite_array(centers, "centers", shape=(None, 3))
    normals = as_finite_array(normals, "normals", shape=(centers.shape[0], 3))
    radii = as_finite_array(radii, "radii", shape=(centers.shape[0],))
    pairs = []
    for i in range(centers.shape[0] - 1):
        for j in range(i + 1, centers.shape[0]):
            if _discs_intersect(centers[i], normals[i], radii[i], centers[j], normals[j], radii[j]):
                pairs.append((i, j))
    return pairs


def _discs_intersect(center_a, normal_a, radius_a, center_b, normal_b, radius_b):
    """Return whether two discs in space intersect."""
    direction = np.cross(normal_a, normal_b)
    norm = np.linalg.norm(direction)
    if norm < 1.0e-12:
        coplanar = abs(np.dot(center_b - center_a, normal_a)) < 1.0e-9
        return bool(coplanar and np.linalg.norm(center_b - center_a) < radius_a + radius_b)
    direction = direction / norm
    # Point on the line where both planes meet.
    offsets = np.array([np.dot(normal_a, center_a), np.dot(normal_b, center_b), 0.0])
    point = np.linalg.solve(np.vstack([normal_a, normal_b, direction]), offsets)
    chords = []
    for center, radius in ((center_a, radius_a), (center_b, radius_b)):
        along = np.dot(center - point, direction)
        distance = np.linalg.norm(center - point - along * direction)
        if distance >= radius:
            return False
        chords.append((along, math.sqrt(radius ** 2 - distance ** 2)))
    return bool(abs(chords[0][0] - chords[1][0]) < chords[0][1] + chords[1][1])


def check_cut_volume(result, first, second, name, n_solids=1, tolerance=0.01):
    """Check a Boolean difference, in which a layer encloses the removed solid.

    Parameters
    ----------
    result, first, second : float
        Volumes of ``first - second``, of ``first`` and of ``second``, in cubic millimetres.
    name : str
        Name of the resulting solid.
    n_solids : int, optional
        Number of solids in the result.
    tolerance : float, optional
        Admissible difference between ``result`` and ``first - second``, relative to
        ``first - second``.

    Raises
    ------
    GeometryError
        If the cut leaves no material, if it leaves several solids, or if it does not remove
        the whole second solid. The last two happen when the boundaries cross, for example
        between sections, and the exported layer would then still contain part of the lumen.
    """
    if result <= 1.0e-6 * first:
        raise GeometryError("The cut '{}' leaves no material: the removed solid encloses the other one".format(name))
    if n_solids != 1:
        raise GeometryError("The cut '{}' gives {} separate solids instead of one: the boundaries cross or touch "
                            "between sections".format(name, n_solids))
    if abs(result - (first - second)) > tolerance * (first - second):
        raise GeometryError("The cut '{}' removed {:.0f} mm3 instead of {:.0f} mm3: the inner solid is not fully "
                            "inside the outer one, so their surfaces cross between sections".format(
                                name, first - result, second))


def check_surface_gap(gap, inner, outer, minimum=1.0e-3):
    """Raise :class:`GeometryError` if two nested surfaces touch or cross.

    Parameters
    ----------
    gap : float
        Smallest distance between the surfaces in mm.
    inner, outer : str
        Names used in the message.
    minimum : float, optional
        Smallest admissible gap in mm.
    """
    if gap < minimum:
        raise GeometryError("The surfaces of '{}' and '{}' touch or cross (smallest gap {:.4f} mm), although "
                            "the sections may be nested: the interpolated surfaces differ between sections. "
                            "Add sections or keep the thickness constant.".format(inner, outer, gap))


def check_offset_solid(volume, source_volume, lateral_area, distance, thickness_range, name, tolerance=1.0e-3):
    """Check a solid bounded by a normal offset of the lateral surface of another solid.

    Parameters
    ----------
    volume, source_volume : float
        Volumes of the offset solid and of the original one, in cubic millimetres.
    lateral_area : float
        Area of the original lateral surface in square millimetres.
    distance : float
        Offset distance in mm.
    thickness_range : tuple of float
        Smallest and largest distance from points of the offset surface to the original one, in mm.
    name : str
        Name used in messages.
    tolerance : float, optional
        Admissible relative difference between ``gap`` and ``distance``.

    Raises
    ------
    GeometryError
        If the surfaces are not ``distance`` apart everywhere, or the added volume is far from
        ``lateral_area * distance``, which means that the offset folded or failed.
    """
    low, high = thickness_range
    if abs(low - distance) > tolerance * distance or abs(high - distance) > tolerance * distance:
        raise GeometryError("The offset '{}' is {:.4f} to {:.4f} mm from its source instead of {:.4f} mm".format(
            name, low, high, distance))
    added = volume - source_volume
    if not 0.5 * lateral_area * distance < added < 2.0 * lateral_area * distance:
        raise GeometryError("The offset '{}' added {:.0f} mm3, far from area x distance = {:.0f} mm3; the offset "
                            "surface folds or failed".format(name, added, lateral_area * distance))


def check_offset_thickness(measured, distance, name, tolerance=0.01):
    """Check the distance of an offset surface from its source, measured at sample points.

    Parameters
    ----------
    measured : array_like
        Distances in mm from points of the offset surface to the source surface.
    distance : float
        Nominal offset distance in mm.
    name : str
        Name used in messages.
    tolerance : float, optional
        Admissible relative error.

    Raises
    ------
    GeometryError
        If any distance departs from ``distance`` by more than ``tolerance`` of it.
    """
    measured = np.asarray(measured, dtype=float)
    error = np.abs(measured - distance).max() / distance
    if error > tolerance:
        raise GeometryError("The offset '{}' is {:.4f} to {:.4f} mm from its source instead of {:.4f} mm".format(
            name, measured.min(), measured.max(), distance))


def station_deviation(points, centers, normals, radii):
    """Return the radial deviation of surface points from the radii interpolated between sections.

    Each point is located between two consecutive section planes. The reference centre,
    normal and radius are interpolated there with monotone cubic (PCHIP) interpolants of the
    section values, which do not overshoot, and the deviation is the distance of the point
    from the reference axis minus the reference radius.

    Parameters
    ----------
    points : array_like, shape (m, 3)
        Points on the lofted surface.
    centers, normals : array_like, shape (n, 3)
        Section centres and unit normals, in order.
    radii : array_like, shape (n,)
        Section radii.

    Returns
    -------
    tuple of numpy.ndarray
        Deviation in mm and reference radius at each point. Points outside the first and the
        last planes get NaN.
    """
    points = as_finite_array(points, "points", shape=(None, 3))
    centers = as_finite_array(centers, "centers", shape=(None, 3))
    normals = as_finite_array(normals, "normals", shape=(centers.shape[0], 3))
    radii = as_finite_array(radii, "radii", shape=(centers.shape[0],))
    steps = np.sum((centers[1:] - centers[:-1]) * (normals[1:] + normals[:-1]), axis=1)
    orientation = -1.0 if np.all(steps < 0.0) else 1.0
    signed = orientation * (np.einsum("pk,nk->pn", points, normals) - np.sum(centers * normals, axis=1)[None, :])
    index = np.arange(centers.shape[0], dtype=float)
    center_of = PchipInterpolator(index, centers)
    normal_of = PchipInterpolator(index, normals)
    radius_of = PchipInterpolator(index, radii)
    parameter = np.full(points.shape[0], np.nan)
    for k in range(centers.shape[0] - 1):
        between = np.isnan(parameter) & (signed[:, k] >= 0.0) & (signed[:, k + 1] <= 0.0)
        span = signed[between, k] - signed[between, k + 1]
        parameter[between] = k + np.where(span > 0.0, signed[between, k] / np.where(span > 0.0, span, 1.0), 0.0)
    valid = ~np.isnan(parameter)
    deviation = np.full(points.shape[0], np.nan)
    reference = np.full(points.shape[0], np.nan)
    center = center_of(parameter[valid])
    normal = normal_of(parameter[valid])
    normal = normal / np.linalg.norm(normal, axis=1, keepdims=True)
    relative = points[valid] - center
    radial = relative - np.sum(relative * normal, axis=1, keepdims=True) * normal
    reference[valid] = radius_of(parameter[valid])
    deviation[valid] = np.linalg.norm(radial, axis=1) - reference[valid]
    return deviation, reference


def check_surface_deviation(deviation, reference, name, warn_tolerance, error_ratio=0.25, what="its sections",
                            warn_ratio=0.0):
    """Check how far a built surface departs from its intended shape.

    Parameters
    ----------
    deviation, reference : array_like
        Radial deviation and intended radius in mm at sample points (NaN entries are ignored).
    name : str
        Name used in messages.
    warn_tolerance : float
        Deviation in mm above which a warning is emitted.
    error_ratio : float, optional
        Deviation, relative to the intended radius, above which the surface is rejected.
    what : str, optional
        Description of the intended shape, used in messages.
    warn_ratio : float, optional
        Deviation relative to the intended radius that is admitted without a warning when it
        exceeds ``warn_tolerance``.

    Returns
    -------
    float
        The largest absolute deviation in mm.

    Raises
    ------
    GeometryError
        If the surface leaves the intended radius by more than ``error_ratio`` of it.
    """
    deviation = np.asarray(deviation, dtype=float)
    reference = np.asarray(reference, dtype=float)
    valid = ~np.isnan(deviation)
    if not np.any(valid):
        return 0.0
    magnitude = np.abs(deviation[valid])
    largest = float(magnitude.max())
    relative = magnitude / reference[valid]
    if relative.max() > error_ratio:
        worst = int(relative.argmax())
        raise GeometryError("The surface of '{}' departs from {} by {:.2f} mm where the intended radius is {:.2f} mm. "
                            "The sections are too sparse or too uneven for a smooth surface; add sections.".format(
                                name, what, magnitude[worst], reference[valid][worst]))
    if np.any(magnitude > np.maximum(warn_tolerance, warn_ratio * reference[valid])):
        warnings.warn("The surface of '{}' departs from {} by up to {:.3f} mm (tolerance {:.3f} mm or {:.0%} of the "
                      "radius); reduce the section spacing".format(name, what, largest, warn_tolerance, warn_ratio),
                      GeometryWarning, stacklevel=2)
    return largest


def check_sections_do_not_intersect(centers, normals, radii, name="section"):
    """Raise :class:`GeometryError` if any two section discs intersect."""
    pairs = find_intersecting_sections(centers, normals, radii)
    if pairs:
        raise GeometryError(
            "{} discs intersect at {} station pair(s), first at {}. The lofted surface would "
            "self-intersect; reduce the curvature or the radius.".format(name, len(pairs), pairs[0]))


def check_strictly_increasing(values, name):
    """Raise :class:`GeometryError` unless ``values`` strictly increase."""
    values = as_finite_array(values, name, shape=(None,))
    if np.any(np.diff(values) <= 0.0):
        raise GeometryError("{} must be strictly increasing".format(name))


def expected_loft_volume(centers, normals, radii):
    """Return the volume enclosed by a smooth loft through circular sections.

    The axial coordinate advances by the projection of each step between centres on the
    mean normal of the two sections, and the radius is interpolated with a cubic spline.
    For sections normal to a curve this is the theorem of Pappus and Guldinus. Sections may
    run with or against their normals, but all in the same sense.

    Parameters
    ----------
    centers, normals : array_like, shape (n, 3)
        Section centres and unit normals.
    radii : array_like, shape (n,)
        Section radii.

    Returns
    -------
    float
        Volume in cubic millimetres.
    """
    centers = as_finite_array(centers, "centers", shape=(None, 3))
    normals = as_finite_array(normals, "normals", shape=(centers.shape[0], 3))
    radii = as_finite_array(radii, "radii", shape=(centers.shape[0],))
    mean_normals = normals[1:] + normals[:-1]
    mean_normals = mean_normals / np.linalg.norm(mean_normals, axis=1, keepdims=True)
    steps = np.sum((centers[1:] - centers[:-1]) * mean_normals, axis=1)
    if np.all(steps < 0.0):
        steps = -steps
    if np.any(steps <= 0.0):
        raise GeometryError("Sections must advance monotonically along their normals; check their order")
    axial = np.r_[0.0, np.cumsum(steps)]
    fine = np.linspace(0.0, axial[-1], 40 * axial.size)
    areas = np.pi * CubicSpline(axial, radii)(fine) ** 2
    return float(np.sum(0.5 * (areas[1:] + areas[:-1]) * np.diff(fine)))


def check_loft_volume(actual, expected, name, warn_ratio=0.01, error_ratio=0.05):
    """Compare the volume of a built solid with the volume implied by its sections.

    The surface fit can fail silently for some section layouts, which produces a surface
    far from the requested sections. Such a failure changes the enclosed volume.

    Parameters
    ----------
    actual, expected : float
        Volumes in cubic millimetres.
    name : str
        Solid name.
    warn_ratio, error_ratio : float, optional
        Relative differences that trigger a warning and an error.

    Returns
    -------
    float
        Relative difference.

    Raises
    ------
    GeometryError
        If the difference exceeds ``error_ratio``.
    """
    difference = abs(actual - expected) / expected
    if difference > error_ratio:
        raise GeometryError(
            "The surface fit of '{}' failed: its volume is {:.0f} mm3 and its sections imply {:.0f} mm3. "
            "Change the number of sections.".format(name, actual, expected))
    if difference > warn_ratio:
        warnings.warn("The volume of '{}' differs by {:.1%} from the value implied by its sections; "
                      "inspect the surface".format(name, difference), GeometryWarning, stacklevel=2)
    return difference
