import warnings

import numpy as np
import pytest

from aneupy import GeometryError, GeometryWarning
from aneupy import validation as v


def test_tube_curvature_limit():
    assert v.check_tube_curvature([0.01, 0.02], [10.0, 20.0]) == pytest.approx(0.4)
    with pytest.raises(GeometryError, match="too curved"):
        v.check_tube_curvature([0.1], [10.0])
    with pytest.warns(GeometryWarning):
        v.check_tube_curvature([0.09], [10.0])


def test_nested_radii():
    assert v.check_nested_radii([1.0, 2.0], [2.0, 2.5]) == pytest.approx(0.5)
    with pytest.raises(GeometryError, match="station 1"):
        v.check_nested_radii([1.0, 2.0], [2.0, 1.5])
    with pytest.raises(GeometryError, match="positive"):
        v.check_nested_radii([0.0, 2.0], [2.0, 2.5])
    with pytest.warns(GeometryWarning):
        v.check_nested_radii([1.0], [1.05])


def test_invalid_numbers_are_rejected():
    with pytest.raises(GeometryError):
        v.as_finite_array([1.0, np.nan], "x")
    with pytest.raises(GeometryError):
        v.as_finite_array(["a"], "x")
    with pytest.raises(GeometryError):
        v.as_vector3([1.0, 2.0], "x")
    with pytest.raises(GeometryError):
        v.as_direction([0.0, 0.0, 0.0], "x")
    with pytest.raises(GeometryError):
        v.require_positive(0.0, "x")
    with pytest.raises(GeometryError):
        v.require_non_negative(-1.0, "x")
    with pytest.raises(GeometryError):
        v.check_strictly_increasing([1.0, 1.0], "x")


def test_disc_intersection():
    centers = [[0.0, 0.0, 0.0], [0.0, 0.0, 10.0]]
    parallel = [[0.0, 0.0, 1.0], [0.0, 0.0, 1.0]]
    assert v.find_intersecting_sections(centers, parallel, [5.0, 5.0]) == []
    tilted = [[0.0, 0.0, 1.0], [np.sin(1.2), 0.0, np.cos(1.2)]]
    assert v.find_intersecting_sections(centers, tilted, [20.0, 20.0]) == [(0, 1)]
    assert v.find_intersecting_sections(centers, tilted, [1.0, 1.0]) == []
    with pytest.raises(GeometryError, match="intersect"):
        v.check_sections_do_not_intersect(centers, tilted, [20.0, 20.0])


def test_expected_volume_of_cylinder_and_cone():
    normals = np.tile([0.0, 0.0, 1.0], (11, 1))
    centers = np.column_stack([np.zeros(11), np.zeros(11), np.linspace(0.0, 10.0, 11)])
    assert v.expected_loft_volume(centers, normals, np.full(11, 2.0)) == pytest.approx(np.pi * 4.0 * 10.0)
    radii = np.linspace(1.0, 3.0, 11)
    assert v.expected_loft_volume(centers, normals, radii) == pytest.approx(np.pi * 10.0 / 3.0 * (1 + 3 + 9), rel=1e-4)


def test_expected_volume_requires_one_sense_of_advance():
    normals = np.tile([0.0, 0.0, 1.0], (5, 1))
    ascending = np.column_stack([np.zeros(5), np.zeros(5), np.arange(5.0)])
    forward = v.expected_loft_volume(ascending, normals, np.ones(5))
    assert v.expected_loft_volume(ascending[::-1], normals, np.ones(5)) == pytest.approx(forward)
    mixed = ascending[[0, 2, 1, 3, 4]]
    with pytest.raises(GeometryError, match="monotonically"):
        v.expected_loft_volume(mixed, normals, np.ones(5))


def test_cut_volume_check():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        v.check_cut_volume(50.0, 100.0, 50.0, "c")
    with pytest.raises(GeometryError, match="removed 20 mm3 instead of 50 mm3"):
        v.check_cut_volume(80.0, 100.0, 50.0, "c")
    with pytest.raises(GeometryError, match="no material"):
        v.check_cut_volume(0.0, 100.0, 150.0, "c")
    with pytest.raises(GeometryError, match="2 separate solids"):
        v.check_cut_volume(50.0, 100.0, 50.0, "c", n_solids=2)


def test_surface_gap_check():
    v.check_surface_gap(0.4, "a", "b")
    with pytest.raises(GeometryError, match="touch or cross"):
        v.check_surface_gap(0.0, "a", "b")


def test_offset_solid_check():
    area, distance = 2.0 * np.pi * 5.0 * 100.0, 0.5
    exact = np.pi * 100.0 * (5.5 ** 2 - 25.0)
    v.check_offset_solid(np.pi * 2500.0 + exact, np.pi * 2500.0, area, distance, (0.5, 0.5), "o")
    with pytest.raises(GeometryError, match="instead of"):
        v.check_offset_solid(np.pi * 2500.0 + exact, np.pi * 2500.0, area, distance, (0.4, 0.5), "o")
    with pytest.raises(GeometryError, match="folds"):
        v.check_offset_solid(np.pi * 2500.0 + 0.1 * exact, np.pi * 2500.0, area, distance, (0.5, 0.5), "o")


def test_station_deviation_of_exact_and_dented_cone():
    z = np.linspace(0.0, 40.0, 5)
    centers = np.column_stack([np.zeros(5), np.zeros(5), z])
    normals = np.tile([0.0, 0.0, 1.0], (5, 1))
    radii = 5.0 + 0.1 * z
    fine = np.linspace(0.0, 40.0, 81)
    angle = np.linspace(0.0, 2.0 * np.pi, 9)[:-1]
    zz, aa = np.meshgrid(fine, angle)
    radius = 5.0 + 0.1 * zz
    points = np.column_stack([(radius * np.cos(aa)).ravel(), (radius * np.sin(aa)).ravel(), zz.ravel()])
    deviation, reference = v.station_deviation(points, centers, normals, radii)
    assert np.nanmax(np.abs(deviation)) < 1e-9
    assert v.check_surface_deviation(deviation, reference, "cone", 0.05) < 1e-9
    dented = points.copy()
    middle = np.abs(dented[:, 2] - 15.0) < 2.0
    dented[middle, :2] *= 0.2
    deviation, reference = v.station_deviation(dented, centers, normals, radii)
    with pytest.raises(GeometryError, match="too sparse"):
        v.check_surface_deviation(deviation, reference, "cone", 0.05)
    reversed_deviation, _ = v.station_deviation(points, centers[::-1], -normals, radii[::-1])
    assert np.nanmax(np.abs(reversed_deviation)) < 1e-9


def test_surface_deviation_warning():
    with pytest.warns(GeometryWarning, match="departs"):
        v.check_surface_deviation([0.1, -0.02], [10.0, 10.0], "s", 0.05)


def test_none_is_rejected():
    with pytest.raises(GeometryError):
        v.require_positive(None, "x")
    with pytest.raises(GeometryError):
        v.require_non_negative(None, "x")


def test_loft_volume_check():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert v.check_loft_volume(100.5, 100.0, "s") == pytest.approx(0.005)
    with pytest.warns(GeometryWarning):
        v.check_loft_volume(103.0, 100.0, "s")
    with pytest.raises(GeometryError, match="surface fit"):
        v.check_loft_volume(150.0, 100.0, "s")
