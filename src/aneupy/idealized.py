"""Parameters and analytic cross-section layout of idealized aneurysm models."""

import json
import math

import numpy as np

from .validation import GeometryError, as_finite_array, require_non_negative, require_positive


class IdealizedParameters:
    """Dimensional parameters of an idealized aneurysm.

    An idealized model has a straight reference axis along global Z, circular
    cross-sections, equal necks, uniform wall layers, and a sac centred at mid-length. Section
    centres may be offset from the axis inside the sac. The shape is prescribed by these
    parameters and it does not derive from an individual patient.

    Parameters
    ----------
    length : float
        Total model length in mm, including both necks.
    radius_nondilated : float
        Lumen radius of the necks in mm.
    radius_dilated : float
        Lumen radius at the sac midsection in mm, before any thrombus is added.
    wall_thickness_intima, wall_thickness_media, wall_thickness_adventitia : float
        Layer thicknesses in mm.
    ilt_thickness : float
        Intraluminal thrombus thickness at the sac midsection in mm. Zero means no
        thrombus.
    x_shift, y_shift : float
        Offset of the sac midsection centre from the Z axis in mm. Zero means symmetry.
    sac_fraction : float
        Aneurysm length as a fraction of ``length``.
    section_spacing : float
        Largest axial distance between cross-sections in mm. The built surfaces are compared
        with the prescribed law, and a coarse spacing gives a warning if they deviate.
    lumen_x_shift, lumen_y_shift : float
        Offset in mm of the flow lumen from the vessel centre at the midsection, which makes
        the thrombus eccentric. Its thickness then varies around the circumference between
        ``ilt_thickness - e`` and ``ilt_thickness + e``, where ``e`` is the offset length.
        Requires ``e < ilt_thickness``.
    sac_shape : {"c2", "cos2"}
        Shape function of the sac, see :meth:`sac_weight`.
    ilt_end_weight : float
        Value of the sac shape function at the two ends of the thrombus, between 0 and 1. See
        :meth:`thrombus_weight`.

    Notes
    -----
    Radius, thrombus thickness and centre shifts all follow the shape function of
    :meth:`sac_weight`, so ``D_max``, ``L_AAA``, ``r`` and ``R`` hold exactly at the
    prescribed sections. Wall layers are not defined at the sections: they are normal
    offsets of the vessel surface, so every layer has its nominal thickness everywhere.
    """

    FIELDS = ("length", "radius_nondilated", "radius_dilated", "wall_thickness_intima",
              "wall_thickness_media", "wall_thickness_adventitia", "ilt_thickness",
              "x_shift", "y_shift", "sac_fraction", "section_spacing", "lumen_x_shift", "lumen_y_shift",
              "sac_shape", "ilt_end_weight")

    #: Admissible values of ``sac_shape``.
    SHAPES = ("c2", "cos2")

    def __init__(self, length=100.0, radius_nondilated=5.0, radius_dilated=12.0,
                 wall_thickness_intima=0.5, wall_thickness_media=0.3, wall_thickness_adventitia=0.7,
                 ilt_thickness=0.0, x_shift=0.0, y_shift=0.0, sac_fraction=0.4, section_spacing=1.0,
                 lumen_x_shift=0.0, lumen_y_shift=0.0, sac_shape="c2", ilt_end_weight=0.05):
        self.length = require_positive(length, "length")
        self.radius_nondilated = require_positive(radius_nondilated, "radius_nondilated")
        self.radius_dilated = require_positive(radius_dilated, "radius_dilated")
        self.wall_thickness_intima = require_positive(wall_thickness_intima, "wall_thickness_intima")
        self.wall_thickness_media = require_positive(wall_thickness_media, "wall_thickness_media")
        self.wall_thickness_adventitia = require_positive(wall_thickness_adventitia,
                                                          "wall_thickness_adventitia")
        self.ilt_thickness = require_non_negative(ilt_thickness, "ilt_thickness")
        self.x_shift = float(as_finite_array(x_shift, "x_shift"))
        self.y_shift = float(as_finite_array(y_shift, "y_shift"))
        self.sac_fraction = require_positive(sac_fraction, "sac_fraction")
        self.section_spacing = require_positive(section_spacing, "section_spacing")
        self.lumen_x_shift = float(as_finite_array(lumen_x_shift, "lumen_x_shift"))
        self.lumen_y_shift = float(as_finite_array(lumen_y_shift, "lumen_y_shift"))
        if sac_shape not in self.SHAPES:
            raise GeometryError("sac_shape must be one of {}, got {!r}".format(", ".join(self.SHAPES), sac_shape))
        self.sac_shape = sac_shape
        self.ilt_end_weight = float(as_finite_array(ilt_end_weight, "ilt_end_weight"))
        if not 0.0 < self.ilt_end_weight < 1.0:
            raise GeometryError("ilt_end_weight must lie strictly between 0 and 1")
        if self.sac_fraction >= 1.0:
            raise GeometryError("sac_fraction must be below 1 so that both necks exist")
        if self.radius_dilated < self.radius_nondilated:
            raise GeometryError("radius_dilated must not be smaller than radius_nondilated")
        if self.shift >= self.radius_dilated:
            raise GeometryError("The sac shift must be smaller than radius_dilated so that the "
                                "axis stays inside the lumen (beta > 0)")
        if self.ilt_thickness >= self.radius_dilated:
            raise GeometryError("ilt_thickness must be smaller than radius_dilated")
        if self.lumen_shift > 0.0 and self.lumen_shift >= self.ilt_thickness:
            raise GeometryError("The lumen shift ({:.3f} mm) must be smaller than ilt_thickness ({:.3f} mm), so that "
                                "the thrombus keeps a positive thickness all around".format(
                                    self.lumen_shift, self.ilt_thickness))

    @classmethod
    def from_descriptors(cls, beta, gamma, chi, neck_diameter, sac_fraction=0.4, shift_angle=0.0, **layers):
        """Build parameters from the dimensionless descriptors of the manuscript.

        Parameters
        ----------
        beta : float
            Asymmetry ``r / R`` with ``0 < beta <= 1``.
        gamma : float
            Aspect ratio ``D_max / L_AAA``.
        chi : float
            Dilation ``D_max / D_neck``, at least 1.
        neck_diameter : float
            Neck lumen diameter in mm.
        sac_fraction : float, optional
            Aneurysm length as a fraction of total length.
        shift_angle : float, optional
            Direction of the sac shift in the XY plane, in degrees from +X.
        **layers
            Remaining keyword arguments of the constructor.
        """
        if not 0.0 < beta <= 1.0:
            raise GeometryError("beta must satisfy 0 < beta <= 1")
        require_positive(gamma, "gamma")
        if chi < 1.0:
            raise GeometryError("chi must be at least 1")
        radius_dilated = 0.5 * chi * require_positive(neck_diameter, "neck_diameter")
        shift = radius_dilated * (1.0 - beta) / (1.0 + beta)
        aneurysm_length = 2.0 * radius_dilated / gamma
        angle = math.radians(shift_angle)
        return cls(length=aneurysm_length / sac_fraction, radius_nondilated=0.5 * neck_diameter,
                   radius_dilated=radius_dilated, x_shift=shift * math.cos(angle),
                   y_shift=shift * math.sin(angle), sac_fraction=sac_fraction, **layers)

    @classmethod
    def from_json(cls, path, **overrides):
        """Read parameters from a JSON file, with optional overriding values."""
        try:
            with open(str(path)) as handle:
                data = json.load(handle)
        except (OSError, ValueError) as error:
            raise GeometryError("Cannot read {}: {}".format(path, error))
        unknown = sorted(set(data) - set(cls.FIELDS))
        if unknown:
            raise GeometryError("Unknown parameters in {}: {}. Valid names: {}".format(
                path, ", ".join(unknown), ", ".join(cls.FIELDS)))
        data.update({key: value for key, value in overrides.items() if value is not None})
        return cls(**data)

    @property
    def n_sections(self):
        """Number of cross-sections."""
        return int(self.axial_positions().size)

    @property
    def shift(self):
        """Distance of the sac midsection centre from the Z axis in mm."""
        return math.hypot(self.x_shift, self.y_shift)

    @property
    def lumen_shift(self):
        """Distance of the lumen centre from the vessel centre at the midsection in mm."""
        return math.hypot(self.lumen_x_shift, self.lumen_y_shift)

    @property
    def aneurysm_length(self):
        """Aneurysm length ``L_AAA`` in mm."""
        return self.sac_fraction * self.length

    @property
    def beta(self):
        """Asymmetry ``r / R``, measured from the axis to the vessel wall at the midsection."""
        return (self.radius_dilated - self.shift) / (self.radius_dilated + self.shift)

    @property
    def gamma(self):
        """Aspect ratio ``D_max / L_AAA``, with diameters measured on the vessel lumen."""
        return 2.0 * self.radius_dilated / self.aneurysm_length

    @property
    def chi(self):
        """Dilation ``D_max / D_neck``, with diameters measured on the vessel lumen."""
        return self.radius_dilated / self.radius_nondilated

    @property
    def has_thrombus(self):
        """Whether the model has an intraluminal thrombus."""
        return self.ilt_thickness > 0.0

    def thrombus_extent(self):
        """Return the axial positions in mm where the thrombus begins and ends."""
        if self.sac_shape == "cos2":
            fraction = 2.0 / math.pi * math.acos(math.sqrt(self.ilt_end_weight))
        else:
            fraction = math.sqrt(1.0 - self.ilt_end_weight ** (1.0 / 3.0))
        half = 0.5 * self.aneurysm_length * fraction
        return 0.5 * self.length - half, 0.5 * self.length + half

    def axial_positions(self):
        """Return the axial position of each cross-section in mm.

        Sections always fall on the sac ends, on the midsection and, with a thrombus, on its
        ends, so ``L_AAA`` and ``D_max`` hold exactly at the sections. Between these positions
        they are equally spaced, at most ``section_spacing`` apart.
        """
        neck = 0.5 * (self.length - self.aneurysm_length)
        breaks = [0.0, neck, 0.5 * self.length, self.length - neck, self.length]
        if self.has_thrombus:
            breaks[2:2] = [self.thrombus_extent()[0]]
            breaks[4:4] = [self.thrombus_extent()[1]]
        positions = [0.0]
        for start, stop in zip(breaks[:-1], breaks[1:]):
            minimum = 3 if start == 0.0 or stop == self.length else 2
            count = max(minimum, int(math.ceil((stop - start) / self.section_spacing - 1.0e-9)))
            positions.extend(np.linspace(start, stop, count + 1)[1:])
        return np.array(positions)

    def sac_weight(self, axial_position):
        """Return the sac shape function ``w(z)`` at the given axial positions.

        With ``s = |z - z_c| / (L_AAA / 2)``, where ``z_c`` is the model mid-length, ``w`` is zero
        in the necks (``s >= 1``) and inside the sac it is

        * ``"c2"`` (default): ``w = (1 - s^2)^3``. Value, slope and curvature are continuous
          where the sac joins the necks, so the curvature of the surface has no jump there.
        * ``"cos2"``: ``w = cos^2(pi s / 2)``, the law of version 1.1. Value and slope are
          continuous, but the second derivative jumps at the ends of the sac.

        Both reach 1 at the midsection.
        """
        offset = np.asarray(axial_position, dtype=float) - 0.5 * self.length
        s = np.abs(offset) / (0.5 * self.aneurysm_length)
        inside = s < 1.0
        if self.sac_shape == "cos2":
            weight = np.cos(0.5 * np.pi * s) ** 2
        else:
            weight = (1.0 - np.minimum(s, 1.0) ** 2) ** 3
        return np.where(inside, weight, 0.0)

    def thrombus_weight(self, axial_position):
        """Return the thrombus shape function ``g(z)`` at the given axial positions.

        ``g = (w - w_e) / (1 - w_e)`` where the sac weight ``w`` exceeds ``w_e =
        ilt_end_weight``, and zero elsewhere. The thrombus thickness is ``ilt_thickness * g``:
        it is ``ilt_thickness`` at the midsection and vanishes inside the sac, where it meets
        the vessel wall at a finite angle instead of tangentially. Outside the thrombus the
        lumen is the vessel surface itself.
        """
        weights = self.sac_weight(axial_position)
        return np.maximum(weights - self.ilt_end_weight, 0.0) / (1.0 - self.ilt_end_weight)

    def wall_center_at(self, axial_position):
        """Return the centre of the vessel cross-section at the given axial positions, shape ``(n, 3)``."""
        positions = np.atleast_1d(np.asarray(axial_position, dtype=float))
        weights = self.sac_weight(positions)
        return np.column_stack([weights * self.x_shift, weights * self.y_shift, positions])

    def wall_radius_at(self, axial_position):
        """Return the radius of the inner vessel wall at the given axial positions."""
        weights = self.sac_weight(np.atleast_1d(np.asarray(axial_position, dtype=float)))
        return self.radius_nondilated + weights * (self.radius_dilated - self.radius_nondilated)

    def lumen_center_at(self, axial_position):
        """Return the centre of the flow lumen at the given axial positions, shape ``(n, 3)``."""
        positions = np.atleast_1d(np.asarray(axial_position, dtype=float))
        weights = self.thrombus_weight(positions)
        centers = self.wall_center_at(positions)
        centers[:, 0] += weights * self.lumen_x_shift
        centers[:, 1] += weights * self.lumen_y_shift
        return centers

    def lumen_radius_at(self, axial_position):
        """Return the flow lumen radius at the given axial positions, after any thrombus."""
        positions = np.atleast_1d(np.asarray(axial_position, dtype=float))
        return self.wall_radius_at(positions) - self.thrombus_weight(positions) * self.ilt_thickness

    def centers(self):
        """Return vessel cross-section centres at the sections in mm, with shape ``(n, 3)``."""
        return self.wall_center_at(self.axial_positions())

    def lumen_centers(self):
        """Return flow lumen centres at the sections in mm, with shape ``(n, 3)``."""
        return self.lumen_center_at(self.axial_positions())

    def wall_inner_radii(self):
        """Return the radius of the inner vessel wall at each cross-section, in mm."""
        return self.wall_radius_at(self.axial_positions())

    def lumen_radii(self):
        """Return the flow lumen radius at each cross-section in mm, after any thrombus."""
        return self.lumen_radius_at(self.axial_positions())

    @property
    def total_wall_thickness(self):
        """Sum of the three layer thicknesses in mm."""
        return self.wall_thickness_intima + self.wall_thickness_media + self.wall_thickness_adventitia

    def min_concave_radius(self, samples=4001):
        """Return the smallest radius of curvature of the vessel surface where it is concave outwards.

        A normal offset larger than this radius folds onto itself. The value is evaluated on the
        meridians in the plane of the sac shift (and in the orthogonal plane), and it is infinite
        for a straight vessel.
        """
        z = np.linspace(0.0, self.length, samples)
        centers = self.wall_center_at(z)
        radius = self.wall_radius_at(z)
        angle = math.atan2(self.y_shift, self.x_shift) if self.shift > 0.0 else 0.0
        smallest = math.inf
        for direction in (angle, angle + 0.5 * math.pi):
            along = centers[:, 0] * math.cos(direction) + centers[:, 1] * math.sin(direction)
            for sign in (1.0, -1.0):
                profile = sign * along + radius
                slope = np.gradient(profile, z)
                curvature = np.gradient(slope, z) / (1.0 + slope ** 2) ** 1.5
                concave = curvature > 1.0e-9
                if np.any(concave):
                    smallest = min(smallest, float(1.0 / curvature[concave].max()))
        return smallest

    def _surface_point(self, axial, angle):
        """Return points of the vessel surface and the derivatives along z and the angle."""
        axial = np.asarray(axial, dtype=float)
        angle = np.asarray(angle, dtype=float)
        step = 1.0e-4
        flat = axial.ravel()
        center = self.wall_center_at(flat)
        radius = self.wall_radius_at(flat)
        center_slope = (self.wall_center_at(flat + step) - self.wall_center_at(flat - step)) / (2.0 * step)
        radius_slope = (self.wall_radius_at(flat + step) - self.wall_radius_at(flat - step)) / (2.0 * step)
        shape = axial.shape
        center, center_slope = center.reshape(shape + (3,)), center_slope.reshape(shape + (3,))
        radius, radius_slope = radius.reshape(shape), radius_slope.reshape(shape)
        cos, sin = np.cos(angle), np.sin(angle)
        point = np.stack([center[..., 0] + radius * cos, center[..., 1] + radius * sin, axial], axis=-1)
        along = np.stack([center_slope[..., 0] + radius_slope * cos, center_slope[..., 1] + radius_slope * sin,
                          np.ones_like(axial)], axis=-1)
        around = np.stack([-radius * sin, radius * cos, np.zeros_like(axial)], axis=-1)
        return point, along, around

    def offset_rings(self, distance, positions=None, points_per_ring=72):
        """Return rings of points of the normal offset of the vessel surface.

        Each point of the vessel surface at the given axial positions moves by ``distance``
        along the outward surface normal. The rings are not planar where the surface is
        inclined, because the normal has an axial component there.

        Parameters
        ----------
        distance : float
            Offset distance in mm.
        positions : array_like, optional
            Axial positions of the rings. By default, :meth:`axial_positions`.
        points_per_ring : int, optional
            Number of points on each ring, starting on the local X axis.

        Returns
        -------
        numpy.ndarray
            Points with shape ``(n_rings, points_per_ring, 3)``.
        """
        positions = self.axial_positions() if positions is None else np.asarray(positions, dtype=float)
        angle = np.linspace(0.0, 2.0 * np.pi, points_per_ring, endpoint=False)
        axial, angle = np.meshgrid(positions, angle, indexing="ij")
        point, along, around = self._surface_point(axial, angle)
        normal = np.cross(around, along)
        normal /= np.linalg.norm(normal, axis=-1, keepdims=True)
        return point + distance * normal

    def closest_on_vessel_surface(self, points, iterations=30):
        """Return the closest points of the analytic vessel surface and the outward normals there.

        The closest point is found by Gauss-Newton iterations on the axial position and the
        angle, starting from the point's own axial position.

        Parameters
        ----------
        points : array_like, shape (n, 3)
            Points near the vessel surface, in mm.
        iterations : int, optional
            Number of Gauss-Newton iterations.

        Returns
        -------
        tuple of numpy.ndarray
            Closest surface points ``(n, 3)``, unit outward normals ``(n, 3)`` and distances ``(n,)``.
        """
        points = np.asarray(points, dtype=float)
        axial = np.clip(points[:, 2].copy(), 0.0, self.length)
        center = self.wall_center_at(axial)
        angle = np.arctan2(points[:, 1] - center[:, 1], points[:, 0] - center[:, 0])
        for _ in range(iterations):
            surface, along, around = self._surface_point(axial, angle)
            residual = surface - points
            jacobian = np.stack([along, around], axis=-1)
            normal_matrix = np.einsum("nki,nkj->nij", jacobian, jacobian)
            gradient = np.einsum("nki,nk->ni", jacobian, residual)
            step = np.linalg.solve(normal_matrix + 1.0e-12 * np.eye(2), gradient[..., None])[..., 0]
            axial = np.clip(axial - step[:, 0], 0.0, self.length)
            angle = angle - step[:, 1]
        surface, along, around = self._surface_point(axial, angle)
        normal = np.cross(around, along)
        normal /= np.linalg.norm(normal, axis=-1, keepdims=True)
        return surface, normal, np.linalg.norm(points - surface, axis=1)

    def distance_to_vessel_surface(self, points, iterations=30):
        """Return the exact distance from points to the analytic vessel surface, in mm.

        It is used to verify the thickness of wall layers on the built CAD surfaces and meshes.
        """
        return self.closest_on_vessel_surface(points, iterations)[2]

    def to_dict(self):
        """Return the input parameters and derived descriptors as a dictionary."""
        data = {name: getattr(self, name) for name in self.FIELDS}
        data.update(beta=self.beta, gamma=self.gamma, chi=self.chi, aneurysm_length=self.aneurysm_length)
        return data
