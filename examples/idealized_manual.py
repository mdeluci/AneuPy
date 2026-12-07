"""Idealized aneurysm from manually placed cross-sections.

Each boundary is lofted through the circles placed here. The sections are close enough
(2.5 mm) for a smooth surface, and the wall keeps a constant thickness of 1.5 mm in every
section, so the lumen stays inside the outer wall also between sections. AneuPy checks both:
a surface that departs from its sections, or a cut whose boundaries cross, stops with an error.

Run with ``./run_in_salome.sh idealized_manual.py``.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "src"))

from aneupy.geometry import Domain  # noqa: E402
from aneupy.pipelines import export_solids  # noqa: E402

OUTPUT = os.environ.get("ANEUPY_OUTPUT_DIR", "output/idealized_manual")
WALL = 1.5  # mm

# Axial position and lumen radius of each cross-section, in mm, every 2.5 mm: a sac of radius 11.5 mm
# between z = 30 and z = 70, and necks of radius 5 mm.
SECTIONS = [(z, 5.0 + 6.5 * max(0.0, 1.0 - ((z - 50.0) / 20.0) ** 2) ** 3) for z in [2.5 * i for i in range(41)]]

if __name__ == "__main__":
    domain = Domain()
    for index, (axial, lumen_radius) in enumerate(SECTIONS):
        domain.add_section(name="lumen_{}".format(index), origin=[0.0, 0.0, axial])
        domain.sections["lumen_{}".format(index)].add_circle(radius=lumen_radius)
        domain.add_section(name="outer_{}".format(index), origin=[0.0, 0.0, axial])
        domain.sections["outer_{}".format(index)].add_circle(radius=lumen_radius + WALL)

    indices = range(len(SECTIONS))
    domain.add_shell(name="lumen_shell", sections=["lumen_{}".format(i) for i in indices])
    domain.add_shell(name="outer_shell", sections=["outer_{}".format(i) for i in indices])
    domain.add_solid_from_shell(name="aneurysm_fluid", shell="lumen_shell")
    domain.add_solid_from_shell(name="aneurysm_outer", shell="outer_shell")
    domain.add_solid_from_cut(name="aneurysm_solid", solids=["aneurysm_outer", "aneurysm_fluid"])

    export_solids(domain, ["aneurysm_fluid", "aneurysm_solid"], OUTPUT)
    domain.save(os.path.join(OUTPUT, "idealized_manual_study.hdf"))
