# Listing 1: an idealized aneurysm from manually placed sections (run inside SALOME).
from aneupy.geometry import Domain
from aneupy.pipelines import export_solids

domain = Domain()
names = []
for i in range(41):  # one circular section every 2.5 mm
    z = 2.5 * i
    radius = 5.0 + 6.5 * max(0.0, 1.0 - ((z - 50.0) / 20.0) ** 2) ** 3
    domain.add_section(name="s{}".format(i), origin=[0.0, 0.0, z])
    domain.sections["s{}".format(i)].add_circle(radius=radius)
    names.append("s{}".format(i))
domain.add_shell(name="lumen", sections=names)
domain.add_solid_from_shell(name="aneurysm_fluid", shell="lumen")
export_solids(domain, ["aneurysm_fluid"], "output/listing1", formats=("step",))
