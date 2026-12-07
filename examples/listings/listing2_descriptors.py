# Listing 2: an idealized aneurysm prescribed by its dimensionless descriptors (run inside SALOME).
from aneupy import (IdealizedParameters, build_idealized_model,
                    export_solids)
from aneupy.geometry import Domain

parameters = IdealizedParameters.from_descriptors(
    beta=0.25, gamma=0.625, chi=2.5, neck_diameter=10.0,
    ilt_thickness=6.0, lumen_x_shift=-3.0)
domain = Domain()
names = build_idealized_model(domain, parameters)
export_solids(domain, names, "output/listing2")
print(domain.diagnostics)
