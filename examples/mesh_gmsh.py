"""Conformal mesh of an AneuPy model with named regions and boundaries (see :mod:`aneupy.mesh`).

Runs with any Python that has Gmsh (``pip install gmsh``); SALOME is not needed. Each wall layer
of an idealized model gets ``--elements-per-layer`` elements across its thickness (3 by default).

Example::

    ./run_in_salome.sh idealized_automatic.py params_idealized_thrombus.json
    python mesh_gmsh.py output/idealized_automatic --size 1.0 --wall-size 0.5

which is the same as ``python -m aneupy mesh output/idealized_automatic --size 1.0 --wall-size 0.5``.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir, "src"))

from aneupy.mesh import main  # noqa: E402

if __name__ == "__main__":
    main()
