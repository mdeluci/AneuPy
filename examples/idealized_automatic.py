"""Idealized aneurysm from a JSON file of parameters.

Run with ``./run_in_salome.sh idealized_automatic.py [params.json]``. The default file is
``params_idealized_automatic.json``; ``params_idealized_thrombus.json`` adds an eccentric
intraluminal thrombus.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, os.pardir, "src"))

from aneupy import IdealizedParameters, build_idealized_model, export_solids  # noqa: E402
from aneupy.geometry import Domain  # noqa: E402

CONFIG = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "params_idealized_automatic.json")
OUTPUT = os.environ.get("ANEUPY_OUTPUT_DIR", "output/idealized_automatic")

parameters = IdealizedParameters.from_json(CONFIG)
print("beta = {:.3f}, gamma = {:.3f}, chi = {:.3f}".format(parameters.beta, parameters.gamma, parameters.chi))

domain = Domain()
names = build_idealized_model(domain, parameters)
export_solids(domain, names, OUTPUT)
domain.save(os.path.join(OUTPUT, "idealized_study.hdf"))
print(json.dumps(domain.diagnostics, indent=2, sort_keys=True))
