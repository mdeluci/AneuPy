# Listing 4: from AneuPy solids to a conformal mesh and a solved pressurized wall.
./run_in_salome.sh idealized_automatic.py params_idealized_thrombus.json  # CAD and solids.json
python mesh_gmsh.py output/idealized_automatic --size 1.0 --wall-size 0.5  # named regions
python solve_pressurized_wall.py output/idealized_automatic/mesh.npz       # optional check
