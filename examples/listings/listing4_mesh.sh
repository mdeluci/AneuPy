# Listing 4: from AneuPy solids to a conformal mesh, with 3 elements across each wall layer.
./run_in_salome.sh idealized_automatic.py params_idealized_thrombus.json   # CAD and solids.json
python -m aneupy mesh output/idealized_automatic --size 1.5 --wall-size 0.5 --elements-per-layer 3
