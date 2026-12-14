# Listing 4: from AneuPy solids to a conformal mesh with 3 elements across each wall layer, solved with FEniCSx.
./run_in_salome.sh idealized_automatic.py \
    params_idealized_thrombus.json             # CAD, solids.json
python -m aneupy mesh output/idealized_automatic --size 2.0 \
    --wall-size 1.0 --elements-per-layer 3 --wall-elements tetra
mpirun -n 8 python solve_hyperelastic_fenicsx.py \
    output/idealized_automatic/mesh.npz --pressure 0.016
