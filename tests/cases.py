"""
Test-case definitions for the MCMD regression suite.

Each case runs one example from ../examples in a scratch directory with a
reduced number of steps, then applies a list of checks to the outputs.

Fields
------
example     path under examples/ (the input there is never modified)
overrides   {keyword: value} replacing that keyword in mcmd.inp; value None
            deletes the keyword. Path keywords (input_atoms, ...) are
            rewritten to absolute paths automatically.
tier        "quick"  - runs by default, whole tier takes ~1 minute
            "full"   - slower cases (large systems, polarization, ...)
requires    optional feature the binary must have: "omp" or "cuda"
golden      metrics compared against tests/reference.json. Only quantities
            that are deterministic despite MCMD's time-based random seed
            belong here (step-0 energies, single-point and optimizer results).
rtol        relative tolerance for golden comparisons (default 1e-6)
checks      list of (check_name, {kwargs}) -- see CHECKS in run_tests.py
expect_fail the run is expected to fail; reason given as the value
known_issues {check_name: {"reason": str, "stdout_regex": optional str}}
            a failure of that check is reported as XFAIL (known bug) instead
            of FAIL; when stdout_regex is given it must also match.

Metric names usable in `golden`
-------------------------------
thermo0.<col>   first row of thermo.dat; <col> is one of
                step TotalE LinKE RotKE PE RD ES POL density temp pres N
sp.<key>        single-point: total_Eh, LJ_Eh, ES_Eh, nuc_Eh, edisp_Eh,
                erep_Eh, dipole
opt.E_initial / opt.E_final / opt.n_steps    optimizer energies (kcal/mol)
natoms.<file>   atom count on the first line of an .xyz file
count.<glob>    number of files matching a glob in the run directory
"""

# Common column sets ---------------------------------------------------------
PE_COLS = ["thermo0.PE", "thermo0.RD", "thermo0.ES", "thermo0.POL", "thermo0.N"]
MD_COLS = PE_COLS + ["thermo0.LinKE", "thermo0.temp"]

# A crash at exit in uVT + polarization runs: the Thole A-matrix is freed
# using 3*total_atoms rows, but it was last resized for a different N when the
# final insert/delete move was rejected (main.cpp ~L428 vs polar.cpp
# thole_resize_matrices). Heap overflow -> SIGSEGV roughly half the time.
AMATRIX_FREE_BUG = {
    "exit_ok": {
        "reason": "segfault while freeing Thole A-matrix at exit (stale size after rejected uVT move)",
        "stdout_regex": r"Freeing data structures\.\.\.\s*\Z",
    }
}

CASES = {
    # ------------------------------------------------------------ single point
    "single_point/h2o": dict(
        example="single_point/h2o", tier="quick",
        golden=["sp.total_Eh", "sp.ES_Eh", "sp.nuc_Eh", "sp.dipole"],
        checks=[("stdout_has", {"patterns": ["BEGINNING SINGLE POINT", "Total Energy"]})],
    ),
    "single_point/RuBpy": dict(
        example="single_point/RuBpy", tier="quick",
        golden=["sp.total_Eh", "sp.LJ_Eh", "sp.ES_Eh", "sp.nuc_Eh", "sp.dipole"],
        checks=[("stdout_has", {"patterns": ["Total Energy"]})],
    ),

    # ------------------------------------------------------------ optimization
    "optimization/RuBpy": dict(
        example="optimization/RuBpy", tier="quick",
        overrides={"opt_step_limit": 50},
        golden=["opt.E_initial", "opt.E_final", "opt.n_steps"],
        checks=[("opt_energy_decreases", {}), ("files", {"names": ["traj.xyz"]})],
    ),
    "optimization/tetracycline": dict(
        example="optimization/tetracycline", tier="quick",
        overrides={"opt_step_limit": 50},
        golden=["opt.E_initial", "opt.E_final", "opt.n_steps"],
        checks=[("opt_energy_decreases", {}), ("files", {"names": ["traj.xyz"]})],
    ),
    "optimization/heme-protein": dict(
        example="optimization/heme-protein", tier="full",
        overrides={"opt_step_limit": 3},
        golden=["opt.E_initial", "opt.E_final"],
        checks=[("opt_energy_decreases", {})],
    ),
    "optimization/BigMOF": dict(
        example="optimization/BigMOF", tier="full",
        overrides={"opt_step_limit": 3},
        golden=["opt.E_initial", "opt.E_final"],
        checks=[("opt_energy_decreases", {})],
    ),

    # ------------------------------------------------------------ Monte Carlo
    "monte_carlo/nve": dict(
        example="monte_carlo/nve", tier="quick",
        overrides={"finalstep": 500, "mc_corrtime": 100},
        golden=PE_COLS + ["thermo0.density"],
        checks=[("thermo_rows", {"n": 6}), ("column_constant", {"col": "N"}),
                ("files", {"names": ["restart.pdb", "traj.xyz", "radialdist.dat0"]})],
    ),
    "monte_carlo/npt": dict(
        example="monte_carlo/npt", tier="quick",
        overrides={"finalstep": 500, "mc_corrtime": 100},
        golden=PE_COLS + ["thermo0.density"],
        checks=[("thermo_rows", {"n": 6}), ("column_constant", {"col": "N"}),
                ("column_varies", {"col": "density"})],
    ),
    "monte_carlo/nvt": dict(
        example="monte_carlo/nvt", tier="full",
        overrides={"finalstep": 20, "mc_corrtime": 10},
        golden=PE_COLS + ["thermo0.density"],
        checks=[("thermo_rows", {"n": 3}), ("column_constant", {"col": "N", "value": 417}),
                ("natoms", {"file": "traj.xyz", "min": 1})],
    ),
    "monte_carlo/uvt": dict(
        example="monte_carlo/uvt", tier="quick",
        overrides={"finalstep": 20, "mc_corrtime": 5},
        golden=PE_COLS,
        checks=[("thermo_rows", {"n": 5}), ("column_nonneg_int", {"col": "N"}),
                ("zero_energy_when_empty", {}),
                ("files", {"names": ["restart.pdb", "dipoles.dat", "radial_distribution.dat0"]})],
        known_issues=AMATRIX_FREE_BUG,
    ),
    "monte_carlo/multisorb": dict(
        example="monte_carlo/multisorb", tier="quick",
        overrides={"finalstep": 50, "mc_corrtime": 10},
        golden=PE_COLS,
        # thermo.dat's N/density columns track only the first sorbate (CO2)
        # here, so zero_energy_when_empty does not apply.
        checks=[("thermo_rows", {"n": 6}), ("column_nonneg_int", {"col": "N"}),
                ("stdout_has", {"patterns": ["co2_phast", "h2_bssp"], "ignore_case": True})],
        known_issues=AMATRIX_FREE_BUG,
    ),
    "monte_carlo/nopbc": dict(
        example="monte_carlo/nopbc", tier="quick",
        overrides={"finalstep": 100, "mc_corrtime": 20},
        golden=PE_COLS,
        checks=[("thermo_rows", {"n": 6}), ("column_nonneg_int", {"col": "N"})],
    ),
    "monte_carlo/tang_toennies": dict(
        example="monte_carlo/tang_toennies", tier="full",
        overrides={"steps": 20, "mc_corrtime": 10},
        golden=PE_COLS + ["thermo0.density"],
        checks=[("thermo_rows", {"n": 3}), ("column_constant", {"col": "N", "value": 216})],
    ),
    "monte_carlo/omp": dict(
        example="monte_carlo/omp", tier="full", requires="omp",
        overrides={"finalstep": 20, "mc_corrtime": 10, "omp": 2},
        golden=PE_COLS,
        checks=[("thermo_rows", {"n": 3}), ("column_constant", {"col": "N", "value": 417})],
    ),

    # ------------------------------------------------------------ MC features
    "manual_parameters": dict(
        example="manual_parameters", tier="quick",
        overrides={"finalstep": 200, "mc_corrtime": 50},
        golden=PE_COLS,
        checks=[("thermo_rows", {"n": 5}), ("column_nonneg_int", {"col": "N"})],
    ),
    "scale_charges": dict(
        # Same system as monte_carlo/nvt with charges x0.9: ES must be 0.9x.
        example="scale_charges", tier="full",
        overrides={"finalstep": 10, "mc_corrtime": 10},
        golden=PE_COLS,
        checks=[("thermo_rows", {"n": 2}), ("column_constant", {"col": "N", "value": 417})],
    ),
    "simulated_annealing": dict(
        example="simulated_annealing", tier="quick",
        overrides={"finalstep": 200, "mc_corrtime": 20, "simulated_annealing_schedule": 0.99},
        golden=PE_COLS,
        checks=[("thermo_rows", {"n": 11}), ("column_decreasing", {"col": "temp"})],
    ),
    "half_A_matrix": dict(
        example="half_A_matrix", tier="quick",
        overrides={"finalstep": 20, "mc_corrtime": 5},
        golden=PE_COLS,
        checks=[("thermo_rows", {"n": 5}), ("zero_energy_when_empty", {})],
        known_issues=AMATRIX_FREE_BUG,
    ),
    "write_xyz_traj": dict(
        example="write_xyz_traj", tier="quick",
        overrides={"finalstep": 20, "mc_corrtime": 5},
        golden=PE_COLS,
        checks=[("thermo_rows", {"n": 5}), ("files", {"names": ["traj.xyz"]}),
                ("xyz_frames", {"file": "traj.xyz", "n": 5})],
        known_issues=AMATRIX_FREE_BUG,
    ),
    "generate_LAMMPS_input": dict(
        example="generate_LAMMPS_input", tier="quick",
        overrides={"finalstep": 20, "mc_corrtime": 10},
        golden=PE_COLS,
        checks=[("files", {"names": ["lammps.data", "lammps.in"]}),
                ("file_has", {"file": "lammps.data", "patterns": ["Atoms", "Bonds", "Angles", "Dihedrals"]}),
                ("file_has", {"file": "lammps.in", "patterns": ["read_data"]})],
    ),
    "crystal_fragment_builder": dict(
        example="crystal_fragment_builder", tier="quick",
        golden=["natoms.crystalbuild.xyz", "count.fragment-*.xyz"],
        checks=[("natoms", {"file": "crystalbuild.xyz", "equals_pdb_atoms_times": 8}),
                ("fragment_sizes", {"allowed": [75, 90, 110, 150, 250]})],
    ),

    # ------------------------------------------------------------ Molecular dynamics
    "molecular_dynamics/Ar_box": dict(
        example="molecular_dynamics/Ar_box", tier="quick",
        overrides={"md_ft": 50, "md_corrtime": 10},
        golden=MD_COLS,
        checks=[("thermo_rows", {"n": 6}), ("column_constant", {"col": "N", "value": 108}),
                ("files", {"names": ["traj.xyz", "restart.pdb", "radial_distribution.dat0"]})],
    ),
    "molecular_dynamics/nve": dict(
        example="molecular_dynamics/nve", tier="quick",
        overrides={"md_ft": 200, "md_corrtime": 10},
        golden=MD_COLS,
        checks=[("thermo_rows", {"n": 11}), ("column_constant", {"col": "N", "value": 46}),
                ("energy_conserved", {"max_rel": 1e-4})],
    ),
    "molecular_dynamics/nvt": dict(
        example="molecular_dynamics/nvt", tier="quick",
        overrides={"md_ft": 100, "md_corrtime": 10},
        golden=MD_COLS,
        checks=[("thermo_rows", {"n": 6}), ("column_constant", {"col": "N", "value": 46})],
    ),
    "molecular_dynamics/manual_init_vel": dict(
        # velocities have random directions here, so KE/T are not golden
        example="molecular_dynamics/manual_init_vel", tier="quick",
        overrides={"md_ft": 100, "md_corrtime": 10},
        golden=PE_COLS,
        checks=[("thermo_rows", {"n": 6}), ("column_positive", {"col": "LinKE"})],
    ),
    "molecular_dynamics/external_force": dict(
        example="molecular_dynamics/external_force", tier="quick",
        overrides={"md_ft": 10, "md_corrtime": 10},
        golden=MD_COLS,
        checks=[("thermo_rows", {"n": 6}), ("column_constant", {"col": "N", "value": 1})],
    ),
    "molecular_dynamics/multisorb": dict(
        example="molecular_dynamics/multisorb", tier="quick",
        overrides={"md_ft": 10, "md_corrtime": 5},
        golden=MD_COLS,
        checks=[("thermo_rows", {"n": 2}), ("column_constant", {"col": "N", "value": 9})],
    ),
    "molecular_dynamics/flexible_MOF": dict(
        example="molecular_dynamics/flexible_MOF", tier="full",
        overrides={"md_ft": 1, "md_corrtime": 5},
        golden=MD_COLS + ["thermo0.TotalE"],
        checks=[("column_constant", {"col": "N", "value": 9})],
    ),
    "molecular_dynamics/flexible_MOF_input_FF": dict(
        example="molecular_dynamics/flexible_MOF_input_FF", tier="full",
        overrides={"md_ft": 1, "md_corrtime": 5, "omp": None},
        golden=MD_COLS + ["thermo0.TotalE"],
        checks=[("column_constant", {"col": "N", "value": 9})],
    ),
    "molecular_dynamics/MOF+drug": dict(
        example="molecular_dynamics/MOF+drug", tier="full",
        overrides={"md_ft": 2, "md_corrtime": 5},
        golden=MD_COLS + ["thermo0.TotalE"],
        checks=[("column_constant", {"col": "N", "value": 1})],
    ),
    "molecular_dynamics/tang_toennies": dict(
        example="molecular_dynamics/tang_toennies", tier="quick",
        overrides={"md_ft": 50, "md_corrtime": 10},
        golden=MD_COLS,
        checks=[("thermo_rows", {"n": 6}), ("column_constant", {"col": "N", "value": 10})],
    ),
    "molecular_dynamics/uvt": dict(
        example="molecular_dynamics/uvt", tier="quick",
        overrides={"md_ft": 50, "md_corrtime": 20},
        golden=["thermo0.N"],
        checks=[("column_nonneg_int", {"col": "N"}), ("zero_energy_when_empty", {})],
        known_issues={"zero_energy_when_empty": {
            "reason": "uninitialized potential energy reported when the system has no movable molecules"}},
    ),
    "molecular_dynamics/omp": dict(
        example="molecular_dynamics/omp", tier="full", requires="omp",
        overrides={"md_ft": 10, "md_corrtime": 5, "omp": 2},
        golden=MD_COLS,
        checks=[("column_constant", {"col": "N", "value": 9})],
    ),
    "molecular_dynamics/polarized/h2_nve": dict(
        example="molecular_dynamics/polarized/h2_nve", tier="full",
        overrides={"md_ft": 20, "md_corrtime": 5},
        golden=MD_COLS, rtol=1e-5,
        checks=[("thermo_rows", {"n": 3}), ("energy_conserved", {"max_rel": 1e-3})],
    ),
    "molecular_dynamics/polarized/h2o_nvt": dict(
        example="molecular_dynamics/polarized/h2o_nvt", tier="quick",
        overrides={"md_ft": 5, "md_corrtime": 5},
        golden=MD_COLS, rtol=1e-5,
        checks=[("thermo_rows", {"n": 2}), ("column_constant", {"col": "N", "value": 87})],
    ),
    "molecular_dynamics/polarized/h2o_nve_flexible": dict(
        # Total energy oscillates ~10% with 1 fs steps (stiff O-H bonds), so the
        # bound here only catches blow-ups, not small integration errors.
        example="molecular_dynamics/polarized/h2o_nve_flexible", tier="quick",
        overrides={"md_ft": 5, "md_corrtime": 5},
        golden=PE_COLS + ["thermo0.TotalE"], rtol=1e-5,
        checks=[("thermo_rows", {"n": 2}), ("energy_conserved", {"max_rel": 0.25})],
    ),

    # ------------------------------------------------------------ CUDA (GPU builds only)
    "molecular_dynamics/cuda/nvt": dict(
        example="molecular_dynamics/cuda/nvt", tier="full", requires="cuda",
        overrides={"md_ft": 5, "md_corrtime": 5},
        golden=MD_COLS, rtol=1e-4,
        checks=[("column_constant", {"col": "N"})],
    ),
    "molecular_dynamics/cuda/water_octane_SMALL": dict(
        example="molecular_dynamics/cuda/water_octane_SMALL", tier="full", requires="cuda",
        overrides={"md_ft": 5, "md_corrtime": 5},
        golden=MD_COLS, rtol=1e-4,
        checks=[("column_constant", {"col": "N"})],
    ),
}
