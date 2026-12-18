# Example configuration. Copy this file to my_config.py and edit it.
# Relative paths are resolved with respect to the folder of this file.
# Booleans are True/False and "no value" is None.

CONFIG = {
    # --- Species ------------------------------------------------------------
    # One entry per dataset. 'name' is used in plots, tables and file names.
    # The order below is the order of the panels (top to bottom).
    "species": [
        {"name": "HNC", "input_file": "data/binding_energies_HNC_combined_neig_6.xlsx", "n_gaussians": 3},
        {"name": "HCN", "input_file": "data/binding_energies_HCN_combined_neig_6.xlsx", "n_gaussians": 2},
    ],

    # --- Input data ---------------------------------------------------------
    "data": {
        "energy_column": "E_bind_ZPE_kJmol",  # column with the binding energy
        "unit_conversion": 120.27,            # input values are multiplied by this (kJ/mol -> K)
        "dataset_tag": "neig_6",              # appended to output file names ("" for none)
    },

    "output_dir": "output",

    # --- MCMC (emcee) -------------------------------------------------------
    "mcmc": {
        "n_walkers": 64,
        "n_steps": 40000,
        "burn_in": 3000,
        "thin": 10,
        "seed": None,        # integer -> reproducible run; None -> different each run
    },

    # --- BIC / AIC scan (only used if run["model_selection"] is True) -------
    "model_selection": {
        "max_k": 5,
        "n_steps": 40000,
    },

    # --- Figures ------------------------------------------------------------
    "figures": {
        "bin_width": 500,        # histogram bin width, in K
        "width": 8,              # inches
        "height_per_panel": 5,
        "dpi": 600,
        "n_band_curves": 500,
        "use_latex": True,       # True: needs latex, dvipng, ghostscript; False: mathtext (STIX)
        "show": True,            # False: no windows (e.g. on a server); figures are still saved
    },

    # --- What to run --------------------------------------------------------
    # The fit and the main figure are always produced.
    "run": {
        "corner_plots": True,
        "parameter_tables": False,
        "model_selection": False,   # slow: max_k MCMC runs per species
        "trace_plots": False,
    },
}
