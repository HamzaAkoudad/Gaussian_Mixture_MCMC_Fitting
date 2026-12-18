"""Full analysis: fit every species, then figures, tables and model selection."""

import matplotlib.pyplot as plt
import numpy as np

from .config import Config
from .data import load_data
from .model_selection import run_model_selection
from .plotting import apply_style, plot_bic, plot_corner, plot_fits, plot_traces
from .sampling import fit_species
from .tables import save_parameter_tables


def run(cfg: Config) -> dict:
    """Run the analysis defined by `cfg` and return the fit results."""
    if not cfg.figures.show:
        plt.switch_backend("Agg")
    apply_style(cfg.figures.use_latex)
    cfg.output_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(cfg.mcmc.seed)
    order = [sp.name for sp in cfg.species]

    # 1) MCMC fit of every species
    results = {}
    for sp in cfg.species:
        data = load_data(sp.input_file, cfg.energy_column, cfg.unit_conversion)
        print(f"\n=== {sp.name}: K = {sp.n_gaussians}, {len(data)} samples ===")
        results[sp.name] = fit_species(sp.name, data, sp.n_gaussians, cfg.mcmc, rng)

    # 2) Figures and tables
    plot_fits(results, order, cfg, rng)
    if cfg.run.corner_plots:
        for sp in order:
            plot_corner(results[sp], cfg)
    if cfg.run.parameter_tables:
        save_parameter_tables(results, order, cfg)

    # 3) Optional: choice of the number of Gaussians (slow)
    if cfg.run.model_selection:
        plot_bic(run_model_selection(results, order, cfg, rng), order, cfg)

    # 4) Optional: convergence check
    if cfg.run.trace_plots:
        for sp in order:
            plot_traces(results[sp], cfg)
    return results
