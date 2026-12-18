"""Figures: fit, corner plot, MCMC traces and BIC curve."""

import corner
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

from .model import component_pdf, mixture_pdf


def plot_style(use_latex: bool) -> dict:
    """matplotlib rcParams used for all figures."""
    style = {
        "text.usetex": use_latex,
        "mathtext.fontset": "stix",
        "font.family": "serif",
        "font.serif": ["Times New Roman", "STIXGeneral"],
        "axes.labelsize": 16,
        "axes.titlesize": 14,
        "xtick.labelsize": 13,
        "ytick.labelsize": 13,
        "legend.fontsize": 12,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.major.size": 6,
        "ytick.major.size": 6,
        "xtick.minor.size": 3,
        "ytick.minor.size": 3,
        "xtick.major.width": 1.2,
        "ytick.major.width": 1.2,
        "axes.linewidth": 1.2,
    }
    if use_latex:
        style["text.latex.preamble"] = r"\usepackage{mathptmx}"
    return style


def apply_style(use_latex: bool):
    mpl.rcParams.update(plot_style(use_latex))


def save_figure(fig, cfg, name: str):
    """Save a figure in cfg.output_dir as a vector PDF and as a PNG at
    cfg.figures.dpi. `name` is the file name without extension."""
    base = cfg.output_dir / name
    fig.savefig(base.with_suffix(".pdf"))
    fig.savefig(base.with_suffix(".png"), dpi=cfg.figures.dpi)
    print(f"Figure saved: {base}.pdf / .png")


def _finish(fig, cfg):
    if cfg.figures.show:
        plt.show()
    else:
        plt.close(fig)


def plot_fits(results: dict, order: list, cfg, rng: np.random.Generator):
    """Main figure: one panel per species, stacked vertically.

    Each panel shows the histogram of the data (counts per bin), the median
    fit of the mixture, a 1-sigma band (standard deviation of the curves of
    n_band_curves random posterior samples) and every individual Gaussian
    with its mu, sigma and weight in the legend. The fitted pdf is rescaled to
    counts per bin with  counts = N * bin_width * pdf.
    """
    fc = cfg.figures
    colors = plt.cm.tab10(np.arange(10))
    fig, axes = plt.subplots(len(order), 1, squeeze=False, constrained_layout=True,
                             figsize=(fc.width, fc.height_per_panel * len(order)))

    for i, sp in enumerate(order):
        ax = axes[i, 0]
        r = results[sp]
        k, data, samples, x = r["k"], r["data"], r["samples"], r["x_plot"]

        # Histogram in counts per bin. The pdf is converted to the same units:
        # counts = N * bin_width * pdf
        edges = np.arange(np.floor(data.min() / fc.bin_width) * fc.bin_width,
                          np.ceil(data.max() / fc.bin_width) * fc.bin_width + fc.bin_width,
                          fc.bin_width)
        scale = len(data) * fc.bin_width
        ax.hist(data, bins=edges, edgecolor="black", color="steelblue", alpha=0.6, label="Data")

        # 1-sigma band: standard deviation of the curves of random posterior samples
        idx = rng.choice(len(samples), min(fc.n_band_curves, len(samples)), replace=False)
        curves = np.array([scale * mixture_pdf(t, x) for t in samples[idx]])
        band = curves.std(axis=0)
        fit = scale * mixture_pdf(r["theta_med"], x)

        mu_label = ", ".join(f"$\\mu_{j + 1}$={r['mu_med'][j]:.0f}K" for j in range(k))
        ax.plot(x, fit, "k", lw=2.5, label=f"Fit: {mu_label}")
        ax.fill_between(x, np.clip(fit - band, 0, None), fit + band, color="k", alpha=0.1)

        # Individual components (already weighted)
        for j in range(k):
            col = colors[j % 10]
            comp = scale * component_pdf(x, r["mu_med"][j], r["sigma_med"][j], r["w_med"][j])
            ax.plot(x, comp, "--", lw=2, color=col,
                    label=(f"Gaussian {j + 1}: $\\mu$={r['mu_med'][j]:.0f} K, "
                           f"$\\sigma$={r['sigma_med'][j]:.0f} K, $\\omega$={r['w_med'][j]:.2f}"))
            ax.fill_between(x, comp, color=col, alpha=0.03)

        ax.set_title(sp)
        ax.set_ylabel("Frequency")
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        if i == len(order) - 1:
            ax.set_xlabel("Binding energy [K]")
        ax.legend()

    name = ("hist_gaussmixfit_" + "_".join(f"{s}k{results[s]['k']}" for s in order)
            + cfg.tag_suffix)
    save_figure(fig, cfg, name)
    _finish(fig, cfg)


def plot_corner(r: dict, cfg):
    """Corner plot of the posterior of one species.

    Shows the 1-D marginal distributions and the 2-D correlations between all
    free parameters (mu_j, sigma_j, w_1..w_{K-1}), with the 16/50/84 %
    quantiles and the posterior median marked. The last weight w_K is not
    plotted because it is not independent.
    """
    k = r["k"]
    labels = ([rf"$\mu_{j + 1}$ [K]" for j in range(k)]
              + [rf"$\sigma_{j + 1}$ [K]" for j in range(k)]
              + [rf"$w_{j + 1}$" for j in range(k - 1)])   # w_K is not independent

    fig = corner.corner(
        r["samples"], labels=labels, quantiles=[0.16, 0.5, 0.84],
        show_titles=True, title_fmt=".3g", title_kwargs={"fontsize": 12},
        label_kwargs={"fontsize": 16}, truths=r["theta_med"], color="steelblue",
        plot_datapoints=False, fill_contours=True, bins=40, smooth=1.0)
    fig.suptitle(f"{r['species']} (k={k})", fontsize=16)
    save_figure(fig, cfg, f"corner_gaussmixfit_{r['species']}_k{k}{cfg.tag_suffix}")
    _finish(fig, cfg)


def plot_traces(r: dict, cfg):
    """Trace of every walker for every parameter, to check convergence
    visually. The red dashed line marks the end of the burn-in; after it the
    walkers should look like stationary noise."""
    chain = r["sampler"].get_chain()        # (steps, walkers, ndim)
    ndim = chain.shape[2]
    fig, axes = plt.subplots(ndim, 1, figsize=(8, 1.6 * ndim), sharex=True,
                             constrained_layout=True)
    for i in range(ndim):
        axes[i].plot(chain[:, :, i], lw=0.3, alpha=0.4)
        axes[i].axvline(cfg.mcmc.burn_in, color="r", ls="--")
    axes[-1].set_xlabel("Step")
    axes[0].set_title(r["species"])
    save_figure(fig, cfg, f"traces_gaussmixfit_{r['species']}_k{r['k']}{cfg.tag_suffix}")
    _finish(fig, cfg)


def plot_bic(tables: dict, order: list, cfg):
    """Plot BIC versus number of Gaussians K, one panel per species, with
    the minimum (preferred K) circled in red."""
    fig, axes = plt.subplots(1, len(order), figsize=(cfg.figures.width, 4.5),
                             constrained_layout=True)
    for ax, sp in zip(np.atleast_1d(axes), order):
        d = tables[sp]
        best = d.loc[d["bic"].idxmin()]
        ax.plot(d["k"], d["bic"], "o-", lw=2, ms=7, color="steelblue", label="BIC")
        ax.plot(best["k"], best["bic"], "o", ms=13, mfc="none", mec="r", mew=2, label="Minimum")
        ax.set_title(sp)
        ax.set_xlabel("Number of Gaussians $k$")
        ax.set_ylabel("BIC")
        ax.set_xticks(d["k"])
        ax.legend()
    save_figure(fig, cfg, f"bic_vs_k_{'_'.join(order)}{cfg.tag_suffix}")
    _finish(fig, cfg)
