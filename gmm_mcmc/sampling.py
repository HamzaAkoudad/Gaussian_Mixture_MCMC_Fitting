"""MCMC sampling with emcee and posterior summaries."""

import emcee
import numpy as np

from .config import MCMCConfig
from .model import log_probability


def initial_theta(data: np.ndarray, k: int) -> np.ndarray:
    """Simple starting point for the MCMC, valid for any k:
        mu    : equally spaced percentiles of the data (k=3 -> 17th, 50th, 83rd)
        sigma : standard deviation of the data divided by k
        w     : all equal (1/k); only the first k-1 are stored
    """
    mu0 = np.percentile(data, 100 * (np.arange(k) + 0.5) / k)
    sigma0 = np.full(k, data.std() / k)
    w0 = np.full(k - 1, 1.0 / k)
    return np.concatenate([mu0, sigma0, w0])


def run_sampler(data: np.ndarray, k: int, n_steps: int, n_walkers: int,
                rng: np.random.Generator):
    """Run emcee for a mixture of k Gaussians.

    The walkers start in a small cloud (1 % relative scatter) around
    initial_theta(data, k) and sample log_probability for n_steps steps.
    Used both for the final fit and for the BIC scan.

    The random numbers of the initial cloud and of the sampler itself are both
    derived from `rng`, so a seeded `rng` makes the run reproducible.

    Returns
    -------
    The emcee.EnsembleSampler after the run (chain, acceptance, etc.).
    """
    data_min, data_max = data.min(), data.max()
    theta0 = initial_theta(data, k)
    p0 = theta0 * (1 + 1e-2 * rng.standard_normal((n_walkers, len(theta0))))

    sampler = emcee.EnsembleSampler(n_walkers, len(theta0), log_probability,
                                    args=(data, data_min, data_max, k))
    sampler.random_state = np.random.RandomState(int(rng.integers(2**32))).get_state()
    sampler.run_mcmc(p0, n_steps, progress=True)
    return sampler


def fit_species(name: str, data: np.ndarray, k: int, mcmc: MCMCConfig,
                rng: np.random.Generator) -> dict:
    """Complete MCMC fit of one species.

    Steps: run the MCMC, print convergence diagnostics (acceptance fraction
    and autocorrelation time tau), discard the burn-in and thin the chain,
    rebuild the last weight sample by sample, and summarise the posterior with
    the median and the 16th/84th percentiles of mu, sigma and w.

    Returns
    -------
    Dictionary with the data, sampler, posterior samples, medians of every
    parameter (mu_med, sigma_med, w_med, theta_med) and an x grid for plotting.
    """
    sampler = run_sampler(data, k, mcmc.n_steps, mcmc.n_walkers, rng)

    # Convergence diagnostics (informative only)
    acc = sampler.acceptance_fraction.mean()
    tau = sampler.get_autocorr_time(tol=0)

    # Posterior samples, shape (n_samples, 3k-1)
    samples = sampler.get_chain(discard=mcmc.burn_in, thin=mcmc.thin, flat=True)
    mu_s = samples[:, :k]
    sigma_s = samples[:, k:2 * k]

    # Weights: rebuild w_K = 1 - sum(w_1..w_{K-1}) sample by sample, BEFORE
    # computing any statistic.
    w_s = np.ones((len(samples), k))
    if k > 1:
        w_s[:, :k - 1] = samples[:, 2 * k:]
        w_s[:, k - 1] = 1.0 - samples[:, 2 * k:].sum(axis=1)
    if np.any(w_s < 0):
        print(f"WARNING ({name}): negative weights in the posterior; check log_prior.")

    # Summary: median and 16th/84th percentiles
    mu_lo, mu_med, mu_hi = np.percentile(mu_s, [16, 50, 84], axis=0)
    sg_lo, sg_med, sg_hi = np.percentile(sigma_s, [16, 50, 84], axis=0)
    w_lo, w_med, w_hi = np.percentile(w_s, [16, 50, 84], axis=0)

    print(f"\nFinal fit {name} (K = {k}):")
    print(f"acceptance = {acc:.2f} (ideal 0.2-0.5)")
    print(f"tau_max = {tau.max():.0f}, N_STEPS/tau_max = {mcmc.n_steps / tau.max():.0f} "
          f"(rule of thumb: > 50)")
    print(f"5*tau_max = {5 * tau.max():.0f} vs burn_in = {mcmc.burn_in}")

    for j in range(k):
        print(f"  Gaussian {j + 1}: "
              f"mu = {mu_med[j]:.1f} (+{mu_hi[j] - mu_med[j]:.1f}/-{mu_med[j] - mu_lo[j]:.1f}) K | "
              f"sigma = {sg_med[j]:.1f} (+{sg_hi[j] - sg_med[j]:.1f}/-{sg_med[j] - sg_lo[j]:.1f}) K | "
              f"w = {w_med[j]:.3f} (+{w_hi[j] - w_med[j]:.3f}/-{w_med[j] - w_lo[j]:.3f})")

    return dict(
        species=name, k=k, data=data, sampler=sampler, samples=samples,
        sigma_samples=sigma_s, w_samples=w_s,
        mu_med=mu_med, sigma_med=sg_med, w_med=w_med,
        theta_med=np.concatenate([mu_med, sg_med, w_med[:k - 1]]),
        x_plot=np.linspace(data.min(), data.max(), 500),
    )
