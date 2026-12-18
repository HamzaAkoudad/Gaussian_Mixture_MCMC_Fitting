"""Gaussian-mixture model, priors and posterior.

    p(E) = sum_{j=1..K} w_j * Normal(E | mu_j, sigma_j),      sum_j w_j = 1

Parameter vector (3K - 1 free parameters):

    theta = [mu_1..mu_K,  sigma_1..sigma_K,  w_1..w_{K-1}]

The last weight is not free: w_K = 1 - sum(w_1..w_{K-1}).

Priors (all uniform)
    mu_j    in [E_min, E_max]            (range of the data)
    sigma_j in (0, E_max - E_min)
    w_j     in [0, 1]    (including w_K)
    mu_1 < mu_2 < ... < mu_K             (avoids label switching)
"""

import numpy as np
from scipy.special import logsumexp


def unpack(theta: np.ndarray, k: int):
    """Split the parameter vector into means, widths and weights.

    theta = [mu_1..mu_k, sigma_1..sigma_k, w_1..w_{k-1}]. Only k-1 weights are
    stored; the last one is obtained as w_k = 1 - sum(w_1..w_{k-1}) so that the
    weights always add up to 1.

    Returns
    -------
    (mu, sigma, w) : three arrays of length k.
    """
    mu = theta[:k]
    sigma = theta[k:2 * k]
    w_free = theta[2 * k:3 * k - 1]
    w = np.append(w_free, 1.0 - w_free.sum())
    return mu, sigma, w


def n_gaussians(theta: np.ndarray) -> int:
    """Infer the number of Gaussians k from the length of theta (len = 3k - 1)."""
    return (len(theta) + 1) // 3


def component_pdf(x, mu, sigma, w):
    """Density of ONE Gaussian component, already multiplied by its weight:
    w * Normal(x | mu, sigma). Used to draw each component separately."""
    return w * np.exp(-0.5 * ((x - mu) / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi))


def mixture_pdf(theta: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Density of the full mixture evaluated at x: the sum of all weighted
    Gaussian components defined by theta."""
    mu, sigma, w = unpack(theta, n_gaussians(theta))
    return sum(component_pdf(x, mu[j], sigma[j], w[j]) for j in range(len(mu)))


def log_likelihood(theta: np.ndarray, data: np.ndarray, k: int) -> float:
    """Log-likelihood of the data under a mixture of k Gaussians.

        ln L = sum_i ln( sum_j w_j * Normal(data_i | mu_j, sigma_j) )

    The inner sum is evaluated in log-space with logsumexp for numerical
    stability. Returns -inf if any sigma <= 0 or any weight is outside [0, 1].
    """
    mu, sigma, w = unpack(theta, k)
    if np.any(sigma <= 0) or np.any(w < 0) or np.any(w > 1):
        return -np.inf

    # log_comp[j, i] = ln(w_j) + ln Normal(data_i | mu_j, sigma_j)
    log_comp = (np.log(w + 1e-300)[:, None]
                - 0.5 * ((data[None, :] - mu[:, None]) / sigma[:, None]) ** 2
                - np.log(sigma)[:, None]
                - 0.5 * np.log(2 * np.pi))
    return np.sum(logsumexp(log_comp, axis=0))


def log_prior(theta: np.ndarray, data_min: float, data_max: float, k: int) -> float:
    """Log of the (uniform) prior. Returns 0 inside the allowed region and
    -inf outside it. The allowed region is:
        - mu_j inside the range of the data [data_min, data_max]
        - 0 < sigma_j < (data_max - data_min)
        - 0 <= w_j <= 1 for every weight, including the last one (w_k)
        - mu_1 < mu_2 < ... < mu_k  (fixed ordering, avoids label switching)
    """
    mu, sigma, w = unpack(theta, k)
    span = data_max - data_min

    if np.any(mu < data_min) or np.any(mu > data_max):
        return -np.inf
    if np.any(sigma <= 0.0) or np.any(sigma >= span):
        return -np.inf
    if np.any(w < 0.0) or np.any(w > 1.0):
        return -np.inf
    if k > 1 and np.any(np.diff(mu) <= 0):      # enforce mu_1 < mu_2 < ... < mu_k
        return -np.inf
    return 0.0


def log_probability(theta, data, data_min, data_max, k) -> float:
    """Log-posterior (up to a constant) = log_prior + log_likelihood.
    This is the function that emcee samples. If the prior is -inf the
    likelihood is not evaluated."""
    lp = log_prior(theta, data_min, data_max, k)
    return lp + log_likelihood(theta, data, k) if np.isfinite(lp) else -np.inf
