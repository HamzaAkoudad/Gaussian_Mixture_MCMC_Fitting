"""Model selection: BIC / AIC as a function of the number of Gaussians K."""

import numpy as np
import pandas as pd

from .model import log_likelihood
from .sampling import run_sampler


def bic_scan(data: np.ndarray, species: str, cfg, rng: np.random.Generator) -> pd.DataFrame:
    """Fit K = 1..max_k Gaussians and compute BIC and AIC for each K.

    For every K an MCMC is run and the maximum-posterior point of the chain
    is used as the best fit:
        BIC = -2 ln L_max + p ln N        AIC = -2 ln L_max + 2 p
    with p = 3K - 1 free parameters and N data points. Lower is better.

    Returns
    -------
    DataFrame with k, npar, lnL, bic, aic, tau_ratio (n_steps / tau_max,
    a convergence indicator) and dBIC / dAIC (difference from the best model,
    so 0 marks the preferred K).
    """
    ms = cfg.model_selection
    n = len(data)
    rows = []
    for k in range(1, ms.max_k + 1):
        print(f"\n--- {species}: K = {k} ---")
        n_par = 3 * k - 1
        sampler = run_sampler(data, k, ms.n_steps, max(32, 8 * n_par), rng)

        chain = sampler.get_chain(discard=cfg.mcmc.burn_in, flat=True)
        log_prob = sampler.get_log_prob(discard=cfg.mcmc.burn_in, flat=True)
        best = chain[np.argmax(log_prob)]
        lnL = log_likelihood(best, data, k)

        tau_max = sampler.get_autocorr_time(tol=0).max()
        print(f"   tau_max = {tau_max:.0f}, N_STEPS/tau = {ms.n_steps / tau_max:.0f}, "
              f"acceptance = {sampler.acceptance_fraction.mean():.2f}")
        rows.append(dict(k=k, npar=n_par, lnL=lnL,
                         bic=-2 * lnL + n_par * np.log(n),
                         aic=-2 * lnL + 2 * n_par,
                         tau_ratio=ms.n_steps / tau_max))

    df = pd.DataFrame(rows)
    df["dBIC"] = df["bic"] - df["bic"].min()    # 0 = best model
    df["dAIC"] = df["aic"] - df["aic"].min()
    return df


def run_model_selection(results: dict, order: list, cfg, rng: np.random.Generator) -> dict:
    """Run bic_scan for every species, print the table and the best K
    according to BIC, and save the table to an Excel file in cfg.output_dir.

    Returns
    -------
    Dictionary {species: DataFrame} with the BIC/AIC tables.
    """
    tables = {}
    for sp in order:
        data = results[sp]["data"]
        print(f"\n######## {sp} (N = {len(data)}) ########")
        df = bic_scan(data, sp, cfg, rng)
        tables[sp] = df

        print(f"\nBIC table {sp}:")
        print(df[["k", "npar", "lnL", "bic", "dBIC", "aic", "dAIC", "tau_ratio"]]
              .round(2).to_string(index=False))
        print(f"Best K according to BIC ({sp}): {int(df.loc[df['bic'].idxmin(), 'k'])}")

        path = cfg.output_dir / f"bic_gaussmixfit_{sp}{cfg.tag_suffix}.xlsx"
        df.to_excel(path, index=False)
        print(f"BIC table saved: {path}")
    return tables
