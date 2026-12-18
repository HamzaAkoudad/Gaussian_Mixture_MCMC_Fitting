"""Tables with the fitted parameters of every Gaussian component."""

import numpy as np
import pandas as pd


def save_parameter_tables(results: dict, order: list, cfg):
    """Save one table per species (.xlsx and .dat) in cfg.output_dir.

    For every Gaussian it stores mu, sigma, and
      - w         : weight (fraction of the mixture, dimensionless, sums to 1)
      - amplitude : peak height in counts per bin (same scale as the histogram)
                    A_j = N * bin_width * w_j / (sigma_j * sqrt(2*pi))
    The amplitude is computed sample by sample and its median is reported.
    """
    for sp in order:
        r = results[sp]
        k = r["k"]
        scale = len(r["data"]) * cfg.figures.bin_width
        amp_s = scale * r["w_samples"] / (r["sigma_samples"] * np.sqrt(2 * np.pi))
        amp_med = np.percentile(amp_s, 50, axis=0)

        df = pd.DataFrame({
            "species": sp,
            "component": np.arange(1, k + 1),
            "mu_K": r["mu_med"],
            "sigma_K": r["sigma_med"],
            "w": r["w_med"],
            "amplitude_counts_per_bin": amp_med,
        })

        base = cfg.output_dir / f"amplitudes_gaussmixfit_k{k}_{sp}{cfg.tag_suffix}"
        df.to_excel(base.with_suffix(".xlsx"), index=False)
        with open(base.with_suffix(".dat"), "w") as f:
            f.write("# " + df.to_string(index=False, float_format=lambda v: f"{v:.6g}"))
        print(f"Tables saved: {base}.xlsx / .dat")
        print(df.round(3).to_string(index=False))
