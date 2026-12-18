# Gaussian_Mixture_MCMC_Fitting

Python framework to characterise molecular binding-energy distributions with Gaussian mixture models, using MCMC sampling ([`emcee`](https://emcee.readthedocs.io)) to infer the mean, width and weight of each component together with their posterior uncertainties.

## 1. Overview

Given a set of binding energies computed for a molecular species (for example, for many adsorption configurations on a surface or an ice model), the code fits the distribution with a mixture of $K$ Gaussian components. The parameters and their uncertainties are obtained by sampling the posterior distribution with the ensemble sampler `emcee`.

The workflow is not tied to any particular molecule. Each dataset is declared in a configuration file (name, input file and number of components), so other species and datasets can be analysed without editing the source code. HNC and HCN are used as the working example in `config.example.py`.

## 2. Scientific background and objectives

Computed binding energies of a molecule on a surface are generally not described by a single value but by a distribution, which can be multimodal. Describing it as a sum of Gaussian components gives, for each component, a characteristic binding energy, a width and a relative weight. The objective of this code is to obtain these quantities with statistically meaningful uncertainties and to provide the figures and tables needed to report them.

> **To be completed by the authors:** scientific context of the datasets, how the binding energies are computed, and references. No references are included here on purpose.

## 3. Methodology

**Model.** The distribution is modelled as

$$p(E) = \sum_{j=1}^{K} w_j\,\mathcal{N}(E \mid \mu_j,\sigma_j), \qquad \sum_{j=1}^{K} w_j = 1,$$

with mean $\mu_j$, standard deviation $\sigma_j$ and weight $w_j$ for each component. The parameter vector is $\theta = [\mu_1..\mu_K,\ \sigma_1..\sigma_K,\ w_1..w_{K-1}]$, i.e. $3K-1$ free parameters; the last weight is $w_K = 1 - \sum_{j<K} w_j$.

**Likelihood.** Unbinned likelihood of the individual data points, evaluated in log-space with `logsumexp`. The histogram is used only for visualisation.

**Priors.** Uniform, with the following bounds (everything outside has zero probability):

- $\mu_j \in [E_\mathrm{min}, E_\mathrm{max}]$ (range of the data);
- $0 < \sigma_j < E_\mathrm{max} - E_\mathrm{min}$;
- $0 \le w_j \le 1$ for every weight, including $w_K$;
- $\mu_1 < \mu_2 < \dots < \mu_K$ (avoids label switching).

**Sampling.** `emcee.EnsembleSampler` with its default move. Walkers start in a small cloud (1 % relative scatter) around a simple initial point: means at equally spaced percentiles of the data, $\sigma = \mathrm{std}(\text{data})/K$ and equal weights. The first `burn_in` steps are discarded and the chain is thinned by `thin`.

**Summaries.** Median and 16th/84th percentiles of the marginal posteriors of $\mu_j$, $\sigma_j$ and $w_j$. The last weight is rebuilt sample by sample before computing statistics.

## 4. Main features

- MCMC fit (`emcee`) of a Gaussian mixture with any number of components $K$, for any number of species.
- Posterior medians and 16/84 % intervals.
- Histogram with the median fit, a 1-sigma band and the individual weighted components.
- Corner plots of the posterior.
- Convergence information printed to screen: acceptance fraction and integrated autocorrelation time.
- Optional trace plots, parameter tables and BIC/AIC scan over $K$ (section 12).
- Species, input files, $K$, MCMC settings and figure settings defined in a configuration file (Python, JSON or YAML).

## 5. Repository structure

```text
Gaussian_Mixture_MCMC_Fitting/
├── README.md
├── requirements.txt
├── config.example.py       # copy to my_config.py and edit (.json/.yaml also accepted)
├── run_analysis.py         # command-line entry point
├── gmm_mcmc/
│   ├── config.py           # YAML -> validated configuration
│   ├── data.py             # load_data
│   ├── model.py            # mixture pdf, log-likelihood, log-prior, log-posterior
│   ├── sampling.py         # initial point, emcee run, posterior summary
│   ├── model_selection.py  # BIC/AIC scan (optional)
│   ├── plotting.py         # fit, corner, trace and BIC figures
│   ├── tables.py           # parameter tables (optional)
│   └── pipeline.py         # full workflow
└── data/                   # place your input files here (not tracked by default)
```

## 6. Requirements

- Python 3 (the minimum tested version is **to be confirmed**).
- `numpy`, `scipy`, `pandas`, `matplotlib`, `emcee`, `corner`, `openpyxl` (reading/writing `.xlsx`), `tqdm` (progress bar).
- Optional: a LaTeX installation (`latex`, `dvipng`, `ghostscript`) if `figures.use_latex = True`.

Tested library versions: **to be completed**.

## 7. Installation

```bash
git clone <REPOSITORY_URL>
cd Gaussian_Mixture_MCMC_Fitting

python -m venv .venv
source .venv/bin/activate          # Linux / macOS
# .venv\Scripts\activate           # Windows

python -m pip install -r requirements.txt
```

## 8. Input data

One file per species, in Excel (`.xlsx`/`.xls`) or CSV format. Each file must contain a column (name set in `data.energy_column`) with **one binding energy per row**.

- The values are multiplied by `data.unit_conversion` before fitting. The code assumes that the converted energies are in **kelvin**, because plots and tables are labelled in K. For kJ/mol input use `120.27`; for values already in K use `1.0`.
- Rows with missing or non-numeric values are discarded with a warning.
- The file name is free: it is given explicitly for each species in the configuration.

Input datasets are not included. Make sure you are allowed to share any data before adding it to a public repository.

## 9. Configuration and new species

Copy `config.example.py` to `my_config.py` and edit it. The file defines a dictionary named `CONFIG`; keys are written below as `section.key`. A `.json` file (same structure, `null` instead of `None`) or a `.yaml` file (requires `pyyaml`) can be used instead. Relative paths are resolved with respect to the folder containing the configuration file.

| Key | Meaning |
|---|---|
| `species[].name` | Label used in plots, tables and file names (panel order = list order) |
| `species[].input_file` | Excel/CSV file with the binding energies |
| `species[].n_gaussians` | Number of components $K$ for that species |
| `data.energy_column` | Column with the binding energy |
| `data.unit_conversion` | Factor applied to the input values (to obtain K) |
| `data.dataset_tag` | Optional text appended to output file names |
| `output_dir` | Folder for all outputs (figures and tables) |
| `mcmc.n_walkers`, `n_steps`, `burn_in`, `thin` | MCMC settings |
| `mcmc.seed` | Integer for a reproducible run; `None` for a different run each time |
| `model_selection.max_k`, `n_steps` | Settings of the BIC/AIC scan |
| `figures.bin_width` | Histogram bin width, in K |
| `figures.width`, `height_per_panel`, `dpi`, `n_band_curves` | Figure settings |
| `figures.use_latex` | Real LaTeX text (`True`) or matplotlib mathtext (`False`) |
| `figures.show` | Open figure windows (`False` for servers; figures are still saved) |
| `run.*` | Which optional outputs to produce (section 10) |

**To analyse a new species**, add an entry to `species`:

```python
"species": [
    {"name": "MY_MOLECULE", "input_file": "data/my_binding_energies.xlsx", "n_gaussians": 2},
],
```

The number of components should be justified, for example with the BIC/AIC scan (section 12). The configuration is validated on loading; in particular `n_walkers` must be at least $2(3K-1)$, as required by `emcee`.

## 10. Running the analysis

```bash
python run_analysis.py --config my_config.py
```

Always executed: fit of every species and the main fit figure. Controlled by the `run` section of the configuration:

| Option | Default | Effect |
|---|---|---|
| `corner_plots` | `True` | Corner plot of every species |
| `parameter_tables` | `False` | Table of $\mu$, $\sigma$, $w$ and amplitude per component |
| `model_selection` | `False` | BIC/AIC scan (slow: `max_k` MCMC runs per species) |
| `trace_plots` | `False` | Trace plots of all walkers |

The runtime grows with `mcmc.n_steps`, the number of species and, for the optional scan, with `model_selection.max_k`.

## 11. Outputs

All files are written to `output_dir`; `<tag>` is `_<dataset_tag>` if one is set.

| File | When | Content |
|---|---|---|
| `hist_gaussmixfit_<SP>k<K>_..<tag>.pdf/.png` | always | One panel per species: histogram, median fit, 1-sigma band, components |
| `corner_gaussmixfit_<SP>_k<K><tag>.pdf/.png` | `corner_plots` | Posterior marginals and correlations ($w_K$ is not shown: it is not independent) |
| `amplitudes_gaussmixfit_k<K>_<SP><tag>.xlsx/.dat` | `parameter_tables` | `mu_K`, `sigma_K`, `w`, `amplitude_counts_per_bin` of each component (posterior medians) |
| `bic_gaussmixfit_<SP><tag>.xlsx`, `bic_vs_k_<...><tag>.pdf/.png` | `model_selection` | BIC/AIC table and BIC-versus-$K$ plot |
| `traces_gaussmixfit_<SP>_k<K><tag>.pdf/.png` | `trace_plots` | Walker traces with the end of the burn-in marked |

The amplitude is the peak height in histogram counts per bin, $A_j = N\,\Delta E\,w_j/(\sigma_j\sqrt{2\pi})$, with $\Delta E$ = `figures.bin_width`; it is computed sample by sample and its median is reported. The 1-sigma band is the standard deviation of the mixture curves of up to `n_band_curves` random posterior samples, whereas the plotted fit uses the posterior medians.

The console also reports, for every species, the acceptance fraction, $\tau_\mathrm{max}$, `n_steps/τ_max` and $5\tau_\mathrm{max}$ compared with `burn_in`, and the median (+/−) of every parameter.

## 12. Optional model selection (BIC/AIC)

Enabled with `run.model_selection = True`. For $K = 1,\dots,$ `max_k`, an MCMC run is performed and the sample with the highest posterior probability in the chain is taken as the best fit:

$$\mathrm{BIC} = -2\ln\mathcal{L}_\mathrm{max} + p\ln N, \qquad \mathrm{AIC} = -2\ln\mathcal{L}_\mathrm{max} + 2p,$$

with $p = 3K-1$ free parameters and $N$ data points. Lower values are preferred. The table also reports $\Delta$BIC, $\Delta$AIC and `n_steps/τ_max` as a convergence indicator. Each scan run uses `model_selection.n_steps`, the burn-in of the main fit (without thinning) and $\max(32, 8p)$ walkers.

## 13. Reproducibility

- Set `mcmc.seed` to an integer to make a run reproducible: the seed controls the initial walker positions, the `emcee` sampler and the random posterior samples used for the band. With `seed = None` every run is different.
- Record the library versions and the configuration file used for each result.
- Check the printed diagnostics (acceptance fraction, autocorrelation time) and, if needed, the trace plots before interpreting results. They are informative only; no automatic convergence test is applied.
- Agreement between independent runs is a useful robustness check but does not prove convergence.

## 14. Limitations and assumptions

- Components are assumed to be Gaussian and $K$ is fixed by the user.
- Data points are treated as independent and equally weighted; individual uncertainties are not modelled.
- Priors are uniform and bounded by the range of the data.
- BIC/AIC use the highest-posterior sample of a finite chain as an estimate of the maximum likelihood.
- The fitted and plotted energies are assumed to be in K (see section 8).
- Only the first (single) column of binding energies of each file is analysed.

## 15. Citation

> **To be completed:** associated paper, DOI/arXiv or software citation. Until then, please cite this repository.

## 16. License

> **To be completed:** no license has been chosen yet.
