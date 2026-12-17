# Gaussian_Mixture_MCMC_Fitting — Gaussian-mixture modelling of molecular binding-energy distributions using MCMC sampling

MCMC-based analysis of the binding-energy distributions of **HNC** and **HCN** using mixtures of Gaussian components.

---

## What is this?

This project provides a Bayesian statistical framework for analysing **molecular binding-energy distributions** using Gaussian mixture models and Markov Chain Monte Carlo (MCMC) sampling. The method characterises the underlying distributions by estimating the means, standard deviations, and relative weights of their Gaussian components, together with their associated uncertainties. It also incorporates model selection criteria (BIC) to assess the appropriate number of components required to describe each distribution. The framework provides statistical characterisation and visualisation tools that can be applied to different molecular species and binding-energy datasets.

| | Description |
|---|---|
| **Input** | Excel files containing binding energies for HNC and HCN |
| **Input column** | `E_bind_ZPE_kJmol` (binding energy in kJ/mol) |
| **Model** | Mixture of \(K\) Gaussian components |
| **Inference** | Markov chain Monte Carlo (MCMC) |
| **Output** | Fitted distributions, posterior corner plots, parameter tables and optional BIC/AIC model comparison |

The script converts the binding energies from kJ/mol to K before fitting.

---

## 1. Requirements

- Python 3.10 or later (recommended)
- The Python packages listed in `requirements.txt`
- Input Excel files in the expected format

Main Python packages: NumPy, pandas, Matplotlib, SciPy, `emcee`, `corner` and openpyxl.

---

## 2. Installation

```bash
# Clone the repository
git clone <REPOSITORY_URL>
cd Gaussian_Mixture_HNC_HCN

# (Optional) Create and activate a virtual environment
python -m venv .venv
source .venv/bin/activate       # Linux / macOS
# .venv\\Scripts\\activate      # Windows

# Install dependencies
python -m pip install -r requirements.txt
```

---

## 3. Repository layout

```text
Gaussian_Mixture_HNC_HCN/
├── gaussian_mixture_hnc_hcn.py   # Main analysis script
├── requirements.txt              # Python dependencies
├── README.md                     # Project documentation
├── .gitignore                    # Files excluded from Git
├── data/                         # Input Excel files (not necessarily tracked)
└── output/                       # Generated figures and tables
```

The input and output directories are configured in the Python script. The original working paths must be replaced with paths appropriate for your computer.

---

## 4. Quick start

First, check the configuration section in `gaussian_mixture_hnc_hcn.py`. In particular, set `DATA_DIRS` and `OUTPUT_DIR` to the correct locations.

Then run:

```bash
python gaussian_mixture_hnc_hcn.py
```

The main routine loads the HNC and HCN data, runs the MCMC fits, generates the fit plots and corner plots, and displays the optional trace plots.

---

## 5. Input data

The script expects one Excel file per species. With the default value `NUM_OX_CLOSE = 6`, the expected filenames are:

```text
binding_energies_HNC_combined_neig_6.xlsx
binding_energies_HCN_combined_neig_6.xlsx
```

Each Excel file must contain the column:

```text
E_bind_ZPE_kJmol
```

The values in this column are interpreted as binding energies in kJ/mol and converted to K using:

```python
KJMOL_TO_K = 120.27
```

To use a different number of neighbouring oxygen atoms, change `NUM_OX_CLOSE` consistently with the filenames of your input files.

> Input datasets are not included by default. Make sure you have permission to share any data before adding them to a public repository.

---

## 6. Analysis workflow

### 6.1 Load and prepare the data

`load_data(species)` reads the Excel file corresponding to the selected species, extracts the binding-energy column and converts the values from kJ/mol to K.

### 6.2 Define the Gaussian-mixture model

The probability density is

\[
p(E) = \sum_{j=1}^{K} w_j\,\mathcal{N}(E\mid\mu_j,\sigma_j),
\qquad \sum_{j=1}^{K} w_j = 1.
\]

where:

- \(\mu_j\) is the mean of Gaussian component \(j\);
- \(\sigma_j\) is its standard deviation;
- \(w_j\) is its mixture weight.

The implementation samples \(3K-1\) free parameters: the \(K\) means, the \(K\) standard deviations and the first \(K-1\) weights. The last weight is calculated as

\[
w_K = 1 - \sum_{j=1}^{K-1} w_j.
\]

Uniform priors are applied within the data range. The means are constrained to be ordered (\(\mu_1 < \mu_2 < \dots < \mu_K\)) to avoid label switching.

### 6.3 Run the MCMC fit

`fit_species(species)` runs the MCMC analysis for one species using `emcee`.

The default configuration is:

| Parameter | Default | Description |
|---|---:|---|
| `N_WALKERS` | 64 | Number of walkers |
| `N_STEPS` | 40000 | Steps per walker |
| `BURN_IN` | 3000 | Initial steps discarded |
| `THIN` | 10 | Keep one sample every 10 steps |
| `N_GAUSSIANS` | HNC: 3; HCN: 2 | Number of Gaussian components |

The script reports the mean acceptance fraction and autocorrelation-time diagnostics. These diagnostics should be inspected when assessing convergence.

The random-number generator is initialized without a fixed seed. Independent runs therefore use different random sequences and can produce different MCMC trajectories and posterior summaries. The data and statistical model remain unchanged.

### 6.4 Generate figures

`plot_fits(results)` generates a histogram for each species, the median Gaussian-mixture fit, a posterior 1σ band and the individual weighted Gaussian components.

`plot_corner(result)` generates a corner plot showing the one-dimensional posterior distributions and two-dimensional parameter correlations.

`plot_traces(result)` displays the MCMC traces to help inspect the sampling behaviour.

Figures are saved in both PDF and PNG formats in `OUTPUT_DIR`.

### 6.5 Export parameter tables

`save_parameter_tables(results)` creates Excel (`.xlsx`) and text (`.dat`) tables containing, for each Gaussian component:

- Mean, \(\mu\), in K.
- Standard deviation, \(\sigma\), in K.
- Mixture weight, \(w\).
- Gaussian peak amplitude in histogram counts per bin.

The call to this function is currently commented out in `main()`. Uncomment it to generate the tables:

```python
save_parameter_tables(results)
```

### 6.6 Compare the number of Gaussian components

`run_model_selection(results)` performs a BIC/AIC comparison for values of \(K\) from 1 to `MAX_K`. The scan runs additional MCMC fits and can therefore be computationally expensive.

To run the comparison and plot the BIC values, enable the relevant call in `main()`:

```python
plot_bic(run_model_selection(results))
```

Lower BIC/AIC values indicate a preferred model among those compared. The quality of the sampling and convergence should be checked when interpreting this comparison.

---

## 7. Changing the configuration

The main settings are grouped near the beginning of `gaussian_mixture_hnc_hcn.py`.

| Variable | Default | What it controls |
|---|---:|---|
| `ENERGY_COL` | `E_bind_ZPE_kJmol` | Excel column containing binding energies |
| `KJMOL_TO_K` | `120.27` | Conversion factor from kJ/mol to K |
| `NUM_OX_CLOSE` | `6` | Number of neighbouring O atoms used in the input filenames |
| `DATA_DIRS` | Local paths | Directories containing the HNC and HCN Excel files |
| `OUTPUT_DIR` | Local path | Directory for generated figures |
| `N_GAUSSIANS` | HNC: 3; HCN: 2 | Number of Gaussian components per species |
| `N_WALKERS` | `64` | Number of MCMC walkers |
| `N_STEPS` | `40000` | Number of MCMC steps |
| `BURN_IN` | `3000` | Number of initial steps discarded |
| `THIN` | `10` | Thinning interval |
| `MAX_K` | `5` | Maximum number of components in the BIC/AIC scan |
| `BIN_WIDTH` | `500` | Histogram bin width in K |
| `USE_LATEX` | `True` | Use a local LaTeX installation for plot text |

If LaTeX is not installed, set `USE_LATEX = False`.

---

## 8. Output files

Depending on the functions enabled in `main()`, the analysis can produce:

- Histograms and Gaussian-mixture fits (`.pdf` and `.png`).
- Posterior corner plots (`.pdf` and `.png`).
- MCMC trace plots (displayed by the script).
- Parameter tables (`.xlsx` and `.dat`).
- BIC/AIC comparison tables (`.xlsx`).
- BIC-versus-\(K\) plots (`.pdf` and `.png`).

---

## 9. Notes

- MCMC convergence is not guaranteed by the number of steps alone. Inspect acceptance fractions, autocorrelation times and trace plots.
- Similar results across independent runs are a useful robustness check, but do not by themselves prove convergence.
- The BIC/AIC scan is computationally demanding because it runs additional MCMC fits for each tested value of \(K\).
- The script uses local input/output paths that must be configured before execution on another computer.
- Do not commit private datasets, machine-specific paths or generated files unless you intend to distribute them.

---

## 10. Citation

If you use this code in a scientific project or publication, please cite this repository. Add the associated paper, DOI or project reference here when available.

## Contact

Add the maintainer's name and preferred contact information here.
