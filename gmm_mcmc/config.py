"""Configuration file -> validated dataclasses.

The configuration can be a Python file defining a dictionary named CONFIG
(no extra dependencies), a JSON file, or a YAML file (needs pyyaml).
Relative paths are resolved with respect to the folder that contains the
configuration file.
"""

import json
import runpy
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional


@dataclass
class SpeciesConfig:
    name: str            # label used in plots, tables and file names
    input_file: Path     # .xlsx or .csv file with the binding energies
    n_gaussians: int     # number of Gaussian components K


@dataclass
class MCMCConfig:
    n_walkers: int = 64
    n_steps: int = 40000
    burn_in: int = 3000
    thin: int = 10
    seed: Optional[int] = None   # None -> different random numbers each run


@dataclass
class ModelSelectionConfig:
    max_k: int = 5               # test K = 1 .. max_k
    n_steps: int = 40000         # MCMC steps for every K of the scan


@dataclass
class FigureConfig:
    bin_width: float = 500.0     # histogram bin width (same unit as the fitted energies, K)
    width: float = 8.0           # inches
    height_per_panel: float = 5.0
    dpi: int = 600
    n_band_curves: int = 500     # posterior curves used for the 1-sigma band
    use_latex: bool = True       # True needs latex, dvipng and ghostscript
    show: bool = True            # False: do not open windows (figures are still saved)


@dataclass
class RunConfig:
    corner_plots: bool = True
    parameter_tables: bool = False
    model_selection: bool = False    # slow: max_k MCMC runs per species
    trace_plots: bool = False


@dataclass
class Config:
    species: List[SpeciesConfig]
    energy_column: str
    unit_conversion: float
    dataset_tag: str
    output_dir: Path
    mcmc: MCMCConfig = field(default_factory=MCMCConfig)
    model_selection: ModelSelectionConfig = field(default_factory=ModelSelectionConfig)
    figures: FigureConfig = field(default_factory=FigureConfig)
    run: RunConfig = field(default_factory=RunConfig)

    @property
    def tag_suffix(self) -> str:
        """'_<dataset_tag>' for use in file names ('' if no tag is set)."""
        return f"_{self.dataset_tag}" if self.dataset_tag else ""


def _section(cls, raw, name):
    try:
        return cls(**(raw or {}))
    except TypeError as err:
        raise ValueError(f"Invalid entry in section '{name}': {err}") from None


def _read_raw(path: Path) -> dict:
    """Read the raw configuration dictionary from a .py, .json or .yaml file."""
    suffix = path.suffix.lower()
    if suffix == ".py":
        namespace = runpy.run_path(str(path))
        if "CONFIG" not in namespace:
            raise ValueError(f"{path} must define a dictionary named CONFIG.")
        return namespace["CONFIG"] or {}
    if suffix == ".json":
        with open(path, "r", encoding="utf-8") as f:
            return json.load(f) or {}
    if suffix in (".yaml", ".yml"):
        try:
            import yaml
        except ImportError:
            raise ImportError("Reading YAML files needs the 'pyyaml' package; "
                              "use a .py or .json configuration instead.") from None
        with open(path, "r", encoding="utf-8") as f:
            return yaml.safe_load(f) or {}
    raise ValueError(f"Unsupported configuration format '{suffix}' (use .py, .json or .yaml).")


def load_config(path) -> Config:
    """Read and validate a configuration file (.py, .json or .yaml)."""
    path = Path(path)
    raw = _read_raw(path)
    base = path.resolve().parent

    def resolve(p) -> Path:
        p = Path(p).expanduser()
        return p if p.is_absolute() else base / p

    if not raw.get("species"):
        raise ValueError("The configuration must define a non-empty 'species' list.")
    species = []
    for s in raw["species"]:
        missing = {"name", "input_file", "n_gaussians"} - set(s)
        if missing:
            raise ValueError(f"Species entry {s} is missing: {sorted(missing)}")
        species.append(SpeciesConfig(str(s["name"]), resolve(s["input_file"]),
                                     int(s["n_gaussians"])))
    names = [s.name for s in species]
    if len(set(names)) != len(names):
        raise ValueError(f"Species names must be unique: {names}")

    data = raw.get("data") or {}
    for key in ("energy_column", "unit_conversion"):
        if key not in data:
            raise ValueError(f"Missing 'data.{key}' in the configuration.")

    cfg = Config(
        species=species,
        energy_column=str(data["energy_column"]),
        unit_conversion=float(data["unit_conversion"]),
        dataset_tag=str(data.get("dataset_tag", "") or ""),
        output_dir=resolve(raw.get("output_dir", "output")),
        mcmc=_section(MCMCConfig, raw.get("mcmc"), "mcmc"),
        model_selection=_section(ModelSelectionConfig, raw.get("model_selection"),
                                 "model_selection"),
        figures=_section(FigureConfig, raw.get("figures"), "figures"),
        run=_section(RunConfig, raw.get("run"), "run"),
    )

    # Sanity checks
    if cfg.mcmc.burn_in >= cfg.mcmc.n_steps:
        raise ValueError("mcmc.burn_in must be smaller than mcmc.n_steps.")
    if cfg.model_selection.max_k < 1:
        raise ValueError("model_selection.max_k must be >= 1.")
    for sp in cfg.species:
        if sp.n_gaussians < 1:
            raise ValueError(f"{sp.name}: n_gaussians must be >= 1.")
        ndim = 3 * sp.n_gaussians - 1
        if cfg.mcmc.n_walkers < 2 * ndim:
            raise ValueError(f"{sp.name}: emcee needs n_walkers >= 2 * (3K - 1) = {2 * ndim}.")
    return cfg
