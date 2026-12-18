"""Input of the binding energies."""

from pathlib import Path

import numpy as np
import pandas as pd


def load_data(path, energy_column: str, unit_conversion: float) -> np.ndarray:
    """Load the binding energies of one species and convert them.

    Reads an Excel (.xlsx/.xls) or CSV file, takes the column `energy_column`
    and multiplies it by `unit_conversion` (e.g. 120.27 for kJ/mol -> K).
    Rows with missing values are discarded with a warning.

    Returns
    -------
    1-D array with one converted binding energy per row.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"File not found: {path}")

    df = pd.read_csv(path) if path.suffix.lower() == ".csv" else pd.read_excel(path)
    if energy_column not in df.columns:
        raise KeyError(f"Column '{energy_column}' not found in {path}. "
                       f"Available columns: {list(df.columns)}")

    values = pd.to_numeric(df[energy_column], errors="coerce")
    n_bad = int(values.isna().sum())
    if n_bad:
        print(f"WARNING: {n_bad} missing/non-numeric value(s) discarded in {path.name}.")
    return (values.dropna() * unit_conversion).to_numpy()
