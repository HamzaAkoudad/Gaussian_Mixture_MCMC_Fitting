#!/usr/bin/env python
"""Command-line entry point.

Usage:
    python run_analysis.py --config my_config.py
"""

import argparse

from gmm_mcmc.config import load_config
from gmm_mcmc.pipeline import run


def main():
    parser = argparse.ArgumentParser(
        description="Gaussian-mixture fit (MCMC, emcee) to binding-energy distributions.")
    parser.add_argument("--config", default="my_config.py",
                        help="path to the configuration file: .py, .json or .yaml "
                             "(default: my_config.py)")
    args = parser.parse_args()
    run(load_config(args.config))


if __name__ == "__main__":
    main()
