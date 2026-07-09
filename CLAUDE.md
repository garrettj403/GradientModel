# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A single-module Python package (`gradientmodel.py`, published to PyPI as `gradientmodel`) that calculates the surface impedance of rough metal surfaces using the Gradient Model (Gold & Helmreich 2017), implemented via Grujic's 2018 closed-form solution. Used to generate impedance boundary values for HFSS electromagnetic simulations.

## Commands

- Lint: `flake8 .` (config in `.flake8`: max line length 120; this is the only CI check — see `.github/workflows/linter.yml`)
- Install for development: `pip install -e .` (or `pip install -e ".[examples]"` for matplotlib)
- There are currently no tests, despite pytest being listed in `extras_require['tests']`.

## Architecture

Everything lives in `gradientmodel.py` (~200 lines):

- `mag_field()` / `surface_impedance()` — the core physics, implementing specific numbered equations from Grujic 2018 (comments cite equation numbers, e.g. "Eqn 31"). They use `mpmath.hyp2f1` / `hyp3f2`, which are not vectorized, so each function has explicit branches for scalar vs. array `x` or `f` with Python loops. `x` and `f` cannot both be arrays.
- `rough_properties()` — wraps `surface_impedance()` to derive effective conductivity and permeability (the quantities HFSS wants).
- `waveguide_propagation()` — equivalent-circuit model for rectangular waveguide loss/propagation (from Lomakin 2018).

Conventions: all quantities in SI units (Hz, m, S/m); `sigma0=5.8e7` (copper) is the default conductivity everywhere.

`examples/` contains Jupyter notebooks (waveguide examples for WR-28 and WR-3.0, plus a reproduction of Grujic 2018) that generate the PNGs in `examples/results/` and the polynomial fits pasted into the README for HFSS.

## Releases

Version is set in `setup.py`; changelog is `CHANGES.md`.
