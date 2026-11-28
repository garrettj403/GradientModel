v0.0.4 (unreleased)
===================

- gradientmodel:
   - ``sigma0`` can be an array with one conductivity per frequency, in
     both the ``'ode'`` and ``'closed-form'`` methods
   - add ``anomalous_surface_impedance`` and ``anomalous_conductivity``
     (Reuter-Sondheimer theory, diffuse or specular scattering, including
     relaxation) to estimate the anomalous skin effect at cryogenic
     temperatures; the effective conductivity can be passed as ``sigma0``
   - document how ``anomalous_conductivity`` compares with the
     extreme-anomalous estimate of Finger & Kerr (2008) and Garrett & Tong
     (2022), and with their measurements
   - add ``pippard_conductivity``, the extreme-anomalous estimate used by
     Finger & Kerr (2008) and Garrett & Tong (2022), to reproduce their
     theoretical values
   - fix closed-form method crashing for length-1 frequency arrays
   - raise a clear error when ``sigma0`` doesn't match the frequency array
- tests:
   - add tests for array ``sigma0`` and the anomalous skin effect
     (classical and extreme anomalous limits)
   - add tests for ``pippard_conductivity`` against Finger & Kerr (2008)
     and the Reuter-Sondheimer extreme limit
- examples:
   - add ``example-anomalous-skin-effect.ipynb``, comparing
     ``pippard_conductivity`` and ``anomalous_conductivity`` with the
     Finger & Kerr (2008) and Garrett & Tong (2022) measurements
- README: add a badge for the tests workflow

v0.0.3 (Jul 8, 2026)
====================

- gradientmodel:
   - add ODE-based surface impedance solver and make it the default
     (``method='ode'``), ~500x faster than the closed-form solution
   - keep the hypergeometric closed form available as
     ``method='closed-form'`` for cross-validation
- tests:
   - add test suite validating against figures 3, 5 and 6 from
     Grujic 2018, with reference data in ``validation/``
- examples:
   - grujic2018: fix bug where the permeability of the 1000 nm case was
     exported into all three validation data files

v0.0.2 (Oct 28, 2021)
=====================

- README:
   - added example
- examples:
   - add gold-plated wr3.0 waveguide example
- GitHub actions:
   - added linter
   - added CI testing

v0.0.1 (Apr 15, 2021)
=====================

Initial release.
