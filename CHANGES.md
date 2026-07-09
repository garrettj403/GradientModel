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
