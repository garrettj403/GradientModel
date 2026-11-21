Gradient Model
==============

[![PyPI version](https://badge.fury.io/py/gradientmodel.svg)](https://badge.fury.io/py/gradientmodel)
[![flake8](https://github.com/garrettj403/GradientModel/actions/workflows/linter.yml/badge.svg)](https://github.com/garrettj403/GradientModel/actions/workflows/linter.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.5608414.svg)](https://doi.org/10.5281/zenodo.5608414)

*Calculate the surface impedance of a rough metal surface using the Gradient Model (GM)*

Example: Surface Impedance of Gold
----------------------------------

Surface impedance of gold (conductivity: 4.1e7 S/m) between 280 GHz and 360 GHz:

<p align="center">
<img src="https://raw.githubusercontent.com/garrettj403/GradientModel/main/examples/results/wr3p0-surface-impdance-300k.png" width="800">
</p>

To use these results in HFSS, select `Assign boundary > Impedance...` and then copy/paste these values into the dialog box:

```
50 nm surface roughness:
   Real:       -1.6644e-25 * Freq^2 + 5.1199e-13 * Freq^1 + 6.1107e-02
   Imaginary:  -3.4813e-25 * Freq^2 + 2.2603e-12 * Freq^1 + 7.2291e-02
   ur:         -1.3448e-23 * Freq^2 + 5.0514e-11 * Freq^1 + 3.9464e+00

75 nm surface roughness:
   Real:       -1.5186e-25 * Freq^2 + 6.0379e-13 * Freq^1 + 5.8012e-02
   Imaginary:  -4.5447e-25 * Freq^2 + 3.0960e-12 * Freq^1 + 7.9819e-02
   ur:         -2.5105e-23 * Freq^2 + 9.6127e-11 * Freq^1 + 5.8256e+00

100 nm surface roughness:
   Real:       -1.4427e-25 * Freq^2 + 7.0489e-13 * Freq^1 + 5.5407e-02
   Imaginary:  -5.6445e-25 * Freq^2 + 3.8871e-12 * Freq^1 + 8.8834e-02
   ur:         -3.9840e-23 * Freq^2 + 1.5236e-10 * Freq^1 + 8.0508e+00
```

Anomalous Skin Effect
---------------------

At cryogenic temperatures the electron mean free path can be much longer than the skin depth, and the classical skin effect underestimates the loss. `anomalous_conductivity` uses Reuter-Sondheimer theory to calculate the effective conductivity that reproduces the anomalous surface resistance of a smooth metal, which can then be passed to the Gradient Model as `sigma0` (one value per frequency):

```python
import numpy as np
import gradientmodel as gm

f = np.linspace(200e9, 300e9, 101)                         # frequency [Hz]
cond_eff = gm.anomalous_conductivity(f, sigma0=100 * 5.8e7)  # RRR=100 copper
zs, cond_rough, ur_eff = gm.rough_properties(f, 100e-9, sigma0=cond_eff)
```

The mean free path defaults to the value for copper; pass `mfp` (and `vf`, the Fermi velocity) for other metals. This is an approximation: only the surface resistance is matched (in the anomalous regime the surface reactance is larger than the resistance, so `ur_eff` will be off), and the Gradient Model's local conductivity profile isn't strictly valid when the mean free path exceeds the surface roughness.

References
----------

Gradient model:

   - G. Gold and K. Helmreich, “A Physical Surface Roughness Model and Its Applications,” IEEE Trans. Microw. Theory Tech., vol. 65, no. 10, pp. 3720–3732, Oct. 2017, doi: [10.1109/TMTT.2017.2695192](https://doi.org/10.1109/TMTT.2017.2695192).

   - K. Lomakin, G. Gold, and K. Helmreich, “Analytical Waveguide Model Precisely Predicting Loss and Delay Including Surface Roughness,” IEEE Trans. Microw. Theory Tech., vol. 66, no. 6, pp. 2649–2662, Jun. 2018, doi: [10.1109/TMTT.2018.2827383](https://doi.org/10.1109/TMTT.2018.2827383).

Closed-form solution:

   - D. N. Grujic, “Closed-Form Solution of Rough Conductor Surface Impedance,” IEEE Trans. Microw. Theory Tech., vol. 66, no. 11, pp. 4677–4683, 2018, doi: [10.1109/TMTT.2018.2864586](https://doi.org/10.1109/TMTT.2018.2864586).

Anomalous skin effect:

   - G. E. H. Reuter and E. H. Sondheimer, “The theory of the anomalous skin effect in metals,” Proc. R. Soc. Lond. A, vol. 195, no. 1042, pp. 336–364, 1948, doi: [10.1098/rspa.1948.0123](https://doi.org/10.1098/rspa.1948.0123).
