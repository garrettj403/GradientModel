"""Calculate the properties of a rough metal surface using the Gradient Model.

References:

   G. Gold and K. Helmreich, “A Physical Surface Roughness Model and Its
   Applications,” IEEE Trans. Microw. Theory Tech., vol. 65, no. 10, pp.
   3720–3732, Oct. 2017, doi: 10.1109/TMTT.2017.2695192.

   K. Lomakin, G. Gold, and K. Helmreich, “Analytical Waveguide Model
   Precisely Predicting Loss and Delay Including Surface Roughness,” IEEE
   Trans. Microw. Theory Tech., vol. 66, no. 6, pp. 2649–2662, Jun. 2018,
   doi: 10.1109/TMTT.2018.2827383.

This package uses the closed-form solution from:

   D. N. Grujic, “Closed-Form Solution of Rough Conductor Surface Impedance,”
   IEEE Trans. Microw. Theory Tech., vol. 66, no. 11, pp. 4677–4683, 2018,
   doi: 10.1109/TMTT.2018.2864586.

"""

import numpy as np
from mpmath import hyp2f1, hyp3f2
from numpy import ndarray, pi, sqrt, exp
from scipy.constants import mu_0, epsilon_0
from scipy.integrate import solve_ivp


def mag_field(x, f, rq, sigma0=5.8e7):
    """Calculate the magnetic field tangential to the metal surface.

    Args:
        x: position relative to surface, in units [m]
        f: frequency, in units [Hz]
        rq: rms surface roughness, in units [m]
        sigma0: dc conductivity, optional, default is 5.8e7, in units [S]

    Returns:
        magnetic field

    """

    x_is_array = isinstance(x, ndarray) and len(x) > 1
    f_is_array = isinstance(f, ndarray) and len(f) > 1
    if x_is_array and f_is_array:
        print("x and f can't both be arrays")
        raise ValueError

    # Constants
    xi = 0.5
    chi = sqrt(2) * rq

    # Angular frequency
    w = 2 * pi * f

    # Eqns 15 and 21 from Grujic 2018
    alpha = (1 + 1j) / 2 * rq * sqrt(mu_0 * w * sigma0)
    beta = 0.5 * (sqrt(1 + 4 * alpha ** 2) - 1)

    # Eqn 32 from Grujic 2018
    zeta = 1 / (1 + exp(2 * (x / chi + xi)))

    # Coefficients
    a1 = alpha + beta
    a2 = alpha - beta - 1
    b1 = 1 + 2 * alpha

    # Eqn 31 from Grujic 2018
    if isinstance(x, ndarray) and len(x) > 1:
        mag = np.empty_like(x, dtype=complex)
        for i, _z in np.ndenumerate(zeta):
            mag[i] = _z ** alpha
            mag[i] *= hyp2f1(a1, a2, b1, _z)
    elif isinstance(f, ndarray) and len(f) > 1:
        mag = np.empty_like(f, dtype=complex)
        for i in range(len(f)):
            mag[i] = zeta ** alpha[i] * hyp2f1(a1[i], a2[i], b1[i], zeta)
    else:
        mag = zeta ** alpha * hyp2f1(a1, a2, b1, zeta)

    return mag


def surface_impedance(f, rq, x0=None, sigma0=5.8e7, method='ode'):
    """Calculate the surface impedance of a rough metal.

    Args:
        f: frequency, in units [Hz]
        rq: rms surface roughness, in units [m]
        x0: starting point for integral, optional, default is -5*rq,
            in units [m]
        sigma0: dc conductivity, optional, default is 5.8e7, in units [S];
            either a scalar or an array with one value per frequency
        method: 'ode' (default) solves the underlying differential equation
            directly, which is much faster; 'closed-form' evaluates Grujic's
            closed-form solution using hypergeometric functions

    Returns:
        surface impedance

    """

    if method == 'ode':
        return _surface_impedance_ode(f, rq, x0=x0, sigma0=sigma0)
    elif method == 'closed-form':
        return _surface_impedance_closed_form(f, rq, x0=x0, sigma0=sigma0)
    else:
        raise ValueError("method must be 'ode' or 'closed-form'")


def _surface_impedance_ode(f, rq, x0=None, sigma0=5.8e7, depth=None, rtol=1e-11):
    """Calculate the surface impedance by solving the field equation.

    Solves the same model as the closed-form solution: the magnetic field
    inside a graded conductor,

        B'' - (sigma'/sigma) B' - j w mu0 sigma(x) B = 0

    with Grujic's logistic conductivity profile sigma(x) = sigma0 (1-zeta)^2,
    zeta = 1 / (1 + exp(2 (x/chi + xi))). The integration starts deep inside
    the metal (where the field is a plain decaying exponential) and runs out
    to x0, carrying the field integral as an extra state variable. Typically
    ~1000x faster than evaluating the hypergeometric functions.

    Args:
        f: frequency, in units [Hz]
        rq: rms surface roughness, in units [m]
        x0: starting point for integral, optional, default is -5*rq,
            in units [m]
        sigma0: dc conductivity, optional, default is 5.8e7, in units [S];
            either a scalar or an array with one value per frequency
        depth: starting depth for the integration, optional, in units [rq];
            the default is adaptive: 30 skin depths below x0 (the error
            scales as exp(-(xd - x0) / skin depth))
        rtol: relative tolerance for the ODE solver

    Returns:
        surface impedance

    """

    # Constants
    xi = 0.5
    chi = sqrt(2) * rq
    if x0 is None:
        x0 = -5 * rq

    f_arr = np.atleast_1d(np.asarray(f, dtype=float))
    zs = np.empty_like(f_arr, dtype=complex)

    # sigma0 may be a scalar or an array with one conductivity per frequency
    sigma0_arr = _broadcast_sigma0(sigma0, f_arr)

    for i, _f in enumerate(f_arr):
        _sigma0 = sigma0_arr[i]
        w = 2 * pi * _f
        k2 = 1j * mu_0 * w * _sigma0

        def rhs(x, y):
            b, bp, _ = y
            # zeta = 1 / (1 + exp(2 (x/chi + xi))), written to avoid overflow
            zeta = 0.5 * (1 - np.tanh(x / chi + xi))
            return [bp, (4 * zeta / chi) * bp + k2 * (1 - zeta) ** 2 * b, b]

        # Start deep in the metal, where sigma ~ sigma0 and the decaying
        # solution is b ~ exp(-k x), so the tail integral from xd to
        # infinity is b(xd)/k
        if depth is None:
            skin = 1 / sqrt(pi * mu_0 * _sigma0 * _f)
            xd = max(15 * rq, x0 + 30 * skin)
        else:
            xd = depth * rq
        zeta_d = 0.5 * (1 - np.tanh(xd / chi + xi))
        k = sqrt(k2) * (1 - zeta_d)
        y0 = [1 + 0j, -k, 1 / k]

        sol = solve_ivp(rhs, [xd, x0], y0, rtol=rtol, atol=1e-30, method='DOP853')
        b, _, integral = sol.y[:, -1]
        zs[i] = -1j * mu_0 * w * integral / b

    if np.isscalar(f) or (isinstance(f, ndarray) and f.ndim == 0):
        return zs[0]
    return zs


def _surface_impedance_closed_form(f, rq, x0=None, sigma0=5.8e7):
    """Calculate the surface impedance from Grujic's closed-form solution.

    Uses hypergeometric functions (eqns 40 and 41 in Grujic 2018). Slow, but
    useful for cross-validating the ODE solver.

    Args:
        f: frequency, in units [Hz]
        rq: rms surface roughness, in units [m]
        x0: starting point for integral, optional, default is -5*rq,
            in units [m]
        sigma0: dc conductivity, optional, default is 5.8e7, in units [S];
            either a scalar or an array with one value per frequency

    Returns:
        surface impedance

    """

    # Constants
    xi = 0.5
    chi = sqrt(2) * rq
    if x0 is None:
        x0 = -5 * rq

    # Eqn 32
    zeta = 1 / (1 + exp(2 * (x0 / chi + xi)))

    # mpmath isn't vectorized, so evaluate one (f, sigma0) pair at a time
    f_arr = np.atleast_1d(np.asarray(f, dtype=float))
    sigma0_arr = _broadcast_sigma0(sigma0, f_arr)
    zs = np.empty_like(f_arr, dtype=complex)

    for i, _f in enumerate(f_arr):
        _sigma0 = sigma0_arr[i]

        # Angular frequency
        w = 2 * pi * _f

        # Eqns 15 and 21
        alpha = (1 + 1j) / 2 * rq * sqrt(mu_0 * w * _sigma0)
        beta = 0.5 * (sqrt(1 + 4 * alpha ** 2) - 1)

        # Magnetic field, mag
        mag = mag_field(x0, _f, rq, sigma0=_sigma0)

        # Anti-derivative, bb
        # Eqn 40 and 41 in Grujic 2018
        a1 = 1 + alpha - beta
        a2 = 2 + alpha + beta
        a3 = alpha
        b1 = 1 + 2 * alpha
        b2 = 1 + alpha
        f1 = hyp3f2(a1, a2, a3 + 1, b1, b2 + 1, zeta)
        f0 = hyp3f2(a1, a2, a3, b1, b2, zeta)
        bb = chi / 2 * (zeta ** alpha) * (zeta / (1 + alpha) * f1 - f0 / alpha)

        zs[i] = complex(-1j * mu_0 * w * bb / mag)

    if np.isscalar(f) or (isinstance(f, ndarray) and f.ndim == 0):
        return zs[0]
    return zs


def _broadcast_sigma0(sigma0, f_arr):
    """Broadcast sigma0 (scalar, or one value per frequency) to f's shape."""

    sigma0 = np.asarray(sigma0, dtype=float)
    if sigma0.ndim > 0 and sigma0.shape != f_arr.shape:
        raise ValueError("sigma0 must be a scalar or an array with one value per frequency "
                         f"(got shape {sigma0.shape} for {f_arr.size} frequencies)")
    return np.broadcast_to(sigma0, f_arr.shape)


def rough_properties(f, rq, x0=None, sigma0=5.8e7, method='ode'):
    """Calculate the surface properties of a rough metal.

    Args:
        f: frequency, in units [Hz]
        rq: rms surface roughness, in units [m]
        x0: starting point for integral, optional, default is -5*rq,
            in units [m]
        sigma0: dc conductivity, optional, default is 5.8e7, in units [S]
        method: 'ode' (default) or 'closed-form', see surface_impedance

    Returns:
        surface impedance, effective conductivity, effective permeability

    """

    # Angular frequency
    w = 2 * pi * f

    # Surface roughness
    zs_rough = surface_impedance(f, rq, x0=x0, sigma0=sigma0, method=method)

    # Effective conductivity
    cond_eff = mu_0 * w / (2 * zs_rough.real ** 2)

    # Effective permeability
    ur_eff = 2 * sigma0 * zs_rough.imag ** 2 / w / mu_0

    return zs_rough, cond_eff, ur_eff


# Waveguide loss -------------------------------------------------------------

def waveguide_propagation(f, a, b, cond_eff, ur_eff, cond=5.8e7, er=1, ur=1, tand=0):

    # angular frequency
    w = 2 * pi * f

    # skin depths
    skin_c = 1 / sqrt(pi * mu_0 * ur * cond_eff * f)
    skin_m = 1 / sqrt(pi * mu_0 * ur_eff * cond * f)

    # equivalent circuit values
    r1 = 2 / (cond_eff * skin_c * b)
    r2 = 2 * a * (a + 2 * b) / (b * pi**2 * cond_eff * skin_c)
    l1 = 2 / (cond * skin_m * b * a)
    l2 = 2 * a * (a + 2 * b) / (b * pi**2 * cond * skin_m * a)
    c1 = er * epsilon_0
    g1 = w * c1 * tand

    # propagation constant
    t1 = r1 + 1j * w * l1
    t2 = 1 / (r2 + 1j * w * l2) + g1 + 1j * w * c1
    gamma = sqrt(t1 * t2)

    # characteristic impedance
    zte = sqrt(t1 / t2)

    return gamma, zte
