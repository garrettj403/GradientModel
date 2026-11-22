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
from scipy.constants import mu_0, epsilon_0, e, m_e
from scipy.integrate import quad, solve_ivp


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
        sigma0: dc conductivity, optional, default is 5.8e7, in units [S];
            either a scalar or an array with one value per frequency (e.g.,
            from anomalous_conductivity)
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


# Anomalous skin effect ------------------------------------------------------

# Product of resistivity and electron mean free path for copper, rho * l,
# in units [ohm m^2]. It is independent of temperature and purity, so
# l = RHO_MFP_CU * sigma0. Published values range from about 6.6e-16 to
# 6.9e-16; pass mfp explicitly to use a different value (the anomalous
# surface resistance only scales as ~l^(1/3), so the spread matters little)
RHO_MFP_CU = 6.6e-16

# Fermi velocity of copper, in units [m/s]
VF_CU = 1.57e6

# Free electron density of copper, in units [m^-3] (Ashcroft & Mermin)
NE_CU = 8.47e28


def anomalous_surface_impedance(f, sigma0=5.8e7, mfp=None, specularity='diffuse', vf=VF_CU):
    """Surface impedance of a smooth metal, including the anomalous skin effect.

    Evaluates the Reuter-Sondheimer theory for a free-electron metal, using
    Chambers' nonlocal conductivity kernel and including the relaxation time
    tau = mfp / vf (important at cryogenic temperatures and mm-wave
    frequencies, where omega tau can exceed 1). Reduces to the classical
    result, (1 + j) sqrt(omega mu0 / (2 sigma0)), when mfp << skin depth.

    References:

       G. E. H. Reuter and E. H. Sondheimer, "The theory of the anomalous
       skin effect in metals," Proc. R. Soc. Lond. A, vol. 195, pp. 336-364,
       1948, doi: 10.1098/rspa.1948.0123.

    Args:
        f: frequency, in units [Hz]
        sigma0: dc conductivity, optional, default is 5.8e7, in units [S];
            either a scalar or an array with one value per frequency
        mfp: electron mean free path, optional, in units [m]; the default
            is the value for copper, RHO_MFP_CU * sigma0
        specularity: how electrons scatter off the surface, either
            'diffuse' (p = 0, the default, appropriate for real surfaces)
            or 'specular' (p = 1)
        vf: Fermi velocity, optional, default is the value for copper, in
            units [m/s]; use np.inf to ignore relaxation effects

    Returns:
        surface impedance

    """

    if specularity not in ('diffuse', 'specular'):
        raise ValueError("specularity must be 'diffuse' or 'specular'")

    f_arr = np.atleast_1d(np.asarray(f, dtype=float))
    sigma0_arr = _broadcast_sigma0(sigma0, f_arr)
    if mfp is None:
        mfp_arr = RHO_MFP_CU * sigma0_arr
    else:
        mfp_arr = _broadcast_sigma0(mfp, f_arr)

    zs = np.empty_like(f_arr, dtype=complex)
    for i, _f in enumerate(f_arr):
        zs[i] = _anomalous_zs(_f, sigma0_arr[i], mfp_arr[i], specularity, vf)

    if np.isscalar(f) or (isinstance(f, ndarray) and f.ndim == 0):
        return zs[0]
    return zs


def anomalous_conductivity(f, sigma0=5.8e7, mfp=None, specularity='diffuse', vf=VF_CU):
    """Effective conductivity that reproduces the anomalous surface resistance.

    Returns the conductivity sigma_eff for which a classical conductor has
    the same surface resistance as anomalous_surface_impedance(), i.e.
    sigma_eff = omega mu0 / (2 Rs^2). Pass the result as sigma0 to
    surface_impedance() or rough_properties() to estimate the combined
    effect of roughness and the anomalous skin effect.

    This is an approximation:

       - Only the surface resistance is matched. In the anomalous regime the
         surface reactance is larger than the resistance (Xs/Rs -> sqrt(3) in
         the extreme limit), whereas a classical conductor has Xs = Rs, so
         the reactance (and the effective permeability from
         rough_properties()) will be wrong.
       - The Gradient Model assumes a local conductivity profile, which is
         not physically meaningful when the mean free path exceeds the
         roughness, and roughness also changes how electrons scatter off the
         surface. Treat the combined result as an engineering estimate.
       - The extreme-anomalous estimate used by Finger & Kerr (2008) and
         Garrett & Tong (2022), sigma_eff = (n^2 e^4 / (pi mu0 m^2 vf^2 f))^(1/3),
         comes from Pippard's "ineffectiveness" argument and has no exact
         prefactor. In the extreme limit (diffuse), this function returns a
         value ~3.75x higher, i.e., an Rs ~1.9x lower. Measurements of
         machined conductors have agreed better with the simpler estimate,
         probably because of surface roughness (include it with the Gradient
         Model) and machining damage within the skin depth (not modelled),
         so this function may underestimate the loss of real surfaces.
         Use pippard_conductivity() for the simpler estimate.

    References:

       R. Finger and A. R. Kerr, "Microwave loss reduction in cryogenically
       cooled conductors," J. Infrared Millim. Terahertz Waves, vol. 29,
       pp. 924-932, 2008, doi: 10.1007/s10762-008-9394-1.

       J. D. Garrett and C.-Y. E. Tong, "Measuring cryogenic waveguide loss
       in the terahertz regime," IEEE Trans. THz Sci. Technol., vol. 12,
       no. 3, pp. 293-299, 2022, doi: 10.1109/TTHZ.2022.3155725.

    Args:
        f: frequency, in units [Hz]
        sigma0: dc conductivity, optional, default is 5.8e7, in units [S];
            either a scalar or an array with one value per frequency
        mfp: electron mean free path, optional, in units [m]; the default
            is the value for copper, RHO_MFP_CU * sigma0
        specularity: 'diffuse' (default) or 'specular', see
            anomalous_surface_impedance
        vf: Fermi velocity, optional, default is the value for copper, in
            units [m/s]

    Returns:
        effective conductivity, in units [S]

    """

    zs = anomalous_surface_impedance(f, sigma0=sigma0, mfp=mfp, specularity=specularity, vf=vf)
    return 2 * pi * np.asarray(f) * mu_0 / (2 * zs.real ** 2)


def pippard_conductivity(f, ne=NE_CU, vf=VF_CU):
    """Effective conductivity in the extreme anomalous limit (Pippard estimate).

    sigma_eff = (ne^2 e^4 / (pi mu0 m^2 vf^2 f))^(1/3), Eqn 8 in Finger &
    Kerr (2008) and Eqn 4 in Garrett & Tong (2022). It follows from Pippard's
    "ineffectiveness" argument (only electrons within the skin depth carry
    current), which fixes the result only to within a numerical factor, and
    is independent of the dc conductivity and mean free path. Use it to
    reproduce the theoretical values in these papers; Reuter-Sondheimer
    theory (anomalous_conductivity) has the same scaling, but in the extreme
    limit (diffuse scattering) gives a value
    (8/3) (3 pi / 4)^(2/3) 2^(-1/3) ~ 3.75x higher.

    References:

       R. Finger and A. R. Kerr, "Microwave loss reduction in cryogenically
       cooled conductors," J. Infrared Millim. Terahertz Waves, vol. 29,
       pp. 924-932, 2008, doi: 10.1007/s10762-008-9394-1.

       J. D. Garrett and C.-Y. E. Tong, "Measuring cryogenic waveguide loss
       in the terahertz regime," IEEE Trans. THz Sci. Technol., vol. 12,
       no. 3, pp. 293-299, 2022, doi: 10.1109/TTHZ.2022.3155725.

    Args:
        f: frequency, in units [Hz]
        ne: free electron density, optional, default is the value for
            copper, in units [m^-3]
        vf: Fermi velocity, optional, default is the value for copper, in
            units [m/s]

    Returns:
        effective conductivity, in units [S]

    """

    return (ne ** 2 * e ** 4 / (pi * mu_0 * m_e ** 2 * vf ** 2 * np.asarray(f))) ** (1 / 3)


def _chambers_kernel(z):
    """Normalized nonlocal conductivity, sigma(k) / sigma0, with z = k * mfp.

    g(z) = 3 / (2 z^3) [(1 + z^2) arctan(z) - z], which is 1 at z = 0 and
    3 pi / (4 z) for z >> 1. Uses the Taylor series for small |z| to avoid
    cancellation.

    """

    if abs(z) < 0.1:
        # g(z) = sum_n (-1)^(n+1) 3 z^(2n-2) / (4 n^2 - 1)
        return sum((-1) ** (n + 1) * 3 * z ** (2 * n - 2) / (4 * n ** 2 - 1) for n in range(1, 8))
    return 3 / (2 * z ** 3) * ((1 + z ** 2) * np.arctan(z) - z)


def _anomalous_zs(f, sigma0, mfp, specularity, vf):
    """Reuter-Sondheimer surface impedance at a single frequency."""

    w = 2 * pi * f

    # Relaxation: sigma0 -> sigma0 / (1 + j w tau), mfp -> mfp / (1 + j w tau)
    relax = 1 + 1j * w * mfp / vf
    k2_0 = 1j * w * mu_0 * sigma0 / relax  # classical k^2 at k = 0
    mfp_c = mfp / relax

    def kk(k):
        # j w mu0 sigma(k)
        return k2_0 * _chambers_kernel(k * mfp_c)

    if specularity == 'specular':
        # Z = (2 j w mu0 / pi) int_0^inf dk / (k^2 + j w mu0 sigma(k))
        def integrand(k):
            return 1 / (k ** 2 + kk(k))
    else:
        # Z = pi j w mu0 / int_0^inf ln(1 + j w mu0 sigma(k) / k^2) dk
        def integrand(k):
            return np.log1p(kk(k) / k ** 2)

    # Integrate over u = ln(k), which handles the wide range of scales
    # (1/skin depth and 1/mfp can differ by many orders of magnitude)
    k_skin = abs(sqrt(k2_0))
    k_mfp = 1 / mfp
    u_lo = np.log(1e-8 * min(k_skin, k_mfp))
    u_hi = np.log(1e8 * max(k_skin, k_mfp))
    points = sorted([np.log(k_skin), np.log(k_mfp)])

    def part(fn):
        return quad(lambda u: fn(integrand(exp(u)) * exp(u)), u_lo, u_hi,
                    points=points, limit=500, epsabs=0, epsrel=1e-10)[0]

    integral = part(np.real) + 1j * part(np.imag)

    if specularity == 'specular':
        return 2j * w * mu_0 / pi * integral
    return 1j * pi * w * mu_0 / integral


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
