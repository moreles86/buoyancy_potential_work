"""Optional instrumental and physical noise calculations for EBM."""

import gsw
import numpy as np
from numpy.typing import ArrayLike


def _depth_factor(
    depth: ArrayLike,
    z_skin: float,
) -> np.ndarray:
    dz           = np.concatenate([[0.0], np.diff(depth)])
    D            = depth - z_skin
    wi           = (dz[:-1] + dz[1:]) / 2.0
    sum_w2       = np.concatenate([[0.0], np.cumsum(wi**2)]) + dz**2 / 4.0
    return np.maximum(sum_w2 + D**2 - dz * D, 0.0)

def instrumental_noise(
    depth: ArrayLike,
    absolute_salinity: ArrayLike,
    conservative_temperature: ArrayLike,
    pressure: ArrayLike,
    *,
    z_skin: float,
    sigma_temperature: float,
    sigma_salinity: float,
    sigma_pressure: float,
    g: float = 9.81,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Propagate CTD sensor uncertainty through the WB calculation.

    Parameters
    ----------
    depth : (N,) array_like
        Finite, strictly increasing depth in metres. ``depth[0]`` must be
        ``z_skin``.
    absolute_salinity : (N,) array_like
        TEOS-10 Absolute Salinity in g kg^-1.
    conservative_temperature : (N,) array_like
        TEOS-10 Conservative Temperature in degrees Celsius.
    pressure : (N,) array_like
        Sea pressure in dbar.
    sigma_temperature : float
        Standard uncertainty of the temperature sensor in degrees Celsius.
    sigma_salinity : float
        Standard uncertainty of the salinity sensor in PSU.
    sigma_pressure : float
        Standard uncertainty of the pressure sensor in dbar.
    g : float, optional
        Gravitational acceleration in m s^-2.

    Notes
    -----
    All profile arrays must be non-empty, finite, one-dimensional after
    flattening, and have the same length. Profile validation and depth
    ordering are the caller's responsibility.

    Temperature, salinity, and pressure errors are assumed independent and
    zero-mean, so their covariance terms vanish. The pressure sensitivity of
    potential density is evaluated with a centred finite difference using
    ``delta_pressure = 0.1`` dbar. Reference density variance is evaluated at
    ``z_skin`` (index zero) and propagated with the exact discrete WB depth
    factor.

    Returns
    -------
    sigma_instrumental : (N,) ndarray
        Instrumental WB standard deviation in J m^-3.
    var_instrumental : (N,) ndarray
        Instrumental WB variance in (J m^-3)^2.
    var_rho_instrumental_ref : float
        Instrumental density variance at ``z_skin`` in (kg m^-3)^2.
    """
    depth = np.asarray(depth, dtype=float).ravel()
    absolute_salinity = np.asarray(absolute_salinity, dtype=float).ravel()
    conservative_temperature = np.asarray(conservative_temperature, dtype=float).ravel()
    pressure = np.asarray(pressure, dtype=float).ravel()

    potential_density = gsw.sigma0(absolute_salinity, conservative_temperature) + 1000.0
    alpha = gsw.alpha(absolute_salinity, conservative_temperature, pressure)
    beta = gsw.beta(absolute_salinity, conservative_temperature, pressure)

    delta_pressure = 0.1
    in_situ_temperature = gsw.t_from_CT(absolute_salinity, conservative_temperature, pressure)
    sigma_plus = gsw.sigma0(
        absolute_salinity,
        gsw.CT_from_t(absolute_salinity, in_situ_temperature, pressure + delta_pressure),
    )
    sigma_minus = gsw.sigma0(
        absolute_salinity,
        gsw.CT_from_t(absolute_salinity, in_situ_temperature, pressure - delta_pressure),
    )
    kappa = (sigma_plus - sigma_minus) / (2.0 * delta_pressure)

    var_rho = (potential_density * alpha * sigma_temperature)**2 \
            + (potential_density * beta  * sigma_salinity)**2 \
            + (kappa * sigma_pressure)**2

    var_rho_inst_ref = float(var_rho[0])
    depth_factor = _depth_factor(depth, z_skin)

    var_inst   = g**2 * var_rho_inst_ref * depth_factor
    sigma_inst = np.sqrt(var_inst)

    return sigma_inst, var_inst, var_rho_inst_ref


def physical_noise(
    depth: ArrayLike,
    potential_density: ArrayLike,
    var_rho_instrumental_ref: float,
    mld: float,
    *,
    z_skin: float,
    n_ref: int = 3,
    g: float = 9.81,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Estimate physical density variability and propagate it through WB.

    Parameters
    ----------
    depth : (N,) array_like
        Finite, strictly increasing depth in metres. ``depth[0]`` must be
        ``z_skin``.
    potential_density : (N,) array_like
        Potential density referenced to 0 dbar in kg m^-3.
    var_rho_instrumental_ref : float
        Instrumental density variance at ``z_skin`` in (kg m^-3)^2.
    mld : float
        MLD in metres. 
    n_ref : int, optional
        Minimum number of levels used to estimate physical variability.
    g : float, optional
        Gravitational acceleration in m s^-2.

    Notes
    -----
    ``depth`` and ``potential_density`` must be non-empty, finite,
    one-dimensional after flattening, and have the same length. Profile
    validation and depth ordering are the caller's responsibility.

    A linear trend is fitted from ``z_skin`` through ``mld``.
    When that interval contains fewer than ``n_ref`` levels, the first
    ``n_ref`` levels are used. Instrumental density variance is removed from
    the residual variance, with the physical component bounded below by zero.
    The resulting reference variance is propagated with the exact discrete
    WB depth factor. If ``mld`` is NaN, all physical-noise outputs
    are zero.

    Returns
    -------
    sigma_physical : (N,) ndarray
        Physical WB standard deviation in J m^-3.
    var_physical : (N,) ndarray
        Physical WB variance in (J m^-3)^2.
    var_rho_physical_ref : float
        Physical density variance for the reference interval in
        (kg m^-3)^2.
    """
    depth = np.asarray(depth, dtype=float).ravel()
    potential_density = np.asarray(potential_density, dtype=float).ravel()
    
    n_mld = int(np.sum(depth <= mld))
    """
    if n_mld < n_ref:
        # Interpolate rho_theta at MLD_preliminary and append.
        # The interpolated point lies at the confirmed mixed layer base,
        # keeping the reference layer free of pycnocline contamination.
        rho_at_MLD = float(np.interp(MLD_preliminary, depth_t, rho_theta_t))
        depth_ref  = np.concatenate([depth_t[:n_MLDprel], [MLD_preliminary]])
        density_ref    = np.concatenate([rho_theta_t[:n_MLDprel], [rho_at_MLD]])
    else:
        depth_ref = depth_t[:n_MLDprel]
        density_ref   = rho_theta_t[:n_MLDprel]
    """
    n_levels = max(n_mld, n_ref)
    depth_ref = depth[:n_levels]
    density_ref = potential_density[:n_levels]

    n_levels = len(depth_ref)
    dof      = max(1, n_levels - 2)
    coeffs   = np.polyfit(depth_ref, density_ref, 1)
    resid    = density_ref - np.polyval(coeffs, depth_ref)
    
    var_resid        = float(np.sum(resid**2) / dof)
    var_rho_phys_ref = float(max(0.0, var_resid - var_rho_instrumental_ref))
    depth_factor = _depth_factor(depth, z_skin)

    var_phys   = g**2 * var_rho_phys_ref * depth_factor
    sigma_phys = np.sqrt(var_phys)

    return sigma_phys, var_phys, var_rho_phys_ref, var_resid, n_levels


__all__ = ["instrumental_noise", "physical_noise"]
