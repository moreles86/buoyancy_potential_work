"""Profile quality control and thermodynamic preprocessing for EBM.

The functions in this module provide a complete preparation route from raw
pressure, temperature, and salinity observations to the buoyancy potential
density profile used to calculate buoyancy potential work. They are
convenience utilities, not mandatory parts of the EBM API: users may provide
profiles produced by their own quality-control and thermodynamic procedures.
"""

import warnings

import gsw
import numpy as np
from numpy.typing import ArrayLike


def quality_control(
    pres: ArrayLike,
    temp: ArrayLike,
    sal: ArrayLike,
    lat: float,
    *,
    z_skin: float,
    n_ref: int,
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    bool,
    str,
]:
    """Clean a raw hydrographic profile and validate its vertical coverage.

    Parameters
    ----------
    pres : (N,) array_like
        Sea pressure in dbar.
    temp : (N,) array_like
        In-situ temperature in degrees Celsius.
    sal : (N,) array_like
        Practical Salinity.
    lat : float
        Latitude in decimal degrees, positive northward.
    z_skin : float
        Skin-layer base depth in metres.
    n_ref : int
        Minimum number of levels required below ``z_skin``.

    Notes
    -----
    Levels containing NaN in any profile variable are removed. Remaining
    observations are sorted by increasing pressure and duplicate pressure
    levels are removed, retaining their first occurrence. Depth is computed
    with TEOS-10 and is positive downward.

    A valid profile must contain at least ``n_ref + 2`` levels, at least
    ``n_ref`` levels strictly below ``z_skin``, and observations that bracket
    ``z_skin``. The latter condition ensures that subsequent evaluation at
    ``z_skin`` uses interpolation rather than extrapolation.

    The input arrays must be non-empty, one-dimensional after flattening, and
    have the same length. Validation of latitude and infinite values is the
    caller's responsibility.

    Returns
    -------
    pres_clean : (M,) ndarray
        Cleaned pressure in dbar.
    temp_clean : (M,) ndarray
        Cleaned in-situ temperature in degrees Celsius.
    sal_clean : (M,) ndarray
        Cleaned Practical Salinity.
    depth : (M,) ndarray
        Positive-downward depth in metres.
    ok : bool
        True when the cleaned profile passes all coverage requirements.
    message : str
        ``"ok"`` on success, otherwise a description of the failed check.
    """
    pres = np.asarray(pres, dtype=float).ravel()
    temp = np.asarray(temp, dtype=float).ravel()
    sal = np.asarray(sal, dtype=float).ravel()

    # (1) NaN removal
    valid = ~(np.isnan(pres) | np.isnan(temp) | np.isnan(sal))
    n_removed = int(np.sum(~valid))
    if n_removed:
        warnings.warn(
            f"quality_control: {n_removed} of {len(pres)} levels removed "
            "due to NaN in pres/temp/sal."
        )
        pres, temp, sal = pres[valid], temp[valid], sal[valid]

    # (2) Sort by ascending pressure
    order = np.argsort(pres)
    pres, temp, sal = pres[order], temp[order], sal[order]

    # (3) Remove duplicate pressure levels (keep first occurrence)
    _, unique = np.unique(pres, return_index=True)
    n_duplicates = len(pres) - len(unique)
    if n_duplicates:
        warnings.warn(
            f"quality_control: {n_duplicates} duplicate pressure level(s) removed."
        )
        pres, temp, sal = pres[unique], temp[unique], sal[unique]

    # (4) Depth computation
    depth = -gsw.z_from_p(pres, lat)

    # (5) Minimum total level guard
    minimum = n_ref + 2
    if len(pres) < minimum:
        message = (
            f"insufficient_data: only {len(pres)} valid level(s); "
            f"{minimum} required."
        )
        return pres, temp, sal, depth, False, message

    # (6) Sufficient levels below z_skin
    n_below = int(np.sum(depth > z_skin))
    if n_below < n_ref:
        message = (
            f"insufficient_levels_below_zskin: only {n_below} level(s) below "
            f"z_skin={z_skin:.1f} m; {n_ref} required."
        )
        return pres, temp, sal, depth, False, message

    # (7) z_skin bracketing guard
    if not (
        np.any(depth <= z_skin) and np.any(depth > z_skin)
    ):
        message = (
            f"zskin_not_bracketed: profile does not cross z_skin="
            f"{z_skin:.1f} m; interpolation is not possible."
        )
        return pres, temp, sal, depth, False, message

    return pres, temp, sal, depth, True, "ok"


def compute_potential_density(
    depth: ArrayLike,
    temp: ArrayLike,
    sal: ArrayLike,
    lat: float,
    lon: float,
    *,
    z_skin: float,
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
]:
    """Create a z_skin-truncated TEOS-10 potential-density profile.

    Parameters
    ----------
    depth : (N,) array_like
        Finite, strictly increasing, positive-downward depth in metres. The
        observed range must bracket ``z_skin``.
    temp : (N,) array_like
        In-situ temperature in degrees Celsius.
    sal : (N,) array_like
        Practical Salinity.
    lat : float
        Latitude in decimal degrees, positive northward.
    lon : float
        Longitude in decimal degrees, positive eastward.
    z_skin : float
        Skin-layer base depth in metres.

    Notes
    -----
    Temperature and salinity are linearly interpolated at ``z_skin``. Levels
    strictly shallower than ``z_skin`` are discarded, and the interpolated
    skin value becomes the first point of the truncated grid. The input is
    assumed to have passed :func:`quality_control`; this function performs no
    additional profile validation.

    Absolute Salinity, Conservative Temperature, and potential density
    referenced to 0 dbar are then calculated consistently on the truncated
    grid using TEOS-10.

    Returns
    -------
    potential_density : (M,) ndarray
        Potential density referenced to 0 dbar in kg m^-3.
    absolute_salinity : (M,) ndarray
        TEOS-10 Absolute Salinity in g kg^-1.
    conservative_temperature : (M,) ndarray
        TEOS-10 Conservative Temperature in degrees Celsius.
    depth_t : (M,) ndarray
        Truncated positive-downward depth in metres, with
        ``depth_t[0] == z_skin``.
    temp_t : (M,) ndarray
        Truncated in-situ temperature in degrees Celsius.
    sal_t : (M,) ndarray
        Truncated Practical Salinity.
    pres_t : (M,) ndarray
        Sea pressure on the truncated grid in dbar.
    """
    depth = np.asarray(depth, dtype=float).ravel()
    temp = np.asarray(temp, dtype=float).ravel()
    sal = np.asarray(sal, dtype=float).ravel()
    z_skin = float(z_skin)

    temp_skin = float(np.interp(z_skin, depth, temp))
    sal_skin = float(np.interp(z_skin, depth, sal))
    keep = depth > z_skin
    depth_t = np.concatenate([[z_skin], depth[keep]])
    temp_t = np.concatenate([[temp_skin], temp[keep]])
    sal_t = np.concatenate([[sal_skin], sal[keep]])

    pres_t = gsw.p_from_z(-depth_t, lat)
    absolute_salinity = gsw.SA_from_SP(sal_t, pres_t, lon, lat)
    conservative_temperature = gsw.CT_from_t(
        absolute_salinity, temp_t, pres_t
    )
    potential_density = (
        gsw.sigma0(absolute_salinity, conservative_temperature) + 1000.0
    )
    return (
        potential_density,
        absolute_salinity,
        conservative_temperature,
        depth_t,
        temp_t,
        sal_t,
        pres_t,
    )


__all__ = [
    "quality_control",
    "compute_potential_density",
]
