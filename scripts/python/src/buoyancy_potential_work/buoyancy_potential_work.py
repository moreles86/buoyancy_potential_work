"""Calculation of buoyancy potential work from a density profile."""

import numpy as np
from numpy.typing import ArrayLike


def buoyancy_potential_work(
    depth: ArrayLike,
    potential_density: ArrayLike,
    *,
    g: float = 9.81,
) -> np.ndarray:
    """Calculate the buoyancy potential work profile.

    Parameters
    ----------
    depth : (N,) array_like
        Finite, strictly increasing, positive-downward depth in metres.
        ``depth[0]`` must be ``z_skin``.
    potential_density : (N,) array_like
        Potential density referenced to 0 dbar in kg m^-3.
    g : float, optional
        Gravitational acceleration in m s^-2.

    Notes
    -----
    For every depth ``z``, buoyancy potential work is evaluated as

    ``WB(z) = -g * integral[rho(gamma) - rho(z)] dgamma``

    from ``z_skin`` to ``z`` using trapezoidal integration. Consequently,
    ``WB[0]`` is zero. The input arrays must be non-empty, finite,
    one-dimensional after flattening, and have the same length. Profile
    validation and depth ordering are the caller's responsibility.

    Returns
    -------
    wb : (N,) ndarray
        Buoyancy potential work in J m^-3.
    """
    depth = np.asarray(depth, dtype=float).ravel()
    potential_density = np.asarray(potential_density, dtype=float).ravel()
    wb = np.zeros(len(depth))
    for k in range(1, len(depth)):
        integrand = potential_density[: k + 1] - potential_density[k]
        wb[k] = -g * np.trapz(integrand, depth[: k + 1])
    return wb


__all__ = ["buoyancy_potential_work"]
