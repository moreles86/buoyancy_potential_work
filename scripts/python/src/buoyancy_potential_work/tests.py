"""Experimental EBM diagnostics."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike


def n_negative_first_crossing(
    wb: ArrayLike,
    result: dict[str, object],
) -> int:
    """Count negative samples in the first outward envelope excursion.

    Parameters
    ----------
    wb : (N,) array_like
        Finite WB profile used in the external ``ebm_noise_adapted`` call,
        ordered by increasing depth.
    result : dict
        Diagnostics from the same call. ``result["epsilon"]`` must contain
        the finite, non-negative envelope widths with the same length as
        ``wb``. This dictionary is not modified.

    Returns
    -------
    count : int
        Number of consecutive samples strictly below the lower envelope
        during the first outward excursion. Zero if there is no outward
        crossing or the first crossing is through the upper boundary.

    Notes
    -----
    Counts samples strictly below the lower envelope (``wb < -epsilon``), starting
    with the first sample outside the envelope after the shallowest outward
    crossing. Counting stops when a sample reaches or exceeds the lower
    boundary, or at the end of the profile. Points on the boundary are excluded.
    The count is zero if there is no outward crossing or the first crossing
    is through the upper boundary. Later negative excursions are excluded.
    The count is independent of the MLD and its selection policy.
    Input arrays are flattened; profile validation is the caller's
    responsibility. The function returns only the count.
    """
    wb = np.asarray(wb, dtype=float).ravel()
    epsilon = np.asarray(result["epsilon"], dtype=float).ravel()
    above = wb > epsilon
    below = wb < -epsilon
    outward = np.flatnonzero(
        (~above[:-1] & above[1:]) | (~below[:-1] & below[1:])
    )

    count = 0
    if outward.size:
        start = int(outward[0]) + 1
        if below[start]:
            stops = np.flatnonzero(~below[start:])
            count = int(stops[0]) if stops.size else int(below.size - start)

    return count


__all__ = ["n_negative_first_crossing"]
