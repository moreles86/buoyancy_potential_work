"""Mixed-layer-depth (MLD) methods based on work done by buoyancy.

``ebm`` is the stable public interface. It uses EBM Noise-Adapted by
default. The historical fixed-density-threshold variant is available as
``ebm_delta_rho``.
"""

from scipy.stats import norm
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike


def ebm_noise_adapted(
    depth: ArrayLike,
    wb: ArrayLike,
    *,
    var_inst: ArrayLike,
    sigma_inst: ArrayLike,
    var_phys: ArrayLike,
    sigma_phys: ArrayLike,
    var_rho_inst_ref: float,
    var_rho_phys_ref: float,
    alpha: float = 0.05,
) -> tuple[float, float, dict[str, object]]:
    """
    Parameters
    ----------
    depth            : (N,)   depth (m). depth[0] = z_skin.
    wb               : (N,)   Work done by Buoyancy (J/m^3). wb[0] = 0.
    var_inst         : (N,)   instrumental wb variance ((J/m^3)^2).
    sigma_inst       : (N,)   instrumental wb std dev (J/m^3).
    var_phys         : (N,)   physical wb variance ((J/m^3)^2).
    sigma_phys       : (N,)   physical wb std dev (J/m^3).
    var_rho_inst_ref : float  instrumental density variance at z_skin (kg/m^3)^2.
    var_rho_phys_ref : float  physical density variance (kg/m^3)^2.
    alpha            : float  alpha = 0.05.

    Returns
    -------
    MLD    : float
    result : dict  Keys: MLD_source, epsilon, sigma_total, sigma_inst,
                         sigma_phys, var_rho_inst_ref, var_rho_phys_ref,
                         z_alpha2, n_cross, n_outward_p, n_inward_p,
                         n_outward_n, n_inward_n, z_cross_shallow,
                         z_cross_deep, z_inversion_onset,
                         z_inversion_bottom, wb_min_at_dens_inv,
                         wb_norm_at_dens_inv.
               The four inversion fields are NaN outside Branch 6.
    """
    depth      = np.asarray(depth,      dtype=float).ravel()
    wb         = np.asarray(wb,         dtype=float).ravel()
    var_inst   = np.asarray(var_inst,   dtype=float).ravel()
    sigma_inst = np.asarray(sigma_inst, dtype=float).ravel()
    var_phys   = np.asarray(var_phys,   dtype=float).ravel()
    sigma_phys = np.asarray(sigma_phys, dtype=float).ravel()
    N          = len(depth)

    # Noise envelope
    var_total   = var_inst + var_phys
    sigma_total = np.sqrt(np.maximum(var_total, 0.0))
    z_alpha2    = float(norm.ppf(1.0 - alpha / 2.0))
    epsilon     = z_alpha2 * sigma_total

    # Signed sign-change functions
    f_plus  =  wb - epsilon
    f_minus = -epsilon - wb

    # ------------------------------------------------------------------
    # Crossing detection — independently on each side.
    # Outward: f transitions from <= 0 to > 0.
    # Inward:  f transitions from >  0 to <= 0.
    # interp_f: interpolates exact crossing depth using signed function f.
    # Note: out_p, out_n etc. are 0-based indices in the full array.
    #       out_p[i] is the last level where f_plus <= 0 before crossing.
    # ------------------------------------------------------------------
    def interp_f(f, idx_arr):
        return (depth[idx_arr] - f[idx_arr] *
                (depth[idx_arr + 1] - depth[idx_arr]) /
                (f[idx_arr + 1]     - f[idx_arr]))

    out_p = np.where((f_plus[:-1] <= 0) & (f_plus[1:] >  0))[0]   # positive outward
    in_p  = np.where((f_plus[:-1] >  0) & (f_plus[1:] <= 0))[0]   # positive inward
    out_n = np.where((f_minus[:-1] <= 0) & (f_minus[1:] >  0))[0]  # negative outward
    in_n  = np.where((f_minus[:-1] >  0) & (f_minus[1:] <= 0))[0]  # negative inward

    n_outward_p = int(len(out_p))
    n_inward_p  = int(len(in_p))
    n_outward_n = int(len(out_n))
    n_inward_n  = int(len(in_n))
    n_cross     = n_outward_p + n_inward_p + n_outward_n + n_inward_n

    # Interpolated crossing depths for each crossing type
    depths_out_p = interp_f(f_plus,  out_p) if n_outward_p > 0 else np.array([])
    depths_in_p  = interp_f(f_plus,  in_p)  if n_inward_p  > 0 else np.array([])
    depths_out_n = interp_f(f_minus, out_n)  if n_outward_n > 0 else np.array([])
    depths_in_n  = interp_f(f_minus, in_n)   if n_inward_n  > 0 else np.array([])

    # Shallowest and deepest crossing across all types
    all_cross = np.concatenate([depths_out_p, depths_in_p,
                                 depths_out_n, depths_in_n])
    if len(all_cross) == 0:
        z_cross_shallow = float('nan')
        z_cross_deep    = float('nan')
    else:
        z_cross_shallow = float(np.min(all_cross))
        z_cross_deep    = float(np.max(all_cross))

    # Default inversion fields — overwritten in Branch 6
    z_inversion_onset   = float('nan')
    z_inversion_bottom  = float('nan')
    wb_min_at_dens_inv  = float('nan')
    wb_norm_at_dens_inv = float('nan')

    # ------------------------------------------------------------------
    # Decision tree — top-to-bottom, first match wins.
    # Note: out_p[0]==0 is the Python equivalent of out_p(1)==1 in MATLAB
    #       (0-based index 0 = z_skin level).
    # ------------------------------------------------------------------

    if n_cross == 0:
        # No departures from either envelope side
        mld        = float('nan')
        mld_source = 'homogeneous_column'

    elif n_cross == 1 and np.all(f_plus[1:] > 0):
        # Single positive-side z_skin anchor: stratified from z_skin downward
        mld        = float('nan')
        mld_source = 'fully_stratified'

    elif n_cross == 1 and n_outward_p > 0:
        # One genuine positive-side crossing
        k_first = int(out_p[0]) + 1   # first level where f_plus > 0
        mld = float(
            depth[k_first-1] - f_plus[k_first-1] *
            (depth[k_first] - depth[k_first-1]) /
            (f_plus[k_first] - f_plus[k_first-1])
        )
        mld_source = 'mixed_layer'

    elif n_outward_n == 0 and n_cross > 1:
        # Multiple positive-side crossings only
        mld_source = 'intermittent_stratification'
        if out_p[0] == 0:   # z_skin anchor: no homogeneous layer
            mld = float('nan')
        else:
            mld = float(depths_out_p[0])

    elif n_outward_p == 0 and n_outward_n > 0:
        # All crossings on negative side only
        mld_source = 'unstable_stratification'
        if out_n[0] == 0:   # z_skin anchor: no homogeneous layer
            mld = float('nan')
        else:
            mld = float(depths_out_n[0])

    elif n_outward_n == 1 and n_inward_n == 1 and n_outward_p > 0 \
            and out_n[0] < out_p[0]:
        # Single bounded inversion that is the first departure from the
        # homogeneous layer, followed by stratification.
        # n_outward_n == 1 is required: n_inward_n == 1 alone also admits a
        # closed inversion, then stratification, then a second open inversion.
        mld_source = 'upper_density_inversion'
        if out_n[0] == 0:   # z_skin anchor: no homogeneous layer
            mld = float('nan')
        else:
            mld = float(depths_out_n[0])

    else:
        # Complex pattern
        mld        = float('nan')
        mld_source = 'complex_stratification'

    wb_mld = float(np.interp(mld, depth, wb)) if not np.isnan(mld) else float("nan")

    # ------------------------------------------------------------------
    # Inversion characterisation — computed only for Branch 6
    # (upper_density_inversion): a single bounded inversion that is the
    # first departure from homogeneity, followed by stratification.
    # Not computed for any other mld_source.
    # ------------------------------------------------------------------
    if mld_source == 'upper_density_inversion':
        # Inversion onset: first negative-side outward crossing
        z_inversion_onset = float(depths_out_n[0])

        # Inversion end: first negative-side inward crossing after out_n[0]
        idx_bottom = in_n[in_n > out_n[0]]
        if len(idx_bottom) > 0:
            z_inversion_bottom = float(interp_f(f_minus, idx_bottom[:1])[0])
            # Levels strictly inside the first inversion layer
            inv_levels = slice(int(out_n[0]) + 1, int(idx_bottom[0]) + 1)
        else:
            # Inversion not resolved: extends to profile bottom
            inv_levels = slice(int(out_n[0]) + 1, N)

        # Strongest inversion: most negative wb within the inversion layer.
        # Normalised strength: wb / (-epsilon) at that level. Always > 1.
        k_min               = int(out_n[0]) + 1 + int(np.argmin(wb[inv_levels]))
        wb_min_at_dens_inv  = float(wb[k_min])
        wb_norm_at_dens_inv = float(wb[k_min] / (-epsilon[k_min]))

    result = {
        'source'          : mld_source,
        'epsilon'             : epsilon,
        'sigma_total'         : sigma_total,
        'sigma_inst'          : sigma_inst.copy(),
        'sigma_phys'          : sigma_phys.copy(),
        'var_rho_inst_ref'    : float(var_rho_inst_ref),
        'var_rho_phys_ref'    : float(var_rho_phys_ref),
        'z_alpha2'            : z_alpha2,
        'n_cross'             : n_cross,
        'n_outward_p'         : n_outward_p,
        'n_inward_p'          : n_inward_p,
        'n_outward_n'         : n_outward_n,
        'n_inward_n'          : n_inward_n,
        'z_cross_shallow'     : z_cross_shallow,
        'z_cross_deep'        : z_cross_deep,
        'z_inversion_onset'   : z_inversion_onset,
        'z_inversion_bottom'  : z_inversion_bottom,
        'wb_min_at_dens_inv'  : wb_min_at_dens_inv,
        'wb_norm_at_dens_inv' : wb_norm_at_dens_inv,
    }

    return mld, wb_mld, result

def ebm_delta_rho(
    depth: ArrayLike,
    wb: ArrayLike,
    *,
    delta_rho: float = 0.03/2,
    g: float = 9.81,
) -> tuple[float, float, dict[str, object]]:
    """Estimate MLD with the historical EBM fixed-Delta-rho barrier.

    Parameters
    ----------
    depth : (N,) array_like
        Finite, strictly increasing, positive-downward depth in metres,
        starting at ``z_skin``. At least two levels are required.
    wb : (N,) array_like
        Finite buoyancy potential work in J m^-3, with the same length as
        ``depth`` and ``wb[0] == 0``.
    delta_rho : float, optional
        Density increment in kg m^-3, defaulting to ``0.03 * 0.5``.
    g : float, optional
        Gravitational acceleration in m s^-2.

    Notes
    -----
    The barrier is ``g * delta_rho * (depth - depth[0])``. This is the
    positive-downward equivalent of ``-g * delta_rho * (z - z[0])`` when
    the original vertical coordinate is negative below the surface.
    The first level is excluded to skip the shared zero at ``z_skin``.
    The first change in ``sign(wb - barrier)`` in either direction is
    interpolated linearly, including transitions to or from exact zero.
    If no sign change exists, the deepest observed level is returned.
    Input arrays are flattened; profile validation and depth ordering
    are the caller's responsibility.

    Returns
    -------
    mld : float
        First crossing depth in metres, or the final depth if no crossing
        is detected.
    wb_mld : float
        WB in J m^-3 interpolated linearly at MLD, or the final WB value
        if no crossing is detected.
    result : dict
        ``method`` is ``"delta_rho"``; ``source`` is ``"mixed_layer"``
        for a detected crossing or ``"no_crossing"`` for the fallback.
        ``barrier`` contains the full WB threshold profile and
        ``delta_rho`` the density increment. WB at MLD is returned
        separately as the second output.
    """
    depth = np.asarray(depth, dtype=float).ravel()
    wb = np.asarray(wb, dtype=float).ravel()
    barrier = g * delta_rho * (depth - depth[0])
    crossing_depths = depth[1:]
    diff = wb[1:] - barrier[1:]
    crossings = np.flatnonzero(np.diff(np.sign(diff)) != 0)

    if diff[0] >= 0:
        mld = float(depth[0])
        wb_mld = float(wb[0])
        source = "mixed_layer"
    elif crossings.size:
        i = int(crossings[0])
        mld = float(
            crossing_depths[i] - diff[i]
            * (crossing_depths[i + 1] - crossing_depths[i])
            / (diff[i + 1] - diff[i])
        )
        wb_mld = float(np.interp(mld, crossing_depths, wb[1:]))
        source = "mixed_layer"
    else:
        mld = float(depth[-1])
        wb_mld = float(wb[-1])
        source = "no_crossing"

    return mld, wb_mld, {
        "method": "delta_rho",
        "source": source,
        "barrier": barrier,
        "delta_rho": delta_rho,
    }


def ebm(
    depth: ArrayLike,
    wb: ArrayLike,
    *,
    method: Literal["noise_adapted", "delta_rho"] = "noise_adapted",
    **options: object,
) -> tuple[float, float, dict[str, object]]:
    """Run an EBM variant and return MLD, WB at MLD, and diagnostics.

    EBM Noise-Adapted is the default. WB at MLD is interpolated linearly
    and is NaN when MLD is NaN.
    """
    if method == "noise_adapted":
        return ebm_noise_adapted(depth, wb, **options)
    if method == "delta_rho":
        return ebm_delta_rho(depth, wb, **options)
    raise ValueError(
        f"Unknown EBM method {method!r}; expected 'noise_adapted' or 'delta_rho'."
    )


__all__ = ["ebm", "ebm_noise_adapted", "ebm_delta_rho"]
