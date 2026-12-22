function [rho_theta_t, SA_t, CT_t, depth_t, temp_t, sal_t, pres_t] = ...
        compute_potential_density(depth, temp, sal, lat, lon, cfg)
% COMPUTE_POTENTIAL_DENSITY
%   Interpolate in-situ temperature and practical salinity at z_skin,
%   then compute TEOS-10 potential density on the truncated profile.
%
% -------------------------------------------------------------------------
% SCIENTIFIC BACKGROUND
% -------------------------------------------------------------------------
% TEOS-10 CONVERSIONS:
%
%   Practical Salinity (SP) -> Absolute Salinity (SA, g/kg)
%       SA accounts for regional anomalies in seawater composition
%       relative to Reference Seawater. Requires lat/lon for the GSW
%       Baltic Sea anomaly atlas.
%
%   In-situ Temperature (t, ITS-90) -> Conservative Temperature (CT, deg C)
%       CT is proportional to potential enthalpy and is the recommended
%       temperature variable in TEOS-10.
%
%   Potential density anomaly referenced to 0 dbar (sigma_0):
%       sigma_0   = gsw_sigma0(SA, CT)
%       rho_theta = sigma_0 + 1000          [kg/m^3]
%
% SKIN LAYER REMOVAL AND INTERPOLATION:
%   All depth levels strictly shallower than cfg.z_skin are discarded.
%   Supply the profile returned by bpw.quality_control. The measurements
%   must span z_skin. Use linear interpolation within the observed range.
%
%   TEOS-10 variables SA_t, CT_t, pres_t on the truncated grid are
%   re-derived from the interpolated temp_t and sal_t rather than
%   directly interpolated, ensuring thermodynamic consistency.
%
% -------------------------------------------------------------------------
% INPUTS
% -------------------------------------------------------------------------
%   depth  [Nx1]   Depth (m, positive downward, monotonically increasing).
%   temp   [Nx1]   In-situ temperature (deg C, ITS-90).
%   sal    [Nx1]   Practical salinity (PSU).
%   lat    [scalar] Profile latitude (degrees North).
%   lon    [scalar] Profile longitude (degrees East).
%   Name-value options
%                    .z_skin  Skin layer base depth (m). Levels strictly
%                             shallower are discarded. Set to 0 to retain
%                             the full profile (e.g. OGCM data).
%
% -------------------------------------------------------------------------
% OUTPUTS  (all on the truncated grid, M levels, depth_t(1) = z_skin)
% -------------------------------------------------------------------------
%   rho_theta_t [Mx1]  Potential density referenced to 0 dbar (kg/m^3).
%   SA_t        [Mx1]  Absolute salinity (g/kg).
%   CT_t        [Mx1]  Conservative temperature (deg C).
%   depth_t     [Mx1]  Depth (m). depth_t(1) = cfg.z_skin.
%   temp_t      [Mx1]  In-situ temperature (deg C). Diagnostic/plot only.
%   sal_t       [Mx1]  Practical salinity (PSU).  Diagnostic/plot only.
%   pres_t      [Mx1]  Sea pressure (dbar).
%
% -------------------------------------------------------------------------
% DEPENDENCIES
% -------------------------------------------------------------------------
%   gsw_SA_from_SP, gsw_CT_from_t, gsw_sigma0,
%   gsw_p_from_z   (TEOS-10 GSW toolbox)
%
% =========================================================================

    arguments
        depth
        temp
        sal
        lat
        lon
        cfg.z_skin
    end

    depth = depth(:);
    temp  = temp(:);
    sal   = sal(:);
    z_skin = cfg.z_skin;

    % ------------------------------------------------------------------
    % STEP 1 — Evaluate temp and sal at exactly z_skin.
    %
    % ------------------------------------------------------------------
    temp_skin = interp1(depth, temp, z_skin, 'linear');
    sal_skin  = interp1(depth, sal,  z_skin, 'linear');

    % ------------------------------------------------------------------
    % STEP 2 — Discard levels strictly shallower than z_skin and prepend
    %          the interpolated z_skin level.
    %
    % Using strictly greater (depth > z_skin) prevents duplication when
    % z_skin is already present on the grid.
    % ------------------------------------------------------------------
    keep    = depth > z_skin;
    depth_t = [z_skin;    depth(keep)];
    temp_t  = [temp_skin; temp(keep)];
    sal_t   = [sal_skin;  sal(keep)];

    % ------------------------------------------------------------------
    % STEP 3 — Re-derive TEOS-10 variables on the truncated grid.
    %
    % SA_t, CT_t, rho_theta_t are recomputed from temp_t and sal_t rather
    % than directly interpolated, ensuring thermodynamic consistency on
    % the truncated grid. pres_t is derived from depth_t via gsw_p_from_z.
    % ------------------------------------------------------------------
    pres_t      = gsw_p_from_z(-depth_t, lat);
    SA_t        = gsw_SA_from_SP(sal_t, pres_t, lon, lat);
    CT_t        = gsw_CT_from_t(SA_t, temp_t, pres_t);
    rho_theta_t = gsw_sigma0(SA_t, CT_t) + 1000;

end
