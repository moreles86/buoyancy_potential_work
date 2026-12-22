function [sigma_inst, var_inst, var_rho_inst_ref] = instrumental_noise( ...
    depth_t, SA_t, CT_t, pres_t, cfg)
% INSTRUMENTAL_NOISE
%   Estimates the instrumental noise variance of the WB profile arising
%   from Argo CTD sensor uncertainties in temperature (T), salinity (S),
%   and pressure (P), propagated through the TEOS-10 equation of state
%   and through the WB integral.
%
% =========================================================================
% SCIENTIFIC NOTES
% =========================================================================
%
% TEOS-10 Jacobians (TEOS-10 Manual App. A.15 and Millero et al. 2008):
%   d(Theta)/dT = c_p/c_p^0 ~ 1 +/- 2.5%; temperature term < 0.003% error.
%   d(SA)/dSP   = 35.16504/35 ~ 1.00472; salinity correction 0.17% of total.
%   Both negligible; sigma_temperature and sigma_salinity used directly.
%
% var_rho_inst_ref is evaluated at z_skin only (index 1).
%   The density at z_skin anchors WB = 0 and is always inside the mixed
%   layer.  Averaging over deeper levels risks including pycnocline water
%   in shallow mixed layer profiles.
%
% Exact discrete depth factor (Step 3):
%   sigma^2_WB_inst(k) = g^2 * var_rho_inst_ref *
%     [ sum_{j=1}^{k-1} w_j^2 + dz_k^2/4 + (z_k-z_skin)^2 - dz_k*(z_k-z_skin) ]
%   with the trapezoid weights of bpw.buoyancy_potential_work: w_1 = dz_2/2,
%   w_j = (dz_j + dz_{j+1})/2 for j >= 2, and dz_1 = 0.
%   Exact for any grid spacing; reduces to (z-z_skin)^2 only when
%   (z-z_skin) >> dz.
%
% =========================================================================
% SCIENTIFIC BACKGROUND
% =========================================================================
%
%   sigma^2_rho(z) = [rho_theta(z) * alpha(z) * sigma_temperature]^2
%                  + [rho_theta(z) * beta(z)  * sigma_salinity]^2
%                  + [kappa(z)               * sigma_pressure]^2
%
%   kappa = d(rho_theta)/dP through the t->Theta conversion chain only
%           (centred finite difference, delta_P = 0.1 dbar).
%
%   Cross terms vanish: sensor errors are mutually independent with zero
%   mean; E[delta_T * delta_S] = E[delta_T]*E[delta_S] = 0, etc.
%
% =========================================================================
% INPUTS
% =========================================================================
%   depth_t  [Mx1]   Depth (m, +downward). depth_t(1) = z_skin.
%   SA_t     [Mx1]   Absolute salinity (g/kg).
%   CT_t     [Mx1]   Conservative temperature (deg C).
%   pres_t   [Mx1]   Sea pressure (dbar). pres_t(1) = P_skin.
%   Name-value options
%              .g         Gravitational acceleration (default 9.81 m/s^2).
%              .z_skin    Reference depth (m).
%              .sigma_temperature   Temperature sensor uncertainty (deg C).
%              .sigma_salinity   Salinity sensor uncertainty (PSU).
%              .sigma_pressure   Pressure sensor uncertainty (dbar).
%
% =========================================================================
% OUTPUTS
% =========================================================================
%   sigma_inst       [Mx1]    Instrumental noise std of WB (J/m^3).
%   var_inst         [Mx1]    Instrumental noise variance of WB ((J/m^3)^2).
%   var_rho_inst_ref [scalar] Instrumental density variance at z_skin
%                             (kg/m^3)^2.
%
% =========================================================================
% DEPENDENCIES
% =========================================================================
%   gsw_sigma0, gsw_alpha, gsw_beta, gsw_CT_from_t, gsw_t_from_CT
%
% =========================================================================

    % ------------------------------------------------------------------
    arguments
        depth_t
        SA_t
        CT_t
        pres_t
        cfg.z_skin
        cfg.sigma_temperature
        cfg.sigma_salinity
        cfg.sigma_pressure
        cfg.g = 9.81
    end

    % STEP 1 — TEOS-10 expansion coefficients at every depth level.
    % ------------------------------------------------------------------
    depth_t = depth_t(:);
    SA_t = SA_t(:);
    CT_t = CT_t(:);
    pres_t = pres_t(:);
    rho_theta = gsw_sigma0(SA_t, CT_t) + 1000;           % kg/m^3
    alpha_gsw = gsw_alpha(SA_t, CT_t, pres_t);           % 1/K
    beta_gsw  = gsw_beta(SA_t, CT_t, pres_t);            % 1/(g/kg)

    % kappa: centred finite diff w.r.t. pressure argument of t->Theta only.
    delta_P   = 0.1;                                      % dbar
    t_insitu  = gsw_t_from_CT(SA_t, CT_t, pres_t);
    sig_plus  = gsw_sigma0(SA_t, gsw_CT_from_t(SA_t, t_insitu, pres_t + delta_P));
    sig_minus = gsw_sigma0(SA_t, gsw_CT_from_t(SA_t, t_insitu, pres_t - delta_P));
    kappa_gsw = (sig_plus - sig_minus) ./ (2 * delta_P); % kg/m^3/dbar

    var_rho = (rho_theta .* alpha_gsw .* cfg.sigma_temperature).^2 + ...
              (rho_theta .* beta_gsw  .* cfg.sigma_salinity).^2 + ...
              (kappa_gsw              .* cfg.sigma_pressure).^2;

    % ------------------------------------------------------------------
    % STEP 2 — var_rho_inst_ref at z_skin only (index 1).
    % ------------------------------------------------------------------
    var_rho_inst_ref = var_rho(1);   % index 1 = z_skin level

    % ------------------------------------------------------------------
    % STEP 3 — Exact discrete depth factor.
    %
    %   sigma^2_WB_inst(k) = g^2 * var_rho_inst_ref *
    %     [ sum_{j=1}^{k-1} w_j^2 + dz_k^2/4 + (z_k-z_skin)^2 - dz_k*(z_k-z_skin) ]
    % ------------------------------------------------------------------
    var_inst = cfg.g^2 .* var_rho_inst_ref .* depth_factor(depth_t, cfg.z_skin);
    sigma_inst = sqrt(var_inst);

end
