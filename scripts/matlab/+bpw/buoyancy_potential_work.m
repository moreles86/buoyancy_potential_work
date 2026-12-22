function WB = buoyancy_potential_work(depth_t, rho_theta_t, cfg)
% BUOYANCY_POTENTIAL_WORK
%   Computes the Work done by Buoyancy (WB) profile by trapezoidal
%   integration from z_skin downward on a pre-truncated depth grid.
%
% -------------------------------------------------------------------------
% SCIENTIFIC BACKGROUND
% -------------------------------------------------------------------------
% WB(z) represents the energy per unit volume required to displace a water
% parcel at depth z adiabatically to the integration origin z_skin:
%
%   WB(z) = -g * integral_{z_skin}^{z} [rho_theta(gamma) - rho_theta(z)] dgamma
%
% Discretised with positive-downward depth convention:
%
%   WB(k) = -g * trapz(depth_t(1:k), rho_theta_t(1:k) - rho_theta_t(k))
%
% Properties:
%   - WB(1) = 0 always (zero-length integration path at z_skin).
%   - WB(z) > 0 in a stably stratified column below z_skin.
%   - WB(z) ~ 0 throughout a perfectly homogeneous mixed layer.
%   - WB(z) increases rapidly below the mixed layer base.
%
% The truncated grid (depth_t, rho_theta_t) with depth_t(1) = z_skin is
% prepared by bpw.compute_potential_density before calling this function.
%
% -------------------------------------------------------------------------
% INPUTS
% -------------------------------------------------------------------------
%   depth_t     [Mx1]  Depth on truncated grid (m, positive downward).
%                      depth_t(1) = z_skin. Monotonically increasing.
%   rho_theta_t [Mx1]  Potential density on truncated grid (kg/m^3).
%   Name-value options
%                        .g  Gravitational acceleration (default 9.81 m/s^2).
%
% -------------------------------------------------------------------------
% OUTPUTS
% -------------------------------------------------------------------------
%   WB  [Mx1]  Work done by Buoyancy (J/m^3 = Pa). WB(1) = 0.
%
% =========================================================================

    arguments
        depth_t
        rho_theta_t
        cfg.g = 9.81
    end

    depth_t     = depth_t(:);
    rho_theta_t = rho_theta_t(:);
    M           = numel(depth_t);

    % ------------------------------------------------------------------
    % Trapezoidal integration from z_skin downward.
    %
    %   WB(k) = -g * trapz(depth_t(1:k), rho_theta_t(1:k) - rho_theta_t(k))
    %
    % For stable stratification rho_theta_t(gamma) < rho_theta_t(z_k) for
    % all gamma above z_k, so the integrand is non-positive and the trapz
    % result is non-positive. The leading -g makes WB >= 0.
    % WB(1) = 0 by definition (zero-length integration path at z_skin).
    % ------------------------------------------------------------------
    WB = zeros(M, 1);

    for k = 2:M
        integrand = rho_theta_t(1:k) - rho_theta_t(k);
        WB(k)     = -cfg.g * trapz(depth_t(1:k), integrand);
    end

end
