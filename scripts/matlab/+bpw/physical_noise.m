function [sigma_phys, var_phys, var_rho_phys_ref, var_resid, n_levels] = ...
        physical_noise(depth_t, rho_theta_t, var_rho_inst_ref, mld_preliminary, cfg)
% PHYSICAL_NOISE Estimate physical WB noise over the preliminary mixed layer.
%   Fit a linear density trend from z_skin through the preliminary MLD.
%   Subtract the instrumental variance from the residual variance, then
%   propagate the nonnegative remainder to WB on the full depth grid.
%   The fit uses at least n_ref samples, as in the Python function.
%   Demo 2 skips this call if the preliminary layer is too shallow.
%
%   Inputs use positive-downward depth (m), potential density (kg/m^3),
%   reference density variance ((kg/m^3)^2) and preliminary MLD (m).
%   Name-value options are z_skin (m), n_ref (default 3) and g (default 9.81 m/s^2).
%
%   The outputs are WB standard deviation and variance, physical density
%   variance, residual density variance and the number of fitted levels.

    arguments
        depth_t
        rho_theta_t
        var_rho_inst_ref
        mld_preliminary
        cfg.z_skin
        cfg.n_ref = 3
        cfg.g = 9.81
    end

    depth_t = depth_t(:);
    rho_theta_t = rho_theta_t(:);
    n_mld = sum(depth_t <= mld_preliminary);
    n_levels = min(numel(depth_t), max(n_mld, cfg.n_ref));
    depth_ref = depth_t(1:n_levels);
    rho_ref = rho_theta_t(1:n_levels);
    p_fit = polyfit(depth_ref, rho_ref, 1);
    resid = rho_ref - polyval(p_fit, depth_ref);
    var_resid = sum(resid.^2) / max(1, n_levels - 2);
    var_rho_phys_ref = max(0, var_resid - var_rho_inst_ref);
    var_phys = cfg.g^2 .* var_rho_phys_ref .* depth_factor(depth_t, cfg.z_skin);
    sigma_phys = sqrt(var_phys);
end
