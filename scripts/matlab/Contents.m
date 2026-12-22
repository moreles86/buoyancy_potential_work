% Buoyancy Potential Work Toolbox
% Add scripts/matlab to the MATLAB path and call functions with bpw.
% Depths increase downwards in metres. The demo2 workflow requires TEOS-10 GSW.
%
% Profile preparation
%   bpw.quality_control           - Clean and order pressure, temperature and salinity.
%   bpw.compute_potential_density - Interpolate at z_skin and compute TEOS-10 density.
%
% Work and mixed layer depth
%   bpw.buoyancy_potential_work   - Integrate the density difference from z_skin.
%   bpw.instrumental_noise        - Propagate sensor uncertainty into WB.
%   bpw.physical_noise            - Estimate the physical component of WB variance.
%   bpw.ebm                       - Select noise_adapted (default) or delta_rho.
%   bpw.ebm_delta_rho             - Estimate MLD with a fixed density increment.
%   bpw.ebm_noise_adapted         - Return MLD, WB at MLD and crossing diagnostics.
%   bpw.n_negative_first_crossing - Count negative samples in the first excursion.
%
% Examples in demo/matlab
%   demo1 - Buoyancy work and fixed-threshold MLD from an Argo profile.
%   demo2 - Two-pass noise-adapted MLD estimation.
