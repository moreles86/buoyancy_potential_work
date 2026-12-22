function [MLD, wb_mld, result] = ebm_noise_adapted(depth, WB, options)
% EBM_NOISE_ADAPTED
%   Combines instrumental and physical noise into the total noise envelope
%   epsilon(z) and assigns the MLD via a seven-outcome decision tree.
%
% =========================================================================
% SIGN-CHANGE FUNCTIONS
% =========================================================================
%   Two signed functions detect departures from homogeneity:
%
%   f_plus(z)  = WB(z)  - epsilon(z)   [positive-side departure]
%   f_minus(z) = -epsilon(z) - WB(z)   [negative-side departure]
%
%   f_plus  > 0: WB exceeds the positive envelope (stratification).
%   f_minus > 0: WB is more negative than the negative envelope
%                (density inversion detectable by the EBMNA criterion).
%   Both f_plus(z_skin) = 0 and f_minus(z_skin) = 0 by construction
%   since epsilon(z_skin) = 0 and WB(z_skin) = 0.
%
%   Crossings are detected independently on each side and pooled.
%   Each crossing depth is interpolated using the correct signed function,
%   giving the exact intersection of the signed WB curve with the
%   appropriate envelope boundary (+epsilon or -epsilon).
%
% =========================================================================
% DECISION TREE
% =========================================================================
%   Evaluated top-to-bottom; first matching branch wins.
%   n_cross = n_outward_p + n_inward_p + n_outward_n + n_inward_n.
%   A finite MLD is always >= depth(2), the first level below z_skin: a
%   crossing at z_skin (index 1) is caught by Branch 2 or by the z_skin
%   anchor guards of Branches 4, 5 and 6.
%
%   Branch 1 — n_cross == 0:
%     homogeneous_column.  MLD = NaN.
%
%   Branch 2 — n_cross == 1 and all(f_plus(2:N) > 0):
%     fully_stratified.  Single positive-side z_skin anchor.  MLD = NaN.
%
%   Branch 3 — n_cross == 1 and ~isempty(out_p):
%     mixed_layer.  One genuine positive-side crossing.
%     MLD interpolated using f_plus at out_p(1).
%
%   Branch 4 — isempty(out_n) and n_cross > 1:
%     intermittent_stratification.  Multiple positive-side crossings only.
%     MLD = depths_out_p(1) if out_p(1) > 1, else NaN (z_skin anchor).
%
%   Branch 5 — isempty(out_p) and ~isempty(out_n):
%     unstable_stratification.  All crossings on negative side only.
%     MLD = depths_out_n(1) if out_n(1) > 1, else NaN (z_skin anchor).
%
%   Branch 6 — n_outward_n == 1 and n_inward_n == 1 and ~isempty(out_p) and
%              out_n(1) < out_p(1):
%     upper_density_inversion.  Single bounded inversion that is the first
%     departure from the homogeneous layer, followed by stratification.
%     MLD = depths_out_n(1) if out_n(1) > 1, else NaN (z_skin anchor).
%
%   Branch 7 — otherwise:
%     complex_stratification.  Stratification followed by inversion, or
%     several negative excursions (e.g. closed inversion, stratification,
%     second inversion).  MLD = NaN; inversion fields are not computed.
%
% =========================================================================
% INVERSION CHARACTERISATION (Branch 6 only)
% =========================================================================
%   Computed only when source is 'upper_density_inversion'.
%   Describes the first negative-side outward crossing:
%
%   z_inversion_onset  : depth where WB first exits the negative envelope.
%   z_inversion_bottom : depth where WB first returns inside the negative
%                        envelope after z_inversion_onset. NaN if not
%                        resolved at the bottom of the profile.
%   wb_min_at_dens_inv : min(WB) strictly inside the first inversion layer.
%   wb_norm_at_dens_inv: WB / (-epsilon) at the level of wb_min_at_dens_inv.
%                        Dimensionless, always > 1.
%
%   All four fields are NaN for Branches 1-5 and 7.
%
% =========================================================================
% CLIMATOLOGY NOTE
% =========================================================================
%   MLD and WB(MLD) climatologies: mixed_layer and intermittent_stratification
%   only, restricted to finite MLD (same population for both, WB(MLD) > 0).
%   homogeneous_column, fully_stratified, unstable_stratification,
%   upper_density_inversion and complex_stratification are excluded.
%
% =========================================================================
% INPUTS
% =========================================================================
%   depth            [Nx1]  Depth (m, +downward). depth(1) = z_skin.
%   WB               [Nx1]  Work done by Buoyancy (J/m^3). WB(1) = 0.
%   var_inst         [Nx1]  Instrumental WB variance ((J/m^3)^2).
%   sigma_inst       [Nx1]  Instrumental WB std dev (J/m^3).
%   var_phys         [Nx1]  Physical WB variance ((J/m^3)^2).
%   sigma_phys       [Nx1]  Physical WB std dev (J/m^3).
%   var_rho_inst_ref [1x1]  Instrumental density variance at z_skin (kg/m^3)^2.
%   var_rho_phys_ref [1x1]  Physical density variance (kg/m^3)^2.
%   alpha            Two-sided significance level (default 0.05).
%
% =========================================================================
% OUTPUTS
% =========================================================================
%   MLD    [1x1]  Mixed Layer Depth (m). NaN if undetermined.
%   wb_mld [1x1]  Linearly interpolated WB at MLD (J/m^3), or NaN.
%   result struct Fields:
%     .source           'homogeneous_column'         |
%                           'fully_stratified'           |
%                           'mixed_layer'                |
%                           'intermittent_stratification'   |
%                           'unstable_stratification'    |
%                           'upper_density_inversion' |
%                           'complex_stratification'
%     .epsilon              [Nx1]  Positive noise envelope (J/m^3).
%     .sigma_total          [Nx1]  Total noise std dev (J/m^3).
%     .sigma_inst           [Nx1]  Instrumental noise std dev (J/m^3).
%     .sigma_phys           [Nx1]  Physical noise std dev (J/m^3).
%     .var_rho_inst_ref     [1x1]  Instrumental density variance (kg/m^3)^2.
%     .var_rho_phys_ref     [1x1]  Physical density variance (kg/m^3)^2.
%     .z_alpha2             [1x1]  Normal quantile used for the envelope.
%     .n_cross              [1x1]  Total crossings (both sides combined).
%     .n_outward_p          [1x1]  Outward crossings on positive side.
%     .n_inward_p           [1x1]  Inward crossings on positive side.
%     .n_outward_n          [1x1]  Outward crossings on negative side.
%     .n_inward_n           [1x1]  Inward crossings on negative side.
%     .z_cross_shallow      [1x1]  Shallowest crossing depth (m). NaN if none.
%     .z_cross_deep         [1x1]  Deepest crossing depth (m). NaN if none.
%     .z_inversion_onset    [1x1]  Inversion onset depth (m). NaN outside Branch 6.
%     .z_inversion_bottom   [1x1]  Inversion end depth (m). NaN outside
%                                   Branch 6.
%     .wb_min_at_dens_inv   [1x1]  min(WB) inside first inversion layer (J/m^3).
%                                   NaN outside Branch 6.
%     .wb_norm_at_dens_inv  [1x1]  WB/(-epsilon) at wb_min_at_dens_inv level.
%                                   Dimensionless, > 1. NaN outside Branch 6.
%
% =========================================================================

    arguments
        depth
        WB
        options.var_inst
        options.sigma_inst
        options.var_phys
        options.sigma_phys
        options.var_rho_inst_ref
        options.var_rho_phys_ref
        options.alpha = 0.05
    end

    depth    = depth(:);
    WB       = WB(:);
    var_inst = options.var_inst(:);
    var_phys = options.var_phys(:);
    N        = numel(depth);

    % ------------------------------------------------------------------
    % Noise envelope: epsilon = z_{alpha/2} * sigma_total.
    % epsilon(z_skin) = 0 since depth_factor(z_skin) = 0.
    % ------------------------------------------------------------------
    var_total   = var_inst + var_phys;
    sigma_total = sqrt(max(var_total, 0));
    z_alpha2    = sqrt(2) * erfcinv(options.alpha);
    epsilon     = z_alpha2 .* sigma_total;

    % ------------------------------------------------------------------
    % Signed sign-change functions.
    % f_plus  > 0: stratification (WB above positive envelope).
    % f_minus > 0: density inversion (WB below negative envelope).
    % ------------------------------------------------------------------
    f_plus  =  WB - epsilon;
    f_minus = -epsilon - WB;

    % ------------------------------------------------------------------
    % Crossing detection — independently on each side.
    % Outward: f transitions from <= 0 to > 0 (departure from envelope).
    % Inward:  f transitions from >  0 to <= 0 (return to envelope).
    % interp_f: linear interpolation of the exact crossing depth using
    %           the correct signed function.
    % ------------------------------------------------------------------
    interp_f = @(f, idx) depth(idx) - f(idx) .* ...
        (depth(idx+1) - depth(idx)) ./ (f(idx+1) - f(idx));

    out_p = find(f_plus(1:end-1) <= 0 & f_plus(2:end) >  0);  % positive outward
    in_p  = find(f_plus(1:end-1) >  0 & f_plus(2:end) <= 0);  % positive inward
    out_n = find(f_minus(1:end-1) <= 0 & f_minus(2:end) >  0); % negative outward
    in_n  = find(f_minus(1:end-1) >  0 & f_minus(2:end) <= 0); % negative inward

    n_outward_p = numel(out_p);
    n_inward_p  = numel(in_p);
    n_outward_n = numel(out_n);
    n_inward_n  = numel(in_n);
    n_cross     = n_outward_p + n_inward_p + n_outward_n + n_inward_n;

    % Interpolated crossing depths for each crossing type
    depths_out_p = interp_f(f_plus,  out_p);
    depths_in_p  = interp_f(f_plus,  in_p);
    depths_out_n = interp_f(f_minus, out_n);
    depths_in_n  = interp_f(f_minus, in_n);

    % Shallowest and deepest crossing across all types
    all_cross_depths = [depths_out_p; depths_in_p; ...
                        depths_out_n; depths_in_n];
    if isempty(all_cross_depths)
        z_cross_shallow = NaN;
        z_cross_deep    = NaN;
    else
        z_cross_shallow = min(all_cross_depths);
        z_cross_deep    = max(all_cross_depths);
    end

    % Default inversion fields — overwritten in Branch 6
    z_inversion_onset   = NaN;
    z_inversion_bottom  = NaN;
    wb_min_at_dens_inv  = NaN;
    wb_norm_at_dens_inv = NaN;

    % ------------------------------------------------------------------
    % Decision tree — top-to-bottom, first match wins.
    % ------------------------------------------------------------------

    if n_cross == 0
        % No departures from either envelope side
        MLD        = NaN;
        source = 'homogeneous_column';

    elseif n_cross == 1 && all(f_plus(2:N) > 0)
        % Single positive-side z_skin anchor: stratified from z_skin downward
        MLD        = NaN;
        source = 'fully_stratified';

    elseif n_cross == 1 && ~isempty(out_p)
        % One genuine positive-side crossing: interpolate MLD at out_p(1)
        k_first = out_p(1) + 1;   % first level where f_plus > 0
        MLD = depth(k_first-1) - f_plus(k_first-1) * ...
            (depth(k_first) - depth(k_first-1)) / ...
            (f_plus(k_first) - f_plus(k_first-1));
        source = 'mixed_layer';

    elseif isempty(out_n) && n_cross > 1
        % Multiple positive-side crossings only.
        % out_p(1)==1: z_skin anchor, no homogeneous layer -> MLD = NaN.
        % out_p(1) > 1: homogeneous layer exists -> MLD = depths_out_p(1).
        source = 'intermittent_stratification';
        if out_p(1) == 1
            MLD = NaN;
        else
            MLD = depths_out_p(1);
        end

    elseif isempty(out_p) && ~isempty(out_n)
        % All crossings on negative side only: unstable stratification.
        % out_n(1)==1: z_skin anchor, no homogeneous layer -> MLD = NaN.
        % out_n(1) > 1: homogeneous layer exists -> MLD = depths_out_n(1).
        source = 'unstable_stratification';
        if out_n(1) == 1
            MLD = NaN;
        else
            MLD = depths_out_n(1);
        end

    elseif n_outward_n == 1 && n_inward_n == 1 && ~isempty(out_p) && out_n(1) < out_p(1)
        % Single bounded inversion that is the first departure from the
        % homogeneous layer, followed by stratification.  n_outward_n == 1
        % is required: n_inward_n == 1 alone also admits a closed inversion,
        % then stratification, then a second open inversion (n_outward_n == 2),
        % which belongs to complex_stratification.  ~isempty(out_p) is
        % evaluated before out_p(1) to avoid indexing an empty array.
        % out_n(1)==1: z_skin anchor -> MLD = NaN.
        % out_n(1) > 1: MLD = depths_out_n(1).
        source = 'upper_density_inversion';
        if out_n(1) == 1
            MLD = NaN;
        else
            MLD = depths_out_n(1);
        end

    else
        % Complex pattern: stratification followed by inversion, or several
        % negative excursions (e.g. closed inversion, stratification, second
        % inversion).  An inversion followed by stratification is always
        % closed, because WB must leave the negative envelope to exceed +epsilon.
        MLD        = NaN;
        source = 'complex_stratification';
    end

    % ------------------------------------------------------------------
    % Inversion characterisation — computed only for Branch 6
    % (upper_density_inversion): a single bounded inversion that is the
    % first departure from homogeneity, followed by stratification.
    % Not computed for any other source.
    % ------------------------------------------------------------------
    if strcmp(source, 'upper_density_inversion')
        % Inversion onset: first negative-side outward crossing
        z_inversion_onset = depths_out_n(1);

        % Inversion end: first negative-side inward crossing after out_n(1)
        idx_bottom = in_n(in_n > out_n(1));
        if ~isempty(idx_bottom)
            z_inversion_bottom = interp_f(f_minus, idx_bottom(1));
            % Levels strictly inside the first inversion layer
            inv_levels = (out_n(1)+1) : idx_bottom(1);
        else
            % Inversion not resolved: extends to profile bottom
            inv_levels = (out_n(1)+1) : N;
        end

        % Strongest inversion: most negative WB within the inversion layer.
        % Normalised strength: WB / (-epsilon) at that level. Always > 1.
        [wb_min_at_dens_inv, k_min] = min(WB(inv_levels));
        k_min               = inv_levels(1) + k_min - 1;
        wb_norm_at_dens_inv = WB(k_min) / (-epsilon(k_min));
    end

    % ------------------------------------------------------------------
    % Assemble result structure
    % ------------------------------------------------------------------
    wb_mld = NaN;
    if ~isnan(MLD)
        wb_mld = interp1(depth, WB, MLD, 'linear');
    end
    result.source               = source;
    result.epsilon              = epsilon;
    result.sigma_total          = sigma_total;
    result.sigma_inst           = options.sigma_inst(:);
    result.sigma_phys           = options.sigma_phys(:);
    result.var_rho_inst_ref     = options.var_rho_inst_ref;
    result.var_rho_phys_ref     = options.var_rho_phys_ref;
    result.z_alpha2             = z_alpha2;
    result.n_cross              = n_cross;
    result.n_outward_p          = n_outward_p;
    result.n_inward_p           = n_inward_p;
    result.n_outward_n          = n_outward_n;
    result.n_inward_n           = n_inward_n;
    result.z_cross_shallow      = z_cross_shallow;
    result.z_cross_deep         = z_cross_deep;
    result.z_inversion_onset    = z_inversion_onset;
    result.z_inversion_bottom   = z_inversion_bottom;
    result.wb_min_at_dens_inv   = wb_min_at_dens_inv;
    result.wb_norm_at_dens_inv  = wb_norm_at_dens_inv;

end
