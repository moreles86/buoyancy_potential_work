function [pres, temp, sal, depth, ok, msg] = quality_control(pres, temp, sal, lat, cfg)
% QUALITY_CONTROL
%   Validates and cleans a raw Argo profile before any scientific
%   computation. All input/output consistency checks for the pipeline
%   are centralised here. No other function in the pipeline performs
%   these checks.
%
% -------------------------------------------------------------------------
% OPERATIONS  (applied in order)
% -------------------------------------------------------------------------
%
%  (1) NaN REMOVAL
%      Any level where pres, temp, or sal is NaN is discarded. NaN values
%      arise from failed sensor readings, post-processing fill values, or
%      levels that were sampled but not transmitted. A NaN at any level
%      propagates through TEOS-10 and the WB integral, corrupting all
%      downstream results.
%
%  (2) PRESSURE SORTING
%      Levels are sorted to strictly ascending pressure order. The WB
%      trapezoidal integral and interp1 both require a monotonically
%      increasing depth grid.
%
%  (3) DUPLICATE REMOVAL
%      Exact duplicate pressure values are removed, keeping the first
%      occurrence. Duplicates arise from transmission errors or merging
%      of partial profiles.
%
%  (4) DEPTH COMPUTATION
%      Depth (m, positive downward) is computed from the cleaned pressure
%      vector using gsw_z_from_p after all QC steps, ensuring that
%      gsw_z_from_p never receives NaN input.
%
%  (5) MINIMUM LEVEL GUARD
%      The pipeline requires at least cfg.n_ref + 2 valid levels: one at
%      or above z_skin (for interpolation), cfg.n_ref levels strictly
%      below z_skin for noise estimation, and at least one level below
%      the reference layer for WB integration. If too few levels remain
%      after QC, the function returns ok = false and msg describes the
%      reason.
%
%  (6) SUFFICIENT LEVELS BELOW z_skin GUARD
%      After depth computation, the profile must have at least cfg.n_ref
%      levels strictly deeper than z_skin. If not, the noise estimators
%      cannot form the reference layer and ok = false is returned.
%
%  (7) COVERAGE OF z_skin
%      The cleaned grid must include a level at or above z_skin and
%      a level below it so the reference density can be interpolated.
%
% -------------------------------------------------------------------------
% INPUTS
% -------------------------------------------------------------------------
%   pres   [Nx1]   Raw sea pressure (dbar). May contain NaN, duplicates,
%                  or unsorted values.
%   temp   [Nx1]   Raw in-situ temperature (deg C, ITS-90).
%   sal    [Nx1]   Raw practical salinity (PSU).
%   lat    scalar  Profile latitude (degrees North). Required for
%                  gsw_z_from_p depth conversion.
%   Name-value options
%                    .z_skin   Skin layer base depth (m).
%                    .n_ref    Number of reference levels required below
%                              z_skin for noise estimation.
%
% -------------------------------------------------------------------------
% OUTPUTS
% -------------------------------------------------------------------------
%   pres   [Mx1]   Cleaned, sorted, duplicate-free sea pressure (dbar).
%   temp   [Mx1]   Temperature on the cleaned grid (deg C).
%   sal    [Mx1]   Salinity on the cleaned grid (PSU).
%   depth  [Mx1]   Depth (m, positive downward). depth = -gsw_z_from_p(pres, lat).
%   ok     logical  true if the profile passes all guards and the pipeline
%                   can proceed. false if the profile must be skipped.
%   msg    char     Human-readable description of the QC outcome.
%                   'ok' if all checks passed.
%                   Describes the failure reason if ok = false.
%
% =========================================================================

    arguments
        pres
        temp
        sal
        lat
        cfg.z_skin
        cfg.n_ref
    end

    pres = pres(:);
    temp = temp(:);
    sal  = sal(:);

    % ------------------------------------------------------------------
    % (1) NaN removal
    % ------------------------------------------------------------------
    valid     = ~isnan(pres) & ~isnan(temp) & ~isnan(sal);
    n_raw     = numel(pres);
    n_removed = n_raw - sum(valid);
    if n_removed > 0
        warning('bpw:quality_control:nanRemoved', ...
            '%d of %d levels removed due to NaN in pres/temp/sal.', ...
            n_removed, n_raw);
        pres = pres(valid);
        temp = temp(valid);
        sal  = sal(valid);
    end

    % ------------------------------------------------------------------
    % (2) Sort by ascending pressure
    % ------------------------------------------------------------------
    [pres, sort_idx] = sort(pres, 'ascend');
    temp = temp(sort_idx);
    sal  = sal(sort_idx);

    % ------------------------------------------------------------------
    % (3) Remove duplicate pressure levels (keep first occurrence)
    % ------------------------------------------------------------------
    [~, unique_idx] = unique(pres, 'first');
    n_dup = numel(pres) - numel(unique_idx);
    if n_dup > 0
        warning('bpw:quality_control:duplicatePressure', ...
            '%d duplicate pressure level(s) removed.', n_dup);
        pres = pres(unique_idx);
        temp = temp(unique_idx);
        sal  = sal(unique_idx);
    end

    % ------------------------------------------------------------------
    % (4) Depth computation
    %     Performed after all QC so gsw_z_from_p never receives NaN.
    %     gsw_z_from_p returns negative z; negate for positive-downward.
    % ------------------------------------------------------------------
    depth = -gsw_z_from_p(pres, lat);

    % ------------------------------------------------------------------
    % (5) Minimum total level guard
    %     Need at least n_ref + 2 levels for the pipeline to be
    %     meaningful: one level at or above z_skin for interpolation,
    %     n_ref levels below z_skin for noise estimation, and at least
    %     one level below the reference layer for WB integration.
    % ------------------------------------------------------------------
    min_levels = cfg.n_ref + 2;
    if numel(pres) < min_levels
        ok  = false;
        msg = sprintf(['insufficient_data: only %d valid level(s) after ' ...
            'QC; %d required (cfg.n_ref + 2 = %d + 2).'], ...
            numel(pres), min_levels, cfg.n_ref);
        return;
    end

    % ------------------------------------------------------------------
    % (6) Sufficient levels below z_skin
    %     The noise estimators require cfg.n_ref levels strictly deeper
    %     than z_skin to form the reference layer.
    % ------------------------------------------------------------------
    n_below = sum(depth > cfg.z_skin);
    if n_below < cfg.n_ref
        ok  = false;
        msg = sprintf(['insufficient_levels_below_zskin: only %d level(s) ' ...
            'strictly below z_skin = %.1f m; %d required (cfg.n_ref).'], ...
            n_below, cfg.z_skin, cfg.n_ref);
        return;
    end

    % (7) Require observations spanning the reference depth, as in Python.
    if ~(any(depth <= cfg.z_skin) && any(depth > cfg.z_skin))
        ok = false;
        msg = sprintf('zskin_not_bracketed: profile does not span z_skin=%.1f m.', cfg.z_skin);
        return
    end

    ok  = true;
    msg = 'ok';

end
