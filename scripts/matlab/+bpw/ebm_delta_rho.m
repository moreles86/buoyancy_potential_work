function [mld, wb_mld, result] = ebm_delta_rho(depth, wb, options)
% EBM_DELTA_RHO Estimate MLD with a fixed density increment.
%   Supply positive-downward depth (m) starting at z_skin and WB (J/m^3).
%   The default density increment is 0.015 kg/m^3 and g is 9.81 m/s^2.
%   The third output contains method, source, barrier and delta_rho.

    arguments
        depth
        wb
        options.delta_rho = 0.03 / 2
        options.g = 9.81
    end

    depth = double(depth(:));
    wb = double(wb(:));
    barrier = options.g * options.delta_rho * (depth - depth(1));

    % Skip the shared zero of WB and the barrier at the reference level.
    d = wb(2:end) - barrier(2:end);
    i = find(diff(sign(d)) ~= 0, 1, 'first');
    source = 'mixed_layer';
    if d(1) >= 0
        mld = depth(1);
        wb_mld = wb(1);
    elseif ~isempty(i)
        % d(i) corresponds to the full profile at index i + 1.
        k = i + 1;
        mld = depth(k) - d(i) * (depth(k+1) - depth(k)) / (d(i+1) - d(i));
        wb_mld = interp1(depth(2:end), wb(2:end), mld, 'linear');
    else
        mld = depth(end);
        wb_mld = wb(end);
        source = 'no_crossing';
    end

    result.method = 'delta_rho';
    result.source = source;
    result.barrier = barrier;
    result.delta_rho = options.delta_rho;
end
