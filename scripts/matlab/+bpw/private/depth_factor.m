function factor = depth_factor(depth, z_skin)
% DEPTH_FACTOR Discrete variance factor for the trapezoidal WB integral.
%   Both noise components use the same weights on the truncated grid.
    depth = depth(:);
    dz = [0; diff(depth)];
    D = depth - z_skin;
    wi = (dz(1:end-1) + dz(2:end)) / 2;
    sum_w2 = [0; cumsum(wi.^2)] + dz.^2 / 4;
    factor = max(sum_w2 + D.^2 - dz .* D, 0);
end
