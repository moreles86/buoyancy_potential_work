function count = n_negative_first_crossing(wb, result)
% N_NEGATIVE_FIRST_CROSSING Count negative samples in the first excursion.
%   Use the WB profile and result from the same noise-adapted EBM call.
%   Count only consecutive levels strictly below the lower envelope.
%   A positive first excursion or no outward crossing gives zero.

    wb = wb(:);
    epsilon = result.epsilon(:);
    above = wb > epsilon;
    below = wb < -epsilon;
    outward = (~above(1:end-1) & above(2:end)) | ...
              (~below(1:end-1) & below(2:end));
    first = find(outward, 1, 'first') + 1;
    count = 0;
    if ~isempty(first) && below(first)
        stop = find(~below(first:end), 1, 'first');
        if isempty(stop)
            count = numel(wb) - first + 1;
        else
            count = stop - 1;
        end
    end
end
