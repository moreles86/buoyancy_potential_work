function [mld, wb_mld, result] = ebm(depth, wb, options)
% EBM Estimate mixed layer depth and WB at that depth.
%   bpw.ebm(depth, wb, method="delta_rho") uses a fixed density increment.
%   The default method "noise_adapted" takes instrumental and physical
%   noise estimates. See bpw.ebm_noise_adapted for the required inputs.

    arguments
        depth
        wb
        options.method = 'noise_adapted'
        options.delta_rho
        options.g
        options.var_inst
        options.sigma_inst
        options.var_phys
        options.sigma_phys
        options.var_rho_inst_ref
        options.var_rho_phys_ref
        options.alpha
    end

    args = namedargs2cell(rmfield(options, 'method'));
    switch options.method
        case 'noise_adapted'
            [mld, wb_mld, result] = bpw.ebm_noise_adapted(depth, wb, args{:});
        case 'delta_rho'
            [mld, wb_mld, result] = bpw.ebm_delta_rho(depth, wb, args{:});
        otherwise
            error('bpw:ebm:unknownMethod', ...
                'Unknown EBM method "%s". Expected noise_adapted or delta_rho.', options.method)
    end
end
