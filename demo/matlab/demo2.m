%% Demo 2 - EBM Noise-Adapted
% Add the TEOS-10 GSW toolbox to the MATLAB path before running this example.
% The Python and MATLAB demos use the same synthetic North Atlantic profile.

cfg = struct('g', 9.81, 'alpha', 0.05, 'z_skin', 10, 'n_ref', 3, ...
             'sigma_T', 0.002, 'sigma_S', 0.01, 'sigma_P', 2.4);
lat = 45;
lon = -30;
profile = readmatrix('../data/demo2.csv', ...
                     'NumHeaderLines', 1);
pres = profile(:, 1);
temp = profile(:, 2);
sal = profile(:, 3);

%% Prepare the profile and integrate buoyancy work from z_skin downwards
[pres, temp, sal, depth, ok, message] = bpw.quality_control( ...
    pres, temp, sal, lat, z_skin=cfg.z_skin, n_ref=cfg.n_ref);
if ~ok
    error('bpw:demo2:profile', '%s', message)
end
[rho, SA, CT, depth_t, temp_t, sal_t, pres_t] = ...
    bpw.compute_potential_density(depth, temp, sal, lat, lon, z_skin=cfg.z_skin);
wb = bpw.buoyancy_potential_work(depth_t, rho, g=cfg.g);

%% Pass 1 - Instrumental noise only
[sigma_inst, var_inst, var_rho_inst] = ...
    bpw.instrumental_noise(depth_t, SA, CT, pres_t, z_skin=cfg.z_skin, ...
        sigma_temperature=cfg.sigma_T, sigma_salinity=cfg.sigma_S, ...
        sigma_pressure=cfg.sigma_P, g=cfg.g);
zero_noise = zeros(size(wb));
[mld_preliminary, ~, ~] = bpw.ebm(depth_t, wb, ...
    var_inst=var_inst, sigma_inst=sigma_inst, ...
    var_phys=zero_noise, sigma_phys=zero_noise, ...
    var_rho_inst_ref=var_rho_inst, var_rho_phys_ref=0, alpha=cfg.alpha);

%% Pass 2 - Include physical noise when the reference layer is deep enough
% MATLAB index 1 is z_skin. Python index 0 is the same reference level.
if mld_preliminary >= depth_t(cfg.n_ref + 1)
    [sigma_phys, var_phys, var_rho_phys, var_resid, n_levels] = ...
        bpw.physical_noise(depth_t, rho, var_rho_inst, mld_preliminary, ...
            z_skin=cfg.z_skin, n_ref=cfg.n_ref, g=cfg.g);
else
    sigma_phys = zero_noise;
    var_phys = zero_noise;
    var_rho_phys = 0;
    var_resid = NaN;
    n_levels = 0;
end

[mld, wb_mld, result] = bpw.ebm(depth_t, wb, ...
    var_inst=var_inst, sigma_inst=sigma_inst, ...
    var_phys=var_phys, sigma_phys=sigma_phys, ...
    var_rho_inst_ref=var_rho_inst, var_rho_phys_ref=var_rho_phys, alpha=cfg.alpha);

result.var_resid = var_resid;
result.n_ref_levels = n_levels;
fprintf('Preliminary MLD = %.3f m\n', mld_preliminary);
fprintf('MLD = %.3f m (%s)\n', mld, result.source);
fprintf('WB at MLD = %.4f J/m^3\n', wb_mld);
fprintf('Crossings = %d, reference levels = %d\n', result.n_cross, n_levels);
fprintf('Instrumental density variance = %.4e (kg/m^3)^2\n', var_rho_inst);
fprintf('Physical density variance = %.4e (kg/m^3)^2\n', var_rho_phys);

%% Diagnostic profiles
FS = 22;   % Base font size (points).

FS_axis   = FS;
FS_label  = FS + 1;
FS_title  = FS;
FS_legend = FS - 2;
FS_super  = FS + 2;

% =====================================================================
% Unpack result
% =====================================================================
epsilon            = result.epsilon;
sigma_inst         = result.sigma_inst;
sigma_phys         = result.sigma_phys;
sigma_total        = result.sigma_total;
source         = result.source;
z_cross_shallow    = result.z_cross_shallow;
z_cross_deep       = result.z_cross_deep;
z_inversion_onset  = result.z_inversion_onset;
z_inversion_bottom = result.z_inversion_bottom;

% Logical flags for conditional plotting
show_crossings = any(strcmp(source, {'intermittent_stratification', ...
                                       'unstable_stratification', ...
                                       'upper_density_inversion', ...
                                       'complex_stratification'}));
show_inversion = ~isnan(z_inversion_onset);   % true only for upper_density_inversion

% =====================================================================
% Axis ranges
% =====================================================================
sigma_t   = rho - 1000;
rho_range = [min(sigma_t), max(sigma_t)];
rho_pad   = 0.05 * max(diff(rho_range), 1e-4);
rho_xlim  = [rho_range(1) - rho_pad, rho_range(2) + rho_pad];

wb_max  = max(abs([wb; epsilon])) * 1.10;
wb_xlim = [-wb_max, wb_max];

sig_max  = max([sigma_inst; sigma_phys; sigma_total]) * 1.10;
sig_xlim = [0, max(sig_max, 1e-10)];

y_lim = [depth_t(1), depth_t(end) * 1.02];

% =====================================================================
% Figure
% =====================================================================
figure('Name','MLD Diagnostic','NumberTitle','off', ...
       'Position',[80 80 1300 800]);

% ------------------------------------------------------------------
% Panel 1 — Potential density anomaly
% ------------------------------------------------------------------
ax1 = subplot(1,3,1);
plot(sigma_t, depth_t, 'b-', 'LineWidth', 2.0);
hold on;
leg1 = {'\sigma_\theta'};
if ~isnan(mld)
    plot(rho_xlim, [mld mld], 'r--', 'LineWidth', 2.0);
    leg1{end+1} = 'MLD';
end
if show_crossings
    plot(rho_xlim, [z_cross_shallow z_cross_shallow], ...
        'g--', 'LineWidth', 2.0);
    leg1{end+1} = 'z_{cross,shallow}';
    plot(rho_xlim, [z_cross_deep z_cross_deep], ...
        'Color', [1 0.5 0], 'LineStyle', '--', 'LineWidth', 2.0);
    leg1{end+1} = 'z_{cross,deep}';
end
if show_inversion
    plot(rho_xlim, [z_inversion_onset z_inversion_onset], ...
        'c--', 'LineWidth', 2.0);
    leg1{end+1} = 'z_{inv,onset}';
    if ~isnan(z_inversion_bottom)
        plot(rho_xlim, [z_inversion_bottom z_inversion_bottom], ...
            'Color', [0.5 0 0.5], 'LineStyle', '--', 'LineWidth', 2.0);
        leg1{end+1} = 'z_{inv,bottom}';
    end
end
set(ax1, 'YDir','reverse', 'FontSize',FS_axis);
xlim(rho_xlim); ylim(y_lim);
xlabel('\sigma_\theta  (kg m^{-3})', 'FontSize',FS_label);
ylabel('Depth  (m)',                 'FontSize',FS_label);
title('Potential Density Anomaly',   'FontSize',FS_title, 'FontWeight','bold');
legend(leg1, 'Location','best', 'FontSize',FS_legend);
grid on; box on;

% ------------------------------------------------------------------
% Panel 2 — WB with noise envelope
% ------------------------------------------------------------------
ax2 = subplot(1,3,2);
fill([-epsilon; flipud(epsilon)], ...
     [depth_t;  flipud(depth_t)], ...
     [0.80 0.80 0.80], 'EdgeColor','none', ...
     'DisplayName','\pm\epsilon  (noise envelope)');
hold on;
plot(wb, depth_t, 'b-', 'LineWidth', 2.2, 'DisplayName','WB(z)');
plot([0 0], [depth_t(1) depth_t(end)], 'k:', 'LineWidth', 1.2, ...
    'HandleVisibility','off');
if ~isnan(mld)
    plot(wb_xlim, [mld mld], 'r--', 'LineWidth', 2.0, 'DisplayName','MLD');
end
if show_crossings
    plot(wb_xlim, [z_cross_shallow z_cross_shallow], ...
        'g--', 'LineWidth', 2.0, 'DisplayName','z_{cross,shallow}');
    plot(wb_xlim, [z_cross_deep z_cross_deep], ...
        'Color', [1 0.5 0], 'LineStyle', '--', 'LineWidth', 2.0, ...
        'DisplayName','z_{cross,deep}');
end
if show_inversion
    plot(wb_xlim, [z_inversion_onset z_inversion_onset], ...
        'c--', 'LineWidth', 2.0, 'DisplayName','z_{inv,onset}');
    if ~isnan(z_inversion_bottom)
        plot(wb_xlim, [z_inversion_bottom z_inversion_bottom], ...
            'Color', [0.5 0 0.5], 'LineStyle', '--', 'LineWidth', 2.0, ...
            'DisplayName','z_{inv,bottom}');
    end
end
set(ax2, 'YDir','reverse', 'FontSize',FS_axis);
xlim(wb_xlim); ylim(y_lim);
xlabel('WB  (J m^{-3})', 'FontSize',FS_label);
ylabel('Depth  (m)',     'FontSize',FS_label);
title('Work Done by Buoyancy', 'FontSize',FS_title, 'FontWeight','bold');
legend('Location','best', 'FontSize',FS_legend);
grid on; box on;

% ------------------------------------------------------------------
% Panel 3 — Noise decomposition
% ------------------------------------------------------------------
ax3 = subplot(1,3,3);
plot(sigma_inst,  depth_t, 'm--', 'LineWidth', 2.0, ...
    'DisplayName','\sigma_{inst}');
hold on;
plot(sigma_phys,  depth_t, 'c-',  'LineWidth', 2.0, ...
    'DisplayName','\sigma_{phys}');
plot(sigma_total, depth_t, 'k:',  'LineWidth', 2.4, ...
    'DisplayName','\sigma_{total}');
set(ax3, 'YDir','reverse', 'FontSize',FS_axis);
xlim(sig_xlim); ylim(y_lim);
xlabel('\sigma_{WB}  (J m^{-3})', 'FontSize',FS_label);
ylabel('Depth  (m)',              'FontSize',FS_label);
title('Noise Decomposition',      'FontSize',FS_title, 'FontWeight','bold');
legend('Location','best', 'FontSize',FS_legend);
grid on; box on;

% =====================================================================
% Super-title
% =====================================================================
if isnan(mld)
    mld_str = 'MLD = NaN';
else
    mld_str = sprintf('MLD = %.1f m', mld);
end
sgtitle(sprintf('MLD Diagnostic  [%s]     %s', source, mld_str), ...
    'FontSize',FS_super, 'FontWeight','bold', 'Interpreter','none');
