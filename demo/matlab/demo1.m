%% Demo 1 - Buoyancy work and fixed-threshold MLD
% The toolbox uses positive-downward depth. The figure uses negative z.

clearvars; close all; clc

%% 1. Load data
% These Argo profiles had a value interpolated to -10 m.

iargo = 3;
profiles = {'D5903264_520.mat', 'D1900039_112.mat', 'D1900044_079.mat'};
profile = load(['../data/' profiles{iargo}]);
[depth, order] = sort(-profile.z(:));
rho = profile.rho(:);
rho = rho(order);
z = -depth;

%% 2. Compute the Work done by buoyancy
% The input files contain sigma_0 and include the reference level.
keep = depth >= 10;
depth_t = depth(keep);
z_wb = -depth_t;
WB = bpw.buoyancy_potential_work(depth_t, rho(keep) + 1000);

%% 3. Estimate mixed layer depth with a fixed density increment
[mld, wb_mld, result] = bpw.ebm(depth_t, WB, method="delta_rho");
fprintf('Density increment = %.3f kg/m^3\n', result.delta_rho);
fprintf('MLD = %.3f m (%s)\n', mld, result.source);
fprintf('WB at MLD = %.4f J/m^3\n', wb_mld);

%% 4. Figure

close all
figure(1)
tf = tiledlayout(1,1);
ax1 = axes(tf);
plot(ax1,rho,z,'-b','linewidth',3); grid on; xlabel('\sigma_0 (kg\cdotm^{-3})'); ylabel('Depth (m)');
xlim([min(rho) max(rho)]); ylim([min(z) max(z)])
ax1.XColor = 'b';
ax1.YColor = 'b';

ax2 = axes(tf);
plot(ax2,WB,z_wb,'-r','linewidth',3); xlabel('WB (J\cdotm^{-3})'); ylabel('Depth (m)');
xlim([min(WB) max(WB)]); ylim([min(z) max(z)])
ax2.XAxisLocation = 'top';
ax2.YAxisLocation = 'right';
ax2.XColor = 'r';
ax2.YColor = 'r';
ax2.Color = 'none';
ax1.Box = 'off';
ax2.Box = 'off';
