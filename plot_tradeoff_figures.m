function S = plot_tradeoff_figures(varargin)
%PLOT_TRADEOFF_FIGURES Plot IEEE-style trade-off figures from Step-8 CSVs.
%
% Inputs (name-value):
%   'grid_csv'        : CSV from step8_grid_params_paperHA (default 'grid.csv')
%   'pareto_csv'      : CSV from step8_grid_params_paperHA (default 'pareto.csv')
%   'out_dir'         : output directory (default 'figs')
%   'title_prefix'    : optional prefix for titles (default '')
%   'label_mode'      : 'id' or 'params' label pareto points in plots (default 'id')
%   'max_labels'      : max pareto points to label (default 10)
%   'do_3d'           : true/false to create 3D scatter (default true)
%
% Output:
%   S struct with figures handles and loaded tables
%
% Example:
%   S = plot_tradeoff_figures('grid_csv','grid.csv','pareto_csv','pareto.csv','out_dir','figs');

p = inputParser;
addParameter(p,'grid_csv','grid.csv');
addParameter(p,'pareto_csv','pareto.csv');
addParameter(p,'out_dir','figs');
addParameter(p,'title_prefix','');
addParameter(p,'label_mode','id');   % 'id' or 'params'
addParameter(p,'max_labels',10);
addParameter(p,'do_3d',true);
parse(p,varargin{:});
a = p.Results;

T = readtable(a.grid_csv);
Tp = readtable(a.pareto_csv);

% Basic validation
req = {'nmse_db_mean','update_rate_mean','complexity_mean'};
for k = 1:numel(req)
    if ~ismember(req{k}, T.Properties.VariableNames)
        error('Missing column "%s" in %s', req{k}, a.grid_csv);
    end
    if ~ismember(req{k}, Tp.Properties.VariableNames)
        error('Missing column "%s" in %s', req{k}, a.pareto_csv);
    end
end

if ~exist(a.out_dir,'dir')
    mkdir(a.out_dir);
end

S = struct();
S.T = T;
S.Tpareto = Tp;
S.fig = struct();

% Helper for labels
function txt = label_text(row)
    if strcmpi(a.label_mode,'params')
        txt = sprintf('(%g,%g,%g,%g,%g)', row.kappa, row.eta_min, row.eta_max, row.rho_min, row.rho_max);
    else
        if ismember('id', Tp.Properties.VariableNames)
            txt = sprintf('#%d', row.id);
        else
            txt = '';
        end
    end
end

% --- Fig 1: NMSE(dB) vs update-rate ---
fig1 = figure('Name','NMSE_vs_UpdateRate');
scatter(T.update_rate_mean, T.nmse_db_mean, 18, 'filled'); grid on; box on;
xlabel('Update-rate (updates/interval)');
ylabel('NMSE (dB)');
title([a.title_prefix 'NMSE vs Update-rate']);

hold on;
scatter(Tp.update_rate_mean, Tp.nmse_db_mean, 40, 'filled'); % pareto overlay
hold off;

save_fig_ieee(fig1, fullfile(a.out_dir,'fig_nmse_vs_update'));
S.fig.nmse_vs_update = fig1;

% Label a few pareto points
nlab = min(height(Tp), a.max_labels);
if nlab > 0
    fig1.CurrentAxes.NextPlot = 'add';
    for i = 1:nlab
        text(Tp.update_rate_mean(i), Tp.nmse_db_mean(i), [' ' label_text(Tp(i,:))], 'FontSize',8);
    end
end
save_fig_ieee(fig1, fullfile(a.out_dir,'fig_nmse_vs_update_labeled'));

% --- Fig 2: NMSE(dB) vs complexity ---
fig2 = figure('Name','NMSE_vs_Complexity');
scatter(T.complexity_mean, T.nmse_db_mean, 18, 'filled'); grid on; box on;
xlabel('Complexity proxy (a.u.)');
ylabel('NMSE (dB)');
title([a.title_prefix 'NMSE vs Complexity']);

hold on;
scatter(Tp.complexity_mean, Tp.nmse_db_mean, 40, 'filled');
hold off;

save_fig_ieee(fig2, fullfile(a.out_dir,'fig_nmse_vs_complexity'));
S.fig.nmse_vs_complexity = fig2;

% --- Fig 3: Update-rate vs complexity ---
fig3 = figure('Name','UpdateRate_vs_Complexity');
scatter(T.complexity_mean, T.update_rate_mean, 18, 'filled'); grid on; box on;
xlabel('Complexity proxy (a.u.)');
ylabel('Update-rate (updates/interval)');
title([a.title_prefix 'Update-rate vs Complexity']);

hold on;
scatter(Tp.complexity_mean, Tp.update_rate_mean, 40, 'filled');
hold off;

save_fig_ieee(fig3, fullfile(a.out_dir,'fig_update_vs_complexity'));
S.fig.update_vs_complexity = fig3;

% --- Fig 4: 3D scatter ---
if a.do_3d
    fig4 = figure('Name','3D_Tradeoff');
    scatter3(T.update_rate_mean, T.complexity_mean, T.nmse_db_mean, 18, 'filled'); grid on; box on;
    xlabel('Update-rate');
    ylabel('Complexity proxy');
    zlabel('NMSE (dB)');
    title([a.title_prefix '3D Trade-off: (Update, Complexity, NMSE)']);
    hold on;
    scatter3(Tp.update_rate_mean, Tp.complexity_mean, Tp.nmse_db_mean, 50, 'filled');
    hold off;

    save_fig_ieee(fig4, fullfile(a.out_dir,'fig_tradeoff_3d'));
    S.fig.tradeoff_3d = fig4;
end

% --- Console summary for paper drafting ---
fprintf('=== Pareto summary (%d points) ===\n', height(Tp));
disp(Tp(1:min(height(Tp),10), intersect(Tp.Properties.VariableNames, ...
    {'id','kappa','eta_min','eta_max','rho_min','rho_max','nmse_db_mean','update_rate_mean','complexity_mean'})));

fprintf('Figures saved to: %s\n', a.out_dir);
end
