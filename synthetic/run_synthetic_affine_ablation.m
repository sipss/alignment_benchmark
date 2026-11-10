%% run_synthetic_affine_ablation.m
% Reproduce Supporting Information Figure S1:
% affine versus identity initialization for PTW, STW, and NPTW.
%
% Both initialization modes use the same synthetic cohorts, calibration/test
% partition, candidate hyperparameter grids, and geometry-based selection.
% Hyperparameters are selected independently for each initialization mode.
%
% Required:
%   synthetic/run_synthetic_benchmark.m (function version, mode argument)
%   results/synthetic/synthetic_benchmark_results.mat
%
% The affine benchmark is NOT rerun or overwritten by this script.
% Identity results are generated only if they are missing.
%
% Outputs:
%   results/synthetic_affine_ablation/identity/synthetic_benchmark_results.mat
%   results/synthetic_affine_ablation/synthetic_affine_ablation_summary.csv
%   results/synthetic_affine_ablation/synthetic_affine_ablation_results.mat
%   results/synthetic_affine_ablation/figures/synthetic_affine_ablation.png
%   results/synthetic_affine_ablation/figures/synthetic_affine_ablation.fig
%
% MATLAB R2024b.

clear; clc; close all;

synthetic_root = fileparts(mfilename('fullpath'));
benchmark_root = fileparts(synthetic_root);

affine_mat = fullfile(benchmark_root, ...
    'results','synthetic','synthetic_benchmark_results.mat');

ablation_root = fullfile(benchmark_root, ...
    'results','synthetic_affine_ablation');

identity_root = fullfile(ablation_root,'identity');
identity_mat = fullfile(identity_root,'synthetic_benchmark_results.mat');

figure_root = fullfile(ablation_root,'figures');

assert(isfile(affine_mat), ...
    ['Missing validated affine results: %s\n', ...
     'Run run_synthetic_benchmark("affine") first.'],affine_mat);

if ~isfile(identity_mat)
    fprintf('\nRunning identity-initialized synthetic benchmark...\n');
    run_synthetic_benchmark("identity");
else
    fprintf('\nUsing existing identity-initialized results.\n');
end

assert(isfile(identity_mat), ...
    'Identity benchmark result file was not produced.');

A = load(affine_mat,'results');
B = load(identity_mat,'results');

assert(isfield(A.results,'main_table') && ...
       isfield(B.results,'main_table'), ...
       'Missing benchmark summary table in one of the MAT files.');

% The affine results from the historical default implementation may not
% include an initialization_mode field; the identity run must include it.
assert(isfield(B.results,'configuration') && ...
       isfield(B.results.configuration,'initialization_mode') && ...
       string(B.results.configuration.initialization_mode) == "identity", ...
       'Identity results do not identify the correct initialization mode.');

T_aff = A.results.main_table;
T_id  = B.results.main_table;

rhos = [0 0.25 0.5 0.75 1];
methods = ["PTW","STW","NPTW"];

rows = cell(numel(rhos)*numel(methods),10);
ir = 0;

for k = 1:numel(rhos)
    rho = rhos(k);

    for im = 1:numel(methods)
        method = methods(im);

        ia = abs(T_aff.rho-rho)<1e-12 & ...
            string(T_aff.method)==method;
        ii = abs(T_id.rho-rho)<1e-12 & ...
            string(T_id.method)==method;

        assert(nnz(ia)==1 && nnz(ii)==1, ...
            'Expected one row per method and rho in each result set.');

        ir = ir+1;
        rows(ir,:) = { ...
            rho, ...
            method, ...
            T_aff.selected_value(ia), ...
            T_id.selected_value(ii), ...
            T_aff.median_warp_rmse(ia), ...
            T_id.median_warp_rmse(ii), ...
            T_aff.median_peak_rmse(ia), ...
            T_id.median_peak_rmse(ii), ...
            T_aff.median_signal_nrmse(ia), ...
            T_id.median_signal_nrmse(ii)};
    end
end

T = cell2table(rows,'VariableNames',{ ...
    'rho', ...
    'method', ...
    'selected_affine', ...
    'selected_identity', ...
    'warp_rmse_affine', ...
    'warp_rmse_identity', ...
    'peak_rmse_affine', ...
    'peak_rmse_identity', ...
    'signal_nrmse_affine', ...
    'signal_nrmse_identity'});

% Explicit numeric types, rather than cell-valued columns.
numeric_vars = setdiff(T.Properties.VariableNames,{'method'});
for k = 1:numel(numeric_vars)
    v = numeric_vars{k};
    if iscell(T.(v))
        T.(v) = cell2mat(T.(v));
    end
end
T.method = string(T.method);

if ~isfolder(figure_root), mkdir(figure_root); end

fprintf('\nAFFINE VS IDENTITY INITIALIZATION\n');
disp(T);
writetable(T,fullfile(ablation_root, ...
    'synthetic_affine_ablation_summary.csv'));

%% Figure S1: the three complementary alignment metrics

metric_fields = { ...
    {'warp_rmse_affine','warp_rmse_identity'}, ...
    {'peak_rmse_affine','peak_rmse_identity'}, ...
    {'signal_nrmse_affine','signal_nrmse_identity'}};

metric_labels = { ...
    'Median warp RMSE', ...
    'Median peak-position RMSE', ...
    'Median signal NRMSE'};

method_colors = [ ...
    0.0000 0.4470 0.7410; ... % PTW
    0.8500 0.3250 0.0980; ... % STW
    0.3020 0.5730 0.1290];   % NPTW

fig = figure('Color','w', ...
    'Position',[100 100 1500 500]);

tl = tiledlayout(fig,1,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

legend_handles = gobjects(6,1);
legend_labels = cell(6,1);

for ip = 1:3
    ax = nexttile(tl,ip);
    hold(ax,'on');

    for im = 1:3
        Q = T(T.method==methods(im),:);
        Q = sortrows(Q,'rho');

        v_aff = metric_fields{ip}{1};
        v_id  = metric_fields{ip}{2};

        h1 = plot(ax,Q.rho,Q.(v_aff),'-o', ...
            'Color',method_colors(im,:), ...
            'MarkerFaceColor',method_colors(im,:), ...
            'LineWidth',1.7,'MarkerSize',6);

        h2 = plot(ax,Q.rho,Q.(v_id),'--s', ...
            'Color',method_colors(im,:), ...
            'LineWidth',1.7,'MarkerSize',6);

        if ip == 1
            legend_handles(2*im-1) = h1;
            legend_handles(2*im)   = h2;
            legend_labels{2*im-1} = ...
                sprintf('%s - Affine',char(methods(im)));
            legend_labels{2*im} = ...
                sprintf('%s - Identity',char(methods(im)));
        end
    end

    xlabel(ax,'\rho');
    ylabel(ax,metric_labels{ip});
    title(ax,sprintf('(%s) %s', ...
        char('a'+ip-1),metric_labels{ip}));
    grid(ax,'on');
    box(ax,'on');
    ax.FontSize = 11;
end

lgd = legend(legend_handles,legend_labels, ...
    'Orientation','horizontal', ...
    'NumColumns',3,'Box','off');
lgd.Layout.Tile = 'south';

% Keep the same zero-origin convention as the previously validated figure.
axList = findall(fig,'Type','axes');
for ia = 1:numel(axList)
    ax = axList(ia);
    yl = ylim(ax);
    if all(isfinite(yl)) && yl(2)>0
        ylim(ax,[0 yl(2)]);
    end
end

png_file = fullfile(figure_root,'synthetic_affine_ablation.png');
fig_file = fullfile(figure_root,'synthetic_affine_ablation.fig');

exportgraphics(fig,png_file,'Resolution',300);
savefig(fig,fig_file);

save(fullfile(ablation_root, ...
    'synthetic_affine_ablation_results.mat'),'T','-v7.3');

fprintf('\nAblation completed.\n');
fprintf('Summary: %s\n',fullfile(ablation_root, ...
    'synthetic_affine_ablation_summary.csv'));
fprintf('Figure:  %s\n',png_file);
