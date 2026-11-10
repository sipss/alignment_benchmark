%% run_nptw_noise_sensitivity.m
% Supporting Information: NPTW noise-only (raw vs smoothed warp fitting).
% Both reference and samples receive independent Gaussian noise.
% The FINAL warp is applied to unfiltered/noisy measurements. All metrics
% are evaluated with original noisy signals, except warp/peak ground truth.
% Clean rho=0.5 geometry, affine anchors, and calibration/test split frozen.
% Uses the frozen calibration and NPTW evaluation implementation.
% Only NPTW is evaluated; PTW/STW are not run.
% MATLAB R2024b. Place in alignment_benchmark/synthetic/.
clear; clc; close all;
root=fileparts(mfilename('fullpath'));
benchmark_root=fileparts(root);
method_root=fullfile(benchmark_root,'methods');
addpath(fullfile(method_root,'common'));
addpath(fullfile(method_root,'signal-align'));
assert(~isempty(which('signalalign.nptw')),'Missing +signalalign/nptw.m on path.');
assert(~isempty(which('run_alignment')),'Missing methods/common/run_alignment.m.');
A=load(fullfile(root,'data','synthetic_rho_050_clean.mat'),'S');
S0=A.S;
assert(abs(S0.rho-0.5)<1e-12 && string(S0.condition)=="clean",...
    'Requires synthetic_rho_050_clean.mat from generator v2.');
assert(isequal(sort([S0.calibration_idx(:);S0.test_idx(:)]),(1:S0.n_samples)'),...
    'Calibration/test split is invalid.');

cfg=struct();
cfg.nptw_values=logspace(-4,7,12)';
cfg.nptw=struct('max_it',200,'tol_rel_rms',1e-6,...
    'max_step',5,'damping',true);
cfg.selector=struct('alpha',0.05,'n_bootstrap',3000,'random_seed',1);
cfg.noise_levels=[0 0.01 0.02 0.04 0.06]';
cfg.filter.method="sgolay";
cfg.filter.degree=3;
cfg.filter.window=15; % odd, narrower than narrowest peak (~10 sigma)
cfg.noise_seed=42;
result_root=fullfile(benchmark_root,'results','si_nptw_noise');
figroot=fullfile(result_root,'figures');
if ~isfolder(figroot),mkdir(figroot);end

% Identical noise realization across amplitudes, matching the draw order
% of generate_synthetic_rho_benchmark_v2 (baseline RNG draws included).
rng(cfg.noise_seed,'twister');
n=S0.n_samples; nt=S0.n_time; t=S0.t(:);
u=(t-1)/(nt-1);
base_noise=zeros(n,nt);
for i=1:n
    si_unused_baseline(u);
    base_noise(i,:)=randn(1,nt);
end
si_unused_baseline(u);
ref_noise=randn(1,nt);
scale=max(S0.reference(:));


%% SI experiment: metrics, warps and chromatogram overlays

rows = cell(numel(cfg.noise_levels)*2,1);
all_details = cell(numel(rows),1);

% One entry per noise level, containing both fitting modes
all_overlays = cell(numel(cfg.noise_levels),1);

row = 0;

for k = 1:numel(cfg.noise_levels)

    sigma = cfg.noise_levels(k);
    noise_percent = 100*sigma;

    % Same noisy reference and samples for both fitting modes
    Sobs = S0;
    Sobs.reference = S0.reference + sigma*scale*ref_noise;
    Sobs.samples = S0.samples + sigma*scale*base_noise;

    test_idx = S0.test_idx(:);
    ntest = numel(test_idx);

    % Prepare complete visual comparison
    overlay = struct();
    overlay.noise_percent = noise_percent;
    overlay.test_idx = test_idx;
    overlay.t = t;
    overlay.reference_noisy = Sobs.reference(:);
    overlay.samples_noisy = Sobs.samples(test_idx,:);
    overlay.raw = Sobs.samples(test_idx,:);
    overlay.affine = nan(ntest,nt);

    % Affine alignment of the ORIGINAL noisy signals
    for j = 1:ntest
        sid = test_idx(j);
        w_aff = S0.w_anchor_affine(sid,:)';

        overlay.affine(j,:) = si_apply_warp( ...
            Sobs.samples(sid,:)',w_aff,t)';
    end

    % Compare NPTW without and with smoothing
    for mode = ["Unfiltered","Filtered"]

        fprintf('\n=== NPTW SI noise %.1f%% | %s ===\n', ...
            noise_percent,mode);

        Sfit = Sobs;

        if mode == "Filtered"
            Sfit.reference = sgolayfilt( ...
                Sobs.reference,cfg.filter.degree, ...
                cfg.filter.window);

            Sfit.samples = sgolayfilt( ...
                Sobs.samples,cfg.filter.degree, ...
                cfg.filter.window,[],2);
        end

        % Original frozen calibration/selection procedure
        [sw,sel,geom] = si_select_nptw(Sfit,cfg);

        lambda2 = sel.selected_lambda2;

        fprintf('Selected lambda2: %.6g\n',lambda2);

        % Evaluate and retain the SAME estimated warps
        [per_sample,detail] = si_evaluate_selected( ...
            Sfit,Sobs,S0,test_idx,lambda2,cfg);

        row = row+1;

        rows{row} = table( ...
            noise_percent,mode,lambda2, ...
            median(per_sample.warp_rmse,'omitnan'), ...
            median(per_sample.peak_rmse,'omitnan'), ...
            median(per_sample.signal_nrmse,'omitnan'), ...
            mean(per_sample.converged), ...
            mean(per_sample.frac_negative>0,'omitnan'), ...
            'VariableNames', { ...
            'noise_percent','mode','lambda2', ...
            'median_warp_rmse', ...
            'median_peak_rmse', ...
            'median_signal_nrmse', ...
            'converged_fraction', ...
            'fraction_with_negative_slope'});

        all_details{row} = struct( ...
            'noise_percent',noise_percent, ...
            'mode',mode, ...
            'selected_lambda2',lambda2, ...
            'selector',sel, ...
            'calibration_sweep',sw, ...
            'calibration_geometry',geom, ...
            'samples',per_sample, ...
            'test_warps',detail.warps, ...
            'test_aligned',detail.aligned);

        % Retain original noisy aligned chromatograms
        if mode == "Unfiltered"
            overlay.unfiltered = detail.aligned;
            overlay.warps_unfiltered = detail.warps;
            overlay.lambda_unfiltered = lambda2;
        else
            overlay.filtered = detail.aligned;
            overlay.warps_filtered = detail.warps;
            overlay.lambda_filtered = lambda2;
            overlay.reference_filtered = Sfit.reference(:);
        end

        % Save progress after each method
        T = vertcat(rows{1:row});

        writetable(T,fullfile( ...
            result_root,'si_nptw_noise_summary.csv'));

        save(fullfile( ...
            result_root,'si_nptw_noise_results.mat'), ...
            'cfg','T','all_details','all_overlays','-v7.3');

    end

    % Both fitting modes now available: plot once
    all_overlays{k} = overlay;

    si_make_noise_overlay_figure(overlay,figroot);

    % Save after each complete noise level
    save(fullfile( ...
        result_root,'si_nptw_noise_overlays.mat'), ...
        'cfg','all_overlays','-v7.3');

    save(fullfile( ...
        result_root,'si_nptw_noise_results.mat'), ...
        'cfg','T','all_details','all_overlays','-v7.3');

end

%% Final quantitative figure and summary

T = vertcat(rows{:});
disp(T);

si_figure(T,fullfile( ...
    figroot,'si_nptw_noise_unfiltered_vs_filtered.png'));

savefig(gcf,fullfile( ...
    figroot,'si_nptw_noise_unfiltered_vs_filtered.fig'));

save(fullfile( ...
    result_root,'si_nptw_noise_results.mat'), ...
    'cfg','T','all_details','all_overlays','-v7.3');

fprintf('\nAll SI results saved under:\n%s\n',result_root);

function unused=si_unused_baseline(u)
phase=2*pi*rand;
frequency=0.55+0.35*rand;
sinusoid=sin(2*pi*frequency.*u+phase);
sign_c=2*(rand>0.5)-1;
curvature=sign_c.*(u-0.5).^2;
curvature=curvature./max(abs(curvature));
shape=0.70*sinusoid+0.30*curvature;
shape=shape-mean(shape);
unused=shape/max(abs(shape));
end

function [sweep,selection,geometry_summary]=si_select_nptw(S,cfg)
idx=S.calibration_idx(:);
t=S.t(:);
reference=S.reference(:);
signals=[reference';S.samples(idx,:)];
w0=[t';S.w_anchor_affine(idx,:)];
prewarped=nan(size(signals));prewarped(1,:)=reference';
for j=1:numel(idx)
    prewarped(j+1,:)=apply_common_warp_calibration(...
        signals(j+1,:)',w0(j+1,:)',t)';
end
prewarp_model=struct('prewarped_signals',prewarped,'warps',w0);
signal_cfg=signalalign.defaultConfig();
[sweep,geometry_long]=run_method_calibration_sweep(...
    "nptw",cfg.nptw_values,signals,reference,1,w0,...
    prewarp_model,signal_cfg,cfg);
geometry_summary=summarize_warp_geometry("NPTW",geometry_long,cfg.nptw_values);
% Restrict candidates to those without NEGATIVE slopes in calibration,
% matching the strict geometry gate of the main benchmark. Plateaus from
% clipping are recorded but not treated as folds.
valid=isfinite(geometry_summary.negative_slope_sample_fraction) & ...
    geometry_summary.negative_slope_sample_fraction==0;
assert(any(valid),'No geometrically admissible lambda2 candidate.');
values=geometry_summary.complexity_value(valid);
if numel(values)==1
    selection=struct('selected_lambda2',values(1),'source',"geometry_singleton");
else
    % The diagnostics must be recomputed for the gated sweep, since their
    % paired comparisons require exactly the same candidate set.
    gate=si_subset_sweep(sweep,values);
    diagnostics=signalalign.analyzeLambda2CohortGeometry(gate);
    opts=signal_cfg.lambda_selection;
    opts.alpha=cfg.selector.alpha;
    opts.n_bootstrap=cfg.selector.n_bootstrap;
    opts.random_seed=cfg.selector.random_seed;
    chosen=signalalign.selectLambda2FromCohortGeometry(diagnostics,opts);
    resolved=signalalign.resolveLambda2Selection(chosen);
    selection=struct('selected_lambda2',resolved.selected_lambda2,...
        'source',string(resolved.source),'selection',chosen,...
        'resolution',resolved);
end
end

function Y=si_subset_sweep(X,keep)
% Use the exact same model/candidate subsetting as frozen benchmark v8.
Y=subset_calibration_sweep(X,keep);
end

function [T,detail] = si_evaluate_selected( ...
    Sfit,Sobs,S0,indices,lambda2,cfg)

n = numel(indices);
t = S0.t(:);
nt = numel(t);

warp_rmse = nan(n,1);
peak_rmse = nan(n,1);
signal_nrmse = nan(n,1);

converged = false(n,1);
frac_negative = nan(n,1);
sample_id = indices;

% New diagnostic outputs
warps = nan(n,nt);
aligned_signals = nan(n,nt);

for j = 1:n

    sid = indices(j);

    opts = struct( ...
        'w0',S0.w_anchor_affine(sid,:)', ...
        'w0_reg',t, ...
        'lambda2',lambda2, ...
        'max_it',cfg.nptw.max_it, ...
        'tol',cfg.nptw.tol_rel_rms, ...
        'max_step',cfg.nptw.max_step, ...
        'damping',cfg.nptw.damping);

    % IMPORTANT: NPTW is fitted on Sfit.
    % Sfit is noisy or noisy+filtered, depending on mode.
    R = run_alignment( ...
        "nptw",Sfit.reference(:), ...
        Sfit.samples(sid,:)',opts);

    w = R.warp(:);
    truth = S0.w_true(sid,:)';

    % Save estimated warp
    warps(j,:) = w';

    %% Warp RMSE (unchanged)

    valid = isfinite(w) & isfinite(truth) & ...
        truth>=1 & truth<=nt;

    if any(valid)
        warp_rmse(j) = sqrt( ...
            mean((w(valid)-truth(valid)).^2));
    end

    %% Peak-position RMSE (unchanged)

    pred = interp1( ...
        t,w, ...
        S0.sample_evaluation_positions(sid,:)', ...
        'linear',NaN);

    target = S0.reference_evaluation_positions(:);

    good = isfinite(pred) & isfinite(target);

    if any(good)
        peak_rmse(j) = sqrt( ...
            mean((pred(good)-target(good)).^2));
    end

    %% Apply estimated warp to ORIGINAL noisy sample

    aligned = si_apply_warp( ...
        Sobs.samples(sid,:)',w,t);

    % Save the aligned ORIGINAL noisy chromatogram
    aligned_signals(j,:) = aligned(:)';

    ref = Sobs.reference(:);

    %% Signal NRMSE (unchanged)

    good = isfinite(aligned) & isfinite(ref);

    if nnz(good)>=5
        a = aligned(good);
        r = ref(good);

        if std(a)>eps && std(r)>eps
            a = (a-mean(a))/std(a,1);
            r = (r-mean(r))/std(r,1);

            signal_nrmse(j) = sqrt(mean((a-r).^2));
        end
    end

    %% Original convergence/geometry metrics

    converged(j) = R.info.converged;
    frac_negative(j) = mean(diff(w)<0,'omitnan');

end

% Original per-sample results
T = table( ...
    sample_id,warp_rmse,peak_rmse, ...
    signal_nrmse,converged,frac_negative);

% Additional outputs for exact visual reproduction
detail = struct();
detail.sample_id = sample_id;
detail.warps = warps;
detail.aligned = aligned_signals;

end

function aligned=si_apply_warp(y,w,t)
% Convert sample->reference warp into aligned samples on reference grid.
y=y(:);w=w(:);t=t(:);
valid=isfinite(w)&isfinite(y);
wv=w(valid);yv=y(valid);
[wv,ia]=unique(wv,'stable');yv=yv(ia);
if numel(wv)<2 || any(diff(wv)<=0)
    aligned=nan(size(t));return
end
aligned=interp1(wv,yv,t,'linear',NaN);
end

function si_figure(T,filename)
% Supporting Information: three complementary error metrics.
% Use the same green convention in the noise, baseline, and mixed SI studies:
% unfiltered / uncorrected: light green, solid line;
% filtered / corrected: dark green, dashed line.
colors = si_stage_colors();
f = figure('Color','w','Position',[100 100 1600 480]);
tl = tiledlayout(f,1,3,'TileSpacing','compact','Padding','compact');
vars = {'median_warp_rmse','median_peak_rmse','median_signal_nrmse'};
labels = {'Warp RMSE','Peak-position RMSE','Signal NRMSE'};
letters = {'a','b','c'};
for k = 1:3
    ax = nexttile(tl,k);
    hold(ax,'on');
    Q = sortrows(T(T.mode=="Unfiltered",:),'noise_percent');
    h1 = plot(ax,Q.noise_percent,Q.(vars{k}),'-o', ...
        'Color',colors.nptw_unfiltered, ...
        'MarkerFaceColor',colors.nptw_unfiltered, ...
        'MarkerEdgeColor',colors.nptw_unfiltered, ...
        'LineWidth',1.8,'MarkerSize',6,'DisplayName','Unfiltered');
    Q = sortrows(T(T.mode=="Filtered",:),'noise_percent');
    h2 = plot(ax,Q.noise_percent,Q.(vars{k}),'--o', ...
        'Color',colors.nptw_filtered, ...
        'MarkerFaceColor',colors.nptw_filtered, ...
        'MarkerEdgeColor',colors.nptw_filtered, ...
        'LineWidth',1.8,'MarkerSize',6,'DisplayName','Filtered');
    title(ax,sprintf('(%s) %s',letters{k},labels{k}), ...
        'FontWeight','bold');
    xlabel(ax,'Gaussian noise (%)');
    ylabel(ax,labels{k});
    xlim(ax,[min(T.noise_percent) max(T.noise_percent)]);
    yl=ylim(ax);
    if all(isfinite(yl)) && yl(2)>0
        ylim(ax,[0 yl(2)]);
    end
    grid(ax,'on');
    box(ax,'on');
    ax.FontSize = 11;
    if k==1
        handles=[h1 h2];
    end
end
lgd=legend(handles,{'Unfiltered','Filtered'}, ...
    'Orientation','horizontal','Box','off');
lgd.Layout.Tile='south';
exportgraphics(f,filename,'Resolution',300);
end

function colors = si_stage_colors()
% Shared SI plotting palette; reuse in baseline and mixed studies.
colors.raw = [0.75 0.75 0.75];
colors.affine = [0.40 0.40 0.40];
colors.nptw_unfiltered = [0.30 0.57 0.13];
colors.nptw_filtered = [0.04 0.36 0.22];
end

%% Required calibration helper functions.

function [sweep,geometry_long] = ...
    run_method_calibration_sweep( ...
    method, ...
    candidate_values, ...
    signals, ...
    reference, ...
    ref_idx, ...
    affine_warps, ...
    prewarp_model, ...
    signalalign_config, ...
    benchmark_cfg)

[n_samples,n_time] = ...
    size(signals);

t = ...
    (1:n_time)';

n_candidates = ...
    numel(candidate_values);

models = ...
    cell(n_candidates,1);

geometry_tables = ...
    cell(n_candidates,1);

for ic = 1:n_candidates

    candidate = ...
        candidate_values(ic);

    fprintf( ...
        '  %s candidate %d/%d: %.6g\n', ...
        upper(method), ...
        ic, ...
        n_candidates, ...
        candidate);

    aligned_signals = ...
        nan(n_samples,n_time);

    estimated_warps = ...
        nan(n_samples,n_time);

    sample_idx = ...
        (1:n_samples)';

    converged = ...
        false(n_samples,1);

    nptw_rejected = ...
        false(n_samples,1);

    n_iter = ...
        nan(n_samples,1);

    rms_monotone_repair = ...
        zeros(n_samples,1);

    nrmse_final = ...
        nan(n_samples,1);

    corr_final = ...
        nan(n_samples,1);

    status = ...
        strings(n_samples,1);

    %% --------------------------------------------------------------------
    % Common-warp geometry diagnostics
    % ---------------------------------------------------------------------

    min_slope = ...
        nan(n_samples,1);

    max_slope = ...
        nan(n_samples,1);

    frac_negative = ...
        nan(n_samples,1);

    frac_zero = ...
        nan(n_samples,1);

    invertible = ...
        false(n_samples,1);

    %% --------------------------------------------------------------------
    % Native-warp geometry diagnostics
    %
    % Particularly relevant for PTW/STW, whose native convention is
    % reference -> sample and must subsequently be inverted.
    % ---------------------------------------------------------------------

    native_invertible = ...
        false(n_samples,1);

    native_min_slope = ...
        nan(n_samples,1);

    native_frac_negative = ...
        nan(n_samples,1);

    native_frac_zero = ...
        nan(n_samples,1);

    native_finite = ...
        false(n_samples,1);

    %% --------------------------------------------------------------------
    % Reference
    % ---------------------------------------------------------------------

    aligned_signals(ref_idx,:) = ...
        reference';

    estimated_warps(ref_idx,:) = ...
        t';

    converged(ref_idx) = ...
        true;

    n_iter(ref_idx) = ...
        0;

    nrmse_final(ref_idx) = ...
        0;

    corr_final(ref_idx) = ...
        1;

    status(ref_idx) = ...
        "reference_identity";

    min_slope(ref_idx) = ...
        1;

    max_slope(ref_idx) = ...
        1;

    frac_negative(ref_idx) = ...
        0;

    frac_zero(ref_idx) = ...
        0;

    invertible(ref_idx) = ...
        true;

    native_invertible(ref_idx) = ...
        true;

    native_min_slope(ref_idx) = ...
        1;

    native_frac_negative(ref_idx) = ...
        0;

    native_frac_zero(ref_idx) = ...
        0;

    native_finite(ref_idx) = ...
        true;

    %% --------------------------------------------------------------------
    % Calibration samples
    % ---------------------------------------------------------------------

    for k = 1:n_samples

        if k == ref_idx
            continue
        end

        method_cfg = ...
            struct();

        method_cfg.w0 = ...
            affine_warps(k,:)';

        switch lower(method)

            case "ptw"

                method_cfg.degree = ...
                    candidate;

            case "stw"

                method_cfg.ndx = ...
                    candidate;

            case "nptw"

                method_cfg.lambda2 = ...
                    candidate;

                method_cfg.w0_reg = ...
                    t;

                method_cfg.max_it = ...
                    benchmark_cfg.nptw.max_it;

                method_cfg.tol_rel_rms = ...
                    benchmark_cfg.nptw.tol_rel_rms;

                method_cfg.max_step = ...
                    benchmark_cfg.nptw.max_step;

                method_cfg.damping = ...
                    benchmark_cfg.nptw.damping;

            otherwise

                error( ...
                    'Unknown method: %s', ...
                    method);

        end

        try

            result = ...
                run_alignment( ...
                method, ...
                reference, ...
                signals(k,:)', ...
                method_cfg);

            aligned_signals(k,:) = ...
                result.aligned(:)';

            estimated_warps(k,:) = ...
                result.warp(:)';

            %% -------------------------------------------------------------
            % Numerical convergence
            % -------------------------------------------------------------

            if isfield(result.info,'converged')

                converged(k) = ...
                    logical( ...
                    result.info.converged);

            end

            if isfield(result.info,'n_iter')

                n_iter(k) = ...
                    result.info.n_iter;

            end

            %% -------------------------------------------------------------
            % Common-warp geometry
            % -------------------------------------------------------------

            if isfield(result.info,'min_slope')

                min_slope(k) = ...
                    result.info.min_slope;

            end

            if isfield(result.info,'max_slope')

                max_slope(k) = ...
                    result.info.max_slope;

            end

            if isfield(result.info,'frac_negative')

                frac_negative(k) = ...
                    result.info.frac_negative;

            end

            if isfield(result.info,'frac_zero')

                frac_zero(k) = ...
                    result.info.frac_zero;

            end

            if isfield(result.info,'invertible')

                invertible(k) = ...
                    logical( ...
                    result.info.invertible);

            end

            %% -------------------------------------------------------------
            % Native-warp geometry
            % -------------------------------------------------------------

            if isfield(result.info,'native_invertible')

                native_invertible(k) = ...
                    logical( ...
                    result.info.native_invertible);

            else

                native_invertible(k) = ...
                    invertible(k);

            end

            if isfield(result.info,'native_min_slope')

                native_min_slope(k) = ...
                    result.info.native_min_slope;

            end

            if isfield(result.info,'native_frac_negative')

                native_frac_negative(k) = ...
                    result.info.native_frac_negative;

            end

            if isfield(result.info,'native_frac_zero')

                native_frac_zero(k) = ...
                    result.info.native_frac_zero;

            end

            if isfield(result.info,'native_finite')

                native_finite(k) = ...
                    logical( ...
                    result.info.native_finite);

            end

            %% -------------------------------------------------------------
            % Signal-level alignment metrics
            % -------------------------------------------------------------

            nrmse_final(k) = ...
                signalalign.local_nrmse_zscore( ...
                reference, ...
                result.aligned);

            corr_final(k) = ...
                signalalign.local_corr( ...
                reference, ...
                result.aligned);

            status(k) = ...
                "ok";

        catch ME

            status(k) = ...
                "failed: " + ...
                string(ME.message);

            converged(k) = ...
                false;

            aligned_signals(k,:) = ...
                nan(1,n_time);

            estimated_warps(k,:) = ...
                nan(1,n_time);

        end

    end

    %% --------------------------------------------------------------------
    % Per-sample diagnostics used by the cohort-level selector
    % ---------------------------------------------------------------------

    details = ...
        table( ...
        sample_idx, ...
        converged, ...
        nptw_rejected, ...
        n_iter, ...
        rms_monotone_repair, ...
        nrmse_final, ...
        corr_final, ...
        status);

    model = ...
        struct();

    model.aligned_signals = ...
        aligned_signals;

    model.candidate_aligned_signals = ...
        aligned_signals;

    model.total_warps = ...
        estimated_warps;

    model.details = ...
        details;

    models{ic} = ...
        model;

    %% --------------------------------------------------------------------
    % Estimated-warp geometry
    % ---------------------------------------------------------------------

    method_column = ...
        repmat( ...
        upper(string(method)), ...
        n_samples, ...
        1);

    candidate_column = ...
        repmat( ...
        candidate, ...
        n_samples, ...
        1);

    geometry_tables{ic} = ...
        table( ...
        method_column, ...
        candidate_column, ...
        sample_idx, ...
        converged, ...
        invertible, ...
        native_invertible, ...
        min_slope, ...
        max_slope, ...
        frac_negative, ...
        frac_zero, ...
        native_min_slope, ...
        native_frac_negative, ...
        native_frac_zero, ...
        native_finite, ...
        n_iter, ...
        status, ...
        'VariableNames', { ...
        'method', ...
        'complexity_value', ...
        'sample_idx', ...
        'converged', ...
        'invertible', ...
        'native_invertible', ...
        'min_slope', ...
        'max_slope', ...
        'frac_negative', ...
        'frac_zero', ...
        'native_min_slope', ...
        'native_frac_negative', ...
        'native_frac_zero', ...
        'native_finite', ...
        'iterations', ...
        'status'});

end

geometry_long = ...
    vertcat( ...
    geometry_tables{:});

%% ------------------------------------------------------------------------
% Calibration sweep structure
% -------------------------------------------------------------------------

sweep = ...
    struct();

sweep.lambda_values = ...
    candidate_values(:);

sweep.models = ...
    models;

sweep.reference_idx = ...
    ref_idx;

sweep.prewarp_model = ...
    prewarp_model;

sweep.config = ...
    signalalign_config;

end


%% ========================================================================
% Local function:
% convert SignalAlign summary to common benchmark terminology
% ========================================================================

function T = ...
    summarize_warp_geometry( ...
    method_name, ...
    geometry_long, ...
    candidate_values)

n_candidates = ...
    numel(candidate_values);

method = ...
    repmat( ...
    string(method_name), ...
    n_candidates, ...
    1);

complexity_value = ...
    candidate_values(:);

%% ------------------------------------------------------------------------
% Existing summary diagnostics
% -------------------------------------------------------------------------

converged_fraction = ...
    nan(n_candidates,1);

noninvertible_fraction = ...
    nan(n_candidates,1);

native_noninvertible_fraction = ...
    nan(n_candidates,1);

negative_slope_sample_fraction = ...
    nan(n_candidates,1);

zero_slope_sample_fraction = ...
    nan(n_candidates,1);

median_min_slope = ...
    nan(n_candidates,1);

p10_min_slope = ...
    nan(n_candidates,1);

median_max_slope = ...
    nan(n_candidates,1);

median_iterations = ...
    nan(n_candidates,1);

%% ------------------------------------------------------------------------
% New native-warp diagnostics
% -------------------------------------------------------------------------

execution_failure_fraction = ...
    nan(n_candidates,1);

native_nonfinite_fraction = ...
    nan(n_candidates,1);

native_negative_slope_sample_fraction = ...
    nan(n_candidates,1);

native_zero_slope_sample_fraction = ...
    nan(n_candidates,1);

median_native_min_slope = ...
    nan(n_candidates,1);

p10_native_min_slope = ...
    nan(n_candidates,1);

%% ========================================================================
% Candidate summaries
% ========================================================================

for ic = 1:n_candidates

    candidate = ...
        candidate_values(ic);

    tol = ...
        1e-12 * max(1,abs(candidate));

    idx = ...
        abs( ...
        geometry_long.complexity_value - ...
        candidate) <= tol;

    assert( ...
        any(idx), ...
        'No geometry diagnostics found for %s candidate %.6g.', ...
        method_name, ...
        candidate);

    X = ...
        geometry_long(idx,:);

    % Remove the reference identity from cohort diagnostics.

    X = ...
        X( ...
        X.status ~= "reference_identity", ...
        :);

    %% --------------------------------------------------------------------
    % Numerical convergence
    % ---------------------------------------------------------------------

    converged_fraction(ic) = ...
        mean( ...
        X.converged);

    %% --------------------------------------------------------------------
    % Existing invertibility diagnostics
    %
    % Retained unchanged for backward compatibility.
    % ---------------------------------------------------------------------

    noninvertible_fraction(ic) = ...
        mean( ...
        ~X.invertible);

    native_noninvertible_fraction(ic) = ...
        mean( ...
        ~X.native_invertible);

    %% --------------------------------------------------------------------
    % Common-warp negative and zero slopes
    %
    % Evaluate only samples for which the corresponding diagnostic exists.
    % This avoids treating NaN > 0 as false.
    % ---------------------------------------------------------------------

    valid_negative = ...
        isfinite( ...
        X.frac_negative);

    if any(valid_negative)

        negative_slope_sample_fraction(ic) = ...
            mean( ...
            X.frac_negative(valid_negative) > 0);

    end

    valid_zero = ...
        isfinite( ...
        X.frac_zero);

    if any(valid_zero)

        zero_slope_sample_fraction(ic) = ...
            mean( ...
            X.frac_zero(valid_zero) > 0);

    end

    %% --------------------------------------------------------------------
    % Common-warp slope summaries
    % ---------------------------------------------------------------------

    median_min_slope(ic) = ...
        median( ...
        X.min_slope, ...
        'omitnan');

    valid_min = ...
        X.min_slope( ...
        isfinite(X.min_slope));

    if ~isempty(valid_min)

        p10_min_slope(ic) = ...
            prctile( ...
            valid_min, ...
            10);

    end

    median_max_slope(ic) = ...
        median( ...
        X.max_slope, ...
        'omitnan');

    median_iterations(ic) = ...
        median( ...
        X.iterations, ...
        'omitnan');

    %% --------------------------------------------------------------------
    % Execution failures
    %
    % Distinguish a method failure from a successfully returned but
    % geometrically problematic native warp.
    % ---------------------------------------------------------------------

    successful_execution = ...
        X.status == "ok";

    execution_failure_fraction(ic) = ...
        mean( ...
        ~successful_execution);

    %% --------------------------------------------------------------------
    % Native-warp finiteness
    %
    % Only successful method executions are considered here. A sample that
    % failed before returning a warp is counted above as an execution
    % failure, not as a non-finite native warp.
    % ---------------------------------------------------------------------

    if any(successful_execution)

        native_nonfinite_fraction(ic) = ...
            mean( ...
            ~X.native_finite(successful_execution));

    end

    %% --------------------------------------------------------------------
    % Native-warp negative slopes
    %
    % This identifies genuine folds in the warp returned directly by the
    % method, independently of whether that warp can later be inverted into
    % the common convention.
    % ---------------------------------------------------------------------

    valid_native_negative = ...
        successful_execution & ...
        isfinite( ...
        X.native_frac_negative);

    if any(valid_native_negative)

        native_negative_slope_sample_fraction(ic) = ...
            mean( ...
            X.native_frac_negative(valid_native_negative) > 0);

    end

    %% --------------------------------------------------------------------
    % Native-warp zero slopes
    %
    % This identifies plateaus separately from folds.
    % ---------------------------------------------------------------------

    valid_native_zero = ...
        successful_execution & ...
        isfinite( ...
        X.native_frac_zero);

    if any(valid_native_zero)

        native_zero_slope_sample_fraction(ic) = ...
            mean( ...
            X.native_frac_zero(valid_native_zero) > 0);

    end

    %% --------------------------------------------------------------------
    % Native minimum-slope summaries
    % ---------------------------------------------------------------------

    valid_native_min = ...
        X.native_min_slope( ...
        successful_execution & ...
        isfinite(X.native_min_slope));

    if ~isempty(valid_native_min)

        median_native_min_slope(ic) = ...
            median( ...
            valid_native_min);

        p10_native_min_slope(ic) = ...
            prctile( ...
            valid_native_min, ...
            10);

    end

end

%% ========================================================================
% Output table
% ========================================================================

T = ...
    table( ...
    method, ...
    complexity_value, ...
    converged_fraction, ...
    execution_failure_fraction, ...
    noninvertible_fraction, ...
    native_noninvertible_fraction, ...
    native_nonfinite_fraction, ...
    negative_slope_sample_fraction, ...
    zero_slope_sample_fraction, ...
    native_negative_slope_sample_fraction, ...
    native_zero_slope_sample_fraction, ...
    median_min_slope, ...
    p10_min_slope, ...
    median_max_slope, ...
    median_native_min_slope, ...
    p10_native_min_slope, ...
    median_iterations);

end


%% ========================================================================
% Local function:
% apply strictly increasing common sample -> reference affine warp
%
% Used to generate the affine-prewarped calibration cohort.
% ========================================================================

function aligned = ...
    apply_common_warp_calibration( ...
    sample, ...
    w, ...
    reference_axis)

sample = ...
    sample(:);

w = ...
    w(:);

reference_axis = ...
    reference_axis(:);

if any(~isfinite(w)) || ...
        any(diff(w) <= 0)

    error( ...
        'Common warp must be finite and strictly increasing.');

end

aligned = ...
    interp1( ...
    w, ...
    sample, ...
    reference_axis, ...
    'linear', ...
    NaN);

end

%% ========================================================================
% Local function:
% blind hyperparameter selection
%
% IMPORTANT:
%
%   - Ground truth is not accessed.
%   - Estimated-warp geometry is not used for selection inside this
%     function.
%   - Formal convergence is not used for selection.
%
% The same SignalAlign cohort-geometry selector is applied to:
%
%   PTW  degree
%   STW  ndx
%   NPTW lambda2
%
% If only one candidate reaches this function, no statistical selection is
% required and that candidate is frozen directly.
%
% Ambiguity is resolved conservatively:
%
%   PTW  -> smallest degree
%   STW  -> smallest ndx
%   NPTW -> largest lambda2
% ========================================================================

function sweep_out = ...
    subset_calibration_sweep( ...
    sweep_in, ...
    allowed_values)

values = ...
    sweep_in.lambda_values(:);

keep = ...
    ismember(values,allowed_values);

assert( ...
    any(keep), ...
    'No candidates remained after geometry filtering.');

sweep_out = ...
    sweep_in;

sweep_out.lambda_values = ...
    sweep_in.lambda_values(keep);

sweep_out.models = ...
    sweep_in.models(keep);

end

function si_make_noise_overlay_figure(D,figroot)
% Four-stage alignment overlay for one noise level.
% The same ORIGINAL noisy chromatograms are shown throughout.

noise_percent = D.noise_percent;
t = D.t(:);
ref = D.reference_noisy(:);

Y = { ...
    D.raw, ...
    D.affine, ...
    D.unfiltered, ...
    D.filtered};

panel_titles = { ...
    '(a) Identity (raw noisy)', ...
    '(b) Affine', ...
    sprintf('(c) NPTW unfiltered, \\lambda_2 = %.3g', ...
        D.lambda_unfiltered), ...
    sprintf('(d) NPTW filtered, \\lambda_2 = %.3g', ...
        D.lambda_filtered)};

fig = figure( ...
    'Color','w', ...
    'Position',[80 60 1200 1100], ...
    'Name',sprintf('NPTW SI noise %.1f%%',noise_percent));

tl = tiledlayout(fig,4,1, ...
    'TileSpacing','compact', ...
    'Padding','compact');

n_samples = size(D.raw,1);

% Consistent axes across alignment stages
all_values = [ ...
    ref; ...
    D.raw(:); ...
    D.affine(:); ...
    D.unfiltered(:); ...
    D.filtered(:)];

all_values = all_values(isfinite(all_values));

if isempty(all_values)
    yrange = [0 1];
else
    ymin = min(all_values);
    ymax = max(all_values);
    margin = 0.04*max(ymax-ymin,eps);
    yrange = [ymin-margin ymax+margin];
end

for ip = 1:4

    ax = nexttile(tl,ip);
    hold(ax,'on');

    signals = Y{ip};

    % Panel-specific color convention shared with baseline and mixed SI.
    colors = si_stage_colors();
    panel_colors = [ ...
        colors.raw; ...
        colors.affine; ...
        colors.nptw_unfiltered; ...
        colors.nptw_filtered];

    for j = 1:n_samples
        plot(ax,t,signals(j,:)', ...
            'Color',panel_colors(ip,:), ...
            'LineWidth',0.65);
    end

    % Noisy reference (same for all stages)
    plot(ax,t,ref, ...
        'Color',[0 0 0], ...
        'LineWidth',1.4);

    title(ax,panel_titles{ip}, ...
        'Interpreter','tex', ...
        'FontWeight','bold');

    ylabel(ax,'Intensity');

    xlim(ax,[t(1) t(end)]);
    ylim(ax,yrange);

    grid(ax,'on');
    box(ax,'on');

    if ip == 4
        xlabel(ax,'Time index');
    end
end

title(tl,sprintf( ...
    'NPTW synthetic noise sensitivity - %.1f%% Gaussian noise', ...
    noise_percent));

stem = sprintf( ...
    'si_nptw_noise_%02d_overlay',round(noise_percent));

pngfile = fullfile(figroot,[stem '.png']);
figfile = fullfile(figroot,[stem '.fig']);

exportgraphics(fig,pngfile,'Resolution',300);
savefig(fig,figfile);

fprintf('Saved: %s\n',pngfile);

close(fig);

end
