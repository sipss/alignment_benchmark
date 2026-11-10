
%% run_nptw_baseline_sensitivity.m
% Supporting Information: NPTW baseline sensitivity
%
% Uncorrected vs baseline-corrected warp estimation.
% Independent smooth baselines affect BOTH reference and samples.
%
% CRITICAL:
% Baseline correction is used ONLY for calibration and warp estimation.
% The final estimated warp is applied to ORIGINAL baseline-perturbed data.
%
% Keeps the clean rho=0.5 geometry and frozen calibration/test split.
% Uses the original NPTW implementation and cohort lambda2 selector.
%
% MATLAB R2024b
% All SI figures are produced as PNG (300 dpi) and MATLAB FIG.

clear; clc; close all;

%% Paths and frozen synthetic geometry

root = fileparts(mfilename('fullpath'));
benchmark_root = fileparts(root);

method_root = fullfile(benchmark_root,'methods');

addpath(fullfile(method_root,'common'));
addpath(fullfile(method_root,'signal-align'));

assert(~isempty(which('signalalign.nptw')), ...
    'Missing +signalalign/nptw.m.');

assert(~isempty(which('run_alignment')), ...
    'Missing methods/common/run_alignment.m.');

A = load(fullfile(root,'data', ...
    'synthetic_rho_050_clean.mat'),'S');

S0 = A.S;

assert(abs(S0.rho-0.5)<1e-12 && ...
    string(S0.condition)=="clean", ...
    'Expected frozen clean rho=0.5 cohort.');

assert(isequal( ...
    sort([S0.calibration_idx(:);S0.test_idx(:)]), ...
    (1:S0.n_samples)'), ...
    'Invalid frozen calibration/test split.');

%% Configuration

cfg = struct();

cfg.nptw_values = logspace(-4,7,12)';

cfg.nptw = struct( ...
    'max_it',200, ...
    'tol_rel_rms',1e-6, ...
    'max_step',5, ...
    'damping',true);

cfg.selector = struct( ...
    'alpha',0.05, ...
    'n_bootstrap',3000, ...
    'random_seed',1);

% Baseline amplitude relative to clean reference maximum
cfg.baseline_levels = [0 0.05 0.10 0.20 0.30]';

cfg.baseline.method = "AsLS";
cfg.baseline.lambda = 1e6;
cfg.baseline.p = 0.001;
cfg.baseline.max_iter = 20;

% Broad moving-median estimator
cfg.baseline.method = "movmedian";
cfg.baseline.window = 301;

% The same baseline shapes are used at all amplitudes
cfg.baseline_seed = 42;

result_root = fullfile( ...
    benchmark_root,'results','si_nptw_baseline');

figroot = fullfile(result_root,'figures');

if ~isfolder(figroot)
    mkdir(figroot);
end

%% Generate independent smooth baseline shapes

rng(cfg.baseline_seed,'twister');

n = S0.n_samples;
nt = S0.n_time;
t = S0.t(:);

u = (t-1)/(nt-1);

base_samples = zeros(n,nt);

for i = 1:n
    base_samples(i,:) = si_unused_baseline(u);
end

% The reference must also have its own baseline
base_reference = si_unused_baseline(u);

% Normalize shape orientation
base_reference = base_reference(:)';
scale = max(S0.reference(:));

% Smooth baseline shapes with positive offset.
% The original shapes are approximately normalized to [-1,1].
% New shapes span approximately [0,1].

base_samples = 0.5 + 0.5*base_samples;
base_reference = 0.5 + 0.5*base_reference;

%% Run baseline-only experiment

rows = cell(numel(cfg.baseline_levels)*2,1);
all_details = cell(numel(rows),1);
all_overlays = cell(numel(cfg.baseline_levels),1);

row = 0;

for k = 1:numel(cfg.baseline_levels)

    amplitude = cfg.baseline_levels(k);
    baseline_percent = 100*amplitude;

    fprintf('\n====================================\n');
    fprintf('Baseline amplitude: %.1f%%\n',baseline_percent);
    fprintf('====================================\n');

    %% Build baseline-perturbed observations

    Sobs = S0;

    % Independent baseline in reference and each sample
    Sobs.reference = S0.reference + ...
        amplitude*scale*base_reference;

    Sobs.samples = S0.samples + ...
        amplitude*scale*base_samples;

    test_idx = S0.test_idx(:);
    ntest = numel(test_idx);

    %% Prepare common overlay data

    overlay = struct();

    overlay.baseline_percent = baseline_percent;
    overlay.test_idx = test_idx;
    overlay.t = t;

    overlay.reference_original = Sobs.reference(:);
    overlay.samples_original = Sobs.samples(test_idx,:);

    overlay.raw = Sobs.samples(test_idx,:);
    overlay.affine = nan(ntest,nt);

    overlay.true_sample_baselines = ...
        amplitude*scale*base_samples(test_idx,:);

    overlay.true_reference_baseline = ...
        amplitude*scale*base_reference(:);

    % Affine alignment applied to original observations
    for j = 1:ntest

        sid = test_idx(j);
        w_aff = S0.w_anchor_affine(sid,:)';

        overlay.affine(j,:) = si_apply_warp( ...
            Sobs.samples(sid,:)',w_aff,t)';
    end

    %% Compare uncorrected and baseline-corrected NPTW

    for mode = ["Uncorrected","Corrected"]

        fprintf('\n=== Baseline %.1f%% | %s ===\n', ...
            baseline_percent,mode);

        Sfit = Sobs;

        if mode == "Corrected" && amplitude == 0
            overlay.estimated_reference_baseline = zeros(nt,1);
            overlay.estimated_sample_baselines = zeros(ntest,nt);
            overlay.reference_corrected = Sobs.reference(:);
        end

        if mode == "Corrected" && amplitude > 0


            % Asymmetric Least Squares baseline estimation
            % Baseline estimation on REFERENCE
            b_ref = si_asls_baseline( ...
                Sobs.reference(:), ...
                cfg.baseline.lambda, ...
                cfg.baseline.p, ...
                cfg.baseline.max_iter)';
            % Baseline estimation on ALL SAMPLES
            b_samples = zeros(size(Sobs.samples));

            for isample = 1:S0.n_samples

                b_samples(isample,:) = si_asls_baseline( ...
                    Sobs.samples(isample,:)', ...
                    cfg.baseline.lambda, ...
                    cfg.baseline.p, ...
                    cfg.baseline.max_iter)';

            end

            % Subtract estimated baseline.
            % No rectification: preserve negative residuals.
            Sfit.reference = Sobs.reference - b_ref;
            Sfit.samples = Sobs.samples - b_samples;

            overlay.estimated_reference_baseline = b_ref(:);

            overlay.estimated_sample_baselines = ...
                b_samples(test_idx,:);

            overlay.reference_corrected = Sfit.reference(:);

        end

        %% Frozen cohort selection (calibration only)

        [sw,sel,geom] = si_select_nptw(Sfit,cfg);

        lambda2 = sel.selected_lambda2;

        fprintf('Selected lambda2: %.6g\n',lambda2);

        %% Test evaluation and preservation of warps

        [per_sample,detail] = si_evaluate_selected( ...
            Sfit,Sobs,S0,test_idx,lambda2,cfg);

        row = row+1;

        rows{row} = table( ...
            baseline_percent,mode,lambda2, ...
            median(per_sample.warp_rmse,'omitnan'), ...
            median(per_sample.peak_rmse,'omitnan'), ...
            median(per_sample.signal_nrmse,'omitnan'), ...
            mean(per_sample.converged), ...
            mean(per_sample.frac_negative>0,'omitnan'), ...
            'VariableNames', { ...
            'baseline_percent','mode','lambda2', ...
            'median_warp_rmse', ...
            'median_peak_rmse', ...
            'median_signal_nrmse', ...
            'converged_fraction', ...
            'fraction_with_negative_slope'});

        all_details{row} = struct( ...
            'baseline_percent',baseline_percent, ...
            'mode',mode, ...
            'selected_lambda2',lambda2, ...
            'selector',sel, ...
            'calibration_sweep',sw, ...
            'calibration_geometry',geom, ...
            'samples',per_sample, ...
            'test_warps',detail.warps, ...
            'test_aligned',detail.aligned);

        %% Preserve exactly the warps used for evaluation

        if mode == "Uncorrected"

            overlay.uncorrected = detail.aligned;
            overlay.warps_uncorrected = detail.warps;
            overlay.lambda_uncorrected = lambda2;

        else

            overlay.corrected = detail.aligned;
            overlay.warps_corrected = detail.warps;
            overlay.lambda_corrected = lambda2;

        end

        %% Save intermediate progress

        T = vertcat(rows{1:row});

        writetable(T,fullfile( ...
            result_root,'si_nptw_baseline_summary.csv'));

        save(fullfile( ...
            result_root,'si_nptw_baseline_results.mat'), ...
            'cfg','T','all_details','all_overlays','-v7.3');

    end

    %% Generate figure for this baseline amplitude

    all_overlays{k} = overlay;

    si_make_baseline_overlay_figure(overlay,figroot);

    % Diagnostic: actual versus estimated baseline
    si_make_baseline_diagnostic_figure( ...
        overlay,figroot);

    %% Save complete experiment at each amplitude

    save(fullfile( ...
        result_root,'si_nptw_baseline_overlays.mat'), ...
        'cfg','all_overlays','-v7.3');

    save(fullfile( ...
        result_root,'si_nptw_baseline_results.mat'), ...
        'cfg','T','all_details','all_overlays','-v7.3');

end

%% Final quantitative figure

T = vertcat(rows{:});
disp(T);

si_baseline_metrics_figure(T,figroot);

save(fullfile( ...
    result_root,'si_nptw_baseline_results.mat'), ...
    'cfg','T','all_details','all_overlays','-v7.3');

fprintf('\nBaseline SI experiment completed.\n');
fprintf('Results: %s\n',result_root);

%% Additional SI analysis: baseline influence on signal similarity
% Uses the already estimated test warps.
% No new NPTW fitting or lambda2 selection.

nrmse_details = si_baseline_nrmse_analysis( ...
    S0,all_overlays,result_root,figroot);

save(fullfile(result_root,'si_nptw_baseline_results.mat'), ...
    'cfg','T','all_details','all_overlays', ...
    'nrmse_details','-v7.3');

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


function si_make_baseline_overlay_figure(D,figroot)
% Four panels, using the same stage colors as the noise study.
t = D.t(:);
ref = D.reference_original(:);
Y = {D.raw,D.affine,D.uncorrected,D.corrected};
titles = { ...
    '(a) Identity (baseline-perturbed)', ...
    '(b) Affine', ...
    sprintf('(c) NPTW uncorrected, \\lambda_2 = %.3g',D.lambda_uncorrected), ...
    sprintf('(d) NPTW corrected, \\lambda_2 = %.3g',D.lambda_corrected)};
colors = si_stage_colors();
panel_colors = [colors.raw;colors.affine; ...
    colors.nptw_unfiltered;colors.nptw_filtered];

fig = figure('Color','w','Position',[80 50 1500 900]);
tl = tiledlayout(fig,4,1,'TileSpacing','compact','Padding','compact');
values = [ref;D.raw(:);D.affine(:);D.uncorrected(:);D.corrected(:)];
values = values(isfinite(values));
if isempty(values)
    yrange = [0 1];
else
    low = min(values);
    high = max(values);
    margin = 0.04*max(high-low,eps);
    yrange = [low-margin high+margin];
end
for ip=1:4
    ax=nexttile(tl,ip); hold(ax,'on');
    signals = Y{ip};
    for j=1:size(signals,1)
        plot(ax,t,signals(j,:)', ...
            'Color',panel_colors(ip,:),'LineWidth',0.65);
    end
    plot(ax,t,ref,'k','LineWidth',1.5);
    title(ax,titles{ip},'Interpreter','tex','FontWeight','bold');
    ylabel(ax,'Intensity');
    xlim(ax,[t(1) t(end)]); ylim(ax,yrange);
    grid(ax,'on');box(ax,'on');
    ax.FontSize=11;
    if ip==4,xlabel(ax,'Time index');end
end
title(tl,sprintf('NPTW baseline sensitivity - %.1f%% amplitude', ...
    D.baseline_percent));
stem = sprintf('si_nptw_baseline_%04d_overlay',round(100*D.baseline_percent));
exportgraphics(fig,fullfile(figroot,[stem '.png']),'Resolution',300);
savefig(fig,fullfile(figroot,[stem '.fig']));
close(fig);
end

function si_make_baseline_diagnostic_figure(D,figroot)
% True/estimated baseline: true black, estimated red (reference)
% or dashed purple (test sample), matching the published SI styling.
t = D.t(:);
fig=figure('Color','w','Position',[100 100 1250 720]);
tl=tiledlayout(fig,2,1,'TileSpacing','compact','Padding','compact');

ax=nexttile(tl,1); hold(ax,'on');
h1=plot(ax,t,D.true_reference_baseline,'k-','LineWidth',1.6);
h2=plot(ax,t,D.estimated_reference_baseline, ...
    '-','Color',[0.95 0.12 0.12],'LineWidth',1.4);
title(ax,'Reference baseline','FontWeight','bold');
ylabel(ax,'Baseline intensity');grid(ax,'on');box(ax,'on');
legend(ax,[h1 h2],{'True baseline','Estimated baseline'}, ...
    'Location','northeast');

sample_idx=1;
ax=nexttile(tl,2);hold(ax,'on');
h1=plot(ax,t,D.true_sample_baselines(sample_idx,:)', ...
    'k-','LineWidth',1.6);
h2=plot(ax,t,D.estimated_sample_baselines(sample_idx,:)', ...
    '--','Color',[0.52 0.25 0.66],'LineWidth',1.5);
title(ax,sprintf('Test sample %d baseline',D.test_idx(sample_idx)), ...
    'FontWeight','bold');
xlabel(ax,'Time index');ylabel(ax,'Baseline intensity');
grid(ax,'on');box(ax,'on');
legend(ax,[h1 h2],{'True baseline','Estimated baseline'}, ...
    'Location','northeast');

title(tl,sprintf('Baseline estimation - %.1f%% amplitude', ...
    D.baseline_percent));
stem=sprintf('si_nptw_baseline_%04d_diagnostic', ...
    round(100*D.baseline_percent));
exportgraphics(fig,fullfile(figroot,[stem '.png']),'Resolution',300);
savefig(fig,fullfile(figroot,[stem '.fig']));
close(fig);
end

function si_baseline_metrics_figure(T,figroot)
% Three-paper-metric layout. Selected lambda2 is retained in CSV/MAT.
colors=si_stage_colors();
fig=figure('Color','w','Position',[100 100 1550 510]);
tl=tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');
vars={'median_warp_rmse','median_peak_rmse','median_signal_nrmse'};
labels={'Warp RMSE','Peak-position RMSE','Signal NRMSE'};
letters={'a','b','c'};
for k=1:3
    ax=nexttile(tl,k);hold(ax,'on');
    Q1=sortrows(T(T.mode=="Uncorrected",:),'baseline_percent');
    Q2=sortrows(T(T.mode=="Corrected",:),'baseline_percent');
    h1=plot(ax,Q1.baseline_percent,Q1.(vars{k}),'-o', ...
        'Color',colors.nptw_unfiltered, ...
        'MarkerFaceColor',colors.nptw_unfiltered, ...
        'LineWidth',1.8,'MarkerSize',6);
    h2=plot(ax,Q2.baseline_percent,Q2.(vars{k}),'--o', ...
        'Color',colors.nptw_filtered, ...
        'MarkerFaceColor',colors.nptw_filtered, ...
        'LineWidth',1.8,'MarkerSize',6);
    title(ax,sprintf('(%s) %s',letters{k},labels{k}),'FontWeight','bold');
    xlabel(ax,'Baseline amplitude (%)');
    ylabel(ax,labels{k});
    xlim(ax,[min(T.baseline_percent),max(T.baseline_percent)]);
    yl=ylim(ax);
    if all(isfinite(yl)) && yl(2)>0,ylim(ax,[0 yl(2)]);end
    grid(ax,'on');box(ax,'on');ax.FontSize=11;
    if k==1, handles=[h1 h2];end
end
lgd=legend(handles,{'Uncorrected','Corrected'}, ...
    'Orientation','horizontal','Box','off');
lgd.Layout.Tile='south';
pngfile=fullfile(figroot,'si_nptw_baseline_uncorrected_vs_corrected.png');
figfile=fullfile(figroot,'si_nptw_baseline_uncorrected_vs_corrected.fig');
exportgraphics(fig,pngfile,'Resolution',300);
savefig(fig,figfile);
close(fig);
end


function baseline = si_asls_baseline(y,lambda,p,max_iter)
% Asymmetric Least Squares baseline estimation.
%
% y        : observed chromatogram (column or row)
% lambda   : smoothness penalty
% p        : asymmetry parameter (typically small for positive peaks)
% max_iter : maximum number of iterations
%
% The estimator uses only the observed chromatogram.
% It does not use the known synthetic baseline.

y = y(:);
n = numel(y);

D = diff(speye(n),2);
H = lambda*(D'*D);

weights = ones(n,1);

for iteration = 1:max_iter

    W = spdiags(weights,0,n,n);

    baseline = (W+H)\(weights.*y);

    % Downweight points above the estimated baseline
    weights_new = p*ones(n,1);
    weights_new(y < baseline) = 1-p;

    if max(abs(weights_new-weights)) < 1e-8
        break;
    end

    weights = weights_new;

end

end


function results = si_baseline_nrmse_analysis( ...
    S0,all_overlays,result_root,figroot)

% Additional Supporting Information diagnostics.
%
% 1. Observed NRMSE:
%    Estimated warps applied to baseline-perturbed signals.
%
% 2. Baseline-free NRMSE:
%    SAME estimated warps applied to clean signals.
%
% 3. True-warp observed NRMSE:
%    Ground-truth warps applied to perturbed signals.
%
% 4. Paired difference:
%    Observed NRMSE minus true-warp observed NRMSE.
%
% No NPTW optimization is performed here.

t = S0.t(:);
nlevels = numel(all_overlays);

rows = cell(2*nlevels,1);
sample_details = cell(nlevels,1);

ir = 0;

for k = 1:nlevels

    D = all_overlays{k};

    if isempty(D)
        continue;
    end

    level = D.baseline_percent;
    ids = D.test_idx(:);
    ns = numel(ids);

    reference_clean = S0.reference(:);
    reference_observed = D.reference_original(:);

    %% Reference errors using the true warp

    oracle_observed = nan(ns,1);
    oracle_clean = nan(ns,1);

    for j = 1:ns

        sid = ids(j);
        wtrue = S0.w_true(sid,:)';

        yc = S0.samples(sid,:)';
        yo = D.samples_original(j,:)';

        aligned_clean = si_apply_warp(yc,wtrue,t);
        aligned_observed = si_apply_warp(yo,wtrue,t);

        oracle_clean(j) = si_nrmse_zscore( ...
            aligned_clean,reference_clean);

        oracle_observed(j) = si_nrmse_zscore( ...
            aligned_observed,reference_observed);

    end

    %% Evaluate both original fitting procedures

    entry = struct();
    entry.baseline_percent = level;
    entry.sample_id = ids;

    for mode = ["Uncorrected","Corrected"]

        if mode == "Uncorrected"

            W = D.warps_uncorrected;
            aligned_observed = D.uncorrected;

        else

            W = D.warps_corrected;
            aligned_observed = D.corrected;

        end

        observed = nan(ns,1);
        clean = nan(ns,1);

        for j = 1:ns

            sid = ids(j);
            w = W(j,:)';

            % Original baseline-perturbed chromatograms,
            % already aligned using this estimated warp.
            observed(j) = si_nrmse_zscore( ...
                aligned_observed(j,:)',reference_observed);

            % Clean signals evaluated with EXACTLY
            % the same estimated warp.
            clean_sample = S0.samples(sid,:)';

            clean_aligned = si_apply_warp( ...
                clean_sample,w,t);

            clean(j) = si_nrmse_zscore( ...
                clean_aligned,reference_clean);

        end

        % Paired differences can be negative.
        excess = observed-oracle_observed;

        ir = ir+1;

        rows{ir} = table( ...
            level,mode, ...
            median(observed,'omitnan'), ...
            median(clean,'omitnan'), ...
            median(oracle_observed,'omitnan'), ...
            median(oracle_clean,'omitnan'), ...
            median(excess,'omitnan'), ...
            'VariableNames',{ ...
            'baseline_percent','mode', ...
            'observed_nrmse', ...
            'baseline_free_nrmse', ...
            'true_warp_observed_nrmse', ...
            'true_warp_clean_nrmse', ...
            'paired_excess_observed_nrmse'});

        m = struct();
        m.observed = observed;
        m.baseline_free = clean;
        m.true_warp_observed = oracle_observed;
        m.true_warp_clean = oracle_clean;
        m.paired_excess = excess;

        entry.(char(lower(mode))) = m;

    end

    sample_details{k} = entry;

end

%% Consolidated numerical results

T = vertcat(rows{1:ir});
T = sortrows(T,{'baseline_percent','mode'});

results = struct();
results.summary = T;
results.per_sample = sample_details;

disp('Additional baseline NRMSE diagnostics:');
disp(T);

writetable(T,fullfile( ...
    result_root,'si_nptw_baseline_nrmse_summary.csv'));

%% Supplementary figure: two complementary diagnostic panels
% Panel A: baseline-free NRMSE; panel B: paired excess observed NRMSE.
% Same light/dark green convention used throughout the SI.
colors = si_stage_colors();
fig=figure('Color','w','Position',[80 100 1250 510]);
tl=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
methods=["Uncorrected","Corrected"];
metric_vars={'baseline_free_nrmse','paired_excess_observed_nrmse'};
metric_labels={'Baseline-free signal NRMSE', ...
    'Paired excess observed NRMSE'};
panel_titles={'(a) Baseline-free chromatograms', ...
    '(b) Difference from true-warp error'};
for ip=1:2
    ax=nexttile(tl,ip);hold(ax,'on');
    for im=1:2
        Q=sortrows(T(T.mode==methods(im),:),'baseline_percent');
        if im==1
            color=colors.nptw_unfiltered;
            style='-o';
        else
            color=colors.nptw_filtered;
            style='--o';
        end
        h=plot(ax,Q.baseline_percent,Q.(metric_vars{ip}),style, ...
            'Color',color,'MarkerFaceColor',color, ...
            'LineWidth',1.8,'MarkerSize',6);
        if ip==1
            handles(im)=h;
        end
    end
    xlabel(ax,'Baseline amplitude (%)');
    ylabel(ax,metric_labels{ip});
    title(ax,panel_titles{ip},'FontWeight','bold');
    xlim(ax,[min(T.baseline_percent),max(T.baseline_percent)]);
    grid(ax,'on');box(ax,'on');ax.FontSize=11;
    if ip==1
        yl=ylim(ax);
        if all(isfinite(yl)) && yl(2)>0
            ylim(ax,[0 yl(2)]);
        end
    end
end
lgd=legend(handles,{'Uncorrected','Corrected'}, ...
    'Orientation','horizontal','Box','off');
lgd.Layout.Tile='south';
exportgraphics(fig,fullfile(figroot, ...
    'si_nptw_baseline_nrmse_diagnostics.png'),'Resolution',300);
savefig(fig,fullfile(figroot, ...
    'si_nptw_baseline_nrmse_diagnostics.fig'));
close(fig);

%% Save diagnostic data

save(fullfile(result_root, ...
    'si_nptw_baseline_nrmse_diagnostics.mat'), ...
    'results','-v7.3');

end


function value = si_nrmse_zscore(a,r)
% Same metric definition as the baseline SI evaluation.

a = a(:);
r = r(:);

valid = isfinite(a) & isfinite(r);

value = NaN;

if nnz(valid)<5
    return;
end

a = a(valid);
r = r(valid);

if std(a)<=eps || std(r)<=eps
    return;
end

a = (a-mean(a))/std(a,1);
r = (r-mean(r))/std(r,1);

value = sqrt(mean((a-r).^2));

end

function colors = si_stage_colors()
% Common SI palette for noise, baseline and mixed-sensitivity figures.
colors.raw = [0.75 0.75 0.75];
colors.affine = [0.40 0.40 0.40];
colors.nptw_unfiltered = [0.30 0.57 0.13];
colors.nptw_filtered = [0.04 0.36 0.22];
end

