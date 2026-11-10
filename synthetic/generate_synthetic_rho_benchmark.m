
%% generate_synthetic_rho_benchmark.m
% Controlled synthetic benchmark for PTW, STW and NPTW.
%
% Five rho scenarios:
%   rho = 0: purely cubic residual deformation
%   rho = 1: fully localized residual deformation
%
% NEW:
%   - sample-specific global intensity variation
%   - sample-specific peak amplitude variation
%   - identical amplitude realizations across all rho values
%
% UNCHANGED:
%   - temporal deformation model and random seed
%   - true warps and their admissibility criteria
%   - anchor-derived affine initialization
%   - calibration/test split
%   - noise and baseline perturbation procedure
%   - saved cohort structure and output filenames
%
% Warp convention: sample -> reference
%
% MATLAB R2024b

clear;
clc;
close all;

%% ========================================================================
% Paths
% ========================================================================

synthetic_root = fileparts(mfilename('fullpath'));
data_root = fullfile(synthetic_root,'data');

if ~isfolder(data_root)
    mkdir(data_root);
end

%% ========================================================================
% Configuration
% ========================================================================

cfg = struct();

cfg.rho_values = [0 0.25 0.50 0.75 1.00]';

cfg.n_samples = 60;
cfg.n_time = 1200;

cfg.geometry_seed = 41;
cfg.perturbation_seed = 42;
cfg.split_seed = 1;

% Separate seed for chromatographic intensity variation
cfg.amplitude_seed = 43;

%% Reference chromatogram

cfg.peak_positions = [
    120
    245
    365
    505
    650
    790
    935
    1080
];

cfg.peak_amplitudes = [
    0.80
    1.00
    0.72
    0.92
    0.66
    0.86
    0.74
    0.90
];

cfg.peak_widths = [
    10
    15
    12
    18
    14
    16
    13
    11
];

cfg.anchor_peak_idx = [1 8];
cfg.evaluation_peak_idx = 2:7;

%% Chromatographic amplitude variability

% Uniform global intensity variation: +/- 5%
cfg.global_intensity_range = [0.95 1.05];

% Uniform individual peak variation: +/- 10%
cfg.peak_intensity_range = [0.90 1.10];

%% Global affine deformation

cfg.affine_slope_range = [0.97 1.03];
cfg.affine_intercept_range = [-18 18];

%% Nonlinear deformation magnitude

cfg.residual_amplitude_range = [5 15];

%% Cubic component

cfg.cubic_root1_range = [0.12 0.30];
cfg.cubic_root2_range = [0.38 0.62];
cfg.cubic_root3_range = [0.70 0.88];

%% Localized component

cfg.local_center1_range = [0.25 0.50];
cfg.local_center2_range = [0.55 0.82];

cfg.local_width1_range = [0.07 0.14];
cfg.local_width2_range = [0.07 0.14];

cfg.local_weight_range = [0.60 1.20];

%% Geometric constraints

cfg.min_true_slope = 0.70;
cfg.max_generation_attempts = 5000;

%% Perturbation configuration

cfg.noise_sigma_rel = 0.020;
cfg.baseline_amplitude_rel = 0.005;

%% ========================================================================
% Reference chromatogram
% ========================================================================

t = (1:cfg.n_time)';
u = (t-1)/(cfg.n_time-1);

reference_clean = zeros(cfg.n_time,1);

for k = 1:numel(cfg.peak_positions)

    mu = cfg.peak_positions(k);
    amp = cfg.peak_amplitudes(k);
    width = cfg.peak_widths(k);

    reference_clean = reference_clean + ...
        amp .* exp(-0.5*((t-mu)/width).^2);

end

reference_clean = reference_clean/max(reference_clean);

signal_scale = max(reference_clean);

%% ========================================================================
% Generate sample-specific clean chromatographic profiles
%
% Each sample has:
%   1. a global intensity multiplier
%   2. an independent multiplier for each of the eight peaks
%
% Peak positions and widths are unchanged.
% No independent normalization of individual samples.
%
% The same profiles are reused across all rho scenarios.
% ========================================================================

rng(cfg.amplitude_seed,'twister');

n_peaks = numel(cfg.peak_positions);

global_intensity_factors = ...
    cfg.global_intensity_range(1) + ...
    diff(cfg.global_intensity_range) .* ...
    rand(cfg.n_samples,1);

peak_intensity_factors = ...
    cfg.peak_intensity_range(1) + ...
    diff(cfg.peak_intensity_range) .* ...
    rand(cfg.n_samples,n_peaks);

sample_peak_amplitudes = ...
    cfg.peak_amplitudes(:)' .* ...
    peak_intensity_factors .* ...
    global_intensity_factors;

sample_clean_profiles = zeros(cfg.n_samples,cfg.n_time);

for i = 1:cfg.n_samples

    profile = zeros(cfg.n_time,1);

    for k = 1:n_peaks

        mu = cfg.peak_positions(k);
        width = cfg.peak_widths(k);
        amp = sample_peak_amplitudes(i,k);

        profile = profile + ...
            amp .* exp(-0.5*((t-mu)/width).^2);

    end

    sample_clean_profiles(i,:) = ...
        profile' ./ signal_scale;

end

fprintf('\nCHROMATOGRAPHIC INTENSITY VARIABILITY\n');
fprintf('Global factor range: %.4f to %.4f\n', ...
    min(global_intensity_factors), ...
    max(global_intensity_factors));

fprintf('Peak factor range:   %.4f to %.4f\n', ...
    min(peak_intensity_factors(:)), ...
    max(peak_intensity_factors(:)));

%% ========================================================================
% Calibration/test split
% ========================================================================

rng(cfg.split_seed,'twister');

order = randperm(cfg.n_samples);

calibration_idx = sort(order(1:cfg.n_samples/2))';
test_idx = sort(order(cfg.n_samples/2+1:end))';

%% ========================================================================
% Generate sample-specific temporal geometry
%
% Generate deformation parameters once for each sample.
% The amplitude factors do not enter the temporal geometry.
% ========================================================================

rng(cfg.geometry_seed,'twister');

n_samples = cfg.n_samples;
n_time = cfg.n_time;
n_rho = numel(cfg.rho_values);

reference_anchor_positions = ...
    cfg.peak_positions(cfg.anchor_peak_idx);

affine_slope = nan(n_samples,1);
affine_intercept = nan(n_samples,1);
residual_amplitude = nan(n_samples,1);

cubic_root1 = nan(n_samples,1);
cubic_root2 = nan(n_samples,1);
cubic_root3 = nan(n_samples,1);

local_center1 = nan(n_samples,1);
local_center2 = nan(n_samples,1);

local_width1 = nan(n_samples,1);
local_width2 = nan(n_samples,1);

local_weight1 = nan(n_samples,1);
local_weight2 = nan(n_samples,1);

global_linear_component = nan(n_samples,n_time);

w_true_all = cell(n_rho,1);
sample_peak_positions_all = cell(n_rho,1);
sample_anchor_positions_all = cell(n_rho,1);
w_anchor_affine_all = cell(n_rho,1);
min_true_slope_all = cell(n_rho,1);

for ir = 1:n_rho

    w_true_all{ir} = nan(n_samples,n_time);

    sample_peak_positions_all{ir} = ...
        nan(n_samples,numel(cfg.peak_positions));

    sample_anchor_positions_all{ir} = nan(n_samples,2);

    w_anchor_affine_all{ir} = nan(n_samples,n_time);

    min_true_slope_all{ir} = nan(n_samples,1);

end

for i = 1:n_samples

    accepted = false;
    attempt = 0;

    while ~accepted

        attempt = attempt+1;

        assert(attempt<=cfg.max_generation_attempts, ...
            'Could not generate admissible sample %d.',i);

        %% Global affine component

        a = random_uniform(cfg.affine_slope_range);
        b = random_uniform(cfg.affine_intercept_range);

        w_aff = a.*t+b;

        %% Cubic residual

        r1 = random_uniform(cfg.cubic_root1_range);
        r2 = random_uniform(cfg.cubic_root2_range);
        r3 = random_uniform(cfg.cubic_root3_range);

        p = (u-r1).*(u-r2).*(u-r3);
        p = normalize_shape(p);

        %% Localized residual

        c1 = random_uniform(cfg.local_center1_range);
        c2 = random_uniform(cfg.local_center2_range);

        w1 = random_uniform(cfg.local_width1_range);
        w2 = random_uniform(cfg.local_width2_range);

        z1 = random_uniform(cfg.local_weight_range);
        z2 = random_uniform(cfg.local_weight_range);

        if rand<0.5
            z1 = -z1;
        end

        if rand<0.5
            z2 = -z2;
        end

        local = ...
            z1.*exp(-0.5*((u-c1)./w1).^2) + ...
            z2.*exp(-0.5*((u-c2)./w2).^2);

        local = normalize_shape(local);

        %% Shared residual amplitude

        amp_abs = random_uniform( ...
            cfg.residual_amplitude_range);

        if rand<0.5
            amp = -amp_abs;
        else
            amp = amp_abs;
        end

        %% Evaluate admissibility at all rho values

        w_candidate = cell(n_rho,1);
        peak_candidate = cell(n_rho,1);
        anchor_candidate = cell(n_rho,1);
        prewarp_candidate = cell(n_rho,1);

        slope_candidate = nan(n_rho,1);

        all_ok = true;

        for ir = 1:n_rho

            rho = cfg.rho_values(ir);

            residual_shape = ...
                (1-rho).*p + rho.*local;

            residual_shape = ...
                normalize_shape(residual_shape);

            q = amp.*residual_shape;

            w = w_aff+q;

            min_slope = min(diff(w));

            if min_slope<cfg.min_true_slope

                all_ok = false;
                break

            end

            peak_pos_sample = interp1( ...
                w,t,cfg.peak_positions,'linear',NaN);

            if any(~isfinite(peak_pos_sample))

                all_ok = false;
                break

            end

            %% Anchor-derived affine initialization

            anchor_pos_sample = ...
                peak_pos_sample(cfg.anchor_peak_idx);

            if anchor_pos_sample(1)>=anchor_pos_sample(2)

                all_ok = false;
                break

            end

            a_anchor = ...
                (reference_anchor_positions(2)- ...
                 reference_anchor_positions(1)) / ...
                (anchor_pos_sample(2)- ...
                 anchor_pos_sample(1));

            b_anchor = ...
                reference_anchor_positions(1) - ...
                a_anchor*anchor_pos_sample(1);

            w0 = a_anchor.*t+b_anchor;

            w_candidate{ir} = w;
            peak_candidate{ir} = peak_pos_sample(:)';
            anchor_candidate{ir} = anchor_pos_sample(:)';
            prewarp_candidate{ir} = w0;

            slope_candidate(ir) = min_slope;

        end

        if ~all_ok
            continue
        end

        accepted = true;

    end

    %% Store accepted parameters

    affine_slope(i) = a;
    affine_intercept(i) = b;
    residual_amplitude(i) = amp;

    cubic_root1(i) = r1;
    cubic_root2(i) = r2;
    cubic_root3(i) = r3;

    local_center1(i) = c1;
    local_center2(i) = c2;

    local_width1(i) = w1;
    local_width2(i) = w2;

    local_weight1(i) = z1;
    local_weight2(i) = z2;

    global_linear_component(i,:) = w_aff';

    for ir = 1:n_rho

        w_true_all{ir}(i,:) = w_candidate{ir}';

        sample_peak_positions_all{ir}(i,:) = ...
            peak_candidate{ir};

        sample_anchor_positions_all{ir}(i,:) = ...
            anchor_candidate{ir};

        w_anchor_affine_all{ir}(i,:) = ...
            prewarp_candidate{ir}';

        min_true_slope_all{ir}(i) = ...
            slope_candidate(ir);

    end

end

%% ========================================================================
% Prewarp quality diagnostics
% ========================================================================

identity_warp = repmat(t',n_samples,1);

identity_rmse_all = cell(n_rho,1);
prewarp_rmse_all = cell(n_rho,1);

for ir = 1:n_rho

    identity_rmse_all{ir} = sqrt(mean( ...
        (identity_warp-w_true_all{ir}).^2,2));

    prewarp_rmse_all{ir} = sqrt(mean( ...
        (w_anchor_affine_all{ir}-w_true_all{ir}).^2,2));

end

%% ========================================================================
% Frozen noise and baseline perturbations
%
% Keep the random draw order fixed for reproducibility.
% ========================================================================

rng(cfg.perturbation_seed,'twister');

sample_baseline_components = nan(n_samples,n_time);
sample_noise_components = nan(n_samples,n_time);

for i = 1:n_samples

    baseline = generate_smooth_baseline( ...
        u,cfg.baseline_amplitude_rel*signal_scale);

    noise = cfg.noise_sigma_rel* ...
        signal_scale.*randn(n_time,1);

    sample_baseline_components(i,:) = baseline';
    sample_noise_components(i,:) = noise';

end

reference_baseline_component = ...
    generate_smooth_baseline( ...
    u,cfg.baseline_amplitude_rel*signal_scale);

reference_noise_component = ...
    cfg.noise_sigma_rel*signal_scale.*randn(n_time,1);

reference_perturbed = ...
    reference_clean + ...
    reference_baseline_component + ...
    reference_noise_component;

%% ========================================================================
% Generate and save cohorts
% ========================================================================

manifest = struct();

manifest.rho_values = cfg.rho_values;
manifest.files = strings(n_rho,2);
manifest.conditions = ["clean","perturbed"];

for ir = 1:n_rho

    rho = cfg.rho_values(ir);
    tag = rho_tag(rho);

    w_true = w_true_all{ir};

    sample_peak_positions = ...
        sample_peak_positions_all{ir};

    sample_anchor_positions = ...
        sample_anchor_positions_all{ir};

    w_anchor_affine = ...
        w_anchor_affine_all{ir};

    %% Warp sample-specific chromatographic profiles

    clean_samples = nan(n_samples,n_time);

    for i = 1:n_samples

        clean_samples(i,:) = interp1( ...
            t, ...
            sample_clean_profiles(i,:)', ...
            w_true(i,:)', ...
            'linear', ...
            0)';

    end

    %% Perturbed counterpart

    perturbed_samples = ...
        clean_samples + ...
        sample_baseline_components + ...
        sample_noise_components;

    %% Evaluation peaks

    reference_evaluation_positions = ...
        cfg.peak_positions(cfg.evaluation_peak_idx);

    sample_evaluation_positions = ...
        sample_peak_positions(:,cfg.evaluation_peak_idx);

    %% Common metadata

    common = struct();

    common.n_samples = n_samples;
    common.n_time = n_time;

    common.t = t;
    common.rho = rho;

    common.w_true = w_true;

    common.global_linear_component = ...
        global_linear_component;

    common.w_anchor_affine = w_anchor_affine;

    common.reference_peak_positions = ...
        cfg.peak_positions(:);

    common.sample_peak_positions = ...
        sample_peak_positions;

    common.reference_anchor_positions = ...
        reference_anchor_positions(:);

    common.sample_anchor_positions = ...
        sample_anchor_positions;

    common.reference_evaluation_positions = ...
        reference_evaluation_positions(:);

    common.sample_evaluation_positions = ...
        sample_evaluation_positions;

    common.calibration_idx = calibration_idx;
    common.test_idx = test_idx;

    common.affine_slope = affine_slope;
    common.affine_intercept = affine_intercept;

    common.residual_amplitude = residual_amplitude;

    common.cubic_root1 = cubic_root1;
    common.cubic_root2 = cubic_root2;
    common.cubic_root3 = cubic_root3;

    common.local_center1 = local_center1;
    common.local_center2 = local_center2;

    common.local_width1 = local_width1;
    common.local_width2 = local_width2;

    common.local_weight1 = local_weight1;
    common.local_weight2 = local_weight2;

    common.min_true_slope = min_true_slope_all{ir};

    common.generator_config = cfg;

    common.reference_clean = reference_clean';

    %% Intensity variability metadata

    common.sample_clean_profiles = ...
        sample_clean_profiles;

    common.global_intensity_factors = ...
        global_intensity_factors;

    common.peak_intensity_factors = ...
        peak_intensity_factors;

    common.sample_peak_amplitudes = ...
        sample_peak_amplitudes;

    %% Clean cohort

    S = common;

    S.name = sprintf( ...
        "Synthetic rho %.2f - clean",rho);

    S.condition = "clean";

    S.reference = reference_clean';
    S.samples = clean_samples;

    clean_file = fullfile( ...
        data_root, ...
        sprintf('synthetic_rho_%s_clean.mat',tag));

    save(clean_file,'S','-v7.3');

    %% Perturbed cohort

    S = common;

    S.name = sprintf( ...
        "Synthetic rho %.2f - perturbed",rho);

    S.condition = "perturbed";

    S.reference = reference_perturbed';
    S.samples = perturbed_samples;

    S.reference_baseline_component = ...
        reference_baseline_component';

    S.reference_noise_component = ...
        reference_noise_component';

    S.sample_baseline_components = ...
        sample_baseline_components;

    S.sample_noise_components = ...
        sample_noise_components;

    perturbed_file = fullfile( ...
        data_root, ...
        sprintf('synthetic_rho_%s_perturbed.mat',tag));

    save(perturbed_file,'S','-v7.3');

    manifest.files(ir,1) = string(clean_file);
    manifest.files(ir,2) = string(perturbed_file);

end

%% ========================================================================
% Save manifest
% ========================================================================

manifest_file = fullfile( ...
    data_root,'synthetic_rho_manifest.mat');

save(manifest_file,'manifest','cfg');

%% ========================================================================
% Console summary
% ========================================================================

fprintf('\n');
fprintf('============================================================\n');
fprintf('SYNTHETIC RHO BENCHMARK GENERATED\n');
fprintf('============================================================\n\n');

fprintf('Samples:                  %d\n',n_samples);
fprintf('Time points:              %d\n',n_time);

fprintf('Calibration / test:       %d / %d\n', ...
    numel(calibration_idx),numel(test_idx));

fprintf('Rho values:               %s\n', ...
    mat2str(cfg.rho_values'));

fprintf('Noise sigma:              %.2f %% of max reference\n', ...
    100*cfg.noise_sigma_rel);

fprintf('Baseline amplitude:       %.2f %% of max reference\n', ...
    100*cfg.baseline_amplitude_rel);

fprintf('Global intensity range:   %s\n', ...
    mat2str(cfg.global_intensity_range));

fprintf('Peak intensity range:     %s\n', ...
    mat2str(cfg.peak_intensity_range));

fprintf('\nPrewarp quality by rho:\n');

for ir = 1:n_rho

    fprintf( ...
        ['  rho %.2f: identity RMSE %.3f, ' ...
         'affine-init RMSE %.3f, improvement %.1f %%\n'], ...
        cfg.rho_values(ir), ...
        median(identity_rmse_all{ir},'omitnan'), ...
        median(prewarp_rmse_all{ir},'omitnan'), ...
        100*(1- ...
        median(prewarp_rmse_all{ir},'omitnan')/ ...
        median(identity_rmse_all{ir},'omitnan')));

end

fprintf('\nMinimum true slope by rho:\n');

for ir = 1:n_rho

    fprintf('  rho %.2f: %.4f\n', ...
        cfg.rho_values(ir), ...
        min(min_true_slope_all{ir}));

end

fprintf('\nManifest:\n%s\n',manifest_file);

%% ========================================================================
% Diagnostic figure
% ========================================================================

fig = figure( ...
    'Name','Synthetic rho benchmark geometry', ...
    'Color','w', ...
    'Position',[100 100 1300 750]);

tl = tiledlayout(fig,2,3, ...
    'TileSpacing','compact', ...
    'Padding','compact');

%% Reference chromatogram

ax = nexttile(tl,1);

plot(ax,t,reference_clean,'k','LineWidth',1.4);
hold(ax,'on');

plot(ax,t,reference_perturbed,'LineWidth',0.8);

title(ax,'Reference used by alignment');
xlabel(ax,'Time index');
ylabel(ax,'Signal');
legend(ax,'Clean','Perturbed','Box','off');
grid(ax,'on');

%% Residual warp examples

rho_show = [0 0.5 1];

example_idx = test_idx(1);

for j = 1:3

    [~,ir] = min(abs(cfg.rho_values-rho_show(j)));

    ax = nexttile(tl,j+1);

    plot(ax,t, ...
        w_true_all{ir}(example_idx,:)' - ...
        w_anchor_affine_all{ir}(example_idx,:)', ...
        'LineWidth',1.3);

    yline(ax,0,'k--');

    title(ax,sprintf( ...
        'Residual warp, \\rho = %.2f', ...
        cfg.rho_values(ir)));

    xlabel(ax,'Sample coordinate');
    ylabel(ax,'Residual displacement');
    grid(ax,'on');

end

%% All true warps at rho=0 and rho=1

for j = 1:2

    target_rho = [0 1];

    [~,ir] = min(abs(cfg.rho_values-target_rho(j)));

    ax = nexttile(tl,4+j);

    plot(ax,t,w_true_all{ir}', ...
        'LineWidth',0.5);

    hold(ax,'on');

    plot(ax,t,t,'k--','LineWidth',1.3);

    title(ax,sprintf( ...
        'Generating warps, \\rho = %.2f', ...
        cfg.rho_values(ir)));

    xlabel(ax,'Sample coordinate');
    ylabel(ax,'Reference coordinate');
    grid(ax,'on');

end

%% ========================================================================
% Local functions
% ========================================================================

function value = random_uniform(range)

    value = range(1) + ...
        rand.*(range(2)-range(1));

end


function x = normalize_shape(x)

    x = x(:);

    scale = max(abs(x));

    assert(isfinite(scale) && scale>1e-12, ...
        'Degenerate residual shape.');

    x = x./scale;

end


function baseline = generate_smooth_baseline(u,amplitude)

    phase = 2*pi*rand;

    frequency = 0.55+0.35*rand;

    sinusoid = sin( ...
        2*pi.*frequency.*u+phase);

    curvature_sign = 2*(rand>0.5)-1;

    curvature = curvature_sign.*(u-0.5).^2;

    curvature = curvature./max(abs(curvature));

    shape = 0.70.*sinusoid + ...
            0.30.*curvature;

    shape = shape-mean(shape);

    shape = shape./max(abs(shape));

    baseline = amplitude.*shape;

end


function tag = rho_tag(rho)

    tag = sprintf('%03d',round(100*rho));

end
