function result = run_alignment(method, reference, sample, cfg)
%RUN_ALIGNMENT Common interface for PTW, STW and NPTW.
%
%   result = run_alignment(method, reference, sample, cfg)
%
% COMMON WARP CONVENTION
% ----------------------
%
% All warps exposed by this wrapper use:
%
%   sample -> reference
%
% Thus:
%
%   sample(t) ~= reference(warp(t))
%
% PTW and STW internally use the opposite convention:
%
%   reference -> sample
%
% Their initial and final warps are therefore inverted inside this wrapper.
%
%
% INPUTS
% ------
%
% method
%   "ptw", "stw" or "nptw"
%
% reference
%   Reference chromatogram.
%
% sample
%   Chromatogram to align.
%
% cfg
%   Method configuration.
%
% Common fields:
%
%       .w0
%       .max_it
%       .tol
%       .max_step
%       .damping
%
% PTW:
%
%       .degree
%       .min_alpha
%       .min_coverage
%
% STW:
%
%       .ndx
%       .min_alpha
%       .min_coverage
%
% NPTW:
%
%       .lambda2
%       .w0_reg
%
%
% OUTPUT
% ------
%
% result.method
% result.warp
%       Warp in the common sample -> reference convention.
%
% result.aligned
%       Sample interpolated onto the reference grid.
%
% result.info
%       Common convergence and geometry diagnostics.
%
% result.raw_info
%       Original diagnostics returned by the method.
%
% result.native_warp
%       Warp returned directly by the underlying implementation.
%
%
% IMPORTANT
% ---------
%
% Numerical convergence and geometric validity are treated separately.
%
% PTW/STW initialization inversion allows linear extrapolation outside
% the measured interval because a valid shifted affine warp need not cover
% the complete target interval.
%
% Final non-monotone warps are never repaired.

if nargin < 4 || isempty(cfg)
    cfg = struct();
end

%% ------------------------------------------------------------------------
% Input preparation
% -------------------------------------------------------------------------

method = lower(string(method));

reference = reference(:);
sample = sample(:);

if numel(reference) ~= numel(sample)

    error( ...
        'run_alignment:LengthMismatch', ...
        'reference and sample must have the same number of points.');

end

n = numel(reference);
t = (1:n)';

if n < 3

    error( ...
        'run_alignment:SignalTooShort', ...
        'Signals must contain at least three points.');

end

if any(~isfinite(reference)) || ...
        any(~isfinite(sample))

    error( ...
        'run_alignment:NonFiniteInput', ...
        'reference and sample must contain finite values.');

end

%% ------------------------------------------------------------------------
% Common configuration
% -------------------------------------------------------------------------

w0_common = ...
    get_cfg(cfg,'w0',t);

w0_common = ...
    w0_common(:);

if numel(w0_common) ~= n

    error( ...
        'run_alignment:InvalidInitialization', ...
        'cfg.w0 must have the same length as the signals.');

end

max_it = ...
    get_cfg(cfg,'max_it',100);

tol = ...
    get_cfg(cfg,'tol',1e-8);

max_step = ...
    get_cfg(cfg,'max_step',5);

damping = ...
    get_cfg(cfg,'damping',true);

%% ------------------------------------------------------------------------
% Defaults for native-geometry diagnostics
% -------------------------------------------------------------------------

native_non_decreasing = ...
    NaN;

native_strictly_increasing = ...
    NaN;

native_invertible = ...
    NaN;

native_min_slope = ...
    NaN;

native_frac_negative = ...
    NaN;

native_frac_zero = ...
    NaN;

native_finite = ...
    NaN;

%% ========================================================================
% Run selected method
% ========================================================================

switch method

    %% ====================================================================
    % PTW
    % =====================================================================

    case "ptw"

        degree = ...
            get_cfg(cfg,'degree',2);

        min_alpha = ...
            get_cfg(cfg,'min_alpha',1/128);

        min_coverage = ...
            get_cfg(cfg,'min_coverage',0.80);

        % PTW uses reference -> sample.
        %
        % The common initialization uses sample -> reference,
        % so it must be inverted before calling PTW.

        w0_native = ...
            invert_monotone_warp( ...
                w0_common, ...
                t, ...
                'PTW initialization');

        opts = struct();

        opts.w0 = ...
            w0_native;

        opts.max_it = ...
            max_it;

        opts.tol = ...
            tol;

        opts.max_step = ...
            max_step;

        opts.damping = ...
            damping;

        opts.min_alpha = ...
            min_alpha;

        opts.min_coverage = ...
            min_coverage;

        [native_warp, aligned_native, raw_info] = ...
            ptw_gn( ...
                reference, ...
                sample, ...
                degree, ...
                opts);

        native_warp = ...
            native_warp(:);

        % Native PTW geometry.

        [ ...
            native_non_decreasing, ...
            native_strictly_increasing, ...
            native_invertible] = ...
            assess_native_warp(native_warp);

        % Convert final PTW warp to common convention.
        %
        % If the native warp is not strictly increasing,
        % the common inverse is intentionally returned as NaN.

        [warp_common, final_inverse_ok] = ...
            invert_final_native_warp( ...
                native_warp, ...
                t);

        native_invertible = ...
            native_invertible && ...
            final_inverse_ok;

        % PTW already returns the aligned sample on the reference grid.

        aligned = ...
            aligned_native(:);

    %% ====================================================================
    % STW
    % =====================================================================

    case "stw"

        ndx = ...
            get_cfg(cfg,'ndx',12);

        min_alpha = ...
            get_cfg(cfg,'min_alpha',1/128);

        min_coverage = ...
            get_cfg(cfg,'min_coverage',0.80);

        % STW uses reference -> sample.

        w0_native = ...
            invert_monotone_warp( ...
                w0_common, ...
                t, ...
                'STW initialization');

        opts = struct();

        opts.w0 = ...
            w0_native;

        opts.max_it = ...
            max_it;

        opts.tol = ...
            tol;

        opts.max_step = ...
            max_step;

        opts.damping = ...
            damping;

        opts.min_alpha = ...
            min_alpha;

        opts.min_coverage = ...
            min_coverage;

        [native_warp, aligned_native, raw_info] = ...
            stw_gn( ...
                reference, ...
                sample, ...
                ndx, ...
                opts);

        native_warp = ...
            native_warp(:);

        % Native STW geometry.

        [ ...
            native_non_decreasing, ...
            native_strictly_increasing, ...
            native_invertible] = ...
            assess_native_warp(native_warp);

        % Convert final STW warp to common convention.

        [warp_common, final_inverse_ok] = ...
            invert_final_native_warp( ...
                native_warp, ...
                t);

        native_invertible = ...
            native_invertible && ...
            final_inverse_ok;

        aligned = ...
            aligned_native(:);

    %% ====================================================================
    % NPTW
    % =====================================================================

    case "nptw"

        lambda2 = ...
            get_cfg(cfg,'lambda2',1);

        w0_reg = ...
            get_cfg(cfg,'w0_reg',w0_common);

        w0_reg = ...
            w0_reg(:);

        if numel(w0_reg) ~= n

            error( ...
                'run_alignment:InvalidRegularizationWarp', ...
                'cfg.w0_reg must have the same length as the signals.');

        end

        opts = struct();

        opts.w0 = ...
            w0_common;

        opts.w0_reg = ...
            w0_reg;

        opts.max_it = ...
            max_it;

        opts.tol_rel_rms = ...
            tol;

        opts.max_step = ...
            max_step;

        opts.damping = ...
            damping;

        [native_warp, raw_info] = ...
            signalalign.nptw( ...
                reference, ...
                sample, ...
                lambda2, ...
                opts);

        native_warp = ...
            native_warp(:);

        % NPTW already uses the common convention.

        warp_common = ...
            native_warp;

        % For NPTW, native and common geometry are the same.

        [ ...
            native_non_decreasing, ...
            native_strictly_increasing, ...
            native_invertible] = ...
            assess_native_warp(native_warp);

        aligned = ...
            align_sample_from_common_warp( ...
                sample, ...
                warp_common, ...
                t);

    otherwise

        error( ...
            'run_alignment:UnknownMethod', ...
            'Unknown method: %s', ...
            method);

end

%% ------------------------------------------------------------------------
% Native-warp geometry diagnostics
% -------------------------------------------------------------------------

native_finite = ...
    all(isfinite(native_warp));

native_dw = ...
    diff(native_warp);

finite_native_dw = ...
    isfinite(native_dw);

if any(finite_native_dw)

    native_min_slope = ...
        min( ...
            native_dw(finite_native_dw));

    native_frac_negative = ...
        mean( ...
            native_dw(finite_native_dw) < 0);

    native_frac_zero = ...
        mean( ...
            native_dw(finite_native_dw) == 0);

else

    native_min_slope = ...
        NaN;

    native_frac_negative = ...
        NaN;

    native_frac_zero = ...
        NaN;

end

%% ------------------------------------------------------------------------
% Common geometry diagnostics
% -------------------------------------------------------------------------

dw = ...
    diff(warp_common);

finite_warp = ...
    isfinite(warp_common);

finite_dw = ...
    isfinite(dw);

if any(finite_dw)

    min_slope = ...
        min(dw(finite_dw));

    max_slope = ...
        max(dw(finite_dw));

    frac_negative = ...
        mean(dw(finite_dw) < 0);

    frac_zero = ...
        mean(dw(finite_dw) == 0);

else

    min_slope = ...
        NaN;

    max_slope = ...
        NaN;

    frac_negative = ...
        NaN;

    frac_zero = ...
        NaN;

end

if any(finite_warp)

    max_shift = ...
        max(abs( ...
            warp_common(finite_warp) - ...
            t(finite_warp)));

else

    max_shift = ...
        NaN;

end

% Common geometry is only considered evaluable when the full common warp
% is finite.

if all(finite_warp)

    non_decreasing = ...
        all(diff(warp_common) >= 0);

    strictly_increasing = ...
        all(diff(warp_common) > 0);

else

    non_decreasing = ...
        false;

    strictly_increasing = ...
        false;

end

% A one-to-one inverse exists only for a finite, strictly increasing warp.

invertible = ...
    all(finite_warp) && ...
    strictly_increasing;

coverage = ...
    mean( ...
        finite_warp & ...
        warp_common >= 1 & ...
        warp_common <= n);

%% ------------------------------------------------------------------------
% Common convergence diagnostics
% -------------------------------------------------------------------------

converged = ...
    get_info_field( ...
        raw_info, ...
        'converged', ...
        false);

n_iter = ...
    get_info_field( ...
        raw_info, ...
        'n_iter', ...
        NaN);

exitflag = ...
    get_info_field( ...
        raw_info, ...
        'exitflag', ...
        NaN);

%% ------------------------------------------------------------------------
% Assemble common info structure
% -------------------------------------------------------------------------

info = struct();

% Numerical optimization

info.converged = ...
    converged;

info.n_iter = ...
    n_iter;

info.exitflag = ...
    exitflag;

% Common warp geometry

info.min_slope = ...
    min_slope;

info.max_slope = ...
    max_slope;

info.frac_negative = ...
    frac_negative;

info.frac_zero = ...
    frac_zero;

info.non_decreasing = ...
    non_decreasing;

info.strictly_increasing = ...
    strictly_increasing;

info.invertible = ...
    invertible;

info.coverage = ...
    coverage;

info.max_shift = ...
    max_shift;

% Native warp geometry

info.native_non_decreasing = ...
    native_non_decreasing;

info.native_strictly_increasing = ...
    native_strictly_increasing;

info.native_invertible = ...
    native_invertible;

info.native_min_slope = ...
    native_min_slope;

info.native_frac_negative = ...
    native_frac_negative;

info.native_frac_zero = ...
    native_frac_zero;

info.native_finite = ...
    native_finite;

%% ------------------------------------------------------------------------
% Output structure
% -------------------------------------------------------------------------

result = struct();

result.method = ...
    method;

result.warp = ...
    warp_common;

result.aligned = ...
    aligned;

result.info = ...
    info;

result.raw_info = ...
    raw_info;

result.native_warp = ...
    native_warp;

end


%% =========================================================================
% Local functions
% =========================================================================

function w_inverse = invert_monotone_warp(w, t, label)
%INVERT_MONOTONE_WARP
% Invert a strictly increasing INITIALIZATION warp.
%
% Linear extrapolation is allowed because a valid shifted/scaled warp need
% not map the measured source domain onto the complete target domain.

w = ...
    w(:);

t = ...
    t(:);

if nargin < 3

    label = ...
        'Warp';

end

if numel(w) ~= numel(t)

    error( ...
        'run_alignment:InvalidInitialization', ...
        '%s has an invalid length.', ...
        label);

end

if any(~isfinite(w))

    error( ...
        'run_alignment:InvalidInitialization', ...
        '%s contains non-finite values.', ...
        label);

end

if any(diff(w) <= 0)

    error( ...
        'run_alignment:InvalidInitialization', ...
        '%s must be strictly increasing before inversion.', ...
        label);

end

w_inverse = ...
    interp1( ...
        w, ...
        t, ...
        t, ...
        'linear', ...
        'extrap');

if any(~isfinite(w_inverse))

    error( ...
        'run_alignment:InvalidInitialization', ...
        '%s could not be inverted.', ...
        label);

end

end


function [w_common, invertible] = ...
    invert_final_native_warp(w_native, t)
%INVERT_FINAL_NATIVE_WARP
% Convert a final PTW/STW warp from:
%
%   reference -> sample
%
% to:
%
%   sample -> reference
%
% No geometric repair is attempted.
%
% A final native warp is invertible only if it is finite and strictly
% increasing. Otherwise, w_common is returned as NaN.

w_native = ...
    w_native(:);

t = ...
    t(:);

w_common = ...
    nan(size(t));

invertible = ...
    false;

if numel(w_native) ~= numel(t)
    return
end

if any(~isfinite(w_native))
    return
end

if any(diff(w_native) <= 0)
    return
end

w_common = ...
    interp1( ...
        w_native, ...
        t, ...
        t, ...
        'linear', ...
        'extrap');

invertible = ...
    all(isfinite(w_common));

end


function [non_decreasing, strictly_increasing, invertible] = ...
    assess_native_warp(w)
%ASSESS_NATIVE_WARP
% Basic geometry of the warp returned directly by a method.

w = ...
    w(:);

if isempty(w) || ...
        any(~isfinite(w))

    non_decreasing = ...
        false;

    strictly_increasing = ...
        false;

    invertible = ...
        false;

    return

end

dw = ...
    diff(w);

non_decreasing = ...
    all(dw >= 0);

strictly_increasing = ...
    all(dw > 0);

invertible = ...
    strictly_increasing;

end


function aligned = ...
    align_sample_from_common_warp(sample, warp, t)
%ALIGN_SAMPLE_FROM_COMMON_WARP
% Place a sample on the reference grid from a common:
%
%   sample -> reference
%
% warp.
%
% Non-decreasing warps are accepted.
%
% Repeated target coordinates, which can occur when NPTW clips at domain
% boundaries, are collapsed before interpolation.
%
% A decreasing segment is not repaired.

sample = ...
    sample(:);

warp = ...
    warp(:);

t = ...
    t(:);

aligned = ...
    nan(size(sample));

valid = ...
    isfinite(warp) & ...
    isfinite(sample);

if nnz(valid) < 2
    return
end

w = ...
    warp(valid);

s = ...
    sample(valid);

if any(diff(w) < 0)

    % No repair of non-monotone final warps.
    return

end

% Remove repeated target coordinates caused by flat warp segments.

[w_unique, ia] = ...
    unique( ...
        w, ...
        'stable');

s_unique = ...
    s(ia);

if numel(w_unique) < 2
    return
end

% Only interpolate where the reference coordinate is supported by the
% estimated warp. Do not extrapolate aligned signal values.

inside = ...
    t >= w_unique(1) & ...
    t <= w_unique(end);

aligned(inside) = ...
    interp1( ...
        w_unique, ...
        s_unique, ...
        t(inside), ...
        'linear');

end


function value = ...
    get_cfg(cfg, field, default_value)
%GET_CFG Read configuration field or return a default value.

if isfield(cfg,field) && ...
        ~isempty(cfg.(field))

    value = ...
        cfg.(field);

else

    value = ...
        default_value;

end

end


function value = ...
    get_info_field(info, field, default_value)
%GET_INFO_FIELD Read diagnostic field or return a default value.

if isstruct(info) && ...
        isfield(info,field) && ...
        ~isempty(info.(field))

    value = ...
        info.(field);

else

    value = ...
        default_value;

end

end