function [w, aligned, info] = stw_gn(reference, sample, ndx, opts)
%STW_GN Semi-parametric Time Warping with a cubic B-spline basis.
%
% [w, aligned, info] = stw_gn(reference, sample, ndx, opts)
%
% Benchmark-oriented MATLAB implementation based on the public MATLAB STW
% implementation by Christina de Bruyn Kops (2014/2015), itself based on
% the STW formulation of van Nederkassel et al. (2006) and on Eilers' PTW
% code. The original package uses an explicit linear column together with
% cubic B-splines. Because a cubic B-spline space already contains affine
% functions, that parameterization is rank-deficient. This benchmark version
% uses the equivalent full-rank spline space without the redundant linear
% column, and adds optional damping, a maximum pointwise update and
% diagnostics so that it can be compared under the same numerical
% conditions as PTW/NPTW.
%
% INPUTS
%   reference : reference chromatogram (vector)
%   sample    : chromatogram to align to reference (vector)
%   ndx       : number of equal spline intervals / knot spacing parameter
%   opts      : optional structure
%       .max_it       maximum iterations (default 100)
%       .tol          relative RMS-change tolerance (default 1e-8)
%       .damping      backtracking damping (default true)
%       .max_step     maximum pointwise warp update in samples (default 5)
%       .min_alpha    minimum damping factor (default 1/128)
%       .w0           initial reference-to-sample warp (default identity)
%       .coef0        initial basis coefficients; ignored if w0 supplied
%       .min_coverage minimum accepted interpolation coverage (default 0.80)
%
% OUTPUTS
%   w        : reference-to-sample warp. aligned(i) = sample(w(i)).
%   aligned  : aligned sample on the reference grid; NaN outside support.
%   info     : convergence and geometry diagnostics.
%
% LICENSE NOTE
%   The basis construction and algorithmic structure are derived from the
%   BSD-licensed MATLAB package by Christina de Bruyn Kops. Keep the
%   accompanying STW license/attribution when redistributing this file.

if nargin < 4 || isempty(opts), opts = struct(); end
if nargin < 3 || isempty(ndx), ndx = 12; end

reference = reference(:);
sample = sample(:);
if numel(reference) ~= numel(sample)
    error('stw_gn:LengthMismatch', ...
        'reference and sample must have the same number of points.');
end
if ndx < 1 || ndx ~= floor(ndx)
    error('stw_gn:InvalidNdx', 'ndx must be a positive integer.');
end

m = numel(reference);
t = (1:m)';
bdeg = 3;
% Evaluate the right boundary from inside the spline domain.
%
% The B-spline implementation uses half-open knot intervals. Therefore,
% evaluating exactly at t = m can leave the final basis row equal to zero.
% Use the left-hand limit at the final sampling position.

t_basis = t;

if m > 1
    t_basis(end) = m - 1e-10;
end

B = stw_bspline_basis( ...
    t_basis, ...
    1, ...
    m, ...
    ndx, ...
    bdeg);

if any(sum(abs(B),2) <= eps)

    error( ...
        'stw_gn:InvalidSplineBasis', ...
        'The B-spline basis contains an empty row.');

end

n_basis = size(B, 2);

max_it       = get_opt(opts, 'max_it', 100);
tol          = get_opt(opts, 'tol', 1e-8);
damping      = get_opt(opts, 'damping', true);
max_step     = get_opt(opts, 'max_step', 5);
min_alpha    = get_opt(opts, 'min_alpha', 1/128);
min_coverage = get_opt(opts, 'min_coverage', 0.80);

if isfield(opts, 'w0') && ~isempty(opts.w0)
    w0 = opts.w0(:);
    if numel(w0) ~= m
        error('stw_gn:InvalidW0', 'opts.w0 must have the signal length.');
    end
    a = B \ w0;
elseif isfield(opts, 'coef0') && ~isempty(opts.coef0)
    a = opts.coef0(:);
    if numel(a) ~= n_basis
        error('stw_gn:InvalidCoef0', ...
            'opts.coef0 must contain %d coefficients.', n_basis);
    end
else
    % The cubic B-spline space already contains affine functions.
    % Project the identity warp onto the spline basis. This avoids the
    % redundant explicit linear column used by the original STW code.
    a = B \ t;
end

rms_history = nan(max_it + 1, 1);
alpha_history = nan(max_it, 1);
converged = false;
exitflag = 0;

[w, aligned, g, valid] = evaluate_state(a, B, sample, m);
rms_current = local_rms(reference(valid), aligned(valid));
rms_history(1) = rms_current;
if mean(valid) < min_coverage
    exitflag = -2;
end

for it = 1:max_it
    if exitflag < 0, break; end

    r = reference(valid) - aligned(valid);
    Q = g .* B(valid, :);

    if isempty(Q) || rank(Q) == 0
        exitflag = -3;
        break;
    end

    da = Q \ r;
    dw = B * da;

    if isfinite(max_step) && max_step > 0
        s = max(abs(dw), [], 'omitnan');
        if s > max_step
            da = da * (max_step / s);
        end
    end

    alpha = 1;
    accepted = false;
    while true
        a_trial = a + alpha * da;
        [w_trial, aligned_trial, g_trial, valid_trial] = ...
            evaluate_state(a_trial, B, sample, m);
        coverage_trial = mean(valid_trial);
        rms_trial = local_rms(reference(valid_trial), aligned_trial(valid_trial));

        if ~damping || ...
                (coverage_trial >= min_coverage && ...
                 isfinite(rms_trial) && rms_trial <= rms_current)
            accepted = true;
            break;
        end

        alpha = alpha / 2;
        if alpha < min_alpha
            break;
        end
    end

    if ~accepted
        exitflag = -4;
        break;
    end

    a = a_trial;
    w = w_trial;
    aligned = aligned_trial;
    g = g_trial;
    valid = valid_trial;
    alpha_history(it) = alpha;
    rms_history(it + 1) = rms_trial;

    rel_change = abs(rms_current - rms_trial) / max(rms_current, eps);
    rms_current = rms_trial;

    if rel_change < tol
        converged = true;
        exitflag = 1;
        break;
    end
end

if exitflag == 0 && ~converged
    it = max_it;
end

info = struct();
info.ndx = ndx;
info.bdeg = bdeg;
info.n_basis = n_basis;
info.coef = a;
info.n_iter = it;
info.converged = converged;
info.exitflag = exitflag;
info.rms = rms_current;
info.rms_history = rms_history(1:min(it + 1, numel(rms_history)));
info.alpha_history = alpha_history(1:min(it, numel(alpha_history)));
info.coverage = mean(valid);
info.valid = valid;
info.min_dw = min(diff(w), [], 'omitnan');
info.p01_dw = local_quantile(diff(w), 0.01);
info.p99_dw = local_quantile(diff(w), 0.99);
info.frac_nonpositive = mean(diff(w) <= 0, 'omitnan');
info.max_shift = max(abs(w - t), [], 'omitnan');

end

function [w, aligned, g, valid] = evaluate_state(a, B, sample, m)
w = B * a;
valid = isfinite(w) & w > 1 & w < m;
aligned = nan(m, 1);
g = nan(sum(valid), 1);
if any(valid)
    ti = floor(w(valid));
    frac = w(valid) - ti;
    y0 = sample(ti);
    y1 = sample(ti + 1);
    g = y1 - y0;
    aligned(valid) = y0 + frac .* g;
end
end

function v = local_rms(a, b)
mask = isfinite(a) & isfinite(b);
a = a(mask); b = b(mask);
if numel(a) < 3
    v = Inf;
else
    v = sqrt(mean((a - b).^2));
end
end

function q = local_quantile(x, p)
x = sort(x(isfinite(x)));
if isempty(x), q = NaN; return; end
idx = 1 + (numel(x)-1)*p;
lo = floor(idx); hi = ceil(idx);
if lo == hi
    q = x(lo);
else
    q = x(lo) + (idx-lo)*(x(hi)-x(lo));
end
end

function value = get_opt(opts, name, default_value)
if isfield(opts, name) && ~isempty(opts.(name))
    value = opts.(name);
else
    value = default_value;
end
end
