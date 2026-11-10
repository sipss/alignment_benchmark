function [w, aligned, info] = ptw_gn(reference, sample, degree, opts)
%PTW_GN Parametric Time Warping with a configurable polynomial degree.
%
% [w, aligned, info] = ptw_gn(reference, sample, degree, opts)
%
% Independent MATLAB implementation of the PTW idea described by Eilers
% (Anal. Chem. 2004) and informed by the public R package 'ptw'. The
% implementation is intentionally compact and uses a Gauss-Newton update in
% coefficient space so that it can later be compared closely with NPTW.
%
% INPUTS
%   reference : reference chromatogram (vector)
%   sample    : chromatogram to align to reference (vector)
%   degree    : polynomial degree, e.g. 1, 2, 3, ...
%   opts      : optional structure
%       .max_it       maximum iterations (default 100)
%       .tol          relative RMS-change tolerance (default 1e-8)
%       .damping      backtracking damping (default true)
%       .max_step     maximum pointwise warp update in samples (default 5)
%       .min_alpha    minimum damping factor (default 1/128)
%       .w0           initial reference-to-sample warp (default identity)
%       .coef0        initial coefficients in normalized basis; ignored if
%                     w0 is supplied. Identity is [0 1 0 ...].
%       .min_coverage minimum accepted interpolation coverage (default 0.80)
%
% OUTPUTS
%   w        : reference-to-sample warp. aligned(i) = sample(w(i)).
%   aligned  : aligned sample on the reference grid; NaN outside support.
%   info     : convergence and geometry diagnostics.
%
% POLYNOMIAL REPRESENTATION
%   u = (t-1)/(m-1), 0 <= u <= 1
%   w(t) = 1 + (m-1) * sum_{k=0}^degree c_k u^k
%
% Thus c = [0 1 0 ...] is the identity transformation. Scaling the time
% coordinate avoids the poor numerical conditioning of high powers of the
% raw sample index.
%
% NOTE
%   The public R package uses a polynomial PTW representation of arbitrary
%   degree and supports RMS/WCC criteria. This MATLAB function implements the
%   RMS/Gauss-Newton form needed for the planned PTW-NPTW comparison; it is
%   not a line-by-line translation of the R package.

if nargin < 4 || isempty(opts), opts = struct(); end
if nargin < 3 || isempty(degree), degree = 2; end

reference = reference(:);
sample = sample(:);

if numel(reference) ~= numel(sample)
    error('ptw_gn:LengthMismatch', ...
        'reference and sample must have the same number of points.');
end
if degree < 1 || degree ~= floor(degree)
    error('ptw_gn:InvalidDegree', 'degree must be a positive integer.');
end

m = numel(reference);
t = (1:m)';
u = (t - 1) / max(m - 1, 1);
Phi = ones(m, degree + 1);
for k = 1:degree
    Phi(:, k + 1) = u.^k;
end
% B maps normalized polynomial coefficients to warp coordinates in samples.
B = (m - 1) * Phi;
% Intercept needs the +1 origin shift: w = 1 + B*c.

max_it       = get_opt(opts, 'max_it', 100);
tol          = get_opt(opts, 'tol', 1e-8);
damping      = get_opt(opts, 'damping', true);
max_step     = get_opt(opts, 'max_step', 5);
min_alpha    = get_opt(opts, 'min_alpha', 1/128);
min_coverage = get_opt(opts, 'min_coverage', 0.80);

if isfield(opts, 'w0') && ~isempty(opts.w0)
    w0 = opts.w0(:);
    if numel(w0) ~= m
        error('ptw_gn:InvalidW0', 'opts.w0 must have the signal length.');
    end
    c = B \ (w0 - 1);
elseif isfield(opts, 'coef0') && ~isempty(opts.coef0)
    c = opts.coef0(:);
    if numel(c) ~= degree + 1
        error('ptw_gn:InvalidCoef0', ...
            'opts.coef0 must contain degree+1 coefficients.');
    end
else
    c = zeros(degree + 1, 1);
    c(2) = 1;
end

rms_history = nan(max_it + 1, 1);
alpha_history = nan(max_it, 1);
converged = false;
exitflag = 0;

[w, aligned, g, valid] = evaluate_state(c, B, sample, m);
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

    dc = Q \ r;
    dw = B * dc;

    if isfinite(max_step) && max_step > 0
        s = max(abs(dw), [], 'omitnan');
        if s > max_step
            dc = dc * (max_step / s);
        end
    end

    alpha = 1;
    accepted = false;
    while true
        c_trial = c + alpha * dc;
        [w_trial, aligned_trial, g_trial, valid_trial] = ...
            evaluate_state(c_trial, B, sample, m);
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

    c = c_trial;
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
info.degree = degree;
info.coef_normalized = c;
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

function [w, aligned, g, valid] = evaluate_state(c, B, sample, m)
w = 1 + B * c;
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
