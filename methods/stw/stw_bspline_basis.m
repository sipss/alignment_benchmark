function B = stw_bspline_basis(x, xl, xr, ndx, bdeg)
%STW_BSPLINE_BASIS Equidistant B-spline basis used by the STW benchmark.
%
% Adapted from the BSD-licensed bspline_chrom.m distributed with Christina
% de Bruyn Kops' MATLAB STW package (2014/2015), based on the recurrence
% construction of Eilers and Marx (1996).

dx = (xr - xl) / ndx;
t = xl + dx * (-bdeg:(ndx-1));
T = ones(size(x)) * t;
X = x * ones(size(t));
P = (X - T) / dx;
B = (T <= X) & (X < (T + dx));
r = [2:length(t), 1];
for k = 1:bdeg
    B = (P .* B + (k + 1 - P) .* B(:, r)) / k;
end
end
