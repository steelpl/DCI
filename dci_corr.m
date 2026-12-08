function [R, p, n] = dci_corr(X, Y, varargin)
%DCI_CORR  Correlation and two-sided p-value along one dimension.
%
%   [R, p, n] = dci_corr(X, Y) computes, for every series along the last
%   dimension of X (time), the Pearson correlation between X and Y using
%   pairwise-complete samples, its two-sided p-value and the sample size.
%   For an nr x nc x nt stack the outputs are nr x nc.
%
%   Y can be an array of the same size as X, or a vector with one value
%   per time step that is applied to every series. With Y = time index,
%   R is the correlation with time and p equals the p-value of the OLS
%   trend slope, so dci_corr also gives trend significance.
%
%   Name-value options
%     'Dim'    Time dimension (default ndims(X)).
%     'Type'   'Pearson' (default) or 'Spearman'.
%     'Mask'   Logical array (size of X, or a time vector) selecting the
%              samples to use, e.g. P > 1 & T > 273.15. Default: all.
%     'MinN'   Minimum number of paired samples (default 3). Fewer gives
%              NaN.
%
%   The p-value uses the t distribution with n - 2 degrees of freedom,
%   as MATLAB corr does for Pearson (agreement to 1e-13 in checks). For
%   Spearman the same approximation is applied to the rank correlation.
%   MATLAB corr uses other p-value methods for small samples and for data
%   without ties, so Spearman p can differ (checks: up to 0.0009 at n = 60
%   without ties, 0.025 at n = 8). Only base functions are used; the
%   Statistics Toolbox is not required.
%
%   See also DCI.

opt.Dim  = ndims(X);
opt.Type = 'pearson';
opt.Mask = [];
opt.MinN = 3;
for k = 1:2:numel(varargin)
    switch lower(varargin{k})
        case 'dim',  opt.Dim  = varargin{k+1};
        case 'type', opt.Type = lower(varargin{k+1});
        case 'mask', opt.Mask = varargin{k+1};
        case 'minn', opt.MinN = varargin{k+1};
        otherwise
            error('dci_corr:options', 'Unknown option ''%s''.', varargin{k});
    end
end
dim = opt.Dim;
nt  = size(X, dim);

X = double(X);
Y = expand_along(double(Y), size(X), dim, nt, 'Y');

valid = ~isnan(X) & ~isnan(Y);
if ~isempty(opt.Mask)
    valid = valid & expand_along(logical(opt.Mask), size(X), dim, nt, 'Mask');
end

if strcmp(opt.Type, 'spearman')
    X = rank_along(X, valid, dim);
    Y = rank_along(Y, valid, dim);
elseif ~strcmp(opt.Type, 'pearson')
    error('dci_corr:type', 'Type must be ''Pearson'' or ''Spearman''.');
end

X(~valid) = 0;
Y(~valid) = 0;
n  = sum(valid, dim);
mx = sum(X, dim) ./ n;
my = sum(Y, dim) ./ n;
dx = (X - mx) .* valid;
dy = (Y - my) .* valid;

sxy = sum(dx .* dy, dim);
sxx = sum(dx .^ 2, dim);
syy = sum(dy .^ 2, dim);
R = sxy ./ sqrt(sxx .* syy);
R = max(min(R, 1), -1);                 % guard round-off

df = n - 2;
t2 = R .^ 2 .* df ./ max(1 - R .^ 2, 0); % t^2, Inf when |R| = 1
x  = df ./ (df + t2);
x(isinf(t2)) = 0;
p  = NaN(size(R));
ok = df > 0 & ~isnan(R);
p(ok) = betainc(x(ok), df(ok) / 2, 0.5);

few = n < opt.MinN;
R(few) = NaN;
p(few) = NaN;
end

% -------------------------------------------------------------------------
function A = expand_along(A, sz, dim, nt, name)
% Broadcast a time vector along dimension dim, or check full size.
if isequal(size(A), sz)
    return
end
if isvector(A) && numel(A) == nt
    shape = ones(1, max(dim, 2));
    shape(dim) = nt;
    A = reshape(A, shape);
    if islogical(A)
        A = A & true(sz);
    else
        A = A + zeros(sz);
    end
else
    error('dci_corr:size', ...
        '%s must match the size of X or be a vector of length size(X, Dim).', name);
end
end

% -------------------------------------------------------------------------
function Rk = rank_along(A, valid, dim)
% Average ranks of the valid samples of each series; invalid -> NaN.
perm = [dim, setdiff(1:ndims(A), dim)];
A2 = permute(A, perm);
V2 = permute(valid, perm);
sz = size(A2);
A2 = reshape(A2, sz(1), []);
V2 = reshape(V2, sz(1), []);
Rk2 = NaN(size(A2));
for j = 1:size(A2, 2)
    idx = find(V2(:, j));
    if isempty(idx), continue, end
    Rk2(idx, j) = tied_rank(A2(idx, j));
end
Rk = ipermute(reshape(Rk2, sz), perm);
end

function r = tied_rank(a)
[s, order] = sort(a(:));
m = numel(s);
r0 = (1:m)';
k = 1;
while k <= m
    e = k;
    while e < m && s(e + 1) == s(k)
        e = e + 1;
    end
    r0(k:e) = (k + e) / 2;
    k = e + 1;
end
r = zeros(m, 1);
r(order) = r0;
end
