function cmap = dci_cmap(n, kind)
%DCI_CMAP  Colour maps for DCI plots (no external toolbox needed).
%
%   cmap = dci_cmap(n) returns an n x 3 diverging red-white-blue map for
%   DCI and R (negative red, positive blue), close to ColorBrewer RdBu.
%   cmap = dci_cmap(n, 'seq') returns a white-to-red sequential map for
%   maxDCI and deltaDCI.

if nargin < 1 || isempty(n), n = 30; end
if nargin < 2, kind = 'div'; end

switch lower(kind)
    case 'div'
        anchors = [0.404 0.000 0.122
                   0.839 0.376 0.302
                   0.969 0.969 0.969
                   0.263 0.576 0.765
                   0.020 0.188 0.380];
    case 'seq'
        anchors = [1.000 0.961 0.941
                   0.988 0.733 0.631
                   0.984 0.416 0.290
                   0.796 0.094 0.114
                   0.404 0.000 0.051];
    otherwise
        error('dci_cmap:kind', 'kind must be ''div'' or ''seq''.');
end
x = linspace(0, 1, size(anchors, 1));
cmap = interp1(x, anchors, linspace(0, 1, n));
end
