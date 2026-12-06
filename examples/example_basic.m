%EXAMPLE_BASIC  DCI for a few hand-checkable cases with five datasets.
%
%   Each row is one grid cell; columns are five datasets (e.g. MERRA2,
%   ERA5, JRA55, NCEP, AIRS). Run from the repository root or from this
%   folder.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));

%            R values of the five datasets          p-values
cases = {
  'A all significant, all positive', [ .6  .5  .4  .3  .2], [.001 .01 .02 .03 .04]
  'B all significant, 3 pos / 2 neg', [ .6  .5  .4 -.3 -.2], [.001 .01 .02 .03 .04]
  'C 2 significant positive, 3 not',  [ .6  .5  .1  .1 -.1], [.001 .01 .30 .50 .60]
  'D none significant',               [ .1  .1 -.1  .1  .0], [.20  .40 .60 .70 .90]
  'E 1 pos / 1 neg significant',      [ .6 -.5  .1  .1 -.1], [.001 .01 .30 .50 .60]
  'F one dataset missing (NaN)',      [ .6  .5  .4  .3 NaN], [.001 .01 .02 .03 NaN]
};

nCase = size(cases, 1);
R = NaN(nCase, 5);
p = NaN(nCase, 5);
for k = 1:nCase
    R(k, :) = cases{k, 2};
    p(k, :) = cases{k, 3};
end

% Datasets are along dimension 2 here (rows = cells).
[D,  Dmax,  dD,  info] = dci(R, p, 'Dim', 2);                            % original rule
[Da, Dmaxa, dDa]       = dci(R, p, 'Dim', 2, 'MissingMode', 'available');

fprintf('\n%-34s %5s %5s %5s %6s %7s %8s | %7s\n', 'Case', 'NS', 'NPos', 'NNeg', ...
    'DCI', 'maxDCI', 'deltaDCI', 'DCI(av)');
for k = 1:nCase
    fprintf('%-34s %5d %5d %5d %6.2f %7.2f %8.2f | %7.2f\n', cases{k, 1}, ...
        info.NS(k), info.NPos(k), info.NNeg(k), D(k), Dmax(k), dD(k), Da(k));
end
fprintf('\nDCI(av): MissingMode ''available'', ND = number of valid datasets.\n');

% Expected (strict):
%   A  1.00 1.00 0.00     D  0.00 0.00 0.00
%   B  0.20 1.00 0.80     E  0.00 0.40 0.40
%   C  0.40 0.40 0.00     F  NaN  NaN  NaN   (available: 1.00 1.00 0.00)
