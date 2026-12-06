function run_tests()
%RUN_TESTS  Checks for dci, dci_corr and dci_load_stack.
%
%   Run from any folder:  run('tests/run_tests.m')  or  run_tests
%   Works in MATLAB (R2016b or later) and GNU Octave (8.x tested).
%   Reference p-values were computed with SciPy 1.18 (scipy.stats).

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(root);
addpath(fullfile(root, 'legacy'));

nPass = 0; nFail = 0;
    function check(cond, name)
        if cond
            nPass = nPass + 1;
            fprintf('  pass  %s\n', name);
        else
            nFail = nFail + 1;
            fprintf('  FAIL  %s\n', name);
        end
    end
near = @(a, b, tol) isequal(size(a), size(b)) && all(abs(a(:) - b(:)) <= tol | (isnan(a(:)) & isnan(b(:))));

fprintf('dci: hand-checked cases\n');
R = [ .6  .5  .4  .3  .2
      .6  .5  .4 -.3 -.2
      .6  .5  .1  .1 -.1
      .1  .1 -.1  .1  .0
      .6 -.5  .1  .1 -.1
      .6  .5  .4  .3 NaN];
p = [.001 .01 .02 .03 .04
     .001 .01 .02 .03 .04
     .001 .01 .30 .50 .60
     .20  .40 .60 .70 .90
     .001 .01 .30 .50 .60
     .001 .01 .02 .03 NaN];
[D, Dm, dD, info] = dci(R, p, 'Dim', 2);
check(near(D,  [1; .2; .4; 0; 0; NaN], 1e-12), 'DCI values');
check(near(Dm, [1;  1; .4; 0; .4; NaN], 1e-12), 'maxDCI values');
check(near(dD, [0; .8;  0; 0; .4; NaN], 1e-12), 'deltaDCI values');
check(isequal(info.NS(1:5), [5; 5; 2; 0; 2]), 'NS counts');
check(near(dD(1:5), 2 * min(info.NPos(1:5), info.NNeg(1:5)) / 5, 1e-12), ...
    'deltaDCI = 2 min(NPos, NNeg) / ND');
[Da, Dma] = dci(R, p, 'Dim', 2, 'MissingMode', 'available');
check(near(Da(6), 1, 1e-12) && near(Dma(6), 1, 1e-12), 'available mode uses ND = 4');
Db = dci(R, p, 'Dim', 2, 'MissingMode', 'available', 'MinDatasets', 5);
check(isnan(Db(6)) && ~isnan(Db(1)), 'MinDatasets drops cells');
[D1, Dm1] = dci(R(2, :), p(2, :));
check(near(D1, .2, 1e-12) && near(Dm1, 1, 1e-12), 'row vector input, default Dim');
D2 = dci(R, p, 'Dim', 2, 'Alpha', 0.015);
check(near(D2(1:2), [.4; .4], 1e-12), 'Alpha option');
D3 = dci(R, p < 0.05, 'Dim', 2);
check(near(D3, D, 1e-12), 'logical significance input');

fprintf('dci: reproduces legacy c3plot_Ovr_R_WT_DCI.m\n');
if exist('rng', 'file') || exist('rng', 'builtin'), rng(7); else, rand('state', 7); end %#ok<RAND>
nr = 40; nc = 60; nd = 5;
Rs = 2 * rand(nr, nc, nd) - 1;
ps = rand(nr, nc, nd) .^ 3;                   % many significant values
Rs(rand(size(Rs)) < 0.03) = NaN;              % missing R
ps(rand(size(ps)) < 0.03) = NaN;              % missing p with valid R
Rs(rand(size(Rs)) < 0.01) = 0;                % exact zeros
[L1, L2, L3, LNS] = dci_legacy(Rs, ps);
[N1, N2, N3, ii]  = dci(Rs, ps);
check(near(N1, L1, 1e-12), 'DCI identical to legacy');
check(near(N2, L2, 1e-12), 'maxDCI identical to legacy');
check(near(N3, L3, 1e-12), 'deltaDCI identical to legacy');
LNS(isnan(L1)) = NaN; NNS = double(ii.NS); NNS(isnan(N1)) = NaN;
check(near(NNS, LNS, 0), 'NS identical to legacy');
Pm = permute(Rs, [3 1 2]); Pp = permute(ps, [3 1 2]);
check(near(squeeze(dci(Pm, Pp, 'Dim', 1)), N1, 1e-12), 'Dim option on permuted stack');

fprintf('dci: input checks\n');
check(throws(@() dci(Rs, ps(:, :, 1:4))), 'size mismatch is an error');
check(throws(@() dci(Rs, ps, 'Alpha', 1.2)), 'bad Alpha is an error');
check(throws(@() dci(Rs, ps, 'MissingMode', 'x')), 'bad MissingMode is an error');

fprintf('dci_corr: against SciPy\n');
x  = 1:12;
y  = [2.1 1.9 3.5 2.8 4.0 3.7 5.2 4.4 6.1 5.0 6.8 7.3];
y2 = [0.3 -1.2 0.8 0.1 -0.5 1.1 -0.9 0.4 0.2 -0.3 0.7 -0.6];
z  = [1 2 2 3 5 5 5 8 9 10 10 12];
[r, pv, n] = dci_corr(y, x);
check(abs(r - 0.9446576082264613) < 1e-12 && abs(pv - 3.7243848472412062e-06) / 3.72e-6 < 1e-8 ...
    && n == 12, 'Pearson r and p');
[r, pv] = dci_corr(y2, x);
check(abs(r - 0.01238016678368159) < 1e-12 && abs(pv - 0.9695394085859304) < 1e-10, ...
    'Pearson near zero (equals OLS slope p)');
[r, pv] = dci_corr(z, y, 'Type', 'Spearman');
check(abs(r - 0.9117120056348832) < 1e-12 && abs(pv - 3.63712226697753e-05) / 3.64e-5 < 1e-8, ...
    'Spearman with ties');

fprintf('dci_corr: stacks, NaN, mask\n');
nt = 50;
X = randn(6, 7, nt); Y = 0.5 * X + randn(6, 7, nt);
X(1, 1, 3) = NaN; Y(2, 2, [5 9]) = NaN; X(3, 3, :) = NaN;
[Rr, Pr, Nr] = dci_corr(X, Y);
xa = squeeze(X(2, 2, :)); ya = squeeze(Y(2, 2, :)); k = ~isnan(xa) & ~isnan(ya);
c = corrcoef(xa(k), ya(k));
check(abs(Rr(2, 2) - c(1, 2)) < 1e-12 && Nr(2, 2) == nt - 2, 'pairwise-complete per cell');
check(isnan(Rr(3, 3)) && isnan(Pr(3, 3)), 'all-NaN series gives NaN');
M = X > 0;
Rm = dci_corr(X, Y, 'Mask', M);
xa = squeeze(X(4, 5, :)); ya = squeeze(Y(4, 5, :)); k = xa > 0;
c = corrcoef(xa(k), ya(k));
check(abs(Rm(4, 5) - c(1, 2)) < 1e-12, 'Mask selects samples');
Rt = dci_corr(X, (1:nt)');
xa = squeeze(X(5, 6, :));
c = corrcoef(xa, (1:nt)');
check(abs(Rt(5, 6) - c(1, 2)) < 1e-12, 'time vector broadcast');
Rf = dci_corr(X(:, :, 1:2), Y(:, :, 1:2));
check(all(isnan(Rf(:))), 'MinN = 3 default');
[~, P1] = dci_corr([1 2 3 4], [2 4 6 8]);
check(P1 == 0, 'perfect correlation gives p = 0');

fprintf('dci_load_stack\n');
tmp = tempname; mkdir(tmp);
names = {'A', 'B', 'C'};
for i = 1:3
    Rall = Rs(:, :, i); pall = ps(:, :, i); %#ok<NASGU>
    save(fullfile(tmp, ['R_WD_', names{i}, '.mat']), 'Rall', 'pall');
end
files = fullfile(tmp, strcat('R_WD_', names, '.mat'));
[Rl, pl, ok] = dci_load_stack(files);
check(near(Rl, Rs(:, :, 1:3), 0) && near(pl, ps(:, :, 1:3), 0) && all(ok), 'loads and stacks');
files{4} = fullfile(tmp, 'R_WD_missing.mat');
check(throws(@() dci_load_stack(files)), 'missing file is an error by default');
ws = warning('off', 'dci_load_stack:missing');
[Rl, ~, ok] = dci_load_stack(files, 'OnMissing', 'nan');
warning(ws);
check(isequal(ok, [true true true false]) && all(all(isnan(Rl(:, :, 4)))), 'OnMissing nan');
delete(fullfile(tmp, '*.mat')); rmdir(tmp);

fprintf('\n%d passed, %d failed\n', nPass, nFail);
if nFail > 0
    error('run_tests:failed', '%d test(s) failed.', nFail);
end
end

function tf = throws(f)
try
    f();
    tf = false;
catch
    tf = true;
end
end
