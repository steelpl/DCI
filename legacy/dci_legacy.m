function [DCI, maxDCI, deltaDCI, NS] = dci_legacy(R_all, pall_all)
%DCI_LEGACY  DCI block of c3plot_Ovr_R_WT_DCI.m, unchanged, as a function.
%
%   Used only by tests/run_tests.m to check that dci(..., 'MissingMode',
%   'strict') reproduces the original calculation. R_all and pall_all are
%   nr x nc x ND stacks of Rall and pall. The only change is that
%   sum(A,3,'omitnan') goes through omitsum3 so that the check also runs
%   in GNU Octave, whose sum has no 'omitnan' flag.

nD = size(R_all, 3);
h_all = NaN(size(R_all));
for i = 1:nD
    pall = pall_all(:, :, i);
    h = zeros(size(pall));
    h(pall < 0.05) = 1;
    h_all(:, :, i) = h;
end

DCI = (1/nD).*omitsum3((h_all.*R_all)./abs(R_all));
NS = omitsum3(h_all);
maxDCI = NS./nD; % NS/ND
deltaDCI = maxDCI - abs(DCI);

nanmap = sum(isnan(R_all),3);

maxDCI(nanmap >0) = NaN; %Fig1a
DCI(nanmap >0) = NaN; %Fig1b
deltaDCI(nanmap >0) = NaN; %Fig1c
end

function s = omitsum3(A)
% sum(A, 3, 'omitnan') in MATLAB and Octave.
try
    s = sum(A, 3, 'omitnan');
catch
    A(isnan(A)) = 0;
    s = sum(A, 3);
end
end
