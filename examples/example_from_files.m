%EXAMPLE_FROM_FILES  Original TPW_3hourly workflow with the new functions.
%
%   Step 1 (optional) replaces the per-pixel corr loop of b5cal_Ovr_R_WT.m
%   (TPW vs 2 m dew point) with one vectorised call per product and saves
%   R_WD_<product>.mat with Rall and pall.
%   Step 2 replaces the DCI block of c3plot_Ovr_R_WT_DCI.m.
%
%   Set dataDir and runStep1 below, or define them in the workspace before
%   calling run('examples/example_from_files.m'). Files expected by step 1
%   (as in the 2021 scripts): TPW_<product>.mat with TPW_all, and
%   D2m_ERA5.mat with D2m_all, all nr x nc x nt int arrays scaled by 1000
%   with fill value -9999.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));

if ~exist('dataDir', 'var') || isempty(dataDir)
    % folder with the .mat files (2021 project folder)
    dataDir = 'C:\Users\KHU\OneDrive\PC_BackUp\D_BackUp\01.Research\2021\06.TPW_3hourly';
end
if ~exist('runStep1', 'var')
    runStep1 = false;    % true to recompute R_WD_*.mat from TPW stacks
end
names    = {'MERRA2', 'ERA5', 'JRA55', 'NCEP', 'AIRS'};
prefix   = 'R_WD_';      % b5cal saves R_WD_; the 2021 c3plot loaded R_WT_
fillValue = -9999; scaleFactor = 1000;

% ---- step 1: R and p per product ------------------------------------------
if runStep1
    S = load(fullfile(dataDir, 'D2m_ERA5.mat'), 'D2m_all');
    T = double(S.D2m_all); T(T == fillValue) = NaN; T = T / scaleFactor;
    clear S
    for i = 1:numel(names)
        S = load(fullfile(dataDir, ['TPW_', names{i}, '.mat']), 'TPW_all');
        W = double(S.TPW_all); W(W == fillValue) = NaN; W = W / scaleFactor;
        clear S
        [Rall, pall] = dci_corr(W, T);       % pairwise Pearson, nr x nc
        % b4cal-type conditional samples: dci_corr(W, P, 'Mask', P > 1 & T > 273.15)
        save(fullfile(dataDir, [prefix, names{i}, '.mat']), 'Rall', 'pall', '-v7.3');
        fprintf('%s done\n', names{i});
    end
end

% ---- step 2: DCI ------------------------------------------------------------
files = fullfile(dataDir, strcat(prefix, names, '.mat'));
if ~all(cellfun(@(f) exist(f, 'file') == 2, files))
    fprintf('R_WD_*.mat files not found in %s. Set dataDir or runStep1.\n', dataDir);
    return
end

[R, p] = dci_load_stack(files);
[DCI, maxDCI, deltaDCI, info] = dci(R, p);   % Alpha 0.05, strict (as in 2021)
Rmean = mean(R, 3, 'omitnan');

fprintf('Share of all R values > 0.3: %.3f\n', sum(R(:) > 0.3) / sum(~isnan(R(:))));
fprintf('Cells with all %d products significant and same sign: %d\n', ...
    numel(names), sum(abs(DCI(:)) == 1));

save(fullfile(dataDir, 'DCI_R_WD.mat'), 'DCI', 'maxDCI', 'deltaDCI', 'Rmean', 'info');

% ---- quick-look maps (1 degree grid as in 2021) ----------------------------
lat = 89.5:-1:-89.5; lon = -179.5:1:179.5;
maps = {Rmean, 'Mean R', 'div'; maxDCI, 'maxDCI', 'seq'; ...
        DCI, 'DCI', 'div'; deltaDCI, 'deltaDCI', 'seq'};
figure('Color', 'w');
for k = 1:4
    subplot(2, 2, k);
    imagesc(lon, lat, maps{k, 1}, 'AlphaData', double(~isnan(maps{k, 1})));
    set(gca, 'YDir', 'normal');
    colormap(gca, dci_cmap(30, maps{k, 3}));
    if strcmp(maps{k, 3}, 'div'), caxis([-1 1]); else, caxis([0 1]); end
    colorbar; title(maps{k, 2});
end
% For publication maps, the 2021 script used the Mapping Toolbox (axesm,
% pcolorm), cbrewer and pdfprint; see legacy/c3plot_Ovr_R_WT_DCI.m.
