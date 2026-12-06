%EXAMPLE_SYNTHETIC_MAP  Full workflow on a synthetic global grid.
%
%   Five synthetic "products" of a variable W are generated from a common
%   driver T with a prescribed correlation field. One product has the
%   opposite sign over part of the domain (sign conflict) and one has no
%   data poleward of 60 degrees (missing data). For each product:
%     1) dci_corr gives the per-cell correlation R and p-value,
%     2) dci combines the five R and p maps into DCI, maxDCI, deltaDCI.
%   The figure is saved to examples/output/example_synthetic_map.png.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..'));

if exist('rng', 'file') || exist('rng', 'builtin')
    rng(1);
else
    randn('state', 1); %#ok<RAND>
end

% ---- grid and time ------------------------------------------------------
res = 2;                                   % degrees
lat = (90 - res/2):-res:(-90 + res/2);
lon = (-180 + res/2):res:(180 - res/2);
[LON, LAT] = meshgrid(lon, lat);
[nr, nc] = size(LAT);
nt = 120;                                  % e.g. 10 years of monthly data

names = {'P1', 'P2', 'P3', 'P4', 'P5'};
nd = numel(names);

% ---- prescribed correlation field ---------------------------------------
% Positive in the tropics, falling to zero at 45 degrees; a weak zonal
% wave adds structure and small negative values at higher latitudes.
rho = 0.55 * cosd(2 * LAT) .* (abs(LAT) < 45) + 0.15 * cosd(3 * LON) .* cosd(LAT);
rho = max(min(rho, 0.9), -0.9);

T = randn(nr, nc, nt);                     % common driver (e.g. dew point)

R = NaN(nr, nc, nd);
p = NaN(nr, nc, nd);
for k = 1:nd
    rk = rho + 0.05 * (k - 3);             % small product-dependent bias
    if k == 4                              % P4: sign conflict over a box
        box = LAT > -10 & LAT < 30 & LON > 60 & LON < 150;
        rk(box) = -rk(box);
    end
    rk = max(min(rk, 0.95), -0.95);
    W = rk .* T + sqrt(1 - rk.^2) .* randn(nr, nc, nt);
    if k == 5                              % P5: no data poleward of 60
        W(repmat(abs(LAT) > 60, [1, 1, nt])) = NaN;
    end
    [R(:, :, k), p(:, :, k)] = dci_corr(W, T);
end

% ---- DCI ------------------------------------------------------------------
[D,  Dmax,  dD]  = dci(R, p);                                   % strict
[Da, Dmaxa, dDa] = dci(R, p, 'MissingMode', 'available', 'MinDatasets', 4);
Rmean = mean(R, 3);                                             % NaN if any missing

fprintf('Cells with valid DCI: strict %d, available %d (of %d)\n', ...
    sum(~isnan(D(:))), sum(~isnan(Da(:))), numel(D));
fprintf('Median deltaDCI inside the conflict box: %.2f, outside: %.2f\n', ...
    median(dD(box & ~isnan(dD))), median(dD(~box & ~isnan(dD))));

% ---- figure -------------------------------------------------------------
fig = figure('Color', 'w', 'Position', [100 100 1100 640]);
panels = {Rmean, 'Mean R (5 products)',               'div'
          Dmax,  'maxDCI = NS/ND',                    'seq'
          D,     'DCI',                               'div'
          dD,    'deltaDCI = maxDCI - |DCI|',         'seq'
          Da,    'DCI, MissingMode available (min 4)', 'div'
          Dmaxa, 'maxDCI, MissingMode available',      'seq'};
for k = 1:size(panels, 1)
    subplot(3, 2, k);
    map = panels{k, 1};
    imagesc(lon, lat, map, 'AlphaData', double(~isnan(map)));
    set(gca, 'YDir', 'normal', 'Color', [0.85 0.85 0.85], 'FontSize', 9);
    if strcmp(panels{k, 3}, 'div')
        colormap(gca, dci_cmap(20, 'div')); caxis([-1 1]);
    else
        colormap(gca, dci_cmap(20, 'seq')); caxis([0 1]);
    end
    colorbar;
    title(panels{k, 2}, 'FontWeight', 'normal');
    xlim([-180 180]); ylim([-90 90]);
    set(gca, 'XTick', -180:60:180, 'YTick', -90:30:90);
end

outDir = fullfile(here, 'output');
if ~exist(outDir, 'dir'), mkdir(outDir); end
outFile = fullfile(outDir, 'example_synthetic_map.png');
print(fig, outFile, '-dpng', '-r130');
fprintf('Saved %s\n', outFile);
