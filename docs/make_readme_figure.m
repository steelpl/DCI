%MAKE_README_FIGURE  Draw docs/dci_overview.png, the overview figure in README.
%
%   (a) How DCI, maxDCI and deltaDCI read the significance and sign of five
%       datasets at one grid cell (four example cells).
%   (b, c) DCI and deltaDCI maps for five synthetic products, one of which
%       reverses sign in the dashed box (same set-up as
%       examples/example_synthetic_map.m).
%
%   Run from the repository root or from docs/. Base MATLAB only.

here = fileparts(mfilename('fullpath'));
root = fileparts(here);
addpath(root);

% ---- colours -------------------------------------------------------------
cPos  = [0.129 0.400 0.675];   % significant positive
cNeg  = [0.698 0.094 0.169];   % significant negative
cNS   = [0.850 0.850 0.850];   % not significant
cBand = [0.900 0.930 0.960];   % +/- maxDCI band
cGap  = [0.929 0.490 0.192];   % deltaDCI
cTxt  = [0.15 0.15 0.15];

% ---- example cells (+1, -1 significant; 0 not significant) --------------
cases = {
    'All significant, same sign', [ 1  1  1  1  1]
    'Few significant',            [ 1  1  0  0  0]
    'Mixed',                      [ 1  1  1 -1  0]
    'Sign conflict',              [ 1  1  1 -1 -1]
};
nCase = size(cases, 1);

fig = figure('Color', 'w', 'Units', 'pixels', 'Position', [50 50 1500 660], ...
    'InvertHardcopy', 'off', 'PaperPositionMode', 'auto');

% ==== (a) concept panel ===================================================
ax = axes('Position', [0.005 0.02 0.585 0.96]);
hold(ax, 'on'); axis(ax, 'off');
xlim(ax, [0 10.6]); ylim(ax, [0 10]);

text(0.15, 9.55, '(a) Five datasets at one grid cell', 'FontSize', 15, ...
    'FontWeight', 'bold', 'Color', cTxt, 'Interpreter', 'none');

tileX = 2.95 + (0:4) * 0.62;   tileW = 0.54;  tileH = 0.95;
lineX = [6.45 9.85];            % maps DCI = -1 .. +1
toX = @(v) lineX(1) + (v + 1) / 2 * diff(lineX);

% column headers
for j = 1:5
    text(tileX(j) + tileW/2, 8.75, sprintf('D%d', j), 'FontSize', 11, ...
        'HorizontalAlignment', 'center', 'Color', cTxt);
end
text(mean(lineX), 8.75, 'DCI on the -1 to +1 scale', 'FontSize', 11, ...
    'HorizontalAlignment', 'center', 'Color', cTxt);

rowY = 7.55 - (0:nCase-1) * 1.75;
for k = 1:nCase
    s = cases{k, 2};
    y = rowY(k);
    text(0.15, y, cases{k, 1}, 'FontSize', 12, 'Color', cTxt, ...
        'VerticalAlignment', 'middle', 'Interpreter', 'none');
    for j = 1:5
        switch s(j)
            case 1,  c = cPos; lab = '+';    tc = 'w'; fs = 16;
            case -1, c = cNeg; lab = '-';    tc = 'w'; fs = 16;
            otherwise, c = cNS; lab = 'n.s.'; tc = [0.35 0.35 0.35]; fs = 9;
        end
        rectangle(ax, 'Position', [tileX(j), y - tileH/2, tileW, tileH], ...
            'Curvature', 0.25, 'FaceColor', c, 'EdgeColor', 'none');
        text(tileX(j) + tileW/2, y, lab, 'FontSize', fs, 'FontWeight', 'bold', ...
            'Color', tc, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle');
    end

    [D, Dm, dD] = dci(double(s), double(s == 0), 'Alpha', 0.5);  % p = 0 if significant
    % band of possible values (+/- maxDCI)
    if Dm > 0
        rectangle(ax, 'Position', [toX(-Dm), y - 0.22, toX(Dm) - toX(-Dm), 0.44], ...
            'FaceColor', cBand, 'EdgeColor', 'none');
    end
    plot(ax, lineX, [y y], '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 1);
    for v = [-1 0 1]
        plot(ax, [toX(v) toX(v)], y + [-0.12 0.12], '-', 'Color', [0.45 0.45 0.45]);
    end
    % deltaDCI: part of maxDCI lost to sign conflict
    if dD > 0
        sg = sign(D); if sg == 0, sg = 1; end
        plot(ax, [toX(D) toX(sg * Dm)], [y y], '-', 'Color', cGap, 'LineWidth', 6);
    end
    plot(ax, toX(D), y, 'd', 'MarkerSize', 11, 'MarkerFaceColor', 'k', ...
        'MarkerEdgeColor', 'k');
    text(mean(lineX), y - 0.62, sprintf('DCI %.1f   maxDCI %.1f   deltaDCI %.1f', D, Dm, dD), ...
        'FontSize', 10.5, 'HorizontalAlignment', 'center', 'Color', cTxt);
end
% tick labels above the first row
tl = {'-1', '0', '+1'};
for v = [-1 0 1]
    text(toX(v), rowY(1) + 0.42, tl{v + 2}, 'FontSize', 9, ...
        'HorizontalAlignment', 'center', 'Color', [0.4 0.4 0.4]);
end

% legend
ly = 0.95;
items = {cPos, 'significant +';  cNeg, 'significant -';  cNS, 'not significant'};
lx = 0.15;
for k = 1:3
    rectangle(ax, 'Position', [lx, ly - 0.2, 0.32, 0.4], 'Curvature', 0.25, ...
        'FaceColor', items{k, 1}, 'EdgeColor', 'none');
    text(lx + 0.42, ly, items{k, 2}, 'FontSize', 10, 'Color', cTxt);
    lx = lx + 2.05;
end
rectangle(ax, 'Position', [lx, ly - 0.15, 0.45, 0.3], 'FaceColor', cBand, 'EdgeColor', 'none');
text(lx + 0.55, ly, '+/- maxDCI', 'FontSize', 10, 'Color', cTxt);
lx = lx + 1.75;
plot(ax, [lx lx + 0.45], [ly ly], '-', 'Color', cGap, 'LineWidth', 6);
text(lx + 0.55, ly, 'deltaDCI', 'FontSize', 10, 'Color', cTxt);
lx = lx + 1.35;
plot(ax, lx + 0.15, ly, 'd', 'MarkerSize', 9, 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'k');
text(lx + 0.35, ly, 'DCI', 'FontSize', 10, 'Color', cTxt);

text(0.15, 0.25, ['DCI = (1/ND) sum h_i sign(R_i),   maxDCI = NS/ND,   ', ...
    'deltaDCI = maxDCI - |DCI|   (h_i = 1 if p_i < 0.05)'], ...
    'FontSize', 10.5, 'Color', [0.3 0.3 0.3], 'Interpreter', 'none');

% ==== (b, c) synthetic maps ===============================================
[lon, lat, D, dD, box] = synthetic_maps();
pos = {[0.615 0.545 0.33 0.375], [0.615 0.075 0.33 0.375]};
maps = {D, '(b) DCI, five synthetic products', [-1 1], dci_cmap(20, 'div');
        dD, '(c) deltaDCI: one product reverses sign in the box', [0 1], dci_cmap(20, 'seq')};
for k = 1:2
    a = axes('Position', pos{k});
    m = maps{k, 1};
    imagesc(a, lon, lat, m, 'AlphaData', double(~isnan(m)));
    set(a, 'YDir', 'normal', 'Color', [0.82 0.82 0.82], 'FontSize', 9, ...
        'XTick', -180:90:180, 'YTick', -60:60:60, 'TickLength', [0 0]);
    colormap(a, maps{k, 4}); caxis(a, maps{k, 3});
    cb = colorbar(a); set(cb, 'FontSize', 9);
    hold(a, 'on');
    plot(a, box([1 2 2 1 1]), box([3 3 4 4 3]), 'k--', 'LineWidth', 1.2);
    title(a, maps{k, 2}, 'FontSize', 12, 'FontWeight', 'bold', 'Interpreter', 'none');
    axis(a, [-180 180 -90 90]);
end

out = fullfile(here, 'dci_overview.png');
print(fig, out, '-dpng', '-r130');
fprintf('Saved %s\n', out);

% -------------------------------------------------------------------------
function [lon, lat, D, dD, box] = synthetic_maps()
% Same synthetic set-up as examples/example_synthetic_map.m.
if exist('rng', 'file') || exist('rng', 'builtin')
    rng(1);
else
    randn('state', 1); %#ok<RAND>
end
res = 2;
lat = (90 - res/2):-res:(-90 + res/2);
lon = (-180 + res/2):res:(180 - res/2);
[LON, LAT] = meshgrid(lon, lat);
[nr, nc] = size(LAT);
nt = 120; nd = 5;
rho = 0.55 * cosd(2 * LAT) .* (abs(LAT) < 45) + 0.15 * cosd(3 * LON) .* cosd(LAT);
rho = max(min(rho, 0.9), -0.9);
T = randn(nr, nc, nt);
R = NaN(nr, nc, nd); p = NaN(nr, nc, nd);
inBox = LAT > -10 & LAT < 30 & LON > 60 & LON < 150;
for k = 1:nd
    rk = rho + 0.05 * (k - 3);
    if k == 4, rk(inBox) = -rk(inBox); end
    rk = max(min(rk, 0.95), -0.95);
    W = rk .* T + sqrt(1 - rk.^2) .* randn(nr, nc, nt);
    if k == 5, W(repmat(abs(LAT) > 60, [1, 1, nt])) = NaN; end
    [R(:, :, k), p(:, :, k)] = dci_corr(W, T);
end
[D, ~, dD] = dci(R, p);
box = [60 150 -10 30];
end
