function [R, p, loaded] = dci_load_stack(files, varargin)
%DCI_LOAD_STACK  Stack per-dataset R and p maps saved in .mat files.
%
%   [R, p, loaded] = dci_load_stack(files) loads Rall and pall from each
%   file in the cell array files and stacks them along dimension 3, ready
%   for dci(R, p). loaded is a logical vector marking the files found.
%
%   Name-value options
%     'RVar'       Variable name of the statistic (default 'Rall').
%     'PVar'       Variable name of the p-value (default 'pall').
%     'OnMissing'  'error' (default) or 'nan'. With 'nan' a missing file
%                  gives an all-NaN layer and a warning. With
%                  dci(..., 'MissingMode', 'strict') every position then
%                  becomes NaN; use 'available' to drop that dataset.
%
%   The original script (legacy/c3plot_Ovr_R_WT_DCI.m) skipped missing
%   files silently inside try/catch. This function reports them instead.
%
%   Example
%     names = {'MERRA2', 'ERA5', 'JRA55', 'NCEP', 'AIRS'};
%     files = strcat('R_WD_', names, '.mat');
%     [R, p] = dci_load_stack(files);
%     [D, Dmax, dD] = dci(R, p);
%
%   See also DCI.

opt.RVar = 'Rall';
opt.PVar = 'pall';
opt.OnMissing = 'error';
for k = 1:2:numel(varargin)
    switch lower(varargin{k})
        case 'rvar',      opt.RVar = varargin{k+1};
        case 'pvar',      opt.PVar = varargin{k+1};
        case 'onmissing', opt.OnMissing = lower(varargin{k+1});
        otherwise
            error('dci_load_stack:options', 'Unknown option ''%s''.', varargin{k});
    end
end
if ischar(files), files = {files}; end

nd = numel(files);
loaded = false(1, nd);
Rc = cell(1, nd);
pc = cell(1, nd);
for i = 1:nd
    if exist(files{i}, 'file') ~= 2
        if strcmp(opt.OnMissing, 'nan')
            warning('dci_load_stack:missing', 'File not found: %s', files{i});
            continue
        end
        error('dci_load_stack:missing', 'File not found: %s', files{i});
    end
    S = load(files{i}, opt.RVar, opt.PVar);
    if ~isfield(S, opt.RVar) || ~isfield(S, opt.PVar)
        error('dci_load_stack:vars', '%s does not contain %s and %s.', ...
            files{i}, opt.RVar, opt.PVar);
    end
    Rc{i} = double(S.(opt.RVar));
    pc{i} = double(S.(opt.PVar));
    loaded(i) = true;
end

if ~any(loaded)
    error('dci_load_stack:none', 'None of the files were found.');
end
sz = size(Rc{find(loaded, 1)});
R = NaN([sz, nd]);
p = NaN([sz, nd]);
for i = find(loaded)
    if ~isequal(size(Rc{i}), sz) || ~isequal(size(pc{i}), sz)
        error('dci_load_stack:size', 'Grid size differs in %s.', files{i});
    end
    R(:, :, i) = Rc{i};
    p(:, :, i) = pc{i};
end
end
