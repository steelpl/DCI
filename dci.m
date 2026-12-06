function [DCI, maxDCI, deltaDCI, info] = dci(R, p, varargin)
%DCI  Data Concurrence Index across several datasets.
%
%   [DCI, maxDCI, deltaDCI] = dci(R, p) combines a statistic R (for
%   example a correlation or a trend) and its p-value p, estimated
%   independently from ND datasets, into three agreement measures. The
%   datasets run along the last dimension of R (for a map stack this is
%   nr x nc x ND).
%
%       h_i      = 1 if p_i < Alpha, otherwise 0
%       DCI      = (1/ND) * sum_i h_i * sign(R_i)          in [-1, 1]
%       maxDCI   = NS / ND,  NS = sum_i h_i                 in [ 0, 1]
%       deltaDCI = maxDCI - |DCI| = 2 * min(NPos, NNeg) / ND
%
%   DCI is +1 (or -1) only when every dataset gives a significant
%   positive (or negative) result. maxDCI is the value DCI would take if
%   all significant results had the same sign, i.e. the fraction of
%   datasets with a significant result. deltaDCI is the part of maxDCI
%   lost because significant results disagree in sign (0 = no conflict).
%
%   [..., info] = dci(...) also returns a struct with NS, NPos, NNeg,
%   NValid, ND and the options used.
%
%   Name-value options
%     'Alpha'        Significance level (default 0.05). p < Alpha counts.
%     'Dim'          Dimension that holds the datasets (default: last
%                    dimension of R, i.e. ndims(R)).
%     'MissingMode'  'strict' (default) or 'available'.
%                    'strict'    ND is the number of datasets, and any
%                                position where one R is NaN gives NaN.
%                                This reproduces c3plot_Ovr_R_WT_DCI.m.
%                    'available' ND is the number of datasets with a
%                                valid R at that position.
%     'MinDatasets'  With 'available', positions with fewer valid datasets
%                    than this give NaN (default 2).
%
%   Notes
%   - A dataset is valid where R is not NaN. A valid R with a NaN p-value
%     is treated as not significant (as in the original script).
%   - p may also be a logical array of the same size as R; it is then
%     used directly as the significance flag h.
%
%   Example
%     R = [0.6 0.5 0.4 -0.3 0.2];  p = [0.001 0.01 0.03 0.04 0.4];
%     [D, Dmax, dD] = dci(R, p)     % D = 0.4, Dmax = 0.8, dD = 0.4
%
%   See also DCI_CORR, DCI_LOAD_STACK.

% References
%   Anabalon, A., & Sharma, A. (2017). Earth's Future, 5, 905-917.
%     https://doi.org/10.1002/2016EF000499
%   Kim, S., Anabalon, A., & Sharma, A. (2021). Journal of
%     Hydrometeorology, 22(1), 231-244. https://doi.org/10.1175/JHM-D-20-0059.1
%   Kim, S., Sharma, A., Wasko, C., & Nathan, R. (2022). Earth's Future,
%     10(2), e2021EF002473. https://doi.org/10.1029/2021EF002473
%   Study code: legacy/c3plot_Ovr_R_WT_DCI.m (TPW_3hourly, 2021).

opt = parse_options(R, varargin{:});
dim = opt.Dim;

if ~isequal(size(R), size(p))
    error('dci:size', 'R and p must have the same size.');
end
if ~isnumeric(R)
    error('dci:type', 'R must be numeric.');
end
R = double(R);

valid = ~isnan(R);
if islogical(p)
    h = p & valid;
else
    h = valid & (double(p) < opt.Alpha);   % NaN p -> not significant
end

NValid = sum(valid, dim);
NS     = sum(h, dim);
NPos   = sum(h & R > 0, dim);
NNeg   = sum(h & R < 0, dim);

switch opt.MissingMode
    case 'strict'
        ND   = size(R, dim) * ones(size(NValid));
        drop = NValid < size(R, dim);
    case 'available'
        ND   = NValid;
        drop = NValid < opt.MinDatasets | NValid == 0;
end

ND = double(ND);
DCI      = (NPos - NNeg) ./ ND;
maxDCI   = NS ./ ND;
deltaDCI = maxDCI - abs(DCI);

DCI(drop)      = NaN;
maxDCI(drop)   = NaN;
deltaDCI(drop) = NaN;

if nargout > 3
    info = struct('NS', NS, 'NPos', NPos, 'NNeg', NNeg, ...
        'NValid', NValid, 'ND', ND, 'Dropped', drop, ...
        'Alpha', opt.Alpha, 'Dim', dim, ...
        'MissingMode', opt.MissingMode, 'MinDatasets', opt.MinDatasets);
end
end

% -------------------------------------------------------------------------
function opt = parse_options(R, varargin)
opt.Alpha       = 0.05;
opt.Dim         = ndims(R);
opt.MissingMode = 'strict';
opt.MinDatasets = 2;

if mod(numel(varargin), 2) ~= 0
    error('dci:options', 'Options must be name-value pairs.');
end
for k = 1:2:numel(varargin)
    name = varargin{k};
    val  = varargin{k+1};
    switch lower(name)
        case 'alpha'
            if ~isscalar(val) || val <= 0 || val >= 1
                error('dci:alpha', 'Alpha must be a scalar in (0, 1).');
            end
            opt.Alpha = val;
        case 'dim'
            if ~isscalar(val) || val < 1 || val ~= round(val)
                error('dci:dim', 'Dim must be a positive integer.');
            end
            opt.Dim = val;
        case 'missingmode'
            val = lower(val);
            if ~any(strcmp(val, {'strict', 'available'}))
                error('dci:mode', 'MissingMode must be ''strict'' or ''available''.');
            end
            opt.MissingMode = val;
        case 'mindatasets'
            if ~isscalar(val) || val < 1
                error('dci:min', 'MinDatasets must be a positive integer.');
            end
            opt.MinDatasets = val;
        otherwise
            error('dci:options', 'Unknown option ''%s''.', name);
    end
end
end
