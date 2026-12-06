# DCI: sign agreement of significant results across datasets

MATLAB functions for the DCI used in the 2021 TPW_3hourly analysis
(`legacy/c3plot_Ovr_R_WT_DCI.m`), where the correlation between total
precipitable water (W) and 2 m dew point was estimated separately from five
products (MERRA2, ERA5, JRA55, NCEP, AIRS) and combined into one agreement map.
The code works for any per-dataset statistic with a p-value (correlation,
trend slope, difference in means) on any grid.

The acronym is not expanded in the source script. Confirm its full name and
the reference to cite before using it in a manuscript.

## Definition

For ND datasets at one grid cell, each with statistic R_i and p-value p_i:

```
h_i      = 1 if p_i < alpha, else 0           (alpha = 0.05 by default)
NS       = sum_i h_i
DCI      = (1/ND) * sum_i h_i * sign(R_i)     range [-1, 1]
maxDCI   = NS / ND                            range [ 0, 1]
deltaDCI = maxDCI - |DCI| = 2 * min(NPos, NNeg) / ND
```

| Measure  | Meaning | Example (ND = 5) |
|----------|---------|------------------|
| DCI      | Net sign of the significant results. +1 or -1 only if every dataset is significant with the same sign. | 3 positive and 1 negative significant: DCI = 0.4 |
| maxDCI   | Fraction of datasets with a significant result; the largest abs(DCI) possible with these results. | 4 significant: maxDCI = 0.8 |
| deltaDCI | Part of maxDCI lost to sign conflict among significant results. 0 means no conflict. | 3 positive, 1 negative: deltaDCI = 0.4 |

In the 2021 script these were Fig. 1a (maxDCI), 1b (DCI) and 1c (deltaDCI).

## Quick start

```matlab
addpath('path/to/DCI')

% R and p: nr x nc x ND stacks (datasets along the last dimension)
[DCI, maxDCI, deltaDCI, info] = dci(R, p);

% From time series: W and T are nr x nc x nt stacks for one product
[R(:,:,k), p(:,:,k)] = dci_corr(W, T);            % pairwise Pearson
[R(:,:,k), p(:,:,k)] = dci_corr(W, (1:nt)');      % trend significance
[R(:,:,k), p(:,:,k)] = dci_corr(W, P, 'Mask', P > 1 & T > 273.15);

% From saved Rall/pall files (as written by b5cal_Ovr_R_WT.m)
files = strcat('R_WD_', {'MERRA2','ERA5','JRA55','NCEP','AIRS'}, '.mat');
[R, p] = dci_load_stack(files);
```

## Files

| File | Purpose |
|------|---------|
| `dci.m` | DCI, maxDCI, deltaDCI and counts (NS, NPos, NNeg, NValid). Options: `Alpha`, `Dim`, `MissingMode`, `MinDatasets`. |
| `dci_corr.m` | Vectorised Pearson or Spearman correlation and two-sided p-value along time, pairwise complete, optional sample mask. No Statistics Toolbox needed. |
| `dci_load_stack.m` | Loads `Rall`/`pall` from one .mat file per dataset and stacks them. Reports missing files. |
| `dci_cmap.m` | Diverging (DCI, R) and sequential (maxDCI, deltaDCI) colour maps. |
| `examples/example_basic.m` | Six hand-checkable cells with five datasets. |
| `examples/example_synthetic_map.m` | Full workflow on a synthetic 2 degree global grid with a sign-conflict region and a missing-data region. |
| `examples/example_from_files.m` | The 2021 workflow (TPW vs dew point) with the new functions. Set `dataDir`. |
| `legacy/` | Original 2021 script and its DCI block as a function, used only for the equivalence test. |
| `tests/run_tests.m` | 30 checks. |

## Example output

`examples/example_synthetic_map.m`: five synthetic products, one with the
opposite sign in the box 10S to 30N, 60E to 150E and one without data poleward
of 60 degrees (black in the Octave rendering, grey in MATLAB).

![Synthetic example](docs/example_synthetic_map.png)

The sign-conflict box keeps a high maxDCI but shows DCI = 0.6 and
deltaDCI = 0.4. With `MissingMode = 'strict'` the polar cells are NaN; with
`'available'` and `MinDatasets = 4` they are computed from four products.

## Missing data

- `'strict'` (default): ND is the number of datasets and any cell with a NaN R
  in one dataset is NaN. This is the 2021 rule.
- `'available'`: ND is the number of valid datasets in each cell; cells with
  fewer than `MinDatasets` (default 2) valid datasets are NaN. DCI values are
  then not on the same scale everywhere (a value of 1 from 3 datasets is weaker
  evidence than 1 from 5), so report the `info.NValid` map with it.
- A valid R with a NaN p-value counts as not significant (as in 2021).

## Differences from the 2021 script

`dci(R, p)` reproduces the 2021 DCI block exactly (tested on random stacks with
NaN R, NaN p and exact zeros). Points found in the 2021 scripts:

1. `c3plot_Ovr_R_WT_DCI.m` loads `R_WT_<product>.mat`, while
   `b5cal_Ovr_R_WT.m` saves `R_WD_<product>.mat`. Missing files were skipped
   silently by `try/catch`; the empty layer stays NaN, so with the strict rule
   the whole map becomes NaN. `dci_load_stack` stops with an error instead.
2. `b4cal_Ovr_R_WP.m` and `b5cal_Ovr_R_WT.m` are saved with the loops fixed to
   one cell and one product (`r = 60`, `c = 90`, `i = 5` and `r = 101`,
   `c = 322`). `dci_corr` replaces the loops for the full grid.
3. `alpha = 0.05` was fixed; it is now an option.

## Points to consider before interpretation

- p-values from `corr` assume independent samples. Three-hourly or daily W and
  dew point are strongly autocorrelated, so p is too small and maxDCI is
  inflated. Consider an effective sample size or prewhitening before counting
  significance.
- With about 65,000 cells and alpha = 0.05, about 5 percent of cells per
  dataset are significant by chance. A field-significance or FDR control
  (e.g. Benjamini-Hochberg on each dataset) would make maxDCI more defensible.
- Reanalyses share assimilated observations, and AIRS radiances are assimilated
  in several of them (e.g. ERA5, MERRA-2),
  so the datasets are not independent. Agreement measures consistency
  among products, not independent confirmation.

## Requirements and testing

MATLAB R2016b or later (implicit expansion) or GNU Octave. No toolboxes.

```matlab
run('tests/run_tests.m')
```

Tested in GNU Octave 8.4: 30 checks pass, including equality with the 2021
block and Pearson/Spearman r and p against SciPy 1.18. Not yet run in MATLAB.
