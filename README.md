# DCI: Data Concurrence Index

[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=steelpl/DCI&file=examples/example_synthetic_map.m)

MATLAB functions for the Data Concurrence Index (DCI), which measures how
consistently several datasets show a statistically significant result of the
same sign at each grid cell. The index was introduced by Anabalon and Sharma
(2017) for evapotranspiration trends, extended with the NS/ND bound in Kim et
al. (2021), and applied to total precipitable water in Kim et al. (2022). This
repository is a cleaned version of the 2021 study code for Kim et al. (2022)
(`legacy/c3plot_Ovr_R_WT_DCI.m`), in which the correlation between total
precipitable water (W) and 2 m dew point was estimated separately from five
products (MERRA2, ERA5, JRA55, NCEP, AIRS) and combined into one map. The
functions accept any per-dataset statistic with a p-value (trend slope,
correlation, difference in means) on any grid.

![DCI overview](docs/dci_overview.png)

*(a) Each dataset gives a significant positive (+), significant negative (-)
or non-significant result at a grid cell. maxDCI is the share of significant
datasets, DCI is their net sign, and deltaDCI is the part of maxDCI lost to
sign conflict. (b, c) DCI and deltaDCI for five synthetic products, one of
which reverses sign inside the dashed box. Drawn by `docs/make_readme_figure.m`.*

## Source publications

Please cite the method papers when using DCI, and Kim et al. (2022) when
referring to the precipitable water application.

1. Anabalon, A., & Sharma, A. (2017). On the divergence of potential and actual
   evapotranspiration trends: An assessment across alternate global datasets.
   *Earth's Future*, 5, 905-917. https://doi.org/10.1002/2016EF000499
   (introduces DCI for trends across alternate evapotranspiration datasets)
2. Kim, S., Anabalon, A., & Sharma, A. (2021). An assessment of concurrency in
   evapotranspiration trends across multiple global datasets. *Journal of
   Hydrometeorology*, 22(1), 231-244. https://doi.org/10.1175/JHM-D-20-0059.1
   (DCI with NS/ND as its upper bound and NS/ND - |DCI| as the conflict
   measure; trends from the two-sided Seasonal Kendall test with Theil-Sen
   slopes, alpha = 0.05)
3. Kim, S., Sharma, A., Wasko, C., & Nathan, R. (2022). Linking total
   precipitable water to precipitation extremes globally. *Earth's Future*,
   10(2), e2021EF002473. https://doi.org/10.1029/2021EF002473
   (DCI of monthly W trends from AIRS, MERRA2, ERA5, JRA55 and NCEP; study
   code in `legacy/`)

In the papers above DCI is applied to trend significance. The study code of Kim et
al. (2022) also applied it to the W-dew point correlation. The names maxDCI and deltaDCI
follow the variable names in that code; Kim et al. (2021) write them as NS/ND
and NS/ND - |DCI|.

## Definition

Following Anabalon and Sharma (2017) and Kim et al. (2021), for ND datasets at
one grid cell, each with statistic R_i (e.g. a trend slope ST_i) and p-value
p_i:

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

In the 2021 study code these were labelled Fig. 1a (maxDCI), 1b (DCI) and
1c (deltaDCI).

## Quick start

### In the browser (MATLAB Online)

1. Click **Open in MATLAB Online** above.
2. Sign in with a MathWorks account (a free account is enough) and accept
   cloning the repository.
3. `examples/example_synthetic_map.m` opens in the editor. Click **Run**. The
   figure appears and is saved to `examples/output/example_synthetic_map.png`.
4. Optionally run `examples/example_basic.m` (hand-checkable table) or
   `run('tests/run_tests.m')`.

No toolbox is needed. The free MATLAB Online basic version allows 20 hours a
month, 15 minutes of continuous computation and 15 minutes idle time, which is
far more than the examples need (about 20 s for the map example).

### On a local MATLAB

```matlab
% clone or download the repository, then from its root folder
run('examples/example_synthetic_map.m')
run('examples/example_basic.m')
run('tests/run_tests.m')
```

### Using the functions

```matlab
addpath('path/to/DCI')

% R and p: nr x nc x ND stacks (datasets along the last dimension)
[DCI, maxDCI, deltaDCI, info] = dci(R, p);

% From time series: W and T are nr x nc x nt stacks for one product
[R(:,:,k), p(:,:,k)] = dci_corr(W, T);            % pairwise Pearson
[R(:,:,k), p(:,:,k)] = dci_corr(W, (1:nt)');      % OLS trend significance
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
| `docs/make_readme_figure.m` | Draws the overview figure at the top of this README. |

## Example output

`examples/example_synthetic_map.m`: five synthetic products, one with the
opposite sign in the box 10S to 30N, 60E to 150E and one without data poleward
of 60 degrees (grey). Rendered in MATLAB R2025b.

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

`dci(R, p)` reproduces the 2021 DCI block to round-off: on a random
180 x 360 x 5 stack with NaN R, NaN p and exact zeros, maxDCI is identical and
DCI and deltaDCI differ by at most 1.1e-16 (3/5 against (1/5)*3). Points found
in the 2021 scripts:

1. `c3plot_Ovr_R_WT_DCI.m` loads `R_WT_<product>.mat`, while
   `b5cal_Ovr_R_WT.m` saves `R_WD_<product>.mat`. Missing files were skipped
   silently by `try/catch`; the empty layer stays NaN, so with the strict rule
   the whole map becomes NaN. `dci_load_stack` stops with an error instead.
2. `b4cal_Ovr_R_WP.m` and `b5cal_Ovr_R_WT.m` are saved with the loops fixed to
   one cell and one product (`r = 60`, `c = 90`, `i = 5` and `r = 101`,
   `c = 322`). `dci_corr` replaces the loops for the full grid.
3. `alpha = 0.05` was fixed; it is now an option.

## Points to consider before interpretation

- The published DCI maps use non-parametric trend tests (Seasonal Kendall with
  Theil-Sen slopes in Kim et al., 2021). `dci_corr(W, time)` gives the
  parametric OLS trend test instead. To reproduce the papers, compute the
  slope sign and p-value with a Mann-Kendall or Seasonal Kendall routine (e.g.
  `sktt.m` in the 2021 project folder) and pass them to `dci`.
- p-values from `corr` assume independent samples. Three-hourly or daily W and
  dew point are strongly autocorrelated, so p is too small and maxDCI is
  inflated. Consider an effective sample size or prewhitening before counting
  significance.
- With about 65,000 cells and alpha = 0.05, about 5 percent of cells per
  dataset are significant by chance. A field-significance or FDR control
  (e.g. Benjamini-Hochberg on each dataset) would make maxDCI more defensible.
- Reanalyses share assimilated observations, and AIRS radiances are assimilated
  in several of them (e.g. ERA5, MERRA-2), so the datasets are not
  independent. Agreement measures consistency among products, not independent
  confirmation.

## Requirements and testing

MATLAB R2016b or later (implicit expansion) or GNU Octave. No toolbox is
required: `matlab.codetools.requiredFilesAndProducts` lists MATLAB only for
`dci.m`, `dci_corr.m`, `dci_load_stack.m`, `dci_cmap.m`, the three examples and
`tests/run_tests.m`. Only the reference script
`legacy/c3plot_Ovr_R_WT_DCI.m` needs the Mapping Toolbox (and `cbrewer` and
`pdfprint`, not included); it is kept for comparison and is not on any run path.

```matlab
run('tests/run_tests.m')
```

Checks in MATLAB R2025b Update 5 (Windows, December 2026) and GNU Octave 8.4:

| Check | Result |
|-------|--------|
| `tests/run_tests.m` | 30 of 30 pass in both (0.8 s in MATLAB) |
| `dci` vs 2021 block, 180 x 360 x 5 random stack | maxDCI identical; DCI, deltaDCI max abs diff 1.1e-16 |
| `dci_corr` Pearson vs `corr` (Statistics Toolbox), n = 60 and 8, with NaN | r 2.8e-16, p 3.9e-14 |
| `dci_corr` Spearman vs `corr`, data with ties | r 2.2e-16, p 3.6e-15 (n = 60), 0.025 (n = 8) |
| `dci_corr` Spearman vs `corr`, no ties | r 1.1e-16, p 0.0009 (n = 60), 0.024 (n = 8) |
| Pearson and Spearman r and p vs SciPy 1.18 | r to 1e-12, p to 1e-8 (relative) |
| `example_basic.m` / `example_synthetic_map.m` run time | 0.2 s / 18 s (MATLAB -batch, desktop PC) |

Pearson results equal MATLAB `corr`. Spearman correlations are identical, but
the p-values use the t approximation throughout, while MATLAB `corr` uses other
p-value methods for small samples and for data without ties. Near alpha = 0.05
this can change the significance of a few cells; use Pearson, or pass p-values
from `corr` to `dci`, if exact agreement with MATLAB is needed.

## License

MIT License. See [LICENSE](LICENSE).
