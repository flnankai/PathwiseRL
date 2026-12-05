# PathwiseRL

Estimate time-varying factor loadings from high-frequency returns using the one-step realized LASSO (RL) or adaptive realized LASSO (ARL) of Yuwei Zhang, Huifang Ma and Long Feng, *One-Step Pathwise Realized LASSO: High-Dimensional Beta Estimation with High-Frequency Data* (2026).

The package provides a matrix interface for new data, the reference tables and figures, and R functions for recomputing the simulation and empirical studies. All calculations run in R and compiled R package code.

## Installation

```r
install.packages("remotes")
remotes::install_github("flnankai/PathwiseRL")
library(PathwiseRL)
```

Source installation requires the standard R C++ toolchain, including Rtools on Windows. With the dependencies listed in `DESCRIPTION` installed, you can also install an unpacked source checkout by running `R CMD INSTALL .` in the package directory. Python is only used as a reference when comparing implementations.

## Estimate a loading path

Supply synchronized, equally spaced **increments**. Rows of `x` are times, columns are factors, and `y` is the asset return over the same intervals. Each consecutive block must have more observations than factors and full column rank. With automatic tuning, the within-block validation folds must also satisfy these conditions.

```r
library(PathwiseRL)
t <- 0:95
x <- cbind(market = t %% 7 - 3,
           size = (5 * t + 1) %% 11 - 5,
           value = (t^2 + 2) %% 13 - 6)
y <- 0.4 * x[, "market"] + (t %/% 24 - 1) * x[, "size"] / 7 +
     0.2 * ((3 * t) %% 10 - 4)

rl <- pathwise_rl(x, y, block_size = 24)
rl$path                          # one row per block, original coefficient units
rl$integrated                    # integral over the observation horizon
rl$lambda                        # penalty selected by coefficient cross-validation

arl <- pathwise_rl(x, y, block_size = 24, method = "ARL", critical = 2.5)
arl$global_support
arl$supplemented                 # factors restored by local evidence
integrated_contrast(arl, c(market = 1, size = 0, value = 0))
```

Here `2.5` illustrates the interface. For an application, calibrate the simultaneous critical value to its design. `calibrate_arl_critical()` converts independent null maxima into a critical value using the paper's order-statistic rule. `arl_theory_radius()` implements the Appendix B bound when model envelopes are available. `dt` sets the time unit for integration and defaults to a unit sample horizon. The confidence interval concerns a prespecified contrast under the paper's fixed-dimensional inference conditions.

## Find a manuscript result

```r
paper_results()                 # manuscript numbers, labels and filenames
paper_results("Table 1")        # full-precision data frame
paper_results("Table J.2")      # empirical penalty-starting rules
paper_results("Figure H.2")     # local path to the submitted figure PDF
```

| Manuscript items | Contents | R function and study |
| --- | --- | --- |
| Tables 1 and 2 | Full-period and transient signals at 100 and 150 factors | `reproduce_simulation()`, `strong` and `pulse` |
| Table H.1, Figures H.1 and H.2 | Fixed-dimensional integrated-loading inference | `reproduce_simulation()`, `inference` |
| Table H.2 | False inclusion and family-wise error with a null target | `reproduce_simulation()`, `null` |
| Table 3, Figure 1, Table I.1 and Figures I.1–I.2 | Monthly tracking, model size and estimated loadings | `reproduce_empirical()`, `monthly` |
| Tables 4 and 5, Figure 2 | Local exposure retention, omission risk and the NVDA Banking example | `reproduce_empirical()`, `local` |
| Tables J.1 and J.2 | Frozen comparator parameters and monthly starting rules | `paper_results()` |

For example, Table 1 reports an ARL exact-selection rate of 91.9% for 100 factors. The returned `exact_mean` is 0.919. Monthly `centered_r2` is already in percentage points. See `?paper_results` for the simulation loss and SE scales.

## Recompute the experiments

The following commands launch the full studies. Installation and ordinary package checks use only deterministic examples and tests.

```r
reproduce_simulation(output_dir = "results-mc")

install.packages("nanoparquet")
prepare_empirical_data(data_dir = "minute-data")
prepare_empirical_data(data_dir = "minute-data", action = "check")
reproduce_empirical(output_dir = "results-empirical", data_dir = "minute-data")
```

The simulation uses the archived design, seed assignments and frozen tuning settings. Per dimension it uses 1,000 samples for each signal setting and 200 for the null target. The inference study uses 2,000 samples with four factors. Set `workers` in either reproduction function to choose the number of R processes. Parallel simulation workers draw tasks from a common queue across dimensions, scenarios and replications. The parent process collects results in memory and writes the summary tables and figures.

The empirical application uses five stocks, a 158-factor library and six fixed controls included in each factor budget. Preparation downloads the pinned stock archive and 63 monthly factor panels, verifies source checksums and builds the local inputs. Raw returns stay in the data directory you choose. Sources are [EQUIML](https://www.kaggle.com/datasets/manognap2505/equiml/versions/5) and [Saketh Aleti's High-Frequency Factor Zoo](https://www.sakethaleti.com/data).

The monthly and local studies refit the estimators using the manuscript's frozen rules. KY and TED use the archived winning cross-validation settings for each stock-month and budget. Coefficients and predictions are recomputed from returns. The local comparison uses the manuscript's fixed list of confirmed exposures. See `?reproduce_empirical` for calibration options and use `citation("PathwiseRL")` for the manuscript citation.

## Comparison with the Python replication code

On a fixed matrix of 125 observations and four factors, the R and archived Python one-step fits selected the same factors for both RL and ARL. The largest absolute difference across block coefficients was below `4e-16`. The KY and TED comparators selected the same factors on a 256-observation sample, with maximum path differences below `4e-15`. A four-factor generator check over 1,800 Euler steps gave a maximum absolute difference below `1e-15` across the 360 observed factor and response increments.

On a 585-observation empirical test case with nine regressors, including the six fixed controls, the monthly OLS pilots, interval statistics and 999-draw bootstrap critical value agreed within `4e-15` in absolute value. The four monthly coefficient aggregation rules agreed within `7e-15`.

The compiled random generator also matched NumPy 2.3.5 bit for bit on 148,363 values, covering the empirical Gaussian multipliers and all seven spawned simulation streams. These comparisons use fixed inputs and seeds. The tables available via `paper_results()` are the authors' archived results.
