# How Much Does a Fed Rate Hike Move Bond Yields?

This repository estimates how a monetary policy shock affects bond yields, stocks and the economy. It fits a six-variable Bayesian structural VAR to monthly U.S. data for 1984–2007 and samples the posterior with a Gibbs sampler. A shock that raises the federal funds rate by 25 basis points raises the 10-year Treasury yield by **7.6 basis points in the same month** (90% credible interval 4.7 to 10.4). The largest split R-hat across 461 monitored quantities is 1.001.

[Read Blog 11](https://xia071212.github.io/myrepo/blog/posts/post11/index.html) · [Input data](data/monthly.csv) · [Main analysis](code/run.R)

## Data

Six monthly series from [FRED](https://fred.stlouisfed.org/), accessed December 12, 2026 and frozen in `data/monthly.csv` (289 months, December 1983–December 2007).

| Series | Variable in the model |
|---|---|
| [INDPRO](https://fred.stlouisfed.org/series/INDPRO) | Industrial production growth, 100 × log change |
| [CPIAUCSL](https://fred.stlouisfed.org/series/CPIAUCSL) | Monthly CPI inflation, 100 × log change |
| [UNRATE](https://fred.stlouisfed.org/series/UNRATE) | Unemployment rate, percent |
| [FEDFUNDS](https://fred.stlouisfed.org/series/FEDFUNDS) | Effective federal funds rate, monthly average, percent |
| [GS10](https://fred.stlouisfed.org/series/GS10) | 10-year Treasury yield, monthly average, percent |
| [NASDAQCOM](https://fred.stlouisfed.org/series/NASDAQCOM) | Nasdaq Composite monthly price return, 100 × log change (end-of-month close) |

## Method

- **VAR:** each series is forecast from six lags of all six series.
- **Identification:** a Cholesky ordering in the table's order. The economy responds to policy only after a month; markets respond within the month. The policy shock is scaled to a 25-basis-point funds-rate impact.
- **Prior:** Minnesota-style shrinkage on the lag coefficients (rates centered on persistence, distant lags shrunk more) and an inverse-Wishart prior on the error covariance.
- **MCMC:** four Gibbs chains (seeds 4121–4124), each discarding 500 draws and keeping 2,000; convergence is checked with split R-hat.
- **Robustness:** an alternative ordering that places the yield before the funds rate.

## Code

| File | Purpose |
|---|---|
| [code/run.R](code/run.R) | Transforms the data, runs the sampler, and saves the responses, diagnostics and robustness check |
| [code/plot.R](code/plot.R) | Draws the impulse-response figure; called by `run.R` |

## Results

| File | Contents |
|---|---|
| [results/responses.csv](results/responses.csv) | Posterior median and 90% interval for each variable, months 0–36, in percentage points |
| [results/responses.png](results/responses.png) | The article's impulse-response figure |
| [results/diagnostics.csv](results/diagnostics.csv) | Split R-hat for coefficients, covariances and responses |
| [results/checks.csv](results/checks.csv) | Nasdaq impact under both orderings; production level response at month 24 |
| [results/model_data.csv](results/model_data.csv) | The 288 transformed observations used in the VAR |

## Reproduction

From the repository root, run `Rscript code/run.R`. It uses base R only (tested with R 4.6.1), runs offline and overwrites `results/`.
