# How Much Does a Fed Rate Hike Move Bond Yields?

When the Fed tightens more than its usual response to the economy predicts, how much do long-term Treasury yields rise, and how do markets and the economy respond over the next three years? This repository estimates a six-variable Bayesian structural VAR on monthly U.S. data for 1984–2007, identifies a monetary policy shock with a recursive timing assumption, and samples the posterior with a Gibbs sampler. A shock that raises the federal funds rate by 25 basis points raises the 10-year Treasury yield by **7.6 basis points in the same month** (90% credible interval 4.7 to 10.4). The Nasdaq response is imprecise, and inflation and unemployment move in directions that tighter policy should not produce. The largest split R-hat across 461 monitored quantities is 1.001. The shock is a deviation from the VAR's forecast of normal policy; traders, who see more information than the VAR, may have anticipated part of it.

The repository contains the frozen input data, the R code that builds every result, and the saved posterior summaries, diagnostics, robustness check and figure. Readers can reproduce every number and the figure in the article from one command, using base R and no internet connection.

[Read Blog 11](https://xia071212.github.io/myrepo/blog/posts/post11/index.html) · [Input data](data/monthly.csv) · [Main analysis](code/run.R)

## Data and sources

All six series come from [FRED](https://fred.stlouisfed.org/), Federal Reserve Bank of St. Louis, accessed December 12, 2026. The input file is a frozen extract, so later FRED revisions do not change the results. Monthly series are used as published; for the daily Nasdaq series, each month takes the last available close. December 1983 supplies only the starting levels for the growth rates.

| File | Rows | Contents and role |
|---|---:|---|
| [data/monthly.csv](data/monthly.csv) | 289 | Raw monthly levels, December 1983–December 2007. The only input to the analysis. |
| [results/model_data.csv](results/model_data.csv) | 288 | The six transformed series actually entered into the VAR, January 1984–December 2007, in the recursive order below. Written by the code. |

| Column in monthly.csv | FRED series and provider | Measure | Transformation in model_data.csv |
|---|---|---|---|
| `INDPRO` | [INDPRO](https://fred.stlouisfed.org/series/INDPRO), Federal Reserve Board | Industrial production index, seasonally adjusted | `Production`: monthly growth, $100\,\Delta\ln$, percent |
| `CPIAUCSL` | [CPIAUCSL](https://fred.stlouisfed.org/series/CPIAUCSL), BLS | CPI for all urban consumers, all items, seasonally adjusted | `Inflation`: monthly inflation, $100\,\Delta\ln$, percent (not annualized) |
| `UNRATE` | [UNRATE](https://fred.stlouisfed.org/series/UNRATE), BLS | Unemployment rate, seasonally adjusted | `Unemployment`: level, percent |
| `FEDFUNDS` | [FEDFUNDS](https://fred.stlouisfed.org/series/FEDFUNDS), Federal Reserve Board | Monthly average effective federal funds rate | `Funds`: level, percent |
| `GS10` | [GS10](https://fred.stlouisfed.org/series/GS10), Federal Reserve Board | Monthly average 10-year Treasury constant-maturity yield | `Treasury`: level, percent |
| `NASDAQCOM` | [NASDAQCOM](https://fred.stlouisfed.org/series/NASDAQCOM), Nasdaq, Inc. | Nasdaq Composite price index, end of month | `Nasdaq`: monthly price return, $100\,\Delta\ln$, percent, no dividends |

All responses are reported in percentage points of these units, so 0.076 for `Treasury` means 7.6 basis points.

## Definitions and analysis design

The steps follow the order of the article.

### 1. Reduced-form VAR: forecasting normal behavior

Let $y_t$ stack the six transformed series in the order Production, Inflation, Unemployment, Funds, Treasury, Nasdaq. Each series is forecast from six lags of all six:

$$
y_t = c + \sum_{l=1}^{6} A_l\, y_{t-l} + u_t,\qquad u_t \sim N(0,\Sigma).
$$

The first six months initialize the lags, leaving 282 regression months (July 1984–December 2007). Stacking the intercept and lag matrices gives the coefficient matrix $B$ with $k = 1 + 6\times 6 = 37$ rows and 6 columns, or 222 coefficients; $\Sigma$ adds 21 distinct covariance terms. The forecast errors $u_t$ are correlated, so they cannot by themselves separate policy shocks from the shocks the Fed reacts to.

### 2. Structural identification: isolating the policy shock

The policy shock comes from the lower-triangular Cholesky factor $L$ of $\Sigma$, with $\Sigma = LL'$. The ordering imposes two timing assumptions: production, inflation and unemployment do not respond to policy within the month, while the Fed can respond to them; and the Fed does not respond within the month to yield or stock-market news, while markets respond to policy immediately. The fourth column of $L$ is the impact of a policy shock, rescaled so that the funds rate rises by 0.25 percentage points:

$$
s_0 = 0.25\,\frac{L_{\cdot 4}}{L_{44}}.
$$

By construction the first three elements of $s_0$ are zero and the fourth is 0.25.

### 3. Bayesian estimation: prior, likelihood and posterior

The likelihood treats $u_t$ as normal. The prior is conjugate:

| Parameter | Prior | Meaning |
|---|---|---|
| $B \mid \Sigma$ | Matrix normal with mean $B_0$, column covariance $\Sigma$ and diagonal row variances | $B_0$ equals 0.95 on the first own lag of unemployment, the funds rate and the Treasury yield, and zero elsewhere: rates in levels are persistent |
| Intercept row variance | 100 | Essentially uninformative |
| Lag $l$ of series $j$, row variance | $\left(\dfrac{0.2}{l\, s_j}\right)^2$ | Shrinks distant lags more; $s_j$ is the standard deviation of series $j$'s AR(1) residuals, which puts series in comparable units |
| $\Sigma$ | Inverse Wishart, 9 degrees of freedom, scale $2\,\mathrm{diag}(s_1^2,\dots,s_6^2)$ | Weakly informative error variances |

With $P$ the diagonal prior precision of the rows of $B$, the conditional posteriors are

$$
B \mid \Sigma, Y \sim \mathcal{MN}\!\left(M,\, V,\, \Sigma\right),\quad V=(X'X+P)^{-1},\quad M=V(X'Y+PB_0),
$$

$$
\Sigma \mid B, Y \sim \mathcal{IW}\!\left(\hat S + (B-M)'V^{-1}(B-M),\; 9+282+37\right),
$$

where $\hat S = 2\,\mathrm{diag}(s^2) + (Y-XM)'(Y-XM) + (M-B_0)'P(M-B_0)$ comes from completing the square.

### 4. MCMC: Gibbs sampling and convergence

Each Gibbs sweep draws $B$ given $\Sigma$, then $\Sigma$ given the new $B$. Four chains use seeds 4121–4124 and start from $\Sigma = c\cdot\mathrm{diag}(s^2)$ with $c = 0.4, 0.8, 1.5, 3$. Each chain discards 500 warm-up sweeps and keeps 2,000, for 8,000 posterior draws. All retained draws are used; no stability filter is applied, because the responses are computed only for 36 months.

Convergence is checked with classical split R-hat. Each chain is split into halves of $n=1{,}000$ draws, giving eight half-chains. With $W$ the average within-half variance and $\bar\theta_h$ the half-chain means,

$$
\hat R = \sqrt{\frac{n-1}{n} + \frac{\operatorname{Var}(\bar\theta_h)}{W}}.
$$

Values near one mean that the half-chains describe the same distribution. R-hat is computed for 461 quantities: 222 coefficients, 21 covariance terms and 218 response values. The four impact responses fixed by the ordering (three zeros and the 0.25 funds-rate impact) have no variance and are excluded.

### 5. Impulse responses and credible intervals

For each draw, the response is the difference between paths with and without the shock. Starting from $s_0$ with zero earlier differences, it evolves with the sampled lag coefficients:

$$
s_h = \sum_{l=1}^{6} A_l\, s_{h-l},\qquad h=1,\dots,36,\quad s_{h}=0 \text{ for } h<0.
$$

Pointwise 5th, 50th and 95th percentiles across the 8,000 draws give the median and the 90% credible interval at each month.

### 6. Robustness check and level response

The robustness check relaxes part of the second timing assumption by letting the Fed respond within the month to Treasury yield news, which is equivalent to ordering the yield before the funds rate. For each draw, the policy impact is the part of the funds-rate column of $\Sigma$ not explained by the first three errors and the yield error $f=\{1,2,3,5\}$:

$$
w = \Sigma_{\cdot 4} - \Sigma_{\cdot f}\,\Sigma_{ff}^{-1}\,\Sigma_{f4},\qquad s_0^{\text{alt}} = 0.25\,\frac{w}{w_4}.
$$

This check compares the Nasdaq impact under the two orderings. It cannot test the yield response, which is zero on impact by construction under the alternative ordering. Because production enters as monthly growth, its level response at month 24 is the sum of the growth responses for months 0–24, in percent.

## Code and requirements

| File | Purpose |
|---|---|
| [code/run.R](code/run.R) | Main script. Verifies the monthly dates, builds the transformed series, sets the prior, runs the four Gibbs chains, computes the impulse responses, split R-hat and robustness check, saves every CSV and sources `plot.R`. |
| [code/plot.R](code/plot.R) | Draws the six-panel impulse-response figure from the saved percentiles. Called by `run.R`; not run on its own. |

The code uses base R only and was tested with R 4.6.1. No packages, API keys or downloads are required.

## Results used in the article

| File in results/ | What it contains |
|---|---|
| [responses.csv](results/responses.csv) | 222 rows: six series × months 0–36. Columns `low`, `median` and `high` are the 5th, 50th and 95th posterior percentiles in percentage points; `positive` is the share of draws above zero. Source of every response number in the article. |
| [responses.png](results/responses.png) | The article's figure: posterior medians and 90% credible intervals after a 25-basis-point policy shock. |
| [diagnostics.csv](results/diagnostics.csv) | Split R-hat for the 461 monitored quantities. B entries are indexed column by column (intercept first, then series by lag); Sigma entries follow the lower triangle by column. Maximum 1.0009. |
| [checks.csv](results/checks.csv) | Nasdaq impact under the baseline and yield-first orderings, and the cumulative production level response at month 24. Columns `X5.`, `X50.` and `X95.` are posterior percentiles. |
| [model_data.csv](results/model_data.csv) | The 288 transformed observations entered into the VAR (see Data and sources). |

The article's headline yield numbers come from `responses.csv` (Treasury rows × 100 for basis points):

| Months after the shock | Median 10-year yield response (bp) | 90% credible interval (bp) |
|---:|---:|---:|
| 0 | 7.6 | 4.7 to 10.4 |
| 5 | 3.8 | −3.0 to 10.6 |
| 12 | 8.1 | 0.4 to 15.6 |
| 24 | 9.3 | 1.8 to 17.2 |
| 36 | 7.4 | 1.5 to 15.7 |

## Reproducing the analysis

1. Clone or download the repository with `code/`, `data/` and `results/` intact, and install R (version 4.6.1 was used).
2. From the repository root, run `Rscript code/run.R`. The script reads `data/monthly.csv`, runs offline and overwrites every file in `results/`.
3. Compare the summaries printed in the console (the number of R-hat values and their maximum, selected response percentiles and the robustness check) with the committed CSVs. The fixed seeds reproduce the same draws; figure fonts may differ across operating systems.
