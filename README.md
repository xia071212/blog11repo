# How Much Does a Fed Rate Hike Move Bond Yields?

[Read Blog 11](https://xia071212.github.io/myrepo/blog/posts/post11/index.html) · [Model input](results/model_data.csv) · [R script](code/run.R) · [Impulse responses](results/responses.png)

A one-time policy shock raises the monthly effective federal funds rate by 25 basis points on impact. In the 1984–2007 U.S. sample, the estimated same-month response of the 10-year Treasury yield is **7.6 basis points** (posterior median, pointwise 90% credible interval 4.7–10.4). July 2023 motivates the question and falls outside the estimation sample. The monthly innovation need not be a surprise to traders.

## Replication

Run `Rscript code/run.R` from this directory. Base R only, tested with R 4.6.1. No downloads or API keys required. The four seeds are 4121 through 4124. Compare the printed summaries to the CSVs below. Graphics fonts may differ by platform.

## Data, code and results

- [data/monthly.csv](data/monthly.csv) contains 289 monthly observations from December 1983 through December 2007. December 1983 supplies the initial levels for growth rates. The frozen input preserves the vintage used in the post.
- [code/run.R](code/run.R) verifies dates, prepares data, estimates the model and calculates responses, diagnostics and sensitivity checks. [code/plot.R](code/plot.R) uses the response table to draw six panels with separate vertical scales.
- [results/model_data.csv](results/model_data.csv) holds the 288 transformed observations in recursive order. The first six initialize lags, leaving 282 regression rows.
- [results/responses.csv](results/responses.csv) gives the 5th, 50th and 95th percentiles and fraction strictly positive for each response in percentage points at months 0–36. [results/responses.png](results/responses.png) plots them. Multiply the Treasury and funds-rate columns by 100 for basis points.
- [results/diagnostics.csv](results/diagnostics.csv) gives classical split R-hat for 222 regression coefficients (B, column-major, intercept first then series by lag), 21 covariance entries (Sigma, lower triangle by column) and 218 varying responses. Four fixed impact responses are excluded.
- [results/checks.csv](results/checks.csv) compares Nasdaq impact under two orderings and reports the cumulative log production response at month 24. Columns X5., X50. and X95. are posterior percentiles.

## Sources and transformations

Monthly FRED tables, accessed December 12, 2026. Use the monthly values directly except for the daily Nasdaq series, where each month uses its last nonmissing close. Revisions may change a fresh download.

| Series | Provider and measure | Transformation |
|---|---|---|
| [INDPRO](https://fred.stlouisfed.org/series/INDPRO) | Federal Reserve Board, industrial production, SA | 100 × log difference |
| [CPIAUCSL](https://fred.stlouisfed.org/series/CPIAUCSL) | BLS, all items CPI-U, SA | 100 × log difference |
| [UNRATE](https://fred.stlouisfed.org/series/UNRATE) | BLS, unemployment, SA | percent |
| [FEDFUNDS](https://fred.stlouisfed.org/series/FEDFUNDS) | Federal Reserve Board, monthly average effective rate | percent |
| [GS10](https://fred.stlouisfed.org/series/GS10) | Federal Reserve Board, monthly average 10-year Treasury constant maturity yield | percent |
| [NASDAQCOM](https://fred.stlouisfed.org/series/NASDAQCOM) | Nasdaq, Inc., Composite price index | 100 × log difference, no dividends |

## Estimation details

Gaussian VAR(6) with intercept. Conditional on Sigma, B is matrix normal with column covariance Sigma and diagonal row covariance. The intercept has row variance 100. Lag l of series j has row variance (0.2 / (l × s_j))², with s_j the sample standard deviation of its AR(1) residuals. The prior mean is 0.95 on the first own lag of each rate in levels and zero elsewhere. Sigma has an inverse-Wishart prior with 9 degrees of freedom and scale 2 diag(s²).

Each Gibbs sweep samples B given Sigma, then Sigma given B using the completed square. Each chain discards 500 sweeps and keeps 2,000. We use all retained draws without a stability filter for finite-horizon responses. The fourth column of the lower Cholesky factor is rescaled to a 0.25 percentage point funds-rate impact. Subsequent differences evolve with the sampled lag coefficients. Bands are pointwise. The sensitivity check moves GS10 immediately before FEDFUNDS, imposing zero contemporaneous yield response by construction.

## Reading the estimates

Four chains retain 8,000 draws in total. The largest split R-hat is 1.00088 across 461 varying quantities. Agreement across chains is evidence about simulation quality. The identifying assumptions still matter.

| Months since shock | Median 10-year response (bp) | Pointwise 90% credible interval (bp) |
|---:|---:|---:|
| 0 | 7.6 | 4.7 to 10.4 |
| 5 | 3.8 | −3.0 to 10.6 |
| 12 | 8.1 | 0.4 to 15.6 |
| 36 | 7.4 | 1.5 to 15.7 |

For each draw, production growth responses are summed from month 0 through month 24 before taking quantiles. This gives a median log-level difference of −0.08% with a 90% interval of −0.36% to +0.21%. The figure itself shows monthly growth. Nasdaq responses are monthly log price returns. The ordering check compares those returns on impact because moving yields before policy mechanically fixes the yield response at zero.
