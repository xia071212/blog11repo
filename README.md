# Blog 11 | What moves when the Fed surprises us?

Run `Rscript code/run.R` from this directory. Base R only, tested with R 4.6.1. No downloads or API keys required. The four seeds are 4121 through 4124. Compare the printed summaries to the CSVs below. Graphics fonts may differ by platform.

## Files

- `data/monthly.csv` contains 289 monthly observations from December 1983 through December 2007. December 1983 supplies the initial levels for growth rates. The frozen input preserves the vintage used in the post.
- `code/run.R` verifies dates, prepares data, estimates the model and calculates responses, diagnostics and sensitivity checks. It sources `code/plot.R` to render the figure.
- `results/model_data.csv` holds the 288 transformed observations in recursive order. The first six initialize lags, leaving 282 regression rows.
- `results/responses.csv` gives the 5th, 50th and 95th percentiles and fraction strictly positive for each response in percentage points at months 0–36. `results/responses.png` plots them.
- `results/diagnostics.csv` gives classical split R-hat for 222 regression coefficients (B, column-major, intercept first then series by lag), 21 covariance entries (Sigma, lower triangle by column) and 218 varying responses. Four fixed impact responses are excluded.
- `results/checks.csv` compares Nasdaq impact under two orderings and reports the cumulative log production response at month 24. Columns X5., X50. and X95. are posterior percentiles.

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
