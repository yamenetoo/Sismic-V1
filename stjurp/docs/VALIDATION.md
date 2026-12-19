# Validation record — v0.1.0

- 23 automated tests passed on Python 3.12. Tests cover GPD conditional record distributions for negative/zero/positive shape, joint-density normalization, geometric counts, waiting-time quantiles, strict ties, right censoring, empty cells, full-likelihood analytic reference, record-likelihood rate profile, spatial fitting, shared-shape fit, piecewise rates, backtest, vector forecasts, GIS assignments and GeoPackage output, mocked USGS responses, and mocked Drive access/checksums.
- One warning came from an external AnyIO pytest plugin deprecation, not from a failed ST-JURP test.
- The four bundled project files were checked against their current Google Drive SHA-256 metadata. All matched.
- Real-catalogue functional smoke test: 8,394 raw records; 10 km LAEA grid, 17,511 clipped positive-area cells; illustrative 2000-01-01 to snapshot retrieval cutoff and strict magnitude >4.5 yielded 1,214 eligible events in 890 cells and 993 upper records. 333 raw rows with missing magnitude were excluded from the analytical sample. All original events assigned successfully to cells.
- Record likelihood (shared shape 0, default graph penalties and ridge) converged in 18 optimizer iterations on this smoke test. Forecast API shape and probability bounds were checked; real forecast values were not released as scientific results.
- Real catalogue model adequacy and real-world forecasting accuracy were **not** established. The test parameters are illustrative, not evidence of completeness or calibration.
- The Drive OAuth path was mocked, not tested with an account's credentials. The new live downloader was mocked; it uses the public endpoints successfully used for the previous original snapshot.
- Windows commands were prepared for the user's laptop; automated tests ran on Linux, not on Windows itself.
