# Sismic-V1 — earthquake catalogue analysis

Python research scripts for downloading USGS earthquake catalogues and estimating catalogue completeness and the Gutenberg–Richter b-value.


## ST-JURP 0.4.0 — spatial upper-record forecasting

The new [ST-JURP Python package](stjurp/) studies waiting times between *successive strict upper-record earthquake magnitudes*. It includes the Iranian catalogue and boundary snapshot, adaptive spatial regionalization, spatially regularized record-process estimation, a chronological backtest, and Cartopy maps.

### Quick start

Download the repository using **Code → Download ZIP**, extract it, and open a terminal in the `stjurp` directory. Python 3.10+ is required.

```powershell
py -m pip install ".[geo]"
py run_upper_records.py --source github --data-dir data_from_github --minimum 50
```

On Linux/macOS, substitute `python3` for `py`. For an offline run, use `--source snapshot`. On Windows, double-click [RUN_GITHUB_WINDOWS.bat](stjurp/RUN_GITHUB_WINDOWS.bat) for setup and execution. For an authorized Google Drive copy, follow the private configuration instructions in the [package README](stjurp/README.md).

### Methods and outputs

- **Adaptive Quadtree**, **constrained SKATER**, and **Max-P Regions** with 10 km base cells and a default minimum of 50 eligible earthquakes per region.
- Genuine upper-record magnitudes, record dates, and observed inter-record waiting times.
- Conditional probability of a new record in 1, 5 or 10 years, next-record magnitude quantiles, residual waiting-time median and prediction intervals.
- Right-censored time likelihood, rolling evaluation using training-only regions, and comparisons against full-catalogue and pooled waiting-time baselines.
- CSV, GeoPackage, diagnostic plots and maps that can be used in QGIS.

### Reproduced Iran example

The raw [public data snapshot](data/iran/) contains 8,394 events from 1904-11-09 through 2026-12-11, including 333 events without magnitude. The default experiment uses 1,214 eligible events (M > 4.5, 2000 to the 2026-12-18 catalogue query cutoff); its chronological backtest freezes initial training partitions at 2010-01-01.

| Regionalizer | Regions | Upper records | Genuine completed intervals |
|---|---:|---:|---:|
| Adaptive Quadtree | 7 | 41 | 34 |
| SKATER | 18 | 79 | 61 |
| Max-P | 23 | 87 | 64 |

![Cartopy maps of observed upper records and conditional waiting times](stjurp/example_results/figures/next_record_waiting_maps.png)

- [Package installation, parameters and examples](stjurp/README.md)
- [Statistical methodology](stjurp/docs/UPPER_RECORD_WAITING.md)
- [Notebook](stjurp/ST_JURP_Iran_Local.ipynb)
- [Reproduced results and validation](stjurp/example_results/README.md)

**Research use only.** These are model-conditional forecasts of record waiting times, not predictions of precise earthquake dates. The example uses very few genuinely held-out records, a stationary model and fixed GPD shape; predictive skill has not been established. Conditional intervals exclude parameter uncertainty.

## Requirements

```bash
python -m pip install pandas requests matplotlib seismostats
```

## Source files

- [Download_USGS.py](Download_USGS.py): queries the USGS FDSN event API by region, date and magnitude, returning a pandas DataFrame.
- [COMPLETENESS_ANALYSIS.py](COMPLETENESS_ANALYSIS.py): estimates magnitude of completeness using maximum curvature and plots the cumulative frequency–magnitude distribution.

## Usage notes

The downloader exposes `download_usgs_earthquakes`. Supply geographic bounds and UTC start/end dates. Check API limits and completeness of returned data.

The completeness script is a research workflow, not a standalone CLI. It expects an existing DataFrame named `df` with columns `MAG`, `datetime`, `LAT`, and `LON`; adapt the downloader output (mag, time, latitude, longitude) before executing the workflow. The script filters nonpositive magnitudes and uses a magnitude bin width of 0.1. Assess whether these choices are appropriate for your catalogue.

## Status

Research code; no operational earthquake prediction or monitoring guarantee. Dependency compatibility and numerical results should be validated before reuse. No scientific source code is changed by this documentation.

## Related earthquake research

- [fractional-delayed-fault-model](https://github.com/yamenetoo/fractional-delayed-fault-model) — Stochastic interacting-fault modeling and validation.

If this research is useful to you, consider starring the repository to bookmark it. Feedback and reproducible issue reports are welcome.
