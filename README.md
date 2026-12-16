# Sismic-V1 — earthquake catalogue analysis

Python research scripts for downloading USGS earthquake catalogues and estimating catalogue completeness and the Gutenberg–Richter b-value.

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
