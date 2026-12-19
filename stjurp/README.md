# ST-JURP 0.4.0

**Spatial–Temporal Joint Upper Record Process**

A research Python toolkit implementing the proposed upper-record / inter-record-time framework for spatial extreme-event analysis, with a reproducible Iranian USGS catalogue snapshot. The software is experimental, not an earthquake warning or operational prediction system.

## Primary workflow (0.4.0): predict the waiting time to the next genuine upper record

The region partition is only data preparation. The primary target is the elapsed time between successive strict upper-record magnitudes, or its residual waiting time conditional on the catalogue cutoff. A first threshold exceedance initializes the sequence; it is **not** counted as a genuine inter-record transition. The final waiting interval is right censored.

```powershell
py -m pip install ".[geo]"
py run_upper_records.py --source github --data-dir data_from_github --minimum 50
```

This runs all three regionalizers and exports actual records, record dates, intervals and next-record waiting forecasts. GitHub download is pinned to the original public snapshot and verified by SHA-256. For an offline analysis, use `--source snapshot`. For Google Drive:

```powershell
py -m pip install ".[geo,drive]"
py run_upper_records.py --source drive --data-dir data_from_drive --client-secret-file client_secret.json --minimum 50
```

A Google OAuth session and a local Drive file-ID mapping (see the Drive configuration section below) are needed only if the original files are not already present and verified. Windows users can double-click RUN_UPPER_RECORDS_WINDOWS.bat for the bundled snapshot, or RUN_GITHUB_WINDOWS.bat to download the GitHub snapshot.

Default model settings are illustrative: M > 4.5, 2000 to verified catalogue cutoff, 10 km base grid, minimum 50 events, GPD shape = 0, conditional 90% interval, horizons 1, 5 and 10 years. The historical forward forecast uses all available eligible data; the separately frozen initial training partition uses 2000–2009, with rolling evaluation from 2010. The earlier evaluation landmark is intentional to obtain more genuine record transitions while avoiding future information in partition construction. Choose other options explicitly:

```powershell
py run_upper_records.py --source snapshot --start 2000-01-01 --cutoff 2013-01-01 --minimum 70 --horizons 1 3 5 --map-format png --map-format pdf
```

### Models and validation

- `record_transitions`: spatial penalized record-process likelihood conditional on the first observation. Complete subsequent records contribute their waiting-time and mark densities; the final censoring contributes survival. This is the primary proposed model.
- `full`: shared spatial marked-Poisson/GPD likelihood using all eligible events, a reference estimator on the same region and same record-time target.
- `pooled_wait`: simple Gamma-smoothed pooled exponential waiting rate across genuine record spells (fixed Gamma(0.5, 1 year) prior). It ignores record magnitude and geographic heterogeneity, and provides no magnitude prediction. 
- `record` (optional): previous likelihood including threshold-to-first waiting. Use `--models record_transitions full pooled_wait record` to add it.

The rolling backtest starts at the initial landmark and issues another forecast just after each strict new record. The partition is frozen using only pre-landmark counts. Every model fit uses only information available at the corresponding origin; later timestamps are unavailable until observed. A first exceedance is never scored as a successful record target. Simultaneous record events are collapsed to the last record at the timestamp for validation. A held-out event either completes a genuine record wait or the interval is administratively censored. Forecasts are not revised inside a spell until the next record.

Time negative log-likelihood uses every complete and censored spell, in years. Fixed-horizon Brier uses origins with a full possible administrative follow-up at that horizon. Completed-only MAE/RMSE/coverage are descriptive and potentially censoring-selected. Compare models **within the same partition**, not by cross-partition raw time scores: regions, records and target populations differ.

### Outputs

- `*_records.csv`: strictly increasing observed records and their dates.
- `*_intervals.csv`: observed inter-record waiting intervals plus final right-censored interval; no threshold-to-first interval.
- `*_next_record_forecasts.csv` and `all_next_record_forecasts.csv`: last record and date, elapsed years, residual median/mean/interval, total-gap median, conditional calendar quantiles, probabilities and optional next-record magnitude quantiles.
- `*_record_forecasts.gpkg`: Cartopy/QGIS-ready primary model attributes.
- `rolling_record_predictions.csv`: every genuine next-record forecast and outcome/censoring status.
- `waiting_time_validation.csv`: within-partition model scores, separately by origin type; `record_analysis_summary.csv` and metadata for reproducibility.
- `figures/`: observed record sequences, prediction-interval forest plots, maps of waiting time/probability and rolling evaluation plot.
 
The existing regionalization-only runner remains available for compatibility, but is no longer the main validation workflow. Conditional dates are quantiles, NOT exact future earthquake dates. GPD shape 0 has an unbounded magnitude tail and iid stationarity may be inappropriate; no operational earthquake prediction is supported. See docs/UPPER_RECORD_WAITING.md for equations and censoring caveats.

## New in 0.3.0: GitHub retrieval and Cartopy results

The new GitHub downloader uses public GitHub raw-file URLs, not a GitHub code archive. 
It verifies the four original files using the same SHA-256 values as the Google Drive snapshot.
No GitHub token is required. The repository and directory below must contain the **exact original files**; the downloader refuses a missing or changed file. 
The exact four snapshot files are published at https://github.com/yamenetoo/Sismic-V1/tree/main/data/iran. The default ref is the verified, immutable commit `2ec53499b2a93d3909bc9b6ad81c6ba69cdbed7c`. The downloader does not publish anything.

```powershell
py -m pip install ".[geo]"
py -m stjurp fetch-github --repo yamenetoo/Sismic-V1 --ref 2ec53499b2a93d3909bc9b6ad81c6ba69cdbed7c --path data/iran --out data_from_github
py run_regionalization.py --source github --data-dir data_from_github --minimum 50
```

To explicitly require a network request instead of a checksum-verified cached file, use `--force-download` with the runner (or `--force` with `fetch-github`). In the example above the second command reuses verified bytes if available.
You may substitute any public GitHub repository and pin a commit SHA using `--github-repo`, `--github-ref` and `--github-path` on either runner.
No private-repository support or Git LFS pointer dereferencing is included.

### Alternative: download the original snapshot from private Google Drive

Use an authorized Google OAuth desktop client JSON, as described below. Keep this file outside the package. Existing verified files require no authentication.

```powershell
py -m pip install ".[geo,drive]"
py run_regionalization.py --source drive --data-dir data_from_drive --client-secret-file "C:\secure\client_secret.json" --minimum 50
```

The Google Drive downloader is read-only. You may instead download the four project files manually and run the snapshot option using that directory. Drive authentication has been unit-tested with a mock service; an actual authorized OAuth session requires your own Google account and client configuration.

### Run locally, using the bundled copy

```powershell
py -m pip install ".[geo]"
py run_regionalization.py --minimum 50 --horizon-years 5 --target-magnitude 6
```

Cartopy uses Lambert conformal map axes, latitude/longitude gridlines, the bundled OpenStreetMap boundary, and shared color scales. It does not need to download any online basemap tiles or Natural Earth files. 
Six map groups are written inside `regional_results/maps/`:
1. Eligible catalogue points.
2. Historical partitions, all three methods.
3. Training-only partitions, all three methods.
4. Historical event counts, record counts, largest observed magnitudes, mean inter-record gaps.
5. Full-history fitted model forecasts: probability of a new record in the selected horizon, median residual waiting time, median next-record magnitude, probability of any event above the selected target.
6. Temporal validation: predicted probability and observed new record for training-only partitions.

Use `--map-format png --map-format pdf` to export both PNG and PDF, or `--map-format svg` for SVG. 
`--no-plots` disables the cartography. The historical and training GeoPackages now contain forecast attributes, and forecast CSVs provide conditional prediction intervals for both time and magnitude. 
The future forecasts are calculated from the full historical window at the snapshot cutoff, separate from the held-out evaluations. These are experimental model-conditional predictions, not operational hazard or earthquake alerts; regions and their record targets differ.

Python API:
```python
import stjurp as st
st.fetch_github_data("data_from_github", repo="yamenetoo/Sismic-V1", ref="2ec53499b2a93d3909bc9b6ad81c6ba69cdbed7c", path="data/iran")
```

## Three minimum-event spatial regionalizers

This release adds adaptive quadtree, constrained SKATER-style MST cuts, and a multistart Max-P region-growing heuristic on the same clipped 10 km base grid. All final regions satisfy the chosen minimum training/event count and the actual rook graph connectivity. A geometrically disconnected component with insufficient events remains unassigned and is explicitly reported; no artificial nearest-neighbor bridges are inserted.

Run all three methods on the included Iran snapshot:

```powershell
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install ".[geo]"
.\.venv\Scripts\python.exe run_regionalization.py --minimum 50
```

Or double-click RUN_REGIONALIZATION_WINDOWS.bat. Results include GIS polygons and membership crosswalks, regional upper records, a historical comparison, and a strictly chronological validation. The validation partitions are made from training counts only. The common-base-cell Brier comparison uses a transparent modeling assumption: regional rate is distributed proportionally to base-cell area. Region-specific Brier scores correspond to different region definitions and are **not directly comparable**.

The implementations are native Python heuristic variants, not PySAL library wrappers, and no global optimality is claimed (except where attained region count equals its arithmetic upper bound). Quadtree uses an origin search and splits only when every nonempty connected child meets the constraint. SKATER follows weighted MST construction and constrained cuts; Max-P tries multiple connected growth starts and maximizes feasible region count, with spatial dispersion as a tie-breaker. See docs/REGIONALIZATION.md.

## Windows laptop: quickest start

1. Extract the complete project ZIP into a folder, e.g. `C:\Users\Nitro\Desktop\ST-JURP`.
2. Open PowerShell in that folder (the folder containing `pyproject.toml`).
3. Use Python 3.10+; Python 3.11/3.12 recommended.

```powershell
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install ".[geo]"
.\.venv\Scripts\python.exe run_iran.py
```

No GPU required. Installation requires access to Python package dependencies. The input snapshot is included so no USGS/Drive Internet access is needed for the analysis itself.

The default example uses the **illustrative** training window 2000 to the recorded snapshot cutoff, strict magnitude >4.5, 10 km metric squares, record likelihood, shared shape fixed at zero, 5-year horizon and target magnitude 6. These are demonstration settings, not scientifically validated catalogue completeness or hazard settings. Change them explicitly:

```powershell
.\.venv\Scripts\python.exe run_iran.py --start 1970-01-01 --threshold 5 --size-km 10 --horizon-years 10 --likelihood record --out results_10km
```

Grid/record extraction only (no forecast model):

```powershell
.\.venv\Scripts\python.exe run_iran.py --records-only --start 1900-01-01 --threshold 0 --out records_history
```

This still excludes missing/zero magnitudes, since the mark model uses strict X > threshold. The raw CSV retains all 8,394 records, including missing magnitude.

### Two-line Python workflow

Run from the extracted project directory, after installing:

```python
import stjurp as st
result = st.run_analysis("data/Iran_earthquakes_USGS.csv", "data/Iran_boundary.geojson", start="2000-01-01", end="2026-12-18T00:47:32.784Z", threshold=4.5, size_km=10, horizon_years=5, target_magnitude=6, missing="drop", fit_options={"likelihood":"record","shape":0.0}, out_dir="results", verbose=True)
```

### Data sources: exact original Google Drive snapshot

The input files in `data/` match the Google Drive SHA-256 checksums as verified on 2026-12-19.

For public GitHub users, use the bundled snapshot or the read-only, checksum-pinned GitHub downloader. The optional Drive route requires your own authorized copy of the exact snapshot and a local file-ID mapping.

Raw data: 8,394 earthquakes, 1904-11-09 through 2026-12-11, query cutoff 2026-12-18T00:47:32.784Z. 333 event magnitudes are missing. The country boundary is the actual OpenStreetMap administrative polygon; it may include territorial waters. Source data were filtered by point-in-polygon, not by place names.

The data were originally downloaded using workflows based on the user's GitHub projects:
- Sismic-V1: https://github.com/yamenetoo/Sismic-V1
- geedownload: https://github.com/yamenetoo/RremoteSensing/tree/main/geedownload

**Authenticated Drive fetch (optional):** configure IDs for your own authorized copies of the four files; the public repository does not disclose private folder or file IDs. Create your own Google Cloud Desktop OAuth client with the Drive API enabled, save the downloaded client JSON outside the project, and sign in with the Google account that can access those files. No credentials or private Drive IDs are included here and no sharing permissions will change.

Copy `drive_file_ids.example.json` to a private location outside the repository and fill in the file IDs for your authorized copies. Set the environment variable before running any Drive commands:

```powershell
$env:STJURP_DRIVE_FILE_IDS = "C:\secure\drive_file_ids.json"
```

On Linux/macOS, use `export STJURP_DRIVE_FILE_IDS="$HOME/secure/drive_file_ids.json"`. A file ID is the part of its Drive URL between `/d/` and `/view`. Files must match the published snapshot checksums. Do not commit the mapping or OAuth credentials.

```powershell
.\.venv\Scripts\python.exe -m pip install ".[geo,drive]"
.\.venv\Scripts\python.exe -m stjurp fetch-drive --out data_from_drive --client-secret-file "C:\secure\client_secret.json"
.\.venv\Scripts\python.exe run_iran.py --data-dir data_from_drive --source drive
```

If you did not set a Google OAuth client, simply download your authorized copies of the four files manually, place them in `data/`, or use the included snapshot. The downloader verifies hashes and refuses silently changed source files. OAuth access uses read-only scope and opens a browser; token persistence is not implemented. Drive retrieval was tested with mock data, not a real user's credentials.

**Refresh public history (optional):**

```powershell
.\.venv\Scripts\python.exe run_iran.py --source live --out results_live
```

The live workflow requests Iran from Nominatim and USGS records from 1800 through the current UTC time, count-checks responses, splits overly large intervals, deduplicates event IDs and filters against the country polygon. It preserves missing magnitude in the raw file. Live files are stored under data/live and never replace the original snapshot. Requires Internet. Respect Nominatim usage limits.

## Model/API

| Function | Purpose |
|---|---|
| make_grid, assign_cells, grid_edges | Geospatial clipped metric square grid, deterministic point assignment, rook/queen adjacency |
| extract_records | Strict record indices, event counts, time gaps, final right censoring (includes zero-event cells) |
| GPD, RecordModel | GPD tails, conditional next record, geometric event counts, exponential waiting, joint probabilities and quantiles |
| fit_cell | Unpenalized one-cell reference estimate |
| fit_spatial | Penalized maximum likelihood with spatial graph smoothing of log rate density and log scale |
| record_loglikelihood | Joint record likelihood with right-censored terminal interval |
| PiecewiseRate | Exact forecast with user-supplied deterministic piecewise-constant rate and stationary marks |
| simulate_catalogue | Synthetic independent Poisson-marked catalogues |
| record_pivots, pivot_summary | Magnitude and waiting-time pivots; descriptive diagnostics only |
| temporal_backtest | Chronological train/test, joint log score, Brier and binary log score |
| run_analysis | End-to-end GIS + records + estimation + forecasts + output |
| fetch_project_data, verify_snapshot | Private Drive retrieval and SHA-256 verification |
| iran_boundary, download_history | Public sources for an independent refreshed catalogue |

The graph penalized approach is a fixed-hyperparameter GMRF-style approximation/alternative to a fully Bayesian GP/CAR model. Priors/penalties stabilize sparse and empty cells; empty cells' first exceedances are distinguished from subsequent records. Data-driven anchors are estimated from the selected likelihood; hyperparameter selection and external validation are not automatic. The full-data likelihood uses all eligible events; the record likelihood uses strict records and right-censored terminal gaps only. Do not multiply both likelihoods because they reuse events.

## Results directory

- events_assigned.csv: eligible earthquakes, original attributes and cell IDs
- upper_records.csv: increasing magnitudes, previous record, waiting years, event index and number until record
- cell_summary.csv: every cell including empty cells, area, event/record counts, censoring
- model_parameters.csv: estimated annual rate, GPD scale, common shape and cell summary
- record_forecasts.csv: first/next exceedance probability, joint probability, any-event probability, conditional predictive intervals
- record_pivots.csv: complete-transition standardized magnitudes/times
- record_forecasts.gpkg: QGIS-ready geometry and forecast attributes
- analysis_metadata.json: observation window, threshold, convergence, warnings and diagnostics

Forecast intervals are **model-conditional plug-in** intervals, not parameter uncertainty intervals. Waiting times are residual from the forecast origin for the stationary memoryless model. A cell with zero observed records uses the threshold as a baseline for its first exceedance. No model is valid below its selected threshold.

## Scientific safeguards

- Completeness and reporting magnitude types change over time; select training periods and completeness thresholds using training-only evidence.
- The snapshot mixes magnitude scales. Homogenize them with a documented calibration or analyze appropriate homogeneous subsets; selecting a mag_type in the runner is not homogenization.
- The model assumes independent magnitudes and Poisson timing; earthquake clustering/aftershocks can violate this. ETAS/Hawkes inference is not implemented in this release.
- Record-only samples can be extremely sparse; spatial pooling helps but cannot create information. Compare 10, 25, 50 and 100 km grid sizes and investigate boundary uncertainty.
- The grid is a metre-based projection; in the default Lambert azimuthal equal-area projection areas are preserved, ground edge lengths are approximate.
- GPD is a continuous model; tied rounded magnitudes are not records under strict >. A discrete/interval-censored magnitude model is not implemented.
- Common shape fixed by default at zero (exponential/Gutenberg–Richter-type tail); `shape=None` is a pooled full-mark plug-in estimator, not a record-only shape estimator. Fitter restricts shape to [-0.45,0.8] for numerical stability.
- Do not use any output for emergency alerts, deterministic earthquake prediction, or public-safety decisions. No accuracy on Iran is established.
- The exact conditional formulas and their derivations are documented in docs/THEORY.md. Statistical novelty has not been demonstrated by this implementation.

## Tests

```powershell
.\.venv\Scripts\python.exe -m pip install ".[dev]"
.\.venv\Scripts\python.exe -m pytest -q
```

The package is alpha-stage research code. A distribution license has not been assigned; the source data retain their original attribution/terms.

## References

- Zhao, X. et al. (2020). Upper record values from the generalized Pareto distribution and associated statistical inference. DOI: 10.1080/03610918.2020.1855450.
- Bunge, J. A. and Nagaraja, H. N. (1992). Dependence structure of Poisson-paced records. Journal of Applied Probability, 29(3), 587–596. DOI: 10.2307/3214895.
- USGS earthquake catalogue API: https://earthquake.usgs.gov/fdsnws/event/1/
- OpenStreetMap contributors, ODbL 1.0: https://www.openstreetmap.org/copyright and https://www.openstreetmap.org/relation/304938.
