# Reproduced Iran example (ST-JURP 0.4.0)

Generated using the SHA-256-verified snapshot at the immutable catalogue commit. See [analysis_metadata.json](analysis_metadata.json) for configuration. Full-history maps use 1,214 eligible events (M > 4.5, 2000 to 2026-12-18); chronological testing freezes a separate training partition at 2010-01-01. Results were previously run on the verified snapshot; they are not operational earthquake predictions.

| Regionalizer | Regions | Upper records | Genuine completed intervals |
|---|---:|---:|---:|
| Adaptive Quadtree | 7 | 41 | 34 |
| SKATER | 18 | 79 | 61 |
| Max-P | 23 | 87 | 64 |

In the Max-P chronological test, 8 genuine next-record events and 8 censored spells were evaluated. Mean survival NLL: 1.740 for record_transitions, 1.759 for full, 2.953 for pooled_wait. The sample is small; these estimates do not establish forecast skill.

- [Record sequences](figures/maxp_upper_record_sequences.png)
- [Conditional waiting-time intervals](figures/maxp_waiting_time_intervals.png)
- [Cartopy maps](figures/next_record_waiting_maps.png)
- [Held-out diagnostic plot](figures/rolling_waiting_time_validation.png)
- [Full summary](record_analysis_summary.csv)
- [Validation table](waiting_time_validation.csv)
- [All model forecasts](all_next_record_forecasts.csv)

The runner reproduces all CSVs, GeoPackages and figures locally; large GeoPackage outputs are not duplicated in this example.
