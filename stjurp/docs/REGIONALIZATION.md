# Adaptive regionalization extensions, release 0.3.0

## Common constraint and spatial graph

Use current administrative boundary and clipped 10 km equal-area base cells. Let n_i be number of eligible strict magnitude exceedances in the selected observation period. The sum for a group of cells must be at least M (default 50). Graph edges require actual positive common-boundary length, not corner contacts, and regions are connected in that graph. Clipped multipart cells are atomic units; graph membership does not guarantee every island within one multipart polygon is physically connected. Every connected graph component with total n<M has no feasible region: it is excluded transparently, not connected by artificial geographic links.

## Three algorithms
1. Adaptive quadtree: enclose component indices in power-of-two square. Search a deterministic 5×5 set of origins within the feasible enclosing-square offsets; use the highest resulting region count, tie-breaking by within-region geographic spread. Recursively quarter the square only if every nonempty connected child meets M. This conservative rule may leave very large parent squares; boundaries clipped by national borders are not perfect squares. This is a threshold-constrained variant.
2. Constrained SKATER-style MST cuts: use rook graph with edge costs based on standardized cell-centre coordinates and log1p earthquake count density (training only when validating). Construct an MST for each feasible component. Recursively cut an edge only when both sides meet M, choosing the greatest area-weighted within-region feature SSE reduction. Stop when no feasible cut remains. The resulting number need not be globally maximal.
3. Max-P heuristic: in each feasible component, run eight seeded random starts by default. Grow a connected region from a count-weighted occupied cell until M is met, prioritizing proximity and feature similarity. Recompute remaining components, continue while feasible, then assign each residual cell to a neighbor via graph-distance multi-source BFS. Select the partition lexicographically by largest number of regions, then dispersion plus boundary-edge proxy. This is a native Max-P-style multistart heuristic, not the exact MIP or PySAL implementation. No optimization of geology features is claimed: only positions and training counts are used.

All candidate partitions are verified for disjointness, graph connectivity and minimum observed events. A common arithmetic upper bound is floor(N/M), tighter when disconnected components cannot be mixed. Threshold is on eligible events, not record counts.

## Record extraction and temporal validation
Reassign original eligible events to merged region IDs, sort chronologically and extract strict upper records again. Never simply concatenate cell-level records. The historical descriptive partition uses 2000-01-01 through snapshot cutoff for mapping. For prediction evaluation, derive a separate partition from 2000-01-01 through 2018-01-01 (exclusive), freeze its boundaries, and fit regional spatial penalized record likelihood with a shared GPD shape fixed at zero. Evaluate 2018 onward.

Region-level Brier scores are provided descriptively because region targets differ. For a common-scale comparison, distribute each model's fitted regional annual rate to constituent 10-km cells proportional to their clipped area; use the regional tail and each base cell's last training record (or threshold for empty cells). Compare probability of at least one future event exceeding that fixed cell record, on the intersection of covered cells across all methods. This assumes homogeneous within-region density, not a physical fault model. Assess Brier and clipped log loss. No test data are used to select region boundaries. This single split does not establish significance, calibration, or genuine earthquake forecasting ability.

## Sources
- Duque, Anselin & Rey (2012), The max-p-regions problem, Journal of Regional Science, DOI 10.1111/j.1467-9787.2011.00743.x.
- Assunção et al. (2006), Efficient regionalization techniques for socio-economic geographical units using minimum spanning trees, DOI 10.1080/13658810600665111.
- PySAL Max-P technical reference: https://pysal.org/spopt/notebooks/maxp.html.
- USGS earthquake catalogue, OpenStreetMap boundary and Drive snapshot as described in README.

The comparative software is experimental research code. Catalogue completeness, mixed magnitude scales, clustering, boundary effects, and sensitivity to the threshold/grid must be investigated. Do not interpret outputs as operational or deterministic earthquake predictions.


## Cartopy exports (0.3.0)
Fit the historical partition independently using the full selected observation window, then predict the residual waiting distribution and next record magnitude from the catalogue cutoff. This fit is not used in held-out evaluation. All inference assumptions remain the same. Forecast maps use common color scales across the three methods; waiting time uses logarithmic scaling. Grey means unassigned/missing. The average observed inter-record time excludes the initial threshold-to-first-record interval. Region record probabilities are method-specific. Do not rank partition accuracy by their non-comparable regional forecast probabilities. Cartopy uses the bundled OSM boundary and Lambert conformal projection, without external basemap downloads.
