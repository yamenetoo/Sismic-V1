"""End-to-end analysis; user-selected time window and threshold are mandatory."""
from dataclasses import dataclass
from pathlib import Path
import json
import pandas as pd
from .geo import make_grid,assign_cells,grid_edges
from .records import extract_records
from .fit import fit_spatial
from .diagnostics import record_pivots,pivot_summary

@dataclass
class AnalysisResult:
    grid: object
    data: object
    fit: object
    forecasts: pd.DataFrame
    pivots: pd.DataFrame

    def export(self,out_dir,*,geopackage=True):
        out=Path(out_dir); out.mkdir(parents=True,exist_ok=True)
        self.data.events.to_csv(out/"events_assigned.csv",index=False)
        self.data.records.to_csv(out/"upper_records.csv",index=False)
        self.data.summary.to_csv(out/"cell_summary.csv",index=False)
        self.fit.parameters.to_csv(out/"model_parameters.csv",index=False)
        self.forecasts.to_csv(out/"record_forecasts.csv",index=False)
        self.pivots.to_csv(out/"record_pivots.csv",index=False)
        meta=dict(start=str(self.data.start),end=str(self.data.end),threshold=self.data.threshold,
            eligible_events=len(self.data.events),missing_dropped=self.data.dropped_missing,records=len(self.data.records),
            cells=len(self.grid),likelihood=self.fit.likelihood,converged=self.fit.converged,
            optimizer_message=self.fit.message,iterations=self.fit.iterations,objective=self.fit.objective,
            grid_crs=str(self.grid.crs),diagnostics=pivot_summary(self.pivots),
            warning="Research-only model-conditional forecasts, not validated earthquake prediction.")
        (out/"analysis_metadata.json").write_text(json.dumps(meta,indent=2),encoding="utf-8")
        if geopackage:
            layer=self.grid.merge(self.forecasts,on="cell_id",validate="one_to_one")
            layer.to_file(out/"record_forecasts.gpkg",layer="forecasts",driver="GPKG")
        return out

def run_analysis(catalogue,boundary,*,start,end,threshold,size_km=10,horizon_years=5,
                 target_magnitude=None,fit_options=None,missing="raise",outside="raise",
                 crs=None,diagonal=False,out_dir=None,verbose=False):
    """Pass a DataFrame or CSV path and boundary GeoDataFrame/vector path."""
    df=catalogue.copy() if isinstance(catalogue,pd.DataFrame) else pd.read_csv(catalogue)
    if verbose: print("1/5 Creating metric grid...",flush=True)
    grid=make_grid(boundary,size_km,crs=crs)
    if verbose: print(f"2/5 Assigning {len(df):,} events to {len(grid):,} cells...",flush=True)
    assigned=assign_cells(df,grid,outside=outside)
    if verbose: print("3/5 Extracting strict records and right-censored intervals...",flush=True)
    data=extract_records(assigned,start=start,end=end,threshold=threshold,cells=grid,missing=missing)
    if verbose: print(f"4/5 Fitting {len(data.records):,} records / {len(data.events):,} eligible events...",flush=True)
    fit=fit_spatial(data,grid_edges(grid,diagonal=diagonal),**(fit_options or {}))
    if verbose: print("5/5 Computing model-conditional forecasts and exporting...",flush=True)
    forecasts=fit.forecast(horizon_years,target_magnitude)
    result=AnalysisResult(grid,data,fit,forecasts,record_pivots(data,fit))
    if out_dir is not None: result.export(out_dir)
    return result
