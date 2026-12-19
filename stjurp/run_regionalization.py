"""Compare three minimum-event regionalizers on the verified Iran snapshot."""
from pathlib import Path
import argparse, json, time
import numpy as np
import pandas as pd
from scipy.stats import genpareto
import stjurp as st
from stjurp.records import YEAR_SECONDS

def compare(data_dir,out,minimum=50,start="2000-01-01",cutoff="2018-01-01",threshold=4.5,seed=42,trials=8,plots=True,*,horizon_years=5,target_magnitude=6,map_formats=("png",),source="snapshot",github_repo="yamenetoo/Sismic-V1",github_ref="2ec53499b2a93d3909bc9b6ad81c6ba69cdbed7c",github_path="data/iran",force_download=False,client_secret_file=None):
    if source=="github":
        data_dir=st.fetch_github_data(data_dir,repo=github_repo,ref=github_ref,path=github_path,force=force_download)
    elif source=="drive":
        data_dir=st.fetch_project_data(data_dir,client_secret_file=client_secret_file)
    elif source=="snapshot":
        data_dir=st.verify_snapshot(data_dir)
    else:
        raise ValueError("source must be snapshot, github or drive")
    if target_magnitude<threshold or horizon_years<=0: raise ValueError("positive horizon and target >= threshold required")
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    metadata=json.loads((data_dir/"Iran_catalogue_metadata.json").read_text())
    end=pd.Timestamp(metadata["query_end_utc"]); cut=pd.Timestamp(cutoff,tz="UTC") if pd.Timestamp(cutoff).tzinfo is None else pd.Timestamp(cutoff).tz_convert("UTC")
    if cut>=end: raise ValueError("cutoff must precede snapshot end")
    print("Creating 10 km base grid and actual rook graph...",flush=True)
    import geopandas as gpd
    boundary=gpd.read_file(data_dir/"Iran_boundary.geojson")
    grid=st.make_grid(boundary,10)
    edges=st.contiguous_edges(grid)
    raw=pd.read_csv(data_dir/"Iran_earthquakes_USGS.csv")
    assigned=st.assign_cells(raw,grid)
    full=st.extract_records(assigned,start=start,end=end,threshold=threshold,cells=grid,missing="drop")
    train=st.extract_records(assigned,start=start,end=cut,threshold=threshold,cells=grid,missing="drop")
    future=full.events[full.events.time>=cut].copy()
    print(f"Base cells {len(grid):,}; eligible {len(full.events):,}; train {len(train.events):,}; test {len(future):,}",flush=True)
    counts=full.events.groupby("cell_id").size()
    counts_train=train.events.groupby("cell_id").size()
    history_summary=[]; validation_summary=[]; history_geoms={}; train_geoms={}
    h=(end-cut).total_seconds()/YEAR_SECONDS
    base_max=future.groupby("cell_id").mag.max()
    current=train.summary.set_index("cell_id").current_record
    ybase=(grid.cell_id.map(base_max).fillna(-np.inf).to_numpy()>grid.cell_id.map(current).to_numpy()).astype(int)
    eligible_base=train.summary.set_index("cell_id").n_events.reindex(grid.cell_id).to_numpy()>0
    base_predictions={}
    for method in ["quadtree","skater","maxp"]:
        print(f"Historical regionalization: {method}",flush=True)
        t=time.monotonic(); reg=st.regionalize(grid,counts,method=method,minimum_events=minimum,seed=seed,trials=trials,edges=edges)
        events=st.merge_events(full.events,reg)
        cells=reg.regions[["region_id","area_km2"]].rename(columns={"region_id":"cell_id"})
        rec=st.extract_records(events,start=start,end=end,threshold=threshold,cells=cells)
        if len(rec.events)!=int(reg.regions.n_events.sum()): raise RuntimeError("merged history counts disagree")
        # Full-history model forecast starts at catalogue cutoff, not training cutoff.
        hist_fit=st.fit_spatial(rec,reg.edges,likelihood="record",shape=0,rate_smooth=1,scale_smooth=1,ridge=1)
        hist_fc=hist_fit.forecast(horizon_years,target_magnitude)
        hist_fc["forecast_origin_utc"]=str(end)
        hist_fc["converged"]=hist_fit.converged
        hist_fc.to_csv(out/f"{method}_history_forecasts.csv",index=False)
        hist_fit.parameters.to_csv(out/f"{method}_history_parameters.csv",index=False)
        hist_values=hist_fc.drop(columns=["n_events"])
        tails=rec.records.loc[~rec.records.is_first_record].groupby("cell_id").wait_years.mean().rename("observed_mean_interrecord_years")
        hist_values=hist_values.merge(tails,left_on="cell_id",right_index=True,how="left")
        reg.regions=reg.regions.merge(hist_values,left_on="region_id",right_on="cell_id").drop(columns="cell_id")
        if len(reg.regions)==0: raise ValueError("No feasible region")
        reg.regions.to_file(out/f"{method}_history_regions.gpkg",layer="regions",driver="GPKG")
        reg.members.to_csv(out/f"{method}_history_members.csv",index=False)
        rec.records.to_csv(out/f"{method}_history_records.csv",index=False)
        history_geoms[method]=reg.regions
        history_summary.append(dict(method=method,n_regions=len(reg.regions),min_events=int(reg.regions.n_events.min()),max_events=int(reg.regions.n_events.max()),mean_events=float(reg.regions.n_events.mean()),total_events=int(reg.regions.n_events.sum()),total_records=len(rec.records),interrecord_transitions=int(len(rec.records)-len(reg.regions)),median_compactness=float(reg.regions.compactness.median()),unassigned_cells=reg.unassigned_cells,unassigned_events=reg.unassigned_events,seconds=round(time.monotonic()-t,3)))
        print(f"  {len(reg.regions)} regions; {len(rec.records)} upper records; minimum {reg.regions.n_events.min()}",flush=True)
        # Reconstruct partition with training counts only; freeze it at cutoff.
        print(f"Training-only regionalization: {method}",flush=True)
        reg=st.regionalize(grid,counts_train,method=method,minimum_events=minimum,seed=seed,trials=trials,edges=edges)
        tr=st.merge_events(train.events,reg); te=st.merge_events(future,reg)
        cells=reg.regions[["region_id","area_km2"]].rename(columns={"region_id":"cell_id"})
        tdata=st.extract_records(tr,start=start,end=cut,threshold=threshold,cells=cells)
        fit=st.fit_spatial(tdata,reg.edges,likelihood="record",shape=0,rate_smooth=1,scale_smooth=1,ridge=1)
        forecast=fit.forecast(h)
        # Region-specific Brier is descriptive only: the targets differ by method.
        ymax=te.groupby("cell_id").mag.max()
        y=(forecast.cell_id.map(ymax).fillna(-np.inf).to_numpy()>forecast.current_record.to_numpy()).astype(int)
        region_p=forecast.p_next_record.to_numpy()
        # Comparable held-out base-cell target: disaggregate regional intensity
        # by cell area, retain shared region tail; using fixed 10 km base record.
        p_by=fit.parameters.set_index("cell_id")
        member=reg.members
        assigned_region=member.region_id.notna().to_numpy()
        probs=np.full(len(member),np.nan)
        idx=np.flatnonzero(assigned_region)
        regions=member.region_id.iloc[idx]
        scale=regions.map(p_by.scale).to_numpy(); shape=regions.map(p_by["shape"]).to_numpy()
        rates=regions.map(p_by.rate).to_numpy()*member.area_km2.iloc[idx].to_numpy()/regions.map(p_by.area_km2).to_numpy()
        base_r=member.cell_id.iloc[idx].map(current).to_numpy()
        probs[idx]=-np.expm1(-rates*genpareto.sf(base_r-threshold,shape,scale=scale)*h)
        base_predictions[method]=probs
        forecast["observed_new_record"]=y
        forecast["forecast_origin_utc"]=str(cut)
        forecast["converged"]=fit.converged
        forecast.to_csv(out/f"{method}_train_forecasts.csv",index=False)
        reg.regions=reg.regions.merge(forecast.drop(columns=["n_events"]),left_on="region_id",right_on="cell_id").drop(columns="cell_id")
        reg.regions.to_file(out/f"{method}_train_regions.gpkg",layer="regions",driver="GPKG")
        reg.members.to_csv(out/f"{method}_train_members.csv",index=False)
        tdata.records.to_csv(out/f"{method}_train_records.csv",index=False)
        train_geoms[method]=reg.regions
        validation_summary.append(dict(method=method,n_train_regions=len(reg.regions),min_training_events=int(reg.regions.n_events.min()),max_training_events=int(reg.regions.n_events.max()),train_events=len(tdata.events),train_records=len(tdata.records),heldout_events=len(te),heldout_regions_with_new_record=int(y.sum()),expected_regions_with_new_record=float(region_p.sum()),region_brier=float(np.mean((region_p-y)**2)),converged=fit.converged,iterations=fit.iterations,unassigned_training_events=reg.unassigned_events,unassigned_training_cells=reg.unassigned_cells))
        print(f"  {len(reg.regions)} training regions, optimizer converged={fit.converged}",flush=True)
    common=np.logical_and.reduce([np.isfinite(p) for p in base_predictions.values()])
    if not common.any(): raise RuntimeError("no common comparison cells")
    active=common&eligible_base
    for row in validation_summary:
        prob=base_predictions[row["method"]]
        row.update(common_base_cells=int(common.sum()),common_observed_record_cells=int(ybase[common].sum()),base_cell_brier=float(np.mean((prob[common]-ybase[common])**2)),base_cell_logloss=float(np.mean(-ybase[common]*np.log(np.clip(prob[common],1e-15,1-1e-15))-(1-ybase[common])*np.log1p(-np.clip(prob[common],1e-15,1-1e-15)))),active_base_cells=int(active.sum()),active_base_brier=float(np.mean((prob[active]-ybase[active])**2)) if active.any() else np.nan,base_cell_expected=float(prob[common].sum()),zero_baseline_brier=float(ybase[common].mean()))
    hs=pd.DataFrame(history_summary); vs=pd.DataFrame(validation_summary)
    hs.to_csv(out/"historical_comparison.csv",index=False); vs.to_csv(out/"temporal_validation.csv",index=False)
    (out/"analysis_metadata.json").write_text(json.dumps(dict(start=start,cutoff=str(cut),end=str(end),threshold=threshold,minimum=minimum,base_cells=len(grid),all_events=len(full.events),training_events=len(train.events),heldout_events=len(future),maxp_trials=trials,seed=seed,adjacency="positive shared boundary length",source=source,github_repo=github_repo if source=="github" else None,github_ref=github_ref if source=="github" else None,github_path=github_path if source=="github" else None,forecast_horizon_years=horizon_years,target_magnitude=target_magnitude,score_note="Common 10-km cells: region annual intensity allocated by area. Region-level Brier targets differ; not directly comparable. Research-only, not an operational forecast."),indent=2))
    if plots:
        print("Rendering Cartopy maps...",flush=True)
        maps=out/"maps"
        opts=dict(formats=map_formats)
        st.plot_catalogue(full.events,boundary,maps/"01_earthquake_catalogue",**opts)
        st.plot_partitions(history_geoms,boundary,maps/"02_historical_partitions",title="Historical descriptive regions",minimum=minimum,**opts)
        st.plot_partitions(train_geoms,boundary,maps/"03_training_partitions",title=f"Training-only regions (cutoff {cut.date()})",minimum=minimum,**opts)
        st.plot_metrics(history_geoms,boundary,[
            dict(column="n_events",label="Eligible earthquakes",cmap="YlOrBr"),
            dict(column="n_records",label="Upper record count",cmap="viridis"),
            dict(column="current_record",label="Largest observed magnitude",cmap="plasma"),
            dict(column="observed_mean_interrecord_years",label="Mean observed inter-record years",cmap="cividis"),
        ],maps/"04_historical_statistics",title="Historical record statistics",note=f"{start} to {end.date()} | M > {threshold}",**opts)
        st.plot_metrics(history_geoms,boundary,[
            dict(column="p_next_record",label=f"New record probability ({horizon_years:g} years)",cmap="YlOrRd",limits=(0,1)),
            dict(column="wait_median_years",label="Median residual waiting time (years)",cmap="viridis",log=True),
            dict(column="next_magnitude_median",label="Median next record magnitude",cmap="plasma"),
            dict(column="p_any_event_above_target",label=f"P(any event M > {target_magnitude:g}, {horizon_years:g} years)",cmap="YlOrRd",limits=(0,1)),
        ],maps/"05_model_forecasts",title="Experimental model-conditional regional forecasts",note=f"Origin {end.date()} | Not validated earthquake predictions | Within-region targets differ",**opts)
        st.plot_metrics(train_geoms,boundary,[
            dict(column="p_next_record",label="Predicted record probability",cmap="YlOrRd",limits=(0,1)),
            dict(column="observed_new_record",label="Observed new record (0/1)",cmap="Blues",limits=(0,1)),
        ],maps/"06_temporal_validation",title="Held-out regional record events: predicted vs observed",note=f"{cut.date()} to {end.date()} | Different region targets: not directly comparable",**opts)
    print(hs.to_string(index=False),flush=True); print(vs.to_string(index=False),flush=True)
    return hs,vs
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir",default=str(Path(__file__).parent/"data")); p.add_argument("--out",default="regional_results")
    p.add_argument("--minimum",type=int,default=50); p.add_argument("--start",default="2000-01-01"); p.add_argument("--cutoff",default="2018-01-01")
    p.add_argument("--threshold",type=float,default=4.5); p.add_argument("--seed",type=int,default=42); p.add_argument("--trials",type=int,default=8)
    p.add_argument("--source",choices=["snapshot","github","drive"],default="snapshot")
    p.add_argument("--github-repo",default="yamenetoo/Sismic-V1"); p.add_argument("--github-ref",default="2ec53499b2a93d3909bc9b6ad81c6ba69cdbed7c"); p.add_argument("--github-path",default="data/iran")
    p.add_argument("--force-download",action="store_true"); p.add_argument("--client-secret-file")
    p.add_argument("--horizon-years",type=float,default=5); p.add_argument("--target-magnitude",type=float,default=6)
    p.add_argument("--map-format",action="append",choices=["png","pdf","svg"],help="repeat to export multiple formats; default PNG")
    p.add_argument("--no-plots",action="store_true"); a=p.parse_args()
    compare(a.data_dir,a.out,a.minimum,a.start,a.cutoff,a.threshold,a.seed,a.trials,not a.no_plots,horizon_years=a.horizon_years,target_magnitude=a.target_magnitude,map_formats=tuple(a.map_format or ["png"]),source=a.source,github_repo=a.github_repo,github_ref=a.github_ref,github_path=a.github_path,force_download=a.force_download,client_secret_file=a.client_secret_file)
