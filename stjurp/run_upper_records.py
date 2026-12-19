"""Primary ST-JURP 0.4 workflow: true record dates and next-record waiting time."""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
import stjurp as st
from stjurp.github import DEFAULT_REPO,DEFAULT_REF,DEFAULT_PATH
from stjurp.waiting import MODELS
from stjurp.waiting_plots import plot_record_sequences,plot_wait_intervals,plot_backtest_waits

def run_upper_records(data_dir,out,*,source="snapshot",minimum=50,size_km=10,start="2000-01-01",
                      cutoff="2010-01-01",threshold=4.5,shape=0.,seed=42,trials=8,
                      github_repo=DEFAULT_REPO,github_ref=DEFAULT_REF,github_path=DEFAULT_PATH,
                      force_download=False,client_secret_file=None,models=MODELS,
                      horizons=(1,5,10),level=.9,plots=True,map_formats=("png",)):
    import geopandas as gpd
    if source=="github":
        data_dir=st.fetch_github_data(data_dir,repo=github_repo,ref=github_ref,path=github_path,force=force_download)
    elif source=="drive": data_dir=st.fetch_project_data(data_dir,client_secret_file=client_secret_file)
    elif source=="snapshot": data_dir=st.verify_snapshot(data_dir)
    else: raise ValueError("Invalid source")
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    data_dir=Path(data_dir)
    meta=json.loads((data_dir/"Iran_catalogue_metadata.json").read_text())
    end=pd.Timestamp(meta["query_end_utc"]); cut=pd.to_datetime(cutoff,utc=True); begin=pd.to_datetime(start,utc=True)
    if not begin<cut<end: raise ValueError("start < cutoff < catalogue end required")
    print("Creating spatial grid; only genuine successive upper records are forecast...",flush=True)
    boundary=gpd.read_file(data_dir/"Iran_boundary.geojson")
    grid=st.make_grid(boundary,size_km); edges=st.contiguous_edges(grid)
    raw=pd.read_csv(data_dir/"Iran_earthquakes_USGS.csv")
    assigned=st.assign_cells(raw,grid)
    # Clean/filter the catalogue once. Training counts use only [start,cut).
    assigned["time"]=pd.to_datetime(assigned.time,format="mixed",errors="coerce",utc=True)
    assigned["mag"]=pd.to_numeric(assigned.mag,errors="coerce")
    missing=int((assigned.time.isna()|~np.isfinite(assigned.mag)).sum())
    eligible=assigned[assigned.time.ge(begin)&assigned.time.lt(end)&assigned.mag.gt(threshold)&np.isfinite(assigned.mag)].copy()
    train=eligible[eligible.time<cut].copy()
    if not len(train): raise ValueError("Empty training window")
    counts=eligible.groupby("cell_id").size(); counts_train=train.groupby("cell_id").size()
    print(f"{len(eligible)} eligible events | {len(train)} before cutoff | {len(eligible)-len(train)} held out",flush=True)
    metrics=[]; rolling=[]; all_forecasts=[]; summaries=[]; map_geoms={}
    h_plot=5 if 5 in horizons else horizons[0]
    primary="record_transitions" if "record_transitions" in models else models[0]
    for method in ("quadtree","skater","maxp"):
        print(f"[{method}] full-history records and next-record residual time",flush=True)
        geo=st.regionalize(grid,counts,method=method,minimum_events=minimum,seed=seed,trials=trials,edges=edges)
        if geo.regions.empty: raise ValueError(f"{method}: no feasible full-history region")
        ev=st.merge_events(eligible,geo)
        cells=geo.regions[["region_id","area_km2"]].rename(columns={"region_id":"cell_id"})
        data=st.extract_records(ev,start=begin,end=end,threshold=threshold,cells=cells)
        intervals=st.observed_record_intervals(data)
        fc=st.forecast_next_records(data,geo.edges,models=models,shape=shape,level=level,horizons=horizons)
        f=fc[fc.model==primary].copy()
        for table,name in [(data.records,"records"),(intervals,"intervals"),(fc,"next_record_forecasts"),(geo.members,"members")]:
            table.to_csv(out/f"{method}_{name}.csv",index=False)
        geom=geo.regions.merge(f.drop(columns=["n_events"]),left_on="region_id",right_on="cell_id")
        # GIS friendly time fields and explicit conditional forecast dates.
        for col in ("forecast_origin","last_record_time"): geom[col]=geom[col].astype(str)
        geom.to_file(out/f"{method}_record_forecasts.gpkg",layer="forecasts",driver="GPKG")
        all_forecasts.append(fc.assign(partition=method))
        map_geoms[method]=geom
        if plots:
            plot_record_sequences(data.records,f,begin,end,out/"figures"/f"{method}_upper_record_sequences",method=method,formats=map_formats)
            plot_wait_intervals(f,out/"figures"/f"{method}_waiting_time_intervals",method=method,formats=map_formats)
        # Freeze the INITIAL training-only region partition. Never use full-history
        # regions to claim validation. Fit each forecast only from then-known data.
        print(f"[{method}] rolling genuine-record backtest (initial {cut.date()} partition)",flush=True)
        tr=st.regionalize(grid,counts_train,method=method,minimum_events=minimum,seed=seed,trials=trials,edges=edges)
        if tr.regions.empty: raise ValueError(f"{method}: no feasible training region")
        tve=st.merge_events(eligible,tr)
        tcells=tr.regions[["region_id","area_km2"]].rename(columns={"region_id":"cell_id"})
        back=st.rolling_record_backtest(tve,cells=tcells,edges=tr.edges,start=begin,cutoff=cut,end=end,
                                       threshold=threshold,models=models,shape=shape,level=level,horizons=horizons)
        back=back.assign(partition=method)
        scores=st.score_waiting_predictions(back,horizons=horizons).assign(partition=method)
        metrics.append(scores); rolling.append(back)
        tr.members.to_csv(out/f"{method}_backtest_members.csv",index=False)
        tr.regions.to_file(out/f"{method}_backtest_regions.gpkg",layer="regions",driver="GPKG")
        ref=back[back.model==primary]
        if len(ref)==0: raise ValueError("No waiting forecasts")
        summaries.append(dict(partition=method,primary_model=primary,history_regions=len(geo.regions),
                history_events=len(data.events),upper_records=len(data.records),genuine_complete_intervals=int(intervals.event_observed.sum()),
                terminal_censored_intervals=int((~intervals.event_observed).sum()),
                min_records_per_region=int(data.summary.n_records.min()),max_records_per_region=int(data.summary.n_records.max()),
                backtest_regions=len(tr.regions),initial_train_events=int(tr.regions.n_events.sum()),
                heldout_events_assigned=int(tve.time.ge(cut).sum()),
                unassigned_history_events=geo.unassigned_events,unassigned_training_events=tr.unassigned_events,
                backtest_genuine_targets=int(ref.event_observed.sum()),backtest_censored_targets=int((~ref.event_observed).sum())))
        print(f"  {len(data.records)} records, {int(intervals.event_observed.sum())} historical complete intervals; "
              f"backtest {int(ref.event_observed.sum())} genuine targets, {int((~ref.event_observed).sum())} censored",flush=True)
    combined=pd.concat(rolling,ignore_index=True); scores=pd.concat(metrics,ignore_index=True)
    combined.to_csv(out/"rolling_record_predictions.csv",index=False)
    scores.to_csv(out/"waiting_time_validation.csv",index=False)
    pd.concat(all_forecasts,ignore_index=True).to_csv(out/"all_next_record_forecasts.csv",index=False)
    summary=pd.DataFrame(summaries); summary.to_csv(out/"record_analysis_summary.csv",index=False)
    (out/"analysis_metadata.json").write_text(json.dumps(dict(source=source,github_repo=github_repo if source=="github" else None,
             github_ref=github_ref if source=="github" else None,github_path=github_path if source=="github" else None,
             start=str(begin),cutoff=str(cut),end=str(end),threshold=threshold,shape=shape,minimum=minimum,grid_km=size_km,
             grid_cells=len(grid),eligible_events=len(eligible),initial_training_events=len(train),missing_or_invalid_catalogue_rows=missing,
             methods=["quadtree","skater","maxp"],models=list(models),primary_model=primary,horizons_years=list(horizons),prediction_interval_level=level,
             note="Genuine strict record transitions only, never threshold-to-first. Historical full-window partitions used only for prospective descriptive forecasts. Fixed training-only partition for rolling evaluation. Same-timestamp records collapsed in evaluation; conditional model intervals exclude parameter uncertainty. Region partitions have different targets; compare models within a partition, not raw scores across partitions. Research only."),indent=2))
    if plots:
        print("Rendering next-record waiting maps and rolling diagnostics...",flush=True)
        st.plot_metrics(map_geoms,boundary,[
            dict(column="n_records",label="Observed strict upper records",cmap="viridis"),
            dict(column="wait_median_years",label="Median residual waiting time (years)",cmap="viridis",log=True),
            dict(column=f"p_new_record_{h_plot:g}y",label=f"Probability of new record within {h_plot:g} years",limits=(0,1),cmap="YlOrRd"),
        ],out/"figures"/"next_record_waiting_maps",title="Upper records and model-conditional next-record waiting times",
        note=f"Model: {primary} | Not validated earthquake forecasts",formats=map_formats)
        if "record_transitions" in models: plot_backtest_waits(combined,out/"figures"/"rolling_waiting_time_validation",formats=map_formats)
    print(summary.to_string(index=False),flush=True)
    print(scores[scores.origin_type=="all"][["partition","model","n_observed","n_censored","mean_survival_nll","observed_only_mae_years"]].to_string(index=False),flush=True)
    return summary,scores

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir",default=str(Path(__file__).parent/"data")); p.add_argument("--out",default="upper_record_results")
    p.add_argument("--source",choices=["snapshot","github","drive"],default="snapshot")
    p.add_argument("--github-repo",default=DEFAULT_REPO); p.add_argument("--github-ref",default=DEFAULT_REF); p.add_argument("--github-path",default=DEFAULT_PATH)
    p.add_argument("--force-download",action="store_true"); p.add_argument("--client-secret-file")
    p.add_argument("--minimum",type=int,default=50); p.add_argument("--size-km",type=float,default=10)
    p.add_argument("--start",default="2000-01-01"); p.add_argument("--cutoff",default="2010-01-01")
    p.add_argument("--threshold",type=float,default=4.5); p.add_argument("--shape",type=float,default=0.)
    p.add_argument("--seed",type=int,default=42); p.add_argument("--trials",type=int,default=8)
    p.add_argument("--models",nargs="+",choices=["record_transitions","full","record","pooled_wait"],default=list(MODELS))
    p.add_argument("--horizons",nargs="+",type=float,default=[1,5,10]); p.add_argument("--level",type=float,default=.9)
    p.add_argument("--map-format",action="append",choices=["png","pdf","svg"]); p.add_argument("--no-plots",action="store_true")
    args=p.parse_args(argv)
    kw=vars(args); kw["plots"]=not kw.pop("no_plots"); kw["map_formats"]=tuple(kw.pop("map_format") or ["png"])
    run_upper_records(**kw)
if __name__=="__main__": main()
