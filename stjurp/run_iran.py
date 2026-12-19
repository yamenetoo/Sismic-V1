"""Runnable local project; uses verified snapshot or authenticated private Drive."""
import argparse
from pathlib import Path
import json
import pandas as pd
import stjurp as st

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir",default=str(Path(__file__).parent/"data"))
    p.add_argument("--out",default="results")
    p.add_argument("--source",choices=["snapshot","drive","github","live"],default="snapshot")
    p.add_argument("--client-secret-file")
    p.add_argument("--github-repo",default="yamenetoo/Sismic-V1")
    p.add_argument("--github-ref",default="2ec53499b2a93d3909bc9b6ad81c6ba69cdbed7c")
    p.add_argument("--github-path",default="data/iran")
    p.add_argument("--force-download",action="store_true")
    p.add_argument("--start",default="2000-01-01",help="illustrative training start, not a validated completeness period")
    p.add_argument("--end",default=None,help="default: exact catalogue retrieval cutoff")
    p.add_argument("--threshold",type=float,default=4.5,help="illustrative M > threshold; validate completeness and scale before inference")
    p.add_argument("--size-km",type=float,default=10)
    p.add_argument("--horizon-years",type=float,default=5)
    p.add_argument("--target-magnitude",type=float,default=6)
    p.add_argument("--shape",type=float,default=0)
    p.add_argument("--likelihood",choices=["record","full"],default="record")
    p.add_argument("--rate-smooth",type=float,default=1)
    p.add_argument("--scale-smooth",type=float,default=1)
    p.add_argument("--ridge",type=float,default=1)
    p.add_argument("--mag-type",default=None,help="optional exact USGS magnitude type; does not homogenize types")
    p.add_argument("--records-only",action="store_true",help="grid and extract records without fitting any forecast model")
    args=p.parse_args()
    folder=Path(args.data_dir)
    if args.source=="drive":
        st.fetch_project_data(folder,client_secret_file=args.client_secret_file)
    elif args.source=="github":
        st.fetch_github_data(folder,repo=args.github_repo,ref=args.github_ref,path=args.github_path,force=args.force_download)
    elif args.source=="snapshot":
        st.verify_snapshot(folder)
    else:
        folder=folder/"live"; folder.mkdir(parents=True,exist_ok=True)
        st.iran_boundary(folder/"Iran_boundary.geojson")
        st.download_history(folder/"Iran_boundary.geojson",output_csv=folder/"Iran_earthquakes_USGS.csv")
    csv=folder/"Iran_earthquakes_USGS.csv"; boundary=folder/"Iran_boundary.geojson"
    meta_path=folder/("Iran_earthquakes_USGS.metadata.json" if args.source=="live" else "Iran_catalogue_metadata.json")
    meta=json.loads(meta_path.read_text(encoding="utf-8"))
    cutoff=meta.get("query_end_utc",meta.get("query_end"))
    end=args.end or cutoff
    if pd.Timestamp(end).tzinfo is None: parsed_end=pd.Timestamp(end,tz="UTC")
    else: parsed_end=pd.Timestamp(end).tz_convert("UTC")
    if parsed_end>pd.Timestamp(cutoff): raise ValueError("analysis end cannot extend beyond observed retrieval cutoff")
    df=pd.read_csv(csv)
    print(f"Catalogue: {len(df):,} events. Snapshot cutoff: {cutoff}",flush=True)
    if args.mag_type:
        df=df[df.mag_type==args.mag_type].copy()
    print(f"Analysis: {args.start} .. {end}, M > {args.threshold}, {args.size_km} km cells, {args.likelihood} likelihood.",flush=True)
    print("RESEARCH DEMONSTRATION. Review catalogue completeness, mixed magnitude scales, clustering, and selected thresholds before interpreting forecasts.",flush=True)
    if args.records_only:
        grid=st.make_grid(boundary,args.size_km)
        print(f"Grid: {len(grid):,} cells; assigning events...",flush=True)
        assigned=st.assign_cells(df,grid)
        data=st.extract_records(assigned,start=args.start,end=end,threshold=args.threshold,cells=grid,missing="drop")
        out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
        grid.to_file(out/"grid.gpkg",layer="grid",driver="GPKG")
        data.records.to_csv(out/"upper_records.csv",index=False); data.summary.to_csv(out/"cell_summary.csv",index=False)
        data.events.to_csv(out/"events_assigned.csv",index=False)
        print(f"Saved {len(data.records):,} records in {out.resolve()}",flush=True)
    else:
        result=st.run_analysis(df,boundary,start=args.start,end=end,threshold=args.threshold,size_km=args.size_km,
            horizon_years=args.horizon_years,target_magnitude=args.target_magnitude,
            missing="drop",fit_options=dict(shape=args.shape,likelihood=args.likelihood,rate_smooth=args.rate_smooth,
            scale_smooth=args.scale_smooth,ridge=args.ridge),out_dir=args.out,verbose=True)
        print(f"Finished. {len(result.data.records):,} records. Results: {Path(args.out).resolve()}",flush=True)
if __name__=="__main__": main()
