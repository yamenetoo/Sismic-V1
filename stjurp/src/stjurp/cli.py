import argparse
from .pipeline import run_analysis
from .history import iran_boundary,download_history
from .drive import fetch_project_data
from .github import fetch_github_data, DEFAULT_REPO, DEFAULT_REF, DEFAULT_PATH

def main(argv=None):
    p=argparse.ArgumentParser(prog="stjurp",description="Research-only spatial upper record process")
    sub=p.add_subparsers(dest="command",required=True)
    a=sub.add_parser("analyze",help="grid, extract, fit, forecast and export")
    for v in ("catalogue","boundary","start","end","out"): a.add_argument("--"+v,required=True)
    a.add_argument("--threshold",required=True,type=float); a.add_argument("--size-km",type=float,default=10)
    a.add_argument("--horizon-years",type=float,default=5); a.add_argument("--target-magnitude",type=float)
    a.add_argument("--shape",type=float,default=0); a.add_argument("--likelihood",choices=["full","record","record_transitions"],default="full")
    a.add_argument("--rate-smooth",type=float,default=1); a.add_argument("--scale-smooth",type=float,default=1)
    a.add_argument("--ridge",type=float,default=1); a.add_argument("--drop-missing",action="store_true")
    h=sub.add_parser("history",help="download all available USGS events in Iran")
    h.add_argument("--boundary",default="Iran_boundary.geojson"); h.add_argument("--out",required=True)
    h.add_argument("--start",default="1800-01-01"); h.add_argument("--end")
    d=sub.add_parser("fetch-drive",help="verify/cache the existing private Google Drive project files")
    d.add_argument("--out",required=True); d.add_argument("--client-secret-file")
    g=sub.add_parser("fetch-github",help="download and checksum-verify original project snapshot from public GitHub")
    g.add_argument("--out",required=True); g.add_argument("--repo",default=DEFAULT_REPO)
    g.add_argument("--ref",default=DEFAULT_REF); g.add_argument("--path",default=DEFAULT_PATH)
    g.add_argument("--force",action="store_true")
    args=p.parse_args(argv)
    if args.command=="fetch-drive":
        fetch_project_data(args.out,client_secret_file=args.client_secret_file)
    elif args.command=="fetch-github":
        fetch_github_data(args.out,repo=args.repo,ref=args.ref,path=args.path,force=args.force)
    elif args.command=="history":
        from pathlib import Path
        if not Path(args.boundary).exists(): iran_boundary(args.boundary)
        df,meta=download_history(args.boundary,start=args.start,end=args.end,output_csv=args.out)
        print(f"Downloaded {len(df)} events: {meta['first_event']} to {meta['last_event']}")
    else:
        r=run_analysis(args.catalogue,args.boundary,start=args.start,end=args.end,threshold=args.threshold,
          size_km=args.size_km,horizon_years=args.horizon_years,target_magnitude=args.target_magnitude,
          fit_options=dict(shape=args.shape,likelihood=args.likelihood,rate_smooth=args.rate_smooth,
          scale_smooth=args.scale_smooth,ridge=args.ridge),missing="drop" if args.drop_missing else "raise",out_dir=args.out,verbose=True)
        print(f"{len(r.grid)} cells; {len(r.data.records)} records; wrote {args.out}")
