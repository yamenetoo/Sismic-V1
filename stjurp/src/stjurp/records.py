"""Record extraction with explicit observation window and right censoring."""
from dataclasses import dataclass
import warnings
import numpy as np
import pandas as pd
YEAR_SECONDS=365.2425*24*3600

def utc(t):
    return pd.to_datetime(t,utc=True)

@dataclass
class RecordDataset:
    events: pd.DataFrame
    records: pd.DataFrame
    summary: pd.DataFrame
    threshold: float
    start: pd.Timestamp
    end: pd.Timestamp
    dropped_missing: int

    @property
    def exposure_years(self):
        return (self.end-self.start).total_seconds()/YEAR_SECONDS

def extract_records(events, *, start, end, threshold, cells=None, cell_col="cell_id",
                    time_col="time", magnitude_col="mag", missing="raise"):
    """Use X > threshold and strict records; window [start,end); all times UTC.

    cells: optional DataFrame cell_id and area_km2; includes cells with no events.
    Input order breaks equal timestamp ties, unless unique event_id is supplied.
    Missing/invalid times, cells or magnitude: raise or explicitly drop.
    """
    s,e=utc(start),utc(end)
    if pd.isna(s) or pd.isna(e) or s>=e or not np.isfinite(threshold):
        raise ValueError("valid start < end and finite threshold required")
    if missing not in {"raise","drop"}: raise ValueError("missing must be raise or drop")
    for col in (cell_col,time_col,magnitude_col):
        if col not in events: raise ValueError(f"missing column {col}")
    df=events.copy().rename(columns={cell_col:"cell_id",time_col:"time",magnitude_col:"mag"})
    if df.columns.duplicated().any(): raise ValueError("ambiguous renamed columns")
    df["time"]=pd.to_datetime(df.time,format="mixed",errors="coerce",utc=True)
    df["mag"]=pd.to_numeric(df.mag,errors="coerce")
    invalid=df.cell_id.isna()|df.time.isna()|~np.isfinite(df.mag)
    nmiss=int(invalid.sum())
    if nmiss and missing=="raise": raise ValueError(f"{nmiss} invalid/missing events; use missing='drop' explicitly")
    if nmiss: warnings.warn(f"Dropping {nmiss} invalid/missing events",stacklevel=2)
    df=df.loc[~invalid].copy()
    df["cell_id"]=df.cell_id.astype(str)
    if "event_id" in df:
        ids=df.event_id.dropna()
        if ids.duplicated().any(): raise ValueError("duplicate event_id; deduplicate catalogue explicitly")
        df["_tie"]=df.event_id.fillna("").astype(str)
    else: df["_tie"]=np.arange(len(df))
    if cells is None:
        c=pd.DataFrame({"cell_id":sorted(df.cell_id.unique()),"area_km2":1.0})
    else:
        c=pd.DataFrame(cells).drop(columns="geometry",errors="ignore").copy()
        if "cell_id" not in c or c.cell_id.isna().any(): raise ValueError("cells requires nonmissing cell_id")
        c["cell_id"]=c.cell_id.astype(str)
        if "area_km2" not in c: c["area_km2"]=1.0
        if c.cell_id.duplicated().any(): raise ValueError("duplicate cell IDs")
        if not set(df.cell_id).issubset(set(c.cell_id)): raise ValueError("event cell not in supplied cells")
    if c.empty: raise ValueError("no cells")
    c["area_km2"]=pd.to_numeric(c.area_km2,errors="coerce")
    if (~np.isfinite(c.area_km2)|(c.area_km2<=0)).any(): raise ValueError("cell areas must be positive finite")
    df=df[(df.time>=s)&(df.time<e)&(df.mag>threshold)].sort_values(["cell_id","time","_tie"],kind="stable").drop(columns="_tie").reset_index(drop=True)
    groups={key:g for key,g in df.groupby("cell_id",sort=False)}
    rows=[]; summaries=[]
    for cell in c.cell_id:
        group=groups.get(cell)
        r=float(threshold); last=s; k=0; last_index=0
        if group is not None:
            for i,ev in enumerate(group.itertuples(index=False),1):
                if ev.mag>r:
                    k+=1
                    rows.append(dict(cell_id=cell,record_index=k,time=ev.time,mag=float(ev.mag),
                        previous_record=r,wait_years=(ev.time-last).total_seconds()/YEAR_SECONDS,
                        event_index=i,events_to_record=i-last_index,
                        event_id=getattr(ev,"event_id",None),is_first_record=(k==1)))
                    r=float(ev.mag); last=ev.time; last_index=i
        summaries.append(dict(cell_id=cell,n_events=0 if group is None else len(group),n_records=k,
            current_record=r,last_record_time=last if k else pd.NaT,
            censored_years=(e-last).total_seconds()/YEAR_SECONDS,
            exposure_years=(e-s).total_seconds()/YEAR_SECONDS))
    columns=["cell_id","record_index","time","mag","previous_record","wait_years","event_index","events_to_record","event_id","is_first_record"]
    rec=pd.DataFrame(rows,columns=columns)
    summary=c.merge(pd.DataFrame(summaries),on="cell_id",validate="one_to_one")
    return RecordDataset(df,rec,summary,float(threshold),s,e,nmiss)
