"""Simulation, conditional pivot diagnostics and leakage-free temporal evaluation."""
import numpy as np
import pandas as pd
from scipy.stats import kstest
from .records import extract_records, YEAR_SECONDS, utc
from .fit import fit_spatial
from .distributions import RecordModel

def simulate_catalogue(models,*,start,end,seed=0):
    """Synthetic independent stationary Poisson catalogues; model per cell."""
    rng=np.random.default_rng(seed); s,e=utc(start),utc(end)
    span=(e-s).total_seconds()/YEAR_SECONDS
    if span<=0: raise ValueError("end must follow start")
    rows=[]
    for cell,mod in models.items():
        n=rng.poisson(mod.rate*span)
        times=np.sort(rng.uniform(0,span*YEAR_SECONDS,n))
        mags=mod.marks.ppf(rng.random(n))
        rows.extend({"cell_id":str(cell),"time":s+pd.to_timedelta(t,unit="s"),"mag":float(m),"event_id":f"{cell}_{i}"} for i,(t,m) in enumerate(zip(times,mags)))
    return pd.DataFrame(rows,columns=["cell_id","time","mag","event_id"])

def record_pivots(data,fit):
    """Completed transition pivots; fixed observation horizons censor the sample."""
    models={c:fit.model(c) for c in data.records.cell_id.unique()}
    out=[]
    for row in data.records.itertuples(index=False):
        m=models[row.cell_id]
        z=float(m.marks.logsf(row.previous_record)-m.marks.logsf(row.mag))
        q=m.record_rate(row.previous_record)*row.wait_years
        out.append(dict(cell_id=row.cell_id,record_index=row.record_index,magnitude_pivot=z,waiting_pivot=q,is_first_record=row.is_first_record))
    return pd.DataFrame(out,columns=["cell_id","record_index","magnitude_pivot","waiting_pivot","is_first_record"])

def pivot_summary(pivots):
    """Descriptive KS statistics only: p-values invalid after fitting/stopping/censoring."""
    out={}
    for col in ["magnitude_pivot","waiting_pivot"]:
        x=pivots[col].dropna().to_numpy()
        out[col]={"n":len(x),"mean":float(np.mean(x)) if len(x) else None,
                  "ks_distance_exp1":float(kstest(x,"expon").statistic) if len(x) else None}
    return out

def temporal_backtest(events,*,cells,edges=(),start,cutoff,end,threshold,
                      target_magnitude=None,fit_options=None,missing="raise"):
    """Train [start,cutoff); evaluate first strict record occurring [cutoff,end).
    All cells included; no test marks used to estimate parameters.
    Target None compares record occurrence, otherwise next record > fixed target.
    """
    train=extract_records(events,start=start,end=cutoff,threshold=threshold,cells=cells,missing=missing)
    test=extract_records(events,start=cutoff,end=end,threshold=threshold,cells=cells,missing=missing)
    fit=fit_spatial(train,edges,**(fit_options or {}))
    horizon=test.exposure_years
    forecasts=fit.forecast(horizon,target_magnitude)
    groups={k:g for k,g in test.events.groupby("cell_id")}
    rows=[]
    for row in forecasts.itertuples(index=False):
        mod=fit.model(row.cell_id)
        group=groups.get(row.cell_id)
        first=None
        if group is not None:
            hit=group[group.mag>row.current_record]
            if len(hit): first=hit.iloc[0]
        occurred=first is not None
        w=(first.time-test.start).total_seconds()/YEAR_SECONDS if occurred else horizon
        mag=float(first.mag) if occurred else np.nan
        y=int(occurred and mag>row.target_magnitude)
        p=row.p_next_record_above_target
        clipped=float(np.clip(p,1e-15,1-1e-15))
        joint=float(mod.joint_logpdf(row.current_record,mag,w)) if occurred else mod.log_survival(row.current_record,w)
        rows.append(dict(cell_id=row.cell_id,observed_next_record=occurred,
            observed_target=y,observed_magnitude=mag,observed_wait_or_censor_years=w,
            forecast_probability=p,brier=(p-y)**2,
            binary_log_loss=-(y*np.log(clipped)+(1-y)*np.log1p(-clipped)),
            joint_log_score=joint))
    table=pd.DataFrame(rows)
    metrics=dict(n_cells=len(table),n_observed_records=int(table.observed_next_record.sum()),
        brier=float(table.brier.mean()),binary_log_loss=float(table.binary_log_loss.mean()),
        mean_joint_log_score=float(table.joint_log_score.mean()))
    return table,metrics,fit
