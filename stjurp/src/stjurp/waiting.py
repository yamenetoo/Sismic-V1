"""Upper-record waiting-time forecasts, genuine transitions and causal backtests.

No threshold-to-first-exceedance targets are scored. A forecast is issued at a
landmark and after each newly observed record. A terminal interval is censored.
"""
from datetime import timedelta
import numpy as np
import pandas as pd
from scipy.stats import genpareto
from .records import extract_records, YEAR_SECONDS, utc
from .fit import fit_spatial

MODELS=("record_transitions","full","pooled_wait")

def _years(a,b):
    return float((b-a).total_seconds()/YEAR_SECONDS)

def _date(origin,years):
    """Approximate conditional calendar quantile; None if beyond date limits."""
    try: return (origin.to_pydatetime()+timedelta(seconds=float(years)*YEAR_SECONDS)).date().isoformat()
    except (OverflowError,ValueError): return None

def observed_record_intervals(data):
    """Actual successive strict records and the final right-censored interval.

    The first exceedance initializes the sequence; it is not an interval.
    An empty region has no record and contributes no genuine interval.
    """
    out=[]
    for cid,group in data.records.groupby("cell_id",sort=False):
        rows=list(group.itertuples(index=False))
        for a,b in zip(rows[:-1],rows[1:]):
            out.append(dict(cell_id=cid,record_index=a.record_index,last_record_time=a.time,
                current_record=a.mag,next_record_time=b.time,next_record=b.mag,
                duration_years=_years(a.time,b.time),event_observed=True))
        a=rows[-1]
        out.append(dict(cell_id=cid,record_index=a.record_index,last_record_time=a.time,
            current_record=a.mag,next_record_time=pd.NaT,next_record=np.nan,
            duration_years=_years(a.time,data.end),event_observed=False))
    return pd.DataFrame(out,columns=["cell_id","record_index","last_record_time","current_record",
                                     "next_record_time","next_record","duration_years","event_observed"])

def _pooled_wait(data):
    """Gamma-smoothed common exponential rate, conditional on first record.

    Fixed prior Gamma(0.5, 1 year); baseline ignores magnitude and geography.
    """
    intervals=observed_record_intervals(data)
    if intervals.empty: raise ValueError("No records for waiting-time baseline")
    return (intervals.event_observed.sum()+.5)/(intervals.duration_years.sum()+1.)

def _fit_models(data,edges,models,shape,fit_options):
    opts=dict(fit_options or {})
    if any(k in opts for k in ("shape","likelihood")): raise ValueError("shape and likelihood are selected separately")
    fitted={}
    for model in models:
        if model=="pooled_wait": fitted[model]=_pooled_wait(data)
        elif model in ("record_transitions","record","full"):
            fitted[model]=fit_spatial(data,edges,shape=shape,likelihood=model,**opts)
        else: raise ValueError("Unknown waiting-time model: "+model)
    return fitted

def _predict(fitted,cell_id,r,origin,last_record_time,level,horizons):
    if not 0<level<1: raise ValueError("level must be between 0 and 1")
    if isinstance(fitted,(float,int,np.floating)):
        q=float(fitted); next_med=next_low=next_high=np.nan; scale=shape=np.nan
    else:
        mod=fitted.model(cell_id)
        q=float(mod.record_rate(r))
        a=(1-level)/2
        next_med=float(mod.next_magnitude_quantile(r,.5))
        next_low=float(mod.next_magnitude_quantile(r,a))
        next_high=float(mod.next_magnitude_quantile(r,1-a))
        scale=float(mod.marks.excess_scale(r)); shape=float(mod.marks.shape)
    if not np.isfinite(q) or q<=0: raise ValueError("Nonpositive genuine record rate")
    lo=-np.log1p(-(1-level)/2)/q; hi=-np.log1p(-(1+level)/2)/q
    med=np.log(2)/q
    elapsed=_years(last_record_time,origin)
    out=dict(record_rate=q,elapsed_since_record_years=elapsed,
        wait_mean_years=1/q,wait_median_years=med,wait_lower_years=lo,wait_upper_years=hi,
        total_gap_median_years=elapsed+med,conditional_level=level,
        conditional_median_date=_date(origin,med),conditional_lower_date=_date(origin,lo),
        conditional_upper_date=_date(origin,hi),next_magnitude_median=next_med,
        next_magnitude_lower=next_low,next_magnitude_upper=next_high,
        conditional_magnitude_scale=scale,conditional_magnitude_shape=shape)
    for h in horizons: out[f"p_new_record_{h:g}y"]=float(-np.expm1(-q*h))
    return out

def _validate_config(models,horizons,level):
    if not models or len(set(models))!=len(models): raise ValueError("provide unique nonempty models")
    if not horizons or any(not np.isfinite(h) or h<=0 for h in horizons) or len(set(horizons))!=len(horizons):
        raise ValueError("horizons must be positive, unique finite numbers")
    if not 0<level<1: raise ValueError("level must be between 0 and 1")

def forecast_next_records(data,edges=(),*,models=MODELS,shape=0.,level=.9,horizons=(1,5,10),fit_options=None):
    """Forecast residual time after the catalogue cutoff, only for existing records.

    Exact quantiles are conditional plug-ins, not calibrated earthquake dates.
    The empirical baseline does not provide a magnitude distribution.
    """
    _validate_config(models,horizons,level)
    fitted=_fit_models(data,edges,models,shape,fit_options)
    out=[]
    for s in data.summary.itertuples(index=False):
        if not s.n_records: continue
        row=dict(cell_id=s.cell_id,forecast_origin=data.end,current_record=s.current_record,
                 last_record_time=s.last_record_time,n_events=s.n_events,n_records=s.n_records,
                 n_completed_intervals=s.n_records-1)
        for name,model in fitted.items():
            out.append(dict(row,model=name,**_predict(model,s.cell_id,s.current_record,data.end,s.last_record_time,level,horizons)))
    return pd.DataFrame(out)

def rolling_record_backtest(events,*,cells,edges=(),start,cutoff,end,threshold,
                            models=MODELS,shape=0.,level=.9,horizons=(1,5,10),
                            fit_options=None):
    """Fixed-partition, landmark + sequential record-origin held-out forecasts.

    Partition/cells must be constructed from data STRICTLY before cutoff.
    Each model is re-estimated on observations available at the corresponding
    forecast origin. Origin at a record includes that timestamp's event batch.
    Same-timestamp records are collapsed to the last record for evaluation.
    If no record exists at the initial landmark, wait until the first is observed
    before starting forecasts; first exceedances are never prediction targets.
    """
    _validate_config(models,horizons,level)
    cut,stop=utc(cutoff),utc(end)
    if not utc(start)<cut<stop: raise ValueError("start < cutoff < end required")
    full=extract_records(events,start=start,end=stop,threshold=threshold,cells=cells)
    plans=[]
    for cid,g in full.records.groupby("cell_id",sort=False):
        g=g.drop_duplicates("time",keep="last").sort_values("time")
        earlier=g[g.time<cut]; later=g[g.time>=cut]
        recent=earlier.iloc[-1] if not earlier.empty else None
        if recent is not None:
            nxt=later.iloc[0] if not later.empty else None
            plans.append((cid,cut,False,recent,nxt))
        for i in range(len(later)):
            current=later.iloc[i]
            nxt=later.iloc[i+1] if i+1<len(later) else None
            plans.append((cid,current.time,True,current,nxt))
    if not plans: raise ValueError("No genuine record risk intervals in evaluation")
    plans.sort(key=lambda t:(t[1],t[2],t[0]))
    out=[]; cached_key=None; fitted=None; train=None
    for cid,origin,after_record,current,nxt in plans:
        key=(origin,after_record)
        if key!=cached_key:
            # For record-origin forecasts, include all events at that timestamp.
            train_end=origin+pd.Timedelta(1,unit="ns") if after_record else origin
            train=extract_records(full.events,start=start,end=train_end,threshold=threshold,cells=cells)
            fitted=_fit_models(train,edges,models,shape,fit_options)
            cached_key=key
        s=train.summary.set_index("cell_id").loc[cid]
        if s.n_records==0 or s.current_record!=current.mag:
            raise RuntimeError("Risk set does not match information available at origin")
        observed=nxt is not None
        actual_time=nxt.time if observed else stop
        duration=_years(origin,actual_time)
        if duration<0: raise RuntimeError("negative evaluation duration")
        base=dict(cell_id=cid,origin_type="after_record" if after_record else "landmark",
                  forecast_origin=origin,last_record_time=current.time,current_record=float(current.mag),
                  observed_next_record_time=nxt.time if observed else pd.NaT,
                  observed_next_magnitude=float(nxt.mag) if observed else np.nan,
                  followup_years=_years(origin,stop),duration_years=duration,
                  event_observed=observed,train_events=int(len(train.events)),
                  train_records=int(len(train.records)),train_end=train.end)
        for name,model in fitted.items():
            x=_predict(model,cid,float(current.mag),origin,current.time,level,horizons)
            q=x["record_rate"]
            survival_nll=q*duration-(np.log(q) if observed else 0.)
            conditional_mark_nll=np.nan
            if observed and np.isfinite(x["conditional_magnitude_scale"]):
                conditional_mark_nll=-float(genpareto.logpdf(float(nxt.mag)-current.mag,x["conditional_magnitude_shape"],
                                                             scale=x["conditional_magnitude_scale"]))
            joint_nll=(survival_nll+conditional_mark_nll) if observed else survival_nll
            if name=="pooled_wait": joint_nll=np.nan
            out.append(dict(base,model=name,**x,survival_nll=survival_nll,
                            conditional_mark_nll=conditional_mark_nll,joint_nll=joint_nll))
    return pd.DataFrame(out)

def score_waiting_predictions(predictions,*,horizons=(1,5,10)):
    """Censor-aware time NLL and Brier on administratively complete fixed horizons.

    Completed-only absolute errors and interval coverage are descriptive and
    selection-biased under censoring. All censoring contributes to time NLL.
    """
    rows=[]
    for model,g in predictions.groupby("model",sort=False):
        for origin,part in [("all",g),("landmark",g[g.origin_type=="landmark"]),
                            ("after_record",g[g.origin_type=="after_record"])]:
            if part.empty: continue
            e=part[part.event_observed]; err=e.wait_median_years-e.duration_years
            row=dict(model=model,origin_type=origin,n_forecasts=len(part),n_observed=len(e),
                     n_censored=len(part)-len(e),mean_survival_nll=float(part.survival_nll.mean()),
                     mean_joint_nll=float(part.joint_nll.mean()) if part.joint_nll.notna().any() else np.nan,
                     observed_only_mae_years=float(err.abs().mean()) if len(e) else np.nan,
                     observed_only_rmse_years=float(np.sqrt((err**2).mean())) if len(e) else np.nan,
                     observed_only_median_ae_years=float(err.abs().median()) if len(e) else np.nan,
                     observed_only_interval_coverage=float(e.duration_years.between(e.wait_lower_years,e.wait_upper_years).mean()) if len(e) else np.nan)
            for h in horizons:
                eligible=part[part.followup_years>=h]
                y=(eligible.event_observed & (eligible.duration_years<=h)).astype(float)
                p=eligible[f"p_new_record_{h:g}y"]
                row[f"n_{h:g}y"]=len(eligible)
                row[f"brier_{h:g}y"]=float(((p-y)**2).mean()) if len(eligible) else np.nan
                row[f"expected_{h:g}y"]=float(p.sum()) if len(eligible) else np.nan
                row[f"observed_{h:g}y"]=int(y.sum()) if len(eligible) else np.nan
            rows.append(row)
    return pd.DataFrame(rows)
