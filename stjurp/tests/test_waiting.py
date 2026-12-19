import numpy as np
import pandas as pd
import pytest
from stjurp import extract_records,fit_spatial,record_loglikelihood
from stjurp.waiting import observed_record_intervals,forecast_next_records,rolling_record_backtest,score_waiting_predictions

def catalogue():
    return pd.DataFrame({"cell_id":["a"]*7+["b"]*5,
       "time": ["2000-02-01","2001-01-01","2002-01-01","2003-01-01","2006-01-01","2008-01-01","2012-01-01",
                "2000-03-01","2001-06-01","2003-02-01","2007-01-01","2009-01-01"],
       "mag":[4.6,4.9,4.7,5.1,5.4,5.4,5.8,4.6,4.8,5.0,5.4,4.9]})

def test_record_intervals_exclude_first_and_censor():
    d=extract_records(catalogue(),start="2000",end="2015",threshold=4.5)
    x=observed_record_intervals(d)
    assert len(x)==len(d.records)
    assert x.event_observed.sum()==len(d.records)-2
    assert (~x.event_observed).sum()==2
    assert (x.loc[x.event_observed,"next_record"]>x.loc[x.event_observed,"current_record"]).all()
    assert x.loc[~x.event_observed,"next_record_time"].isna().all()

def test_transition_likelihood_profile():
    d=extract_records(catalogue().query("cell_id=='a'"),start="2000",end="2015",threshold=4.5)
    fit=fit_spatial(d,shape=0,likelihood="record_transitions",ridge=0,rate_smooth=0,scale_smooth=0)
    mod=fit.model("a"); s=d.summary.iloc[0]; r=d.records.loc[~d.records.is_first_record]
    risk=np.dot(mod.marks.sf(r.previous_record),r.wait_years)+mod.marks.sf(s.current_record)*s.censored_years
    assert np.isclose(mod.rate,len(r)/risk,rtol=1e-4)
    assert np.isfinite(record_loglikelihood(d,fit).log_likelihood).all()

def test_future_forecasts_residual_and_exclude_empty():
    c=pd.DataFrame({"cell_id":["a","b","empty"],"area_km2":[1.,1.,1.]})
    d=extract_records(catalogue(),start="2000",end="2015",threshold=4.5,cells=c)
    f=forecast_next_records(d,[("a","b")])
    assert len(f)==6 and set(f.cell_id)=={"a","b"}
    assert np.allclose(f.wait_median_years,np.log(2)/f.record_rate)
    assert np.allclose(f.total_gap_median_years,f.elapsed_since_record_years+f.wait_median_years)
    assert f.p_new_record_1y.lt(f.p_new_record_5y).all()
    assert f.wait_lower_years.lt(f.wait_median_years).all()
    assert f.wait_median_years.lt(f.wait_upper_years).all()

def test_rolling_causal_and_censored_scores():
    c=pd.DataFrame({"cell_id":["a","b"],"area_km2":[1.,1.]})
    kwargs=dict(cells=c,edges=[("a","b")],start="2000",cutoff="2005",end="2015",threshold=4.5)
    d=rolling_record_backtest(catalogue(),**kwargs)
    assert d.model.nunique()==3
    q=d[d.model=="record_transitions"]
    assert q.event_observed.sum()==3 and (~q.event_observed).sum()==2
    assert (q.loc[q.event_observed,"observed_next_magnitude"]>q.loc[q.event_observed,"current_record"]).all()
    assert (q.loc[~q.event_observed,"survival_nll"]>=0).all()
    assert (q.train_end<=q.forecast_origin+pd.Timedelta(1,unit="ns")).all()
    s=score_waiting_predictions(d)
    assert s.query("origin_type=='all'").n_censored.eq(2).all()
    # Modify a future held-out record, check all initial predictions unchanged.
    changed=catalogue(); changed.loc[6,"mag"]=8.
    df=rolling_record_backtest(changed,**kwargs)
    first=d.query("origin_type=='landmark'").record_rate.to_numpy()
    second=df.query("origin_type=='landmark'").record_rate.to_numpy()
    assert np.allclose(first,second)

def test_horizon_scores_exclude_short_admin_followup():
    # The observed event at 0.1 year can't make a short-horizon landmark eligible
    # when the predeclared administrative window is under the horizon.
    p=pd.DataFrame(dict(model=["x","x"],origin_type=["landmark","after_record"],
        event_observed=[True,False],duration_years=[.1,2.],followup_years=[.5,2.],
        wait_median_years=[1.,1.],wait_lower_years=[.1,.1],wait_upper_years=[3.,3.],
        survival_nll=[.5,1.],joint_nll=[.5,1.],p_new_record_1y=[.4,.4]))
    s=score_waiting_predictions(p,horizons=(1,)).query("origin_type=='all'").iloc[0]
    assert s.n_1y==1 and s.observed_1y==0 and np.isclose(s.brier_1y,.16)
