import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad
from stjurp import *

@pytest.mark.parametrize("shape",[-.2,0,.2])
def test_gpd_records(shape):
    g=GPD(4,.6,shape); m=RecordModel(3,g); r=5.
    nextg=g.next_record(r); x=nextg.ppf(.8)
    assert np.isclose(g.sf(x)/g.sf(r),.2)
    assert np.isclose(m.joint_probability(r,x,2),.2*m.waiting_cdf(r,2))
    assert np.isclose(m.waiting_cdf(r,m.waiting_quantile(r,.5)),.5)
    assert np.isclose(quad(lambda t:np.exp(m.joint_logpdf(r,x,t)),0,np.inf)[0],nextg.pdf(x))
    assert m.any_exceedance_probability(x,2)>=m.joint_probability(r,x,2)

def test_record_extraction_ties_and_censor():
    df=pd.DataFrame({"cell_id":["a"]*6,"time":pd.date_range("2020-01-01",periods=6),"mag":[4,5,5,4.9,6,3]})
    data=extract_records(df,start="2020-01-01",end="2021-01-01",threshold=4)
    assert data.records.mag.tolist()==[5,6]
    assert data.records.events_to_record.tolist()==[1,3]
    assert data.summary.n_events.iloc[0]==4
    assert data.summary.censored_years.iloc[0]>0

def test_missing_and_empty():
    df=pd.DataFrame({"cell_id":["a"],"time":["2020-02-01"],"mag":[np.nan]})
    with pytest.raises(ValueError): extract_records(df,start="2020",end="2021",threshold=4)
    with pytest.warns(UserWarning):
        d=extract_records(df,start="2020",end="2021",threshold=4,missing="drop",cells=pd.DataFrame({"cell_id":["a","b"]}))
    assert d.summary.n_events.sum()==0 and len(d.summary)==2

def test_unpenalized_full_mle_exponential():
    df=pd.DataFrame({"cell_id":["a"]*4,"time":pd.date_range("2020-01-01",periods=4),"mag":[4.2,4.4,5.,4.8]})
    d=extract_records(df,start="2020",end="2021",threshold=4)
    fit=fit_cell(d)
    m=fit.model("a")
    assert np.isclose(m.rate,4/d.exposure_years,rtol=1e-5)
    assert np.isclose(m.marks.scale,.6,rtol=1e-5)

def test_record_mle_rate_profile():
    df=pd.DataFrame({"cell_id":["a"]*6,"time":pd.date_range("2020-01-01",periods=6,freq="30D"),"mag":[4.1,4.5,4.3,4.8,5.1,4.7]})
    d=extract_records(df,start="2020",end="2022",threshold=4)
    fit=fit_cell(d,likelihood="record")
    m=fit.model("a"); s=d.summary.iloc[0]
    risk=np.dot(m.marks.sf(d.records.previous_record),d.records.wait_years)+m.marks.sf(s.current_record)*s.censored_years
    assert np.isclose(m.rate,len(d.records)/risk,rtol=1e-4)
    assert np.isfinite(record_loglikelihood(d,fit).log_likelihood).all()

@pytest.mark.parametrize("shape",[-.2,0,.2])
@pytest.mark.parametrize("likelihood",["full","record"])
def test_spatial_pooling(shape,likelihood):
    mods={"a":RecordModel(10,GPD(4,.5,shape)),"b":RecordModel(6,GPD(4,.7,shape))}
    events=simulate_catalogue(mods,start="2000",end="2010",seed=2)
    cells=pd.DataFrame({"cell_id":["a","b","empty"],"area_km2":[100,100,30]})
    d=extract_records(events,start="2000",end="2010",threshold=4,cells=cells)
    fit=fit_spatial(d,[("a","b"),("b","empty")],shape=shape,likelihood=likelihood)
    assert fit.converged
    assert (fit.parameters.rate>0).all()
    f=fit.forecast(5,5)
    assert f.p_next_record.between(0,1).all()
    assert f.p_next_record_above_target.between(0,1).all()
    assert bool(f.loc[f.cell_id=="empty","is_first_exceedance"].iloc[0])
    assert len(record_pivots(d,fit))==len(d.records)

def test_pooled_shape_estimation():
    events=simulate_catalogue({"a":RecordModel(40,GPD(4,.5,.1))},start="2000",end="2010",seed=12)
    d=extract_records(events,start="2000",end="2010",threshold=4)
    f=fit_spatial(d,shape=None)
    assert -.45<=f.parameters["shape"].iloc[0]<=.8

def test_piecewise_rate():
    g=GPD(4,.7,0); p=PiecewiseRate([0,2,5],[2,4],g)
    assert p.integrated_rate(3)==8
    assert np.isclose(p.waiting_cdf(5,3),1-np.exp(-8*g.sf(5)))
    with pytest.raises(ValueError): p.waiting_cdf(5,6)

def test_temporal_backtest():
    e=simulate_catalogue({"a":RecordModel(6,GPD(4,.5)),"b":RecordModel(6,GPD(4,.6))},start="2000",end="2020")
    cells=pd.DataFrame({"cell_id":["a","b","empty"]})
    table,stats,fit=temporal_backtest(e,cells=cells,edges=[("a","b"),("b","empty")],start="2000",cutoff="2010",end="2020",threshold=4)
    assert len(table)==3 and 0<=stats["brier"]<=1 and np.isfinite(stats["mean_joint_log_score"])
    assert "observed_magnitude" in table

def test_invalid_parameters():
    with pytest.raises(ValueError): GPD(4,0)
    with pytest.raises(ValueError): RecordModel(0,GPD(4,1))
    with pytest.raises(ValueError): RecordModel(1,GPD(4,1,-.2)).record_rate(9)

def test_vector_forecasts_match_scalar_and_geometric():
    models={"a":RecordModel(10,GPD(4,.5,.1)),"b":RecordModel(5,GPD(4,.6,.1))}
    events=simulate_catalogue(models,start="2000",end="2005",seed=3)
    d=extract_records(events,start="2000",end="2005",threshold=4)
    f=fit_spatial(d,[("a","b")],shape=.1)
    vector=f.forecast(5,6)
    for row in vector.itertuples(index=False):
        m=f.model(row.cell_id); scalar=m.forecast(row.current_record,5,6)
        for key in ["record_rate","p_next_record","p_next_record_above_target","p_any_event_above_target","wait_mean_years","next_magnitude_median"]:
            assert np.isclose(getattr(row,key),scalar[key])
        p=m.record_rate(row.current_record)/m.rate
        assert np.isclose(m.record_count_pmf(row.current_record,1),p)
        assert np.isclose(m.expected_events_to_record(row.current_record),1/p)
