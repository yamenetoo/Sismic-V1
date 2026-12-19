"""Penalized maximum likelihood with a graph-based spatial pooling model."""
from dataclasses import dataclass
from functools import cached_property
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import genpareto
from .distributions import GPD, RecordModel
from .records import RecordDataset

@dataclass
class FitResult:
    parameters: pd.DataFrame
    threshold: float
    likelihood: str
    converged: bool
    objective: float
    message: str
    iterations: int

    @cached_property
    def _index(self):
        return self.parameters.set_index("cell_id")

    def model(self,cell_id):
        row=self._index.loc[str(cell_id)]
        return RecordModel(float(row.rate),GPD(self.threshold,float(row.scale),float(row["shape"])))

    def forecast(self,horizon_years,target_magnitude=None,level=.9):
        if not np.isfinite(horizon_years) or horizon_years<0 or not 0<level<1:
            raise ValueError("valid nonnegative horizon and 0 < level < 1 required")
        p=self.parameters
        r=p.current_record.to_numpy(float); rate=p.rate.to_numpy(float)
        scale=p.scale.to_numpy(float); xi=p["shape"].to_numpy(float)
        target=r if target_magnitude is None else np.full(len(p),float(target_magnitude))
        if not np.isfinite(target).all() or np.any(target<self.threshold):
            raise ValueError("target must be finite and at least threshold")
        excess_scale=scale+xi*(r-self.threshold)
        log_s=genpareto.logsf(r-self.threshold,xi,scale=scale)
        log_q=np.log(rate)+log_s
        q=np.exp(log_q)
        if np.any(q<=0) or np.any(excess_scale<=0):
            raise ValueError("invalid or numerically zero record rate")
        p_record=-np.expm1(-q*horizon_years)
        p_joint=genpareto.sf(np.maximum(target,r)-r,xi,scale=excess_scale)*p_record
        p_any=-np.expm1(-rate*genpareto.sf(target-self.threshold,xi,scale=scale)*horizon_years)
        a=(1-level)/2
        wq=lambda prob:-np.log1p(-prob)/q
        rq=lambda prob:r+genpareto.ppf(prob,xi,scale=excess_scale)
        return pd.DataFrame(dict(cell_id=p.cell_id,n_events=p.n_events,n_records=p.n_records,
            is_first_exceedance=p.n_records==0,rate=rate,scale=scale,shape=xi,current_record=r,
            last_record_time=p.last_record_time,target_magnitude=target,horizon_years=horizon_years,
            record_rate=q,p_next_record=p_record,p_next_record_above_target=p_joint,
            p_any_event_above_target=p_any,wait_mean_years=1/q,wait_median_years=wq(.5),
            wait_lower_years=wq(a),wait_upper_years=wq(1-a),next_magnitude_mean=r+excess_scale/(1-xi),
            next_magnitude_median=rq(.5),next_magnitude_lower=rq(a),next_magnitude_upper=rq(1-a),
            prediction_interval_level=level))

def _gpd_ll_grad(y,logs,shape):
    """Log density and derivative w.r.t. log scale for excess y."""
    z=y*np.exp(-logs); a=1+shape*z
    if np.any(a<=0): raise FloatingPointError("outside GPD support")
    if abs(shape)<1e-8: return -logs-z,-1+z
    return -logs-(1+1/shape)*np.log1p(shape*z),-1+(1+shape)*z/a

def _sf_grad(y,logs,shape):
    z=y*np.exp(-logs); a=1+shape*z
    if np.any(a<=0): raise FloatingPointError("outside GPD support")
    s=np.exp(-z) if abs(shape)<1e-8 else np.exp(-np.log1p(shape*z)/shape)
    return s,s*z/a

def _edges(ids,edges):
    index={k:i for i,k in enumerate(ids)}
    unique=set()
    for a,b in edges:
        if str(a) not in index or str(b) not in index: raise ValueError(f"unknown edge {(a,b)}")
        i,j=index[str(a)],index[str(b)]
        if i!=j: unique.add((min(i,j),max(i,j)))
    arr=np.array(sorted(unique),dtype=int).reshape(-1,2)
    return arr[:,0],arr[:,1]

def fit_spatial(data:RecordDataset,edges=(),*,shape=0.,likelihood="full",
                rate_smooth=1.,scale_smooth=1.,ridge=1.,maxiter=500,strict=True):
    """Graph-penalized likelihood with shared fixed shape or pooled full-mark plug-in.

    likelihood='full': all eligible marks and times/counts.
    likelihood='record': record marks including threshold-to-first, waiting times, right censoring.
    likelihood='record_transitions': condition on the first observed record; use genuine later records and final right censoring only.
    Do not combine the two likelihoods (same events).
    Penalties on log(rate/area), log(scale); global ridge anchors disconnected/empty cells.
    Shape=None estimates a common GPD shape from full eligible marks, restricted to [-0.45,0.8].
    This is not a Bayesian posterior; intervals are conditional plug-in.
    """
    if likelihood not in {"full","record","record_transitions"}: raise ValueError("likelihood must be full, record or record_transitions")
    if any(not np.isfinite(v) or v<0 for v in (rate_smooth,scale_smooth,ridge)): raise ValueError("nonnegative finite penalties required")
    s=data.summary.reset_index(drop=True).copy(); ids=s.cell_id.astype(str).tolist(); n=len(s)
    if n==0 or data.events.empty: raise ValueError("at least one eligible event needed")
    if ridge==0 and (s.n_events==0).any(): raise ValueError("empty cells require positive ridge")
    index={k:i for i,k in enumerate(ids)}
    exposure=s.exposure_years.to_numpy(float); area=s.area_km2.to_numpy(float)
    obs=data.events.mag.to_numpy(float)-data.threshold
    if shape is None:
        if likelihood!="full": raise ValueError("shape=None uses full marks; supply a fixed shape for record-only inference")
        if len(obs)<20: raise ValueError("at least 20 eligible events required to estimate shared shape")
        base=max(np.mean(obs),1e-8); ymax=obs.max()
        def pooled(p):
            k=p[0]; scale=max(0.,-k*ymax)*(1+1e-8)+np.exp(p[1])
            ll=genpareto.logpdf(obs,k,scale=scale)
            return -ll.sum() if np.isfinite(ll).all() else 1e100
        opt=minimize(pooled,[0.,np.log(base)],method="L-BFGS-B",bounds=[(-.45,.8),(np.log(base)-12,np.log(base)+12)])
        if not opt.success: raise RuntimeError("shared shape fit failed: "+str(opt.message))
        shape=float(opt.x[0])
    shape=float(shape)
    if not np.isfinite(shape) or not -.45<=shape<=.8: raise ValueError("shape restricted to [-0.45,0.8] in fitter")
    marks=data.events if likelihood=="full" else data.records
    conditional=likelihood=="record_transitions"
    if conditional: marks=marks.loc[~marks.is_first_record].copy()
    if marks.empty: raise ValueError("No complete genuine record transitions available for this likelihood")
    ix=marks.cell_id.map(index).to_numpy(int)
    y=marks.mag.to_numpy(float)-data.threshold
    count=np.bincount(ix,minlength=n)
    if likelihood!="full":
        ri=marks.cell_id.map(index).to_numpy(int)
        risk_cells=np.flatnonzero(s.n_records.to_numpy()>0) if conditional else np.arange(n)
        at_risk_idx=np.concatenate([ri,risk_cells])
        risk_mag=np.concatenate([marks.previous_record.to_numpy(float),s.current_record.to_numpy(float)[risk_cells]])-data.threshold
        risk_time=np.concatenate([marks.wait_years.to_numpy(float),s.censored_years.to_numpy(float)[risk_cells]])
    # Anchor from training data; empirical regularisation rather than posterior.
    scale0=max(float(np.mean(y))*(1-shape),1e-6)
    if shape<0: scale0=max(scale0,-shape*float(y.max())*1.001)
    if likelihood!="full":
        sf0=genpareto.sf(risk_mag,shape,scale=scale0)
        exposure_weighted=float(np.dot(area[at_risk_idx],sf0*risk_time))
        if exposure_weighted<=0: raise ValueError("No positive time at risk for record likelihood")
        density0=len(y)/exposure_weighted
    else: density0=len(y)/float(np.dot(area,exposure))
    base_r=np.log(density0); base_s=np.log(scale0)
    a,b=_edges(ids,edges)
    log_area=np.log(area)
    lower_s=np.full(n,base_s-12.)
    if shape<0:
        local_max=np.zeros(n); np.maximum.at(local_max,ix,y)
        floor=-shape*local_max*(1+1e-8)
        lower_s=np.maximum(lower_s,np.log(np.maximum(floor,1e-300)))
    upper_s=np.maximum(base_s+12,lower_s+1.)
    bounds=list(zip(np.full(n,base_r-20),np.full(n,base_r+20)))+list(zip(lower_s,upper_s))
    initial=np.r_[np.full(n,base_r),np.maximum(base_s,lower_s+1e-6)]
    def objective(p):
        lr=p[:n]; ls=p[n:]; rate=np.exp(lr+log_area)
        ld,dld=_gpd_ll_grad(y,ls[ix],shape)
        val=np.dot(count,lr+log_area)+ld.sum()
        grad_s=np.bincount(ix,weights=dld,minlength=n)
        if likelihood!="full":
            sf,dsf=_sf_grad(risk_mag,ls[at_risk_idx],shape)
            risk=np.bincount(at_risk_idx,weights=sf*risk_time,minlength=n)
            drisk=np.bincount(at_risk_idx,weights=dsf*risk_time,minlength=n)
            grad_s-=rate*drisk
        else: risk=exposure
        val-=np.dot(rate,risk); grad_r=count-rate*risk
        penalty=0.
        for arr,grad,base,smooth in ((lr,grad_r,base_r,rate_smooth),(ls,grad_s,base_s,scale_smooth)):
            d=arr-base; penalty+=.5*ridge*np.dot(d,d); grad-=ridge*d
            diff=arr[a]-arr[b]
            penalty+=.5*smooth*np.dot(diff,diff)
            np.add.at(grad,a,-smooth*diff); np.add.at(grad,b,smooth*diff)
        return float(-val+penalty),-np.r_[grad_r,grad_s]
    opt=minimize(objective,initial,jac=True,method="L-BFGS-B",bounds=bounds,
        options={"maxiter":int(maxiter),"ftol":1e-10,"gtol":1e-6,"maxls":50})
    if strict and not opt.success: raise RuntimeError("model fit did not converge: "+str(opt.message))
    s["rate"]=np.exp(opt.x[:n]+log_area); s["scale"]=np.exp(opt.x[n:]); s["shape"]=shape
    s["fit_kind"]="graph_penalized" if any(v>0 for v in (ridge,rate_smooth,scale_smooth)) else "unpenalized"
    return FitResult(s,data.threshold,likelihood,bool(opt.success),float(opt.fun),str(opt.message),int(opt.nit))

def fit_cell(data:RecordDataset,*,shape=0.,likelihood="full",maxiter=500):
    """Unpenalized reference fit for exactly one cell, with at least 3 marks used."""
    if len(data.summary)!=1: raise ValueError("fit_cell expects one cell")
    n=len(data.events) if likelihood=="full" else int((~data.records.is_first_record).sum()) if likelihood=="record_transitions" else len(data.records)
    if n<3: raise ValueError("at least three marks required for unpenalized fit")
    return fit_spatial(data,shape=shape,likelihood=likelihood,rate_smooth=0,scale_smooth=0,ridge=0,maxiter=maxiter)

def record_loglikelihood(data:RecordDataset,fit:FitResult):
    """Unpenalized joint log likelihood of records with right censoring, by cell."""
    out=[]
    for row in data.summary.itertuples(index=False):
        mod=fit.model(row.cell_id)
        rec=data.records[data.records.cell_id==row.cell_id]
        if fit.likelihood=="record_transitions": rec=rec.loc[~rec.is_first_record]
        ll=float(sum(float(mod.joint_logpdf(x.previous_record,x.mag,x.wait_years)) for x in rec.itertuples(index=False)))
        if fit.likelihood!="record_transitions" or row.n_records>0:
            ll+=mod.log_survival(row.current_record,row.censored_years)
        out.append(dict(cell_id=row.cell_id,log_likelihood=ll))
    return pd.DataFrame(out)
