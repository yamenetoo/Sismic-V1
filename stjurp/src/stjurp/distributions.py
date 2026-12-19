"""Threshold excess distribution and exact conditional upper-record forecasts."""
from dataclasses import dataclass
import numpy as np
from scipy.stats import genpareto

@dataclass(frozen=True)
class GPD:
    """Continuous distribution of magnitudes X > threshold, not raw excesses."""
    threshold: float
    scale: float
    shape: float = 0.0

    def __post_init__(self):
        if not np.isfinite([self.threshold, self.scale, self.shape]).all() or self.scale <= 0:
            raise ValueError("GPD parameters must be finite and scale > 0")

    @property
    def endpoint(self):
        return self.threshold-self.scale/self.shape if self.shape < 0 else np.inf

    def logsf(self, x):
        return genpareto.logsf(np.asarray(x)-self.threshold, self.shape, scale=self.scale)

    def sf(self, x):
        return np.exp(self.logsf(x))

    def logpdf(self, x):
        return genpareto.logpdf(np.asarray(x)-self.threshold, self.shape, scale=self.scale)

    def pdf(self, x):
        return np.exp(self.logpdf(x))

    def ppf(self, p):
        return self.threshold+genpareto.ppf(p, self.shape, scale=self.scale)

    def excess_scale(self, record):
        if not np.isfinite(record) or record < self.threshold or record >= self.endpoint:
            raise ValueError("record must lie in the GPD support")
        return self.scale+self.shape*(record-self.threshold)

    def next_record(self, record):
        return GPD(float(record), self.excess_scale(record), self.shape)

@dataclass(frozen=True)
class RecordModel:
    """Stationary, independently marked Poisson model; time measured in years."""
    rate: float
    marks: GPD

    def __post_init__(self):
        if not np.isfinite(self.rate) or self.rate <= 0:
            raise ValueError("rate must be finite and positive")

    def record_rate(self, r):
        self.marks.excess_scale(r)
        return self.rate*float(self.marks.sf(r))

    def record_count_pmf(self,r,k):
        """Geometric P(K=k) where the successful event is counted (k=1,2,...)."""
        from scipy.stats import geom
        return geom.pmf(k,self.record_rate(r)/self.rate)

    def expected_events_to_record(self,r):
        return self.rate/self.record_rate(r)

    def waiting_sf(self, r, years):
        t=np.asarray(years, dtype=float)
        if np.any(t<0) or np.any(~np.isfinite(t)): raise ValueError("finite nonnegative years required")
        return np.exp(-self.record_rate(r)*t)

    def waiting_cdf(self, r, years):
        t=np.asarray(years,dtype=float)
        if np.any(t<0) or np.any(~np.isfinite(t)): raise ValueError("finite nonnegative years required")
        return -np.expm1(-self.record_rate(r)*t)

    def waiting_quantile(self, r, p):
        p=np.asarray(p,dtype=float)
        if np.any(~np.isfinite(p)) or np.any((p<0)|(p>1)): raise ValueError("probability must be in [0,1]")
        with np.errstate(divide="ignore"): return -np.log1p(-p)/self.record_rate(r)

    def expected_wait(self, r):
        q=self.record_rate(r)
        return 1/q if q>0 else np.inf

    def next_magnitude_quantile(self,r,p):
        p=np.asarray(p,dtype=float)
        if np.any(~np.isfinite(p)) or np.any((p<0)|(p>1)): raise ValueError("probability must be in [0,1]")
        return self.marks.next_record(r).ppf(p)

    def expected_next_magnitude(self,r):
        scale=self.marks.excess_scale(r)
        return r+scale/(1-self.marks.shape) if self.marks.shape<1 else np.inf

    def joint_probability(self,r,m,years):
        """P(next record > m AND it occurs within years), not any exceedance."""
        if not np.isfinite(m): raise ValueError("m must be finite")
        cond=self.marks.next_record(r).sf(max(m,r))
        return float(cond*self.waiting_cdf(r,years))

    def any_exceedance_probability(self,m,years):
        """P(any event > m in the horizon). Valid only for m >= threshold."""
        if not np.isfinite(m) or m<self.marks.threshold or not np.isfinite(years) or years<0:
            raise ValueError("m must be >= threshold and years finite nonnegative")
        return float(-np.expm1(-self.rate*self.marks.sf(m)*years))

    def joint_logpdf(self,r,x,w):
        q=self.record_rate(r)
        x,w=np.broadcast_arrays(np.asarray(x),np.asarray(w))
        return np.where((x>r)&(w>=0), np.log(self.rate)+self.marks.logpdf(x)-q*w,-np.inf)

    def log_survival(self,r,w):
        if not np.isfinite(w) or w<0: raise ValueError("invalid waiting time")
        return -self.record_rate(r)*w

    def sample_next(self,r,size=1,seed=None):
        rng=np.random.default_rng(seed)
        return (self.marks.next_record(r).ppf(rng.random(size)),
                rng.exponential(self.expected_wait(r),size))

    def forecast(self,r,horizon_years,target_magnitude=None,level=0.9):
        """Plug-in predictions from the forecast origin, conditional on r."""
        if not 0<level<1: raise ValueError("level must be strictly between zero and one")
        m=r if target_magnitude is None else float(target_magnitude)
        if m<self.marks.threshold: raise ValueError("target magnitude below model threshold")
        a=(1-level)/2
        q=self.record_rate(r)
        if q<=0: raise ValueError("record exceedance rate underflows; prediction unavailable")
        return dict(current_record=r,target_magnitude=m,horizon_years=horizon_years,
                    record_rate=q,p_next_record=float(self.waiting_cdf(r,horizon_years)),
                    p_next_record_above_target=self.joint_probability(r,m,horizon_years),
                    p_any_event_above_target=self.any_exceedance_probability(m,horizon_years),
                    wait_mean_years=self.expected_wait(r),
                    wait_median_years=float(self.waiting_quantile(r,.5)),
                    wait_lower_years=float(self.waiting_quantile(r,a)),
                    wait_upper_years=float(self.waiting_quantile(r,1-a)),
                    next_magnitude_mean=self.expected_next_magnitude(r),
                    next_magnitude_median=float(self.next_magnitude_quantile(r,.5)),
                    next_magnitude_lower=float(self.next_magnitude_quantile(r,a)),
                    next_magnitude_upper=float(self.next_magnitude_quantile(r,1-a)),
                    prediction_interval_level=level)
