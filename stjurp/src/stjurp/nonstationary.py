"""Exact deterministic piecewise-constant rate forecasts with stationary marks."""
from dataclasses import dataclass
import numpy as np
from .distributions import GPD

@dataclass
class PiecewiseRate:
    edges: np.ndarray
    rates: np.ndarray
    marks: GPD
    def __post_init__(self):
        self.edges=np.asarray(self.edges,float); self.rates=np.asarray(self.rates,float)
        if self.edges.ndim!=1 or self.rates.ndim!=1 or len(self.edges)!=len(self.rates)+1 or not len(self.rates):
            raise ValueError("edges must contain len(rates)+1 times")
        if not np.isfinite(self.edges).all() or self.edges[0]!=0 or np.any(np.diff(self.edges)<=0) or not np.isfinite(self.rates).all() or np.any(self.rates<0):
            raise ValueError("edges must increase from zero; finite nonnegative rates")
    def integrated_rate(self,h):
        if not np.isfinite(h) or h<0 or h>self.edges[-1]: raise ValueError("h outside supplied rate schedule")
        return float(np.dot(self.rates,np.clip(h-self.edges[:-1],0,np.diff(self.edges))))
    def waiting_cdf(self,r,h):
        self.marks.excess_scale(r)
        return float(-np.expm1(-self.marks.sf(r)*self.integrated_rate(h)))
    def joint_probability(self,r,m,h):
        if not np.isfinite(m): raise ValueError("m must be finite")
        return float(self.marks.next_record(r).sf(max(r,m))*self.waiting_cdf(r,h))
    def any_exceedance_probability(self,m,h):
        if m<self.marks.threshold or not np.isfinite(m): raise ValueError("m below threshold or invalid")
        return float(-np.expm1(-self.marks.sf(m)*self.integrated_rate(h)))
