"""Diagnostic figures about actual upper records and conditional waiting times."""
from pathlib import Path
import numpy as np
import pandas as pd

def plot_record_sequences(records,forecast,data_start,data_end,out,*,method,formats=("png",)):
    import matplotlib.pyplot as plt
    import matplotlib.dates as mdates
    from .cartography import _save
    groups=list(records.groupby("cell_id",sort=False)); n=len(groups); cols=min(4,n)
    rows=int(np.ceil(n/cols))
    fig,axes=plt.subplots(rows,cols,figsize=(3.6*cols,2.7*rows),squeeze=False,layout="constrained")
    fc=forecast.set_index("cell_id")
    for ax,(rid,g) in zip(axes.ravel(),groups):
        t=pd.to_datetime(g.time,utc=True); m=g.mag.to_numpy(float)
        ax.step(list(t)+[data_end],list(m)+[m[-1]],where="post",color="#a12b35",linewidth=1.6)
        ax.scatter(t,m,s=21,color="#a12b35",zorder=3)
        ax.axvline(data_end,color="#888",linestyle=":",linewidth=1)
        ax.set_xlim(data_start,data_end+pd.Timedelta(days=140))
        ax.xaxis.set_major_locator(mdates.YearLocator(10))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
        ax.set_title(f"{rid}  |  {len(g)} records",fontsize=10)
        ax.set_ylim(min(4.5,m.min()-.2),max(8,m.max()+.2))
        ax.grid(alpha=.22); ax.tick_params(labelsize=8)
    for ax in axes.ravel()[n:]: ax.set_visible(False)
    fig.suptitle(f"{method.upper()}: actual successive strict upper records",fontsize=15,fontweight="bold")
    fig.supxlabel("Time (UTC); line after last point denotes right-censored record spell, not a new earthquake.",fontsize=9)
    fig.supylabel("Reported magnitude",fontsize=10)
    return _save(fig,out,160,formats)

def plot_wait_intervals(forecast,out,*,method,formats=("png",)):
    import matplotlib.pyplot as plt
    from .cartography import _save
    g=forecast.sort_values("wait_median_years",ascending=False).reset_index(drop=True)
    y=np.arange(len(g))
    fig,ax=plt.subplots(figsize=(9,max(4,len(g)*.32+2)),layout="constrained")
    med=g.wait_median_years.to_numpy(); lo=g.wait_lower_years.to_numpy(); hi=g.wait_upper_years.to_numpy()
    ax.errorbar(med,y,xerr=[med-lo,hi-med],fmt="o",color="#12678a",ecolor="#a0bccb",capsize=3)
    ax.set_yticks(y,g.cell_id); ax.set_xscale("log"); ax.grid(axis="x",alpha=.22)
    ax.set_xlabel("Residual waiting time after catalogue cutoff (years, log scale)")
    ax.set_title(f"{method.upper()}: next upper-record waiting time",fontsize=15,fontweight="bold")
    fig.supxlabel("Dot: conditional median; line: conditional prediction interval (parameter uncertainty not included).",fontsize=9)
    return _save(fig,out,170,formats)

def plot_backtest_waits(predictions,out,*,formats=("png",)):
    import matplotlib.pyplot as plt
    from .cartography import _save
    methods=list(predictions.partition.unique())
    fig,axes=plt.subplots(1,len(methods),figsize=(5*len(methods),4.8),layout="constrained",squeeze=False)
    for ax,method in zip(axes[0],methods):
        p=predictions[(predictions.partition==method)&(predictions.model=="record_transitions")].copy()
        e=p[p.event_observed]; c=p[~p.event_observed]
        minimum=max(1e-4,min(p.duration_years.clip(lower=1e-4).min(),p.wait_median_years.min())*.7)
        maximum=max(p.duration_years.max(),p.wait_median_years.max())*1.35
        ax.plot([minimum,maximum],[minimum,maximum],color="#777",linestyle="--",linewidth=1)
        ax.scatter(e.duration_years.clip(lower=1e-4),e.wait_median_years,label="Completed",color="#176786",s=35)
        ax.scatter(c.duration_years.clip(lower=1e-4),c.wait_median_years,label="Right-censored",color="#db8e34",marker=">",s=37)
        ax.set(xscale="log",yscale="log",xlim=(minimum,maximum),ylim=(minimum,maximum),
               xlabel="Observed wait / censoring lower bound (years)",ylabel="Predicted median wait (years)")
        ax.set_title(f"{method.upper()} | {len(e)} events, {len(c)} censored",fontsize=11,fontweight="bold")
        ax.grid(alpha=.2); ax.legend(fontsize=8)
    fig.suptitle("Rolling forecasts of genuine next upper-record waiting times",fontsize=15,fontweight="bold")
    fig.supxlabel("Right-facing markers indicate lower bounds, not completed waits; comparisons across partitions have different targets.",fontsize=9)
    return _save(fig,out,170,formats)
