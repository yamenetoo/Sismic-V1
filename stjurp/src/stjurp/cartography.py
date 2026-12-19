"""Offline publication-oriented Cartopy maps for ST-JURP model outputs."""
from pathlib import Path
import numpy as np

def _setup():
    try:
        import cartopy.crs as ccrs
        from cartopy.mpl.ticker import LongitudeFormatter, LatitudeFormatter
        import matplotlib.pyplot as plt
        from matplotlib import colors, cm, ticker
    except ImportError as exc:
        raise ImportError("Install stjurp[geo] for Cartopy map exports.") from exc
    return ccrs,plt,colors,cm,ticker,LongitudeFormatter,LatitudeFormatter

def _project(boundary):
    ccrs,*_=_setup()
    b=boundary.to_crs(4326)
    w,s,e,n=b.total_bounds
    if not np.isfinite([w,s,e,n]).all(): raise ValueError("finite boundary bounds required")
    proj=ccrs.LambertConformal(central_longitude=(w+e)/2,central_latitude=(s+n)/2,
                               standard_parallels=(s+(n-s)*.25,s+(n-s)*.75))
    return b,proj,[w-.65,e+.65,s-.65,n+.65]

def _base(ax,b,extent,*,labels=True):
    ccrs,plt,colors,cm,ticker,lonfmt,latfmt=_setup()
    geo=ccrs.PlateCarree()
    ax.set_extent(extent,crs=geo)
    ax.set_facecolor("#f1f5f8")
    ax.add_geometries(b.geometry,geo,facecolor="#e0e5e9",edgecolor="#84919d",linewidth=.65,zorder=1)
    gl=ax.gridlines(crs=geo,draw_labels=labels,linewidth=.45,color="#788691",alpha=.6,linestyle=":")
    gl.top_labels=False; gl.right_labels=False
    gl.xlocator=ticker.MaxNLocator(5); gl.ylocator=ticker.MaxNLocator(5)
    gl.xformatter=lonfmt(); gl.yformatter=latfmt()
    gl.xlabel_style={"size":8}; gl.ylabel_style={"size":8}
    gl.x_inline=False; gl.y_inline=False; gl.rotate_labels=False
    ax.spines["geo"].set_edgecolor("#a5afb8")
    return geo

def _save(fig,path,dpi,formats=("png",)):
    _,plt,*_=_setup()
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    written=[]
    for fmt in formats:
        if fmt not in ("png","pdf","svg"): raise ValueError("map formats must be png, pdf, or svg")
        p=path.with_suffix("."+fmt)
        fig.savefig(p,dpi=dpi,facecolor="white",bbox_inches="tight")
        written.append(p)
    plt.close(fig)
    return written

def plot_partitions(regions,boundary,out,*,title="Spatial regionalization",
                    minimum=50,dpi=180,formats=("png",)):
    """Three projections with distinct colors per region; gray means unassigned."""
    ccrs,plt,*_=_setup(); b,proj,extent=_project(boundary)
    names=list(regions)
    fig,axes=plt.subplots(1,len(names),figsize=(5.4*len(names),5.4),subplot_kw={"projection":proj},
                         layout="constrained",squeeze=False)
    for ax,method in zip(axes[0],names):
        geo=_base(ax,b,extent)
        g=regions[method].to_crs(4326)
        palette=list(plt.get_cmap("tab20").colors)+list(plt.get_cmap("tab20b").colors)+list(plt.get_cmap("tab20c").colors)
        for i,geom in enumerate(g.geometry):
            ax.add_geometries([geom],geo,facecolor=palette[i%len(palette)],edgecolor="#253442",linewidth=.52,zorder=2)
        ax.set_title(f"{method.upper()}  |  {len(g)} regions\n{g.n_events.min()}–{g.n_events.max()} events per region",
                     fontsize=12,fontweight="bold")
    fig.suptitle(f"{title}  •  At least {minimum} events",fontsize=16,fontweight="bold")
    fig.supxlabel("Cartopy Lambert conformal projection | Gray: unassigned | Boundary © OpenStreetMap contributors",
                  fontsize=9)
    return _save(fig,out,dpi,formats)

def plot_metrics(regions,boundary,metrics,out,*,title,dpi=180,formats=("png",),note=""):
    """Rows are statistics, columns are methods; scales are shared across each row.

    Each metric is a dict with column,label,cmap and optional limits/log.
    Missing values are gray. Probabilities use the same fixed 0..1 scale.
    """
    ccrs,plt,colors,cm,ticker,*_=_setup(); b,proj,extent=_project(boundary)
    methods=list(regions)
    fig,axes=plt.subplots(len(metrics),len(methods),figsize=(5.2*len(methods)+.6,4.85*len(metrics)),
                         subplot_kw={"projection":proj},layout="constrained",squeeze=False)
    projected={method:g.to_crs(4326) for method,g in regions.items()}
    for i,metric in enumerate(metrics):
        column=metric["column"]; label=metric["label"]; cmap=plt.get_cmap(metric.get("cmap","viridis"))
        v=np.concatenate([np.asarray(g[column],float) for g in projected.values()])
        valid=np.isfinite(v)
        if metric.get("log"): valid&=v>0
        if not valid.any(): lo,hi=0.,1.
        else: lo,hi=float(v[valid].min()),float(v[valid].max())
        if "limits" in metric: lo,hi=metric["limits"]
        if metric.get("log"):
            lo=max(lo,np.finfo(float).tiny); hi=max(hi,lo*1.001)
            norm=colors.LogNorm(lo,hi)
        else:
            if hi<=lo: hi=lo+max(abs(lo)*.01,.01)
            norm=colors.Normalize(lo,hi)
        for ax,method in zip(axes[i],methods):
            geo=_base(ax,b,extent)
            g=projected[method]
            for geom,val in zip(g.geometry,g[column]):
                color=cmap(norm(val)) if np.isfinite(val) and (not metric.get("log") or val>0) else "#b8c0c6"
                # A continuous scale with a common colorbar makes comparison meaningful.
                ax.add_geometries([geom],geo,facecolor=color,edgecolor="#324452",linewidth=.43,zorder=2)
            ax.set_title(f"{method.upper()}  |  {label}",fontsize=11,fontweight="bold")
        cb=fig.colorbar(cm.ScalarMappable(norm=norm,cmap=cmap),ax=axes[i,:].tolist(),orientation="vertical",
                        shrink=.75,pad=.025,aspect=25)
        cb.set_label(label,fontsize=10); cb.ax.tick_params(labelsize=8)
    fig.suptitle(title,fontsize=16,fontweight="bold")
    fig.supxlabel((note+" | " if note else "")+"Boundary © OpenStreetMap contributors | Gray: missing or unassigned",
                  fontsize=9)
    return _save(fig,out,dpi,formats)

def plot_catalogue(events,boundary,out,*,title="Eligible earthquake catalogue",dpi=180,formats=("png",)):
    ccrs,plt,*_=_setup(); b,proj,extent=_project(boundary)
    fig,ax=plt.subplots(figsize=(10,8),subplot_kw={"projection":proj},layout="constrained")
    geo=_base(ax,b,extent)
    g=events.sort_values("mag")
    m=g.mag.to_numpy(float)
    sc=ax.scatter(g.longitude,g.latitude,c=m,s=8+5*(m-m.min())**2,cmap="plasma",
                  transform=geo,alpha=.72,linewidth=.18,edgecolors="white",zorder=3)
    fig.colorbar(sc,ax=ax,shrink=.75,label="Reported magnitude (mixed scales)")
    ax.set_title(f"{title}  |  {len(g):,} events",fontsize=15,fontweight="bold")
    fig.supxlabel("USGS ComCat | Boundary © OpenStreetMap contributors",fontsize=9)
    return _save(fig,out,dpi,formats)
