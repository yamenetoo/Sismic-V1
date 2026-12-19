"""Public USGS history and OSM boundary acquisition; explicit network operations."""
import json
from urllib.request import Request,urlopen
from urllib.parse import urlencode
from urllib.error import URLError, HTTPError
import time
from pathlib import Path
import pandas as pd
from .records import utc

def _get(url,params=None,attempts=4):
    uri=url+("?" + urlencode(params) if params else "")
    request=Request(uri,headers={"User-Agent":"STJURP-research/0.1 (research catalogue download)"})
    for i in range(attempts):
        try:
            with urlopen(request,timeout=120) as r: return r.read()
        except (URLError,TimeoutError) as e:
            if isinstance(e,HTTPError) and e.code not in {429,500,502,503,504}: raise
            if i==attempts-1: raise
            time.sleep(2**i)

def iran_boundary(path):
    """Fetch verified Iran OSM relation 304938 as WGS84 GeoJSON (ODbL attribution)."""
    from .geo import _imports
    gpd,shapely,_=_imports()
    params=dict(q="Iran",format="jsonv2",polygon_geojson=1,countrycodes="ir",featureType="country",limit=5)
    results=json.loads(_get("https://nominatim.openstreetmap.org/search",params))
    item=next((x for x in results if x.get("osm_type")=="relation" and int(x.get("osm_id",0))==304938 and x.get("geojson",{}).get("type") in {"Polygon","MultiPolygon"}),None)
    if item is None: raise RuntimeError("Iran administrative polygon was not returned")
    from shapely.geometry import shape
    geom=shape(item["geojson"])
    if not geom.is_valid or geom.is_empty: raise RuntimeError("invalid Iran polygon")
    gdf=gpd.GeoDataFrame({"name":["Iran"],"source":["OpenStreetMap contributors (ODbL)"],"osm_id":[304938]},geometry=[geom],crs=4326)
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    gdf.to_file(path,driver="GeoJSON" if path.suffix.lower()==".geojson" else None)
    return gdf

def download_history(boundary,*,start="1800-01-01",end=None,output_csv=None):
    """Fetch USGS earthquakes within actual boundary, no magnitude floor.
    Count-check, recursively split >18000 event queries, deduplicate IDs.
    Does not imply complete historical earthquake detection.
    """
    from .geo import _imports
    gpd,shapely,_=_imports()
    g=boundary.copy() if isinstance(boundary,gpd.GeoDataFrame) else gpd.read_file(boundary)
    if g.empty or g.crs is None or not g.geom_type.isin(["Polygon","MultiPolygon"]).all() or not g.is_valid.all(): raise ValueError("valid polygon boundary required")
    g=g.to_crs(4326); poly=g.geometry.union_all() if hasattr(g.geometry,"union_all") else g.geometry.unary_union
    w,s,e,n=poly.bounds
    t0=utc(start); t1=utc(end) if end is not None else pd.Timestamp.now(tz="UTC")
    if t0>=t1: raise ValueError("end must follow start")
    base="https://earthquake.usgs.gov/fdsnws/event/1/"
    audit=[]
    def fetch(a,b):
        params=dict(starttime=a.isoformat(timespec="milliseconds"),endtime=b.isoformat(timespec="milliseconds"),
            minlongitude=w,maxlongitude=e,minlatitude=s,maxlatitude=n,eventtype="earthquake")
        count=int(_get(base+"count",params))
        if count>18000:
            mid=a+(b-a)/2
            if (b-a).total_seconds()<.002: raise RuntimeError("cannot subdivide further")
            return fetch(a,mid)+fetch(mid,b)
        if count==0:
            audit.append({"start":str(a),"end":str(b),"count":0})
            return []
        raw=json.loads(_get(base+"query",dict(params,format="geojson",limit=20000,orderby="time-asc")))
        f=raw["features"]
        if len(f)!=count: raise RuntimeError(f"USGS count changed ({count} vs {len(f)}); retry the download")
        audit.append({"start":str(a),"end":str(b),"count":count})
        return f
    features=fetch(t0,t1)
    unique={f["id"]:f for f in features}
    rows=[]
    from shapely.geometry import Point
    for id,f in unique.items():
        p=f["properties"]; geom=f.get("geometry")
        if not geom or geom.get("type")!="Point": continue
        coords=geom["coordinates"]
        if not poly.covers(Point(*coords[:2])): continue
        rows.append(dict(event_id=id,time=pd.to_datetime(p["time"],unit="ms",utc=True),
            longitude=coords[0],latitude=coords[1],depth=coords[2] if len(coords)>2 else None,
            mag=p.get("mag"),mag_type=p.get("magType"),event_type=p.get("type"),place=p.get("place"),url=p.get("url")))
    cols=["event_id","time","longitude","latitude","depth","mag","mag_type","event_type","place","url"]
    df=pd.DataFrame(rows,columns=cols).sort_values(["time","event_id"]).reset_index(drop=True)
    meta=dict(source=base,query_start=str(t0),query_end=str(t1),magnitude_floor=None,bbox_records=len(features),
        bbox_unique=len(unique),retained=len(df),first_event=str(df.time.min()),last_event=str(df.time.max()),queries=audit,
        note="current boundary; may include territorial waters; USGS reporting completeness varies over time")
    if output_csv:
        path=Path(output_csv); path.parent.mkdir(parents=True,exist_ok=True)
        df.to_csv(path,index=False); path.with_suffix(".metadata.json").write_text(json.dumps(meta,indent=2),encoding="utf-8")
    return df,meta
