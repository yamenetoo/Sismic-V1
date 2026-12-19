"""Equal-area metric cells and unique spatial assignment (optional geo extra)."""
import numpy as np
import pandas as pd

def _imports():
    try:
        import geopandas as gpd
        import shapely
        from pyproj import CRS
        return gpd,shapely,CRS
    except ImportError as exc:
        raise ImportError("Install stjurp[geo] for GIS functions") from exc

def make_grid(boundary,size_km=10,*,crs=None,max_cells=1_000_000):
    """Create projected squares, clipped to a polygon; keep positive-area cells."""
    gpd,shapely,CRS=_imports()
    if not np.isfinite(size_km) or size_km<=0: raise ValueError("size_km must be positive")
    b=boundary.copy() if isinstance(boundary,gpd.GeoDataFrame) else gpd.read_file(boundary)
    if b.empty or b.crs is None: raise ValueError("boundary must have a known CRS and nonempty polygon")
    wgs=b.to_crs(4326)
    if not wgs.geom_type.isin(["Polygon","MultiPolygon"]).all(): raise ValueError("boundary must be polygonal")
    if not wgs.is_valid.all(): raise ValueError("repair invalid boundary before gridding")
    if crs is None:
        west,south,east,north=wgs.total_bounds
        crs=CRS.from_proj4(f"+proj=laea +lat_0={(south+north)/2} +lon_0={(west+east)/2} +datum=WGS84 +units=m +no_defs")
    crs=CRS.from_user_input(crs)
    if not crs.is_projected or any(abs(a.unit_conversion_factor-1)>1e-10 for a in crs.axis_info[:2]):
        raise ValueError("projected metre-based CRS required")
    g=b.to_crs(crs).geometry
    poly=g.union_all() if hasattr(g,"union_all") else g.unary_union
    step=size_km*1000
    xmin,ymin,xmax,ymax=poly.bounds
    xs=np.arange(np.floor(xmin/step),np.ceil(xmax/step),dtype=np.int64)
    ys=np.arange(np.floor(ymin/step),np.ceil(ymax/step),dtype=np.int64)
    if len(xs)*len(ys)>max_cells: raise ValueError("bounding grid exceeds max_cells; use larger cells")
    ix,iy=np.meshgrid(xs,ys)
    ix,iy=ix.ravel(),iy.ravel()
    boxes=shapely.box(ix*step,iy*step,(ix+1)*step,(iy+1)*step)
    shapely.prepare(poly)
    hit=shapely.intersects(poly,boxes)
    ix,iy=ix[hit],iy[hit]
    clipped=boxes[hit].copy()
    boundary_hit=~shapely.covers(poly,clipped)
    clipped[boundary_hit]=shapely.intersection(clipped[boundary_hit],poly)
    area=shapely.area(clipped)/1e6
    keep=area>0
    ix,iy,clipped,area=ix[keep],iy[keep],clipped[keep],area[keep]
    return gpd.GeoDataFrame(dict(cell_id=[f"g_{x}_{y}" for x,y in zip(ix,iy)],ix=ix,iy=iy,
          area_km2=area,cell_size_km=size_km),geometry=clipped,crs=crs)

def assign_cells(events,grid,*,lon_col="longitude",lat_col="latitude",outside="raise"):
    """Point intersection assignment; ties on shared boundaries get lexically first cell ID."""
    gpd,_,_=_imports()
    if outside not in {"raise","drop"}: raise ValueError("outside must be raise or drop")
    if "cell_id" in events: raise ValueError("events already contain cell_id")
    if grid.crs is None or grid.cell_id.duplicated().any(): raise ValueError("valid unique grid required")
    df=events.copy().reset_index(drop=True)
    lon=pd.to_numeric(df[lon_col],errors="coerce")
    lat=pd.to_numeric(df[lat_col],errors="coerce")
    if (~np.isfinite(lon)|~np.isfinite(lat)|(lon.abs()>180)|(lat.abs()>90)).any():
        raise ValueError("invalid geographic coordinates")
    pts=gpd.GeoDataFrame({"_row":np.arange(len(df))},geometry=gpd.points_from_xy(lon,lat),crs=4326).to_crs(grid.crs)
    hits=gpd.sjoin(pts,grid[["cell_id","geometry"]],how="left",predicate="intersects")
    hits=hits.sort_values(["_row","cell_id"]).drop_duplicates("_row")
    df["cell_id"]=hits.set_index("_row").cell_id.reindex(df.index)
    n=int(df.cell_id.isna().sum())
    if n and outside=="raise": raise ValueError(f"{n} points outside grid; check boundary/CRS or choose outside='drop'")
    return df.dropna(subset=["cell_id"]).reset_index(drop=True)

def grid_edges(grid,*,diagonal=False):
    """Rook (or queen) adjacency on grid indices, independent of geometry ordering."""
    ids={(int(r.ix),int(r.iy)):str(r.cell_id) for r in grid.itertuples()}
    offsets=[(0,1),(1,0)]+([(1,1),(1,-1)] if diagonal else [])
    return [(v,ids[(x+dx,y+dy)]) for (x,y),v in ids.items() for dx,dy in offsets if (x+dx,y+dy) in ids]
