import numpy as np
import pandas as pd
import pytest
gpd=pytest.importorskip("geopandas")
from shapely.geometry import box
from stjurp import regionalize,merge_events,contiguous_edges

def grid():
    ids=[(x,y) for y in range(4) for x in range(4)]+[(20,20)]
    return gpd.GeoDataFrame({"cell_id":[f"g_{x}_{y}" for x,y in ids],"ix":[x for x,y in ids],"iy":[y for x,y in ids],"area_km2":[1.]*len(ids)},geometry=[box(x*1000,y*1000,(x+1)*1000,(y+1)*1000) for x,y in ids],crs=3857)

@pytest.mark.parametrize("method",["quadtree","skater","maxp"])
def test_minimum_and_island(method):
    g=grid(); counts=pd.Series([15]*16+[3],index=g.cell_id)
    r=regionalize(g,counts,method=method,minimum_events=50,trials=3)
    assert r.regions.n_events.min()>=50
    assert r.regions.n_events.sum()==240
    assert r.unassigned_events==3 and r.unassigned_cells==1
    assert r.members.region_id.notna().sum()==16
    assert len(r.regions)<=4
    result=merge_events(pd.DataFrame({"cell_id":g.cell_id,"mag":5}),r)
    assert len(result)==16

def test_rook_graph():
    g=grid()
    assert len(contiguous_edges(g))==24

def test_infeasible():
    g=grid()
    r=regionalize(g,pd.Series(1,index=g.cell_id),minimum_events=50)
    assert r.regions.empty and r.unassigned_events==17
