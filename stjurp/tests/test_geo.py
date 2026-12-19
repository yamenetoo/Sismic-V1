import pandas as pd
import numpy as np
import pytest
gpd=pytest.importorskip("geopandas")
from shapely.geometry import box
from stjurp import *

def test_grid_assign_area_and_unique(tmp_path):
    boundary=gpd.GeoDataFrame(geometry=[box(50,30,50.2,30.2)],crs=4326)
    grid=make_grid(boundary,size_km=10)
    assert grid.cell_id.is_unique
    assert (grid.area_km2<=100.000001).all()
    assert np.isclose(grid.area_km2.sum(),boundary.to_crs(grid.crs).area.sum()/1e6)
    ev=pd.DataFrame({"longitude":[50.05,50.15],"latitude":[30.05,30.15]})
    a=assign_cells(ev,grid)
    assert len(a)==2 and a.cell_id.notna().all()
    assert len(grid_edges(grid))>0
    with pytest.raises(ValueError): assign_cells(pd.DataFrame({"longitude":[49],"latitude":[30]}),grid)

def test_pipeline_export(tmp_path):
    boundary=gpd.GeoDataFrame(geometry=[box(50,30,50.2,30.2)],crs=4326)
    df=pd.DataFrame({"longitude":[50.05]*5,"latitude":[30.05]*5,"time":pd.date_range("2000",periods=5,freq="90D"),"mag":[4.2,4.4,4.1,4.7,5.]})
    result=run_analysis(df,boundary,start="2000",end="2002",threshold=4,out_dir=tmp_path)
    assert result.fit.converged
    assert (tmp_path/"record_forecasts.gpkg").exists()
    assert len(gpd.read_file(tmp_path/"record_forecasts.gpkg"))==len(result.grid)
    assert len(result.data.events)==5
