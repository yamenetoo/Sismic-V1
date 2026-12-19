import os
os.environ.setdefault("MPLBACKEND","Agg")
import pytest
import geopandas as gpd
from shapely.geometry import box
from stjurp.cartography import plot_partitions,plot_metrics,plot_catalogue
import pandas as pd

def test_offline_cartopy_maps(tmp_path):
    pytest.importorskip("cartopy")
    bounds=gpd.GeoDataFrame({"name":["toy"]},geometry=[box(50,30,52,32)],crs=4326)
    regions=gpd.GeoDataFrame({"n_events":[50,60],"p_next_record":[.2,.7],"waiting":[2.,30.]},
                            geometry=[box(50,30,51,32),box(51,30,52,32)],crs=4326)
    data={"quadtree":regions,"skater":regions,"maxp":regions}
    files=plot_partitions(data,bounds,tmp_path/"partition",dpi=35)
    files+=plot_metrics(data,bounds,[dict(column="p_next_record",label="Probability",limits=(0,1)),
                                    dict(column="waiting",label="Years",log=True)],tmp_path/"metrics",title="Test",dpi=35)
    files+=plot_catalogue(pd.DataFrame({"longitude":[50.5],"latitude":[30.5],"mag":[5.]}),bounds,tmp_path/"catalogue",dpi=35)
    assert len(files)==3 and all(p.read_bytes().startswith(b"\x89PNG") for p in files)
