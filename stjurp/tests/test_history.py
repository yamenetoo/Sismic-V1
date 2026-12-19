import json
import pytest
gpd=pytest.importorskip("geopandas")
from shapely.geometry import box
from stjurp import history

def test_history_count_filter(monkeypatch,tmp_path):
    def event(id,x,y,mag):
        return {"id":id,"properties":{"time":1000000000000,"mag":mag,"magType":"mw","type":"earthquake"},"geometry":{"type":"Point","coordinates":[x,y,10]}}
    features=[event("in",1,1,None),event("out",3,3,5)]
    def mock_get(url,params=None):
        return b"2" if url.endswith("/count") else json.dumps({"features":features}).encode()
    monkeypatch.setattr(history,"_get",mock_get)
    b=gpd.GeoDataFrame(geometry=[box(0,0,2,2)],crs=4326)
    df,meta=history.download_history(b,start="2000",end="2005",output_csv=tmp_path/"x.csv")
    assert df.event_id.tolist()==["in"]
    assert meta["bbox_unique"]==2 and meta["retained"]==1
    assert df.mag.isna().all() and (tmp_path/"x.metadata.json").exists()
