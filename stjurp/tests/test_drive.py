import hashlib
import pytest
import stjurp.drive as drive

def test_authenticated_mock_download(tmp_path,monkeypatch):
    payload=b"snapshot"
    monkeypatch.setattr(drive,"SNAPSHOT",{"catalogue.csv":("file-id",hashlib.sha256(payload).hexdigest())})
    class Service:
        def files(self): return self
        def get_media(self,fileId): assert fileId=="file-id"; return self
        def execute(self): return payload
    drive.fetch_project_data(tmp_path,service=Service(),verbose=False)
    assert (tmp_path/"catalogue.csv").read_bytes()==payload
    assert drive.verify_snapshot(tmp_path)==tmp_path
    # Second retrieval is offline, already verified.
    drive.fetch_project_data(tmp_path,verbose=False)
    (tmp_path/"catalogue.csv").write_bytes(b"changed")
    with pytest.raises(ValueError): drive.verify_snapshot(tmp_path)

def test_drive_changed_download_not_saved(tmp_path,monkeypatch):
    monkeypatch.setattr(drive,"SNAPSHOT",{"data.csv":("id",hashlib.sha256(b"expected").hexdigest())})
    class Service:
        def files(self):return self
        def get_media(self,**kwargs): return self
        def execute(self): return b"new"
    with pytest.raises(ValueError): drive.fetch_project_data(tmp_path,service=Service(),verbose=False)
    assert not (tmp_path/"data.csv").exists()


def test_public_drive_config(tmp_path, monkeypatch):
    import json
    payload=b"snapshot"
    monkeypatch.setattr(drive,"SNAPSHOT",{"catalogue.csv":(None,hashlib.sha256(payload).hexdigest())})
    monkeypatch.delenv("STJURP_DRIVE_FILE_IDS",raising=False)
    class Service:
        def files(self): return self
        def get_media(self,fileId): assert fileId=="authorized-id"; return self
        def execute(self): return payload
    with pytest.raises(ValueError,match="STJURP_DRIVE_FILE_IDS"):
        drive.fetch_project_data(tmp_path/"data",service=Service(),verbose=False)
    config=tmp_path/"ids.json"
    config.write_text(json.dumps({"catalogue.csv":"authorized-id"}))
    monkeypatch.setenv("STJURP_DRIVE_FILE_IDS",str(config))
    drive.fetch_project_data(tmp_path/"data",service=Service(),verbose=False)
    assert (tmp_path/"data"/"catalogue.csv").read_bytes()==payload
