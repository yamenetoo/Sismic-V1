import io, hashlib
import pytest
import stjurp.github as gh
import stjurp.drive as drive

def test_github_download_cache_and_force(tmp_path,monkeypatch):
    payload=b"verified snapshot"
    files={"example.csv":("drive-id",hashlib.sha256(payload).hexdigest())}
    monkeypatch.setattr(gh,"SNAPSHOT",files)
    monkeypatch.setattr(drive,"SNAPSHOT",files)
    calls=[]
    def mock(req,timeout):
        calls.append(req.full_url)
        return io.BytesIO(payload)
    monkeypatch.setattr(gh,"urlopen",mock)
    assert gh.fetch_github_data(tmp_path,repo="owner/repo",ref="main",path="data/iran",verbose=False)==tmp_path
    assert (tmp_path/"example.csv").read_bytes()==payload
    assert calls==["https://raw.githubusercontent.com/owner/repo/main/data/iran/example.csv"]
    gh.fetch_github_data(tmp_path,verbose=False)
    assert len(calls)==1
    gh.fetch_github_data(tmp_path,force=True,verbose=False)
    assert len(calls)==2

def test_github_integrity(tmp_path,monkeypatch):
    files={"example.csv":("id",hashlib.sha256(b"good").hexdigest())}
    monkeypatch.setattr(gh,"SNAPSHOT",files); monkeypatch.setattr(drive,"SNAPSHOT",files)
    monkeypatch.setattr(gh,"urlopen",lambda *a,**k: io.BytesIO(b"bad"))
    p=tmp_path/"example.csv"; p.write_bytes(b"good")
    with pytest.raises(ValueError,match="checksum"):
        gh.fetch_github_data(tmp_path,force=True,verbose=False)
    assert p.read_bytes()==b"good"
    assert not list(tmp_path.glob("*.part"))

def test_github_url_validation():
    with pytest.raises(ValueError): gh.github_urls(repo="https://github.com/x/y")
    with pytest.raises(ValueError): gh.github_urls(path="../data")
    with pytest.raises(ValueError): gh.github_urls(ref="../main")
