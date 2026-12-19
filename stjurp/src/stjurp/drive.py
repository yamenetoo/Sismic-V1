"""Authenticated read-only access to the verified Iran project data snapshot."""
from pathlib import Path
import hashlib
import json
import os
PROJECT_FOLDER=os.environ.get("STJURP_DRIVE_FOLDER", "")
SNAPSHOT = {
    "Iran_earthquakes_USGS.csv": (None,"0c7a560338c9ef09b3e5f79dc1a972eb092ecd8c2d09505798eba710bca06721"),
    "Iran_boundary.geojson": (None,"e60df21d55d867dbf1c803dfa0ccfafb64427342ed687ffd9c5ecb5054146988"),
    "Iran_boundary_shapefile.zip": (None,"7cdc950e0532709e49ab201e0eacc4d8416bc0f92de05638f85eac83ea3a5120"),
    "Iran_catalogue_metadata.json": (None,"9cc26f0fc10c8ec2c27b5f3f2c70f2e728fe3f92dd65231e66ddbf1fb1c60e02"),
}
def _sha(path):
    with open(path,"rb") as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1024*1024),b""): h.update(block)
    return h.hexdigest()
def verify_snapshot(out_dir):
    """Raise if any original project file is missing or differs from its verified bytes."""
    directory=Path(out_dir)
    for name,(_,expected) in SNAPSHOT.items():
        p=directory/name
        if not p.is_file(): raise FileNotFoundError(p)
        if _sha(p)!=expected: raise ValueError(f"Snapshot checksum mismatch: {p}")
    return directory

def fetch_project_data(out_dir,*,client_secret_file=None,service=None,verbose=True):
    """Download private Drive data via user's authorized OAuth Desktop app.
    Exact byte verification; no permission/sharing changes and no token storage.
    If already bundled/cached and verified, no credentials/network needed.
    Pass an authenticated Google Drive API service for advanced use.
    """
    folder=Path(out_dir); folder.mkdir(parents=True,exist_ok=True)
    missing=[(n,i,h) for n,(i,h) in SNAPSHOT.items() if not (folder/n).exists() or _sha(folder/n)!=h]
    if not missing:
        if verbose: print("All four project data files verified locally.",flush=True)
        return folder
    # Private Drive IDs are supplied by the user at runtime, never committed.
    if any(not i for _,i,_ in missing):
        config=os.environ.get("STJURP_DRIVE_FILE_IDS")
        if not config:
            raise ValueError("Set STJURP_DRIVE_FILE_IDS to a local JSON file mapping snapshot filenames to your Drive file IDs; or use GitHub/snapshot.")
        ids=json.loads(Path(config).read_text(encoding="utf-8"))
        if not isinstance(ids,dict) or any(not isinstance(ids.get(n),str) or not ids[n].strip() for n,i,h in missing if not i):
            raise ValueError("Drive file ID configuration is missing one or more required snapshot filenames.")
        missing=[(n,i or ids[n],h) for n,i,h in missing]
    if service is None:
        if not client_secret_file: raise ValueError("Private Drive access requires your OAuth Desktop client JSON (or use bundled snapshot).")
        try:
            from google_auth_oauthlib.flow import InstalledAppFlow
            from googleapiclient.discovery import build
        except ImportError as exc: raise ImportError("Install stjurp[drive] to fetch private Drive files") from exc
        flow=InstalledAppFlow.from_client_secrets_file(str(client_secret_file),["https://www.googleapis.com/auth/drive.readonly"])
        credentials=flow.run_local_server(port=0)
        service=build("drive","v3",credentials=credentials,cache_discovery=False)
    for name,id,expected in missing:
        if verbose: print(f"Fetching and verifying {name}...",flush=True)
        content=service.files().get_media(fileId=id).execute()
        if hashlib.sha256(content).hexdigest()!=expected:
            raise ValueError(f"Drive file has changed since snapshot: {name}; original file not overwritten")
        temp=folder/(name+".part")
        temp.write_bytes(content)
        temp.replace(folder/name)
    return verify_snapshot(folder)
