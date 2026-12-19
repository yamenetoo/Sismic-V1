"""Reproducible, read-only download of the original project snapshot from GitHub.

The default repository hosts the four original files, pinned to a verified commit.
No silent fallback, publishing or modification of repository contents.
"""
from pathlib import Path, PurePosixPath
from tempfile import NamedTemporaryFile
from urllib.parse import quote
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError
import hashlib
import re
from .drive import SNAPSHOT, verify_snapshot, _sha

DEFAULT_REPO = "yamenetoo/Sismic-V1"
DEFAULT_REF = "2ec53499b2a93d3909bc9b6ad81c6ba69cdbed7c"
DEFAULT_PATH = "data/iran"

def github_urls(repo=DEFAULT_REPO, ref=DEFAULT_REF, path=DEFAULT_PATH):
    """Build raw public GitHub URLs for the exact snapshot filenames."""
    if not re.fullmatch(r"[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+", repo) or any(v in (".","..") for v in repo.split("/")):
        raise ValueError("repo must be owner/repository, not a URL")
    if not ref or any(v in ("",".","..") for v in ref.split("/")):
        raise ValueError("invalid GitHub ref")
    raw_path=path.strip("/")
    parts=PurePosixPath(raw_path).parts if raw_path else ()
    if path.startswith("/") or "\\" in path or any(v in (".","..") for v in raw_path.split("/")):
        raise ValueError("path must be a relative repository directory")
    base=f"https://raw.githubusercontent.com/{repo}/{quote(ref,safe='')}/"
    return {name:base+quote("/".join((*parts,name)),safe="/") for name in SNAPSHOT}

def fetch_github_data(out_dir, *, repo=DEFAULT_REPO, ref=DEFAULT_REF,
                      path=DEFAULT_PATH, force=False, timeout=60, verbose=True):
    """Fetch exact verified snapshot bytes from a PUBLIC GitHub repository.

    Existing hash-valid files are reused unless force=True. Files downloaded
    from an incorrect path or modified upstream are rejected. The original
    snapshot is never replaced with mismatching bytes. Use an immutable
    commit SHA for reproducibility. No GitHub token is required or collected.
    """
    urls=github_urls(repo,ref,path)
    folder=Path(out_dir); folder.mkdir(parents=True,exist_ok=True)
    for name,(_,expected) in SNAPSHOT.items():
        dest=folder/name
        if not force and dest.is_file() and _sha(dest)==expected:
            if verbose: print(f"Verified cached {name}",flush=True)
            continue
        if verbose: print(f"GitHub: downloading {name}...",flush=True)
        req=Request(urls[name],headers={"User-Agent":"ST-JURP/0.3","Accept":"application/octet-stream"})
        temp=None
        try:
            with urlopen(req,timeout=timeout) as response, NamedTemporaryFile(dir=folder,prefix=f".{name}.",suffix=".part",delete=False) as output:
                temp=Path(output.name); digest=hashlib.sha256(); size=0
                while True:
                    block=response.read(1024*1024)
                    if not block: break
                    size+=len(block)
                    if size>30*1024*1024: raise ValueError(f"{name}: unexpected file size")
                    digest.update(block); output.write(block)
            if digest.hexdigest()!=expected:
                raise ValueError(f"GitHub snapshot checksum mismatch: {name}; original file not replaced")
            temp.replace(dest)
        except (HTTPError,URLError) as exc:
            raise RuntimeError(f"Could not download {name} from {repo}@{ref}/{path}. Check that the exact snapshot files are published in this PUBLIC repository and that Internet access is available.") from exc
        finally:
            if temp is not None: temp.unlink(missing_ok=True)
    return verify_snapshot(folder)
