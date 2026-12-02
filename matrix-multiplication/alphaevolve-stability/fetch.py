"""Download unmodified source matrices at pinned revisions and verify every byte."""
from hashlib import sha256
import json
from pathlib import Path
from urllib.request import urlopen
from tempfile import gettempdir

HERE = Path(__file__).resolve().parent
CACHE = Path(gettempdir()) / "matmul48-growth-inputs-3f1e99d"

def fetch():
    manifest = json.loads((HERE / "sources.json").read_text())
    CACHE.mkdir(exist_ok=True)
    for source in manifest:
        target = CACHE / source["file"]
        if target.exists() and sha256(target.read_bytes()).hexdigest() == source["sha256"]:
            continue
        with urlopen(source["url"], timeout=40) as stream:
            payload = stream.read()
        if sha256(payload).hexdigest() != source["sha256"]:
            raise ValueError(f"Input digest mismatch for {source['file']}")
        target.write_bytes(payload)

if __name__ == "__main__":
    fetch()
