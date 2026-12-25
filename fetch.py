"""Download the sources of sources.json.

    python fetch.py data/

A department's or a city's file that no longer answers is left out, and said: its roads are then estimated like the others.
The State's sign file and the departments' outlines are required.
"""
import io
import json
import sys
import urllib.request
import zipfile
from pathlib import Path

SOURCES = json.loads((Path(__file__).parent / "sources.json").read_text(encoding="utf-8"))


def get(url, tries=3):
    for n in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "speed-limit-tiles"}), timeout=180) as r:
                return r.read()
        except OSError:
            if n == tries - 1:
                raise


def main(out):
    out = Path(out)
    (out / "signs").mkdir(parents=True, exist_ok=True)
    (out / "files").mkdir(exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(get(SOURCES["signs"]["url"]))) as z:
        for n in z.namelist():
            if n.endswith(".csv"):
                (out / "signs" / Path(n).name).write_bytes(z.read(n))
    d = get(SOURCES["departments"]["url"])
    json.loads(d)
    (out / "departments.geojson").write_bytes(d)
    for f in SOURCES["files"]:
        try:
            b = get(f["url"])
            if f["ext"] == "geojson" and not json.loads(b).get("features"):
                raise ValueError("no road in it")
            if f["ext"] == "gpkg" and not b.startswith(b"SQLite format 3"):
                raise ValueError("not a GeoPackage")
            (out / "files" / f"{f['name']}.{f['ext']}").write_bytes(b)
            print(f["name"], len(b))
        except (OSError, ValueError) as e:
            print(f"::warning::{f['name']} left out: {e}")


if __name__ == "__main__":
    main(sys.argv[1])
