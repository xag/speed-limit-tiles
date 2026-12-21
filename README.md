# speed-limit-tiles

Road speed limits from OpenStreetMap, packed for offline lookup on a phone.

A weekly GitHub Action downloads an OpenStreetMap extract (France, from Geofabrik), keeps the roads cars drive on, and publishes one file per 1 degree cell plus a `manifest.json` (size and SHA-256 of each file) as assets of the release tagged `data`. A client downloads the cells it needs and compares the manifest's SHA-256 with what it holds to know which to download again.

- `build.py`: the builder and the pack format (in its docstring).
- `limits.json`: the road classes kept and how a `maxspeed` tag becomes km/h.
- Assets: `https://github.com/xag/speed-limit-tiles/releases/download/data/<lat>_<lon>.pack` and `.../manifest.json`.

Data © OpenStreetMap contributors, under the Open Database License.
