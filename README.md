# speed-limit-tiles

Road speed limits of France, packed for offline lookup on a phone.

Every Monday a GitHub Action takes the roads of OpenStreetMap (Geofabrik's extracts), computes the limit of each road in each direction, and publishes one file per 1 degree cell plus a `manifest.json` (size and SHA-256 of each file) as assets of the release tagged `data2`. A client downloads the cells it needs and compares the manifest's SHA-256 with what it holds to know which to download again.

## Where a limit comes from

The first of these that answers:

1. the limit written in OpenStreetMap;
2. the limit published by a department or a city (`sources.json`, "files");
3. an estimate, marked as assumed in the pack.

The estimate is learned, region by region, from the roads whose limit is known. It looks at the class and number of the road, the built-up areas, the department's share of roads at 90 km/h (`departements.json`), the known limits before, after and around, and the 482,627 sign posts surveyed by the Délégation à la sécurité routière in 86 departments. Where those signs tell a whole story (a limit of 70 or more begun by a sign and ended by another, a built-up area entered and left), the estimate is held to it.

## How right the estimate is

Each run hides the limits of half the 2 km squares and compares the estimate with them, on 20 km squares it did not learn from; the figures of each region are in the run's log. On 25 December 2026, share of the length where the estimate is the very limit OpenStreetMap gives:

| Roads | Midi-Pyrénées | Auvergne | Île-de-France |
|---|---|---|---|
| motorways, trunk and primary roads | 81 % | 87 % | 68 % |
| secondary | 82 % | 90 % | 66 % |
| tertiary | 71 % | 84 % | 69 % |
| unclassified | 59 % | 63 % | 63 % |
| streets | 87 % | 71 % | 80 % |
| all | 78 % | 82 % | 73 % |

Tried and left out: the signs detected on Panoramax street photos. They changed these figures by less than one point in the three regions, including Île-de-France where the State's file has almost no sign.

## Files

- `limites.py`: the limits of one region, and their measure (`--measure`).
- `build.py`: the packs, and their format (in its docstring). A road of a built-up area also carries the name of its commune, from OpenStreetMap's administrative boundaries.
- `fetch.py`, `sources.json`: the published sources. The State's sign file is a new resource each year: its address changes in `sources.json`.
- `departements.json`: the departments back at 90 km/h.
- `limits.json`: the road classes kept and how a `maxspeed` tag becomes km/h.
- Assets: `https://github.com/xag/speed-limit-tiles/releases/download/data2/<lat>_<lon>.pack` and `.../manifest.json`. The same files are on GitHub Pages, for web pages, which a browser does not let read a release's files: `https://xag.github.io/speed-limit-tiles/data2/<lat>_<lon>.pack` and `.../manifest.json`. The release tagged `data` holds the last packs of the former format, for the clients that read it.

Data © OpenStreetMap contributors, under the Open Database License. Signs: ministère de l'Intérieur, Délégation à la sécurité routière. Limits published by the departments of Ain, Alpes-Maritimes, Charente-Maritime, Lozère and Mayenne, Nantes Métropole, Tours Métropole and Cannes. All under Licence Ouverte 2.0.
