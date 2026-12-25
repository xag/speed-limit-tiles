"""Build speed-limit packs from an OpenStreetMap extract and the limits computed per region (limites.py).

    python build.py roads.osm.pbf out/ limits/

`limits/` holds one .npz per region: pieces of ways with a limit in each direction. A way found in none of them takes
the limit written in OpenStreetMap.

One pack per 1 degree cell, named <lat>_<lon>.pack (the floors of the cell's
south-west corner), and a manifest.json with each pack's size and SHA-256.

Pack format (big-endian):
    4 bytes   "SPD2"
    100 x     (uint32 offset from file start, uint32 length); length 0 = empty
              sub-tile index = floor((lat - cell_lat) * 10) * 10 + floor((lon - cell_lon) * 10)
    blobs     each gzip of:
                  varint nNames, then per name: varint byte length, UTF-8
                  varint nWays, then per way:
                      1 byte   limit in km/h in the direction the way is drawn, 0 = unknown
                      1 byte   limit in the other direction
                      1 byte   1: the first limit is assumed, 2: the second is, 4: the way is one-way
                      varint   name index
                      varint   node count
                      zigzag varints: lat, lon of the first node in 1e-5 degree,
                      then the differences from the previous node
A way is written to every sub-tile its bounding box, widened by MARGIN, touches,
so the sub-tile holding a point holds every way within MARGIN of it. A way whose limit
changes along it is written as several.

"SPD1", the format before (release tag "data"), has one limit byte per way and no flags.
"""
import gzip
import hashlib
import json
import math
import struct
import sys
from pathlib import Path

import numpy as np
import osmium

from limites import oneway, written

RULES = json.loads((Path(__file__).parent / "limits.json").read_text(encoding="utf-8"))
HIGHWAYS = set(RULES["highways"])
MARGIN = 0.0006  # degrees, about 65 m


def varint(n):
    out = bytearray()
    while n >= 0x80:
        out.append((n & 0x7F) | 0x80)
        n >>= 7
    out.append(n)
    return bytes(out)


def zigzag(n):
    return varint((n << 1) ^ (n >> 63))


def computed(folder):
    """way -> [(from, to, limit along, against, flags)], from and to in parts of the way's length."""
    out = {}
    for f in sorted(Path(folder).rglob("*.npz")):
        z = np.load(f)
        for w, a, b, l, r, g in zip(*(z[k].tolist() for k in ("way", "start", "end", "along", "against", "flags"))):
            out.setdefault(w, {}).setdefault(f.name, []).append((a, b, l, r, g))
    # A way across two regions is in both: the region that knows more of it speaks.
    return {w: max(v.values(), key=lambda l: sum((q[1] - q[0]) * ((q[2] > 0) + (q[3] > 0)) for q in l)) for w, v in out.items()}


def cut(pts, parts):
    """The way in as many ways as it has limits."""
    if len(parts) == 1:
        return [(pts, *parts[0][2:])]
    k = math.cos(math.radians(pts[0][0] / 1e5))
    at = [0.0]
    for (y1, x1), (y2, x2) in zip(pts, pts[1:]):
        at.append(at[-1] + math.hypot(y2 - y1, (x2 - x1) * k))
    total = at[-1] or 1
    at = [a / total for a in at]

    def point(f):
        j = next((j for j in range(1, len(at)) if at[j] >= f), len(at) - 1)
        u = (f - at[j - 1]) / ((at[j] - at[j - 1]) or 1)
        (y1, x1), (y2, x2) = pts[j - 1], pts[j]
        return round(y1 + u * (y2 - y1)), round(x1 + u * (x2 - x1))
    out = []
    for n, (a, b, *limit) in enumerate(parts):
        first = pts[0] if n == 0 else point(a)
        last = pts[-1] if n == len(parts) - 1 else point(b)
        out.append(([first] + [p for p, f in zip(pts, at) if a < f < b] + [last], *limit))
    return out


class Roads(osmium.SimpleHandler):
    def __init__(self, limits):
        super().__init__()
        self.limits = limits
        self.tiles = {}  # (cell_lat, cell_lon, index) -> [names dict, ways bytearray, count]

    def way(self, w):
        if w.tags.get("highway") not in HIGHWAYS:
            return
        pts = []
        for n in w.nodes:
            if not n.location.valid():
                return
            pts.append((round(n.lat * 1e5), round(n.lon * 1e5)))
        if len(pts) < 2:
            return
        tags = dict(w.tags)
        one = oneway(tags)
        parts = self.limits.pop(w.id, None)
        if not parts:
            along, against = written(tags)
            parts = [(0, 1, 0 if one < 0 else along, 0 if one > 0 else against, 0)]
        name = tags.get("name") or tags.get("ref") or ""
        for piece, along, against, flags in cut(pts, parts):
            self.write(piece, bytes([along, against, flags | (4 if one else 0)]), name)

    def write(self, pts, limit, name):
        geom = bytearray(varint(len(pts)))
        py = px = 0
        for y, x in pts:
            geom += zigzag(y - py) + zigzag(x - px)
            py, px = y, x
        lats = [p[0] / 1e5 for p in pts]
        lons = [p[1] / 1e5 for p in pts]
        for i in range(math.floor((min(lats) - MARGIN) * 10), math.floor((max(lats) + MARGIN) * 10) + 1):
            for j in range(math.floor((min(lons) - MARGIN) * 10), math.floor((max(lons) + MARGIN) * 10) + 1):
                key = (i // 10, j // 10, (i % 10) * 10 + (j % 10))
                tile = self.tiles.setdefault(key, [{}, bytearray(), 0])
                idx = tile[0].setdefault(name, len(tile[0]))
                tile[1] += limit + varint(idx) + geom
                tile[2] += 1


def main(src, out, limits=None):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    roads = Roads(computed(limits) if limits else {})
    roads.apply_file(src, locations=True)
    cells = {}
    for (la, lo, idx), (names, ways, count) in roads.tiles.items():
        blob = bytearray(varint(len(names)))
        for name in names:  # insertion order = index order
            b = name.encode("utf-8")
            blob += varint(len(b)) + b
        blob += varint(count) + ways
        cells.setdefault((la, lo), {})[idx] = gzip.compress(bytes(blob), 9, mtime=0)
    packs = {}
    for (la, lo), tiles in sorted(cells.items()):
        header = bytearray(b"SPD2")
        body = bytearray()
        offset = 4 + 100 * 8
        for idx in range(100):
            blob = tiles.get(idx, b"")
            header += struct.pack(">II", offset + len(body) if blob else 0, len(blob))
            body += blob
        data = bytes(header + body)
        key = f"{la}_{lo}"
        (out / f"{key}.pack").write_bytes(data)
        packs[key] = {"size": len(data), "sha256": hashlib.sha256(data).hexdigest()}
    (out / "manifest.json").write_text(json.dumps({"packs": packs}, indent=1), encoding="utf-8")
    print(f"{len(packs)} packs, {sum(p['size'] for p in packs.values()) / 1e6:.1f} MB")


if __name__ == "__main__":
    main(*sys.argv[1:4])
