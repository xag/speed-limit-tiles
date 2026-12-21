"""Build speed-limit packs from an OpenStreetMap extract.

    python build.py roads.osm.pbf out/

One pack per 1 degree cell, named <lat>_<lon>.pack (the floors of the cell's
south-west corner), and a manifest.json with each pack's size and SHA-256.

Pack format (big-endian):
    4 bytes   "SPD1"
    100 x     (uint32 offset from file start, uint32 length); length 0 = empty
              sub-tile index = floor((lat - cell_lat) * 10) * 10 + floor((lon - cell_lon) * 10)
    blobs     each gzip of:
                  varint nNames, then per name: varint byte length, UTF-8
                  varint nWays, then per way:
                      1 byte   limit in km/h, 0 = unknown
                      varint   name index
                      varint   node count
                      zigzag varints: lat, lon of the first node in 1e-5 degree,
                      then the differences from the previous node
A way is written to every sub-tile its bounding box, widened by MARGIN, touches,
so the sub-tile holding a point holds every way within MARGIN of it.
"""
import gzip
import hashlib
import json
import math
import struct
import sys
from pathlib import Path

import osmium

RULES = json.loads((Path(__file__).parent / "limits.json").read_text(encoding="utf-8"))
HIGHWAYS = set(RULES["highways"])
MARGIN = 0.0006  # degrees, about 65 m


def parse(raw):
    """'50', 'FR:urban', '30 mph', 'FR:30' -> km/h, or -1."""
    v = (raw or "").strip().lower()
    if v in RULES["no_value"]:
        return -1
    if v in RULES["named"]:
        return RULES["named"][v]
    if ":" in v:
        v = v.split(":", 1)[1]
    digits = ""
    for c in v:
        if c.isdigit():
            digits += c
        elif digits:
            break
    if not digits:
        return -1
    n = int(digits)
    return round(n * RULES["mph_to_kmh"]) if "mph" in v else n


def limit_of(tags):
    limit = parse(tags.get("maxspeed"))
    if limit < 0:
        fwd, back = parse(tags.get("maxspeed:forward")), parse(tags.get("maxspeed:backward"))
        limit = min(fwd, back) if fwd > 0 and back > 0 else max(fwd, back)
    if limit < 0:
        limit = RULES["highway_default"].get(tags.get("highway"), -1)
    return min(limit, 255) if limit > 0 else 0


def varint(n):
    out = bytearray()
    while n >= 0x80:
        out.append((n & 0x7F) | 0x80)
        n >>= 7
    out.append(n)
    return bytes(out)


def zigzag(n):
    return varint((n << 1) ^ (n >> 63))


class Roads(osmium.SimpleHandler):
    def __init__(self):
        super().__init__()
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
        geom = bytearray(varint(len(pts)))
        py = px = 0
        for y, x in pts:
            geom += zigzag(y - py) + zigzag(x - px)
            py, px = y, x
        limit = bytes([limit_of(w.tags)])
        name = w.tags.get("name") or w.tags.get("ref") or ""
        lats = [p[0] / 1e5 for p in pts]
        lons = [p[1] / 1e5 for p in pts]
        for i in range(math.floor((min(lats) - MARGIN) * 10), math.floor((max(lats) + MARGIN) * 10) + 1):
            for j in range(math.floor((min(lons) - MARGIN) * 10), math.floor((max(lons) + MARGIN) * 10) + 1):
                key = (i // 10, j // 10, (i % 10) * 10 + (j % 10))
                tile = self.tiles.setdefault(key, [{}, bytearray(), 0])
                idx = tile[0].setdefault(name, len(tile[0]))
                tile[1] += limit + varint(idx) + geom
                tile[2] += 1


def main(src, out):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    roads = Roads()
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
        header = bytearray(b"SPD1")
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
    main(sys.argv[1], sys.argv[2])
