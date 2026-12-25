"""The limit of every road of an OpenStreetMap extract, in each direction, with how it is known.

    python limites.py region.osm.pbf data/ region.npz            compute
    python limites.py region.osm.pbf data/ [region.npz] --measure    hide known limits, compute them again, compare

`data/` holds what fetch.py downloads (sources.json). For each piece of road and each direction, the first
of these that answers:
    1. the limit written in OpenStreetMap;
    2. the limit published by the department or the city (sources.json, "files");
    3. an estimate learned from the roads of the region whose limit is known, from the signs along the road, the
       built-up areas, the department and the known limits around.
1 and 2 are known, 3 is assumed. Where the signs of a road tell a whole story (a limit begun by a sign and ended by
another, a built-up area entered and left), the estimate is held to it (signed).
"""
import collections
import csv
import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
RULES = json.loads((HERE / "limits.json").read_text(encoding="utf-8"))
SOURCES = json.loads((HERE / "sources.json").read_text(encoding="utf-8"))
DEPARTMENTS = json.loads((HERE / "departements.json").read_text(encoding="utf-8"))
AT_90 = dict(DEPARTMENTS["at_90"])
for day, new in sorted(DEPARTMENTS["from"].items()):
    if time.strftime("%Y-%m-%d") >= day:
        AT_90.update(new)
CLASSES = [c for c in RULES["highways"] if c not in ("service", "road")]
CLASS = {c: i for i, c in enumerate(CLASSES)}
TAGS = ("maxspeed", "maxspeed:forward", "maxspeed:backward", "oneway", "junction", "name", "ref", "lanes", "lit",
        "sidewalk", "surface", "bridge", "tunnel")
SIGN_REACH = 2000      # metres a limit sign holds when nothing ends it
CELL = 2000            # 1e-6 degree, the grid that finds the roads near a point
GRID = 0.00025         # degree, the grid of the built-up areas
T0 = time.time()


def log(*a):
    print(f"{time.time() - T0:5.0f} s ", *a, flush=True)


def parse(raw):
    """'50', 'FR:urban', '30 mph' -> km/h, 0 when it says none."""
    v = str(raw if raw is not None else "").strip().lower()
    if v in RULES["no_value"]:
        return 0
    if v in RULES["named"]:
        return RULES["named"][v]
    if ":" in v:
        v = v.split(":", 1)[1]
    m = re.match(r"\D*(\d+)", v)
    if not m:
        return 0
    n = int(m[1])
    n = round(n * RULES["mph_to_kmh"]) if "mph" in v else n
    return n if 0 < n <= 130 else 0


def written(tags):
    """The limit written in OpenStreetMap, (in the way's direction, against it), 0 when unknown."""
    both = parse(tags.get("maxspeed")) or RULES["highway_default"].get(tags.get("highway"), 0)
    return parse(tags.get("maxspeed:forward")) or both, parse(tags.get("maxspeed:backward")) or both


def oneway(tags):
    if tags.get("oneway") == "-1":
        return -1
    return 1 if tags.get("oneway") in ("yes", "1", "true") or tags.get("junction") == "roundabout" \
        or tags.get("highway") == "motorway" else 0


# ---------------------------------------------------------------- reading the extract

def read(src):
    import osmium
    ways, built, places = [], [], []

    class Handler(osmium.SimpleHandler):
        def way(self, w):
            c = CLASS.get(w.tags.get("highway"))
            if c is None:
                return
            pts = []
            for n in w.nodes:
                if not n.location.valid():
                    return
                pts.append((n.ref, round(n.lat * 1e6), round(n.lon * 1e6)))
            if len(pts) < 2:
                return
            tags = {k: w.tags[k] for k in TAGS if k in w.tags}
            tags["highway"] = w.tags["highway"]
            ways.append((w.id, c, tags, pts))

        def area(self, a):
            if a.tags.get("landuse") == "residential":
                for r in a.outer_rings():
                    built.append([(n.lat, n.lon) for n in r])

        def node(self, n):
            p = n.tags.get("place")
            if p in ("city", "town", "village", "hamlet"):
                places.append((("hamlet", "village", "town", "city").index(p), n.location.lat, n.location.lon))
    Handler().apply_file(str(src), locations=True, idx="flex_mem")
    return ways, built, places


class Network:
    """The roads of same reference or name put end to end, in metres along them."""

    def __init__(self, ways):
        self.ways = ways
        self.lat0 = float(np.mean([w[3][0][1] for w in ways[::20]])) / 1e6
        self.ky = 0.11132
        self.kx = self.ky * math.cos(math.radians(self.lat0))
        key = []
        for _, c, t, _p in ways:
            r = t.get("ref")
            key.append(("r", r.split(";")[0].replace(" ", "")) if r else ("n", t["name"]) if t.get("name") else ("c", c))
        ends, self.degree = collections.defaultdict(list), collections.Counter()
        for i, w in enumerate(ways):
            closed = w[3][0][0] == w[3][-1][0]
            for e, p in ((0, w[3][0]), (1, w[3][-1])):
                if not closed:
                    ends[key[i], p[0]].append((i, e))
                    self.degree[p[0]] += 1
            for p in w[3][1:-1]:
                self.degree[p[0]] += 2
        after = {}
        for l in ends.values():
            if len(l) == 2 and l[0][0] != l[1][0]:
                after[l[0]], after[l[1]] = l[1], l[0]
        used = [False] * len(ways)

        def walk(i, e):
            out = []
            while (i, e) in after:
                i, f = after[i, e]
                if used[i]:
                    break
                used[i] = True
                out.append((i, f == 0))
                e = 1 - f
            return out
        self.chains, self.near = [], collections.defaultdict(list)
        self.place = {}                                   # way -> (chain, runs along it, start, end)
        for i in range(len(ways)):
            if used[i]:
                continue
            used[i] = True
            a = walk(i, 0)
            links = [(j, not s) for j, s in reversed(a)] + [(i, True)] + walk(i, 1)
            self._lay(links)

    def _lay(self, links):
        ci, P, S, W, s = len(self.chains), [], [], [], 0.0
        for i, along in links:
            pts = self.ways[i][3] if along else self.ways[i][3][::-1]
            a = s
            for j, (_nd, y, x) in enumerate(pts):
                if P and j == 0:
                    continue
                if P:
                    s += math.hypot((y - P[-1][0]) * self.ky, (x - P[-1][1]) * self.kx)
                P.append((y, x))
                S.append(s)
            W.append((i, along, a, s))
            self.place[i] = (ci, along, a, s)
        self.chains.append((P, S, W))
        for j in range(len(P) - 1):
            (y1, x1), (y2, x2) = P[j], P[j + 1]
            for a in range(min(y1, y2) // CELL, max(y1, y2) // CELL + 1):
                for b in range(min(x1, x2) // CELL, max(x1, x2) // CELL + 1):
                    self.near[a, b].append((ci, j))

    def at(self, ci, s):
        P, S, _ = self.chains[ci]
        j = min(max(int(np.searchsorted(S, s)) - 1, 0), len(P) - 2)
        u = (s - S[j]) / ((S[j + 1] - S[j]) or 1)
        return P[j][0] + u * (P[j + 1][0] - P[j][0]), P[j][1] + u * (P[j + 1][1] - P[j][1])

    def around(self, y, x, reach):
        """The roads within reach metres of a point: chain -> (distance, metres along it, signed offset, heading)."""
        out = {}
        a0, b0 = int(y // CELL), int(x // CELL)
        for a in (a0 - 1, a0, a0 + 1):
            for b in (b0 - 1, b0, b0 + 1):
                for ci, j in self.near.get((a, b), ()):
                    P, S, _ = self.chains[ci]
                    (y1, x1), (y2, x2) = P[j], P[j + 1]
                    ax, ay = (x1 - x) * self.kx, (y1 - y) * self.ky
                    dx, dy = (x2 - x1) * self.kx, (y2 - y1) * self.ky
                    q = dx * dx + dy * dy
                    if not q:
                        continue
                    u = max(0, min(1, -(ax * dx + ay * dy) / q))
                    d = math.hypot(ax + u * dx, ay + u * dy)
                    if d < reach and (ci not in out or d < out[ci][0]):
                        r = math.sqrt(q)
                        out[ci] = (d, S[j] + u * r, (dy * ax - dx * ay) / r, (dx / r, dy / r))    # offset > 0: on the left
        return out

    def way_at(self, ci, s):
        for w in self.chains[ci][2]:
            if s <= w[3]:
                return w
        return self.chains[ci][2][-1]


# ---------------------------------------------------------------- signs

RANK = {"motorway": 0, "trunk": 0, "primary": 0, "secondary": 1, "tertiary": 2, "unclassified": 4, "residential": 5}


def nearest(net, y, x, reach, heading=None):
    """The road a sign stands on: near, and rather a main road than a side street."""
    best = None
    for ci, (d, s, off, h) in net.around(y, x, reach).items():
        c = net.ways[net.way_at(ci, s)[0]][2]["highway"]
        cost = d + 1.5 * RANK.get(c, 3)
        if heading:
            cost += 25 * (1 - abs(h[0] * heading[0] + h[1] * heading[1]))
        if best is None or cost < best[0]:
            best = (cost, ci, d, s, off, h)
    return best and best[1:]


def signs(net, data):
    """chain -> [(metres along it, direction it speaks to, {sign: value}, repeated)] in order."""
    found = collections.defaultdict(list)
    lat = [w[3][0][1] for w in net.ways]
    lon = [w[3][0][2] for w in net.ways]
    box = min(lat), max(lat), min(lon), max(lon)
    one = re.compile(r'"([^"]+)"=>(?:"([^"]*)"|NULL)')
    some = {s.upper() for s in SOURCES["signs"]["only_some_vehicles"] + SOURCES["signs"]["elsewhere"]}
    count = collections.Counter()
    for f in sorted((data / "signs").rglob("*.csv")):
        with open(f, encoding="utf-8") as h:
            for r in csv.DictReader(h):
                la, lo = r["coords"].split(",")
                y, x = float(la) * 1e6, float(lo) * 1e6
                if not (box[0] <= y <= box[1] and box[2] <= x <= box[3]):
                    continue
                post = one.findall(r["code"])
                kinds = {k.upper() for k, _ in post}
                if kinds & some:
                    count["for some vehicles, or further on"] += 1
                    continue
                n = nearest(net, y, x, 22)
                if not n:
                    count["on no road"] += 1
                    continue
                ci, _d, s, off, _h = n
                i, along, _a, _b = net.way_at(ci, s)
                o = oneway(net.ways[i][2])
                dirn = (o if along else -o) if o else 0 if abs(off) < 2.5 else -1 if off > 0 else 1
                v = {k.upper(): parse(val) for k, val in post if k.upper() in ("B14", "B33", "B31", "EB10", "EB20")}
                if v:
                    found[ci].append([s, dirn, v, "M9Z" in kinds, off])
                    count["placed"] += 1
    # A post in the middle of the road by the rounding of its coordinates speaks to the direction its neighbour does not.
    for l in found.values():
        l.sort(key=lambda e: e[0])
        for e in l:
            if e[1] == 0:
                near = [q for q in l if q[1] and abs(q[0] - e[0]) < 25]
                if near:
                    q = min(near, key=lambda q: abs(q[0] - e[0]))
                    e[1] = -q[1]
    log("signs", dict(count))
    return found


def zones(l):
    """From the signs of a road: where a built-up area begins or ends, and where each limit sign holds, per direction."""
    bounds, held = [], {1: [], -1: []}
    for s, d, v, _again, _o in l:
        if d and ("EB10" in v) != ("EB20" in v):
            bounds.append((s, d if "EB10" in v else -d))          # +1: built up beyond s
    for d in (1, -1):
        mine = sorted((e for e in l if e[1] == d), key=lambda e: e[0] * d)
        facing = [e for e in l if e[1] == -d]
        for a, (s, _d, v, _again, _o) in enumerate(mine):
            n = v.get("B14")
            if not n:
                continue
            end = None
            for s2, _d2, v2, _a2, _o2 in mine[a + 1:]:
                if abs(s2 - s) < 15 and set(v2) <= {"B14"}:
                    continue
                end = s2
                break
            sure = end is not None and abs(end - s) <= SIGN_REACH
            if not sure:
                # No sign ends it: where the same limit begins for who comes the other way.
                o = [e[0] for e in facing if (e[0] - s) * d > 60 and abs(e[0] - s) < SIGN_REACH
                     and e[2].get("B14") == n and not e[3]]
                sure = bool(o)
                end = (max(o) if d > 0 else min(o)) if o else s + d * SIGN_REACH
            held[d].append((min(s, end), max(s, end), n, s, sure))
    return bounds, held


# ---------------------------------------------------------------- published files

def published(net, data):
    """(way, direction) -> [(from, to, limit)] in metres along its chain."""
    import geopandas
    out = collections.defaultdict(list)
    lat = [w[3][0][1] for w in net.ways]
    lon = [w[3][0][2] for w in net.ways]
    box = (min(lon) / 1e6, min(lat) / 1e6, max(lon) / 1e6, max(lat) / 1e6)
    for src in SOURCES["files"]:
        f = data / "files" / (src["name"] + "." + src["ext"])
        if not f.exists():
            continue
        t = geopandas.read_file(f, **({"layer": src["layer"]} if "layer" in src else {}))
        t = t[t.geometry.notna()].to_crs(4326).cx[box[0]:box[2], box[1]:box[3]]
        if not len(t):
            continue
        words, placed = src.get("words", {}), 0
        votes = collections.defaultdict(list)
        for r in t.itertuples(index=False):
            r = dict(zip(t.columns, r))
            if "forward" in src:
                vals = {1: parse(r[src["forward"]]) if int(r[src["forward"]] or -1) > 0 else 0,
                        -1: parse(r[src["backward"]]) if int(r[src["backward"]] or -1) > 0 else 0}
            else:
                n = words.get(str(r[src["limit"]]).strip()) or parse(r[src["limit"]])
                d = str(r.get(src.get("direction", ""), "") or "")
                vals = {1: n if d != src.get("backward_is") else 0, -1: n if d != src.get("forward_is") else 0}
            if not any(vals.values()):
                continue
            g = r["geometry"]
            for line in getattr(g, "geoms", [g]):
                c = [(p[1] * 1e6, p[0] * 1e6) for p in line.coords]
                for (y1, x1), (y2, x2) in zip(c, c[1:]):
                    dx, dy = (x2 - x1) * net.kx, (y2 - y1) * net.ky
                    q = math.hypot(dx, dy)
                    if not q:
                        continue
                    n = max(1, round(q / 20))
                    for k in range(n):
                        u = (k + .5) / n
                        near = nearest(net, y1 + u * (y2 - y1), x1 + u * (x2 - x1), 10, (dx / q, dy / q))
                        if not near:
                            continue
                        ci, _d, s, _off, h = near
                        dot = h[0] * dx / q + h[1] * dy / q
                        if abs(dot) < 0.9:
                            continue
                        for d, v in vals.items():
                            if v:
                                votes[ci, d if dot > 0 else -d].append((s, v, q / n))
        for (ci, d), l in votes.items():
            l.sort()
            run = [l[0]]
            for q in l[1:] + [(1e18, 0, 0)]:
                if q[1] == run[-1][1] and q[0] - run[-1][0] < 45:
                    run.append(q)
                    continue
                a, b = run[0][0] - run[0][2] / 2, run[-1][0] + run[-1][2] / 2
                if b - a > 30:
                    out[ci, d].append((a, b, run[0][1]))
                    placed += b - a
                run = [q]
        log("published", src["name"], round(placed / 1000), "km of road and direction")
    return out


# ---------------------------------------------------------------- what surrounds a road

class Surroundings:
    def __init__(self, net, built, places, data):
        from PIL import Image, ImageDraw
        from scipy import ndimage
        import shapely
        lat = [w[3][0][1] / 1e6 for w in net.ways]
        lon = [w[3][0][2] / 1e6 for w in net.ways]
        self.y0, self.x0 = min(lat) - .02, min(lon) - .02
        self.h, self.w = int((max(lat) + .02 - self.y0) / GRID) + 1, int((max(lon) + .02 - self.x0) / GRID) + 1
        im = Image.new("L", (self.w, self.h))
        draw = ImageDraw.Draw(im)
        for p in built:
            if len(p) > 2:
                draw.polygon([((lo - self.x0) / GRID, (la - self.y0) / GRID) for la, lo in p], fill=1)
        b = np.asarray(im, dtype=np.uint8)
        self.shares = [ndimage.uniform_filter(b.astype(np.float32), n, mode="constant") for n in (3, 9, 33)]
        lab, n = ndimage.label(ndimage.binary_dilation(b, iterations=2))
        area = np.bincount(lab.ravel(), weights=b.ravel()) * (GRID * 111.32) ** 2 * math.cos(math.radians(net.lat0)) * 100
        area[0] = 0
        self.lab, self.area = lab, area
        roads = np.zeros((self.h, self.w), np.float32)           # crossings
        for w in net.ways:
            for nd, y, x in (w[3][0], w[3][-1]):
                if net.degree[nd] > 2:
                    i, j = self.cell(y, x)
                    roads[i, j] = 1
        self.crossings = ndimage.uniform_filter(roads, 17, mode="constant") * 17 * 17
        self.places = np.array([(la * 111.32, lo * 111.32 * math.cos(math.radians(net.lat0)), k) for k, la, lo in places] or [(0, 0, 0)])
        from scipy.spatial import cKDTree
        self.k = math.cos(math.radians(net.lat0))
        v = self.places[self.places[:, 2] >= 1]
        self.villages = cKDTree((v if len(v) else self.places)[:, :2])
        self.hamlets = cKDTree(self.places[:, :2])
        d = json.loads((data / "departments.geojson").read_text(encoding="utf-8"))
        self.codes = [f["properties"]["code"] for f in d["features"]]
        self.tree = shapely.STRtree([shapely.geometry.shape(f["geometry"]) for f in d["features"]])
        self.shapely = shapely

    def cell(self, y, x):
        return min(max(int((y / 1e6 - self.y0) / GRID), 0), self.h - 1), min(max(int((x / 1e6 - self.x0) / GRID), 0), self.w - 1)

    def departments(self, ys, xs):
        q = self.shapely.points(np.asarray(xs) / 1e6, np.asarray(ys) / 1e6)
        a, b = self.tree.query(q, predicate="within")
        out = np.full(len(q), -1)
        out[a] = b
        return out


# ---------------------------------------------------------------- pieces and what is said of each

NAMES = ("class", "letter", "share90", "oneway", "lanes", "lit", "sidewalk", "roundabout", "way_m", "chain_m", "bend",
         "built25", "built100", "built400", "built_ha", "crossings", "village_km", "place_km",
         "behind_built", "behind_m", "ahead_built", "ahead_m", "sign", "sign_m", "sign_sure", "other_sign", "next_sign", "next_m",
         "back", "back_m", "front", "front_m", "street20", "street30", "street50", "street80")
LETTERS = {"A": 0, "N": 1, "D": 2, "M": 2, "C": 3, "V": 3}


def pieces(net, sur, found, files):
    """Each road cut where a sign, a file or the edge of a built-up area may change its limit."""
    P = []
    for ci, (_P, S, W) in enumerate(net.chains):
        bounds, held = zones(found[ci]) if ci in found else ((), {1: (), -1: ()})
        marks = {b[0] for b in bounds} | {q for d in (1, -1) for h in held[d] for q in h[:2]} \
            | {q for d in (1, -1) for h in files.get((ci, d), ()) for q in h[:2]}
        for i, along, a, b in W:
            cuts = {a, b} | {m for m in marks if a + 5 < m < b - 5}
            if b - a > 300:                                      # long: also where the houses begin
                k, was, last = int((b - a) // 50), None, a
                for q in range(k + 1):
                    s = a + (q + .5) * (b - a) / (k + 1)
                    y, x = net.at(ci, s)
                    now = sur.shares[1][sur.cell(y, x)] > .25
                    if was is not None and now != was and s - last > 150 and b - s > 100:
                        cuts.add(s - 25)
                        last = s
                    was = now
            cuts = sorted(cuts)
            for s1, s2 in zip(cuts, cuts[1:]):
                P.append((ci, i, along, s1, s2, bounds, held))
    return P


def around(bounds, m, d):
    """Behind and ahead of m for who goes in direction d: whether the nearest edge there says built up, and how far."""
    lo, hi = [q for q in bounds if q[0] <= m], [q for q in bounds if q[0] > m]
    lo, hi = (lo and max(lo, key=lambda q: q[0])), (hi and min(hi, key=lambda q: q[0]))
    a = [lo[1] > 0, m - lo[0]] if lo else [np.nan, np.nan]
    b = [hi[1] < 0, hi[0] - m] if hi else [np.nan, np.nan]
    return (a, b) if d > 0 else (b, a)


def holds(held, m, d):
    """The last limit sign passed in direction d that still holds at m."""
    now = [h for h in held[d] if h[0] <= m <= h[1]]
    return max(now, key=lambda h: h[3] * d) if now else None


def describe(net, sur, P, limits, hidden=None):
    """One row per piece and direction (NAMES). limits: way -> (along it, against it), 0 unknown; hidden: ways whose
    limit is not to be used."""
    seen = {i: v for i, v in limits.items() if any(v) and (hidden is None or i not in hidden)}
    # Known limits of the small streets around, on a grid of 1 km.
    grid = collections.defaultdict(lambda: np.zeros(4))
    for i, v in seen.items():
        if net.ways[i][1] >= CLASS["unclassified"]:
            _nd, y, x = net.ways[i][3][len(net.ways[i][3]) // 2]
            n = max(v)
            grid[y // 9000, x // 12500][0 if n <= 20 else 1 if n <= 30 else 2 if n <= 50 else 3] += 1
    X = np.full((len(P) * 2, len(NAMES)), np.nan, np.float32)
    mid = [net.at(p[0], (p[3] + p[4]) / 2) for p in P]
    xy = np.array([(y * 111.32 / 1e6, x * 111.32 / 1e6 * sur.k) for y, x in mid])
    vil, pla = sur.villages.query(xy)[0], sur.hamlets.query(xy)[0]
    dep = sur.departments([m[0] for m in mid], [m[1] for m in mid])
    chain_known = {}
    for n, (ci, i, along, s1, s2, bounds, held) in enumerate(P):
        _id, c, t, pts = net.ways[i]
        y, x = mid[n]
        m = (s1 + s2) / 2
        g = sur.cell(y, x)
        ref = (t.get("ref") or " ")[0]
        a, b = net.place[i][2:4]
        straight = math.hypot((pts[0][1] - pts[-1][1]) * net.ky, (pts[0][2] - pts[-1][2]) * net.kx)
        lanes = parse(t.get("lanes"))
        o = oneway(t)
        o = o if along else -o
        gy, gx = int(y) // 9000, int(x) // 12500
        streets = sum((grid.get((gy + p, gx + q), 0) for p in (-1, 0, 1) for q in (-1, 0, 1)), np.zeros(4))
        base = [c, LETTERS.get(ref, 4), AT_90.get(sur.codes[dep[n]], 0) if dep[n] >= 0 else np.nan, abs(o), lanes or np.nan,
                1 if t.get("lit") == "yes" else 0 if t.get("lit") else np.nan,
                0 if t.get("sidewalk") in ("no", "none") else 1 if t.get("sidewalk") else np.nan,
                t.get("junction") == "roundabout", b - a, net.chains[ci][1][-1], (b - a) / max(straight, 1),
                sur.shares[0][g], sur.shares[1][g], sur.shares[2][g], sur.area[sur.lab[g]], sur.crossings[g], vil[n], pla[n]]
        if ci not in chain_known:
            chain_known[ci] = [(q[2], q[3], seen[q[0]] if q[1] else seen[q[0]][::-1]) for q in net.chains[ci][2] if q[0] in seen]
        ck = chain_known[ci]
        sv = list(streets / streets.sum()) if streets.sum() >= 3 else [np.nan] * 4
        for k, d in ((0, 1), (1, -1)):
            if o and o != d:
                continue
            be, ah = around(bounds, m, d)
            now = holds(held, m, d)
            opp = holds(held, m, -d)
            nx = [h for h in held[d] if (h[3] - m) * d > 0]
            nx = min(nx, key=lambda h: abs(h[3] - m)) if nx else None
            r = 0 if d > 0 else 1
            kb = [q for q in ck if (q[1] <= m if d > 0 else q[0] >= m) and q[2][r]]
            kf = [q for q in ck if (q[0] >= m if d > 0 else q[1] <= m) and q[2][r]]
            kb = min(kb, key=lambda q: abs((q[1] if d > 0 else q[0]) - m)) if kb else None
            kf = min(kf, key=lambda q: abs((q[0] if d > 0 else q[1]) - m)) if kf else None
            X[2 * n + k] = base + be + ah + [
                now[2] if now else np.nan, abs(m - now[3]) if now else np.nan, now[4] if now else np.nan,
                opp[2] if opp else np.nan, nx[2] if nx else np.nan, abs(nx[3] - m) if nx else np.nan,
                kb[2][r] if kb else np.nan, min(abs(kb[0] - m), abs(kb[1] - m)) if kb else np.nan,
                kf[2][r] if kf else np.nan, min(abs(kf[0] - m), abs(kf[1] - m)) if kf else np.nan] + sv
    return X


def truth(P, limits):
    """The known limit of each piece in each direction, 0 when unknown."""
    y = np.zeros(len(P) * 2, np.int32)
    for n, (_ci, i, along, *_r) in enumerate(P):
        v = limits[i] if along else limits[i][::-1]
        y[2 * n], y[2 * n + 1] = v
    return y


VALUES = np.array([20, 30, 50, 70, 80, 90, 110, 130])


def learn(X, y, w):
    from sklearn.ensemble import HistGradientBoostingClassifier
    k = np.isin(y, VALUES) & ~np.isnan(X[:, 0])
    idx = np.flatnonzero(k)
    if len(idx) > 250_000:
        idx = np.random.default_rng(0).choice(idx, 250_000, replace=False)
    m = HistGradientBoostingClassifier(max_iter=150, learning_rate=0.1, max_leaf_nodes=31, min_samples_leaf=40,
                                       l2_regularization=1.0, early_stopping=False, random_state=0,
                                       categorical_features=[0, 1])
    m.fit(X[idx], y[idx], sample_weight=np.sqrt(w[idx]))
    return m


def smooth(P, X, logp, turn, change):
    """The most likely sequence of limits along each road: a limit does not change without a reason, and changes more
    easily where a sign stands (`turn`). logp: one row per piece and direction, one column per limit."""
    out = np.zeros(len(logp), np.int32)
    n, start = len(P), 0
    while start < n:
        end = start
        while end < n and P[end][0] == P[start][0]:
            end += 1
        for k in (0, 1):
            rows = [2 * q + k for q in range(start, end) if not np.isnan(X[2 * q + k, 0])]
            if not rows:
                continue
            if len(rows) == 1:
                out[rows[0]] = logp[rows[0]].argmax()
                continue
            score, back = logp[rows[0]].copy(), []
            for r in rows[1:]:
                stay, best = score, score.argmax()
                pay = change * (.35 if turn[r // 2] else 1)
                take = score[best] - pay > stay
                back.append(np.where(take, best, np.arange(len(score))))
                score = np.where(take, score[best] - pay, stay) + logp[r]
            q = int(score.argmax())
            for r, b in zip(rows[::-1], back[::-1] + [None]):
                out[r] = q
                if b is not None:
                    q = int(b[q])
        start = end
    return out


def turns(P):
    """Whether a piece begins at a sign or at the edge of a built-up area, and not where OpenStreetMap cuts the way."""
    out = np.zeros(len(P), bool)
    for n in range(1, len(P)):
        ci, i, _a, s1, _b, bounds, held = P[n]
        out[n] = P[n - 1][0] == ci and (P[n - 1][1] == i or any(abs(b[0] - s1) < 30 for b in bounds)
                                        or any(abs(q - s1) < 30 for d in (1, -1) for h in held[d] for q in h[:2]))
    return out


HELD = 12              # what an estimate costs that contradicts the signs


def signed(X, classes):
    """What the signs rule out, as a cost per piece and limit. A limit of 70 or more begun by a sign and ended by another
    holds between them. (At 30 and 50 the sign often stands at the mouth of a side street: the estimate weighs it.)
    Between the entry and the exit of a built-up area the limit is 50 at most; between two built-up areas, on a road
    whose signs are known, it is the ordinary one of the open road, unless a sign says otherwise."""
    f = {k: X[:, NAMES.index(k)] for k in ("sign", "sign_sure", "behind_built", "ahead_built", "behind_m", "ahead_m")}
    far = f["behind_m"] + f["ahead_m"]
    limit = (f["sign_sure"] == 1) & (f["sign"] >= 70)
    town = ~limit & (f["behind_built"] == 1) & (f["ahead_built"] == 1) & (far < 4000)
    country = np.isnan(f["sign"]) & (f["behind_built"] == 0) & (f["ahead_built"] == 0) & (far < 15000)
    out = np.zeros((len(X), len(classes)))
    out[limit] = HELD * (classes[None, :] != f["sign"][limit, None])
    out[town] = HELD * (classes > 50)
    out[country] = HELD * (classes < 80)
    return out


CHANGE = 1.5           # what a change of limit costs in the sequence, chosen on the measured regions


def sequence(P, X, m, y, w):
    """The estimate of every piece, the known ones (y > 0) being held to what they are."""
    logp = np.zeros((len(X), len(m.classes_)))
    there = np.flatnonzero(~np.isnan(X[:, 0]))
    logp[there] = np.log(np.clip(m.predict_proba(X[there]), 1e-4, 1)) * np.clip(w[there] / 100, .3, 1.5)[:, None]
    logp[there] -= signed(X[there], m.classes_)
    for c, v in enumerate(m.classes_):
        logp[y == v] = -40
    for c, v in enumerate(m.classes_):
        logp[y == v, c] = 0
    return logp


def blocks(net, size, seed):
    """way -> a number in [0, 1), the same for the ways of one square of `size` 1e-6 degree."""
    out = np.zeros(len(net.ways))
    for i, w in enumerate(net.ways):
        _nd, y, x = w[3][len(w[3]) // 2]
        out[i] = ((y // size) * 73856093 ^ (x // size) * 19349663 ^ seed * 83492791) % 1000 / 1000
    return out


def prepare(src, data):
    import pickle
    cache = Path(str(src) + ".ways")
    if cache.exists():
        ways, built, places = pickle.loads(cache.read_bytes())
    else:
        ways, built, places = read(src)
        if "--keep" in sys.argv:
            cache.write_bytes(pickle.dumps((ways, built, places), 5))
    log("read", len(ways), "ways")
    net = Network(ways)
    log("roads laid end to end", len(net.chains))
    found = signs(net, data)
    files = published(net, data)
    sur = Surroundings(net, built, places, data)
    log("surroundings")
    P = pieces(net, sur, found, files)
    log("pieces", len(P))
    return net, sur, found, files, P


def measure(ready):
    """Hide the limits of half the squares of 2 km, learn on them outside the squares of 20 km kept for the
    comparison, and compare inside."""
    net, sur, found, files, P = ready
    limits = {i: written(w[2]) for i, w in enumerate(net.ways)}
    small, large = blocks(net, 18000, 1), blocks(net, 180000, 2)
    X = describe(net, sur, P, limits, {i for i in range(len(net.ways)) if small[i] < .5})
    y = truth(P, limits)
    way = np.repeat([p[1] for p in P], 2)
    w = np.repeat([p[4] - p[3] for p in P], 2)
    hide, test = small[way] < .5, large[way] < .3
    log("described")
    m = learn(X[hide & ~test], y[hide & ~test], w[hide & ~test])
    log("learned")
    t = np.flatnonzero(hide & test & (y > 0) & ~np.isnan(X[:, 0]))
    p = m.predict_proba(X[t])
    yy = np.where(hide, 0, y)
    logp = sequence(P, X, m, yy, w)
    turn = turns(P)
    for change in (0, .75, 1.5, 3):
        g = m.classes_[smooth(P, X, logp, turn, change)][t]
        print(f"a change costs {change}: exact {100 * (w[t] * (g == y[t])).sum() / w[t].sum():.1f} %")
        if change == CHANGE:
            best = g
    sure = p.max(1)
    return dict(X=X[t], y=y[t], w=w[t], best=best, sure=sure, alone=m.classes_[p.argmax(1)], proba=p, classes=m.classes_, way=way[t])


def report(r):
    X, y, w, best, sure = (r[k] for k in ("X", "y", "w", "best", "sure"))
    c = X[:, 0].astype(int)
    group = np.select([c <= 5, np.isin(c, [6, 7]), np.isin(c, [8, 9]), c == 10], ["main", "secondary", "tertiary", "unclassified"], "streets")

    def line(name, k, guess=best):
        if w[k].sum() < 5000:
            return
        ok = guess[k] == y[k]
        over = np.abs(guess[k] - y[k]) <= 10
        print(f"{name:42}{w[k].sum() / 1000:7.0f} km   exact {100 * (w[k] * ok).sum() / w[k].sum():3.0f} %   within 10 km/h {100 * (w[k] * over).sum() / w[k].sum():3.0f} %")
    for g in ("main", "secondary", "tertiary", "unclassified", "streets"):
        line("estimate, " + g, group == g)
    line("estimate, all", w > 0)
    for lo, hi in ((0, .5), (.5, .7), (.7, .8), (.8, .9), (.9, .95), (.95, 1.01)):
        line(f"  sure at {lo:.2f}-{hi:.2f}", (sure >= lo) & (sure < hi))
    k = signed(X, r["classes"]).any(1)
    line("held by the signs", k)
    line("  the estimate there without them", k, r["alone"])
    n = X[:, NAMES.index("sign")]
    line("  70 or more", k & (n >= 70))
    line("  built-up", k & ~(n >= 70) & (X[:, NAMES.index("behind_built")] == 1))
    line("  open road", k & ~(n >= 70) & (X[:, NAMES.index("behind_built")] == 0))
    bad = collections.Counter()
    for a, b, q in zip(y, best, w):
        if a != b:
            bad[int(a), int(b)] += q / 1000
    print("wrong (true, estimate) km:", [(k, round(v)) for k, v in bad.most_common(12)])


def compute(ready, name, out):
    net, sur, found, files, P = ready
    limits = {i: written(w[2]) for i, w in enumerate(net.ways)}
    small = blocks(net, 18000, 1)
    X = describe(net, sur, P, limits, {i for i in range(len(net.ways)) if small[i] < .5})
    y = truth(P, limits)
    way = np.repeat([p[1] for p in P], 2)
    w = np.repeat([p[4] - p[3] for p in P], 2)
    hide = small[way] < .5
    m = learn(X[hide], y[hide], w[hide])
    log("learned on", round(w[hide & (y > 0)].sum() / 1000), "km")
    X = describe(net, sur, P, limits)
    official = np.zeros(len(y), np.int32)
    for n, (ci, _i, _al, s1, s2, *_r) in enumerate(P):
        for k, d in ((0, 1), (1, -1)):
            for a, b, v in files.get((ci, d), ()):
                if a <= (s1 + s2) / 2 <= b:
                    official[2 * n + k] = v
    known = np.where(y > 0, y, official)
    logp = sequence(P, X, m, known, w)
    guess = m.classes_[smooth(P, X, logp, turns(P), CHANGE)]
    link = np.array([net.ways[i][2]["highway"].endswith("_link") for i in way])
    there = ~np.isnan(X[:, 0])
    # A slip road slows from one limit to another: nothing says where, so nothing is assumed there.
    limit = np.where(known > 0, known, np.where(link | ~there, 0, guess))
    rows = collections.defaultdict(list)
    for n, (_ci, i, along, s1, s2, *_r) in enumerate(P):
        if all(limits[i]):
            continue                                             # written: build.py reads it itself
        a, b = net.place[i][2:4]
        f, t = (s1 - a) / max(b - a, .1), (s2 - a) / max(b - a, .1)
        l, r = int(limit[2 * n]), int(limit[2 * n + 1])
        la, ra = bool(l and not known[2 * n]), bool(r and not known[2 * n + 1])
        if not along:
            f, t, l, r, la, ra = 1 - t, 1 - f, r, l, ra, la
        rows[i].append((f, t, l, r, la + 2 * ra))
    table = []
    for i, l in rows.items():
        l.sort()
        m2 = [list(l[0])]
        for q in l[1:]:
            if q[2:] == tuple(m2[-1][2:]):
                m2[-1][1] = q[1]
            else:
                m2.append(list(q))
        table += [(net.ways[i][0], *q) for q in m2]
    table.sort()
    np.savez_compressed(out, way=np.array([t[0] for t in table], np.int64),
                        start=np.array([t[1] for t in table], np.float32), end=np.array([t[2] for t in table], np.float32),
                        along=np.array([t[3] for t in table], np.uint8), against=np.array([t[4] for t in table], np.uint8),
                        flags=np.array([t[5] for t in table], np.uint8))
    total = w[there].sum() / 100
    print(f"{name}: written {w[there & (y > 0)].sum() / total:.0f} %, published {w[there & (y == 0) & (official > 0)].sum() / total:.1f} %, "
          f"assumed {w[there & (limit > 0) & (known == 0)].sum() / total:.0f} %, unknown {w[there & (limit == 0)].sum() / total:.0f} % of {total / 10:.0f} km and direction")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    src, data = Path(args[0]), Path(args[1])
    ready = prepare(src, data)
    if "--measure" in sys.argv:
        report(measure(ready))
    if len(args) > 2:
        Path(args[2]).parent.mkdir(parents=True, exist_ok=True)
        compute(ready, src.name, Path(args[2]))
