#!/bin/sh
# Download an OpenStreetMap extract of France: sh extract.sh france/picardie out.osm.pbf
# Geofabrik first; it refuses some of GitHub's machines for as long as they run, so then OpenStreetMap France, which
# writes region names with underscores.
get() { curl -fL --connect-timeout 20 --retry 3 --retry-delay 15 --retry-all-errors -o "$2" "$1"; }
other=$(printf %s "$1" | tr - _)
get "${GEOFABRIK:-https://download.geofabrik.de/europe}/$1-latest.osm.pbf" "$2" ||
    get "https://download.openstreetmap.fr/extracts/europe/$other-latest.osm.pbf" "$2"
