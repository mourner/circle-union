# circle-union

A really fast library for computing the **union of geographic circles** as coverage polygons in JavaScript.

Given `N` points each with a radius, it computes their combined coverage area as a GeoJSON `MultiPolygon` — shells with holes — in milliseconds, even for tens of thousands of circles. Useful for things like cell-tower coverage, service-area maps, sensor ranges, or any "what's within `r` km of these points" question.

![](circle-union.jpg)

Rather than buffering each circle into a many-sided polygon and running a general-purpose boolean union, it works directly with the **arcs** that bound a union of disks — whose complexity is only `O(n)` — and does all geometry on the unit sphere. That makes it both fast and exact on a spherical Earth: no projection distortion, and no special cases in the math around the antimeridian or the poles.

[![Build Status](https://github.com/mourner/circle-union/actions/workflows/ci.yml/badge.svg)](https://github.com/mourner/circle-union/actions) [![Simply Awesome](https://img.shields.io/badge/simply-awesome-brightgreen.svg)](https://github.com/mourner/projects)

## Usage

```js
import {CircleUnion} from 'circle-union';

// reserve space for a known number of circles
const u = new CircleUnion(circles.length);

// add each circle (lng, lat in degrees, radius in km)
for (const {lng, lat, r} of circles) u.add(lng, lat, r);

// compute the union as a GeoJSON MultiPolygon
const geojson = u.geojson(); // {type: 'MultiPolygon', coordinates: [...]}
```

## Install

Install with NPM: `npm install circle-union`, then import as a module:

```js
import {CircleUnion} from 'circle-union';
```

Or use it directly in the browser with [jsDelivr](https://www.jsdelivr.com/esm):

```html
<script type="module">
    import {CircleUnion} from 'https://cdn.jsdelivr.net/npm/circle-union/+esm';
</script>
```

## API

#### `new CircleUnion(numItems)`

Creates a builder that will hold a given number of circles (`numItems`).

#### `u.add(lng, lat, r)`

Adds a circle centered at `lng`, `lat` (degrees) with radius `r` (km). Returns a zero-based index, or `-1` if `r` isn't a positive number (such circles are skipped). Throws if you add more circles than reserved.

#### `u.geojson([options])`

Computes the union and returns it as a GeoJSON `MultiPolygon` (`{type, coordinates}`). The boundary arcs are sampled into vertices adaptively. Accepts an optional options object:

- `tolerance`: maximum arc-to-chord deviation in km (`0.005`, ≈5 m, by default) — smaller values produce smoother, denser output.
- `minPoints`: floor on the number of vertices per full circle (`24` by default), so even tiny circles stay round.

Longitudes are wrapped to `[-180, 180]` and rings are not split, so a ring that crosses the antimeridian or encloses a pole needs splitting before planar rendering.

```js
const geojson = u.geojson({tolerance: 0.01, minPoints: 32});
```

#### `u.arcs()`

Returns the exact, resolution-independent arc topology behind the union, as nested GeoJSON-like arrays:

```
arc = [lng, lat, radius, startAngle, endAngle]
ring = [arc, ...]
polygon = [ring, ...]
result = [polygon, ...]
```

Radius is in km; angles are in radians, counterclockwise from east, with `endAngle > startAngle`. Each ring keeps the union's interior on its left, and each polygon lists its shell first, then holes. Use this if you want to render or measure the boundary without sampling it into line segments. Both `arcs()` and `geojson()` cache their work, so calling them repeatedly (or together) is cheap.

## Performance

Time to a GeoJSON `MultiPolygon` on a MacBook Pro (M1 Pro, Node v26), compared to unioning 24-segment circle polygons with [martinez-polygon-clipping](https://github.com/w8r/martinez) and `turf.union`, merged pairwise in a balanced tree (much faster than one by one):

workload | circle-union | martinez | turf
:-- | --: | --: | --:
cell towers, 23,467 circles | **7 ms** | 1.1 s | 31 s
spiral, 7,500 circles, 15 km | **18 ms** | 275 ms | 7.3 s
spiral, 7,500 circles, 50 km | **42 ms** | 238 ms | 9.3 s

_Cell towers_ is an [OpenCelliD](https://opencellid.org) export over Ukraine with mixed radii, where most circles are hidden inside bigger ones. _Spiral_ is equal circles 5 km apart, so every circle overlaps dozens to hundreds of others. Cost there grows with the number of overlapping pairs, so polygon clippers catch up at very large radii (around 200 km in this setup). With 24 segments, the polygon libraries also do less work than circle-union, whose output is accurate to a few meters.

## Development

```sh
npm test          # invariants + golden area + independent oracle checks (~2 s, deterministic)
npm run bench     # full-pipeline timing on the cell-tower fixture and dense spirals
npm run preview   # static-serve the repo, then open http://localhost:8000/preview/
```

Correctness is verified against an independent brute-force membership oracle — a point is in the union iff it lies inside some disk — that shares no code with the arc algorithm, and the union area is pinned to a golden snapshot.
