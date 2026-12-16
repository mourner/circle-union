// Benchmark the full union pipeline end to end — `npm run bench`.
//
// Times the common public path: construct a CircleUnion, add every circle, then `geojson()` (build + arc
// topology + sampling — sampling is a tiny tail, so this also stands in for `arcs()`). Two workload shapes:
//   • the real OpenCelliD fixture (~23k disks, mixed radii, ~96% engulfed by a single larger disk);
//   • a dense equal-radius spiral (7.5k disks, 5 km apart; nothing engulfed), at two radii — cost here
//     tracks the number of overlapping pairs, which grows with r².
// Warmup runs let the JIT settle; we report the best (min) time — the most stable estimate of true cost on a
// noisy machine — plus the median. Each workload runs RUNS times or until TIME_BUDGET ms, whichever is first.
import {readFileSync} from 'node:fs';
import {CircleUnion} from '../index.js';
import {spiral} from '../test/fixtures/spiral.js';

const WARMUP = 3;
const RUNS = 30;
const TIME_BUDGET = 5000;

// The OpenCelliD Ukraine cell-tower sample (~23k disks); CSV columns are `lon,lat,range_m`.
function loadCells() {
    const lines = readFileSync(new URL('../test/fixtures/ukraine-cell-id.csv', import.meta.url), 'utf8').split('\n');
    const lng = new Float64Array(lines.length), lat = new Float64Array(lines.length), r = new Float64Array(lines.length);
    let n = 0;
    for (const line of lines) {
        if (!line) continue;
        const c = line.split(',');
        lng[n] = +c[0]; lat[n] = +c[1]; r[n] = +c[2] / 1000; // m → km
        n++;
    }
    return {lng: lng.subarray(0, n), lat: lat.subarray(0, n), r: r.subarray(0, n)};
}

/** @param {string} name @param {{lng: Float64Array, lat: Float64Array, r: Float64Array}} data */
function bench(name, {lng, lat, r}) {
    const n = lng.length;
    const times = [];
    const start = performance.now();
    for (let i = 0; i < WARMUP + RUNS; i++) {
        const t0 = performance.now();
        const u = new CircleUnion(n);
        for (let c = 0; c < n; c++) u.add(lng[c], lat[c], r[c]);
        u.geojson();
        if (i >= WARMUP) times.push(performance.now() - t0);
        if (times.length >= 5 && performance.now() - start > TIME_BUDGET) break;
    }
    times.sort((a, b) => a - b);
    const min = times[0].toFixed(2), median = times[times.length >> 1].toFixed(2);
    console.log(`${name.padEnd(28)} ${min.padStart(8)}ms min ${median.padStart(8)}ms median  (${times.length} runs)`);
}

console.log('circle-union benchmark — geojson() end to end\n');
const cells = loadCells();
bench(`cells (${cells.lng.length.toLocaleString()})`, cells);
bench('spiral 7,500 · 5 km · r 15', spiral(7500, 5, 15));
bench('spiral 7,500 · 5 km · r 50', spiral(7500, 5, 50));
