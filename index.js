
const RAD = Math.PI / 180;
const R = 6371; // mean Earth radius, km
const TWO_PI = 2 * Math.PI;
const NODE_SIZE = 8; // point-tree fan-out (8 beat 4, 16 and 32 across real and random workloads)

/**
 * @typedef {[number, number, number, number, number]} Arc
 *   `[lng, lat, radius, startAngle, endAngle]` — lng/lat°, radius km, angles in radians measured from east
 *   CCW, pre-unwrapped so `endAngle ≥ startAngle` and `sweep = endAngle − startAngle ∈ (0, 2π]`. A full
 *   circle is one `[…, 0, 2π]`.
 * @typedef {Arc[]} Ring          ordered CCW (interior on the left); empty only when the union is the whole sphere
 * @typedef {Ring[]} Polygon      shell first, then holes
 * @typedef {Polygon[]} Topology  what `arcs()` returns
 */

/**
 * Union of geographic disks. A Flatbush-style builder: reserve a circle count, `add` each circle, then read
 * the result as exact arc topology (`arcs()`) or sampled GeoJSON (`geojson()`). The heavy pipeline runs once
 * on the first read and is cached; only `geojson`'s sampling step re-runs per call.
 */
export class CircleUnion {
    /** @param {number} numItems number of circles to reserve space for */
    constructor(numItems) {
        if (!(numItems >= 0)) throw new Error('numItems must be a non-negative number.');
        this._lng = new Float64Array(numItems);
        this._lat = new Float64Array(numItems);
        this._r = new Float64Array(numItems);
        this._pos = 0;
        /** @type {Topology | null} */
        this._topology = null; // cached arc topology, invalidated by `add`
    }

    /**
     * Add a circle. Returns its index. Throws past the reserved count.
     * @param {number} lng longitude in degrees
     * @param {number} lat latitude in degrees
     * @param {number} r radius in km
     * @returns {number}
     */
    add(lng, lat, r) {
        if (this._pos >= this._lng.length) throw new Error('Added more circles than reserved.');
        const i = this._pos++;
        this._lng[i] = lng; this._lat[i] = lat; this._r[i] = r;
        this._topology = null;
        return i;
    }

    /** Run the heavy pipeline once and cache the arc topology. */
    _compute() {
        if (this._topology) return;
        const n = this._pos;
        if (n === 0) { this._topology = []; return; }
        const state = build(this._lng.subarray(0, n), this._lat.subarray(0, n), this._r.subarray(0, n));
        const scanResult = scan(state);
        const arcResult = arcs(state, scanResult);
        this._topology = stitch(state, scanResult, arcResult);
    }

    /**
     * Exact arc topology — resolution-independent. `[polygon, ...]`, polygon = `[ring, ...]`, ring =
     * `[arc, ...]`, arc = `[lng, lat, radius, startAngle, endAngle]` (see the `Arc` typedef). Cached.
     * @returns {Topology}
     */
    arcs() {
        this._compute();
        return /** @type {Topology} */ (this._topology);
    }

    /**
     * GeoJSON `MultiPolygon` sampled from the arc topology.
     * @param {{tolerance?: number, minPoints?: number}} [options] `tolerance`: max arc↔chord deviation in km
     *   (default 0.005 ≈ 5 m); `minPoints`: floor on vertices per full circle (default 24).
     * @returns {{type: 'MultiPolygon', coordinates: number[][][][]}}
     */
    geojson(options) {
        this._compute();
        return sample(/** @type {Topology} */ (this._topology), options);
    }
}

/**
 * Setup. Sorts circles by radius descending so the "larger circle owns the pair" rule collapses to `i < j`
 * and any engulfer is processed before what it engulfs. Precomputes per-circle 3-D unit vectors and
 * angular-radius trig and builds the spatial index, leaving the `scan` hot loop to pure dot/cross products.
 * Local tangent frames are left to `arcs`, which needs them only for the few circles that survive `scan`.
 * @param {Float64Array} lng
 * @param {Float64Array} lat
 * @param {Float64Array} r radius in km
 */
function build(lng, lat, r) {
    const n = lng.length;

    const order = sortByRadius(r);

    const slng = new Float64Array(n);
    const qlng = new Float64Array(n); // slng wrapped into [−180, 180] for the spatial index
    const slat = new Float64Array(n);
    const sr = new Float64Array(n);
    const cx = new Float64Array(n); // center unit vectors
    const cy = new Float64Array(n);
    const cz = new Float64Array(n);
    const cosR = new Float64Array(n); // cos/sin of angular radius ρ = r/R
    const sinR = new Float64Array(n);

    for (let i = 0; i < n; i++) {
        const o = order[i];
        const lngi = lng[o], lati = lat[o], ri = r[o];
        slng[i] = lngi;
        qlng[i] = lngi >= -180 && lngi <= 180 ? lngi : lngi - 360 * Math.round(lngi / 360);
        slat[i] = lati;
        sr[i] = ri;

        const latR = lati * RAD, lngR = lngi * RAD;
        const cosLat = Math.cos(latR), sinLat = Math.sin(latR);
        const cosLng = Math.cos(lngR), sinLng = Math.sin(lngR);
        cx[i] = cosLat * cosLng;
        cy[i] = cosLat * sinLng;
        cz[i] = sinLat;

        if (i > 0 && ri === sr[i - 1]) { // radii come sorted, and real data repeats them a lot
            cosR[i] = cosR[i - 1];
            sinR[i] = sinR[i - 1];
        } else {
            const rho = ri / R;
            cosR[i] = Math.cos(rho);
            sinR[i] = Math.sin(rho);
        }
    }
    const tree = buildTree(qlng, slat);

    return {n, lng: slng, qlng, lat: slat, r: sr, cx, cy, cz, cosR, sinR, tree};
}

/**
 * Single radius-descending pass over all owner pairs (`i < j`):
 *   - classify each overlapping pair; flag any circle fully engulfed by another as `covered` (globally
 *     redundant — excluded from all further work, both its own searches and as a target of others'). Exact
 *     duplicate centres count as engulfed by the first (largest) of them.
 *   - for each *properly* intersecting pair whose circles both survive the pass, solve the two planes ∩ sphere
 *     for the two boundary points `p± = α·cᵢ + β·cⱼ ± γ·n`, store them once under a stable integer ID shared
 *     by both circles' arc lists, and `union` the pair in a disjoint-set forest — the overlap graph's connected
 *     components *are* the union's, which `stitch` uses to nest holes into shells by grouping rather than by
 *     point-in-ring search.
 *
 * Point storage is interleaved `[x,y,z]` (points are always consumed as whole vectors). Pair storage is
 * `[i, j, baseId]` per proper pair; the pair's two points are `baseId` (the `+γ` root) and `baseId + 1`
 * (the `−γ` root). `component` holds a compacted component id (0…componentCount−1) per active circle;
 * engulfed (`covered`) circles get −1 (dropped, never contribute a ring).
 *
 * @param {ReturnType<typeof build>} state
 * @returns {{covered: Uint8Array, pairCount: number, coveredCount: number,
 *   points: Float64Array, pointCount: number, pairs: Int32Array,
 *   component: Int32Array, componentCount: number}}
 */
function scan(state) {
    const {n, qlng, lat, r, cx, cy, cz, cosR, sinR, tree} = state;
    const covered = new Uint8Array(n);
    let pairCount = 0, coveredCount = 0;

    // disjoint-set forest over circles (union by size + path halving, see dsuFind/dsuUnion).
    // Each proper pair unions its two endpoints; roots partition active circles into components.
    const parent = new Int32Array(n);
    const setSize = new Int32Array(n);
    for (let i = 0; i < n; i++) { parent[i] = i; setSize[i] = 1; }

    // growable interleaved buffers: points (x, y, z) and pairs (i, j, baseId).
    // pairCount doubles as the pair-write cursor.
    let points = new Float64Array(1 << 16);
    let pairs = new Int32Array(1 << 15);
    let np = 0; // point count

    // The owner sweep walks the point tree inline: a conservative lng/lat box around the cap of radius 2ρᵢ
    // (reaching every j with ρᵢ + ρⱼ ≥ dist, since ρⱼ ≤ ρᵢ) prunes nodes trig-free, and each leaf is classified
    // exactly on unit vectors. A circle is dead to later queries once processed or engulfed; `live` counts let
    // whole dead subtrees be skipped, which matters when most circles get engulfed (96% of the real fixture).
    // Proper pairs are only recorded here and solved after the sweep, once `covered` is final: about half of
    // them on real data involve a circle that a later, smaller owner still engulfs.
    const {nodeBoxes, live, levelOffset, leafItem, leafLng, leafLat, leafNode, B} = tree;
    const topLevel = levelOffset.length - 2;
    const stack = new Int32Array(2 * (topLevel + 1) * B + 2);
    let cand = new Int32Array(1 << 15); // candidate pairs (i, j)
    let nc = 0;

    /** Mark circle j dead; a node's ancestors only change when its live count drops to zero.
     *  @param {number} j */
    const kill = (j) => {
        let q = leafNode[j];
        for (let lv = 1; lv <= topLevel; lv++) {
            if (--live[levelOffset[lv] + q] !== 0) break;
            q = (q / B) | 0;
        }
    };

    for (let i = 0; i < n; i++) {
        if (covered[i]) continue;
        kill(i);
        const xi = cx[i], yi = cy[i], zi = cz[i], cosRi = cosR[i], sinRi = sinR[i];
        const lngi = qlng[i], lati = lat[i];

        // query box: the cap's lng half-width is asin(sin ρ / cos φ) unless it reaches a pole; a range
        // crossing the antimeridian gets a second, wrapped lng range (empty by default)
        const rho = 2 * r[i] / R;
        const dLat = rho / RAD * (1 + 1e-9) + 1e-9;
        const minLat = lati - dLat, maxLat = lati + dLat;
        let minLng = -Infinity, maxLng = Infinity, minLng2 = 0, maxLng2 = -1;
        const cosLat = Math.sqrt(xi * xi + yi * yi);
        const sinRho = Math.sin(rho);
        if (maxLat < 90 && minLat > -90 && sinRho < cosLat) {
            const dLng = Math.asin(sinRho / cosLat) / RAD * (1 + 1e-9) + 1e-9;
            minLng = lngi - dLng; maxLng = lngi + dLng;
            if (minLng < -180) { minLng2 = minLng + 360; maxLng2 = 180; } else if (maxLng > 180) { minLng2 = -180; maxLng2 = maxLng - 360; }
        }

        let sp = 0;
        stack[sp++] = 0;
        stack[sp++] = topLevel;
        while (sp > 0) {
            const level = stack[--sp];
            const q = stack[--sp];
            const c0 = q * B;
            if (level === 1) { // children are points
                const c1 = Math.min(c0 + B, n);
                for (let k = c0; k < c1; k++) {
                    const lj = leafLat[k], gj = leafLng[k];
                    // one branch for the whole box test: its outcome is hard to predict, unlike the separate tests
                    if (+(lj < minLat) | +(lj > maxLat) |
                        (+(gj < minLng) | +(gj > maxLng)) & (+(gj < minLng2) | +(gj > maxLng2))) continue;
                    const j = leafItem[k];
                    if (j <= i || covered[j]) continue;
                    const cij = xi * cx[j] + yi * cy[j] + zi * cz[j];
                    const cosProd = cosRi * cosR[j];
                    const sinProd = sinRi * sinR[j];
                    if (cij <= cosProd - sinProd) continue;
                    // engulfed — or an exact duplicate centre, which can round to either branch
                    if (cij >= cosProd + sinProd || (gj === lngi && lj === lati)) {
                        covered[j] = 1; coveredCount++; kill(j); continue;
                    }
                    if (nc + 2 > cand.length) cand = grow32(cand, cand.length * 2);
                    cand[nc++] = i; cand[nc++] = j;
                }
                continue;
            }
            const base = levelOffset[level - 1];
            const c1 = Math.min(c0 + B, levelOffset[level] - base);
            for (let c = c0; c < c1; c++) {
                const t = base + c;
                if (live[t] === 0) continue;
                const p = t * 4;
                const bMinLng = nodeBoxes[p], bMaxLng = nodeBoxes[p + 2];
                if (+(nodeBoxes[p + 3] < minLat) | +(nodeBoxes[p + 1] > maxLat) |
                    (+(bMaxLng < minLng) | +(bMinLng > maxLng)) & (+(bMaxLng < minLng2) | +(bMinLng > maxLng2))) continue;
                stack[sp++] = c;
                stack[sp++] = level - 1;
            }
        }
    }

    for (let c = 0; c < nc; c += 2) {
        const i = cand[c], j = cand[c + 1]; // i is never engulfed after its own turn: larger circles come first
        if (covered[j]) continue;
        const xi = cx[i], yi = cy[i], zi = cz[i], cosRi = cosR[i];
        const xj = cx[j], yj = cy[j], zj = cz[j], cosRj = cosR[j];
        const cij = xi * xj + yi * yj + zi * zj; // = cos(angular distance)

        // proper intersection — solve p± = α·cᵢ + β·cⱼ ± γ·n for the two points, n = cᵢ × cⱼ. |n|² = sin²d
        // comes from the cross product directly, NOT from 1−cij²: for close or small circles cij≈1 and 1−cij²
        // cancels catastrophically (loses ~8 digits, throwing points hundreds of m off and desyncing the
        // bearings `arcs` derives from them). The α/β numerators likewise use 1−cosd = sin²d/(1+cosd) (= 2sin²(d/2))
        // to dodge the same cancellation in cosRᵢ−cij·cosRⱼ. Keeps points on-circle to ~1e-15.
        const nx = yi * zj - zi * yj;
        const ny = zi * xj - xi * zj;
        const nz = xi * yj - yi * xj;
        const sin2d = nx * nx + ny * ny + nz * nz;
        const oneMinusCosd = cij > 0 ? sin2d / (1 + cij) : 1 - cij;
        const alpha = ((cosRi - cosRj) + cosRj * oneMinusCosd) / sin2d;
        const beta = ((cosRj - cosRi) + cosRi * oneMinusCosd) / sin2d;
        let g2 = (1 - alpha * alpha - beta * beta - 2 * alpha * beta * cij) / sin2d;
        if (g2 < 0) g2 = 0;                          // tangency / roundoff guard
        const gamma = Math.sqrt(g2);

        // mid = α·cᵢ + β·cⱼ ; p± = mid ± γ·n
        const mx = alpha * xi + beta * xj;
        const my = alpha * yi + beta * yj;
        const mz = alpha * zi + beta * zj;
        const gx = gamma * nx, gy = gamma * ny, gz = gamma * nz;

        if (np * 3 + 6 > points.length) points = grow64(points, points.length * 2);
        if (pairCount * 3 + 3 > pairs.length) pairs = grow32(pairs, pairs.length * 2);

        // store the pair's two boundary points (p+ = baseId, p− = baseId + 1) and the pair
        const baseId = np, p = np * 3;
        points[p] = mx + gx; points[p + 1] = my + gy; points[p + 2] = mz + gz;
        points[p + 3] = mx - gx; points[p + 4] = my - gy; points[p + 5] = mz - gz;
        np += 2;

        const q = pairCount * 3;
        pairs[q] = i; pairs[q + 1] = j; pairs[q + 2] = baseId;
        pairCount++;

        dsuUnion(parent, setSize, i, j); // i and j fall in the same connected component
    }

    // compact roots → dense component ids over active circles
    const component = new Int32Array(n).fill(-1);
    let componentCount = 0;
    for (let i = 0; i < n; i++) {
        if (covered[i]) continue;
        const root = dsuFind(parent, i);
        if (component[root] === -1) component[root] = componentCount++;
        component[i] = component[root];
    }

    return {covered, pairCount, coveredCount, points, pointCount: np, pairs, component, componentCount};
}

/**
 * Per-circle interval complement → boundary arcs.
 *
 * Each proper pair `(i, j)` from `scan` covers a single angular interval on circle `i` (the part of `∂i`
 * inside disk `j`) and, symmetrically, one on circle `j`, bounded by the pair's two intersection points.
 * Unioning all covered intervals on a circle and taking the complement gives its surviving boundary arcs; each
 * arc endpoint is an intersection point, referenced by its stable ID so `stitch` joins arcs by ID.
 *
 * The union/complement is a circular depth sweep over the endpoints' bearings in the circle's local frame:
 * +1 at each covered interval's CCW start, −1 at its end; boundary arcs are the maximal runs where depth
 * returns to 0, seeded with the number of intervals straddling the seam (−π). The sweep orders events by a
 * cheap monotone pseudo-angle; the exact bearing `θ(p) = atan2(p·v, p·u)` is computed only for the endpoints
 * of emitted arcs.
 *
 *   - active circle, no proper neighbors → one full-circle arc (startId = −1)
 *   - active circle fully covered by ≥2 neighbors jointly → zero arcs
 *   - engulfed (`covered`) circle → skipped
 *
 * @param {ReturnType<typeof build>} state
 * @param {{covered: Uint8Array, pairCount: number, points: Float64Array, pairs: Int32Array}} scanResult
 */
function arcs(state, scanResult) {
    const {n, lng, lat} = state;
    const {covered, pairCount, points, pairs} = scanResult;

    // Lay each circle's covered intervals out contiguously as (start, end) event pairs, tagged pointId << 1 |
    // isEnd. Orientation needs no geometry: with p± = mid ± γn and n = cᵢ × cⱼ, the CCW tangent of ∂i at its
    // point deepest inside j is ∝ cᵢ × cⱼ = n, so i's interval runs p− → p+; on j it is ∝ −n, so p+ → p−.
    const off = new Int32Array(n + 1);
    for (let pi = 0; pi < pairCount; pi++) { off[pairs[pi * 3] + 1] += 2; off[pairs[pi * 3 + 1] + 1] += 2; }
    for (let c = 0; c < n; c++) off[c + 1] += off[c];
    const E = off[n];
    const evKey = new Float64Array(E);
    const evTag = new Int32Array(E);
    const cursor = off.slice(0, n);
    for (let pi = 0; pi < pairCount; pi++) {
        const q = pi * 3;
        const i = pairs[q], j = pairs[q + 1], id = pairs[q + 2] << 1;
        let k = cursor[i]; evTag[k] = id + 2; evTag[k + 1] = id | 1; cursor[i] = k + 2;
        k = cursor[j]; evTag[k] = id; evTag[k + 1] = (id + 2) | 1; cursor[j] = k + 2;
    }

    let cap = 1 << 12;
    let arcCircle = new Int32Array(cap);
    let arcThetaStart = new Float64Array(cap);
    let arcThetaEnd = new Float64Array(cap);
    let arcStartId = new Int32Array(cap);
    let arcEndId = new Int32Array(cap);
    let arcCount = 0, fullCount = 0;

    // local tangent frame of the current circle: east u, north v, u × v = c so increasing θ is CCW seen from
    // outside the sphere, θ = 0 → east. East is horizontal, so its z-component is identically 0.
    let eux = 0, euy = 0, nvx = 0, nvy = 0, nvz = 0;
    /** @param {number} id */
    const theta = (id) => {
        const p = id * 3, px = points[p], py = points[p + 1], pz = points[p + 2];
        return Math.atan2(px * nvx + py * nvy + pz * nvz, px * eux + py * euy);
    };
    /** @param {number} c @param {number} sId @param {number} eId */
    const pushArc = (c, sId, eId) => {
        if (arcCount === cap) {
            cap *= 2;
            arcCircle = grow32(arcCircle, cap); arcStartId = grow32(arcStartId, cap); arcEndId = grow32(arcEndId, cap);
            arcThetaStart = grow64(arcThetaStart, cap); arcThetaEnd = grow64(arcThetaEnd, cap);
        }
        arcCircle[arcCount] = c;
        arcThetaStart[arcCount] = sId === -1 ? 0 : theta(sId);
        arcThetaEnd[arcCount] = sId === -1 ? TWO_PI : theta(eId);
        arcStartId[arcCount] = sId; arcEndId[arcCount] = eId; arcCount++;
    };

    for (let c = 0; c < n; c++) {
        if (covered[c]) continue;
        const lo = off[c], hi = off[c + 1];

        if (lo === hi) { // active, no proper neighbors → whole circle is one arc
            pushArc(c, -1, -1);
            fullCount++;
            continue;
        }

        const latR = lat[c] * RAD, lngR = lng[c] * RAD;
        const cosLat = Math.cos(latR), sinLat = Math.sin(latR);
        const cosLng = Math.cos(lngR), sinLng = Math.sin(lngR);
        eux = -sinLng; euy = cosLng;
        nvx = -sinLat * cosLng; nvy = -sinLat * sinLng; nvz = cosLat;

        let depth = 0; // starts as the number of intervals wrapping the seam
        for (let a = lo; a < hi; a++) {
            const p = (evTag[a] >> 1) * 3;
            const px = points[p], py = points[p + 1], pz = points[p + 2];
            evKey[a] = pseudoAngle(px * eux + py * euy, px * nvx + py * nvy + pz * nvz);
        }
        for (let a = lo; a < hi; a += 2) if (evKey[a] > evKey[a + 1]) depth++;

        sortEvents(evKey, evTag, lo, hi - 1);

        // sweep: boundary arcs are runs where coverage depth is 0
        let gapId = -1, haveGap = false;   // a boundary arc opened (coverage hit 0)
        let seamId = -1, haveSeam = false; // the start closing the seam-wrapping arc
        for (let a = lo; a < hi; a++) {
            const tag = evTag[a];
            if ((tag & 1) === 0) {
                if (depth === 0) {
                    if (haveGap) {
                        pushArc(c, gapId, tag >> 1);
                        haveGap = false;
                    } else {
                        seamId = tag >> 1;
                        haveSeam = true;
                    }
                }
                depth++;
            } else {
                depth--;
                if (depth === 0) {
                    gapId = tag >> 1;
                    haveGap = true;
                }
            }
        }
        if (haveGap && haveSeam) pushArc(c, gapId, seamId); // arc straddling the seam
    }

    // planar arrangement bound: the union boundary has ≤ 6·active − 12 arcs (Euler, active ≥ 3).
    // Exceeding it means the arc sweep produced spurious arcs — an internal-consistency bug.
    let active = 0;
    for (let c = 0; c < n; c++) if (!covered[c]) active++;
    if (active >= 3 && arcCount > 6 * active - 12) throw new Error('Arc count exceeds the planar 6n−12 bound.');

    return {arcCount, fullCount, arcCircle, arcThetaStart, arcThetaEnd, arcStartId, arcEndId};
}

/**
 * Monotone stand-in for atan2(y, x) over (−π, π], range (−2, 2], with the same seam at −π.
 * @param {number} x @param {number} y
 */
function pseudoAngle(x, y) {
    const p = x / (Math.abs(x) + Math.abs(y));
    return y < 0 ? p - 1 : 1 - p;
}

/**
 * Sort events [lo, hi] by key ascending; ties put starts (tag bit 0 = 0) before ends.
 * @param {Float64Array} key @param {Int32Array} tag @param {number} lo @param {number} hi
 */
function sortEvents(key, tag, lo, hi) {
    while (hi - lo > 16) {
        const m = (lo + hi) >> 1;
        const pk = key[m], pt = tag[m] & 1;
        let i = lo - 1, j = hi + 1;
        for (;;) {
            do i++; while (key[i] < pk || (key[i] === pk && (tag[i] & 1) < pt));
            do j--; while (key[j] > pk || (key[j] === pk && (tag[j] & 1) > pt));
            if (i >= j) break;
            const tk = key[i]; key[i] = key[j]; key[j] = tk;
            const tt = tag[i]; tag[i] = tag[j]; tag[j] = tt;
        }
        if (j - lo < hi - j) { sortEvents(key, tag, lo, j); lo = j + 1; } else { sortEvents(key, tag, j + 1, hi); hi = j; }
    }
    for (let a = lo + 1; a <= hi; a++) {
        const k = key[a], t = tag[a], tb = t & 1;
        let b = a - 1;
        while (b >= lo && (key[b] > k || (key[b] === k && (tag[b] & 1) > tb))) {
            key[b + 1] = key[b]; tag[b + 1] = tag[b]; b--;
        }
        key[b + 1] = k; tag[b + 1] = t;
    }
}

/**
 * Stitch boundary arcs into closed rings and assemble them into the final arc topology — the `arcs()`
 * output, before any sampling. The two jobs are fused so no per-ring index bookkeeping is materialized
 * between them: each ring is built directly as its array of `[lng, lat, radius, startAngle, endAngle]` arc
 * tuples and filed into its polygon as it closes.
 *
 * **Walk.** Every CCW-oriented arc keeps the disk interior on its left, so each intersection point is the
 * *end* of exactly one arc and the *start* of exactly one other (on the other circle). We map point-ID → the
 * arc starting there, then walk end→start handoffs — an exact integer match, no geometry — until the ring
 * closes. Full-circle arcs (`startId = −1`) are standalone single-arc rings (an isolated disk's whole
 * boundary). A broken handoff (dead end or already-consumed next arc) means a degenerate input slipped past
 * dedup — an internal-consistency violation, so it throws rather than emit a corrupt ring.
 *
 * **Nest.** Each ring belongs to a polygon by *connectivity*, not geometric search: a connected component of
 * the union is one shell + zero or more holes, and a hole always belongs to its own component's shell. So
 * group rings by `scan`'s component id (shared by all arcs in a ring) and emit one polygon per component. No
 * point-in-ring containment test. An isolated disk and an "island in a hole" are each their own component →
 * their own polygon, exactly as RFC 7946 wants (the case a naive point-in-ring nester mis-parents).
 *
 * Every ring keeps its component on the left, so on the sphere "shell" is only a convention: we pick the ring
 * with the least area on its left (the most outside it), which is the planar shell whenever the component
 * covers under half the sphere, and still a valid polygon when it covers more. The left area is the ring's
 * signed spherical area taken mod 4π, computed analytically as we walk: geodesic polygon through the arc
 * endpoints (fan of signed spherical triangles from the first vertex) plus, per arc, the segment between the
 * small-circle arc and its chord `Δθ·(1 − cosρ) − triExcess(c, A, B)` (cap sector minus geodesic triangle). A
 * full circle's ring is the whole cap `2π·(1 − cosρ)`. Rings already come out with RFC 7946 winding (shells
 * CCW, holes CW), so sampling needs no reversal. Arc angles are pre-unwrapped (`endAngle = startAngle +
 * sweep`, `sweep ∈ (0, 2π]`); a full circle yields `[…, 0, 2π]`. A component without rings has all of its
 * circles jointly covered, so the union is the whole sphere: it gets a single empty ring.
 *
 * @param {ReturnType<typeof build>} state
 * @param {{points: Float64Array, pointCount: number, component: Int32Array,
 *   componentCount: number}} scanResult
 * @param {{arcCount: number, arcCircle: Int32Array, arcThetaStart: Float64Array,
 *   arcThetaEnd: Float64Array, arcStartId: Int32Array, arcEndId: Int32Array}} arcResult
 * @returns {Topology}
 */
function stitch(state, scanResult, arcResult) {
    const {lng, lat, r, cx, cy, cz, cosR} = state;
    const {points, pointCount, component, componentCount} = scanResult;
    const {arcCount, arcCircle, arcThetaStart, arcThetaEnd, arcStartId, arcEndId} = arcResult;

    // Resolve the end→start handoff by point ID: the arc starting at each intersection point.
    const arcByStartId = new Int32Array(pointCount).fill(-1);
    for (let k = 0; k < arcCount; k++) if (arcStartId[k] !== -1) arcByStartId[arcStartId[k]] = k;

    // Rings in closing order with their component, and per component the ring with the least left area so far.
    /** @type {Ring[]} */ const rings = [];
    /** @type {number[]} */ const ringComp = [];
    const shellIndex = new Int32Array(componentCount).fill(-1);
    const shellArea = new Float64Array(componentCount).fill(Infinity);

    /** @param {Ring} ring @param {number} comp @param {number} area signed area, wrapped below into (0, 4π) */
    const fileRing = (ring, comp, area) => {
        const leftArea = area < 0 ? area + 2 * TWO_PI : area;
        if (leftArea < shellArea[comp]) { shellArea[comp] = leftArea; shellIndex[comp] = rings.length; }
        rings.push(ring);
        ringComp.push(comp);
    };

    const visited = new Uint8Array(arcCount);
    let consumed = 0;

    for (let k0 = 0; k0 < arcCount; k0++) {
        if (visited[k0]) continue;
        const comp = component[arcCircle[k0]];

        if (arcStartId[k0] === -1) { // full circle → standalone shell ring (whole cap)
            visited[k0] = 1; consumed++;
            const c = arcCircle[k0];
            fileRing([[lng[c], lat[c], r[c], 0, TWO_PI]], comp, TWO_PI * (1 - cosR[c]));
            continue;
        }

        /** @type {Ring} */ const ring = [];
        let area = 0;
        let p0x = 0, p0y = 0, p0z = 0, havePoint0 = false;
        let k = k0;
        for (;;) {
            visited[k] = 1; consumed++;

            const sp = arcStartId[k] * 3, ep = arcEndId[k] * 3;
            const ax = points[sp], ay = points[sp + 1], az = points[sp + 2];
            const bx = points[ep], by = points[ep + 1], bz = points[ep + 2];
            const c = arcCircle[k];

            let dth = arcThetaEnd[k] - arcThetaStart[k];
            if (dth < 0) dth += TWO_PI;
            ring.push([lng[c], lat[c], r[c], arcThetaStart[k], arcThetaStart[k] + dth]);

            // segment between arc and its chord: cap sector Δθ(1−cosρ) minus geodesic triangle
            area += dth * (1 - cosR[c]);
            area -= triExcess(cx[c], cy[c], cz[c], ax, ay, az, bx, by, bz);

            // geodesic polygon through endpoints, as a fan from the ring's first vertex
            if (!havePoint0) {
                p0x = ax; p0y = ay; p0z = az; havePoint0 = true;
            } else {
                area += triExcess(p0x, p0y, p0z, ax, ay, az, bx, by, bz);
            }

            const next = arcByStartId[arcEndId[k]];
            if (next === k0) break; // ring closed
            if (next === -1 || visited[next]) {
                throw new Error('Ring failed to close — arc handoff broke (likely an undeduplicated coincident circle).');
            }
            k = next;
        }
        fileRing(ring, comp, area);
    }

    if (consumed !== arcCount) throw new Error('Not every arc was consumed exactly once while stitching rings.');

    /** @type {Topology} */ const topology = [];
    for (let comp = 0; comp < componentCount; comp++) {
        const s = shellIndex[comp];
        topology.push([s === -1 ? [] : rings[s]]); // no rings: the union is the whole sphere
    }
    for (let k = 0; k < rings.length; k++) if (shellIndex[ringComp[k]] !== k) topology[ringComp[k]].push(rings[k]);
    return topology;
}

/**
 * Sample the arc topology into a GeoJSON `MultiPolygon`. Self-contained: it consumes only the public arc
 * shape, recomputing each arc's frame from its `[lng, lat, radius]`, so `geojson()` and an external
 * resampler walk the exact same path.
 *
 * Each arc is sampled along the exact geodesic circle `p(θ) = cosρ·c + sinρ·(cosθ·u + sinθ·v)`, then
 * projected to `[lng, lat]`. The step adapts to circle size: the largest `Δθ` whose chord stays within
 * `tolerance` km of the true arc (sagitta `r·(1−cos(Δθ/2)) ≤ tol`, so `Δθ_max = 2·acos(1 − tol/r)`), floored
 * at `minPoints` per full turn so even a tiny circle stays round. Each arc emits its start + interior
 * samples and *omits* its end (the next arc's shared start); the ring is closed by repeating its first vertex.
 *
 * Antimeridian/pole straddles are not yet split; regional data (e.g. the Ukraine workload) never triggers them.
 *
 * @param {Topology} topology
 * @param {{tolerance?: number, minPoints?: number}} [options] `tolerance`: max chord sagitta in km (default
 *   0.005 = 5 m); `minPoints`: floor on samples per full circle (default 24, keeps small circles round)
 * @returns {{type: 'MultiPolygon', coordinates: number[][][][]}}
 */
function sample(topology, options = {}) {
    const {tolerance = 0.005, minPoints = 24} = options;
    const tol = tolerance > 0 ? tolerance : 0.005;      // km, ~5 m sagitta
    const minPts = minPoints > 0 ? minPoints : 24;      // floor on points per full circle

    const coordinates = topology.map(poly => poly.map(ring => sampleRing(ring, tol, minPts)));
    return {type: 'MultiPolygon', coordinates};
}

/**
 * Sample one arc ring into a closed `[lng, lat]` vertex ring.
 * @param {Ring} ring @param {number} tol @param {number} minPts @returns {number[][]}
 */
function sampleRing(ring, tol, minPts) {
    if (ring.length === 0) return [[-180, -90], [180, -90], [180, 90], [-180, 90], [-180, -90]]; // whole sphere
    /** @type {number[][]} */ const out = [];
    for (const [lngDeg, latDeg, rad, t0, t1] of ring) {
        // recompute the local frame at this arc's circle (mirrors `build`)
        const latR = latDeg * RAD, lngR = lngDeg * RAD;
        const cosLat = Math.cos(latR), sinLat = Math.sin(latR);
        const cosLng = Math.cos(lngR), sinLng = Math.sin(lngR);
        const cx = cosLat * cosLng, cy = cosLat * sinLng, cz = sinLat;
        const ux = -sinLng, uy = cosLng;                              // east (uz = 0)
        const vx = -sinLat * cosLng, vy = -sinLat * sinLng, vz = cosLat; // north
        const rho = rad / R, cr = Math.cos(rho), sr = Math.sin(rho);

        const dth = t1 - t0; // pre-unwrapped sweep ∈ (0, 2π]
        const maxStep = 2 * Math.acos(Math.max(-1, 1 - tol / rad));
        const segs = Math.max(1, Math.ceil(dth / maxStep), Math.ceil(minPts * dth / TWO_PI));
        const dt = dth / segs;
        // step (cos θ, sin θ) by a rotation instead of calling cos/sin per sample — drifts < 1e-10° per ring
        const cd = Math.cos(dt), sd = Math.sin(dt);
        let cth = Math.cos(t0), sth = Math.sin(t0);
        const ax = cr * cx, ay = cr * cy, az = cr * cz;
        const sux = sr * ux, suy = sr * uy, svx = sr * vx, svy = sr * vy, svz = sr * vz;
        for (let s = 0; s < segs; s++) {
            const px = ax + cth * sux + sth * svx;
            const py = ay + cth * suy + sth * svy;
            let pz = az + sth * svz; // uz = 0, so the cth·uz term drops
            if (pz > 1) pz = 1; else if (pz < -1) pz = -1; // asin domain guard
            out.push([Math.atan2(py, px) / RAD, Math.asin(pz) / RAD]);
            const c = cth * cd - sth * sd;
            sth = sth * cd + cth * sd;
            cth = c;
        }
    }
    if (out.length) out.push(out[0].slice()); // close the ring (RFC 7946)
    return out;
}

/**
 * Signed area of the spherical triangle (a, b, c) of unit vectors — positive when
 * a→b→c winds CCW seen from outside. Van Oosterom–Strackee: numerically stable, no
 * `acos`, sign carried by the triple product.
 * @param {number} ax @param {number} ay @param {number} az
 * @param {number} bx @param {number} by @param {number} bz
 * @param {number} cx @param {number} cy @param {number} cz
 */
function triExcess(ax, ay, az, bx, by, bz, cx, cy, cz) {
    const crx = by * cz - bz * cy;
    const cry = bz * cx - bx * cz;
    const crz = bx * cy - by * cx;
    const triple = ax * crx + ay * cry + az * crz;
    const ab = ax * bx + ay * by + az * bz;
    const bc = bx * cx + by * cy + bz * cz;
    const ca = cx * ax + cy * ay + cz * az;
    return 2 * Math.atan2(triple, 1 + ab + bc + ca);
}

/**
 * Disjoint-set find with path halving.
 * @param {Int32Array} parent @param {number} x @returns {number} the set root of x
 */
function dsuFind(parent, x) {
    while (parent[x] !== x) { parent[x] = parent[parent[x]]; x = parent[x]; }
    return x;
}
/**
 * Disjoint-set union by size.
 * @param {Int32Array} parent @param {Int32Array} setSize @param {number} a @param {number} b
 */
function dsuUnion(parent, setSize, a, b) {
    let ra = dsuFind(parent, a), rb = dsuFind(parent, b);
    if (ra === rb) return;
    if (setSize[ra] < setSize[rb]) { const t = ra; ra = rb; rb = t; }
    parent[rb] = ra; setSize[ra] += setSize[rb];
}

/** @param {Int32Array} a @param {number} cap */
function grow32(a, cap) { const g = new Int32Array(cap); g.set(a); return g; }
/** @param {Float64Array} a @param {number} cap */
function grow64(a, cap) { const g = new Float64Array(cap); g.set(a); return g; }

/**
 * Static packed Hilbert R-tree over points with an implicit layout: level 0 is the points themselves in Hilbert
 * order (`leafItem[k]` = circle index, coordinates copied alongside for locality), and node q of level L ≥ 1
 * covers nodes q·B … q·B+B−1 of level L−1. Node boxes and live counts are flat, level L from `levelOffset[L]`;
 * `live` counts live points at level 1 and live children above.
 * @param {Float64Array} lng @param {Float64Array} lat
 */
function buildTree(lng, lat) {
    const B = NODE_SIZE;
    const n = lng.length;
    let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
    for (let i = 0; i < n; i++) {
        const x = lng[i], y = lat[i];
        if (x < minX) minX = x; if (x > maxX) maxX = x;
        if (y < minY) minY = y; if (y > maxY) maxY = y;
    }
    const sx = 65535 / ((maxX - minX) || 1), sy = 65535 / ((maxY - minY) || 1);
    const codes = new Uint32Array(n);
    for (let i = 0; i < n; i++) codes[i] = hilbert((sx * (lng[i] - minX)) | 0, (sy * (lat[i] - minY)) | 0);
    const leafItem = radixSort32(codes);

    // levelOffset[L] (L ≥ 1) is where level L starts, plus a final end entry; levelOffset[0] is unused
    const levelOffset = [0, 0];
    let count = n, total = 0;
    do { count = Math.ceil(count / B); levelOffset.push(total += count); } while (count > 1);
    const numNodes = total;
    const nodeBoxes = new Float64Array(numNodes * 4);
    const live = new Int32Array(numNodes);
    const leafNode = new Int32Array(n);
    const leafLng = new Float64Array(n), leafLat = new Float64Array(n);

    for (let k = 0; k < n; k++) {
        const i = leafItem[k], q = (k / B) | 0, p = q * 4;
        leafNode[i] = q;
        const x = lng[i], y = lat[i];
        leafLng[k] = x; leafLat[k] = y;
        if (k % B === 0) { nodeBoxes[p] = x; nodeBoxes[p + 1] = y; nodeBoxes[p + 2] = x; nodeBoxes[p + 3] = y; } else {
            if (x < nodeBoxes[p]) nodeBoxes[p] = x; if (y < nodeBoxes[p + 1]) nodeBoxes[p + 1] = y;
            if (x > nodeBoxes[p + 2]) nodeBoxes[p + 2] = x; if (y > nodeBoxes[p + 3]) nodeBoxes[p + 3] = y;
        }
        live[q]++;
    }
    for (let L = 2; L < levelOffset.length - 1; L++) {
        const lo = levelOffset[L - 1], size = levelOffset[L] - lo, up = levelOffset[L];
        for (let c = 0; c < size; c++) {
            const t = lo + c, q = up + ((c / B) | 0), p = q * 4, s4 = t * 4;
            if (c % B === 0) {
                nodeBoxes[p] = nodeBoxes[s4]; nodeBoxes[p + 1] = nodeBoxes[s4 + 1];
                nodeBoxes[p + 2] = nodeBoxes[s4 + 2]; nodeBoxes[p + 3] = nodeBoxes[s4 + 3];
            } else {
                if (nodeBoxes[s4] < nodeBoxes[p]) nodeBoxes[p] = nodeBoxes[s4];
                if (nodeBoxes[s4 + 1] < nodeBoxes[p + 1]) nodeBoxes[p + 1] = nodeBoxes[s4 + 1];
                if (nodeBoxes[s4 + 2] > nodeBoxes[p + 2]) nodeBoxes[p + 2] = nodeBoxes[s4 + 2];
                if (nodeBoxes[s4 + 3] > nodeBoxes[p + 3]) nodeBoxes[p + 3] = nodeBoxes[s4 + 3];
            }
            live[q]++;
        }
    }
    return {nodeBoxes, live, levelOffset: Int32Array.from(levelOffset), leafItem, leafLng, leafLat, leafNode, B};
}

/**
 * Indices that sort 32-bit keys ascending: stable LSD radix in 11, 11 and 10-bit digits, histograms in one pass.
 * @param {Uint32Array} keys
 */
function radixSort32(keys) {
    const n = keys.length, counts = new Uint32Array(5120);
    const a = new Uint32Array(n), b = new Uint32Array(n);
    for (let i = 0; i < n; i++) {
        const k = keys[i];
        counts[k & 2047]++;
        counts[2048 + ((k >>> 11) & 2047)]++;
        counts[4096 + (k >>> 22)]++;
    }
    for (let d = 0, s0 = 0, s1 = 0, s2 = 0; d < 2048; d++) {
        const c0 = counts[d], c1 = counts[2048 + d];
        counts[d] = s0; s0 += c0;
        counts[2048 + d] = s1; s1 += c1;
        if (d < 1024) { const c2 = counts[4096 + d]; counts[4096 + d] = s2; s2 += c2; }
    }
    for (let i = 0; i < n; i++) a[counts[keys[i] & 2047]++] = i;
    for (let k = 0; k < n; k++) { const o = a[k]; b[counts[2048 + ((keys[o] >>> 11) & 2047)]++] = o; }
    for (let k = 0; k < n; k++) { const o = b[k]; a[counts[4096 + (keys[o] >>> 22)]++] = o; }
    return a;
}

// Hilbert curve index of (x, y), 16 bits each, four levels at a time (Flatbush's lookup table): each entry
// maps the current orientation and four bits of each coordinate to the next orientation and a byte of index.
const SWAP = 1 << 8, FLIP = 1 << 9;
const hilbertTable = new Uint16Array(1024);
for (let i = 0; i < 1024; i++) {
    let state = i & (SWAP | FLIP), value = 0;
    for (let bit = 3; bit >= 0; bit--) {
        let x = (i >> (bit + 4)) & 1, y = (i >> bit) & 1;
        if (state & SWAP) { const t = x; x = y; y = t; }
        if (state & FLIP) { x ^= 1; y ^= 1; }
        value = (value << 2) | (x << 1) | (x ^ y);
        if (!y) state ^= x ? SWAP | FLIP : SWAP; // the first and last quadrants reorient the subcurve
    }
    hilbertTable[i] = state | value;
}

/** @param {number} x @param {number} y */
function hilbert(x, y) {
    let value = 0, entry = 0;
    for (let shift = 12; shift >= 0; shift -= 4) {
        entry = hilbertTable[(entry & (SWAP | FLIP)) | (((x >> shift) & 15) << 4) | ((y >> shift) & 15)];
        value = (value << 8) | (entry & 255);
    }
    return value >>> 0;
}

/**
 * Sort circle indices by descending radius, ties by ascending index: a stable LSD radix sort on the radii's
 * IEEE bits (positive doubles order like their bit patterns, and inverting them makes it descending) in six
 * digits of 11, 11, 11, 11, 10 and 10 bits, all extracted and counted in one pass; constant digits are skipped.
 * @param {Float64Array} r
 * @returns {Uint32Array}
 */
function sortByRadius(r) {
    const n = r.length;
    const bits = new Uint32Array(r.buffer, r.byteOffset, n * 2); // [lo, hi] per radius (little-endian)
    const counts = new Uint32Array(6 * 2048), digits = new Uint16Array(6 * n);
    for (let i = 0; i < n; i++) {
        const lo = ~bits[2 * i], hi = ~bits[2 * i + 1];
        const d0 = lo & 2047, d1 = (lo >>> 11) & 2047, d2 = ((lo >>> 22) | (hi << 10)) & 2047;
        const d3 = (hi >>> 1) & 2047, d4 = (hi >>> 12) & 1023, d5 = hi >>> 22;
        digits[i] = d0; digits[n + i] = d1; digits[2 * n + i] = d2;
        digits[3 * n + i] = d3; digits[4 * n + i] = d4; digits[5 * n + i] = d5;
        counts[d0]++; counts[2048 + d1]++; counts[4096 + d2]++;
        counts[6144 + d3]++; counts[8192 + d4]++; counts[10240 + d5]++;
    }
    let order = new Uint32Array(n), tmp = new Uint32Array(n);
    for (let i = 0; i < n; i++) order[i] = i;
    for (let d = 0; d < 6; d++) {
        const base = d * 2048, digit = digits.subarray(d * n, d * n + n);
        let sum = 0, constant = false;
        for (let v = 0; v < 2048; v++) {
            const c = counts[base + v];
            if (c === n) { constant = true; break; }
            counts[base + v] = sum; sum += c;
        }
        if (constant) continue;
        for (let k = 0; k < n; k++) { const o = order[k]; tmp[counts[base + digit[o]]++] = o; }
        const t = order; order = tmp; tmp = t;
    }
    return order;
}
