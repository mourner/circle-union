// Synthetic dense workload: n equal circles along an Archimedean spiral whose arms and along-arm spacing are
// both `stepKm` (the layout of Skymap's unit load-test generator). Nothing is engulfed, so every pair within
// 2r overlaps and must be classified, the opposite of the cell-tower fixture, where most circles are engulfed.
const RAD = Math.PI / 180;
const EARTH = 6378137; // m, as in the generator's local tangent-plane approximation

/**
 * @param {number} n @param {number} stepKm @param {number} radiusKm
 * @param {number} [lng0] @param {number} [lat0] spiral center
 */
export function spiral(n, stepKm, radiusKm, lng0 = 32.13, lat0 = 50.02) {
    const lng = new Float64Array(n), lat = new Float64Array(n), r = new Float64Array(n).fill(radiusKm);
    const step = stepKm * 1000, k = step / (2 * Math.PI);
    let theta = 0;
    for (let i = 0; i < n; i++) {
        if (i > 0) theta += step / (k * Math.sqrt(theta * theta + 1));
        const d = k * theta;
        lng[i] = lng0 + d * Math.cos(theta) / (EARTH * Math.cos(lat0 * RAD)) / RAD;
        lat[i] = lat0 + d * Math.sin(theta) / EARTH / RAD;
    }
    return {lng, lat, r};
}
