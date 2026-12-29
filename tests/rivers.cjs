// Run with node --test tests/rivers.cjs. No browser or third-party packages.
const test = require("node:test");
const assert = require("node:assert/strict");
const riverNetwork = require("../src/cartography/rivers.js");

// Two river mouths share a sea cell. The seabed slopes back toward land.
// A lake and a dry pan feed the first river, a third basin leaves the map.
//
//  0   1   2   3
//   ↘  ↓   ↓   ↓
//  4 → 5 → 6 ← 7
//          ↙
//  8 → 9  10  11
function fixture() {
    const down = [5, 5, 6, 7, 5, 6, 9, 6, 9, null, null, null];
    const cover = [5, 4, 0, 8, 3, 6, 1, 6, 7, 7, 2, 0];
    const flow = [60, 0, 0, 90, 30, 140, 0, 120, 30, 60, 0, 0];
    return {
        seed: 7, seal: "test", width: 4, height: 3, cell_m: 1000,
        cells: down.map((j, i) => [0, 0, 100, 0, 0, flow[i], j, cover[i]]),
    };
}

test("coastal rivers stop before the sea and never merge under it", () => {
    const r = riverNetwork(fixture());
    assert.deepEqual(r.outlets, [5, 7, 9]);
    for (const i of [2, 6, 10, 11]) {
        assert.equal(r.catchment(i), null);
        assert.deepEqual(r.downstream(i), []);
    }
    assert.deepEqual(r.downstream(0), [0, 5]);
    const b = r.catchment(5);
    assert.deepEqual(new Set(b.cell_indices), new Set([0, 1, 4, 5]));
    assert.equal(b.exit, "sea");
    assert.equal(b.area_km2, 4);
    assert.equal(b.rain_thousand_m3_year, 400);
    assert.equal(b.outflow_thousand_m3_year, 140);
    assert.equal(b.to_air_thousand_m3_year, 260);
    assert.deepEqual(r.catchment(7).cell_indices, [7, 3]);
});

test("longest path uses diagonal distance and keeps the selection in the course", () => {
    const r = riverNetwork(fixture());
    const b = r.catchment(5);
    assert.deepEqual(b.course_indices, [0, 5]);
    assert.equal(b.upstream_m, 1414);
    assert.equal(b.downstream_m, 0);
    const dry = r.catchment(1);
    assert.deepEqual(dry.course_indices, [1, 5]);
    assert.deepEqual(dry.cell_indices, [1]);
    assert.equal(dry.to_air_thousand_m3_year, 100);
    assert.equal(dry.outflow_thousand_m3_year, 0);
    assert.equal(dry.downstream_m, 1000);
    assert.equal(dry.outlet, 5);
    assert.equal(r.catchment(8).exit, "map_edge");
    assert.equal(r.catchment(9).area_km2, 2);
});

test("the outlet catchments partition the non-marine cells", () => {
    const r = riverNetwork(fixture());
    const members = r.outlets.flatMap(i => r.catchment(i).cell_indices);
    assert.deepEqual(members.sort((a,b) => a-b), [0, 1, 3, 4, 5, 7, 8, 9]);
});

test("long narrow catchments do not require recursion", () => {
    const width = 42240;
    const cells = Array.from({length:width}, (_, i) =>
        [0, 0, 100, 0, 0, i+1, i+1 === width ? null : i+1, 6]);
    const r = riverNetwork({cells, width, height: 1, cell_m: 1000});
    const end = r.catchment(width-1);
    assert.equal(end.area_km2, width);
    assert.equal(end.upstream_m, (width-1)*1000);
    assert.equal(end.course_indices.length, width);
    assert.equal(r.catchment(0).downstream_m, end.upstream_m);
});

test("invalid cycles fail before tracing", () => {
    const world = fixture();
    world.cells[5][6] = 1;
    assert.throws(() => riverNetwork(world), /Cycle/);
});

// Optional atlas check: node tests/rivers.cjs world-22/world.json
// Independently walk forward from every cell, then compare the reverse
// traversal at every location, including inland cells with no outflow.
for (const filename of process.argv.slice(2)) {
    const w = JSON.parse(require("node:fs").readFileSync(filename, "utf8"));
    test("forward drainage agrees with every catchment in World " + w.seed, () => {
        const r = riverNetwork(w);
        const {cells, width} = w;
        const water = i => ["deep sea", "shallow sea", "reef"].includes(w.cover[cells[i][7]]);
        const sums = cells.map(() => ({area: 0, rain: 0, distance: 0}));
        const step = (i, j) => w.cell_m * Math.hypot(
            i % width - j % width, Math.floor(i/width) - Math.floor(j/width));
        for (let i = 0; i < cells.length; i++) {
            let distance = 0;
            for (let j = i; j !== null && !water(j); j = cells[j][6]) {
                sums[j].area++;
                sums[j].rain += cells[i][2];
                sums[j].distance = Math.max(sums[j].distance, distance);
                const k = cells[j][6];
                if (k !== null) distance += step(j, k);
            }
        }
        assert.equal(w.cell_m, 1000);
        for (let i = 0; i < cells.length; i++) {
            const b = r.catchment(i);
            if (water(i)) {
                assert.equal(b, null);
                continue;
            }
            assert.equal(b.area_km2, sums[i].area);
            assert.equal(b.cell_indices.length, sums[i].area);
            assert.equal(b.rain_thousand_m3_year, sums[i].rain);
            assert.equal(b.to_air_thousand_m3_year, sums[i].rain - cells[i][5]);
            assert.ok(b.to_air_thousand_m3_year >= 0);
            assert.equal(b.upstream_m, Math.round(sums[i].distance));
            const route = b.course_indices;
            assert.ok(route.includes(i));
            assert.equal(route.at(-1), b.outlet);
            let distance = 0;
            for (let k = 1; k < route.length; k++) {
                assert.equal(cells[route[k-1]][6], route[k]);
                distance += step(route[k-1], route[k]);
            }
            assert.equal(b.downstream_m, Math.round(distance - sums[i].distance));
        }
    });
}
