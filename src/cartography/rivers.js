"use strict";

// Only land, lakes and pans participate in the annual water budget. The
// geological drainage graph continues under the sea. Stop at the last
// non-marine cell, even if several streams reach the same patch of sea.
function riverNetwork(world) {
    const {cells, width, cell_m} = world;
    const marine = cells.map(c => c[7] <= 2);
    const upstream = cells.map(() => []);
    const outlets = [];
    const down = i => cells[i][6];
    const distance = (i, j) => cell_m * (i % width !== j % width &&
        Math.floor(i / width) !== Math.floor(j / width) ? Math.SQRT2 : 1);
    let count = 0;
    for (let i = 0; i < cells.length; i++) {
        if (marine[i]) continue;
        count++;
        const j = down(i);
        if (j === null || marine[j]) outlets.push(i);
        else upstream[j].push(i);
    }

    // Walking outwards from all mouths gives a topological order even
    // where the bed rises beneath a lake. Accumulate once in reverse.
    const order = outlets.slice();
    for (const i of order) for (const j of upstream[i]) order.push(j);
    if (order.length !== count) throw new Error("Cycle in the drainage graph");
    const size = new Uint32Array(cells.length);
    const rain = new Float64Array(cells.length);
    const length = new Float64Array(cells.length);
    const branch = new Int32Array(cells.length).fill(-1);
    for (const i of order.reverse()) {
        size[i] = 1;
        rain[i] = cells[i][2] * cell_m ** 2 / 1e6; // thousand m³ per year
        for (const j of upstream[i]) {
            size[i] += size[j];
            rain[i] += rain[j];
            const d = length[j] + distance(i, j);
            if (d > length[i]) {
                length[i] = d;
                branch[i] = j;
            }
        }
    }

    function downstream(i) {
        const path = [];
        for (let j = i; j !== null && !marine[j]; j = down(j)) path.push(j);
        return path;
    }

    function catchment(i) {
        if (marine[i]) return null;
        const members = [i];
        for (const j of members) for (const k of upstream[j]) members.push(k);
        const course = [];
        for (let j = branch[i]; j !== -1; j = branch[j]) course.push(j);
        const onward = downstream(i);
        course.reverse();
        for (const j of onward) course.push(j);
        let remaining = 0;
        for (let k = 1; k < onward.length; k++) remaining += distance(onward[k-1], onward[k]);
        const outlet = onward[onward.length - 1];
        const flow = cells[i][5];
        return {
            format: "world-physics-catchment-1",
            seed: world.seed, seal: world.seal, width, height: world.height, cell_m,
            selected: i, outlet, exit: down(outlet) === null ? "map_edge" : "sea",
            area_km2: size[i] * cell_m ** 2 / 1e6,
            rain_thousand_m3_year: rain[i],
            to_air_thousand_m3_year: rain[i] - flow,
            outflow_thousand_m3_year: flow,
            upstream_m: Math.round(length[i]),
            downstream_m: Math.round(remaining),
            cell_indices: members, course_indices: course,
        };
    }

    return {marine, outlets, size, downstream, catchment};
}

if (typeof module !== "undefined") module.exports = riverNetwork;
