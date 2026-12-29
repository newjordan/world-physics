// Compare agent results with the offline atlas on a real exported survey.
// node tests/agent-cores.cjs world-22/chemistry-24/cores.json
const assert = require("node:assert/strict");
const {spawnSync} = require("node:child_process");
const {readFileSync} = require("node:fs");
const {join} = require("node:path");
const coreSurvey = require("../src/cartography/cores.js");

const file = process.argv[2];
assert.ok(file, "Supply a generated cores.json or a single saved core");
const data = JSON.parse(readFileSync(file));
const survey = coreSurvey(data);
const cli = join(__dirname, "../target/release/world-physics");
const requests = [];
const checks = [];

function check(request, validate) {
    requests.push(JSON.stringify({...request, id:requests.length}));
    checks.push(validate);
}

check({op:"survey"}, result => {
    assert.deepEqual(result.x_km, survey.xs);
    assert.deepEqual(result.y_km, survey.ys);
    assert.deepEqual(result.trace_ppm, survey.elements);
    assert.deepEqual(result.solid_percent, [...survey.minerals, "glass"].sort());
    assert.equal(result.deepest_m, survey.deepest);
});

for (const [i, core] of survey.cores.entries()) {
    check({op:"core", at_km:[core.x, core.y]}, result => {
        assert.equal(result.bed_count, core.stack.length);
        assert.equal(result.layers.length, core.stack.length);
        for (const [j, layer] of result.layers.entries()) {
            const {top, bottom, bed} = survey.profiles[i][j];
            assert.equal(layer.bed, j + 1);
            assert.equal(layer.top_m, top);
            assert.equal(layer.bottom_m, bottom);
            assert.deepEqual(layer.trace_ppm, bed.trace_ppm);
            assert.deepEqual(layer.phase_fraction, bed.phase_fraction);
            assert.equal(layer.glass_fraction, bed.glass_fraction);
            assert.deepEqual(layer.epoch_end, data.climate?.history[bed.born]);
        }
    });
}

for (const metric of [...survey.elements, "glass", ...survey.minerals]) {
    const m = survey.metric(metric);
    check({op:"assay", metric, limit:1}, result => {
        assert.equal(result.unit, m.unit);
        const hit = result.matches[0];
        if (!m.richest) return assert.equal(hit, undefined);
        const {i, layer, value} = m.richest;
        assert.deepEqual(hit.at_km, [survey.cores[i].x, survey.cores[i].y]);
        assert.equal(hit.value, value);
        assert.equal(hit.bed, layer.index + 1);
    });
    for (const depth_m of [0, 137, survey.deepest]) {
        check({op:"assay", metric, depth_m, map:true, limit:1}, result => {
            assert.deepEqual(result.map.fields, ["x_km","y_km","bed","value"]);
            assert.equal(result.map.rows.length, survey.cores.length);
            for (const [i, row] of result.map.rows.entries()) {
                const {x, y} = survey.cores[i];
                const layer = survey.at(i, depth_m);
                assert.deepEqual(row, [x, y, layer ? layer.index + 1 : null, m.reading(layer)]);
            }
            const best = m.peak(depth_m);
            if (best === null) return assert.equal(result.matches.length, 0);
            const {x, y} = survey.cores[best];
            assert.deepEqual(result.matches[0].at_km, [x, y]);
        });
    }
}

const run = spawnSync(cli, ["agent", file], {
    input:requests.join("\n") + "\n", encoding:"utf8", maxBuffer:64 * 1024 * 1024
});
assert.ifError(run.error);
assert.equal(run.status, 0, run.stderr);
const lines = run.stdout.trimEnd().split("\n");
assert.equal(lines.length, requests.length);
for (const [i, line] of lines.entries()) {
    const {id, ok, error, result} = JSON.parse(line);
    assert.equal(id, i);
    assert.ok(ok, error);
    checks[i](result);
}
console.log(`${requests.length} agent replies matched the atlas (${survey.cores.length} sampled)`);
