// node --test tests/cores.cjs
// Supply generated grids with node tests/cores.cjs my-world/cores.json
const test = require("node:test");
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const coreSurvey = require("../src/cartography/cores.js");

function survey() {
    const layer = (thickness_m, Cu, phase_fraction = {}) =>
        ({thickness_m, trace_ppm:{Cu}, phase_fraction, glass_fraction:0});
    return coreSurvey({columns:[
        {x:4,y:4,stack:[layer(3,0),layer(0,19),layer(1,2,{albite:.4}),layer(.01,9)]},
        {x:12,y:4,stack:[layer(8,2)]},
        {x:4,y:12,stack:[layer(2,5)]},
        {x:12,y:12,stack:[]}
    ]});
}

test("a contact belongs to the bed below it, including very thin beds", () => {
    const s = survey();
    assert.equal(s.at(0,2.999).index, 0);
    assert.equal(s.at(0,3).index, 2);
    assert.equal(s.at(0,4).index, 3);
    assert.equal(s.at(0,4.01), undefined);
    assert.equal(s.at(3,0), undefined);
    assert.equal(s.mostBeds, 0);
    assert.equal(s.deepest, 8);
});

test("concentrations, fractions, zero and unsampled rock stay distinct", () => {
    const s = survey(), copper = s.metric("Cu"), albite = s.metric("albite");
    assert.equal(copper.unit, "ppm");
    assert.equal(albite.unit, "%");
    assert.equal(albite.reading(s.at(0,3)), 40);
    assert.equal(albite.reading(s.at(0,0)), 0);
    assert.equal(albite.reading(s.at(3,0)), null);
    assert.equal(albite.peak(0), null);
    assert.equal(copper.peak(0), 2);
    assert.equal(copper.peak(3), 0);
    assert.equal(copper.peak(8), null);
    assert.equal(copper.richest.i, 0);
    assert.equal(copper.richest.layer.top, 4);
    assert.equal(copper.richest.value, 9);
    assert.equal(s.metric("glass").richest,null);
    assert.equal(copper.rank(2), .25);
    assert.equal(copper.rank(9), .875);
    assert.equal(copper.rank(0), undefined);
});

test("a missing assay or missing solid is distinct from a measured zero", () => {
    const empty = {thickness_m:1, trace_ppm:{}, phase_fraction:{}, glass_fraction:null};
    const measured = {thickness_m:1, trace_ppm:{Cu:0}, phase_fraction:{albite:1}, glass_fraction:0};
    const s = coreSurvey({columns:[{x:0,y:0,stack:[empty,measured]}]});
    for (const key of ["Cu","albite","glass"]) {
        const m = s.metric(key);
        assert.equal(m.reading(s.at(0,0)),null);
        assert.equal(m.reading(s.at(0,1)),key === "albite" ? 100 : 0);
        assert.equal(m.peak(0),null);
    }
});

test("bed table keeps depth, units, quoted names, missing values and zeroes", () => {
    const first = {name:'Rock, "A"',kind:"lava",born:0,thickness_m:3,trace_ppm:{Cu:0},
        phase_fraction:{albite:.6},glass_fraction:.4};
    const other = {name:" =sum()",kind:"mud",born:1,thickness_m:2,trace_ppm:{},
        phase_fraction:{},glass_fraction:null};
    const csv = coreSurvey({seed:9,grid_n:12,column_km2:1,
        columns:[{x:6,y:6,elev_m:-1,stack:[first,other]}]}).csv();
    const rows = csv.split("\r\n");
    assert.ok(rows[0].endsWith('"Cu_ppm","glass_pct","albite_pct"'));
    assert.equal(rows[1],'9,12,1,6,6,-1,1,0,3,3,"lava","Rock, ""A""",0,0,40,60');
    assert.equal(rows[2],`9,12,1,6,6,-1,2,3,5,2,"mud","' =sum()",1,,,`);
    assert.equal(rows.length,4);
});

test("horizontal holes and reversed rows are rejected", () => {
    const {cores} = survey();
    assert.throws(() => coreSurvey({columns:cores.slice(0,3)}), /rectangular/);
    assert.throws(() => coreSurvey({columns:cores.reverse()}), /order/);
});

for (const source of process.argv.slice(2)) {
    const data = JSON.parse(fs.readFileSync(source, "utf8"));
    const sibling = path.basename(source) === `cores-${data.seed}-${data.grid_n}.json`
        ? `realm-${data.seed}-${data.grid_n}.json` : "realm.json";
    const surface = JSON.parse(fs.readFileSync(path.join(path.dirname(source),sibling),"utf8"));
    test("all samples and surface analyses agree for seed " + data.seed + " at " + data.grid_n + " km", () => {
        const grid = coreSurvey(data);
        assert.equal(data.format,"world-physics-cores-1");
        assert.equal(data.seed,surface.seed);
        assert.equal(data.version,surface.version);
        assert.equal(data.grid_n,surface.grid_n);
        assert.equal(data.epochs,surface.epochs);
        assert.equal(data.column_km2,surface.settings.column_km2);
        assert.equal(data.climate.epoch_years,surface.settings.epoch_years);
        assert.equal(data.climate.history.length,surface.epochs);
        assert.deepEqual(data.climate.history,surface.epoch_rows.map(({t,t_k_end,p_co2_ppm_end}) =>
            ({t,t_k_end,p_co2_ppm_end})));
        assert.equal(grid.cores.length,surface.columns);
        assert.equal(grid.elements.length,14);
        for (const [i,core] of grid.cores.entries()) {
            const col = surface.column_list[i];
            for (const key of ["x","y","elev_m","crust","drains"])
                assert.equal(core[key],col[key]);
            assert.equal(core.stack.length,col.stack.length);
            if (core.stack.length) {
                assert.deepEqual(core.stack[0].trace_ppm,col.trace_ppm);
                assert.deepEqual(core.stack[0].phase_fraction,col.phase_fraction);
                assert.equal(core.stack[0].name,col.surface);
            }
            let depth = 0;
            for (const [j,bed] of core.stack.entries()) {
                for (const key of ["name","born","kind","thickness_m"])
                    assert.equal(bed[key],col.stack[j][key]);
                assert.equal(data.climate.history[bed.born].t,bed.born);
                if (bed.thickness_m > 0) {
                    assert.equal(grid.at(i,depth).index,j);
                    assert.equal(grid.at(i,depth+bed.thickness_m/2).index,j);
                }
                assert.deepEqual(Object.keys(bed.trace_ppm).sort(),grid.elements);
                for (const v of Object.values(bed.trace_ppm))
                    assert.ok(Number.isFinite(v) && v >= 0);
                const total = Object.values(bed.phase_fraction).reduce((sum,p) => sum+p,0);
                if (bed.glass_fraction !== null)
                    assert.ok(Math.abs(total + bed.glass_fraction - 1) < 1e-9, i + "/" + j + " solid mass");
                depth += bed.thickness_m;
            }
            assert.equal(grid.at(i,depth),undefined);
        }
    });
}
