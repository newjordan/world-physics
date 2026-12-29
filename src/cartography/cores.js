"use strict";

// Depth is measured down from the local surface. Accumulate the exported
// thicknesses in one place for the slice, section, core log and downloads.
function coreSurvey(data) {
    const cores = data.columns;
    const xs = [...new Set(cores.map(c => c.x))].sort((a,b) => a-b);
    const ys = [...new Set(cores.map(c => c.y))].sort((a,b) => a-b);
    if (!cores.length || xs.length * ys.length !== cores.length)
        throw new Error("Expected a rectangular grid");
    const minerals = new Set(), elements = new Set();
    let deepest = 0, mostBeds = 0;
    const profiles = cores.map((core, i) => {
        if (core.x !== xs[i % xs.length] || core.y !== ys[Math.floor(i / xs.length)])
            throw new Error("Unexpected column order");
        if (core.stack.length > cores[mostBeds].stack.length) mostBeds = i;
        let top = 0;
        const profile = core.stack.map((bed, index) => {
            if (!Number.isFinite(bed.thickness_m) || bed.thickness_m < 0)
                throw new Error("Invalid thickness");
            for (const name of Object.keys(bed.phase_fraction)) minerals.add(name);
            for (const symbol of Object.keys(bed.trace_ppm)) elements.add(symbol);
            const bottom = top + bed.thickness_m;
            const interval = {bed, index, top, bottom};
            top = bottom;
            return interval;
        });
        deepest = Math.max(deepest, top);
        return profile;
    });

    function at(i, depth) {
        // Half-open intervals assign a boundary to the bed below it.
        return profiles[i].find(layer => layer.top <= depth && depth < layer.bottom);
    }

    function metric(key) {
        const isTrace = elements.has(key);
        function reading(layer) {
            if (!layer) return null;
            const bed = layer.bed;
            if (isTrace) return bed.trace_ppm[key] ?? null;
            if (bed.glass_fraction === null) return null;
            const fraction = key === "glass" ? bed.glass_fraction : bed.phase_fraction[key] ?? 0;
            return fraction * 100;
        }

        // Positive readings are ranked over all beds, once per metric.
        // Equal values share a midrank. Zero and missing have separate inks.
        const values = profiles.flatMap(p => p.filter(b => b.bottom > b.top).map(reading))
            .filter(x => x > 0).sort((a,b) => a-b);
        const ranks = new Map();
        for (let i = 0; i < values.length;) {
            let end = i + 1;
            while (end < values.length && values[i] === values[end]) end++;
            ranks.set(values[i], (i + end) / (2 * values.length));
            i = end;
        }
        function peak(depth) {
            let best = null, value = 0;
            for (let i = 0; i < cores.length; i++) {
                const v = reading(at(i, depth));
                if (v > value) {
                    best = i;
                    value = v;
                }
            }
            return best;
        }
        let richest = null;
        for (const [i, profile] of profiles.entries()) {
            for (const layer of profile) {
                const v = reading(layer);
                if (layer.bottom > layer.top && v > (richest?.value ?? 0))
                    richest = {i, layer, value:v};
            }
        }
        return {key, unit:isTrace ? "ppm" : "%", reading, peak, richest, rank:v => ranks.get(v)};
    }

    const traces = [...elements].sort(), phases = [...minerals].sort();
    function csv() {
        // Numbers stay numeric, including negative elevations. Treat rock
        // names and other text from imported files as spreadsheet literals.
        function field(v) {
            if (v == null) return "";
            if (typeof v === "number") return String(v);
            const s = String(v).replace(/^([\s]*[=+@-])/, "'$1");
            return '"' + s.replaceAll('"', '""') + '"';
        }
        const rows = [];
        const append = fields => rows.push(fields.map(field).join(","));
        append(["seed","spacing_km","column_km2","x_km","y_km","elevation_m",
            "bed","top_m","bottom_m","thickness_m","kind","name","born",
            ...traces.map(key => key + "_ppm"),"glass_pct",...phases.map(key => key + "_pct")]);
        for (const [i,core] of cores.entries()) {
            for (const {index,top,bottom,bed} of profiles[i]) {
                const known = bed.glass_fraction != null;
                append([data.seed,data.grid_n,data.column_km2,core.x,core.y,core.elev_m,
                    index+1,top,bottom,bed.thickness_m,bed.kind,bed.name,bed.born,
                    ...traces.map(key => bed.trace_ppm[key]),known ? bed.glass_fraction*100 : null,
                    ...phases.map(key => known ? (bed.phase_fraction[key] ?? 0)*100 : null)]);
            }
        }
        return rows.join("\r\n") + "\r\n";
    }

    return {cores, xs, ys, profiles, deepest, mostBeds, minerals:phases, elements:traces, at, metric, csv};
}

if (typeof module !== "undefined") module.exports = coreSurvey;
