//! Query the same exported column values and half-open depth intervals as
//! cores.js. These cores belong to the chemical simulation, never to a voxel.
use super::chemistry::validate;
use serde_json::{Value, json};
use std::{collections::BTreeSet, fs, path::Path};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

pub(super) struct Survey {
    data: Value,
    traces: BTreeSet<String>,
    solids: BTreeSet<String>,
}

struct Layer<'a> {
    index: usize,
    top: f64,
    bottom: f64,
    bed: &'a Value,
}

fn layers(column: &Value) -> impl Iterator<Item = Layer<'_>> {
    let beds = column["stack"].as_array().unwrap();
    beds.iter().enumerate().scan(0.0, |offset, (i, bed)| {
        let top = *offset;
        *offset += bed["thickness_m"].as_f64().unwrap();
        Some(Layer {
            index: i + 1,
            top,
            bottom: *offset,
            bed,
        })
    })
}

fn depth(value: Option<f64>) -> Result<Option<f64>> {
    if value.is_some_and(|x| !x.is_finite() || x < 0.0) {
        return Err("depth_m must be a nonnegative distance below the local surface".into());
    }
    Ok(value)
}

impl Survey {
    pub(super) fn load(path: &Path, seed: Option<u32>, spacing: Option<i32>) -> Result<Self> {
        let data = serde_json::from_slice(&fs::read(path)?)?;
        let survey = Self::new(data)?;
        if seed.is_some_and(|s| survey.data["seed"] != s) {
            return Err("chemical survey seed does not match the saved world".into());
        }
        if spacing.is_some_and(|km| !survey.has_spacing(km)) {
            return Err("spacing_km does not match the chemical survey".into());
        }
        Ok(survey)
    }

    fn new(data: Value) -> Result<Self> {
        validate(&data)?;
        let mut traces = BTreeSet::new();
        let mut solids = BTreeSet::from(["glass".to_owned()]);
        for column in data["columns"].as_array().unwrap() {
            for layer in layers(column) {
                if !layer.bottom.is_finite() {
                    return Err("core depth exceeds the numeric range".into());
                }
                traces.extend(layer.bed["trace_ppm"].as_object().unwrap().keys().cloned());
                solids.extend(
                    layer.bed["phase_fraction"]
                        .as_object()
                        .unwrap()
                        .keys()
                        .cloned(),
                );
            }
        }
        Ok(Self {
            data,
            traces,
            solids,
        })
    }

    pub(super) fn has_spacing(&self, km: i32) -> bool {
        self.data["grid_n"] == km
    }

    fn columns(&self) -> &[Value] {
        self.data["columns"].as_array().unwrap()
    }

    fn source(&self) -> Value {
        let d = &self.data;
        json!({"grid":"independent chemical simulation","seed":d["seed"],"version":d["version"],
            "spacing_km":d["grid_n"],"column_km2":d["column_km2"],"epochs":d["epochs"],
            "epoch_years":d["climate"]["epoch_years"]})
    }

    pub(super) fn summary(&self) -> Value {
        let axis = |key: &str| {
            self.columns()
                .iter()
                .map(|c| c[key].as_i64().unwrap())
                .collect::<BTreeSet<_>>()
        };
        let mut beds = 0;
        let mut deepest_m: f64 = 0.0;
        for layer in self.columns().iter().flat_map(layers) {
            beds += 1;
            deepest_m = deepest_m.max(layer.bottom);
        }
        json!({"survey":self.source(), "columns":self.columns().len(), "beds":beds, "deepest_m":deepest_m,
            "x_km":axis("x"),"y_km":axis("y"),"trace_ppm":self.traces,"solid_percent":self.solids})
    }

    pub(super) fn core(
        &self,
        at: [i32; 2],
        depth_m: Option<f64>,
        bed: Option<usize>,
    ) -> Result<Value> {
        if depth_m.is_some() && bed.is_some() {
            return Err("select depth_m or a one-based bed number".into());
        }
        let depth_m = depth(depth_m)?;
        let col = self
            .columns()
            .iter()
            .find(|c| c["x"] == at[0] && c["y"] == at[1])
            .ok_or("unsampled coordinates; choose at_km from the x_km and y_km axes in survey")?;
        let count = col["stack"].as_array().unwrap().len();
        if bed.is_some_and(|n| n == 0 || n > count) {
            return Err("bed is outside this core's one-based log".into());
        }
        let mut log = Vec::new();
        let mut bottom = 0.;
        for layer in layers(col) {
            bottom = layer.bottom;
            if bed.is_some_and(|n| n != layer.index)
                || depth_m.is_some_and(|z| z < layer.top || z >= layer.bottom)
            {
                continue;
            }
            let mut record = layer.bed.clone();
            record["bed"] = json!(layer.index);
            record["top_m"] = json!(layer.top);
            record["bottom_m"] = json!(layer.bottom);
            if let Some(history) = self.data["climate"]["history"].as_array() {
                // validate() checked all born indices against this history.
                record["epoch_end"] = history[layer.bed["born"].as_u64().unwrap() as usize].clone();
            }
            log.push(record);
        }
        Ok(
            json!({"survey":self.source(), "at_km":at,"elev_m":col["elev_m"],"crust":col["crust"],
           "drains":col["drains"],"bed_count":count,"sampled_to_m":bottom,"depth_m":depth_m,
           "below_stack":depth_m.is_some_and(|z| z >= bottom),"layers":log}),
        )
    }

    pub(super) fn assay(
        &self,
        metric: &str,
        depth_m: Option<f64>,
        limit: usize,
        map: bool,
    ) -> Result<Value> {
        if !(1..=100).contains(&limit) {
            return Err("limit must be 1..100".into());
        }
        let depth_m = depth(depth_m)?;
        if map && depth_m.is_none() {
            return Err("map requires depth_m to select a single horizon".into());
        }
        let trace = self.traces.contains(metric);
        if !trace && !self.solids.contains(metric) {
            return Err("unknown metric; choose from trace_ppm or solid_percent in survey".into());
        }
        let reading = |bed: &Value| {
            if trace {
                return bed["trace_ppm"][metric].as_f64();
            }
            let glass = bed["glass_fraction"].as_f64()?;
            let fraction = if metric == "glass" {
                glass
            } else {
                bed["phase_fraction"][metric].as_f64().unwrap_or(0.)
            };
            Some(100. * fraction)
        };
        let (mut zero, mut missing, mut below) = (0usize, 0usize, 0usize);
        let mut hits = Vec::new();
        let mut rows = Vec::new();
        for col in self.columns() {
            let mut sampled = false;
            for layer in layers(col) {
                if layer.top == layer.bottom
                    || depth_m.is_some_and(|d| d < layer.top || d >= layer.bottom)
                {
                    continue;
                }
                sampled = true;
                let value = reading(layer.bed);
                if map {
                    rows.push(json!([col["x"], col["y"], layer.index, value]));
                }
                match value {
                    None => missing += 1,
                    Some(0.) => zero += 1,
                    Some(v) => hits.push((v, col, layer)),
                }
            }
            if depth_m.is_some() && !sampled {
                below += 1;
                if map {
                    rows.push(json!([col["x"], col["y"], null, null]));
                }
            }
        }
        // Stable sort keeps core order, then surface-first bed order, for ties.
        hits.sort_by(|a, b| b.0.total_cmp(&a.0));
        let positive = hits.len();
        let matches: Vec<_> = hits
            .into_iter()
            .take(limit)
            .map(|(value, col, layer)| {
                json!({
                    "at_km": [col["x"], col["y"]], "bed": layer.index, "name": layer.bed["name"],
                    "top_m": layer.top, "bottom_m": layer.bottom,
                    "thickness_m": layer.bed["thickness_m"], "value": value
                })
            })
            .collect();
        let mut result = json!({
            "survey": self.source(), "metric": metric, "unit": if trace {"ppm"} else {"%"},
            "depth_m": depth_m, "positive": positive, "zero": zero, "missing": missing,
            "below_stack": below, "matches": matches
        });
        if map {
            result["map"] = json!({"fields":["x_km","y_km","bed","value"],"rows":rows});
        }
        Ok(result)
    }
}
