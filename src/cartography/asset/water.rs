//! Annual catchment budgets and a non-mutating consumptive irrigation scenario.
//! The simulator stores river flow in thousands of cubic metres per year.
use super::{Result, Settings, context, json};
use serde_json::Value;
use world_physics::world::geology::{Water, at, inside, xy};

type Cell = [i32; 2];
fn down(s: &Settings, x: i32, y: i32) -> Option<(i32, i32)> {
    s.down(x, y).filter(|&(a, b)| inside(a, b))
}

pub(super) fn budget(s: &Settings, source: Cell, irrigation: Option<(Cell, u32)>) -> Result<Value> {
    let [x, y] = source;
    if s.cell(x, y).water == Water::Sea {
        return Err("a sea cell has no inland catchment".into());
    }
    let mut upstream = vec![Vec::new(); s.cells.len()];
    for (i, c) in s.cells.iter().enumerate() {
        let (x, y) = xy(i);
        if c.water != Water::Sea
            && let Some((a, b)) = down(s, x, y)
        {
            upstream[at(a, b)].push(i);
        }
    }
    let mut queue = vec![at(x, y)];
    let mut area = 0;
    let mut rain = 0u64;
    let volume_per_mm = u64::from(s.rules.cell_m).pow(2) / 1000;
    while let Some(i) = queue.pop() {
        area += 1;
        if area > s.cells.len() {
            return Err("cycle in drainage".into());
        }
        rain += u64::from(s.cells[i].rain) * volume_per_mm;
        queue.extend(&upstream[i]);
    }
    let mut path = Vec::new();
    let mut cursor = Some((x, y));
    let mut supply = u64::MAX;
    while let Some((a, b)) = cursor {
        if s.cell(a, b).water == Water::Sea {
            break;
        }
        if path.len() >= s.cells.len() {
            return Err("cycle in drainage".into());
        }
        let flow = u64::from(s.cell(a, b).river) * 1000;
        supply = supply.min(flow);
        path.push(([a, b], flow));
        cursor = down(s, a, b);
    }
    let outflow = path[0].1;
    let mut result = json!({
        "world":context::world(s),"source":source,"area_km2":area,
        "rain_m3_year":rain,"outflow_m3_year":outflow,"to_air_m3_year":rain.checked_sub(outflow).ok_or("inconsistent water budget")?,
        "exit":if cursor.is_some(){"sea"}else{"map_edge"},
        "outlet":path.last().unwrap().0,
    });
    let mut applied = 0;
    if let Some(([a, b], request_mm)) = irrigation {
        let c = s.cell(a, b);
        if c.water != Water::Land {
            return Err("choose a land cell as the irrigation target".into());
        }
        // All applied water is consumed in the target cell. Keep every
        // downstream flow nonnegative even across evaporating lakes.
        let demand = u64::from(c.thirst.saturating_sub(c.drunk)) * volume_per_mm;
        let requested = u64::from(request_mm) * volume_per_mm;
        applied = requested.min(demand).min(supply);
        result["scenario"] = json!({"kind":"annual net consumption","field":[a,b],"requested_m3_year":requested,
            "demand_ceiling_m3_year":demand,"supply_ceiling_m3_year":supply,"applied_m3_year":applied,
            "unmet_m3_year":requested-applied,"applied_mm_year":applied as f64/volume_per_mm as f64,
            "persisted":false});
    }
    result["downstream"]=Value::Array(path.into_iter().map(|(cell,flow)|
        json!({"cell":cell,"baseline_m3_year":flow,"remaining_m3_year":flow-applied})).collect());
    Ok(result)
}
