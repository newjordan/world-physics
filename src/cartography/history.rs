//! End-of-stage topography for the accepted roll. Sea levels follow the
//! erosion / shoreline calculation active in that stage.
use serde_json::{Value, json};
use world_physics::world::geology::{EPOCHS, GLACIAL_KA, GLACIALS, Geology, H, LOWSTAND, N, W};

pub(super) fn stage(t: usize, g: &Geology) -> (String, i32) {
    if t < EPOCHS {
        // The last epoch's working sea is lower than the final sea.
        (format!("Epoch {}", t + 1), g.sea)
    } else if t < EPOCHS + GLACIALS {
        // The shore pass in ice_ages uses the lowstand locally. g.sea
        // still contains the preceding epoch's mean during that callback.
        let k = t - EPOCHS;
        (
            format!("Glacial stage {} · {} ka", k + 1, GLACIAL_KA[k]),
            g.seas[EPOCHS - 1] - LOWSTAND,
        )
    } else {
        ("Today".into(), g.sea)
    }
}

fn snapshot(t: usize, g: &Geology) -> Value {
    let (label, sea) = stage(t, g);
    let height: Vec<i32> = (0..N).map(|i| g.height(i) - sea).collect();
    json!({
        "label":label,
        "sea_relative_to_today_m":sea-g.seas[EPOCHS - 1],
        "elevation_m":height
    })
}

pub(super) fn simulate(seed: u32) -> (Geology, Vec<Value>) {
    let mut stages = Vec::with_capacity(EPOCHS + GLACIALS + 1);
    let g = Geology::watched(seed, |t, g| stages.push(snapshot(t, g)));
    // Silt deposition, the return of the sea and settlement follow the
    // final callback. The last historical frame must include those changes.
    stages.push(snapshot(EPOCHS + GLACIALS, &g));
    (g, stages)
}

pub(super) fn encode(seed: u32, seal: u64, stages: Vec<Value>) -> String {
    json!({"format":"world-physics-history-1", "seed":seed, "seal":format!("{seal:016x}"),
        "width":W, "height":H, "stages":stages})
    .to_string()
}

#[cfg(test)]
mod tests {
    use super::*;
    use world_physics::world::{
        ecology::Ecology,
        geology::{GLACIAL_MEAN, at},
        settings::Settings,
    };

    #[test]
    fn sea_levels_and_final_landscape_match_the_simulation() {
        let (g, stages) = simulate(22);
        assert_eq!(stages.len(), EPOCHS + GLACIALS + 1);
        for (i, frame) in stages.iter().enumerate() {
            assert_eq!(frame["elevation_m"].as_array().unwrap().len(), N);
            let expected = if i < EPOCHS - 1 {
                g.seas[i] - g.sea
            } else if i == EPOCHS - 1 {
                -GLACIAL_MEAN
            } else if i < EPOCHS + GLACIALS {
                -LOWSTAND
            } else {
                0
            };
            assert_eq!(frame["sea_relative_to_today_m"], expected);
        }
        let final_map = stages.last().unwrap();
        let s = Settings::cut(&g, &Ecology::of(&g)).unwrap();
        assert_eq!(s.bytes(), Settings::lock(22).unwrap().bytes());
        for (i, c) in s.cells.iter().enumerate() {
            assert_eq!(final_map["elevation_m"][i], c.height);
        }
        let site = at(54, 171);
        assert_eq!(final_map["elevation_m"][site], 780);
        assert_ne!(stages[0]["elevation_m"][site], final_map["elevation_m"][site]);
    }
}
