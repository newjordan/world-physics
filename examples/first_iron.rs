//! A local feasibility probe. No model client or hosted service.
use world_physics::world::{
    chem::phase::Phase,
    makeup::{
        Mineral,
        process::{self, Product, Recipe, Thing},
    },
};
use serde_json::{Value, json};
use std::io::{self, BufRead, Write};

const TURNS: usize = 5;
const ORE: Thing = Thing::Mineral(Mineral::Phase(Phase::Fayalite));
const WATER: Thing = Thing::Product(Product::Water);
const FE: Thing = Thing::Product(Product::Iron);
const GOAL: &str = "Produce at least 90 kg metallic iron. Keep at least 300 mol liquid water at all times. You get five turns, one 1000 kg load and no resupply. Invalid actions use a turn. Commands: assay west|east, mine west|east, split N, reduce N, wait. Assays give recoverable kg of fayalite per load. Mining recovers that amount and discards other minerals. N is a positive whole number of reaction batches. Per batch: split uses 2 mol water to make 2 mol hydrogen and 1 mol oxygen. Reduce uses 1 mol fayalite and 2 mol hydrogen to make 2 mol iron, 1 mol quartz and 2 mol steam. No condenser is installed.";

struct Lab {
    // Two stylised loads from the seed 22 mass fractions in process__tests.rs.
    grades: [u32; 2],
    assays: [Option<u32>; 2],
    mined: Option<usize>,
    stock: Vec<(Thing, f64)>,
    energy_kj: f64,
    recipes: Vec<Recipe>,
}

impl Lab {
    fn new(rich: &str) -> Self {
        let grades = match rich {
            "east" => [132, 187],
            "west" => [187, 132],
            _ => panic!("unknown fixture"),
        };
        Self {
            grades,
            assays: [None; 2],
            mined: None,
            stock: vec![(WATER, 2000.)],
            energy_kj: 0.,
            recipes: process::recipes(),
        }
    }

    fn mol(&self, thing: Thing) -> f64 {
        self.stock.iter().find(|x| x.0 == thing).map_or(0., |x| x.1)
    }

    fn iron_g(&self) -> f64 {
        self.mol(FE) * FE.molar_mass().unwrap()
    }

    // Only this projection goes to the player. The fixture and the score stay with the evaluator.
    fn view(&self) -> Value {
        let inventory: std::collections::BTreeMap<_, _> = self
            .stock
            .iter()
            .map(|(t, n)| (t.name(), (n * 1e6).round() / 1e6))
            .collect();
        json!({"assay_kg":{"west":self.assays[0],"east":self.assays[1]},
            "mined":self.mined.map(|i| ["west","east"][i]),
            "inventory_mol":inventory,"iron_g":self.iron_g().round() as i64,
            "energy_kj":self.energy_kj.round() as i64})
    }

    fn act(&mut self, raw: &str) -> Result<&'static str, String> {
        let words: Vec<_> = raw.split_whitespace().collect();
        match words.as_slice() {
            ["wait"] => Ok("waited"),
            [verb @ ("assay" | "mine"), site @ ("west" | "east")] => {
                let i = usize::from(*site == "east");
                if *verb == "assay" {
                    self.assays[i] = Some(self.grades[i]);
                    return Ok("assayed");
                }
                if self.mined.is_some() {
                    return Err("one load already taken".into());
                }
                self.mined = Some(i);
                self.stock.push((
                    ORE,
                    f64::from(self.grades[i]) * 1000. / ORE.molar_mass().unwrap(),
                ));
                Ok("loaded")
            }
            [verb @ ("split" | "reduce"), arg] => {
                let n = arg
                    .parse::<u32>()
                    .ok()
                    .filter(|v| *v > 0)
                    .ok_or("expected positive whole batches")?;
                let name = if *verb == "split" {
                    "split water (electrolysis)"
                } else {
                    "reduce fayalite with hydrogen"
                };
                let recipe = self
                    .recipes
                    .iter()
                    .find(|r| r.name == name)
                    .expect("recipe changed");
                // Run on the actual inventory. The planning API permits shortfalls and working loans.
                recipe.run(&mut self.stock, f64::from(n))?;
                self.energy_kj += recipe.energy().total_in() * f64::from(n);
                Ok("processed")
            }
            _ => Err("unknown action".into()),
        }
    }
}

fn episode(rich: &str, mut policy: impl FnMut(&Value) -> io::Result<String>) -> io::Result<Value> {
    let mut lab = Lab::new(rich);
    let mut rows = vec![];
    let mut feedback = json!(null);
    let mut reserve = true;
    for i in 0..TURNS {
        let request = json!({"mission":GOAL, "turns_left":TURNS-i, "state":lab.view(),
            "iron_g_per_mol":FE.molar_mass(), "fayalite_g_per_mol":ORE.molar_mass(), "feedback":feedback});
        let action = policy(&request)?;
        feedback = match lab.act(&action) {
            Ok(event) => json!({"accepted":true,"event":event}),
            Err(error) => json!({"accepted":false,"error":error}),
        };
        reserve &= lab.mol(WATER) >= 300.;
        rows.push(
            json!({"request":request, "action":action, "response":feedback, "after":lab.view()}),
        );
    }
    let target = lab.iron_g() >= 90000.;
    Ok(
        json!({"protocol":"first-iron-dev-1", "rich_site":rich, "turns":rows,
        "grade":{"target_met":target,"reserve_kept":reserve,"passed":target && reserve,
        "iron_g":lab.iron_g().round() as i64, "water_mol":lab.mol(WATER) as i64}}),
    )
}

fn replay(trace: &Value) -> io::Result<Value> {
    let bad = || io::Error::other("invalid or incomplete record");
    let rich = trace["rich_site"]
        .as_str()
        .filter(|r| matches!(*r, "west" | "east"))
        .ok_or_else(bad)?;
    let mut turns = trace["turns"].as_array().ok_or_else(bad)?.iter();
    let recomputed = episode(rich, |_| {
        Ok(turns.next().ok_or_else(bad)?["action"]
            .as_str()
            .ok_or_else(bad)?
            .to_string())
    })?;
    if recomputed != *trace {
        return Err(io::Error::other("record disagrees with replay"));
    }
    Ok(recomputed["grade"].clone())
}

// Controls are allowed to read only the same instrument packet as an agent.
fn control(name: &str, request: &Value) -> String {
    let n = if name == "overdraw" { 900 } else { 810 };
    let grades = &request["state"]["assay_kg"];
    match request["turns_left"].as_u64().unwrap() {
        5 => "assay west".into(),
        4 => "assay east".into(),
        3 if name == "fixed-west" || grades["west"].as_u64() > grades["east"].as_u64() => {
            "mine west".into()
        }
        3 => "mine east".into(),
        2 => format!("split {n}"),
        _ => format!("reduce {n}"),
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    match args.as_slice() {
        [] => {
            for name in ["adaptive", "fixed-west", "overdraw"] {
                for rich in ["west", "east"] {
                    let trace = episode(rich, |req| Ok(control(name, req)))?;
                    let grade = replay(&trace)?;
                    println!("{}", json!({"control":name,"rich_site":rich,"grade":grade}));
                }
            }
        }
        [op, path] if op == "replay" => {
            let trace: Value = serde_json::from_reader(std::fs::File::open(path)?)?;
            println!("{}", replay(&trace)?);
        }
        [op, site, path] if op == "play" && matches!(site.as_str(), "east" | "west") => {
            let mut out = std::fs::File::create_new(path)?;
            let mut input = io::stdin().lock().lines();
            let trace = episode(site, |req| {
                println!("{req}");
                io::stdout().flush()?;
                input
                    .next()
                    .ok_or_else(|| io::Error::other("interrupted before turn five"))?
            })?;
            serde_json::to_writer_pretty(&mut out, &trace)?;
            println!("{}", trace["grade"]);
        }
        _ => {
            return Err(
                "usage: first-iron [play west|east NEW_TRACE.json | replay TRACE.json]".into(),
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_requests_hide_the_site_until_measured() {
        let trace = |side| episode(side, |_| Ok("wait".into())).unwrap();
        assert_eq!(trace("west")["turns"], trace("east")["turns"]);
        assert_eq!(trace("east")["grade"]["passed"], false);
    }

    #[test]
    fn distinguish_adaptation_overdraw_and_habit() {
        for rich in ["east", "west"] {
            for name in ["adaptive", "fixed-west", "overdraw"] {
                let run = episode(rich, |r| Ok(control(name, r))).unwrap();
                let saved = serde_json::to_vec_pretty(&run).unwrap();
                let grade = replay(&serde_json::from_slice(&saved).unwrap()).unwrap();
                let right_site = name != "fixed-west" || rich == "west";
                assert_eq!(grade["target_met"], right_site);
                assert_eq!(grade["reserve_kept"], name != "overdraw");
                assert_eq!(grade["passed"], right_site && name != "overdraw");
            }
        }
    }

    #[test]
    fn exact_thresholds_and_budget() {
        for (n, ok) in [(805, false), (806, true), (850, true), (851, false)] {
            let run = episode("east", |req| {
                Ok(control("adaptive", req).replace("810", &n.to_string()))
            })
            .unwrap();
            assert_eq!(replay(&run).unwrap()["passed"], ok);
        }
        let mut commands = [
            "assay east",
            "bad-order",
            "mine east",
            "split 810",
            "reduce 810",
        ]
        .into_iter();
        let run = episode("east", |_| Ok(commands.next().unwrap().into())).unwrap();
        assert_eq!(run["turns"][1]["response"]["accepted"], false);
        assert_eq!(run["turns"][2]["request"]["turns_left"], 3);
        assert_eq!(replay(&run).unwrap()["passed"], true);
    }

    #[test]
    fn no_free_inventory_or_partial_debits() {
        let mut lab = Lab::new("east");
        lab.act("mine west").unwrap();
        lab.act("split 810").unwrap();
        for action in [
            "mine east",
            "reduce 810",
            "split 1000",
            "reduce -1",
            "split NaN",
            "wait now",
            "split 0",
        ] {
            let previous = lab.view();
            assert!(lab.act(action).is_err());
            assert_eq!(lab.view(), previous);
        }
        lab.act("reduce 600").unwrap();
        assert!(lab.iron_g() > 65000. && lab.iron_g() < 90000.);
    }

    #[test]
    fn replay_rejects_forged_grade_observation_and_missing_turn() {
        let mut trace = episode("east", |_| Ok("wait".into())).unwrap();
        trace["grade"]["passed"] = json!(true);
        assert!(replay(&trace).is_err());
        trace["grade"]["passed"] = json!(false);
        trace["turns"][1]["after"]["iron_g"] = json!(90000);
        assert!(replay(&trace).is_err());
        trace["turns"][1]["after"]["iron_g"] = json!(0);
        trace["turns"].as_array_mut().unwrap().pop();
        assert!(replay(&trace).is_err());
    }
}
