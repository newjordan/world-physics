//! Make a self-contained world from a seed, or inspect the geology at one site.
mod cartography;

use world_physics::world::geology::inside;

const HELP: &str = "World Physics · generate and explore a world

  world-physics build SEED NEW_DIRECTORY    Offline atlas, map, data and saved world
  world-physics voxels SEED X Y NEW_DIRECTORY [METRES [SIDE [BOTTOM_M]]] [--surface | --fine [--cache DIR]]
      Export VOX, GLB and raw blocks. Add --surface for heightmaps and a smooth mesh,
      or --fine for these files with 16 m erosion modelling (can take minutes).
  world-physics planet SEED NEW_DIRECTORY [FACE]   Export the globe, cutaway, voxels and crust
  world-physics agent DIRECTORY [JSON]    Create or open a world, inspect cells and slice by biome
  world-physics agent CORES.json [JSON]   Query an existing chemical survey without a simulation
      Omit JSON for a persistent JSON Lines session. Start with {\"op\":\"help\"}.
  world-physics chemistry SEED KM NEW_DIRECTORY    Chemical atlas and rock cores (4..48 km spacing)
  world-physics cores CORES.json NEW.html  Reopen chemical cores without a simulation
  world-physics site SEED X Y              Geological history at a map cell
  world-physics nest SEED X Y              Inspect local plots inside one cell
  world-physics map SEED OUTPUT.png        Six maps and two cross-sections
  world-physics account SEED               Element inventories and climate
  world-physics survey COUNT               Compare the first COUNT seeds
  world-physics wonders COUNT              Find natural landmarks by seed
  world-physics film SEED DIRECTORY        Render an image for each epoch

All coordinates start at zero at the north-west corner. Run build 22 world-22 to start.";

fn run(args: &[String]) -> Result<(), String> {
    let Some(cmd) = args.first().map(String::as_str) else {
        println!("{HELP}");
        return Ok(());
    };
    if matches!(cmd, "-h" | "--help" | "help") {
        println!("{HELP}");
        return Ok(());
    }
    if cmd == "agent" {
        return cartography::asset::agent::run(&args[1..]).map_err(|e| e.to_string());
    }
    if cmd == "planet" {
        return cartography::asset::planet::run(args).map_err(|e| e.to_string());
    }
    if cmd == "voxels" {
        return cartography::asset::run(args).map_err(|e| e.to_string());
    }
    if cmd == "cores" && args.len() == 3 {
        let bytes = std::fs::read(&args[1]).map_err(|e| e.to_string())?;
        let cores = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
        return cartography::chemistry::save_viewer(&cores, args[2].as_ref())
            .map_err(|e| e.to_string());
    }
    let count = match cmd {
        "build" | "map" | "film" | "lock" | "reel" => 3,
        "site" | "nest" | "chemistry" => 4,
        "account" | "survey" | "wonders" | "sky" | "oceans" | "plumes" | "fluids" => 2,
        _ => return Err(HELP.to_owned()),
    };
    if args.len() != count {
        return Err(HELP.to_owned());
    }
    let seed = args[1]
        .parse::<u32>()
        .map_err(|_| "expected an unsigned integer")?;
    if matches!(cmd, "site" | "nest") {
        let x = args[2].parse().map_err(|_| "invalid x coordinate")?;
        let y = args[3].parse().map_err(|_| "invalid y coordinate")?;
        if !inside(x, y) {
            return Err("outside the realm (x 0..239, y 0..175)".into());
        }
    }
    match cmd {
        "build" => cartography::build(seed, args[2].as_ref()),
        "chemistry" => cartography::chemistry::generate(seed, &args[2], args[3].as_ref())
            .map_err(|e| e.to_string()),
        "map" => cartography::run(&args[1..]),
        "nest" => {
            let mut nest = args.to_vec();
            nest.insert(2, "cell".into());
            cartography::run(&nest)
        }
        _ => cartography::run(args),
    }
}

fn main() {
    if let Err(e) = run(&std::env::args().skip(1).collect::<Vec<_>>()) {
        eprintln!("{e}");
        std::process::exit(1)
    }
}
