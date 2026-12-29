//! Compatibility entry point for the chemical atlas and the realm export.
#[path = "../src/cartography/chemistry.rs"]
mod chemistry;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let [seed, spacing, dest] = args.as_slice() else {
        return Err("usage: generate SEED SPACING NEW_DIRECTORY".into());
    };
    chemistry::generate(seed.parse()?, spacing, dest.as_ref())
}
